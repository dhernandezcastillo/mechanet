"""A molecule that has formed is not a bound intermediate.

A reaction names the reservoir species whose molecule, once formed, is no ligand, each with the
test that tells the two apart (``Reaction.free_molecules``, :class:`mechanet.reactions.FreeMolecule`).
The checks of relaxed structures then read such a molecule as formed while it still rests on the
surface, between the two edges of its metal-ligand bond, where it used to pass as the adsorbate
it was built as. The structure is not accepted for its site, the surface left behind is read and
named, and the numbers the molecule was judged by are printed with their margins.

The core knows no molecule: the built-in oxygen evolution declares O2, the CO2 example declares
CO, a hydrogen plug-in can declare H2 (shown here), and a reaction that declares nothing, such as
the nitrogen example, is read exactly as before. Structures are small and synthetic: RuO2(110)
for oxygen evolution, Pt(111) for the plug-in reactions.
"""

import contextlib
import io
import json
import os
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import yaml

from mechanet.cli import main
from mechanet.discovered import _left_behind_start, node_id
from mechanet.fileio import read_json, write_json
from mechanet.plugins import default_registry
from mechanet.prescreen import _outcome, new_intermediate
from mechanet.project import generate, validate_project
from mechanet.reactions import (
    CER,
    OER,
    SPECIES,
    FreeMolecule,
    Reaction,
    check_free_molecule,
    free_molecule_tests,
    validate_reaction,
)
from mechanet.review import _Campaign, classify, describe_changes
from mechanet.structure import Structure, distance_matrix, minimum_image, read_poscar, write_poscar
from mechanet.topology import (
    DEFAULT_HYSTERESIS,
    doubt_lines,
    formed_molecules,
    gone_molecules,
    released_fragments,
    topology_check,
)

ROOT = Path(__file__).resolve().parents[1]
RUO2 = ROOT / "examples" / "ruo2_110"
PLUGINS = ROOT / "examples" / "plugins"
HYSTERESIS = {k: tuple(v) for k, v in DEFAULT_HYSTERESIS.items()}
# What a hydrogen plug-in adds to read H2 lying on the metal as the molecule: one line.
DECLARE_H2 = """

# --- added by tests/test_free_molecules.py: H2 that has formed is not two *H ---------------
from mechanet.reactions import FreeMolecule

HER.free_molecules = {"H2": FreeMolecule()}
"""


def cli(*args):
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        code = main(["--json", *map(str, args)])
    if code != 0:
        raise AssertionError(f"mechanet {' '.join(map(str, args))} exited {code}: {out.getvalue()}")
    return json.loads(out.getvalue())


class DeclarationTests(unittest.TestCase):
    """What a reaction may declare, and how a project changes it."""

    def test_only_oxygen_evolution_declares_a_molecule_among_the_built_ins(self):
        self.assertEqual(Reaction.free_molecules, {})
        self.assertEqual(OER.free_molecules, {"O2": FreeMolecule(max_bond_A={"O-O": 1.26})})
        self.assertEqual(CER.free_molecules, {})
        self.assertIsNone(OER.free_molecules["O2"].min_metal_distance_A)  # the checks' own lower M-O edge
        registry = default_registry([PLUGINS / "co2rr.py", PLUGINS / "nrr.py", PLUGINS / "her.py"])
        self.assertEqual(registry.reaction("co2rr_co").free_molecules, {"CO": FreeMolecule()})
        # a reactant whose weak adsorption is a step, a ligand that stays, and today's reading of H2
        self.assertEqual(registry.reaction("nrr").free_molecules, {})
        self.assertEqual(registry.reaction("her").free_molecules, {})

    def test_a_declaration_is_checked_when_the_reaction_is_registered(self):
        class Wrong(OER):
            name = "wrong"

        for declared, message in (
            ({"O3": FreeMolecule()}, "unknown reservoir species 'O3'"),
            ({"H+": FreeMolecule()}, "is an ion"),
            ({"O2": {"max_bond_A": {"O-O": 1.26}}}, "must be a mechanet.reactions.FreeMolecule"),
            ({"O2": FreeMolecule(max_bond_A={"O-H": 1.0})}, "names the bond 'O-H'"),
            ({"O2": FreeMolecule(max_bond_A={"O-O": 0})}, "needs a positive length"),
            ({"H2O": FreeMolecule(max_bond_A={"O-H": 1.1, "H-O": 1.2})}, "twice"),
            ({"H2O": FreeMolecule(max_bond_A={"O-O": 1.3})}, "has no O-O bond"),
            ({"O2": FreeMolecule(min_metal_distance_A={"H": 2.0})}, "elements the molecule does not have"),
            ({"O2": FreeMolecule(min_metal_distance_A=-1)}, "must be a positive distance"),
        ):
            with patch.object(Wrong, "free_molecules", declared), self.assertRaisesRegex(ValueError, message):
                validate_reaction(Wrong())
        # either order of the two elements names a bond, as in topology.hysteresis_A
        self.assertEqual(check_free_molecule("H2O", FreeMolecule(max_bond_A={"O-H": 1.1}), "x"), [])
        self.assertEqual(FreeMolecule(max_bond_A={"O-H": 1.1}).bond_limit("H", "O"), 1.1)
        self.assertIsNone(FreeMolecule().bond_limit("O", "O"))
        self.assertEqual(FreeMolecule(min_metal_distance_A={"O": 2.4}).metal_limit("O"), 2.4)
        self.assertIsNone(FreeMolecule(min_metal_distance_A={"O": 2.4}).metal_limit("C"))

    def test_a_project_changes_or_removes_a_test(self):
        oer = OER()
        self.assertEqual(free_molecule_tests(oer), OER.free_molecules)
        self.assertEqual(free_molecule_tests(oer, {"O2": False}), {})
        changed = free_molecule_tests(oer, {"O2": {"min_metal_distance_A": 2.3}})["O2"]
        self.assertEqual((changed.max_bond_A, changed.min_metal_distance_A), ({"O-O": 1.26}, 2.3))
        self.assertEqual(
            free_molecule_tests(oer, {"O2": {"max_bond_A": {"O-O": 1.24}}})["O2"].bond_limit("O", "O"), 1.24
        )
        # a species the reaction left out can be given a test of its own
        self.assertEqual(set(free_molecule_tests(CER(), {"Cl2": {}})), {"Cl2"})
        with self.assertRaisesRegex(ValueError, "takes false .* or the limits to use"):
            free_molecule_tests(oer, {"O2": {"max_bond": 1.2}})
        with self.assertRaisesRegex(ValueError, "must map reservoir species"):
            free_molecule_tests(oer, ["O2"])

    def test_the_project_file_is_checked(self):
        data = yaml.safe_load((RUO2 / "project.yaml").read_text())

        def problems(setting):
            return validate_project({**data, "topology": {"free_molecules": setting}})

        here = os.getcwd()
        os.chdir(RUO2)  # the paths of the project file are relative to it
        try:
            self.assertEqual(problems({"O2": {"max_bond_A": {"O-O": 1.24}, "min_metal_distance_A": 2.25}}), [])
            self.assertEqual(problems({"O2": False}), [])
            self.assertIn("unknown reservoir species 'O22'", problems({"O22": {}})[0])
            self.assertIn("takes false", problems({"O2": 1.26})[0])
            self.assertIn("unknown topology keys", validate_project({**data, "topology": {"free_molecule": {}}})[0])
        finally:
            os.chdir(here)


class FinderTests(unittest.TestCase):
    """The search on its own: one metal atom, a molecule above it."""

    def setUp(self):
        self.addCleanup(SPECIES.pop, "CO", None) if "CO" not in SPECIES else None
        default_registry([PLUGINS / "co2rr.py", PLUGINS / "her.py", PLUGINS / "nrr.py"])  # CO, H2, N2, NH3

    def formed(self, atoms, tests, extra=frozenset(), metal_h=False, active=None, released=()):
        """``atoms``: [(element, (x, y, z))] above a Pt atom at the origin of a large cell."""
        symbols = ["Pt"] + [element for element, _ in atoms]
        positions = np.array([[10.0, 10.0, 10.0]] + [np.add((10.0, 10.0, 10.0), xyz) for _, xyz in atoms])
        ids = ["a0001"] + [f"x{k}" for k in range(1, len(atoms) + 1)]
        structure = Structure(symbols, positions, np.eye(3) * 30.0, np.ones((len(symbols), 3), dtype=bool), ids)
        active = set(range(1, len(symbols))) if active is None else active
        found = formed_molecules(
            ids, symbols, distance_matrix(structure), {"Pt"}, active, tests, HYSTERESIS, extra, metal_h, released
        )
        return found

    def test_molecular_oxygen_between_the_two_edges(self):
        tests = {"O2": OER.free_molecules["O2"]}
        (found,) = self.formed([("O", (0, 0, 2.30)), ("O", (0, 0, 3.53))], tests)
        self.assertEqual((found["species"], found["formula"], found["atoms"]), ("O2", "O₂", ["x1", "x2"]))
        self.assertFalse(found["released"])
        self.assertEqual(
            found["bonds"], [{"pair": ["x1", "x2"], "kind": "O-O", "length_A": 1.23, "limit_A": 1.26, "margin_A": 0.03}]
        )
        self.assertEqual(
            found["nearest_metal"],
            {"atom": "x1", "metal": "a0001", "distance_A": 2.3, "limit_A": 2.2, "margin_A": 0.1},
        )
        # the bond of a superoxo ligand, or an O the checks call bonded to the metal: not the molecule
        self.assertEqual(self.formed([("O", (0, 0, 2.30)), ("O", (0, 0, 3.60))], tests), [])
        self.assertEqual(self.formed([("O", (0, 0, 2.19)), ("O", (0, 0, 3.42))], tests), [])
        # two thousandths of an angstrom beyond the edge are enough, and the record says how little it was
        (close,) = self.formed([("O", (0, 0, 2.202)), ("O", (0, 0, 3.432))], tests)
        self.assertEqual(close["nearest_metal"]["margin_A"], 0.002)
        # it is that molecule far away as well; whether it left is released_fragments' question
        self.assertEqual(len(self.formed([("O", (0, 0, 4.0)), ("O", (0, 0, 5.23))], tests)), 1)

    def test_only_a_whole_molecule_of_a_declared_species(self):
        tests = {"O2": OER.free_molecules["O2"]}
        oo = [("O", (0, 0, 2.30)), ("O", (0, 0, 3.53))]
        self.assertEqual(self.formed(oo + [("H", (0.95, 0, 3.78))], tests), [])  # OOH
        self.assertEqual(self.formed(oo + [("H", (1.28, 0, 3.53))], tests), [])  # an H inside the O-H band
        self.assertEqual(self.formed(oo + [("O", (0, 1.9, 3.53))], tests), [])  # a third O inside the O-O band
        self.assertEqual(len(self.formed(oo + [("H", (1.8, 0, 3.53))], tests)), 1)  # a hydrogen bond to it is none
        self.assertEqual(self.formed(oo, {}), [])  # nothing declared
        self.assertEqual(self.formed(oo, tests, active=set()), [])  # a molecule of the frozen slab is not looked at
        # water is a ligand at this distance: it is read as a molecule only if a project says so
        water = [("O", (0, 0, 2.30)), ("H", (0.76, 0, 2.89)), ("H", (-0.76, 0, 2.89))]
        self.assertEqual(self.formed(water, tests), [])
        (found,) = self.formed(water, free_molecule_tests(OER(), {"H2O": {}}))
        self.assertEqual((found["species"], found["formula"]), ("H2O", "H₂O"))
        self.assertEqual({bond["kind"] for bond in found["bonds"]}, {"O-H"})

    def test_any_molecule_any_element(self):
        co = {"CO": FreeMolecule()}
        (found,) = self.formed([("C", (0, 0, 2.60)), ("O", (0, 0, 3.75))], co, extra=frozenset({"C"}))
        self.assertEqual(
            (found["formula"], found["bonds"][0]["kind"], found["bonds"][0]["limit_A"]), ("CO", "C-O", None)
        )
        self.assertEqual(found["nearest_metal"]["limit_A"], round(1.15 * (1.40 + 0.76), 4))  # covalent radii
        self.assertEqual(self.formed([("C", (0, 0, 1.85)), ("O", (0, 0, 3.00))], co, extra=frozenset({"C"})), [])
        # the element need not be one an adsorbate brings
        self.assertEqual(len(self.formed([("C", (0, 0, 2.60)), ("O", (0, 0, 3.75))], co)), 1)
        # hydrogen alone is judged like any other molecule, by its own atoms
        h2 = {"H2": FreeMolecule()}
        pair = [("H", (-0.4, 0, 2.10)), ("H", (0.4, 0, 2.10))]
        (found,) = self.formed(pair, h2, metal_h=True)
        self.assertEqual((found["formula"], found["bonds"][0]["kind"]), ("H₂", "H-H"))
        self.assertEqual(found["nearest_metal"]["limit_A"], round(1.15 * (1.40 + 0.31), 4))
        self.assertEqual(self.formed([("H", (-0.4, 0, 1.70)), ("H", (0.4, 0, 1.70))], h2, metal_h=True), [])
        self.assertEqual(
            self.formed([("H", (-0.6, 0, 2.10)), ("H", (0.6, 0, 2.10))], h2, metal_h=True), []
        )  # 1.2 A apart
        # a limit of its own for the distance from the metal
        far = {"H2": FreeMolecule(min_metal_distance_A=2.5)}
        self.assertEqual(self.formed(pair, far, metal_h=True), [])

    def test_released_molecules_are_marked(self):
        tests = {"O2": OER.free_molecules["O2"]}
        gone = [{"formula": "O₂", "atoms": ["x1", "x2"], "from": ["a0001"]}]
        (found,) = self.formed([("O", (0, 0, 4.0)), ("O", (0, 0, 5.23))], tests, released=gone)
        self.assertTrue(found["released"])
        topology = {"released": gone, "formed": [found, {"formula": "CO", "atoms": ["x3", "x4"]}]}
        self.assertEqual([m["formula"] for m in gone_molecules(topology)], ["O₂", "CO"])  # each once
        self.assertEqual(gone_molecules({}), [])


@unittest.skipIf(os.environ.get("MECHANET_SKIP_SLOW"), "slow build disabled by environment")
class OxygenEvolutionTests(unittest.TestCase):
    """The built-in reaction on RuO2(110): *OO and *OOH on the open Ru site m0038, next to the
    bridging O a0019 (a site) of the full campaign; the adsorbate route alone in the other."""

    SITE, METAL, BRIDGE = "m0038", "a0038", "a0019"

    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp())
        cls.env = patch.dict(os.environ, {"MECHANET_CONFIG_DIR": str(cls.tmp / "config")})
        cls.env.start()
        project = cls.tmp / "p"
        shutil.copytree(RUO2, project)
        cls.full = cls.tmp / "full"
        generate(project / "project.yaml", cls.full)
        data = yaml.safe_load((project / "project.yaml").read_text())
        data["scope"]["families"] = ["aem"]
        (project / "project.yaml").write_text(yaml.safe_dump(data, sort_keys=False))
        cls.aem = cls.tmp / "aem"
        generate(project / "project.yaml", cls.aem)

    @classmethod
    def tearDownClass(cls):
        cls.env.stop()
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def state(self, campaign, status):
        network = read_json(campaign / "network.json")
        node = next(
            n for n in network["nodes"] if (n.get("occupancy") or {}) == {self.SITE: status} and not n.get("coupling")
        )
        state = campaign / "states" / node["state_ids"][0]
        return state, read_json(state / "state.json"), read_poscar(state / "POSCAR")

    def check(self, campaign, status, place, config=None, use_review=False, name="moved"):
        """topology_check of the first start of ``status`` on the site, with atoms put at
        ``place``: {atom ID: position relative to the Ru atom of the site}."""
        state, meta, start = self.state(campaign, status)
        ids = meta["atom_ids"]
        positions = start.positions.copy()
        metal = positions[ids.index(self.METAL)]
        for atom, offset in place.items():
            positions[ids.index(atom)] = metal + np.asarray(offset, dtype=float)
        path = self.tmp / f"{name}_{campaign.name}_{status}.vasp"
        write_poscar(path, Structure(start.symbols, positions, start.cell, start.mobile, start.ids))
        config = config or read_json(campaign / "config.json")
        return topology_check(state, meta, config, geometry=path, use_review=use_review), meta, state

    def oo(self, height, bond=1.23):
        return {self.SITE: (0.0, 0.0, height), f"d_{self.SITE}": (0.0, 0.0, height + bond)}

    def test_molecular_oxygen_resting_on_the_site_is_not_the_bound_intermediate(self):
        topology, meta, _state = self.check(self.aem, "OO", self.oo(2.30))
        micro = topology["microstate"]
        self.assertFalse(topology["valid_for_assigned_node"])
        self.assertIsNone(topology["assigned_node_id"])
        self.assertEqual(
            (topology["status"], micro["status"]), ("changed_connectivity_needs_review", "molecule_formed")
        )
        # no bond changed and nothing is beyond the upper edge: without the key this is accepted
        self.assertEqual((topology["lost_bonds"], topology["new_bonds"], topology["released"]), ([], [], []))
        self.assertEqual(topology["lost_active_metal_contacts"], [])
        (molecule,) = topology["formed"]
        self.assertEqual(
            (molecule["species"], molecule["atoms"], molecule["sites"]), ("O2", ["d_m0038", self.SITE], [self.SITE])
        )
        self.assertFalse(molecule["released"])
        self.assertEqual(
            molecule["nearest_metal"],
            {"atom": self.SITE, "metal": self.METAL, "distance_A": 2.3, "limit_A": 2.2, "margin_A": 0.1},
        )
        self.assertEqual(topology["free_molecule_tests"], {"O2": {"max_bond_A": {"O-O": 1.26}}})
        # what is left is the bare site: the reference surface, an intermediate of the campaign
        left = micro["surface_left"]
        self.assertEqual((left["occupancy_changes"], left["matched_node_id"]), ({}, "ref"))
        camp = _Campaign(self.aem)
        self.assertEqual(
            describe_changes(topology, meta, camp.occupancy_label),
            [
                "O₂ (O d_m0038, O m0038) has formed and rests on the surface: O–O 1.230 A, 0.030 A inside the "
                "limit of 1.26 A; nearest metal Ru a0038 at 2.300 A, 0.100 A beyond the limit of 2.20 A",
                "no bound minimum from this start",
                "the surface left behind is native surface (ref), an intermediate of this campaign",
            ],
        )
        # no energy for *OO, no decision to take, and nothing new to add
        self.assertEqual(classify({"node_id": meta["node_id"], "final_topology": topology}), ("no_bound_minimum", None))
        self.assertEqual(_outcome(topology), "released")
        self.assertIsNone(new_intermediate(topology, camp.occupancy_label))

    def test_a_bound_unit_and_a_released_one_are_read_as_before(self):
        # the same place with the bond of a superoxo ligand: still *OO
        topology, _meta, _state = self.check(self.aem, "OO", self.oo(2.30, bond=1.30))
        self.assertEqual((topology["status"], topology["valid_for_assigned_node"]), ("connectivity_retained", True))
        self.assertNotIn("formed", topology)
        # molecular bond, but an O the checks call bonded to the metal
        topology, _meta, _state = self.check(self.aem, "OO", self.oo(2.15))
        self.assertTrue(topology["valid_for_assigned_node"])
        # beyond the upper edge: released, as before; the surface it leaves is named as well
        topology, meta, _state = self.check(self.aem, "OO", self.oo(4.5))
        micro = topology["microstate"]
        self.assertEqual(micro["status"], "adsorbate_released")
        self.assertEqual([m["formula"] for m in topology["released"]], ["O₂"])
        self.assertNotIn("formed", topology)
        left = micro["surface_left"]
        self.assertEqual((left["occupancy_changes"], left["matched_node_id"]), ({}, "ref"))
        camp = _Campaign(self.aem)
        self.assertEqual(
            describe_changes(topology, meta, camp.occupancy_label)[-2:],
            [
                "no bound minimum from this start",
                "the surface left behind is native surface (ref), an intermediate of this campaign",
            ],
        )
        # no energy for *OO, no decision to take, and nothing new to add
        self.assertEqual(classify({"node_id": meta["node_id"], "final_topology": topology}), ("no_bound_minimum", None))
        self.assertIsNone(new_intermediate(topology, camp.occupancy_label))

    def test_the_hydrogen_stayed_on_a_neighbour_and_the_oxygen_molecule_left(self):
        """*OOH whose O2 has left and whose H sits on the bridging O: no bound minimum, as before, and
        the surface it leaves is named. The campaign of the adsorbate route alone does not list it,
        and review --discover can add it with a start."""
        _state, meta, start = self.state(self.aem, "OOH")
        ids = meta["atom_ids"]
        bridge = minimum_image(
            start.positions[ids.index(self.BRIDGE)] - start.positions[ids.index(self.METAL)], start.cell
        )
        place = {**self.oo(4.5), f"p_{self.SITE}": bridge + np.array([0.0, 0.0, 0.98])}
        topology, meta, _state = self.check(self.aem, "OOH", place, name="left")
        micro = topology["microstate"]
        self.assertEqual(micro["status"], "adsorbate_released")
        self.assertEqual([m["formula"] for m in topology["released"]], ["O₂"])
        left = micro["surface_left"]
        self.assertEqual((left["occupancy_changes"], left["node_id"]), ({self.BRIDGE: "OH"}, None))
        camp = _Campaign(self.aem)
        lines = describe_changes(topology, meta, camp.occupancy_label)
        self.assertEqual(lines[-2], "no bound minimum from this start")
        self.assertEqual(
            lines[-1],
            "the surface left behind is μ-OH₁₉, a possible intermediate that this campaign does not list: "
            "mechanet review --discover can add it, with a start made from this structure without the molecule",
        )
        self.assertEqual(classify({"node_id": meta["node_id"], "final_topology": topology}), ("no_bound_minimum", None))
        self.assertEqual(new_intermediate(topology, camp.occupancy_label), "μ-OH₁₉ (after O₂ left)")
        # its start: the atoms left behind; the H has the name of the H of the hydroxyl it is now
        new_id = node_id(left["occupancy_changes"], None)
        written = _left_behind_start(
            self.aem, meta["id"], meta, topology, left["occupancy_changes"], None, new_id, "μ-OH₁₉"
        )
        folder = self.aem / "states" / written
        self.addCleanup(shutil.rmtree, folder, True)
        new = read_json(folder / "state.json")
        (renamed,) = new["from_relaxed"]["renamed_atom_ids"].items()
        self.assertEqual(renamed[0], f"p_{self.SITE}")
        self.assertEqual(set(meta["atom_ids"]) - set(new["atom_ids"]), {self.SITE, f"d_{self.SITE}", f"p_{self.SITE}"})
        self.assertEqual(set(new["atom_ids"]) - set(meta["atom_ids"]), {renamed[1]})
        relaxed = read_poscar(self.tmp / f"left_{self.aem.name}_OOH.vasp")
        placed = read_poscar(folder / "POSCAR")
        moved = placed.positions[new["atom_ids"].index(renamed[1])] - relaxed.positions[ids.index(f"p_{self.SITE}")]
        self.assertLess(np.linalg.norm(minimum_image(moved, placed.cell)), 1e-6)
        self.assertIn(f"p_{self.SITE} of {meta['id']} is {renamed[1]} here", new["notes"][-1])
        # with the bridging O in the mechanisms the same surface is an intermediate of the campaign
        topology, meta, _state = self.check(self.full, "OOH", place, name="left")
        self.assertEqual(topology["microstate"]["status"], "adsorbate_released")
        self.assertIsNotNone(topology["microstate"]["surface_left"]["node_id"])
        self.assertIsNone(new_intermediate(topology, _Campaign(self.full).occupancy_label))

    def test_a_unit_that_nearly_counts_as_free_is_said(self):
        """Where the reading rests on one number, the structure says so; no verdict changes."""
        # bound by its distance to the metal alone, 0.05 A inside the limit: accepted, and said
        topology, meta, _state = self.check(self.aem, "OO", self.oo(2.15))
        self.assertEqual((topology["status"], topology["valid_for_assigned_node"]), ("connectivity_retained", True))
        (near,) = topology["nearly_free"]
        self.assertEqual(
            (near["species"], near["held_by"], near["atoms"]), ("O2", "metal_distance", ["d_m0038", "m0038"])
        )
        self.assertEqual(near["nearest_metal"]["margin_A"], -0.05)
        self.assertEqual(
            doubt_lines(topology, meta["atom_ids"], meta["symbols"]),
            [
                "O₂ (O d_m0038, O m0038) is counted as bound by its distance to a metal alone: nearest metal Ru "
                "a0038 at 2.150 A, 0.050 A inside the limit of 2.20 A; O–O 1.230 A, 0.030 A inside the limit of "
                "1.26 A. A little farther from the metal it would count as formed"
            ],
        )
        # clearly a ligand, 0.25 A inside the limit: nothing is said
        topology, meta, _state = self.check(self.aem, "OO", self.oo(1.95))
        self.assertNotIn("nearly_free", topology)
        self.assertEqual(doubt_lines(topology, meta["atom_ids"], meta["symbols"]), [])
        # beyond the limit of the metal with the bond of a superoxo: still *OO, by that bond alone
        topology, meta, _state = self.check(self.aem, "OO", self.oo(2.30, bond=1.30))
        self.assertTrue(topology["valid_for_assigned_node"])
        (near,) = topology["nearly_free"]
        self.assertEqual(near["held_by"], "bond_length")
        lines = doubt_lines(topology, meta["atom_ids"], meta["symbols"])
        self.assertIn(
            "is 2.30 A, between the two limits of a metal–O bond (2.20 and 2.50 A): counted as bonded, as in the start",
            lines[0],
        )
        self.assertEqual(
            lines[1],
            "O₂ (O d_m0038, O m0038) is not counted as formed by the length of a bond alone: O–O 1.300 A, 0.040 A "
            "beyond the limit of 1.26 A; nearest metal Ru a0038 at 2.300 A, 0.100 A beyond the limit of 2.20 A",
        )
        # a molecule that has formed is said with its own numbers, not once more
        topology, meta, _state = self.check(self.aem, "OO", self.oo(2.30))
        self.assertEqual(topology["microstate"]["status"], "molecule_formed")
        self.assertEqual(doubt_lines(topology, meta["atom_ids"], meta["symbols"]), [])
        # one that has left: the release is the verdict, whatever its bond
        topology, meta, _state = self.check(self.aem, "OO", self.oo(4.5, bond=1.30))
        self.assertEqual(topology["microstate"]["status"], "adsorbate_released")
        self.assertNotIn("nearly_free", topology)
        # the bond of a peroxo is not nearly that of O2: beyond 5 % of the limit nothing is said
        topology, meta, _state = self.check(self.aem, "OO", self.oo(2.30, bond=1.45))
        self.assertTrue(topology["valid_for_assigned_node"])
        self.assertNotIn("nearly_free", topology)
        topology, meta, _state = self.check(self.aem, "OO", self.oo(2.30, bond=1.32))
        self.assertEqual([m["held_by"] for m in topology["nearly_free"]], ["bond_length"])
        topology, meta, _state = self.check(self.aem, "OO", self.oo(2.30, bond=1.33))
        self.assertNotIn("nearly_free", topology)

    def test_the_start_of_a_coupled_pair_says_nothing(self):
        """Two site atoms bonded to each other are a pair of the campaign, not a molecule that
        nearly formed: their start, as built, carries no note."""
        network = read_json(self.full / "network.json")
        pairs = [n for n in network["nodes"] if n.get("coupling") and n.get("state_ids")]
        self.assertTrue(pairs)
        config = read_json(self.full / "config.json")
        for node in pairs:
            state = self.full / "states" / node["state_ids"][0]
            meta = read_json(state / "state.json")
            topology = topology_check(state, meta, config, geometry=state / "POSCAR", use_review=False)
            self.assertEqual(topology["status"], "connectivity_retained", node["id"])
            self.assertNotIn("nearly_free", topology, node["id"])

    def test_the_limits_are_the_projects_to_change(self):
        config = read_json(self.aem / "config.json")
        self.assertNotIn("free_molecules", config["topology"])  # nothing is written unless the project sets it
        # switched off: the reading without free molecules
        off = {**config, "topology": {**config["topology"], "free_molecules": {"O2": False}}}
        topology, _meta, _state = self.check(self.aem, "OO", self.oo(2.30), config=off)
        self.assertEqual((topology["status"], topology["valid_for_assigned_node"]), ("connectivity_retained", True))
        # a longer bond allowed, a larger distance asked for
        longer = {**config, "topology": {**config["topology"], "free_molecules": {"O2": {"max_bond_A": {"O-O": 1.32}}}}}
        topology, _meta, _state = self.check(self.aem, "OO", self.oo(2.30, bond=1.30), config=longer)
        self.assertEqual(topology["microstate"]["status"], "molecule_formed")
        farther = {
            **config,
            "topology": {**config["topology"], "free_molecules": {"O2": {"min_metal_distance_A": 2.4}}},
        }
        topology, _meta, _state = self.check(self.aem, "OO", self.oo(2.30), config=farther)
        self.assertTrue(topology["valid_for_assigned_node"])
        # the lower edge of the metal-O bond is the default distance, and it is a project setting already
        edge = {**config, "topology": {**config["topology"], "hysteresis_A": {"M-O": [2.35, 2.5]}}}
        topology, _meta, _state = self.check(self.aem, "OO", self.oo(2.30), config=edge)
        self.assertTrue(topology["valid_for_assigned_node"])

    def test_a_decision_of_the_user_stands_and_says_what_the_structure_is(self):
        state, meta, _start = self.state(self.aem, "OO")
        review = state / "review.json"
        self.addCleanup(review.unlink, True)
        write_json(review, {"accept_relaxed_topology": True, "comment": "kept on purpose"})
        topology, meta, _state = self.check(self.aem, "OO", self.oo(2.30), use_review=True)
        self.assertEqual(
            (topology["status"], topology["valid_for_assigned_node"]), ("accepted_by_explicit_review", True)
        )
        self.assertIsNone(topology["microstate"])
        self.assertEqual([m["species"] for m in topology["formed"]], ["O2"])
        self.assertIn("has formed and rests on the surface", describe_changes(topology, meta)[0])
        write_json(review, {"assign_to_node": meta["node_id"], "comment": "kept on purpose"})
        topology, _meta, _state = self.check(self.aem, "OO", self.oo(2.30), use_review=True)
        self.assertEqual(topology["status"], "assigned_by_explicit_review")
        self.assertEqual([m["species"] for m in topology["formed"]], ["O2"])

    def test_the_hydrogen_went_to_a_neighbour_and_the_oxygen_molecule_formed(self):
        """*OOH whose H sits on the bridging O: the site holds O2, and what is left is a surface the
        adsorbate campaign does not list."""
        state, meta, start = self.state(self.aem, "OOH")
        bridge = (
            start.positions[meta["atom_ids"].index(self.BRIDGE)] - start.positions[meta["atom_ids"].index(self.METAL)]
        )
        bridge = minimum_image(bridge, start.cell)
        place = {**self.oo(2.30), f"p_{self.SITE}": bridge + np.array([0.0, 0.0, 0.98])}
        topology, meta, _state = self.check(self.aem, "OOH", place)
        micro = topology["microstate"]
        self.assertEqual(micro["status"], "molecule_formed")
        self.assertEqual(micro["surface_left"]["occupancy_changes"], {self.BRIDGE: "OH"})
        self.assertIsNone(micro["surface_left"]["node_id"])
        camp = _Campaign(self.aem)
        lines = describe_changes(topology, meta, camp.occupancy_label)
        self.assertIn("O₂ (O d_m0038, O m0038) has formed and rests on the surface", lines[0])
        self.assertEqual(lines[1], "H p_m0038 moved from O d_m0038 to O a0019")
        self.assertEqual(
            lines[-1],
            "the surface left behind is μ-OH₁₉, a possible intermediate that this campaign does not list: "
            "mechanet review --discover can add it, with a start made from this structure without the molecule",
        )
        self.assertEqual(new_intermediate(topology, camp.occupancy_label), "μ-OH₁₉ (after O₂ formed)")
        # without free molecules the same structure reads as *OO next to the hydroxyl, to decide on
        config = read_json(self.aem / "config.json")
        off = {**config, "topology": {**config["topology"], "free_molecules": {"O2": False}}}
        before, _meta, _state = self.check(self.aem, "OOH", place, config=off)
        self.assertEqual(before["microstate"]["status"], "unlisted_microstate")
        self.assertEqual(before["microstate"]["occupancy_changes"], {self.SITE: "OO", self.BRIDGE: "OH"})

    def coupled(self, campaign):
        """*O on the open site and the bridging O as one O2, lying 2.34 A from the Ru of the site."""
        _state, meta, start = self.state(campaign, "O")
        ids = meta["atom_ids"]
        bridge = minimum_image(
            start.positions[ids.index(self.BRIDGE)] - start.positions[ids.index(self.METAL)], start.cell
        )
        across = np.array([bridge[0], bridge[1], 0.0]) / np.linalg.norm(bridge[:2])
        centre = 0.5 * np.linalg.norm(bridge[:2]) * across + np.array([0.0, 0.0, 2.122])
        return self.check(
            campaign, "O", {self.SITE: centre - 0.615 * across, self.BRIDGE: centre + 0.615 * across}, name="coupled"
        )

    def test_a_molecule_of_two_sites_is_a_coupling_and_names_the_surface_it_leaves(self):
        topology, meta, _state = self.coupled(self.full)
        micro = topology["microstate"]
        self.assertEqual(micro["status"], "molecule_formed")
        self.assertEqual(topology["released"], [])  # one O is still within reach of its Ru
        (molecule,) = topology["formed"]
        self.assertEqual((molecule["atoms"], molecule["sites"]), ([self.BRIDGE, self.SITE], [self.BRIDGE, self.SITE]))
        self.assertEqual(micro["taken_surface_atoms"], [self.BRIDGE])  # the intermediate did not change that site
        network = read_json(self.full / "network.json")
        vacancy = next(n for n in network["nodes"] if (n.get("occupancy") or {}) == {self.BRIDGE: "empty"})
        self.assertEqual(micro["surface_left"]["occupancy_changes"], {self.BRIDGE: "empty"})
        self.assertEqual(micro["surface_left"]["matched_node_id"], vacancy["id"])
        camp = _Campaign(self.full)
        lines = describe_changes(topology, meta, camp.occupancy_label)
        self.assertEqual(lines[1], "it is made of the atoms of two sites, a0019 and m0038: a coupling")
        self.assertEqual(lines[-3], "it holds O a0019 of the surface")
        self.assertEqual(lines[-2], "no bound minimum from this start")
        self.assertEqual(
            lines[-1], f"the surface left behind is μ-□₁₉ ({vacancy['id']}), an intermediate of this campaign"
        )
        self.assertFalse(any("bond formed" in line for line in lines))  # the molecule's own bond is said once

    def test_the_surface_left_behind_gets_a_start_without_the_molecule(self):
        """What review --discover writes when the campaign lacks that surface: the atoms left behind,
        although the molecule has not left the metal (it is not among the released ones)."""
        topology, meta, _state = self.coupled(self.aem)
        left = topology["microstate"]["surface_left"]
        self.assertEqual((left["occupancy_changes"], left["node_id"]), ({self.BRIDGE: "empty"}, None))
        self.assertEqual([m["formula"] for m in gone_molecules(topology)], ["O₂"])
        new_id = node_id(left["occupancy_changes"], None)
        start = _left_behind_start(
            self.aem, meta["id"], meta, topology, left["occupancy_changes"], None, new_id, "μ-□₁₉"
        )
        folder = self.aem / "states" / start
        self.addCleanup(shutil.rmtree, folder, True)
        new = read_json(folder / "state.json")
        self.assertEqual(set(meta["atom_ids"]) - set(new["atom_ids"]), {self.BRIDGE, self.SITE})
        self.assertEqual(new["from_relaxed"]["removed_atom_ids"], sorted([self.BRIDGE, self.SITE]))
        self.assertEqual(new["from_relaxed"]["released"], ["O₂"])


@unittest.skipIf(os.environ.get("MECHANET_SKIP_SLOW"), "slow build disabled by environment")
class PlugInReactionTests(unittest.TestCase):
    """The same reading for other molecules on Pt(111), from what each plug-in declares."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp())
        cls.env = patch.dict(os.environ, {"MECHANET_CONFIG_DIR": str(cls.tmp / "config")})
        cls.env.start()
        cls.declared_her = cls.tmp / "her_declared.py"
        cls.declared_her.write_text((PLUGINS / "her.py").read_text() + DECLARE_H2)
        cls.campaigns, cls.registries = {}, {}
        for name, plugin, reaction, families, extra in (
            ("co2rr", PLUGINS / "co2rr.py", "co2rr_co", ["co2rr_carboxyl"], {}),
            ("nrr", PLUGINS / "nrr.py", "nrr", ["nrr_distal"], {}),
            ("her", PLUGINS / "her.py", "her", ["enumerated"], cls.pair_scope()),
            ("her_declared", cls.declared_her, "her", ["enumerated"], cls.pair_scope()),
        ):
            project = cls.tmp / name
            shutil.copytree(ROOT / "examples" / "pt_111", project)
            data = yaml.safe_load((project / "project.yaml").read_text())
            data.update(reaction=reaction, plugins=[str(plugin)])
            data["scope"]["families"] = families
            data["scope"].update(extra)
            data.pop("thermodynamics", None)
            (project / "project.yaml").write_text(yaml.safe_dump(data, sort_keys=False))
            cli("generate", project / "project.yaml")
            cls.campaigns[name] = project / "campaign"
            cls.registries[name] = default_registry([plugin])

    @staticmethod
    def pair_scope():
        return {"enumerate": {"sites": ["m0010", "m0011"], "states": {"open_metal": ["empty", "H"]}}}

    @classmethod
    def tearDownClass(cls):
        cls.env.stop()
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def lifted(self, name, occupancy, lift):
        """topology_check of the intermediate ``occupancy`` with its adsorbate atoms ``lift`` A higher."""
        campaign = self.campaigns[name]
        node = next(n for n in read_json(campaign / "network.json")["nodes"] if n.get("occupancy") == occupancy)
        state = campaign / "states" / node["state_ids"][0]
        meta, start = read_json(state / "state.json"), read_poscar(state / "POSCAR")
        positions = start.positions.copy()
        for k, atom in enumerate(meta["atom_ids"]):
            if atom in meta["added_ids"]:
                positions[k, 2] += lift
        path = self.tmp / f"lifted_{name}.vasp"
        write_poscar(path, Structure(start.symbols, positions, start.cell, start.mobile, start.ids))
        config = read_json(campaign / "config.json")
        result = topology_check(state, meta, config, geometry=path, registry=self.registries[name], use_review=False)
        return result, meta, campaign

    def test_carbon_monoxide_that_has_formed(self):
        """The CO2 example declares CO: resting 2.60 A from Pt (the M-C edges are 2.48 and 2.92 A) it
        is the product, not *CO."""
        kept, _meta, _campaign = self.lifted("co2rr", {"m0010": "CO"}, 0.0)
        self.assertEqual((kept["status"], kept["valid_for_assigned_node"]), ("connectivity_retained", True))
        topology, meta, campaign = self.lifted("co2rr", {"m0010": "CO"}, 0.75)
        micro = topology["microstate"]
        self.assertEqual(micro["status"], "molecule_formed")
        self.assertFalse(topology["valid_for_assigned_node"])
        (molecule,) = topology["formed"]
        self.assertEqual(
            (molecule["species"], molecule["formula"], molecule["atoms"]), ("CO", "CO", ["m0010", "o_m0010"])
        )
        self.assertEqual(molecule["bonds"][0]["limit_A"], None)  # the C-O bond does not tell them apart
        self.assertEqual(molecule["nearest_metal"]["atom"], "m0010")
        self.assertAlmostEqual(molecule["nearest_metal"]["distance_A"], 2.60, places=3)
        self.assertEqual(micro["surface_left"]["matched_node_id"], "ref")
        lines = describe_changes(topology, meta, _Campaign(campaign, registry=self.registries["co2rr"]).occupancy_label)
        self.assertEqual(
            lines,
            [
                "CO (C m0010, O o_m0010) has formed and rests on the surface: C–O 1.150 A; nearest metal Pt a0010 "
                "at 2.600 A, 0.116 A beyond the limit of 2.48 A",
                "no bound minimum from this start",
                "the surface left behind is native surface (ref), an intermediate of this campaign",
            ],
        )
        # the carboxyl is no molecule of the reaction, and CO that left is released as before
        carboxyl, _meta, _campaign = self.lifted("co2rr", {"m0010": "COOH"}, 0.55)
        self.assertTrue(carboxyl["valid_for_assigned_node"])
        gone, _meta, _campaign = self.lifted("co2rr", {"m0010": "CO"}, 4.0)
        self.assertEqual(gone["microstate"]["status"], "adsorbate_released")
        self.assertNotIn("formed", gone)

    def test_a_reaction_that_declares_nothing_is_read_as_before(self):
        """Nitrogen reduction: N2 is taken up and NH3 is a ligand. Both stay their intermediate
        between the two M-N edges (2.43 and 2.85 A), and are released beyond the upper one."""
        for status, lift in (("N2", 0.65), ("NH3", 0.50)):
            topology, _meta, _campaign = self.lifted("nrr", {"m0010": status}, lift)
            self.assertEqual((topology["status"], topology["valid_for_assigned_node"]), ("connectivity_retained", True))
            self.assertNotIn("formed", topology)
            self.assertNotIn("free_molecule_tests", topology)
        gone, _meta, _campaign = self.lifted("nrr", {"m0010": "N2"}, 4.0)
        self.assertEqual(gone["microstate"]["status"], "adsorbate_released")

    def pair(self, name, separation, height):
        """Two *H on neighbouring Pt, ``separation`` apart along the Pt-Pt line, ``height`` above the metals."""
        campaign = self.campaigns[name]
        occupancy = {"m0010": "H", "m0011": "H"}
        node = next(n for n in read_json(campaign / "network.json")["nodes"] if n.get("occupancy") == occupancy)
        state = campaign / "states" / node["state_ids"][0]
        meta, start = read_json(state / "state.json"), read_poscar(state / "POSCAR")
        ids = meta["atom_ids"]
        metals = [start.positions[ids.index(m)] for m in ("a0010", "a0011")]
        vector = minimum_image(metals[1] - metals[0], start.cell)
        middle, axis = metals[0] + 0.5 * vector, vector / np.linalg.norm(vector)
        positions = start.positions.copy()
        for atom, side in (("m0010", -0.5), ("m0011", 0.5)):
            positions[ids.index(atom)] = middle + side * separation * axis + np.array([0.0, 0.0, height])
        path = self.tmp / f"pair_{name}.vasp"
        write_poscar(path, Structure(start.symbols, positions, start.cell, start.mobile, start.ids))
        config = read_json(campaign / "config.json")
        result = topology_check(state, meta, config, geometry=path, registry=self.registries[name], use_review=False)
        return result, meta, campaign

    def test_hydrogen_on_a_metal_through_the_same_mechanism(self):
        """H2 lying over the bridge, each H 2.14 A from its Pt (the M-H edges are 1.97 and 2.31 A)."""
        # the plug-in as shipped declares nothing: it waits for review
        as_shipped, _meta, _campaign = self.pair("her", 0.80, 1.9)
        self.assertEqual(as_shipped["microstate"]["status"], "outside_site_model")
        self.assertIn("molecular hydrogen", as_shipped["microstate"]["reason"])
        self.assertNotIn("formed", as_shipped)
        # with H2 declared it is the molecule, and the two bare sites are the surface left behind
        topology, meta, campaign = self.pair("her_declared", 0.80, 1.9)
        micro = topology["microstate"]
        self.assertEqual(micro["status"], "molecule_formed")
        (molecule,) = topology["formed"]
        self.assertEqual((molecule["species"], molecule["formula"]), ("H2", "H₂"))
        self.assertEqual((molecule["atoms"], molecule["sites"]), (["m0010", "m0011"], ["m0010", "m0011"]))
        self.assertEqual(micro["surface_left"]["matched_node_id"], "ref")
        lines = describe_changes(
            topology, meta, _Campaign(campaign, registry=self.registries["her_declared"]).occupancy_label
        )
        self.assertIn("H₂ (H m0010, H m0011) has formed and rests on the surface: H–H 0.800 A; nearest metal", lines[0])
        self.assertEqual(lines[1], "it is made of the atoms of two sites, m0010 and m0011: a coupling")
        self.assertEqual(lines[-1], "the surface left behind is native surface (ref), an intermediate of this campaign")
        self.assertEqual(classify({"node_id": meta["node_id"], "final_topology": topology}), ("no_bound_minimum", None))
        # held inside the lower M-H edge it is no free molecule: the reading of bound structures decides
        held, _meta, _campaign = self.pair("her_declared", 0.80, 1.5)
        self.assertEqual(held["microstate"]["status"], "outside_site_model")
        self.assertIn("molecular hydrogen", held["microstate"]["reason"])
        # two separate *H, and H2 that left, are read as before under both plug-ins
        for name in ("her", "her_declared"):
            apart, _meta, _campaign = self.pair(name, 2.77, 1.6)
            self.assertTrue(apart["valid_for_assigned_node"])
            gone, _meta, _campaign = self.pair(name, 0.75, 4.5)
            self.assertEqual(gone["microstate"]["status"], "adsorbate_released")
            self.assertEqual([(m["formula"], m["atoms"]) for m in gone["released"]], [("H₂", ["m0010", "m0011"])])


class OneSearchTests(unittest.TestCase):
    """released_fragments and formed_molecules find a molecule the same way."""

    def test_a_released_molecule_is_found_as_before(self):
        symbols = ["Pt", "O", "O", "H", "H"]
        ids = ["a0001", "a0002", "d_a0002", "x1", "x2"]
        positions = np.array([[5, 5, 5], [5, 5, 8.0], [5, 5, 9.23], [5.8, 5, 4.0 + 5], [9, 9, 9]], dtype=float)
        structure = Structure(symbols, positions, np.eye(3) * 20.0, np.ones((5, 3), dtype=bool), ids)
        distances = distance_matrix(structure)
        released = released_fragments(ids, symbols, distances, {"Pt"}, [("a0001", "a0002")], HYSTERESIS)
        self.assertEqual(released, [{"formula": "OOH", "atoms": ["a0002", "d_a0002", "x1"], "from": ["a0001"]}])
        tests = {"O2": OER.free_molecules["O2"]}
        self.assertEqual(formed_molecules(ids, symbols, distances, {"Pt"}, {1, 2, 3}, tests, HYSTERESIS), [])


if __name__ == "__main__":
    unittest.main()
