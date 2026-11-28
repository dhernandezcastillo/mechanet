"""What is read and said without changing a verdict, and the start of a bonded pair.

* The surface a plain release leaves behind is named, and ``review --discover`` can add it: the
  hydrogens of its start are matched by the atom they sit on (``discovered._hydrogens_by_host``).
* A cycle with a step without electron transfer that is uphill has no limiting potential: it is
  reported with what keeps it out (``thermo.cycle_metrics``, ``analysis.uphill_chemical_cycles``,
  ``pathways.uphill_chemical_alternative``).
* ``inspect`` and ``init`` name the site pairs just beyond the pair distance, the elements whose
  role is a rule of thumb, and the mechanism families a scope leaves out.
* ``geometry.coupled_pair_bonded`` builds the two atoms of a coupled pair at bonding distance from
  the metals of their sites; without it a project builds what it built before.

The readings of relaxed structures themselves (a release, a unit that nearly counts as a free
molecule) are tested on RuO2(110) in tests/test_free_molecules.py.
"""

import os
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import yaml

from mechanet import elements
from mechanet.analysis import uphill_chemical_cycles
from mechanet.discovered import _hydrogens_by_host, discover_text
from mechanet.fileio import read_json
from mechanet.inspector import inspect_slab, summary
from mechanet.pathways import minimum_limiting_cycle, uphill_chemical_alternative
from mechanet.plugins import default_registry
from mechanet.project import generate, init_project, validate_project
from mechanet.review import _discoverable, formed_left_lines
from mechanet.structure import Structure, distance_matrix, read_poscar
from mechanet.thermo import cycle_metrics
from mechanet.topology import doubt_lines

ROOT = Path(__file__).resolve().parents[1]
RUO2 = ROOT / "examples" / "ruo2_110"
SLAB = RUO2 / "slab" / "RuO2_110.vasp"
CELL = np.diag([8.0, 8.0, 14.0])


def structure(atoms):
    """Structure from [(id, element, (x, y, z))]."""
    ids, symbols, positions = zip(*atoms)
    return Structure(symbols, np.array(positions, dtype=float), CELL, np.ones((len(ids), 3), dtype=bool), ids)


def oh_limit(element):
    return 1.20 if element == "O" else None


class HydrogensByTheAtomTheySitOnTests(unittest.TestCase):
    """The H of an adsorbate that left stays on a neighbour, and a shared H passes on: the start of
    the surface left behind names each H after the group it is part of now."""

    HEAVY = [("a1", "Fe", (0.0, 0.0, 0.0)), ("a2", "O", (0.0, 0.0, 2.0)), ("a3", "O", (3.0, 0.0, 2.0))]

    def built(self):
        # the builder's structure: a2 is a water (its own H a4 and a new one), a3 a hydroxyl with its H a5
        return structure(
            self.HEAVY
            + [("a4", "H", (0.0, 0.0, 2.98)), ("a5", "H", (3.0, 0.0, 2.98)), ("w_a2", "H", (0.94, 0.0, 2.28))]
        )

    def relaxed(self, atoms):
        st = structure(self.HEAVY + atoms)
        meta = {"atom_ids": st.ids, "symbols": st.symbols}
        return st, meta, dict(zip(st.ids, st.positions))

    def test_a_relay_of_two_hydrogens_is_followed(self):
        # the H of the adsorbate (p_x) sits on a3, and the H a5 of a3 has passed on to a2
        relaxed, meta, position = self.relaxed(
            [("a4", "H", (0.0, 0.0, 2.98)), ("a5", "H", (0.94, 0.0, 2.28)), ("p_x", "H", (3.0, 0.0, 2.98))]
        )
        renamed = _hydrogens_by_host(self.built(), relaxed, meta, position, oh_limit)
        self.assertEqual(renamed, {"w_a2": "a5", "a5": "p_x"})

    def test_nothing_is_renamed_when_names_and_places_agree(self):
        built = self.built()
        meta = {"atom_ids": built.ids, "symbols": built.symbols}
        self.assertEqual(_hydrogens_by_host(built, built, meta, dict(zip(built.ids, built.positions)), oh_limit), {})

    def test_nothing_is_guessed(self):
        # another number of H on an atom: not the same structure
        relaxed, meta, position = self.relaxed([("a4", "H", (0.0, 0.0, 2.98)), ("a5", "H", (3.0, 0.0, 2.98))])
        self.assertEqual(_hydrogens_by_host(self.built(), relaxed, meta, position, oh_limit), {})
        # an H half-way between two oxygens belongs to neither
        between = [("a4", "H", (0.0, 0.0, 2.98)), ("a5", "H", (0.94, 0.0, 2.28)), ("p_x", "H", (1.5, 0.0, 2.0))]
        relaxed, meta, position = self.relaxed(between)
        self.assertEqual(_hydrogens_by_host(self.built(), relaxed, meta, position, oh_limit), {})


class SurfaceLeftBehindWordsTests(unittest.TestCase):
    def test_a_surface_shown_in_another_tautomer_gets_no_offer(self):
        """review --discover makes the start from the structure itself; one that has the shared H on
        its other oxygen is not written as that surface, and the offer is not made."""
        left = {"occupancy_changes": {"a0010": "OH"}, "node_id": None, "tautomer_moved": ["a0020"]}
        for status in ("adsorbate_released", "molecule_formed"):
            micro = {"status": status, "surface_left": left}
            self.assertFalse(_discoverable("no_bound_minimum", micro, []))
            lines = formed_left_lines(micro)
            self.assertIn("this structure shows it in another tautomer, so no start can be made from it", lines[1])
            self.assertNotIn("--discover", " ".join(lines))
            plain = {"status": status, "surface_left": {"occupancy_changes": {"a0010": "OH"}, "node_id": None}}
            self.assertTrue(_discoverable("no_bound_minimum", plain, []))
            self.assertIn("mechanet review --discover can add it", formed_left_lines(plain)[1])

    def test_the_text_of_discover_says_how_the_molecule_went(self):
        result = {
            "node": {
                "id": "n_x",
                "discovered_from": {"state_id": "s__v1", "released": [{"formula": "O₂"}], "taken_surface_atoms": []},
            },
            "label": "μ-OH₁₉",
            "built_for": {"label": "*OOH", "node_id": "n_y"},
            "twins": [],
            "verdict": {"kind": "no_bound_minimum", "counts_for": None, "summary": ""},
            "start_state_id": "n_x__v1",
            "caveats": "",
        }
        self.assertIn("it is the surface left behind when O₂ left", discover_text(result))
        result["node"]["discovered_from"]["taken_surface_atoms"] = ["a0019"]
        self.assertIn("when O₂ left with an atom of the surface", discover_text(result))


class DoubtWordsTests(unittest.TestCase):
    def test_a_distance_between_two_limits(self):
        topology = {
            "hysteresis_A": {"M-O": [2.2, 2.5]},
            "threshold_ambiguities": [
                {
                    "pair": ["a1", "a2"],
                    "type": "M-O",
                    "distance_A": 2.31,
                    "band_A": [2.2, 2.5],
                    "initial_A": 2.05,
                    "bonded_in_start": True,
                },
                {
                    "pair": ["a2", "a3"],
                    "type": "O-H",
                    "distance_A": 1.28,
                    "band_A": [1.2, 1.35],
                    "initial_A": 1.6,
                    "bonded_in_start": False,
                },
            ],
        }
        ids, symbols = ["a1", "a2", "a3"], ["Fe", "O", "H"]
        self.assertEqual(
            doubt_lines(topology, ids, symbols),
            [
                "Fe a1–O a2 is 2.31 A, between the two limits of a metal–O bond (2.20 and 2.50 A): counted as "
                "bonded, as in the start (2.05 A there)",
                "O a2–H a3 is 1.28 A, between the two limits of an O–H bond (1.20 and 1.35 A): counted as not "
                "bonded, as in the start (1.60 A there)",
            ],
        )
        # a record written before the limits were kept with it is still said
        old = {
            "hysteresis_A": {"M-O": [2.2, 2.5]},
            "threshold_ambiguities": [{"pair": ["a1", "a2"], "type": "M-O", "distance_A": 2.31}],
        }
        self.assertEqual(
            doubt_lines(old, ids, symbols),
            [
                "Fe a1–O a2 is 2.31 A, between the two limits of a metal–O bond (2.20 and 2.50 A): counted as in "
                "the start"
            ],
        )
        self.assertEqual(doubt_lines({}, ids, symbols), [])
        self.assertEqual(doubt_lines(None, ids, symbols), [])


class UphillChemicalStepTests(unittest.TestCase):
    """Four proton-electron steps and the release of O2 without electrons, 4.92 eV in all."""

    EDGES = [{"reservoirs": v} for v in ({"H2O": -1, "H+": 1}, {"H+": 1}, {"H2O": -1, "H+": 1}, {"H+": 1}, {"O2": 1})]
    ELECTRONS = [1, 1, 1, 1, 0]

    def metrics(self, release):
        steps = [1.00, 1.60, 1.30, 1.02 - release, release]
        return cycle_metrics(self.EDGES, steps, 1.23, self.ELECTRONS, 1.23, release="O2")

    def test_the_cycle_is_reported_with_what_keeps_it_out(self):
        m = self.metrics(0.04)
        self.assertTrue(m["potential_independent_uphill_step"])
        self.assertIsNone(m["limiting_potential_V"])
        self.assertIsNone(m["thermodynamic_overpotential_V"])
        self.assertEqual(m["uphill_chemical_steps"], [{"index": 4, "deltaG_eV": 0.04}])
        self.assertEqual(m["largest_uphill_chemical_step_eV"], 0.04)
        self.assertAlmostEqual(m["limiting_potential_of_electron_steps_V"], 1.60)
        self.assertAlmostEqual(m["overpotential_of_electron_steps_V"], 0.37)
        self.assertIsNotNone(m["Gmax_U_eV"])  # the descriptor that needs no limiting potential

    def test_a_cycle_whose_chemical_step_runs_downhill_is_recorded_as_before(self):
        m = self.metrics(-0.04)
        self.assertFalse(m["potential_independent_uphill_step"])
        self.assertAlmostEqual(m["limiting_potential_V"], 1.60)
        for key in (
            "uphill_chemical_steps",
            "largest_uphill_chemical_step_eV",
            "limiting_potential_of_electron_steps_V",
        ):
            self.assertNotIn(key, m)

    def test_the_summary_of_thermo(self):
        def row(cycle, eta, step, **extra):
            return {
                "cycle_id": cycle,
                "reaction": "oer",
                "status": "available",
                "potential_independent_uphill_step": step is not None,
                "largest_uphill_chemical_step_eV": step,
                "limiting_potential_of_electron_steps_V": None if eta is None else 1.23 + eta,
                "overpotential_of_electron_steps_V": eta,
                **extra,
            }

        rows = [
            row("c1", None, None),
            row("c2", 0.50, 0.10),
            row("c2", 0.50, 0.10),  # the same cycle at another potential
            row("c3", 0.30, 0.04),
            row("c4", 0.20, 0.02, symmetry_representative=False),
            row("c5", 0.10, 0.02, status="unresolved"),
        ]
        found = uphill_chemical_cycles(rows)
        self.assertEqual(list(found), ["oer"])
        self.assertEqual(found["oer"]["count"], 2)
        self.assertEqual([c["cycle_id"] for c in found["oer"]["cycles"]], ["c3", "c2"])
        self.assertEqual(uphill_chemical_cycles(rows[:1]), {})


class SweepTests(unittest.TestCase):
    """Two routes from A back to A: one whose worst electron step needs 1.70 V, and one that needs
    1.45 V and gives its O2 off in a step without electrons that is 0.05 eV uphill."""

    @classmethod
    def setUpClass(cls):
        cls.oer = default_registry().reaction("oer")
        water, proton = {"H2O": -1, "H+": 1}, {"H+": 1}
        steps = {
            "e1": ("A", "B", water, 1.20),
            "e2": ("B", "C", proton, 1.70),
            "e3": ("C", "D", water, 1.20),
            "e4": ("D", "A", {"H+": 1, "O2": 1}, 0.82),
            "e5": ("B", "C2", proton, 1.45),
            "e6": ("C2", "D2", water, 1.30),
            "e7": ("D2", "E2", proton, 0.92),
            "e8": ("E2", "A", {"O2": 1}, 0.05),
        }
        cls.edges = {k: {"id": k, "from": a, "to": b, "reservoirs": v} for k, (a, b, v, _dg) in steps.items()}
        cls.delta = {k: dg for k, (_a, _b, _v, dg) in steps.items()}

    def test_the_minimum_leaves_the_uphill_chemical_step_out(self):
        strict = minimum_limiting_cycle(self.edges, self.delta, self.oer)
        self.assertAlmostEqual(strict["limiting_potential_V"], 1.70)
        self.assertEqual(set(strict["edge_ids"]), {"e1", "e2", "e3", "e4"})

    def test_what_it_leaves_out_is_found(self):
        strict = minimum_limiting_cycle(self.edges, self.delta, self.oer)
        other = uphill_chemical_alternative(self.edges, self.delta, self.oer, strict)
        self.assertAlmostEqual(other["chemical_step_allowance_eV"], 0.05)
        self.assertAlmostEqual(other["limiting_potential_V"], 1.45)
        self.assertEqual(set(other["edge_ids"]), {"e1", "e5", "e6", "e7", "e8"})
        self.assertEqual(other["uphill_chemical_steps"], [{"edge_id": "e8", "deltaG_eV": 0.05}])
        # an allowance below the step changes nothing
        still = minimum_limiting_cycle(self.edges, self.delta, self.oer, chemical_allowance=0.04)
        self.assertAlmostEqual(still["limiting_potential_V"], 1.70)

    def test_nothing_is_said_when_nothing_is_left_out(self):
        delta = dict(self.delta, e8=-0.05, e7=1.02)
        strict = minimum_limiting_cycle(self.edges, delta, self.oer)
        self.assertAlmostEqual(strict["limiting_potential_V"], 1.45)
        self.assertIsNone(uphill_chemical_alternative(self.edges, delta, self.oer, strict))
        # an uphill chemical step on a route that would not be better either
        delta = dict(self.delta, e5=1.80)
        strict = minimum_limiting_cycle(self.edges, delta, self.oer)
        self.assertIsNone(uphill_chemical_alternative(self.edges, delta, self.oer, strict))


class InspectionWordsTests(unittest.TestCase):
    def test_site_pairs_just_beyond_the_pair_distance_are_named(self):
        report = inspect_slab(SLAB)
        self.assertNotIn("site_pairs_just_beyond", report)  # no pair between 3.3 and 3.8 A on this slab
        self.assertNotIn("just beyond it", summary(report))
        near = min(pair[2] for pair in report["site_pairs"])
        limit = round(near - 0.05, 2)  # a pair distance that the nearest pairs miss by 0.05 A
        short = inspect_slab(SLAB, options={"pair_max_A": limit})
        beyond = short["site_pairs_just_beyond"]
        self.assertEqual(beyond["up_to_A"], round(limit + 0.5, 3))
        self.assertEqual(beyond["pairs"][0][2], near)
        self.assertEqual(len(short["site_pairs"]) + len(beyond["pairs"]), len(report["site_pairs"]))
        text = summary(short)
        self.assertIn(
            f"just beyond it (up to {beyond['up_to_A']:g} A): {len(beyond['pairs'])} more pairs, the nearest", text
        )
        self.assertIn("scope.pair_max_distance_A in project.yaml sets it", text)

    def test_roles_that_depend_on_the_compound(self):
        roles = elements.roles_for(["La", "Ni", "O", "Mg", "Sb", "Sr"])
        found = elements.roles_by_rule_of_thumb(roles)
        self.assertEqual(sorted(found), ["La", "Mg", "Sb"])
        self.assertEqual(found["La"][:2], ("metal", "spectator"))
        self.assertEqual(found["Mg"][:2], ("spectator", "metal"))
        self.assertEqual(found["Sb"][:2], ("nonmetal", "metal"))
        # a role the user set is the user's
        given = {"La": "spectator", "Mg": "spectator"}
        self.assertEqual(
            sorted(elements.roles_by_rule_of_thumb(elements.roles_for(["La", "Mg", "O"], given), given)), []
        )
        report = inspect_slab(SLAB)
        self.assertNotIn("roles_by_rule_of_thumb", report)  # Ru and O: nothing to say
        self.assertNotIn("rule of thumb", summary(report))


@unittest.skipIf(os.environ.get("MECHANET_SKIP_SLOW"), "slow build disabled by environment")
class ProjectTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp())
        cls.env = patch.dict(os.environ, {"MECHANET_CONFIG_DIR": str(cls.tmp / "config")})
        cls.env.start()

    @classmethod
    def tearDownClass(cls):
        cls.env.stop()
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_init_names_the_families_a_scope_leaves_out(self):
        printed = []
        init_project(SLAB, self.tmp / "aem", interactive=False, scope="aem", output=printed.append)
        text = "\n".join(str(line) for line in printed)
        self.assertIn("this scope leaves out 11 of the 12 mechanism families of oer:", text)
        self.assertIn("oo_oo: OO/OO recombination (O4) hypothesis on terminal pairs", text)
        self.assertIn("lattice_vacancy: Lattice-oxygen route through M-OO next to an oxygen vacancy", text)
        self.assertIn("scope.families in project.yaml adds a family", text)
        printed.clear()
        init_project(SLAB, self.tmp / "all", interactive=False, scope="all", output=printed.append)
        self.assertNotIn("leaves out", "\n".join(str(line) for line in printed))
        # a new project builds a coupled pair at bonding distance
        project = yaml.safe_load((self.tmp / "all" / "project.yaml").read_text(encoding="utf-8"))
        self.assertIs(project["geometry"]["coupled_pair_bonded"], True)

    def pair_starts(self, campaign):
        """{state: (bond length, nearest metal of each of the two atoms)} of the coupled pairs."""
        network = read_json(campaign / "network.json")
        out = {}
        for node in network["nodes"]:
            for state in node.get("state_ids") or [] if node.get("coupling") and not node.get("computed_by") else []:
                meta = read_json(campaign / "states" / state / "state.json")
                st = read_poscar(campaign / "states" / state / "POSCAR")
                d = distance_matrix(st)
                metals = [k for k, symbol in enumerate(st.symbols) if symbol == "Ru"]
                i, j = (meta["atom_ids"].index(site) for site in node["coupling"])
                out[state] = (float(d[i, j]), [min(float(d[k, m]) for m in metals) for k in (i, j)], meta)
        return out

    def test_a_coupled_pair_at_bonding_distance(self):
        old = self.tmp / "old"
        shutil.copytree(RUO2, old)
        report = generate(old / "project.yaml", self.tmp / "old_campaign")
        pairs = report["coupled_pairs"]
        self.assertFalse(pairs["bonded"])
        before = self.pair_starts(self.tmp / "old_campaign")
        self.assertEqual(pairs["starts"], len(before))
        # as up to now: a pair centred between its sites and lifted can start an atom beyond 2.35 A
        far = sorted(state for state, (_bond, near, _meta) in before.items() if max(near) > 2.35)
        self.assertEqual(pairs["starts_with_an_atom_off_its_metals"], far)
        self.assertTrue(far)
        self.assertTrue(all("coupled_pair_bonded" not in meta["variant"] for _b, _n, meta in before.values()))

        new = self.tmp / "new"
        shutil.copytree(RUO2, new)
        data = yaml.safe_load((new / "project.yaml").read_text(encoding="utf-8"))
        data.setdefault("geometry", {})["coupled_pair_bonded"] = True
        (new / "project.yaml").write_text(yaml.safe_dump(data, sort_keys=False), encoding="utf-8")
        report = generate(new / "project.yaml", self.tmp / "new_campaign")
        pairs = report["coupled_pairs"]
        self.assertTrue(pairs["bonded"])
        self.assertEqual(pairs["starts_with_an_atom_off_its_metals"], [])
        after = self.pair_starts(self.tmp / "new_campaign")
        self.assertEqual(sorted(after), sorted(before))  # the same intermediates, the same number of starts
        target = elements.covalent_radius("Ru") + elements.covalent_radius("O")
        for state, (bond, near, meta) in after.items():
            self.assertAlmostEqual(bond, 1.45, places=6, msg=state)
            for distance in near:
                self.assertAlmostEqual(distance, target, delta=0.05, msg=state)
                self.assertGreaterEqual(distance, 1.65)
            self.assertAlmostEqual(near[0], near[1], delta=0.02, msg=state)  # two like atoms are placed alike
            self.assertIs(meta["variant"]["coupled_pair_bonded"], True)
            self.assertIn(
                "each atom is placed at bonding distance from a metal of its own site", " ".join(meta["notes"])
            )
        # nothing but the pairs is built differently
        for campaign in ("old_campaign", "new_campaign"):
            network = read_json(self.tmp / campaign / "network.json")
            self.assertEqual(len(network["nodes"]), len(read_json(self.tmp / "old_campaign" / "network.json")["nodes"]))
        old_network = read_json(self.tmp / "old_campaign" / "network.json")
        others = [s for n in old_network["nodes"] if not n.get("coupling") for s in n.get("state_ids") or []]
        for state in others:
            a = (self.tmp / "old_campaign" / "states" / state / "POSCAR").read_bytes()
            b = (self.tmp / "new_campaign" / "states" / state / "POSCAR").read_bytes()
            self.assertEqual(a, b, state)

    def test_the_setting_is_checked(self):
        data = yaml.safe_load((RUO2 / "project.yaml").read_text(encoding="utf-8"))
        wrong = {**data, "geometry": {**(data.get("geometry") or {}), "coupled_pair_bonded": "yes"}}
        self.assertIn("geometry.coupled_pair_bonded must be true or false (or null)", validate_project(wrong))
        for value in (True, False, None):
            right = {**data, "geometry": {**(data.get("geometry") or {}), "coupled_pair_bonded": value}}
            self.assertNotIn("coupled_pair_bonded", " ".join(validate_project(right)))

    def test_the_setting_takes_no_start_away(self):
        """With a larger minimum O-O distance every placement at bonding distance of one pair clashes
        with a neighbour: the pair is then built lifted, as without the setting, and said."""
        starts = {}
        for name, bonded in (("crowded", False), ("crowded_bonded", True)):
            project = self.tmp / name
            shutil.copytree(ROOT / "examples" / "iro2_110", project)
            data = yaml.safe_load((project / "project.yaml").read_text(encoding="utf-8"))
            geometry = data.setdefault("geometry", {})
            geometry["clash_floors_A"] = {"O-O": 2.5}
            if bonded:
                geometry["coupled_pair_bonded"] = True
            (project / "project.yaml").write_text(yaml.safe_dump(data, sort_keys=False), encoding="utf-8")
            report = generate(project / "project.yaml", self.tmp / f"{name}_campaign")
            network = read_json(self.tmp / f"{name}_campaign" / "network.json")
            starts[name] = {n["id"]: len(n.get("state_ids") or []) for n in network["nodes"] if n.get("coupling")}
            if bonded:
                lifted = report["coupled_pairs"]["built_lifted_for_want_of_a_bonded_start"]
        self.assertTrue(any(starts["crowded"].values()))
        # every pair that has a start without the setting has one with it
        for node, count in starts["crowded"].items():
            self.assertEqual(bool(starts["crowded_bonded"][node]), bool(count), node)
        self.assertTrue(lifted)
        for node in lifted:
            state = self.tmp / "crowded_bonded_campaign" / "states" / f"{node}__v1"
            meta = read_json(state / "state.json")
            self.assertNotIn("coupled_pair_bonded", meta["variant"])  # it says how it was placed
            same = self.tmp / "crowded_campaign" / "states" / f"{node}__v1" / "POSCAR"
            self.assertEqual((state / "POSCAR").read_bytes(), same.read_bytes())


class RankingWordsTests(unittest.TestCase):
    def test_what_the_minimum_leaves_out_is_said(self):
        from mechanet.pathways import _text

        summary_ = {
            "cycles_found": 4,
            "max_length": 6,
            "max_sites": 2,
            "curated_cycles_recovered": 2,
            "curated_cycles_total": 2,
            "discovered_cycles": 2,
            "discovered_symmetry_unique": 2,
            "new_edges": 1,
            "curated_not_recovered": [],
            "truncated": False,
        }
        best = {
            "limiting_potential_V": 1.7,
            "thermodynamic_overpotential_V": 0.47,
            "cycle_id": "c1",
            "edge_ids": ["e1", "e2", "e3", "e4"],
            "curated": True,
        }
        info = {
            "sweep": "exact",
            "steps": 8,
            "steps_with_energies": 8,
            "cycles_with_uphill_chemical_step": 1,
            "with_an_uphill_chemical_step": {
                "chemical_step_allowance_eV": 0.05,
                "limiting_potential_V": 1.45,
                "thermodynamic_overpotential_V": 0.22,
                "cycle_id": "c2",
                "uphill_chemical_steps": [{"edge_id": "e8", "deltaG_eV": 0.05}],
            },
        }
        ranking = {
            "analysis_level": "electronic",
            "scale": "RHE",
            "reactions": {"oer": info},
            "global_minimum_limiting_potential": {"oer": best},
            "best_by_Gmax": {},
        }
        text = _text({"summary": summary_, "ranking": ranking, "files": []})
        self.assertIn("Allowing such steps up to +0.050 eV, c2 would reach 1.450 V (eta_TD 0.220 V)", text)
        self.assertIn("(e8 +0.050 eV)", text)
        self.assertIn("1 of the ranked cycles has such a step and no limiting potential", text)
        # with steps against the reaction's direction it is not searched, and that is said
        ranking["reactions"]["oer"] = {
            "sweep": "exact",
            "steps": 8,
            "steps_with_energies": 8,
            "uphill_chemical_steps_not_searched": True,
        }
        text = _text({"summary": summary_, "ranking": ranking, "files": []})
        self.assertIn("what that leaves out was not searched", text)
        self.assertNotIn("Allowing such steps", text)


if __name__ == "__main__":
    unittest.main()
