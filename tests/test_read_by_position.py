"""Reading a reactive site by the atom that sits on it.

The checks follow every atom by its name: the atom called after a site is that site's atom
wherever it went. When atoms change places the names no longer say where the atoms are. The
outer O of M-OO next to an oxygen vacancy drops into the vacancy: the structure is M=O with the
lattice O in place, an intermediate of the campaign, with the lattice site held by an atom
called ``d_<site>``. A lattice O leaves its place and bonds to an adsorbed O: M-OO next to a
vacancy, the isomer by which the lattice-oxygen mechanism is told from the adsorbate mechanism.
An adsorbate moves to the next metal. By names all three wait for a decision.

When the reading by names fails and nothing left the surface, the sites are read once more with
each one given to the atom that sits on it (``topology._names_by_position``): the atom bonded to
every metal of the site and to no other. The result stands only if it accounts for every atom
and every metal contact. It is said wherever it is used, and ``topology.read_by_position: false``
switches it off.

Constructed structures on RuO2(110): open Ru sites m0038 and m0046, bridging O a0016 and a0019.
They show what the checks do, not what a relaxation gives.
"""

import contextlib
import io
import os
import shutil
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))

from support import FAKE_VASP, FINAL_PROTOCOL, POMASS, write_potcars  # noqa: E402

from mechanet.adsorbates import binds_through_hydrogen, extra_elements  # noqa: E402
from mechanet.analysis import collect  # noqa: E402
from mechanet.builder import Builder  # noqa: E402
from mechanet.cli import main  # noqa: E402
from mechanet.discovered import discover  # noqa: E402
from mechanet.fileio import file_hash, read_json, write_json  # noqa: E402
from mechanet.magnetism import MomentTracker  # noqa: E402
from mechanet.plugins import default_registry  # noqa: E402
from mechanet.prescreen import new_intermediate  # noqa: E402
from mechanet.project import generate, load_project, resolve_config, validate_project  # noqa: E402
from mechanet.review import (  # noqa: E402
    _Campaign,
    classify,
    decide,
    describe_changes,
    review_report,
    review_text,
)
from mechanet.runner import prepare, run_state  # noqa: E402
from mechanet.structure import Structure, distance_matrix, minimum_image, read_poscar, write_poscar  # noqa: E402
from mechanet.surfaces import found_positions, structures_of  # noqa: E402
from mechanet.topology import (  # noqa: E402
    DEFAULT_HYSTERESIS,
    _contacts_by_position,
    _names_by_position,
    _site_metals,
    names_as_read,
    position_lines,
    topology_check,
)

RUO2 = Path(__file__).resolve().parents[1] / "examples" / "ruo2_110"


class RuleTests(unittest.TestCase):
    """The rule on its own. Three Ru in a row, 3 A apart: a bridging O site between the first two,
    an open site on the first and on the third; an O of the slab below the bridge that is no site."""

    RU = [("a0001", "Ru", (5.0, 5.0, 5.0)), ("a0002", "Ru", (8.0, 5.0, 5.0)), ("a0003", "Ru", (11.0, 5.0, 5.0))]
    BELOW = ("a0009", "O", (6.5, 5.0, 3.7))
    BRIDGE, TOP1, TOP3 = (6.5, 5.0, 6.3), (5.0, 5.0, 7.0), (11.0, 5.0, 7.0)
    CONTEXT = {
        "native": {"a0004": "O", "m0001": "empty", "m0003": "empty"},
        "site_metals": {
            "a0004": frozenset({"a0001", "a0002"}),
            "m0001": frozenset({"a0001"}),
            "m0003": frozenset({"a0003"}),
        },
        "site_positions": {"a0004": list(BRIDGE), "m0001": list(TOP1), "m0003": list(TOP3)},
    }

    def structure(self, atoms, below=None):
        atoms = [*self.RU, below or self.BELOW, *atoms]
        n = len(atoms)
        return Structure(
            [a[1] for a in atoms], [a[2] for a in atoms], 20.0 * np.eye(3), np.ones((n, 3), bool), [a[0] for a in atoms]
        )

    def names(self, atoms, context=None, below=None, start=None):
        """``below``: where the O of the slab that is no site lies now; ``start``: where it lay in
        the start structure (the same atoms otherwise), for the distances of the start."""
        st = self.structure(atoms, below)
        registry = default_registry()
        adsorbates = registry.adsorbates.values()
        return _names_by_position(
            st,
            st.ids,
            distance_matrix(st),
            {"Ru"},
            context or self.CONTEXT,
            DEFAULT_HYSTERESIS,
            registry,
            extra_elements(adsorbates),
            binds_through_hydrogen(adsorbates),
            None if start is None else distance_matrix(self.structure(atoms, start)),
        )

    def renamed(self, atoms, context=None, **slab):
        found = self.names(atoms, context, **slab)
        return None if found is None else found[0]

    def test_atoms_that_sit_where_their_names_say_keep_them(self):
        self.assertIsNone(self.names([("a0004", "O", self.BRIDGE), ("m0001", "O", self.TOP1)]))
        # tilted, but within the upper limit of its metal: still on its site
        self.assertIsNone(self.names([("a0004", "O", self.BRIDGE), ("m0001", "O", (5.9, 5.0, 7.1))]))
        # an added atom that is on no site changes nothing either
        self.assertIsNone(
            self.names([("a0004", "O", self.BRIDGE), ("m0001", "O", self.TOP1), ("d_m0001", "O", (5, 5, 8.3))])
        )

    def test_a_free_site_goes_to_the_one_atom_that_sits_on_it(self):
        # the bridge site has no atom of its own; the outer O of the OO on m0001 sits there
        self.assertEqual(self.renamed([("m0001", "O", self.TOP1), ("d_m0001", "O", self.BRIDGE)]), {"a0004": "d_m0001"})
        # an adsorbate that moved to the open site on the third Ru
        self.assertEqual(self.renamed([("a0004", "O", self.BRIDGE), ("m0001", "O", self.TOP3)]), {"m0003": "m0001"})
        # two atoms exchanged places
        self.assertEqual(
            self.renamed([("a0004", "O", self.TOP1), ("m0001", "O", self.BRIDGE)]),
            {"a0004": "m0001", "m0001": "a0004"},
        )

    def test_an_atom_that_left_its_site_for_no_other_is_renamed(self):
        # the bridging O went up and bonded to the adsorbed O: no site's atom any more
        found, names = self.names([("a0004", "O", (5.0, 5.0, 8.3)), ("m0001", "O", self.TOP1)])
        self.assertEqual(found, {"x_a0004": "a0004"})
        self.assertEqual(names[-2:], ["x_a0004", "m0001"])
        self.assertEqual(
            names_as_read(["a0001", "a0004", "m0001"], {"read_by_position": found}), ["a0001", "x_a0004", "m0001"]
        )
        self.assertEqual(names_as_read(["a0004"], {}), ["a0004"])
        self.assertEqual(names_as_read(["a0004"], None), ["a0004"])

    def test_an_atom_of_the_slab_that_is_no_site_is_never_taken(self):
        # the O below the bridge is bound to the same two Ru; the free bridge site stays free
        self.assertIsNone(self.names([("m0001", "O", self.TOP1)]))

    def test_an_atom_of_the_slab_that_moved_onto_a_free_site_stops_the_reading(self):
        # the bridge site is free and the outer O of the OO on the first Ru went to the third Ru:
        # read by position as long as the slab is as it was
        atoms = [("m0001", "O", self.TOP1), ("d_m0001", "O", self.TOP3)]
        self.assertEqual(self.renamed(atoms, start=self.BELOW), {"m0003": "d_m0001"})
        # the O of the slab came up into the bridge position: the site is not empty, and the atom on
        # it is none the sites describe. Told by where it lies ...
        up = ("a0009", "O", self.BRIDGE)
        self.assertIsNone(self.names(atoms, below=up, start=self.BELOW))
        self.assertIsNone(self.names(atoms, below=up))
        # ... and, without the positions of the sites, by the metals it was bonded to in the start
        elsewhere = ("a0009", "O", (11.0, 5.0, 3.0))  # under the third Ru
        blind = {**self.CONTEXT, "site_positions": {}}
        self.assertIsNone(self.names(atoms, blind, below=up, start=elsewhere))
        # it lies near the bridge, bonded to one Ru only: on no site, and the reading goes on
        aside = ("a0009", "O", (4.4, 5.0, 6.8))
        self.assertEqual(self.renamed(atoms, below=aside, start=self.BELOW), {"m0003": "d_m0001"})

    def test_an_atom_that_leans_onto_one_of_its_metals_keeps_its_site(self):
        # the bridging O off its second Ru and still on the first, which carries a ligand of its own:
        # it sits on the metals of the open site, whose atom is in place, so it has not moved there
        leaning = ("a0004", "O", (4.0, 5.0, 6.7))
        self.assertIsNone(self.names([leaning, ("m0001", "O", (5.9, 5.0, 6.75))]))
        # with the open site free it is the atom of that site: it left the bridge for the Ru
        self.assertEqual(self.renamed([leaning]), {"m0001": "a0004"})

    def test_nothing_is_decided_on_a_distance_between_the_two_limits(self):
        # 0.33 A off the centre of the bridge: 1.75 A from one Ru and 2.25 A from the other
        self.assertIsNone(self.names([("m0001", "O", self.TOP1), ("d_m0001", "O", (6.17, 5.0, 6.3))]))
        # bonded to both Ru of the bridge and to nothing else, clearly: taken
        self.assertEqual(
            self.renamed([("m0001", "O", self.TOP1), ("d_m0001", "O", (6.6, 5.0, 6.3))]), {"a0004": "d_m0001"}
        )

    def test_two_atoms_on_one_site_are_not_told_apart(self):
        atoms = [("m0001", "O", self.TOP1), ("d_m0001", "O", (6.5, 4.4, 6.25)), ("d_m0003", "O", (6.5, 5.6, 6.25))]
        self.assertIsNone(self.names(atoms))

    def test_two_sites_on_the_same_metals_are_told_apart_by_where_they_lie(self):
        # a second bridging site on the same two Ru, on the other side of their line
        other = (6.5, 5.0, 3.7)
        context = {
            "native": {**self.CONTEXT["native"], "a0009": "O"},
            "site_metals": {**self.CONTEXT["site_metals"], "a0009": frozenset({"a0001", "a0002"})},
            "site_positions": {**self.CONTEXT["site_positions"], "a0009": list(other)},
        }
        st = [("m0001", "O", self.TOP1), ("d_m0001", "O", self.BRIDGE)]
        # both bridge sites are free (BELOW of the class is the atom of the second one here: remove it)
        base, self.BELOW = self.BELOW, ("a0010", "O", (15.0, 15.0, 5.0))
        try:
            self.assertEqual(self.renamed(st, context), {"a0004": "d_m0001"})
            self.assertEqual(self.renamed([st[0], ("d_m0001", "O", other)], context), {"a0009": "d_m0001"})
            # without the positions of the sites nothing is decided
            self.assertIsNone(self.renamed(st, {**context, "site_positions": {}}))
        finally:
            self.BELOW = base

    def test_without_the_metals_of_the_sites_nothing_is_read_by_position(self):
        atoms = [("m0001", "O", self.TOP1), ("d_m0001", "O", self.BRIDGE)]
        self.assertIsNone(self.names(atoms, {"native": self.CONTEXT["native"]}))
        self.assertIsNone(self.names(atoms, {**self.CONTEXT, "site_metals": None}))

    def test_contacts_the_sites_do_not_account_for(self):
        def contacts(atoms, names, region=(), start=False):
            """``region``: atoms of the slab that belong to the frequency region too; ``start``: the
            distances of the start structure are known (the slab as it is here)."""
            st = self.structure(atoms)
            registry = default_registry()
            adsorbates = registry.adsorbates.values()
            every = [*st.ids[:4], *names]
            active = set(range(4, len(st))) | {st.ids.index(name) for name in region}
            return _contacts_by_position(
                every,
                st.ids,
                st.symbols,
                distance_matrix(st),
                {"Ru"},
                self.CONTEXT["site_metals"],
                active,
                DEFAULT_HYSTERESIS,
                extra_elements(adsorbates),
                binds_through_hydrogen(adsorbates),
                distance_matrix(st) if start else None,
            )

        atoms = [("m0001", "O", self.TOP1), ("d_m0001", "O", self.BRIDGE)]
        self.assertEqual(contacts(atoms, ["m0001", "a0004"]), ([], []))
        # named by where they were built, the same atoms have two contacts no site accounts for
        self.assertEqual(contacts(atoms, ["m0001", "d_m0001"]), ([], [("a0001", "d_m0001"), ("a0002", "d_m0001")]))
        # the atom of a site off one of its metals
        self.assertEqual(contacts([("a0004", "O", (5.4, 5.0, 6.9))], ["a0004"]), ([("a0002", "a0004")], []))
        # A frequency region wider than the sites: the O of the slab below the bridge is bonded to two
        # Ru and is no site. It changed no place, so it is held to the metals of the start, and the
        # sites need not account for it.
        self.assertEqual(contacts(atoms, ["m0001", "a0004"], region=["a0009"], start=True), ([], []))
        self.assertEqual(
            contacts(atoms, ["m0001", "a0004"], region=["a0009"]), ([], [("a0001", "a0009"), ("a0002", "a0009")])
        )

    def test_a_metal_listed_for_a_site_farther_than_a_bond_is_not_one_of_the_site(self):
        # sites.json lists the metals near a site out to the distance the sites were found with: for
        # the bridge a third Ru at 3.41 A. The open sites are their metal, with or without a distance.
        context = {
            "site_neighbors": {
                "a0004": {"a0001": 1.98, "a0002": 1.98, "a0003": 3.41},
                "m0001": {"a0001": 1.75},
                "m0003": {"a0003": None},
            },
            "site_elements": {"a0004": "O", "m0001": None, "m0003": None},
        }
        symbol_of = {"a0001": "Ru", "a0002": "Ru", "a0003": "Ru"}
        args = (symbol_of, {"Ru"}, DEFAULT_HYSTERESIS, frozenset(), False)
        self.assertEqual(_site_metals(context, *args), self.CONTEXT["site_metals"])
        # a chloride ligand has a longer bond: a metal at 2.7 A is one of its site, one at 2.8 A is not
        chloride = {"site_neighbors": {"a0004": {"a0001": 2.7, "a0002": 2.8}}, "site_elements": {"a0004": "Cl"}}
        self.assertEqual(_site_metals(chloride, *args), {"a0004": frozenset({"a0001"})})
        # a ligand farther from every metal than a bond in a start, or no record: nothing by position
        loose = {**context, "site_neighbors": {**context["site_neighbors"], "a0004": {"a0001": 2.6}}}
        self.assertIsNone(_site_metals(loose, *args))
        self.assertIsNone(_site_metals({"native": {}}, *args))
        self.assertIsNone(_site_metals({"site_neighbors": None}, *args))

    def test_the_sentence(self):
        ids, symbols = ["a0001", "m0038", "d_m0038", "a0019"], ["Ru", "O", "O", "O"]
        self.assertEqual(position_lines({}, ids, symbols), [])
        self.assertEqual(position_lines(None, ids, symbols), [])
        self.assertEqual(
            position_lines({"read_by_position": {"a0019": "d_m0038"}}, ids, symbols),
            ["read by where the atoms are, not by their names: O d_m0038 sits on the site a0019"],
        )
        self.assertEqual(
            position_lines({"read_by_position": {"x_a0019": "a0019", "m0046": "m0038"}}, ids, symbols),
            [
                "read by where the atoms are, not by their names: O m0038 sits on the site m0046; "
                "O a0019 has left its site"
            ],
        )
        self.assertEqual(
            position_lines({"read_by_position": {"d_m0038": "a0019"}}, ids[:2] + ["a0019"], symbols[:3]),
            [
                "read by where the atoms are, not by their names: O a0019 has left its site and is the outer "
                "atom on m0038"
            ],
        )

    def test_the_switch_is_checked(self):
        data = yaml.safe_load((RUO2 / "project.yaml").read_text())
        self.assertEqual(validate_project(data), [])
        for value in (True, False, None):
            self.assertEqual(validate_project({**data, "topology": {"read_by_position": value}}), [])
        self.assertIn(
            "topology.read_by_position must be true or false (or null)",
            validate_project({**data, "topology": {"read_by_position": "no"}}),
        )


def _kinds(changes):
    return sorted((site[0], state) for site, state in changes.items())


class _Rutile:
    """A campaign of the RuO2(110) example and what the constructed structures need from it."""

    def __init__(self, campaign):
        self.campaign = Path(campaign)
        self.config = read_json(self.campaign / "config.json")
        self.network = read_json(self.campaign / "network.json")
        self.nodes = {n["id"]: n for n in self.network["nodes"]}
        self.sites = {s["id"]: s for s in read_json(self.campaign / "sites.json")["sites"]}
        self.native = {k: s["native"] for k, s in self.sites.items()}
        self.cell = read_poscar(self.campaign / "inputs" / "seed.vasp").cell

    def changes(self, node_id):
        node = self.nodes[node_id]
        return {k: v for k, v in (node.get("occupancy") or {}).items() if v != self.native[k]}

    def computed(self, pattern):
        """(node, {part: site}) of the computed intermediate whose changes are ``pattern`` by kind of
        site (m: an open metal site, a: a lattice O): {"m": "OO", "a": "empty"}."""
        for node in self.network["nodes"]:
            if node.get("computed_by") or not node.get("state_ids") or node.get("coupling"):
                continue
            own = self.changes(node["id"])
            if _kinds(own) != _kinds(pattern):
                continue
            return node, {
                part: next(s for s, v in own.items() if s[0] == part[0] and v == state)
                for part, state in pattern.items()
            }
        raise AssertionError(f"no computed intermediate {pattern}")

    def place(self, site):
        return np.asarray(self.sites[site]["position_A"], dtype=float)

    def next_to(self, site, kind):
        here = self.place(site)
        others = [s for s in self.sites if s != site and s[0] == kind]
        return min(others, key=lambda s: float(np.linalg.norm(minimum_image(self.place(s) - here, self.cell))))

    def metal(self, site):
        return self.sites[site]["metal_neighbors"][0]["id"]

    def state(self, node):
        state = self.campaign / "states" / node["state_ids"][0]
        return state, read_json(state / "state.json")


@unittest.skipIf(os.environ.get("MECHANET_SKIP_SLOW"), "slow build disabled by environment")
class ConstructedTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp())
        cls.env = patch.dict(os.environ, {"MECHANET_CONFIG_DIR": str(cls.tmp / "config")})
        cls.env.start()
        project = cls.tmp / "p"
        shutil.copytree(RUO2, project)
        data = yaml.safe_load((project / "project.yaml").read_text())
        cls.campaigns = {}
        for name, families in (("aem", ["aem"]), ("lattice", ["aem", "lattice_vacancy", "lattice_hop"])):
            data["scope"]["families"] = families
            (project / "project.yaml").write_text(yaml.safe_dump(data, sort_keys=False))
            generate(project / "project.yaml", cls.tmp / name)
            cls.campaigns[name] = _Rutile(cls.tmp / name)

    @classmethod
    def tearDownClass(cls):
        cls.env.stop()
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def read(self, camp, node, move, config=None, use_review=False, region=()):
        """The verdict on the first start of ``node`` after ``move(positions, index, structure)``.
        ``region``: atoms of the slab that belong to the frequency region besides those of the state."""
        state, meta = camp.state(node)
        start = read_poscar(state / "POSCAR")
        positions = start.positions.copy()
        move(positions, {aid: k for k, aid in enumerate(meta["atom_ids"])}, start)
        path = self.tmp / "moved.vasp"
        write_poscar(path, Structure(start.symbols, positions, start.cell, start.mobile, start.ids))
        if region:
            flags = [[True] * 3 if aid in region else f for aid, f in zip(meta["atom_ids"], meta["frequency_mobile"])]
            meta = {**meta, "frequency_mobile": flags}
        topology = topology_check(state, meta, config or camp.config, geometry=path, use_review=use_review)
        return topology, meta

    @staticmethod
    def slab_oxygen(camp, meta, start, metals):
        """An O of the slab that is no reactive site, bonded to one of ``metals`` (names)."""
        ids = meta["atom_ids"]
        d = distance_matrix(start)
        return next(
            aid
            for k, (aid, symbol) in enumerate(zip(ids, meta["symbols"]))
            if symbol == "O"
            and aid not in camp.sites
            and aid[0] == "a"
            and aid[1:].isdigit()
            and min(d[k, ids.index(metal)] for metal in metals) < 2.3
        )

    def test_the_outer_o_of_oo_drops_into_the_vacancy_next_to_it(self):
        camp = self.campaigns["lattice"]
        node, part = camp.computed({"m": "OO", "a": "empty"})
        m, a = part["m"], part["a"]

        def drop(p, i, st):
            p[i["d_" + m]] = camp.place(a)

        topology, meta = self.read(camp, node, drop)
        micro = topology["microstate"]
        self.assertEqual(topology["status"], "reassigned_to_existing_node")
        self.assertEqual(micro["read_by_position"], {a: "d_" + m})
        self.assertEqual(micro["occupancy_changes"], {m: "O"})
        # M=O with the lattice O in place: it counts for that intermediate
        self.assertEqual(_kinds(camp.changes(topology["assigned_node_id"])), [("m", "O")])
        self.assertFalse(topology["valid_for_assigned_node"])
        self.assertEqual(micro["read_by_names"]["status"], "metal_attachment_changed")
        self.assertEqual(micro["read_by_names"]["sites"]["status"], "outside_site_model")
        lines = describe_changes(topology, meta, _Campaign(camp.campaign).occupancy_label)
        self.assertIn(f"read by where the atoms are, not by their names: O d_{m} sits on the site {a}", lines)
        self.assertIn(f"the O d_{m}–O {m} bond broke", lines)
        row = {
            "node_id": node["id"],
            "final_valid": True,
            "final_assigned_node_id": topology["assigned_node_id"],
            "final_topology": topology,
        }
        self.assertEqual(classify(row), ("reassigned", topology["assigned_node_id"]))

        # switched off, the structure waits for a decision as before
        off = {**camp.config, "topology": {**camp.config.get("topology", {}), "read_by_position": False}}
        topology, _ = self.read(camp, node, drop, config=off)
        self.assertEqual(topology["status"], "changed_connectivity_needs_review")
        self.assertEqual(topology["microstate"]["status"], "metal_attachment_changed")
        self.assertNotIn("read_by_position", topology["microstate"])
        # null is the default: on
        default = {**camp.config, "topology": {**camp.config.get("topology", {}), "read_by_position": None}}
        self.assertEqual(self.read(camp, node, drop, config=default)[0]["status"], "reassigned_to_existing_node")

        # 0.33 A off the centre of the site, one of its metals lies between the two limits: not decided
        def off_centre(p, i, st):
            metals = [i[x["id"]] for x in camp.sites[a]["metal_neighbors"]]
            axis = minimum_image(p[metals[1]] - p[metals[0]], st.cell)
            p[i["d_" + m]] = camp.place(a) + 0.33 * axis / np.linalg.norm(axis)

        topology, _ = self.read(camp, node, off_centre)
        self.assertEqual(topology["microstate"]["status"], "metal_attachment_changed")
        self.assertNotIn("read_by_position", topology["microstate"])

    def test_two_atoms_that_exchange_places_leave_the_intermediate_what_it_was(self):
        camp = self.campaigns["aem"]
        node, part = camp.computed({"m": "O"})
        m = part["m"]
        a = camp.next_to(m, "a")

        def swap(p, i, st):
            p[i[m]], p[i[a]] = p[i[a]].copy(), p[i[m]].copy()

        topology, meta = self.read(camp, node, swap)
        self.assertEqual(topology["status"], "same_occupancy_read_by_position")
        self.assertTrue(topology["valid_for_assigned_node"])
        self.assertEqual(topology["assigned_node_id"], node["id"])
        self.assertEqual(topology["microstate"]["read_by_position"], {a: m, m: a})
        self.assertEqual(
            names_as_read(meta["atom_ids"], topology["microstate"]).count(m), 1, "every name is still used once"
        )
        self.assertEqual(
            classify({"node_id": node["id"], "final_valid": True, "final_topology": topology})[0], "accepted"
        )

    def test_an_adsorbate_that_moves_to_the_next_metal(self):
        camp = self.campaigns["aem"]
        for state in ("O", "OH"):
            with self.subTest(adsorbate=state):
                node, part = camp.computed({"m": state})
                m = part["m"]
                m2 = camp.next_to(m, "m")

                def hop(p, i, st, m=m, m2=m2):
                    shift = camp.place(m2) - p[i[m]]
                    for name, k in i.items():
                        if name == m or name.endswith("_" + m):
                            p[k] = p[k] + shift

                topology, _ = self.read(camp, node, hop)
                micro = topology["microstate"]
                # the two open sites are images of each other: the same intermediate
                self.assertEqual(topology["status"], "same_occupancy_read_by_position")
                self.assertTrue(topology["valid_for_assigned_node"])
                self.assertEqual(micro["read_by_position"], {m2: m})
                self.assertEqual(micro["occupancy_changes"], {m2: state})
                self.assertEqual(micro["matched_node_id"] != node["id"], True)

    def test_a_lattice_o_that_joins_the_adsorbate(self):
        def join(camp):
            node, part = camp.computed({"m": "O"})
            m = part["m"]
            a = camp.next_to(m, "a")

            def move(p, i, st):
                p[i[a]] = p[i[m]] + np.array([0.0, 0.0, 1.30])

            return (*self.read(camp, node, move), m, a)

        # with the lattice route in the campaign: M-OO next to a vacancy, the energy counts there
        camp = self.campaigns["lattice"]
        topology, meta, m, a = join(camp)
        self.assertEqual(topology["status"], "reassigned_to_existing_node")
        # the atom that joined the adsorbate carries the name the builder gives the outer O there
        self.assertEqual(topology["microstate"]["read_by_position"], {"d_" + m: a})
        self.assertIn("d_" + m, names_as_read(meta["atom_ids"], topology["microstate"]))
        self.assertEqual(topology["microstate"]["occupancy_changes"], {a: "empty", m: "OO"})
        self.assertEqual(_kinds(camp.changes(topology["assigned_node_id"])), [("a", "empty"), ("m", "OO")])
        lines = describe_changes(topology, meta, _Campaign(camp.campaign).occupancy_label)
        said = f"read by where the atoms are, not by their names: O {a} has left its site and is the outer atom on {m}"
        self.assertIn(said, lines)
        # without it: an intermediate the campaign does not list, which review --discover can add
        camp = self.campaigns["aem"]
        topology, meta, m, a = join(camp)
        self.assertEqual(topology["status"], "changed_connectivity_needs_review")
        self.assertEqual(topology["microstate"]["status"], "unlisted_microstate")
        self.assertEqual(topology["microstate"]["occupancy_changes"], {a: "empty", m: "OO"})
        self.assertEqual(new_intermediate(topology), f"{a}: empty, {m}: OO")
        lines = describe_changes(topology, meta, _Campaign(camp.campaign).occupancy_label)
        self.assertIn("which is not an intermediate of this campaign", lines[-1])

    def test_a_lattice_o_on_its_neighbour_that_drops_back(self):
        camp = self.campaigns["lattice"]
        node, part = camp.computed({"a1": "empty", "a2": "OO"})
        empty, host = part["a1"], part["a2"]

        def back(p, i, st):
            p[i["d_" + host]] = camp.place(empty)

        topology, _ = self.read(camp, node, back)
        self.assertEqual(topology["status"], "reassigned_to_existing_node")
        self.assertEqual(topology["assigned_node_id"], "ref")
        self.assertEqual(topology["microstate"]["read_by_position"], {empty: "d_" + host})

    def test_an_o_of_the_slab_that_fills_the_place_stops_the_reading(self):
        """A lattice O leaves its site for the adsorbed O, and an O of the slab that is no site moves
        into the place it left: the site is not empty, and the slab has a vacancy where that O was."""
        camp = self.campaigns["lattice"]
        node, part = camp.computed({"m": "O"})
        m = part["m"]
        a = camp.next_to(m, "a")
        state, meta = camp.state(node)
        below = self.slab_oxygen(
            camp, meta, read_poscar(state / "POSCAR"), [x["id"] for x in camp.sites[a]["metal_neighbors"]]
        )

        def join(p, i, st):
            p[i[a]] = p[i[m]] + np.array([0.0, 0.0, 1.30])

        def join_and_fill(p, i, st):
            join(p, i, st)
            p[i[below]] = camp.place(a)

        self.assertEqual(self.read(camp, node, join)[0]["status"], "reassigned_to_existing_node")
        topology, _ = self.read(camp, node, join_and_fill)
        self.assertEqual(topology["status"], "changed_connectivity_needs_review")
        # the sites are not read by position, and the change of the slab is what the structure waits for
        self.assertEqual(topology["microstate"]["status"], "slab_contacts_changed")
        self.assertEqual(topology["microstate"]["sites_read"]["status"], "metal_attachment_changed")
        self.assertNotIn("read_by_position", topology["microstate"])
        # without the check on the slab it waits all the same: the reading by position stops by itself
        off = {**camp.config, "topology": {**camp.config.get("topology", {}), "follow_slab": False}}
        topology, _ = self.read(camp, node, join_and_fill, config=off)
        self.assertEqual(topology["microstate"]["status"], "metal_attachment_changed")
        self.assertNotIn("read_by_position", topology["microstate"])

    def test_a_frequency_region_wider_than_the_sites(self):
        """An O of the slab in the frequency region is bonded to metals and is no site: it did not
        move, so it does not stand in the way of the reading."""
        camp = self.campaigns["aem"]
        node, part = camp.computed({"m": "O"})
        m = part["m"]
        m2 = camp.next_to(m, "m")
        state, meta = camp.state(node)
        ligand = self.slab_oxygen(camp, meta, read_poscar(state / "POSCAR"), [camp.metal(m)])

        def hop(p, i, st):
            p[i[m]] = camp.place(m2)

        topology, _ = self.read(camp, node, hop, region=[ligand])
        self.assertEqual(topology["status"], "same_occupancy_read_by_position")
        self.assertEqual(topology["microstate"]["read_by_position"], {m2: m})

        # that O itself off its metals: a change no site accounts for
        def hop_and_lift(p, i, st):
            hop(p, i, st)
            p[i[ligand]] = p[i[ligand]] + np.array([0.0, 0.0, 2.6])

        topology, _ = self.read(camp, node, hop_and_lift, region=[ligand])
        self.assertEqual(topology["microstate"]["status"], "metal_attachment_changed")

    def test_what_the_sites_do_not_account_for_still_waits_for_a_decision(self):
        camp = self.campaigns["aem"]
        node, part = camp.computed({"m": "O"})
        m = part["m"]
        m2 = camp.next_to(m, "m")

        def bridge(p, i, st):
            one, two = p[i[camp.metal(m)]], p[i[camp.metal(m2)]]
            half = 0.5 * minimum_image(two - one, st.cell)
            p[i[m]] = one + half + np.array([0.0, 0.0, float(np.sqrt(2.0**2 - float(half @ half)))])

        # between its metal and the next, bonded to both: on its site still, with a contact too many
        topology, _ = self.read(camp, node, bridge)
        self.assertEqual(topology["microstate"]["status"], "metal_attachment_changed")
        self.assertNotIn("read_by_position", topology["microstate"])

        def lean(p, i, st):
            p[i[m]] = p[i[m]] + np.array([0.3, 0.0, 0.0])

        # nothing changed: nothing is read again
        topology, _ = self.read(camp, node, lean)
        self.assertEqual(topology["status"], "connectivity_retained")
        self.assertIsNone(topology["microstate"])

    def test_records_of_the_sites_that_say_more_or_less(self):
        """A campaign whose sites list a distant metal is read as well; one whose sites list no metals
        is read by names only, as before."""
        source = self.campaigns["aem"]
        node, part = source.computed({"m": "O"})
        m = part["m"]
        a = source.next_to(m, "a")

        def swap(p, i, st):
            p[i[m]], p[i[a]] = p[i[a]].copy(), p[i[m]].copy()

        def variant(name, change):
            target = self.tmp / name
            shutil.copytree(source.campaign, target)
            record = read_json(target / "sites.json")
            for site in record["sites"]:
                change(site)
            write_json(target / "sites.json", record)
            camp = _Rutile(target)
            return self.read(camp, camp.nodes[node["id"]], swap)[0]

        def far_metal(site):
            if site["kind"] == "bridge":
                site["metal_neighbors"].append({"id": source.metal(m), "element": "Ru", "distance_A": 3.41})

        topology = variant("far", far_metal)
        self.assertEqual(topology["status"], "same_occupancy_read_by_position")
        topology = variant("bare", lambda site: site.pop("metal_neighbors"))
        self.assertEqual(topology["microstate"]["status"], "metal_attachment_changed")
        self.assertNotIn("read_by_position", topology["microstate"])

    def test_a_molecule_that_left_is_read_as_before(self):
        camp = self.campaigns["aem"]
        node, part = camp.computed({"m": "O"})
        m = part["m"]
        a = camp.next_to(m, "a")

        def leave(p, i, st):
            p[i[m]] += np.array([0.0, 0.0, 4.5])
            p[i[a]] = p[i[m]] + np.array([1.21, 0.0, 0.0])

        topology, _ = self.read(camp, node, leave)
        self.assertEqual(topology["microstate"]["status"], "surface_atom_released")
        self.assertNotIn("read_by_position", topology["microstate"])

    def test_a_decision_in_review_json_stands(self):
        camp = self.campaigns["lattice"]
        node, part = camp.computed({"m": "OO", "a": "empty"})
        m, a = part["m"], part["a"]
        state, _ = camp.state(node)

        def drop(p, i, st):
            p[i["d_" + m]] = camp.place(a)

        review = state / "review.json"
        write_json(review, {"accept_relaxed_topology": True, "comment": "kept as built for a test"})
        try:
            topology, _ = self.read(camp, node, drop, use_review=True)
        finally:
            review.unlink()
        self.assertEqual(topology["status"], "accepted_by_explicit_review")
        self.assertTrue(topology["valid_for_assigned_node"])
        self.assertIsNone(topology["microstate"])


def _edit(campaign, state_id, change):
    """Change a finished structure's 02_final CONTCAR (and the hash the runner recorded for it)."""
    state_dir = campaign / "states" / state_id
    ids = read_json(state_dir / "state.json")["atom_ids"]
    contcar = state_dir / "02_final" / "CONTCAR"
    st = read_poscar(contcar)
    change(st.positions, {aid: k for k, aid in enumerate(ids)}, st)
    write_poscar(contcar, st)
    attempt = read_json(state_dir / "02_final" / "attempt.json")
    hashes = attempt["output_hashes"]
    if isinstance(hashes.get("CONTCAR"), dict):
        hashes["CONTCAR"]["sha256"] = file_hash(contcar)
    else:
        hashes["CONTCAR"] = file_hash(contcar)
    write_json(state_dir / "02_final" / "attempt.json", attempt)


@unittest.skipIf(os.environ.get("MECHANET_SKIP_INTEGRATION"), "integration test disabled by environment")
class FinishedCampaignTests(unittest.TestCase):
    """The adsorbate route on RuO2(110) with a finished calculation of *O (synthetic VASP)."""

    @classmethod
    def setUpClass(cls):
        cls._tmp = tempfile.TemporaryDirectory()
        root = Path(cls._tmp.name)
        cfg = resolve_config(load_project(RUO2 / "project.yaml"), cluster=False)
        cfg["frequency"].update(FINAL_PROTOCOL)
        cfg["scope"]["families"] = ["aem"]
        fake = root / "fake_vasp.py"
        fake.write_text(FAKE_VASP)
        cfg["vasp"].update(potcars=write_potcars(root, ("Ru", "O", "H")), command=[sys.executable, "-I", str(fake)])
        cfg["vasp"]["potcar_variants"] = {}  # the synthetic datasets are plain ones
        campaign = root / "base" / "campaign"
        Builder(cfg, campaign).finish()
        camp = _Rutile(campaign)
        node, part = camp.computed({"m": "O"})
        cls.node, cls.site = node["id"], part["m"]
        cls.state = node["state_ids"][0]
        for state_id in ("ref", cls.state):
            state_dir = campaign / "states" / state_id
            if not state_dir.is_dir():
                continue
            st = read_poscar(state_dir / "POSCAR")
            (state_dir / "ctl").mkdir()
            masses = np.repeat([POMASS[s] for s in st.symbols], 3)
            write_json(
                state_dir / "harmonic.json",
                {"x0": st.positions.reshape(-1).tolist(), "K": np.diag(25.0 * np.sqrt(masses)).tolist()},
            )
            meta = read_json(state_dir / "state.json")
            moments = [
                0.8 if aid == cls.site else {"Ru": 1.2}.get(s, 0.0) for aid, s in zip(meta["atom_ids"], meta["symbols"])
            ]
            write_json(state_dir / "moments.json", moments)
        prepare(campaign, with_potcars=True)
        assert run_state(campaign / "states" / cls.state, through="final", execute=True)["status"] == "complete"
        cls.base = campaign

    @classmethod
    def tearDownClass(cls):
        cls._tmp.cleanup()

    def copy(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        target = Path(tmp.name) / "campaign"
        shutil.copytree(self.base, target)
        return target, _Rutile(target)

    @staticmethod
    def rows(campaign):
        return {row["state_id"]: row for row in collect(campaign)["states"]}

    def test_accepted_and_said(self):
        campaign, camp = self.copy()
        m = self.site
        m2 = camp.next_to(m, "m")

        def hop(p, i, st):
            p[i[m]] = camp.place(m2)

        _edit(campaign, self.state, hop)
        row = self.rows(campaign)[self.state]
        self.assertTrue(row["final_valid"])
        self.assertEqual(row["final_assigned_node_id"], self.node)
        self.assertEqual(row["final_topology"]["status"], "same_occupancy_read_by_position")
        said = f"read by where the atoms are, not by their names: O {m} sits on the site {m2}"
        self.assertEqual(row["read_by_position"], [said])
        self.assertNotIn(said, row["warnings"])
        report = review_report(campaign)
        self.assertEqual(report["not_accepted"], [])
        self.assertEqual([i["state_id"] for i in report["accepted_read_by_position"]], [self.state])
        self.assertIn(said, report["accepted_read_by_position"][0]["changes"])
        text = review_text(report)
        self.assertIn("Accepted, read by where the atoms are", text)
        self.assertIn(said, text)
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            self.assertEqual(main(["collect", str(campaign)]), 0)
        self.assertIn("1 finished structure was read by where the atoms are, not by their names", out.getvalue())
        # the local moments go with the names of the places: the O is the O of the site in every frame
        rows = collect(campaign)["states"]
        tracker = MomentTracker(campaign, camp.network, rows, {self.node: self.state}, "02_final", "final_topology")
        moments, reason = tracker.state_moments(self.state, self.node)
        self.assertIsNone(reason)
        self.assertEqual(moments[m], ("O", 0.8))
        self.assertNotIn(m2, moments)

    def test_an_untouched_structure_says_nothing(self):
        campaign, _camp = self.copy()
        row = self.rows(campaign)[self.state]
        self.assertTrue(row["final_valid"])
        self.assertNotIn("read_by_position", row)
        report = review_report(campaign)
        self.assertEqual(report["accepted_read_by_position"], [])
        self.assertNotIn("read by where the atoms are", review_text(report))
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            self.assertEqual(main(["collect", str(campaign)]), 0)
        self.assertNotIn("read by where the atoms are", out.getvalue())

    def test_a_new_intermediate_found_this_way_can_be_added(self):
        campaign, camp = self.copy()
        m = self.site
        a = camp.next_to(m, "a")

        def join(p, i, st):
            p[i[a]] = p[i[m]] + np.array([0.0, 0.0, 1.30])

        _edit(campaign, self.state, join)
        report = review_report(campaign)
        item = next(i for i in report["not_accepted"] if i["state_id"] == self.state)
        self.assertEqual(item["kind"], "needs_review")
        self.assertTrue(item["discoverable"])
        said = f"read by where the atoms are, not by their names: O {a} has left its site and is the outer atom on {m}"
        self.assertIn(said, item["changes"])
        result = discover(campaign, self.state, "the lattice O joined the adsorbed O")
        self.assertEqual(result["node"]["occupancy"], {m: "OO", a: "empty"})
        self.assertEqual(result["node"]["discovered_from"]["read_by_position"], {"d_" + m: a})
        self.assertEqual(result["verdict"]["kind"], "reassigned")
        self.assertEqual(result["verdict"]["counts_for"], result["node"]["id"])
        row = self.rows(campaign)[self.state]
        self.assertEqual(row["final_assigned_node_id"], result["node"]["id"])

    def test_a_change_of_the_slab_waits_until_it_is_accepted(self):
        """An oxygen of the slab that is no site leaves its metals in a finished calculation: collect
        does not count the structure, review says what the slab did, and a decision settles it."""
        campaign, camp = self.copy()
        state_dir = campaign / "states" / self.state
        meta = read_json(state_dir / "state.json")
        ids, symbols = meta["atom_ids"], meta["symbols"]
        d = distance_matrix(read_poscar(state_dir / "POSCAR"))
        metals = [k for k, s in enumerate(symbols) if s == "Ru"]
        below = next(
            aid
            for k, (aid, s) in enumerate(zip(ids, symbols))
            if s == "O"
            and aid not in camp.sites
            and aid[0] == "a"
            and min(d[k, j] for j in metals) < 2.35
            and not any(meta["frequency_mobile"][k])
        )

        def lift(p, i, st):
            p[i[below]] = p[i[below]] + np.array([0.0, 0.0, 2.8])

        _edit(campaign, self.state, lift)
        row = self.rows(campaign)[self.state]
        self.assertFalse(row["final_valid"])
        topology = row["final_topology"]
        self.assertEqual(topology["microstate"]["status"], "slab_contacts_changed")
        self.assertTrue(all(pair[1] == below for pair in topology["lost_slab_metal_contacts"]))
        report = review_report(campaign)
        item = next(i for i in report["not_accepted"] if i["state_id"] == self.state)
        self.assertEqual(item["kind"], "needs_review")
        self.assertFalse(item["discoverable"])
        self.assertTrue(item["changes"][0].startswith(f"in the slab, O {below} is no longer bound to Ru "))
        self.assertEqual(item["changes"][-1], "by its sites alone the structure is still its own intermediate")
        self.assertIn("the slab itself changed", review_text(report))
        with self.assertRaisesRegex(ValueError, "an atom of the slab outside the frequency region changed the metals"):
            discover(campaign, self.state, "why")
        decide(campaign, self.state, accept="the oxygen below moved; the site is as it was")
        row = self.rows(campaign)[self.state]
        self.assertTrue(row["final_valid"])
        self.assertEqual(row["final_topology"]["status"], "accepted_by_explicit_review")
        self.assertIn("lost_slab_metal_contacts", row["final_topology"])

    def test_as_the_surface_of_a_campaign_it_is_used_by_the_names_as_read(self):
        campaign, camp = self.copy()
        m = self.site
        a = camp.next_to(m, "a")

        def swap(p, i, st):
            p[i[m]], p[i[a]] = p[i[a]].copy(), p[i[m]].copy()

        _edit(campaign, self.state, swap)
        found = structures_of(campaign, self.node)
        self.assertEqual([x["state_id"] for x in found], [self.state])
        entry = found[0]
        # built as this surface, but its atoms do not sit where their names say: never taken as it is
        self.assertFalse(entry["own"])
        self.assertTrue(entry["built_as_this_surface"])
        ids = read_json(campaign / "states" / self.state / "state.json")["atom_ids"]
        self.assertEqual(entry["atom_names"][ids.index(m)], a)
        self.assertEqual(entry["atom_names"][ids.index(a)], m)
        positions = found_positions(campaign, self.state, entry["geometry"], {m: "O"}, names=entry["atom_names"])
        relaxed = read_poscar(campaign / "states" / self.state / entry["geometry"])
        # under the names of the surface, the lattice O is the atom on the bridge and the adsorbed O the one on Ru
        self.assertTrue(np.allclose(positions[a], relaxed.positions[ids.index(m)]))
        self.assertTrue(np.allclose(positions[m], relaxed.positions[ids.index(a)]))
        for site in (m, a):
            metals = [x["id"] for x in camp.sites[site]["metal_neighbors"]]
            for metal in metals:
                distance = np.linalg.norm(
                    minimum_image(np.asarray(positions[site]) - np.asarray(positions[metal]), relaxed.cell)
                )
                self.assertLess(distance, 2.2, (site, metal))


if __name__ == "__main__":
    unittest.main()
