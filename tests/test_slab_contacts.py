"""Atoms of the slab that are no reactive site: their bonds to the metals are followed too.

The checks follow the atoms of the sites and of the adsorbates. An atom of the slab that is
neither could move without a word: an oxygen from below that moves up into an oxygen vacancy
changes the metals it is bonded to and nothing else, and the structure counted as the vacancy
intermediate although the vacancy was then below the surface. With intermediates that have a
vacancy (the lattice-oxygen routes) that matters.

Now every bond between a metal and such an atom is compared with the start, with the limits of
the other bonds (bonded in a start up to the cutoff, lost beyond the upper limit, new below the
lower one), and kept apart from the rest. A structure in which one changed waits for a decision:
the slab is not the one the sites describe. Where a molecule left or formed there is no bound
minimum anyway, and the change is listed with it. A bond that ends between the two limits, on
the other side of the cutoff than in the start, decides nothing and is said. "Such an atom" is
every atom outside the frequency region that is no metal and no H. ``topology.follow_slab:
false`` switches the check off.

Constructed structures on RuO2(110): open Ru sites m0038 and m0046, bridging O a0016 and a0019.
They show what the checks do, not what a relaxation gives.
"""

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

from test_read_by_position import _Rutile  # noqa: E402

from mechanet.fileio import write_json  # noqa: E402
from mechanet.prescreen import _outcome, new_intermediate  # noqa: E402
from mechanet.project import generate, validate_project  # noqa: E402
from mechanet.review import (  # noqa: E402
    MICROSTATE_TEXT,
    _Campaign,
    classify,
    describe_changes,
    surface_left_label,
)
from mechanet.structure import Structure, distance_matrix, minimum_image, read_poscar, write_poscar  # noqa: E402
from mechanet.topology import doubt_lines, slab_lines, topology_check  # noqa: E402

RUO2 = Path(__file__).resolve().parents[1] / "examples" / "ruo2_110"


class WordsTests(unittest.TestCase):
    IDS, SYMBOLS = ["a0044", "a0047", "a0017", "a0009"], ["Ru", "Ru", "O", "O"]

    def test_the_sentences(self):
        self.assertEqual(slab_lines({}, self.IDS, self.SYMBOLS), [])
        self.assertEqual(slab_lines(None, self.IDS, self.SYMBOLS), [])
        record = {
            "lost_slab_metal_contacts": [["a0047", "a0017"], ["a0044", "a0017"]],
            "new_slab_metal_contacts": [("a0044", "a0009")],
        }
        self.assertEqual(
            slab_lines(record, self.IDS, self.SYMBOLS),
            [
                "O a0017 is no longer bound to Ru a0044",
                "O a0017 is no longer bound to Ru a0047",
                "O a0009 is now bound to Ru a0044",
            ],
        )

    def test_the_switch_is_checked(self):
        data = yaml.safe_load((RUO2 / "project.yaml").read_text())
        for value in (True, False, None):
            self.assertEqual(validate_project({**data, "topology": {"follow_slab": value}}), [])
        self.assertIn(
            "topology.follow_slab must be true or false (or null)",
            validate_project({**data, "topology": {"follow_slab": 0}}),
        )

    def test_what_the_sites_read_is_said_with_the_intermediate_it_is(self):
        def label(changes, coupling):
            return "*O"

        meta = {"atom_ids": self.IDS, "symbols": self.SYMBOLS}
        topology = {
            "lost_slab_metal_contacts": [["a0044", "a0017"]],
            "microstate": {
                "status": "slab_contacts_changed",
                "sites_read": {
                    "status": "reassigned",
                    "assigned_node_id": "n_other",
                    "occupancy_changes": {"m0044": "O"},
                },
            },
        }
        self.assertEqual(
            describe_changes(topology, meta, label),
            [
                "in the slab, O a0017 is no longer bound to Ru a0044",
                "the slab itself changed, which the sites do not describe",
                "by its sites alone the structure is *O (n_other), another intermediate of this campaign",
            ],
        )
        topology["microstate"]["sites_read"] = {"status": "unlisted_microstate", "occupancy_changes": {"m0044": "O"}}
        self.assertEqual(
            describe_changes(topology, meta, label)[-1],
            "by its sites alone the structure is *O, which this campaign does not list",
        )
        # sites that cannot be read add no sentence
        topology["microstate"]["sites_read"] = {"status": "outside_site_model", "occupancy_changes": None}
        self.assertEqual(describe_changes(topology, meta, label)[-1], MICROSTATE_TEXT["slab_contacts_changed"])

    def test_a_slab_bond_between_the_limits_is_said_as_one_of_the_slab(self):
        item = {
            "pair": ["a0017", "a0044"],
            "type": "M-O",
            "distance_A": 2.42,
            "band_A": [2.2, 2.5],
            "initial_A": 2.05,
            "bonded_in_start": True,
        }
        said = "O a0017–Ru a0044 is 2.42 A, between the two limits of a metal–O bond (2.20 and 2.50 A): "
        said += "counted as bonded, as in the start (2.05 A there)"
        self.assertEqual(doubt_lines({"threshold_ambiguities": [item]}, self.IDS, self.SYMBOLS), [said])
        self.assertEqual(
            doubt_lines({"threshold_ambiguities": [dict(item, slab=True)]}, self.IDS, self.SYMBOLS),
            ["in the slab, " + said],
        )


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
        data["scope"]["families"] = ["aem", "lattice_vacancy"]
        (project / "project.yaml").write_text(yaml.safe_dump(data, sort_keys=False))
        generate(project / "project.yaml", cls.tmp / "campaign")
        cls.camp = _Rutile(cls.tmp / "campaign")

    @classmethod
    def tearDownClass(cls):
        cls.env.stop()
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def read(self, node, move, config=None, use_review=False):
        """The verdict on the first start of ``node`` after ``move(positions, index, structure)``."""
        state, meta = self.camp.state(node)
        start = read_poscar(state / "POSCAR")
        positions = start.positions.copy()
        move(positions, {aid: k for k, aid in enumerate(meta["atom_ids"])}, start)
        path = self.tmp / "moved.vasp"
        write_poscar(path, Structure(start.symbols, positions, start.cell, start.mobile, start.ids))
        topology = topology_check(state, meta, config or self.camp.config, geometry=path, use_review=use_review)
        return topology, meta

    def slab_oxygen(self, node, metals):
        """An O of the slab that is no reactive site, bonded to all of ``metals`` (names), and the
        other metals it is bonded to."""
        state, meta = self.camp.state(node)
        ids, symbols = meta["atom_ids"], meta["symbols"]
        self.assertFalse(any(meta["frequency_mobile"][ids.index(m)][0] for m in metals))
        d = distance_matrix(read_poscar(state / "POSCAR"))
        for k, (aid, symbol) in enumerate(zip(ids, symbols)):
            if symbol != "O" or aid in self.camp.sites or aid[0] != "a" or any(meta["frequency_mobile"][k]):
                continue
            bonded = [ids[j] for j, s in enumerate(symbols) if s == "Ru" and d[k, j] < 2.35]
            if set(metals) <= set(bonded):
                return aid, sorted(set(bonded) - set(metals))
        raise AssertionError("no such oxygen")

    def vacancy(self):
        node, part = self.camp.computed({"m": "OO", "a": "empty"})
        metals = [x["id"] for x in self.camp.sites[part["a"]]["metal_neighbors"]]
        below, others = self.slab_oxygen(node, metals)
        return node, part["m"], part["a"], below, others

    def test_an_oxygen_from_below_that_fills_the_vacancy_waits(self):
        node, m, a, below, others = self.vacancy()
        self.assertTrue(others, "it sits on a third metal, which it leaves")

        def fill(p, i, st):
            p[i[below]] = self.camp.place(a)

        topology, meta = self.read(node, fill)
        micro = topology["microstate"]
        self.assertEqual(topology["status"], "changed_connectivity_needs_review")
        self.assertFalse(topology["valid_for_assigned_node"])
        self.assertIsNone(topology["assigned_node_id"])
        self.assertEqual(micro["status"], "slab_contacts_changed")
        # nothing changed for the atoms of the sites and of the adsorbate
        self.assertEqual(topology["lost_active_metal_contacts"], [])
        self.assertEqual(topology["new_active_metal_contacts"], [])
        self.assertEqual((topology["lost_bonds"], topology["new_bonds"]), ([], []))
        # the bond the oxygen gave up, the metal first
        self.assertEqual(topology["lost_slab_metal_contacts"], [(metal, below) for metal in others])
        self.assertEqual(topology["new_slab_metal_contacts"], [])
        self.assertIn(f"O {below} is no longer bound to Ru {others[0]}", micro["reason"])
        # by its sites it still is what it was built as: that is kept, and decides nothing
        self.assertEqual(micro["sites_read"]["status"], "same_occupancy")
        self.assertEqual(micro["sites_read"]["assigned_node_id"], node["id"])
        self.assertEqual(micro["sites_read"]["occupancy_changes"], {m: "OO", a: "empty"})
        row = {"node_id": node["id"], "final_valid": False, "final_topology": topology}
        self.assertEqual(classify(row), ("needs_review", None))
        self.assertEqual(_outcome(topology), "changed")
        self.assertIsNone(new_intermediate(topology))
        lines = describe_changes(topology, meta, _Campaign(self.camp.campaign).occupancy_label)
        self.assertEqual(lines[0], f"in the slab, O {below} is no longer bound to Ru {others[0]}")
        self.assertIn(MICROSTATE_TEXT["slab_contacts_changed"], lines)
        self.assertEqual(lines[-1], "by its sites alone the structure is still its own intermediate")

        # switched off, the structure is accepted as before, and its record has no new key
        off = {**self.camp.config, "topology": {**self.camp.config.get("topology", {}), "follow_slab": False}}
        topology, _ = self.read(node, fill, config=off)
        self.assertEqual(topology["status"], "connectivity_retained")
        self.assertTrue(topology["valid_for_assigned_node"])
        self.assertNotIn("lost_slab_metal_contacts", topology)
        # null is the default: on
        default = {**self.camp.config, "topology": {**self.camp.config.get("topology", {}), "follow_slab": None}}
        self.assertEqual(self.read(node, fill, config=default)[0]["microstate"]["status"], "slab_contacts_changed")

        # your decision comes first
        state, _ = self.camp.state(node)
        review = state / "review.json"
        write_json(review, {"accept_relaxed_topology": True, "comment": "the vacancy is below now; kept for a test"})
        try:
            topology, _ = self.read(node, fill, use_review=True)
        finally:
            review.unlink()
        self.assertEqual(topology["status"], "accepted_by_explicit_review")
        self.assertTrue(topology["valid_for_assigned_node"])
        # what the slab did is still on record
        self.assertEqual(topology["lost_slab_metal_contacts"], [(metal, below) for metal in others])

    def test_a_slab_that_kept_its_bonds_adds_nothing(self):
        node, m, a, below, _others = self.vacancy()

        def nothing(p, i, st):
            return None

        topology, _ = self.read(node, nothing)
        self.assertEqual(topology["status"], "connectivity_retained")
        for key in ("lost_slab_metal_contacts", "new_slab_metal_contacts"):
            self.assertNotIn(key, topology)

        # the oxygen below moves a third of an angstrom and keeps its three metals
        def shift(p, i, st):
            p[i[below]] = p[i[below]] + np.array([0.0, 0.0, 0.3])

        topology, _ = self.read(node, shift)
        self.assertEqual(topology["status"], "connectivity_retained")
        self.assertNotIn("lost_slab_metal_contacts", topology)

        # every atom that may move, moved by a few hundredths of an angstrom
        def jitter(p, i, st):
            rng = np.random.default_rng(3)
            free = [k for k in range(len(p)) if st.mobile[k].any()]
            p[free] += rng.normal(0.0, 0.04, (len(free), 3))

        topology, _ = self.read(node, jitter)
        self.assertEqual(topology["status"], "connectivity_retained")
        self.assertNotIn("lost_slab_metal_contacts", topology)

    def test_a_bond_that_a_slab_atom_makes(self):
        node, part = self.camp.computed({"m": "OH"})
        m = part["m"]
        m2 = self.camp.next_to(m, "m")
        below, others = self.slab_oxygen(node, [self.camp.metal(m2)])

        # an oxygen of the slab climbs onto the open metal site next to the adsorbate
        def climb(p, i, st):
            p[i[below]] = self.camp.place(m2)

        topology, meta = self.read(node, climb)
        self.assertEqual(topology["microstate"]["status"], "slab_contacts_changed")
        self.assertEqual(topology["lost_slab_metal_contacts"], [(metal, below) for metal in others])
        self.assertEqual(topology["new_slab_metal_contacts"], [])
        # it keeps the metal of the site, which it was bonded to: no new bond, and no site is read as filled
        self.assertEqual(topology["microstate"]["sites_read"]["occupancy_changes"], {m: "OH"})

        # an oxygen from elsewhere in the slab comes to a metal that was not one of its metals
        own_metal = self.camp.metal(m)
        state, _ = self.camp.state(node)
        ids, symbols = meta["atom_ids"], meta["symbols"]
        d = distance_matrix(read_poscar(state / "POSCAR"))
        far = next(
            aid
            for k, (aid, symbol) in enumerate(zip(ids, symbols))
            if symbol == "O"
            and aid not in self.camp.sites
            and aid[0] == "a"
            and not any(meta["frequency_mobile"][k])
            and d[k, ids.index(own_metal)] > 3.0
        )

        def cross(p, i, st):
            p[i[far]] = p[i[own_metal]] + np.array([1.35, 1.35, 0.6])

        topology, _ = self.read(node, cross)
        self.assertEqual(topology["microstate"]["status"], "slab_contacts_changed")
        self.assertIn((own_metal, far), topology["new_slab_metal_contacts"])

    def test_with_a_molecule_gone_the_change_of_the_slab_is_listed_with_it(self):
        node, m, a, below, others = self.vacancy()

        def leave_and_fill(p, i, st):
            for name in (m, "d_" + m):
                p[i[name]] = p[i[name]] + np.array([0.0, 0.0, 4.5])
            p[i[below]] = self.camp.place(a)

        topology, meta = self.read(node, leave_and_fill)
        # no bound minimum, as without the change of the slab
        self.assertEqual(topology["microstate"]["status"], "adsorbate_released")
        self.assertNotIn("sites_read", topology["microstate"])
        self.assertEqual(topology["lost_slab_metal_contacts"], [(metal, below) for metal in others])
        lines = describe_changes(topology, meta, _Campaign(self.camp.campaign).occupancy_label)
        self.assertIn(f"in the slab, O {below} is no longer bound to Ru {others[0]}", lines)
        row = {"node_id": node["id"], "final_valid": False, "final_topology": topology}
        self.assertEqual(classify(row), ("no_bound_minimum", None))

    def test_the_surface_a_molecule_left_is_not_named_when_the_slab_changed(self):
        """O2 leaves and an oxygen from below fills the vacancy: by the sites the surface left behind
        has a vacancy in the row, which is not what the structure shows. It is not named, so that
        nothing can be added to the campaign from it."""
        node, m, a, below, others = self.vacancy()

        def leave(p, i, st):
            for name in (m, "d_" + m):
                p[i[name]] = p[i[name]] + np.array([0.0, 0.0, 4.5])

        def leave_and_fill(p, i, st):
            leave(p, i, st)
            p[i[below]] = self.camp.place(a)

        label = _Campaign(self.camp.campaign).occupancy_label
        alone, _ = self.read(node, leave)
        named = alone["microstate"]["surface_left"]
        self.assertEqual(named["occupancy_changes"], {a: "empty"})
        self.assertIsNotNone(surface_left_label(alone["microstate"], label))

        topology, meta = self.read(node, leave_and_fill)
        micro = topology["microstate"]
        self.assertEqual(micro["status"], "adsorbate_released")
        left = micro["surface_left"]
        self.assertIsNone(left["occupancy_changes"])
        self.assertIsNone(left["node_id"])
        self.assertEqual(left["reason"], f"the slab changed as well: O {below} is no longer bound to Ru {others[0]}")
        self.assertEqual(left["sites_read"], named)  # what the sites alone gave is kept
        self.assertIsNone(surface_left_label(micro, label))
        self.assertIsNone(new_intermediate(topology, label))
        lines = describe_changes(topology, meta, label)
        self.assertIn(
            "the surface left behind cannot be written with the sites of this campaign "
            f"(the slab changed as well: O {below} is no longer bound to Ru {others[0]})",
            lines,
        )
        # switched off, the surface is named as before
        off = {**self.camp.config, "topology": {**self.camp.config.get("topology", {}), "follow_slab": False}}
        topology, _ = self.read(node, leave_and_fill, config=off)
        self.assertEqual(topology["microstate"]["surface_left"], named)

    def test_a_binding_mode_that_changed_and_a_slab_that_changed(self):
        """The outer O of M-OO comes down onto its metal (side-on: its own intermediate) and an
        oxygen below fills the vacancy: the structure waits."""
        node, m, a, below, _others = self.vacancy()
        metal = self.camp.metal(m)

        def side_on(angle):
            def move(p, i, st):
                up = minimum_image(p[i[m]] - p[i[metal]], st.cell)
                up = up / np.linalg.norm(up)
                side = np.cross(up, [np.cos(angle), np.sin(angle), 0.0])
                side = side / np.linalg.norm(side)
                tilt = np.radians(40.0)
                p[i["d_" + m]] = p[i[metal]] + 2.0 * (np.cos(tilt) * up + np.sin(tilt) * side)

            return move

        for angle in np.linspace(0.0, 2 * np.pi, 12, endpoint=False):
            topology, _ = self.read(node, side_on(angle))
            if topology["status"] == "same_occupancy_binding_mode_changed":
                break
        else:
            self.fail("no side-on placement was read as a change of binding mode")
        self.assertTrue(topology["valid_for_assigned_node"])

        def both(p, i, st):
            side_on(angle)(p, i, st)
            p[i[below]] = self.camp.place(a)

        topology, _ = self.read(node, both)
        self.assertEqual(topology["microstate"]["status"], "slab_contacts_changed")
        self.assertFalse(topology["valid_for_assigned_node"])
        self.assertIsNone(topology["assigned_node_id"])

    def test_the_limits_are_those_of_the_project(self):
        node, m, a, below, others = self.vacancy()
        third = others[0]

        # the bond to the third metal is 2.60 A long: lost by the limits as they come
        def stretch(p, i, st):
            away = minimum_image(p[i[below]] - p[i[third]], st.cell)
            p[i[below]] = p[i[below]] + away / np.linalg.norm(away) * (2.60 - np.linalg.norm(away))

        topology, _ = self.read(node, stretch)
        self.assertEqual(topology["microstate"]["status"], "slab_contacts_changed")
        # with an upper limit of 2.80 A for the project it is a bond between the limits: a note
        topo = {**self.camp.config.get("topology", {}), "hysteresis_A": {"M-O": [2.2, 2.8]}}
        topology, _ = self.read(node, stretch, config={**self.camp.config, "topology": topo})
        self.assertEqual(topology["status"], "connectivity_retained")
        self.assertNotIn("lost_slab_metal_contacts", topology)
        self.assertEqual(len([x for x in topology["threshold_ambiguities"] if x.get("slab")]), 1)

    def test_a_switch_that_is_no_true_or_false_is_said(self):
        """config.json of a campaign can be edited by hand: "false" in quotes is not false."""
        node, _m, _a, _below, _others = self.vacancy()

        def nothing(p, i, st):
            return None

        for key in ("follow_slab", "read_by_position"):
            for value in ("false", 0, "no"):
                wrong = {**self.camp.config, "topology": {**self.camp.config.get("topology", {}), key: value}}
                topology, _ = self.read(node, nothing, config=wrong)
                self.assertEqual(topology["status"], "classification_failed")
                self.assertFalse(topology["valid_for_assigned_node"])
                self.assertIn(f"topology.{key} must be true or false", topology["reason"])

    def test_a_change_at_the_sites_and_in_the_slab(self):
        """The adsorbate moves to the next metal (read by position, its own intermediate) and an
        oxygen below leaves one of its metals: the structure waits, and what the sites read is kept."""
        node, part = self.camp.computed({"m": "O"})
        m = part["m"]
        m2 = self.camp.next_to(m, "m")
        below, others = self.slab_oxygen(node, [self.camp.metal(m2)])

        def hop(p, i, st):
            p[i[m]] = self.camp.place(m2)

        topology, _ = self.read(node, hop)
        self.assertEqual(topology["status"], "same_occupancy_read_by_position")

        def hop_and_lift(p, i, st):
            hop(p, i, st)
            p[i[below]] = p[i[below]] + np.array([0.0, 0.0, 2.6])

        topology, _ = self.read(node, hop_and_lift)
        micro = topology["microstate"]
        self.assertEqual(micro["status"], "slab_contacts_changed")
        self.assertFalse(topology["valid_for_assigned_node"])
        self.assertEqual(micro["sites_read"]["status"], "same_occupancy")
        self.assertEqual(micro["read_by_position"], {m2: m})

    def test_a_slab_bond_between_the_two_limits_is_said_and_decides_nothing(self):
        node, m, a, below, others = self.vacancy()
        third = others[0]

        # the oxygen below moves away from its third metal until that bond is 2.42 A long
        def stretch(p, i, st):
            away = minimum_image(p[i[below]] - p[i[third]], st.cell)
            p[i[below]] = p[i[below]] + away / np.linalg.norm(away) * (2.42 - np.linalg.norm(away))

        topology, meta = self.read(node, stretch)
        self.assertEqual(topology["status"], "connectivity_retained")
        self.assertTrue(topology["valid_for_assigned_node"])
        self.assertNotIn("lost_slab_metal_contacts", topology)
        (item,) = [x for x in topology["threshold_ambiguities"] if x.get("slab")]
        self.assertEqual(item["pair"], sorted((below, third)))
        self.assertTrue(item["bonded_in_start"])
        self.assertAlmostEqual(item["distance_A"], 2.42, places=2)
        (line,) = [x for x in doubt_lines(topology, meta["atom_ids"], meta["symbols"]) if x.startswith("in the slab, ")]
        self.assertIn("counted as bonded, as in the start", line)
        # switched off, the bond is not looked at
        off = {**self.camp.config, "topology": {**self.camp.config.get("topology", {}), "follow_slab": False}}
        topology, _ = self.read(node, stretch, config=off)
        self.assertEqual([x for x in topology["threshold_ambiguities"] if x.get("slab")], [])

    def test_the_atom_of_a_site_outside_the_frequency_region_is_followed_here(self):
        """A project can name its own frequency region and leave the atom of a site out of it. The
        bonds of that atom to the metals were then not compared with the start; they are now."""
        node, _part = self.camp.computed({"m": "OH"})
        state, meta = self.camp.state(node)
        ids = meta["atom_ids"]
        bridge = next(s for s in sorted(self.camp.sites) if s[0] == "a" and s in ids)
        flags = [[False] * 3 if aid == bridge else row for aid, row in zip(ids, meta["frequency_mobile"])]
        meta = dict(meta, frequency_mobile=flags)
        start = read_poscar(state / "POSCAR")
        positions = start.positions.copy()
        positions[ids.index(bridge)] += np.array([0.0, 0.0, 2.6])
        path = self.tmp / "moved_site.vasp"
        write_poscar(path, Structure(start.symbols, positions, start.cell, start.mobile, start.ids))
        topology = topology_check(state, meta, self.camp.config, geometry=path, use_review=False)
        self.assertEqual(topology["microstate"]["status"], "slab_contacts_changed")
        self.assertFalse(topology["valid_for_assigned_node"])
        self.assertEqual({atom for _metal, atom in topology["lost_slab_metal_contacts"]}, {bridge})
        self.assertEqual(len(topology["lost_slab_metal_contacts"]), 2)
        # switched off, the structure passes as it did before
        off = {**self.camp.config, "topology": {**self.camp.config.get("topology", {}), "follow_slab": False}}
        topology = topology_check(state, meta, off, geometry=path, use_review=False)
        self.assertEqual(topology["status"], "connectivity_retained")


if __name__ == "__main__":
    unittest.main()
