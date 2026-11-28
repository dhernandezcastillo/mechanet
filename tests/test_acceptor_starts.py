"""Starts towards the other hydrogen-bond acceptors.

With ``orientation_search.hbond_free_min_A`` an intermediate keeps one start whose H donates a
hydrogen bond and one whose H is free. The donating one points at whichever neighbour scores
best, so a neighbour that can take the proton as well may get no start at all: the bridging oxo
next to a hydroperoxo, when a hydroxyl is nearer. With ``hbond_acceptor_variants: N`` an
intermediate gets up to N further starts, each donating to a neighbour that no start before it
points at: kinds of neighbour first (told apart by element, the metals bonded to it and the H
and other ligand atoms on it), a reactive site of the project before a lattice atom.

What these tests hold the rule to:

* a project file without the key, or with 0, builds what it built before, byte for byte;
* the key only adds starts: every start built without it is still there, unchanged;
* every added start donates to a neighbour that no start before it donates to, as measured on
  the written structure and not taken from the builder's record;
* nothing names an adsorbate, an element or a material: the hydroperoxo on RuO2(110) and the
  amido of a plug-in on Pt(111), whose acceptors are nitrogen atoms, go through the same code.
"""

import json
import math
import os
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
from test_start_kinds import FREE_MIN, PLUGINS, ROOT, build, starts

from mechanet import elements
from mechanet.builder import DEFAULT_SEARCH, SEARCH_KEYS_OFF_WHEN_ABSENT, Builder
from mechanet.cli import _start_lines
from mechanet.fileio import read_json
from mechanet.prescreen import _start_kinds, _suggest
from mechanet.project import init_project, load_project, resolve_config
from mechanet.review import start_kind_text
from mechanet.structure import minimum_image, read_poscar


def donated_to(meta, structure, site, acceptors=("O",)):
    """Measured on the structure itself, without the builder: the atoms that the donor H of the
    adsorbate on ``site`` donate a hydrogen bond to. For every H on an O or N of the adsorbate,
    the nearest atom of an acceptor element at 1.55-2.25 A (the window is shifted by the covalent
    radius for elements other than oxygen) with an angle of at least 130 degrees at the H."""
    ids, symbols = meta["atom_ids"], meta["symbols"]
    own = {a for a in ids if a == site or a.endswith(f"_{site}")}
    reached = set()
    for a, b in meta["expected_bonds"]:
        for h, heavy in ((a, b), (b, a)):
            if h not in own or symbols[ids.index(h)] != "H" or symbols[ids.index(heavy)] not in ("O", "N"):
                continue
            at = structure.positions[ids.index(h)]
            to_parent = minimum_image(structure.positions[ids.index(heavy)] - at, structure.cell)
            best = None
            for k, (atom, symbol) in enumerate(zip(ids, symbols)):
                if symbol not in acceptors or atom in own:
                    continue
                to_acceptor = minimum_image(structure.positions[k] - at, structure.cell)
                d = float(np.linalg.norm(to_acceptor))
                shift = elements.hydrogen_bond_shift(symbol)
                cosine = float(to_parent @ to_acceptor) / (float(np.linalg.norm(to_parent)) * d)
                if 1.55 + shift <= d <= 2.25 + shift and cosine <= math.cos(math.radians(130)):
                    if best is None or d - shift < best[0]:
                        best = (d - shift, atom)
            if best is not None:
                reached.add(best[1])
    return reached


def recorded(meta):
    """{(site, acceptor atom): kind of acceptor} that state.json says the start donates to."""
    hbond = meta["variant"].get("start_kind", {}).get("hbond") or {}
    return {(site, atom): kind for site, entry in hbond.items() for atom, kind in entry.get("donates_to", {}).items()}


def added(meta):
    return bool(meta["variant"].get("start_kind", {}).get("added_for_acceptors"))


def nodes_with_starts(campaign):
    """[(node, [(state ID, state.json, structure)])] of the intermediates that have starts of their own."""
    out = []
    for node in read_json(campaign / "network.json")["nodes"]:
        states = [
            (
                sid,
                read_json(campaign / "states" / sid / "state.json"),
                read_poscar(campaign / "states" / sid / "POSCAR"),
            )
            for sid in node["state_ids"]
        ]
        if states and states[0][1]["node_id"] == node["id"]:
            out.append((node, states))
    return out


class AddedStartsMixin:
    """The two properties every campaign built with the setting must have."""

    def check_added_starts(self, campaign, acceptors):
        """Every start says what it donates to as the structure shows it, and every added start
        donates to a neighbour that no start before it (bound the same way) donates to."""
        added_starts = 0
        for _node, states in nodes_with_starts(campaign):
            before = {}  # way of binding -> {(site, acceptor)} of the starts so far
            for state_id, meta, structure in states:
                said = recorded(meta)
                sites = {site for site in (meta["variant"].get("start_kind", {}).get("hbond") or {})}
                measured = {(site, atom) for site in sites for atom in donated_to(meta, structure, site, acceptors)}
                self.assertEqual(set(said), measured, state_id)
                pattern = json.dumps(meta["variant"]["binding_modes"], sort_keys=True)
                seen = before.setdefault(pattern, set())
                if added(meta):
                    added_starts += 1
                    self.assertTrue(measured - seen, f"{state_id} reaches no neighbour that the starts before it miss")
                seen |= measured
        return added_starts


class SettingTests(unittest.TestCase):
    """The key of the project file."""

    def test_the_key_its_default_and_what_it_refuses(self):
        self.assertEqual(DEFAULT_SEARCH["hbond_acceptor_variants"], 2)
        # a key of this kind is off when project.yaml does not name it: older files build as before
        self.assertIn("hbond_acceptor_variants", SEARCH_KEYS_OFF_WHEN_ABSENT)
        with tempfile.TemporaryDirectory() as tmp, patch.dict(os.environ, {"MECHANET_CONFIG_DIR": f"{tmp}/config"}):
            slab = ROOT / "examples" / "ruo2_110" / "slab" / "RuO2_110.vasp"
            init_project(slab, Path(tmp) / "new", interactive=False, output=lambda *a: None)
            text = (Path(tmp) / "new" / "project.yaml").read_text()
            self.assertIn("hbond_acceptor_variants: 2", text)
            new = Builder(resolve_config(load_project(Path(tmp) / "new"), cluster=False), Path(tmp) / "c1")
            self.assertEqual((new.acceptor_variants, new.ignored_search_keys), (2, []))
            old_config = resolve_config(load_project(ROOT / "examples" / "ruo2_110" / "project.yaml"), cluster=False)
            old = Builder(old_config, Path(tmp) / "c2")
            self.assertEqual(old.acceptor_variants, 0)
            self.assertNotIn("hbond_acceptor_variants", old.search_cfg)

            def with_search(**search):
                config = json.loads(json.dumps(old_config))
                config.setdefault("geometry", {})["orientation_search"] = search
                return Builder(config, Path(tmp) / "c3")

            for off in (None, 0):
                self.assertEqual(
                    with_search(hbond_free_min_A=FREE_MIN, hbond_acceptor_variants=off).acceptor_variants, 0
                )
                self.assertEqual(with_search(hbond_acceptor_variants=off).acceptor_variants, 0)  # nothing to need
            self.assertEqual(with_search(hbond_free_min_A=FREE_MIN, hbond_acceptor_variants=3).acceptor_variants, 3)
            for wrong in (-1, 1.5, "two", True):
                with self.assertRaisesRegex(ValueError, "hbond_acceptor_variants must be a whole number"):
                    with_search(hbond_free_min_A=FREE_MIN, hbond_acceptor_variants=wrong)
            # the further starts are chosen among starts told apart by what their H points at
            with self.assertRaisesRegex(ValueError, "hbond_acceptor_variants needs hbond_free_min_A"):
                with_search(hbond_acceptor_variants=2)
            with self.assertRaisesRegex(ValueError, "hbond_acceptor_variants needs hbond_free_min_A"):
                with_search(hbond_free_min_A=None, hbond_acceptor_variants=1)

    def test_the_review_names_what_a_start_donates_to(self):
        def meta(**hbond):
            return {"variant": {"start_kind": {"hbond": hbond}}}

        one = meta(m1={"hbond": "donating", "donates_to": {"a7": "site O:Ru+Ru:0H:0X"}})
        self.assertEqual(start_kind_text(one), "donates a hydrogen bond to a7")
        both = meta(
            m1={"hbond": "donating", "donates_to": {"m2": "site N:Pt:0H:0X", "a9": "N:Pt:0H:0X"}},
            m2={"hbond": "free"},
        )
        self.assertEqual(start_kind_text(both), "has the H of m1 in a hydrogen bond to a9 and m2, the H of m2 free")
        # a campaign built without the setting records no acceptor: the words are those of before
        self.assertEqual(start_kind_text(meta(m1={"hbond": "donating"})), "donates a hydrogen bond")

    def test_the_line_of_generate(self):
        self.assertEqual(_start_lines({"start_kinds": {"hbond_free_min_A": 2.8}}), [])
        report = {
            "start_kinds": {
                "hbond_acceptor_variants": 2,
                "starts_added_for_acceptors": 3,
                "acceptors_in_reach_without_a_start": [{"acceptor": "a1"}],
            }
        }
        (line,) = _start_lines(report)
        self.assertEqual(
            line,
            "  3 starts point at a neighbour that no other start of the intermediate donates a hydrogen bond to "
            "(hbond_acceptor_variants: 2); 1 neighbour within reach got no start of their own "
            "(build_report.json: start_kinds)",
        )
        report["start_kinds"].update(starts_added_for_acceptors=1, acceptors_in_reach_without_a_start=[])
        (line,) = _start_lines(report)
        self.assertEqual(
            line,
            "  1 start points at a neighbour that no other start of the intermediate donates a hydrogen bond to "
            "(hbond_acceptor_variants: 2)",
        )
        # nothing added and nothing left out: nothing to say
        report["start_kinds"].update(starts_added_for_acceptors=0)
        self.assertEqual(_start_lines(report), [])
        report["start_kinds"].update(acceptors_in_reach_without_a_start=[{"acceptor": "a1"}, {"acceptor": "a2"}])
        (line,) = _start_lines(report)
        self.assertEqual(
            line,
            "  no start was added for the neighbours of a donor H (hbond_acceptor_variants: 2); 2 neighbours within "
            "reach got no start of their own (build_report.json: start_kinds)",
        )

    def test_a_key_of_the_search_that_is_not_known_is_said(self):
        (line,) = _start_lines({"ignored_orientation_search_keys": ["orientation_search.hbond_free_A"]})
        self.assertEqual(
            line,
            "  WARNING: not a setting of the orientation search, so ignored: geometry.orientation_search.hbond_free_A",
        )


class FurtherStartsTests(unittest.TestCase):
    """Which placements become further starts, in which order (no structure is built here)."""

    SITE, LATTICE = "site O:Ru+Ru:0H:0X", "O:Ru+Ru+Ru:0H:0X"

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, True)
        env = patch.dict(os.environ, {"MECHANET_CONFIG_DIR": str(self.tmp / "config")})
        env.start()
        self.addCleanup(env.stop)
        self.config = resolve_config(load_project(ROOT / "examples" / "ruo2_110" / "project.yaml"), cluster=False)

    def builder(self, variants):
        config = json.loads(json.dumps(self.config))
        config.setdefault("geometry", {})["orientation_search"] = {
            "hbond_free_min_A": FREE_MIN,
            "hbond_acceptor_variants": variants,
        }
        return Builder(config, self.tmp / f"c{variants}")

    @staticmethod
    def start(name, **targets):
        """A placement whose H on site m0046 donates to ``targets`` (atom -> kind of neighbour)."""
        kinds = {"m0046": {"hbond": "donating" if targets else "free", **({"donates_to": targets} if targets else {})}}
        return {"placement": name, "kinds": kinds}

    def take(self, variants, refuse=()):
        made = [self.start("kept", m0038="site O:Ru:0H:0X"), self.start("free")]
        pool = [
            self.start("oxo again", m0038="site O:Ru:0H:0X"),  # nothing the kept starts do not reach
            self.start("lattice", a0001=self.LATTICE),
            self.start("bridge", a0016=self.SITE),
            self.start("other bridge", a0019=self.SITE),
            self.start("other lattice", a0002=self.LATTICE),
        ]
        tried = []

        def write(start):
            tried.append(start["placement"])
            if start["placement"] in refuse:
                return 0  # it clashed, or was a copy or an image of a start
            made.append(start)
            return 1

        added = self.builder(variants)._further_starts(pool, made, write)
        written = [start["placement"] for start in made[2:]]
        self.assertEqual(added, len(written))
        self.assertTrue(all(start["for_acceptors"] for start in made[2:]))
        return written, tried

    def test_kinds_of_neighbour_first_and_a_site_before_a_lattice_atom(self):
        self.assertEqual(self.take(0), ([], []))
        self.assertEqual(self.take(1)[0], ["bridge"])
        self.assertEqual(self.take(2)[0], ["bridge", "lattice"])
        # every kind is reached: now single atoms, again a site first
        self.assertEqual(self.take(3)[0], ["bridge", "lattice", "other bridge"])
        self.assertEqual(self.take(9)[0], ["bridge", "lattice", "other bridge", "other lattice"])

    def test_a_placement_that_is_not_kept_gives_way_to_the_next_one(self):
        written, tried = self.take(2, refuse=("bridge",))
        self.assertEqual(written, ["other bridge", "lattice"])  # the kind is still not reached: its next atom
        self.assertEqual(tried, ["bridge", "other bridge", "lattice"])
        written, tried = self.take(2, refuse=("bridge", "other bridge", "lattice"))
        self.assertEqual(written, ["other lattice"])
        self.assertEqual(tried, ["bridge", "other bridge", "lattice", "other lattice"])


@unittest.skipIf(os.environ.get("MECHANET_SKIP_SLOW"), "slow build disabled by environment")
class OxygenEvolutionTests(AddedStartsMixin, unittest.TestCase):
    """The built-in adsorbates on RuO2(110): two open Ru sites 3.1 A apart with O, OH, OOH, OO or
    nothing on each, between rows of bridging oxygens (reactive sites of the project) and above
    threefold lattice oxygens (not sites)."""

    PAIR = {"m0038": "O", "m0046": "OOH"}  # the hydroperoxo next to an oxo

    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp())
        cls.env = patch.dict(os.environ, {"MECHANET_CONFIG_DIR": str(cls.tmp / "config")})
        cls.env.start()

        def edit(search, states=("empty", "O", "OH", "OOH", "OO")):
            def apply(data):
                data["scope"]["families"] = ["enumerated"]
                data["scope"]["enumerate"] = {
                    "sites": ["m0038", "m0046"],
                    "states": {"open_metal": list(states)},
                    "max_cycles": 0,
                }
                data.pop("thermodynamics", None)
                data.setdefault("geometry", {})["orientation_search"] = search

            return apply

        cls.kinds = build(cls.tmp, "kinds", "ruo2_110", edit({"hbond_free_min_A": FREE_MIN}))
        cls.zero = build(
            cls.tmp, "zero", "ruo2_110", edit({"hbond_free_min_A": FREE_MIN, "hbond_acceptor_variants": 0})
        )
        cls.two = build(cls.tmp, "two", "ruo2_110", edit({"hbond_free_min_A": FREE_MIN, "hbond_acceptor_variants": 2}))
        cls.one = build(
            cls.tmp,
            "one",
            "ruo2_110",
            edit({"hbond_free_min_A": FREE_MIN, "hbond_acceptor_variants": 1}, states=("empty", "O", "OOH")),
        )

    @classmethod
    def tearDownClass(cls):
        cls.env.stop()
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_without_the_key_or_with_zero_nothing_changes(self):
        names = sorted(p.name for p in (self.kinds / "states").iterdir())
        self.assertEqual(names, sorted(p.name for p in (self.zero / "states").iterdir()))
        for name in names:
            first, second = (read_json(c / "states" / name / "state.json") for c in (self.kinds, self.zero))
            self.assertEqual(first["variant"], second["variant"], name)
            self.assertNotIn("donates_to", json.dumps(first["variant"]), name)
            self.assertEqual(
                (self.kinds / "states" / name / "POSCAR").read_bytes(),
                (self.zero / "states" / name / "POSCAR").read_bytes(),
                name,
            )
        for campaign in (self.kinds, self.zero):
            report = read_json(campaign / "build_report.json")
            self.assertNotIn("hbond_acceptor_variants", report["start_kinds"])
            self.assertEqual(_start_lines(report), [])
        self.assertEqual(
            read_json(self.kinds / "network.json")["nodes"], read_json(self.zero / "network.json")["nodes"]
        )

    def test_the_key_only_adds_starts(self):
        """Every start built without the key is there with it, under the same name and with the
        same file byte for byte; the further starts have names of their own, numbered after them."""
        before = sorted(p.name for p in (self.kinds / "states").iterdir())
        after = sorted(p.name for p in (self.two / "states").iterdir())
        self.assertLess(set(before), set(after))
        for name in before:
            old, new = (c / "states" / name for c in (self.kinds, self.two))
            self.assertEqual((old / "POSCAR").read_bytes(), (new / "POSCAR").read_bytes(), name)
            first, second = read_json(old / "state.json"), read_json(new / "state.json")
            # what the start donates to is recorded in addition: nothing else in the file differs
            for entry in (second["variant"].get("start_kind", {}).get("hbond") or {}).values():
                entry.pop("donates_to", None)
            self.assertEqual(first, second, name)
        further = set(after) - set(before)
        flagged = {name for name in after if added(read_json(self.two / "states" / name / "state.json"))}
        self.assertEqual(further, flagged)
        for name in further:
            node, _, number = name.rpartition("__v")
            others = [int(other.rpartition("__v")[2]) for other in before if other.rpartition("__v")[0] == node]
            self.assertTrue(others and max(others) < int(number), name)
        # the intermediates are the same, each with its starts of before first
        old_nodes = {node["id"]: node for node in read_json(self.kinds / "network.json")["nodes"]}
        for node in read_json(self.two / "network.json")["nodes"]:
            kept = old_nodes[node["id"]]["state_ids"]
            self.assertEqual(node["state_ids"][: len(kept)], kept, node["id"])
        report = read_json(self.two / "build_report.json")["start_kinds"]
        self.assertEqual(report["starts_added_for_acceptors"], len(further))
        self.assertEqual(report["hbond_acceptor_variants"], 2)
        # and what the search is said to have found for the kinds is what it found without the key
        old_report = read_json(self.kinds / "build_report.json")["start_kinds"]
        for key in old_report:
            self.assertEqual(report[key], old_report[key], key)

    def test_every_added_start_reaches_a_neighbour_the_others_miss(self):
        # at least the two of the hydroperoxo next to an oxo (below), and the one with a single further start
        self.assertGreaterEqual(self.check_added_starts(self.two, ("O",)), 2)
        self.assertGreaterEqual(self.check_added_starts(self.one, ("O",)), 1)
        # at most that many further starts for each way an intermediate is bound
        for campaign, limit in ((self.one, 1), (self.two, 2)):
            for node, states in nodes_with_starts(campaign):
                counts = {}
                for _sid, meta, _structure in states:
                    pattern = json.dumps(meta["variant"]["binding_modes"], sort_keys=True)
                    counts[pattern] = counts.get(pattern, 0) + added(meta)
                self.assertLessEqual(max(counts.values()), limit, node["id"])

    def test_the_hydroperoxo_next_to_an_oxo(self):
        """The case that prompted the rule. Without it: one start to the oxo, one free. With it,
        behind these two: one to the bridging oxygen on the other side (a reactive site, so first)
        and one to a lattice oxygen below."""
        before, one, two = (starts(c, self.PAIR) for c in (self.kinds, self.one, self.two))
        self.assertEqual(
            [meta["variant"]["start_kind"]["hbond"]["m0046"]["hbond"] for _s, meta, _x in before], ["donating", "free"]
        )
        self.assertEqual([added(meta) for _s, meta, _x in two], [False, False, True, True])
        self.assertEqual([added(meta) for _s, meta, _x in one], [False, False, True])
        self.assertEqual(recorded(two[0][1]), {("m0046", "m0038"): "site O:Ru:0H:0X"})
        self.assertEqual(recorded(two[1][1]), {})
        (to_site,), (to_lattice,) = recorded(two[2][1]).items(), recorded(two[3][1]).items()
        self.assertEqual(to_site[1], "site O:Ru+Ru:0H:0X")  # a bridging oxygen: it can take the proton
        self.assertEqual(to_lattice[1], "O:Ru+Ru+Ru:0H:0X")  # a threefold oxygen of the lattice
        project = load_project(ROOT / "examples" / "ruo2_110" / "project.yaml")
        sites = {site["id"] for site in project["sites"]}
        self.assertIn(to_site[0][1], sites)
        self.assertNotIn(to_lattice[0][1], sites)
        # with a single further start it is the one to the reactive site
        self.assertEqual(recorded(one[2][1]), dict([to_site]))
        self.assertEqual(one[2][2].positions.tolist(), two[2][2].positions.tolist())

    def test_the_kinds_of_neighbour(self):
        """What tells two neighbours apart is read from the structure: the element, the metals
        bonded to the atom, the H and the other ligand atoms on it, and whether it is a site."""
        project = load_project(ROOT / "examples" / "ruo2_110" / "project.yaml")
        sites = {site["id"] for site in project["sites"]}
        kinds = {}
        for _node, states in nodes_with_starts(self.two):
            for _sid, meta, _structure in states:
                for (_site, atom), kind in recorded(meta).items():
                    kinds.setdefault(kind, set()).add(atom)
                    self.assertRegex(kind, r"^(site )?O:(Ru(\+Ru)*)?:\d+H:\d+X$")
                    # a site is an atom of a reactive site of the project, or of the adsorbate on one
                    on_site = atom in sites or atom.rpartition("_")[2] in sites
                    self.assertEqual(kind.startswith("site "), on_site, (atom, kind))
        # the neighbours of the hydroperoxo next to an oxo (the test above), and a hydroperoxo's own outer O
        self.assertLessEqual(
            {
                "site O:Ru:0H:0X",  # an oxo on an open metal site
                "site O:Ru+Ru:0H:0X",  # a bridging oxygen of the slab that is a site
                "O:Ru+Ru+Ru:0H:0X",  # a threefold oxygen of the lattice
            },
            set(kinds),
        )
        self.assertTrue(all(atom.startswith("a00") for atom in kinds["O:Ru+Ru+Ru:0H:0X"]))
        for kind, atoms in kinds.items():
            if kind.split(":")[2:] == ["1H", "1X"]:  # the outer O of a hydroperoxo binds no metal
                self.assertEqual(kind, "site O::1H:1X")
                self.assertTrue(all(atom.startswith("d_") for atom in atoms))

    def test_the_report_names_the_neighbours_left_without_a_start(self):
        report = read_json(self.two / "build_report.json")["start_kinds"]
        self.assertIn("up to hbond_acceptor_variants further starts", report["acceptor_rule"])
        pointed_at = {}
        for node, states in nodes_with_starts(self.two):
            pointed_at[node["id"]] = {pair for _sid, meta, _structure in states for pair in recorded(meta)}
        left = report["acceptors_in_reach_without_a_start"]
        self.assertTrue(left)
        for entry in left:
            self.assertNotIn((entry["site"], entry["acceptor"]), pointed_at[entry["node_id"]], entry)
            self.assertRegex(entry["kind"], r"^(site )?[A-Z][a-z]?:[A-Za-z+]*:\d+H:\d+X$")
        # an intermediate that got both further starts and has more neighbours is in the list
        pair = next(node["id"] for node, _states in nodes_with_starts(self.two) if node.get("occupancy") == self.PAIR)
        self.assertEqual(len(starts(self.two, self.PAIR)), 4)
        self.assertTrue(
            [e for e in left if e["node_id"] == pair] or len(pointed_at[pair]) == 3, "nothing left, or it is said"
        )
        (line,) = _start_lines(read_json(self.two / "build_report.json"))
        self.assertIn(f"{report['starts_added_for_acceptors']} starts point at a neighbour", line)
        self.assertIn(f"{len(left)} neighbours within reach got no start of their own", line)

    def test_a_coupled_pair_gets_no_further_start(self):
        for campaign in (self.kinds, self.two):
            coupled = [n for n in read_json(campaign / "network.json")["nodes"] if n["id"].endswith("coupled_ea6355")]
            self.assertEqual(len(coupled), 1)
            self.assertEqual(len(coupled[0]["state_ids"]), 1)


@unittest.skipIf(os.environ.get("MECHANET_SKIP_SLOW"), "slow build disabled by environment")
class PlugInAdsorbateTests(AddedStartsMixin, unittest.TestCase):
    """Amido and nitrido of the example plug-in for nitrogen reduction on three neighbouring top
    sites of Pt(111): the acceptors are nitrogen atoms, which the project lists."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp())
        cls.env = patch.dict(os.environ, {"MECHANET_CONFIG_DIR": str(cls.tmp / "config")})
        cls.env.start()

        def edit(data):
            data.update(reaction="nrr", plugins=[str(PLUGINS / "nrr.py")])
            data["scope"]["families"] = ["enumerated"]
            data["scope"]["enumerate"] = {
                "sites": ["m0010", "m0011", "m0012"],  # m0010 is 2.8 A from each of the other two
                "states": {"open_metal": ["empty", "N", "NH2"]},
                "max_cycles": 0,
            }
            data.pop("thermodynamics", None)
            data.setdefault("geometry", {})["orientation_search"] = {
                "hbond_free_min_A": FREE_MIN,
                "hbond_acceptors": ["O", "N"],
                "hbond_acceptor_variants": 2,
            }

        cls.campaign = build(cls.tmp, "nrr", "pt_111", edit)

    @classmethod
    def tearDownClass(cls):
        cls.env.stop()
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_an_amido_between_nitrogen_neighbours(self):
        added_starts = self.check_added_starts(self.campaign, ("O", "N"))
        report = read_json(self.campaign / "build_report.json")["start_kinds"]
        self.assertEqual(report["starts_added_for_acceptors"], added_starts)
        self.assertEqual(report["hbond_acceptor_variants"], 2)
        kinds, pointed_at = set(), {}
        for node, states in nodes_with_starts(self.campaign):
            for _sid, meta, _structure in states:
                kinds |= set(recorded(meta).values())
                pointed_at.setdefault(node["id"], set()).update(recorded(meta))
        # a nitrido and an amido on platinum, both on reactive sites; no oxygen anywhere
        self.assertIn("site N:Pt:0H:0X", kinds)
        self.assertLessEqual(kinds, {"site N:Pt:0H:0X", "site N:Pt:2H:0X"})
        for entry in report["acceptors_in_reach_without_a_start"]:
            self.assertNotIn((entry["site"], entry["acceptor"]), pointed_at[entry["node_id"]], entry)
            self.assertIn(entry["kind"], {"site N:Pt:0H:0X", "site N:Pt:2H:0X"})

    def test_an_amido_that_reaches_both_nitridos_needs_no_further_start(self):
        """NH2 has two H: where one start has one H at each nitrido, there is nothing to add."""
        both = None
        for node, states in nodes_with_starts(self.campaign):
            occupancy = sorted((node.get("occupancy") or {}).values())
            if (
                occupancy == ["N", "N", "NH2"]
                and len({atom for _s, m, _x in states for _site, atom in recorded(m)}) == 2
            ):
                both = states
        self.assertIsNotNone(both, "no intermediate with an amido next to two nitridos that are both reached")
        first = recorded(both[0][1])
        if len(first) == 2:
            self.assertFalse(any(added(meta) for _sid, meta, _structure in both))


class PrescreenTests(unittest.TestCase):
    """`mechanet prescreen` ranks starts by an energy. A start whose H is free lies higher than one
    in a hydrogen bond by about that bond, so the window and the cap would leave out just the kind
    of start the campaign asked for: a distinct start of a kind no suggested start has stays in."""

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, True)

    def state(self, name, start_kind=None):
        folder = self.tmp / "states" / name
        folder.mkdir(parents=True)
        variant = {} if start_kind is None else {"start_kind": start_kind}
        (folder / "state.json").write_text(json.dumps({"id": name, "variant": variant}))

    @staticmethod
    def row(name, energy):
        return {"state_id": name, "node_id": "n", "outcome": "kept", "energy_eV": energy, "converged": True}

    def suggest(self, rows, window=0.2, cap=3):
        (node,) = _suggest(self.tmp, rows, window, cap, [(np.eye(3), np.zeros(3))])
        return node["suggested"]

    def test_the_kinds_of_a_start(self):
        self.state("plain")
        self.state("bound", {"hbond": {"m1": {"hbond": "donating"}}, "binding": {"m2": "side_on"}})
        self.state("near", {"hbond": {"m1": {"hbond": "near"}}})
        self.state("towards", {"hbond": {"m1": {"hbond": "donating", "donates_to": {"a7": "O:Ru+Ru:0H:0X"}}}})
        self.assertEqual(_start_kinds(self.tmp, "plain"), set())
        self.assertEqual(_start_kinds(self.tmp, "bound"), {("m1", "donating"), ("m2", "side_on")})
        self.assertEqual(_start_kinds(self.tmp, "towards"), {("m1", "donating"), ("m1", "to a7")})
        self.assertEqual(_start_kinds(self.tmp, "near"), set())  # no kind the campaign asked for
        self.assertEqual(_start_kinds(self.tmp, "no such state"), set())

    def test_a_start_of_a_kind_no_other_has_is_kept_whatever_its_energy(self):
        self.state("bonded", {"hbond": {"m1": {"hbond": "donating"}}})
        self.state("bonded2", {"hbond": {"m1": {"hbond": "donating"}}})
        self.state("free", {"hbond": {"m1": {"hbond": "free"}}})
        self.state("free2", {"hbond": {"m1": {"hbond": "free"}}})
        rows = [self.row("bonded", -10.0), self.row("bonded2", -9.5), self.row("free", -9.4), self.row("free2", -9.3)]
        self.assertEqual(self.suggest(rows), ["bonded", "free"])
        by_id = {row["state_id"]: row for row in rows}
        self.assertEqual(by_id["free"]["kept_for_kind"], ["m1: free"])
        self.assertNotIn("why_not", by_id["free"])
        self.assertNotIn("kept_for_kind", by_id["bonded"])
        # a second start of a kind that is covered is left out as before, with the reason
        self.assertEqual(by_id["bonded2"]["why_not"], "0.50 eV above bonded")
        self.assertEqual(by_id["free2"]["why_not"], "0.70 eV above bonded")
        # the cap does not remove the kind either
        rows = [self.row("bonded", -10.0), self.row("bonded2", -9.95), self.row("free", -9.9)]
        self.assertEqual(self.suggest(rows, cap=2), ["bonded", "bonded2", "free"])
        self.assertEqual(self.suggest([self.row("bonded", -10.0), self.row("bonded2", -9.95)], cap=1), ["bonded"])

    def test_a_start_towards_another_neighbour_is_a_kind_of_its_own(self):
        """The further starts of hbond_acceptor_variants all donate a hydrogen bond, to a neighbour
        that binds it less: without this the window would leave out what the setting adds."""

        def towards(atom):
            return {"hbond": {"m1": {"hbond": "donating", "donates_to": {atom: "site O:Ru:0H:0X"}}}}

        self.state("best", towards("a7"))
        self.state("other", towards("a9"))
        self.state("again", towards("a7"))
        rows = [self.row("best", -10.0), self.row("other", -9.5), self.row("again", -9.4)]
        self.assertEqual(self.suggest(rows), ["best", "other"])
        by_id = {row["state_id"]: row for row in rows}
        self.assertEqual(by_id["other"]["kept_for_kind"], ["m1: to a9"])
        self.assertEqual(by_id["again"]["why_not"], "0.60 eV above best")

    def test_a_campaign_without_kinds_is_suggested_as_before(self):
        for name in ("a", "b", "c"):
            self.state(name)
        rows = [self.row("a", -10.0), self.row("b", -9.9), self.row("c", -9.0)]
        self.assertEqual(self.suggest(rows), ["a", "b"])
        self.assertEqual(rows[2]["why_not"], "1.00 eV above a")
        self.assertFalse(any("kept_for_kind" in row for row in rows))


if __name__ == "__main__":
    unittest.main()
