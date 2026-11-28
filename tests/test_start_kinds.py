"""Starts that differ in kind.

The orientation search rewards a start that donates a hydrogen bond, so the starts it keeps for
an intermediate are often two of one kind. With ``orientation_search.hbond_free_min_A`` set, the
kept starts of an adsorbate with an H that can donate a hydrogen bond hold one that donates and
one whose H is farther than that distance from every acceptor, where the search finds both. The
kind of each start is recorded (``variant.start_kind`` of state.json) and the review says how
the starts of an intermediate differed.

Nothing here names an adsorbate. A donor H is an H on an atom of a ligand element, an acceptor
is any other atom of such an element (``elements.hydrogen_bonding``): OOH next to an oxo on
RuO2(110), NH2 next to a nitrido and a carboxyl next to CO on Pt(111) go through the same code.
A project file without the setting builds the starts it always built.
"""

import contextlib
import io
import json
import math
import os
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import yaml

from mechanet import elements
from mechanet.adsorbates import BUILTIN, START_KINDS, Adsorbate
from mechanet.builder import DEFAULT_SEARCH, Builder
from mechanet.cli import main
from mechanet.fileio import read_json, write_json
from mechanet.project import init_project, load_project, resolve_config
from mechanet.review import review_report, review_text, start_kind_text
from mechanet.structure import minimum_image, read_poscar

ROOT = Path(__file__).resolve().parents[1]
PLUGINS = ROOT / "examples" / "plugins"
FREE_MIN = 2.8
# An amido whose hydrogen bond is part of what it is: one word opts it out.
OPT_OUT = """

# --- added by tests/test_start_kinds.py: *NH2 keeps its best-scoring starts -----------------
import dataclasses

ADSORBATES = tuple(dataclasses.replace(a, start_kinds=()) if a.name == "NH2" else a for a in ADSORBATES)
"""


def cli(*args):
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        code = main(["--json", *map(str, args)])
    if code != 0:
        raise AssertionError(f"mechanet {' '.join(map(str, args))} exited {code}: {out.getvalue()}")
    return json.loads(out.getvalue())


def build(tmp, name, example, edit):
    """Generate a campaign from an example project after ``edit(data)``; returns its folder."""
    project = Path(tmp) / name
    shutil.copytree(ROOT / "examples" / example, project)
    data = yaml.safe_load((project / "project.yaml").read_text())
    edit(data)
    (project / "project.yaml").write_text(yaml.safe_dump(data, sort_keys=False))
    cli("generate", project / "project.yaml")
    return project / "campaign"


def starts(campaign, occupancy):
    """[(state ID, state.json, structure)] of the starts of the intermediate with ``occupancy``."""
    node = next(n for n in read_json(campaign / "network.json")["nodes"] if n.get("occupancy") == occupancy)
    out = []
    for state_id in node["state_ids"]:
        state = campaign / "states" / state_id
        out.append((state_id, read_json(state / "state.json"), read_poscar(state / "POSCAR")))
    return out


def donor_contacts(meta, structure, site, acceptors=("O", "N", "S", "F", "Cl")):
    """Measured on the structure itself, without the builder: for the donor H of the adsorbate on
    ``site`` (H on O or N), (the smallest H...acceptor distance minus the shift of that element,
    whether an H donates a hydrogen bond to an oxygen: 1.55-2.25 A, angle at least 130 degrees)."""
    ids, symbols = meta["atom_ids"], meta["symbols"]
    own = {a for a in ids if a == site or a.endswith(f"_{site}")}
    parent = {}
    for a, b in meta["expected_bonds"]:
        for h, other in ((a, b), (b, a)):
            if symbols[ids.index(h)] == "H" and h in own:
                parent[h] = other
    nearest, donates = math.inf, False
    for h, heavy in parent.items():
        if symbols[ids.index(heavy)] not in ("O", "N"):
            continue
        at = structure.positions[ids.index(h)]
        to_parent = minimum_image(structure.positions[ids.index(heavy)] - at, structure.cell)
        for k, (atom, symbol) in enumerate(zip(ids, symbols)):
            if symbol not in acceptors or atom in own:
                continue
            to_acceptor = minimum_image(structure.positions[k] - at, structure.cell)
            d = float(np.linalg.norm(to_acceptor))
            nearest = min(nearest, d - elements.hydrogen_bond_shift(symbol))
            cosine = float(to_parent @ to_acceptor) / (float(np.linalg.norm(to_parent)) * d)
            if symbol == "O" and 1.55 <= d <= 2.25 and cosine <= math.cos(math.radians(130)):
                donates = True
    return nearest, donates


class SettingTests(unittest.TestCase):
    """What is declared where: elements, adsorbates, the project file."""

    def test_donors_and_acceptors_are_the_ligand_elements(self):
        for element in ("O", "N", "S", "F", "Cl", "Se"):
            self.assertTrue(elements.hydrogen_bonding(element), element)
        for element in ("C", "H", "Pt", "Ru", "K", "Si"):
            self.assertFalse(elements.hydrogen_bonding(element), element)
        # the roles of a project decide, as for every other check
        self.assertFalse(elements.hydrogen_bonding("N", {"N": "nonmetal"}))
        self.assertTrue(elements.hydrogen_bonding("C", {"C": "ligand"}))
        self.assertEqual(elements.hydrogen_bond_shift("O"), 0.0)
        self.assertAlmostEqual(elements.hydrogen_bond_shift("N"), 0.05)
        self.assertAlmostEqual(elements.hydrogen_bond_shift("Cl"), 0.36)
        self.assertAlmostEqual(elements.hydrogen_bond_shift("S"), 0.39)

    def test_an_adsorbate_may_opt_out(self):
        self.assertEqual(START_KINDS, ("hbond",))
        for adsorbate in BUILTIN:
            self.assertIsNone(adsorbate.start_kinds)  # every kind that applies
            self.assertTrue(adsorbate.wants_start_kind("hbond"))
        quiet = Adsorbate("OHq", {"O": 1, "H": 1}, "O", "XH", tilts="OH_tilts_deg", start_kinds=())
        self.assertFalse(quiet.wants_start_kind("hbond"))
        self.assertTrue(Adsorbate("OHk", {"O": 1, "H": 1}, "O", "XH", start_kinds=("hbond",)).wants_start_kind("hbond"))
        for wrong in ("hbond", ("side",), ["hbond", "x"]):
            with self.assertRaisesRegex(ValueError, "start_kinds must be a tuple of"):
                Adsorbate("OHw", {"O": 1, "H": 1}, "O", "XH", start_kinds=wrong)

    def test_init_writes_the_setting_and_older_project_files_build_as_before(self):
        self.assertEqual(DEFAULT_SEARCH["hbond_free_min_A"], FREE_MIN)
        with tempfile.TemporaryDirectory() as tmp, patch.dict(os.environ, {"MECHANET_CONFIG_DIR": f"{tmp}/config"}):
            slab = ROOT / "examples" / "ruo2_110" / "slab" / "RuO2_110.vasp"
            init_project(slab, Path(tmp) / "new", interactive=False, output=lambda *a: None)
            text = (Path(tmp) / "new" / "project.yaml").read_text()
            self.assertIn("hbond_free_min_A: 2.8", text)
            new = Builder(resolve_config(load_project(Path(tmp) / "new"), cluster=False), Path(tmp) / "c1")
            self.assertEqual(new.hbond_free_min_A, FREE_MIN)
            # the example was written before the setting existed: no key, no rule, the report as it was
            old_config = resolve_config(load_project(ROOT / "examples" / "ruo2_110" / "project.yaml"), cluster=False)
            old = Builder(old_config, Path(tmp) / "c2")
            self.assertIsNone(old.hbond_free_min_A)
            self.assertNotIn("hbond_free_min_A", old.search_cfg)
            self.assertEqual(old.ignored_search_keys, [])

            def with_search(**search):
                config = json.loads(json.dumps(old_config))
                config.setdefault("geometry", {})["orientation_search"] = search
                return Builder(config, Path(tmp) / "c3")

            self.assertIsNone(with_search(hbond_free_min_A=None).hbond_free_min_A)
            self.assertEqual(with_search(hbond_free_min_A=3).hbond_free_min_A, 3.0)
            for wrong in (-1, 0, "far", True):
                with self.assertRaisesRegex(ValueError, "hbond_free_min_A must be"):
                    with_search(hbond_free_min_A=wrong)
            listed = with_search(hbond_free_min_A=2.8, hbond_acceptors=["N", "O"])
            self.assertEqual(listed.hbond_bonus_acceptors, frozenset({"O", "N"}))
            self.assertEqual((listed.search_cfg["hbond_acceptors"], listed.ignored_search_keys), (["N", "O"], []))
            for wrong in ("O", ["Oxygen"], [8]):
                with self.assertRaisesRegex(ValueError, "hbond_acceptors must list element symbols"):
                    with_search(hbond_acceptors=wrong)

    def test_the_kind_of_a_start_in_words(self):
        def meta(**kind):
            return {"variant": {"start_kind": kind}}

        self.assertIsNone(start_kind_text({"variant": {}}))
        self.assertEqual(start_kind_text(meta(hbond={"a1": {"hbond": "donating"}})), "donates a hydrogen bond")
        self.assertEqual(start_kind_text(meta(hbond={"a1": {"hbond": "free"}})), "has its H free of hydrogen bonds")
        self.assertEqual(
            start_kind_text(meta(hbond={"a1": {"hbond": "near"}})), "has its H near an acceptor without a hydrogen bond"
        )
        self.assertEqual(
            start_kind_text(meta(hbond={"a1": {"hbond": "donating"}, "a2": {"hbond": "free"}})),
            "has the H of a1 in a hydrogen bond, the H of a2 free",
        )
        self.assertEqual(start_kind_text(meta(binding={"a1": "side_on"})), "is bound side-on")
        self.assertEqual(
            start_kind_text(meta(hbond={"a2": {"hbond": "free"}}, binding={"a1": "end_on"})),
            "has its H free of hydrogen bonds and is bound end-on",
        )


@unittest.skipIf(os.environ.get("MECHANET_SKIP_SLOW"), "slow build disabled by environment")
class OxygenEvolutionTests(unittest.TestCase):
    """The built-in adsorbates on RuO2(110): the two open Ru sites, 3.1 A apart, with O, OH, OOH or
    nothing on each. *OOH next to an oxo is the case that prompted the rule."""

    PAIR = {"m0038": "O", "m0046": "OOH"}

    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp())
        cls.env = patch.dict(os.environ, {"MECHANET_CONFIG_DIR": str(cls.tmp / "config")})
        cls.env.start()

        def edit(search):
            def apply(data):
                data["scope"]["families"] = ["enumerated"]
                data["scope"]["enumerate"] = {
                    "sites": ["m0038", "m0046"],
                    "states": {"open_metal": ["empty", "O", "OH", "OOH", "OO"]},
                    "max_cycles": 0,
                }
                data.pop("thermodynamics", None)
                if search is not None:
                    data.setdefault("geometry", {})["orientation_search"] = search

            return apply

        cls.before = build(cls.tmp, "before", "ruo2_110", edit(None))
        cls.after = build(cls.tmp, "after", "ruo2_110", edit({"hbond_free_min_A": FREE_MIN}))
        cls.null = build(cls.tmp, "null", "ruo2_110", edit({"hbond_free_min_A": None}))

    @classmethod
    def tearDownClass(cls):
        cls.env.stop()
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_without_the_setting_nothing_changes(self):
        self.assertNotIn("start_kinds", read_json(self.before / "build_report.json"))
        self.assertNotIn("hbond_free_min_A", read_json(self.before / "build_report.json")["orientation_search"])
        names = sorted(p.name for p in (self.before / "states").iterdir())
        self.assertEqual(names, sorted(p.name for p in (self.null / "states").iterdir()))
        for name in names:
            first, second = (read_json(c / "states" / name / "state.json") for c in (self.before, self.null))
            self.assertNotIn("start_kind", first["variant"], name)
            self.assertEqual(first["variant"], second["variant"], name)
            self.assertEqual(
                (self.before / "states" / name / "POSCAR").read_bytes(),
                (self.null / "states" / name / "POSCAR").read_bytes(),
                name,
            )

    def test_two_hydrogen_bonded_starts_become_one_of_each_kind(self):
        before, after = starts(self.before, self.PAIR), starts(self.after, self.PAIR)
        self.assertEqual([s[0] for s in before], [s[0] for s in after])
        self.assertEqual(len(after), 2)
        # as built until now: both starts point the H of the OOH at the oxo
        for _state, meta, structure in before:
            self.assertEqual(meta["variant"]["donated_hbonds"], 1)
            self.assertTrue(donor_contacts(meta, structure, "m0046")[1])
        # with the setting: the best start stays, the second has its H away from every oxygen
        self.assertEqual(before[0][2].positions.tolist(), after[0][2].positions.tolist())
        kinds = [meta["variant"]["start_kind"]["hbond"]["m0046"] for _state, meta, _structure in after]
        self.assertEqual([kind["hbond"] for kind in kinds], ["donating", "free"])
        nearest, donates = donor_contacts(after[1][1], after[1][2], "m0046")
        self.assertFalse(donates)
        self.assertGreater(nearest, FREE_MIN)
        # the record names the acceptor nearest to the H and how far beyond the distance it is
        self.assertEqual(kinds[0]["nearest_acceptor"], "m0038")
        self.assertLess(kinds[0]["nearest_acceptor_A"], 2.25)
        self.assertAlmostEqual(kinds[1]["nearest_acceptor_A"], nearest, places=3)
        self.assertAlmostEqual(kinds[1]["free_margin_A"], nearest - FREE_MIN, places=3)
        self.assertEqual(after[1][1]["variant"]["donated_hbonds"], 0)

    def test_every_recorded_kind_is_what_the_structure_shows(self):
        checked = 0
        for state in sorted((self.after / "states").iterdir()):
            meta, structure = read_json(state / "state.json"), read_poscar(state / "POSCAR")
            for site, kind in (meta["variant"].get("start_kind", {}).get("hbond") or {}).items():
                nearest, donates = donor_contacts(meta, structure, site)
                expected = "donating" if donates else "free" if nearest > FREE_MIN else "near"
                self.assertEqual(kind["hbond"], expected, (state.name, site))
                checked += 1
        self.assertGreater(checked, 10)

    def test_the_kept_starts_cover_the_kinds_the_search_found(self):
        report = read_json(self.after / "build_report.json")["start_kinds"]
        self.assertEqual(report["hbond_free_min_A"], FREE_MIN)
        self.assertGreater(report["sites_with_both_kinds_found"], 0)
        self.assertEqual(report["sites_where_no_orientation_is_free"], [])
        missed = {(m["node_id"], m["site"]) for m in report["sites_whose_kept_starts_miss_a_kind_found"]}
        network = read_json(self.after / "network.json")
        covered = 0
        for node in network["nodes"]:
            kept = [read_json(self.after / "states" / s / "state.json")["variant"] for s in node["state_ids"]]
            sites = {site for variant in kept for site in (variant.get("start_kind", {}).get("hbond") or {})}
            for site in sites:
                labels = {variant["start_kind"]["hbond"][site]["hbond"] for variant in kept}
                if len(kept) > 1 and (node["id"], site) not in missed and "donating" in labels:
                    self.assertIn("free", labels, (node["id"], site))
                    covered += 1
        self.assertGreater(covered, 0)
        # an adsorbate without a donor H has no such kind; one that can bind side-on records how it is bound
        oo = starts(self.after, {"m0038": "OO"})
        self.assertEqual(
            [meta["variant"]["start_kind"] for _state, meta, _structure in oo],
            [{"binding": {"m0038": "end_on"}}] * 2 + [{"binding": {"m0038": "side_on"}}] * (len(oo) - 2),
        )
        self.assertNotIn("start_kind", starts(self.after, {"m0038": "O"})[0][1]["variant"])

    def test_the_review_says_how_the_starts_differed(self):
        """Both starts of *OOH next to the oxo lost their O2: with the kinds recorded, the review
        names them where it could only say that the starts differ in geometry."""
        for campaign, expected in (
            (
                self.after,
                "the starts: v1 donates a hydrogen bond; v2 has its H free of hydrogen bonds. "
                "They began from the same magnetic moments",
            ),
            (self.before, "the starts differ in geometry, not in their starting magnetic moments"),
        ):
            rows = []
            for state_id, meta, _structure in starts(campaign, self.PAIR):
                folder = campaign / "states" / state_id / "02_final"
                folder.mkdir(exist_ok=True)
                self.addCleanup(shutil.rmtree, folder, True)
                write_json(folder / "attempt.json", {"status": "complete"})
                topology = {
                    "status": "changed_connectivity_needs_review",
                    "microstate": {"status": "adsorbate_released"},
                    "released": [{"formula": "O₂", "atoms": ["d_m0046", "m0046"], "from": ["a0046"]}],
                }
                rows.append({"state_id": state_id, "node_id": meta["node_id"], "final_topology": topology})
            report = review_report(campaign, rows=rows)
            (entry,) = report["no_bound_minimum"]
            self.assertEqual(entry["why"], f"no bound minimum found from 2 starts: O₂ left the surface ({expected})")
            text = review_text(report)
            if campaign is self.after:
                self.assertIn("      this start donates a hydrogen bond", text)
                self.assertIn("      this start has its H free of hydrogen bonds", text)
                self.assertEqual(report["not_accepted"][0]["start_kind"], "donates a hydrogen bond")
            else:
                self.assertFalse([line for line in text.splitlines() if line.startswith("      this start ")])
                self.assertNotIn("start_kind", report["not_accepted"][0])


@unittest.skipIf(os.environ.get("MECHANET_SKIP_SLOW"), "slow build disabled by environment")
class PlugInAdsorbateTests(unittest.TestCase):
    """Adsorbates of the example plug-ins on Pt(111), two neighbouring top sites 2.8 A apart."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp())
        cls.env = patch.dict(os.environ, {"MECHANET_CONFIG_DIR": str(cls.tmp / "config")})
        cls.env.start()
        cls.opt_out = cls.tmp / "nrr_opt_out.py"
        cls.opt_out.write_text((PLUGINS / "nrr.py").read_text() + OPT_OUT)

        def edit(plugin, reaction, states, search):
            def apply(data):
                data.update(reaction=reaction, plugins=[str(plugin)])
                data["scope"]["families"] = ["enumerated"]
                data["scope"]["enumerate"] = {
                    "sites": ["m0010", "m0011"],
                    "states": {"open_metal": states},
                    "max_cycles": 0,
                }
                data.pop("thermodynamics", None)
                if search is not None:
                    data.setdefault("geometry", {})["orientation_search"] = search

            return apply

        nrr = (PLUGINS / "nrr.py", "nrr", ["empty", "N", "NH2"])
        cls.campaigns = {
            "nrr_before": build(cls.tmp, "nrr_before", "pt_111", edit(*nrr, None)),
            "nrr": build(cls.tmp, "nrr", "pt_111", edit(*nrr, {"hbond_free_min_A": FREE_MIN})),
            "nrr_listed": build(
                cls.tmp,
                "nrr_listed",
                "pt_111",
                edit(*nrr, {"hbond_free_min_A": FREE_MIN, "hbond_acceptors": ["O", "N"]}),
            ),
            "nrr_opt_out": build(
                cls.tmp, "nrr_opt_out", "pt_111", edit(cls.opt_out, "nrr", nrr[2], {"hbond_free_min_A": FREE_MIN})
            ),
            "co2rr": build(
                cls.tmp,
                "co2rr",
                "pt_111",
                edit(PLUGINS / "co2rr.py", "co2rr_co", ["empty", "CO", "COOH"], {"hbond_free_min_A": FREE_MIN}),
            ),
            "her": build(
                cls.tmp,
                "her",
                "pt_111",
                edit(PLUGINS / "her.py", "her", ["empty", "H"], {"hbond_free_min_A": FREE_MIN}),
            ),
        }

    @classmethod
    def tearDownClass(cls):
        cls.env.stop()
        shutil.rmtree(cls.tmp, ignore_errors=True)

    AMIDO = {"m0010": "N", "m0011": "NH2"}  # the amido on m0011, the nitrido on m0010

    def kinds(self, name, occupancy, site):
        return [
            (meta["variant"].get("start_kind", {}).get("hbond") or {}).get(site)
            for _state, meta, _structure in starts(self.campaigns[name], occupancy)
        ]

    def test_an_h_that_points_at_a_nitrogen_is_never_called_free(self):
        """*NH2 next to a nitrido. The bonus counts oxygen only, so no start donates; the free test
        knows nitrogen as an acceptor all the same (2.85 A for N: 2.8 A plus the radius shift)."""
        labelled = 0
        for state in sorted((self.campaigns["nrr"] / "states").iterdir()):
            meta, structure = read_json(state / "state.json"), read_poscar(state / "POSCAR")
            for site, kind in (meta["variant"].get("start_kind", {}).get("hbond") or {}).items():
                nearest, _donates = donor_contacts(meta, structure, site)
                self.assertEqual(kind["hbond"], "free" if nearest > FREE_MIN else "near", (state.name, site))
                self.assertNotEqual(kind["hbond"], "donating")
                labelled += 1
        self.assertGreater(labelled, 2)
        kept = self.kinds("nrr", self.AMIDO, "m0011")
        self.assertIn("free", [kind["hbond"] for kind in kept])
        free = next(kind for kind in kept if kind["hbond"] == "free")
        self.assertEqual(free["nearest_acceptor"], "m0010")
        self.assertGreater(free["nearest_acceptor_A"], FREE_MIN + elements.hydrogen_bond_shift("N"))
        # an amido alone on the metal has nothing to point at: free, and the starts are the old ones
        alone_before = starts(self.campaigns["nrr_before"], {"m0010": "NH2"})
        alone = starts(self.campaigns["nrr"], {"m0010": "NH2"})
        self.assertEqual([s[2].positions.tolist() for s in alone_before], [s[2].positions.tolist() for s in alone])
        self.assertEqual({k["hbond"] for k in self.kinds("nrr", {"m0010": "NH2"}, "m0010")}, {"free"})
        self.assertIsNone(self.kinds("nrr", {"m0010": "NH2"}, "m0010")[0]["nearest_acceptor"])

    def test_a_project_can_let_the_bonus_count_other_acceptors(self):
        """hbond_acceptors: [O, N]: a start that donates to the nitrido now scores the bonus, and
        the two kept starts are one of each kind."""
        kept = self.kinds("nrr_listed", self.AMIDO, "m0011")
        self.assertEqual([kind["hbond"] for kind in kept], ["donating", "free"])
        donating = starts(self.campaigns["nrr_listed"], self.AMIDO)[0]
        self.assertEqual(donating[1]["variant"]["donated_hbonds"], 1)
        self.assertEqual(kept[0]["nearest_acceptor"], "m0010")
        low, high = 1.55 + elements.hydrogen_bond_shift("N"), 2.25 + elements.hydrogen_bond_shift("N")
        self.assertTrue(low <= kept[0]["nearest_acceptor_A"] <= high, kept[0])
        # without the list no start of the pair scored a bonus
        for _state, meta, _structure in starts(self.campaigns["nrr"], self.AMIDO):
            self.assertEqual(meta["variant"]["donated_hbonds"], 0)

    def test_an_adsorbate_that_opts_out_keeps_its_best_scoring_starts(self):
        before = starts(self.campaigns["nrr_before"], self.AMIDO)
        opted = starts(self.campaigns["nrr_opt_out"], self.AMIDO)
        self.assertEqual([s[2].positions.tolist() for s in before], [s[2].positions.tolist() for s in opted])
        self.assertEqual(self.kinds("nrr_opt_out", self.AMIDO, "m0011"), [None] * len(opted))

    def test_a_template_adsorbate_and_one_without_a_donor_h(self):
        """*COOH (given atom by atom, its H on an O) next to *CO, whose O is an acceptor; *CO and *H
        have no H that donates."""
        pair = {"m0010": "CO", "m0011": "COOH"}
        kept = self.kinds("co2rr", pair, "m0011")
        self.assertTrue(all(kind is not None for kind in kept))
        for (_state, meta, structure), kind in zip(starts(self.campaigns["co2rr"], pair), kept):
            nearest, donates = donor_contacts(meta, structure, "m0011")
            self.assertEqual(kind["hbond"], "donating" if donates else "free" if nearest > FREE_MIN else "near")
        self.assertIn("free", {kind["hbond"] for kind in kept})
        self.assertEqual(self.kinds("co2rr", pair, "m0010"), [None] * len(kept))
        for _state, meta, _structure in starts(self.campaigns["her"], {"m0010": "H", "m0011": "H"}):
            self.assertNotIn("start_kind", meta["variant"])
        self.assertEqual(
            read_json(self.campaigns["her"] / "build_report.json")["start_kinds"]["sites_with_both_kinds_found"], 0
        )


if __name__ == "__main__":
    unittest.main()
