"""The record of what a project has computed (`mechanet record`, mechanet.record).

Unit tests of "the same minimum" on small synthetic structures, and one project on RuO2(110) with
the synthetic VASP: a coverage campaign in which one start relaxes into another listed pattern,
one into a pattern the campaign does not list, and one into exactly the structure another start
reached; a campaign built on a surface from it (copied calculations); a copy of the coverage
campaign with another INCAR. The energies depend on the composition, so that surfaces compete
in the diagram. A second surface and reaction: H on Pt(111) with the HER plugin.

The gate of the diagram: from one campaign alone, the record draws what `mechanet pourbaix
--screening` draws for it.
"""

import contextlib
import csv
import io
import json
import os
import re
import shutil
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import yaml

from support import FAKE_VASP, write_potcars

from mechanet.builder import Builder
from mechanet.cli import main
from mechanet.fileio import file_hash, read_json, write_json
from mechanet.plugins import default_registry
from mechanet.pourbaix import _plane, node_label
from mechanet.project import known_surfaces, load_project, resolve_config
from mechanet import record as record_module
from mechanet.record import _scenario, build_record, comparable_inputs, input_differences, minima, write_record
from mechanet.runner import run_state
from mechanet.structure import Structure, minimum_image, read_poscar, write_poscar
from mechanet.thermo import Conditions, reservoir_chemical_potentials

ROOT = Path(__file__).resolve().parents[1]
RUO2 = ROOT / "examples" / "ruo2_110"
PT = ROOT / "examples" / "pt_111"
HER = ROOT / "examples" / "plugins" / "her.py"
LIMITS = {"energy_eV": 0.005, "max_shift_A": 0.10, "moment_muB": 0.5}
REFERENCES = {"references": {"H2": {"E": -6.77, "Gcorr": 0.0}, "H2O": {"E": -14.22, "Gcorr": 0.0}}}
CORRECTIONS = {"O": 0.05, "H": 0.30}  # the tabulated ZPE - TS per added atom of the screening level


def run(*args):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = main([str(a) for a in args])
    return code, out.getvalue(), err.getvalue()


def structure(positions, symbols=("O", "H", "O", "H")):
    """A small structure in a 10 A cubic cell (positions in A)."""
    cell = 10.0 * np.eye(3)
    return Structure(
        list(symbols),
        np.asarray(positions, float),
        cell,
        np.ones((len(symbols), 3), bool),
        [f"x{k}" for k in range(len(symbols))],
    )


def set_encut(path, value):
    """Give an INCAR file another ENCUT (in place of its line: MechaNet refuses a repeated tag)."""
    path = Path(path)
    text = path.read_text()
    assert re.search(r"(?m)^\s*ENCUT\s*=", text), path
    path.write_text(re.sub(r"(?m)^\s*ENCUT\s*=.*$", f"ENCUT = {value}", text))


def energy_shift(state, reaction, target, extra=0.0):
    """The shift of the synthetic VASP energy that gives a state the formation free energy
    ``target`` (eV, at 0 V on either scale at pH 0, screening level) from the slab as given."""
    delta = read_json(Path(state) / "state.json")["delta_atoms"]
    needed = ("H2", "H2O") if "O" in delta else ("H2",)
    reservoirs = reservoir_chemical_potentials(REFERENCES, 298.15, 0.035, needed=needed)
    a = _plane(reaction.formation_vector(delta), reservoirs, Conditions(298.15, 0.0, {}))[0]
    corrections = sum(CORRECTIONS.get(element, 0.0) * count for element, count in delta.items())
    return target - a - corrections + extra


def node_sites(campaign):
    """{node ID: the sites that differ from the slab as given}: how the record names a pattern."""
    nodes = {n["id"]: n for n in read_json(Path(campaign) / "network.json")["nodes"]}
    native = nodes["ref"]["occupancy"]
    out = {}
    for node_id, node in nodes.items():
        changes = {k: v for k, v in node["occupancy"].items() if native.get(k) != v}
        out[node_id] = node_label({"occupancy": changes, "coupling": node.get("coupling")}, {})
    return out


class GateMixin:
    """The record of one campaign alone against `mechanet pourbaix --screening` of it."""

    COLUMNS = ("rank", "stable_in_window", "stable_from_V", "stable_to_V", "above_stable_eV", "closest_at_V", "lead_eV")

    def assert_same_as_pourbaix(self, project, campaign, window, scale="RHE"):
        code, out, err = run(
            "--json", "pourbaix", campaign, "--screening", "--scale", scale, "--window", f"{window[0]}:{window[1]}"
        )
        self.assertEqual(code, 0, err)
        result = json.loads(out)
        record = build_record(project, only=[campaign], window=window, scale=scale)
        (group,) = record["groups"]
        accepted = group["diagram"]["scenarios"]["accepted"]
        sites = node_sites(campaign)
        expected = [
            {"sites": sites[row["node_id"]], "lead_over": sites.get(row["lead_over"])}
            | {k: row[k] for k in self.COLUMNS}
            for row in result["candidates"]
        ]
        found = [
            {"sites": row["sites"], "lead_over": row["lead_over"]} | {k: row[k] for k in self.COLUMNS}
            for row in accepted["candidates"]
        ]
        self.assertTrue(expected)
        self.assertEqual([row["sites"] for row in found], [row["sites"] for row in expected])
        for mine, theirs in zip(found, expected):
            for key, value in theirs.items():
                if isinstance(value, float):
                    self.assertAlmostEqual(mine[key], value, places=6, msg=f"{mine['sites']} {key}")
                else:
                    self.assertEqual(mine[key], value, f"{mine['sites']} {key}")
        stable = [(t["from_V"], t["to_V"], sites[t["node_id"]]) for t in result["transitions"] if t["pH"] == 0]
        self.assertEqual(len(accepted["stable"]), len(stable))
        for mine, (lo, hi, name) in zip(accepted["stable"], stable):
            self.assertEqual(mine["sites"], name)
            self.assertAlmostEqual(mine["from_V"], lo, places=6)
            self.assertAlmostEqual(mine["to_V"], hi, places=6)
        self.assertEqual(
            sorted(x["sites"] for x in accepted["left_out"]), sorted(sites[x["node_id"]] for x in result["left_out"])
        )
        return result, group


def entry(name, energy, positions, moments=None):
    return {"campaign": "c", "state_id": name, "energy_eV": energy, "moments": moments, "_s": structure(positions)}


BASE = [[1.0, 1.0, 1.0], [1.0, 1.0, 1.97], [1.0, 6.0, 1.0], [1.0, 6.9, 1.4]]


class SameMinimumTests(unittest.TestCase):
    """A structure joins a minimum only when energy, atoms and local moments all agree."""

    def sort(self, entries, translations=()):
        found = minima(entries, LIMITS, translations, load=lambda e: e["_s"])
        return [[e["state_id"] for e in m["members"]] for m in found]

    def test_a_repeat_joins_the_minimum(self):
        a = entry("a", -10.000, BASE, [1.0, 0.0, 1.0, 0.0])
        b = entry("b", -9.999, [[x + 0.01 for x in p] for p in BASE], [1.0, 0.0, 1.05, 0.0])
        self.assertEqual(self.sort([b, a]), [["a", "b"]])
        self.assertEqual(b["minimum"], 0)
        self.assertEqual(b["compared"]["with"]["state_id"], "a")
        self.assertLess(b["compared"]["max_shift_A"], 0.05)

    def test_energy_alone_does_not_merge(self):
        # within 1 meV, but an H points elsewhere: another minimum
        moved = [list(p) for p in BASE]
        moved[3] = [1.0, 5.1, 1.4]
        self.assertEqual(self.sort([entry("a", -10.0, BASE), entry("b", -9.999, moved)]), [["a"], ["b"]])

    def test_the_moments_count(self):
        # same atoms, same energy, one moment 1.0 muB away: another magnetic solution
        a = entry("a", -10.0, BASE, [1.0, 0.0, 1.0, 0.0])
        b = entry("b", -10.0, BASE, [1.0, 0.0, 2.0, 0.0])
        self.assertEqual(self.sort([a, b]), [["a"], ["b"]])
        self.assertEqual(b["compared"]["max_moment_change_muB"], 1.0)
        # without moments for one of them, energy and atoms decide
        c = entry("c", -10.0, BASE, None)
        self.assertEqual(self.sort([entry("a", -10.0, BASE, [1.0, 0.0, 1.0, 0.0]), c]), [["a", "c"]])

    def test_far_in_energy_is_another_minimum_without_a_comparison(self):
        b = entry("b", -9.9, BASE)
        self.assertEqual(self.sort([entry("a", -10.0, BASE), b]), [["a"], ["b"]])
        self.assertIsNone(b["compared"])

    def test_a_shifted_copy_is_the_same_minimum(self):
        shifted = [[x, (y + 5.0) % 10.0, z] for x, y, z in BASE]  # the same structure half a cell along b
        self.assertEqual(self.sort([entry("a", -10.0, BASE), entry("b", -10.0, shifted)]), [["a"], ["b"]])
        self.assertEqual(
            self.sort([entry("a", -10.0, BASE), entry("b", -10.0, shifted)], [np.array([0.0, 0.5, 0.0])]),
            [["a", "b"]],
        )


class ComparableInputsTests(unittest.TestCase):
    def inputs(self, root, name, incar, config=None):
        folder = Path(root) / name
        (folder / "inputs").mkdir(parents=True)
        (folder / "inputs" / "INCAR_final").write_text(incar, newline="")
        write_json(folder / "sites.json", {"sites": [{"id": "m0001", "kind": "open_metal", "native": "empty"}]})
        return comparable_inputs(folder, config=config or {})

    def test_what_leaves_the_energy_surface_alone_does_not_count(self):
        """Parallelization, convergence, algorithm and output tags, the starting moments and the way a
        number is written: two campaigns that differ only there compare. KPAR = 2 in project.yaml as
        well as in the INCAR."""
        with tempfile.TemporaryDirectory() as tmp:
            base = self.inputs(tmp, "a", "ENCUT = 520\nISPIN = 2\nGGA = PE\n")
            same = [
                self.inputs(tmp, "b", "ENCUT = 520.0\nISPIN = 2\nGGA = PE\nKPAR = 4\nNCORE = 16\nNELM = 200\n"),
                self.inputs(tmp, "c", "ENCUT = 520\nISPIN = 2\nGGA = PE\nEDIFF = 1E-7\nALGO = All\nLWAVE = .FALSE.\n"),
                self.inputs(tmp, "d", "ENCUT = 520\nISPIN = 2\nGGA = PE\nMAGMOM = 4*1\n"),
                self.inputs(
                    tmp, "e", "ENCUT = 520\nISPIN = 2\nGGA = PE\n", {"vasp": {"common_overrides": {"KPAR": 2}}}
                ),
            ]
            for other in same:
                self.assertEqual(input_differences(base, other), [])
            # what sets the energy surface does, named with its tags
            other = self.inputs(tmp, "f", "ENCUT = 400\nISPIN = 2\nGGA = PE\n")
            self.assertEqual(input_differences(base, other), ["INCAR_final (ENCUT)"])
            via_project = self.inputs(
                tmp,
                "g",
                "ENCUT = 520\nISPIN = 2\nGGA = PE\n",
                {"vasp": {"stage_overrides": {"02_final": {"GGA": "RP"}}}},
            )
            self.assertEqual(input_differences(base, via_project), ["INCAR_final (GGA)"])
            with_u = self.inputs(
                tmp, "h", "ENCUT = 520\nISPIN = 2\nGGA = PE\n", {"vasp": {"dft_u": {"Ni": {"L": 2, "U": 6.2, "J": 0}}}}
            )
            self.assertEqual(input_differences(base, with_u), ["vasp.dft_u"])

    def test_line_endings_do_not_matter_content_does(self):
        with tempfile.TemporaryDirectory() as tmp:
            dirs = []
            for name, text in (
                ("a", "ENCUT = 520\nISPIN = 2\n"),
                ("b", "ENCUT = 520\r\nISPIN = 2\r\n"),
                ("c", "ENCUT = 450\n"),
            ):
                folder = Path(tmp) / name
                (folder / "inputs").mkdir(parents=True)
                (folder / "inputs" / "INCAR_final").write_text(text, newline="")
                write_json(folder / "sites.json", {"sites": [{"id": "m0001", "kind": "open_metal", "native": "empty"}]})
                dirs.append(comparable_inputs(folder, config={}))
            self.assertEqual(dirs[0], dirs[1])
            self.assertNotEqual(dirs[0], dirs[2])


class ProjectRecordTests(GateMixin, unittest.TestCase):
    """A coverage campaign of the bridging O a0016 (O, OH) and the metal m0038 (empty, OH, O) on
    RuO2(110), relaxed with the synthetic VASP, in which

    * a start built with OH on the bridge and O on the metal relaxes into OH on the metal (the
      bridge H hops), 0.1 eV below anything else of that pattern: it arrived;
    * a start built with OH on both relaxes into water on the metal, which the campaign does not
      list: it is held, and the record files it under its pattern all the same;
    * a start built as OH on the metal ends in exactly the structure of the hop, at its energy: a
      repeat of that minimum.

    Then a campaign built on the surface with OH on the metal copies the finished calculations,
    and a copy of the coverage campaign with another INCAR_final is not comparable.

    The formation free energies at 0 V vs RHE (:attr:`TARGETS`): OH on the metal 0.8 eV (the hop
    0.7), O on it 2.3, H on the bridge 0.4, water on the metal -0.25. From the accepted structures
    OH on the metal is stable up to 1.6 V and O above; the held water lies 0.05 eV above OH at 1 V.
    """

    # formation free energy (eV, 0 V vs RHE, pH 0, screening level) by the O and H a state adds
    TARGETS = {(0, 0): 0.0, (0, 1): 0.4, (1, 1): 0.8, (1, 0): 2.3, (1, 2): -0.25}

    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp())
        cls.env = patch.dict(os.environ, {"MECHANET_CONFIG_DIR": str(cls.tmp / "config")})
        cls.env.start()
        project = cls.tmp / "ruo2"
        shutil.copytree(RUO2, project, ignore=shutil.ignore_patterns("campaign"))
        data = yaml.safe_load((project / "project.yaml").read_text())
        fake = cls.tmp / "fake_vasp.py"
        fake.write_text(FAKE_VASP)
        data["scope"]["families"] = ["aem"]
        data["scope"]["coverage"] = {
            "sites": ["a0016", "m0038"],
            "max_changed_sites": None,
            "states": {"bridge": ["O", "OH"], "open_metal": ["empty", "OH", "O"]},
        }
        data["vasp"] = {
            "potcars": write_potcars(cls.tmp, ("Ru", "O", "H")),
            "magmom_by_element": None,
            "command": [sys.executable, "-I", str(fake)],
        }
        data["frequency"] = {"central": "final"}
        data["thermodynamics"]["references"] = "inputs/references.json"
        (project / "project.yaml").write_text(yaml.safe_dump(data, sort_keys=False))
        (project / "inputs" / "references.json").write_text(json.dumps(REFERENCES))
        cls.project, cls.coverage = project, project / "coverage"
        code, _, err = run("--json", "generate", project, "--coverage")
        assert code == 0, err
        network = read_json(cls.coverage / "network.json")
        by_pattern = {tuple(sorted(n["occupancy"].items())): n for n in network["nodes"] if not n.get("computed_by")}
        for state in sorted((cls.coverage / "states").iterdir()):
            positions = read_poscar(state / "POSCAR").positions
            (state / "harmonic.json").write_text(
                json.dumps({"x0": positions.reshape(-1).tolist(), "K": (10.0 * np.eye(positions.size)).tolist()})
            )
        assert run("prepare", cls.coverage)[0] == 0
        oer = default_registry().reaction("oer")

        def shift(state, extra=0.0):
            delta = read_json(state / "state.json")["delta_atoms"]
            target = cls.TARGETS[(delta.get("O", 0), delta.get("H", 0))]
            (state / "ctl").mkdir(exist_ok=True)
            (state / "ctl" / "eshift_02_final").write_text(f"{energy_shift(state, oer, target, extra):.6f}")

        for state in sorted((cls.coverage / "states").iterdir()):
            shift(state)
        loaded = load_project(project / "project.yaml")
        plain = Builder(
            resolve_config(loaded, cluster=False),
            cls.tmp / "plain",
            base_dir=loaded["_dir"],
            registry=default_registry(),
        )

        def relax_into(state_id, pattern, rename, extra=0.0):
            state = cls.coverage / "states" / state_id
            shift(state, extra)
            assert run_state(state, through="final", execute=True)["status"] == "complete", state_id
            target = plain.structure(pattern, None)[0]
            where = dict(zip(target.ids, target.positions))
            ids = read_json(state / "state.json")["atom_ids"]
            contcar = state / "02_final" / "CONTCAR"
            relaxed = read_poscar(contcar)
            for k, atom in enumerate(ids):
                relaxed.positions[k] = where[rename.get(atom, atom)]
            write_poscar(contcar, relaxed)
            attempt = read_json(state / "02_final" / "attempt.json")
            recorded = attempt["output_hashes"]
            if isinstance(recorded.get("CONTCAR"), dict):
                recorded["CONTCAR"]["sha256"] = file_hash(contcar)
            else:
                recorded["CONTCAR"] = file_hash(contcar)
            write_json(state / "02_final" / "attempt.json", attempt)

        both = by_pattern[(("a0016", "OH"), ("m0038", "OH"))]
        oxo = by_pattern[(("a0016", "OH"), ("m0038", "O"))]
        hydroxo = by_pattern[(("m0038", "OH"),)]
        cls.water_state, cls.hop_state = both["state_ids"][0], oxo["state_ids"][0]
        cls.repeat_state = sorted(hydroxo["state_ids"])[0]
        cls.hydroxo_id = hydroxo["id"]
        relax_into(cls.water_state, {"m0038": "H2O"}, {"h_a0016": "w_m0038"})
        relax_into(cls.hop_state, {"m0038": "OH"}, {"h_a0016": "h_m0038"}, extra=-0.1)
        relax_into(cls.repeat_state, {"m0038": "OH"}, {}, extra=-0.1)
        done = {cls.water_state, cls.hop_state, cls.repeat_state}
        for state in sorted((cls.coverage / "states").iterdir()):
            if state.name not in done:
                assert run_state(state, through="final", execute=True)["status"] == "complete", state.name
        assert run("collect", cls.coverage)[0] == 0
        # a campaign on the surface with OH on the metal, built as before the record was asked: it
        # copies what the coverage finished
        code, out, err = run("--json", "generate", project, "--coverage", "--on", cls.hydroxo_id, "--build-known")
        assert code == 0, out + err
        cls.on_surface = project / f"coverage_on_{cls.hydroxo_id}"
        assert run("collect", cls.on_surface)[0] == 0
        # a copy of the coverage with another INCAR_final: its energies are not comparable
        cls.other = project / "coverage_other_incar"
        shutil.copytree(cls.coverage, cls.other)
        set_encut(cls.other / "inputs" / "INCAR_final", 600)
        cls.record = build_record(project)
        cls.drawn = build_record(project, window=(1.0, 1.8), scale="RHE")

    @classmethod
    def tearDownClass(cls):
        cls.env.stop()
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def main_group(self, record=None):
        return next(g for g in (record or self.record)["groups"] if "coverage" in g["campaigns"])

    def pattern(self, occupancy):
        group = self.main_group()
        return next(p for p in group["patterns"] if p["occupancy"] == occupancy)

    def test_campaigns_with_other_inputs_are_a_group_of_their_own(self):
        groups = {tuple(g["campaigns"]) for g in self.record["groups"]}
        self.assertEqual(groups, {("coverage", f"coverage_on_{self.hydroxo_id}"), ("coverage_other_incar",)})

    def test_every_calculation_once(self):
        group = self.main_group()
        filed = [(s["campaign"], s["state_id"]) for p in group["patterns"] for s in p["structures"]]
        self.assertEqual(len(filed), len(set(filed)))
        self.assertTrue(group["copies"])  # the campaign on the surface copied finished calculations
        copied = {(c["campaign"], c["state_id"]) for c in group["copies"]}
        self.assertFalse(copied & set(filed))
        self.assertTrue(all(c["copy_of"].startswith("coverage/") for c in group["copies"]))
        # one entry per pattern
        keys = [p["key"] for p in group["patterns"]]
        self.assertEqual(len(keys), len(set(keys)))
        # every finished relaxation of the coverage campaign is filed or listed with a reason
        coverage_states = {s["state_id"] for s in read_json(self.coverage / "analysis" / "states.json")["states"]}
        named = {s for c, s in filed if c == "coverage"} | {
            x["state_id"] for x in group["not_filed"] if x["campaign"] == "coverage"
        }
        self.assertEqual(named, coverage_states)

    def test_a_structure_counts_where_it_ended(self):
        hydroxo = self.pattern({"m0038": "OH"})
        lowest = hydroxo["structures"][0]
        self.assertEqual(lowest["state_id"], self.hop_state)
        self.assertEqual(lowest["how"], "arrived")
        self.assertEqual(hydroxo["minima"][0]["structures"][0]["state_id"], self.hop_state)
        water = self.pattern({"m0038": "H2O"})
        self.assertEqual([(s["state_id"], s["how"]) for s in water["structures"]], [(self.water_state, "held")])
        self.assertIn("H2O", water["label"])

    def test_a_repeat_of_a_minimum_is_counted_as_one(self):
        hydroxo = self.pattern({"m0038": "OH"})
        first = hydroxo["minima"][0]
        members = [s["state_id"] for s in first["structures"]]
        self.assertEqual(members[:1], [self.hop_state])
        self.assertIn(self.repeat_state, members)
        repeat = next(s for s in hydroxo["structures"] if s["state_id"] == self.repeat_state)
        self.assertEqual(repeat["minimum"], 0)
        self.assertEqual(repeat["compared"]["with"]["state_id"], self.hop_state)
        self.assertLess(repeat["compared"]["max_shift_A"], 0.01)
        self.assertGreaterEqual(hydroxo["n_repeats"], 1)
        self.assertEqual(hydroxo["n_minima"] + hydroxo["n_repeats"], hydroxo["n_structures"])

    def test_patterns_built_without_a_structure_of_their_own(self):
        # In the copy of the coverage campaign (a group of its own), the two patterns whose only start
        # relaxed into another pattern were visited and hold no structure: each says where it went.
        other = next(g for g in self.record["groups"] if g["campaigns"] == ["coverage_other_incar"])
        visited = {tuple(sorted(v["occupancy"].items())): v for v in other["visited_without_structure"]}
        oxo = visited[(("a0016", "OH"), ("m0038", "O"))]
        both = visited[(("a0016", "OH"), ("m0038", "OH"))]
        self.assertEqual((oxo["starts_built"], oxo["starts_finished"]), (1, 1))
        self.assertEqual(oxo["relaxed_into"], [self.pattern({"m0038": "OH"})["label"]])
        self.assertEqual(both["relaxed_into"], [self.pattern({"m0038": "H2O"})["label"]])
        # In the main group the campaign on the surface built new starts for them that have not run:
        # they wait, and the starts are counted per campaign.
        group = self.main_group()
        waiting = {tuple(sorted(w["occupancy"].items())): w for w in group["waiting"]}
        self.assertEqual(set(waiting), set(visited))
        self.assertTrue(all(w["starts_finished"] == 1 < w["starts_built"] for w in waiting.values()))
        self.assertEqual(sum(group["unfinished"].values()), sum(w["starts_built"] - 1 for w in waiting.values()))
        self.assertEqual(set(group["unfinished"]), {f"coverage_on_{self.hydroxo_id}"})
        # a copied start counts once among the starts of its pattern
        self.assertEqual(self.pattern({"m0038": "OH"})["starts_built"], 1)

    def test_the_command_writes_the_tables(self):
        out = self.tmp / "record_out"
        code, text, err = run("--json", "record", self.project, "--out", out)
        self.assertEqual(code, 0, err)
        result = json.loads(text)
        self.assertEqual(len(result["groups"]), 2)
        for name in ("record.json", "patterns.csv", "structures.csv"):
            self.assertTrue((out / name).is_file(), name)
        code, text, err = run("record", self.project, "--out", out)
        self.assertEqual(code, 0, err)
        self.assertIn("repeats of a minimum already found", text)
        self.assertIn("Group 1 of 2", text)

    def test_no_campaign_is_changed(self):
        before = {p: file_hash(p) for p in self.coverage.rglob("*") if p.is_file()}
        write_record(build_record(self.project), self.tmp / "again")
        after = {p: file_hash(p) for p in self.coverage.rglob("*") if p.is_file()}
        self.assertEqual(before, after)

    def test_a_campaign_not_collected_counts_with_its_starts(self):
        fresh = self.tmp / "fresh_project"
        shutil.copytree(self.project, fresh, ignore=shutil.ignore_patterns("analysis"))
        record = build_record(fresh)
        self.assertEqual(
            sorted(record["not_collected"]),
            sorted(["coverage", f"coverage_on_{self.hydroxo_id}", "coverage_other_incar"]),
        )
        self.assertEqual(record["left_out"], [])
        group = next(g for g in record["groups"] if "coverage" in g["campaigns"])
        # no structure is read, every start is waiting
        self.assertEqual((group["n_structures"], group["patterns"]), (0, []))
        self.assertEqual(group["counts"]["attempted"], group["counts"]["attempted_only_waiting"])
        self.assertGreater(group["counts"]["attempted"], 0)

    def test_one_campaign_alone_draws_its_own_pourbaix(self):
        """The gate of the joint diagram: from the coverage campaign alone, the accepted structures
        give the stable surfaces and the candidates of `mechanet pourbaix --screening` of it."""
        _, group = self.assert_same_as_pourbaix(self.project, self.coverage, (1.0, 1.8))
        accepted = group["diagram"]["scenarios"]["accepted"]
        self.assertEqual([row["sites"] for row in accepted["candidates"]], ["m0038:OH", "m0038:O"])
        self.assertAlmostEqual(accepted["candidates"][0]["stable_to_V"], 1.6, delta=0.01)
        self.assertEqual(group["diagram"]["level"], "CHE_screening_final_E0_plus_tabulated_adsorbate_ZPE_TS")

    def test_held_structures_are_a_scenario_of_their_own(self):
        """Water on the metal is known only from a held structure: it is in the second diagram, not
        in the first, and where it is a candidate it says where its energy comes from."""
        diagram = self.main_group(self.drawn)["diagram"]
        accepted, held = diagram["scenarios"]["accepted"], diagram["scenarios"]["with_held"]
        self.assertNotIn("m0038:H2O", [line["sites"] for line in accepted["lines"]])
        water = next(row for row in held["candidates"] if row["sites"] == "m0038:H2O")
        self.assertEqual((water["energy_from"]["how"], water["energy_from"]["accepted"]), ("held", False))
        self.assertIs(water["in_domain"], False)
        self.assertAlmostEqual(water["above_stable_eV"], 0.05, delta=0.01)
        self.assertEqual([s["sites"] for s in accepted["stable"]], ["a0016:OH", "native", "m0038:OH", "m0038:O"])
        self.assertEqual([s["sites"] for s in held["stable"]], ["m0038:H2O", "m0038:OH", "m0038:O"])
        self.assertIn("Counting the held structures adds the candidates m0038:H2O.", diagram["differences"])
        # the campaign on the surface copied the calculations and ran nothing new: the joint diagram
        # is that of the coverage campaign alone
        alone = build_record(self.project, only=[self.coverage], window=(1.0, 1.8), scale="RHE")
        self.assertEqual(alone["groups"][0]["diagram"]["scenarios"], diagram["scenarios"])

    def test_the_command_draws_the_diagram(self):
        out = self.tmp / "record_window"
        code, text, err = run(
            "record", self.project, "--only", self.coverage, "--window", "1.0:1.8", "--scale", "RHE", "--out", out
        )
        self.assertEqual(code, 0, err)
        self.assertIn("candidates between 1 and 1.8 V", text)
        self.assertIn("[energy from a held structure]", text)
        self.assertIn("Counting the held structures changes the stable surfaces", text)
        with (out / "candidates.csv").open(encoding="utf-8") as stream:
            rows = list(csv.DictReader(stream))
        self.assertEqual({row["scenario"] for row in rows}, {"accepted", "with_held"})
        water = next(row for row in rows if row["sites"] == "m0038:H2O")
        self.assertEqual(
            (water["energy_how"], water["energy_accepted"], water["in_declared_states"]), ("held", "no", "no")
        )
        # the settings of the diagram need the diagram
        code, _, err = run("record", self.project, "--margin", "0.3")
        self.assertEqual(code, 2)
        self.assertIn("--window", err)

    def test_only_the_campaigns_named_and_what_was_read_of_them(self):
        record = build_record(self.project, only=[self.coverage])
        self.assertEqual(record["selection"], "the campaigns named")
        (group,) = record["groups"]
        self.assertEqual(group["campaigns"], ["coverage"])
        (source,) = group["sources"]
        self.assertEqual(set(source["sha256"]), {"analysis/states.json", "network.json", "config.json", "sites.json"})
        for name, digest in source["sha256"].items():
            self.assertEqual(digest, file_hash(self.coverage / name), name)
        self.assertEqual(self.record["selection"], "every campaign of the project")

    def test_the_counts_a_statement_about_a_search_rests_on(self):
        group = self.main_group()
        counts = group["counts"]
        self.assertEqual(counts["observed"], len(group["patterns"]))
        self.assertEqual(
            counts["attempted"],
            counts["attempted_and_observed"]
            + counts["attempted_only_every_start_elsewhere"]
            + counts["attempted_only_waiting"],
        )
        self.assertEqual(counts["known"], counts["attempted"] + counts["observed_only"])
        # water on the metal was observed only: no start was built as it
        self.assertFalse(self.pattern({"m0038": "H2O"})["started_directly"])
        self.assertEqual(counts["observed_only"], 1)
        # in the copy with another INCAR the two patterns whose start went elsewhere hold no structure
        other = next(g for g in self.record["groups"] if g["campaigns"] == ["coverage_other_incar"])
        self.assertEqual(other["counts"]["attempted_only_every_start_elsewhere"], 2)
        self.assertEqual(other["counts"]["attempted_only_waiting"], 0)
        # where the energy of a pattern comes from, and what its structures were built from
        hydroxo = self.pattern({"m0038": "OH"})
        self.assertEqual((hydroxo["lowest"]["state_id"], hydroxo["lowest"]["how"]), (self.hop_state, "arrived"))
        self.assertEqual(hydroxo["parents"], ["the slab file"])
        self.assertGreaterEqual(hydroxo["start_families"], 1)

    def test_patterns_outside_the_declared_site_states(self):
        group = self.main_group()
        self.assertEqual([d["campaign"] for d in group["domain"]], ["coverage", f"coverage_on_{self.hydroxo_id}"])
        self.assertIs(self.pattern({"m0038": "H2O"})["in_domain"], False)
        for occupancy in ({}, {"m0038": "OH"}, {"m0038": "O"}, {"a0016": "OH"}):
            self.assertIs(self.pattern(occupancy)["in_domain"], True, occupancy)
        code, text, err = run("record", self.project, "--out", self.tmp / "domain")
        self.assertEqual(code, 0, err)
        self.assertIn("outside the site states its coverage campaigns declare: 1 observed pattern (m0038:H2O)", text)

    # Rounds of the coverage. A round is a new campaign that asks the record first: a surface that a
    # comparable campaign of the project has started or computed is not built again, under neither
    # of its names (RuO2(110) has one lattice translation: a0016 -> a0019, m0038 -> m0046). Each
    # test works on a copy of the project.

    WITH_WATER = {"bridge": ["O", "OH"], "open_metal": ["empty", "OH", "O", "H2O"]}

    def project_copy(self, name, states=None, sites=None):
        """A copy of the project and its campaigns, with other states or sites of scope.coverage."""
        copy = self.tmp / name
        shutil.copytree(self.project, copy)
        data = yaml.safe_load((copy / "project.yaml").read_text())
        if states is not None:
            data["scope"]["coverage"]["states"] = states
        if sites is not None:
            data["scope"]["coverage"]["sites"] = sites
        (copy / "project.yaml").write_text(yaml.safe_dump(data, sort_keys=False))
        return copy

    @staticmethod
    def nodes(campaign):
        """{changed sites: node} of the intermediates a campaign computes (no shifted copies)."""
        network = read_json(Path(campaign) / "network.json")
        return {tuple(sorted(n["occupancy"].items())): n for n in network["nodes"] if not n.get("computed_by")}

    def test_a_round_builds_only_what_is_new(self):
        """Water on the metal added to the states: of the eight surfaces, seven are known (water
        itself from a held structure, two from starts that relaxed elsewhere or are still running)
        and one is new."""
        project = self.project_copy("round_new", states=self.WITH_WATER)
        code, text, err = run("generate", project, "--coverage", "--count")
        self.assertEqual(code, 0, err)
        self.assertIn("7 already started or computed in other campaigns of the project, 1 new", text)
        code, out, err = run("--json", "generate", project, "--coverage", "--out", project / "round2")
        self.assertEqual(code, 0, err)
        known = json.loads(out)["known_elsewhere"]
        self.assertEqual((known["intermediates"], known["observed"], known["running"]), (7, 5, 2))
        hydroxo = f"coverage_on_{self.hydroxo_id}"
        self.assertEqual(known["sources"]["comparable"], ["coverage", hydroxo])
        self.assertEqual(
            known["sources"]["not_comparable"],
            [{"campaign": "coverage_other_incar", "differs": ["INCAR_final (ENCUT)"]}],
        )
        nodes = self.nodes(project / "round2")
        built = sorted(key for key, node in nodes.items() if node["state_ids"])
        self.assertEqual(built, [(("a0016", "OH"), ("m0038", "H2O"))])
        water = nodes[(("m0038", "H2O"),)]
        self.assertEqual(
            water["known_elsewhere"],
            {"how": "observed", "sites": "m0038:H2O", "campaign": "coverage", "state_id": self.water_state},
        )
        self.assertFalse((project / "round2" / "states" / "ref").exists())  # the slab as given is known too
        # the text says what was left out (in another copy: here the new surface has been started now)
        other = self.project_copy("round_new_text", states=self.WITH_WATER)
        code, text, err = run("generate", other, "--coverage", "--out", other / "round2")
        self.assertEqual(code, 0, err)
        self.assertIn("7 surfaces were left out: started or computed in another campaign of the project", text)
        self.assertIn("not compared: coverage_other_incar was built with another INCAR_final", text)

    def test_a_shifted_copy_of_a_known_surface_is_known(self):
        project = self.project_copy("round_shifted", sites=["a0019", "m0046"])
        code, text, err = run("generate", project, "--coverage", "--count")
        self.assertEqual(code, 0, err)
        self.assertIn("6 already started or computed in other campaigns of the project, 0 new", text)
        code, _, err = run("generate", project, "--coverage", "--out", project / "shifted")
        self.assertEqual(code, 2)
        self.assertIn("nothing new to build", err)
        self.assertFalse((project / "shifted").exists())  # nothing is left behind
        # a known surface is known under both of its names
        known, _ = known_surfaces(project)
        self.assertIn(Builder._node_key({"m0038": "OH"}, None), known)
        self.assertIn(Builder._node_key({"m0046": "OH"}, None), known)
        self.assertIn(Builder._node_key({"m0046": "H2O"}, None), known)  # the held water, shifted
        self.assertNotIn(Builder._node_key({"a0016": "OH", "m0038": "H2O"}, None), known)

    def test_other_parallelization_for_the_next_round_changes_nothing(self):
        """KPAR and NCORE for another machine, and another NELM: round 1 stays comparable, so the next
        round builds only the new surface, and the record keeps the rounds in one group."""
        project = self.project_copy("round_kpar", states=self.WITH_WATER)
        data = yaml.safe_load((project / "project.yaml").read_text())
        data["vasp"]["common_overrides"] = {"KPAR": 2, "NCORE": 16, "NELM": 99}
        (project / "project.yaml").write_text(yaml.safe_dump(data, sort_keys=False))
        code, text, err = run("generate", project, "--coverage", "--count")
        self.assertEqual(code, 0, err)
        self.assertIn("7 already started or computed in other campaigns of the project, 1 new", text)
        code, out, err = run("--json", "generate", project, "--coverage", "--out", project / "round2")
        self.assertEqual(code, 0, err)
        self.assertEqual(json.loads(out)["known_elsewhere"]["intermediates"], 7)
        groups = [g["campaigns"] for g in build_record(project)["groups"]]
        self.assertIn(["coverage", f"coverage_on_{self.hydroxo_id}", "round2"], groups)

    def test_campaigns_with_other_dft_inputs_are_not_asked(self):
        project = self.project_copy("round_other_incar")
        set_encut(project / "inputs" / "INCAR_final", 610)
        code, out, err = run("--json", "generate", project, "--coverage", "--out", project / "other")
        self.assertEqual(code, 0, err)
        known = json.loads(out)["known_elsewhere"]
        self.assertEqual((known["intermediates"], known["sources"]["comparable"]), (0, []))
        self.assertEqual(
            {entry["campaign"]: entry["differs"] for entry in known["sources"]["not_comparable"]},
            {
                name: ["INCAR_final (ENCUT)"]
                for name in ("coverage", f"coverage_on_{self.hydroxo_id}", "coverage_other_incar")
            },
        )
        self.assertTrue(all(node["state_ids"] for node in self.nodes(project / "other").values()))

    def test_a_surface_started_in_one_round_is_not_built_in_the_next(self):
        project = self.project_copy("two_rounds", states=self.WITH_WATER)
        self.assertEqual(run("generate", project, "--coverage", "--out", project / "round2")[0], 0)
        # round2 has not run, and has not been collected: its start of the new surface counts all the same
        code, _, err = run("generate", project, "--coverage", "--out", project / "round3")
        self.assertEqual(code, 2)
        self.assertIn("nothing new to build", err)
        record = build_record(project)
        self.assertEqual(record["not_collected"], ["round2"])
        group = next(g for g in record["groups"] if "round2" in g["campaigns"])
        waiting = {tuple(sorted(w["occupancy"].items())): w for w in group["waiting"]}
        new = (("a0016", "OH"), ("m0038", "H2O"))
        self.assertEqual(waiting[new]["starts_built"], len(self.nodes(project / "round2")[new]["state_ids"]))
        # --build-known builds every surface again, as before
        code, out, err = run("--json", "generate", project, "--coverage", "--out", project / "round3", "--build-known")
        self.assertEqual(code, 0, err)
        self.assertNotIn("known_elsewhere", json.loads(out))
        self.assertTrue(all(node["state_ids"] for node in self.nodes(project / "round3").values()))
        # the diagram of a round alone would leave the known surfaces out: pourbaix says where to look
        code, _, err = run("pourbaix", project / "round2", "--screening")
        self.assertEqual(code, 2)
        self.assertIn("mechanet record --window", err)
        # and validate says nothing about the surfaces left out on purpose
        code, out, err = run("--json", "validate", project / "round2")
        self.assertEqual(code, 0, err)
        result = json.loads(out)
        self.assertTrue(result["valid"])
        self.assertFalse([w for w in result["warnings"] if "no realizable geometry" in w])

    # A campaign for a mechanism takes over what the project computed: an intermediate is copied, or
    # started from a lower structure that a start built as another intermediate relaxed into.

    @staticmethod
    def farthest(start, relaxed):
        """Largest distance from an atom of ``start`` to the nearest atom of its element in ``relaxed``."""
        worst = 0.0
        for symbol, position in zip(start.symbols, start.positions):
            near = min(
                float(np.linalg.norm(minimum_image(position - other, start.cell)))
                for theirs, other in zip(relaxed.symbols, relaxed.positions)
                if theirs == symbol
            )
            worst = max(worst, near)
        return worst

    def without_the_repeat(self):
        """structures_by_key without the start of OH on the metal that ended in the hop's structure, its
        only start: OH on the metal is then known from the hop alone, a start built as another."""
        real = record_module.structures_by_key

        def found(*args, **kwargs):
            structures, sources = real(*args, **kwargs)
            return {k: [e for e in v if e["state_id"] != self.repeat_state] for k, v in structures.items()}, sources

        return patch("mechanet.record.structures_by_key", side_effect=found)

    def copied_from(self, campaign, node):
        return {
            Path(read_json(campaign / "states" / sid / "imported.json")["campaign"]).name for sid in node["state_ids"]
        }

    def test_a_mechanism_campaign_takes_over_what_the_project_computed(self):
        """The adsorbate evolution on the slab as given: OH and O on the metal and the slab are copied
        from the coverage. OH on the metal has a start of its own that ended in the hop's structure, at
        its energy: nothing lies lower elsewhere, so its own calculations are copied."""
        project = self.project_copy("mechanism")
        code, out, err = run("--json", "generate", project, "--out", project / "mech")
        self.assertEqual(code, 0, err)
        taken = json.loads(out)["taken_over"]
        campaign = project / "mech"
        nodes = self.nodes(campaign)
        for occupancy in ((("m0038", "OH"),), (("m0038", "O"),), ()):
            self.assertEqual(self.copied_from(campaign, nodes[occupancy]), {"coverage"}, occupancy)
        self.assertIn(self.repeat_state, nodes[(("m0038", "OH"),)]["state_ids"])
        self.assertEqual((taken["copied_from"], taken["started_from_found"]), (["coverage"], []))
        self.assertEqual(taken["sources"]["comparable"], ["coverage", f"coverage_on_{self.hydroxo_id}"])
        # the copies the campaign on the surface holds are not copied twice: they come from the coverage
        copies = [
            sid
            for n in nodes.values()
            for sid in n["state_ids"]
            if (campaign / "states" / sid / "imported.json").is_file()
        ]
        self.assertEqual(len(copies), len(set(copies)))
        # what no campaign has is built afresh
        fresh = [n for n in nodes.values() if n["state_ids"] and not n.get("imported_from")]
        self.assertTrue(fresh)
        self.assertFalse(
            any((campaign / "states" / sid / "imported.json").exists() for n in fresh for sid in n["state_ids"])
        )

    def test_a_lower_structure_found_elsewhere_gives_the_start(self):
        project = self.project_copy("mechanism_found")
        with self.without_the_repeat():
            code, out, err = run("--json", "generate", project, "--out", project / "mech")
        self.assertEqual(code, 0, err)
        taken = json.loads(out)["taken_over"]
        campaign = project / "mech"
        hydroxo = self.nodes(campaign)[(("m0038", "OH"),)]
        (start_id,) = hydroxo["state_ids"]
        state = campaign / "states" / start_id
        meta = read_json(state / "state.json")
        self.assertEqual(meta["seeded_from"]["state_id"], self.hop_state)
        self.assertTrue(meta["seeded_from"]["structure"].startswith("a lower structure of this intermediate"))
        self.assertFalse((state / "02_final").exists())  # a start, relaxed again here
        self.assertFalse((state / "imported.json").exists())
        hop = read_poscar(project / "coverage" / "states" / self.hop_state / "02_final" / "CONTCAR")
        self.assertLess(self.farthest(read_poscar(state / "POSCAR"), hop), 1e-6)  # atom for atom
        (entry,) = taken["started_from_found"]
        self.assertEqual((entry["node_id"], entry["structure"]), (hydroxo["id"], f"coverage/{self.hop_state}"))
        self.assertEqual((entry["start"], entry["own_state_id"], entry["own_energy_eV"]), (start_id, None, None))
        self.assertEqual(taken["not_copied"], [])  # no calculation of its own to leave behind
        # the text says it
        other = self.project_copy("mechanism_found_text")
        with self.without_the_repeat():
            code, text, err = run("generate", other, "--out", other / "mech")
        self.assertEqual(code, 0, err)
        self.assertIn("1 intermediate starts from a lower structure that a start built as another intermediate", text)

    def test_a_lower_structure_that_cannot_be_renamed_is_not_taken(self):
        project = self.project_copy("mechanism_not_renamed")
        with (
            self.without_the_repeat(),
            patch("mechanet.surfaces.found_positions", side_effect=ValueError("the atoms on m0038 do not match")),
        ):
            code, out, err = run("--json", "generate", project, "--out", project / "mech")
        self.assertEqual(code, 0, err)
        taken = json.loads(out)["taken_over"]
        hydroxo = self.nodes(project / "mech")[(("m0038", "OH"),)]
        # nothing of its own to copy either: it gets fresh starts, as without the project
        self.assertTrue(hydroxo["state_ids"])
        for sid in hydroxo["state_ids"]:
            self.assertFalse((project / "mech" / "states" / sid / "imported.json").exists())
            self.assertNotIn("seeded_from", read_json(project / "mech" / "states" / sid / "state.json"))
        (entry,) = taken["not_renamed"]
        self.assertEqual(
            entry,
            {
                "node_id": hydroxo["id"],
                "structure": f"coverage/{self.hop_state}",
                "reason": "the atoms on m0038 do not match",
            },
        )

    def test_build_known_takes_over_nothing(self):
        project = self.project_copy("mechanism_as_before")
        code, out, err = run("--json", "generate", project, "--out", project / "mech", "--build-known")
        self.assertEqual(code, 0, err)
        self.assertNotIn("taken_over", json.loads(out))
        campaign = project / "mech"
        self.assertFalse(list(campaign.glob("states/*/imported.json")))
        self.assertTrue(all(n["state_ids"] for n in self.nodes(campaign).values()))


class ScenarioTests(unittest.TestCase):
    """Which structures each diagram counts: the accepted ones, and with them the held ones whose
    reading does not rest on one number."""

    def test_a_held_structure_read_on_one_number_counts_in_neither(self):
        def structure(state, energy, accepted, note=False):
            how = "own" if accepted else "held"
            return {
                "campaign": "c",
                "state_id": state,
                "energy_eV": energy,
                "how": how,
                "accepted": accepted,
                "reading_note": note,
            }

        def pattern(key, sites, structures):
            return {
                "key": key,
                "sites": sites,
                "label": sites,
                "occupancy": {} if sites == "native" else {"m1": sites[3:]},
                "coupling": None,
                "delta_atoms": {},
                "in_domain": True,
                "structures": structures,
            }

        group = {
            "patterns": [
                pattern("k0", "native", [structure("ref", 0.0, True)]),
                pattern("k1", "m1:OH", [structure("a", -1.0, False, note=True), structure("b", -0.5, False)]),
                pattern("k2", "m1:O", [structure("c", -2.0, False, note=True)]),
            ]
        }
        by_key = {p["key"]: p for p in group["patterns"]}

        def lines_of(lowest, reference):
            return [
                {
                    "node_id": by_key[key]["sites"],
                    "label": by_key[key]["sites"],
                    "A_eV": s["energy_eV"] - lowest[reference]["energy_eV"],
                    "B_eV_per_V": 0.0,
                    "C_eV_per_pH": 0.0,
                    "electrons": 0,
                    "product_steps": [],
                    "transient": None,
                }
                for key, s in lowest.items()
            ]

        def lines(scenario):
            drawn = _scenario(group, scenario, lines_of, (0.0, 1.0), 0.2, (0.0, 1.0), "SHE", 0.0, Conditions())
            return {line["sites"]: line["A_eV"] for line in drawn["lines"]}

        self.assertEqual(lines("accepted"), {"native": 0.0})
        self.assertEqual(lines("with_held"), {"native": 0.0, "m1:OH": -0.5})


@unittest.skipIf(os.environ.get("MECHANET_SKIP_SLOW"), "slow plugin workflow disabled by environment")
class SecondSurfaceTests(GateMixin, unittest.TestCase):
    """Another surface and reaction: H on three top sites of Pt(111) with the HER plugin
    (examples/plugins/her.py), every pattern relaxed with the synthetic VASP. H binds by 0.10 eV and
    every two H repel each other by 0.08 eV (each structure is also shifted by a few meV of its own,
    so that no two lines tie); forming a pattern takes up one H+ + e- per H."""

    BINDING, REPULSION = -0.10, 0.08

    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp())
        cls.env = patch.dict(os.environ, {"MECHANET_CONFIG_DIR": str(cls.tmp / "config")})
        cls.env.start()
        project = cls.tmp / "pt"
        shutil.copytree(PT, project)
        data = yaml.safe_load((project / "project.yaml").read_text())
        fake = cls.tmp / "fake_vasp.py"
        fake.write_text(FAKE_VASP)
        data.update(reaction="her", plugins=[str(HER)])
        data["scope"]["families"] = ["her_volmer_heyrovsky"]
        data["scope"]["coverage"] = {
            "sites": ["m0010", "m0011", "m0012"],
            "max_changed_sites": None,
            "states": {"open_metal": ["empty", "H"]},
        }
        data["vasp"] = {
            "potcars": write_potcars(cls.tmp, ("Pt", "H")),
            "magmom_by_element": None,
            "command": [sys.executable, "-I", str(fake)],
        }
        data["frequency"] = {"central": "final"}
        data["thermodynamics"] = {"references": "inputs/references.json", "pH": 0}
        (project / "project.yaml").write_text(yaml.safe_dump(data, sort_keys=False))
        (project / "inputs" / "references.json").write_text(
            json.dumps({"references": {"H2": REFERENCES["references"]["H2"]}})
        )
        cls.project, cls.coverage = project, project / "coverage"
        code, _, err = run("--json", "generate", project, "--coverage")
        assert code == 0, err
        her = default_registry([HER]).reaction("her")
        for number, state in enumerate(sorted((cls.coverage / "states").iterdir())):
            n = read_json(state / "state.json")["delta_atoms"].get("H", 0)
            own = 0.0 if state.name == "ref" else 0.004 * (number + 1)
            target = cls.BINDING * n + cls.REPULSION * n * (n - 1) / 2 + own
            (state / "ctl").mkdir(exist_ok=True)
            (state / "ctl" / "eshift_02_final").write_text(f"{energy_shift(state, her, target):.6f}")
            positions = read_poscar(state / "POSCAR").positions
            (state / "harmonic.json").write_text(
                json.dumps({"x0": positions.reshape(-1).tolist(), "K": (10.0 * np.eye(positions.size)).tolist()})
            )
        assert run("prepare", cls.coverage)[0] == 0
        for state in sorted((cls.coverage / "states").iterdir()):
            assert run_state(state, through="final", execute=True)["status"] == "complete", state.name
        assert run("collect", cls.coverage)[0] == 0
        cls.record = build_record(project, window=(-0.2, 0.2), scale="RHE")

    @classmethod
    def tearDownClass(cls):
        cls.env.stop()
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_one_campaign_alone_draws_its_own_pourbaix(self):
        self.assert_same_as_pourbaix(self.project, self.coverage, (-0.2, 0.2))

    def test_every_structure_once_and_the_lines_of_a_cathodic_reaction(self):
        (group,) = self.record["groups"]
        rows = read_json(self.coverage / "analysis" / "states.json")["states"]
        finished = {row["state_id"] for row in rows if row.get("energy_final_e0_eV") is not None}
        filed = [s["state_id"] for p in group["patterns"] for s in p["structures"]]
        self.assertEqual(len(filed), len(set(filed)))
        self.assertEqual(set(filed) | {x["state_id"] for x in group["not_filed"]}, finished)
        self.assertEqual(group["counts"]["observed_only"], 0)
        self.assertTrue(all(p["in_domain"] for p in group["patterns"]))
        patterns = {p["sites"]: p for p in group["patterns"]}
        accepted = group["diagram"]["scenarios"]["accepted"]
        for line in accepted["lines"]:  # B = n_H: forming a pattern takes up one H+ + e- per H
            n = patterns[line["sites"]]["delta_atoms"]["H"]
            self.assertEqual((line["B_eV_per_V"], line["electrons"]), (n, -n), line["sites"])
        # more H at more negative potentials; a pattern left out gives H2 off downhill (Tafel), and
        # only three H on neighbours can (two H on the three sites lie 0.12 eV below none)
        counts = [patterns[s["sites"]]["delta_atoms"]["H"] for s in accepted["stable"]]
        self.assertEqual(counts, sorted(counts, reverse=True))
        self.assertEqual(counts[-1], 0)
        self.assertTrue(all(patterns[x["sites"]]["delta_atoms"]["H"] == 3 for x in accepted["left_out"]))
        self.assertEqual(group["diagram"]["differences"], [])  # nothing is held


if __name__ == "__main__":
    unittest.main()
