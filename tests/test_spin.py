"""Spin campaigns (`mechanet generate --spin`, mechanet.spin).

A finished structure is started again at its relaxed positions from other starting moments: one
start per metal and moment, every other atom from the moment it ended with. Unit tests of the
starts of one structure; then RuO2(110) with the synthetic VASP, whose runs end with the moments
they start from (follow_magmom): a coverage campaign run and collected, a spin campaign from one
of its structures, the MAGMOM of each start, the record filing what the starts reach under the
pattern of that structure, a campaign on that surface starting from the lower solution, a second
spin campaign from a spin structure, and what --count, the names and the refusals say.
"""

import contextlib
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

from mechanet.cli import main
from mechanet.fileio import read_json
from mechanet.record import build_record
from mechanet.runner import run_state
from mechanet.spin import REFERENCE_NOT_STARTED, parse_metals, parse_moments, site_metals, variants
from mechanet.structure import read_poscar

ROOT = Path(__file__).resolve().parents[1]
RUO2 = ROOT / "examples" / "ruo2_110"


def run(*args):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = main([str(a) for a in args])
    return code, out.getvalue(), err.getvalue()


class TestStartsOfOneStructure(unittest.TestCase):
    names = ["a0038", "a0046", "m0038", "h_m0038"]
    symbols = ["Ru", "Ru", "O", "H"]
    present = {"a0038": 1.02, "a0046": -0.98, "m0038": 0.31, "h_m0038": 0.0}

    def test_one_start_per_metal_and_moment(self):
        starts, skipped = variants(self.names, self.symbols, self.present, ["a0038", "a0046"], {"Ru": [3.0, 1.2, 0.0]})
        # each start keeps the sign of its atom; 1.2 lies within 0.5 muB of both moments: the state they are in
        self.assertEqual(
            [(s["atom"], s["start"]) for s in starts], [("a0038", 3.0), ("a0038", 0.0), ("a0046", -3.0), ("a0046", 0.0)]
        )
        self.assertEqual([s["atom"] for s in skipped], ["a0038", "a0046"])
        self.assertTrue(all("within 0.5 muB" in s["reason"] for s in skipped))

    def test_every_other_atom_starts_from_the_moment_it_ended_with(self):
        starts, _ = variants(self.names, self.symbols, self.present, ["a0038"], {"Ru": [3.0]})
        self.assertEqual(starts[0]["values"], {"a0038": 3.0, "a0046": -0.98, "m0038": 0.31, "h_m0038": 0.0})
        self.assertEqual(starts[0]["was"], 1.02)

    def test_lower_only_and_the_factor_on_the_others(self):
        starts, skipped = variants(
            self.names, self.symbols, self.present, ["a0038"], {"Ru": [3.0, 0.0]}, lower=True, factor={"Ru": 1.2}
        )
        self.assertEqual([s["start"] for s in starts], [0.0])
        self.assertAlmostEqual(starts[0]["values"]["a0046"], -1.176)
        self.assertAlmostEqual(starts[0]["values"]["m0038"], 0.31)  # no factor for O: 1
        self.assertIn("--lower", skipped[0]["reason"])

    def test_an_element_without_moments_and_an_atom_the_structure_lacks(self):
        starts, skipped = variants(self.names, self.symbols, self.present, ["a0038", "m0038"], {"Ru": [3.0]})
        self.assertEqual([s["atom"] for s in starts], ["a0038"])
        self.assertEqual(skipped, [{"atom": "m0038", "element": "O", "reason": "no --moments for O"}])
        with self.assertRaisesRegex(ValueError, "no atom a9999"):
            variants(self.names, self.symbols, self.present, ["a9999"], {"Ru": [3.0]})

    def test_the_moments_and_metals_as_written(self):
        self.assertEqual(
            parse_moments(["Ru=3,1,0", "Ir=2,1", "Ru=1,0.5"]), {"Ru": [3.0, 1.0, 0.0, 0.5], "Ir": [2.0, 1.0]}
        )
        for bad in ("Ru", "Ru=", "=1", "Ru=a", "Ru=-1", "Ru=,"):
            with self.assertRaises(ValueError, msg=bad):
                parse_moments([bad])
        self.assertEqual(parse_metals(" a0038, a0046,,"), ["a0038", "a0046"])
        self.assertEqual(parse_metals(None), [])

    def test_the_metals_of_the_open_metal_sites(self):
        # a site without `metal:` has the atom the builder takes for it: "a" and its number
        sites = [
            {"id": "m0038", "kind": "open_metal", "metal": "a0038"},
            {"id": "m0046", "kind": "open_metal"},
            {"id": "a0016", "kind": "bridge"},
        ]
        self.assertEqual(site_metals({"sites": sites}), ["a0038", "a0046"])


@unittest.skipIf(os.environ.get("MECHANET_SKIP_SLOW"), "slow workflow disabled by environment")
class TestSpinCampaign(unittest.TestCase):
    """One coverage campaign on RuO2(110) (sites a0016 and m0038), run so that every structure ends
    with the moments it started from (Ru 1 muB). Its structure with OH on m0038 is started again
    with Ru at 3 and 0 muB: two starts for each metal of the open-metal sites (a0038, a0046). The
    start that varies a0046 to 0 muB is made the lowest. Then a campaign on that surface from the
    spin campaign, and a second spin campaign from its lowest structure."""

    LOWER_BY = 0.2

    @classmethod
    def settle(cls, state, shift=None):
        """Forces vanish where the start is (harmonic model); the run ends with its starting moments."""
        positions = read_poscar(state / "POSCAR").positions
        (state / "harmonic.json").write_text(
            json.dumps({"x0": positions.reshape(-1).tolist(), "K": (10.0 * np.eye(positions.size)).tolist()})
        )
        (state / "ctl").mkdir(exist_ok=True)
        (state / "ctl" / "follow_magmom").write_text("")
        if shift is not None:
            (state / "ctl" / "eshift_02_final").write_text(f"{shift:.6f}")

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
        data["scope"]["coverage"] = {
            "sites": ["a0016", "m0038"],
            "max_changed_sites": None,
            "states": {"bridge": ["O", "OH"], "open_metal": ["empty", "OH", "O"]},
        }
        data["vasp"] = {
            "potcars": write_potcars(cls.tmp, ("Ru", "O", "H")),
            "magmom_by_element": {"O": 0.0, "Ru": 1.0, "H": 0.0},
            "command": [sys.executable, "-I", str(fake)],
        }
        data["frequency"] = {"central": "final"}
        (project / "project.yaml").write_text(yaml.safe_dump(data, sort_keys=False))
        cls.project, cls.coverage, cls.spin = project, project / "coverage", project / "spin"
        code, out, err = run("--json", "generate", project, "--coverage")
        assert code == 0, out + err
        for state in sorted((cls.coverage / "states").iterdir()):
            cls.settle(state)
        assert run("prepare", cls.coverage)[0] == 0
        for state in sorted((cls.coverage / "states").iterdir()):
            assert run_state(state, through="final", execute=True)["status"] == "complete", state.name
        assert run("collect", cls.coverage)[0] == 0
        nodes = read_json(cls.coverage / "network.json")["nodes"]
        hydroxo = next(
            n
            for n in nodes
            if not n.get("computed_by")
            and n["occupancy"].get("m0038") == "OH"
            and n["occupancy"].get("a0016", "O") == "O"
            and n["state_ids"]
        )
        cls.node_id, cls.target = hydroxo["id"], sorted(hydroxo["state_ids"])[0]
        code, out, err = run("--json", "generate", project, "--spin", f"coverage/{cls.target}", "--moments", "Ru=3,0")
        assert code == 0, out + err
        cls.report = json.loads(out)
        cls.starts = cls.report["spin"]["structures"][0]["starts"]
        cls.lowest = next(s["state_id"] for s in cls.starts if s["atom"] == "a0046" and s["start_muB"] == 0.0)
        for start in cls.starts:
            cls.settle(
                cls.spin / "states" / start["state_id"], -cls.LOWER_BY if start["state_id"] == cls.lowest else None
            )
        assert run("prepare", cls.spin)[0] == 0
        code, out, err = run("plan", cls.spin)  # writes the method card
        assert code == 0, out + err
        for start in cls.starts:
            state = cls.spin / "states" / start["state_id"]
            assert run_state(state, through="final", execute=True)["status"] == "complete", state.name
        assert run("collect", cls.spin)[0] == 0
        # a campaign on the surface, from the spin campaign
        code, out, err = run(
            "--json", "generate", project, "--on", cls.node_id, "--from", cls.spin, "--families", "aem"
        )
        assert code == 0, out + err
        cls.on_report, cls.on_campaign = json.loads(out), Path(json.loads(out)["campaign"])
        # a second spin campaign, from the lowest structure of the first
        code, out, err = run(
            "--json",
            "generate",
            project,
            "--spin",
            f"spin/{cls.lowest}",
            "--moments",
            "Ru=3,0",
            "--out",
            project / "spin2",
        )
        assert code == 0, out + err
        cls.spin2 = json.loads(out)["spin"]["structures"][0]["starts"]

    @classmethod
    def tearDownClass(cls):
        cls.env.stop()
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def refused(self, *args, said):
        never = self.tmp / "never"
        code, out, err = run("generate", self.project, *args, "--out", never)
        self.assertNotEqual(code, 0, args)
        self.assertIn(said, out + err, args)
        self.assertFalse(never.exists(), args)
        return out + err

    def test_one_start_per_metal_and_moment(self):
        # resolved: a temporary folder can have two spellings (a link on macOS, a short name on Windows)
        self.assertEqual(Path(self.report["campaign"]), self.spin.resolve())
        self.assertEqual(self.report["spin"]["metals"], ["a0038", "a0046"])  # the metals of the open-metal sites
        self.assertEqual(
            [(s["atom"], s["was_muB"], s["start_muB"]) for s in self.starts],
            [("a0038", 1.0, 3.0), ("a0038", 1.0, 0.0), ("a0046", 1.0, 3.0), ("a0046", 1.0, 0.0)],
        )
        names = [s["state_id"] for s in self.starts]
        self.assertTrue(all(re.fullmatch(re.escape(self.node_id) + r"__m[0-9a-f]{6}", n) for n in names), names)
        self.assertEqual(len(set(names)), 4)
        network = read_json(self.spin / "network.json")
        self.assertEqual([n["id"] for n in network["nodes"] if n["state_ids"]], [self.node_id])  # no reference start
        self.assertEqual(sorted(p.name for p in (self.spin / "states").iterdir()), sorted(names))

    def test_the_starts_sit_where_the_structure_ended(self):
        ended = read_poscar(self.coverage / "states" / self.target / "02_final" / "CONTCAR")
        names = read_json(self.coverage / "states" / self.target / "state.json")["atom_ids"]
        where = dict(zip(names, ended.positions))
        for start in self.starts:
            state = self.spin / "states" / start["state_id"]
            meta = read_json(state / "state.json")
            placed = read_poscar(state / "POSCAR").positions
            shift = max(np.linalg.norm(placed[k] - where[name]) for k, name in enumerate(meta["atom_ids"]))
            self.assertLess(shift, 1e-6, start["state_id"])
            self.assertEqual(meta["seeded_from"]["state_id"], self.target)
            self.assertEqual(meta["starting_moments"]["varied"]["atom"], start["atom"])

    def test_each_start_has_its_own_magmom(self):
        for start in self.starts:
            state = self.spin / "states" / start["state_id"]
            meta = read_json(state / "state.json")
            wanted = [meta["starting_moments"]["values"][name] for name in meta["atom_ids"]]
            self.assertEqual(wanted[meta["atom_ids"].index(start["atom"])], start["start_muB"])
            other = "a0038" if start["atom"] == "a0046" else "a0046"
            self.assertEqual(wanted[meta["atom_ids"].index(other)], 1.0)  # the moment it ended with
            self.assertTrue(all(v == 0.0 for v, s in zip(wanted, meta["symbols"]) if s != "Ru"))
            plan = read_json(state / "plan.json")
            for stage in ("01_loose", "02_final"):
                given = [float(x) for x in plan["stages"][stage]["values"]["MAGMOM"].split()]
                self.assertEqual(given, wanted, (start["state_id"], stage))
        card = read_json(self.spin / "method_card.json")
        moments = card["electronic_start"]["starting_moments"]
        self.assertEqual(moments["from"], ["state.json starting_moments (generate --spin)"])
        self.assertEqual(moments["metals"], ["a0038", "a0046"])
        self.assertEqual(moments["moments_muB"], {"Ru": [3.0, 0.0]})
        self.assertEqual(
            card["electronic_structure"]["magnetic_moments_start"],
            "per start: state.json starting_moments (generate --spin)",
        )

    def test_the_record_files_the_starts_under_the_pattern_of_the_structure(self):
        record = build_record(self.project)
        group = record["groups"][0]
        pattern = next(p for p in group["patterns"] if p["occupancy"] == {"m0038": "OH"})
        filed = {(s["campaign"], s["state_id"]): s for s in pattern["structures"]}
        for start in self.starts:
            self.assertEqual(filed[("spin", start["state_id"])]["how"], "own")
        self.assertEqual((pattern["lowest"]["campaign"], pattern["lowest"]["state_id"]), ("spin", self.lowest))
        self.assertGreaterEqual(pattern["n_minima"], 3)  # another moment on a metal is another minimum

    def test_a_campaign_on_the_surface_starts_from_the_lower_solution(self):
        self.assertEqual(self.on_report["surface"]["relaxed_surface_state"], self.lowest)

    def test_two_spin_campaigns_never_give_two_starts_one_name(self):
        # a0038 ends at 1 muB: 3 and 0; a0046 ends at 0 muB: 3 (0 is the state it has)
        self.assertEqual(
            [(s["atom"], s["start_muB"]) for s in self.spin2], [("a0038", 3.0), ("a0038", 0.0), ("a0046", 3.0)]
        )
        self.assertFalse({s["state_id"] for s in self.spin2} & {s["state_id"] for s in self.starts})

    def test_count_agrees_with_the_build(self):
        code, out, err = run(
            "--json",
            "generate",
            self.project,
            "--spin",
            "coverage/ref",
            "--spin",
            f"coverage/{self.target}",
            "--moments",
            "Ru=3,0",
            "--count",
        )
        self.assertEqual(code, 0, out + err)
        counted = json.loads(out)["spin"]
        self.assertEqual(counted["starts"], len(self.starts))
        rows = {r["structure"]: r for r in counted["structures"]}
        self.assertEqual(rows["coverage/ref"]["not_started"], REFERENCE_NOT_STARTED)
        self.assertEqual(
            [(s["atom"], s["start"]) for s in rows[f"coverage/{self.target}"]["starts"]],
            [(s["atom"], s["start_muB"]) for s in self.starts],
        )

    def test_count_builds_nothing(self):
        out_dir = self.tmp / "spin_counted"
        code, out, err = run(
            "--json",
            "generate",
            self.project,
            "--spin",
            f"coverage/{self.target}",
            "--moments",
            "Ru=3,0",
            "--lower",
            "--count",
            "--out",
            out_dir,
        )
        self.assertEqual(code, 0, out + err)
        counted = json.loads(out)
        self.assertFalse(counted["built"])
        self.assertEqual(counted["spin"]["starts"], 2)  # 0 muB on each metal; 3 is not below 1
        self.assertFalse(out_dir.exists())

    def test_a_structure_named_by_its_folder(self):
        folder = self.coverage / "states" / self.target
        code, out, err = run("--json", "generate", self.project, "--spin", folder, "--moments", "Ru=3,0", "--count")
        self.assertEqual(code, 0, out + err)
        self.assertEqual(json.loads(out)["spin"]["starts"], 4)

    def test_nothing_to_build_is_said_with_the_reason(self):
        said = self.refused(
            "--spin", "coverage/ref", "--moments", "Ru=3", said="nothing to build in this spin campaign"
        )
        self.assertIn(REFERENCE_NOT_STARTED, said)
        said = self.refused("--spin", f"coverage/{self.target}", "--moments", "Ru=1.2", said="nothing to build")
        self.assertIn("every size skipped", said)
        self.assertNotIn("--build-known", said)

    def test_what_does_not_go_together(self):
        self.refused("--moments", "Ru=3", said="go with --spin")
        self.refused(
            "--spin", f"coverage/{self.target}", "--moments", "Ru=3", "--coverage", said="does not go with --spin"
        )
        self.refused("--spin", f"coverage/{self.target}", said="--moments")
        self.refused("--spin", "coverage/n_nothing__v1", "--moments", "Ru=3", said="is not a finished structure")
        self.refused("--spin", f"coverage/{self.target}", "--moments", "Co=3", said="--moments names Co")

    def test_a_structure_is_named_in_this_project_and_where_it_was_computed(self):
        self.refused(
            "--spin",
            self.tmp / "elsewhere" / "coverage" / self.target,
            "--moments",
            "Ru=3",
            said="is not a campaign of this project",
        )
        copied = next(p.name for p in (self.on_campaign / "states").iterdir() if (p / "imported.json").is_file())
        self.refused("--spin", f"{self.on_campaign.name}/{copied}", "--moments", "Ru=3", said="is a copy of")


if __name__ == "__main__":
    unittest.main()
