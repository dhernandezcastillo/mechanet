"""No ionic step on a first electronic loop that did not converge (vasp.first_loop_nelm).

VASP relaxes by alternating an electronic loop, capped at NELM steps, and a move of the atoms. It
has no tag that stops a relaxation when a loop ends at NELM: the forces are computed and the atoms
moved all the same. The first loop of a run that starts from atomic densities is the one that needs
most steps, so a relaxation could begin with a move on forces that mean nothing.

With ``vasp.first_loop_nelm`` a run of 01_loose or 02_final that starts without a charge density
runs its first loop alone first: a VASP run without ionic step, with that many steps at most, in
``<stage>/first_loop``. Converged, the relaxation starts from its charge density. Not converged,
no atom is moved and the attempt fails with the reason. A relaxation whose own first loop did not
converge (it started from a converged density, so this is rare) is not accepted either, and the
next attempt starts from the geometry it started from. A project file without the key runs as
every campaign before it.

The runs are those of the synthetic VASP of tests/support.py: ``first_loop_needs_<stage>`` is the
number of electronic steps a loop of that stage needs when it starts from scratch.
"""

import os
import shutil
import signal
import sys
import tempfile
import time
import unittest
from pathlib import Path
from unittest.mock import patch

import yaml
from support import FAKE_VASP, POSIX_ONLY, calls, make_campaign, marker, run_cli, write_potcars
from test_provenance import make_campaign as card_campaign
from test_restart_state import cli

from mechanet import runner
from mechanet.analysis import collect
from mechanet.campaign import freeze_method_card, method_card
from mechanet.collection import _electronic_start_notes, _first_loop_note
from mechanet.fileio import file_hash, read_json, write_json
from mechanet.project import (
    _first_loop_limit,
    _rules_that_are_off,
    _short_first_loop,
    init_project,
    load_project,
    resolve_config,
    validate_project,
)
from mechanet.results import electronic_loops, first_loop, first_loops, moved_on_first_loop, parse_run
from mechanet.runner import StageFailed, cleanup, prepare, run_state, submission_check
from mechanet.slurm import _stall_reason
from mechanet.vasp import (
    DEFAULT_FIRST_LOOP_NELM,
    FIRST_LOOP_FOLDER,
    STAGE_FINAL,
    STAGE_LOOSE,
    STAGE_REFINE,
    first_loop_nelm,
    first_loop_steps,
    first_loop_tags,
    plan_first_loop,
    read_incar,
    run_time_tags,
    stage_settings,
)

ROOT = Path(__file__).resolve().parents[1]
MOMENTS = [4.1, -0.7, 0.05]  # Fe, O, H of the three-atom state: what the synthetic VASP prints
IDS = ["a0001", "a0002", "a0003"]
LOOP_TAGS = {"IBRION": "-1", "NSW": "0", "NELM": "200", "LCHARG": ".TRUE.", "LWAVE": ".FALSE."}
NOT_CONVERGED = (
    "The first electronic loop, run alone at the starting geometry, did not converge in 200 steps "
    "(vasp.first_loop_nelm): no atom was moved and the relaxation was not started."
)
SAME_GRIDS = {STAGE_LOOSE: {"PREC": "Accurate", "LCHARG": ".TRUE."}}  # 02_final reads the density of 01_loose


class _Died(BaseException):
    """The runner of a job is gone in the middle of a launch (a kill that no test platform needs)."""


class _Base(unittest.TestCase):
    vasp = {"first_loop_nelm": 200}
    markers = {}

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name).resolve()
        self.env = patch.dict(
            os.environ, {k: v for k, v in os.environ.items() if not k.startswith("SLURM_")}, clear=True
        )
        self.env.start()
        self.campaign, self.state, self.meta = make_campaign(
            self.root, {"vasp": dict(self.vasp)} if self.vasp else None
        )
        write_json(self.state / "moments.json", MOMENTS)
        for name, text in self.markers.items():
            marker(self.state, name, text)
        self.loose, self.final = self.state / STAGE_LOOSE, self.state / STAGE_FINAL

    def tearDown(self):
        self.env.stop()
        self.tmp.cleanup()

    def run_final(self, **kwargs):
        return run_state(self.state, through="final", execute=True, **kwargs)

    def inputs(self, folder):
        return read_json(folder / "input_hashes.json")

    def loop(self, folder):
        return self.inputs(folder)["first_loop"]

    def set_config(self, **vasp):
        config = read_json(self.campaign / "config.json")
        for key, value in vasp.items():
            if value is None:
                config["vasp"].pop(key, None)
            else:
                config["vasp"][key] = value
        write_json(self.campaign / "config.json", config)

    def launch_that(self, after=None, dies_in=None):
        """runner._Run.launch with something happening around the run of VASP: ``after(run,
        folder)`` once it has ended, or the runner gone (:class:`_Died`) when it would start in a
        folder of that name."""
        real = runner._Run.launch

        def launch(run, folder, kind, attempt, attempt_path=None):
            if dies_in is not None and Path(folder).name == dies_in:
                raise _Died()
            out = real(run, folder, kind, attempt, attempt_path)
            if after is not None:
                after(run, Path(folder))
            return out

        return patch.object(runner._Run, "launch", launch)

    def stop_after_the_loop(self):
        """The time limit of the job comes while the first loop runs: a single point is left to
        finish, and nothing is started after it."""

        def after(run, folder):
            if folder.name == FIRST_LOOP_FOLDER:
                run.stopper.requested = "SIGUSR1"

        return self.launch_that(after=after)


class SettingTests(unittest.TestCase):
    def test_the_number_of_steps_and_what_it_refuses(self):
        self.assertEqual(DEFAULT_FIRST_LOOP_NELM, 200)
        self.assertIsNone(first_loop_steps(None))
        self.assertEqual((first_loop_steps(1), first_loop_steps(200)), (1, 200))
        for wrong in (0, -5, True, "200", 200.0, 1.5, 10**6, [200]):
            with self.assertRaisesRegex(ValueError, "vasp.first_loop_nelm must be a whole number of electronic steps"):
                first_loop_steps(wrong)
        self.assertIsNone(first_loop_nelm({}))
        self.assertIsNone(first_loop_nelm({"vasp": {"first_loop_nelm": None}}))
        self.assertEqual(first_loop_nelm({"vasp": {"first_loop_nelm": 150}}), 150)
        # the plan of a state keeps that the rule is on; a plan without the key is one from before it
        self.assertEqual((plan_first_loop({}), plan_first_loop({"first_loop": "alone"})), (False, True))
        with self.assertRaisesRegex(ValueError, "plan.json names an unknown first_loop"):
            plan_first_loop({"first_loop": "later"})

    def test_the_tags_of_the_loop_and_those_a_run_sets(self):
        self.assertEqual(first_loop_tags(200), LOOP_TAGS)
        # the tags a run may set in the INCAR of its stage, which `prepare` then accepts
        carry, loop = {"restart": "carry"}, {"first_loop": "alone"}
        self.assertEqual(run_time_tags({}, STAGE_LOOSE), ())
        self.assertEqual(run_time_tags(loop, STAGE_LOOSE), ("ICHARG",))
        self.assertEqual(run_time_tags(loop, STAGE_FINAL), ("ICHARG",))
        self.assertEqual(run_time_tags(carry, STAGE_FINAL), ("ISTART", "ICHARG", "MAGMOM"))
        self.assertEqual(run_time_tags({**carry, **loop}, STAGE_FINAL), ("ISTART", "ICHARG", "MAGMOM"))
        for plan in ({}, loop, carry):
            self.assertEqual(run_time_tags(plan, STAGE_REFINE), ())  # it continues a density by protocol

    def test_which_runs_went_on_from_a_first_loop_that_did_not_converge(self):
        def result(flags, steps, completed=True):
            return {"scf_convergence_flags": flags, "n_completed_ionic_steps": steps, "completed": completed}

        self.assertTrue(moved_on_first_loop(result([False, True, True], 3)))
        self.assertTrue(moved_on_first_loop(result([False, False], 1, completed=False)))  # cut in its second loop
        self.assertTrue(moved_on_first_loop(result([False], 1, completed=False)))  # cut after the forces
        self.assertFalse(moved_on_first_loop(result([False], 0, completed=False)))  # cut inside the first loop
        self.assertFalse(moved_on_first_loop(result([True, False], 2)))
        self.assertFalse(moved_on_first_loop(result([], 0)))
        self.assertFalse(moved_on_first_loop({}))
        self.assertFalse(moved_on_first_loop(None))

    def test_the_project_file(self):
        example = ROOT / "examples" / "ruo2_110"
        data = yaml.safe_load((example / "project.yaml").read_text())
        here = os.getcwd()
        os.chdir(example)  # the paths of the project file are relative to it
        try:
            for restart in ("fresh", "carry"):  # the rule does not depend on how a run restarts
                vasp = {**data["vasp"], "restart": restart, "first_loop_nelm": 150}
                self.assertEqual(validate_project({**data, "vasp": vasp}), [])
            self.assertEqual(validate_project({**data, "vasp": {**data["vasp"], "first_loop_nelm": None}}), [])
            (problem,) = validate_project({**data, "vasp": {**data["vasp"], "first_loop_nelm": 0}})
            (typo,) = validate_project({**data, "vasp": {**data["vasp"], "first_loop_nlem": 200}})
        finally:
            os.chdir(here)
        self.assertIn("vasp.first_loop_nelm must be a whole number of electronic steps from 1 to 10000", problem)
        self.assertIn("did you mean 'first_loop_nelm'?", typo)
        # the example was written before the rule existed: its campaigns run without it, as they did
        self.assertIsNone(first_loop_nelm(resolve_config(load_project(example / "project.yaml"), cluster=False)))
        with tempfile.TemporaryDirectory() as tmp, patch.dict(os.environ, {"MECHANET_CONFIG_DIR": f"{tmp}/config"}):
            init_project(
                example / "slab" / "RuO2_110.vasp", Path(tmp) / "new", interactive=False, output=lambda *a: None
            )
            text = (Path(tmp) / "new" / "project.yaml").read_text()
            self.assertIn(
                "  first_loop_nelm: 200            # first loop alone, up to this many steps; atoms move once it "
                "converged (null: off)\n",
                text,
            )
            self.assertEqual(first_loop_nelm(resolve_config(load_project(Path(tmp) / "new"), cluster=False)), 200)
            self.assertEqual(_rules_that_are_off(load_project(Path(tmp) / "new")), [])
            self.assertNotIn("vasp.first_loop_nelm", yaml.safe_load(text)["origins"])
            # templates that give every loop more steps than that: the first loop gets as many
            preset = ROOT / "src" / "mechanet" / "data" / "presets" / "pbe-d3"
            final = (preset / "INCAR_final").read_text()
            self.assertIn("NELM = 100\n", final)
            (Path(tmp) / "final_300").write_text(final.replace("NELM = 100\n", "NELM = 300\n"))
            init_project(
                example / "slab" / "RuO2_110.vasp",
                Path(tmp) / "more",
                incar_loose=preset / "INCAR_loose",
                incar_final=Path(tmp) / "final_300",
                interactive=False,
                output=lambda *a: None,
            )
            written = yaml.safe_load((Path(tmp) / "more" / "project.yaml").read_text())
            self.assertEqual(written["vasp"]["first_loop_nelm"], 300)
            self.assertEqual(
                written["origins"]["vasp.first_loop_nelm"], "auto: the largest NELM of the INCAR templates"
            )
            self.assertEqual((_first_loop_limit(preset / "INCAR_loose", preset / "INCAR_final")), 200)
            self.assertEqual(_first_loop_limit(Path(tmp) / "missing", Path(tmp) / "final_300"), 300)

    def test_the_method_card(self):
        with tempfile.TemporaryDirectory() as tmp:
            campaign, config = card_campaign(tmp, vasp={"restart": "carry", "first_loop_nelm": 200})
            start = method_card(campaign)["electronic_start"]
            self.assertEqual(start["first_loop_nelm"], 200)
            self.assertEqual(list(start)[-2:], ["first_loop_nelm", "later_stages"])
            # more steps after the first submission is a change of the card, like any change of the start
            freeze_method_card(campaign)
            self.assertEqual(method_card(campaign)["changed_since_first_submission"], [])
            config["vasp"]["first_loop_nelm"] = 400
            write_json(campaign / "config.json", config)
            self.assertEqual(method_card(campaign)["changed_since_first_submission"], ["electronic_start"])
        with tempfile.TemporaryDirectory() as tmp:
            campaign, _ = card_campaign(tmp, vasp={"restart": "carry"})
            self.assertNotIn("first_loop_nelm", method_card(campaign)["electronic_start"])


class OffTests(_Base):
    """Without the key nothing changes: the relaxation every campaign so far has run."""

    vasp = None
    markers = {"first_loop_needs_01_loose": "100"}

    def test_the_atoms_are_moved_on_the_first_loop_as_before(self):
        prepare(self.campaign)
        prepared = (self.loose / "INCAR").read_text()
        self.assertNotIn("first_loop", read_json(self.state / "plan.json"))
        self.assertNotIn("LMAXMIX", read_incar(self.loose / "INCAR"))
        self.assertEqual(self.run_final()["status"], "complete")
        self.assertEqual(calls(self.state), [STAGE_LOOSE, STAGE_FINAL])
        self.assertEqual((self.loose / "INCAR").read_text(), prepared)
        self.assertFalse((self.loose / FIRST_LOOP_FOLDER).exists())
        for folder in (self.loose, self.final):
            self.assertNotIn("first_loop", self.inputs(folder))
            self.assertIsNone(first_loop(folder))
            self.assertNotIn("first_loop_check", read_json(folder / "attempt.json"))
        # the first loop of 01_loose needed 100 steps and had 30 (NELM of the template): accepted, as before
        attempt = read_json(self.loose / "attempt.json")
        self.assertEqual((attempt["status"], attempt["result"]["scf_convergence_flags"]), ("complete", [False, True]))
        self.assertTrue(moved_on_first_loop(attempt["result"]))
        self.assertEqual(first_loops(self.state), [])
        result = collect(self.campaign)
        (note,) = [n for n in result["summary"]["protocol_notes"] if "first electronic loop" in n]
        self.assertEqual(
            note,
            "In 1 of 2 relaxation runs the first electronic loop did not converge, and VASP moved the atoms on its "
            "forces. A larger NELM in the INCAR templates lets the first loop finish; the warnings of each state "
            "name its runs.",
        )
        self.assertFalse([n for n in result["summary"]["protocol_notes"] if "first_loop_nelm" in n])

    def test_the_settings_of_the_stages_are_those_of_before(self):
        config = read_json(self.campaign / "config.json")
        for stage in (STAGE_LOOSE, STAGE_FINAL, STAGE_REFINE):
            before = stage_settings(self.campaign, self.meta, stage, config)
            self.assertFalse([n for n in before["notes"] if "first_loop_nelm" in n])
            with_rule = {**config, "vasp": {**config["vasp"], "first_loop_nelm": 200}}
            after = stage_settings(self.campaign, self.meta, stage, with_rule)
            added = [n for n in after["notes"] if n not in before["notes"]]
            self.assertTrue(all("first_loop_nelm" in n or "LMAXMIX" in n for n in added), added)
            self.assertTrue(any("is not accepted" in n for n in added))  # the verdict holds for every relaxation
            self.assertEqual(any("alone first" in n for n in added), stage != STAGE_REFINE)
            # the one tag that changes: 01_loose keeps the d/f on-site density in the file it writes
            changed = {
                k
                for k in set(before["values"]) | set(after["values"])
                if before["values"].get(k) != after["values"].get(k)
            }
            self.assertEqual(changed, {"LMAXMIX"} if stage == STAGE_LOOSE else set())
        self.assertEqual(stage_settings(self.campaign, self.meta, STAGE_LOOSE, with_rule)["values"]["LMAXMIX"], "4")
        # no note names the number of steps: it can be raised without the plan of a state changing
        other = {**config, "vasp": {**config["vasp"], "first_loop_nelm": 999}}
        self.assertEqual(
            stage_settings(self.campaign, self.meta, STAGE_LOOSE, other),
            stage_settings(self.campaign, self.meta, STAGE_LOOSE, with_rule),
        )


class FreshTests(_Base):
    """vasp.restart is not set: every run of the two stages starts from scratch, through its loop."""

    markers = {"first_loop_needs_01_loose": "100", "first_loop_needs_02_final": "80"}

    def test_the_loop_runs_alone_and_the_relaxation_reads_its_density(self):
        self.assertEqual(self.run_final()["status"], "complete")
        self.assertEqual(
            calls(self.state),
            [f"{STAGE_LOOSE}/first_loop", STAGE_LOOSE, f"{STAGE_FINAL}/first_loop", STAGE_FINAL],
        )
        plan = read_json(self.state / "plan.json")
        self.assertEqual(plan["first_loop"], "alone")
        self.assertNotIn("restart", plan)
        self.assertNotIn("200", str(plan["first_loop"]))  # the number of steps is not part of the plan
        differ = {
            STAGE_LOOSE: {"IBRION", "NSW", "NELM", "LCHARG", "ICHARG"},
            STAGE_FINAL: {"IBRION", "NSW", "NELM", "ICHARG"},
        }
        for stage, folder, steps in ((STAGE_LOOSE, self.loose, 100), (STAGE_FINAL, self.final, 80)):
            sub = folder / FIRST_LOOP_FOLDER
            alone, run = read_incar(sub / "INCAR"), read_incar(folder / "INCAR")
            self.assertEqual({k: alone[k] for k in LOOP_TAGS}, LOOP_TAGS)
            self.assertEqual((alone["ICHARG"], run["ICHARG"], run["LMAXMIX"]), ("2", "1", "4"))
            # the two runs are one calculation: nothing else differs between them
            self.assertEqual({k for k in set(alone) | set(run) if alone.get(k) != run.get(k)}, differ[stage])
            self.assertEqual((sub / "POSCAR").read_bytes(), (folder / "POSCAR").read_bytes())
            record = self.inputs(folder)
            loop = record["first_loop"]
            self.assertEqual(
                (loop["alone"], loop["status"], loop["nelm"], loop["iterations"], loop["returncode"]),
                (True, "converged", 200, steps, 0),
            )
            self.assertEqual(loop["incar"], LOOP_TAGS)
            self.assertEqual(loop["moments_muB"], dict(zip(IDS, MOMENTS)))
            self.assertAlmostEqual(loop["energy_e0_eV"], -100.002)
            self.assertNotIn("reused_from", loop)
            self.assertEqual(loop["density"]["written_by"], f"{stage}/first_loop")
            self.assertEqual(record["restart_chgcar"], loop["density"])
            self.assertEqual(record["restart_files"], {"CHGCAR": loop["density"]})
            self.assertEqual(record["files"]["INCAR"], file_hash(folder / "INCAR"))
            self.assertNotIn("carried_state", record)  # that is the record of vasp.restart = carry
            # the density was moved to where the relaxation reads it; what nothing reads is gone
            for name in ("CHGCAR", "CHG", "WAVECAR", "POTCAR"):
                self.assertFalse((sub / name).exists(), name)
            self.assertTrue((sub / "OUTCAR").is_file())
            self.assertEqual(parse_run(sub)["input_hashes_valid"], True)
            attempt = read_json(folder / "attempt.json")
            self.assertEqual((attempt["status"], attempt["warnings"]), ("complete", []))
            self.assertEqual(attempt["result"]["scf_convergence_flags"], [True, True])
            self.assertEqual(attempt["result"]["n_scf_iterations"], 4)  # the loop is not counted with the relaxation
            check = attempt["first_loop_check"]
            self.assertEqual(
                (check["status"], check["source"], check["changed_atoms"]), ("same", f"{stage}/first_loop", [])
            )
            self.assertAlmostEqual(check["e0_shift_eV"], 0.0)  # the same geometry: the same energy
            self.assertEqual(check["max_moment_change_muB"], 0.0)
            self.assertNotIn("restart_check", attempt)
            evidence = parse_run(folder)["restart_evidence"]
            self.assertEqual((evidence["required"], evidence["fallback"]), (None, False))
            self.assertEqual(evidence["first_loop"], {"file": "CHGCAR", "read": True, "not_read": False, "markers": []})
        # 01_loose writes no density of its own (LCHARG of its template): the file is still that of its loop
        self.assertTrue((self.loose / "CHGCAR").read_bytes().endswith(b" first loop"))
        self.assertEqual(file_hash(self.loose / "CHGCAR"), self.loop(self.loose)["density"]["sha256"])
        self.assertFalse((self.final / "CHGCAR").read_bytes().endswith(b" first loop"))
        self.assertEqual([run["first_converged"] for run in electronic_loops(self.state)], [True, True])
        # preparing again accepts the INCAR the run wrote, and refuses any other change to it
        prepare(self.campaign)
        (self.final / "INCAR").write_text((self.final / "INCAR").read_text().replace("ENCUT = 500", "ENCUT = 400"))
        with self.assertRaisesRegex(ValueError, "INCAR was modified after preparation"):
            prepare(self.campaign)

    def test_collect_counts_the_loops(self):
        self.assertEqual(self.run_final()["status"], "complete")
        loops = first_loops(self.state)
        self.assertEqual(
            loops[0],
            {
                "stage": STAGE_LOOSE,
                "attempt": "current",
                "alone": True,
                "status": "converged",
                "nelm": 200,
                "iterations": 100,
                "reused": False,
                "because": None,
                "not_read": False,
                "moved": False,
                "check": "same",
                "text": "same magnetic state as before the restart from 01_loose/first_loop",
            },
        )
        self.assertEqual([(run["stage"], run["iterations"]) for run in loops], [(STAGE_LOOSE, 100), (STAGE_FINAL, 80)])
        result = collect(self.campaign)
        (note,) = [n for n in result["summary"]["protocol_notes"] if n.startswith("vasp.first_loop_nelm")]
        self.assertEqual(
            note,
            "vasp.first_loop_nelm: in 2 of 2 attempts of the relaxation stages the first electronic loop ran alone "
            "before any atom moved. Of the 2 loops that ran, 2 converged (80 to 100 electronic steps). Of the 2 "
            "relaxations that were compared with their loop, 0 went on in another magnetic state than the loop had "
            "reached.",
        )
        self.assertFalse([n for n in result["summary"]["protocol_notes"] if "did not converge" in n])
        self.assertFalse([w for w in result["states"][0]["warnings"] if "first electronic loop" in w])
        self.assertTrue(result["states"][0]["final_valid"])

    def test_every_run_that_starts_from_scratch_has_its_loop(self):
        """With fresh restarts a continuation starts from scratch too: its loop runs at the geometry
        the stopped run had reached."""
        marker(self.state, "stop_02_final")
        self.assertEqual(self.run_final()["status"], "incomplete_time_limit")
        self.assertEqual(self.run_final()["status"], "complete")
        self.assertEqual(
            calls(self.state),
            [f"{STAGE_LOOSE}/first_loop", STAGE_LOOSE] + [f"{STAGE_FINAL}/first_loop", STAGE_FINAL] * 2,
        )
        archive = self.final / "previous_attempts" / "001"
        record = read_json(archive / "archive.json")
        self.assertEqual(
            (record["kind"], [e["name"] for e in record["removed_restart_files"]]), ("interrupted", ["CHGCAR"])
        )
        self.assertTrue((archive / FIRST_LOOP_FOLDER / "OUTCAR").is_file())  # the loop stays with its attempt
        now = self.final / FIRST_LOOP_FOLDER / "POSCAR"
        self.assertTrue(runner._same_start(now, archive / "CONTCAR"))
        self.assertFalse(runner._same_start(now, archive / FIRST_LOOP_FOLDER / "POSCAR"))
        self.assertNotIn("reused_from", self.loop(self.final))
        self.assertEqual(read_incar(self.final / "INCAR")["ICHARG"], "1")
        self.assertEqual(read_incar(archive / "INCAR")["ICHARG"], "1")
        self.assertEqual([run["attempt"] for run in first_loops(self.state)], ["current", "001", "current"])

    def test_a_prepared_state_keeps_the_rule_and_not_its_number(self):
        prepare(self.campaign)
        plan = (self.state / "plan.json").read_bytes()
        self.set_config(first_loop_nelm=600)
        prepare(self.campaign)  # more steps for the loop: the same plan
        self.assertEqual((self.state / "plan.json").read_bytes(), plan)
        self.set_config(first_loop_nelm=None)
        with self.assertRaisesRegex(
            ValueError,
            "was prepared with vasp.first_loop_nelm .*config.json now does not set it; a prepared state keeps",
        ):
            prepare(self.campaign)
        self.set_config(first_loop_nelm=200)
        prepare(self.campaign)


class StepLimitTests(_Base):
    def test_generate_warns_when_the_loop_gets_fewer_steps_than_the_relaxation(self):
        """The templates of the example: NELM 30 in 01_loose, 60 in 02_final."""
        config = read_json(self.campaign / "config.json")
        self.assertIsNone(_short_first_loop(self.campaign, config))  # 200
        config["vasp"]["first_loop_nelm"] = 50
        self.assertEqual(
            _short_first_loop(self.campaign, config),
            "vasp.first_loop_nelm = 50 gives the first electronic loop, which runs alone, fewer steps than NELM gives "
            "every loop of the relaxation after it (60 in 02_final). The loop that starts from scratch is the one that "
            "needs most steps: set vasp.first_loop_nelm to that NELM or more.",
        )
        config["vasp"]["first_loop_nelm"] = 20
        self.assertIn("(30 in 01_loose, 60 in 02_final)", _short_first_loop(self.campaign, config))
        config["vasp"].update(first_loop_nelm=200, stage_overrides={STAGE_FINAL: {"NELM": 300}})
        self.assertIn("(300 in 02_final)", _short_first_loop(self.campaign, config))
        config["vasp"]["first_loop_nelm"] = 300  # as many as the relaxation gives its loops: no warning
        self.assertIsNone(_short_first_loop(self.campaign, config))
        del config["vasp"]["first_loop_nelm"]
        self.assertIsNone(_short_first_loop(self.campaign, config))  # the rule is off: nothing to say


class PreparedBeforeTests(_Base):
    vasp = None

    def test_a_state_prepared_without_the_rule_keeps_running_without_it(self):
        prepare(self.campaign)
        plan = (self.state / "plan.json").read_bytes()
        self.set_config(first_loop_nelm=200)
        with self.assertRaisesRegex(
            ValueError, "was prepared without vasp.first_loop_nelm .*config.json now sets it; a prepared state keeps"
        ):
            prepare(self.campaign)
        self.set_config(first_loop_nelm=None)
        self.assertEqual(self.run_final()["status"], "complete")
        self.assertEqual((self.state / "plan.json").read_bytes(), plan)
        self.assertEqual(calls(self.state), [STAGE_LOOSE, STAGE_FINAL])


class NotConvergedTests(_Base):
    """The loop needs more steps than it is given."""

    markers = {"first_loop_needs_01_loose": "500"}

    def test_no_atom_is_moved_and_the_attempt_fails_with_the_reason(self):
        with self.assertRaisesRegex(StageFailed, "did not converge in 200 steps"):
            self.run_final()
        self.assertEqual(calls(self.state), [f"{STAGE_LOOSE}/first_loop"])
        for name in ("OUTCAR", "CONTCAR", "CHGCAR"):
            self.assertFalse((self.loose / name).exists(), name)  # no relaxation ran
        sub = self.loose / FIRST_LOOP_FOLDER
        self.assertFalse((sub / "CHGCAR").exists())  # a density that is not converged is read by nothing
        self.assertEqual(parse_run(sub)["scf_convergence_flags"], [False])
        attempt = read_json(self.loose / "attempt.json")
        self.assertEqual(attempt["status"], "failed")
        self.assertTrue(attempt["reason"].startswith(NOT_CONVERGED), attempt["reason"])
        self.assertIn(
            "A larger vasp.first_loop_nelm in config.json gives the loop more steps at a --retry", attempt["reason"]
        )
        loop = self.loop(self.loose)
        self.assertEqual((loop["status"], loop["iterations"], loop["nelm"]), ("not_converged", 200, 200))
        self.assertNotIn("density", loop)
        self.assertIsNone(self.inputs(self.loose)["restart_chgcar"])
        record = read_json(self.state / "run.json")
        self.assertEqual(
            (record["status"], record["failed_stage"], record["failure_kind"]), ("failed", STAGE_LOOSE, "stage")
        )
        # `submit` sees a state that waits for a decision, and a second job starts nothing
        check = submission_check(self.state, "final")
        self.assertEqual(
            (check["action"], check["status"], check["stage"]), ("skip", "skipped_needs_retry", STAGE_LOOSE)
        )
        self.assertIn("did not converge in 200 steps", check["reason"])
        with self.assertRaisesRegex(StageFailed, "did not converge in 200 steps.*Use --retry"):
            self.run_final()
        self.assertEqual(calls(self.state), [f"{STAGE_LOOSE}/first_loop"])
        row = collect(self.campaign)["states"][0]
        self.assertIn(
            "01_loose: the first electronic loop, run alone, did not converge in 200 steps (vasp.first_loop_nelm); "
            "no atom was moved and the relaxation was not started.",
            row["warnings"],
        )

    def test_a_retry_with_more_steps(self):
        with self.assertRaises(StageFailed):
            self.run_final()
        start = (self.loose / "POSCAR").read_bytes()
        self.set_config(first_loop_nelm=600)  # a budget of the run: the plan of the state stays as it is
        self.assertEqual(self.run_final(retry=True)["status"], "complete")
        self.assertEqual(
            calls(self.state),
            [f"{STAGE_LOOSE}/first_loop"] * 2 + [STAGE_LOOSE, f"{STAGE_FINAL}/first_loop", STAGE_FINAL],
        )
        archive = self.loose / "previous_attempts" / "001"
        self.assertEqual(read_json(archive / "archive.json")["kind"], "failed")
        self.assertEqual(self.loop(archive)["status"], "not_converged")
        self.assertTrue((archive / FIRST_LOOP_FOLDER / "OUTCAR").is_file())
        loop = self.loop(self.loose)
        self.assertEqual((loop["status"], loop["nelm"], loop["iterations"]), ("converged", 600, 500))
        self.assertNotIn("reused_from", loop)  # a loop that did not converge is not taken over
        self.assertEqual(read_incar(self.loose / FIRST_LOOP_FOLDER / "INCAR")["NELM"], "600")
        self.assertEqual(
            self.inputs(self.loose)["continuation"]["why"], "input POSCAR of 001 (no usable completed ionic step)"
        )
        self.assertTrue(runner._same_start(self.loose / "POSCAR", archive / "POSCAR"))
        self.assertEqual((archive / "POSCAR").read_bytes(), start)
        result = collect(self.campaign)
        (note,) = [n for n in result["summary"]["protocol_notes"] if n.startswith("vasp.first_loop_nelm")]
        self.assertEqual(
            note,
            "vasp.first_loop_nelm: in 3 of 3 attempts of the relaxation stages the first electronic loop ran alone "
            "before any atom moved. Of the 3 loops that ran, 2 converged (3 to 500 electronic steps) and 1 stopped at "
            "the limit of steps: no atom was moved there, and the relaxation was not started. Of the 2 relaxations "
            "that were compared with their loop, 0 went on in another magnetic state than the loop had reached.",
        )
        self.assertIn(
            "01_loose (attempt 001): the first electronic loop, run alone, did not converge in 200 steps "
            "(vasp.first_loop_nelm); no atom was moved and the relaxation was not started.",
            result["states"][0]["warnings"],
        )

    def test_the_budget_of_attempts_is_that_of_any_failed_stage(self):
        with self.assertRaises(StageFailed):
            self.run_final()
        with self.assertRaisesRegex(StageFailed, "did not converge in 200 steps"):
            self.run_final(retry=True)  # the same number of steps: the same end
        with self.assertRaisesRegex(StageFailed, "Maximum recorded attempts reached"):
            self.run_final(retry=True)
        self.assertEqual(calls(self.state), [f"{STAGE_LOOSE}/first_loop"] * 2)
        self.assertEqual(submission_check(self.state, "final")["status"], "skipped_exhausted")

    def test_a_runner_that_dies_before_it_recorded_the_failure(self):
        """The record of the loop says that it did not converge, and the runner died before the
        attempt of the stage said so. The next job does not take it for a job that was cut: it
        records the failure and runs nothing."""
        with self.assertRaises(StageFailed):
            self.run_final()
        attempt = read_json(self.loose / "attempt.json")
        left = {k: v for k, v in attempt.items() if k not in ("result", "reason", "finished_at_utc", "returncode")}
        write_json(self.loose / "attempt.json", dict(left, status="running"))  # as the killed runner left it
        self.assertEqual(submission_check(self.state, "final")["action"], "submit")
        with self.assertRaisesRegex(StageFailed, "did not converge in 200 steps.*Use --retry"):
            self.run_final()
        self.assertEqual(calls(self.state), [f"{STAGE_LOOSE}/first_loop"])  # the loop did not run again
        recorded = read_json(self.loose / "attempt.json")
        self.assertEqual(recorded["status"], "failed")
        self.assertTrue(recorded["reason"].startswith(NOT_CONVERGED), recorded["reason"])
        self.assertEqual(submission_check(self.state, "final")["status"], "skipped_needs_retry")
        self.assertFalse((self.loose / "previous_attempts").exists())  # nothing was archived or counted twice


class LoopThatDoesNotEndTests(_Base):
    def test_a_crash_of_the_loop_fails_the_attempt(self):
        marker(self.state, "crash_first_loop_01_loose")
        with self.assertRaisesRegex(
            StageFailed, "did not end normally \\(VASP launcher returned 1\\): no atom was moved"
        ):
            self.run_final()
        self.assertEqual(self.loop(self.loose)["status"], "failed")
        self.assertEqual(read_json(self.loose / "attempt.json")["status"], "failed")
        self.assertFalse((self.loose / "OUTCAR").exists())
        row = collect(self.campaign)["states"][0]
        self.assertTrue([w for w in row["warnings"] if "run alone, did not end normally" in w], row["warnings"])
        # a second job without --retry gives the same reason, not the return code of the launcher
        with self.assertRaisesRegex(StageFailed, "run alone, did not end normally.*Use --retry"):
            self.run_final()
        self.assertEqual(self.run_final(retry=True)["status"], "complete")

    def test_a_folder_of_a_loop_that_no_attempt_recorded_is_set_aside(self):
        """An archive that was cut while it moved the files of an attempt can leave the folder of
        its loop behind. The next attempt keeps it next to the archives and runs its own loop."""
        prepare(self.campaign)
        left = self.loose / FIRST_LOOP_FOLDER
        left.mkdir()
        (left / "OUTCAR").write_text("of an attempt that is gone\n")
        self.assertEqual(self.run_final()["status"], "complete")
        (aside,) = (self.loose / "previous_attempts").iterdir()
        self.assertTrue(aside.name.startswith("first_loop.left."), aside.name)
        self.assertEqual((aside / "OUTCAR").read_text(), "of an attempt that is gone\n")
        self.assertEqual(self.loop(self.loose)["status"], "converged")
        self.assertTrue((left / "OUTCAR").read_text() != "of an attempt that is gone\n")
        self.assertEqual(runner._archive_counts(self.loose), {"failed": 0, "interrupted": 0, "launcher_error": 0})
        self.assertEqual([run["attempt"] for run in first_loops(self.state)], ["current", "current"])

    def test_a_launcher_that_cannot_start_is_relaunched_without_a_retry(self):
        config = read_json(self.campaign / "config.json")
        command = config["vasp"]["command"]
        self.set_config(command=["no_such_vasp_launcher"])
        with self.assertRaisesRegex(runner.LauncherError, "Could not start the VASP launcher"):
            self.run_final()
        self.assertEqual(read_json(self.loose / "attempt.json")["status"], "launcher_error")
        self.assertEqual(self.loop(self.loose)["status"], "launcher_error")
        self.set_config(command=command)
        self.assertEqual(self.run_final()["status"], "complete")
        self.assertEqual(read_json(self.loose / "previous_attempts" / "001" / "archive.json")["kind"], "launcher_error")

    def test_the_loop_needs_the_time_of_a_single_point(self):
        """The loop cannot be stopped cleanly as a relaxation can, so it starts only when the job has
        the time a single point needs (scheduler.min_remaining_s.single_point, 5400 s)."""
        # a 24 h job with one hour left: enough to start a relaxation (1800 s), not this loop
        limits = {"SLURM_JOB_START_TIME": str(time.time() - 82800), "SLURM_JOB_END_TIME": str(time.time() + 3600)}
        with patch.dict(os.environ, limits):
            result = self.run_final()
        self.assertEqual((result["status"], result["stopped_stage"]), ("incomplete_time_limit", STAGE_LOOSE))
        self.assertIn("the first electronic loop of 01_loose needs at least 5400 s (single_point)", result["reason"])
        self.assertEqual(calls(self.state), [])
        self.assertFalse((self.loose / "attempt.json").exists())
        self.assertEqual(read_incar(self.loose / "INCAR")["ICHARG"], "2")  # nothing was started, nothing is left
        self.assertEqual(self.run_final()["status"], "complete")

    def cut_in_the_loop(self):
        """The job is cut while the first loop runs: SIGTERM reaches the runner, VASP goes with it."""
        real = runner._Run.launch

        def launch(run, folder, kind, attempt, attempt_path=None):
            if Path(folder).name != FIRST_LOOP_FOLDER:
                return real(run, folder, kind, attempt, attempt_path)
            run.launches += 1
            run.stopper.active = {
                "folder": Path(folder),
                "kind": kind,
                "attempt": attempt,
                "attempt_path": Path(attempt_path),
            }
            run.stopper._handle(signal.SIGTERM, None)
            run.stopper.active = None
            return -15, None, 1.0

        return patch.object(runner._Run, "launch", launch)

    def test_the_time_limit_during_the_loop(self):
        """SIGTERM while the loop runs: the record of the stage's attempt is the one that is marked,
        and the next job runs the loop again without --retry."""
        with self.cut_in_the_loop():
            result = self.run_final()
        self.assertEqual((result["status"], result["stopped_stage"]), ("incomplete_time_limit", STAGE_LOOSE))
        self.assertIn("interrupted (SIGTERM) during the first electronic loop", result["reason"])
        attempt = read_json(self.loose / "attempt.json")
        self.assertEqual((attempt["status"], attempt["stop_signal"]), ("interrupted", "SIGTERM"))
        self.assertEqual(self.loop(self.loose)["status"], "interrupted")
        self.assertFalse((self.loose / FIRST_LOOP_FOLDER / "attempt.json").exists())  # one record: that of the stage
        self.assertFalse((self.loose / FIRST_LOOP_FOLDER / "STOPCAR").exists())  # no STOPCAR for a single point
        self.assertEqual(self.run_final()["status"], "complete")
        self.assertEqual(read_json(self.loose / "previous_attempts" / "001" / "archive.json")["kind"], "interrupted")
        self.assertEqual(calls(self.state)[:2], [f"{STAGE_LOOSE}/first_loop", STAGE_LOOSE])

    def test_a_refill_leaves_a_loop_that_was_cut_twice_to_the_user(self):
        """A loop that is cut starts again from nothing, so one that does not fit into a job would
        use every continuation of the stage. The refill resubmits it once, as it does a single point."""
        self.assertIsNone(_stall_reason(self.state, self.campaign, STAGE_LOOSE))
        with self.cut_in_the_loop():
            self.assertEqual(self.run_final()["status"], "incomplete_time_limit")
            self.assertIsNone(_stall_reason(self.state, self.campaign, STAGE_LOOSE))  # once: it is continued
            self.assertEqual(self.run_final()["status"], "incomplete_time_limit")
        self.assertEqual(
            _stall_reason(self.state, self.campaign, STAGE_LOOSE),
            "the first electronic loop of 01_loose was cut off twice without finishing; it must fit into one job "
            "(vasp.first_loop_nelm caps its steps)",
        )
        self.assertIsNone(_stall_reason(self.state, self.campaign, STAGE_FINAL))
        self.set_config(first_loop_nelm=150)  # a change of config.json lifts the hold for one more job
        self.assertIsNone(_stall_reason(self.state, self.campaign, STAGE_LOOSE))
        self.assertEqual(self.run_final()["status"], "complete")  # by hand it is continued as before
        self.assertIsNone(_stall_reason(self.state, self.campaign, STAGE_LOOSE))

    @POSIX_ONLY
    def test_a_job_killed_in_the_loop_is_continued(self):
        marker(self.state, "kill_first_loop_01_loose")
        killed = run_cli(["run-state", str(self.state), "--through", "final", "--execute"])
        self.assertEqual(killed.returncode, -signal.SIGKILL)
        self.assertEqual(read_json(self.loose / "attempt.json")["status"], "running")
        self.assertFalse((self.loose / "OUTCAR").exists())
        self.assertEqual(self.run_final()["status"], "complete")
        self.assertEqual(read_json(self.loose / "previous_attempts" / "001" / "archive.json")["kind"], "interrupted")
        self.assertEqual(self.loop(self.loose)["status"], "converged")

    def test_a_runner_that_dies_in_the_loop_is_continued(self):
        """A job killed while the loop runs leaves the attempt of the stage as running: the next job
        continues it, without --retry, and runs the loop again."""
        with self.launch_that(dies_in=FIRST_LOOP_FOLDER), self.assertRaises(_Died):
            self.run_final()
        self.assertEqual(read_json(self.loose / "attempt.json")["status"], "running")
        self.assertEqual(self.loop(self.loose)["status"], "running")
        self.assertEqual(submission_check(self.state, "final")["action"], "submit")
        # a killed runner also leaves the POTCAR link of the loop, which would point nowhere in an archive
        shutil.copy2(self.loose / "POTCAR", self.loose / FIRST_LOOP_FOLDER / "POTCAR")
        self.assertEqual(self.run_final()["status"], "complete")
        archive = self.loose / "previous_attempts" / "001"
        self.assertEqual(read_json(archive / "archive.json")["kind"], "interrupted")
        self.assertTrue((archive / FIRST_LOOP_FOLDER / "INCAR").is_file())
        self.assertFalse((archive / FIRST_LOOP_FOLDER / "POTCAR").exists())
        loop = self.loop(self.loose)
        self.assertEqual(loop["status"], "converged")
        self.assertNotIn("reused_from", loop)
        self.assertEqual(
            calls(self.state), [f"{STAGE_LOOSE}/first_loop", STAGE_LOOSE, f"{STAGE_FINAL}/first_loop", STAGE_FINAL]
        )


class TakenOverTests(_Base):
    """A loop that converged is not run twice for the same start."""

    def test_the_time_limit_between_the_loop_and_the_relaxation(self):
        with self.stop_after_the_loop():
            outcome = self.run_final()
        self.assertEqual((outcome["status"], outcome["stopped_stage"]), ("incomplete_time_limit", STAGE_LOOSE))
        self.assertIn("after the first electronic loop had converged, before the relaxation", outcome["reason"])
        attempt = read_json(self.loose / "attempt.json")
        self.assertEqual(attempt["status"], "interrupted")
        self.assertEqual(self.loop(self.loose)["status"], "converged")
        self.assertFalse((self.loose / "OUTCAR").exists())
        density = self.loop(self.loose)["density"]["sha256"]
        self.assertEqual(file_hash(self.loose / "CHGCAR"), density)
        # between the two jobs `cleanup` leaves the density alone, also after the attempt is archived
        self.assertEqual(cleanup(self.campaign)["n_files"], 0)
        self.assertEqual(submission_check(self.state, "final")["action"], "submit")
        self.assertEqual(self.run_final()["status"], "complete")
        self.assertEqual(
            calls(self.state), [f"{STAGE_LOOSE}/first_loop", STAGE_LOOSE, f"{STAGE_FINAL}/first_loop", STAGE_FINAL]
        )
        loop = self.loop(self.loose)
        self.assertEqual((loop["status"], loop["reused_from"]), ("converged", "previous_attempts/001/first_loop"))
        self.assertEqual(loop["density"]["sha256"], density)
        self.assertEqual(loop["density"]["written_by"], "01_loose/previous_attempts/001/first_loop")
        self.assertNotIn("elapsed_s", loop)  # no VASP ran for it in this attempt
        self.assertFalse((self.loose / FIRST_LOOP_FOLDER).exists())
        archive = self.loose / "previous_attempts" / "001"
        self.assertEqual(read_json(archive / "archive.json")["kind"], "interrupted")
        self.assertTrue((archive / FIRST_LOOP_FOLDER / "OUTCAR").is_file())
        self.assertFalse((archive / FIRST_LOOP_FOLDER / "CHGCAR").exists())  # it is where the relaxation read it
        check = read_json(self.loose / "attempt.json")["first_loop_check"]
        self.assertEqual((check["status"], check["source"]), ("same", "01_loose/previous_attempts/001/first_loop"))
        loops = first_loops(self.state)
        self.assertEqual(
            [(run["attempt"], run["reused"]) for run in loops if run["stage"] == STAGE_LOOSE],
            [("001", False), ("current", True)],
        )
        (note,) = [
            n for n in collect(self.campaign)["summary"]["protocol_notes"] if n.startswith("vasp.first_loop_nelm")
        ]
        # the loop is counted once, where it ran; the attempt that took it over ran none
        self.assertIn(
            "in 3 of 3 attempts of the relaxation stages the first electronic loop ran alone before any atom moved. "
            "1 of them took over the loop that the attempt before had run for the same start. Of the 2 loops that "
            "ran, 2 converged (3 steps).",
            note,
        )

    def test_a_runner_that_dies_before_the_relaxation_made_a_step(self):
        """The relaxation was given the density of its loop and wrote none of its own. The density
        goes back to its loop when the attempt is archived, and the next attempt takes the loop over."""
        with self.launch_that(dies_in=STAGE_LOOSE), self.assertRaises(_Died):
            self.run_final()
        density = self.loop(self.loose)["density"]["sha256"]
        self.assertEqual(file_hash(self.loose / "CHGCAR"), density)
        self.assertFalse((self.loose / FIRST_LOOP_FOLDER / "CHGCAR").exists())
        self.assertEqual(self.run_final()["status"], "complete")
        self.assertEqual(
            calls(self.state), [f"{STAGE_LOOSE}/first_loop", STAGE_LOOSE, f"{STAGE_FINAL}/first_loop", STAGE_FINAL]
        )
        self.assertEqual(self.loop(self.loose)["reused_from"], "previous_attempts/001/first_loop")
        self.assertEqual(self.loop(self.loose)["density"]["sha256"], density)

    def test_a_loop_is_taken_over_only_for_the_start_it_ran_for(self):
        with self.stop_after_the_loop():
            self.assertEqual(self.run_final()["status"], "incomplete_time_limit")
        self.set_config(first_loop_nelm=300)  # another INCAR of the loop: it runs again
        self.assertEqual(self.run_final()["status"], "complete")
        self.assertEqual(calls(self.state)[:3], [f"{STAGE_LOOSE}/first_loop"] * 2 + [STAGE_LOOSE])
        self.assertNotIn("reused_from", self.loop(self.loose))
        # the density of the loop that was not taken over is offered to `cleanup`
        listed = [Path(f["path"]).as_posix() for s in cleanup(self.campaign)["states"] for f in s["files"]]
        self.assertTrue([p for p in listed if p.endswith("01_loose/previous_attempts/001/first_loop/CHGCAR")], listed)

    def test_twice_in_a_row(self):
        with self.stop_after_the_loop():
            self.assertEqual(self.run_final()["status"], "incomplete_time_limit")
        with self.launch_that(dies_in=STAGE_LOOSE), self.assertRaises(_Died):
            self.run_final()  # takes the loop over, and dies before the relaxation
        self.assertEqual(self.loop(self.loose)["reused_from"], "previous_attempts/001/first_loop")
        self.assertEqual(self.run_final()["status"], "complete")
        # the third attempt takes over the same loop, which the first one ran
        self.assertEqual(self.loop(self.loose)["reused_from"], "previous_attempts/001/first_loop")
        self.assertEqual(calls(self.state)[:2], [f"{STAGE_LOOSE}/first_loop", STAGE_LOOSE])


class CarryTests(_Base):
    """vasp.restart = carry with other grids in the two stages: 02_final gets the moments of
    01_loose alone, so its first loop runs alone, started from those moments."""

    vasp = {"restart": "carry", "carried_moment_factor": 1.2, "first_loop_nelm": 200}

    def test_the_loop_starts_from_what_was_carried(self):
        self.assertEqual(self.run_final()["status"], "complete")
        self.assertEqual(
            calls(self.state),
            [f"{STAGE_LOOSE}/first_loop", STAGE_LOOSE, f"{STAGE_FINAL}/first_loop", STAGE_FINAL],
        )
        plan = read_json(self.state / "plan.json")
        self.assertEqual((plan["restart"], plan["carried_moment_factor"], plan["first_loop"]), ("carry", 1.2, "alone"))
        # 01_loose follows no run: a fresh start, through its loop
        self.assertIsNone(self.inputs(self.loose)["carried_state"])
        loose = read_incar(self.loose / "INCAR")
        self.assertEqual((loose["ICHARG"], "MAGMOM" in loose), ("1", False))
        self.assertEqual(self.loop(self.loose)["status"], "converged")
        # 02_final: the moments 01_loose printed, times the factor, start the loop and stay in the relaxation
        record = self.inputs(self.final)
        carried, loop = record["carried_state"], record["first_loop"]
        self.assertIsNone(carried["density"])
        self.assertIn("differ in a tag that sets the grids", carried["no_density_because"])
        alone, run = read_incar(self.final / FIRST_LOOP_FOLDER / "INCAR"), read_incar(self.final / "INCAR")
        self.assertEqual((alone["ICHARG"], alone["MAGMOM"]), ("2", "4.92 -0.84 0.06"))
        self.assertEqual((run["ICHARG"], run["MAGMOM"]), ("1", "4.92 -0.84 0.06"))
        self.assertEqual(carried["incar"], {"ISTART": "0", "ICHARG": "1", "MAGMOM": "4.92 -0.84 0.06"})
        self.assertEqual((carried["moment_factor"], carried["moments_muB"]), (1.2, dict(zip(IDS, MOMENTS))))
        self.assertEqual((loop["status"], loop["density"]["written_by"]), ("converged", "02_final/first_loop"))
        self.assertEqual(record["restart_chgcar"], loop["density"])
        attempt = read_json(self.final / "attempt.json")
        # two comparisons: with the run before (01_loose), and with its own loop
        self.assertEqual(
            (attempt["restart_check"]["status"], attempt["restart_check"]["source"]), ("same", STAGE_LOOSE)
        )
        self.assertEqual(attempt["first_loop_check"]["status"], "same")
        evidence = parse_run(self.final)["restart_evidence"]
        self.assertNotIn("carried", evidence)  # the density is that of the loop, not of the run before
        self.assertTrue(evidence["first_loop"]["read"])
        prepare(self.campaign)
        notes = collect(self.campaign)["summary"]["protocol_notes"]
        self.assertTrue([n for n in notes if "1 from its magnetic moments alone" in n], notes)
        self.assertTrue(
            [n for n in notes if n.startswith("vasp.first_loop_nelm: in 2 of 2 attempts of the relaxation stages")],
            notes,
        )

    def test_a_relaxation_that_leaves_the_state_of_its_loop_is_reported(self):
        marker(self.state, "moment_first_loop_02_final", "-4.0")  # the loop ends with the Fe moment reversed
        self.assertEqual(self.run_final()["status"], "complete")
        attempt = read_json(self.final / "attempt.json")
        check = attempt["first_loop_check"]
        self.assertEqual((attempt["status"], check["status"]), ("complete", "changed"))
        self.assertEqual(
            check["changed_atoms"],
            [{"atom_id": "a0001", "element": "Fe", "before_muB": -4.0, "after_muB": 4.1, "kind": "sign"}],
        )
        text = (
            "the magnetic state changed at the restart from 02_final/first_loop: Fe a0001 -4.00 -> +4.10 muB; "
            "E0 +0.000 eV. The relaxation went on in another electronic state than the one it was in"
        )
        self.assertEqual((check["text"], attempt["warnings"]), (text, [text]))
        result = collect(self.campaign)
        self.assertIn(f"02_final: {text}.", result["states"][0]["warnings"])
        self.assertTrue(result["states"][0]["final_valid"])  # reported; the energy is that of the state it ended in
        (note,) = [n for n in result["summary"]["protocol_notes"] if n.startswith("vasp.first_loop_nelm")]
        self.assertIn(
            "Of the 2 relaxations that were compared with their loop, 1 went on in another magnetic state", note
        )


class HandedOnTests(_Base):
    """vasp.restart = carry as `mechanet init` sets it up: the loose stage on the grids of the final
    one. Only the first run of 01_loose starts without a charge density."""

    vasp = {"restart": "carry", "first_loop_nelm": 200, "stage_overrides": SAME_GRIDS}

    def test_a_run_that_reads_a_density_needs_no_loop(self):
        marker(self.state, "stop_02_final")
        self.assertEqual(self.run_final()["status"], "incomplete_time_limit")
        self.assertEqual(self.run_final()["status"], "complete")
        self.assertEqual(calls(self.state), [f"{STAGE_LOOSE}/first_loop", STAGE_LOOSE, STAGE_FINAL, STAGE_FINAL])
        archive = self.final / "previous_attempts" / "001"
        self.assertEqual(
            self.loop(archive), {"alone": False, "because": "the run starts from the charge density of 01_loose"}
        )
        self.assertEqual(
            self.loop(self.final),
            {"alone": False, "because": "the run starts from the charge density of 02_final/previous_attempts/001"},
        )
        for folder in (archive, self.final):
            self.assertFalse((folder / FIRST_LOOP_FOLDER).exists())
            self.assertNotIn("first_loop_check", read_json(folder / "attempt.json"))
        # 01_loose wrote a density of its own at the geometry it reached: that one is handed on
        self.assertFalse((self.loose / "CHGCAR").read_bytes().endswith(b" first loop"))
        self.assertEqual(self.inputs(archive)["carried_state"]["density"]["written_by"], STAGE_LOOSE)
        (note,) = [
            n for n in collect(self.campaign)["summary"]["protocol_notes"] if n.startswith("vasp.first_loop_nelm")
        ]
        self.assertEqual(
            note,
            "vasp.first_loop_nelm: in 1 of 3 attempts of the relaxation stages the first electronic loop ran alone "
            "before any atom moved; the other 2 started from a charge density that was handed on. Of the 1 loops "
            "that ran, 1 converged (3 steps). Of the 1 relaxations that were compared with their loop, 0 went on in "
            "another magnetic state than the loop had reached.",
        )

    def test_the_density_of_a_loop_is_not_handed_on_as_that_of_its_relaxation(self):
        """01_loose wrote no density of its own: the file in its folder is the one its first loop
        wrote, at the geometry 01_loose started from. 02_final does not read it."""
        marker(self.state, "nochg_01_loose")
        self.assertEqual(self.run_final()["status"], "complete")
        self.assertTrue((self.loose / "CHGCAR").read_bytes().endswith(b" first loop"))
        carried = self.inputs(self.final)["carried_state"]
        self.assertIsNone(carried["density"])
        self.assertEqual(
            carried["no_density_because"],
            "01_loose wrote no CHGCAR of its own (the one in its folder is that of its first electronic loop)",
        )
        # so 02_final starts from the moments of 01_loose, through a loop of its own
        self.assertEqual(self.loop(self.final)["status"], "converged")
        self.assertEqual(
            calls(self.state), [f"{STAGE_LOOSE}/first_loop", STAGE_LOOSE, f"{STAGE_FINAL}/first_loop", STAGE_FINAL]
        )

    def test_a_later_stage_does_not_read_the_density_of_a_loop(self):
        """03_refine continues the charge density of 02_final. When 02_final wrote none, the file in
        its folder is the one it was started from: refused, whoever wrote it."""
        self.set_config(stage_overrides={})  # other grids: 02_final starts through its loop
        marker(self.state, "nochg_02_final")
        self.assertEqual(self.run_final()["status"], "complete")
        self.assertTrue((self.final / "CHGCAR").read_bytes().endswith(b" first loop"))
        with self.assertRaisesRegex(FileNotFoundError, "is the charge density 02_final was started from"):
            run_state(self.state, through="refine", execute=True)


class OwnFirstLoopTests(_Base):
    """The relaxation's own first loop: it starts from a converged density, and still it can fail."""

    vasp = {"restart": "carry", "first_loop_nelm": 200, "stage_overrides": SAME_GRIDS}
    reason = (
        "The first electronic loop of the relaxation did not converge in NELM = 60 steps, and VASP moved the atoms "
        "on its forces: with vasp.first_loop_nelm such a run is not used"
    )

    def test_such_a_run_is_not_accepted_and_the_next_attempt_starts_where_it_started(self):
        marker(self.state, "nelm_first_02_final")
        with self.assertRaises(StageFailed) as failed:
            self.run_final()
        self.assertIn(self.reason, str(failed.exception))
        attempt = read_json(self.final / "attempt.json")
        self.assertEqual((attempt["status"], attempt["reason"]), ("failed", self.reason))
        self.assertEqual(attempt["result"]["scf_convergence_flags"], [False, True])  # it ran to its end
        self.assertTrue(attempt["result"]["ionic_converged"])
        self.assertEqual(read_json(self.loose / "attempt.json")["status"], "complete")
        self.assertEqual(submission_check(self.state, "final")["status"], "skipped_needs_retry")
        start = (self.final / "POSCAR").read_bytes()
        self.assertEqual(self.run_final(retry=True)["status"], "complete")
        archive = self.final / "previous_attempts" / "001"
        record = self.inputs(self.final)
        self.assertEqual(
            record["continuation"]["why"],
            "input POSCAR of 001 (its first electronic loop did not converge: the steps after it are not used)",
        )
        self.assertEqual((archive / "POSCAR").read_bytes(), start)
        self.assertTrue(runner._same_start(self.final / "POSCAR", archive / "POSCAR"))
        # the density of the failed attempt is not handed on: the retry starts through a loop
        self.assertEqual(read_json(archive / "archive.json")["kind"], "failed")
        self.assertIn("failed", record["carried_state"]["no_density_because"])
        self.assertEqual(record["first_loop"]["status"], "converged")
        self.assertEqual(
            calls(self.state),
            [f"{STAGE_LOOSE}/first_loop", STAGE_LOOSE, STAGE_FINAL, f"{STAGE_FINAL}/first_loop", STAGE_FINAL],
        )
        result = collect(self.campaign)
        notes = result["summary"]["protocol_notes"]
        self.assertTrue(
            [n for n in notes if n.endswith("With vasp.first_loop_nelm such a run is not accepted.")], notes
        )
        (note,) = [n for n in notes if n.startswith("vasp.first_loop_nelm")]
        self.assertIn(
            "In 1 runs the first loop of the relaxation itself did not converge: those runs were not accepted", note
        )
        self.assertTrue(result["states"][0]["final_valid"])

    def test_stopped_at_the_time_limit_it_is_not_continued_either(self):
        marker(self.state, "nelm_first_02_final")
        marker(self.state, "stop_02_final")  # three ionic steps, then the STOPCAR of the time limit
        with self.assertRaises(StageFailed) as failed:
            self.run_final()
        self.assertIn(self.reason, str(failed.exception))
        self.assertEqual(read_json(self.final / "attempt.json")["status"], "failed")
        self.assertEqual(self.run_final(retry=True)["status"], "complete")
        self.assertIn("its first electronic loop did not converge", self.inputs(self.final)["continuation"]["why"])
        archive = self.final / "previous_attempts" / "001"
        self.assertEqual(read_json(archive / "archive.json")["kind"], "failed")
        # the atoms had moved in the stopped run: the retry starts from where that run started, not from there
        self.assertTrue(runner._same_start(self.final / "POSCAR", archive / "POSCAR"))
        self.assertFalse(runner._same_start(self.final / "POSCAR", archive / "CONTCAR"))
        self.assertFalse(runner._same_start(archive / "POSCAR", archive / "CONTCAR"))

    def test_an_attempt_whose_runner_died_is_judged_the_same_way(self):
        marker(self.state, "nelm_first_02_final")
        marker(self.state, "stop_02_final")
        with self.assertRaises(StageFailed):
            self.run_final()
        attempt = read_json(self.final / "attempt.json")
        left = {k: v for k, v in attempt.items() if k not in ("result", "reason", "finished_at_utc", "returncode")}
        write_json(self.final / "attempt.json", dict(left, status="running"))  # as a killed runner leaves it
        self.assertEqual(submission_check(self.state, "final")["action"], "submit")
        with self.assertRaises(StageFailed) as failed:
            self.run_final()  # a stopped relaxation would be continued: this one is not
        self.assertIn(self.reason, str(failed.exception))
        self.assertEqual(calls(self.state).count(STAGE_FINAL), 1)
        self.assertEqual(read_json(self.final / "attempt.json")["status"], "failed")
        self.assertEqual(submission_check(self.state, "final")["status"], "skipped_needs_retry")

    def test_the_refine_stage(self):
        marker(self.state, "nelm_first_03_refine")
        with self.assertRaisesRegex(StageFailed, "The first electronic loop of the relaxation did not converge"):
            run_state(self.state, through="refine", execute=True)
        refine = self.state / STAGE_REFINE
        self.assertEqual(
            self.loop(refine), {"alone": False, "because": "the run starts from the charge density of 02_final"}
        )
        self.assertEqual(run_state(self.state, through="refine", execute=True, retry=True)["status"], "complete")
        self.assertIn("its first electronic loop did not converge", self.inputs(refine)["continuation"]["why"])
        self.assertTrue(runner._same_start(refine / "POSCAR", self.final / "CONTCAR"))


class OwnFirstLoopWithoutTheRuleTests(_Base):
    vasp = {"restart": "carry", "stage_overrides": SAME_GRIDS}

    def test_without_the_key_such_a_run_is_accepted_as_before(self):
        marker(self.state, "nelm_first_02_final")
        self.assertEqual(self.run_final()["status"], "complete")
        self.assertEqual(read_json(self.final / "attempt.json")["result"]["scf_convergence_flags"], [False, True])

    def test_and_a_stopped_one_is_continued_from_where_it_stopped(self):
        marker(self.state, "nelm_first_02_final")
        marker(self.state, "stop_02_final")
        self.assertEqual(self.run_final()["status"], "incomplete_time_limit")
        self.assertEqual(self.run_final()["status"], "complete")
        self.assertIn("CONTCAR of 001", self.inputs(self.final)["continuation"]["why"])


class DensityNotReadTests(_Base):
    """VASP does not read the density of the loop (the synthetic one says so): the relaxation starts
    from scratch, and what counts is whether its own first loop converged."""

    def test_the_loop_of_the_relaxation_converged(self):
        marker(self.state, "chg_atomic_01_loose")
        marker(self.state, "first_loop_needs_01_loose", "20")  # NELM of the loose template is 30
        self.assertEqual(self.run_final()["status"], "complete")
        attempt = read_json(self.loose / "attempt.json")
        self.assertEqual(attempt["result"]["scf_convergence_flags"], [True, True])
        self.assertEqual(
            attempt["warnings"],
            [
                "VASP did not read the charge density of the first electronic loop: the relaxation started its "
                "electrons from scratch."
            ],
        )
        evidence = attempt["result"]["restart_evidence"]
        self.assertEqual((evidence["required"], evidence["first_loop"]["not_read"]), (None, True))
        result = collect(self.campaign)
        self.assertIn(
            "01_loose: VASP did not read the charge density of the first electronic loop; the relaxation started "
            "its electrons from scratch.",
            result["states"][0]["warnings"],
        )
        (note,) = [n for n in result["summary"]["protocol_notes"] if n.startswith("vasp.first_loop_nelm")]
        self.assertIn("In 1 VASP did not read the charge density of the loop.", note)

    def test_the_loop_of_the_relaxation_did_not(self):
        marker(self.state, "chg_atomic_01_loose")
        marker(self.state, "first_loop_needs_01_loose", "100")  # the loop alone has 200 steps, the relaxation 30
        with self.assertRaisesRegex(StageFailed, "did not converge in NELM = 30 steps, and VASP moved the atoms"):
            self.run_final()
        self.assertEqual(self.loop(self.loose)["status"], "converged")
        self.assertEqual(read_json(self.loose / "attempt.json")["status"], "failed")


class NotesTests(unittest.TestCase):
    def test_the_note_over_a_campaign(self):
        def run(alone=True, status="converged", iterations=50, reused=False, check="same", not_read=False, moved=False):
            return {
                "alone": alone,
                "status": status if alone else None,
                "iterations": iterations if alone else None,
                "reused": reused,
                "check": check if alone and status == "converged" else None,
                "not_read": not_read,
                "moved": moved,
            }

        self.assertIsNone(_first_loop_note([]))
        self.assertEqual(_electronic_start_notes([], 4, 0, []), [])
        runs = [
            run(iterations=40),
            run(iterations=120, reused=True, check="changed"),
            run(iterations=90, check=None, not_read=True),
            run(status="not_converged", iterations=200),
            run(status="interrupted", iterations=17),
            run(alone=False),
            run(alone=False, moved=True),
        ]
        self.assertEqual(
            _first_loop_note(runs),
            "vasp.first_loop_nelm: in 5 of 7 attempts of the relaxation stages the first electronic loop ran alone "
            "before any atom moved; the other 2 started from a charge density that was handed on. 1 of them took "
            "over the loop that the attempt before had run for the same start. Of the 4 loops that ran, 2 converged "
            "(40 to 90 electronic steps) and 1 stopped at the limit of steps: no atom was moved there, and the "
            "relaxation was not started. 1 did not end (a job that was cut, a crash, or a run that is still "
            "going). Of the 2 relaxations that were compared with their loop, 1 went on in another magnetic state "
            "than the loop had reached. In 1 VASP did not read the charge density of the loop. In 1 runs the first "
            "loop of the relaxation itself did not converge: those runs were not accepted, and the attempt after "
            "them starts from the geometry they started from.",
        )
        # every run started from a density that was handed on
        self.assertEqual(
            _first_loop_note([run(alone=False)]),
            "vasp.first_loop_nelm: in 0 of 1 attempts of the relaxation stages the first electronic loop ran alone "
            "before any atom moved; the other 1 started from a charge density that was handed on.",
        )
        first, loops = _electronic_start_notes([], 7, 1, runs)
        self.assertTrue(first.endswith("name its runs. With vasp.first_loop_nelm such a run is not accepted."))
        self.assertTrue(loops.startswith("vasp.first_loop_nelm: in 5 of 7"))
        # a campaign without the rule: the note of before, to the letter
        (old,) = _electronic_start_notes([], 7, 1)
        self.assertTrue(old.endswith("the warnings of each state name its runs."))


@unittest.skipIf(os.environ.get("MECHANET_SKIP_SLOW"), "slow plugin workflow disabled by environment")
class AnotherSurfaceAndReactionTests(unittest.TestCase):
    """Hydrogen evolution on Pt(111) from the example plug-in, as a project file states it: nothing
    in the rule names a reaction, an adsorbate or an element."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp())
        cls.env = patch.dict(os.environ, {"MECHANET_CONFIG_DIR": str(cls.tmp / "config")})
        cls.env.start()
        cls.project = cls.tmp / "pt"
        shutil.copytree(ROOT / "examples" / "pt_111", cls.project)
        data = yaml.safe_load((cls.project / "project.yaml").read_text())
        fake = cls.tmp / "fake_vasp.py"
        fake.write_text(FAKE_VASP)
        data.update(reaction="her", plugins=[str(ROOT / "examples" / "plugins" / "her.py")])
        data["scope"]["families"] = ["her_volmer_heyrovsky"]
        data["vasp"] = {
            "potcars": write_potcars(cls.tmp, ("Pt", "H")),
            "magmom_by_element": {"Pt": 0.6, "H": 0.0},
            "command": [sys.executable, "-I", str(fake)],
            "restart": "carry",
            "first_loop_nelm": 150,
        }
        data.pop("thermodynamics", None)
        (cls.project / "project.yaml").write_text(yaml.safe_dump(data, sort_keys=False))
        cls.campaign = cls.project / "campaign"
        cls.report = cli("generate", cls.project / "project.yaml")
        cli("prepare", cls.campaign)
        cls.states = sorted((cls.campaign / "states").iterdir())[:2]  # *H on one site, and the bare slab
        for state in cls.states:
            (state / "ctl").mkdir(exist_ok=True)
            (state / "ctl" / "first_loop_needs_01_loose").write_text("90")  # more than NELM of the template (60)
            assert run_state(state, through="final", execute=True)["status"] == "complete"

    @classmethod
    def tearDownClass(cls):
        cls.env.stop()
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_every_state_starts_through_its_loop(self):
        self.assertEqual(read_json(self.campaign / "config.json")["vasp"]["first_loop_nelm"], 150)
        self.assertFalse([n for n in self.report.get("notes", []) if "first_loop_nelm" in n])
        counts = set()
        for state in self.states:
            meta = read_json(state / "state.json")
            n = len(meta["atom_ids"])
            counts.add(n)
            self.assertEqual(read_json(state / "plan.json")["first_loop"], "alone")
            loose = state / STAGE_LOOSE
            loop = first_loop(loose)
            self.assertEqual((loop["status"], loop["nelm"], loop["iterations"]), ("converged", 150, 90))
            # the loop starts from the moments of the project file, atom by atom, as the relaxation would
            alone = read_incar(loose / FIRST_LOOP_FOLDER / "INCAR")
            self.assertEqual(len(alone["MAGMOM"].split()), n)
            self.assertEqual((alone["NELM"], alone["NSW"], read_incar(loose / "INCAR")["ICHARG"]), ("150", "0", "1"))
            attempt = read_json(loose / "attempt.json")
            self.assertEqual(attempt["result"]["scf_convergence_flags"], [True, True])
            self.assertEqual(attempt["first_loop_check"]["status"], "same")
            self.assertEqual(calls(state)[:2], [f"{STAGE_LOOSE}/first_loop", STAGE_LOOSE])
        self.assertEqual(len(counts), 2)  # the slab and the slab with one H
        self.assertTrue(cli("validate", self.campaign)["valid"])
        self.assertEqual(method_card(self.campaign)["electronic_start"]["first_loop_nelm"], 150)

    def test_generate_names_the_rule_for_a_project_file_without_it(self):
        data = yaml.safe_load((self.project / "project.yaml").read_text())
        del data["vasp"]["first_loop_nelm"]
        notes = _rules_that_are_off(data)
        self.assertTrue(
            [n for n in notes if n.startswith("vasp.first_loop_nelm is not set: a relaxation moves")], notes
        )


if __name__ == "__main__":
    unittest.main()
