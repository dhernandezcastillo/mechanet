"""The electronic state across restarts (vasp.restart).

Every VASP run of 01_loose and 02_final used to start its electrons from scratch: 02_final after
01_loose, and every continuation after the time limit, began from atomic densities and the
configured MAGMOM, and the charge density of a stopped run was deleted. A relaxation could so
leave the magnetic state it had reached each time its job was continued.

With ``vasp.restart: carry`` a run starts from the state of the run its geometry comes from: its
last local moments become MAGMOM, atom by atom, and its charge density is read where it can be
relied on (a stopped attempt of the same stage; 01_loose for 02_final when both use the same
grids). The state after the first converged step is compared with the one carried, and a change
of magnetic state is reported, never a reason to stop. Nothing depends on the reaction or the
surface. The setting is part of a state's plan, so a prepared campaign keeps its protocol.

The runs are synthetic (tests/support.py); ``stop_<stage>`` ends a relaxation as the runner's
STOPCAR does at the time limit, so the continuation is tested without signals, on every platform.
"""

import contextlib
import io
import json
import os
import shutil
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import yaml
from support import FAKE_VASP, make_campaign, marker, write_potcars

from mechanet import runner
from mechanet.analysis import collect
from mechanet.cli import main
from mechanet.energies import protocol_consistency
from mechanet.fileio import file_hash, read_json, write_json
from mechanet.project import init_project, load_project, resolve_config, validate_project
from mechanet.results import parse_run, restart_check, restart_checks, restart_endpoints
from mechanet.runner import cleanup, prepare, run_state
from mechanet.vasp import (
    STAGE_FINAL,
    STAGE_LOOSE,
    carried_incar,
    plan_restart,
    read_incar,
    restart_mode,
    same_grid,
    stage_settings,
)

ROOT = Path(__file__).resolve().parents[1]
MOMENTS = [4.1, -0.7, 0.05]  # Fe, O, H of the three-atom state: what the synthetic VASP prints
IDS = ["a0001", "a0002", "a0003"]


class _Base(unittest.TestCase):
    vasp = {"restart": "carry"}
    markers = ()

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
        for name in self.markers:
            marker(self.state, name)
        self.final, self.loose = self.state / STAGE_FINAL, self.state / STAGE_LOOSE

    def tearDown(self):
        self.env.stop()
        self.tmp.cleanup()

    def run_final(self, **kwargs):
        return run_state(self.state, through="final", execute=True, **kwargs)

    def stop_and_continue(self, between=None):
        """02_final is stopped after three ionic steps, then continued in a second run."""
        marker(self.state, "stop_02_final")
        self.assertEqual(self.run_final()["status"], "incomplete_time_limit")
        self.assertEqual(read_json(self.final / "attempt.json")["status"], "interrupted")
        if between:
            between()
        self.assertEqual(self.run_final()["status"], "complete")
        return self.final / "previous_attempts" / "001"

    def inputs(self, folder=None):
        return read_json((folder or self.final) / "input_hashes.json")


class SettingTests(unittest.TestCase):
    def test_fresh_is_the_default_and_carry_is_named(self):
        self.assertEqual(restart_mode({}), "fresh")
        self.assertEqual(restart_mode({"vasp": {"restart": None}}), "fresh")
        self.assertEqual(restart_mode({"vasp": {"restart": "carry"}}), "carry")
        with self.assertRaisesRegex(ValueError, "vasp.restart must be one of"):
            restart_mode({"vasp": {"restart": "warm"}})
        self.assertEqual((plan_restart({}), plan_restart({"restart": "carry"})), ("fresh", "carry"))

    def test_the_project_file(self):
        example = ROOT / "examples" / "ruo2_110"
        data = yaml.safe_load((example / "project.yaml").read_text())
        here = os.getcwd()
        os.chdir(example)  # the paths of the project file are relative to it
        try:
            self.assertEqual(validate_project({**data, "vasp": {**data["vasp"], "restart": "carry"}}), [])
            (problem,) = validate_project({**data, "vasp": {**data["vasp"], "restart": "warm"}})
        finally:
            os.chdir(here)
        self.assertEqual(problem, "unknown vasp.restart values: 'warm'; known: carry, fresh")
        # the example was written before the setting existed: its campaigns start fresh, as they did
        self.assertEqual(restart_mode(resolve_config(load_project(example / "project.yaml"), cluster=False)), "fresh")
        with tempfile.TemporaryDirectory() as tmp, patch.dict(os.environ, {"MECHANET_CONFIG_DIR": f"{tmp}/config"}):
            init_project(
                example / "slab" / "RuO2_110.vasp", Path(tmp) / "new", interactive=False, output=lambda *a: None
            )
            self.assertIn("  restart: carry", (Path(tmp) / "new" / "project.yaml").read_text())
            self.assertEqual(restart_mode(resolve_config(load_project(Path(tmp) / "new"), cluster=False)), "carry")

    def test_the_tags_of_a_run_that_carries_the_state(self):
        values = {"ISTART": "0", "ICHARG": "2", "ISPIN": "2", "ENCUT": "500"}
        self.assertEqual(carried_incar(values, [4.1, -0.7, 0.05])["MAGMOM"], "4.1 -0.7 0.05")
        self.assertEqual(carried_incar(values, [4.1, -0.7, 0.05])["ICHARG"], "2")
        self.assertEqual(carried_incar(values, None, density=True), {**values, "ICHARG": "1"})
        self.assertEqual(values["ICHARG"], "2")  # the prepared tags are not touched
        # a charge density goes from one run to another only on the same grids
        self.assertTrue(same_grid({"ENCUT": "500", "PREC": "Accurate"}, {"ENCUT": "500.0", "PREC": "accurate"}))
        self.assertFalse(same_grid({"ENCUT": "500", "PREC": "Normal"}, {"ENCUT": "500", "PREC": "Accurate"}))
        self.assertFalse(same_grid({"ENCUT": "400"}, {"ENCUT": "500"}))
        self.assertFalse(same_grid({"ISPIN": "1"}, {"ISPIN": "2"}))


class FreshTests(_Base):
    """Without the setting nothing changes: the protocol every campaign so far has run."""

    vasp = None

    def test_every_run_starts_from_scratch_and_the_stopped_density_is_deleted(self):
        prepare(self.campaign)
        prepared = (self.final / "INCAR").read_text()
        self.assertNotIn("restart", read_json(self.state / "plan.json"))
        self.assertNotIn("LMAXMIX", read_incar(self.loose / "INCAR"))
        archive = self.stop_and_continue()
        self.assertEqual((self.final / "INCAR").read_text(), prepared)
        self.assertEqual((read_incar(self.final / "INCAR")["ICHARG"], "MAGMOM" in prepared), ("2", False))
        record = read_json(archive / "archive.json")
        self.assertEqual([entry["name"] for entry in record["removed_restart_files"]], ["CHGCAR"])
        self.assertNotIn("kept_restart_files", record)
        self.assertNotIn("carried_state", self.inputs())
        self.assertNotIn("restart_check", read_json(self.final / "attempt.json"))
        self.assertEqual(restart_checks(self.state), [])
        self.assertEqual(parse_run(self.final)["restart_evidence"]["required"], None)
        self.assertNotIn("restart_checks", collect(self.campaign)["states"][0])


class CarryTests(_Base):
    def test_the_final_stage_starts_from_the_moments_of_the_loose_one(self):
        self.assertEqual(self.run_final()["status"], "complete")
        self.assertEqual(read_json(self.state / "plan.json")["restart"], "carry")
        # 01_loose follows no run: its INCAR is the prepared one, a fresh start
        self.assertIsNone(self.inputs(self.loose)["carried_state"])
        loose = read_incar(self.loose / "INCAR")
        self.assertEqual((loose["ICHARG"], "MAGMOM" in loose, loose["LMAXMIX"]), ("2", False, "4"))
        carried = self.inputs()["carried_state"]
        self.assertEqual((carried["source"], carried["kind"], carried["ionic_step"]), (STAGE_LOOSE, "stage", 2))
        self.assertEqual(carried["moments_muB"], dict(zip(IDS, MOMENTS)))
        self.assertTrue(carried["moments_as_MAGMOM"])
        # the templates differ in PREC, so the grids differ: the moments carry the state, not the density
        self.assertIsNone(carried["density"])
        self.assertIn("differ in a tag that sets the grids", carried["no_density_because"])
        final = read_incar(self.final / "INCAR")
        self.assertEqual((final["ISTART"], final["ICHARG"], final["MAGMOM"]), ("0", "2", "4.1 -0.7 0.05"))
        self.assertEqual(carried["incar"], {"ISTART": "0", "ICHARG": "2", "MAGMOM": "4.1 -0.7 0.05"})
        self.assertFalse((self.final / "previous_attempts").exists())
        # the run went on in the state it was given; energies of the two stages are not compared
        check = read_json(self.final / "attempt.json")["restart_check"]
        self.assertEqual((check["status"], check["source"], check["changed_atoms"]), ("same", STAGE_LOOSE, []))
        self.assertIsNone(check["e0_shift_eV"])
        self.assertEqual(check["max_moment_change_muB"], 0.0)
        # preparing again accepts the INCAR the runner wrote, and refuses any other change to it
        prepare(self.campaign)
        (self.final / "INCAR").write_text((self.final / "INCAR").read_text().replace("ENCUT = 500", "ENCUT = 400"))
        with self.assertRaisesRegex(ValueError, "INCAR was modified after preparation"):
            prepare(self.campaign)

    def test_a_continuation_reads_the_density_and_the_moments_of_the_stopped_run(self):
        archive = self.stop_and_continue()
        record = read_json(archive / "archive.json")
        self.assertEqual((record["kind"], record["removed_restart_files"]), ("interrupted", []))
        self.assertEqual([entry["name"] for entry in record["kept_restart_files"]], ["CHGCAR"])
        self.assertFalse((archive / "CHGCAR").exists())  # no second copy: it stayed in the stage folder
        carried = self.inputs()["carried_state"]
        self.assertEqual(carried["source"], "02_final/previous_attempts/001")
        self.assertEqual((carried["kind"], carried["ionic_step"]), ("continuation", 3))
        self.assertEqual(carried["moments_muB"], dict(zip(IDS, MOMENTS)))
        self.assertEqual(carried["density"]["written_by"], "02_final/previous_attempts/001")
        self.assertGreater(carried["density"]["bytes"], 0)
        self.assertIsNone(carried["no_density_because"])
        final = read_incar(self.final / "INCAR")
        self.assertEqual((final["ISTART"], final["ICHARG"], final["MAGMOM"]), ("0", "1", "4.1 -0.7 0.05"))
        self.assertEqual(self.inputs()["restart_chgcar"], carried["density"])
        # the archived attempt keeps the INCAR it ran with: the one that carried the state of 01_loose
        self.assertEqual(read_incar(archive / "INCAR")["ICHARG"], "2")
        # VASP's own start-up text says the density was read; it is an offer, not a requirement
        result = parse_run(self.final)
        self.assertEqual(result["restart_evidence"]["required"], None)
        self.assertEqual(
            result["restart_evidence"]["carried"], {"file": "CHGCAR", "read": True, "not_read": False, "markers": []}
        )
        attempt = read_json(self.final / "attempt.json")
        check = attempt["restart_check"]
        self.assertEqual(
            (check["status"], check["source_ionic_step"], check["first_converged_ionic_step"]), ("same", 3, 1)
        )
        self.assertAlmostEqual(check["e0_shift_eV"], 0.002, places=6)  # one ionic step apart, same stage
        self.assertEqual(attempt["warnings"], [])
        rows = collect(self.campaign)["states"]
        self.assertEqual(
            [(c["stage"], c["attempt"], c["status"]) for c in rows[0]["restart_checks"]],
            [(STAGE_FINAL, "001", "same"), (STAGE_FINAL, "current", "same")],
        )
        self.assertFalse([w for w in rows[0]["warnings"] if "magnetic state" in w])
        self.assertFalse([r for r in rows[0]["final_exclusion_reasons"] if "restart" in r.lower()])

    def test_a_change_of_magnetic_state_is_reported_and_does_not_stop_the_run(self):
        # the continuation comes out with the moment of the Fe reversed
        self.stop_and_continue(between=lambda: marker(self.state, "moment_02_final", "-4.0"))
        attempt = read_json(self.final / "attempt.json")
        check = attempt["restart_check"]
        self.assertEqual((attempt["status"], check["status"]), ("complete", "changed"))
        self.assertEqual(
            check["changed_atoms"],
            [{"atom_id": "a0001", "element": "Fe", "before_muB": 4.1, "after_muB": -4.0, "kind": "sign"}],
        )
        self.assertAlmostEqual(check["max_moment_change_muB"], 8.1)
        text = (
            "the magnetic state changed at the restart from 02_final/previous_attempts/001: "
            "Fe a0001 +4.10 -> -4.00 muB; E0 +0.002 eV. The relaxation went on in another electronic state "
            "than the one it was in"
        )
        self.assertEqual((check["text"], attempt["warnings"]), (text, [text]))
        row = collect(self.campaign)["states"][0]
        self.assertIn(f"{STAGE_FINAL}: {text}.", row["warnings"])
        self.assertTrue(row["final_valid"])  # reported; the energy is that of the state it ended in

    def test_a_moment_below_the_threshold_or_on_hydrogen_is_no_change(self):
        carried = {
            "source": "x",
            "kind": "continuation",
            "energy_e0_eV": -100.0,
            "moments_muB": dict(zip(IDS, MOMENTS)),
        }
        self.run_final()

        def status(moments, threshold=0.5):
            write_json(self.state / "moments.json", moments)
            shutil.rmtree(self.final)
            self.run_final()
            return restart_check(self.final, carried, IDS, self.meta["symbols"], threshold)["status"]

        self.assertEqual(status([3.7, -0.7, 0.05]), "same")  # 0.4 muB
        self.assertEqual(status([3.5, -0.7, 0.05]), "changed")  # 0.6 muB
        self.assertEqual(status([3.5, -0.7, 0.05], threshold=1.0), "same")  # analysis.moment_change_muB
        self.assertEqual(status([4.1, 0.7, 0.05]), "changed")  # the sign of the O moment
        self.assertEqual(status([4.1, -0.7, -0.9]), "same")  # H is left out, as in the spin check

    def test_a_failed_attempt_hands_on_its_moments_but_not_its_density(self):
        marker(self.state, "fail_02_final")
        with self.assertRaisesRegex(RuntimeError, "Final geometry"):
            self.run_final()
        self.assertEqual(self.run_final(retry=True)["status"], "complete")
        record = read_json(self.final / "previous_attempts" / "001" / "archive.json")
        self.assertEqual((record["kind"], [e["name"] for e in record["removed_restart_files"]]), ("failed", ["CHGCAR"]))
        self.assertNotIn("kept_restart_files", record)
        carried = self.inputs()["carried_state"]
        self.assertEqual((carried["source"], carried["kind"]), ("02_final/previous_attempts/001", "continuation"))
        self.assertIsNone(carried["density"])
        self.assertIn("failed", carried["no_density_because"])
        final = read_incar(self.final / "INCAR")
        self.assertEqual((final["ICHARG"], final["MAGMOM"]), ("2", "4.1 -0.7 0.05"))

    def test_prepare_reads_the_incar_of_a_carried_start_and_never_writes_it(self):
        """The runner of a state sets ISTART, ICHARG and MAGMOM before every attempt and then records
        them. prepare runs without the state lock, while jobs run (submit and every refill call it):
        it accepts an INCAR that differs from the prepared one in those tags alone and leaves it as
        it is. Any other change is refused, and an INCAR changed after its run is caught by the
        hash that run recorded."""
        self.assertEqual(run_state(self.state, through="loose", execute=True)["status"], "complete")
        prepared = (self.final / "INCAR").read_text()
        # what a runner leaves that died between writing the INCAR and recording it
        left = prepared.replace("ICHARG = 2", "ICHARG = 1") + "MAGMOM = 9 9 9\n"
        (self.final / "INCAR").write_text(left)
        prepare(self.campaign)
        self.assertEqual((self.final / "INCAR").read_text(), left)
        (self.final / "INCAR").write_text(left.replace("ENCUT = 500", "ENCUT = 400"))
        with self.assertRaisesRegex(ValueError, "INCAR was modified after preparation"):
            prepare(self.campaign)
        (self.final / "INCAR").write_text(left)
        # the next attempt writes its own INCAR: the one left behind starts no run
        self.assertEqual(self.run_final()["status"], "complete")
        final = read_incar(self.final / "INCAR")
        self.assertEqual((final["ICHARG"], final["MAGMOM"]), ("2", "4.1 -0.7 0.05"))
        self.assertEqual(self.inputs()["carried_state"]["incar"], {k: final[k] for k in ("ISTART", "ICHARG", "MAGMOM")})
        (self.final / "INCAR").write_text(left)
        prepare(self.campaign)
        with self.assertRaisesRegex(ValueError, "Input changed after this attempt"):
            self.run_final()

    def test_a_submit_while_a_job_starts_does_not_change_what_the_job_runs(self):
        """prepare() of another process (`mechanet submit`, a refill) lands between the runner's
        INCAR and its record, for a first attempt and for a continuation: the job runs the INCAR
        it records, with the carried state."""
        real = runner._carry_state
        calls = []

        def carry(run, stage, folder, spec, continuation):
            record = real(run, stage, folder, spec, continuation)
            calls.append(stage)
            prepare(self.campaign)  # the other process
            return record

        marker(self.state, "follow_magmom")  # the moments a run prints are those it was started with
        marker(self.state, "stop_02_final")
        with patch.object(runner, "_carry_state", carry):
            self.assertEqual(self.run_final()["status"], "incomplete_time_limit")
            self.assertEqual(self.run_final()["status"], "complete")
        self.assertEqual(calls, [STAGE_LOOSE, STAGE_FINAL, STAGE_FINAL])
        for folder, charge in ((self.final / "previous_attempts" / "001", "2"), (self.final, "1")):
            tags = read_incar(folder / "INCAR")
            record = self.inputs(folder)
            self.assertEqual((tags["ICHARG"], tags["MAGMOM"]), (charge, "4.1 -0.7 0.05"))
            self.assertEqual(record["carried_state"]["incar"], {k: tags[k] for k in ("ISTART", "ICHARG", "MAGMOM")})
            self.assertEqual(record["files"]["INCAR"], file_hash(folder / "INCAR"))
            # follow_magmom: a run started without the carried MAGMOM would print other moments
            self.assertEqual(read_json(folder / "attempt.json")["restart_check"]["status"], "same")
        row = collect(self.campaign)["states"][0]
        self.assertTrue(row["final_valid"])
        self.assertFalse([r for r in row["final_exclusion_reasons"] if "hash" in r])

    def _as_a_killed_runner_leaves_it(self, folder):
        """attempt.json as the runner wrote it before it started VASP: nothing recorded after."""
        attempt = read_json(folder / "attempt.json")
        self.assertIn("restart_check", attempt)
        after = ("restart_check", "warnings", "result", "restart_evidence", "finished_at_utc", "elapsed_s")
        left = {k: v for k, v in attempt.items() if k not in after + ("returncode", "reason", "output_hashes")}
        write_json(folder / "attempt.json", dict(left, status="running"))
        return attempt["restart_check"]

    def test_a_change_of_state_in_a_job_that_was_killed_is_reported_by_the_next_run(self):
        """A runner that is killed with its job compares nothing. The run after it compares itself
        with that attempt only, so the attempt's own comparison is made when it is archived."""
        marker(self.state, "stop_02_final")
        self.assertEqual(self.run_final()["status"], "incomplete_time_limit")
        marker(self.state, "moment_02_final", "-4.0")  # from here on the Fe moment is reversed
        marker(self.state, "stop_02_final")
        self.assertEqual(self.run_final()["status"], "incomplete_time_limit")
        made = self._as_a_killed_runner_leaves_it(self.final)
        self.assertEqual(self.run_final()["status"], "complete")
        archived = read_json(self.final / "previous_attempts" / "002" / "attempt.json")
        check = archived["restart_check"]
        self.assertIn("by a later run-state", check.pop("recorded"))
        self.assertEqual(check, made)
        self.assertEqual((check["status"], check["source"]), ("changed", "02_final/previous_attempts/001"))
        self.assertEqual(archived["warnings"], [check["text"]])
        row = collect(self.campaign)["states"][0]
        self.assertEqual(
            [(c["attempt"], c["status"]) for c in row["restart_checks"]],
            [("001", "same"), ("002", "changed"), ("current", "same")],
        )
        self.assertIn(f"{STAGE_FINAL} (attempt 002): {check['text']}.", row["warnings"])

    def test_a_run_whose_runner_died_after_vasp_ended_is_compared_when_it_is_finalized(self):
        self.stop_and_continue(between=lambda: marker(self.state, "moment_02_final", "-4.0"))
        made = self._as_a_killed_runner_leaves_it(self.final)
        outcome = self.run_final()
        stages = {entry["stage"]: entry["status"] for entry in outcome["stages"]}
        self.assertEqual((outcome["status"], stages[STAGE_FINAL]), ("complete", "finalized"))
        record = read_json(self.final / "attempt.json")
        check = record["restart_check"]
        self.assertIn("by a later run-state", check.pop("recorded"))
        self.assertEqual((record["status"], check), ("complete", made))
        self.assertEqual(record["warnings"][0], check["text"])
        row = collect(self.campaign)["states"][0]
        self.assertIn(f"{STAGE_FINAL}: {check['text']}.", row["warnings"])
        # a run that carried nothing gets no comparison this way either
        self.assertNotIn("restart_check", read_json(self.loose / "attempt.json"))

    def test_the_density_of_the_attempt_before_a_killed_one_is_not_handed_on(self):
        """A job that is killed writes no CHGCAR: the file in the folder is the one its attempt was
        started from, the density of an earlier step than the moments carried from the killed
        attempt. The next attempt starts from those moments alone."""
        marker(self.state, "chgtag")  # every run writes its own bytes, as real densities are
        marker(self.state, "stop_02_final")
        self.assertEqual(self.run_final()["status"], "incomplete_time_limit")
        first = file_hash(self.final / "CHGCAR")
        marker(self.state, "stop_02_final")
        marker(self.state, "nochg_02_final")
        self.assertEqual(self.run_final()["status"], "incomplete_time_limit")
        self.assertEqual(self.inputs()["carried_state"]["density"]["sha256"], first)
        self.assertEqual(file_hash(self.final / "CHGCAR"), first)  # the second attempt wrote none
        self.assertEqual(self.run_final()["status"], "complete")
        carried = self.inputs()["carried_state"]
        self.assertEqual((carried["source"], carried["density"]), ("02_final/previous_attempts/002", None))
        self.assertIn("wrote no charge density of its own", carried["no_density_because"])
        self.assertEqual(carried["incar"], {"ISTART": "0", "ICHARG": "2", "MAGMOM": "4.1 -0.7 0.05"})
        self.assertIsNone(self.inputs()["restart_chgcar"])
        self.assertNotEqual(file_hash(self.final / "CHGCAR"), first)  # its own, written at its end
        # an attempt that did write one hands it on, however many came before it
        shutil.rmtree(self.final)
        prepare(self.campaign)
        for _ in range(2):
            marker(self.state, "stop_02_final")
            self.assertEqual(self.run_final()["status"], "incomplete_time_limit")
        self.assertEqual(self.run_final()["status"], "complete")
        carried = self.inputs()["carried_state"]
        self.assertEqual(carried["density"]["written_by"], "02_final/previous_attempts/002")
        self.assertEqual(read_incar(self.final / "INCAR")["ICHARG"], "1")

    def test_a_prepared_campaign_keeps_its_protocol(self):
        prepare(self.campaign)
        config = read_json(self.campaign / "config.json")
        config["vasp"]["restart"] = "fresh"
        write_json(self.campaign / "config.json", config)
        with self.assertRaisesRegex(
            ValueError, "was prepared with vasp.restart = 'carry', but config.json now says 'fresh'"
        ):
            prepare(self.campaign)
        del config["vasp"]["restart"]
        write_json(self.campaign / "config.json", config)
        with self.assertRaisesRegex(ValueError, "a prepared state keeps its protocol"):
            prepare(self.campaign)

    def test_energies_from_the_two_protocols_are_told_apart(self):
        self.assertEqual(self.run_final()["status"], "complete")
        other = self.campaign / "states" / "other"
        shutil.copytree(self.state, other)
        plan = read_json(other / "plan.json")
        del plan["restart"]
        write_json(other / "plan.json", plan)
        check = protocol_consistency(self.campaign, [self.state.name, "other"], STAGE_FINAL)
        self.assertFalse(check["consistent"])
        self.assertEqual(
            check["differences"]["electrons at a restart (vasp.restart)"],
            {"carry": [self.state.name], "fresh": ["other"]},
        )
        self.assertIn("electrons at a restart (vasp.restart) carry (1 state: test_state) vs fresh", check["warning"])
        same = protocol_consistency(self.campaign, [self.state.name], STAGE_FINAL)
        self.assertTrue(same["consistent"])


class SameGridTests(_Base):
    """Both stages on the same grids, and 01_loose writes its density: 02_final reads it."""

    vasp = {"restart": "carry", "stage_overrides": {STAGE_LOOSE: {"PREC": "Accurate", "LCHARG": ".TRUE."}}}

    def test_the_density_goes_from_the_loose_to_the_final_stage(self):
        self.assertEqual(self.run_final()["status"], "complete")
        carried = self.inputs()["carried_state"]
        self.assertEqual((carried["source"], carried["density"]["written_by"]), (STAGE_LOOSE, STAGE_LOOSE))
        self.assertEqual(carried["density"]["sha256"], file_hash(self.loose / "CHGCAR"))
        self.assertEqual(read_incar(self.final / "INCAR")["ICHARG"], "1")
        self.assertTrue(parse_run(self.final)["restart_evidence"]["carried"]["read"])
        # 01_loose/CHGCAR is kept while 02_final may still read it, and offered for deletion after
        listed = [Path(f["path"]).parent.name for s in cleanup(self.campaign)["states"] for f in s["files"]]
        self.assertIn(STAGE_LOOSE, listed)

    def test_a_density_vasp_could_not_read_is_recorded_and_the_moments_start_the_run(self):
        marker(self.state, "chg_atomic_02_final")  # VASP reports an atomic start although CHGCAR is there
        self.assertEqual(self.run_final()["status"], "complete")
        evidence = parse_run(self.final)["restart_evidence"]
        self.assertEqual((evidence["required"], evidence["fallback"]), (None, False))
        self.assertEqual((evidence["carried"]["read"], evidence["carried"]["not_read"]), (None, True))
        self.assertEqual(read_incar(self.final / "INCAR")["MAGMOM"], "4.1 -0.7 0.05")
        row = collect(self.campaign)["states"][0]
        self.assertFalse([r for r in row["final_exclusion_reasons"] if "restart" in r.lower()])

    def test_the_loose_density_is_needed_until_the_final_stage_is_done(self):
        marker(self.state, "stop_02_final")
        self.assertEqual(self.run_final()["status"], "incomplete_time_limit")
        listed = [f["path"] for s in cleanup(self.campaign)["states"] for f in s["files"]]
        self.assertFalse([p for p in listed if Path(p).name == "CHGCAR"])

    def test_a_later_stage_does_not_read_the_density_the_final_stage_was_started_from(self):
        """03_refine and 04_static continue from the CHGCAR of 02_final. When the accepted run of
        02_final wrote none, the file in its folder is the one it was given from 01_loose: it is
        refused, as a missing one is without the setting."""
        marker(self.state, "nochg_02_final")
        self.assertEqual(self.run_final()["status"], "complete")
        self.assertEqual(file_hash(self.final / "CHGCAR"), file_hash(self.loose / "CHGCAR"))
        with self.assertRaisesRegex(FileNotFoundError, "is the charge density 02_final was started from"):
            run_state(self.state, through="refine", execute=True)
        self.assertFalse((self.state / "03_refine" / "CHGCAR").exists())


class SettingsOfTheUserTests(_Base):
    """Moments the user set start the first run; later runs continue from what was recorded."""

    vasp = {
        "restart": "carry",
        "magmom_by_element": {"Fe": 5.0},
        "magmom_by_id": {"a0002": -1.0},
        "magmom_default": 0.0,
    }

    def test_configured_moments_are_the_first_guess_only(self):
        self.assertEqual(self.run_final()["status"], "complete")
        self.assertEqual(read_incar(self.loose / "INCAR")["MAGMOM"], "5 -1 0")
        spec = stage_settings(self.campaign, self.meta, STAGE_FINAL, read_json(self.campaign / "config.json"))
        self.assertEqual(spec["values"]["MAGMOM"], "5 -1 0")  # the prepared tags of 02_final
        self.assertEqual(read_incar(self.final / "INCAR")["MAGMOM"], "4.1 -0.7 0.05")  # what it ran with
        self.assertEqual(self.inputs()["carried_state"]["incar"]["MAGMOM"], "4.1 -0.7 0.05")


class FollowTests(_Base):
    """A synthetic VASP whose state is the one it is started in (follow_magmom): the difference
    between the two protocols, seen in the result."""

    markers = ("follow_magmom",)

    def reached(self):
        return restart_endpoints(self.final)["last"]["magmoms"]

    def test_carry_keeps_the_state_the_loose_stage_reached(self):
        # 01_loose has no MAGMOM and prints the moments of moments.json; 02_final is started in them
        self.assertEqual(self.run_final()["status"], "complete")
        self.assertEqual(self.reached(), MOMENTS)


class FollowFreshTests(FollowTests):
    vasp = None

    def test_carry_keeps_the_state_the_loose_stage_reached(self):
        # a fresh start has no MAGMOM to follow: the run falls back to what it prints by itself
        self.assertEqual(self.run_final()["status"], "complete")
        self.assertNotIn("MAGMOM", read_incar(self.final / "INCAR"))


class WithoutMomentsTests(_Base):
    """No spin polarisation: there are no moments, so only the density is carried."""

    vasp = {"restart": "carry", "common_overrides": {"NCORE": 8, "ISPIN": 1}}
    markers = ("no_moments",)

    def test_only_the_density_is_carried_and_the_check_says_what_it_had(self):
        archive = self.stop_and_continue()
        # 02_final after 01_loose: other grids and no moments, so nothing to carry: a fresh start
        self.assertIsNone(self.inputs(archive)["carried_state"])
        self.assertEqual(read_incar(archive / "INCAR")["ICHARG"], "2")
        carried = self.inputs()["carried_state"]
        self.assertEqual((carried["moments_muB"], carried["moments_as_MAGMOM"]), (None, False))
        self.assertEqual(carried["incar"], {"ISTART": "0", "ICHARG": "1"})
        final = read_incar(self.final / "INCAR")
        self.assertEqual((final["ICHARG"], "MAGMOM" in final), ("1", False))
        check = read_json(self.final / "attempt.json")["restart_check"]
        self.assertEqual(check["status"], "not_available")
        self.assertIn("no local moments to compare", check["text"])
        self.assertIn("E0 of the first converged step differs by +0.002 eV", check["text"])
        self.assertEqual(restart_endpoints(self.final)["last"]["magmoms"], None)


def cli(*args):
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        code = main(["--json", *map(str, args)])
    if code != 0:
        raise AssertionError(f"mechanet {' '.join(map(str, args))} exited {code}: {out.getvalue()}")
    return json.loads(out.getvalue())


@unittest.skipIf(os.environ.get("MECHANET_SKIP_SLOW"), "slow plugin workflow disabled by environment")
class AnotherSurfaceAndReactionTests(unittest.TestCase):
    """Hydrogen evolution on Pt(111) from the example plug-in: a metal without +U, moments the
    project sets per element, and states with different numbers of atoms."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp())
        cls.env = patch.dict(os.environ, {"MECHANET_CONFIG_DIR": str(cls.tmp / "config")})
        cls.env.start()
        project = cls.tmp / "pt"
        shutil.copytree(ROOT / "examples" / "pt_111", project)
        data = yaml.safe_load((project / "project.yaml").read_text())
        fake = cls.tmp / "fake_vasp.py"
        fake.write_text(FAKE_VASP)
        data.update(reaction="her", plugins=[str(ROOT / "examples" / "plugins" / "her.py")])
        data["scope"]["families"] = ["her_volmer_heyrovsky"]
        data["vasp"] = {
            "potcars": write_potcars(cls.tmp, ("Pt", "H")),
            "magmom_by_element": {"Pt": 0.6, "H": 0.0},
            "command": [sys.executable, "-I", str(fake)],
            "restart": "carry",
        }
        data.pop("thermodynamics", None)
        (project / "project.yaml").write_text(yaml.safe_dump(data, sort_keys=False))
        cls.campaign = project / "campaign"
        cli("generate", project / "project.yaml")
        cli("prepare", cls.campaign)
        cls.states = sorted((cls.campaign / "states").iterdir())[:2]  # *H on one site, and the bare slab
        for state in cls.states:
            (state / "ctl").mkdir(exist_ok=True)
            n = len(read_json(state / "state.json")["atom_ids"])
            write_json(state / "moments.json", [round(0.3 + 0.01 * k, 2) for k in range(n)])
            assert run_state(state, through="final", execute=True)["status"] == "complete"

    @classmethod
    def tearDownClass(cls):
        cls.env.stop()
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_every_state_carries_its_own_moments_atom_by_atom(self):
        self.assertEqual(read_json(self.campaign / "config.json")["vasp"]["restart"], "carry")
        counts = set()
        for state in self.states:
            meta = read_json(state / "state.json")
            n = len(meta["atom_ids"])
            counts.add(n)
            self.assertEqual(read_json(state / "plan.json")["restart"], "carry")
            # the first run starts from the moments of the project file, element by element
            first = read_incar(state / STAGE_LOOSE / "INCAR")["MAGMOM"].split()
            self.assertEqual(len(first), n)
            self.assertEqual(set(first), {"0.6", "0"} if "H" in meta["symbols"] else {"0.6"})
            # the final stage starts from what the loose stage printed for each atom of this state
            carried = read_json(state / STAGE_FINAL / "input_hashes.json")["carried_state"]
            self.assertEqual(list(carried["moments_muB"]), meta["atom_ids"])
            final = [float(x) for x in read_incar(state / STAGE_FINAL / "INCAR")["MAGMOM"].split()]
            self.assertEqual(final, [round(0.3 + 0.01 * k, 2) for k in range(n)])
            self.assertEqual(read_json(state / STAGE_FINAL / "attempt.json")["restart_check"]["status"], "same")
        self.assertEqual(len(counts), 2)  # the slab and the slab with one H: MAGMOM has the length of each
        self.assertTrue(cli("validate", self.campaign)["valid"])


if __name__ == "__main__":
    unittest.main()
