"""What a campaign says about itself before it runs and after.

Four things happened without a word until now, and each can change what a campaign finds:

* with ``vasp.restart: carry`` the final stage got the magnetic moments of the loose stage and
  not its charge density whenever the two INCAR templates differ in a tag that sets the grids
  (PREC Normal and Accurate, as the presets have it). The runner recorded the reason in a file
  of each run; now ``mechanet generate`` says it before any job runs, with the setting that
  hands the density on;
* a project file written before a rule existed builds what it always built: the rules that
  are off are named;
* VASP moves the atoms also after an electronic loop that stopped at NELM, and a relaxation is
  judged on its last loop: ``mechanet collect`` now says where a loop on the way did not
  converge, and counts over the campaign how the carried starts went;
* the warnings ``collect`` writes for single states were in the tables only.

The runs are those of the synthetic VASP of tests/support.py.
"""

import contextlib
import io
import os
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import yaml
from support import make_campaign, marker
from test_start_kinds import ROOT, cli

from mechanet.analysis import collect
from mechanet.cli import main
from mechanet.collection import _electronic_start_notes
from mechanet.fileio import read_json, write_json
from mechanet.project import _moments_only_handover, _rules_that_are_off, init_project, validate_project
from mechanet.results import carried_starts, electronic_loops, parse_run
from mechanet.runner import prepare, run_state
from mechanet.vasp import (
    DEFAULT_CARRIED_MOMENT_FACTOR,
    STAGE_FINAL,
    STAGE_LOOSE,
    carried_moment_factor,
    configured_incar,
    density_handover,
    factor_text,
    moment_factor,
    read_incar,
    same_grid,
    scaled_moments,
)

GRIDS = "a charge density is read only on the grids it was written on"


def printed(*args):
    """What `mechanet ...` prints for a person (no --json)."""
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        code = main([str(a) for a in args])
    if code != 0:
        raise AssertionError(f"mechanet {' '.join(map(str, args))} exited {code}: {out.getvalue()}")
    return out.getvalue()


class HandoverTests(unittest.TestCase):
    """density_handover: read from the tags of the two stages, before anything runs."""

    def test_the_grids_differ(self):
        loose = {"PREC": "Normal", "ENCUT": "500", "LCHARG": ".FALSE."}
        final = {"PREC": "Accurate", "ENCUT": "500", "LCHARG": ".FALSE."}
        found = density_handover(loose, final)
        self.assertEqual(
            found["reason"],
            f"the two stages differ in PREC (Normal in 01_loose, Accurate in 02_final), and {GRIDS}",
        )
        # the tags of 01_loose that hand the density on: the grids of 02_final, and write the file
        self.assertEqual(found["stage_override"], {"PREC": "Accurate", "LCHARG": ".TRUE."})
        # the same tags as values, for the method card: each with what the two stages set
        self.assertEqual(found["differ"], {"PREC": {"01_loose": "Normal", "02_final": "Accurate"}})
        self.assertIsNone(density_handover({**loose, **found["stage_override"]}, final))
        both = density_handover({**loose, "ENCUT": "400", "LCHARG": ".TRUE."}, final)
        self.assertIn("ENCUT (400 in 01_loose, 500 in 02_final), PREC (Normal in 01_loose", both["reason"])
        self.assertEqual(both["stage_override"], {"ENCUT": "500", "PREC": "Accurate"})
        self.assertEqual(list(both["differ"]), ["ENCUT", "PREC"])
        self.assertEqual(both["differ"]["ENCUT"], {"01_loose": "400", "02_final": "500"})

    def test_a_tag_that_only_the_loose_stage_sets(self):
        found = density_handover({"PREC": "Accurate", "ENAUG": "700"}, {"PREC": "Accurate"})
        self.assertIn("ENAUG (700 in 01_loose, not set in 02_final)", found["reason"])
        self.assertEqual(found["differ"], {"ENAUG": {"01_loose": "700", "02_final": None}})
        self.assertIsNone(found["stage_override"])  # no override of 01_loose removes a tag
        self.assertTrue(found["writes_density"])  # LCHARG not set: VASP writes the file
        self.assertFalse(density_handover({"ENAUG": "700", "LCHARG": "F"}, {})["writes_density"])

    def test_the_same_grids(self):
        same = {"PREC": "Accurate", "ENCUT": "500"}
        self.assertIsNone(density_handover(dict(same), dict(same)))  # LCHARG not set: VASP writes the file
        self.assertIsNone(density_handover({**same, "LCHARG": ".TRUE."}, same))
        self.assertIsNone(density_handover({"PREC": "accurate", "ENCUT": "500.0", "LCHARG": "T"}, same))
        found = density_handover({**same, "LCHARG": ".FALSE."}, same)
        self.assertEqual(found["reason"], "01_loose writes no charge density (LCHARG = .FALSE. in its INCAR)")
        self.assertEqual(found["stage_override"], {"LCHARG": ".TRUE."})
        self.assertEqual((found["differ"], found["writes_density"]), ({}, False))  # no grid tag differs

    def test_it_decides_as_the_runner_does(self):
        for loose, final in (
            ({"PREC": "Normal"}, {"PREC": "Accurate"}),
            ({"PREC": "Accurate", "ENCUT": "500"}, {"PREC": "accurate", "ENCUT": "500.0"}),
            ({"ISPIN": "1"}, {"ISPIN": "2"}),
            ({"ENCUT": "400", "NGX": "40"}, {"ENCUT": "400"}),
        ):
            self.assertEqual(density_handover(loose, final) is None, same_grid(loose, final), (loose, final))


class _Runs(unittest.TestCase):
    vasp = {"restart": "carry"}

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
        write_json(self.state / "moments.json", [4.1, -0.7, 0.05])
        self.final, self.loose = self.state / STAGE_FINAL, self.state / STAGE_LOOSE
        self.config = read_json(self.campaign / "config.json")

    def tearDown(self):
        self.env.stop()
        self.tmp.cleanup()

    def run_final(self):
        return run_state(self.state, through="final", execute=True)

    def stages(self):
        return (
            configured_incar(self.campaign, STAGE_LOOSE, self.config),
            configured_incar(self.campaign, STAGE_FINAL, self.config),
        )


class MomentsOnlyTests(_Runs):
    """The templates of the example, as the presets: PREC Normal for 01_loose, Accurate for 02_final."""

    def test_the_warning_names_the_tags_and_the_runner_then_hands_on_the_moments_alone(self):
        found = density_handover(*self.stages())
        self.assertEqual(found["stage_override"], {"PREC": "Accurate", "LCHARG": ".TRUE."})
        warning = _moments_only_handover(self.campaign, self.config)
        self.assertTrue(
            warning.startswith(
                "vasp.restart = carry will hand the magnetic moments of 01_loose on to 02_final, but not its charge "
                "density: the two stages differ in PREC (Normal in 01_loose, Accurate in 02_final)"
            ),
            warning,
        )
        self.assertIn(
            "In project.yaml, vasp.stage_overrides: {01_loose: {PREC: Accurate, LCHARG: .TRUE.}} hands the density on",
            warning,
        )
        self.assertIn("the loose stage then costs more per step", warning)
        # and so it goes when the jobs run
        self.assertEqual(self.run_final()["status"], "complete")
        carried = read_json(self.final / "input_hashes.json")["carried_state"]
        self.assertIsNone(carried["density"])
        self.assertIn("differ in a tag that sets the grids", carried["no_density_because"])
        (start,) = carried_starts(self.state)
        self.assertEqual(
            start,
            {
                "stage": STAGE_FINAL,
                "attempt": "current",
                "density": False,
                "no_density_because": carried["no_density_because"],
                "status": "same",
                "factor": None,
            },
        )
        # no factor in the project: the moments start the next run as they were printed
        self.assertEqual(read_incar(self.final / "INCAR")["MAGMOM"], "4.1 -0.7 0.05")
        self.assertNotIn("moment_factor", carried)
        self.assertNotIn("carried_moment_factor", read_json(self.state / "plan.json"))


class SuggestedOverrideTests(_Runs):
    """The stage override the warning names, put into the configuration."""

    vasp = {"restart": "carry", "stage_overrides": {STAGE_LOOSE: {"PREC": "Accurate", "LCHARG": ".TRUE."}}}

    def test_with_the_override_of_the_warning_the_runner_hands_the_density_on(self):
        self.assertIsNone(density_handover(*self.stages()))
        self.assertIsNone(_moments_only_handover(self.campaign, self.config))
        self.assertEqual(self.run_final()["status"], "complete")
        carried = read_json(self.final / "input_hashes.json")["carried_state"]
        self.assertEqual(carried["density"]["written_by"], STAGE_LOOSE)
        self.assertIsNone(carried["no_density_because"])
        (start,) = carried_starts(self.state)
        self.assertEqual((start["density"], start["no_density_because"], start["status"]), (True, None, "same"))

    def test_a_density_that_vasp_did_not_read_counts_as_moments_alone(self):
        marker(self.state, "chg_atomic_02_final")
        self.assertEqual(self.run_final()["status"], "complete")
        (start,) = carried_starts(self.state)
        self.assertFalse(start["density"])
        self.assertEqual(start["no_density_because"], "VASP did not read the charge density it was given")


class NoDensityWrittenTests(_Runs):
    vasp = {"restart": "carry", "stage_overrides": {STAGE_LOOSE: {"PREC": "Accurate"}}}

    def test_the_same_grids_and_no_file(self):
        found = density_handover(*self.stages())
        self.assertEqual(found["reason"], "01_loose writes no charge density (LCHARG = .FALSE. in its INCAR)")
        warning = _moments_only_handover(self.campaign, self.config)
        self.assertIn("vasp.stage_overrides: {01_loose: {LCHARG: .TRUE.}} hands the density on", warning)
        self.assertEqual(self.run_final()["status"], "complete")
        carried = read_json(self.final / "input_hashes.json")["carried_state"]
        self.assertEqual(
            (carried["density"], carried["no_density_because"]), (None, "01_loose wrote no CHGCAR (LCHARG)")
        )


class CarriedMomentFactorTests(_Runs):
    """vasp.carried_moment_factor: where no charge density is handed on, the carried moments are
    multiplied before they start the next run. The moments a run prints are those inside the
    atomic spheres and add up to less than the moment of the cell."""

    vasp = {"restart": "carry", "carried_moment_factor": 1.2}

    def test_moments_carried_without_a_density_start_the_next_run_higher(self):
        warning = _moments_only_handover(self.campaign, self.config)
        self.assertIn("with those moments, multiplied by 1.2 (vasp.carried_moment_factor), as the first guess", warning)
        self.assertEqual(self.run_final()["status"], "complete")
        self.assertEqual(read_json(self.state / "plan.json")["carried_moment_factor"], 1.2)
        self.assertNotIn("MAGMOM", read_incar(self.loose / "INCAR"))  # the first run follows no other
        carried = read_json(self.final / "input_hashes.json")["carried_state"]
        self.assertIsNone(carried["density"])
        self.assertEqual(read_incar(self.final / "INCAR")["MAGMOM"], "4.92 -0.84 0.06")
        self.assertEqual(carried["incar"]["MAGMOM"], "4.92 -0.84 0.06")
        self.assertEqual(carried["moment_factor"], 1.2)
        # the record keeps the moments as they were printed, and the run is compared with those
        self.assertEqual(carried["moments_muB"], {"a0001": 4.1, "a0002": -0.7, "a0003": 0.05})
        check = read_json(self.final / "attempt.json")["restart_check"]
        self.assertEqual((check["status"], check["max_moment_change_muB"]), ("same", 0.0))
        (start,) = carried_starts(self.state)
        self.assertEqual((start["density"], start["factor"], start["status"]), (False, 1.2, "same"))
        notes = collect(self.campaign)["summary"]["protocol_notes"]
        self.assertTrue(
            any("The moments of 1 of the 1 were multiplied by vasp.carried_moment_factor (1.2)" in n for n in notes),
            notes,
        )
        # preparing again accepts the INCAR the run wrote; another factor is another protocol
        prepare(self.campaign)
        config = read_json(self.campaign / "config.json")
        config["vasp"]["carried_moment_factor"] = 1.5
        write_json(self.campaign / "config.json", config)
        with self.assertRaisesRegex(ValueError, "was prepared with vasp.carried_moment_factor = 1.2, but config.json"):
            prepare(self.campaign)

    def test_a_continuation_multiplies_the_printed_moments_once(self):
        """A job stopped at its time limit that left no charge density: the next run starts from
        the moments the stopped one printed, times the factor, and not from its scaled MAGMOM."""
        marker(self.state, "stop_02_final")
        marker(self.state, "nochg_02_final")
        self.assertEqual(self.run_final()["status"], "incomplete_time_limit")
        self.assertEqual(self.run_final()["status"], "complete")
        carried = read_json(self.final / "input_hashes.json")["carried_state"]
        self.assertEqual(carried["source"], "02_final/previous_attempts/001")
        self.assertIsNone(carried["density"])
        self.assertEqual(carried["moments_muB"], {"a0001": 4.1, "a0002": -0.7, "a0003": 0.05})
        self.assertEqual((carried["moment_factor"], carried["incar"]["MAGMOM"]), (1.2, "4.92 -0.84 0.06"))
        self.assertEqual(read_incar(self.final / "previous_attempts" / "001" / "INCAR")["MAGMOM"], "4.92 -0.84 0.06")
        self.assertEqual([start["factor"] for start in carried_starts(self.state)], [1.2, 1.2])

    def test_a_state_copied_from_another_campaign_is_told_what_it_is(self):
        """A copied state that was prepared without the factor is refused as a copy made under other
        settings, with what to do about it, and not as a campaign whose factor was changed."""
        config = read_json(self.campaign / "config.json")
        del config["vasp"]["carried_moment_factor"]
        write_json(self.campaign / "config.json", config)
        self.assertEqual(self.run_final()["status"], "complete")
        write_json(self.state / "imported.json", {"campaign": "another campaign"})
        config["vasp"]["carried_moment_factor"] = 1.2
        write_json(self.campaign / "config.json", config)
        with self.assertRaisesRegex(ValueError, "was copied from another campaign, which was prepared with other"):
            prepare(self.campaign)


class FactorForOneElementTests(_Runs):
    vasp = {"restart": "carry", "carried_moment_factor": {"Fe": 1.5, "O": 1}}

    def test_a_factor_per_element(self):
        self.assertEqual(self.run_final()["status"], "complete")
        carried = read_json(self.final / "input_hashes.json")["carried_state"]
        self.assertEqual(read_incar(self.final / "INCAR")["MAGMOM"], "6.15 -0.7 0.05")
        self.assertEqual(carried["moment_factor"], {"Fe": 1.5})  # a factor of 1 is no factor
        self.assertEqual(read_json(self.state / "plan.json")["carried_moment_factor"], {"Fe": 1.5})


class FactorWithDensityTests(_Runs):
    """With the charge density handed on, VASP takes the moments from it: nothing is multiplied."""

    vasp = {
        "restart": "carry",
        "carried_moment_factor": 1.2,
        "stage_overrides": {STAGE_LOOSE: {"PREC": "Accurate", "LCHARG": ".TRUE."}},
    }

    def test_with_the_density_the_moments_are_carried_as_printed(self):
        self.assertEqual(self.run_final()["status"], "complete")
        carried = read_json(self.final / "input_hashes.json")["carried_state"]
        self.assertEqual(carried["density"]["written_by"], STAGE_LOOSE)
        self.assertEqual(read_incar(self.final / "INCAR")["MAGMOM"], "4.1 -0.7 0.05")
        self.assertNotIn("moment_factor", carried)
        self.assertIsNone(carried_starts(self.state)[0]["factor"])


class FactorSettingTests(unittest.TestCase):
    def test_the_factor_and_what_it_refuses(self):
        self.assertEqual(DEFAULT_CARRIED_MOMENT_FACTOR, 1.2)
        self.assertIsNone(moment_factor(None))
        self.assertIsNone(moment_factor(1))  # 1 is no factor: the files are those of a project without the key
        self.assertIsNone(moment_factor({"Fe": 1.0}))
        self.assertEqual(moment_factor(1.3), 1.3)
        self.assertEqual(moment_factor({"Ni": 1.2, "Fe": 1.5, "O": 1}), {"Fe": 1.5, "Ni": 1.2})
        for wrong in (0, -1.2, 5, "1.2", True, {"Fe": 0}, {"Fe": "high"}):
            with self.assertRaisesRegex(ValueError, "vasp.carried_moment_factor must be a number above 0"):
                moment_factor(wrong)
        self.assertEqual(scaled_moments([4.0, -1.0, 0.5], ["Fe", "Ni", "O"], 1.5), [6.0, -1.5, 0.75])
        self.assertEqual(scaled_moments([4.0, -1.0, 0.5], ["Fe", "Ni", "O"], {"Ni": 2.0}), [4.0, -2.0, 0.5])
        self.assertEqual(scaled_moments([4.0, -1.0], ["Fe", "Ni"], None), [4.0, -1.0])
        self.assertEqual((factor_text(1.2), factor_text({"Fe": 1.5, "Ni": 1.2})), ("1.2", "Fe 1.5, Ni 1.2"))
        # the factor belongs to carried restarts: with fresh ones there is nothing to multiply
        self.assertEqual(carried_moment_factor({"vasp": {"restart": "carry", "carried_moment_factor": 1.2}}), 1.2)
        self.assertIsNone(carried_moment_factor({"vasp": {"carried_moment_factor": 1.2}}))
        self.assertIsNone(carried_moment_factor({"vasp": {"restart": "carry"}}))

    def test_the_project_file(self):
        example = ROOT / "examples" / "ruo2_110"
        data = yaml.safe_load((example / "project.yaml").read_text())
        here = os.getcwd()
        os.chdir(example)  # the paths of the project file are relative to it
        try:
            good = {**data, "vasp": {**data["vasp"], "restart": "carry", "carried_moment_factor": {"Ru": 1.3}}}
            good["geometry"] = {"symmetry_moment_tolerance_muB": 0.05}
            self.assertEqual(validate_project(good), [])
            (factor,) = validate_project({**data, "vasp": {**data["vasp"], "carried_moment_factor": 12}})
            # a factor that nothing would use is said, not ignored (the example starts every run fresh)
            (unused,) = validate_project({**data, "vasp": {**data["vasp"], "carried_moment_factor": 1.2}})
            self.assertIn("vasp.carried_moment_factor acts only with vasp.restart: carry", unused)
            self.assertEqual(validate_project({**data, "vasp": {**data["vasp"], "carried_moment_factor": 1}}), [])
            (tolerance,) = validate_project({**data, "geometry": {"symmetry_moment_tolerance_muB": -0.1}})
        finally:
            os.chdir(here)
        self.assertIn("vasp.carried_moment_factor must be a number above 0 and at most 3", factor)
        self.assertEqual(
            tolerance, "geometry.symmetry_moment_tolerance_muB must be a difference in muB, 0 or more (or null)"
        )
        with tempfile.TemporaryDirectory() as tmp, patch.dict(os.environ, {"MECHANET_CONFIG_DIR": f"{tmp}/config"}):
            init_project(
                example / "slab" / "RuO2_110.vasp", Path(tmp) / "new", interactive=False, output=lambda *a: None
            )
            written = yaml.safe_load((Path(tmp) / "new" / "project.yaml").read_text())
            self.assertEqual(written["vasp"]["carried_moment_factor"], 1.2)
            self.assertEqual(written["geometry"]["symmetry_moment_tolerance_muB"], 0.05)
            # the presets differ in PREC: the loose stage gets the grids of the final one
            self.assertEqual(written["vasp"]["stage_overrides"], {"01_loose": {"PREC": "Accurate"}})
            self.assertIn("vasp.stage_overrides", written["origins"])

    def test_init_reads_the_override_from_the_templates_it_is_given(self):
        """The line that hands the density on is read from the two INCAR templates: none where
        they share their grids, the tags that differ where an override of 01_loose can give them,
        none where it cannot (a tag only the loose template sets: `generate` then warns)."""
        slab = ROOT / "examples" / "ruo2_110" / "slab" / "RuO2_110.vasp"
        preset = ROOT / "src" / "mechanet" / "data" / "presets" / "pbe-d3"
        loose, final = ((preset / name).read_text() for name in ("INCAR_loose", "INCAR_final"))
        self.assertIn("ENCUT = 500\n", loose)
        lower = loose.replace("ENCUT = 500\n", "ENCUT = 400\n") + "LCHARG = .FALSE.\n"
        two = (lower, final, {"PREC", "ENCUT", "LCHARG"})
        self.assertIn("ISPIN = 2\n", loose)
        cases = {
            "same_grids": (final, final, None),
            "two_tags": two,
            "only_loose_sets_it": (final + "ENAUG = 700\n", final, None),
            # the stages differ in the spin treatment: a choice of method that init does not undo
            "another_spin": (loose.replace("ISPIN = 2\n", "ISPIN = 1\n"), final, None),
        }
        with tempfile.TemporaryDirectory() as tmp, patch.dict(os.environ, {"MECHANET_CONFIG_DIR": f"{tmp}/config"}):
            for name, (first, second, tags) in cases.items():
                (Path(tmp) / f"{name}_loose").write_text(first)
                (Path(tmp) / f"{name}_final").write_text(second)
                init_project(
                    slab,
                    Path(tmp) / name,
                    incar_loose=Path(tmp) / f"{name}_loose",
                    incar_final=Path(tmp) / f"{name}_final",
                    interactive=False,
                    output=lambda *a: None,
                )
                written = yaml.safe_load((Path(tmp) / name / "project.yaml").read_text())
                override = (written["vasp"].get("stage_overrides") or {}).get("01_loose")
                self.assertEqual(None if override is None else set(override), tags, name)
                if tags:
                    self.assertEqual(override["PREC"], "Accurate", name)
                    self.assertEqual(str(override["LCHARG"]), ".TRUE.", name)
            # a file that holds no INCAR tags is not spoken for
            from mechanet.project import _density_override

            (Path(tmp) / "empty").write_text("no tags here\n")
            (Path(tmp) / "final").write_text(final)
            self.assertIsNone(_density_override(Path(tmp) / "empty", Path(tmp) / "final"))
            self.assertIsNone(_density_override(Path(tmp) / "missing", Path(tmp) / "final"))
            self.assertEqual(_density_override(Path(tmp) / "two_tags_loose", Path(tmp) / "final")["PREC"], "Accurate")


class WithoutSpinTests(_Runs):
    vasp = {"restart": "carry", "common_overrides": {"NCORE": 8, "ISPIN": 1}}

    def test_without_spin_there_are_no_moments_to_carry(self):
        warning = _moments_only_handover(self.campaign, self.config)
        self.assertTrue(
            warning.startswith(
                "vasp.restart = carry will not hand the charge density of 01_loose on to 02_final: the two stages "
                "differ in PREC (Normal in 01_loose, Accurate in 02_final)"
            ),
            warning,
        )
        self.assertIn(
            "Without spin (ISPIN = 2 is not set for 02_final) there are no magnetic moments to carry", warning
        )
        self.assertNotIn("will hand the magnetic moments", warning)
        # and so the runner: nothing is carried, the run starts from scratch
        self.assertEqual(self.run_final()["status"], "complete")
        self.assertIsNone(read_json(self.final / "input_hashes.json")["carried_state"])
        self.assertEqual(carried_starts(self.state), [])


class OnlyTheLooseStageSetsATagTests(_Runs):
    vasp = {"restart": "carry", "stage_overrides": {STAGE_LOOSE: {"ENAUG": 700}}}

    def test_no_override_of_the_loose_stage_can_hand_the_density_on(self):
        found = density_handover(*self.stages())
        self.assertIn("ENAUG (700 in 01_loose, not set in 02_final)", found["reason"])
        self.assertEqual((found["stage_override"], found["writes_density"]), (None, False))
        warning = _moments_only_handover(self.campaign, self.config)
        self.assertIn(
            "The same grid tags in both INCAR templates, and LCHARG = .TRUE. in that of 01_loose (it is .FALSE. "
            "there), hand the density on",
            warning,
        )
        self.assertNotIn("vasp.stage_overrides: {01_loose", warning)


class FreshTests(_Runs):
    vasp = None

    def test_without_carry_there_is_nothing_to_warn_of(self):
        self.assertIsNotNone(density_handover(*self.stages()))  # the stages differ, and no run reads a density
        self.assertIsNone(_moments_only_handover(self.campaign, self.config))
        self.assertEqual(self.run_final()["status"], "complete")
        self.assertEqual(carried_starts(self.state), [])
        result = collect(self.campaign)
        self.assertFalse([n for n in result["summary"]["protocol_notes"] if "vasp.restart = carry" in n])


class ElectronicLoopTests(_Runs):
    """An electronic loop that stopped at NELM on the way of a relaxation."""

    def test_a_first_loop_that_did_not_converge_is_said_by_collect(self):
        marker(self.state, "nelm_first_01_loose")
        self.assertEqual(self.run_final()["status"], "complete")
        loops = electronic_loops(self.state)
        self.assertEqual(
            loops,
            [
                {
                    "stage": STAGE_LOOSE,
                    "attempt": "current",
                    "ionic_steps": 2,
                    "unconverged": 1,
                    "first_converged": False,
                },
                {
                    "stage": STAGE_FINAL,
                    "attempt": "current",
                    "ionic_steps": 2,
                    "unconverged": 0,
                    "first_converged": True,
                },
            ],
        )
        result = collect(self.campaign)
        (row,) = result["states"]
        self.assertIn(
            "01_loose: the electronic loop did not converge in 1 of 2 ionic steps, the first among them; the atoms "
            "were moved on the forces of such a step.",
            row["warnings"],
        )
        self.assertFalse([w for w in row["warnings"] if w.startswith("02_final: the electronic loop")])
        notes = result["summary"]["protocol_notes"]
        self.assertTrue(
            any(n.startswith("In 1 of 2 relaxation runs the first electronic loop did not converge") for n in notes),
            notes,
        )
        self.assertTrue(
            any(
                n.startswith(
                    "vasp.restart = carry: 1 runs started from the electronic state of the run before them, 0 from "
                    "its charge density and 1 from its magnetic moments alone. Of the runs that were compared with "
                    "the state they were given, the magnetic state changed at 0 of 0 with the density and at 0 of 1 "
                    "with the moments alone. No charge density because: 01_loose and 02_final differ in a tag"
                )
                for n in notes
            ),
            notes,
        )
        # the warnings of a state were in the tables only: the command says that there are some
        write_json(self.campaign / "network.json", {"nodes": [], "edges": []})  # what the command asks of a campaign
        text = printed("collect", self.campaign)
        self.assertIn("1 state has warnings (states.csv, column `warnings`)", text)
        self.assertEqual(cli("collect", self.campaign)["states_with_warnings"], 1)

    def test_runs_whose_loops_converged_say_nothing(self):
        self.assertEqual(self.run_final()["status"], "complete")
        self.assertEqual([run["unconverged"] for run in electronic_loops(self.state)], [0, 0])
        result = collect(self.campaign)
        self.assertFalse([w for w in result["states"][0]["warnings"] if "electronic loop" in w])
        self.assertFalse([n for n in result["summary"]["protocol_notes"] if "first electronic loop" in n])
        write_json(self.campaign / "network.json", {"nodes": [], "edges": []})
        text = printed("collect", self.campaign)
        self.assertNotIn("warnings (states.csv", text)
        self.assertNotIn("states_with_warnings", cli("collect", self.campaign))

    def test_the_loop_a_job_was_cut_in_is_not_an_unconverged_loop(self):
        """A job killed at its time limit leaves an OUTCAR that ends inside an electronic loop. VASP
        did not stop that loop at NELM and moved no atoms on it: it is not reported."""
        self.assertEqual(self.run_final()["status"], "complete")
        outcar = self.final / "OUTCAR"
        text = outcar.read_text()
        footer = text.index(" General timing and accounting informations")
        first = text.index("Iteration    1(   1)")
        loop = text[text.rindex("\n", 0, first) + 1 : text.index("aborting loop", first)]
        cut = loop.replace("Iteration    1(", "Iteration    3(")
        self.assertIn("Iteration    3(   1)", cut)
        outcar.write_text(text[:footer] + cut[: cut.rindex("\n", 0, len(cut) - 1) + 1])  # ends in the third loop
        result = parse_run(self.final)
        self.assertEqual((result["completed"], result["scf_convergence_flags"]), (False, [True, True, False]))
        record = read_json(self.final / "attempt.json")
        write_json(self.final / "attempt.json", {**record, "status": "interrupted", "result": result})
        final = [run for run in electronic_loops(self.state) if run["stage"] == STAGE_FINAL]
        self.assertEqual(
            final,
            [{"stage": STAGE_FINAL, "attempt": "current", "ionic_steps": 2, "unconverged": 0, "first_converged": True}],
        )
        row = collect(self.campaign)["states"][0]
        self.assertFalse([w for w in row["warnings"] if "the electronic loop did not converge" in w])

    def test_the_attempts_of_a_stage_are_read_in_the_order_they_ran(self):
        def record(folder, flags, completed=True):
            folder.mkdir(parents=True, exist_ok=True)
            result = {"scf_convergence_flags": flags, "completed": completed}
            write_json(
                folder / "attempt.json", {"status": "complete" if completed else "interrupted", "result": result}
            )

        record(self.loose / "previous_attempts" / "001", [False, False, True])
        record(self.loose / "previous_attempts" / "002", [])  # a run that made no step is left out
        record(self.loose / "previous_attempts" / "003", [False], completed=False)  # cut in its first loop: no step
        record(self.loose / "previous_attempts" / "004", [False, True, False], completed=False)  # the last one was cut
        record(self.loose, [True, False])
        (self.final).mkdir(exist_ok=True)
        (self.final / "attempt.json").write_text("not json")
        self.assertEqual(
            electronic_loops(self.state),
            [
                {"stage": STAGE_LOOSE, "attempt": "001", "ionic_steps": 3, "unconverged": 2, "first_converged": False},
                {"stage": STAGE_LOOSE, "attempt": "004", "ionic_steps": 2, "unconverged": 1, "first_converged": False},
                {
                    "stage": STAGE_LOOSE,
                    "attempt": "current",
                    "ionic_steps": 2,
                    "unconverged": 1,
                    "first_converged": True,
                },
            ],
        )

    def test_the_counts_over_a_campaign(self):
        self.assertEqual(_electronic_start_notes([], 12, 0), [])
        (note,) = _electronic_start_notes([], 12, 3)
        self.assertTrue(note.startswith("In 3 of 12 relaxation runs the first electronic loop did not converge"))
        self.assertIn("A larger NELM in the INCAR templates", note)
        runs = [
            {"density": True, "no_density_because": None, "status": "same"},
            {"density": True, "no_density_because": None, "status": "changed"},
            {"density": False, "no_density_because": "the grids differ", "status": "changed"},
            {"density": False, "no_density_because": "the grids differ", "status": "changed"},
            {"density": False, "no_density_because": "the attempt before failed", "status": "same"},
            {"density": False, "no_density_because": None, "status": None},
        ]
        (note,) = _electronic_start_notes(runs, 6, 0)
        self.assertEqual(
            note,
            "vasp.restart = carry: 6 runs started from the electronic state of the run before them, 2 from its "
            "charge density and 4 from its magnetic moments alone. Of the runs that were compared with the state "
            "they were given, the magnetic state changed at 1 of 2 with the density and at 2 of 3 with the moments "
            "alone. Not compared: 1 (still running, or without a converged ionic step). No charge density because: "
            "the grids differ (2); the attempt before failed (1).",
        )


class RulesThatAreOffTests(unittest.TestCase):
    """A project file that does not name a rule builds as before the rule existed, and is told so."""

    def test_the_notes(self):
        full = {
            "geometry": {"orientation_search": {"hbond_free_min_A": 2.8, "hbond_acceptor_variants": 2}},
            "vasp": {"restart": "carry", "carried_moment_factor": 1.2, "first_loop_nelm": 200},
        }
        self.assertEqual(_rules_that_are_off(full), [])
        # carried restarts without the factor, and moments per atom without the tolerance
        factor, hint = _rules_that_are_off({**full, "vasp": {"restart": "carry", "first_loop_nelm": 200}})
        self.assertTrue(factor.startswith("vasp.carried_moment_factor is not set: moments that are carried without"))
        by_atom = {**full, "vasp": {**full["vasp"], "magmom_by_id": {"a0001": 3.0}}}
        tolerance, hint = _rules_that_are_off(by_atom)
        self.assertTrue(tolerance.startswith("geometry.symmetry_moment_tolerance_muB is not set: starting moments"))
        by_atom["geometry"] = {**full["geometry"], "symmetry_moment_tolerance_muB": 0.05}
        self.assertEqual(_rules_that_are_off(by_atom), [])
        # with fresh restarts nothing is carried: the factor is not advised
        fresh = {"restart": "fresh", "first_loop_nelm": 200}
        self.assertEqual(_rules_that_are_off({**full, "vasp": fresh}), [])
        # a value of null or 0 is a choice, not an omission
        off = {"geometry": {"orientation_search": {"hbond_free_min_A": None, "hbond_acceptor_variants": 0}}}
        self.assertEqual(_rules_that_are_off({**off, "vasp": {"restart": "fresh", "first_loop_nelm": None}}), [])
        # starts by kind switched off: the further starts, which need them, are not advised
        kinds_off = {"geometry": {"orientation_search": {"hbond_free_min_A": None}}, "vasp": full["vasp"]}
        self.assertEqual(_rules_that_are_off(kinds_off), [])
        # the first loop alone is its own rule, whatever the restarts are
        loop, hint = _rules_that_are_off({**full, "vasp": {"restart": "carry", "carried_moment_factor": 1.2}})
        self.assertTrue(
            loop.startswith(
                "vasp.first_loop_nelm is not set: a relaxation moves its atoms also when its first electronic loop "
                "stopped at NELM without converging"
            ),
            loop,
        )
        (loop, hint) = _rules_that_are_off({**full, "vasp": {"restart": "fresh"}})
        self.assertTrue(loop.startswith("vasp.first_loop_nelm is not set:"))
        kinds, restart, loop, hint = _rules_that_are_off({})
        self.assertTrue(kinds.startswith("geometry.orientation_search.hbond_free_min_A is not set: the kept starts"))
        self.assertTrue(restart.startswith("vasp.restart is not set: every run of 01_loose and 02_final starts"))
        self.assertTrue(loop.startswith("vasp.first_loop_nelm is not set:"))
        self.assertEqual(hint, "`mechanet init` writes these settings into new projects (docs: the project file)")
        # the further starts are chosen among starts told apart by kind: named only where that rule is on
        acceptors, hint = _rules_that_are_off(
            {"geometry": {"orientation_search": {"hbond_free_min_A": 2.8}}, "vasp": full["vasp"]}
        )
        self.assertTrue(acceptors.startswith("geometry.orientation_search.hbond_acceptor_variants is not set: a "))
        self.assertTrue(hint.startswith("`mechanet init` writes these settings"))

    @unittest.skipIf(os.environ.get("MECHANET_SKIP_SLOW"), "slow build disabled by environment")
    def test_generate_says_them_for_an_older_project_file_and_not_for_a_new_one(self):
        def small(data):
            data["scope"]["families"] = ["enumerated"]
            data["scope"]["enumerate"] = {"sites": ["m0038"], "states": {"open_metal": ["empty", "O"]}, "max_cycles": 0}
            data.pop("thermodynamics", None)

        with tempfile.TemporaryDirectory() as tmp, patch.dict(os.environ, {"MECHANET_CONFIG_DIR": f"{tmp}/config"}):
            old = Path(tmp) / "old"
            shutil.copytree(ROOT / "examples" / "ruo2_110", old)
            data = yaml.safe_load((old / "project.yaml").read_text())
            small(data)
            (old / "project.yaml").write_text(yaml.safe_dump(data, sort_keys=False))
            text = printed("generate", old / "project.yaml")
            self.assertIn("  note: geometry.orientation_search.hbond_free_min_A is not set:", text)
            self.assertNotIn("hbond_acceptor_variants is not set", text)  # it needs the rule above
            self.assertIn("  note: vasp.restart is not set:", text)
            self.assertIn("  note: vasp.first_loop_nelm is not set:", text)
            self.assertNotIn("WARNING: vasp.restart = carry", text)
            self.assertEqual(
                len(read_json(old / "campaign" / "build_report.json").get("notes", [])), 0
            )  # said, not stored

            # a project as `mechanet init` writes it names every rule: no note. Its presets are PREC
            # Normal and Accurate, and init writes the line that puts 01_loose on the grids of
            # 02_final: with carry the charge density is handed on, and nothing warns.
            new = Path(tmp) / "new"
            init_project(
                ROOT / "examples" / "ruo2_110" / "slab" / "RuO2_110.vasp",
                new,
                interactive=False,
                output=lambda *a: None,
            )
            data = yaml.safe_load((new / "project.yaml").read_text())
            self.assertEqual(data["vasp"]["restart"], "carry")
            self.assertEqual(data["vasp"]["first_loop_nelm"], 200)
            self.assertEqual(data["vasp"]["stage_overrides"], {"01_loose": {"PREC": "Accurate"}})
            small(data)
            (new / "project.yaml").write_text(yaml.safe_dump(data, sort_keys=False))
            report = cli("generate", new / "project.yaml")
            self.assertNotIn("notes", report)
            self.assertFalse([w for w in report["warnings"] if w.startswith("vasp.restart = carry")])
            # without that line (a cheaper loose stage) 02_final gets the moments alone, and that is said
            del data["vasp"]["stage_overrides"]
            (new / "project.yaml").write_text(yaml.safe_dump(data, sort_keys=False))
            again = cli("generate", new / "project.yaml", "--out", Path(tmp) / "again")
            (warning,) = [w for w in again["warnings"] if w.startswith("vasp.restart = carry")]
            # the loose preset does not switch the charge density off, so one tag is enough
            self.assertIn("vasp.stage_overrides: {01_loose: {PREC: Accurate}} hands the density on", warning)
            self.assertIn("multiplied by 1.2 (vasp.carried_moment_factor)", warning)  # as init wrote it
            # the starting structures are the same either way
            for state in sorted((new / "campaign" / "states").iterdir()):
                self.assertEqual(
                    (state / "POSCAR").read_bytes(),
                    (Path(tmp) / "again" / "states" / state.name / "POSCAR").read_bytes(),
                )


@unittest.skipIf(os.environ.get("MECHANET_SKIP_SLOW"), "slow build disabled by environment")
class BindingModeNotBuiltTests(unittest.TestCase):
    """A dioxygen on an open metal of RuO2(110) is started end-on and side-on. With a larger
    minimum O-O distance no side-on orientation fits: the intermediate is then computed from its
    end-on starts, which nothing said, nor by how little the other way of binding was missed."""

    def build(self, tmp, name, floors=None):
        project = Path(tmp) / name
        shutil.copytree(ROOT / "examples" / "ruo2_110", project)
        data = yaml.safe_load((project / "project.yaml").read_text())
        data["scope"]["families"] = ["enumerated"]
        data["scope"]["enumerate"] = {"sites": ["m0038"], "states": {"open_metal": ["empty", "OO"]}, "max_cycles": 0}
        data.pop("thermodynamics", None)
        if floors:
            data.setdefault("geometry", {})["clash_floors_A"] = floors
        (project / "project.yaml").write_text(yaml.safe_dump(data, sort_keys=False))
        text = printed("generate", project / "project.yaml")
        campaign = project / "campaign"
        modes = [
            read_json(state / "state.json")["variant"]["binding_modes"]
            for state in sorted((campaign / "states").iterdir())
        ]
        return text, read_json(campaign / "build_report.json"), modes

    def test_a_side_on_start_that_the_minimum_distances_refuse(self):
        with tempfile.TemporaryDirectory() as tmp, patch.dict(os.environ, {"MECHANET_CONFIG_DIR": f"{tmp}/config"}):
            text, report, modes = self.build(tmp, "default")
            self.assertIn({"m0038": "side_on"}, modes)
            self.assertNotIn("binding_modes_not_built", report)
            self.assertNotIn("side-on start", text)

            text, report, modes = self.build(tmp, "wider", {"O-O": 2.5})
            self.assertNotIn({"m0038": "side_on"}, modes)
            self.assertIn({}, modes)  # the end-on starts are built
            (entry,) = report["binding_modes_not_built"]
            self.assertEqual(entry["binding_modes"], {"m0038": "side_on"})
            self.assertEqual(entry["reason"], "no_orientation_meets_distance_floors")
            contact = entry["contact"]
            self.assertEqual(contact["minimum_A"], 2.5)
            self.assertAlmostEqual(entry["missed_by_A"], contact["minimum_A"] - contact["distance_A"], places=3)
            self.assertTrue(0 < entry["missed_by_A"] < 0.3, entry)
            self.assertIn(
                "  1 intermediate has no side-on start: every orientation comes closer to another atom than the "
                f"minimum distances allow. The nearest miss: {contact['a']} lies {contact['distance_A']:.2f} A from "
                f"{contact['b']}, {entry['missed_by_A']:.2f} A inside the minimum (geometry.clash_floors_A). It is "
                "computed from its other starts (build_report.json: binding_modes_not_built)",
                text,
            )


if __name__ == "__main__":
    unittest.main()
