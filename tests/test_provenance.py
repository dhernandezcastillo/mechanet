"""Provenance of the energies an analysis compares: the method card and the same-settings check."""

import json
import os
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import yaml
from support import make_campaign as synthetic_campaign

from mechanet.analysis import protocol_consistency
from mechanet.campaign import (
    METHOD_CARD_SECTIONS,
    _electronic_structure,
    freeze_method_card,
    method_card,
    plan,
)
from mechanet.fileio import read_json, write_json
from mechanet.project import _moments_only_handover, generate
from mechanet.runner import run_state
from mechanet.vasp import STAGE_FINAL, STAGE_LOOSE, read_incar, stage_settings

ROOT = Path(__file__).resolve().parents[1]
TEMPLATE = "GGA = PE\nENCUT = 400\nISPIN = 2\nIVDW = 12\n"
# what 03_refine, 04_static and 05_freq continue, in the two protocols (frequency.central)
REFINE_SOURCES = {"03_refine": "02_final/CHGCAR", "04_static": "03_refine/CHGCAR", "05_freq": "04_static/WAVECAR"}
FINAL_SOURCES = {"04_static": "02_final/CHGCAR", "05_freq": "04_static/WAVECAR"}


def make_campaign(root, common=None, stages=None, central="refine", vasp=None, loose=TEMPLATE, final=TEMPLATE):
    campaign = Path(root) / "campaign"
    (campaign / "inputs").mkdir(parents=True)
    (campaign / "inputs" / "INCAR_loose").write_text(loose)
    (campaign / "inputs" / "INCAR_final").write_text(final)
    config = {
        "reaction": "oer",
        "scope": {"families": ["aem"]},
        "vasp": {"common_overrides": dict(common or {}), "stage_overrides": dict(stages or {}), **(vasp or {})},
        "thermodynamics": {},
        "frequency": {"central": central},
    }
    write_config(campaign, config)
    return campaign, config


def as_schema_2(card):
    """The card as schema 2 has it, without the electronic-start block."""
    return {**{k: v for k, v in card.items() if k != "electronic_start"}, "schema_version": 2}


def write_config(campaign, config):
    (Path(campaign) / "config.json").write_text(json.dumps(config))


def write_run(campaign, state_id, incar, species=("Fe", "O", "H"), titles=None, stage="04_static"):
    """A finished run as the runner leaves it: the stage's INCAR and the state's PAW provenance."""
    state = Path(campaign) / "states" / state_id
    (state / stage).mkdir(parents=True)
    (state / stage / "INCAR").write_text(incar)
    titles = {e: f"PAW_PBE {e} 01Jan2000" for e in species} | dict(titles or {})
    datasets = [{"element": e, "titel": titles[e]} for e in species]
    (state / "potcar_provenance.json").write_text(json.dumps({"species_order": list(species), "datasets": datasets}))


class MethodCardTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = tmp.name

    def test_the_card_shows_the_settings_the_jobs_run_with(self):
        campaign, _ = make_campaign(self.root, common={"ENCUT": 600}, stages={"04_static": {"IVDW": 11}})
        card = method_card(campaign)
        self.assertEqual(card["electronic_structure"]["stage"], "04_static")
        self.assertEqual(card["electronic_structure"]["plane_wave_cutoff_eV"], "600")
        self.assertEqual(card["electronic_structure"]["dispersion"], {"IVDW": "11"})
        self.assertEqual(card["protocol"]["vasp_overrides"]["common_overrides"], {"ENCUT": 600})

    def test_with_central_final_the_card_describes_02_final(self):
        campaign, _ = make_campaign(self.root, stages={"02_final": {"ENCUT": 520}}, central="final")
        card = method_card(campaign)
        self.assertEqual(card["electronic_structure"]["stage"], "02_final")
        self.assertEqual(card["electronic_structure"]["plane_wave_cutoff_eV"], "520")

    def test_a_changed_override_is_detected_after_freezing(self):
        campaign, config = make_campaign(self.root, common={"ENCUT": 600})
        freeze_method_card(campaign)
        self.assertEqual(method_card(campaign)["changed_since_first_submission"], [])
        config["vasp"]["common_overrides"]["ENCUT"] = 800
        write_config(campaign, config)
        self.assertIn("electronic_structure", method_card(campaign)["changed_since_first_submission"])
        # an override of a stage whose energy is not used still shows, under protocol
        config["vasp"]["common_overrides"]["ENCUT"] = 600
        config["vasp"]["stage_overrides"] = {"05_freq": {"EDIFF": 1e-8}}
        write_config(campaign, config)
        self.assertEqual(method_card(campaign)["changed_since_first_submission"], ["protocol"])

    def test_a_card_frozen_by_an_earlier_version_raises_no_false_alarm(self):
        campaign, config = make_campaign(self.root, common={"ENCUT": 600})
        card = method_card(campaign)
        legacy = {
            **card,
            "schema_version": 1,
            "electronic_structure": _electronic_structure(
                read_incar(campaign / "inputs" / "INCAR_final"), config["vasp"], []
            ),
            "protocol": {k: v for k, v in card["protocol"].items() if k != "vasp_overrides"},
        }
        (campaign / "method_card.frozen.json").write_text(json.dumps(legacy))
        again = method_card(campaign)
        self.assertEqual(again["changed_since_first_submission"], [])
        self.assertIn("cannot be detected", again["frozen_card_note"])
        # it has no electronic-start block either, and the note says both
        self.assertIn("from inputs/INCAR_final alone", again["frozen_card_note"])
        self.assertIn("The frozen card (schema 1) does not record what the electrons", again["frozen_card_note"])

    def test_the_water_pressure_and_the_tabulated_corrections(self):
        """Card schema 4: the thermodynamics block names both, as the analysis uses them, so that a
        change after the first submission shows. The screening level (`pourbaix --screening`,
        `thermo --electronic-only`, `mechanet record --window`) rests on both."""
        campaign, config = make_campaign(self.root)
        thermo = method_card(campaign)["thermodynamics"]
        self.assertEqual(thermo["water_equilibrium_pressure_bar"], 0.035)  # the defaults where none is set
        self.assertEqual(thermo["electronic_mode_corrections"], {"per_H_eV": 0.30, "per_O_eV": 0.05})
        freeze_method_card(campaign)
        for change in (
            {"water_equilibrium_pressure_bar": 0.03},
            {"electronic_mode_corrections": {"per_H_eV": 0.25, "per_O_eV": 0.05}},
            {"electronic_mode_corrections": None},
        ):
            write_config(campaign, {**config, "thermodynamics": change})
            self.assertEqual(method_card(campaign)["changed_since_first_submission"], ["thermodynamics"], change)
        # the defaults written out, and numbers written another way, are no change
        for same in (
            {"water_equilibrium_pressure_bar": 0.035},
            {"water_equilibrium_pressure_bar": None},
            {"electronic_mode_corrections": {"per_O_eV": 0.05, "per_H_eV": 0.3}},
            {"electronic_mode_corrections": {"per_H_eV": 0.30, "per_O_eV": 0.05}},
        ):
            write_config(campaign, {**config, "thermodynamics": same})
            self.assertEqual(method_card(campaign)["changed_since_first_submission"], [], same)

    def test_a_card_of_schema_3_raises_no_false_alarm_for_the_new_keys(self):
        campaign, config = make_campaign(self.root)
        card = method_card(campaign)
        legacy = {
            **card,
            "schema_version": 3,
            "thermodynamics": {
                k: v
                for k, v in card["thermodynamics"].items()
                if k not in ("water_equilibrium_pressure_bar", "electronic_mode_corrections")
            },
        }
        (campaign / "method_card.frozen.json").write_text(json.dumps(legacy))
        again = method_card(campaign)
        self.assertEqual(again["changed_since_first_submission"], [])
        self.assertEqual(
            again["frozen_card_note"],
            "The frozen card (schema 3) does not record the water pressure or the tabulated ZPE - TS; changes of "
            "thermodynamics.water_equilibrium_pressure_bar or thermodynamics.electronic_mode_corrections since the "
            "first submission cannot be detected.",
        )
        # what it cannot see does not show, what it records still does
        write_config(campaign, {**config, "thermodynamics": {"water_equilibrium_pressure_bar": 0.03}})
        self.assertEqual(method_card(campaign)["changed_since_first_submission"], [])
        write_config(campaign, {**config, "thermodynamics": {"pH": 7.0}})
        self.assertEqual(method_card(campaign)["changed_since_first_submission"], ["thermodynamics"])


class ElectronicStartTests(unittest.TestCase):
    """The electronic-start block of the card (schema 3): what the electrons of a calculation
    start from. Until now the card named ``vasp.magmom_by_element`` and nothing else: neither
    ``vasp.restart`` nor moments given atom by atom, and a change of either after the first
    submission showed nowhere."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = tmp.name

    def start(self, **settings):
        campaign, _ = make_campaign(Path(self.root) / str(len(os.listdir(self.root))), **settings)
        return method_card(campaign)["electronic_start"]

    def test_a_project_that_sets_none_of_the_keys(self):
        campaign, _ = make_campaign(self.root)
        card = method_card(campaign)
        self.assertEqual(card["schema_version"], 4)
        self.assertEqual(
            card["electronic_start"],
            {
                "stages": ["01_loose", "02_final"],
                "restart": "fresh",
                "starting_moments": {"from": ["VASP default"]},
                "later_stages": REFINE_SOURCES,
            },
        )
        self.assertEqual(self.start(central="final")["later_stages"], FINAL_SOURCES)
        # everything else is the card of schema 2: the same keys, and the blocks as they were
        self.assertEqual(
            sorted(card),
            [
                "electronic_start",
                "electronic_structure",
                "families",
                "frozen_at_first_submission",
                "mechanet_version",
                "plugins",
                "protocol",
                "python",
                "reaction",
                "schema_version",
                "scope",
                "symmetry",
                "thermodynamics",
                "written_utc",
            ],
        )
        self.assertEqual(
            card["electronic_structure"],
            {"stage": "04_static", **_electronic_structure(read_incar(campaign / "inputs" / "INCAR_final"), {}, [])},
        )
        self.assertIsNone(card["electronic_structure"]["magnetic_moments_start"])
        self.assertEqual(
            card["protocol"],
            {
                "stages": ("01_loose", "02_final", "03_refine", "04_static", "05_freq"),
                "frequency": {"central": "refine"},
                "max_attempts": None,
                "max_continuations": None,
                "vasp_overrides": {"common_overrides": {}, "stage_overrides": {}},
            },
        )
        self.assertEqual(card["symmetry"], {"tolerance_A": None})
        self.assertEqual(card["scope"], {"pair_max_distance_A": None})
        self.assertEqual(METHOD_CARD_SECTIONS[:2], ("electronic_structure", "electronic_start"))

    def test_where_the_starting_moments_come_from(self):
        by_element = {"Fe": 5.0, "O": 0.0, "H": 0.0}
        start = self.start(vasp={"magmom_by_element": by_element})
        self.assertEqual(
            start["starting_moments"], {"from": ["vasp.magmom_by_element"], "magmom_by_element": by_element}
        )
        # atom by atom first, then by element, then the default: the order an atom takes its moment in
        by_id = {"a0001": -5.0, "a0007": 4.2}
        start = self.start(vasp={"magmom_by_element": by_element, "magmom_by_id": by_id, "magmom_default": 0.6})
        self.assertEqual(
            start["starting_moments"],
            {
                "from": ["vasp.magmom_by_id", "vasp.magmom_by_element", "vasp.magmom_default"],
                "magmom_by_id": by_id,
                "magmom_by_element": by_element,
                "magmom_default": 0.6,
            },
        )
        start = self.start(vasp={"magmom_by_element": None, "magmom_by_id": by_id})
        self.assertEqual(start["starting_moments"], {"from": ["vasp.magmom_by_id"], "magmom_by_id": by_id})
        # the numbers as MAGMOM is written from them: 5 and 5.0 are one moment, and one text in the card
        whole = {"magmom_by_element": {"Fe": 5, "O": 0}, "magmom_by_id": {"a0001": -5}, "magmom_default": 1}
        point = {"magmom_by_element": {"Fe": 5.0, "O": 0.0}, "magmom_by_id": {"a0001": -5.0}, "magmom_default": 1.0}
        written = json.dumps(self.start(vasp=whole)["starting_moments"], sort_keys=True)
        self.assertEqual(written, json.dumps(self.start(vasp=point)["starting_moments"], sort_keys=True))
        self.assertIn('"magmom_default": 1.0', written)
        # a default with no map is not read when the INCAR is written, and is not named
        for vasp in ({"magmom_default": 0.6}, {"magmom_by_element": None, "magmom_by_id": {}}, {}):
            self.assertEqual(self.start(vasp=vasp)["starting_moments"], {"from": ["VASP default"]})

    def test_moments_left_to_the_incar_templates(self):
        start = self.start(loose=TEMPLATE + "MAGMOM = 3*1.0\n")
        self.assertEqual(
            start["starting_moments"],
            {"from": ["INCAR templates"], "MAGMOM": {"01_loose": "3*1.0", "02_final": None}},
        )
        # the tag as the stage is configured, an override included
        start = self.start(loose=TEMPLATE + "MAGMOM = 3*1.0\n", stages={"02_final": {"MAGMOM": "3*2.0"}})
        self.assertEqual(start["starting_moments"]["MAGMOM"], {"01_loose": "3*1.0", "02_final": "3*2.0"})
        # a map of project.yaml takes the place of the tag, as in the INCAR of every state
        start = self.start(loose=TEMPLATE + "MAGMOM = 3*1.0\n", vasp={"magmom_by_element": {"Fe": 5.0}})
        self.assertEqual(start["starting_moments"]["from"], ["vasp.magmom_by_element"])
        self.assertNotIn("MAGMOM", start["starting_moments"])

    def test_restart_carry_and_the_charge_density_of_the_loose_stage(self):
        carry = {"restart": "carry"}
        self.assertNotIn("02_final_after_01_loose", self.start())
        self.assertNotIn("02_final_after_01_loose", self.start(vasp={"restart": "fresh"}))
        self.assertEqual(self.start(vasp={"restart": "fresh"})["restart"], "fresh")
        # the same grids in both stages: 02_final reads the charge density of 01_loose
        start = self.start(vasp=carry)
        self.assertEqual((start["restart"], start["02_final_after_01_loose"]), ("carry", {"density": True}))
        self.assertNotIn("carried_moment_factor", start)
        # the stages differ in a tag that sets the grids, as the presets do: the moments alone
        loose, final = TEMPLATE + "PREC = Normal\n", TEMPLATE + "PREC = Accurate\n"
        start = self.start(vasp=carry, loose=loose, final=final)
        self.assertEqual(
            start["02_final_after_01_loose"],
            {"density": False, "grid_tags_that_differ": {"PREC": {"01_loose": "Normal", "02_final": "Accurate"}}},
        )
        # the override `generate` names hands the density on
        start = self.start(vasp=carry, loose=loose, final=final, stages={"01_loose": {"PREC": "Accurate"}})
        self.assertEqual(start["02_final_after_01_loose"], {"density": True})
        # a tag that only one stage sets, and a loose stage that writes no density
        start = self.start(vasp=carry, loose=TEMPLATE + "ENAUG = 700\nLCHARG = .FALSE.\n")
        self.assertEqual(
            start["02_final_after_01_loose"],
            {
                "density": False,
                "grid_tags_that_differ": {"ENAUG": {"01_loose": "700", "02_final": None}},
                "01_loose_writes_density": False,
            },
        )
        start = self.start(vasp=carry, loose=TEMPLATE + "LCHARG = .FALSE.\n")
        self.assertEqual(start["02_final_after_01_loose"], {"density": False, "01_loose_writes_density": False})

    def test_the_factor_on_carried_moments_when_it_acts(self):
        def factor(**vasp):
            return self.start(vasp=vasp).get("carried_moment_factor")

        self.assertEqual(factor(restart="carry", carried_moment_factor=1.2), 1.2)
        self.assertEqual(
            factor(restart="carry", carried_moment_factor={"Fe": 1.2, "Ni": 1.5, "O": 1}), {"Fe": 1.2, "Ni": 1.5}
        )
        # 1, no key, or restarts that carry nothing: moments start a run as they are, and nothing is recorded
        self.assertIsNone(factor(restart="carry", carried_moment_factor=1))
        self.assertIsNone(factor(restart="carry"))
        self.assertIsNone(factor(restart="fresh", carried_moment_factor=1.2))
        self.assertIsNone(factor(carried_moment_factor=1.2))
        with self.assertRaisesRegex(ValueError, "vasp.carried_moment_factor must be a number above 0"):
            factor(restart="carry", carried_moment_factor=-1)
        with self.assertRaisesRegex(ValueError, "vasp.restart must be one of"):
            self.start(vasp={"restart": "sometimes"})

    def test_the_moment_tolerance_of_the_build(self):
        campaign, _ = make_campaign(self.root)
        self.assertEqual(method_card(campaign)["symmetry"], {"tolerance_A": None})
        # what the build recorded decides, not the configuration: the key in config.json alone says nothing
        config = read_json(campaign / "config.json")
        config["geometry"] = {"symmetry_tolerance_A": 0.005, "symmetry_moment_tolerance_muB": 0.05}
        config["vasp"]["magmom_by_id"] = {"a0001": 2.01, "a0002": 1.99}
        write_config(campaign, config)
        self.assertEqual(method_card(campaign)["symmetry"], {"tolerance_A": 0.005})
        write_json(campaign / "network.json", {"symmetry": {"enabled": True, "tolerance_A": 0.005}})
        self.assertEqual(method_card(campaign)["symmetry"], {"tolerance_A": 0.005})
        network = {"symmetry": {"enabled": True, "tolerance_A": 0.005, "moment_tolerance_muB": 0.05}}
        write_json(campaign / "network.json", network)
        self.assertEqual(method_card(campaign)["symmetry"], {"tolerance_A": 0.005, "moment_tolerance_muB": 0.05})
        # a caller that has read the network hands it over
        self.assertEqual(method_card(campaign, config, {"symmetry": {}})["symmetry"], {"tolerance_A": 0.005})
        self.assertEqual(method_card(campaign, network=network)["symmetry"]["moment_tolerance_muB"], 0.05)
        # a tolerance of 0 was a comparison too (identical values only); a file that holds no such
        # record names none, whatever else it holds
        zero = {"symmetry": {"moment_tolerance_muB": 0.0}}
        self.assertEqual(method_card(campaign, network=zero)["symmetry"]["moment_tolerance_muB"], 0.0)
        for odd in ([], {"symmetry": None}, {"symmetry": "translations"}, {"symmetry": {"moment_tolerance_muB": None}}):
            write_json(campaign / "network.json", odd)
            self.assertEqual(method_card(campaign)["symmetry"], {"tolerance_A": 0.005}, odd)


class FrozenStartTests(unittest.TestCase):
    """The card of the first submission, and a change of the electronic start after it."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = tmp.name

    def changed(self, campaign, config, **vasp):
        """The change list after ``vasp`` settings are put into config.json (None removes one)."""
        new = json.loads(json.dumps(config))
        for key, value in vasp.items():
            if value is None:
                new["vasp"].pop(key, None)
            else:
                new["vasp"][key] = value
        write_config(campaign, new)
        return method_card(campaign)["changed_since_first_submission"]

    def test_a_change_of_the_start_shows_after_freezing(self):
        vasp = {"restart": "carry", "carried_moment_factor": 1.2, "magmom_by_id": {"a0001": 2.0, "a0002": 2.0}}
        campaign, config = make_campaign(self.root, vasp=vasp)
        frozen = freeze_method_card(campaign)
        written = frozen.read_bytes()
        self.assertEqual(read_json(frozen)["schema_version"], 4)
        self.assertEqual(read_json(frozen)["electronic_start"], method_card(campaign)["electronic_start"])
        card = method_card(campaign)
        self.assertEqual(card["changed_since_first_submission"], [])
        self.assertNotIn("frozen_card_note", card)
        for change in (
            {"restart": None},
            {"restart": "fresh", "carried_moment_factor": None},
            {"carried_moment_factor": 1.5},
            {"carried_moment_factor": None},
            {"magmom_by_id": {"a0001": 2.0, "a0002": 1.0}},
            {"magmom_by_id": None},
            {"magmom_default": 0.0},
            {"stage_overrides": {"01_loose": {"PREC": "Accurate"}}},
        ):
            found = self.changed(campaign, config, **change)
            self.assertIn("electronic_start", found, change)
            self.assertNotIn("electronic_structure", found, change)
        # moments by element are in both blocks, as they were in the first
        self.assertEqual(
            self.changed(campaign, config, magmom_by_element={"Fe": 5.0}), ["electronic_start", "electronic_structure"]
        )
        # a change elsewhere is not one of the start, and the settings as they were are no change
        self.assertEqual(self.changed(campaign, config, common_overrides={"NCORE": 8}), ["protocol"])
        self.assertEqual(self.changed(campaign, config), [])
        # nor are the same moments and the same factor written another way: 2 for 2.0, 1.20 for 1.2
        self.assertEqual(self.changed(campaign, config, magmom_by_id={"a0002": 2, "a0001": 2}), [])
        self.assertEqual(self.changed(campaign, config, carried_moment_factor=1.20), [])
        self.assertEqual(frozen.read_bytes(), written)  # the card of the first submission is never written again

    def test_a_card_frozen_without_the_block_raises_no_false_alarm(self):
        """A campaign submitted with an older mechanet has a frozen card of schema 2."""
        vasp = {"restart": "carry", "magmom_by_element": {"Fe": 5.0}, "magmom_by_id": {"a0001": 2.0}}
        campaign, config = make_campaign(self.root, common={"ENCUT": 600}, vasp=vasp)
        legacy = as_schema_2(method_card(campaign))
        self.assertNotIn("electronic_start", legacy)
        frozen = campaign / "method_card.frozen.json"
        frozen.write_text(json.dumps(legacy))
        written = frozen.read_bytes()
        card = method_card(campaign)
        self.assertEqual(card["schema_version"], 4)
        self.assertEqual(card["changed_since_first_submission"], [])
        self.assertEqual(
            card["frozen_card_note"],
            "The frozen card (schema 2) does not record what the electrons of a run start from; changes of "
            "vasp.restart, vasp.carried_moment_factor, vasp.magmom_by_id or vasp.magmom_default since the first "
            "submission cannot be detected. The frozen card (schema 2) does not record the water pressure or the "
            "tabulated ZPE - TS; changes of thermodynamics.water_equilibrium_pressure_bar or "
            "thermodynamics.electronic_mode_corrections since the first submission cannot be detected.",
        )
        self.assertEqual(card["electronic_start"]["restart"], "carry")  # the card itself still says it
        # what such a card records is compared as before
        self.assertEqual(
            self.changed(campaign, config, common_overrides={"ENCUT": 800}), ["electronic_structure", "protocol"]
        )
        self.assertEqual(self.changed(campaign, config, magmom_by_element={"Fe": 4.0}), ["electronic_structure"])
        # and what it does not record cannot show
        self.assertEqual(self.changed(campaign, config, restart=None, magmom_by_id=None), [])
        self.assertEqual(frozen.read_bytes(), written)  # and the frozen card stays as it was written


class CardAndInputsTests(unittest.TestCase):
    """The card against what `prepare` writes and the runner records, on a campaign with a state
    (tests/support.py): the INCAR templates of tests/data/inputs, which name no MAGMOM, PREC
    Normal for 01_loose and Accurate for 02_final, and three atoms."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        env = patch.dict(os.environ, {k: v for k, v in os.environ.items() if not k.startswith("SLURM_")}, clear=True)
        env.start()
        self.addCleanup(env.stop)

    def campaign(self, name, **vasp):
        campaign, state, meta = synthetic_campaign(Path(self.tmp.name).resolve() / name, {"vasp": vasp})
        write_json(state / "moments.json", [4.1, -0.7, 0.05])
        return campaign, state, meta

    def magmom(self, campaign, meta, stage):
        return stage_settings(campaign, meta, stage, read_json(campaign / "config.json"))["values"].get("MAGMOM")

    def test_the_moments_the_card_names_are_those_of_the_incar(self):
        campaign, _, meta = self.campaign("default")
        self.assertEqual(method_card(campaign)["electronic_start"]["starting_moments"], {"from": ["VASP default"]})
        self.assertIsNone(self.magmom(campaign, meta, STAGE_LOOSE))
        self.assertIsNone(self.magmom(campaign, meta, STAGE_FINAL))

        campaign, _, meta = self.campaign("element", magmom_by_element={"Fe": 5.0, "O": 0.0, "H": 0.0})
        self.assertEqual(
            method_card(campaign)["electronic_start"]["starting_moments"]["from"], ["vasp.magmom_by_element"]
        )
        self.assertEqual(self.magmom(campaign, meta, STAGE_LOOSE), "5 0 0")

        campaign, _, meta = self.campaign("atom", magmom_by_id={"a0001": -5.0}, magmom_default=0.5)
        moments = method_card(campaign)["electronic_start"]["starting_moments"]
        self.assertEqual(moments["from"], ["vasp.magmom_by_id", "vasp.magmom_default"])
        self.assertEqual(self.magmom(campaign, meta, STAGE_FINAL), "-5 0.5 0.5")

        campaign, _, meta = self.campaign("template")
        with (campaign / "inputs" / "INCAR_loose").open("a") as handle:
            handle.write("\nMAGMOM = 3*1.5\n")
        moments = method_card(campaign)["electronic_start"]["starting_moments"]
        self.assertEqual(moments, {"from": ["INCAR templates"], "MAGMOM": {"01_loose": "3*1.5", "02_final": None}})
        self.assertEqual(self.magmom(campaign, meta, STAGE_LOOSE), "3*1.5")
        self.assertIsNone(self.magmom(campaign, meta, STAGE_FINAL))

    def run_final(self, name, **vasp):
        campaign, state, _ = self.campaign(name, **vasp)
        start = method_card(campaign)["electronic_start"]
        # the card says it when `generate` warns, and not otherwise
        handover = start.get("02_final_after_01_loose")
        warned = _moments_only_handover(campaign, read_json(campaign / "config.json")) is not None
        self.assertEqual(warned, handover is not None and not handover["density"])
        self.assertEqual(run_state(state, through="final", execute=True)["status"], "complete")
        self.assertEqual(method_card(campaign)["electronic_start"], start)  # the runs change nothing in it
        record = read_json(state / STAGE_FINAL / "input_hashes.json")
        return start, record, read_json(state / "plan.json"), read_incar(state / STAGE_FINAL / "INCAR")

    def test_the_card_says_what_the_runs_then_record(self):
        # restarts from scratch: no run carries anything
        start, record, plan_json, incar = self.run_final("fresh")
        self.assertEqual(start["restart"], "fresh")
        self.assertNotIn("carried_state", record)
        self.assertNotIn("restart", plan_json)
        self.assertEqual(incar["ICHARG"], "2")

        # carry with the templates as they are: the moments of 01_loose alone, times the factor
        start, record, plan_json, incar = self.run_final("moments", restart="carry", carried_moment_factor=1.2)
        self.assertEqual(
            start["02_final_after_01_loose"],
            {
                "density": False,
                "grid_tags_that_differ": {"PREC": {"01_loose": "Normal", "02_final": "Accurate"}},
                "01_loose_writes_density": False,  # LCHARG = .FALSE. in the loose template of this example
            },
        )
        self.assertEqual((start["restart"], plan_json["restart"]), ("carry", "carry"))
        self.assertEqual(start["carried_moment_factor"], plan_json["carried_moment_factor"])
        carried = record["carried_state"]
        self.assertIsNone(carried["density"])
        self.assertIn("differ in a tag that sets the grids", carried["no_density_because"])
        self.assertEqual(carried["moment_factor"], start["carried_moment_factor"])
        self.assertEqual((incar["ICHARG"], incar["MAGMOM"]), ("2", "4.92 -0.84 0.06"))

        # the grids of 02_final for 01_loose, which then writes its density: handed on
        override = {STAGE_LOOSE: {"PREC": "Accurate", "LCHARG": ".TRUE."}}
        start, record, plan_json, incar = self.run_final("density", restart="carry", stage_overrides=override)
        self.assertEqual(start["02_final_after_01_loose"], {"density": True})
        self.assertEqual(record["carried_state"]["density"]["written_by"], STAGE_LOOSE)
        self.assertEqual(incar["ICHARG"], "1")

        # the same grids, and a loose stage that writes none (LCHARG = .FALSE. in the template)
        override = {STAGE_LOOSE: {"PREC": "Accurate"}}
        start, record, plan_json, incar = self.run_final("no_file", restart="carry", stage_overrides=override)
        self.assertEqual(start["02_final_after_01_loose"], {"density": False, "01_loose_writes_density": False})
        self.assertEqual(record["carried_state"]["no_density_because"], "01_loose wrote no CHGCAR (LCHARG)")
        self.assertEqual(incar["ICHARG"], "2")


class CardOfABuildTests(unittest.TestCase):
    """`mechanet plan` on campaigns built from the RuO2(110) example, with O or nothing on two of
    its open metal sites."""

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, True)
        env = patch.dict(os.environ, {"MECHANET_CONFIG_DIR": str(self.tmp / "config")})
        env.start()
        self.addCleanup(env.stop)
        self.project = self.tmp / "project"
        shutil.copytree(ROOT / "examples" / "ruo2_110", self.project)
        self.data = yaml.safe_load((self.project / "project.yaml").read_text())
        self.data["scope"]["families"] = ["enumerated"]
        self.data["scope"]["enumerate"] = {
            "sites": ["m0038", "m0046"],
            "states": {"open_metal": ["empty", "O"]},
            "max_cycles": 0,
        }
        self.data.pop("thermodynamics", None)

    def card(self, name):
        (self.project / "project.yaml").write_text(yaml.safe_dump(self.data, sort_keys=False))
        campaign = self.tmp / name
        generate(self.project / "project.yaml", campaign)
        written = Path(plan(campaign)["method_card"])
        self.assertEqual(written, campaign / "method_card.json")
        return read_json(written)

    def test_the_example_as_it_is(self):
        card = self.card("plain")
        self.assertEqual(
            card["electronic_start"],
            {
                "stages": ["01_loose", "02_final"],
                "restart": "fresh",
                "starting_moments": {
                    "from": ["vasp.magmom_by_element"],
                    "magmom_by_element": {"O": 0.0, "Ru": 1.0, "H": 0.0},
                },
                "later_stages": FINAL_SOURCES,
            },
        )
        self.assertEqual(card["electronic_structure"]["magnetic_moments_start"], {"O": 0.0, "Ru": 1.0, "H": 0.0})
        self.assertEqual(card["symmetry"], {"tolerance_A": 0.005})

    def test_moments_atom_by_atom_compared_within_the_tolerance(self):
        moments = {"a0001": 2.01, "a0002": 1.99}  # two atoms of the slab
        self.data["vasp"].update(restart="carry", carried_moment_factor=1.2, magmom_by_id=moments)
        # without the key the build compares for identity, and the card names no tolerance
        card = self.card("identity")
        self.assertEqual(card["symmetry"], {"tolerance_A": 0.005})
        self.assertEqual(card["electronic_start"]["starting_moments"]["magmom_by_id"], moments)
        self.assertEqual(
            card["electronic_start"]["starting_moments"]["from"], ["vasp.magmom_by_id", "vasp.magmom_by_element"]
        )
        self.assertEqual(card["electronic_start"]["carried_moment_factor"], 1.2)
        # the presets: PREC Normal and Accurate
        self.assertEqual(
            card["electronic_start"]["02_final_after_01_loose"],
            {"density": False, "grid_tags_that_differ": {"PREC": {"01_loose": "Normal", "02_final": "Accurate"}}},
        )
        self.data["geometry"] = {"symmetry_moment_tolerance_muB": 0.05}
        card = self.card("tolerance")
        self.assertEqual(card["symmetry"], {"tolerance_A": 0.005, "moment_tolerance_muB": 0.05})
        self.assertEqual(read_json(self.tmp / "tolerance" / "network.json")["symmetry"]["moment_tolerance_muB"], 0.05)
        # the key with no moments given atom by atom compares nothing, and is not named
        del self.data["vasp"]["magmom_by_id"]
        self.assertEqual(self.card("no_moments")["symmetry"], {"tolerance_A": 0.005})


class ProtocolConsistencyTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.campaign = Path(tmp.name) / "campaign"

    def check(self, *state_ids):
        return protocol_consistency(self.campaign, state_ids, "04_static")

    def test_other_moments_and_parallelisation_keep_one_hamiltonian(self):
        write_run(self.campaign, "a", "GGA = PE\nENCUT = 500\nMAGMOM = 3*4.0\nNCORE = 8\n")
        write_run(self.campaign, "b", "GGA = PE\nENCUT = 500.0\nMAGMOM = 3*0.6\nNCORE = 16\n")
        check = self.check("a", "b")
        self.assertTrue(check["consistent"])
        self.assertIsNone(check["warning"])
        self.assertEqual(check["states_checked"], 2)

    def test_a_different_cutoff_is_reported_with_the_states(self):
        write_run(self.campaign, "a", "GGA = PE\nENCUT = 400\n")
        write_run(self.campaign, "b", "GGA = PE\nENCUT = 600\n")
        write_run(self.campaign, "c", "GGA = PE\nENCUT = 600\n")
        check = self.check("a", "b", "c")
        self.assertFalse(check["consistent"])
        self.assertEqual(check["differences"], {"ENCUT": {"400": ["a"], "600": ["b", "c"]}})
        self.assertIn("ENCUT 400 (1 state: a) vs 600 (2 states: b, c)", check["warning"])

    def test_hubbard_u_is_compared_element_by_element(self):
        incar = "GGA = PE\nENCUT = 500\nLDAU = .TRUE.\nLDAUL = {l}\nLDAUU = {u}\nLDAUJ = {j}\n"
        write_run(self.campaign, "fe_o_h", incar.format(l="2 -1 -1", u="5.3 0 0", j="0 0 0"), ("Fe", "O", "H"))
        write_run(self.campaign, "fe_o", incar.format(l="2 -1", u="5.3 0", j="0 0"), ("Fe", "O"))
        self.assertTrue(self.check("fe_o_h", "fe_o")["consistent"])  # other species, same U per element
        write_run(self.campaign, "other_u", incar.format(l="2 -1", u="4.0 0", j="0 0"), ("Fe", "O"))
        self.assertEqual(sorted(self.check("fe_o_h", "fe_o", "other_u")["differences"]), ["U Fe"])

    def test_paw_datasets_are_compared_and_missing_runs_listed(self):
        write_run(self.campaign, "a", "ENCUT = 500\n", ("Fe", "O"))
        write_run(self.campaign, "b", "ENCUT = 500\n", ("Fe", "O"), titles={"Fe": "PAW_PBE Fe_pv 02Aug2007"})
        check = self.check("a", "b", "never_ran")
        self.assertEqual(sorted(check["differences"]), ["PAW Fe"])
        self.assertEqual(check["unchecked"], ["never_ran"])


if __name__ == "__main__":
    unittest.main()
