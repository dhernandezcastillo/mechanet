"""Readable notation of intermediates, steps and cycles; `mechanet status` and its page."""

import io
import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent))

from support import POSIX_ONLY, SRC  # noqa: E402,F401  (puts src on sys.path)

from mechanet.builder import Builder  # noqa: E402
from mechanet.fileio import read_json, write_json  # noqa: E402
from mechanet.notation import Notation, citation, citations, encodable, formula, plain, route, species  # noqa: E402
from mechanet.project import load_project, resolve_config  # noqa: E402
from mechanet.status import campaign_status, status_page, status_text  # noqa: E402

SITES = [
    {
        "id": "a0065",
        "element": "O",
        "kind": "terminal",
        "native": "OH",
        "metal_neighbors": [{"id": "a0003", "element": "Fe"}],
    },
    {
        "id": "a0066",
        "element": "O",
        "kind": "terminal",
        "native": "OH",
        "metal_neighbors": [{"id": "a0011", "element": "Ni"}],
    },
    {
        "id": "a0061",
        "element": "O",
        "kind": "bridge",
        "native": "OH",
        "metal_neighbors": [{"id": "a0003", "element": "Fe"}, {"id": "a0005", "element": "Ni"}],
    },
    {
        "id": "m0012",
        "element": None,
        "kind": "open_metal",
        "native": "empty",
        "metal_neighbors": [{"id": "a0012", "element": "Ru"}],
    },
]


def toy_network():
    """An AEM cycle on a0065, stored starting at the native surface (not in the turnover order)."""
    nodes = [
        {"id": "ref", "occupancy": {}, "state_ids": ["ref"]},
        {"id": "e", "occupancy": {"a0065": "empty"}, "state_ids": ["e_v1"]},
        {"id": "o", "occupancy": {"a0065": "O"}, "state_ids": ["o_v1", "o_v2"]},
        {"id": "ooh", "occupancy": {"a0065": "OOH"}, "state_ids": ["ooh_v1"]},
        {"id": "pair", "occupancy": {"a0065": "O", "a0066": "O"}, "coupling": ["a0065", "a0066"], "state_ids": []},
        {"id": "w", "occupancy": {"a0065": "H2O", "a0061": "empty"}, "state_ids": []},
    ]
    edges = [
        {"id": "e2", "from": "ref", "to": "o", "reservoirs": {"H+": 1}},
        {"id": "e3", "from": "o", "to": "ooh", "reservoirs": {"H2O": -1, "H+": 1}},
        {"id": "e4", "from": "ooh", "to": "e", "reservoirs": {"O2": 1, "H+": 1}},
        {"id": "e1", "from": "e", "to": "ref", "reservoirs": {"H2O": -1, "H+": 1}},
    ]
    cycles = [
        {
            "id": "aem_a0065_AEM",
            "family": "aem",
            "reaction": "oer",
            "edge_ids": ["e2", "e3", "e4", "e1"],
            "evidence_scope": "proposed_on_this_surface",
            "source_ids": ["rossmeisl2005", "rossmeisl2007", "man2011"],
            "symmetry_equivalent_cycles": ["aem_a0067_AEM"],
        }
    ]
    return {"reference": "ref", "reaction": "oer", "nodes": nodes, "edges": edges, "cycles": cycles}


class NotationTests(unittest.TestCase):
    def setUp(self):
        self.notation = Notation(toy_network(), SITES)

    def test_terms_of_each_site_kind(self):
        term = self.notation.term
        self.assertEqual(term("a0065", "OOH"), "*OOH₆₅")
        self.assertEqual(term("a0065", "empty"), "*₆₅")  # the bare metal
        self.assertEqual(term("a0065", "H2O"), "*(H₂O)₆₅")  # digits of a formula are bracketed
        self.assertEqual(term("a0061", "OH"), "μ-OH₆₁")
        self.assertEqual(term("a0061", "empty"), "μ-□₆₁")  # a bridge vacancy
        self.assertEqual(term("m0012", "empty"), "*₁₂")
        self.assertEqual(self.notation.symbol("a0061"), "μ₆₁")
        self.assertEqual(self.notation.site_legend("a0061"), "61 = a0061: O bridging Fe a0003 and Ni a0005 (native OH)")
        self.assertEqual(self.notation.site_legend("m0012"), "12 = m0012: open site on Ru a0012 (bare)")

    def test_labels_of_intermediates(self):
        label = self.notation.label
        self.assertEqual(label("ref"), "native surface")
        self.assertEqual(label("ref", ["a0065", "a0061"]), "*OH₆₅ · μ-OH₆₁")
        self.assertEqual(label("o"), "*O₆₅")
        self.assertEqual(label("pair"), "*O₆₅–*O₆₆")  # the two O bonded to each other
        self.assertEqual(label("w", ["a0065", "a0061"]), "*(H₂O)₆₅ · μ-□₆₁")

    def test_a_cycle_reads_in_the_turnover_order(self):
        view = self.notation.cycle("aem_a0065_AEM")
        self.assertEqual(view["title"], "Adsorbate evolution (AEM)")
        self.assertEqual(view["labels"], ["*₆₅", "*OH₆₅", "*O₆₅", "*OOH₆₅"])  # O2 release last
        self.assertEqual(
            [s["equation"] for s in view["steps"]],
            [
                "*₆₅ + H₂O → *OH₆₅ + H⁺ + e⁻",
                "*OH₆₅ → *O₆₅ + H⁺ + e⁻",
                "*O₆₅ + H₂O → *OOH₆₅ + H⁺ + e⁻",
                "*OOH₆₅ → *₆₅ + O₂ + H⁺ + e⁻",
            ],
        )
        self.assertEqual({s["kind"] for s in view["steps"]}, {"electrochemical"})
        self.assertEqual(
            view["sources"], "Proposed on this surface. Sources: Rossmeisl et al. 2005, 2007; Man et al. 2011"
        )
        self.assertEqual(view["site_legend"], ["65 = a0065: terminal O on Fe a0003 (native OH)"])
        self.assertEqual(view["release"], "O₂")

    def test_chemical_steps_and_charged_species(self):
        edge = {"id": "x", "from": "ooh", "to": "e", "reservoirs": {"O2": 1}}
        step = self.notation.step(edge)
        self.assertEqual(step["kind"], "chemical")
        self.assertEqual(step["equation"], "*OOH₆₅ → *₆₅ + O₂")
        heyrovsky = self.notation.step({"id": "y", "from": "ooh", "to": "e", "reservoirs": {"Cl-": -1, "Cl2": 1}})
        self.assertEqual(heyrovsky["equation"], "*OOH₆₅ + Cl⁻ → *₆₅ + Cl₂ + e⁻")
        self.assertEqual(species("H2O"), "H₂O")
        self.assertEqual(species("Fe3+"), "Fe³⁺")
        self.assertEqual(formula("OOH"), "OOH")

    def test_routes_of_the_built_in_families(self):
        cases = {
            "aem_a0065_bound_OO": ("aem", "AEM, bound O₂", None),
            "surface_bridge_a0061_AEM": ("surface_bridge", "bridge AEM", None),
            "bifunctional_a0065_a0061_BF2": ("bifunctional", "BF-II", None),
            "bifunctional_a0065_a0061_resolved": ("bifunctional", "stepwise *OOH", None),
            "pair_coupling_a0065_a0066_65R_66R_65D_66D_direct": (
                "pair_coupling",
                "direct O–O coupling",
                "refill 65, then refill 66, then deprotonate 65, then deprotonate 66",
            ),
            "terminal_bridge_coupling_a0065_a0061_65R_61D_61R_65D_bound": (
                "terminal_bridge_coupling",
                "bound terminal–bridge coupling",
                "refill 65, then deprotonate 61, then refill 61, then deprotonate 65",
            ),
            "hydrated_a0065_a0061_tautomer_via_OO_H2O": ("hydrated", "tautomer via *OO", None),
            "hydrated_a0065_a0061_via_OO_H2O": ("hydrated", "hydration via *OO", None),
            "oo_oo_a0065_a0066_65A_66A_65D_66D": (
                "oo_oo",
                "OO/OO (O₄)",
                "OOH on 65, then OOH on 66, then deprotonate 65, then deprotonate 66",
            ),
            "cer_volmer_heyrovsky_m0012": ("cer_volmer_heyrovsky", "Volmer–Heyrovsky", None),
        }
        for cycle_id, (family, short, variant) in cases.items():
            with self.subTest(cycle_id):
                names = route({"id": cycle_id, "family": family})
                self.assertEqual((names["short"], names["variant"]), (short, variant))
        plugin = route({"id": "myfam_a0001_X", "family": "myfam"}, {"myfam": "my own mechanism"})
        self.assertEqual((plugin["short"], plugin["title"]), ("X", "My own mechanism (X)"))

    def test_a_cycle_pathways_found_reads_as_discovered_before_it_is_adopted(self):
        """pathways.json lists a discovered cycle by the families of its steps and without the
        `discovered` mark an adopted one has; its title read 'Aem+discovered (discovered ...)'."""
        found = route({"id": "discovered_6649cbbbc3", "families": ["aem", "discovered"], "curated": False})
        adopted = route({"id": "discovered_6649cbbbc3", "family": "discovered", "discovered": True})
        self.assertEqual(found, adopted)
        self.assertEqual(found["title"], "Cycle found by enumerating the network")
        # a curated cycle that pathways recovered keeps the route of its family
        curated = route({"id": "aem_a0065_bound_OO", "families": ["aem"], "curated": True})
        self.assertEqual(curated["short"], "AEM, bound O₂")

    def test_ascii_form_and_citations(self):
        self.assertEqual(
            plain("*OOH₆₅ · μ-O₆₁ + H₂O → *₆₅ · μ-□₆₁ + H⁺ + e⁻"), "*OOH65 & mu-O61 + H2O -> *65 & mu-[]61 + H+ + e-"
        )
        self.assertEqual(plain("Hernández"), "Hernandez")
        ascii_stream = io.TextIOWrapper(io.BytesIO(), encoding="ascii")
        self.assertFalse(encodable(ascii_stream, "μ"))
        self.assertTrue(encodable(ascii_stream, "mu"))
        self.assertEqual(citations(["halck2014", "exner2023"]), "Halck et al. 2014; Exner 2023")

    def test_papers_a_plugin_added_are_cited_by_authors_and_year(self):
        """A plugin's record (registry.add_sources) names its paper as the built-in ones do;
        a key without any record is shown as it is."""

        class Registry:
            families = {}
            sources = {
                "smith2020": {"authors": "Smith, Jones and Brown", "year": 2020},
                "draft2026": {"title": "A record without authors or year"},
            }

        network = toy_network()
        network["cycles"][0]["source_ids"] = ["man2011", "smith2020", "draft2026", "unknown2099"]
        sources = Notation(network, SITES, registry=Registry()).sources(network["cycles"][0])
        self.assertIn("Sources: Man et al. 2011; Smith et al. 2020; draft2026; unknown2099", sources)
        self.assertEqual(citation("smith2020", Registry.sources), "Smith et al. 2020")
        self.assertEqual(citation("draft2026", Registry.sources), "draft2026")
        # Without the plugin's records the key is all there is.
        self.assertIn("smith2020", Notation(network, SITES).sources(network["cycles"][0]))


FAKE_SQUEUE = """#!/bin/sh
here="$(dirname "$0")"
for arg in "$@"; do
  case "$arg" in --user=*) cat "$here/jobs.txt"; exit 0 ;; esac
done
exit 0
"""


class StatusWordingTests(unittest.TestCase):
    """What status, its page and review say: RuO2(110) with the aem family, and a coverage campaign."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        root = Path(cls.tmp.name)
        examples = Path(SRC).parent / "examples"
        cfg = resolve_config(load_project(examples / "ruo2_110" / "project.yaml"), cluster=False)
        cfg["scope"]["families"] = ["aem"]
        cls.campaign = root / "campaign"
        Builder(cfg, cls.campaign).finish()
        network = read_json(cls.campaign / "network.json")
        computed = sorted(sid for n in network["nodes"] if not n.get("computed_by") for sid in n["state_ids"])
        cls.stopped, cls.relaxed, cls.sent, cls.failed = [s for s in computed if s != "ref"][:4]

        def attempt(sid, stage, status, **extra):
            folder = cls.campaign / "states" / sid / stage
            folder.mkdir(parents=True, exist_ok=True)
            write_json(folder / "attempt.json", {"status": status, **extra})

        attempt(cls.stopped, "01_loose", "complete")
        stop = "Relaxation was stopped via STOPCAR before reaching its stopping criterion"
        attempt(cls.stopped, "02_final", "interrupted", reason=f"interrupted (STOPCAR): {stop}")
        for sid in (cls.relaxed, cls.sent):
            for stage in ("01_loose", "02_final"):
                attempt(sid, stage, "complete")
        attempt(cls.failed, "01_loose", "complete")
        attempt(cls.failed, "02_final", "failed", reason="VASP did not write a normal completion footer")
        write_json(
            cls.campaign / "submissions.json",
            {"schema_version": 1, "entries": [{"state_id": cls.sent, "through": "freq", "status": "submitted"}]},
        )

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_an_interrupted_stage_is_said_once(self):
        """The runner's reason already reads "interrupted (STOPCAR): ..."; status wrapped it in a
        second "interrupted (...)"."""
        result = campaign_status(self.campaign, slurm=False)
        state = next(s for s in result["states"] if s["state_id"] == self.stopped)
        self.assertEqual(state["category"], "continue")
        self.assertEqual(
            state["detail"],
            "02_final interrupted (STOPCAR): Relaxation was stopped via STOPCAR before reaching its stopping "
            "criterion; the next job continues it",
        )

    def test_through_freq_says_which_states_were_never_sent_that_far(self):
        """With --through freq every relaxed structure counts as "to continue", also one never
        submitted for frequencies; the summary now says how many of them that is."""
        result = campaign_status(self.campaign, through="freq", slurm=False)
        category = {s["state_id"]: s["category"] for s in result["states"]}
        self.assertEqual((category[self.relaxed], category[self.sent]), ("continue", "continue"))
        self.assertIn(self.relaxed, result["continue_beyond_submission"])
        self.assertNotIn(self.sent, result["continue_beyond_submission"])  # it was submitted for 05_freq
        text = status_text(result)
        beyond = len(result["continue_beyond_submission"])
        self.assertIn(f"{beyond} of the {result['counts']['continue']} to continue were never submitted that far", text)
        plain_status = campaign_status(self.campaign, slurm=False)
        self.assertEqual(plain_status["continue_beyond_submission"], [])
        self.assertNotIn("never submitted that far", status_text(plain_status))

    def test_the_page_keeps_labels_and_marks_on_one_line(self):
        result = campaign_status(self.campaign, slurm=False)
        relaxed = next(s for s in result["states"] if s["state_id"] == self.relaxed)
        relaxed["not_accepted"] = {"kind": "needs_review", "summary": "relaxed into another intermediate"}
        result["not_accepted"] = [relaxed]
        result["last_collect"] = "2026-11-27T10:00:00+00:00"
        page = status_page(result)
        failed = next(s for s in result["states"] if s["state_id"] == self.failed)
        self.assertIn(f'<td class="lbl">{failed["label"]}</td><td>{failed["detail"]}', page)  # Needs you
        self.assertIn(f'<td class="lbl">{relaxed["label"]}</td><td>relaxed into another intermediate', page)
        row = page.split(f"<code>{self.relaxed}</code>")[-1].split("</tr>")[0]  # the States table
        self.assertIn('<td class="st"><span class="sq s-finished flag"', row)
        self.assertIn(">?</span> finished</td>", row)
        self.assertIn(".st{white-space:nowrap}", page)

    def test_a_network_without_cycles_says_so(self):
        """A coverage campaign has surfaces and no cycles: status and review printed lines of zero cycles."""
        import shutil

        import yaml

        from mechanet.project import generate
        from mechanet.review import review_report, review_text

        examples = Path(SRC).parent / "examples"
        project = Path(self.tmp.name) / "p"
        shutil.copytree(examples / "ruo2_110", project, ignore=shutil.ignore_patterns("reference", "campaign"))
        data = yaml.safe_load((project / "project.yaml").read_text())
        data["scope"]["coverage"] = {"sites": ["m0038", "m0046"], "states": {"open_metal": ["OH"]}}
        (project / "project.yaml").write_text(yaml.safe_dump(data, sort_keys=False))
        with patch.dict(os.environ, {"MECHANET_CONFIG_DIR": str(Path(self.tmp.name) / "config")}):
            coverage = Path(generate(project / "project.yaml", coverage=True)["campaign"])
        result = campaign_status(coverage, slurm=False)
        text = status_text(result, html_path=coverage / "status.html")
        self.assertIn("Cycles: none in this network (`mechanet pourbaix` compares its surfaces)", text)
        self.assertNotIn("symmetry-unique", text)
        self.assertNotIn("Every cycle with its progress", text)
        self.assertIn("Page with every structure:", text)
        page = status_page(result)
        self.assertIn("This network has no cycles", page)
        self.assertNotIn("<h2>Mechanisms</h2>", page)
        review = review_text(review_report(coverage, rows=[]))
        self.assertIn("Cycles: none in this network", review)
        self.assertNotIn("symmetry-unique", review)


if __name__ == "__main__":
    unittest.main()
