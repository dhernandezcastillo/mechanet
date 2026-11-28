"""Lattice-oxygen routes of the oxygen evolution reaction, written as mechanism families.

Four families of the built-in OER plug-in, none of them in the default set, write published
cycles in which an oxygen of the surface itself ends in the O2:

* ``lattice_vacancy``: M-OH + O_lat -> M-OO + V_O + H+ + e-, then O2 leaves as water goes to the
  metal (Mefford et al., Nat. Commun. 7, 11053, 2016, Fig. 6b) or into the vacancy (Zhou et al.,
  Nat. Commun. 11, 1984, 2020, Fig. 5c);
* ``lattice_ring``: the adsorbed O bonds to a lattice O and the O-O unit then sits on the lattice
  position (Huang et al., Nat. Energy 4, 329, 2019, Fig. 2a);
* ``lattice_pair``: two lattice O bond as the second loses its proton, and O2 leaves while water
  refills one position (the dual-metal-site route of Zhang and Chai 2021, as reproduced in
  Wang et al., Adv. Sci. 10, 2207519, 2023, Fig. 6d);
* ``lattice_hop``: one lattice O moves onto its neighbour (Grimaud et al., Nat. Chem. 9, 457,
  2017, Fig. 4e).

Where a source draws the O-O bond, or the O changing its site, in the same step as a
proton-electron pair, the cycle is written as drawn ("concerted") and with that step in two
parts ("resolved"). The designed case shows what the second form is for. On one pair of a metal
site and a lattice O, with free energies at 0 V vs RHE relative to the surface: M-OH 0.60,
M=O 2.20, M-OH next to a vacancy -1.30, M-OH next to lattice OH -0.50 eV, and M-OO next to the
vacancy either 2.00 eV (below M=O) or 2.50 eV (above it):

* below: the steps of the concerted cycle are 1.40, 1.62, 0.80 and 1.10 eV, U_L = 1.62 V, and the
  resolved cycle (1.60, -0.20, 1.62, 0.80, 1.10 eV) has the same U_L;
* above: the concerted cycle has 1.90, 1.12, 0.80, 1.10 eV, U_L = 1.90 V; in the resolved cycle
  the step in which the lattice O joins the adsorbate has no electron and is 0.30 eV uphill, so
  no potential drives it. The cycle is reported with that step, and the adsorbate mechanism
  through M=O is the one to follow at this pair.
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

from mechanet.cli import main
from mechanet.fileio import read_json
from mechanet.literature import LITERATURE
from mechanet.notation import route
from mechanet.plugins import default_registry
from mechanet.project import _scope_presets, generate
from mechanet.reactions import add, electrons
from mechanet.thermo import cycle_metrics

ROOT = Path(__file__).resolve().parents[1]
LATTICE = ["lattice_vacancy", "lattice_ring", "lattice_pair", "lattice_hop"]
CORE = ["aem", "surface_bridge", "pair_coupling", "terminal_bridge_coupling", "bifunctional", "hydrated", "walden"]
TURNOVER = {"H+": 4, "H2O": -2, "O2": 1}
WATER_SPLITTING = 4.92


class DeclarationTests(unittest.TestCase):
    def test_the_families_are_registered_outside_the_default_set(self):
        registry = default_registry()
        for name in LATTICE:
            family = registry.families[name]
            self.assertEqual((family.reaction, family.core, family.origin), ("oer", False, "builtin"))
            for source in family.sources:
                self.assertIn(source, LITERATURE)
        # a new project builds what it built before
        self.assertEqual(registry.core_families("oer"), CORE)
        presets = _scope_presets("oer", registry)
        self.assertEqual(presets["core"], CORE)
        self.assertEqual(presets["all"], CORE + ["oo_oo"] + LATTICE)
        self.assertEqual(presets["aem+bifunctional"], ["aem", "bifunctional"])

    def test_the_sources_are_recorded(self):
        dois = {
            "mefford2016": "10.1038/ncomms11053",
            "zhou2020": "10.1038/s41467-020-15925-2",
            "huang2019": "10.1038/s41560-019-0355-9",
            "zhang2021": "10.1039/D1EE01277K",
            "wang2023": "10.1002/advs.202207519",
            "grimaud2017": "10.1038/nchem.2695",
        }
        for key, doi in dois.items():
            self.assertEqual(LITERATURE[key]["doi"], doi)
            self.assertTrue(LITERATURE[key]["supported_use"])
        families = default_registry().families
        self.assertEqual(
            list(families["lattice_vacancy"].sources), ["mefford2016", "zhou2020", "zhang2021", "wang2023"]
        )
        self.assertEqual(list(families["lattice_ring"].sources), ["huang2019"])
        self.assertEqual(list(families["lattice_pair"].sources), ["zhang2021", "wang2023"])
        self.assertEqual(list(families["lattice_hop"].sources), ["grimaud2017"])
        # what was read only through another paper, or only from a figure, is said
        self.assertIn("the review itself was not consulted", LITERATURE["zhang2021"]["supported_use"])
        self.assertIn("the article text was not consulted", LITERATURE["huang2019"]["supported_use"])

    def test_the_cycles_have_names(self):
        def names(cycle_id, family):
            found = route({"id": cycle_id, "family": family})
            return found["short"], found["variant"]

        self.assertEqual(
            names("lattice_vacancy_m0038_a0019_water_to_metal_concerted", "lattice_vacancy"),
            ("lattice O joins *OO, water to the metal", None),
        )
        self.assertEqual(
            names("lattice_vacancy_m0038_a0019_water_to_vacancy_resolved", "lattice_vacancy"),
            ("lattice O joins *OO via *O, water to the vacancy", None),
        )
        self.assertEqual(
            names("lattice_ring_m0038_a0019_concerted", "lattice_ring"), ("O–O ring with a lattice O", None)
        )
        self.assertEqual(
            names("lattice_ring_m0038_a0019_resolved", "lattice_ring"), ("O–O ring with a lattice O via *O", None)
        )
        self.assertEqual(
            names("lattice_pair_a0016_a0019_0019D_0016R_concerted", "lattice_pair"),
            ("two lattice O bond", "first proton from 19, then O₂ leaves as water refills 16"),
        )
        self.assertEqual(
            names("lattice_pair_a0016_a0019_0019D_0016R_resolved", "lattice_pair")[0], "two lattice O bond via two O"
        )
        self.assertEqual(
            names("lattice_hop_a0016_a0019_0016H_0019R_0016R", "lattice_hop"),
            ("lattice O moves onto its neighbour", "O moves from 16, then refill 19, then refill 16"),
        )


@unittest.skipIf(os.environ.get("MECHANET_SKIP_SLOW"), "slow build disabled by environment")
class FamilyTests(unittest.TestCase):
    """RuO2(110): open Ru sites m0038 and m0046, bridging O a0016 and a0019 (each open site has one
    bridging O within the pair distance; the two bridging O sit on the same two Ru)."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp())
        cls.env = patch.dict(os.environ, {"MECHANET_CONFIG_DIR": str(cls.tmp / "config")})
        cls.env.start()
        project = cls.tmp / "p"
        shutil.copytree(ROOT / "examples" / "ruo2_110", project)
        data = yaml.safe_load((project / "project.yaml").read_text())
        cls.default_families = list(data["scope"]["families"])
        cls.networks = {}
        for name, families in (("default", None), ("lattice", ["aem"] + LATTICE), ("both", CORE + LATTICE)):
            if families is not None:
                data["scope"]["families"] = families
                (project / "project.yaml").write_text(yaml.safe_dump(data, sort_keys=False))
            generate(project / "project.yaml", cls.tmp / name)
            cls.networks[name] = read_json(cls.tmp / name / "network.json")
        sites = read_json(cls.tmp / "lattice" / "sites.json")["sites"]
        cls.native = {s["id"]: s["native"] for s in sites}

    @classmethod
    def tearDownClass(cls):
        cls.env.stop()
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def changes(self, node):
        """What an intermediate changes on the surface (the sites that are not as in the slab file)."""
        changed = {k: v for k, v in (node["occupancy"] or {}).items() if v != self.native[k]}
        if node.get("coupling"):
            changed["bonded"] = "+".join(node["coupling"])
        return changed

    def path(self, name, cycle_id):
        network = self.networks[name]
        nodes = {n["id"]: n for n in network["nodes"]}
        edges = {e["id"]: e for e in network["edges"]}
        cycle = next(c for c in network["cycles"] if c["id"] == cycle_id)
        steps = [edges[e] for e in cycle["edge_ids"]]
        return cycle, steps, [self.changes(nodes[e["from"]]) for e in steps]

    def test_the_default_set_builds_no_lattice_route(self):
        self.assertEqual(self.default_families, CORE)
        families = {c["family"] for c in self.networks["default"]["cycles"]}
        self.assertFalse(families & set(LATTICE))
        self.assertEqual(self.networks["default"]["families"], CORE)

    def test_every_cycle_is_one_turnover(self):
        network = self.networks["lattice"]
        edges = {e["id"]: e for e in network["edges"]}
        cycles = [c for c in network["cycles"] if c["family"] in LATTICE]
        counted = {}
        for cycle in cycles:
            counted[cycle["family"]] = counted.get(cycle["family"], 0) + 1
            steps = [edges[e] for e in cycle["edge_ids"]]
            with self.subTest(cycle=cycle["id"]):
                self.assertEqual(add(*(e["reservoirs"] for e in steps)), TURNOVER)
                self.assertEqual(sum(electrons(e["reservoirs"]) for e in steps), 4)
                self.assertTrue(cycle["geometry_complete"])
        # two pairs of a metal site and a bridging O; one pair of bridging O
        self.assertEqual(counted, {"lattice_vacancy": 8, "lattice_ring": 4, "lattice_pair": 8, "lattice_hop": 4})
        self.assertFalse([n["id"] for n in network["nodes"] if not n.get("computed_by") and not n["state_ids"]])

    def test_the_vacancy_route_as_drawn_and_in_two_parts(self):
        cycle, steps, held = self.path("lattice", "lattice_vacancy_m0038_a0019_water_to_metal_concerted")
        self.assertEqual([electrons(e["reservoirs"]) for e in steps], [1, 1, 1, 1])
        self.assertEqual(
            held,
            [
                {"m0038": "OH"},
                {"m0038": "OO", "a0019": "empty"},
                {"m0038": "OH", "a0019": "empty"},
                {"m0038": "OH", "a0019": "OH"},
            ],
        )
        # step 1: one proton-electron pair, nothing else; step 2: O2 leaves as water gives OH to the metal
        self.assertEqual([e["reservoirs"] for e in steps[:2]], [{"H+": 1}, {"H+": 1, "H2O": -1, "O2": 1}])
        self.assertEqual(cycle["source_ids"], ["mefford2016", "zhou2020", "zhang2021", "wang2023"])
        self.assertIn("Mefford 2016 (Fig. 6b", cycle["evidence_scope"])
        # the open Ru site and the bridging O are bound to different Ru atoms on this surface
        self.assertIn("exploratory, the two sites share no metal centre", cycle["evidence_scope"])

        cycle, steps, held = self.path("lattice", "lattice_vacancy_m0038_a0019_water_to_metal_resolved")
        self.assertEqual([electrons(e["reservoirs"]) for e in steps], [1, 0, 1, 1, 1])
        self.assertEqual(held[:3], [{"m0038": "OH"}, {"m0038": "O"}, {"m0038": "OO", "a0019": "empty"}])
        self.assertEqual(steps[1]["reservoirs"], {})
        self.assertIn("1E, then 1C", cycle["evidence_scope"])

        # the other ending: O2 leaves the metal bare as water refills the vacancy
        cycle, steps, held = self.path("lattice", "lattice_vacancy_m0038_a0019_water_to_vacancy_concerted")
        self.assertEqual(
            held,
            [{"m0038": "OH"}, {"m0038": "OO", "a0019": "empty"}, {"a0019": "OH"}, {"m0038": "OH", "a0019": "OH"}],
        )
        self.assertEqual(steps[1]["reservoirs"], {"H+": 1, "H2O": -1, "O2": 1})
        self.assertIn("Route MLOV of Zhou 2020 (Fig. 5c", cycle["evidence_scope"])

    def test_the_ring_route(self):
        cycle, steps, held = self.path("lattice", "lattice_ring_m0038_a0019_concerted")
        self.assertEqual([electrons(e["reservoirs"]) for e in steps], [1, 1, 0, 1, 1])
        self.assertEqual(
            held,
            [
                {"m0038": "OH"},
                {"m0038": "O", "bonded": "m0038+a0019"},
                {"m0038": "OH", "a0019": "OO"},
                {"m0038": "OH", "a0019": "empty"},
                {"m0038": "OH", "a0019": "OH"},
            ],
        )
        self.assertEqual(steps[2]["reservoirs"], {"O2": 1})
        self.assertEqual(cycle["source_ids"], ["huang2019"])
        cycle, steps, held = self.path("lattice", "lattice_ring_m0038_a0019_resolved")
        self.assertEqual([electrons(e["reservoirs"]) for e in steps], [1, 0, 1, 0, 1, 1])
        self.assertEqual(held[1:3], [{"m0038": "O"}, {"m0038": "O", "bonded": "m0038+a0019"}])
        self.assertIn("does not draw this cycle", cycle["evidence_scope"])

    def test_the_pair_route(self):
        cycle, steps, held = self.path("lattice", "lattice_pair_a0016_a0019_0019D_0016R_concerted")
        self.assertEqual([electrons(e["reservoirs"]) for e in steps], [1, 1, 1, 1])
        self.assertEqual(
            held,
            [
                {"a0016": "OH", "a0019": "OH"},
                {"a0016": "OH"},
                {"bonded": "a0016+a0019"},
                {"a0016": "OH", "a0019": "empty"},
            ],
        )
        self.assertEqual(steps[2]["reservoirs"], {"H+": 1, "H2O": -1, "O2": 1})
        self.assertIn("which share a metal centre", cycle["evidence_scope"])
        cycle, steps, held = self.path("lattice", "lattice_pair_a0016_a0019_0019D_0016R_resolved")
        self.assertEqual([electrons(e["reservoirs"]) for e in steps], [1, 1, 0, 1, 1])
        self.assertEqual(held[2:4], [{}, {"bonded": "a0016+a0019"}])

    def test_the_hop_route_follows_the_figure(self):
        cycle, steps, held = self.path("lattice", "lattice_hop_a0016_a0019_0016H_0019R_0016R")
        self.assertEqual([electrons(e["reservoirs"]) for e in steps], [1, 0, 0, 1, 1, 1])
        self.assertEqual(
            held,
            [
                {"a0019": "OH"},
                {},
                {"a0016": "empty", "a0019": "OO"},
                {"a0016": "empty", "a0019": "empty"},
                {"a0016": "empty", "a0019": "OH"},
                {"a0016": "OH", "a0019": "OH"},
            ],
        )
        self.assertEqual([e["reservoirs"] for e in steps[1:3]], [{}, {"O2": 1}])
        self.assertNotIn("other order", cycle["evidence_scope"])
        other, _, held = self.path("lattice", "lattice_hop_a0016_a0019_0016H_0016R_0019R")
        self.assertEqual(held[4], {"a0016": "OH", "a0019": "empty"})
        self.assertIn("refilled in the other order than drawn", other["evidence_scope"])

    def test_added_to_a_campaign_they_keep_what_was_there(self):
        """Adding the families to a project keeps every intermediate and every starting structure of
        the campaign under its name, so finished calculations are reused."""
        before, after = self.networks["default"], self.networks["both"]
        old = {n["id"]: n for n in before["nodes"]}
        new = {n["id"]: n for n in after["nodes"]}
        self.assertTrue(set(old) <= set(new))
        for node_id, node in old.items():
            self.assertEqual(new[node_id]["state_ids"], node["state_ids"])
            self.assertEqual(new[node_id]["family"], node["family"])
            for state in node["state_ids"]:
                a = (self.tmp / "default" / "states" / state / "POSCAR").read_bytes()
                b = (self.tmp / "both" / "states" / state / "POSCAR").read_bytes()
                self.assertEqual(a, b, state)
        self.assertEqual({c["id"] for c in before["cycles"]}, {c["id"] for c in after["cycles"] if c["family"] in CORE})
        added = [self.changes(n) for n in after["nodes"] if n["id"] not in old and not n.get("computed_by")]
        # M-OO next to a vacancy, the O-O unit on the lattice position next to M-OH, and one lattice O
        # on its neighbour; everything else the routes pass through was an intermediate already.
        # (Which of two sites that a lattice translation takes onto each other is computed is the
        # builder's choice: the states are compared by the kind of site, m = metal, a = lattice O.)
        kinds = sorted(tuple(sorted((site[0], state) for site, state in change.items())) for change in added)
        self.assertEqual(
            kinds,
            [(("a", "OO"), ("a", "empty")), (("a", "OO"), ("m", "OH")), (("a", "empty"), ("m", "OO"))],
        )

    def test_the_isomer_step_tells_the_two_mechanisms_apart(self):
        formation = {
            "{'m0038': 'OH'}": 0.60,
            "{'m0038': 'O'}": 2.20,
            "{'a0019': 'empty', 'm0038': 'OH'}": -1.30,
            "{'a0019': 'OH', 'm0038': 'OH'}": -0.50,
        }

        def metrics(cycle_id, vacancy_isomer):
            energies = dict(formation, **{"{'a0019': 'empty', 'm0038': 'OO'}": vacancy_isomer})
            _, steps, held = self.path("lattice", cycle_id)
            values = [energies[str(dict(sorted(h.items())))] for h in held]
            delta = [
                values[(k + 1) % len(values)] - values[k] + WATER_SPLITTING * steps[k]["reservoirs"].get("O2", 0)
                for k in range(len(steps))
            ]
            self.assertAlmostEqual(sum(delta), WATER_SPLITTING)
            return cycle_metrics(steps, delta, 1.23, [electrons(e["reservoirs"]) for e in steps], 1.23, release="O2")

        concerted, resolved = (
            f"lattice_vacancy_m0038_a0019_water_to_metal_{form}" for form in ("concerted", "resolved")
        )
        # M-OO next to the vacancy below M=O: both forms give the same limiting potential
        self.assertAlmostEqual(metrics(concerted, 2.00)["limiting_potential_V"], 1.62)
        below = metrics(resolved, 2.00)
        self.assertAlmostEqual(below["limiting_potential_V"], 1.62)
        self.assertFalse(below["potential_independent_uphill_step"])
        # above it: the step in which the lattice O joins the adsorbate is uphill without an electron
        self.assertAlmostEqual(metrics(concerted, 2.50)["limiting_potential_V"], 1.90)
        above = metrics(resolved, 2.50)
        self.assertIsNone(above["limiting_potential_V"])
        self.assertTrue(above["potential_independent_uphill_step"])
        self.assertEqual([round(s["deltaG_eV"], 6) for s in above["uphill_chemical_steps"]], [0.30])
        self.assertAlmostEqual(above["limiting_potential_of_electron_steps_V"], 1.60)

    def test_reports_name_the_routes(self):
        def shown(cycle_id):
            out = io.StringIO()
            with contextlib.redirect_stdout(out):
                self.assertEqual(main(["show-cycle", cycle_id, str(self.tmp / "lattice")]), 0)
            return out.getvalue()

        text = shown("lattice_vacancy_m0038_a0019_water_to_metal_resolved")
        self.assertIn("*O first, then a lattice O joins it without an electron", text)
        self.assertIn("*O₃₈ · μ-O₁₉ → *OO₃₈ · μ-□₁₉", text)
        self.assertIn("Sources: Mefford et al. 2016; Zhou et al. 2020; Zhang and Chai 2021; Wang et al. 2023", text)
        text = shown("lattice_hop_a0016_a0019_0016H_0019R_0016R")
        self.assertIn("μ-O₁₆ · μ-O₁₉ → μ-□₁₆ · μ-OO₁₉", text)
        self.assertIn("step 2 of Grimaud 2017, Fig. 4e", text)
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            self.assertEqual(main(["validate", str(self.tmp / "lattice")]), 0)


if __name__ == "__main__":
    unittest.main()
