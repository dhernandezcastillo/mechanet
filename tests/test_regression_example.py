"""The RuO2(110) example rebuilds its frozen reference build (network, states, atoms, masks).

The network must match exactly: every intermediate, step and cycle, with its families, sites and
symmetry. The starting structures must match in everything a tie cannot change. Orientations that
a symmetry of the site maps onto each other score the same up to rounding in the last digits, and
which of them the search keeps follows that rounding, which differs between processors: numerical
libraries choose their code by processor model, so even two Windows machines with the same
libraries can round differently. RuO2(110) is symmetric and has many ties, and a tie does not stay
in its start: the other starts of an intermediate are chosen to differ from its first, and an
intermediate that combines adsorbates takes the orientations its sites have on their own. On
GitHub's machines, against the reference, Linux kept another orientation for 1 of 66 starts, Apple
Silicon for 15, and one Windows machine changed 10 starts of four intermediates that hold O2 on
m0046 (a tie of that O2) and kept one start fewer.

So the test checks what a tie cannot change: which intermediates have starts, the atoms, masks and
added atoms of every start, and that a start built in the same orientation as the reference has the
same coordinates. An intermediate may have one start more or fewer, and at most a third of the
starts may differ.

The reference, examples/ruo2_110/reference/campaign.tar.xz, holds network.json and the POSCAR and
state.json of every start. Set MECHANET_SKIP_SLOW=1 to skip (about 15 s).
"""

import json
import os
import shutil
import tarfile
import tempfile
import unittest
from collections import Counter
from pathlib import Path

import numpy as np

from mechanet.project import generate
from mechanet.structure import minimum_image, read_poscar

EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "ruo2_110"


def node_of(state_id):
    """The intermediate a start belongs to: n_m0038OO_f306e8__v2 -> n_m0038OO_f306e8."""
    return state_id.rsplit("__v", 1)[0]


@unittest.skipIf(os.environ.get("MECHANET_SKIP_SLOW"), "slow regression disabled by environment")
class ExampleRegressionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp())
        with tarfile.open(EXAMPLE / "reference" / "campaign.tar.xz") as tar:
            tar.extractall(cls.tmp, filter="data")
        cls.reference = cls.tmp / "reference"
        cls.campaign = cls.tmp / "campaign"
        cls.report = generate(EXAMPLE / "project.yaml", cls.campaign)
        cls.old = json.loads((cls.reference / "network.json").read_text())
        cls.new = json.loads((cls.campaign / "network.json").read_text())

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp)

    def test_counts(self):
        r = self.report
        self.assertEqual(
            (
                r["candidate_nodes"],
                r["computed_nodes"],
                r["symmetry_equivalent_nodes"],
                r["proposed_edges"],
                r["complete_stoichiometric_cycles"],
                r["symmetry_unique_cycles"],
            ),
            (65, 36, 29, 154, 106, 53),
        )
        # the number of starts can change by a few where a tie was decided otherwise (module docstring)
        self.assertLessEqual(abs(r["unique_initial_structures"] - 66), 66 // 10)

    def test_network_is_identical(self):
        old_nodes = {n["id"]: n for n in self.old["nodes"]}
        new_nodes = {n["id"]: n for n in self.new["nodes"]}
        self.assertEqual(set(old_nodes), set(new_nodes))
        for key, node in old_nodes.items():
            for field in (
                "computed_by",
                "occupancy",
                "coupling",
                "family",
                "site",
                "geometry_status",
                "symmetry_multiplicity",
            ):
                self.assertEqual(node.get(field), new_nodes[key].get(field), f"{key} {field}")
            self.assertEqual(sorted(node["families"]), sorted(new_nodes[key]["families"]))
            # which starts it has is compared in test_starting_structures; that it has some, here
            self.assertEqual(bool(node.get("state_ids")), bool(new_nodes[key].get("state_ids")), key)
        old_edges = {e["id"]: e for e in self.old["edges"]}
        new_edges = {e["id"]: e for e in self.new["edges"]}
        self.assertEqual(set(old_edges), set(new_edges))
        for key, edge in old_edges.items():
            for field in ("from", "to", "water", "pairs", "oxygen", "family"):
                self.assertEqual(edge[field], new_edges[key][field], f"{key} {field}")
        old_cycles = {c["id"]: c["edge_ids"] for c in self.old["cycles"]}
        self.assertEqual(old_cycles, {c["id"]: c["edge_ids"] for c in self.new["cycles"]})

    def test_starting_structures_agree_where_no_tie_decides(self):
        old_states = {p.name for p in (self.reference / "states").iterdir()}
        new_states = {p.name for p in (self.campaign / "states").iterdir()}
        gone, added = sorted(old_states - new_states), sorted(new_states - old_states)
        moved, same_orientation_moved = {}, []
        for sid in sorted(old_states & new_states):
            a = read_poscar(self.reference / "states" / sid / "POSCAR")
            b = read_poscar(self.campaign / "states" / sid / "POSCAR")
            self.assertEqual(a.symbols, b.symbols, sid)
            old_meta = json.loads((self.reference / "states" / sid / "state.json").read_text())
            new_meta = json.loads((self.campaign / "states" / sid / "state.json").read_text())
            for field in ("atom_ids", "relax_mobile", "frequency_mobile", "node_id"):
                self.assertEqual(old_meta[field], new_meta[field], f"{sid} {field}")
            self.assertEqual(
                {k: v for k, v in old_meta["delta_atoms"].items() if v},
                {k: v for k, v in new_meta["delta_atoms"].items() if v},
                sid,
            )
            shift = max(float(np.linalg.norm(minimum_image(x - y, a.cell))) for x, y in zip(a.positions, b.positions))
            if shift >= 1e-6:  # which start moved, and which placement (and score) each build chose
                old_variant, new_variant = old_meta.get("variant", {}), new_meta.get("variant", {})
                moved[sid] = {
                    "largest_shift_A": round(shift, 4),
                    "reference": old_variant.get("placement"),
                    "now": new_variant.get("placement"),
                    "reference_score": repr(old_variant.get("search_score")),
                    "now_score": repr(new_variant.get("search_score")),
                }
                if old_variant.get("placement") == new_variant.get("placement"):
                    same_orientation_moved.append(sid)
        report = "starting structures that differ:\n" + json.dumps(
            {"moved": moved, "not built now": gone, "new now": added}, indent=1
        )
        # what a tie cannot change (module docstring)
        self.assertEqual(same_orientation_moved, [], report)
        self.assertEqual({node_of(s) for s in old_states}, {node_of(s) for s in new_states}, report)
        old_count, new_count = Counter(map(node_of, old_states)), Counter(map(node_of, new_states))
        self.assertLessEqual(max(abs(old_count[n] - new_count[n]) for n in old_count), 1, report)
        self.assertLessEqual(len(moved) + len(gone) + len(added), len(old_states) // 3, report)


if __name__ == "__main__":
    unittest.main()
