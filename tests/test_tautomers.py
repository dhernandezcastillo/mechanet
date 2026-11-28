"""Shared-proton tautomers, intermediates discovered by a relaxation, and adsorbates that leave the surface."""

import contextlib
import io
import sys
import types
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))


from mechanet.analysis import (  # noqa: E402
    DEFAULT_HYSTERESIS,
    classify_microstate,
    fragment_formula,
)
from mechanet.cli import main  # noqa: E402
from mechanet.discovered import node_id  # noqa: E402
from mechanet.fileio import file_hash, read_json, write_json  # noqa: E402
from mechanet.notation import Notation  # noqa: E402
from mechanet.structure import minimum_image, read_poscar, write_poscar  # noqa: E402
from mechanet.tautomers import TautomerCheck, background_protons, cycle_text  # noqa: E402

REFERENCES = {
    "temperature_K": 298.15,
    "protocol_id": "synthetic test references",
    "H2": {"energy_e0_eV": -6.77398545, "free_energy_correction_eV": -0.121865, "phase": "gas"},
    "H2O": {
        "energy_e0_eV": -14.24029443,
        "free_energy_correction_eV": -0.017671,
        "phase": "liquid",
        "Gcorr_pressure_bar": 0.031,
    },
    "oxygen_reference": {"method": "water_formation", "delta_G_2H2O_to_O2_2H2_eV": 4.92, "temperature_K": 298.15},
}


def run_cli(*argv):
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        code = main(list(argv))
    return code, out.getvalue()


class RuleTests(unittest.TestCase):
    """The rules on their own, on small synthetic inputs."""

    native = {"a1": "OH", "a2": "OH", "a3": "O"}

    def test_background_needs_both_oxygens_native_in_the_intermediate(self):
        ids = ["a1", "a2", "a3", "h1"]
        d = np.array([[0, 2.47, 3, 1.09], [2.47, 0, 3, 1.39], [3, 3, 0, 3], [1.09, 1.39, 3, 0]], dtype=float)
        shared = {3: {0, 1}}
        self.assertEqual(background_protons(shared, ids, d, self.native, {"a3": "OH"}, None), {3: (0, 1)})
        self.assertEqual(background_protons(shared, ids, d, self.native, {"a2": "O"}, None), {})
        self.assertEqual(background_protons(shared, ids, d, self.native, {"a1": "OH", "a3": "OH"}, None), {3: (0, 1)})
        self.assertEqual(background_protons(shared, ids, d, self.native, {}, ["a1", "a3"]), {})
        self.assertEqual(background_protons(shared, ids, d, self.native, None, None), {}, "no occupancy, no rule")
        self.assertEqual(background_protons(shared, ids, d, {"a1": "OH"}, {}, None), {}, "a2 is not a reactive site")

    def test_pairs_that_share_an_oxygen_are_not_read(self):
        # a1-h1...a2-h2...a3: a2 takes part in two shared bonds, so neither pair is read on its own.
        ids = ["a1", "a2", "a3", "h1", "h2"]
        d = np.full((5, 5), 3.0)
        d[3, 0] = d[0, 3] = d[4, 1] = d[1, 4] = 1.09
        d[3, 1] = d[1, 3] = d[4, 2] = d[2, 4] = 1.39
        native = {"a1": "OH", "a2": "OH", "a3": "OH"}
        shared = {3: {0, 1}, 4: {1, 2}}
        self.assertEqual(background_protons(shared, ids, d, native, {"a3": "O"}, None), {})
        self.assertEqual(background_protons({3: {0, 1}}, ids, d, native, {"a3": "O"}, None), {3: (0, 1)})
        self.assertEqual(background_protons({3: {0, 1}}, ids, d, native, {}, None, gone={1}), {})

    def test_centred_means_between_the_seed_and_the_transferred_arrangement(self):
        from mechanet.tautomers import pair_side

        start = ([10], [11], [])
        self.assertEqual(pair_side(start, ([], [11], [10])), "centred")
        self.assertIsNone(
            pair_side(start, ([10], [], [11])), "the partner's own H towards the seed is not the shared one"
        )
        self.assertEqual(pair_side(start, ([], [10, 11], [])), "partner")
        self.assertIsNone(pair_side(start, ([10, 11], [], [])))
        self.assertEqual(pair_side(start, ([11], [10], [])), "seed", "only the counts matter")

    @staticmethod
    def _distances(pairs, n):
        d = np.full((n, n), 5.0)
        np.fill_diagonal(d, 0.0)
        for (i, j), value in pairs.items():
            d[i, j] = d[j, i] = value
        return d

    def test_where_a_background_proton_sits_is_read_from_h_counts(self):
        # Site O a0001 with the shared H a0080 (towards a0002), site O a0002 with its own H a0081;
        # a0009 is a framework O.
        ids, symbols = ["a0001", "a0002", "a0080", "a0081", "a0009"], ["O", "O", "H", "H", "O"]
        structure = types.SimpleNamespace(symbols=symbols)
        context = {"native": {"a0001": "OH", "a0002": "OH"}}
        base = {(0, 1): 2.47, (2, 0): 1.09, (2, 1): 1.39, (3, 1): 0.98, (3, 0): 2.9}
        start = self._distances(base, 5)
        tautomers = {2: (0, 1)}

        def read(final, normalize=True):
            moved = []
            out = classify_microstate(
                structure,
                ids,
                self._distances({**base, **final}, 5),
                context,
                DEFAULT_HYSTERESIS,
                start,
                tautomers=tautomers if normalize else None,
                moved=moved,
            )
            return out[0], out[2], moved

        transferred = {(2, 1): 0.99, (2, 0): 1.48}
        self.assertEqual(read(transferred, normalize=False)[0], {"a0001": "O", "a0002": "H2O"})
        self.assertEqual(read(transferred), ({}, None, [2]))
        # The shared H to a0002 and a0002's own H to a0001: labels swapped, counts did not: nothing moved.
        swapped = {(2, 1): 0.99, (2, 0): 1.48, (3, 0): 0.98, (3, 1): 1.49}
        self.assertEqual(read(swapped), ({}, None, []))
        # Between both oxygens: unreadable literally, the same intermediate with the proton centred.
        centred = {(2, 0): 1.235, (2, 1): 1.235}
        self.assertIsNone(read(centred, normalize=False)[0])
        self.assertEqual(read(centred), ({}, None, [2]))
        # Bonded to no oxygen, or close to a third one: the rule does not apply.
        changes, reason, moved = read({(2, 0): 1.8, (2, 1): 2.6})
        self.assertIsNone(changes)
        self.assertIn("not bonded to any oxygen", reason)
        self.assertEqual(moved, [])
        self.assertEqual(read({(2, 1): 1.30, (2, 0): 2.2, (2, 4): 0.99})[2], [])
        # a0002's own H left for the framework O: the pair holds one H fewer, no tautomer.
        self.assertEqual(read({(3, 1): 2.5, (3, 0): 2.6, (3, 4): 0.98})[2], [])

    def test_cycle_check(self):
        network = {
            "nodes": [
                {"id": "A", "occupancy": {}, "coupling": None},
                {"id": "B", "occupancy": {"s9": "O"}, "coupling": None},
                {"id": "C", "occupancy": {"s2": "H2O"}, "coupling": None},
            ]
        }
        native = {"s1": "OH", "s2": "OH", "s3": "OH", "s4": "OH", "s9": "OH"}
        pairs = (("s1", "s2"), ("s3", "s4"))

        def row(sid, node, *sides):
            record = {}
            for k, on in enumerate(sides):
                seed, partner = pairs[k]
                side = "seed" if on == seed else "partner" if on == partner else "centred"
                record[f"h{k + 1}"] = {"seed": seed, "partner": partner, "side": side, "background": True}
            topology = {"tautomer": record}
            return {
                "state_id": sid,
                "final_valid": True,
                "final_assigned_node_id": node,
                "assigned_node_id": node,
                "final_topology": topology,
                "topology": topology,
            }

        rows = [row("a", "A", "s1"), row("b", "B", "s2"), row("c", "C", "s1")]
        check = TautomerCheck(network, native, rows, {"A": "a", "B": "b", "C": "c"})
        result = check.cycle(["A", "B", "C"])
        self.assertEqual(result["status"], "needs_review")
        self.assertEqual(
            result["protons"][0]["on"], {"A": "s1", "B": "s2"}, "C changes s2: the proton is its chemistry"
        )
        self.assertEqual(result["not_computed"], {"A": [{"h1": "s2"}], "B": [{"h1": "s1"}]})
        both = rows + [row("a2", "A", "s2"), row("b2", "B", "s1")]
        self.assertEqual(
            TautomerCheck(network, native, both, {"A": "a", "B": "b", "C": "c"}).cycle(["A", "B", "C"])["status"],
            "mixed_both_computed",
        )
        same = [row("a", "A", "s1"), row("b", "B", "s1"), row("c", "C", "s1")]
        self.assertEqual(
            TautomerCheck(network, native, same, {"A": "a", "B": "b", "C": "c"}).cycle(["A", "B", "C"])["status"],
            "consistent",
        )
        centred = [row("a", "A", "s1"), row("b", "B", "*")]
        self.assertEqual(
            TautomerCheck(network, native, centred, {"A": "a", "B": "b"}).cycle(["A", "B"])["status"], "consistent"
        )
        self.assertEqual(check.cycle(["A", "C"])["status"], "not_available", "one intermediate leaves both native")
        self.assertEqual(
            sorted(len(v["state_ids"]) for v in TautomerCheck(network, native, both, {}).variants("A")), [1, 1]
        )
        # Two shared protons: each side was computed for each proton, but not the other's combination.
        two = [
            row("a1", "A", "s1", "s3"),
            row("a2", "A", "s2", "s4"),
            row("b1", "B", "s2", "s3"),
            row("b2", "B", "s1", "s4"),
        ]
        joint = TautomerCheck(network, native, two, {"A": "a1", "B": "b1"}).cycle(["A", "B"])
        self.assertEqual(joint["status"], "needs_review")
        self.assertEqual(joint["not_computed"], {"A": [{"h1": "s2", "h2": "s3"}], "B": [{"h1": "s1", "h2": "s3"}]})
        self.assertIn("  A was not computed with H h1 on O s2 and H h2 on O s3", cycle_text(joint, str))

    def test_discovered_images_record_the_translation_back(self):
        from mechanet.discovered import images
        from mechanet.magnetism import FrameMaps

        forward = {"a0001": "a0002", "a0002": "a0003", "a0003": "a0001"}
        backward = {v: k for k, v in forward.items()}
        network = {
            "symmetry": {
                "translations": [
                    {"fractional": [1 / 3, 0, 0], "site_map": forward, "atom_id_map": forward},
                    {"fractional": [2 / 3, 0, 0], "site_map": backward, "atom_id_map": backward},
                ]
            },
            "nodes": [{"id": "D", "occupancy": {"a0001": "OO"}}],
        }
        for mapped, _coupling, back in images(network, {"a0001": "OO"}, None):
            network["nodes"].append(
                {
                    "id": "twin_" + next(iter(mapped)),
                    "occupancy": mapped,
                    "computed_by": "D",
                    "symmetry": {"translation_fractional": back["fractional"]},
                }
            )
        maps = FrameMaps(network)
        self.assertEqual(len(network["nodes"]), 3)
        for twin in network["nodes"][1:]:
            self.assertEqual(maps.relabel(["a0001"], twin["id"]), list(twin["occupancy"]))

    def test_formulas_and_labels(self):
        self.assertEqual(fragment_formula(["O", "O"]), "O₂")
        self.assertEqual(fragment_formula(["O", "O", "H"]), "OOH")
        self.assertEqual(fragment_formula(["H", "O", "H"]), "H₂O")
        self.assertEqual(fragment_formula(["Cl", "Cl"]), "Cl₂")
        self.assertEqual(fragment_formula(["O", "O", "O"]), "O₃")
        sites = [
            {"id": "a0065", "kind": "terminal", "native": "OH", "metal_neighbors": [{"id": "a0003"}]},
            {"id": "a0064", "kind": "bridge", "native": "O", "metal_neighbors": [{"id": "a1"}, {"id": "a2"}]},
        ]
        notation = Notation({"nodes": []}, sites)
        self.assertEqual(notation.occupancy_label({"a0065": "OO", "a0064": "OH"}), "*OO₆₅ · μ-OH₆₄")
        self.assertEqual(notation.occupancy_label({}), "native surface")
        # Discovered nodes are named like generated ones.
        self.assertEqual(node_id({"a0065": "O"}, None), "n_0065O_36a161")


def _edit(campaign, state_id, change):
    """Change a finished structure's 02_final CONTCAR (and the hash the runner recorded for it)."""
    state_dir = campaign / "states" / state_id
    ids = read_json(state_dir / "state.json")["atom_ids"]
    contcar = state_dir / "02_final" / "CONTCAR"
    st = read_poscar(contcar)
    change(st, {aid: k for k, aid in enumerate(ids)})
    write_poscar(contcar, st)
    attempt = read_json(state_dir / "02_final" / "attempt.json")
    hashes = attempt["output_hashes"]
    if isinstance(hashes.get("CONTCAR"), dict):
        hashes["CONTCAR"]["sha256"] = file_hash(contcar)
    else:
        hashes["CONTCAR"] = file_hash(contcar)
    write_json(state_dir / "02_final" / "attempt.json", attempt)


def onto(h, o, distance=0.98):
    """Move the H onto the oxygen ``o`` (along their line)."""

    def change(st, k):
        v = minimum_image(st.positions[k[h]] - st.positions[k[o]], st.cell)
        st.positions[k[h]] = st.positions[k[o]] + distance * v / np.linalg.norm(v)

    return change


def away(atoms, metal, shift=4.0):
    """Move ``atoms`` away from ``metal`` by ``shift`` along the metal->first atom direction."""

    def change(st, k):
        v = minimum_image(st.positions[k[atoms[0]]] - st.positions[k[metal]], st.cell)
        for a in atoms:
            st.positions[k[a]] += shift * v / np.linalg.norm(v)

    return change


def leave(atoms, offsets, metal, height=4.5):
    """Move ``atoms`` off the surface as one molecule: the first one ``height`` away from ``metal``
    along their line, the others at ``offsets`` from it."""

    def change(st, k):
        v = minimum_image(st.positions[k[atoms[0]]] - st.positions[k[metal]], st.cell)
        base = st.positions[k[atoms[0]]] + height * v / np.linalg.norm(v)
        for atom, offset in zip(atoms, offsets):
            st.positions[k[atom]] = base + np.asarray(offset, dtype=float)

    return change


if __name__ == "__main__":
    unittest.main()
