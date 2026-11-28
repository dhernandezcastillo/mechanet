"""Lattice translations that merge nothing, and the reason.

Intermediates on sites that a lattice translation of the slab relates are computed once. A
translation is used only when every atom lies within ``geometry.symmetry_tolerance_A`` of its
image, when fixed atoms map onto fixed atoms, and when the starting moments given atom by atom
are the same on an atom and its image. Each of these can be lost without anybody having meant
it: a relaxed slab that differs in the third decimal, moments copied from a finished run. The
campaign then doubles, and until now nothing said so.

``lattice_translations`` now also returns, in a list the caller hands it, the shifts that are
translations of the atoms, or nearly, and are not used, each with its reason. ``mechanet
inspect`` and ``mechanet generate`` print them. The translations that are used are the same as
before: these tests hold that for the slabs of the examples.

A slab file that carries adsorbates on sites its pattern makes equivalent is the second case:
the intermediates on such sites are computed once although the adsorbates need not sit the same
way. ``generate`` measured that only for a relaxed surface; it now measures it for the slab as
given too.
"""

import contextlib
import io
import os
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import yaml
from test_carried import TempCase

from mechanet.builder import Builder
from mechanet.campaign import method_card
from mechanet.cli import main
from mechanet.fileio import read_json
from mechanet.inspector import inspect_slab, summary
from mechanet.prescreen import _images
from mechanet.project import generate, init_project, load_project, resolve_config
from mechanet.vasp import STAGE_LOOSE, stage_settings
from mechanet.structure import Structure, read_poscar, write_poscar
from mechanet.symmetry import (
    DEFAULT_MOMENT_TOLERANCE_MUB,
    DEFAULT_SYMMETRY_TOLERANCE_A,
    NEAR_TRANSLATION_A,
    NOT_USED_REASONS,
    closed_translations,
    closure_hint,
    closure_text,
    images_that_differ,
    largest_moment_difference,
    lattice_translations,
    moment_difference,
    operation_permutation,
    operations_that_close,
    same_moment,
    spglib_available,
    starting_moments,
    surface_images,
    surface_images_within,
    tolerance_that_uses,
)

ROOT = Path(__file__).resolve().parents[1]
RUO2 = ROOT / "examples" / "ruo2_110"
SLABS = (
    RUO2 / "slab" / "RuO2_110.vasp",
    ROOT / "examples" / "pt_111" / "slab" / "Pt_111.vasp",
)


def printed(*args):
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        code = main([str(a) for a in args])
    if code != 0:
        raise AssertionError(f"mechanet {' '.join(map(str, args))} exited {code}: {out.getvalue()}")
    return out.getvalue()


def two_halves():
    """Six atoms, the second three the first three moved by half the cell along a."""
    positions = np.array(
        [[0.0, 0.0, 0.0], [3.0, 0.0, 0.0], [1.5, 1.5, 1.0], [4.5, 1.5, 1.0], [1.5, 1.5, 2.0], [4.5, 1.5, 2.0]]
    )
    return Structure(
        ["Ni", "Ni", "O", "O", "H", "H"],
        positions,
        np.diag([6.0, 3.0, 15.0]),
        np.ones((6, 3), dtype=bool),
        [f"a{k + 1:04d}" for k in range(6)],
    )


class LatticeTranslationTests(unittest.TestCase):
    def test_the_translations_used_are_the_same_with_and_without_the_list(self):
        self.assertEqual(NOT_USED_REASONS, ("tolerance", "regions", "values"))
        for slab in SLABS:
            self.assertTrue(slab.is_file(), slab)
            structure = read_poscar(slab)
            for tol in (DEFAULT_SYMMETRY_TOLERANCE_A, 0.05):
                near = []
                plain = lattice_translations(structure, masks=(structure.mobile,), tol=tol)
                listed = lattice_translations(structure, masks=(structure.mobile,), tol=tol, not_used=near)
                self.assertTrue(plain, slab.name)  # every example slab has a translation
                self.assertEqual(plain, listed, slab.name)
                self.assertEqual([entry for entry in near if entry["reason"] != "regions"], [], slab.name)

    def test_an_atom_beyond_the_tolerance(self):
        structure = two_halves()
        (found,) = lattice_translations(structure)
        self.assertEqual(found["permutation"], [1, 0, 3, 2, 5, 4])
        self.assertAlmostEqual(abs(found["fractional"][0]), 0.5)
        structure.positions[3, 1] += 0.02
        near = []
        self.assertEqual(lattice_translations(structure), [])
        self.assertEqual(lattice_translations(structure, not_used=near), [])
        (entry,) = near
        self.assertEqual((entry["reason"], entry["atoms_beyond_tolerance"]), ("tolerance", 2))
        self.assertAlmostEqual(entry["max_residual_A"], 0.02, places=6)
        self.assertEqual(entry["permutation"], [1, 0, 3, 2, 5, 4])
        # a tolerance above the residual uses it, and then there is nothing to report
        near = []
        self.assertEqual(len(lattice_translations(structure, tol=0.03, not_used=near)), 1)
        self.assertEqual(near, [])

    def test_only_what_is_nearly_a_translation_is_reported(self):
        for off, reported in ((0.4, True), (0.9, False)):
            structure = two_halves()
            structure.positions[3, 1] += off
            near = []
            self.assertEqual(lattice_translations(structure, not_used=near), [])
            self.assertEqual(bool(near), reported, off)
            if reported:
                self.assertLessEqual(near[0]["max_residual_A"], NEAR_TRANSLATION_A)
        # a structure without any such shift
        alone = two_halves()
        alone.positions[1] = [2.0, 1.0, 0.3]
        near = []
        self.assertEqual(lattice_translations(alone, not_used=near), [])
        self.assertEqual(near, [])

    def test_a_fixed_atom_whose_image_is_free(self):
        structure = two_halves()
        structure.mobile[0] = False
        near = []
        self.assertEqual(lattice_translations(structure, masks=(structure.mobile,), not_used=near), [])
        (entry,) = near
        self.assertEqual((entry["reason"], entry["atoms_that_differ"]), ("regions", 2))
        self.assertLess(entry["max_residual_A"], 1e-9)
        structure.mobile[1] = False  # fixed on both: the translation is one again
        self.assertEqual(len(lattice_translations(structure, masks=(structure.mobile,))), 1)

    def test_the_translations_that_are_used_together_are_a_closed_set(self):
        """Two translations can each keep every atom within the tolerance while the one they
        combine into does not. Used together they would merge an intermediate into one that is
        itself merged, so one of them is left out, and that is said."""
        for slab in SLABS:  # the slabs of the examples: closed sets already, nothing is left out
            found = lattice_translations(read_poscar(slab))
            self.assertEqual(closed_translations(found), (found, []), slab.name)
        self.assertEqual(closed_translations([]), ([], []))

        def shift(by, ring=6):
            return {"permutation": [(i + by) % ring for i in range(ring)], "fractional": [by / ring, 0.0, 0.0]}

        every = [shift(by) for by in range(1, 6)]
        self.assertEqual(closed_translations(every), (every, []))
        # by two, by four and by three of six: the first two are a closed set; the third combines
        # with them into the shift by five, which was not found
        used, left_out = closed_translations([shift(2), shift(4), shift(3)])
        self.assertEqual(used, [shift(2), shift(4)])
        self.assertEqual(left_out, [{**shift(3), "reason": "closure"}])
        # ... or was found and is not used: it is named
        near = [{**shift(5), "reason": "tolerance"}]
        used, left_out = closed_translations([shift(2), shift(4), shift(3)], near)
        self.assertEqual(left_out, [{**shift(3), "reason": "closure", "combines_into": shift(5)["fractional"]}])
        # the order decides which closed set is used: by three alone, then nothing fits with it
        used, left_out = closed_translations([shift(3), shift(2), shift(4)])
        self.assertEqual(
            (used, [entry["fractional"] for entry in left_out]), ([shift(3)], [[2 / 6, 0, 0], [4 / 6, 0, 0]])
        )
        self.assertEqual(
            closure_text([0.5, -0.0, 0]),
            "with the translations that are used it combines into the one by 0.5, 0, 0 of the cell vectors, which is "
            "not used (translations are used as a set in which any two combine into one of the set)",
        )
        self.assertIn("combines into a shift that is no lattice translation of the atoms (", closure_text())
        # the tolerance that a line names is rounded up, so that "above it" is true
        self.assertEqual([tolerance_that_uses(x) for x in (0.02, 0.0075, 0.00869, 0.0091)], [0.02, 0.008, 0.009, 0.01])
        beyond = {"fractional": [0.5, -0.0, 0.0], "reason": "tolerance", "max_residual_A": 0.00869}
        left = {"fractional": [0.25, 0.0, 0.0], "reason": "closure", "combines_into": [0.5, 0.0, 0.0]}
        self.assertEqual(
            closure_hint(left, [left, beyond]),
            " (the one it combines into fits with a geometry.symmetry_tolerance_A above 0.009 A)",
        )
        self.assertEqual(closure_hint({**left, "combines_into": [0.75, 0, 0]}, [left, beyond]), "")
        self.assertEqual(closure_hint({"fractional": [0.25, 0, 0], "reason": "closure"}, [beyond]), "")

    def test_starting_moments_that_differ_between_an_atom_and_its_image(self):
        structure = two_halves()
        near = []
        self.assertEqual(lattice_translations(structure, atom_values=[4.0, 3.9, 0, 0, 0, 0], not_used=near), [])
        (entry,) = near
        self.assertEqual((entry["reason"], entry["atoms_that_differ"], entry["pair"]), ("values", 2, [0, 1]))
        self.assertAlmostEqual(entry["largest_difference"], 0.1)
        # the pair named is the one that differs most
        near = []
        lattice_translations(structure, atom_values=[4.0, 3.9, 0.6, -0.6, 0, 0], not_used=near)
        self.assertEqual((near[0]["atoms_that_differ"], near[0]["pair"]), (4, [2, 3]))
        self.assertAlmostEqual(near[0]["largest_difference"], 1.2)
        # values that are not numbers (a moment with three components) are compared, not subtracted
        near = []
        vectors = [[0, 0, 4], [0, 0, -4], None, None, None, None]
        self.assertEqual(lattice_translations(structure, atom_values=vectors, not_used=near), [])
        self.assertEqual((near[0]["reason"], near[0]["pair"]), ("values", [0, 1]))
        self.assertNotIn("largest_difference", near[0])
        self.assertEqual(len(lattice_translations(structure, atom_values=[4.0, 4.0, 0, 0, None, None])), 1)


class MomentToleranceTests(unittest.TestCase):
    """geometry.symmetry_moment_tolerance_muB: starting moments this close are the same. Moments
    copied from a run differ in their last decimals between atoms that are equivalent, and identical
    values were the only ones that counted."""

    def test_how_far_two_moments_are_apart(self):
        self.assertEqual(DEFAULT_MOMENT_TOLERANCE_MUB, 0.05)
        self.assertAlmostEqual(moment_difference(3.01, 2.99), 0.02)
        self.assertAlmostEqual(moment_difference([0, 0, 3.0], [0, 0.1, 2.8]), 0.2)  # the largest component
        for first, second in ((3.0, None), (None, None), ("up", 3.0), ([0, 3], [0, 0, 3]), (True, 1)):
            self.assertIsNone(moment_difference(first, second), (first, second))
        self.assertTrue(same_moment(3.01, 2.99, 0.05))
        self.assertTrue(same_moment(0.58, 0.63, 0.05))  # exactly the tolerance apart, whatever the rounding
        self.assertFalse(same_moment(3.0, 2.84, 0.05))
        self.assertFalse(same_moment(2.0, -2.0, 0.05))  # the sign is part of the value
        self.assertTrue(same_moment(None, None, 0.05))  # a missing moment is the same only as a missing one
        self.assertFalse(same_moment(None, 0.0, 0.05))
        self.assertTrue(same_moment(2.0, 2.0, 0.0))
        self.assertFalse(same_moment(2.0, 2.001, 0.0))

    def test_the_moment_an_atom_starts_with(self):
        vasp = {"magmom_by_id": {"a0001": 2.0}, "magmom_by_element": {"Ru": 1.0}, "magmom_default": 0.0}
        ids, symbols = ["a0001", "a0002", "a0003"], ["Ru", "Ru", "O"]
        self.assertEqual(starting_moments(ids, symbols, vasp), [2.0, 1.0, 0.0])
        self.assertEqual(starting_moments(ids, symbols, {"magmom_by_id": {"a0003": 0.5}}), [None, None, 0.5])
        self.assertEqual(starting_moments(ids, symbols, None), [None, None, None])
        # a number given as text is the number MAGMOM is written from
        quoted = {"magmom_by_id": {"a0001": "0.6"}, "magmom_by_element": {"Ru": "1", "O": "up"}}
        self.assertEqual(starting_moments(ids, symbols, quoted), [0.6, 1.0, "up"])
        named = {"magmom_by_id": {"a0001": "1.0"}, "magmom_by_element": {"Ru": 1}}
        self.assertTrue(same_moment(*starting_moments(ids[:2], symbols[:2], named), 0.0))

    def test_an_atom_and_its_image_under_one_operation(self):
        swap = [1, 0, 3, 2, 5, 4]  # the translation of two_halves()
        copied = [3.012, 2.991, 0.2, 0.2, None, None]  # as read from a run
        self.assertIsNone(images_that_differ(swap, copied, 0.05))
        self.assertAlmostEqual(largest_moment_difference(swap, copied), 0.021)
        self.assertEqual(largest_moment_difference(swap, [3.0, 3.0, 0.2, 0.2, None, None]), 0.0)
        apart = [3.0, 2.84, 0.6, 0.2, None, None]  # two states, not two readings of one
        found = images_that_differ(swap, apart, 0.05)
        self.assertEqual((found["atoms_that_differ"], found["pair"]), (4, [2, 3]))  # the pair that differs most
        self.assertAlmostEqual(found["largest_difference"], 0.4)
        found = images_that_differ(swap, [3.0, None, 0, 0, 0, 0], 0.05)
        self.assertEqual((found["atoms_that_differ"], found["pair"]), (2, [0, 1]))
        self.assertNotIn("largest_difference", found)

    def test_operations_that_are_used_together(self):
        """ "No further apart than the tolerance" holds for two moments and need not hold for three:
        two operations can pass while the one they combine into does not. The operations that are
        used are a closed set in which every one passes."""

        def shift(by, ring):
            return [(i + by) % ring for i in range(ring)]

        # a ring of six atoms whose moments repeat after three: only the shift by three passes
        ring = [0.60, 0.63, 0.66, 0.60, 0.63, 0.66]
        used, dropped = operations_that_close([shift(k, 6) for k in range(1, 6)], ring, 0.05)
        self.assertEqual(used, [2])
        self.assertEqual({k: entry["reason"] for k, entry in dropped.items()}, dict.fromkeys((0, 1, 3, 4), "values"))
        self.assertAlmostEqual(dropped[0]["largest_difference"], 0.06)
        # moments as read from a run: all five, with the largest difference between an atom and its image
        noisy = [0.600, 0.601, 0.603, 0.600, 0.602, 0.601]
        used, dropped = operations_that_close([shift(k, 6) for k in range(1, 6)], noisy, 0.05)
        self.assertEqual((used, dropped), ([0, 1, 2, 3, 4], {}))

        # a 3x3 patch whose moments rise in small steps along both directions: the shifts along one
        # direction pass, those along the other pass, and what they combine into does not
        step = [0.0, 0.03, 0.045]
        cells = [(x, y) for x in range(3) for y in range(3)]
        graded = [0.6 + step[x] + step[y] for x, y in cells]
        shifts = [(a, b) for a in range(3) for b in range(3) if (a, b) != (0, 0)]
        moves = [[cells.index(((x + a) % 3, (y + b) % 3)) for x, y in cells] for a, b in shifts]
        used, dropped = operations_that_close(moves, graded, 0.05)
        self.assertEqual([shifts[k] for k in used], [(0, 1), (0, 2)])  # the first that pass, and a closed set
        self.assertEqual(
            {shifts[k]: entry["reason"] for k, entry in dropped.items()},
            {
                (1, 0): "closure",
                (2, 0): "closure",
                (1, 1): "values",
                (1, 2): "values",
                (2, 1): "values",
                (2, 2): "values",
            },
        )
        self.assertEqual(shifts[dropped[shifts.index((1, 0))]["with"]], (1, 1))  # what it combines into, with (0, 1)
        for first in used:  # any two that are used combine into one that is used
            for second in used:
                product = [moves[second][i] for i in moves[first]]
                self.assertTrue(product == list(range(9)) or product in [moves[k] for k in used])

        # only atoms that an operation relates are compared: what the two last atoms start with,
        # which the swap leaves in place, changes nothing (0.55 would split 0.598 and 0.602 into
        # two groups if moments were grouped by value)
        used, dropped = operations_that_close([[1, 0, 2, 3]], [0.598, 0.602, 0.55, 0.9], 0.05)
        self.assertEqual((used, dropped), ([0], {}))
        # operations that do not combine into one of the list (a shift by one step without the others)
        used, dropped = operations_that_close([shift(1, 4)], [1.0] * 4, 0.05)
        self.assertEqual((used, dropped), ([], {0: {"reason": "closure", "product": (2, 3, 0, 1)}}))
        used, dropped = operations_that_close([shift(1, 4), shift(2, 4), shift(3, 4)], [1.0] * 4, 0.05)
        self.assertEqual((used, dropped), ([0, 1, 2], {}))
        # an operation that leaves every atom in place (a turn about an axis through every atom) is used
        self.assertEqual(operations_that_close([[0, 1], [0, 1]], [1.0, 2.0], 0.05), ([0, 1], {}))
        self.assertEqual(operations_that_close([], [1.0, 2.0], 0.05), ([], {}))
        # a tolerance of zero: identical moments only
        self.assertEqual(operations_that_close([[1, 0]], [2.0, 2.0], 0.0)[0], [0])
        self.assertEqual(operations_that_close([[1, 0]], [2.0, 2.001], 0.0)[0], [])

    def test_what_is_used_is_closed_passes_and_cannot_be_extended(self):
        """Many maps of moments on the shifts of a 3x4 patch, some of the shifts left out of the
        list (as a slab that lost them in its decimals) and in any order. Whatever comes in: every
        operation used passes, any two used combine into one that is used, and none of the others
        could have been used as well."""
        import random

        rng = random.Random(20261124)
        cells = [(x, y) for x in range(3) for y in range(4)]
        size, tol = len(cells), 0.05
        every = {
            (a, b): tuple(cells.index(((x + a) % 3, (y + b) % 4)) for x, y in cells)
            for a in range(3)
            for b in range(4)
            if (a, b) != (0, 0)
        }
        identity = tuple(range(size))

        def passes(move, values):
            return all(same_moment(values[i], values[j], tol) for i, j in enumerate(move))

        def closure(moves):
            group, queue = {identity}, [identity]
            while queue:
                current = queue.pop()
                for move in moves:
                    product = tuple(move[i] for i in current)
                    if product not in group:
                        group.add(product)
                        queue.append(product)
            return group

        some_left_out = some_closure = 0
        for trial in range(400):
            kind = trial % 4
            if kind == 0:  # as read from a run
                values = [0.6 + rng.uniform(-0.004, 0.004) for _ in cells]
            elif kind == 1:  # small steps across the patch
                sx = sorted(rng.uniform(0, 0.06) for _ in range(3))
                sy = sorted(rng.uniform(0, 0.06) for _ in range(4))
                values = [0.6 + sx[x] + sy[y] for x, y in cells]
            elif kind == 2:  # two states in a pattern, with noise
                pattern = rng.choice([lambda x, y: y % 2, lambda x, y: x == 0, lambda x, y: (x + y) % 3 == 0])
                values = [(2.0 if pattern(x, y) else 0.6) + rng.uniform(-0.01, 0.01) for x, y in cells]
            else:  # anything, some atoms without a moment
                values = [rng.choice([None, round(rng.uniform(0.5, 0.7), 2)]) for _ in cells]
            shifts = [shift for shift in every if rng.random() < 0.85]
            rng.shuffle(shifts)
            moves = [every[shift] for shift in shifts]
            used, dropped = operations_that_close(moves, values, tol)
            self.assertEqual(sorted([*used, *dropped]), list(range(len(moves))), trial)
            for k in used:
                self.assertTrue(passes(moves[k], values), (trial, shifts[k]))
            group = closure([moves[k] for k in used])
            self.assertEqual(group - {identity}, {moves[k] for k in used}, trial)  # a closed set
            for k, entry in dropped.items():
                self.assertEqual(entry["reason"] == "values", not passes(moves[k], values), (trial, shifts[k]))
                if entry["reason"] == "closure":
                    # with those in use it combines into one that is not in the list or does not pass
                    wider = closure([*(moves[j] for j in used), moves[k]]) - {identity}
                    self.assertTrue(any(m not in moves or not passes(m, values) for m in wider), (trial, shifts[k]))
                    self.assertIn(entry["product"], wider)  # the one it was left out for
                    self.assertTrue(entry["product"] not in moves or not passes(entry["product"], values))
                    self.assertEqual("with" in entry, entry["product"] in moves)
                    if "with" in entry:
                        self.assertEqual(moves[entry["with"]], entry["product"])
                    some_closure += 1
            some_left_out += bool(dropped)
        self.assertGreater(some_left_out, 100)  # the maps did exercise the rule
        self.assertGreater(some_closure, 20)

    @unittest.skipUnless(spglib_available(), "rotations and mirrors need spglib")
    def test_rotations_and_mirrors_within_the_tolerance(self):
        slab = read_poscar(ROOT / "examples" / "pt_111" / "slab" / "Pt_111.vasp")
        normal = np.array([0.0, 0.0, 1.0])
        labels = [(bool(slab.mobile[i].any()), False, None) for i in range(len(slab))]
        images = surface_images(slab, normal, labels)
        self.assertGreater(len(images), 9)  # the translations of the 3x3 cell, and turns and mirrors
        for rotation, shift in images:
            permutation = operation_permutation(slab, rotation, shift, 0.1)
            self.assertEqual(sorted(permutation), list(range(len(slab))))
            moved = slab.positions @ rotation.T + shift
            apart = (slab.positions[permutation] - moved) @ np.linalg.inv(slab.cell)
            self.assertLess(np.abs((apart - np.rint(apart)) @ slab.cell).max(), 0.01)
        self.assertIsNone(operation_permutation(slab, np.eye(3), np.array([0.7, 0.0, 0.0]), 0.1))  # no operation

        def count(moments, tol=0.05):
            return len(surface_images_within(slab, normal, labels, moments, tol))

        self.assertEqual(count([0.6] * len(slab)), len(images))
        noisy = [0.6 + 0.0001 * k for k in range(len(slab))]  # no two alike
        self.assertEqual(count(noisy), len(images))  # as read from a run: every operation
        self.assertEqual(count(noisy, tol=0.0), 1)  # for identity: none but the identity
        other = [0.6] * len(slab)
        other[int(np.argmax(slab.positions[:, 2]))] = 2.0  # one atom of the top layer in another state
        kept = surface_images_within(slab, normal, labels, other, 0.05)
        self.assertTrue(1 < len(kept) < len(images))  # those that leave that atom in place
        top = int(np.argmax(slab.positions[:, 2]))
        for rotation, shift in kept:
            self.assertEqual(operation_permutation(slab, rotation, shift, 0.1)[top], top)


@unittest.skipIf(os.environ.get("MECHANET_SKIP_SLOW"), "slow build disabled by environment")
class GenerateTests(unittest.TestCase):
    """RuO2(110): one translation, half the cell along the rows, takes the open metal m0038 onto
    m0046. O or nothing on each gives five intermediates, four after the translation."""

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, True)
        env = patch.dict(os.environ, {"MECHANET_CONFIG_DIR": str(self.tmp / "config")})
        env.start()
        self.addCleanup(env.stop)
        self.project = self.tmp / "project"
        shutil.copytree(RUO2, self.project)
        self.data = yaml.safe_load((self.project / "project.yaml").read_text())
        self.data["scope"]["families"] = ["enumerated"]
        self.data["scope"]["enumerate"] = {
            "sites": ["m0038", "m0046"],
            "states": {"open_metal": ["empty", "O"]},
            "max_cycles": 0,
        }
        self.data.pop("thermodynamics", None)
        slab = read_poscar(self.project / "slab" / "RuO2_110.vasp")
        (translation,) = lattice_translations(slab, masks=(slab.mobile,))
        first = slab.symbols.index("Ru")
        self.pair = (slab.ids[first], slab.ids[translation["permutation"][first]])

    def build(self, name):
        (self.project / "project.yaml").write_text(yaml.safe_dump(self.data, sort_keys=False))
        text = printed("generate", self.project / "project.yaml", "--out", self.tmp / name)
        return text, read_json(self.tmp / name / "build_report.json")

    def test_a_slab_whose_translation_is_used_says_nothing(self):
        text, report = self.build("plain")
        self.assertEqual((report["computed_nodes"], report["symmetry_equivalent_nodes"]), (4, 1))
        self.assertNotIn("not_used", report["translation_symmetry"])
        self.assertNotIn("is not used", text)

    def test_moments_given_atom_by_atom(self):
        first, second = self.pair
        self.data["vasp"]["magmom_by_id"] = {first: 2.0, second: 1.0}
        text, report = self.build("moments")
        self.assertEqual((report["computed_nodes"], report["symmetry_equivalent_nodes"]), (5, 0))
        (entry,) = report["translation_symmetry"]["not_used"]
        self.assertEqual((entry["reason"], entry["atoms_that_differ"], entry["pair"]), ("values", 2, [first, second]))
        self.assertEqual(entry["largest_difference_muB"], 1.0)
        self.assertIn(
            "  a lattice translation of the slab (0.5, 0, 0 of its cell vectors) is not used: vasp.magmom_by_id "
            f"gives 2 atoms another starting moment than their images ({first}: 2.0, {second}: 1.0). Intermediates "
            "on the sites it relates are computed one by one (naming both atoms of every such pair with one moment, "
            "or neither, uses it)",
            text.replace("(-0.5, 0, 0", "(0.5, 0, 0"),
        )
        # one atom of a pair named and its image not: said as that, whatever moment the element gets
        self.data["vasp"]["magmom_by_id"] = {first: 2.0}
        text, report = self.build("one_named")
        self.assertEqual(report["symmetry_equivalent_nodes"], 0)
        (entry,) = report["translation_symmetry"]["not_used"]
        self.assertEqual((entry["reason"], entry["atoms_that_differ"]), ("values", 2))
        self.assertNotIn("largest_difference_muB", entry)
        self.assertIn(
            f"vasp.magmom_by_id names 2 atoms differently from their images ({first}: 2.0, {second}: not named", text
        )
        self.assertNotIn("another starting moment", text)
        # the same moment on both: the translation is used, as without the setting
        self.data["vasp"]["magmom_by_id"] = {first: 2.0, second: 2.0}
        text, report = self.build("same_moments")
        self.assertEqual((report["computed_nodes"], report["symmetry_equivalent_nodes"]), (4, 1))
        self.assertNotIn("is not used", text)

    def test_moments_copied_from_a_run_with_the_tolerance(self):
        """Two atoms that the translation maps onto each other, with moments that differ in the second
        decimal. Identical values were the only ones that counted; with the tolerance the translation
        is used, and that is said with the largest difference."""
        first, second = self.pair
        self.data["vasp"]["magmom_by_id"] = {first: 2.01, second: 1.99}
        text, report = self.build("decimals")
        self.assertEqual((report["computed_nodes"], report["symmetry_equivalent_nodes"]), (5, 0))
        self.assertNotIn("moment_tolerance_muB", report["translation_symmetry"])
        # the rule that is off is named
        self.assertIn("  note: geometry.symmetry_moment_tolerance_muB is not set: starting moments given atom", text)

        self.data["geometry"] = {"symmetry_moment_tolerance_muB": 0.05}
        text, report = self.build("tolerance")
        self.assertEqual((report["computed_nodes"], report["symmetry_equivalent_nodes"]), (4, 1))
        symmetry = report["translation_symmetry"]
        self.assertEqual(symmetry["moment_tolerance_muB"], 0.05)
        self.assertNotIn("not_used", symmetry)
        self.assertAlmostEqual(symmetry["translations"][0]["max_moment_difference_muB"], 0.02)
        self.assertIn(
            "  starting moments differ by up to 0.020 muB between atoms that a lattice translation of the slab maps "
            "onto each other: within geometry.symmetry_moment_tolerance_muB = 0.05 they count as the same, and "
            "intermediates on the sites such a translation relates are computed once",
            text,
        )
        self.assertNotIn("is not used", text)
        self.assertEqual(text.count("starting moments differ by up to"), 1)
        # the moments are written as they were given: the tolerance changes what is merged, not a start
        campaign = self.tmp / "tolerance"
        states = sorted((campaign / "states").iterdir())
        self.assertEqual(len(states), 4)
        config = read_json(campaign / "config.json")
        for state in states:
            meta = read_json(state / "state.json")
            written = stage_settings(campaign, meta, STAGE_LOOSE, config)["values"]["MAGMOM"].split()
            self.assertEqual(written[meta["atom_ids"].index(first)], "2.01", state.name)
            self.assertEqual(written[meta["atom_ids"].index(second)], "1.99", state.name)
        # the rotations and mirrors that merge pre-screened structures take the two moments as the same too
        if spglib_available():
            exact = len(_images(self.tmp / "decimals", read_json(self.tmp / "decimals" / "config.json")))
            self.assertGreater(len(_images(campaign, config)), exact)

        # two states, not two readings of one: the translation stays unused, and the line says why
        self.data["vasp"]["magmom_by_id"] = {first: 2.0, second: 1.8}
        text, report = self.build("two_states")
        self.assertEqual((report["computed_nodes"], report["symmetry_equivalent_nodes"]), (5, 0))
        self.assertIn(
            "is not used: the starting moments of 2 atoms differ from those of their images by more than "
            f"geometry.symmetry_moment_tolerance_muB = 0.05 muB ({first}: 2.0, {second}: 1.8)",
            text,
        )
        self.assertNotIn("so does geometry.symmetry_moment_tolerance_muB", text)

        # with the tolerance, what is compared is the moment an atom starts with: one atom named
        # with the value its element has anyway is no difference
        element = self.data["vasp"]["magmom_by_element"]["Ru"]
        self.data["vasp"]["magmom_by_id"] = {first: element}
        text, report = self.build("named_with_the_value_of_its_element")
        self.assertEqual((report["computed_nodes"], report["symmetry_equivalent_nodes"]), (4, 1))
        self.assertNotIn("is not used", text)
        self.assertNotIn("starting moments differ by up to", text)
        # a moment written in quotes is the number that MAGMOM gets
        self.data["vasp"]["magmom_by_id"] = {first: "2.0", second: 2.0}
        text, report = self.build("one_in_quotes")
        self.assertEqual((report["computed_nodes"], report["symmetry_equivalent_nodes"]), (4, 1))
        self.assertNotIn("is not used", text)

    def test_moments_named_for_the_atoms_of_adsorbates(self):
        """vasp.magmom_by_id can name the atoms an adsorbate will bring (m0038 is the atom on the
        open metal a0038). Such an entry is compared with the entry of its image."""
        self.data["vasp"]["magmom_by_id"] = {"m0038": 1.0, "m0046": 1.03}
        text, report = self.build("adsorbates_exact")
        self.assertEqual(report["symmetry_equivalent_nodes"], 0)
        self.assertEqual(report["translation_symmetry"]["not_used"][0]["reason"], "adsorbate_values")
        self.data["geometry"] = {"symmetry_moment_tolerance_muB": 0.05}
        text, report = self.build("adsorbates_tolerance")
        self.assertEqual((report["computed_nodes"], report["symmetry_equivalent_nodes"]), (4, 1))
        self.assertAlmostEqual(report["translation_symmetry"]["translations"][0]["max_moment_difference_muB"], 0.03)
        self.assertIn("starting moments differ by up to 0.030 muB", text)
        # an entry whose image is not named stays a difference: the element of that atom is not known here
        self.data["vasp"]["magmom_by_id"] = {"m0038": 1.0}
        text, report = self.build("adsorbate_alone")
        (entry,) = report["translation_symmetry"]["not_used"]
        self.assertEqual(entry["reason"], "adsorbate_values")
        self.assertIn("vasp.magmom_by_id names m0038, an atom of an adsorbate, and not its image m0046", text)
        # two states of such an atom
        self.data["vasp"]["magmom_by_id"] = {"m0038": 1.0, "m0046": -1.0}
        text, report = self.build("adsorbates_apart")
        (entry,) = report["translation_symmetry"]["not_used"]
        self.assertEqual((entry["reason"], sorted(entry["pair"])), ("adsorbate_values", ["m0038", "m0046"]))
        self.assertEqual(entry["largest_difference_muB"], 2.0)
        self.assertIn(
            "vasp.magmom_by_id gives 2 atoms of adsorbates starting moments that differ from those of their images "
            "by more than geometry.symmetry_moment_tolerance_muB = 0.05 muB",
            text,
        )

    def test_a_slab_that_lost_the_translation_in_its_decimals(self):
        slab = read_poscar(self.project / "slab" / "RuO2_110.vasp")
        slab.positions[slab.ids.index(self.pair[1]), 0] += 0.02
        write_poscar(self.project / "slab" / "RuO2_110.vasp", slab)
        text, report = self.build("noise")
        self.assertEqual((report["computed_nodes"], report["symmetry_equivalent_nodes"]), (5, 0))
        (entry,) = report["translation_symmetry"]["not_used"]
        self.assertEqual((entry["reason"], entry["atoms_beyond_tolerance"]), ("tolerance", 2))
        self.assertAlmostEqual(entry["max_residual_A"], 0.02, places=3)
        self.assertIn(
            "is not used: atoms lie up to 0.020 A from where it puts them (2 of 48 beyond "
            "geometry.symmetry_tolerance_A = 0.005 A). Intermediates on the sites it relates are computed one by "
            "one (a geometry.symmetry_tolerance_A above 0.020 A uses it: right where the difference is the noise "
            "of a relaxation, wrong where the two parts of the slab differ)",
            text,
        )
        # `mechanet inspect` says it of the slab file, before there is a project
        found = inspect_slab(self.project / "slab" / "RuO2_110.vasp")
        (near,) = found["symmetry"]["not_used"]
        self.assertEqual((near["reason"], near["atoms_beyond_tolerance"]), ("tolerance", 2))
        said = summary(found)
        self.assertIn("symmetry: 0 lattice translation(s) within 0.005 A -> 4 site class(es) by translation", said)
        self.assertIn("nearly a translation (", said)
        self.assertIn("atoms lie up to 0.020 A from where it puts them, so it is not used", said)
        # the tolerance the line names brings the translation back
        self.data.setdefault("geometry", {})["symmetry_tolerance_A"] = 0.03
        text, report = self.build("wider")
        self.assertEqual((report["computed_nodes"], report["symmetry_equivalent_nodes"]), (4, 1))
        self.assertNotIn("is not used", text)

    def test_inspect_of_a_slab_that_keeps_its_translation(self):
        found = inspect_slab(RUO2 / "slab" / "RuO2_110.vasp")
        self.assertNotIn("not_used", found["symmetry"])
        said = summary(found)
        self.assertIn("symmetry: 1 lattice translation(s) within 0.005 A -> ", said)
        self.assertIn("site class(es) by translation", said)
        self.assertNotIn("nearly a translation", said)
        if found["symmetry"]["spglib"]:
            # the operations are counted within the tolerance of the translations
            self.assertEqual(found["symmetry"]["spglib"]["symprec_A"], found["symmetry"]["tolerance_A"])


@unittest.skipIf(os.environ.get("MECHANET_SKIP_SLOW"), "slow build disabled by environment")
class SeveralTranslationsTests(unittest.TestCase):
    """Pt(111) 3x3: eight lattice translations, which with rotations and mirrors make 54 operations
    of the surface. The translations that merge intermediates must stay a closed set: if two are
    used, so is the one they combine into. Otherwise an intermediate is merged into one that is
    itself merged into a third, and is left without a calculation of its own."""

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, True)
        env = patch.dict(os.environ, {"MECHANET_CONFIG_DIR": str(self.tmp / "config")})
        env.start()
        self.addCleanup(env.stop)
        self.project = self.tmp / "project"
        shutil.copytree(ROOT / "examples" / "pt_111", self.project)
        self.data = yaml.safe_load((self.project / "project.yaml").read_text())
        self.slab = read_poscar(self.project / "slab" / "Pt_111.vasp")
        cell = np.rint(self.slab.positions @ np.linalg.inv(self.slab.cell) * 3).astype(int) % 3
        self.place = {aid: (int(ix), int(iy)) for aid, (ix, iy, _iz) in zip(self.slab.ids, cell)}

    def build(self, name, moments, tolerance=0.05):
        if moments is not None:
            self.data["vasp"]["magmom_by_id"] = moments
        self.data["geometry"] = {} if tolerance is None else {"symmetry_moment_tolerance_muB": tolerance}
        (self.project / "project.yaml").write_text(yaml.safe_dump(self.data, sort_keys=False))
        text = printed("generate", self.project / "project.yaml", "--out", self.tmp / name)
        return text, read_json(self.tmp / name / "build_report.json"), read_json(self.tmp / name / "network.json")

    def check_no_chains(self, report, network):
        """The used translations are a closed set, and every intermediate that is merged points at
        one that is computed."""
        nodes = {node["id"]: node for node in network["nodes"]}
        merged = [node for node in nodes.values() if node.get("computed_by")]
        for node in merged:
            target = nodes[node["computed_by"]]
            self.assertTrue(target["state_ids"], node["id"])
            self.assertIsNone(target.get("computed_by"), node["id"])
        used = [np.array(tr["fractional"]) for tr in report["translation_symmetry"]["translations"]]
        for first in used:
            for second in used:
                total = (first + second) - np.rint(first + second)
                if np.allclose(total, 0, atol=1e-4):
                    continue  # back to the start
                self.assertTrue(
                    any(np.allclose((total - other) - np.rint(total - other), 0, atol=1e-4) for other in used),
                    (first.tolist(), second.tolist()),
                )
        return len(merged)

    def test_moments_that_rise_in_small_steps_across_the_cell(self):
        """0.60 to 0.69 muB in steps of at most 0.03 from one atom to the next: each translation by
        one atom changes every moment by less than the tolerance, two in a row by more."""
        step = [0.0, 0.03, 0.045]
        graded = {aid: round(0.6 + step[ix] + step[iy], 3) for aid, (ix, iy) in self.place.items()}
        text, report, network = self.build("graded", graded)
        self.assertGreater(self.check_no_chains(report, network), 0)
        self.assertEqual(
            report["cycles_with_generated_geometry_for_every_node"], report["complete_stoichiometric_cycles"]
        )
        # Four of the eight translations pass by themselves (those along one cell vector, and those
        # along the other). The first two are used; the two along the other vector would combine
        # with them into translations that do not pass, and are named with what they combine into.
        symmetry = report["translation_symmetry"]
        self.assertEqual(len(symmetry["translations"]), 2)
        for used in symmetry["translations"]:
            self.assertAlmostEqual(used["max_moment_difference_muB"], 0.045)
        reasons = [entry["reason"] for entry in symmetry["not_used"]]
        self.assertEqual((reasons.count("values"), reasons.count("closure")), (4, 2))
        failing = [entry["fractional"] for entry in symmetry["not_used"] if entry["reason"] == "values"]
        for entry in symmetry["not_used"]:
            if entry["reason"] == "closure":
                self.assertIn(entry["combines_into"], failing)
                self.assertIn("with the translations that are used it combines into the one by ", entry["text"])
                self.assertIn(", which is not used (translations are used as a set in which any two combine", text)
            else:
                self.assertIn("by more than geometry.symmetry_moment_tolerance_muB = 0.05 muB", entry["text"])
        self.assertEqual(text.count("starting moments differ by up to 0.045 muB"), 1)

    def test_moments_of_atoms_that_no_translation_relates(self):
        """Only atoms that a translation maps onto each other are compared. The layers of the slab
        start with other moments (0.55 at the bottom, 0.598 and 0.602 in turn further up), and the
        moments of one layer lie closer than the tolerance: every translation is used."""
        _text, plain, plain_network = self.build("plain", None, tolerance=None)
        heights = sorted({round(float(z), 1) for z in self.slab.positions[:, 2]})
        self.assertGreater(len(heights), 2)
        self.assertEqual(len(self.slab), 9 * len(heights))  # nine atoms in each layer
        layered = {}
        for aid, (ix, iy), z in zip(self.slab.ids, self.place.values(), self.slab.positions[:, 2]):
            layer = heights.index(round(float(z), 1))
            layered[aid] = 0.55 if layer == 0 else (0.598 if (ix + iy + layer) % 2 else 0.602)
        text, report, network = self.build("layered", layered)
        self.assertEqual(len(report["translation_symmetry"]["translations"]), 8)
        self.assertNotIn("not_used", report["translation_symmetry"])
        self.assertEqual(report["computed_nodes"], plain["computed_nodes"])
        self.assertEqual(self.check_no_chains(report, network), self.check_no_chains(plain, plain_network))
        self.assertEqual(text.count("starting moments differ by up to 0.004 muB"), 1)

    def test_a_slab_whose_translations_are_not_a_closed_set(self):
        """Heights distorted smoothly by up to 0.0045 A along both cell vectors: a translation along
        one vector keeps every atom within geometry.symmetry_tolerance_A, and so does one along the
        other, but not the one they combine into. Used together, the two would merge an intermediate
        into one that is itself merged. The translations are taken as a closed set: every
        intermediate that is merged points at one that is computed, with and without moments per
        atom, and `inspect` counts the translations that `generate` uses."""
        _text, plain, _network = self.build("undistorted", None, tolerance=None)
        self.assertEqual(len(plain["translation_symmetry"]["translations"]), 8)
        self.assertNotIn("not_used", plain["translation_symmetry"])
        step = np.array([0.0, 0.003, 0.0045])
        for k, (ix, iy) in enumerate(self.place.values()):
            self.slab.positions[k, 2] += step[ix] + step[iy]
        write_poscar(self.project / "slab" / "Pt_111.vasp", self.slab)
        for name, moments, tolerance in (
            ("distorted", None, None),
            ("distorted_with_moments", dict.fromkeys(self.slab.ids, 0.6), 0.05),
        ):
            text, report, network = self.build(name, moments, tolerance=tolerance)
            symmetry = report["translation_symmetry"]
            self.assertEqual(len(symmetry["translations"]), 2, name)
            reasons = [entry["reason"] for entry in symmetry["not_used"]]
            self.assertEqual((reasons.count("closure"), reasons.count("tolerance")), (2, 4), name)
            beyond = [entry["fractional"] for entry in symmetry["not_used"] if entry["reason"] == "tolerance"]
            for entry in symmetry["not_used"]:
                if entry["reason"] == "closure":
                    # what it combines into is one of the shifts that miss the tolerance, and is named
                    self.assertIn(entry["combines_into"], beyond, name)
                    self.assertEqual(entry["text"], closure_text(entry["combines_into"]), name)
            self.assertEqual(text.count("with the translations that are used it combines into the one by"), 2, name)
            self.assertNotIn("(-0,", text)
            # ... and the line says which tolerance would let the one it combines into fit
            self.assertEqual(
                text.count("(the one it combines into fits with a geometry.symmetry_tolerance_A above "), 2
            )
            self.assertGreater(self.check_no_chains(report, network), 0, name)
            self.assertEqual(
                report["cycles_with_generated_geometry_for_every_node"],
                report["complete_stoichiometric_cycles"],
                name,
            )
            # fewer intermediates are merged than on the slab without the distortion, none is lost
            self.assertGreater(report["computed_nodes"], plain["computed_nodes"], name)
            self.assertEqual(report["candidate_nodes"], plain["candidate_nodes"], name)
            self.assertEqual("the translations used are a closed set" in symmetry["condition"], bool(moments), name)
        found = inspect_slab(self.project / "slab" / "Pt_111.vasp")["symmetry"]
        self.assertEqual(len(found["translations"]), 2)
        self.assertEqual([entry["reason"] for entry in found["not_used"]].count("closure"), 2)
        said = summary(inspect_slab(self.project / "slab" / "Pt_111.vasp"))
        self.assertIn("symmetry: 2 lattice translation(s) within 0.005 A -> ", said)
        self.assertEqual(said.count("is not used: with the translations that are used it combines into the one by"), 2)
        self.assertEqual(said.count("(the one it combines into fits with a geometry.symmetry_tolerance_A above "), 2)
        # that tolerance uses all eight again
        self.data.setdefault("geometry", {})["symmetry_tolerance_A"] = 0.02
        (self.project / "project.yaml").write_text(yaml.safe_dump(self.data, sort_keys=False))
        printed("generate", self.project / "project.yaml", "--out", self.tmp / "wider")
        wider = read_json(self.tmp / "wider" / "build_report.json")
        self.assertEqual(len(wider["translation_symmetry"]["translations"]), 8)
        self.assertEqual(wider["computed_nodes"], plain["computed_nodes"])

    def images(self, name):
        """How many rotations and mirrors of the slab the builder uses to tell two starts of one
        intermediate apart, for the project file as it stands."""
        loaded = load_project(self.project / "project.yaml")
        return len(Builder(resolve_config(loaded, cluster=False), self.tmp / f"{name}_builder").images)

    def test_moments_as_read_from_a_run(self):
        """Differences in the third decimal: every translation is used, as without any moments per
        atom, and that is said once."""
        _text, plain, plain_network = self.build("plain", None, tolerance=None)
        operations = self.images("plain")
        copied = {
            aid: round(0.6 + 0.001 * ((2 * ix + 3 * iy + k) % 4), 3)
            for k, (aid, (ix, iy)) in enumerate(self.place.items())
        }
        _text, exact, _network = self.build("exact", copied, tolerance=None)
        self.assertEqual(exact["translation_symmetry"]["translations"], [])
        self.assertGreater(exact["computed_nodes"], plain["computed_nodes"])
        fewer = self.images("exact")
        text, report, network = self.build("tolerance", copied)
        self.assertEqual(len(report["translation_symmetry"]["translations"]), 8)
        self.assertEqual(report["computed_nodes"], plain["computed_nodes"])
        self.assertEqual(self.check_no_chains(report, network), self.check_no_chains(plain, plain_network))
        self.assertEqual(text.count("starting moments differ by up to 0.003 muB"), 1)
        if spglib_available():
            # the rotations and mirrors that tell two starts of an intermediate apart: all of them
            # with the tolerance, as without moments per atom; fewer when moments count for identity
            self.assertEqual(self.images("tolerance"), operations)
            self.assertLess(fewer, operations)


@unittest.skipIf(os.environ.get("MECHANET_SKIP_SLOW"), "slow build disabled by environment")
class CarriedSlabTests(TempCase):
    """A slab file with a hydroperoxo on each of the two open metals of RuO2(110), which the
    translation of the slab takes onto each other."""

    PAIR = {"m0038": "OOH", "m0046": "OOH"}

    def campaign(self, placement, name):
        structure = self.builder.structure(self.PAIR, None, placement, {})[0]
        write_poscar(self.root / f"{name}.vasp", structure)
        init_project(self.root / f"{name}.vasp", self.root / name, interactive=False, output=lambda *a: None)
        text = printed("generate", self.root / name / "project.yaml", "--families", "aem")
        return text, read_json(self.root / name / "campaign" / "build_report.json")

    def test_two_groups_that_sit_the_same_way(self):
        same = {"tilt_deg": 35.0, "azimuth_deg": 60.0, "torsion_deg": 120.0}
        text, report = self.campaign({"m0038": dict(same), "m0046": dict(same)}, "same")
        self.assertEqual(report["surface"]["name"], "as-given")
        self.assertLess(report["surface"]["equivalent_sites_differ_by_A"], 0.005)
        self.assertEqual(report["surface"]["sites_that_differ"], [])
        # a limit of 0 does not undo a translation that the surface keeps as well as the slab does
        project = self.root / "same" / "project.yaml"
        data = yaml.safe_load(project.read_text())
        data.setdefault("geometry", {})["merge_sites_within_A"] = 0
        project.write_text(yaml.safe_dump(data, sort_keys=False))
        zero = generate(project, families=["aem"], out=self.root / "same_zero")
        self.assertEqual(zero["symmetry_equivalent_nodes"], report["symmetry_equivalent_nodes"])
        self.assertNotIn("not_used", zero["translation_symmetry"])
        self.assertGreater(report["symmetry_equivalent_nodes"], 0)
        self.assertNotIn("SITES THAT COUNT AS THE SAME DIFFER", text)

    def test_two_groups_that_sit_differently(self):
        """The pattern is the same on both sites, so intermediates on them are computed once; the
        file has one group turned by 195 degrees against the other. That is said so that it can be
        judged: which sites, what each hydrogen does, and the line of project.yaml that computes
        the two sites each."""
        placement = {
            "m0038": {"tilt_deg": 35.0, "azimuth_deg": 60.0, "torsion_deg": 120.0},
            "m0046": {"tilt_deg": 35.0, "azimuth_deg": 255.0, "torsion_deg": 180.0},
        }
        text, report = self.campaign(placement, "different")
        surface = report["surface"]
        apart = surface["equivalent_sites_differ_by_A"]
        self.assertGreater(apart, 1.0)
        self.assertIsNone(surface["relaxed_surface_state"])
        self.assertIsNone(surface["merge_sites_within_A"])
        merged = report["symmetry_equivalent_nodes"]
        self.assertGreater(merged, 0)
        (pair,) = surface["sites_that_differ"]
        self.assertEqual(pair["differ_by_A"], apart)
        first, second = pair["sites"]
        self.assertNotEqual(first, second)
        self.assertEqual(pair["atoms"], [f"p_{first}", f"p_{second}"])  # the H of each hydroperoxo
        # what each of the two hydrogens does, by the tests of the orientation search
        self.assertRegex(pair["what"], rf"^H p_{first} on {first} (donates a hydrogen bond to|is free|lies) ")
        self.assertIn(f"; H p_{second} on {second} ", pair["what"])
        self.assertIn(
            f"  SITES THAT COUNT AS THE SAME DIFFER on the slab as given (atoms up to {apart:.2f} A from where a "
            "lattice translation puts them). Each intermediate on such a pair is computed once, on the first site:",
            text,
        )
        self.assertIn(f"    {first} and {second}: {pair['what']}", text)
        self.assertIn(
            "put `merge_sites_within_A: 0.5` under `geometry:` in project.yaml and run `mechanet generate` again "
            "into a new folder. A lattice translation under which the surface differs then merges nothing, so "
            f"every site it relates is computed: at most {merged} more intermediates.",
            text,
        )
        # the line it names computes each, and says why the translation is no longer used
        project = self.root / "different" / "project.yaml"
        data = yaml.safe_load(project.read_text())
        data.setdefault("geometry", {})["merge_sites_within_A"] = 0.5
        project.write_text(yaml.safe_dump(data, sort_keys=False))
        said = printed("generate", project, "--families", "aem", "--out", self.root / "each")
        each = read_json(self.root / "each" / "build_report.json")
        self.assertEqual(each["symmetry_equivalent_nodes"], 0)
        self.assertEqual(each["computed_nodes"], report["computed_nodes"] + merged)
        self.assertEqual(each["candidate_nodes"], report["candidate_nodes"])
        self.assertIsNone(each["surface"]["equivalent_sites_differ_by_A"])
        self.assertEqual(each["surface"]["sites_that_differ"], [])
        (unused,) = each["translation_symmetry"]["not_used"]
        self.assertEqual((unused["reason"], unused["differ_by_A"]), ("surface", apart))
        self.assertIn(
            f"is not used: the surface the starts are made from differs by {apart:.2f} A between the sites it "
            f"relates, more than geometry.merge_sites_within_A = 0.5 A ({pair['what']})",
            said,
        )
        self.assertNotIn("SITES THAT COUNT AS THE SAME DIFFER", said)
        # the method card names the setting, and only where it is set
        self.assertEqual(method_card(self.root / "each")["symmetry"]["merge_sites_within_A"], 0.5)
        self.assertNotIn("merge_sites_within_A", method_card(self.root / "different" / "campaign")["symmetry"])
        # every start of the first build is a start of the second: nothing is rebuilt differently
        before = {p.parent.name: p.read_bytes() for p in (self.root / "different" / "campaign").glob("states/*/POSCAR")}
        after = {p.parent.name: p.read_bytes() for p in (self.root / "each").glob("states/*/POSCAR")}
        self.assertLessEqual(set(before), set(after))
        self.assertTrue(all(after[name] == data for name, data in before.items()))
        # a limit of 0 is taken as geometry.symmetry_tolerance_A, which is what the slab itself keeps of a
        # translation: it drops this translation too, and says how it was taken
        data["geometry"]["merge_sites_within_A"] = 0
        project.write_text(yaml.safe_dump(data, sort_keys=False))
        said = printed("generate", project, "--families", "aem", "--out", self.root / "zero")
        self.assertEqual(read_json(self.root / "zero" / "build_report.json")["symmetry_equivalent_nodes"], 0)
        self.assertIn(
            "more than geometry.merge_sites_within_A = 0 A, taken as geometry.symmetry_tolerance_A = 0.005 A (", said
        )
        # a limit above the difference merges as before, and the flag names the limit to lower
        data["geometry"]["merge_sites_within_A"] = 5
        project.write_text(yaml.safe_dump(data, sort_keys=False))
        said = printed("generate", project, "--families", "aem", "--out", self.root / "wide")
        wide = read_json(self.root / "wide" / "build_report.json")
        self.assertEqual(wide["symmetry_equivalent_nodes"], merged)
        self.assertIn("lower `geometry.merge_sites_within_A` (now 5) to 0.5", said)
        # switching every merge off still computes each, as before
        del data["geometry"]["merge_sites_within_A"]
        data["geometry"]["symmetry_reduction"] = False
        project.write_text(yaml.safe_dump(data, sort_keys=False))
        none = generate(project, families=["aem"], out=self.root / "none")
        self.assertEqual(none["symmetry_equivalent_nodes"], 0)
        self.assertIsNone(none["surface"]["equivalent_sites_differ_by_A"])
        # the setting is a distance
        from mechanet.project import validate_project

        bad = validate_project(
            {**yaml.safe_load((RUO2 / "project.yaml").read_text()), "geometry": {"merge_sites_within_A": -1}}
        )
        self.assertIn("geometry.merge_sites_within_A must be a distance in A, 0 or more (or null)", bad)


if __name__ == "__main__":
    unittest.main()
