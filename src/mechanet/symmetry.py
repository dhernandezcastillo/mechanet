"""Approximate lattice translations of a slab, used to merge equivalent sites and nodes.

A relaxed slab is never exactly symmetric. A pure lattice translation is accepted when
every atom lies within ``tol`` (A) of a same-element image after a least-squares shift,
and every supplied per-atom mask (selective dynamics, frequency region) and optional
per-atom value (an explicit MAGMOM map) is preserved. The residuals are reported, so
the user sees how far from exact each translation is. The translations that are used together
are a closed set (:func:`closed_translations`): any two of them combine into one of them.

Translations never flip the slab or rotate adsorbate orientations, so nodes related by
one can be treated as the same calculation without any change of the starting geometry
other than the shift. Rotations and mirrors are reported by the inspector (spglib) but
not used for merging nodes. :func:`surface_images` gives them for comparing relaxed
structures, where two minima related by one are the same minimum.
"""

# PENDING(point-operations): intermediates that a rotation or mirror of the slab maps onto each
# other are computed separately; whether to merge them on request is open (docs/pending.md).

from __future__ import annotations

from collections import Counter

import numpy as np

DEFAULT_SYMMETRY_TOLERANCE_A = 0.005
# A shift that maps every atom onto an atom of its element within this distance (A) is nearly a
# lattice translation. It is not used, but it is reported with how far the atoms are from their
# images, so that a symmetry lost to the last decimals of a relaxation does not go unnoticed. The
# value is the distance beyond which a relaxed surface is said to differ between equivalent sites.
NEAR_TRANSLATION_A = 0.5
# Why a shift that is a translation of the atoms, or nearly one, is not among the translations.
NOT_USED_REASONS = ("tolerance", "regions", "values")
# Starting moments given atom by atom count as the same for symmetry within this difference (muB),
# where a project sets geometry.symmetry_moment_tolerance_muB (`mechanet init` writes this value). A
# starting value, not a fitted one: well above the last decimals in which the moments of
# equivalent atoms of a converged run differ, well below the difference between two magnetic
# states of an atom.
DEFAULT_MOMENT_TOLERANCE_MUB = 0.05


def _number(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool)


def moment_difference(first, second):
    """How far two starting moments are apart: |first - second|, the largest component for two
    vectors of one length. None when they cannot be subtracted (one is missing, or not a number)."""
    if _number(first) and _number(second):
        return abs(float(first) - float(second))
    vectors = all(isinstance(x, (list, tuple)) for x in (first, second))
    if vectors and len(first) == len(second) and all(_number(x) for x in (*first, *second)):
        return max((abs(float(a) - float(b)) for a, b in zip(first, second)), default=0.0)
    return None


def same_moment(first, second, tol):
    """True for two starting moments that count as the same: identical, or no further apart
    than ``tol``."""
    if first == second:
        return True
    gap = moment_difference(first, second)
    return gap is not None and gap <= tol + 1e-9  # 0.63 - 0.58 is 0.05 and a rounding error


def moment_value(value):
    """A starting moment as MAGMOM is written from it: a number given as text ("0.6") is that
    number. Anything else is returned as it is."""
    if isinstance(value, str):
        try:
            return float(value)
        except ValueError:
            return value
    return value


def starting_moments(ids, symbols, vasp):
    """Per atom, the moment it starts with, from the ``vasp`` block of a configuration: the value
    vasp.magmom_by_id gives it, else that of its element in vasp.magmom_by_element, else
    vasp.magmom_default (None when none of these gives one). MAGMOM is written by the same rule."""
    vasp = vasp or {}
    by_id = vasp.get("magmom_by_id") or {}
    by_element, default = vasp.get("magmom_by_element") or {}, vasp.get("magmom_default")
    return [moment_value(by_id.get(atom, by_element.get(symbol, default))) for atom, symbol in zip(ids, symbols)]


def images_that_differ(permutation, values, tol):
    """None when every atom and its image under ``permutation`` start the same within ``tol``
    (:func:`same_moment`); else how they differ, as :func:`lattice_translations` reports it: the
    number of atoms ("atoms_that_differ"), the pair that differs most ("pair", two indices) and,
    for numbers, "largest_difference"."""
    differ = [i for i, j in enumerate(permutation) if not same_moment(values[i], values[j], tol)]
    return _value_difference(values, permutation, differ) if differ else None


def largest_moment_difference(permutation, values):
    """The largest difference between the starting moment of an atom and that of its image
    under ``permutation`` (0.0 when no two differ)."""
    gaps = (moment_difference(values[i], values[j]) for i, j in enumerate(permutation))
    return max((gap for gap in gaps if gap), default=0.0)


def _generated(generators, size, allowed):
    """(every permutation that products of ``generators`` give, the identity included; None), or
    (None, the product) at the first product that is not in ``allowed``."""
    identity = tuple(range(size))
    group, queue = {identity}, [identity]
    while queue:
        current = queue.pop()
        for step in generators:
            product = tuple(step[i] for i in current)  # first `current`, then `step`
            if product in group:
                continue
            if product not in allowed:
                return None, product
            group.add(product)
            queue.append(product)
    return group, None


def operations_that_close(permutations, values, tol):
    """Which symmetry operations are used together when starting moments no further apart than
    ``tol`` count as the same.

    ``permutations``: per operation, the atom that each atom is mapped onto. ``values``: the
    starting moment of each atom. An operation passes when every atom and its image start the
    same (:func:`same_moment`). Passing alone does not make a set that can be used: "no further
    apart than" is not transitive, so two operations can pass while the one they combine into
    does not (two steps of 0.03 muB are 0.06), and intermediates merged by translations that
    are not a closed set are merged into one that is itself merged into a third, which nothing
    computes. So the operations are taken in their order, and one is used when every operation
    that it and those already used combine into is among ``permutations`` and passes as well.
    In the set that results, an atom and every atom that the used operations take it to,
    directly or through several of them, start within ``tol`` of each other. Only atoms that an
    operation relates are compared: what an unrelated atom starts with changes nothing.

    Returns (used, dropped): the indices of the operations used, and for each of the others

    * {"reason": "values", ...} for one that does not pass (:func:`images_that_differ`);
    * {"reason": "closure", "product": permutation} for one that passes and combines with the
      used ones into the operation "product", which does not pass ("with": its index among
      ``permutations``) or is not among ``permutations`` (no "with").
    """
    permutations = [tuple(int(j) for j in permutation) for permutation in permutations]
    size = len(values)
    identity = tuple(range(size))
    dropped, index = {}, {}
    for k, permutation in enumerate(permutations):
        index.setdefault(permutation, k)
        problem = images_that_differ(permutation, values, tol)
        if problem:
            dropped[k] = {"reason": "values", **problem}
    passing = {identity} | {permutation for k, permutation in enumerate(permutations) if k not in dropped}
    generators, group = [], {identity}
    for k, permutation in enumerate(permutations):
        if k in dropped or permutation in group:
            continue
        trial, stray = _generated([*generators, permutation], size, passing)
        if trial is None:
            dropped[k] = {"reason": "closure", "product": stray, **({"with": index[stray]} if stray in index else {})}
            continue
        generators.append(permutation)
        group = trial
    return [k for k, permutation in enumerate(permutations) if permutation in group], dropped


def lattice_translations(structure, masks=(), atom_values=None, tol=DEFAULT_SYMMETRY_TOLERANCE_A, not_used=None):
    """Approximate pure lattice translations mapping the structure (and masks) onto itself.

    A trial shift from one pair of atoms of the least common element gives the atom
    permutation; the translation is then the least-squares shift over all atoms.
    Returns [{"fractional", "permutation", "max_residual_A", "rms_residual_A"}].

    ``not_used``: a list that receives the shifts which are not returned although they map the
    atoms onto each other, or nearly do, each with the same keys and "reason" (NOT_USED_REASONS):

    * ``tolerance``: an atom lies further than ``tol`` from its image (and none further than
      NEAR_TRANSLATION_A), with "atoms_beyond_tolerance";
    * ``regions``: an atom and its image differ in one of the ``masks`` (one is fixed, the other
      movable, say), with "atoms_that_differ";
    * ``values``: an atom and its image differ in ``atom_values`` (two starting moments), with
      "atoms_that_differ", the pair that differs most ("pair", two atom indices) and, for
      numbers, "largest_difference".

    The translations returned are the same with and without the list.
    """
    symbols = structure.symbols
    counts = Counter(symbols)
    ref = min(counts, key=lambda s: (counts[s], s))
    ref_atoms = [i for i, s in enumerate(symbols) if s == ref]
    inv = np.linalg.inv(structure.cell)
    frac = structure.positions @ inv
    by_element = {s: [i for i, x in enumerate(symbols) if x == s] for s in counts}
    # The trial shift carries one atom's own deviation, so an atom of a translation can lie up to
    # twice the tolerance from its image before the least-squares shift. A wider first look
    # (only when the near misses are asked for) finds the same translations and the near ones.
    reach = 2.0 * tol if not_used is None else max(2.0 * tol, 2.0 * NEAR_TRANSLATION_A)
    found = []
    for j in ref_atoms[1:]:
        shift = frac[j] - frac[ref_atoms[0]]
        shift -= np.rint(shift)
        perm, ok = [], True
        for i, sym in enumerate(symbols):
            candidates = by_element[sym]
            d = frac[candidates] - (frac[i] + shift)
            d -= np.rint(d)
            lengths = np.linalg.norm(d @ structure.cell, axis=1)
            k = int(np.argmin(lengths))
            if lengths[k] > reach:
                ok = False
                break
            perm.append(candidates[k])
        if not ok or len(set(perm)) != len(perm):
            continue
        delta = frac[perm] - frac - shift
        delta -= np.rint(delta)
        shift = shift + delta.mean(axis=0)
        residual = frac[perm] - frac - shift
        residual -= np.rint(residual)
        lengths = np.linalg.norm(residual @ structure.cell, axis=1)
        record = {
            "fractional": shift.tolist(),
            "permutation": perm,
            "max_residual_A": float(lengths.max()),
            "rms_residual_A": float(np.sqrt(np.mean(lengths**2))),
        }
        if float(lengths.max()) > tol:
            if not_used is not None and float(lengths.max()) <= NEAR_TRANSLATION_A:
                not_used.append({**record, "reason": "tolerance", "atoms_beyond_tolerance": int((lengths > tol).sum())})
            continue
        differ = [
            i
            for i in range(len(perm))
            if any(not np.array_equal(np.asarray(m)[i], np.asarray(m)[perm[i]]) for m in masks)
        ]
        if differ:
            if not_used is not None:
                not_used.append({**record, "reason": "regions", "atoms_that_differ": len(differ)})
            continue
        if atom_values is not None:
            differ = [i for i in range(len(perm)) if atom_values[i] != atom_values[perm[i]]]
            if differ:
                if not_used is not None:
                    not_used.append({**record, "reason": "values", **_value_difference(atom_values, perm, differ)})
                continue
        found.append(record)
    return found


def closed_translations(translations, others=()):
    """Of the lattice translations found for a structure, those that are used together: a closed
    set, in which any two combine into one of the set.

    Two translations can each keep every atom within the tolerance while the one they combine
    into does not: the deviations add up. Used together, the two would merge an intermediate
    into one that is itself merged into a third, which nothing computes. So the translations are
    taken in the order in which they were found, and one is used when everything it combines
    into with those already used is among ``translations`` (:func:`operations_that_close`). A
    structure whose translations are a closed set already, which is the rule, keeps them all.

    Returns (used, left_out). ``used``: the translations that are used, in their order.
    ``left_out``: the others, each a copy with "reason": "closure" and, when the shift it would
    combine into is one of ``translations`` or of ``others`` (shifts that were found and are not
    used, as the ``not_used`` list of :func:`lattice_translations` holds them), "combines_into":
    the fractional shift of that one.
    """
    translations = list(translations)
    if not translations:
        return [], []
    size = len(translations[0]["permutation"])
    chosen, dropped = operations_that_close([t["permutation"] for t in translations], [None] * size, 0.0)
    known = {tuple(t["permutation"]): t["fractional"] for t in (*others, *translations)}
    used, left_out = [], []
    for k, translation in enumerate(translations):
        if k not in dropped:
            used.append(translation)
            continue
        entry = {**translation, "reason": "closure"}
        into = known.get(tuple(dropped[k]["product"]))
        if into is not None:
            entry["combines_into"] = list(into)
        left_out.append(entry)
    assert len(used) == len(chosen)
    return used, left_out


def tolerance_that_uses(residual_A):
    """The distance (A, three decimals, rounded up) above which a tolerance takes a shift whose
    atoms lie up to ``residual_A`` from their images."""
    import math

    return math.ceil(round(residual_A * 1000.0, 6)) / 1000.0


def closure_hint(unused, not_used):
    """For a translation left out of the closed set (``unused``, an entry of the ``not_used``
    list): which distance tolerance lets the shift it would combine into fit, when that shift
    misses the tolerance. An empty text otherwise."""
    into = tuple(unused.get("combines_into") or ())
    for other in not_used:
        if other["reason"] == "tolerance" and tuple(other["fractional"]) == into:
            return (
                " (the one it combines into fits with a geometry.symmetry_tolerance_A above "
                f"{tolerance_that_uses(other['max_residual_A']):.3f} A)"
            )
    return ""


def closure_text(combines_into=None):
    """One clause on why a translation that fits by itself is left out of the closed set, for
    `inspect` and `generate` (``combines_into``: the fractional shift it would combine into,
    when that is a shift that was found)."""
    if combines_into is None:
        what = "a shift that is no lattice translation of the atoms"
    else:
        what = f"the one by {', '.join(f'{x + 0.0:g}' for x in combines_into)} of the cell vectors, which is not used"
    return (
        f"with the translations that are used it combines into {what} "
        "(translations are used as a set in which any two combine into one of the set)"
    )


def _value_difference(values, perm, differ):
    """How the per-atom values of a shift's atoms and their images differ: the number of atoms,
    the pair that differs most and, where both are numbers, by how much."""

    def gap(i):
        a, b = values[i], values[perm[i]]
        numeric = all(isinstance(x, (int, float)) and not isinstance(x, bool) for x in (a, b))
        return abs(float(a) - float(b)) if numeric else None

    gaps = {i: gap(i) for i in differ}
    numeric = {i: g for i, g in gaps.items() if g is not None}
    worst = max(numeric, key=numeric.get) if numeric else differ[0]
    out = {"atoms_that_differ": len(differ), "pair": [int(worst), int(perm[worst])]}
    if numeric:
        out["largest_difference"] = float(numeric[worst])
    return out


def spglib_available():
    """True when spglib can be imported (rotations and mirrors are found with it)."""
    try:
        import spglib  # noqa: F401
    except ImportError:
        return False
    return True


def describe_operation(rotation, normal):
    """'turned by 120°', 'mirrored' or 'shifted' for a Cartesian operation that keeps the surface normal."""
    if np.linalg.det(rotation) < 0:
        return "mirrored"
    if np.allclose(rotation, np.eye(3)):
        return "shifted"
    normal = np.asarray(normal, dtype=float) / np.linalg.norm(normal)
    trial = np.eye(3)[int(np.argmin(np.abs(normal)))]
    u = trial - (trial @ normal) * normal
    u /= np.linalg.norm(u)
    v = rotation @ u
    angle = np.degrees(np.arctan2(normal @ np.cross(u, v), u @ v)) % 360
    return f"turned by {angle:.0f}°"


def _dataset(structure, types, symprec):
    """spglib's symmetry dataset, atoms told apart by the integer ``types``; None when spglib fails."""
    try:
        import spglib
    except ImportError:  # pragma: no cover
        return None
    import warnings

    frac = structure.positions @ np.linalg.inv(structure.cell)
    try:
        with warnings.catch_warnings():  # spglib 2.x warns about its legacy error handling
            warnings.simplefilter("ignore", DeprecationWarning)
            return spglib.get_symmetry_dataset((structure.cell, frac, np.asarray(types)), symprec=symprec)
    except Exception:  # noqa: BLE001 - spglib raises on degenerate input in some versions
        return None


def surface_operations(structure, normal, fixed=None, symprec=0.01):
    """Number of spglib operations that keep the surface normal and the fixed/movable mask.

    Diagnostic only (reported by the inspector); returns None when spglib fails.
    """
    from ase.data import atomic_numbers

    numbers = np.array([atomic_numbers[s] for s in structure.symbols])
    if fixed is not None:
        numbers = numbers + 200 * np.asarray(fixed, dtype=int)
    dataset = _dataset(structure, numbers, symprec)
    if dataset is None:
        return None
    lattice = structure.cell.T  # columns are lattice vectors
    inverse = np.linalg.inv(lattice)
    kept = 0
    for rotation in dataset.rotations:
        cartesian = lattice @ rotation @ inverse
        if np.allclose(cartesian @ normal, normal, atol=1e-3):
            kept += 1
    return {
        "symprec_A": symprec,
        "operations_total": int(len(dataset.rotations)),
        "operations_keeping_surface": kept,
        "spacegroup": dataset.international,
    }


def surface_images(structure, normal, labels=None, symprec=DEFAULT_SYMMETRY_TOLERANCE_A):
    """Cartesian operations ``x -> R @ x + t`` that map the slab onto itself and keep its outward normal.

    Atoms are told apart by element and, when given, by ``labels`` (one hashable per atom, such as
    whether it is fixed and its initial magnetic moment), so no operation exchanges a fixed atom
    with a movable one or a spin-up metal with a spin-down one. The identity comes first; it is
    the only operation when spglib fails. Two relaxed structures related by one of these are the
    same minimum seen from another place or angle (``mechanet prescreen`` merges them).
    """
    import json

    identity = (np.eye(3), np.zeros(3))
    # JSON text, so that a label may hold lists (a non-collinear MAGMOM, say)
    keys = [
        json.dumps([symbol, None if labels is None else labels[i]], sort_keys=True, default=str)
        for i, symbol in enumerate(structure.symbols)
    ]
    kinds = {key: k + 1 for k, key in enumerate(dict.fromkeys(keys))}
    dataset = _dataset(structure, [kinds[key] for key in keys], symprec)
    if dataset is None:
        return [identity]
    lattice = structure.cell.T  # columns are lattice vectors
    inverse = np.linalg.inv(lattice)
    normal = np.asarray(normal, dtype=float) / np.linalg.norm(normal)
    images = [identity]
    for rotation, translation in zip(dataset.rotations, dataset.translations):
        cartesian = lattice @ rotation @ inverse
        if not np.allclose(cartesian @ normal, normal, atol=1e-3):
            continue
        if np.array_equal(rotation, np.eye(3, dtype=int)) and np.allclose(translation - np.rint(translation), 0):
            continue
        images.append((cartesian, lattice @ translation))
    return images


def operation_permutation(structure, rotation, shift, reach):
    """The atom that each atom lands on under ``x -> rotation @ x + shift``: the nearest atom of
    its element (minimum image). None when an atom lands further than ``reach`` (A) from every
    atom of its element, or two atoms land on one."""
    inverse = np.linalg.inv(structure.cell)
    frac = structure.positions @ inverse
    moved = (structure.positions @ np.asarray(rotation, dtype=float).T + np.asarray(shift, dtype=float)) @ inverse
    by_element = {}
    for i, symbol in enumerate(structure.symbols):
        by_element.setdefault(symbol, []).append(i)
    permutation = []
    for i, symbol in enumerate(structure.symbols):
        candidates = by_element[symbol]
        d = frac[candidates] - moved[i]
        d -= np.rint(d)
        lengths = np.linalg.norm(d @ structure.cell, axis=1)
        k = int(np.argmin(lengths))
        if lengths[k] > reach:
            return None
        permutation.append(candidates[k])
    return permutation if len(set(permutation)) == len(permutation) else None


def surface_images_within(structure, normal, labels, moments, tol, symprec=DEFAULT_SYMMETRY_TOLERANCE_A):
    """:func:`surface_images` for starting moments that count as the same within ``tol`` (muB).

    ``labels`` tell the atoms apart without their moments (the regions); ``moments`` holds the
    starting moment of each atom. Of the operations found, those are returned that
    :func:`operations_that_close` uses: a closed set in which every atom and its images start
    within ``tol`` of each other. The identity comes first. An operation whose atom-by-atom
    mapping cannot be read from the positions is left out."""
    images = surface_images(structure, normal, labels, symprec=symprec)
    rest = images[1:]
    reach = max(4.0 * symprec, 0.1)
    permutations = [operation_permutation(structure, rotation, shift, reach) for rotation, shift in rest]
    mapped = [k for k, permutation in enumerate(permutations) if permutation is not None]
    used, _ = operations_that_close([permutations[k] for k in mapped], moments, tol)
    return [images[0], *(rest[mapped[k]] for k in used)]
