"""Connectivity of relaxed structures: which bonds changed, and which intermediate a structure became.

Bonds are judged by distance with hysteresis (:data:`DEFAULT_HYSTERESIS`; elements that other
adsorbates bring use multiples of the covalent radii). :func:`topology_check` compares a
relaxed structure with its start; when bonds changed, :func:`classify_microstate` reads the
occupancy of every reactive site from the atoms and the structure is assigned to the
intermediate with that occupancy, kept for its own (another tautomer, another binding mode),
reported as released, or left for review. When atoms changed places, so that the names of the
atoms no longer say which site each one holds, the sites are read once more with each given to
the atom that sits on it (:func:`_names_by_position`). The bonds between the metals and the atoms
of the slab outside the frequency region are compared with the start too, apart from the sites:
a structure in which one changed is left for review (``topology.follow_slab``). A molecule the
campaign's reaction declares (``Reaction.free_molecules``) is read as formed while it still rests
on the surface (:func:`formed_molecules`), and the surface a molecule leaves behind is named, also
when the adsorbate left by itself. Where a verdict rests on one number (a distance between the two limits
of its bond, a molecule that nearly counts as free) :func:`doubt_lines` says so. Used by
``collect``, ``review``, ``select`` and ``prescreen``. Part of :mod:`mechanet.analysis`
once, which still exports every name.
"""

from __future__ import annotations

import json
import re
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from . import elements
from .adsorbates import CORE_ELEMENTS, binds_through_hydrogen, extra_elements, tree_key
from .fileio import _load, read_json
from .plugins import default_registry
from .reactions import SPECIES, free_molecule_tests
from .structure import distance_matrix, minimum_image, read_poscar
from .tautomers import background_protons, normalized_owners, pair_hydrogens, pair_side, tautomer_record
from .vasp import STAGE_FINAL, STAGE_REFINE, STAGE_STATIC

DEFAULT_HYSTERESIS = {
    "O-H": (1.20, 1.35),
    "O-O": (1.75, 1.95),
    "M-O": (2.20, 2.50),
    "O-Cl": (1.95, 2.25),
    "M-Cl": (2.60, 2.95),
}
BOND_CUTOFF = {"O-H": 1.25, "O-O": 1.85, "M-O": 2.35, "O-Cl": 2.05, "M-Cl": 2.75}


# Bonds of the elements other adsorbates bring (C, N, ...): lower hysteresis edge, initial-bond
# cutoff and upper edge as multiples of the covalent radii; a metal counts with a typical radius.
GENERIC_BOND_EDGES = (1.15, 1.25, 1.35)

TYPICAL_METAL_RADIUS_A = 1.40
# Two H atoms, watched when an adsorbate binds through H: molecular hydrogen below the lower edge
# (0.74 A when free, up to about 1.0 A on a metal), two separate H beyond the upper one; the
# "elongated" pairs in between are reported as ambiguous. Lower edge, initial bond, upper edge.
HYDROGEN_PAIR_EDGES = (1.00, 1.15, 1.30)
# A molecule that lies beyond the metal distance of the free molecule is said to nearly count as
# free when no bond of it is longer than the declared limit by more than this fraction (O2 with
# its 1.26 A: up to 1.32 A; the bond of a peroxo is not "nearly" that of O2). Messages only.
NEARLY_FREE_BOND_FRACTION = 0.05
_NATIVE_ID = re.compile(r"a\d{4}$")

_CONTEXT_CACHE = {}


def _metals(config, symbols):
    roles = elements.roles_for(symbols, (config or {}).get("slab", {}).get("roles"))
    return {e for e, r in roles.items() if r == "metal"}


def _pair_type(a, b, metals, extra=frozenset(), metal_h=False):
    """Bond kind of two elements: O-H, O-O, O-Cl, M-O, M-Cl, or, for the ``extra`` elements that
    registered adsorbates bring (C, N, ...), M-X and X-Y (sorted, e.g. C-O, C-H). ``metal_h``:
    an adsorbate binds through H (*H of hydrogen evolution), so M-H and H-H are kinds too.
    None: not watched."""
    pair = {a, b}
    if pair == {"O", "H"}:
        return "O-H"
    if pair == {"O"}:
        return "O-O"
    if pair == {"O", "Cl"}:
        return "O-Cl"
    if "O" in pair and pair & metals:
        return "M-O"
    if "Cl" in pair and pair & metals:
        return "M-Cl"
    if metal_h and "H" in pair and pair & metals:
        return "M-H"
    if metal_h and pair == {"H"}:
        return "H-H"
    if not pair & extra:
        return None
    if pair & metals:
        ligands = pair - metals
        return f"M-{next(iter(ligands))}" if ligands else None
    if not pair <= extra | CORE_ELEMENTS:
        return None
    return "-".join(sorted((a, b)))


def _limits(kind, hysteresis):
    """(lower hysteresis edge, initial-bond cutoff, upper edge) of a bond kind, in A."""
    if kind in hysteresis:
        lower, upper = hysteresis[kind]
        return lower, BOND_CUTOFF.get(kind, 0.5 * (lower + upper)), upper
    if kind == "H-H":
        return HYDROGEN_PAIR_EDGES
    total = sum(TYPICAL_METAL_RADIUS_A if e == "M" else elements.covalent_radius(e) for e in kind.split("-"))
    return tuple(scale * total for scale in GENERIC_BOND_EDGES)


def _final_geometry(state_dir, geometry):
    """The structure to judge: a stage's (or the latest) geometry of the state, or a file given as a Path."""
    if isinstance(geometry, Path):
        return geometry if geometry.is_file() else None
    candidates = {
        "latest": [(STAGE_STATIC, "POSCAR"), (STAGE_REFINE, "CONTCAR"), (STAGE_FINAL, "CONTCAR")],
        STAGE_FINAL: [(STAGE_FINAL, "CONTCAR")],
        STAGE_REFINE: [(STAGE_REFINE, "CONTCAR")],
        STAGE_STATIC: [(STAGE_STATIC, "POSCAR")],
    }[geometry]
    for stage, name in candidates:
        path = Path(state_dir) / stage / name
        if path.exists():
            return path
    return None


def _shared_protons(state_dir, ids, symbols, d_initial, shared_max, meta=None, initial=None):
    """Native low-barrier protons of the seed that are still at their seed position.

    {H index: {O index, O index}}. A transfer of such a proton between two reactive sites that
    the intermediate leaves native gives the same intermediate in another tautomer (see
    :mod:`mechanet.tautomers`); protons the builder localized next to a changed site are not
    listed (they are part of the intermediate's chemistry).
    """
    meta = meta or {}
    variant = meta.get("variant") if isinstance(meta.get("variant"), dict) else {}
    repositioned = set(variant.get("repositioned_native_ids", []))
    index = {aid: k for k, aid in enumerate(ids)}
    campaign = Path(state_dir).resolve().parent.parent
    record = _load(campaign / "surface_analysis.json")
    seed_positions = {}
    seed_path = campaign / "inputs" / "seed.vasp"
    if initial is not None and seed_path.exists():
        try:
            seed = read_poscar(seed_path)
            seed_positions = dict(zip(seed.ids, seed.positions))
        except (OSError, ValueError, IndexError):
            seed_positions = {}

    def at_seed_position(h):
        if ids[h] in repositioned:
            return False
        if initial is None or ids[h] not in seed_positions:
            return True
        return float(np.linalg.norm(minimum_image(initial.positions[h] - seed_positions[ids[h]], initial.cell))) <= 0.15

    shared = {}
    if record.get("shared_protons") is not None:
        for item in record["shared_protons"]:
            h, donor, acceptor = item.get("H"), item.get("donor"), item.get("acceptor")
            if h in index and donor in index and acceptor in index and at_seed_position(index[h]):
                shared[index[h]] = {index[donor], index[acceptor]}
        return shared
    oxygen = [i for i, s in enumerate(symbols) if s == "O" and _NATIVE_ID.match(ids[i])]
    for i, s in enumerate(symbols):
        if s == "H" and _NATIVE_ID.match(ids[i]) and at_seed_position(i):
            partners = [j for j in oxygen if d_initial[i, j] <= shared_max]
            if len(partners) >= 2:
                shared[i] = set(partners)
    return shared


def _occupancy_key(changes, coupling):
    return json.dumps(
        {"occupancy": {k: changes[k] for k in sorted(changes)}, "coupling": sorted(coupling) if coupling else None},
        sort_keys=True,
    )


def _campaign_context(campaign):
    """Nodes of a campaign's network, plus reactive sites and an occupancy lookup.

    Returns None without network.json. Without sites.json ``native`` is None and no
    automatic microstate reassignment is attempted, but explicit review assignments are
    still validated against the network.
    """
    campaign = Path(campaign)
    network_path, sites_path = campaign / "network.json", campaign / "sites.json"
    if not network_path.is_file():
        return None
    key = (
        str(campaign.resolve()),
        network_path.stat().st_mtime_ns,
        sites_path.stat().st_mtime_ns if sites_path.is_file() else None,
    )
    if key in _CONTEXT_CACHE:
        return _CONTEXT_CACHE[key]
    network = json.loads(network_path.read_text())
    nodes = {node["id"]: node for node in network.get("nodes", [])}
    native, lookup = None, {}
    site_neighbors, site_elements, site_positions = None, {}, {}
    if sites_path.is_file():
        sites = read_json(sites_path)["sites"]
        native = {site["id"]: site["native"] for site in sites}
        for node in nodes.values():
            changes = {k: v for k, v in (node.get("occupancy") or {}).items() if native.get(k) != v}
            lookup[_occupancy_key(changes, node.get("coupling"))] = node["id"]
        # The metals listed for each site with their distances in the slab file, the element of
        # its atom and where it lies, for reading a site by the atom that sits on it
        # (:func:`_site_metals`; None unless every site lists a metal).
        site_neighbors = {}
        for site in sites:
            near = {m["id"]: m.get("distance_A") for m in site.get("metal_neighbors") or [] if m.get("id")}
            if not near and site.get("metal_id"):
                near = {site["metal_id"]: None}
            site_neighbors[site["id"]] = near
            site_elements[site["id"]] = site.get("element")
            if site.get("position_A") is not None:
                site_positions[site["id"]] = [float(x) for x in site["position_A"]]
        if not all(site_neighbors.values()):
            site_neighbors = None
    context = {
        "native": native,
        "nodes": nodes,
        "lookup": lookup,
        "site_neighbors": site_neighbors,
        "site_elements": site_elements,
        "site_positions": site_positions,
    }
    _CONTEXT_CACHE.clear()
    _CONTEXT_CACHE[key] = context
    return context


def _representative_node(context, node_id):
    node = context["nodes"].get(node_id) or {}
    return node.get("computed_by") or node_id


def _signatures(registry):
    return {ads.signature: ads.name for ads in registry.adsorbates.values() if ads.proximal}


def classify_microstate(
    structure,
    ids,
    distances,
    context,
    hysteresis,
    initial_distances=None,
    registry=None,
    tautomers=None,
    moved=None,
    tautomer_start=None,
):
    """Reactive-site occupancy of a relaxed structure.

    Every H must sit on exactly one O (closest O below the lower O-H hysteresis edge and no
    second O that close); every O-O and O-Cl contact must be clearly bonded or clearly not.
    A site atom with one bonded non-site heavy atom is an OO/OOH/OCl-type group; otherwise
    its element and H count give O/OH/H2O/Cl. Two bonded site atoms form a coupled pair when
    both adsorbates allow it (``Adsorbate.couples``: two O for the OER, two *CO through C).
    Protons on framework oxygens must be unchanged relative to the initial structure.
    ``tautomers`` ({h: (seed_o, partner_o)}, see :mod:`mechanet.tautomers`) are background
    shared protons: when the H around their two oxygens are in the transferred or centred
    arrangement (counted, not by label), they are read as in the seed, and ``h`` is appended
    to ``moved``. This needs ``initial_distances``. ``tautomer_start`` ({h: the result of
    ``tautomers.pair_hydrogens`` for the start}) gives the arrangement a pair started in when the
    structure passed here cannot show it: a structure read without the atoms of a molecule has
    lost the oxygens that held some of its H in the start.

    Elements that registered adsorbates bring beyond O, H and Cl (C, N, ...) take part like O:
    they can hold H and bond to other heavy atoms (with bond lengths from covalent radii), and a
    site whose atoms form a larger tree is matched against the template adsorbates by the
    canonical tree rooted at the site atom (``Adsorbate.graph_key``).
    Returns (changes, coupling, reason), or (None, None, reason) outside the site model.
    """
    registry = registry or default_registry()
    signatures = _signatures(registry)
    graph_shapes = any(key[0] == "graph" for key in signatures)
    extra = extra_elements(registry.adsorbates.values())
    symbols = structure.symbols
    index = {aid: k for k, aid in enumerate(ids)}
    lo_oh, hi_oh = hysteresis["O-H"]
    heavy = [i for i, s in enumerate(symbols) if s in ("O", "Cl") or s in extra]
    oxygen = [i for i, s in enumerate(symbols) if s == "O"]
    hosts = [i for i, s in enumerate(symbols) if s == "O" or s in extra]  # atoms that can hold an H
    hydrogen = [i for i, s in enumerate(symbols) if s == "H"]

    def h_kind(i):
        return _pair_type(symbols[i], "H", set(), extra)

    def h_edges(i):
        return (lo_oh, hi_oh) if symbols[i] == "O" else _limits(h_kind(i), hysteresis)[0::2]

    handled = {}
    if tautomers and initial_distances is not None:
        for h, (seed, partner) in tautomers.items():
            if tautomer_start is not None and h in tautomer_start:
                start = tautomer_start[h]
            else:
                start = pair_hydrogens(seed, partner, hydrogen, oxygen, initial_distances, lo_oh, hi_oh)
            end = pair_hydrogens(seed, partner, hydrogen, oxygen, distances, lo_oh, hi_oh)
            if pair_side(start, end) in ("partner", "centred"):
                for o, members in normalized_owners(seed, partner, start, end, distances).items():
                    handled.update({x: o for x in members})
                if moved is not None:
                    moved.append(h)
    hosts_text = "oxygen" if not extra else "atom of " + ", ".join(sorted({"O", *extra}))
    # The H of a site that binds through H (*H on a metal) sits on no O: topology_check judges its
    # metal contacts. On an O (or another host) it has left the site model.
    site_h = {index[s] for s in context["native"] if s in index and symbols[index[s]] == "H"}
    owner = {}
    for h in hydrogen:
        if h in handled:
            owner.setdefault(handled[h], []).append(h)
            continue
        near = sorted((float(distances[h, x]), x) for x in hosts)
        bonded = [(d, x) for d, x in near if d < h_edges(x)[0]]
        if not bonded:
            if near and near[0][0] <= h_edges(near[0][1])[1]:
                return (
                    None,
                    None,
                    (
                        f"{ids[h]} lies {near[0][0]:.2f} A from {ids[near[0][1]]}, inside the "
                        f"{h_kind(near[0][1])} hysteresis band"
                    ),
                )
            if h in site_h:
                continue
            return None, None, f"{ids[h]} is not bonded to any {hosts_text}"
        if h in site_h:
            return None, None, f"{ids[h]}, the H of a site, is bonded to {ids[bonded[0][1]]}"
        if len(bonded) > 1:
            return None, None, f"{ids[h]} is bonded to two {'oxygens' if not extra else 'atoms'}"
        owner.setdefault(bonded[0][1], []).append(h)
    # The H of a site with another H at bonding distance is molecular hydrogen, not *H.
    lo_hh, _, hi_hh = _limits("H-H", hysteresis)
    for h in sorted(site_h):
        for other in hydrogen:
            d = float(distances[h, other])
            if other == h or d > hi_hh:
                continue
            if d < lo_hh:
                return None, None, f"{ids[h]}, the H of a site, is bonded to {ids[other]}: molecular hydrogen"
            return None, None, f"H-H distance {ids[h]}-{ids[other]} = {d:.2f} A is inside the hysteresis band"
    partners = {o: [] for o in heavy}
    for a_pos, a in enumerate(heavy):
        for b in heavy[a_pos + 1 :]:
            kind = _pair_type(symbols[a], symbols[b], set(), extra)
            if kind is None or kind.startswith("M-"):
                continue
            lo, _, hi = _limits(kind, hysteresis)
            d = float(distances[a, b])
            if d < lo:
                partners[a].append(b)
                partners[b].append(a)
            elif d <= hi:
                return None, None, f"{kind} distance {ids[a]}-{ids[b]} = {d:.2f} A is inside the hysteresis band"
    sites = set(context["native"])
    site_index = {index[s]: s for s in sites if s in index}
    occupancy, coupling, claimed = {}, [], set()

    def fragment(root, skip=()):
        """(canonical tree, heavy atoms) of the new atoms bonded to a site atom, or (None, set()) when
        they reach another site or the framework, or close a ring. ``skip``: the atom of the site
        this one is coupled to, which is not part of its adsorbate."""
        atoms = set()

        def walk(atom, parent):
            children = []
            for p in partners.get(atom, []):
                if p == parent or (atom == root and p in skip):
                    continue
                if p in atoms or p == root or p in site_index or _NATIVE_ID.match(ids[p]):
                    raise LookupError
                atoms.add(p)
                children.append(walk(p, atom))
            return tree_key(symbols[atom], children + ["H"] * len(owner.get(atom, [])))

        try:
            return walk(root, None), atoms
        except LookupError:
            return None, set()

    def initial_partners(a):
        found = set()
        for b in heavy:
            kind = None if b == a else _pair_type(symbols[a], symbols[b], set(), extra)
            if kind is not None and not kind.startswith("M-"):
                if float(initial_distances[a, b]) <= _limits(kind, hysteresis)[1]:
                    found.add(b)
        return found

    for s in sorted(sites):
        if s not in index:
            occupancy[s] = "empty"
            continue
        o = index[s]
        h_count = len(owner.get(o, []))
        site_partners = [p for p in partners.get(o, []) if p in site_index]
        other = [p for p in partners.get(o, []) if p not in site_index]
        # A distal atom bonded to the site atom alone: the fixed shapes (OO, OOH, OCl, ...).
        distal, distal_h, simple = None, 0, True
        if other:
            d = other[0]
            if len(other) > 1 or _NATIVE_ID.match(ids[d]) or len(partners[d]) != 1:
                simple = False
            else:
                distal, distal_h = symbols[d], len(owner.get(d, []))
        status = signatures.get((symbols[o], distal, h_count, distal_h)) if simple else None
        if status is not None and distal:
            claimed.add(other[0])
        if status is None and graph_shapes:  # a larger tree: the template adsorbates
            key, atoms = fragment(o, site_partners)
            status = signatures.get(("graph", key)) if key else None
            if status is not None:
                claimed |= atoms
        if site_partners:
            # Bonded to the atom of another site: a coupled pair when it is one bond between two
            # adsorbates that allow it (Adsorbate.couples): two O for the OER, two *CO through C.
            if len(site_partners) > 1 or status is None or not registry.adsorbates[status].couples:
                pair = "O-O" if not extra else "-".join(sorted((symbols[o], symbols[site_partners[0]])))
                return None, None, f"{s} is part of an {pair} arrangement outside the site model"
            coupling.append(s)
        if status is None:
            if not simple:
                return None, None, f"{s} is bonded to a heavy-atom pattern outside the site model"
            return (
                None,
                None,
                (
                    f"{s} holds {symbols[o]}"
                    + (f"-{distal}" if distal else "")
                    + f" with {h_count}+{distal_h} H, which matches no registered adsorbate"
                ),
            )
        occupancy[s] = status
    if len(coupling) not in (0, 2):
        return None, None, "inconsistent site-site O-O coupling" if not extra else "inconsistent coupling between sites"
    for o in heavy:
        if o in site_index or o in claimed:
            continue
        if not _NATIVE_ID.match(ids[o]):
            return None, None, f"adsorbate atom {ids[o]} is not bonded to a reactive site (released or migrated)"
        if partners.get(o):
            if symbols[o] in ("O", "Cl") and any(symbols[p] in ("O", "Cl") for p in partners[o]):
                return None, None, f"framework atom {ids[o]} forms an O-O/O-Cl bond"
            # a framework of the other elements (the C of a carbon support) keeps its own bonds
            if initial_distances is not None and set(partners[o]) != initial_partners(o):
                return None, None, f"framework atom {ids[o]} changed its bonds"
    if initial_distances is not None:
        hydrogen = [h for h, sym in enumerate(symbols) if sym == "H"]
        for o in hosts:
            if o in site_index or o in claimed:
                continue
            cutoff = BOND_CUTOFF["O-H"] if symbols[o] == "O" else _limits(h_kind(o), hysteresis)[1]
            before = sum(1 for h in hydrogen if initial_distances[h, o] <= cutoff)
            if before != len(owner.get(o, [])):
                what = "oxygen" if symbols[o] == "O" else "atom"
                return None, None, f"the proton count on framework {what} {ids[o]} changed"
    changes = {s: v for s, v in occupancy.items() if v != context["native"][s]}
    return changes, (sorted(coupling) or None), None


FRAGMENT_NAMES = {
    (("O", 2),): "O₂",
    (("H", 1), ("O", 2)): "OOH",
    (("H", 2), ("O", 1)): "H₂O",
    (("H", 1), ("O", 1)): "OH",
    (("H", 2), ("O", 2)): "H₂O₂",
    (("O", 1),): "O",
    (("Cl", 2),): "Cl₂",
    (("Cl", 1), ("O", 1)): "ClO",
    (("Cl", 1), ("H", 1), ("O", 1)): "HOCl",
    (("Cl", 1), ("H", 1)): "HCl",
    (("H", 3), ("N", 1)): "NH₃",
}
# Bonds within a released molecule: the lower hysteresis edges where they exist.
_FRAGMENT_BONDS = {"H-H": 0.90, "Cl-H": 1.45, "Cl-Cl": 2.30}
_SUBSCRIPT = str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉")


def fragment_formula(symbols):
    """'O₂', 'OOH', 'H₂O', ... for a released molecule; a Hill formula otherwise."""
    counts = {}
    for symbol in symbols:
        counts[symbol] = counts.get(symbol, 0) + 1
    key = tuple(sorted(counts.items()))
    if key in FRAGMENT_NAMES:
        return FRAGMENT_NAMES[key]
    if "C" in counts:
        order = ["C"] + (["H"] if "H" in counts else []) + sorted(e for e in counts if e not in ("C", "H"))
    else:
        order = sorted(counts, key=lambda e: (e != "H", e))
    return "".join(e + (str(counts[e]).translate(_SUBSCRIPT) if counts[e] > 1 else "") for e in order)


def _named(atom_id, ids, symbols):
    """'Fe a0003': an atom by element and ID."""
    return f"{symbols[ids.index(atom_id)]} {atom_id}" if atom_id in ids else str(atom_id)


def _release_kind(released, lost_metal, new_metal, occupancy, coupling, native, symbol_of, heavy=("O", "Cl")):
    """How the intermediate's adsorbate left the surface, when that is all that changed at the metals.

    Every released molecule must hold a heavy atom (O or Cl, or an element another adsorbate
    brings) of a site the intermediate changes (or one it added: an H it added does not make a
    spectator water its own); a molecule of H alone (H or H2, from the *H of hydrogen evolution)
    must consist of such sites' own atoms only, so an H2 that took the H of another ligand along
    is not the intermediate's own. Every lost metal contact must belong to such a molecule, and
    no new contact formed: a spectator ligand that left, or one that moved to another metal,
    still needs review (None).

    Returns ("own", []) when the adsorbate left by itself, or ("with_surface_atom", atoms) when a
    molecule also holds heavy atoms of the slab that the intermediate did not change: the O of
    the lattice or of a site it left native, as in O2 made of an adsorbed O and a lattice O. The
    surface is then another one, a possible intermediate of a lattice route.
    """
    if not released or new_metal:
        return None, []
    own = {s for s, v in (occupancy or {}).items() if (native or {}).get(s) != v} | set(coupling or ())

    def owned(atoms):
        if atoms and all(symbol_of.get(a) == "H" for a in atoms):
            return all(a in own for a in atoms)
        return any(symbol_of.get(a) in heavy and (a in own or not _NATIVE_ID.match(a)) for a in atoms)

    if not all(owned(item["atoms"]) for item in released):
        return None, []
    gone = {a for item in released for a in item["atoms"]}
    if not all(gone.intersection(pair) for pair in lost_metal):
        return None, []
    taken = sorted(a for a in gone if symbol_of.get(a) in heavy and _NATIVE_ID.match(a) and a not in own)
    return ("with_surface_atom", taken) if taken else ("own", [])


def _own_release(released, lost_metal, new_metal, occupancy, coupling, native, symbol_of, heavy=("O", "Cl")):
    """True when the intermediate's own adsorbate left the surface by itself (see :func:`_release_kind`)."""
    return _release_kind(released, lost_metal, new_metal, occupancy, coupling, native, symbol_of, heavy)[0] == "own"


def _occupancy_delta(changes, context, registry):
    """Atoms the site changes add to (or take from) the native surface, per element."""
    delta = {"O": 0, "H": 0}
    for site, status in changes.items():
        new = registry.adsorbate(status).composition
        old = registry.adsorbate(context["native"][site]).composition
        for element in set(new) | set(old):
            delta[element] = delta.get(element, 0) + new.get(element, 0) - old.get(element, 0)
    return {k: v for k, v in delta.items() if k in ("O", "H") or v}


def _surface_left(symbols, ids, d_final, d_initial, released, context, hysteresis, registry, tautomers=None):
    """The surface a release leaves behind, as an occupancy of the sites.

    The relaxed structure is read again without the released molecules: a site whose atom left
    is empty, one whose ligand lost an H is what remains. Atoms of the slab that are not part of
    a site (a lattice O that was not declared as one) cannot be written that way; the record
    then says so. Returns {"occupancy_changes", "coupling", "delta_atoms", "node_id",
    "matched_node_id"} (the node of the campaign with that occupancy, or None), or
    {"occupancy_changes": None, "reason"}.

    ``tautomers`` ({h: (seed_o, partner_o)}, the background shared protons of the intermediate the
    structure was built for): when the surface read as it stands is no intermediate of the
    campaign, it is read once more with those protons on their seed oxygens, as the structure
    itself is (:func:`topology_check`), and ``tautomer_moved`` names the ones that moved.

    The relaxed structure still holds the released molecule and cannot give that surface's
    energy; ``mechanet review --discover`` writes a start for it (``discovered._left_behind_start``).
    """
    sites = set(context["native"])
    index = {aid: k for k, aid in enumerate(ids)}
    gone = [a for item in released for a in item["atoms"] if a in index]
    cutoff_oh = BOND_CUTOFF["O-H"]

    def of_a_site(atom):
        if atom in sites:
            return True
        if symbols[index[atom]] != "H":
            return False  # the H of a site's own ligand goes with the site
        return any(s in index and d_initial[index[atom], index[s]] <= cutoff_oh for s in sites)

    outside = sorted(a for a in gone if _NATIVE_ID.match(a) and not of_a_site(a))
    if outside:
        named = ", ".join(f"{symbols[index[a]]} {a}" for a in outside)
        verb = "is not part of a reactive site" if len(outside) == 1 else "are not part of a reactive site"
        return {
            "occupancy_changes": None,
            "node_id": None,
            "reason": f"{named} {verb}: declare it as a site to follow this route",
        }
    keep = [k for k, aid in enumerate(ids) if aid not in set(gone)]
    rest = SimpleNamespace(symbols=[symbols[k] for k in keep])
    rest_ids = [ids[k] for k in keep]
    sub = np.ix_(keep, keep)
    changes, coupling, reason = classify_microstate(
        rest, rest_ids, d_final[sub], context, hysteresis, d_initial[sub], registry
    )
    moved_ids = None
    if tautomers and (changes is None or context["lookup"].get(_occupancy_key(changes, coupling)) is None):
        position = {k: n for n, k in enumerate(keep)}
        # How each pair started is read from the whole start: without the molecule's atoms an H
        # that the molecule held there would be bonded to nothing.
        lo_oh, hi_oh = hysteresis["O-H"]
        every_h = [i for i, s in enumerate(symbols) if s == "H"]
        every_o = [i for i, s in enumerate(symbols) if s == "O"]
        local, starts = {}, {}
        for h, (seed, partner) in tautomers.items():
            if not {h, seed, partner} <= set(position):
                continue
            start = pair_hydrogens(seed, partner, every_h, every_o, d_initial, lo_oh, hi_oh)
            if start is not None:
                local[position[h]] = (position[seed], position[partner])
                starts[position[h]] = start
        moved = []
        alt_changes, alt_coupling, alt_reason = classify_microstate(
            rest,
            rest_ids,
            d_final[sub],
            context,
            hysteresis,
            d_initial[sub],
            registry,
            tautomers=local,
            moved=moved,
            tautomer_start=starts,
        )
        # as for the structure itself: the reading holds only if the protons stay background for it
        pair_sites = {rest_ids[o] for h in moved for o in local[h]}
        if moved and alt_changes is not None and not pair_sites & (set(alt_changes) | set(alt_coupling or ())):
            changes, coupling, reason = alt_changes, alt_coupling, alt_reason
            moved_ids = sorted(rest_ids[h] for h in moved)
    if changes is None:
        return {"occupancy_changes": None, "node_id": None, "reason": reason}
    target = context["lookup"].get(_occupancy_key(changes, coupling))
    record = {
        "occupancy_changes": changes,
        "coupling": coupling,
        "delta_atoms": _occupancy_delta(changes, context, registry),
        "node_id": _representative_node(context, target) if target else None,
        "matched_node_id": target,
    }
    if moved_ids:
        record["tautomer_moved"] = moved_ids
    return record


def released_text(released, ids, symbols):
    """'O₂ (O a0065, O d_a0065) left Fe a0003' for every released molecule (its heavy atoms named)."""
    parts = []
    for item in released:
        atoms = [a for a in item["atoms"] if a in ids]
        heavy = [a for a in atoms if symbols[ids.index(a)] != "H"] or atoms  # H or H2: its own atoms
        metals = ", ".join(_named(m, ids, symbols) for m in item["from"])
        parts.append(f"{item['formula']} ({', '.join(_named(a, ids, symbols) for a in heavy)}) left {metals}")
    return "; ".join(parts)


def _molecule_bond_limit(a, b, hysteresis, extra=frozenset(), metal_h=False):
    """Two atoms of a detached molecule, of elements ``a`` and ``b``, are bonded below this distance
    (A): the lower hysteresis edge of their bond kind; None for a pair that never counts as bonded.
    H-H is the H-H row of the bond limits (:data:`HYDROGEN_PAIR_EDGES`) when an adsorbate binds
    through H (``metal_h``)."""
    kind = _pair_type(a, b, set(), extra) or "-".join(sorted((a, b)))
    if kind in hysteresis:
        return hysteresis[kind][0]
    if metal_h and kind == "H-H":
        return HYDROGEN_PAIR_EDGES[0]
    if kind in _FRAGMENT_BONDS:
        return _FRAGMENT_BONDS[kind]
    return _limits(kind, hysteresis)[0] if set(kind.split("-")) & extra else None


def _molecule(start, light, symbols, distances, hysteresis, extra=frozenset(), metal_h=False):
    """The atoms bonded to atom ``start`` through the ``light`` atoms of a relaxed structure: the
    molecule it belongs to. One search for every molecule, whatever it is made of (O2, H2O, H2,
    CO, ...): :func:`released_fragments` asks whether it has left the metal, and
    :func:`formed_molecules` whether it is a declared molecule that has formed."""
    group, stack = {start}, [start]
    while stack:
        i = stack.pop()
        for j in light:
            if j in group:
                continue
            limit = _molecule_bond_limit(symbols[i], symbols[j], hysteresis, extra, metal_h)
            if limit is not None and float(distances[i, j]) < limit:
                group.add(j)
                stack.append(j)
    return group


def released_fragments(ids, symbols, distances, metals, lost_metal, hysteresis, extra=frozenset(), metal_h=False):
    """Molecules that left the metal during the relaxation: no bound minimum from this start.

    From every ligand that lost its contact with an active metal, the molecule is the set of
    O, H and Cl atoms (and atoms of the ``extra`` elements other adsorbates bring, C or N) bonded
    to it in the relaxed structure (below the lower hysteresis edges); it is released when none
    of its heavy atoms lies within the upper M-O, M-Cl (M-X) edge of any metal atom. With
    ``metal_h`` (an adsorbate binds through H) a molecule of H alone, H or H2, is judged by its
    H atoms and the M-H edge, and two H count as H2 below the H-H edge of the checks. Returns
    [{"formula", "atoms", "from"}], ``from`` being the metals it lost contact with.
    """
    if not lost_metal:
        return []
    index = {aid: k for k, aid in enumerate(ids)}
    light = [i for i, s in enumerate(symbols) if s in ("O", "H", "Cl") or s in extra]
    metal_atoms = [i for i, s in enumerate(symbols) if s in metals]
    reach = {"O": hysteresis["M-O"][1], "Cl": hysteresis.get("M-Cl", DEFAULT_HYSTERESIS["M-Cl"])[1]}
    reach.update({e: _limits(f"M-{e}", hysteresis)[2] for e in extra})
    if metal_h:
        reach["H"] = _limits("M-H", hysteresis)[2]
    lost_from = {}
    for pair in lost_metal:
        a, b = (index.get(x) for x in pair[:2])
        if a is None or b is None:
            continue
        ligand, metal = (b, a) if symbols[a] in metals else (a, b)
        lost_from.setdefault(ligand, set()).add(ids[metal])
    out, seen = [], set()
    for start in sorted(lost_from):
        if start in seen:
            continue
        group = _molecule(start, light, symbols, distances, hysteresis, extra, metal_h)
        seen |= group
        probes = [i for i in group if symbols[i] != "H"]
        if not probes and metal_h:
            probes = sorted(group)  # H or H2: still bound when an H is within the M-H edge of a metal
        if any(
            float(distances[i, m]) <= reach.get(symbols[i], hysteresis["M-O"][1]) for i in probes for m in metal_atoms
        ):
            continue
        atoms = sorted(group, key=lambda i: (symbols[i] == "H", ids[i]))
        out.append(
            {
                "formula": fragment_formula([symbols[i] for i in atoms]),
                "atoms": [ids[i] for i in atoms],
                "from": sorted(set().union(*(lost_from.get(i, set()) for i in group))),
            }
        )
    return out


def _free_tests(config, registry):
    """The free-molecule tests that apply to a campaign: those its reaction declares
    (``Reaction.free_molecules``), as ``topology.free_molecules`` of the project changes them.
    {} when nothing is declared: no molecule is then read as formed while it rests on the surface."""
    config = config or {}
    try:
        reaction = registry.reaction(config.get("reaction", "oer"))
    except ValueError:
        return {}
    return free_molecule_tests(reaction, (config.get("topology") or {}).get("free_molecules"))


def _declared_candidates(ids, symbols, distances, metals, active, tests, hysteresis, extra=frozenset(), metal_h=False):
    """Whole molecules of declared reservoir species in a relaxed structure, each with the numbers
    it is judged by, whether it passes its test or not.

    A candidate is a molecule as :func:`released_fragments` finds it (atoms bonded below the lower
    hysteresis edges) that holds a frequency-active atom (``active``), has exactly the atoms of a
    species of ``tests`` and is whole: no other atom lies within the upper edge of a bond to it.
    Yields {"species", "members", "bonds", "bonds_free", "nearest"}: ``members`` the atom indices
    (heavy atoms first), ``bonds`` every bond with its length, the declared limit and the margin
    left to it, ``bonds_free`` whether no bond is longer than its limit, ``nearest`` the atom
    closest to its limit of distance from a metal, with the distance, the limit and the margin
    (not rounded; None without a metal).
    """
    wanted = {}
    for name in sorted(tests):
        composition = tuple(sorted((element, int(count)) for element, count in SPECIES[name].composition if count))
        wanted.setdefault(composition, name)
    elements_wanted = {element for composition in wanted for element, _count in composition}
    extra = frozenset(extra) | frozenset(e for e in elements_wanted if e not in CORE_ELEMENTS)
    light = [i for i, s in enumerate(symbols) if s in ("O", "H", "Cl") or s in extra]
    metal_atoms = [i for i, s in enumerate(symbols) if s in metals]
    seen = set()
    for start in sorted(i for i in active if symbols[i] in elements_wanted and symbols[i] not in metals):
        if start in seen:
            continue
        group = _molecule(start, light, symbols, distances, hysteresis, extra, metal_h)
        seen |= group
        counts = {}
        for i in group:
            counts[symbols[i]] = counts.get(symbols[i], 0) + 1
        name = wanted.get(tuple(sorted(counts.items())))
        if name is None:
            continue
        # whole: nothing else is bonded to it, or stands inside the hysteresis band of a bond to it
        attached = False
        for i in group:
            for j in light:
                if j in group:
                    continue
                kind = _pair_type(symbols[i], symbols[j], set(), extra) or "-".join(sorted((symbols[i], symbols[j])))
                if float(distances[i, j]) <= _limits(kind, hysteresis)[2]:
                    attached = True
                    break
            if attached:
                break
        if attached:
            continue
        test = tests[name]
        members = sorted(group, key=lambda i: (symbols[i] == "H", ids[i]))
        bonds, free = [], True
        for position, i in enumerate(members):
            for j in members[position + 1 :]:
                bonded_below = _molecule_bond_limit(symbols[i], symbols[j], hysteresis, extra, metal_h)
                length = float(distances[i, j])
                if bonded_below is None or length >= bonded_below:
                    continue
                kind = _pair_type(symbols[i], symbols[j], set(), extra) or "-".join(sorted((symbols[i], symbols[j])))
                longest = test.bond_limit(symbols[i], symbols[j])
                if longest is not None and length > longest:
                    free = False
                bonds.append(
                    {
                        "pair": sorted((ids[i], ids[j])),
                        "kind": kind,
                        "length_A": round(length, 4),
                        "limit_A": longest,
                        "margin_A": None if longest is None else round(longest - length, 4),
                    }
                )
        nearest = None
        for i in members:
            limit = test.metal_limit(symbols[i])
            if limit is None:
                limit = float(_limits(f"M-{symbols[i]}", hysteresis)[0])
            for m in metal_atoms:
                margin = float(distances[i, m]) - limit
                if nearest is None or margin < nearest["margin_A"]:
                    nearest = {
                        "atom": ids[i],
                        "metal": ids[m],
                        "distance_A": float(distances[i, m]),
                        "limit_A": limit,
                        "margin_A": margin,
                    }
        yield {"species": name, "members": members, "bonds": bonds, "bonds_free": free, "nearest": nearest}


def _candidate_record(candidate, ids, symbols):
    """A candidate of :func:`_declared_candidates` as it is recorded: atoms by ID, numbers rounded."""
    nearest = candidate["nearest"]
    if nearest is not None:
        nearest = {k: round(v, 4) if isinstance(v, float) else v for k, v in nearest.items()}
    members = candidate["members"]
    return {
        "species": candidate["species"],
        "formula": fragment_formula([symbols[i] for i in members]),
        "atoms": [ids[i] for i in members],
        "bonds": candidate["bonds"],
        "nearest_metal": nearest,
    }


def formed_molecules(
    ids, symbols, distances, metals, active, tests, hysteresis, extra=frozenset(), metal_h=False, released=()
):
    """Molecules of declared reservoir species that have formed in a relaxed structure.

    ``tests`` maps a reservoir species to its :class:`mechanet.reactions.FreeMolecule`. A
    candidate is a molecule as :func:`released_fragments` finds it (atoms bonded below the lower
    hysteresis edges) that holds a frequency-active atom (``active``), has exactly the atoms of
    such a species and is whole: no other atom lies within the upper edge of a bond to it. It is
    the free molecule when every bond in it is at most the test's ``max_bond_A`` and none of its
    atoms is closer to a metal than the test's distance (by default the lower edge of the
    metal-ligand bond of its element, below which the checks call an atom bonded to the metal).
    A molecule of H alone is judged like any other, by its own atoms.

    Returns [{"species", "formula", "atoms", "bonds", "nearest_metal", "released"}]. ``bonds``
    lists every bond with its length, the limit and the margin left to it (None without a declared
    limit); ``nearest_metal`` the atom closest to its limit, with distance, limit and margin;
    ``released`` is True when the molecule is also one of ``released`` (beyond the upper edge),
    False when it rests on the surface between the two edges.
    """
    if not tests:
        return []
    gone = [set(item["atoms"]) for item in released]
    out = []
    for candidate in _declared_candidates(ids, symbols, distances, metals, active, tests, hysteresis, extra, metal_h):
        nearest = candidate["nearest"]
        if not candidate["bonds_free"] or (nearest is not None and nearest["margin_A"] < 0):
            continue
        record = _candidate_record(candidate, ids, symbols)
        record["released"] = any(set(record["atoms"]) == item for item in gone)
        out.append(record)
    return out


def nearly_free_molecules(
    ids, symbols, distances, metals, active, tests, hysteresis, extra=frozenset(), metal_h=False, released=()
):
    """Molecules of declared species that fail one of the two tests of :func:`formed_molecules`
    while passing the other: the verdict on the structure then rests on a single number.

    Two cases, told apart by ``held_by``:

    * ``"metal_distance"``: every bond is that of the free molecule, and only the distance to a
      metal makes it a ligand, by less than the distance between the lower edge of that
      metal-ligand bond and the cutoff the checks use for a bond in a start (0.15 A for a
      metal-oxygen bond). A little farther out the same unit would count as formed.
    * ``"bond_length"``: no atom of it is closer to a metal than the free molecule may be, and
      only a bond longer than the declared limit keeps it from counting as formed, by at most
      :data:`NEARLY_FREE_BOND_FRACTION` of that limit (a longer bond is that of another species).
      A molecule that has left (one of ``released``) is not listed: the release is the verdict there.

    Returns [{"species", "formula", "atoms", "bonds", "nearest_metal", "held_by"}], with the
    numbers of :func:`formed_molecules`. Nothing is decided by this list; ``mechanet review`` prints it.
    """
    if not tests:
        return []
    gone = [set(item["atoms"]) for item in released]
    out = []
    for candidate in _declared_candidates(ids, symbols, distances, metals, active, tests, hysteresis, extra, metal_h):
        nearest = candidate["nearest"]
        if nearest is None:
            continue
        if candidate["bonds_free"]:
            if nearest["margin_A"] >= 0:
                continue  # it has formed
            lower, cutoff, _upper = _limits(f"M-{symbols[ids.index(nearest['atom'])]}", hysteresis)
            if -nearest["margin_A"] >= cutoff - lower:
                continue  # clearly a ligand
            held_by = "metal_distance"
        elif nearest["margin_A"] < 0:
            continue  # bonded to a metal, and not the free molecule by its bonds either
        else:
            # a bond well beyond the limit is the bond of another species (a peroxo next to
            # molecular oxygen), not a molecule that nearly counts as free
            too_long = [bond for bond in candidate["bonds"] if bond["limit_A"] is not None and bond["margin_A"] < 0]
            if any(-bond["margin_A"] > NEARLY_FREE_BOND_FRACTION * bond["limit_A"] for bond in too_long):
                continue
            held_by = "bond_length"
        record = _candidate_record(candidate, ids, symbols)
        if any(set(record["atoms"]) == item for item in gone):
            continue
        record["held_by"] = held_by
        out.append(record)
    return out


def nearly_free_lines(molecules, ids, symbols):
    """Sentences for the molecules of :func:`nearly_free_molecules`: what each is counted as, and
    the numbers that decide it with the margin each leaves to its limit."""
    lines = []
    for molecule in molecules:
        atoms = [a for a in molecule["atoms"] if a in ids]
        heavy = [a for a in atoms if symbols[ids.index(a)] != "H"] or atoms
        named = ", ".join(_named(a, ids, symbols) for a in heavy)
        nearest = molecule["nearest_metal"]
        metal = f"nearest metal {_named(nearest['metal'], ids, symbols)} at " + _margin_text(
            nearest["distance_A"], nearest["limit_A"], nearest["margin_A"], nearest["margin_A"] < 0
        )
        bonds = []
        for bond in molecule.get("bonds") or []:
            kind = bond["kind"].replace("-", "–")
            if bond.get("limit_A") is None:
                bonds.append(f"{kind} {bond['length_A']:.3f} A")
            else:
                bonds.append(
                    f"{kind} "
                    + _margin_text(bond["length_A"], bond["limit_A"], bond["margin_A"], bond["margin_A"] >= 0)
                )
        if molecule["held_by"] == "metal_distance":
            lines.append(
                f"{molecule['formula']} ({named}) is counted as bound by its distance to a metal alone: {metal}"
                + ("; " + "; ".join(bonds) if bonds else "")
                + ". A little farther from the metal it would count as formed"
            )
        else:
            lines.append(
                f"{molecule['formula']} ({named}) is not counted as formed by the length of a bond alone: "
                + "; ".join(bonds)
                + f"; {metal}"
            )
    return lines


def doubt_lines(topology, ids, symbols):
    """Sentences for what the checks decided on a narrow margin in a relaxed structure.

    ``topology`` is a :func:`topology_check` result. Listed are the distances that lie between
    the two limits of their bond (``threshold_ambiguities``: the structure keeps there what its
    start had, bonded or not; an entry marked ``slab`` is a bond between a metal and an atom of
    the slab outside the frequency region, recorded only when it ends on the other side of the
    cutoff than it began) and the molecules of declared species that nearly count as free
    (``nearly_free``, :func:`nearly_free_molecules`). None of them changes the verdict; they say
    where it rests on a number. [] for a structure without such a case.
    """
    topology = topology or {}
    bands = topology.get("hysteresis_A") or {}
    # a molecule that has formed is said with its own numbers (formed_lines): not once more here
    formed = {a for molecule in topology.get("formed") or [] for a in molecule.get("atoms") or []}
    lines = []
    for item in topology.get("threshold_ambiguities") or []:
        pair = [str(x) for x in (item.get("pair") or [])[:2]]
        if len(pair) != 2 or item.get("distance_A") is None or formed.intersection(pair):
            continue
        band = item.get("band_A") or bands.get(item.get("type"))
        # a bond between a metal and an atom of the slab outside the frequency region (topology.follow_slab)
        text = "in the slab, " if item.get("slab") else ""
        text += f"{_named(pair[0], ids, symbols)}–{_named(pair[1], ids, symbols)} is {float(item['distance_A']):.2f} A"
        if band:
            text += f", between the two limits of {_bond_text(item.get('type'))} ({band[0]:.2f} and {band[1]:.2f} A)"
        else:
            text += ", between the two limits of its bond"
        if "bonded_in_start" in item:
            counted = "bonded" if item["bonded_in_start"] else "not bonded"
            text += f": counted as {counted}, as in the start ({float(item['initial_A']):.2f} A there)"
        else:
            text += ": counted as in the start"
        lines.append(text)
    return lines + nearly_free_lines(topology.get("nearly_free") or [], ids, symbols)


def _bond_text(kind):
    """'a metal–O bond', 'an O–H bond': a bond kind of the checks in words."""
    kind = str(kind or "bond")
    if kind.startswith("M-"):
        return f"a metal–{kind[2:]} bond"
    article = "an" if kind[:1] in "AEFHILMNORSX" else "a"
    return f"{article} {kind.replace('-', '–')} bond"


def gone_molecules(topology):
    """The molecules a relaxed structure no longer holds as ligands: those that left the metal
    (``released``) and those that formed and rest on the surface (``formed``), each once."""
    topology = topology or {}
    released = list(topology.get("released") or [])
    seen = [set(item.get("atoms") or ()) for item in released]
    return released + [m for m in topology.get("formed") or [] if set(m.get("atoms") or ()) not in seen]


def _site_of(atom_id, sites):
    """The reactive site an atom belongs to: the site atom itself, or an atom an adsorbate added
    there (``d_a0065``, ``o1_m0010``); None for any other atom."""
    if atom_id in sites:
        return atom_id
    tail = atom_id.split("_", 1)[1] if "_" in atom_id else None
    return tail if tail in sites else None


def _margin_text(value, limit, margin, inside):
    """'1.230 A, 0.030 A inside the limit of 1.26 A': a measured value and how far it is from its limit."""
    side = "inside" if inside else "beyond"
    return f"{value:.3f} A, {abs(margin):.3f} A {side} the limit of {limit:.2f} A"


def formed_lines(formed, ids, symbols):
    """Sentences for the molecules of ``formed`` (:func:`formed_molecules`, with the ``sites`` and
    ``from`` that :func:`topology_check` adds): what formed, where it is, and the numbers it was
    judged by with the margin each leaves to its limit."""
    lines = []
    for molecule in formed:
        atoms = [a for a in molecule["atoms"] if a in ids]
        heavy = [a for a in atoms if symbols[ids.index(a)] != "H"] or atoms
        named = ", ".join(_named(a, ids, symbols) for a in heavy)
        if molecule.get("released"):
            metals = " and ".join(_named(m, ids, symbols) for m in molecule.get("from") or [])
            where = f"has formed and left {metals}" if metals else "has formed and left the surface"
        else:
            where = "has formed and rests on the surface"
        numbers = []
        for bond in molecule.get("bonds") or []:
            kind = bond["kind"].replace("-", "–")
            if bond.get("limit_A") is None:
                numbers.append(f"{kind} {bond['length_A']:.3f} A")
            else:
                numbers.append(f"{kind} " + _margin_text(bond["length_A"], bond["limit_A"], bond["margin_A"], True))
        nearest = molecule.get("nearest_metal")
        if nearest:
            numbers.append(
                f"nearest metal {_named(nearest['metal'], ids, symbols)} at "
                + _margin_text(nearest["distance_A"], nearest["limit_A"], nearest["margin_A"], False)
            )
        lines.append(f"{molecule['formula']} ({named}) {where}" + (": " + "; ".join(numbers) if numbers else ""))
        sites = molecule.get("sites") or []
        if len(sites) == 2:
            lines.append(f"it is made of the atoms of two sites, {sites[0]} and {sites[1]}: a coupling")
    return lines


def _formed_microstate(
    microstate,
    molecules,
    gone_items,
    metal_changes,
    ids,
    symbols,
    d_final,
    d_initial,
    context,
    hysteresis=None,
    registry=None,
    own_sites=(),
    background=None,
):
    """The record of a structure in which a declared molecule has formed: status ``molecule_formed``.

    The structure gives the intermediate it was built for no energy: ``assigned_node_id`` is
    None. ``reason`` holds the molecules with the numbers they were judged by. With the sites of a
    campaign (``context``) the surface left behind is read from the structure without the
    molecules (:func:`_surface_left`) and recorded as ``surface_left``; when a bond to a metal
    changed that does not belong to a molecule, that surface is not written, since the occupancy
    of the sites would not say where its ligands are bound. ``taken_surface_atoms`` names heavy
    atoms of the slab in a molecule that the intermediate did not change (a lattice O in the O2).
    """
    symbol_of = dict(zip(ids, symbols))
    record = dict(
        microstate or {},
        status="molecule_formed",
        assigned_node_id=None,
        reason="; ".join(formed_lines(molecules, ids, symbols)) + ": no bound minimum from this start",
    )
    taken = sorted(
        a
        for molecule in molecules
        for a in molecule["atoms"]
        if symbol_of.get(a) != "H" and _NATIVE_ID.match(a) and a not in own_sites
    )
    if taken:
        record["taken_surface_atoms"] = taken
    if context is not None and context.get("native") is not None:
        gone = {a for item in gone_items for a in item["atoms"]}
        other = [pair for pair in metal_changes if not gone.intersection(pair[:2])]
        if other:
            named = "; ".join(f"{_named(a, ids, symbols)}–{_named(b, ids, symbols)}" for a, b in other)
            record["surface_left"] = {
                "occupancy_changes": None,
                "node_id": None,
                "reason": f"another bond to a metal changed as well ({named})",
            }
        else:
            record["surface_left"] = _surface_left(
                symbols, ids, d_final, d_initial, gone_items, context, hysteresis, registry, tautomers=background
            )
    return record


def _binding_mode_only(metal_changes, ids, symbols, distances, hysteresis):
    """True if every changed M-X contact belongs to an adsorbate (distal) O or Cl atom whose
    bonded site oxygen is attached to that same metal: an end-on/side-on change."""
    index = {aid: k for k, aid in enumerate(ids)}
    lo_oo = hysteresis["O-O"][0]
    upper_mo = hysteresis["M-O"][1]
    for a, b in metal_changes:
        o_id, m_id = (a, b) if symbols[index[a]] in ("O", "Cl") else (b, a)
        if _NATIVE_ID.match(o_id) or symbols[index[o_id]] not in ("O", "Cl"):
            return False
        o, m = index[o_id], index[m_id]
        anchors = [p for p, sym in enumerate(symbols) if sym == "O" and p != o and distances[o, p] < lo_oo]
        if not any(distances[p, m] <= upper_mo for p in anchors):
            return False
    return True


def _assign_microstate(meta, changes, coupling, reason, context, registry):
    """Map a relaxed occupancy onto the campaign's nodes."""
    original = meta.get("node_id")
    if changes is None:
        return {"status": "outside_site_model", "assigned_node_id": None, "reason": reason}
    delta = _occupancy_delta(changes, context, registry)
    record = {"occupancy_changes": changes, "coupling": coupling, "delta_atoms": delta}
    expected = meta.get("delta_atoms")
    if expected is not None and {k: int(v) for k, v in expected.items() if k in ("O", "H") or v} != delta:
        return dict(
            record,
            status="outside_site_model",
            assigned_node_id=None,
            reason="relaxed site occupancy does not account for every added or removed atom",
        )
    target = context["lookup"].get(_occupancy_key(changes, coupling))
    if target is None:
        return dict(
            record,
            status="unlisted_microstate",
            assigned_node_id=None,
            reason="relaxed occupancy matches no node of this campaign",
        )
    representative = _representative_node(context, target)
    own = {original, *meta.get("node_aliases", [])}
    own |= {_representative_node(context, n) for n in own if n}
    if target in own or representative in own:
        return dict(record, status="same_occupancy", assigned_node_id=original, matched_node_id=target)
    return dict(
        record,
        status="reassigned",
        assigned_node_id=representative,
        matched_node_id=target,
        via_symmetry_image=target if representative != target else None,
    )


# ---------------------------------------------------------------------------
# Reading a site by the atom that sits on it
# ---------------------------------------------------------------------------


def _site_metals(context, symbol_of, metals, hysteresis, extra, metal_h):
    """{site: the metals it is bonded to in the slab file}, for reading a site by position; or None.

    sites.json lists the metals near every site out to the distance the sites were found with,
    which for a large cation is longer than a bond of these checks (3.3 A for La-O against 2.35 A
    for a metal-oxygen bond in a start). A listed metal is one of the site when the slab file has
    it within the distance that counts as a bond in a start, as the reading by names counts the
    contacts of a start; the metal of an open metal site always is. None when the campaign has
    no such record, or when a site is left without a metal (a ligand farther from its metal than
    a bond in a start): nothing is read by position then. ``symbol_of``: element by atom name.
    """
    neighbors = context.get("site_neighbors")
    if not neighbors:
        return None
    elements_of = context.get("site_elements") or {}
    out = {}
    for site, near in neighbors.items():
        element = elements_of.get(site)
        kept = []
        for metal, distance in near.items():
            kind = None
            if element is not None and distance is not None and metal in symbol_of:
                kind = _pair_type(element, symbol_of[metal], metals, extra, metal_h)
            if kind is None or float(distance) <= _limits(kind, hysteresis)[1]:
                kept.append(metal)
        if not kept:
            return None
        out[site] = frozenset(kept)
    return out


# An atom that fits two free sites with the same metals (the two bridging O of a rutile row in a
# small cell) goes to the one it lies nearer to in the slab file, when it is nearer by this much.
POSITION_MARGIN_A = 0.5
# An atom of the slab that is no site lies on a free site when it is this near to where the slab
# file has that site (and is bonded to the metals of the site).
ON_A_SITE_A = 1.0
# Prefix of the name an atom gets when it has left its site and sits on no other.
LEFT_ITS_SITE = "x_"
# Prefix of the builder's name for the outer atom of an adsorbate (d_<site>: the second O of OO).
OUTER_ATOM = "d_"


def _names_by_position(
    structure, ids, distances, metals, context, hysteresis, registry, extra, metal_h, initial_distances=None
):
    """The names of the atoms when every reactive site is given to the atom that sits on it.

    The reading by names follows each atom: the atom called after a site is that site's atom
    wherever it went. Here a site is the place its metals define (``site_metals`` of the
    context, from :func:`_site_metals`). An atom fits a
    site when it is bonded to every metal of the site (below the lower edge) and to no other
    metal (none within the upper edge). A site is free when its atom is not in the structure,
    has moved off it (no metal of the site within the upper edge of their bond), or fits
    another free site instead; an atom that is off some of its metals and still within reach of
    others keeps its name and its site. A free site is given to the one atom that fits it, among the
    atoms that left their own site and the atoms adsorbates added, of the elements adsorbates
    bind through. An atom of the slab that is no site is never taken: the place it left would
    be a vacancy that no site describes. An atom that left its site and sits on no
    other is renamed ``x_<name>``: it is part of an adsorbate now, or lost, which the reading
    of the sites then decides. Where several sites are bound to the same metals (the two
    bridging O of a rutile row in a cell two units long), an atom is on the one whose position
    in the slab file it lies nearest to, for its own site as for a free one.

    Returns ({new name: old name}, names) or None: when no name changes, and when the atoms
    cannot be placed in one way only (two atoms fit one site; an atom lies between two sites
    with the same metals, not nearer to one by POSITION_MARGIN_A, or the slab file's positions
    of those sites are not known).
    """
    site_metals = context.get("site_metals")
    symbols = structure.symbols
    index = {aid: k for k, aid in enumerate(ids)}
    metal_atoms = [k for k, s in enumerate(symbols) if s in metals]
    if not site_metals or not metal_atoms:
        return None
    if not all(m in index for bound in site_metals.values() for m in bound):
        return None
    through = {a.proximal for a in registry.adsorbates.values() if a.proximal and a.proximal != "H"}
    cache = {}

    def reach(k):
        """(metals atom k is bonded to, metals within the upper edge of that bond), by name."""
        if k not in cache:
            kind = _pair_type(symbols[k], symbols[metal_atoms[0]], metals, extra, metal_h)
            if kind is None:
                cache[k] = (None, None)
            else:
                lower, _, upper = _limits(kind, hysteresis)
                cache[k] = (
                    frozenset(ids[m] for m in metal_atoms if distances[k, m] < lower),
                    frozenset(ids[m] for m in metal_atoms if distances[k, m] <= upper),
                )
        return cache[k]

    positions = context.get("site_positions") or {}
    with_metals = {}
    for site in sorted(site_metals):
        with_metals.setdefault(site_metals[site], []).append(site)

    def lies_on(k, sites):
        """The one of ``sites`` (all bound to the same metals) that atom k lies on; None when the
        positions of the slab file do not tell (the nearest is not nearer by POSITION_MARGIN_A)."""
        if len(sites) == 1:
            return sites[0]
        if not all(site in positions for site in sites):
            return None
        ranked = sorted(
            (
                float(
                    np.linalg.norm(minimum_image(structure.positions[k] - np.asarray(positions[site]), structure.cell))
                ),
                site,
            )
            for site in sites
        )
        return ranked[0][1] if ranked[1][0] - ranked[0][0] >= POSITION_MARGIN_A else None

    free, left, elsewhere = [], [], {}
    for site in sorted(site_metals):
        if site not in index:
            free.append(site)
            continue
        k = index[site]
        if symbols[k] not in through or reach(k)[1] is None:
            continue  # a site that binds through H: read by its name
        bonded, near = reach(k)
        if not (near & site_metals[site]):
            gone = True  # none of the metals of its site within reach
        elif site_metals[site] <= near:
            # Every metal of its site is within reach. Where another site is bound to the same
            # metals (two bridging O of a rutile row in a small cell), the atom is on its own
            # site only if it lies there.
            where = lies_on(k, with_metals[site_metals[site]])
            if where is None:
                return None
            gone = where != site
        else:
            # Off some of its metals and still on others (a lattice O on three metals that leans
            # towards a neighbour): it keeps its name, and the metal out of reach is then a
            # contact the sites do not account for.
            gone = False
        if gone:
            left.append(k)
            free.append(site)
        elif bonded == near != site_metals[site] and bonded in with_metals:
            elsewhere[site] = k  # within reach of its own metals, and clearly on those of another site
    # An atom that sits on the metals of another site has moved there when a site with those metals
    # is free. The sites of the other atoms that moved this way count as free: next to a lattice O
    # on the same metal, the adsorbed O that took the place of the lattice O is still near its own
    # metal, and the two have exchanged places. An atom whose other site is held stays where its
    # name says (a lattice O that leans onto one of its metals next to a terminal ligand).
    while elsewhere:
        open_sites = set(free) | set(elsewhere)
        held = [
            site
            for site, k in elsewhere.items()
            if not any(other != site and other in open_sites for other in with_metals[reach(k)[0]])
        ]
        if not held:
            break
        for site in held:
            del elsewhere[site]
    for site, k in sorted(elsewhere.items()):
        left.append(k)
        free.append(site)
    site_atoms = {index[site] for site in site_metals if site in index}
    # An atom of the slab that is no site and has come to sit on a free site: the site is not
    # empty, and the atom on it is not one the sites describe (a lattice O from below that moved
    # into a vacancy leaves a vacancy below). Nothing is decided. It is told by the metals it is
    # bonded to, which are those of the site and were others in the start, or by lying where the
    # slab file has the site; an atom that is bonded to the same metals as a site from the other
    # side, and stayed there, is no such atom.
    for k, aid in enumerate(ids):
        if k in site_atoms or symbols[k] not in through or not _NATIVE_ID.match(aid):
            continue
        bonded, near = reach(k)
        if bonded is None or bonded != near or not any(site in free for site in with_metals.get(bonded, ())):
            continue
        if initial_distances is not None:
            cutoff = _limits(_pair_type(symbols[k], symbols[metal_atoms[0]], metals, extra, metal_h), hysteresis)[1]
            if frozenset(ids[m] for m in metal_atoms if initial_distances[k, m] <= cutoff) != bonded:
                return None
        for site in with_metals[bonded]:
            if site in free and site in positions:
                away = minimum_image(structure.positions[k] - np.asarray(positions[site]), structure.cell)
                if float(np.linalg.norm(away)) < ON_A_SITE_A:
                    return None
    loose = left + [
        k for k, aid in enumerate(ids) if symbols[k] in through and k not in site_atoms and not _NATIVE_ID.match(aid)
    ]
    choice = {}
    for k in loose:
        bonded, near = reach(k)
        if bonded is None or bonded != near or bonded not in with_metals:
            continue  # a metal between the two edges, or the metals of no site: on no site
        where = lies_on(k, with_metals[bonded])
        if where is None:
            return None
        if where in free:
            choice.setdefault(where, []).append(k)
    if any(len(atoms) > 1 for atoms in choice.values()):
        return None
    names, renamed = list(ids), {}
    placed = set()
    for site, atoms in sorted(choice.items()):
        if ids[atoms[0]] != site:  # an atom that lies on its own site after all keeps its name
            names[atoms[0]] = site
            renamed[site] = ids[atoms[0]]
        placed.add(atoms[0])
    for k in left:
        if k not in placed:
            names[k] = LEFT_ITS_SITE + ids[k]
            renamed[names[k]] = ids[k]
    if not renamed or len(set(names)) != len(names):
        return None
    return renamed, names


def _contacts_by_position(
    names, ids, symbols, distances, metals, site_metals, active, hysteresis, extra, metal_h, initial_distances=None
):
    """Metal contacts the sites do not account for, with the atoms named by where they are.

    Returns (lost, new) as pairs of names: the atom of a site beyond the upper edge of the bond
    to a metal of that site, and an atom of the frequency region bonded (below the lower edge) to
    a metal that is not one of its site. They stand in for the lost and new contacts of the
    reading by names, which compares with the start structure: the start says nothing about
    atoms that have changed places. An atom of the slab that is no site (part of a frequency
    region wider than the sites) changed no place: it is held to the metals it was bonded to in
    the start (``initial_distances``), as in the reading by names.
    """
    metal_atoms = [k for k, s in enumerate(symbols) if s in metals]
    lost, new = [], []
    for k in sorted(active):
        if symbols[k] in metals or not metal_atoms:
            continue
        kind = _pair_type(symbols[k], symbols[metal_atoms[0]], metals, extra, metal_h)
        if kind is None:
            continue
        lower, cutoff, upper = _limits(kind, hysteresis)
        own = site_metals.get(names[k], frozenset())
        if initial_distances is not None and names[k] not in site_metals and _NATIVE_ID.match(names[k]):
            own = frozenset(ids[m] for m in metal_atoms if initial_distances[k, m] <= cutoff)
        for m in metal_atoms:
            d = float(distances[k, m])
            if ids[m] in own:
                if d > upper:
                    lost.append(tuple(sorted((names[k], ids[m]))))
            elif d < lower:
                new.append(tuple(sorted((names[k], ids[m]))))
    return lost, new


def _outer_names(renamed, names, ids, symbols, distances, sites, hysteresis, extra):
    """Give an atom that left its site for an adsorbate the name the builder gives that place.

    An atom called ``x_<name>`` that is bonded to the atom of one site and to no other heavy
    atom is the outer atom of that site's adsorbate (a lattice O that joined an adsorbed O). It
    is called ``d_<site>``, like the outer atom of every structure built with that adsorbate,
    so that what follows atoms by their names (the local moments of the spin checks) finds it
    there. Any other atom that left its site keeps ``x_``. ``names`` is changed in place; the
    new {new name: old name} is returned.
    """
    heavy = [k for k, s in enumerate(symbols) if s in ("O", "Cl") or s in extra]
    out = dict(renamed)
    for new, old in sorted(renamed.items()):
        if not new.startswith(LEFT_ITS_SITE):
            continue
        k = ids.index(old)
        partners = []
        for j in heavy:
            kind = None if j == k else _pair_type(symbols[k], symbols[j], set(), extra)
            if kind is not None and not kind.startswith("M-"):
                if float(distances[k, j]) < _limits(kind, hysteresis)[0]:
                    partners.append(j)
        if len(partners) != 1 or names[partners[0]] not in sites:
            continue
        outer = f"{OUTER_ATOM}{names[partners[0]]}"
        if outer not in names:
            names[k] = outer
            del out[new]
            out[outer] = old
    return out


# Microstate statuses of a structure whose adsorbate is gone as a molecule (no bound minimum).
GONE_STATUSES = ("adsorbate_released", "surface_atom_released", "molecule_formed")


def slab_lines(topology, ids, symbols):
    """'O a0017 is no longer bound to Ru a0044' for every bond between a metal and an atom of the
    slab outside the frequency region which a relaxation broke or made
    (``lost_slab_metal_contacts`` and ``new_slab_metal_contacts`` of a topology record, each pair
    with the metal first); [] where the slab kept its bonds."""
    topology = topology or {}
    lines = []
    for key, words in (
        ("lost_slab_metal_contacts", "is no longer bound to"),
        ("new_slab_metal_contacts", "is now bound to"),
    ):
        for metal, atom in sorted({tuple(p[:2]) for p in topology.get(key) or [] if len(p) >= 2}):
            lines.append(f"{_named(atom, ids, symbols)} {words} {_named(metal, ids, symbols)}")
    return lines


def names_as_read(ids, microstate):
    """The names of a structure's atoms as its sites were read.

    Its own names (state.json: ``atom_ids``), except in a structure that was read by where the
    atoms are (``read_by_position`` of its microstate, {new name: old name}): there the atom
    that sits on a site carries the name of that site, an atom that left its site to become
    the outer atom of an adsorbate is ``d_<site>`` as the builder names that place, and any
    other atom that left its site is ``x_<name>``. Whatever follows the atoms of a
    structure that counts for an intermediate by their names (local moments, shared protons, a
    relaxed structure taken as the surface of a campaign) uses these.
    """
    renamed = (microstate or {}).get("read_by_position") or {}
    new_name = {old: new for new, old in renamed.items()}
    return [new_name.get(aid, aid) for aid in ids]


def position_lines(microstate, ids, symbols):
    """'read by where the atoms are, not by their names: O d_m0038 sits on the site a0019' for a
    structure whose sites were read by position; [] for every other."""
    renamed = (microstate or {}).get("read_by_position") or {}
    if not renamed:
        return []
    parts = [
        f"{_named(old, ids, symbols)} sits on the site {new}"
        for new, old in sorted(renamed.items())
        if not new.startswith((LEFT_ITS_SITE, OUTER_ATOM))
    ]
    parts += [
        f"{_named(old, ids, symbols)} has left its site and is the outer atom on {new[len(OUTER_ATOM) :]}"
        for new, old in sorted(renamed.items())
        if new.startswith(OUTER_ATOM)
    ]
    parts += [
        f"{_named(old, ids, symbols)} has left its site"
        for new, old in sorted(renamed.items())
        if new.startswith(LEFT_ITS_SITE)
    ]
    return ["read by where the atoms are, not by their names: " + "; ".join(parts)]


def topology_check(state_dir, meta, config=None, geometry="latest", registry=None, use_review=True):
    """Distance-based connectivity of the relaxed structure versus the initial guess.

    Bonds use fixed cutoffs (O-H 1.25, O-O 1.85, O-Cl 2.05, active M-O 2.35, M-Cl 2.75 A)
    on the initial structure, with hysteresis on the final one: an initial bond is lost only
    beyond the upper edge, a new bond forms only below the lower edge of
    ``topology.hysteresis_A``; crossings inside the band are reported as soft changes. A
    relaxed structure whose site occupancy matches another node is assigned to that node.

    The bonds between the metals and the atoms of the sites and adsorbates (the frequency
    region) are the ``active`` contacts. The bonds between the metals and the other atoms of
    the slab are followed with the same limits and kept apart (``lost_slab_metal_contacts``,
    ``new_slab_metal_contacts``, each pair with the metal first, only in the record of a
    structure that has one): the sites do not describe such a change, so the structure waits
    for a decision (microstate ``slab_contacts_changed``, with what the sites read by
    themselves under ``sites_read``) unless a molecule left or formed, which is no bound
    minimum anyway; the surface that molecule leaves behind is then not named
    (``surface_left`` without an occupancy, what the sites gave under its ``sites_read``).
    ``topology.follow_slab: false`` switches that off.

    ``geometry`` names a stage ("latest", "02_final", ...) or is a Path to any structure with the
    state's atoms in its order (``mechanet prescreen`` passes a relaxation by an ML potential).
    ``use_review=False`` ignores the decisions of the state's review.json, which were made for
    its DFT result.
    """
    config = config or {}
    registry = registry or default_registry()
    extra = extra_elements(registry.adsorbates.values())
    metal_h = binds_through_hydrogen(registry.adsorbates.values())
    topo = config.get("topology", {})
    hysteresis = {k: tuple(v) for k, v in {**DEFAULT_HYSTERESIS, **topo.get("hysteresis_A", {})}.items()}
    shared_max = float(topo.get("shared_proton_max_OH_A", 1.6))
    # The switches of the check are true, false or absent. A campaign's config.json can be edited by
    # hand, and "false" in quotes would leave a switch on without a word.
    switches = {key: topo.get(key) for key in ("read_by_position", "follow_slab")}
    wrong = [key for key, value in switches.items() if value is not None and not isinstance(value, bool)]
    if wrong:
        return {
            "status": "classification_failed",
            "valid_for_assigned_node": False,
            "reason": "; ".join(f"topology.{key} must be true or false, not {switches[key]!r}" for key in wrong),
        }
    follow_slab = switches["follow_slab"] is not False
    final_path = _final_geometry(state_dir, geometry)
    if final_path is None:
        return {
            "status": "not_available",
            "valid_for_assigned_node": False,
            "reason": "No final geometry is available.",
            "geometry": str(geometry),
        }
    try:
        initial = read_poscar(Path(state_dir) / "POSCAR")
        final = read_poscar(final_path)
        ids = meta["atom_ids"]
        if initial.symbols != final.symbols or len(ids) != len(final):
            return {"status": "atom_mapping_mismatch", "valid_for_assigned_node": False}
        if not np.allclose(initial.cell, final.cell, atol=1e-7):
            return {
                "status": "cell_changed",
                "valid_for_assigned_node": False,
                "reason": "This campaign compares fixed-cell surface models.",
            }
        metals = _metals(config, initial.symbols)
        active = {i for i, flags in enumerate(meta["frequency_mobile"]) if any(flags)}
        d_initial, d_final = distance_matrix(initial), distance_matrix(final)
        symbols = initial.symbols
        shared = _shared_protons(state_dir, ids, symbols, d_initial, shared_max, meta, initial)
        lost, formed, soft, shifts = [], [], [], []
        lost_metal, new_metal = [], []
        slab_lost, slab_new = [], []
        ambiguous = []
        for i in range(len(symbols)):
            for j in range(i + 1, len(symbols)):
                kind = _pair_type(symbols[i], symbols[j], metals, extra, metal_h)
                if kind is None:
                    continue
                to_metal = kind.startswith("M-")
                if to_metal:
                    ligand_index = j if symbols[i] in metals else i
                    if ligand_index not in active:
                        # An atom outside the frequency region: unless the project names another
                        # region, every atom of the slab that is neither a site's nor an
                        # adsorbate's. Its bonds to the metals are followed with the same limits
                        # and kept apart from the others: a change of them is a change of the
                        # slab, which no site describes (an oxygen from below that moves up into
                        # a vacancy changes nothing else).
                        if follow_slab and symbols[ligand_index] != "H":
                            lower, cutoff, upper = _limits(kind, hysteresis)
                            metal_index = i if ligand_index == j else j
                            pair = (ids[metal_index], ids[ligand_index])  # the metal first
                            bonded, d = bool(d_initial[i, j] <= cutoff), float(d_final[i, j])
                            if bonded and d > upper:
                                slab_lost.append(pair)
                            elif not bonded and d < lower:
                                slab_new.append(pair)
                            elif bonded != (d <= cutoff):
                                # between the two limits, and on the other side of the cutoff than
                                # in the start: counted as in the start, and said (doubt_lines)
                                ambiguous.append(
                                    {
                                        "pair": sorted(pair),
                                        "type": kind,
                                        "distance_A": d,
                                        "band_A": [lower, upper],
                                        "initial_A": float(d_initial[i, j]),
                                        "bonded_in_start": bonded,
                                        "slab": True,
                                    }
                                )
                        continue
                lower, cutoff, upper = _limits(kind, hysteresis)
                bonded = d_initial[i, j] <= cutoff
                d = float(d_final[i, j])
                pair = tuple(sorted((ids[i], ids[j])))
                if bonded and d > upper:
                    (lost_metal if to_metal else lost).append(pair)
                elif not bonded and d < lower:
                    (new_metal if to_metal else formed).append(pair)
                elif bonded != (d <= cutoff):
                    soft.append(
                        {
                            "pair": list(pair),
                            "type": kind,
                            "initial_A": float(d_initial[i, j]),
                            "final_A": d,
                            "band_A": [lower, upper],
                        }
                    )
                if lower <= d <= upper and (i in active or j in active):
                    # between the two limits the structure keeps what its start had: said, with the
                    # numbers, by doubt_lines (review and collect print them)
                    ambiguous.append(
                        {
                            "pair": list(pair),
                            "type": kind,
                            "distance_A": d,
                            "band_A": [lower, upper],
                            "initial_A": float(d_initial[i, j]),
                            "bonded_in_start": bool(bonded),
                        }
                    )
        lower_oh = hysteresis["O-H"][0]
        for h, partner_set in shared.items():
            start = min(partner_set, key=lambda o: d_initial[h, o])
            end = min(partner_set, key=lambda o: d_final[h, o])
            if end != start and d_final[h, end] < lower_oh:
                shifts.append(
                    {
                        "H": ids[h],
                        "from": ids[start],
                        "to": ids[end],
                        "final_distances_A": {ids[o]: float(d_final[h, o]) for o in sorted(partner_set)},
                        "note": "Transfer of a native shared proton. The state is assigned to the node with "
                        "the resulting occupancy when one exists; otherwise, when both oxygens are sites "
                        "this intermediate leaves native (background), it counts for its own node as "
                        "another tautomer; otherwise it needs review.",
                    }
                )
        required = {tuple(sorted(b[:2])) for b in meta.get("expected_bonds", []) if isinstance(b, list) and len(b) >= 2}
        index = {aid: k for k, aid in enumerate(ids)}
        missing_required = []
        for a, b in sorted(required):
            if a not in index or b not in index:
                missing_required.append((a, b))
                continue
            ia, ib = index[a], index[b]
            kind = _pair_type(symbols[ia], symbols[ib], metals, extra, metal_h)
            upper = _limits(kind, hysteresis)[2] if kind else 1.25
            if d_final[ia, ib] > upper:
                missing_required.append((a, b))
        changed = bool(missing_required or lost or formed or lost_metal or new_metal or slab_lost or slab_new)
        review = _load(Path(state_dir) / "review.json") if use_review else {}
        override = bool(review.get("accept_relaxed_topology") and review.get("comment"))
        context = _campaign_context(Path(state_dir).resolve().parent.parent)
        native = context["native"] if context is not None else None
        index_of = {aid: k for k, aid in enumerate(ids)}
        own_occupancy, own_coupling = meta.get("occupancy"), meta.get("coupling")
        if own_occupancy is None and context is not None and meta.get("node_id") in context["nodes"]:
            node = context["nodes"][meta["node_id"]]
            own_occupancy, own_coupling = node.get("occupancy"), node.get("coupling")
        released = released_fragments(ids, symbols, d_final, metals, lost_metal, hysteresis, extra, metal_h)
        # Molecules the reaction declares (Reaction.free_molecules) that have formed. One that
        # still rests on the surface, between the two edges of its metal-ligand bond, is not in
        # ``released``; it is no ligand either, so the structure is not its intermediate.
        tests = _free_tests(config, registry)
        molecules = (
            formed_molecules(ids, symbols, d_final, metals, active, tests, hysteresis, extra, metal_h, released)
            if tests
            else []
        )
        # The units that pass one of the two tests and fail the other by a number: recorded, so
        # that review can say where a verdict rests on one distance. They decide nothing.
        nearly_free = (
            nearly_free_molecules(ids, symbols, d_final, metals, active, tests, hysteresis, extra, metal_h, released)
            if tests
            else []
        )
        if molecules:
            from_metals = {frozenset(item["atoms"]): item["from"] for item in released}
            for molecule in molecules:
                heavy_atoms = [a for a in molecule["atoms"] if symbols[index_of[a]] != "H"] or molecule["atoms"]
                molecule["sites"] = sorted({s for s in (_site_of(a, native or ()) for a in heavy_atoms) if s})
                if molecule["released"]:
                    molecule["from"] = from_metals.get(frozenset(molecule["atoms"]), [])
        resting = [m for m in molecules if not m["released"]]
        gone_items = released + resting
        if resting:
            changed = True
        gone = {index_of[a] for item in gone_items for a in item["atoms"] if a in index_of}
        background = background_protons(shared, ids, d_initial, native, own_occupancy, own_coupling, gone)
        tautomer = tautomer_record(shared, ids, symbols, d_initial, d_final, native, background, hysteresis, gone)
        for shift in shifts:
            shift["background"] = bool((tautomer.get(shift["H"]) or {}).get("background"))
        own_node = meta.get("node_id")
        microstate = None
        if review.get("assign_to_node") and review.get("comment"):
            target = str(review["assign_to_node"])
            problem = None
            if context is not None:
                node = context["nodes"].get(target)
                if node is None:
                    problem = f"review.json assigns unknown node {target!r}"
                elif meta.get("delta_atoms") is not None and node.get("delta_atoms") != meta.get("delta_atoms"):
                    problem = f"review.json assigns {target!r}, whose composition differs from this state"
                else:
                    target = _representative_node(context, target)
            status = "assignment_by_review_rejected" if problem else "assigned_by_explicit_review"
            microstate = {"status": status, "assigned_node_id": None if problem else target, "reason": problem}
        elif changed and not override and context is not None and context["native"] is not None:

            def read(names, tautomers):
                """The sites as the structure shows them with its atoms called ``names``, and the
                intermediate of the campaign that is."""
                changes, coupling, reason = classify_microstate(
                    final, names, d_final, context, hysteresis, d_initial, registry
                )
                found = _assign_microstate(meta, changes, coupling, reason, context, registry)
                if tautomers and found["status"] in ("unlisted_microstate", "outside_site_model"):
                    # Background shared protons may sit on either of their oxygens: the same
                    # intermediate in another tautomer (see mechanet.tautomers).
                    moved = []
                    alt_changes, alt_coupling, alt_reason = classify_microstate(
                        final,
                        names,
                        d_final,
                        context,
                        hysteresis,
                        d_initial,
                        registry,
                        tautomers=tautomers,
                        moved=moved,
                    )
                    # The reading holds only if the protons stay background for the occupancy it gives.
                    pair_sites = {names[o] for h in moved for o in tautomers[h]}
                    if (
                        moved
                        and alt_changes is not None
                        and not pair_sites & (set(alt_changes) | set(alt_coupling or ()))
                    ):
                        alternative = _assign_microstate(meta, alt_changes, alt_coupling, alt_reason, context, registry)
                        if alternative["status"] != "outside_site_model":
                            found = dict(
                                alternative,
                                tautomer_moved=sorted(ids[h] for h in moved),
                                exact_occupancy={
                                    "status": found["status"],
                                    "occupancy_changes": found.get("occupancy_changes"),
                                    "reason": found.get("reason"),
                                },
                            )
                return found

            microstate = read(ids, background)
            metal_changes = lost_metal + new_metal
            release, taken = (None, [])
            if metal_changes:
                release, taken = _release_kind(
                    released,
                    lost_metal,
                    new_metal,
                    own_occupancy,
                    own_coupling,
                    native,
                    dict(zip(ids, symbols)),
                    heavy=("O", "Cl", *sorted(extra)),
                )
            formed_args = (molecules, gone_items, metal_changes, ids, symbols, d_final, d_initial, context)
            own_sites = {s for s, v in (own_occupancy or {}).items() if (native or {}).get(s) != v}
            own_sites |= set(own_coupling or ())
            mode_only = bool(metal_changes) and _binding_mode_only(metal_changes, ids, symbols, d_final, hysteresis)
            placed = None
            if (
                topo.get("read_by_position") is not False
                and not gone_items
                and not molecules
                and (microstate["status"] == "outside_site_model" or (metal_changes and not mode_only))
            ):
                # The reading by names failed and nothing left the surface: an atom may have taken
                # the place of another (the outer O of M-OO dropped into the vacancy next to it; a
                # lattice O joined the adsorbate; an adsorbate moved to the next metal). The sites
                # are read once more with each one given to the atom that sits on it, and the
                # result stands only if it accounts for every atom and every metal contact.
                site_metals = _site_metals(context, dict(zip(ids, symbols)), metals, hysteresis, extra, metal_h)
                placing = {**context, "site_metals": site_metals}
                renaming = _names_by_position(
                    final, ids, d_final, metals, placing, hysteresis, registry, extra, metal_h, d_initial
                )
                if renaming is not None:
                    renamed, names = renaming
                    still = {h: pair for h, pair in background.items() if all(names[o] == ids[o] for o in pair)}
                    candidate = read(names, still)
                    lost_there, new_there = _contacts_by_position(
                        names,
                        ids,
                        symbols,
                        d_final,
                        metals,
                        site_metals,
                        active,
                        hysteresis,
                        extra,
                        metal_h,
                        d_initial,
                    )
                    if (
                        candidate["status"] in ("same_occupancy", "reassigned", "unlisted_microstate")
                        and not lost_there
                        and (not new_there or _binding_mode_only(new_there, names, symbols, d_final, hysteresis))
                    ):
                        by_names = {"status": microstate["status"], "reason": microstate.get("reason")}
                        if metal_changes and not mode_only:
                            by_names = {
                                "status": "metal_attachment_changed",
                                "reason": "active metal-ligand contacts changed",
                                "sites": dict(by_names, occupancy_changes=microstate.get("occupancy_changes")),
                            }
                        renamed = _outer_names(
                            renamed, names, ids, symbols, d_final, context["native"], hysteresis, extra
                        )
                        placed = dict(candidate, read_by_position=renamed, read_by_names=by_names)
                        # the record of the shared protons follows the names the sites were read by:
                        # a pair that lost an oxygen to another place is no pair of two sites any more
                        tautomer = tautomer_record(
                            shared, names, symbols, d_initial, d_final, native, still, hysteresis, gone
                        )
                        for shift in shifts:
                            shift["background"] = bool((tautomer.get(shift["H"]) or {}).get("background"))
            if placed is not None:
                microstate = placed
            elif resting:
                # A declared molecule rests on the surface: it has formed, whatever else changed.
                microstate = _formed_microstate(microstate, *formed_args, hysteresis, registry, own_sites, background)
            elif mode_only:
                microstate = dict(microstate, binding_mode_changed=True)
            elif release == "own":
                # The adsorbate left by itself: no bound minimum of this intermediate. What it
                # leaves is named all the same (an H of *OOH that stayed on a neighbour makes it
                # another surface than the one the adsorbate was put on).
                microstate = dict(
                    microstate,
                    status="adsorbate_released",
                    assigned_node_id=None,
                    reason=released_text(released, ids, symbols) + ": no bound minimum from this start",
                    surface_left=_surface_left(
                        symbols, ids, d_final, d_initial, released, context, hysteresis, registry, tautomers=background
                    ),
                )
            elif release == "with_surface_atom":
                # The adsorbate left with an atom of the surface (O2 of an adsorbed O and a lattice
                # O): no bound minimum of this intermediate, and the surface left behind is a
                # possible intermediate of a lattice route. It is named, never dropped.
                left = _surface_left(symbols, ids, d_final, d_initial, released, context, hysteresis, registry)
                names = ", ".join(_named(a, ids, symbols) for a in taken)
                microstate = dict(
                    microstate,
                    status="surface_atom_released",
                    assigned_node_id=None,
                    reason=released_text(released, ids, symbols) + f", taking {names} of the surface along",
                    taken_surface_atoms=taken,
                    surface_left=left,
                )
            elif metal_changes and molecules:
                # A declared molecule left, and something else changed at the metals too (it is
                # made of the atoms of two sites, say, and a ligand moved): the molecule has
                # formed all the same, and what remains is read as the surface left behind.
                microstate = _formed_microstate(microstate, *formed_args, hysteresis, registry, own_sites, background)
            elif metal_changes:
                # PENDING(two-site-adsorbates): an adsorbate whose second atom now binds a metal ends
                # here and waits for review; no intermediate describes it (docs/pending.md).
                microstate = dict(
                    microstate,
                    status="metal_attachment_changed",
                    assigned_node_id=None,
                    reason="active metal-ligand contacts changed; assign explicitly in review.json",
                )
            changes = {"lost_slab_metal_contacts": slab_lost, "new_slab_metal_contacts": slab_new}
            left = microstate.get("surface_left") or {}
            if (
                (slab_lost or slab_new)
                and microstate["status"] in GONE_STATUSES
                and left.get("occupancy_changes") is not None
            ):
                # A molecule is gone and the slab changed too. The sites would name the surface
                # left behind as if the slab were whole: an oxygen from below may sit where the
                # molecule took one from, and the vacancy the sites show is then not there. So
                # that surface is not named (review --discover has nothing to add); what the
                # sites gave is kept.
                microstate = dict(
                    microstate,
                    surface_left={
                        "occupancy_changes": None,
                        "node_id": None,
                        "reason": "the slab changed as well: " + "; ".join(slab_lines(changes, ids, symbols)),
                        "sites_read": left,
                    },
                )
            if (slab_lost or slab_new) and microstate["status"] not in GONE_STATUSES:
                # The slab itself changed: whatever the sites hold, this is not the surface the
                # intermediate was written on. What the sites read is kept, and the structure
                # waits for a decision. (Where a molecule left or formed there is no bound
                # minimum anyway; the change of the slab is then listed with it.)
                microstate = dict(
                    microstate,
                    status="slab_contacts_changed",
                    assigned_node_id=None,
                    reason="an atom of the slab outside the frequency region changed the metals it is bonded to ("
                    + "; ".join(slab_lines(changes, ids, symbols))
                    + "), which the sites do not describe",
                    sites_read={
                        "status": microstate["status"],
                        "assigned_node_id": microstate.get("assigned_node_id"),
                        "occupancy_changes": microstate.get("occupancy_changes"),
                        "coupling": microstate.get("coupling"),
                        "reason": microstate.get("reason"),
                    },
                )
        if microstate is None and resting and not override:
            # No network to read the sites from: the molecule is no ligand all the same.
            microstate = _formed_microstate(
                None, molecules, gone_items, lost_metal + new_metal, ids, symbols, d_final, d_initial, None
            )
        if microstate is not None:
            assigned = microstate.get("assigned_node_id")
            valid = assigned is not None and assigned == own_node
            status = {
                "same_occupancy": (
                    "same_occupancy_read_by_position"
                    if microstate.get("read_by_position")
                    else "same_occupancy_binding_mode_changed"
                    if microstate.get("binding_mode_changed")
                    else "same_node_other_tautomer"
                    if microstate.get("tautomer_moved")
                    else "same_occupancy_proton_labels_permuted"
                ),
                "reassigned": "reassigned_to_existing_node",
                "assigned_by_explicit_review": "assigned_by_explicit_review",
            }.get(microstate["status"], "changed_connectivity_needs_review")
        else:
            valid = not changed or override
            assigned = own_node if valid else None
            status = (
                "changed_connectivity_needs_review"
                if changed and not override
                else "accepted_by_explicit_review"
                if changed
                else "connectivity_retained"
            )
        geometry_label = (
            str(final_path.relative_to(state_dir)) if Path(final_path).is_relative_to(state_dir) else str(final_path)
        )
        # The molecules that formed are listed when the reading applies, and when a decision of
        # review.json stands although one rests on the surface (the review says so).
        formed_shown = molecules if resting or (microstate or {}).get("status") == "molecule_formed" else None
        result = {
            "status": status,
            "valid_for_assigned_node": valid,
            "assigned_node_id": assigned,
            "microstate": microstate,
            "geometry": geometry_label,
            "missing_expected_bonds": sorted(set(missing_required)),
            "lost_bonds": sorted(set(lost)),
            "new_bonds": sorted(set(formed)),
            "lost_active_metal_contacts": sorted(set(lost_metal)),
            "new_active_metal_contacts": sorted(set(new_metal)),
            "shared_proton_transfers": shifts,
            "tautomer": tautomer,
            "released": released,
            "soft_changes_within_hysteresis": soft,
            "threshold_ambiguities": ambiguous,
            "hysteresis_A": {k: list(v) for k, v in hysteresis.items()},
            "review": review or None,
            "note": (
                "Distance-based connectivity diagnostic with hysteresis. A relaxed structure whose site "
                "occupancy matches another node is assigned to that node; one that matches no node, or "
                "whose metal attachment changed, needs review (review.json: accept_relaxed_topology or "
                "assign_to_node, with a comment). No oxidation states are inferred."
            ),
        }
        if formed_shown is not None:
            # only where a molecule formed: the record of every other structure is as it was
            result["formed"] = formed_shown
            result["free_molecule_tests"] = {name: test.describe() for name, test in sorted(tests.items())}
        if slab_lost or slab_new:
            # only where an atom of the slab that is no site changed its metals
            result["lost_slab_metal_contacts"] = sorted(set(slab_lost))
            result["new_slab_metal_contacts"] = sorted(set(slab_new))
        if nearly_free:
            # only where a unit nearly counts as a free molecule
            result["nearly_free"] = nearly_free
            result["free_molecule_tests"] = {name: test.describe() for name, test in sorted(tests.items())}
        return result
    except (OSError, ValueError, KeyError, IndexError) as exc:
        return {"status": "classification_failed", "valid_for_assigned_node": False, "reason": str(exc)}
