"""What a project has computed: every finished relaxation of every campaign, filed under the
pattern of the sites it relaxed into and the minimum it reached, each calculation once.

Every finished relaxation of every campaign of a project is filed once, in two steps:

1. under the *pattern* it relaxed into: which adsorbate sits on which reactive site, read from the
   relaxed structure (as `mechanet collect` reads it), whatever the start was built as. A pattern
   and its images under the lattice translations of the slab are one pattern.
2. within that pattern, under the *minimum* it reached. Two structures of one pattern are the
   same minimum when their energies, their atoms and their local moments all agree within the
   limits `mechanet select` merges duplicates with (``thermo_selection.duplicate_energy_eV``,
   ``thermo_selection.duplicate_max_shift_A``, ``analysis.moment_change_muB``). Otherwise each
   is a minimum of its own: another arrangement of hydrogen bonds, another orientation, another
   magnetic solution. The lowest gives the pattern its energy.

So a structure is a new pattern, a new minimum of a known pattern, or a repeat of a known
minimum. A calculation copied from another campaign (``imported.json``, written by
``generate --from``) is the same calculation and is filed once.

The record reads what each campaign's last `mechanet collect` wrote (analysis/states.json) and
its network.json, sites.json and state.json files; it changes no campaign. A campaign that has not
been collected yet counts with its starts (as running), not with structures. Energies are compared
only between campaigns built from the same slab, sites and DFT inputs: each such set of campaigns
is a group with a record of its own. Every source is listed with a fingerprint of the files read.

Each start is credited twice: to the pattern it was built as (it was attempted) and, once
finished, to the pattern it relaxed into (it was observed). The record also notes the structure
each start was built from (its parent) and the kind of start, so that several structures of one
pattern can be told apart from several independent samples of it.

With a potential window the record draws the surface Pourbaix diagram of each group from all its
campaigns, at the screening level of `mechanet pourbaix --screening` (02_final E0 plus the
tabulated ZPE - TS of ``thermodynamics.electronic_mode_corrections``). It draws it twice: from
the structures `collect` accepts, and with the held structures added as well (except those whose
reading rests on one number). A held structure counts only once someone has decided on it; until
then both diagrams are shown. Patterns outside the site states the project's coverage declares
(the bare slab when an empty metal is not one of them, an intermediate with OOH) are marked as
such: they compete in the diagram, and a search does not expand around them without a decision.

Before a coverage campaign is built, `mechanet generate` asks the record (:func:`known_patterns`):
a pattern that a comparable campaign of the project has started, or holds a structure of, is not
built again, under none of the names its shifted copies have. A campaign for a mechanism takes
over what is computed instead (:func:`structures_by_key`): an intermediate is copied, or started
from the lower structure another start relaxed into.
"""

from __future__ import annotations

import csv
import hashlib
import json
import tempfile
from copy import deepcopy
from pathlib import Path

import numpy as np

from .fileio import read_json, utc_now, write_json

RECORD_FOLDER = "record"
SCHEMA_VERSION = 1
# The ways a structure reached its pattern, in the words of the tables.
HOW = {
    "own": "built as this pattern",
    "arrived": "built as another intermediate of its campaign, relaxed into this one",
    "held": "relaxed into a pattern its campaign does not list",
    "decided": "assigned by a review decision",
}
# Statuses of the reading of a relaxed structure that name the pattern it shows.
_READ = {"same_occupancy": "own", "reassigned": "arrived", "unlisted_microstate": "held"}
_DECIDED = {"assigned_by_explicit_review", "accepted_by_explicit_review"}
# Input files whose content must agree for two campaigns' energies to be compared (with the
# INCAR of the relaxation as it runs, see comparable_inputs), and their names in the reports.
_INPUT_FILES = {"seed.vasp": "slab file", "KPOINTS": "KPOINTS"}
# Besides the tags of vasp.FINAL_HAMILTONIAN_FREE_TAGS (parallelization, convergence, output),
# the starting moments: they choose where a relaxation starts, not the energy surface.
_STARTING_TAGS = frozenset({"MAGMOM"})


def project_campaigns(project_dir):
    """The campaigns of a project: the folders next to project.yaml that hold a network.json,
    a config.json and a states folder."""
    root = Path(project_dir)
    return [
        folder
        for folder in sorted(root.iterdir())
        if folder.is_dir()
        and (folder / "network.json").is_file()
        and (folder / "config.json").is_file()
        and (folder / "states").is_dir()
    ]


def limits_of(config):
    """The three limits of "the same minimum", as `mechanet select` uses them."""
    from .magnetism import moment_settings
    from .selection import DUPLICATE_ENERGY_EV, DUPLICATE_MAX_SHIFT_A

    selection = (config or {}).get("thermo_selection") or {}
    return {
        "energy_eV": float(selection.get("duplicate_energy_eV", DUPLICATE_ENERGY_EV)),
        "max_shift_A": float(selection.get("duplicate_max_shift_A", DUPLICATE_MAX_SHIFT_A)),
        "moment_muB": float(moment_settings(config)["moment_change_muB"]),
    }


def _text_hash(path, skip_first=False):
    """sha256 of a text file with line endings and trailing blanks normalised (a campaign written
    on Windows and one written on Linux from the same file agree). ``skip_first`` leaves out the
    first line: the comment of a POSCAR, which names the file the slab was read from."""
    lines = Path(path).read_bytes().replace(b"\r\n", b"\n").split(b"\n")
    if skip_first:
        lines = lines[1:]
    return hashlib.sha256(b"\n".join(line.rstrip() for line in lines).strip()).hexdigest()


def _energy_tags(values):
    """The INCAR tags of a relaxation that set its energy surface, their values in a comparable
    form (T and .TRUE., 500 and 500.0 agree): every tag but those that leave it alone
    (vasp.FINAL_HAMILTONIAN_FREE_TAGS: parallelization such as KPAR and NCORE, convergence such as
    NELM and EDIFF, the algorithm, output) and the starting moments."""
    from .references import _tag_value
    from .vasp import FINAL_HAMILTONIAN_FREE_TAGS

    skip = FINAL_HAMILTONIAN_FREE_TAGS | _STARTING_TAGS
    return {tag: _tag_value(value, tag) for tag, value in sorted(values.items()) if tag not in skip}


def _hamiltonian(config):
    """The settings of project.yaml besides the INCAR that change the energy surface."""
    vasp = (config or {}).get("vasp") or {}
    return {"dft_u": vasp.get("dft_u") or None, "potcar_variants": vasp.get("potcar_variants") or None}


def comparable_inputs(campaign, config=None):
    """What must agree for the energies of two campaigns to be compared: the slab with its fixed
    atoms and KPOINTS (the content of the files the campaign copied), the sites, the INCAR of the
    relaxation whose energy is used (02_final: its template with the tags project.yaml adds) in
    the tags that set the energy surface (:func:`_energy_tags`: KPAR, NCORE, NELM, ... do not
    count), and vasp.dft_u and vasp.potcar_variants."""
    from .vasp import STAGE_FINAL, configured_incar

    campaign = Path(campaign)
    config = read_json(campaign / "config.json") if config is None else config
    inputs = campaign / "inputs"
    files = {
        name: (_text_hash(inputs / name, skip_first=name == "seed.vasp") if (inputs / name).is_file() else None)
        for name in _INPUT_FILES
    }
    sites = sorted(
        (str(s["id"]), str(s["kind"]), str(s["native"])) for s in read_json(campaign / "sites.json")["sites"]
    )
    incar = _energy_tags(configured_incar(campaign, STAGE_FINAL, config))
    return {"files": files, "sites": sites, "incar_final": incar, "hamiltonian": _hamiltonian(config)}


def _key_text(inputs):
    return json.dumps(inputs, sort_keys=True, default=str)


def inputs_of_config(config, base_dir=".", registry=None):
    """:func:`comparable_inputs` of the campaign a config would build, before it is built: the
    slab as the build writes it (inputs/seed.vasp, with its fixed atoms), KPOINTS, the sites, the
    INCAR of 02_final with the tags of project.yaml, and vasp.dft_u and vasp.potcar_variants."""
    from .builder import Builder
    from .vasp import STAGE_FINAL, configured_incar

    config = deepcopy(config)
    (config.get("scope") or {}).pop("surface", None)
    with tempfile.TemporaryDirectory() as scratch:
        builder = Builder(config, Path(scratch) / "build", base_dir=base_dir, registry=registry)
        seed = Path(scratch) / "seed.vasp"
        builder.write_seed(seed)
        files = {"seed.vasp": _text_hash(seed, skip_first=True)}
        path = builder.input_paths.get("kpoints")
        files["KPOINTS"] = _text_hash(path) if path is not None and path.is_file() else None
        sites = sorted((str(aid), str(site["kind"]), str(site["native"])) for aid, site in builder.sites.items())
        template = builder.input_paths.get("incar_final")
        incar = _energy_tags(configured_incar(None, STAGE_FINAL, config, template=template or Path("missing")))
    return {"files": files, "sites": sites, "incar_final": incar, "hamiltonian": _hamiltonian(config)}


def input_differences(first, second):
    """What two :func:`comparable_inputs` differ in, in words: "slab file", "KPOINTS",
    "INCAR_final (ENCUT, GGA)" with the tags, "sites", "vasp.dft_u", "vasp.potcar_variants"."""
    out = [label for name, label in _INPUT_FILES.items() if first["files"].get(name) != second["files"].get(name)]
    mine, theirs = first.get("incar_final") or {}, second.get("incar_final") or {}
    tags = sorted(tag for tag in set(mine) | set(theirs) if mine.get(tag) != theirs.get(tag))
    if tags:
        out.append(f"INCAR_final ({', '.join(tags)})")
    if first["sites"] != second["sites"]:
        out.append("sites")
    for key in ("dft_u", "potcar_variants"):
        if (first.get("hamiltonian") or {}).get(key) != (second.get("hamiltonian") or {}).get(key):
            out.append(f"vasp.{key}")
    return out


def comparable_campaigns(project_dir, config, base_dir=".", registry=None):
    """The campaigns of a project whose energies compare with those of the campaign ``config``
    would build (the same :func:`comparable_inputs`): (campaigns, sources), ``sources`` naming
    them, those that were not comparable with what differs, and (filled in by the callers) those
    not collected."""
    mine = inputs_of_config(config, base_dir, registry)
    comparable, other, unreadable = [], [], []
    for campaign in project_campaigns(project_dir):
        try:
            theirs = comparable_inputs(campaign)
        except (OSError, KeyError, ValueError) as error:
            unreadable.append({"campaign": campaign.name, "reason": str(error)})
            continue
        if _key_text(theirs) == _key_text(mine):
            comparable.append(campaign)
        else:
            other.append({"campaign": campaign.name, "differs": input_differences(mine, theirs)})
    return comparable, {
        "comparable": [c.name for c in comparable],
        "not_comparable": other,
        "not_read": unreadable,
        "not_collected": [],
    }


def structures_by_key(project_dir, config, base_dir=".", registry=None):
    """Every finished structure of the comparable campaigns of a project, under the pattern it
    shows on the sites it occupies (its node key, not that of a shifted copy), lowest first:
    ({node key: [structures]}, sources). For a build that takes over what is computed.

    Each structure is a filed entry of :func:`campaign_structures` (campaign and state, how it got
    there, whether collect accepts it, its energy, the node it was built as, and the names of its
    atoms as read where atoms changed places). A copy of a calculation of another comparable
    campaign is left out: it is taken from where it was computed. A campaign not collected yet
    adds nothing (``sources["not_collected"]``).
    """
    from .builder import Builder

    comparable, sources = comparable_campaigns(project_dir, config, base_dir, registry)
    paths = {c.resolve() for c in comparable}
    names = {c.name for c in comparable}
    out = {}
    for campaign in comparable:
        if not (campaign / "analysis" / "states.json").is_file():
            sources["not_collected"].append(campaign.name)
            continue
        native = {str(s["id"]): str(s["native"]) for s in read_json(campaign / "sites.json")["sites"]}
        filed, _, _ = campaign_structures(campaign, native)
        for entry in filed:
            origin = entry.pop("origin")
            if origin and origin[0] and (Path(origin[0]).resolve() in paths or Path(origin[0]).name in names):
                continue
            key = Builder._node_key(entry["changes"], tuple(entry["coupling"]) if entry["coupling"] else None)
            out.setdefault(key, []).append(entry)
    for entries in out.values():
        entries.sort(key=lambda e: (e["energy_eV"], e["campaign"], e["state_id"]))
    return out, sources


# How the record knows a pattern a build would make, in the words of the build report.
KNOWN = {
    "observed": "holds a finished structure",
    "running": "has a start that has not finished",
    "elsewhere": "every start relaxed into another pattern",
}


def known_patterns(project_dir, config, base_dir=".", registry=None):
    """What the campaigns of a project that are comparable with ``config`` have started or
    computed, for a build to leave out: ({node key: what is known}, sources).

    Every pattern such a campaign holds a structure of (built as it, arrived, held or decided),
    or has built a start of (finished or not), is known, under the key of each of its shifted
    copies, so that a build finds it whatever name its copy has. The entry says how it is known
    (:data:`KNOWN`), where its lowest structure lies, and its sites. ``sources`` names the
    campaigns read, those that were not comparable (with what differs) and those not collected.
    """
    comparable, sources = comparable_campaigns(project_dir, config, base_dir, registry)
    if not comparable:
        return {}, sources
    record = build_record(only=comparable)
    sources["not_collected"] = list(record["not_collected"])
    patterns = _Patterns(comparable[0])
    site_maps = [tr["site_map"] for tr in patterns.builder.translations]
    known = {}

    def add(entry, how, structure=None):
        changes, coupling = entry["occupancy"], entry["coupling"]
        info = {"how": how, "sites": entry["sites"]}
        if structure is not None:
            info.update(campaign=structure["campaign"], state_id=structure["state_id"])
        for site_map in [None, *site_maps]:
            image = changes if site_map is None else {site_map[site]: state for site, state in changes.items()}
            pair = coupling if site_map is None or not coupling else [site_map[site] for site in coupling]
            known.setdefault(patterns.builder._node_key(image, tuple(pair) if pair else None), info)

    for group in record["groups"]:
        for p in group["patterns"]:
            add(p, "observed", p["lowest"])
        for entry in group["waiting"]:
            add(entry, "running")
        for entry in group["visited_without_structure"]:
            add(entry, "elsewhere")
    return known, sources


def fingerprint(campaign):
    """What the record read of a campaign, so that a later reader can tell whether it changed:
    the sha256 of the files the record is built from."""
    from .fileio import file_hash

    campaign = Path(campaign)
    files = {
        name: file_hash(campaign / name)
        for name in ("analysis/states.json", "network.json", "config.json", "sites.json")
        if (campaign / name).is_file()
    }
    return {"campaign": campaign.name, "path": str(campaign.resolve()), "sha256": files}


def declared_domain(campaigns):
    """The site states the coverage campaigns of a group declare: [{"campaign", "states": {site:
    [states]}}], one per coverage campaign (``scope.families`` holds "coverage"), or None when the
    group has none.

    In each, every site may take the state it has on the surface the campaign was built on, and
    the sites of ``scope.coverage`` also every state it declares for them (per site ID or kind, or
    the reaction's default states).
    """
    from .families.coverage import default_states
    from .plugins import campaign_registry

    out = []
    for campaign in campaigns:
        config = read_json(Path(campaign) / "config.json")
        scope = config.get("scope") or {}
        if "coverage" not in (scope.get("families") or ()):
            continue
        coverage = scope.get("coverage") or {}
        sites = read_json(Path(campaign) / "sites.json")["sites"]
        base = {str(s["id"]): str(s["native"]) for s in sites}
        base.update({str(k): str(v) for k, v in ((scope.get("surface") or {}).get("occupancy") or {}).items()})
        chosen = set(coverage.get("sites") or base)
        declared = coverage.get("states") or {}
        reaction = campaign_registry(campaign, config=config).reaction(config.get("reaction", "oer"))
        states = {}
        for site in sites:
            sid, kind = str(site["id"]), str(site["kind"])
            allowed = {base[sid]}
            if sid in chosen:
                allowed |= set(declared.get(sid) or declared.get(kind) or default_states(kind, reaction))
            states[sid] = sorted(allowed)
        out.append({"campaign": Path(campaign).name, "states": states})
    return out or None


def _in_domain(domain, changes, coupling, native, site_maps=()):
    """Whether a pattern lies in the site states a coverage campaign of the group declares: the
    pattern itself or one of its images under the lattice translations (``site_maps``), since the
    record names a pattern by one image and a campaign may have built another. None without a
    declared domain."""
    if domain is None:
        return None
    if coupling:
        return False
    images = [changes] + [{site_map[site]: state for site, state in changes.items()} for site_map in site_maps]
    return any(
        all(image.get(site, native.get(site)) in allowed for site, allowed in declared["states"].items())
        for declared in domain
        for image in images
    )


def _start_of(campaign, state_id):
    """(parent, kind) of a start: the structure it was built from (another campaign's relaxed
    surface, or the slab file) and a short signature of how it was built (its start kind)."""
    path = Path(campaign) / "states" / state_id / "state.json"
    meta = read_json(path) if path.is_file() else {}
    seeded = meta.get("seeded_from") or {}
    if seeded.get("state_id"):
        parent = f"{Path(seeded.get('campaign') or '').name}/{seeded['state_id']}"
    elif seeded:
        parent = "the slab file as given"
    else:
        parent = "the slab file"
    kind = (meta.get("variant") or {}).get("start_kind") or {}
    signature = hashlib.sha256(json.dumps(kind, sort_keys=True, default=str).encode()).hexdigest()[:8]
    return parent, signature


class _Patterns:
    """Patterns of one group of campaigns: their canonical keys under the slab's lattice
    translations, their names and compositions. Built once from a campaign's config with the
    surface it was built on taken out, so that the translations are those of the slab."""

    def __init__(self, campaign):
        from .builder import Builder
        from .plugins import campaign_registry

        config = deepcopy(read_json(Path(campaign) / "config.json"))
        (config.get("scope") or {}).pop("surface", None)
        registry = campaign_registry(campaign, config=config)
        with tempfile.TemporaryDirectory() as scratch:  # the builder writes its reference when it is set up
            self.builder = Builder(config, Path(scratch) / "build", base_dir=Path(campaign), registry=registry)
        self.native = dict(self.builder.native)
        self.sites = read_json(Path(campaign) / "sites.json")["sites"]
        self.translations = [np.asarray(tr["fractional"], dtype=float) for tr in self.builder.translations]

    def canonical(self, changes, coupling):
        """(key, changes, coupling) of the image of a pattern that stands for all its images."""
        changes = {str(k): str(v) for k, v in (changes or {}).items() if v != self.native.get(k)}
        pair = tuple(coupling) if coupling else None
        key = self.builder.canonical_key(changes, pair)
        stored = json.loads(key)
        return key, dict(stored["occupancy"]), stored.get("coupling")

    def label(self, changes, coupling):
        from .notation import surface_name

        return surface_name(self.sites, changes, coupling)

    def delta_atoms(self, changes):
        return self.builder.delta_atoms(changes)


def _origin(campaign, state_id):
    """(campaign, state) a copied calculation came from, or None for a calculation of its own."""
    path = Path(campaign) / "states" / state_id / "imported.json"
    if not path.is_file():
        return None
    record = read_json(path)
    return str(record.get("campaign") or ""), str(record.get("state_id") or state_id)


def _stale(campaign, tables):
    """How many relaxations of a campaign finished after its last collect."""
    from .vasp import STAGE_FINAL

    written = tables.stat().st_mtime
    newer = 0
    for state in (Path(campaign) / "states").iterdir():
        attempt = state / STAGE_FINAL / "attempt.json"
        if attempt.is_file() and attempt.stat().st_mtime > written:
            newer += 1
    return newer


def campaign_structures(campaign, native):
    """The starts and the finished relaxations of a campaign, read from its last collect:
    (filed, not filed, starts).

    Each filed entry names the pattern it relaxed into (``changes`` from the native slab, and a
    coupled pair if there is one), how it got there (:data:`HOW`), its 02_final energy and local
    moments. A structure is filed when its 02_final finished with an energy and nothing but the
    reading of its connectivity keeps it from counting (as `review --discover` asks); one whose
    reading names no pattern (an adsorbate left, a bond to a metal changed, the slab changed) is
    listed with the reason instead. ``starts`` lists every start the campaign built, with the
    pattern it was built as and whether its 02_final has finished.
    """
    from .review import CONNECTIVITY_REASONS
    from .vasp import STAGE_FINAL

    campaign = Path(campaign)
    tables = campaign / "analysis" / "states.json"
    # not collected yet: every start counts, as not finished; no structure is known
    rows = read_json(tables)["states"] if tables.is_file() else []
    nodes = {node["id"]: node for node in read_json(campaign / "network.json")["nodes"]}
    finished = {row["state_id"] for row in rows if row.get("energy_final_e0_eV") is not None}
    starts = []
    for node in nodes.values():
        if node.get("computed_by"):
            continue
        changes = {k: v for k, v in (node.get("occupancy") or {}).items() if v != native.get(k)}
        for sid in node.get("state_ids") or ():
            starts.append(
                {
                    "campaign": campaign.name,
                    "campaign_path": str(campaign.resolve()),
                    "state_id": sid,
                    "node_id": node["id"],
                    "changes": changes,
                    "coupling": node.get("coupling"),
                    "finished": sid in finished,
                    "origin": _origin(campaign, sid),
                }
            )
    filed, not_filed = [], []
    for row in rows:
        sid = row["state_id"]
        energy = row.get("energy_final_e0_eV")
        if energy is None:
            continue
        others = [
            reason
            for reason in row.get("final_exclusion_reasons") or ()
            if not any(text in reason.lower() for text in CONNECTIVITY_REASONS)
        ]
        if others:
            not_filed.append({"campaign": campaign.name, "state_id": sid, "reason": "; ".join(others)})
            continue
        topology = row.get("final_topology") or {}
        micro = topology.get("microstate") or {}
        status = micro.get("status")
        changes = coupling = None
        if topology.get("status") in _DECIDED or status in _DECIDED:
            how, node = "decided", nodes.get(topology.get("assigned_node_id"))
        elif status in _READ and micro.get("occupancy_changes") is not None:
            how, node = _READ[status], None
            changes, coupling = dict(micro["occupancy_changes"]), micro.get("coupling")
        elif topology.get("assigned_node_id") and not micro:
            how, node = "own", nodes.get(topology["assigned_node_id"])
        else:
            reason = micro.get("reason") or topology.get("reason") or topology.get("status") or "not read"
            not_filed.append({"campaign": campaign.name, "state_id": sid, "reason": str(reason)})
            continue
        if changes is None:
            if node is None:
                not_filed.append(
                    {"campaign": campaign.name, "state_id": sid, "reason": "its intermediate is not in network.json"}
                )
                continue
            changes = {k: v for k, v in (node.get("occupancy") or {}).items() if v != native.get(k)}
            coupling = node.get("coupling")
        moments = ((row.get("stages") or {}).get(STAGE_FINAL) or {}).get("magmoms")
        parent, kind = _start_of(campaign, sid)
        atom_names = None
        if micro.get("read_by_position"):
            # atoms changed places: the names of its atoms as its sites were read
            from .topology import names_as_read

            atom_names = names_as_read(read_json(campaign / "states" / sid / "state.json")["atom_ids"], micro)
        filed.append(
            {
                "campaign": campaign.name,
                "campaign_path": str(campaign.resolve()),
                "state_id": sid,
                "built_as": row.get("node_id"),
                "how": how,
                # what `mechanet pourbaix --screening` counts: a valid 02_final assigned to an intermediate
                "accepted": bool(row.get("final_valid")) and row.get("final_assigned_node_id") is not None,
                "changes": changes,
                "coupling": list(coupling) if coupling else None,
                "energy_eV": float(energy),
                "delta_atoms": row.get("delta_atoms") or {},
                "moments": [float(m) for m in moments] if moments is not None else None,
                "parent": parent,
                "start_kind": kind,
                # collect wrote a note where the reading rests on one number (a distance between the
                # two limits of its bond, a molecule that nearly counts as free)
                "reading_note": bool(row.get("reading_notes")),
                "atom_names": atom_names,
                "origin": _origin(campaign, sid),
            }
        )
    return filed, not_filed, starts


def _difference(first, second, first_moments, second_moments, translations):
    """structure_difference of two structures, also with the second shifted by each lattice
    translation of the slab (a structure that shows the image of a pattern sits on the sites of
    the image); the closest of these comparisons."""
    from .selection import structure_difference
    from .structure import Structure

    best = structure_difference(first, second, first_moments, second_moments)
    for fractional in translations:
        shifted = Structure(
            list(second.symbols),
            second.positions + fractional @ second.cell,
            second.cell.copy(),
            second.mobile,
            second.ids,
        )
        found = structure_difference(first, shifted, first_moments, second_moments)
        if found is not None and (best is None or found["max_shift_A"] < best["max_shift_A"]):
            best = found
    return best


def minima(structures, limits, translations=(), load=None):
    """Sort the structures of one pattern into minima, lowest energy first.

    A structure joins the first minimum (taken in order of energy) whose lowest structure it
    matches: energies within ``limits["energy_eV"]``, every atom within ``limits["max_shift_A"]``
    of a partner of its element (also after a lattice translation), every local moment within
    ``limits["moment_muB"]`` (where both have moments). Otherwise it starts a minimum of its own.
    ``load(structure)`` returns its relaxed Structure. Every structure gets ``minimum`` (index)
    and ``compared`` (the numbers of its comparison with the minimum it joined, or with the
    closest one in energy that it was compared with; None when no other lay within the energy
    limit). Returns [{"energy_eV", "members": [...]}].
    """
    from .vasp import STAGE_FINAL

    if load is None:
        from .structure import read_poscar

        cache = {}

        def load(entry):
            path = Path(entry["campaign_path"]) / "states" / entry["state_id"] / STAGE_FINAL / "CONTCAR"
            if path not in cache:
                cache[path] = read_poscar(path)
            return cache[path]

    found = []
    for entry in sorted(structures, key=lambda s: (s["energy_eV"], s["campaign"], s["state_id"])):
        entry["compared"] = None
        joined = None
        for index, minimum in enumerate(found):
            lowest = minimum["members"][0]
            gap = abs(entry["energy_eV"] - lowest["energy_eV"])
            if gap >= limits["energy_eV"]:
                continue
            first_moments = np.asarray(lowest["moments"]) if lowest.get("moments") is not None else None
            second_moments = np.asarray(entry["moments"]) if entry.get("moments") is not None else None
            diff = _difference(load(lowest), load(entry), first_moments, second_moments, translations)
            if diff is None:
                continue
            numbers = {
                "with": {"campaign": lowest["campaign"], "state_id": lowest["state_id"]},
                "delta_E_meV": round(1000.0 * gap, 2),
                "max_shift_A": round(float(diff["max_shift_A"]), 4),
                "max_moment_change_muB": (
                    None
                    if diff.get("max_moment_change_muB") is None
                    else round(float(diff["max_moment_change_muB"]), 3)
                ),
            }
            same = diff["max_shift_A"] < limits["max_shift_A"] and (
                numbers["max_moment_change_muB"] is None or numbers["max_moment_change_muB"] <= limits["moment_muB"]
            )
            if same:
                joined, entry["compared"] = index, numbers
                break
            if entry["compared"] is None:
                entry["compared"] = numbers
        if joined is None:
            found.append({"energy_eV": entry["energy_eV"], "members": [entry]})
            entry["minimum"] = len(found) - 1
        else:
            found[joined]["members"].append(entry)
            entry["minimum"] = joined
    return found


def _sites_text(changes, coupling):
    """The sites of a pattern that differ from the slab as given, as `mechanet pourbaix` labels an
    intermediate ('a0016:OH m0038:O'; 'native' for the slab itself): unique to the pattern."""
    from .pourbaix import node_label

    return node_label({"occupancy": changes, "coupling": coupling}, {})


def _group_record(campaigns, limits, diagram=None):
    """The record of one group of comparable campaigns; with ``diagram`` (the options of
    :func:`build_record`) also its surface Pourbaix diagram (:func:`group_diagram`)."""
    patterns = _Patterns(campaigns[0])
    filed, not_filed, starts, notes = [], [], [], []
    for campaign in campaigns:
        tables = Path(campaign) / "analysis" / "states.json"
        mine, rejected, built = campaign_structures(campaign, patterns.native)
        filed += mine
        not_filed += rejected
        starts += built
        newer = _stale(campaign, tables) if tables.is_file() else 0
        if newer:
            notes.append(
                f"{Path(campaign).name}: {newer} relaxation(s) finished after its last collect; run "
                f"`mechanet collect {campaign}` and the record again"
            )
    # A calculation copied from a campaign of the record is that calculation: counted once.
    read = {(entry["campaign_path"], entry["state_id"]) for entry in starts + filed}
    by_name = {(entry["campaign"], entry["state_id"]) for entry in starts + filed}

    def copy_of(entry):
        origin = entry.pop("origin", None)
        if origin is None:
            return None
        path, state = origin
        name = Path(path).name if path else ""
        if (name, state) == (entry["campaign"], entry["state_id"]):
            return None
        here = (str(Path(path).resolve()) if path else "", state) in read or (name, state) in by_name
        return f"{name}/{state}" if here else None

    copies, kept = [], []
    for entry in filed:
        source = copy_of(entry)
        if source:
            copies.append({"campaign": entry["campaign"], "state_id": entry["state_id"], "copy_of": source})
        else:
            kept.append(entry)
    starts = [start for start in starts if not copy_of(start)]
    by_key, filed_under = {}, {}
    for entry in kept:
        key, changes, coupling = patterns.canonical(entry.pop("changes"), entry.pop("coupling"))
        by_key.setdefault(key, {"changes": changes, "coupling": coupling, "structures": []})["structures"].append(entry)
        filed_under[(entry["campaign"], entry["state_id"])] = key
    built = {}
    for start in starts:
        key, changes, coupling = patterns.canonical(start["changes"], start["coupling"])
        item = built.setdefault(key, {"changes": changes, "coupling": coupling, "starts": [], "finished": 0})
        item["starts"].append((start["campaign"], start["state_id"]))
        item["finished"] += start["finished"]
    domain = declared_domain(campaigns)
    site_maps = [tr["site_map"] for tr in patterns.builder.translations]
    out = []
    for key, item in by_key.items():
        found = minima(item["structures"], limits, patterns.translations)
        lowest = found[0]["energy_eV"]
        structures = sorted(item["structures"], key=lambda s: (s["energy_eV"], s["campaign"], s["state_id"]))
        mine = built.get(key) or {"starts": [], "finished": 0}
        first = structures[0]
        out.append(
            {
                "key": key,
                "sites": _sites_text(item["changes"], item["coupling"]),
                "label": patterns.label(item["changes"], item["coupling"]),
                "occupancy": item["changes"],
                "coupling": item["coupling"],
                "delta_atoms": patterns.delta_atoms(item["changes"]),
                "in_domain": _in_domain(domain, item["changes"], item["coupling"], patterns.native, site_maps),
                "n_structures": len(structures),
                "n_minima": len(found),
                "n_repeats": len(structures) - len(found),
                "starts_built": len(mine["starts"]),
                "starts_finished": mine["finished"],
                "started_directly": bool(mine["starts"]),
                # where its structures were built from: more than one parent or kind of start means
                # samples that did not all come from the same place
                "parents": sorted({s["parent"] for s in structures}),
                "start_families": len({(s["parent"], s["start_kind"]) for s in structures}),
                "lowest_energy_eV": lowest,
                # where the energy of the pattern comes from, and where that structure was built from:
                # two different things (a start built as another pattern can give a pattern its energy)
                "lowest": {
                    "campaign": first["campaign"],
                    "state_id": first["state_id"],
                    "how": first["how"],
                    "accepted": first["accepted"],
                    "parent": first["parent"],
                },
                "spread_eV": max(s["energy_eV"] for s in structures) - lowest,
                "campaigns": sorted({s["campaign"] for s in structures}),
                "minima": [
                    {
                        "energy_eV": m["energy_eV"],
                        "above_lowest_eV": round(m["energy_eV"] - lowest, 6),
                        "structures": [{"campaign": s["campaign"], "state_id": s["state_id"]} for s in m["members"]],
                    }
                    for m in found
                ],
                "structures": [
                    {
                        "campaign": s["campaign"],
                        "state_id": s["state_id"],
                        "built_as": s["built_as"],
                        "how": s["how"],
                        "accepted": s["accepted"],
                        "energy_eV": s["energy_eV"],
                        "above_lowest_eV": round(s["energy_eV"] - lowest, 6),
                        "minimum": s["minimum"],
                        "compared": s["compared"],
                        "parent": s["parent"],
                        "start_kind": s["start_kind"],
                        "reading_note": s["reading_note"],
                    }
                    for s in structures
                ],
            }
        )
    # by composition, then energy: the isomers of one composition together, lowest first
    out.sort(key=lambda p: (sorted(p["delta_atoms"].items()), p["lowest_energy_eV"], p["key"]))
    # Patterns that were built but hold no structure: every start relaxed into another pattern (the
    # pattern was visited and is no minimum of its own here), or a start has not finished yet.
    labels = {p["key"]: p["label"] for p in out}
    visited, waiting = [], []
    for key, item in sorted(built.items()):
        if key in by_key:
            continue
        entry = {
            "key": key,
            "sites": _sites_text(item["changes"], item["coupling"]),
            "label": patterns.label(item["changes"], item["coupling"]),
            "occupancy": item["changes"],
            "coupling": item["coupling"],
            "in_domain": _in_domain(domain, item["changes"], item["coupling"], patterns.native, site_maps),
            "starts_built": len(item["starts"]),
            "starts_finished": item["finished"],
        }
        if item["finished"] < len(item["starts"]):
            waiting.append(entry)
            continue
        went = {filed_under.get(start) for start in item["starts"]}
        entry["relaxed_into"] = sorted(labels[k] for k in went if k in labels)
        if None in went:
            entry["relaxed_into"].append("no pattern (see not_filed)")
        visited.append(entry)
    unfinished = {}
    for start in starts:
        if not start["finished"]:
            unfinished[start["campaign"]] = unfinished.get(start["campaign"], 0) + 1
    # The counts a statement about a search rests on, kept apart: a pattern can have been attempted
    # (built with a start) without holding a structure, and hold structures without having been
    # attempted (every one of them built as another pattern).
    observed_only = sum(1 for p in out if not p["started_directly"])
    counts = {
        "attempted": len(built),
        "observed": len(out),
        "known": len(built) + observed_only,
        "attempted_and_observed": len(out) - observed_only,
        "observed_only": observed_only,
        "attempted_only_every_start_elsewhere": len(visited),
        "attempted_only_waiting": len(waiting),
        "observed_with_unfinished_starts": sum(1 for p in out if p["starts_finished"] < p["starts_built"]),
    }
    record = {
        "campaigns": [Path(c).name for c in campaigns],
        "campaign_paths": [str(Path(c).resolve()) for c in campaigns],
        "sources": [fingerprint(c) for c in campaigns],
        "domain": domain,
        "translations": [t.round(6).tolist() for t in patterns.translations],
        "counts": counts,
        "patterns": out,
        "visited_without_structure": visited,
        "waiting": waiting,
        "n_structures": sum(p["n_structures"] for p in out),
        "n_minima": sum(p["n_minima"] for p in out),
        "n_repeats": sum(p["n_repeats"] for p in out),
        "how": {how: sum(1 for p in out for s in p["structures"] if s["how"] == how) for how in HOW},
        "copies": copies,
        "not_filed": not_filed,
        "unfinished": unfinished,
        "notes": notes,
    }
    if diagram is not None:
        record["diagram"] = group_diagram(record, campaigns, patterns, **diagram)
    return record


# ---------------------------------------------------------------------------
# The diagram of a group: every campaign of it in one surface Pourbaix diagram
# ---------------------------------------------------------------------------
DEFAULT_POTENTIAL_RANGE = (-0.5, 2.5)  # that of `mechanet pourbaix --potential`
SCENARIOS = {
    "accepted": "the structures collect accepts (those mechanet pourbaix uses)",
    "with_held": "with the held structures as well (except those whose reading rests on one number)",
}


def _references_of(campaign, config):
    """The references file a campaign names (``thermodynamics.references``): as given, or next to
    the campaign or its project; None when it names none or the file is not there."""
    name = (config.get("thermodynamics") or {}).get("references")
    if not name:
        return None
    for path in (Path(name), Path(campaign) / name, Path(campaign).parent / name):
        if path.is_file():
            return path
    return None


def thermo_settings(campaign, references=None):
    """What a diagram of a campaign's energies rests on besides the energies: temperature, pH,
    water pressure, the tabulated corrections, the activities and the references (by content)."""
    from .campaign import screening_corrections, water_pressure
    from .fileio import file_hash

    config = read_json(Path(campaign) / "config.json")
    thermo = config.get("thermodynamics") or {}
    path = Path(references) if references else _references_of(campaign, config)
    return {
        "temperature_K": float(thermo.get("temperature_K", 298.15)),
        "pH": float(thermo.get("pH", 0.0)),
        "water_equilibrium_pressure_bar": water_pressure(thermo),
        "electronic_mode_corrections": screening_corrections(thermo),
        "activities": thermo.get("activities") or {},
        "references_file": str(path.resolve()) if path and path.is_file() else None,
        "references_sha256": file_hash(path) if path and path.is_file() else None,
    }


def _release_steps(campaigns, patterns, keys, reactions, registry):
    """The steps between the patterns ``keys`` that give a reaction's product off, as `mechanet
    pourbaix` finds them for the intermediates of one campaign: the edges of every campaign's
    network, and the elementary steps the step rules propose between the patterns and their images
    under the lattice translations. [{"from", "to" (keys), "vector", "reaction", "species", "edge_id",
    "proposed"}], each step once."""
    from .energies import edge_vector
    from .pathways import product_release_steps

    nodes, owner = [], {}
    for key in keys:
        stored = json.loads(key)
        changes, coupling = dict(stored["occupancy"]), stored.get("coupling")
        nodes.append({"id": key, "occupancy": changes, "coupling": coupling})
        owner[key] = key
        seen = {json.dumps([sorted(changes.items()), sorted(coupling) if coupling else None])}
        for number, tr in enumerate(patterns.builder.translations):
            site_map = tr["site_map"]
            image = {site_map[site]: state for site, state in changes.items()}
            pair = [site_map[site] for site in coupling] if coupling else None
            text = json.dumps([sorted(image.items()), sorted(pair) if pair else None])
            if text in seen:
                continue
            seen.add(text)
            nodes.append({"id": f"{key}#{number}", "occupancy": image, "coupling": pair, "computed_by": key})
            owner[f"{key}#{number}"] = key
    found = {}
    for step in product_release_steps(campaigns[0], {"nodes": nodes, "edges": []}, registry, reactions):
        start, end = owner[step["from"]], owner[step["to"]]
        found.setdefault((start, end, json.dumps(step["vector"], sort_keys=True)), {**step, "from": start, "to": end})
    producing = [rx for rx in reactions if rx.marker_sign > 0]
    wanted = set(keys)
    for campaign in campaigns:
        network = read_json(Path(campaign) / "network.json")
        by_id = {node["id"]: node for node in network.get("nodes", [])}
        for edge in network.get("edges", []):
            vector = edge_vector(edge)
            rx = next((r for r in producing if r.advances(vector)), None)
            if rx is None or edge["from"] not in by_id or edge["to"] not in by_id:
                continue
            ends = [
                patterns.canonical(by_id[n].get("occupancy") or {}, by_id[n].get("coupling"))[0]
                for n in (edge["from"], edge["to"])
            ]
            if not set(ends) <= wanted or ends[0] == ends[1]:
                continue
            found.setdefault(
                (ends[0], ends[1], json.dumps(vector, sort_keys=True)),
                {
                    "edge_id": edge["id"],
                    "from": ends[0],
                    "to": ends[1],
                    "vector": vector,
                    "reaction": rx.name,
                    "species": rx.release,
                    "proposed": False,
                },
            )
    return list(found.values())


def _scenario(group, scenario, lines_of, window, margin, full, scale, pH, conditions):
    """One diagram of a group: which patterns are stable over ``full`` and which are candidates in
    ``window``, from the structures the scenario counts (:data:`SCENARIOS`)."""
    from .pourbaix import lower_envelope, release_downhill
    from .surfaces import candidates, lines_at

    def counted(structure):
        return structure["accepted"] or (scenario == "with_held" and not structure["reading_note"])

    lowest = {}
    for p in group["patterns"]:
        mine = sorted((s for s in p["structures"] if counted(s)), key=lambda s: (s["energy_eV"], s["campaign"]))
        if mine:
            lowest[p["key"]] = mine[0]
    reference = next((p for p in group["patterns"] if not p["occupancy"] and not p["coupling"]), None)
    if reference is None or reference["key"] not in lowest:
        return {
            "description": SCENARIOS[scenario],
            "missing": "the slab as given has no structure here: it anchors every formation free energy",
        }
    all_lines = lines_of(lowest, reference["key"])
    # as `mechanet pourbaix` does: a pattern that gives the product off without electron transfer,
    # downhill, is no resting surface and is left out (unless every one does)
    lines, notes = [line for line in all_lines if not line["transient"]], []
    if not lines:
        lines = list(all_lines)
        notes.append("Every pattern gives the product off downhill; all are shown.")
    shown = {line["node_id"] for line in lines}
    left_out = [
        {"sites": line["node_id"], "label": line["label"], **line["transient"]}
        for line in all_lines
        if line["node_id"] not in shown
    ]
    a, b = lines_at(lines, scale, conditions.nernst, pH)
    stable = [
        {
            "from_V": round(u_from, 6),
            "to_V": round(u_to, 6),
            "sites": lines[index]["node_id"],
            "label": lines[index]["label"],
            "electrons": lines[index]["electrons"],
        }
        for u_from, u_to, index in lower_envelope(a, b, *full)
    ]
    rows = candidates(lines, a, b, window, margin, full)
    by_sites = {line["node_id"]: line for line in lines}
    patterns = {p["sites"]: p for p in group["patterns"]}
    for row in rows:
        line, pattern = by_sites[row["node_id"]], patterns[row["node_id"]]
        ends = (
            (max(window[0], row["stable_from_V"]), min(window[1], row["stable_to_V"]))
            if row["stable_in_window"]
            else window
        )
        source = lowest[pattern["key"]]
        row.update(
            sites=row.pop("node_id"),
            composition=pattern["delta_atoms"],
            in_domain=pattern["in_domain"],
            energy_from={
                "campaign": source["campaign"],
                "state_id": source["state_id"],
                "how": source["how"],
                "accepted": source["accepted"],
            },
            structures=sum(1 for s in pattern["structures"] if counted(s)),
            releases_product_downhill=release_downhill(
                line["product_steps"], [(pH, u) for u in ends], scale, conditions.nernst
            ),
        )
        row.pop("surface", None)
    return {
        "description": SCENARIOS[scenario],
        "patterns_with_energy": len(all_lines),
        "lines": [
            {
                "sites": line["node_id"],
                "label": line["label"],
                "A_eV": line["A_eV"],
                "B_eV_per_V": line["B_eV_per_V"],
                "C_eV_per_pH": line["C_eV_per_pH"],
                "electrons": line["electrons"],
            }
            for line in all_lines
        ],
        "left_out": left_out,
        "stable": stable,
        "candidates": rows,
        "notes": notes,
    }


def group_diagram(
    group,
    campaigns,
    patterns,
    window,
    margin=None,
    scale="SHE",
    pH=None,
    references=None,
    potential_range=None,
):
    """The surface Pourbaix diagram of a group from all its campaigns, at the screening level of
    `mechanet pourbaix --screening`: the lowest 02_final E0 of each pattern plus the tabulated
    ZPE - TS per added atom, under the computational hydrogen electrode, at one pH.

    Drawn once per scenario (:data:`SCENARIOS`): from the structures `collect` accepts, and with
    the held ones as well. The thermodynamic settings are those of the group's first campaign
    (``references``: another references file; ``pH``: another pH); the settings of the other
    campaigns that differ are listed. Each candidate says whether it lies in the site states the
    coverage declares and which structure gives its energy.
    """
    from .energies import _electronic_correction, edge_vector, is_chemical, read_reference_file
    from .plugins import campaign_registry
    from .pourbaix import _plane
    from .reactions import SPECIES, electrons as vector_electrons
    from .surfaces import DEFAULT_MARGIN_EV
    from .thermo import DOWNHILL_TOLERANCE_EV, Conditions, reservoir_chemical_potentials

    settings = thermo_settings(campaigns[0], references)
    differ = {}
    for campaign in campaigns[1:]:
        mine = thermo_settings(campaign, references)
        for key, value in mine.items():
            if key != "references_file" and value != settings[key] and not (key == "pH" and pH is not None):
                differ.setdefault(key, []).append(Path(campaign).name)
    if pH is not None:
        settings["pH"] = float(pH)
    window = tuple(float(x) for x in window)
    span = tuple(float(x) for x in (potential_range or DEFAULT_POTENTIAL_RANGE))
    full = (min(span[0], window[0]), max(span[1], window[1]))
    scale = str(scale).upper()
    corrections = settings["electronic_mode_corrections"]
    out = {
        "level": "CHE_screening_final_E0_"
        + ("plus_tabulated_adsorbate_ZPE_TS" if corrections else "without_adsorbate_corrections"),
        "settings": settings,
        "settings_differ": differ,
        "scale": scale,
        "pH": settings["pH"],
        "window_V": list(window),
        "margin_eV": DEFAULT_MARGIN_EV if margin is None else float(margin),
        "potential_range_V": list(full),
        "notes": [],
        "warnings": [],
    }
    if differ:
        out["warnings"].append(
            "The campaigns do not share every thermodynamic setting; the diagram uses those of "
            f"{Path(campaigns[0]).name}: "
            + "; ".join(f"{key} differs in {', '.join(names)}" for key, names in sorted(differ.items()))
        )
    if settings["references_file"] is None:
        out["missing"] = (
            "no references file: set thermodynamics.references in project.yaml or pass --references "
            "(`mechanet references` writes a template)"
        )
        return out
    config = read_json(Path(campaigns[0]) / "config.json")
    registry = campaign_registry(campaigns[0], config=config)
    main = registry.reaction(config.get("reaction", "oer"))
    names, wanted = set(), set(main.formation_species)
    for campaign in campaigns:
        network = read_json(Path(campaign) / "network.json")
        names |= {c["reaction"] for c in network.get("cycles", []) if c.get("reaction")}
        for edge in network.get("edges", []):
            wanted |= set(edge_vector(edge))
    reactions = [main] + [registry.reaction(name) for name in sorted(names - {main.name})]
    needed = set()
    for name in wanted:
        needed |= set(SPECIES[name].references or (name,))
    if "O2" in wanted:
        needed.add("O2")
    reservoirs = reservoir_chemical_potentials(
        read_reference_file(settings["references_file"]),
        settings["temperature_K"],
        settings["water_equilibrium_pressure_bar"],
        needed=tuple(sorted(needed)),
    )
    out["warnings"] += list(reservoirs.get("warnings") or [])
    out["notes"] += list(reservoirs.get("notes") or [])
    if not reservoirs["valid"]:
        out["missing"] = "the reference chemical potentials are incomplete: " + "; ".join(reservoirs["errors"])
        return out
    if corrections and abs(settings["temperature_K"] - 298.15) > 0.5:
        out["warnings"].append(
            f"The screening corrections ({corrections}) are tabulated ZPE - TS values for 298.15 K; at "
            f"{settings['temperature_K']:g} K the TS part differs."
        )
    conditions = Conditions(settings["temperature_K"], 0.0, settings["activities"])
    by_key = {p["key"]: p for p in group["patterns"]}
    steps = _release_steps(campaigns, patterns, list(by_key), reactions, registry)

    def lines_of(lowest, reference):
        energy = {
            key: s["energy_eV"] + _electronic_correction(by_key[key]["delta_atoms"], corrections)
            for key, s in lowest.items()
        }
        product_steps = {}
        for step in steps:
            if step["from"] not in energy or step["to"] not in energy:
                continue
            a, b, c = _plane(step["vector"], reservoirs, conditions)
            product_steps.setdefault(step["from"], []).append(
                {
                    "edge_id": step["edge_id"],
                    "to": by_key[step["to"]]["sites"],
                    "reaction": step["reaction"],
                    "species": step["species"],
                    "proposed": step["proposed"],
                    "kind": "chemical" if is_chemical(step["vector"]) else "electrochemical",
                    "A_eV": a + energy[step["to"]] - energy[step["from"]],
                    "B_eV_per_V": b,
                    "C_eV_per_pH": c,
                }
            )
        lines = []
        for key in lowest:
            p = by_key[key]
            vector = main.formation_vector(p["delta_atoms"])
            a, b, c = _plane(vector, reservoirs, conditions)
            mine = product_steps.get(key, [])
            downhill = [s for s in mine if s["kind"] == "chemical" and s["A_eV"] <= DOWNHILL_TOLERANCE_EV]
            lines.append(
                {
                    "node_id": p["sites"],
                    "label": p["label"],
                    "A_eV": energy[key] - energy[reference] + a,
                    "B_eV_per_V": b,
                    "C_eV_per_pH": c,
                    "electrons": vector_electrons(vector),
                    "delta_atoms": p["delta_atoms"],
                    "product_steps": mine,
                    "transient": (
                        {
                            "to": downhill[0]["to"],
                            "deltaG_eV": downhill[0]["A_eV"],
                            "reason": f"bound {downhill[0]['species']} is given off downhill without electron "
                            f"transfer ({downhill[0]['A_eV']:+.3f} eV at every U and pH)",
                        }
                        if downhill
                        else None
                    ),
                }
            )
        return lines

    out["scenarios"] = {
        name: _scenario(group, name, lines_of, window, out["margin_eV"], full, scale, settings["pH"], conditions)
        for name in SCENARIOS
    }
    out["differences"] = _scenario_differences(out["scenarios"])
    return out


def _scenario_differences(scenarios):
    """What counting the held structures changes, in sentences: the stable surfaces, and the
    candidates (an empty list: nothing)."""
    first, second = scenarios["accepted"], scenarios["with_held"]
    if "missing" in first or "missing" in second:
        return []
    out = []
    sequence = [[s["sites"] for s in scenario["stable"]] for scenario in (first, second)]
    if sequence[0] != sequence[1]:
        out.append(
            "Counting the held structures changes the stable surfaces: "
            + " -> ".join(sequence[0])
            + " from the accepted structures, "
            + " -> ".join(sequence[1])
            + " with the held ones."
        )
    mine = [{row["sites"] for row in scenario["candidates"]} for scenario in (first, second)]
    if mine[1] - mine[0]:
        out.append("Counting the held structures adds the candidates " + ", ".join(sorted(mine[1] - mine[0])) + ".")
    if mine[0] - mine[1]:
        out.append(
            "Counting the held structures takes away the candidates " + ", ".join(sorted(mine[0] - mine[1])) + "."
        )
    return out


def build_record(
    project=None,
    campaigns=(),
    only=None,
    window=None,
    margin=None,
    scale="SHE",
    pH=None,
    references=None,
    potential_range=None,
):
    """The record of a project (and of any other campaigns named): a dict, see :func:`write_record`.

    ``project``: project.yaml or its folder (None: only ``campaigns``). ``only``: read these
    campaigns and no other (instead of every campaign of the project). Campaigns that have no
    tables of a collect yet are left out with the reason. The rest is split into groups of
    comparable campaigns (:func:`comparable_inputs`), each with its record. With ``window`` (lo,
    hi in V on ``scale``) each group also gets its surface Pourbaix diagram and the candidates
    in the window (:func:`group_diagram`).
    """
    from .project import find_project

    project_file = None
    if project is not None:
        project_file = find_project(project)
        if project_file is None:
            raise FileNotFoundError(f"No project.yaml in {project} or its parents")
    if only:
        folders, selection = [], "the campaigns named"
    else:
        folders = project_campaigns(project_file.parent) if project_file else []
        selection = "every campaign of the project" + (" and the campaigns named" if campaigns else "")
    for extra in [*(only or ()), *(campaigns or ())]:
        path = Path(extra)
        if not (path / "network.json").is_file():
            raise FileNotFoundError(f"{path} is not a campaign (no network.json)")
        if path.resolve() not in {f.resolve() for f in folders}:
            folders.append(path)
    if not folders:
        raise FileNotFoundError("No campaign to read: build one with `mechanet generate`, or name one with --campaign")
    diagram = None
    if window is not None:
        diagram = {
            "window": window,
            "margin": margin,
            "scale": scale,
            "pH": pH,
            "references": references,
            "potential_range": potential_range,
        }
    left_out, not_collected, groups = [], [], {}
    for folder in folders:
        try:
            inputs = comparable_inputs(folder)
        except (OSError, KeyError, ValueError) as error:
            left_out.append({"campaign": folder.name, "reason": f"cannot be read: {error}"})
            continue
        if not (folder / "analysis" / "states.json").is_file():
            not_collected.append(folder.name)
        groups.setdefault(_key_text(inputs), {"inputs": inputs, "campaigns": []})["campaigns"].append(folder)
    limits = limits_of(read_json(folders[0] / "config.json"))
    records = []
    for group in groups.values():
        record = _group_record(group["campaigns"], limits, diagram)
        record["inputs"] = group["inputs"]
        records.append(record)
    records.sort(key=lambda g: -len(g["campaigns"]))
    for group in records[1:]:
        first, mine = records[0]["inputs"], group["inputs"]
        group["differs_from_first"] = input_differences(first, mine)
    return {
        "schema_version": SCHEMA_VERSION,
        "written_utc": utc_now(),
        "project": str(project_file) if project_file else None,
        "selection": selection,
        "limits": limits,
        "groups": records,
        # campaigns without the tables of a collect: their starts count (as not finished), their
        # structures are not read
        "not_collected": not_collected,
        "left_out": left_out,
        "note": (
            "Every finished relaxation filed once: under the pattern of the sites it relaxed into (a pattern and "
            "its images under the lattice translations of the slab are one), then under the minimum it reached "
            "(energies, atoms and local moments within the limits). Energies are 02_final E0; only campaigns "
            "built from the same slab, sites and DFT inputs are compared (one group each)."
        ),
    }


def _csv(path, header, rows):
    with Path(path).open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows(rows)
    return str(path)


def _flag(value):
    """yes / no / empty (not known) for a column."""
    return "" if value is None else ("yes" if value else "no")


def _number(value, digits=6):
    return "" if value is None else f"{value:.{digits}f}"


PATTERN_COLUMNS = [
    "group",
    "sites",
    "pattern",
    "composition",
    "in_declared_states",
    "structures",
    "minima",
    "repeats",
    "starts_built",
    "starts_finished",
    "start_families",
    "lowest_energy_eV",
    "spread_eV",
    "lowest_how",
    "lowest_structure",
    "campaigns",
    "key",
]
STRUCTURE_COLUMNS = [
    "group",
    "sites",
    "campaign",
    "state_id",
    "built_as",
    "how",
    "accepted",
    "reading_note",
    "energy_eV",
    "above_lowest_eV",
    "minimum",
    "compared_with",
    "delta_E_meV",
    "max_shift_A",
    "max_moment_change_muB",
    "parent",
    "start_kind",
]
CANDIDATE_COLUMNS = [
    "group",
    "scenario",
    "rank",
    "sites",
    "pattern",
    "composition",
    "in_declared_states",
    "stable_in_window",
    "stable_from_V",
    "stable_to_V",
    "above_stable_eV",
    "closest_at_V",
    "lead_eV",
    "lead_over",
    "structures",
    "energy_from",
    "energy_how",
    "energy_accepted",
    "releases_product_downhill",
]


def write_record(record, out_dir):
    """Write record.json, patterns.csv (one row per pattern), structures.csv (one row per filed
    structure) and, when the record has diagrams, candidates.csv (one row per candidate of each
    scenario) into ``out_dir``; returns the paths."""
    from .surfaces import composition_text

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    write_json(out / "record.json", record, sort_keys=False)
    patterns, structures, candidates = [], [], []
    for number, group in enumerate(record["groups"], start=1):
        for p in group["patterns"]:
            lowest = p["lowest"]
            patterns.append(
                [
                    number,
                    p["sites"],
                    p["label"],
                    composition_text(p["delta_atoms"]),
                    _flag(p["in_domain"]),
                    p["n_structures"],
                    p["n_minima"],
                    p["n_repeats"],
                    p["starts_built"],
                    p["starts_finished"],
                    p["start_families"],
                    _number(p["lowest_energy_eV"]),
                    _number(p["spread_eV"]),
                    lowest["how"],
                    f"{lowest['campaign']}/{lowest['state_id']}",
                    " ".join(p["campaigns"]),
                    p["key"],
                ]
            )
            for s in p["structures"]:
                compared = s["compared"] or {}
                other = compared.get("with") or {}
                structures.append(
                    [
                        number,
                        p["sites"],
                        s["campaign"],
                        s["state_id"],
                        s["built_as"],
                        s["how"],
                        _flag(s["accepted"]),
                        _flag(s["reading_note"]),
                        _number(s["energy_eV"]),
                        _number(s["above_lowest_eV"]),
                        s["minimum"] + 1,
                        f"{other.get('campaign', '')}/{other.get('state_id', '')}" if other else "",
                        compared.get("delta_E_meV", ""),
                        compared.get("max_shift_A", ""),
                        "" if compared.get("max_moment_change_muB") is None else compared["max_moment_change_muB"],
                        s["parent"],
                        s["start_kind"],
                    ]
                )
        for name, scenario in ((group.get("diagram") or {}).get("scenarios") or {}).items():
            for row in scenario.get("candidates") or ():
                source = row["energy_from"]
                candidates.append(
                    [
                        number,
                        name,
                        row["rank"],
                        row["sites"],
                        row["label"],
                        composition_text(row["composition"]),
                        _flag(row["in_domain"]),
                        _flag(row["stable_in_window"]),
                        _number(row["stable_from_V"]),
                        _number(row["stable_to_V"]),
                        _number(row["above_stable_eV"]),
                        _number(row["closest_at_V"]),
                        _number(row["lead_eV"]),
                        row["lead_over"] or "",
                        row["structures"],
                        f"{source['campaign']}/{source['state_id']}",
                        source["how"],
                        _flag(source["accepted"]),
                        row["releases_product_downhill"] or "",
                    ]
                )
    files = [
        str(out / "record.json"),
        _csv(out / "patterns.csv", PATTERN_COLUMNS, patterns),
        _csv(out / "structures.csv", STRUCTURE_COLUMNS, structures),
    ]
    if any(group.get("diagram") for group in record["groups"]):
        files.append(_csv(out / "candidates.csv", CANDIDATE_COLUMNS, candidates))
    return files


def _why(row, range_lo, range_hi):
    """Why a pattern is a candidate, in words."""
    if not row["stable_in_window"]:
        return f"{row['above_stable_eV']:.2f} eV above the stable surface at {row['closest_at_V']:.2f} V"
    below, above = row["stable_from_V"] <= range_lo + 1e-9, row["stable_to_V"] >= range_hi - 1e-9
    if below and above:
        why = "stable throughout"
    elif below:
        why = f"stable up to {row['stable_to_V']:.2f} V"
    elif above:
        why = f"stable above {row['stable_from_V']:.2f} V"
    else:
        why = f"stable {row['stable_from_V']:.2f} to {row['stable_to_V']:.2f} V"
    if row["lead_eV"] is not None:
        why += f", ahead by at most {row['lead_eV']:.2f} eV"
    return why


def _diagram_text(diagram):
    """The diagram of a group as lines of text: the stable surfaces and the candidates of each
    scenario, and what counting the held structures changes."""
    lines = []
    lo, hi = diagram["window_V"]
    level = "energy + tabulated ZPE - TS" if "plus_tabulated" in diagram["level"] else "energy only"
    lines.append(
        f"  surface Pourbaix diagram of all its campaigns ({level}, relaxed energies), pH {diagram['pH']:g}, "
        f"vs {diagram['scale']}:"
    )
    if "missing" in diagram:
        lines.append(f"    not drawn: {diagram['missing']}")
        return lines + [f"    warning: {w}" for w in diagram["warnings"]]
    range_lo, range_hi = diagram["potential_range_V"]
    for name, scenario in diagram["scenarios"].items():
        lines.append(f"    {scenario['description']}:")
        if "missing" in scenario:
            lines.append(f"      not drawn: {scenario['missing']}")
            continue
        stable = scenario["stable"]
        parts = [f"{s['sites']} up to {s['to_V']:.2f} V" for s in stable[:-1]]
        parts.append(
            f"{stable[-1]['sites']} " + ("throughout" if len(stable) == 1 else f"above {stable[-1]['from_V']:.2f} V")
        )
        lines.append(f"      stable from {range_lo:g} to {range_hi:g} V: " + ", ".join(parts))
        if name != "accepted" and not diagram["differences"]:
            lines.append("      the same stable surfaces and candidates as from the accepted structures")
            continue
        lines.append(
            f"      candidates between {lo:g} and {hi:g} V (stable there, or within {diagram['margin_eV']:g} eV of "
            "the stable surface):"
        )
        width = max(len(row["sites"]) for row in scenario["candidates"])
        for row in scenario["candidates"]:
            flags = []
            if row["in_domain"] is False:
                flags.append("outside the declared site states")
            if not row["energy_from"]["accepted"]:
                flags.append("energy from a held structure")
            if row["releases_product_downhill"]:
                flags.append("gives the product off downhill")
            count = row["structures"]
            lines.append(
                f"        {row['rank']:>2}  {row['sites']:<{width}}  {_why(row, range_lo, range_hi)}"
                f"  ({count} structure{'' if count == 1 else 's'})" + "".join(f"  [{flag}]" for flag in flags)
            )
        for x in scenario["left_out"]:
            lines.append(f"      left out: {x['sites']}: {x['reason']}")
    for text in diagram["differences"]:
        lines.append(f"    {text}")
    lines += [f"    warning: {w}" for w in diagram["warnings"]]
    return lines


def record_text(record, files=()):
    """What `mechanet record` prints."""
    from .surfaces import composition_text

    lines = []
    head = record.get("project") or "the campaigns named"
    lines.append(f"Record of what {head} has computed ({record.get('selection', 'every campaign of the project')})")
    limits = record["limits"]
    lines.append(
        f"  same minimum: energies within {1000 * limits['energy_eV']:g} meV, every atom within "
        f"{limits['max_shift_A']:g} A, every local moment within {limits['moment_muB']:g} muB"
    )
    for entry in record["left_out"]:
        lines.append(f"  left out: {entry['campaign']} ({entry['reason']})")
    for name in record.get("not_collected") or ():
        lines.append(
            f"  not collected yet: {name} (its starts count as running, its structures are not read: run "
            "`mechanet collect` on it)"
        )
    several = len(record["groups"]) > 1
    for number, group in enumerate(record["groups"], start=1):
        lines.append("")
        if several:
            differs = group.get("differs_from_first")
            lines.append(
                f"Group {number} of {len(record['groups'])}"
                + (f", built with another {', '.join(differs)} than group 1" if differs else "")
                + " (energies of different groups are not compared):"
            )
        lines.append(f"  campaigns: {', '.join(group['campaigns'])}")
        how = group["how"]
        lines.append(
            f"  {group['n_structures']} finished structures filed: {how['own']} built as their pattern, "
            f"{how['arrived']} relaxed into another listed pattern, {how['held']} into a pattern their campaign "
            f"does not list" + (f", {how['decided']} by a review decision" if how["decided"] else "")
        )
        if group["copies"]:
            lines.append(f"  {len(group['copies'])} copies of a calculation of another campaign, each counted once")
        if group["not_filed"]:
            lines.append(f"  {len(group['not_filed'])} finished structures name no pattern (see record.json)")
        open_starts = sum(group["unfinished"].values())
        if open_starts:
            lines.append(f"  {open_starts} starts without a finished 02_final")
        counts = group["counts"]
        lines.append(
            f"  patterns: {counts['attempted']} attempted (built with a start), {counts['observed']} observed (hold a "
            f"structure), {counts['known']} known; {counts['observed_only']} observed only through starts built as "
            "another pattern"
        )
        if counts["attempted_only_every_start_elsewhere"]:
            lines.append(
                f"  {counts['attempted_only_every_start_elsewhere']} attempted patterns hold no structure: every start "
                "relaxed into another pattern"
            )
        if counts["attempted_only_waiting"]:
            lines.append(f"  {counts['attempted_only_waiting']} attempted patterns wait for a start to finish")
        if counts["observed_with_unfinished_starts"]:
            lines.append(f"  {counts['observed_with_unfinished_starts']} observed patterns still have a start running")
        lines.append(
            f"  {group['n_minima']} minima in the {counts['observed']} observed patterns; repeats of a minimum already "
            f"found: {group['n_repeats']}"
        )
        outside = [p["sites"] for p in group["patterns"] if p["in_domain"] is False]
        if group["domain"] is not None and outside:
            shown = ", ".join(outside[:6]) + (", ..." if len(outside) > 6 else "")
            lines.append(
                f"  outside the site states its coverage campaigns declare: {len(outside)} observed pattern"
                f"{'' if len(outside) == 1 else 's'} ({shown}); they compete in the diagram, and a search does not "
                "expand around them without a decision"
            )
        for note in group["notes"]:
            lines.append(f"  note: {note}")
        lines.append("")
        lines.append("  structures  minima  above the lowest of its composition (eV)  composition  sites")
        lowest = {}
        for p in group["patterns"]:
            composition = composition_text(p["delta_atoms"])
            base = lowest.setdefault(composition, p["lowest_energy_eV"])
            lines.append(
                f"  {p['n_structures']:10d}  {p['n_minima']:6d}  {p['lowest_energy_eV'] - base:39.3f}  "
                f"{composition:11s}  {p['sites']}"
            )
        if group.get("diagram"):
            lines.append("")
            lines += _diagram_text(group["diagram"])
    if files:
        lines.append("")
        lines.append("Written: " + ", ".join(files))
    return "\n".join(lines)


def register_command(subparsers, registry):
    p = subparsers.add_parser(
        "record",
        help="What a project has computed: every finished structure under the pattern and the minimum it reached",
        description=__doc__.split("\n\n")[0],
    )
    p.add_argument("project", nargs="?", help="project.yaml or its folder (default: found from here upwards)")
    p.add_argument(
        "--campaign",
        action="append",
        metavar="DIR",
        help="Also read this campaign (one outside the project folder); repeat for several",
    )
    p.add_argument(
        "--only",
        action="append",
        metavar="DIR",
        help="Read this campaign and no other, instead of every campaign of the project; repeat for several",
    )
    p.add_argument(
        "--out",
        help="Folder for record.json, patterns.csv, structures.csv and candidates.csv (default: <project>/record)",
    )
    p.add_argument(
        "--window",
        help="Potential window lo:hi (V, on --scale): also draw the surface Pourbaix diagram of each group from "
        "all its campaigns and list the candidates in the window (candidates.csv), once from the accepted "
        "structures and once with the held ones as well",
    )
    p.add_argument("--margin", type=float, default=None, help="Distance above the stable surface, eV (default 0.2)")
    p.add_argument("--scale", default="SHE", choices=["SHE", "RHE"], type=str.upper)
    p.add_argument(
        "--window-pH", type=float, default=None, help="pH of the diagram (default: the campaigns' thermodynamics.pH)"
    )
    p.add_argument(
        "--potential",
        default="-0.5:2.5",
        help="Potentials lo:hi (V) over which the stable surfaces are given (default -0.5:2.5)",
    )
    p.add_argument("--references", help="References file (default: thermodynamics.references of the campaigns)")
    p.set_defaults(handler=_cli)


def _cli(args, registry):
    from .pourbaix import _window
    from .project import find_project

    project = args.project
    if project is None and not (args.campaign or args.only):
        project = "."
    if project is not None and find_project(project) is None:
        raise FileNotFoundError(
            f"No project.yaml in {Path(project).resolve()} or its parents; name a campaign with --campaign or --only"
        )
    if args.window is None and (args.margin is not None or args.window_pH is not None or args.references):
        raise ValueError("--margin, --window-pH and --references set the diagram: give --window as well")
    record = build_record(
        project,
        args.campaign or (),
        only=args.only,
        window=_window(args.window, "window") if args.window else None,
        margin=args.margin,
        scale=args.scale,
        pH=args.window_pH,
        references=args.references,
        potential_range=_window(args.potential, "potential"),
    )
    if args.out:
        out = Path(args.out)
    elif record["project"]:
        out = Path(record["project"]).parent / RECORD_FOLDER
    else:
        out = Path.cwd() / RECORD_FOLDER
    files = write_record(record, out)
    return {**record, "files": files}, record_text(record, files)
