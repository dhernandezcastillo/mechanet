"""mechanet command line.

A study runs as::

    mechanet init slab.vasp            # inspect the slab, answer a few questions -> project.yaml
    mechanet generate                  # intermediates, steps, cycles and starting structures
    mechanet plan                      # what it will cost
    mechanet submit --pilot            # preview; --execute submits to SLURM
    mechanet submit --execute          # everything (repeat to continue interrupted states)
    mechanet collect && mechanet select && mechanet submit --selected --through freq --execute
    mechanet thermo                    # free energies, limiting potentials, Gmax(U)
    mechanet pathways --rank           # every cycle of the network, with the project's references
    mechanet report

Generation, preparation and analysis never submit a job; ``submit`` only previews unless
``--execute`` is given. Every command prints a readable summary, or JSON with ``--json``.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
from pathlib import Path

from . import __version__

THROUGH_CHOICES = ["loose", "final", "refine", "static", "freq"]
THROUGH_HELP = "Last stage to run (default: final); 'refine' exists only with frequency.central = refine"
STATUS_LISTS = ["finished", "running", "queued", "active", "continue", "attention", "not-started", "todo"]


# ---------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------


def _scalar(value):
    if isinstance(value, float):
        return f"{value:.6g}"
    if value is None:
        return "-"
    return str(value)


def render(value, indent=0, max_items=15):
    """Readable text for nested dicts and lists (long lists are shortened)."""
    pad = "  " * indent
    lines = []
    if isinstance(value, dict):
        for key, item in value.items():
            if isinstance(item, dict) and item:
                lines.append(f"{pad}{key}:")
                lines.append(render(item, indent + 1, max_items))
            elif isinstance(item, list) and item and any(isinstance(x, (dict, list)) for x in item):
                lines.append(f"{pad}{key}: ({len(item)})")
                lines.append(render(item, indent + 1, max_items))
            elif isinstance(item, list):
                shown = ", ".join(_scalar(x) for x in item[:max_items])
                more = f" ... (+{len(item) - max_items})" if len(item) > max_items else ""
                lines.append(f"{pad}{key}: [{shown}{more}]")
            else:
                lines.append(f"{pad}{key}: {_scalar(item)}")
    elif isinstance(value, list):
        for item in value[:max_items]:
            if isinstance(item, dict):
                text = ", ".join(
                    f"{k}={_scalar(v) if not isinstance(v, (dict, list)) else json.dumps(v)}" for k, v in item.items()
                )
                lines.append(f"{pad}- {text}")
            else:
                lines.append(f"{pad}- {_scalar(item)}")
        if len(value) > max_items:
            lines.append(f"{pad}... (+{len(value) - max_items} more; --json shows all)")
    else:
        lines.append(pad + _scalar(value))
    return "\n".join(line for line in lines if line != "")


def _plural(n, word, plural=None):
    """'1 state', '2 states' (``plural`` for irregular words)."""
    return word if n == 1 else (plural or word + "s")


def _table(rows, columns):
    if not rows:
        return "(none)"
    widths = [max(len(c), *(len(_scalar(r.get(c))) for r in rows)) for c in columns]
    out = ["  ".join(c.ljust(w) for c, w in zip(columns, widths)), "  ".join("-" * w for w in widths)]
    out += ["  ".join(_scalar(r.get(c)).ljust(w) for c, w in zip(columns, widths)) for r in rows]
    return "\n".join(line.rstrip() for line in out)


def _vector_text(vector):
    """'H2O -> H+ + e-' style text of a reservoir vector."""
    from .reactions import vector_text

    return vector_text(vector)


# ---------------------------------------------------------------------------
# Helpers shared by commands
# ---------------------------------------------------------------------------


def _campaign(args):
    from .campaign import find_campaign_dir

    return find_campaign_dir(getattr(args, "campaign", None))


# Commands that build their registry from a project file (or need none).
_PROJECT_COMMANDS = ("init", "inspect", "generate", "examples", "plugins")


def _command_registry(args, registry):
    """The registry with the plugin files of the campaign a command works on.

    A campaign built with plugins needs their reactions, reservoir species and families in
    every later command (``show-cycle`` of an HER campaign needs the H2 species, say).
    Commands that do not name or find a campaign keep the given registry.
    """
    from .campaign import find_campaign_dir
    from .plugins import campaign_plugin_files, default_registry

    if args.command in _PROJECT_COMMANDS or not hasattr(args, "campaign"):
        return registry
    try:
        campaign = find_campaign_dir(args.campaign)
    except (FileNotFoundError, OSError):
        return registry
    plugins = campaign_plugin_files(campaign)
    if not plugins:
        return registry
    try:
        return default_registry(plugins)
    except Exception as exc:  # noqa: BLE001 - most commands (submit, list, cleanup, ...) need no plugin
        print(
            f"warning: the campaign's plugin files could not be loaded ({exc}); continuing without them, so "
            "commands that need their reactions or species will fail",
            file=sys.stderr,
        )
        return registry


def default_references(campaign):
    """thermodynamics.references of a campaign (:func:`mechanet.campaign.default_references`)."""
    from .campaign import default_references as resolve

    return resolve(campaign)


def _selection_options(parser, pilot=True, selected=True):
    parser.add_argument("--states", help="Comma-separated state IDs (or @file)")
    parser.add_argument("--families", help="Every state used by these mechanism families")
    if pilot:
        parser.add_argument(
            "--pilot",
            action="store_true",
            help="The reference, one start per adsorbate type and the most crowded start",
        )
    if selected:
        parser.add_argument(
            "--selected", action="store_true", help="Only states listed in thermo_selection.json (written by `select`)"
        )


def _selection(args, campaign):
    from .campaign import selection

    return selection(
        campaign,
        getattr(args, "states", None),
        getattr(args, "families", None),
        getattr(args, "selected", False),
        getattr(args, "pilot", False),
    )


def _frequency_options(parser):
    parser.add_argument("--temperature", type=float, default=None)
    parser.add_argument(
        "--cutoff", type=float, default=None, help="Positive-frequency floor in cm^-1; 0 uses raw harmonic values"
    )
    parser.add_argument(
        "--imaginary-tolerance",
        type=float,
        default=None,
        help="Imaginary modes down to this magnitude (cm^-1) use the floor and are flagged; larger "
        "ones exclude the state (default: thermodynamics.imaginary_tolerance_cm1, 80)",
    )


def _floats(text):
    return [float(x) for x in str(text).split(",") if x.strip()] if text else None


# ---------------------------------------------------------------------------
# Commands
# ---------------------------------------------------------------------------


def cmd_inspect(args, registry):
    from .inspector import inspect_slab, summary
    from .fileio import write_json

    report = inspect_slab(
        args.slab,
        mask_path=args.mask,
        vacuum_axis=args.vacuum_axis,
        surface_sign=args.surface_sign,
        registry=registry,
    )
    if args.out:
        write_json(args.out, report)
    if args.site_map:
        from .sitemap import write_site_map
        from .structure import read_structure

        report["site_map"] = write_site_map(read_structure(args.slab), report, args.site_map)
    return report, summary(report) + (f"\n  site map: {report['site_map']['html']}" if args.site_map else "")


def cmd_init(args, registry):
    from .project import init_project

    result = init_project(
        args.slab,
        args.directory,
        name=args.name,
        reaction=args.reaction,
        scope=args.scope,
        cluster=args.cluster,
        job_script=args.job_script,
        incar_loose=args.incar_loose,
        incar_final=args.incar_final,
        kpoints=args.kpoints,
        preset=args.preset,
        frequency_mask=args.frequency_mask,
        plugins=args.plugin,
        interactive=False if args.yes else None,
        force=args.force,
        dft_u=args.dft_u,
        potcar_dir=args.potcar_dir,
        potcar_variants=args.potcar_variants,
        output=(lambda *a: print(*a, file=sys.stderr)) if getattr(args, "output_json", False) else print,
    )
    text = [
        f"wrote {result['project']} ({result['sites']} sites; families: {', '.join(result['families'])}; "
        f"protocol: {result['protocol']}; cluster: {result['cluster'] or 'not set'})",
        f"site map: {result['site_map']}",
        "next:",
    ] + [f"  {step}" for step in result["next"]]
    return result, "\n".join(text)


def _sites_that_differ_lines(report, on_surface):
    """The lines of `generate` on sites that count as the same and differ on the surface the starts
    are made from: which pairs, what differs, and the one line of project.yaml that computes each."""
    from .builder import SITES_DIFFER_A

    apart = on_surface.get("equivalent_sites_differ_by_A")
    pairs = on_surface.get("sites_that_differ") or []
    if apart is None or apart <= SITES_DIFFER_A or not pairs:
        return []
    which = "the relaxed surface" if on_surface.get("relaxed_surface_state") else "the slab as given"
    lines = [
        f"  SITES THAT COUNT AS THE SAME DIFFER on {which} (atoms up to {apart:.2f} A from where a lattice "
        f"translation puts them). Each intermediate on such a pair is computed once, on the first site:"
    ]
    for pair in pairs[:4]:
        who = " and ".join(pair["sites"]) if pair.get("sites") else "atoms of no site"
        lines.append(f"    {who}: {pair['what']}")
    if len(pairs) > 4:
        lines.append(f"    and {len(pairs) - 4} more (build_report.json: surface.sites_that_differ)")
    merged = report.get("symmetry_equivalent_nodes") or 0
    limit = on_surface.get("merge_sites_within_A")
    if limit is None:
        remedy = f"put `merge_sites_within_A: {SITES_DIFFER_A:g}` under `geometry:` in project.yaml"
    else:
        remedy = f"lower `geometry.merge_sites_within_A` (now {limit:g}) to {SITES_DIFFER_A:g}"
    lines.append(
        f"    If that difference matters for the chemistry (another hydrogen bond next to the site, say): {remedy} "
        "and run `mechanet generate` again into a new folder. A lattice translation under which the surface "
        f"differs then merges nothing, so every site it relates is computed: at most {merged} more "
        f"{_plural(merged, 'intermediate', 'intermediates')}. If the difference is only how a spectator happens "
        "to sit, leave it."
    )
    return lines


def _unused_translation_lines(report):
    """One line per lattice translation of the slab that merges no intermediates, with the reason
    (build_report.json: translation_symmetry.not_used)."""
    from .symmetry import closure_hint, tolerance_that_uses

    lines = []
    symmetry = report.get("translation_symmetry") or {}
    tolerance = symmetry.get("moment_tolerance_muB")
    gaps = [used.get("max_moment_difference_muB") or 0.0 for used in symmetry.get("translations") or []]
    if any(gaps):
        lines.append(
            f"  starting moments differ by up to {max(gaps):.3f} muB between atoms that a lattice translation of "
            f"the slab maps onto each other: within geometry.symmetry_moment_tolerance_muB = {tolerance:g} they "
            "count as the same, and intermediates on the sites such a translation relates are computed once"
        )
    for unused in symmetry.get("not_used") or []:
        shift = ", ".join(f"{x + 0.0:g}" for x in unused["fractional"])  # + 0.0: no "-0"
        line = (
            f"  a lattice translation of the slab ({shift} of its cell vectors) is not used: {unused['text']}. "
            "Intermediates on the sites it relates are computed one by one"
        )
        if unused["reason"] == "tolerance":
            line += (
                f" (a geometry.symmetry_tolerance_A above {tolerance_that_uses(unused['max_residual_A']):.3f} A uses "
                "it: right where the difference is the noise of a relaxation, wrong where the two parts of the slab "
                "differ)"
            )
        elif unused["reason"] == "closure":
            line += closure_hint(unused, symmetry["not_used"])
        elif unused["reason"] == "values" and tolerance is None:
            line += " (naming both atoms of every such pair with one moment, or neither, uses it)"
        lines.append(line)
    return lines


def _start_lines(report):
    """Lines of `generate` on the starts: those added for hydrogen-bond acceptors, a declared way
    of binding that gave no start, and settings of the orientation search that are not known."""
    lines = []
    kinds = report.get("start_kinds") or {}
    if kinds.get("hbond_acceptor_variants"):
        left = len(kinds.get("acceptors_in_reach_without_a_start") or [])
        added = kinds["starts_added_for_acceptors"]
        setting = f"hbond_acceptor_variants: {kinds['hbond_acceptor_variants']}"
        without = (
            f"{left} {_plural(left, 'neighbour', 'neighbours')} within reach got no start of their own "
            "(build_report.json: start_kinds)"
        )
        if added:
            lines.append(
                f"  {added} {_plural(added, 'start points', 'starts point')} at a neighbour that no other start of "
                f"the intermediate donates a hydrogen bond to ({setting})" + (f"; {without}" if left else "")
            )
        elif left:
            lines.append(f"  no start was added for the neighbours of a donor H ({setting}); {without}")
    not_built = report.get("binding_modes_not_built") or []
    if not_built:
        nearest = min(not_built, key=lambda entry: entry["missed_by_A"])
        contact = nearest["contact"]
        modes = sorted({mode.replace("_", "-") for entry in not_built for mode in entry["binding_modes"].values()})
        lines.append(
            f"  {len(not_built)} {_plural(len(not_built), 'intermediate has', 'intermediates have')} no "
            f"{' or '.join(modes)} start: every orientation comes closer to another atom than the minimum "
            f"distances allow. The nearest miss: {contact['a']} lies {contact['distance_A']:.2f} A from "
            f"{contact['b']}, {nearest['missed_by_A']:.2f} A inside the minimum (geometry.clash_floors_A). "
            + _plural(
                len(not_built), "It is computed from its other starts", "They are computed from their other starts"
            )
            + " (build_report.json: binding_modes_not_built)"
        )
    ignored = report.get("ignored_orientation_search_keys") or []
    if ignored:
        lines.append(
            "  WARNING: not a setting of the orientation search, so ignored: "
            + ", ".join(f"geometry.{key}" for key in ignored)
        )
    return lines


def _pair_lines(report):
    """The line of `generate` on the starts of coupled pairs (build_report.json: coupled_pairs): how
    many begin with an atom off the metals of its site and the key that builds them at bonding
    distance, or that they were built so."""
    lines = []
    pairs = report.get("coupled_pairs") or {}
    off = pairs.get("starts_with_an_atom_off_its_metals") or []
    if off and not pairs.get("bonded"):
        lines.append(
            f"  {len(off)} of the {pairs['starts']} starts of a coupled pair (the atoms of two sites bonded to each "
            f"other) {_plural(len(off), 'begins', 'begin')} with an atom farther from the metals of its site than "
            "counts as a bond in a start. A pair that relaxes onto its metals from there shows a contact its start "
            "did not have and waits for review. `coupled_pair_bonded: true` under `geometry:` in project.yaml builds "
            "a pair at bonding distance (`mechanet init` writes it into new projects)"
        )
    elif pairs.get("bonded"):
        text = (
            f"  the {pairs['starts']} {_plural(pairs['starts'], 'start')} of a coupled pair "
            f"{_plural(pairs['starts'], 'is', 'are')} built at bonding distance from the metals of the two sites"
        )
        lifted = len(pairs.get("built_lifted_for_want_of_a_bonded_start") or [])
        if lifted:
            text += (
                f"; for {lifted} {_plural(lifted, 'pair')} every such placement clashed with a neighbour, and "
                f"{_plural(lifted, 'it was', 'they were')} built lifted, as without the setting"
            )
        if off:
            text += (
                f"; {len(off)} {_plural(len(off), 'start begins', 'starts begin')} with an atom off the metals "
                "of its site (build_report.json: coupled_pairs)"
            )
        lines.append(text + " (geometry.coupled_pair_bonded)")
    return lines


def _cmd_generate_spin(args):
    """``generate --spin``: a spin campaign (:mod:`mechanet.spin`), or with --count what it would build."""
    from .project import generate

    for flag, value in (
        ("--coverage", args.coverage),
        ("--on", args.on),
        ("--from", args.source),
        ("--families", args.families),
        ("--build-known", args.build_known),
    ):
        if value:
            raise ValueError(f"{flag} does not go with --spin: a spin campaign starts finished structures again")
    report = generate(
        args.project,
        args.out,
        spin=args.spin,
        moments=args.moments,
        metals=args.metals,
        lower=args.lower,
        count=args.count,
    )
    if args.count:
        text = [report["spin"]["text"], "  nothing built (--count)"]
    else:
        spin = report["spin"]
        starts = sum(len(s.get("starts") or ()) for s in spin["structures"])
        sizes = "; ".join(f"{el} {','.join(f'{v:g}' for v in vals)}" for el, vals in spin["moments_muB"].items())
        text = [
            f"campaign: {report['campaign']}",
            f"  spin: {len(spin['structures'])} structures started again at their relaxed positions, {starts} starts "
            f"(metals {', '.join(spin['metals'])}; moments {sizes} muB"
            + ("; below the moment each has only" if spin["lower"] else "")
            + ")",
        ]
        for entry in spin["structures"]:
            if entry.get("not_started"):
                text.append(f"    {entry['structure']}: not started ({entry['not_started']})")
                continue
            varied = ", ".join(f"{x['atom']} {x['was_muB']:+.2f} -> {x['start_muB']:+g}" for x in entry["starts"])
            skipped = f"; {len(entry['skipped'])} sizes skipped" if entry.get("skipped") else ""
            text.append(
                f"    {entry['structure']} -> {entry['node_id']}: {len(entry['starts'])} starts ({varied}){skipped}"
            )
        for name in spin.get("sources", {}).get("not_collected") or ():
            text.append(f"  {name} has not been collected: its structures are not known until `mechanet collect`")
    text += [f"  WARNING: {w}" for w in report.get("warnings") or ()]
    return report, "\n".join(text)


def cmd_generate(args, registry):
    from .project import coverage_count, generate, known_surfaces

    if getattr(args, "spin", None):
        return _cmd_generate_spin(args)
    if getattr(args, "moments", None) or getattr(args, "metals", None) or getattr(args, "lower", False):
        raise ValueError("--moments, --metals and --lower go with --spin")
    if args.count and not args.coverage:
        raise ValueError("--count goes with --coverage or --spin: it counts what they would build")
    surfaces = list(args.on or [])
    if len(surfaces) > 1:
        if args.out:
            raise ValueError("--out names one folder: with several --on each campaign goes to <project>/on_NAME")
        if args.count:
            raise ValueError("--count takes one surface")
        reports, texts = [], []
        for surface in surfaces:
            args.on = [surface]
            report, text = cmd_generate(args, registry)
            reports.append(report)
            texts.append(text)
        return {"campaigns": reports}, "\n".join(texts)
    on = surfaces[0] if surfaces else None
    known = sources = None
    if args.coverage:
        if not args.build_known:
            known, sources = known_surfaces(args.project)
        found = coverage_count(args.project, on=on, source=args.source, known=known)
        if args.count:
            return {"coverage": found, "built": False}, found["text"] + "\n  nothing built (--count)"
        if not getattr(args, "output_json", False):
            # Said before the build, which can take minutes for hundreds of surfaces.
            print(found["text"], file=sys.stderr, flush=True)
    report = generate(
        args.project,
        args.out,
        families=args.families.split(",") if args.families else None,
        coverage=args.coverage,
        on=on,
        source=args.source,
        build_known=args.build_known,
        known=known,
        known_sources=sources,
    )
    keys = (
        "candidate_nodes",
        "computed_nodes",
        "symmetry_equivalent_nodes",
        "unique_initial_structures",
        "proposed_edges",
        "complete_stoichiometric_cycles",
        "symmetry_unique_cycles",
    )
    text = [f"campaign: {report['campaign']}"]
    if report.get("surface"):
        on_surface = report["surface"]
        text.append(f"  on the surface {on_surface['name']}: {on_surface['description']} ({on_surface['node_id']})")
        if on_surface.get("nodes_started_from_the_slab_as_given"):
            text.append(
                f"  {on_surface['nodes_started_from_the_slab_as_given']} intermediates start from the slab file as "
                "given: the adsorbates it carried sit where the file had them"
            )
        if on_surface["source_campaign"]:
            found = on_surface.get("found_in")
            started = (
                f"the surface and {on_surface['nodes_started_from_the_relaxed_surface'] - 1} new intermediates "
                f"start from the structure it was found in ({found['state_id']}, a start built as "
                f"{found['built_for']} that relaxed into it)"
                if found
                else f"{on_surface['nodes_started_from_the_relaxed_surface']} new intermediates start from the "
                f"relaxed surface ({on_surface['relaxed_surface_state']})"
                if on_surface["relaxed_surface_state"]
                else "the surface has no relaxed structure there yet, so new intermediates start from the slab"
            )
            copied_from = ", ".join(on_surface.get("imported_from_campaigns") or []) or on_surface["source_campaign"]
            text.append(
                f"  {on_surface['imported_states']} finished calculations of {on_surface['imported_nodes']} "
                f"intermediates copied from {copied_from}; {started}"
            )
            not_copied = on_surface.get("not_copied") or []
            became_other = sum(1 for entry in not_copied if "relaxed_into" in entry)
            if became_other:
                text.append(
                    f"  {became_other} finished {_plural(became_other, 'calculation was', 'calculations were')} not "
                    "copied: the relaxed structure is no longer the intermediate it was built as "
                    "(build_report.json: surface.not_copied)"
                )
            higher = sum(
                1 for entry in not_copied if entry.get("reason", "").startswith("a lower structure of this surface")
            )
            # an intermediate that starts from a lower structure found elsewhere (said with taken_over)
            elsewhere = sum(
                1
                for entry in not_copied
                if entry.get("reason", "").startswith("a lower structure of this intermediate")
            )
            if higher:
                text.append(
                    f"  {higher} finished {_plural(higher, 'calculation', 'calculations')} of the surface itself "
                    f"{_plural(higher, 'was', 'were')} not copied: the structure it starts from here lies lower "
                    "(surface.not_copied)"
                )
            unfinished = len(not_copied) - became_other - higher - elsewhere
            if unfinished:
                text.append(
                    f"  {unfinished} {_plural(unfinished, 'calculation that has', 'calculations that have')} not "
                    f"finished there {_plural(unfinished, 'was', 'were')} left behind: the intermediate has finished "
                    "ones, which were copied (surface.not_copied)"
                )
        anew = len(on_surface.get("started_anew") or [])
        if anew:
            text.append(
                f"  {anew} {_plural(anew, 'intermediate has', 'intermediates have')} no start next to the atoms of the "
                "surface as they are (an adsorbate of the surface is in the way): "
                f"{_plural(anew, 'it starts', 'they start')} from the slab, with every adsorbate placed anew "
                "(build_report.json: surface.started_anew)"
            )
        text += _sites_that_differ_lines(report, on_surface)
    if report.get("coverage"):
        text.append(f"  {report['coverage']['text']}")
    known = report.get("known_elsewhere") or {}
    if known.get("intermediates"):
        parts = [
            f"{known[key]} {what}"
            for key, what in (
                ("observed", "with a structure"),
                ("running", "still running"),
                ("elsewhere", "whose every start relaxed into another"),
            )
            if known.get(key)
        ]
        text.append(
            f"  {known['intermediates']} {_plural(known['intermediates'], 'surface was', 'surfaces were')} left out: "
            f"started or computed in another campaign of the project ({', '.join(parts)}); `mechanet record` "
            "shows them, --build-known builds them again"
        )
    for entry in known.get("sources", {}).get("not_comparable") or ():
        text.append(
            f"  not compared: {entry['campaign']} was built with another {', '.join(entry['differs'])}, so its "
            "surfaces are built here as if it did not exist"
        )
    for name in known.get("sources", {}).get("not_collected") or ():
        text.append(f"  {name} has not been collected: its starts count, run `mechanet collect` on it")
    for entry in [
        *(known.get("sources", {}).get("not_read") or ()),
        *((report.get("taken_over") or {}).get("sources", {}).get("not_read") or ()),
    ]:
        text.append(f"  not read: {entry['campaign']} ({entry['reason']})")
    taken = report.get("taken_over") or {}
    if taken.get("copied_states") and not report.get("surface"):
        text.append(
            f"  {taken['copied_states']} finished calculations of {taken['copied_intermediates']} intermediates "
            f"copied from {', '.join(taken['copied_from'])}"
        )
    found = taken.get("started_from_found") or []
    if found:
        text.append(
            f"  {len(found)} {_plural(len(found), 'intermediate starts', 'intermediates start')} from a lower "
            "structure that a start built as another intermediate relaxed into; "
            f"{_plural(len(found), 'its own calculations stay', 'their own calculations stay')} where they are "
            "(build_report.json: taken_over.started_from_found)"
        )
    for entry in taken.get("not_renamed") or ():
        text.append(
            f"  {entry['node_id']}: the lower structure {entry['structure']} could not be taken over "
            f"({entry['reason']}); its own calculations are used"
        )
    for entry in taken.get("sources", {}).get("not_comparable") or ():
        text.append(
            f"  not compared: {entry['campaign']} was built with another {', '.join(entry['differs'])}, so nothing "
            "of it is taken over"
        )
    for name in taken.get("sources", {}).get("not_collected") or ():
        text.append(
            f"  {name} has not been collected: nothing of it is taken over until `mechanet collect` has read it"
        )
    text += [f"  {k.replace('_', ' ')}: {report[k]}" for k in keys]
    text += _unused_translation_lines(report)
    text += _start_lines(report)
    text += _pair_lines(report)
    if report.get("limited_orientation_search"):
        limited = report["limited_orientation_search"]
        text.append(
            f"  {limited['nodes']} intermediates with more than {limited['all_orders_up_to']} adsorbates to orient "
            "were placed in two orders, not every order (build_report.json: limited_orientation_search)"
        )
    if report["nodes_without_viable_start"]:
        text.append(
            f"  intermediates without a clash-free start: {len(report['nodes_without_viable_start'])} "
            "(see rejected_placements.json)"
        )
    text += [f"  note: {note}" for note in report.get("notes", [])]
    text += [f"  WARNING: {w}" for w in report.get("warnings", [])]
    return report, "\n".join(text)


def cmd_plan(args, registry):
    from .campaign import plan

    result = plan(_campaign(args))
    n, runs = result["network"], result["dft_runs"]
    text = [
        f"{result['campaign']} ({result['reaction']}): {n['nodes']} intermediates ({n['computed_nodes']} computed, "
        f"{n['symmetry_images']} symmetry images), {n['edges']} steps, {n['cycles']} cycles "
        f"({n['symmetry_unique_cycles']} symmetry-unique)",
        "  cycles by family: " + ", ".join(f"{k} {v}" for k, v in n["cycles_by_family"].items()),
        f"  starting structures: {result['starts']}"
        + (
            f" ({len(result['nodes_without_start'])} "
            f"{_plural(len(result['nodes_without_start']), 'intermediate has', 'intermediates have')} none)"
            if result["nodes_without_start"]
            else ""
        ),
        f"  stages: {' -> '.join(result['protocol']['stages'])} (frequency.central = "
        f"{result['protocol']['frequency_central']})",
    ]
    text += [f"  {k}: {v}" for k, v in runs.items()]
    cost = result["cost"]
    text.append(
        f"  node-hours: {cost['node_hours_estimate']}"
        if cost["node_hours_estimate"] is not None
        else f"  node-hours: unknown. {cost['note']}"
    )
    text.append(f"  method card: {result['method_card']}")
    return result, "\n".join(text)


def cmd_list(args, registry):
    from .fileio import read_json

    campaign = _campaign(args)
    config = read_json(campaign / "config.json")
    nfree = int(config.get("frequency", {}).get("nfree", 2))
    rows = []
    used_by = {}  # a state copied from another campaign keeps the family that built it there
    if args.family:
        for node in read_json(campaign / "network.json").get("nodes", []):
            for sid in node.get("state_ids", []):
                used_by.setdefault(sid, set()).update(node.get("families") or [])
    for path in sorted((campaign / "states").glob("*/state.json")):
        meta = read_json(path)
        families = set(meta.get("family_aliases", [])) | {meta.get("family")}
        if path.with_name("imported.json").is_file():
            families |= used_by.get(meta["id"], set())  # here it belongs to the families that use it
        if args.family and args.family not in families:
            continue
        ndof = sum(sum(bool(v) for v in x) for x in meta["frequency_mobile"])
        rows.append(
            {
                "id": meta["id"],
                "family": meta.get("family"),
                "site": meta.get("site"),
                "atoms": len(meta["atom_ids"]),
                "frequency_dof": ndof,
                "displacements": nfree * ndof,
            }
        )
    shown = rows[: args.limit] if args.limit else rows
    result = {"total_matching": len(rows), "states": shown}
    text = _table(shown, ["id", "family", "site", "atoms", "frequency_dof", "displacements"])
    if len(shown) < len(rows):
        text += f"\n... {len(rows) - len(shown)} more (--limit 0 lists all)"
    return result, text


def cmd_show_cycle(args, registry):
    from .fileio import read_json
    from .notation import Notation, encodable, plain

    campaign = _campaign(args)
    network = read_json(campaign / "network.json")
    edges = {e["id"]: e for e in network["edges"]}
    cycle = next((c for c in network["cycles"] if c["id"] == args.cycle_id), None)
    extra = []
    if cycle is None and (campaign / "pathways" / "pathways.json").is_file():
        report = read_json(campaign / "pathways" / "pathways.json")
        cycle = next((c for c in report["cycles"] if c["id"] == args.cycle_id), None)
        extra = report.get("new_edges", [])
        edges.update({e["id"]: e for e in extra})
    if cycle is None:
        raise ValueError(f"Unknown cycle {args.cycle_id} (not in network.json or pathways/pathways.json)")
    steps = [edges[x] for x in cycle["edge_ids"]]
    try:
        from .plugins import campaign_registry

        names = campaign_registry(campaign)
    except Exception:  # noqa: BLE001 - titles fall back to the family names
        names = None
    notation = Notation.from_campaign(campaign, registry=names, network=network)
    notation.edges.update({e["id"]: e for e in extra})
    view = notation.cycle(cycle)
    ascii = not encodable(sys.stdout, "μ₆→⁺")
    text = plain if ascii else str
    family = cycle.get("family") or ", ".join(cycle.get("families", []))
    lines = [
        f"{cycle['id']}: {text(view['title'])}"
        + (f" ({text(view['variant'])})" if view.get("variant") else "")
        + f"  [{family}; {cycle.get('reaction', network.get('reaction', 'oer'))}]"
    ]
    if view["sources"]:
        lines.append(text(f"  {view['sources']}"))
    if view["site_legend"]:
        lines.append(text("  sites: " + "; ".join(view["site_legend"])))
    equations = notation.cycle_lines(view, ascii=ascii, steps_only=True)
    by_id = {e["id"]: e for e in steps}
    for line, step in zip(equations, view["steps"]):
        edge = by_id.get(step["edge_id"]) or edges[step["edge_id"]]
        note = (edge.get("notes") or [None])[0]
        lines.append(line)
        lines.append(f"       {step['from']} -> {step['to']}" + (f"   [{text(note)}]" if note else ""))
    if view["symmetry_equivalent_cycles"]:
        lines.append("  symmetry-equivalent: " + ", ".join(view["symmetry_equivalent_cycles"]))
    out = {"cycle": cycle, "steps": steps, "readable": view}
    analysis = campaign / "analysis"
    if (analysis / "thermodynamics.json").is_file() and (analysis / "states.json").is_file():
        from .magnetism import MomentTracker, flag_text, moments_table

        tracker = MomentTracker.from_analysis(campaign, analysis, network, read_json(analysis / "thermodynamics.json"))
        moments = tracker.cycle(view["node_ids"])
        out["moments"] = moments
        labels = dict(zip(view["node_ids"], (lab.replace(" · ", "·") for lab in view["labels"])))

        def label(node_id):
            return text(labels.get(node_id) or notation.label(node_id))

        if moments["status"] != "not_available":
            lines.append(f"  local moments (muB, {tracker.stage}); spin check: {moments['status'].replace('_', ' ')}")
            lines += ["    " + line for line in moments_table(moments, label)]
            lines += [f"    flag: {flag_text(flag, label)}" for flag in moments["flags"][:8]]
            if len(moments["flags"]) > 8:
                lines.append(f"    ... {len(moments['flags']) - 8} more flags")
            lines += [
                f"    no moments for {label(m['node_id'])}: {m['reason']}"
                + ("; `mechanet review` shows why" if "accepted energy" in str(m["reason"]) else "")
                for m in moments["missing"]
            ]
        from .tautomers import CYCLE_STATUS_TEXT, TautomerCheck, cycle_text

        thermo = read_json(analysis / "thermodynamics.json")
        tautomers = TautomerCheck.from_analysis(campaign, analysis, network, thermo).cycle(view["node_ids"])
        out["tautomers"] = tautomers
        if tautomers["status"] != "not_available":
            lines.append(f"  shared protons: {CYCLE_STATUS_TEXT[tautomers['status']]}")
            lines += ["    " + line for line in cycle_text(tautomers, label)]
            if tautomers["status"] == "needs_review":
                lines.append(
                    "    the step energies between these intermediates may contain the energy between two tautomers"
                )
        stamp = (analysis / "thermodynamics.json").stat().st_mtime
        if any(p.stat().st_mtime > stamp for p in (campaign / "states").glob("*/review.json")):
            lines.append("  note: a review.json changed after the last thermo; run mechanet thermo again to use it")
    return out, "\n".join(lines)


def cmd_status(args, registry):
    from .notation import encodable
    from .status import campaign_status, state_list, status_text, write_status_page

    campaign = _campaign(args)
    result = campaign_status(campaign, through=args.through, slurm=not args.no_slurm)
    if args.list:
        ids = state_list(result, args.list)
        return {"group": args.list, "state_ids": ids}, "\n".join(ids)
    page = None
    if not args.no_html:
        page = write_status_page(result, campaign / "status.html")
        result["page"] = str(page)
    ascii = not encodable(sys.stdout, "μ₆→✓")
    return result, status_text(result, show_cycles=args.cycles, html_path=page, ascii=ascii)


def cmd_cycles(args, registry):
    from .fileio import read_json

    campaign = _campaign(args)
    network = read_json(campaign / "network.json")
    rows = []
    for cycle in network["cycles"]:
        if args.family and cycle.get("family") != args.family:
            continue
        if args.unique and not cycle.get("symmetry_representative", True):
            continue
        rows.append(
            {
                "id": cycle["id"],
                "family": cycle.get("family"),
                "reaction": cycle.get("reaction", "oer"),
                "steps": len(cycle["edge_ids"]),
                "symmetry_representative": cycle.get("symmetry_representative", True),
                "all_starts_built": cycle.get("geometry_complete"),
            }
        )
    shown = rows[: args.limit] if args.limit else rows
    text = _table(shown, ["id", "family", "reaction", "steps", "symmetry_representative", "all_starts_built"])
    if len(shown) < len(rows):
        text += f"\n... {len(rows) - len(shown)} more (--limit 0 lists all)"
    return {"total_matching": len(rows), "cycles": shown}, text


def cmd_validate(args, registry):
    from .validation import validate_campaign

    result = validate_campaign(_campaign(args))
    text = (
        f"{'valid' if result['valid'] else 'INVALID'}: {result['n_states']} states, {result['n_nodes']} nodes, "
        f"{result['n_edges']} edges, {result['n_cycles']} cycles; {len(result['errors'])} error(s), "
        f"{len(result['warnings'])} warning(s)"
    )
    text += "".join(f"\n  ERROR {e}" for e in result["errors"][:20])
    text += "".join(f"\n  warning {w}" for w in result["warnings"][:10])
    if len(result["warnings"]) > 10:
        text += f"\n  ... {len(result['warnings']) - 10} more warnings in validation.json"
    return result, text, 0 if result["valid"] else 2


def cmd_prepare(args, registry):
    from .runner import prepare

    campaign = _campaign(args)
    result = prepare(campaign, selection=_selection(args, campaign), with_potcars=args.potcars, limit=args.limit)
    out = {
        "count": result["count"],
        "submitted": result["submitted"],
        "first_prepared": result["prepared"][:5],
        "note": result.get("note") or "Stage plans are in each state's plan.json; nothing was submitted.",
        "warnings": result.get("warnings") or [],
    }
    text = (
        f"prepared {result['count']} state(s); nothing was submitted.\n"
        + _table(result["prepared"][:10], ["state_id", "potcar_ready"])
        + (f"\n... {result['count'] - 10} more" if result["count"] > 10 else "")
        + (f"\nNOTE: {result['note']}" if result.get("note") else "")
        + _kept_copies_text(result.get("copies_kept") or [])
        + "".join(f"\nWARNING: {w}" for w in result.get("warnings") or [])
    )
    if result.get("copies_kept"):
        out["copies_kept"] = result["copies_kept"]
    return out, text


def _kept_copies_text(kept):
    """The copied calculations prepare kept with the settings they were prepared with, in one line."""
    if not kept:
        return ""
    tags = sorted({tag for entry in kept for tag in entry["tags"]})
    return (
        f"\nNOTE: {len(kept)} copied {_plural(len(kept), 'calculation keeps', 'calculations keep')} the settings "
        f"{_plural(len(kept), 'it was', 'they were')} prepared with. "
        f"{_plural(len(kept), 'It differs', 'They differ')} from this campaign's only in "
        + (", ".join(tags) or "what follows from such tags")
        + ", which leave the energy surface alone, so the energies compare; a later stage of "
        f"{_plural(len(kept), 'it', 'them')} runs with those settings (plan.json of each)."
    )


def cmd_submit(args, registry):
    from .slurm import submit

    campaign = _campaign(args)
    chosen = _selection(args, campaign)
    if args.execute:
        from .campaign import freeze_method_card

        freeze_method_card(campaign)
    result = submit(
        campaign,
        selection=chosen,
        limit=args.limit,
        through=args.through,
        execute=args.execute,
        retry=args.retry,
        max_active=args.max_active,
        refill=args.refill,
    )
    text = _submit_text(result, args)
    if result.get("error"):
        return result, text + f"\nERROR: {result['error']}", 2
    return result, text


SUBMIT_ORDER = ("submitted", "dry_run", "submission_failed", "submission_unknown", "deferred")


def _refill_text(record):
    """The refill `submit --refill --execute` set up, in one line (the record is in refill.json)."""
    if not record.get("enabled"):
        return record.get("note") or record.get("disabled_reason") or "off"
    stages = record.get("states_by_final_stage") or {}
    count = record.get("n_states", 0)
    if len(stages) == 1:
        through = f" through {next(iter(stages))}"
    else:
        through = " (" + ", ".join(f"{n} through {stage}" for stage, n in sorted(stages.items())) + ")"
    who = (
        "`mechanet refill --tick` submits the next ones"
        if record.get("submit_from") == "login"
        else "each job that ends submits the next ones"
    )
    return (
        f"on for {count} {_plural(count, 'state')}{through if stages else ''}, job cap {record.get('max_active')}; "
        f"{who} (`mechanet refill` shows it)"
    )


def _submit_text(result, args):
    """A compact summary of `submit`: counts, one row per state that matters, notes."""
    from .slurm import ATTENTION_STATUSES

    jobs = result["jobs"]
    counts = ", ".join(f"{n} {status}" for status, n in sorted(result["summary"].items(), key=lambda kv: -kv[1]))
    head = f"{'submit' if args.execute else 'preview'}: {result['count']} state(s): {counts or 'none'}"
    if result.get("max_active") is not None:
        active = result.get("active_jobs")
        head += f"; job cap {result['max_active']}" + (f" ({active} active)" if active is not None else "")
    if result.get("displacements_remaining"):
        head += f"; {result['displacements_remaining']} displacements left"

    def rank(entry):
        status = entry["status"]
        if status in SUBMIT_ORDER:
            return SUBMIT_ORDER.index(status)
        return len(SUBMIT_ORDER) + (0 if status in ATTENTION_STATUSES else 1)

    shown = [e for e in sorted(jobs, key=rank) if e["status"] != "skipped_complete"]
    rows = [
        {
            "state": e["state_id"],
            "status": e["status"],
            "next stage": e.get("stage", "-"),
            "through": e["through"],
            "job": e.get("job_id", ""),
            "note": str(e.get("reason") or e.get("warning") or e.get("error") or "")[:90],
        }
        for e in shown[:25]
    ]
    lines = [head]
    if rows:
        columns = ["state", "status", "next stage", "through", "job", "note"]
        lines.append(_table(rows, [c for c in columns if c in ("state", "status") or any(r[c] for r in rows)]))
    if len(shown) > 25:
        lines.append(f"... {len(shown) - 25} more (--json shows all)")
    complete = result["summary"].get("skipped_complete", 0)
    if complete:
        lines.append(f"{complete} state(s) already complete through the requested stage.")
    for key in ("refill_paused", "refill_changed", "stopped", "refill", "note"):
        if result.get(key):
            value = _refill_text(result[key]) if isinstance(result[key], dict) else result[key]
            lines.append(f"{key.replace('_', ' ')}: {value}")
    lines += [f"WARNING: {w}" for w in result.get("warnings") or []]
    if result.get("attention"):
        lines.append(f"NOTE: {len(result['attention'])} state(s) need a decision:")
        lines += [f"  {e['state_id']} ({e['status']}): {e.get('reason', '')}" for e in result["attention"][:10]]
        if len(result["attention"]) > 10:
            lines.append(f"  ... {len(result['attention']) - 10} more (--json shows all)")
    deferred = result["summary"].get("deferred", 0)
    if deferred and args.execute and not result.get("error"):
        lines.append(
            f"NOTE: {deferred} state(s) wait for a free slot under the job cap ({result['max_active']}); "
            + ("finishing jobs submit them (refill)." if args.refill else "repeat this command later, or add --refill.")
        )
    if not args.execute:
        lines.append("Preview only: add --execute to submit.")
    return "\n".join(lines)


def cmd_refill(args, registry):
    from .slurm import clear_refill, refill_status, refill_tick, set_refill

    campaign = _campaign(args)
    if args.clear:
        if args.max_active is not None or args.submit_from is not None:
            raise ValueError("--clear cannot be combined with other options")
        result = clear_refill(campaign)
    elif args.tick:
        if args.max_active is not None or args.submit_from is not None:
            set_refill(campaign, max_active=args.max_active, submit_from=args.submit_from)
        result = refill_tick(campaign)
        if result.get("error"):
            return result, render(result) + f"\nERROR: {result['error']}", 2
    elif args.off or args.on or args.max_active is not None or args.submit_from is not None:
        result = set_refill(
            campaign,
            enabled=True if args.on else False if args.off else None,
            max_active=args.max_active,
            submit_from=args.submit_from,
        )
    else:
        result = refill_status(campaign)
    return result, render(result)


def cmd_resolve(args, registry):
    from .slurm import resolve_submission

    result = resolve_submission(_campaign(args), args.state_id, job_id=args.job_id, not_submitted=args.not_submitted)
    return result, render(result)


def cmd_cleanup(args, registry):
    from .runner import cleanup

    campaign = _campaign(args)
    result = cleanup(campaign, selection=_selection(args, campaign), execute=args.execute)
    result["note"] = (
        "Deleted the listed files."
        if args.execute
        else "Dry run: nothing deleted; repeat with --execute to delete the listed files."
    )
    return result, render({k: v for k, v in result.items() if k != "states"})


def cmd_run_state(args, registry):
    from .runner import run_state

    result = run_state(args.state_dir, through=args.through, execute=args.execute, retry=args.retry)
    return result, render(result)


def _candidate_nodes(campaign, path):
    """Node IDs of a candidates.csv of `mechanet pourbaix --window` (default: the campaign's last one)."""
    import csv

    source = Path(path) if path else Path(campaign) / "pourbaix" / "candidates.csv"
    if not source.is_file():
        raise FileNotFoundError(
            f"No candidates file {source}: run `mechanet pourbaix --window LO:HI` first (with --screening "
            "before any frequency calculation)"
        )
    with source.open(newline="", encoding="utf-8") as stream:
        found = [row["node_id"] for row in csv.DictReader(stream) if row.get("node_id")]
    if not found:
        raise ValueError(f"{source} lists no candidate")
    return found


def cmd_select(args, registry):
    from .analysis import select_for_thermo
    from .campaign import _ids

    extra = {"cycles": _ids(args.cycles)} if args.cycles else {}
    if args.families:
        extra["families"] = _ids(args.families)
    if args.keep_duplicates:
        extra["keep_duplicates"] = True
    listed = list(_ids(args.nodes)) if args.nodes else []
    if args.candidates is not None:
        listed += _candidate_nodes(_campaign(args), args.candidates)
    if listed:
        extra["nodes"] = sorted(set(listed))
    result = select_for_thermo(
        _campaign(args),
        energy_window_eV=args.window,
        max_variants_per_node=args.max_per_node,
        include_partial=args.include_partial,
        **extra,
    )
    text = (
        f"selected {result['n_selected']} state(s) for the later stages (thermo_selection.json); "
        f"{len(result['waiting_nodes'])} node(s) wait for 02_final results, "
        f"{len(result['unresolved_nodes'])} have no accepted variant"
    )
    reference = (result.get("criteria") or {}).get("reference_surface")
    if reference and reference not in listed:
        text += (
            f"\n  with the reference surface ({reference}): every formation energy is counted from it, so its free "
            "energy is needed too"
        )
    merged = result.get("duplicates_merged") or []
    if merged:
        text += (
            f"\n  {len(merged)} {_plural(len(merged), 'variant')} relaxed into the same minimum as a lower one and "
            "{} not selected (--keep-duplicates selects them):".format("is" if len(merged) == 1 else "are")
        )
        for dup in merged[:10]:
            moment = dup.get("max_moment_change_muB")
            text += (
                f"\n    {dup['state_id']} = {dup['same_as']}: dE {dup['delta_E_meV']:.1f} meV, largest shift "
                f"{dup['max_shift_A']:.3f} A" + (f", moments within {moment:.2f} muB" if moment is not None else "")
            )
        if len(merged) > 10:
            text += f"\n    ... {len(merged) - 10} more (thermo_selection.json, duplicates_merged)"
    several = result.get("nodes_with_several_magnetic_solutions") or []
    if several:
        lines = [
            text,
            f"  variants of {len(several)} {_plural(len(several), 'intermediate')} converged to different "
            "magnetic solutions (02_final moments):",
        ]
        for entry in result["nodes"]:
            if entry["node_id"] not in several:
                continue
            solutions = entry["magnetic_solutions"]
            others = "; ".join(
                f"{', '.join(s['state_ids'])} +{s['relative_eV']:.3f} eV ("
                + ", ".join(
                    f"{d['element']} {d['atom_id']} {d['lowest_muB']:+.1f} -> {d['this_muB']:+.1f}"
                    for d in s["differs_from_lowest"][:2]
                )
                + ")"
                for s in solutions[1:]
            )
            lines.append(f"    {entry['node_id']}: lowest {', '.join(solutions[0]['state_ids'])}; {others}")
        text = "\n".join(lines[:12] + ([f"    ... {len(several) - 10} more"] if len(several) > 10 else []))
    return result, text


def cmd_collect(args, registry):
    from .analysis import collect

    result = collect(
        _campaign(args),
        out_dir=args.out,
        temperature_K=args.temperature,
        low_frequency_cutoff_cm1=args.cutoff,
        imaginary_tolerance_cm1=args.imaginary_tolerance,
    )
    out = {
        "out_dir": result["out_dir"],
        "summary": result["summary"],
        "files": ["states.csv", "states.json", "magnetic_moments.csv", "frequencies.csv", "qc.json"],
    }
    s = result["summary"]
    lines = [
        f"collected {s['n_states']} {_plural(s['n_states'], 'state')} into {result['out_dir']}",
        f"  valid: {s['n_final_valid']} 02_final relaxations, {s['n_electronic_valid']} electronic energies, "
        f"{s['n_free_energy_valid']} free energies (05_freq)",
        f"  not run yet: {s['n_not_run']}; relaxed into another intermediate: {s['n_reassigned_to_other_node']}",
    ]
    moved = sorted((s.get("reassigned_states") or {}).items())
    lines += [f"    {state} -> {node}" for state, node in moved[:10]]
    if len(moved) > 10:
        lines.append(f"    ... {len(moved) - 10} more in qc.json")
    out["not_accepted"] = _not_accepted(_campaign(args), result.get("states") or [])
    if out["not_accepted"]:
        lines.append(_review_hint(out["not_accepted"]))
    warned = sum(1 for row in result.get("states") or [] if row.get("warnings"))
    if warned:
        # the warnings of a state are in the tables only: say that there are some
        out["states_with_warnings"] = warned
        lines.append(
            f"  {warned} {_plural(warned, 'state has', 'states have')} warnings (states.csv, column `warnings`), "
            "for example a magnetic state that changed at a restart, an electronic loop that did not converge or "
            "a smearing entropy above the limit"
        )
    close = _accepted_with_notes(_campaign(args), result.get("states") or [])
    if close:
        # accepted, and the reading rests on one number: review says which
        out["accepted_close_to_a_limit"] = close
        lines.append(
            f"  {close} accepted {_plural(close, 'structure has', 'structures have')} a distance close to a limit "
            "of the checks (between the two limits of a bond, or a molecule that nearly counts as formed); "
            "`mechanet review` lists them"
        )
    placed = _read_by_position(_campaign(args), result.get("states") or [])
    if placed:
        # atoms changed places and the sites were read by the atom that sits on each: review says where
        out["read_by_position"] = placed
        lines.append(
            f"  {placed} finished {_plural(placed, 'structure was', 'structures were')} read by where the atoms are, "
            "not by their names (atoms changed places); `mechanet review` says which, and what each counts for"
        )
    if s.get("energy_source"):
        lines.append(f"  energies: {s['energy_source']}")
    lines += [f"  note: {note}" for note in s.get("protocol_notes") or []]
    if s.get("limitations"):
        lines.append("  limits: " + " ".join(s["limitations"]))
    lines.append("  files: states.csv (each state, and why it is not valid), " + ", ".join(out["files"][1:]))
    return out, "\n".join(lines)


def _read_by_position(campaign, rows):
    """How many finished structures had their sites read by the atom that sits on each (collect rows:
    ``read_by_position``), whatever they count for: those `mechanet review` names."""
    from .review import stage_status

    return sum(
        1
        for row in rows
        if row.get("read_by_position") and stage_status(Path(campaign) / "states" / row["state_id"]) == "complete"
    )


def _not_accepted(campaign, rows):
    """How many finished structures give no energy to their own intermediate (collect rows)."""
    from .review import NOT_ACCEPTED, classify, stage_status

    return sum(
        1
        for row in rows
        if classify(row)[0] in NOT_ACCEPTED and stage_status(Path(campaign) / "states" / row["state_id"]) == "complete"
    )


def _accepted_with_notes(campaign, rows):
    """How many finished structures are accepted for their own intermediate with a note on a number
    close to a limit of the checks (collect rows: ``reading_notes``): those `mechanet review` lists
    in its section on them."""
    from .review import classify, stage_status

    return sum(
        1
        for row in rows
        if row.get("reading_notes")
        and classify(row)[0] == "accepted"
        and stage_status(Path(campaign) / "states" / row["state_id"]) == "complete"
    )


def _read_states(path):
    """The state rows of a states.json written by collect, or [] when it cannot be read."""
    try:
        data = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return []
    rows = data.get("states", []) if isinstance(data, dict) else data
    return [r for r in rows if isinstance(r, dict) and "state_id" in r and "node_id" in r]


def _review_hint(count):
    return (
        f"  {count} finished {_plural(count, 'structure')} gave no energy to {'its' if count == 1 else 'their'} own "
        "intermediate; `mechanet review` shows why and what to do"
    )


def cmd_review(args, registry):
    from .notation import encodable
    from .review import decide, decision_text, review_report, review_text

    campaign = _campaign(args)
    if args.discover or args.undiscover:
        from .discovered import discover, discover_text, undiscover, undiscover_text

        if args.discover:
            result = discover(campaign, args.discover[0], args.discover[1])
            return result, discover_text(result)
        result = undiscover(campaign, args.undiscover)
        return result, undiscover_text(result)
    if args.accept or args.assign or args.clear:
        if args.accept:
            result = decide(campaign, args.accept[0], accept=args.accept[1], registry=registry)
        elif args.assign:
            result = decide(campaign, args.assign[0], assign=args.assign[1:], registry=registry)
        else:
            result = decide(campaign, args.clear, clear=True, registry=registry)
        return result, decision_text(result)
    report = review_report(campaign, registry=registry)
    return report, review_text(report, ascii=not encodable(sys.stdout, "μ₆→–"))


def cmd_thermo(args, registry):
    from .analysis import analyze_thermodynamics

    campaign = _campaign(args)
    references = args.references or default_references(campaign)
    activities = {}
    for item in args.activity or []:
        name, sep, value = item.partition("=")
        try:
            if not sep or not name.strip():
                raise ValueError
            activities[name.strip()] = float(value)
        except ValueError:
            raise ValueError(f"--activity {item!r}: write SPECIES=VALUE, e.g. --activity Cl-=0.5") from None
    result = analyze_thermodynamics(
        campaign,
        references,
        out_dir=args.out,
        potentials_V=_floats(args.potentials),
        include_vibrations=not args.electronic_only,
        temperature_K=args.temperature,
        low_frequency_cutoff_cm1=args.cutoff,
        imaginary_tolerance_cm1=args.imaginary_tolerance,
        energy_source=args.energy_source,
        scale=args.scale,
        pH=args.pH,
        activities=activities or None,
        water_equilibrium_pressure_bar=args.water_pressure,
    )
    magnetism = result.get("magnetism") or {}
    out = {
        "out_dir": str(Path(args.out) if args.out else campaign / "analysis"),
        "analysis_level": result["analysis_level"],
        "energy_source": result.get("energy_source"),
        "frequency_central": result.get("frequency_central"),
        "scale": result["scale"],
        "conditions": result["conditions"],
        "reservoirs_valid": result["reservoirs"]["valid"],
        "reservoir_errors": result["reservoirs"]["errors"],
        "warnings": result.get("warnings") or [],
        "notes": result.get("notes") or [],
        "nodes_with_energy": sum(n["status"] != "unresolved" for n in result["nodes"]),
        "nodes": len(result["nodes"]),
        "cycles_available": len({c["cycle_id"] for c in result["cycles"] if c["status"] == "available"}),
        "cycles": len({c["cycle_id"] for c in result["cycles"]}),
        "best_cycles": result["best_cycles"],
        "magnetism": {
            "stage": magnetism.get("stage"),
            "cycles_checked": len(magnetism.get("cycles") or {}),
            "cycles_needing_review": magnetism.get("cycles_needing_review") or [],
            "nodes_with_several_solutions": magnetism.get("nodes_with_several_solutions") or [],
        },
        "tautomers": {
            "cycles_checked": len((result.get("tautomers") or {}).get("cycles") or {}),
            "cycles_needing_review": (result.get("tautomers") or {}).get("cycles_needing_review") or [],
            "nodes_with_several_tautomers": (result.get("tautomers") or {}).get("nodes_with_several_tautomers") or [],
        },
        "files": [
            "nodes.csv",
            "edges.csv",
            "cycles.csv",
            "cycle_moments.csv",
            "resting_states.csv",
            "thermodynamics.json",
        ],
    }
    lines = [
        f"{out['analysis_level']}; potentials vs {out['scale']}, pH {out['conditions']['pH']}",
        f"  intermediates with an energy: {out['nodes_with_energy']} of {out['nodes']}; cycles with every "
        f"energy: {out['cycles_available']} of {out['cycles']}",
    ]
    if not out["reservoirs_valid"]:
        lines.append("  references incomplete: " + "; ".join(e.rstrip(".") for e in out["reservoir_errors"]))
    collected = _read_states(Path(out["out_dir"]) / "states.json")
    out["not_accepted"] = _not_accepted(campaign, collected) if collected else 0
    if out["not_accepted"]:
        lines.append(_review_hint(out["not_accepted"]))
    lines += [f"  note: {n}" for n in out["notes"]]
    lines += [f"  WARNING: {w}" for w in out["warnings"]]
    for potential, by_reaction in out["best_cycles"].items():
        for reaction, best in by_reaction.items():
            eta = best.get("lowest_overpotential")
            lines.append(
                f"  {potential} V ({reaction}): lowest Gmax {best['lowest_Gmax']['cycle_id']} "
                f"{best['lowest_Gmax']['Gmax_U_eV']:.3f} eV"
                + (f"; lowest eta_TD {eta['cycle_id']} {eta['thermodynamic_overpotential_V']:.3f} V" if eta else "")
            )
    uphill = result.get("cycles_with_uphill_chemical_step") or {}
    if uphill:
        out["cycles_with_uphill_chemical_step"] = uphill
    for reaction, entry in uphill.items():
        # in no ranking by eta_TD: said, with what keeps the best of them out
        count, first = entry["count"], entry["cycles"][0]
        text = (
            f"  {count} {_plural(count, 'cycle')} ({reaction}) {_plural(count, 'has', 'have')} no limiting "
            "potential: a step without electron transfer is uphill, at every potential, so eta_TD does not rank "
            f"{_plural(count, 'it', 'them')}"
        )
        if first["limiting_potential_of_electron_steps_V"] is not None:
            text += (
                f". By its electron steps alone {first['cycle_id']} would reach "
                f"{first['limiting_potential_of_electron_steps_V']:.3f} V (eta_TD "
                f"{first['overpotential_of_electron_steps_V']:.3f} V); its chemical step is uphill by "
                f"{first['largest_uphill_chemical_step_eV']:.3f} eV"
            )
        lines.append(text + " (cycles.csv: largest_uphill_chemical_step_eV)")
    spin = out["magnetism"]
    if spin["cycles_checked"]:
        review = spin["cycles_needing_review"]
        lines.append(
            f"  spin check ({spin['stage']} moments): {len(review)} of {spin['cycles_checked']} cycles with moments "
            "need review"
            + (f" ({', '.join(review[:5])}{', ...' if len(review) > 5 else ''})" if review else "")
            + "; `mechanet show-cycle ID` lists the moments"
        )
    several = spin["nodes_with_several_solutions"]
    if several:
        lines.append(
            f"  variants of {len(several)} {_plural(len(several), 'intermediate')} converged to different magnetic "
            f"solutions: {', '.join(several[:5])}{', ...' if len(several) > 5 else ''} (thermodynamics.json magnetism)"
        )
    shared = out["tautomers"]
    if shared["cycles_checked"]:
        review = shared["cycles_needing_review"]
        lines.append(
            f"  shared protons: {len(review)} of {shared['cycles_checked']} cycles mix tautomers not computed for "
            "every intermediate"
            + (f" ({', '.join(review[:5])}{', ...' if len(review) > 5 else ''})" if review else "")
            + "; `mechanet show-cycle ID` shows where each shared H sits"
        )
    several = shared["nodes_with_several_tautomers"]
    if several:
        lines.append(
            f"  {len(several)} {_plural(len(several), 'intermediate')} computed in more than one tautomer (the "
            f"lowest counts): {', '.join(several[:5])}{', ...' if len(several) > 5 else ''}"
        )
    lines.append(f"  tables in {out['out_dir']}")
    return out, "\n".join(lines)


def cmd_plot_profile(args, registry):
    from .plotting import plot_profile

    campaign = _campaign(args)
    folder = Path(args.analysis) if args.analysis else campaign / "analysis"
    out = args.out or str(folder / f"profile_{args.cycle}_{args.potential:g}V.png")
    result = plot_profile(
        campaign, args.cycle, args.potential, out, moments=not args.no_moments, analysis=args.analysis
    )
    text = f"wrote {result['figure']} and {result['vector']}"
    if result["moments_panel"]:
        status = result["spin_check"].replace("_", " ")
        text += f"\n  lower panel: local moments of the active-site atoms; spin check: {status}"
    return result, text


def cmd_report(args, registry):
    from .campaign import report, report_path

    campaign = _campaign(args)
    text = report(campaign, analysis=args.analysis)
    return {"report": str(report_path(campaign, args.analysis)), "text": text}, text


def cmd_cluster(args, registry):
    from . import clusters

    if args.cluster_command == "import":
        path, profile, notes = clusters.import_job_script(args.script, args.name, overwrite=args.force)
        result = {
            "profile": str(path),
            "notes": notes,
            "vasp_command": profile["vasp_command"],
            "sbatch": profile["sbatch"],
            "setup": profile["setup"],
        }
        text = (
            f"wrote {path}\n  vasp:   {' '.join(profile['vasp_command'])}\n  sbatch: "
            + ", ".join(f"{k}={v}" for k, v in profile["sbatch"].items())
            + f"\n  setup:  {len(profile['setup'])} line(s)"
            + "".join(f"\n  {n}" if n.startswith("warning:") else f"\n  note: {n}" for n in notes)
            + f"\nnext: `mechanet cluster show {args.name}` prints the job script this profile produces"
        )
        return result, text
    if args.cluster_command == "list":
        rows = clusters.list_profiles()
        if not rows:
            text = f"No cluster profiles in {clusters.clusters_dir()}; `mechanet cluster import JOB_SCRIPT --name NAME`"
        else:
            text = _table(rows, ["name", "status", "walltime", "vasp_command", "description"])
            text += "".join(
                f"\n{row['name']}: {row['status']}: {row['problem']}" for row in rows if row["status"] != "ok"
            )
        return {"folder": str(clusters.clusters_dir()), "profiles": rows}, text
    if args.cluster_command == "show":
        from .slurm import job_script_text

        profile = clusters.load_profile(args.name)
        placeholder = Path("/path/to/campaign/states/STATE")
        script = job_script_text(clusters.scheduler_section(profile), placeholder)
        warnings = profile.get("_warnings", [])
        result = {
            "path": profile["_path"],
            "profile": {k: v for k, v in profile.items() if not k.startswith("_")},
            "warnings": warnings,
            "job_script": script,
        }
        text = (
            f"{profile['_path']}: valid"
            + "".join(f"\nwarning: {w}" for w in warnings)
            + f"\nVASP is launched by the runner inside the job as: {' '.join(profile['vasp_command'])}"
            + "\n\nJob script for one state (STATE stands for the state folder):\n"
            + "\n".join("  " + line for line in script.splitlines())
        )
        return result, text
    if args.cluster_command == "use":
        from .fileio import read_json, write_json

        campaign = _campaign(args)
        config = read_json(campaign / "config.json")
        previous = (config.get("vasp") or {}).get("command")
        profile = clusters.load_profile(args.name)
        clusters.apply_profile(config, profile)
        # in the order generate wrote it: the INCARs of prepared states list tags in that order
        write_json(campaign / "config.json", config, sort_keys=False)
        text = f"{campaign}/config.json now uses cluster profile {args.name} (new job scripts are written at submit)"
        if previous and previous != config["vasp"]["command"]:
            text += f"\nvasp.command changed from {' '.join(previous)!r} to {' '.join(config['vasp']['command'])!r}"
        text += "".join(f"\nwarning: {w}" for w in profile.get("_warnings", []))
        return {"campaign": str(campaign), "profile": args.name, "vasp_command": config["vasp"]["command"]}, text
    raise ValueError("Use `mechanet cluster import|list|show|use`")


def cmd_plugins(args, registry):
    from .fileio import read_yaml
    from .plugins import default_registry
    from .project import find_project

    errors = []  # the shared registry is not modified: its own errors are added below
    loaded = []  # the project's plugin files that load
    path = find_project(".")
    if path is not None:
        # Read the plugin list without validating the project: a broken plugin is what this
        # command should report, next to everything that does load.
        try:
            data = read_yaml(path)
        except Exception as exc:  # noqa: BLE001 - an unreadable project.yaml is reported, not fatal here
            data = {}
            errors.append(f"{path}: {type(exc).__name__}: {exc}")
        listed = data.get("plugins") if isinstance(data, dict) else None
        if listed is not None and not isinstance(listed, list):
            errors.append(f"{path}: `plugins` must be a list of plugin files, not {listed!r}")
            listed = []
        for entry in listed or []:
            if not isinstance(entry, str):
                errors.append(f"{path}: plugin entry {entry!r} is not a file name")
        listed = [p for p in listed or [] if isinstance(p, str)]
        plugins = [str((path.parent / Path(p).expanduser()).resolve()) for p in listed]
        for plugin in plugins:  # one at a time: list what loads and report every broken file
            try:
                default_registry(loaded + [plugin])
            except Exception as exc:  # noqa: BLE001
                errors.append(str(exc) if plugin in str(exc) else f"{plugin}: {type(exc).__name__}: {exc}")
            else:
                loaded.append(plugin)
        if loaded:
            registry = default_registry(loaded)
    errors = list(registry.errors) + errors
    reactions = [
        {
            "name": n,
            "title": registry.reaction(n).title,
            "net": _vector_text(registry.reaction(n).net),
            "scale": registry.reaction(n).potential_scale,
        }
        for n in sorted(registry.reactions)
    ]
    families = [
        {
            "name": f.name,
            "reaction": f.reaction or "-",
            "core": f.core,
            "origin": f.origin,
            "description": f.description,
        }
        for f in sorted(registry.families.values(), key=lambda f: (f.order, f.name))
    ]
    adsorbates = [
        {"name": a.name, "geometry": a.geometry, "description": a.description} for a in registry.adsorbates.values()
    ]
    from .calculators import relax_settings_text

    calculators = [
        {
            "name": c.name,
            "origin": c.origin,
            "description": c.description,
            "relax_settings": dict(getattr(c, "relax_settings", None) or {}),
            "relaxes": relax_settings_text(getattr(c, "relax_settings", None) or {}),
        }
        for c in registry.calculators.values()
    ]
    from .literature import LITERATURE
    from .notation import short_authors
    from .reactions import BUILTIN_SPECIES, SPECIES

    origin = {(kind, name): where for kind, name, where in registry.loaded}
    added = {name for kind, name, _ in registry.loaded if kind == "species"}
    species = [
        {
            "name": name,
            "charge": f"{s.charge:+d}" if s.charge else "0",
            "phase": s.phase,
            "origin": "builtin" if name in BUILTIN_SPECIES else origin.get(("species", name), "-"),
        }
        for name, s in SPECIES.items()
        if name in BUILTIN_SPECIES or name in added
    ]
    records = [
        {
            "key": key,
            "authors_year": " ".join(str(x) for x in (short_authors(rec.get("authors") or ""), rec.get("year")) if x),
            "origin": origin.get(("source", key), "-"),
        }
        for key, rec in registry.sources.items()
        if isinstance(rec, dict) and LITERATURE.get(key) != rec
    ]
    # A command of a project's plugin file is registered after the command line is built, so it
    # is never a subcommand: listed apart (an installed package adds commands).
    local = sorted(name for (kind, name), where in origin.items() if kind == "command" and where in loaded)
    result = {
        "reactions": reactions,
        "families": families,
        "adsorbates": adsorbates,
        "calculators": calculators,
        "species": species,
        "literature": {"builtin": len(LITERATURE), "added_by_plugins": records},
        "commands": sorted(name for name in registry.commands if name not in local),
        "commands_of_plugin_files": local,
        "errors": errors,
    }
    text = [
        "Reactions:",
        _table(reactions, ["name", "scale", "net", "title"]),
        "",
        "Reservoir species:",
        _table(species, ["name", "charge", "phase", "origin"]),
        "",
        "Mechanism families:",
        _table(families, ["name", "reaction", "core", "origin", "description"]),
        "",
        "Adsorbates:",
        _table(adsorbates, ["name", "geometry", "description"]),
        "",
        "Calculators (mechanet prescreen --calculator NAME; relaxes: the settings it recommends):",
        _table(calculators, ["name", "origin", "relaxes", "description"]),
        "",
        f"Literature records: {len(LITERATURE)} built in"
        + (
            "; added by plugins: " + "; ".join(f"{r['key']} ({r['authors_year'] or 'no authors'})" for r in records)
            if records
            else ", none added by plugins"
        ),
        "Plugin commands: " + ", ".join(result["commands"]),
    ]
    if local:
        text.append(
            "Commands of the project's plugin files, not on the command line (only an installed package adds a "
            "command): " + ", ".join(local)
        )
    text += [f"PLUGIN ERROR: {e}" for e in errors]
    return result, "\n".join(text)


EXAMPLE_SLABS = {
    "RuO2_110": "RuO2(110) 2x1, 48 atoms: bridging O and coordinatively unsaturated Ru (OER benchmark)",
    "IrO2_110": "IrO2(110) 2x1, 48 atoms (the same rutile surface with Ir)",
    "Pt_111": "Pt(111) 3x3x4, 36 atoms, top sites (OER on a metal; HER through the plugin example of the sources)",
}


def cmd_examples(args, registry):
    from importlib import resources

    from .fileio import shell_quote

    if not args.name:
        rows = [{"name": k, "slab": f"{k}.vasp", "description": v} for k, v in EXAMPLE_SLABS.items()]
        text = _table(rows, ["name", "description"]) + "\nwrite one with `mechanet examples NAME`"
        return {"examples": rows}, text
    matches = [k for k in EXAMPLE_SLABS if k.lower() == args.name.lower().removesuffix(".vasp")]
    if not matches:
        raise ValueError(f"Unknown example {args.name!r}; available: {', '.join(EXAMPLE_SLABS)}")
    name = matches[0]
    target = Path(args.out or ".") / f"{name}.vasp"
    if target.exists() and not args.force:
        raise FileExistsError(f"{target} exists; pass --force to overwrite it")
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(resources.files("mechanet").joinpath(f"data/slabs/{name}.vasp").read_text())
    folder = name.split("_")[0].lower()
    return {"slab": str(target)}, (
        f"wrote {target} ({EXAMPLE_SLABS[name]})\nnext: mechanet init {shell_quote(target)} {folder}"
    )


def cmd_references(args, registry):
    from . import references

    if args.collect:
        target = args.out or default_references(args.campaign)
        try:
            campaign = _campaign(args)
        except FileNotFoundError:
            if args.campaign:  # a campaign that was named must exist
                raise
            campaign = None
        result = references.collect_references(args.collect, target, campaign=campaign)
        lines = [f"updated {result['references']}"]
        for name, values in result["molecules"].items():
            correction = values.get("free_energy_correction_eV")
            lines.append(
                f"  {name}: E0 {values['energy_e0_eV']:.6f} eV; G_corr "
                + (f"{correction:.4f} eV" if correction is not None else "not yet (run freq/)")
            )
        lines.append(f"  protocol_id: {result['protocol_id']}")
        verified = [k for k, v in result["provenance"].items() if v is True]
        if verified:
            lines.append("  verified: " + ", ".join(verified))
        lines += [f"  WARNING: {w}" for w in result["warnings"]]
        if result.get("note"):
            lines.append(f"  note: {result['note']}")
        return result, "\n".join(lines)
    if args.molecules:
        from .fileio import read_json
        from .vasp import read_incar

        campaign = _campaign(args)
        config = read_json(campaign / "config.json")
        reaction = config.get("reaction", "oer")
        needed = getattr(registry.reaction(reaction), "required_references", None) or ()
        names = tuple(n for n in needed if n in references.MOLECULES) or references.REACTION_MOLECULES.get(
            reaction, ("H2", "H2O")
        )
        own = [n for n in needed if n not in references.MOLECULES]
        potcars = None
        if args.potcars:
            from .vasp import potcar_paths

            potcars = potcar_paths(config, sorted({s for n in names for s in references.MOLECULES[n]["symbols"]}))
        # the slab's protocol tags, with vasp.common_overrides and stage_overrides: what --collect compares
        slab = references.slab_protocol(campaign)
        template = read_incar(campaign / "inputs" / "INCAR_final")
        overridden = {
            k: v
            for k, v in (slab[0] if slab else {}).items()
            if v is not None and references._tag_value(v, k) != references._tag_value(template.get(k), k)
        }
        written = references.molecule_inputs(
            campaign / "inputs" / "INCAR_final", args.molecules, names, potcars=potcars, protocol=overridden or None
        )
        text = (
            "wrote "
            + ", ".join(written)
            + (
                " (INCAR_final with the slab's overrides: " + ", ".join(f"{k}={v}" for k, v in overridden.items()) + ")"
                if overridden
                else ""
            )
            + "\nrun relax/, copy CONTCAR to freq/POSCAR, run freq/, then "
            + f"`mechanet references --collect {args.molecules}`"
        )
        if own:
            text += (
                f"\n{reaction} also needs {', '.join(own)}, which has no built-in geometry here: compute "
                + ("it" if len(own) == 1 else "them")
                + " with the same settings and enter E0 and G_corr in the references file"
            )
        return {"written": written, "not_written": own}, text
    out = args.out or "references.yaml"
    path = references.write_template(out, args.reaction, force=args.force, registry=registry)
    return {"template": str(path)}, f"wrote {path}; fill in E0 and G_corr of each molecule"


# ---------------------------------------------------------------------------
# Parser
# ---------------------------------------------------------------------------


def _common_options(parser):
    """--json and --traceback after the command too (`mechanet thermo --json`); SUPPRESS keeps the
    value given before the command when they are absent."""
    parser.add_argument("--json", action="store_true", default=argparse.SUPPRESS, help="Print machine-readable JSON")
    parser.add_argument(
        "--traceback", action="store_true", default=argparse.SUPPRESS, help="Show the Python traceback of errors"
    )


def _with_common_options(subparsers):
    """Give every parser made by ``subparsers`` (plugin commands included) its own copy of the common
    options; a plugin that defines one of them itself replaces that copy (conflict_handler resolve)."""
    add_parser = subparsers.add_parser

    def add(name, **kwargs):
        kwargs.setdefault("conflict_handler", "resolve")
        parser = add_parser(name, **kwargs)
        _common_options(parser)
        return parser

    subparsers.add_parser = add
    return subparsers


def build_parser(registry):
    parser = argparse.ArgumentParser(
        prog="mechanet",
        description=__doc__.split("\n\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "The commands are listed in the order of a study: slab and project, network, cluster and "
            "references, calculations, analysis.\nRun `mechanet COMMAND --help` for the options of a command."
        ),
    )
    parser.add_argument("--version", action="version", version=f"mechanet {__version__}")
    # Before the command; each command repeats them (own dest, so a plugin may define --json itself).
    parser.add_argument("--json", dest="json_global", action="store_true", help="Print machine-readable JSON")
    parser.add_argument(
        "--traceback", dest="traceback_global", action="store_true", help="Show the Python traceback of errors"
    )
    sub = _with_common_options(parser.add_subparsers(dest="command", required=True, metavar="COMMAND"))

    p = sub.add_parser("init", help="Inspect a slab and write a project (project.yaml, inputs, site map)")
    p.add_argument("slab")
    p.add_argument("directory", nargs="?", help="Project directory (default: the slab file name)")
    p.add_argument("--name")
    p.add_argument("--reaction", help="Reaction (default: asked; oer); a plugin reaction needs --plugin")
    p.add_argument("--scope", help="Scope preset (aem, aem+bifunctional, core, all) or comma-separated families")
    p.add_argument(
        "--plugin",
        action="append",
        metavar="FILE",
        help="Local plugin file (reactions, families, adsorbates); copied into the project. Repeatable",
    )
    p.add_argument("--cluster", help="Existing cluster profile name (with --job-script: the name to import it as)")
    p.add_argument("--job-script", help="Import this working VASP job script as the cluster profile")
    p.add_argument("--incar-loose", help="Your INCAR for the loose relaxation (give --incar-final too)")
    p.add_argument("--incar-final", help="Your INCAR for the final relaxation and frequencies (give --incar-loose too)")
    p.add_argument("--kpoints", help="Your KPOINTS (default: a Gamma mesh from the cell)")
    p.add_argument("--preset", default="pbe-d3", help="INCAR preset when no templates are given (default pbe-d3)")
    p.add_argument("--frequency-mask", help="POSCAR whose selective dynamics define the partial-Hessian region")
    p.add_argument(
        "--dft-u",
        metavar="SPEC",
        help="Hubbard U in eV, e.g. Fe=5.3,Ni=6.2 (U:L or U:L:J to set L and J), or none; default: asked "
        "(Materials Project values)",
    )
    p.add_argument("--potcar-dir", metavar="DIR", help="Licensed PAW library on the HPC system: DIR/<dataset>/POTCAR")
    p.add_argument(
        "--potcar-variants",
        metavar="SPEC",
        help="PAW datasets, e.g. Fe=Fe_pv,Ni=Ni_pv (default: the Materials Project choices)",
    )
    p.add_argument("--yes", action="store_true", help="Accept every proposal without asking")
    p.add_argument(
        "--force",
        action="store_true",
        help="Rewrite an existing project.yaml and slab/ files (existing inputs/ files are kept)",
    )
    p.set_defaults(handler=cmd_init)

    p = sub.add_parser("inspect", help="Detect vacuum, active side, sites and symmetry of a slab")
    p.add_argument("slab")
    p.add_argument("--mask", help="Compare with the selective dynamics of a frequency-mask POSCAR")
    p.add_argument("--vacuum-axis", type=int, choices=[0, 1, 2])
    p.add_argument("--surface-sign", type=int, choices=[1, -1])
    p.add_argument("--out", help="Write the full report as JSON")
    p.add_argument("--site-map", help="Write an HTML site map here")
    p.set_defaults(handler=cmd_inspect)

    p = sub.add_parser("generate", help="Build the campaign of a project (network and starting structures)")
    p.add_argument("project", nargs="?", help="project.yaml or its folder (default: found from here upwards)")
    p.add_argument(
        "--out",
        help="Campaign directory (default: <project>/campaign; <project>/coverage with --coverage, "
        "<project>/on_NAME with --on, <project>/spin with --spin)",
    )
    p.add_argument(
        "--families",
        help="Comma-separated families to build instead of scope.families (any registered family; "
        "`mechanet plugins` lists them)",
    )
    p.add_argument(
        "--coverage",
        action="store_true",
        help="Build the coverage campaign (the surfaces of scope.coverage, in <project>/coverage) for the "
        "surface Pourbaix diagram that comes before the mechanism",
    )
    p.add_argument(
        "--count",
        action="store_true",
        help="With --coverage: count the surfaces and build nothing; with --spin: list the starts it would build",
    )
    p.add_argument(
        "--build-known",
        action="store_true",
        help="Build as before the project was asked: with --coverage also the surfaces another campaign of the "
        "project has started or computed (left out by default); without it, take over nothing of the other "
        "campaigns but what --from copies (by default an intermediate they computed is copied, or started "
        "from a lower structure another start relaxed into)",
    )
    p.add_argument(
        "--on",
        action="append",
        metavar="SURFACE",
        help="Build the campaign on a surface: a name of the `surfaces` block of project.yaml, or the ID of an "
        "intermediate of the coverage campaign (a candidate of `mechanet pourbaix --window`). Repeat for one "
        "campaign per surface, each in <project>/on_NAME",
    )
    p.add_argument(
        "--from",
        dest="source",
        metavar="CAMPAIGN",
        help="With --on: the campaign the surface, its relaxed structure and the finished calculations are taken "
        "from (default: <project>/coverage when it exists)",
    )
    p.add_argument(
        "--spin",
        action="append",
        metavar="CAMPAIGN/STATE_ID",
        help="Build a spin campaign (default <project>/spin): start this finished structure again at its relaxed "
        "positions from other starting moments, one start per metal (--metals) and moment (--moments), every "
        "other atom from the moment it ended with. Repeat for more structures; `candidates` takes the structure "
        "of every candidate of the last `mechanet record --window`",
    )
    p.add_argument(
        "--moments",
        action="append",
        metavar="ELEMENT=MUB,...",
        help="With --spin: the starting moments to try for an element, as sizes in muB (Ru=3,1,0); each start keeps "
        "the sign its atom's moment has. Repeat for more elements",
    )
    p.add_argument(
        "--metals",
        metavar="ID,...",
        help="With --spin: the atoms whose moment is varied, one at a time (default: the metals of the open-metal "
        "sites)",
    )
    p.add_argument(
        "--lower",
        action="store_true",
        help="With --spin: only the moments below the one the atom has",
    )
    p.set_defaults(handler=cmd_generate)

    p = sub.add_parser("plan", help="Counts, DFT runs, node-hours (after the pilot) and the method card")
    p.add_argument("campaign", nargs="?")
    p.set_defaults(handler=cmd_plan)

    p = sub.add_parser("list", help="List starting structures and their frequency workload")
    p.add_argument("campaign", nargs="?")
    p.add_argument("--family")
    p.add_argument("--limit", type=int, default=25)
    p.set_defaults(handler=cmd_list)

    p = sub.add_parser("cycles", help="List the catalytic cycles of a campaign")
    p.add_argument("campaign", nargs="?")
    p.add_argument("--family")
    p.add_argument("--unique", action="store_true", help="Symmetry representatives only")
    p.add_argument("--limit", type=int, default=40)
    p.set_defaults(handler=cmd_cycles)

    p = sub.add_parser(
        "show-cycle", help="Print the steps of one catalytic cycle (and its local moments once thermo has run)"
    )
    p.add_argument("cycle_id")
    p.add_argument("campaign", nargs="?")
    p.set_defaults(handler=cmd_show_cycle)

    p = sub.add_parser("validate", help="Check state identities, compositions and every reaction balance")
    p.add_argument("campaign", nargs="?")
    p.set_defaults(handler=cmd_validate)

    p = sub.add_parser("prepare", help="Write VASP stage plans (optionally assemble POTCARs on the HPC system)")
    p.add_argument("campaign", nargs="?")
    _selection_options(p)
    p.add_argument("--limit", type=int)
    p.add_argument("--potcars", action="store_true", help="Assemble POTCARs from the licensed library")
    p.set_defaults(handler=cmd_prepare)

    p = sub.add_parser("submit", help="Preview or submit SLURM jobs (repeat to continue interrupted states)")
    p.add_argument("campaign", nargs="?")
    _selection_options(p)
    p.add_argument("--limit", type=int, help="Submit at most N jobs in this call")
    p.add_argument("--through", choices=THROUGH_CHOICES, default="final", help=THROUGH_HELP)
    p.add_argument("--execute", action="store_true", help="Really submit (default: preview)")
    p.add_argument("--retry", action="store_true", help="Retry stages whose last attempt failed")
    p.add_argument("--max-active", type=int, help="Keep at most N of this campaign's jobs pending or running")
    p.add_argument(
        "--refill", action="store_true", help="Every job that ends tops the campaign up to the cap from these states"
    )
    p.set_defaults(handler=cmd_submit)

    p = sub.add_parser("refill", help="Show, pause, resume, re-cap or remove the refill of a campaign")
    p.add_argument("campaign", nargs="?")
    group = p.add_mutually_exclusive_group()
    group.add_argument("--off", action="store_true", help="Pause refilling (running jobs continue)")
    group.add_argument("--on", action="store_true", help="Resume refilling")
    group.add_argument("--clear", action="store_true", help="Remove the refill and its list of states")
    group.add_argument("--tick", action="store_true", help="Submit up to the cap now (e.g. in a login-node loop)")
    p.add_argument("--max-active", type=int, default=None, help="Change the refill's job cap")
    p.add_argument(
        "--submit-from",
        choices=["jobs", "login"],
        default=None,
        help="jobs: each ending job submits (default); login: jobs only record their end, --tick submits",
    )
    p.set_defaults(handler=cmd_refill)

    p = sub.add_parser(
        "status", help="What is finished, running, queued or waiting, per state and per cycle (writes status.html)"
    )
    p.add_argument("campaign", nargs="?")
    p.add_argument(
        "--through",
        choices=THROUGH_CHOICES,
        default=None,
        help="Measure every state against this stage (default: the refill's or the last submission's, else final)",
    )
    p.add_argument(
        "--list",
        choices=STATUS_LISTS,
        default=None,
        metavar="GROUP",
        help="Print only the state IDs of one group, one per line, for --states @FILE: " + ", ".join(STATUS_LISTS),
    )
    p.add_argument("--cycles", action="store_true", help="Every cycle's progress, one mark per intermediate")
    p.add_argument("--no-slurm", action="store_true", help="Do not ask squeue; job states come from the run records")
    p.add_argument("--no-html", action="store_true", help="Do not write <campaign>/status.html")
    p.set_defaults(handler=cmd_status)

    p = sub.add_parser("resolve-submission", help="Settle a submission whose outcome is unknown")
    p.add_argument("state_id")
    p.add_argument("campaign", nargs="?")
    group = p.add_mutually_exclusive_group(required=True)
    group.add_argument("--job-id", help="The job exists in SLURM under this ID")
    group.add_argument("--not-submitted", action="store_true", help="No job was created")
    p.set_defaults(handler=cmd_resolve)

    p = sub.add_parser("cleanup", help="List (default) or delete WAVECAR/CHGCAR no pending stage needs")
    p.add_argument("campaign", nargs="?")
    _selection_options(p, pilot=False)
    p.add_argument("--execute", action="store_true", help="Delete the listed files (default: dry run)")
    p.set_defaults(handler=cmd_cleanup)

    # Run by the jobs themselves: kept out of the command list (no help=), documented in its own --help.
    p = sub.add_parser("run-state", description="Run one state's stages inside a compute allocation (used by jobs)")
    p.add_argument("state_dir")
    p.add_argument("--through", choices=THROUGH_CHOICES, default="final", help=THROUGH_HELP)
    p.add_argument("--execute", action="store_true")
    p.add_argument("--retry", action="store_true")
    p.set_defaults(handler=cmd_run_state)

    p = sub.add_parser("select", help="Choose the variants that continue to 04_static and 05_freq")
    p.add_argument("campaign", nargs="?")
    p.add_argument("--window", type=float, default=None, help="02_final energy window above the node minimum (eV)")
    p.add_argument("--max-per-node", type=int, default=None, help="Maximum variants per node")
    p.add_argument(
        "--include-partial",
        action="store_true",
        help="Select from finished variants even if siblings are still running",
    )
    p.add_argument("--cycles", help="Restrict to the nodes of these cycles (comma-separated, or @file)")
    p.add_argument(
        "--families", help="Restrict to the nodes of the cycles of these families (comma-separated, e.g. aem)"
    )
    p.add_argument(
        "--keep-duplicates",
        action="store_true",
        help="Also select variants that relaxed into the same minimum as a lower one (merged by default)",
    )
    p.add_argument("--nodes", help="Restrict to these intermediates (comma-separated IDs, or @file)")
    p.add_argument(
        "--candidates",
        nargs="?",
        const="",
        default=None,
        metavar="FILE",
        help="Restrict to the candidate surfaces of `mechanet pourbaix --window` (default file: "
        "<campaign>/pourbaix/candidates.csv)",
    )
    p.set_defaults(handler=cmd_select)

    p = sub.add_parser("collect", help="Parse results and write QC tables (no DFT is run)")
    p.add_argument("campaign", nargs="?")
    p.add_argument("--out")
    _frequency_options(p)
    p.set_defaults(handler=cmd_collect)

    p = sub.add_parser(
        "review",
        help="Finished structures that collect did not accept: what changed, which cycles they hold up, what to do",
        description="Without options: collect, then list every finished structure that gives no energy to its "
        "own intermediate (what changed in plain words, the cycles it holds up, other starts) and what to do. "
        "--accept and --assign write the decision to states/STATE/review.json; --discover adds a relaxed "
        "occupancy to network.json as a new intermediate; mechanet thermo reads them.",
    )
    p.add_argument("campaign", nargs="?")
    decision = p.add_mutually_exclusive_group()
    decision.add_argument(
        "--accept",
        nargs=2,
        metavar=("STATE", "COMMENT"),
        help="Accept STATE's relaxed structure as its own intermediate, with your reason",
    )
    decision.add_argument(
        "--assign",
        nargs=3,
        metavar=("STATE", "NODE", "COMMENT"),
        help="Count STATE for the intermediate NODE (same composition), with your reason",
    )
    decision.add_argument("--clear", metavar="STATE", help="Remove STATE's review.json")
    decision.add_argument(
        "--discover",
        nargs=2,
        metavar=("STATE", "COMMENT"),
        help="STATE relaxed into a site occupancy that is no intermediate of the campaign: add that occupancy to "
        "network.json as a new intermediate, with your reason",
    )
    decision.add_argument(
        "--undiscover",
        metavar="NODE",
        help="Remove a discovered intermediate (with its symmetry images and the adopted steps and cycles using it)",
    )
    p.set_defaults(handler=cmd_review)

    p = sub.add_parser("thermo", help="Free energies, cycle descriptors and resting states (CHE)")
    p.add_argument("campaign", nargs="?")
    p.add_argument("--references", help="Molecular references (default: thermodynamics.references)")
    p.add_argument("--potentials", help="Comma-separated potentials (default: thermodynamics.potentials_V)")
    p.add_argument("--scale", choices=["RHE", "SHE"], type=str.upper)
    p.add_argument("--pH", type=float)
    p.add_argument("--activity", action="append", metavar="SPECIES=VALUE", help="e.g. --activity Cl-=0.5")
    p.add_argument("--electronic-only", action="store_true", help="Screening without 05_freq")
    p.add_argument("--energy-source", choices=["static", "final"], default=None)
    p.add_argument(
        "--water-pressure",
        type=float,
        metavar="BAR",
        help="Pressure of the water vapour that stands for liquid water, in bar (default: "
        "thermodynamics.water_equilibrium_pressure_bar, 0.035, its value at 298.15 K); give it with --temperature",
    )
    p.add_argument(
        "--out",
        help="Folder of the tables (default: <campaign>/analysis); plot-profile and report read another folder "
        "with --analysis",
    )
    _frequency_options(p)
    p.set_defaults(handler=cmd_thermo)

    p = sub.add_parser(
        "plot-profile", help="Free-energy profile of one cycle, with local moments when available (needs matplotlib)"
    )
    p.add_argument("cycle")
    p.add_argument("campaign", nargs="?")
    p.add_argument("--potential", type=float, required=True)
    p.add_argument(
        "--analysis",
        metavar="DIR",
        help="Draw from the tables of `mechanet thermo --out DIR` (default: <campaign>/analysis); the figure goes "
        "there too",
    )
    p.add_argument("--out", help="The figure, .png; a .svg is written next to it (default: in the analysis folder)")
    p.add_argument(
        "--no-moments", action="store_true", help="Leave out the panel of local magnetic moments under the profile"
    )
    p.set_defaults(handler=cmd_plot_profile)

    p = sub.add_parser("report", help="Write report.md: network, progress and every analysis so far")
    p.add_argument("campaign", nargs="?")
    p.add_argument(
        "--analysis",
        metavar="DIR",
        help="Report the free energies of `mechanet thermo --out DIR` (default: <campaign>/analysis); report.md is "
        "then written in DIR",
    )
    p.set_defaults(handler=cmd_report)

    p = sub.add_parser("cluster", help="Cluster profiles: import a job script, list, show, use")
    cluster = _with_common_options(p.add_subparsers(dest="cluster_command", required=True, metavar="ACTION"))
    q = cluster.add_parser("import", help="Create a profile from a working VASP job script")
    q.add_argument("script")
    q.add_argument("--name", required=True)
    q.add_argument("--force", action="store_true")
    cluster.add_parser("list", help="List profiles")
    q = cluster.add_parser("show", help="Check a profile and preview its job script")
    q.add_argument("name")
    q = cluster.add_parser("use", help="Apply a profile to an existing campaign")
    q.add_argument("name")
    q.add_argument("campaign", nargs="?")
    p.set_defaults(handler=cmd_cluster)

    p = sub.add_parser("examples", help="List the example slabs, or write one to start a project from")
    p.add_argument("name", nargs="?", help="Example to write (e.g. RuO2_110)")
    p.add_argument("--out", help="Folder to write it to (default: here)")
    p.add_argument("--force", action="store_true", help="Overwrite an existing file")
    p.set_defaults(handler=cmd_examples)

    p = sub.add_parser("plugins", help="Reactions, mechanism families, adsorbates and plugin commands")
    p.set_defaults(handler=cmd_plugins)

    p = sub.add_parser("references", help="Molecular references: template, molecule inputs, collect results")
    p.add_argument("--reaction", default="oer", help="Reaction of the template (default oer)")
    p.add_argument("--out", help="References file to write (template) or update (--collect)")
    p.add_argument("--force", action="store_true")
    p.add_argument("--molecules", metavar="DIR", help="Write H2/H2O(/Cl2) inputs from the campaign's INCAR_final")
    p.add_argument("--potcars", action="store_true", help="With --molecules: also write POTCARs (on the HPC system)")
    p.add_argument("--collect", metavar="DIR", help="Read the molecule results into the references file")
    p.add_argument("--campaign")
    p.set_defaults(handler=cmd_references)

    for name, register in sorted(registry.commands.items()):
        try:
            register(sub, registry)
        except Exception as exc:  # noqa: BLE001 - a broken plugin command must not break the CLI
            registry.errors.append(f"command {name}: {type(exc).__name__}: {exc}")
    _order_command_list(sub)
    return parser


# The order of `mechanet --help`: a study from the slab to the report. Commands of
# third-party plugins follow, in the order they were registered.
COMMAND_ORDER = (
    "examples",
    "inspect",
    "init",
    "generate",
    "plan",
    "cycles",
    "show-cycle",
    "list",
    "validate",
    "models",
    "prescreen",
    "cluster",
    "references",
    "prepare",
    "submit",
    "refill",
    "resolve-submission",
    "cleanup",
    "collect",
    "select",
    "thermo",
    "plot-profile",
    "pathways",
    "pourbaix",
    "record",
    "report",
    "plugins",
)


def _order_command_list(subparsers):
    """Sort the command list of the main help into COMMAND_ORDER (argparse lists in creation order)."""
    actions = getattr(subparsers, "_choices_actions", None)
    if not isinstance(actions, list):  # pragma: no cover - argparse internals changed: keep its order
        return
    rank = {name: k for k, name in enumerate(COMMAND_ORDER)}
    actions.sort(key=lambda action: rank.get(getattr(action, "dest", None), len(rank)))


# A value that is a range or a list and starts with a minus sign: -0.2:0.2, -0.5,0,0.5.
NEGATIVE_RANGE = re.compile(r"^-(\d+(\.\d*)?|\.\d+)([eE][-+]?\d+)?[:,]")


def negative_values_joined(parser, argv):
    """``argv`` with each range or list that starts with a minus sign joined to the option it is the
    value of: ``--window -0.2:0.2`` becomes ``--window=-0.2:0.2``. Python before 3.14 reads such a
    value as an option of its own and stops with "expected one argument". A lone negative number
    is read right by every version and stays as it is, and so does the value of an option that
    takes none."""
    out, chain = [], [parser]
    for token in argv:
        subcommands = next((a for a in chain[-1]._actions if isinstance(a, argparse._SubParsersAction)), None)
        if subcommands is not None and token in subcommands.choices:
            chain.append(subcommands.choices[token])
        previous = out[-1] if out else ""
        if NEGATIVE_RANGE.match(token) and previous.startswith("--") and "=" not in previous:
            action = next(
                (p._option_string_actions[previous] for p in reversed(chain) if previous in p._option_string_actions),
                None,
            )
            if action is not None and action.nargs != 0:
                out[-1] = f"{previous}={token}"
                continue
        out.append(token)
    return out


def main(argv=None):
    from .plugins import default_registry

    registry = default_registry()
    parser = build_parser(registry)
    args = parser.parse_args(negative_values_joined(parser, sys.argv[1:] if argv is None else [str(a) for a in argv]))
    args.output_json = args.json_global or getattr(args, "json", None) is True
    show_traceback = args.traceback_global or getattr(args, "traceback", None) is True
    if getattr(args, "handler", None) is None:
        problems = [e for e in registry.errors if e.startswith(f"command {args.command}:")] or registry.errors
        print(
            f"ERROR: the command {args.command!r} did not load: {'; '.join(problems) or 'no handler'}", file=sys.stderr
        )
        return 2
    try:
        registry = _command_registry(args, registry)
        outcome = args.handler(args, registry)
        if isinstance(outcome, tuple):
            result, text, *code = outcome
            code = code[0] if code else 0
        else:
            result, text, code = outcome, None, 0
        if args.output_json:
            print(json.dumps(result, indent=2, allow_nan=False, default=str))
        else:
            from .notation import encodable, plain

            text = text if text is not None else render(result)
            # Subscripts, arrows and Greek letters need a Unicode terminal; ASCII otherwise.
            print(text if encodable(sys.stdout, text) else plain(text))
        return code
    except BrokenPipeError:
        # The reader went away (`mechanet plugins | head`): stop quietly.
        devnull = os.open(os.devnull, os.O_WRONLY)
        os.dup2(devnull, sys.stdout.fileno())
        return 1
    except (ValueError, KeyError, FileNotFoundError, FileExistsError, RuntimeError, OSError, ImportError) as exc:
        if show_traceback:
            raise
        message = str(exc) if not isinstance(exc, KeyError) else f"missing key {exc}"
        if isinstance(exc, ImportError):
            message = f"a plugin could not be imported: {exc} (`mechanet plugins` lists what loads)"
        print(f"ERROR: {message}", file=sys.stderr)
        return 2
    except EOFError:
        if show_traceback:
            raise
        print(
            "ERROR: input ended before every question was answered (use --yes to accept the proposals)", file=sys.stderr
        )
        return 2
    except KeyboardInterrupt:
        print("interrupted", file=sys.stderr)
        return 130


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
