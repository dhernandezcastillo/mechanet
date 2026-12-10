"""Spin starts: a finished structure started again from other magnetic moments.

A relaxation ends in the magnetic solution its starting moments lead to. Every start of a
campaign begins from the moments of project.yaml (``vasp.magmom_by_id``, ``magmom_by_element``),
so which solution a structure has reached is not sampled. A spin campaign takes finished
structures the project holds and starts each again at its relaxed positions, from other moments:
one start per metal and per moment to try, every other atom from the moment it ended with. Each
start is built as the pattern its structure shows, so ``mechanet record`` files what it reaches
under that pattern, and a lower solution becomes the structure that stands for it.

``mechanet generate --spin CAMPAIGN/STATE_ID --moments Ru=3,1,0`` builds such a campaign in
``<project>/spin``. :func:`starts_of` decides the starts of one structure, for ``--count`` and for
the build alike; :meth:`mechanet.builder.Builder._build_spin` writes them, and
:func:`mechanet.vasp.stage_settings` gives each its own MAGMOM (``starting_moments`` in state.json).
"""

from pathlib import Path

from .fileio import read_json

SPIN_FOLDER = "spin"
CANDIDATES = "candidates"
REFERENCE_NOT_STARTED = "the slab as given: it is the zero of every formation energy, not a surface here"


def parse_moments(texts):
    """``["Ru=3,1,0", "Ir=2,1"]`` -> ``{"Ru": [3.0, 1.0, 0.0], "Ir": [2.0, 1.0]}``: the sizes
    of the starting moments to try for each element, in muB, in the order given."""
    out = {}
    for text in texts or ():
        element, sep, values = str(text).partition("=")
        element = element.strip()
        if not sep or not element or not values.strip():
            raise ValueError(f"--moments {text!r}: write ELEMENT=MOMENT,MOMENT in muB, for example Ru=3,1,0")
        try:
            sizes = [float(v) for v in values.split(",") if v.strip()]
        except ValueError:
            raise ValueError(f"--moments {text!r}: the moments are numbers in muB") from None
        if not sizes:
            raise ValueError(f"--moments {text!r}: give at least one moment")
        if any(v < 0 for v in sizes):
            raise ValueError(f"--moments {text!r}: give sizes; each start keeps the sign its atom's moment has")
        known = out.setdefault(element, [])
        known += [v for v in sizes if v not in known]
    return out


def parse_metals(text):
    """``"a0038,a0046"`` -> ``["a0038", "a0046"]`` (None or empty: none given)."""
    return [x.strip() for x in str(text or "").split(",") if x.strip()]


def site_metals(config):
    """The metals of the open-metal sites of a project, the atoms a spin campaign varies by default:
    the ``metal`` of each, else the atom the builder takes (``a`` and the number of the site)."""
    return sorted(
        {
            str(s.get("metal") or ("a" + str(s["id"])[1:]))
            for s in config.get("sites") or ()
            if s.get("kind") == "open_metal"
        }
    )


def variants(names, symbols, present, metals, moments, lower=False, same_within=0.5, factor=1.0):
    """The spin starts of one structure.

    ``names``, ``symbols``: its atoms; ``present``: {name: the local moment it ended with (02_final)};
    ``metals``: the atoms whose moment is varied, one at a time; ``moments``: {element: sizes to start
    from}; ``same_within``: a start whose size lies this close to the atom's present moment is the
    state it has, and is not written (``analysis.moment_change_muB``); ``lower``: only sizes below
    the present one; ``factor``: ``vasp.carried_moment_factor`` (a number or {element: number}) on the
    moments every other atom starts from, as for moments carried from a run without its density.

    Returns (starts, skipped). A start is {"atom", "element", "was", "start", "values": {name: muB}}:
    the atom varied, the moment it ended with, the one it starts from (with the sign it had), and
    the starting moment of every atom."""
    symbol = dict(zip(names, symbols))
    unknown = [m for m in metals if m not in symbol]
    if unknown:
        raise ValueError(f"the structure has no atom {', '.join(unknown)} (--metals names atoms by their IDs)")

    def scaled(name):
        f = factor.get(symbol[name], 1.0) if isinstance(factor, dict) else factor
        return round(float(present[name]) * float(f if f is not None else 1.0), 4)

    base = {name: scaled(name) for name in names}
    wanted = set(metals)
    starts, skipped = [], []
    for name in (n for n in names if n in wanted):
        element = symbol[name]
        if element not in moments:
            skipped.append({"atom": name, "element": element, "reason": f"no --moments for {element}"})
            continue
        was = float(present[name])
        sign = -1.0 if was < 0 else 1.0
        for size in moments[element]:
            start = sign * size if size else 0.0
            if abs(size - abs(was)) <= same_within:
                reason = f"within {same_within:g} muB of the moment it has ({was:+.2f})"
            elif lower and size >= abs(was):
                reason = f"not below the moment it has ({was:+.2f}; --lower)"
            else:
                values = dict(base)
                values[name] = start
                starts.append(
                    {"atom": name, "element": element, "was": round(was, 4), "start": start, "values": values}
                )
                continue
            skipped.append({"atom": name, "element": element, "start": start, "reason": reason})
    return starts, skipped


def starts_of(target, spec, registry=None):
    """The starts of one structure as the build writes them, or why it gets none.

    The structure is read as the pattern it shows in its own frame, its atoms named by the places
    they hold (:func:`mechanet.surfaces.found_positions`); each atom's moment is the one it ended
    with in 02_final. Returns {"structure", "changes", "coupling", "positions", "present", "starts",
    "skipped", "not_started"}: ``not_started`` says why the structure gets no start (None when it
    gets some, or when every size was skipped, which ``skipped`` then says)."""
    from .surfaces import found_positions
    from .vasp import STAGE_FINAL

    where = f"{target['campaign']}/{target['state_id']}"
    out = {"structure": where, "starts": [], "skipped": [], "not_started": None}
    changes = dict(target["changes"])
    coupling = tuple(target["coupling"]) if target["coupling"] else None
    if not changes and not coupling:
        out["not_started"] = REFERENCE_NOT_STARTED
        return out
    try:
        positions, order = found_positions(
            target["campaign_path"],
            target["state_id"],
            f"{STAGE_FINAL}/CONTCAR",
            changes,
            coupling,
            registry=registry,
            names=target.get("atom_names"),
            with_order=True,
        )
    except (OSError, ValueError) as error:
        out["not_started"] = f"its atoms cannot be named by the places they hold: {error}"
        return out
    moments = target.get("moments") or []
    if len(moments) != len(order):
        out["not_started"] = f"{len(moments)} local moments for {len(order)} atoms"
        return out
    ran = read_json(Path(target["campaign_path"]) / "states" / target["state_id"] / "state.json")["symbols"]
    names = list(positions)
    present = {name: float(moments[order[name]]) for name in names}
    try:
        starts, skipped = variants(
            names,
            [ran[order[name]] for name in names],
            present,
            spec["metals"],
            spec["moments"],
            spec["lower"],
            spec["same_within_muB"],
            spec["carried_moment_factor"],
        )
    except ValueError as error:
        out["not_started"] = str(error)
        return out
    out.update(changes=changes, coupling=coupling, positions=positions, present=present, starts=starts, skipped=skipped)
    return out


def targets(project_dir, config, refs, base_dir=".", registry=None):
    """The finished structures a spin campaign starts again: (targets, notes, sources).

    ``refs``: ``CAMPAIGN/STATE_ID`` (or ``CAMPAIGN/states/STATE_ID``) of structures of the comparable,
    collected campaigns of the project, or ``candidates`` for the structure each candidate of the
    last ``mechanet record --window`` takes its energy from (those of campaigns that do not compare
    with the project, and the slab as given, are left out with a note). Each target is the record's
    entry of that structure (:func:`mechanet.record.campaign_structures`): the pattern it shows in its
    own frame, how it got there, its energy and the local moments its 02_final ended with."""
    from .record import structures_by_key
    from .selection import DUPLICATE_ENERGY_EV

    project_dir = Path(project_dir)
    structures, sources = structures_by_key(project_dir, config, base_dir=base_dir, registry=registry)
    index = {(e["campaign"], e["state_id"]): (key, e) for key, entries in structures.items() for e in entries}
    wanted, notes = [], []
    for ref in refs or ():
        if str(ref).strip().lower() == CANDIDATES:
            wanted += [(campaign, state_id, None, True) for campaign, state_id in _candidates(project_dir, notes)]
            continue
        campaign, sep, state_id = str(ref).replace("\\", "/").rstrip("/").rpartition("/")
        if campaign.endswith("/states"):  # the folder of the start, CAMPAIGN/states/STATE_ID
            campaign = campaign[: -len("/states")]
        if not sep or not campaign or not state_id:
            raise ValueError(f"--spin {ref!r}: name a finished structure as CAMPAIGN/STATE_ID, or give `candidates`")
        path = Path(campaign)
        # a path, not a bare name: it must be the campaign of this project of that name
        given = path.resolve() if (path.is_absolute() or len(path.parts) > 1) else None
        wanted.append((path.name, state_id, given, False))
    out, seen = [], set()
    for campaign, state_id, given, candidate in wanted:
        if (campaign, state_id) in seen:
            continue
        seen.add((campaign, state_id))
        where = f"{campaign}/{state_id}"
        hit = index.get((campaign, state_id))
        if hit is not None and given is not None and Path(hit[1]["campaign_path"]).resolve() != given:
            raise ValueError(
                f"{given} is not a campaign of this project (its campaign {campaign} is {hit[1]['campaign_path']})"
            )
        if hit is None:
            if candidate:
                notes.append(f"candidate {where} left out: not in a collected campaign that compares with this project")
                continue
            copy = (given or project_dir / campaign) / "states" / state_id / "imported.json"
            if copy.is_file():
                origin = read_json(copy)
                raise ValueError(
                    f"{where} is a copy of {Path(origin.get('campaign', '?')).name}/{origin.get('state_id', state_id)} "
                    "(imported.json): name the structure where it was computed"
                )
            waiting = sources.get("not_collected") or []
            raise ValueError(
                f"{where} is not a finished structure of a collected campaign that compares with this project "
                "(`mechanet record` lists them)" + (f"; not collected yet: {', '.join(waiting)}" if waiting else "")
            )
        key, entry = hit
        if candidate and not entry["changes"] and not entry["coupling"]:
            notes.append(f"candidate {where} left out: {REFERENCE_NOT_STARTED}")
            continue
        if not entry["accepted"]:
            raise ValueError(f"{where}: collect does not accept this structure (`mechanet review` says why)")
        if not entry["moments"]:
            raise ValueError(f"{where}: its 02_final printed no local moments (LORBIT): nothing to start again from")
        accepted = [e for e in structures[key] if e["accepted"]]
        lowest = min(accepted, key=lambda e: e["energy_eV"])
        if lowest["energy_eV"] < entry["energy_eV"] - DUPLICATE_ENERGY_EV:
            notes.append(
                f"{where} is not the lowest structure of its surface: {lowest['campaign']}/{lowest['state_id']} "
                f"lies {entry['energy_eV'] - lowest['energy_eV']:.3f} eV lower"
            )
        out.append(
            {
                k: entry[k]
                for k in (
                    "campaign",
                    "campaign_path",
                    "state_id",
                    "built_as",
                    "how",
                    "changes",
                    "coupling",
                    "energy_eV",
                    "moments",
                    "atom_names",
                )
            }
        )
    if not out:
        raise ValueError("--spin names no structure to start again" + (f" ({'; '.join(notes)})" if notes else ""))
    return out, notes, sources


def _candidates(project_dir, notes):
    """(campaign, state_id) of the structure every candidate of the last `record --window` takes its
    energy from (the structures collect accepts), every group; :func:`targets` leaves out those of
    campaigns that do not compare with the project."""
    path = Path(project_dir) / "record" / "record.json"
    if not path.is_file():
        raise ValueError("--spin candidates reads record/record.json: run `mechanet record --window LO:HI` first")
    found = []
    for group in read_json(path).get("groups") or ():
        diagram = group.get("diagram") or {}
        scenario = (diagram.get("scenarios") or {}).get("accepted") or {}
        for row in scenario.get("candidates") or ():
            source = row.get("energy_from") or {}
            if source.get("campaign") and source.get("state_id"):
                found.append((Path(source["campaign"]).name, source["state_id"]))
    if not found:
        raise ValueError("record/record.json lists no candidates: run `mechanet record --window LO:HI` first")
    notes.append(f"candidates of record/record.json: {len(found)} structures")
    return found


def structure_atoms(target):
    """(names, symbols) of a target's atoms in the order of its run: the names its sites were read
    with when atoms changed places, else those of its state.json."""
    meta = read_json(Path(target["campaign_path"]) / "states" / target["state_id"] / "state.json")
    names = list(target.get("atom_names") or meta["atom_ids"])
    return names, list(meta["symbols"])


def why_none(row):
    """Why a structure gets no start: its ``not_started``, or the sizes skipped, counted by reason."""
    if row.get("not_started"):
        return row["not_started"]
    reasons = {}
    for s in row.get("skipped") or ():
        key = s["reason"].split(" (")[0]
        reasons[key] = reasons.get(key, 0) + 1
    return "every size skipped (" + "; ".join(f"{n}x {r}" for r, n in reasons.items()) + ")" if reasons else "no size"


def count(spec, registry=None):
    """The starts a spin campaign would build, decided as the build decides them (:func:`starts_of`),
    without building anything: {"structures", "starts", "text"}."""
    rows, total = [], 0
    for target in spec["targets"]:
        found = starts_of(target, spec, registry)
        total += len(found["starts"])
        rows.append(
            {
                "structure": found["structure"],
                "starts": [{k: s[k] for k in ("atom", "element", "was", "start")} for s in found["starts"]],
                "skipped": found["skipped"],
                "not_started": found["not_started"],
            }
        )
    text = [
        f"spin: {len(rows)} structure{'' if len(rows) == 1 else 's'}, {total} start{'' if total == 1 else 's'} "
        f"(metals {', '.join(spec['metals'])})"
    ]
    for row in rows:
        if row["starts"]:
            varied = ", ".join(f"{s['atom']} {s['was']:+.2f} -> {s['start']:+g}" for s in row["starts"])
            text.append(f"  {row['structure']}: {len(row['starts'])} starts ({varied})")
        else:
            text.append(f"  {row['structure']}: no start ({why_none(row)})")
    return {"structures": rows, "starts": total, "text": "\n".join(text)}
