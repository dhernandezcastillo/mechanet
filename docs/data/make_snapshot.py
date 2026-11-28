"""Write ruo2_snapshot.json: what the documentation shows of the RuO2(110) example.

Builds the example in a temporary folder with mechanet itself (`examples RuO2_110`, `init --yes`,
`generate`; about a minute, the whole script about six with the scope comparison), then keeps the
counts of the network, its graph (the drawing on the home page), the readable views of the
representative adsorbate-evolution cycles, the text `mechanet show-cycle` prints for one cycle
(the home page), every intermediate and cycle as the
network explorer of science/network.md shows them, and the reference slab and every starting
structure for the 3D views (positions rounded to 0.01 A; a start keeps only the atoms that differ
from the slab). It also copies the site map `mechanet init` writes to ../_extra/site-map-ruo2.html,
after checking that it names nothing of this machine. Nothing outside the temporary folder and
these two files is written. Run it again when a change to mechanet changes the example:

    python -B docs/data/make_snapshot.py
"""

import argparse
import datetime
import getpass
import json
import os
import re
import shutil
import socket
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SITE_MAP = HERE.parent / "_extra" / "site-map-ruo2.html"


def mechanet(args, cwd, env):
    done = subprocess.run(
        [sys.executable, "-B", "-X", "utf8", "-m", "mechanet", *args],
        cwd=cwd,
        env=env,
        capture_output=True,
        text=True,
        encoding="utf-8",
    )
    if done.returncode:
        raise SystemExit(f"mechanet {' '.join(args)} failed:\n{done.stdout}\n{done.stderr}")
    return done.stdout


def representative_views(campaign, read_json, Notation, campaign_registry, per_family=3):
    """family -> the readable views of up to `per_family` of its representative cycles, shortest first."""
    network = read_json(campaign / "network.json")
    notation = Notation.from_campaign(campaign, registry=campaign_registry(campaign), network=network)
    edges = {e["id"]: e for e in network["edges"]}
    cycles = sorted(
        (c for c in network["cycles"] if c.get("symmetry_representative")),
        key=lambda c: (len(c["edge_ids"]), c["id"]),
    )
    found = {}
    for cycle in cycles:
        chosen = found.setdefault(cycle["family"], [])
        if len(chosen) < per_family:
            view = notation.cycle(cycle)
            for step in view["steps"]:
                step["reservoirs"] = edges[step["edge_id"]].get("reservoirs", {})
            chosen.append(view)
    return found


def explorer_data(network, notation):
    """Every intermediate (its label, whether it is computed) and every cycle in the turnover order.

    A cycle's intermediates and steps come as `mechanet show-cycle` writes them: the step that
    releases the product last, the intermediates named by the sites of the cycle. `sites` gives
    the legend of each site once; `chemical_steps` the positions of the steps without an electron.
    """
    nodes = [
        {
            "id": node["id"],
            "label": notation.label(node["id"]),
            "computed": not node.get("computed_by"),
            "computed_by": node.get("computed_by"),
            "starts": list(node.get("state_ids") or []),
        }
        for node in network["nodes"]
    ]
    sites, cycles = {}, []
    for cycle in network["cycles"]:
        view = notation.cycle(cycle)
        sites.update(zip(view["sites"], view["site_legend"]))
        cycles.append(
            {
                "id": view["cycle_id"],
                "family": view["family"],
                "title": view["title"],
                "short": view["short"],
                "variant": view["variant"],
                "site_key": view["site_key"],
                "sites": view["sites"],
                "symmetry_representative": bool(view["symmetry_representative"]),
                "symmetry_equivalent_cycles": view["symmetry_equivalent_cycles"],
                "node_ids": view["node_ids"],
                "steps": [step["equation"] for step in view["steps"]],
                "chemical_steps": [k for k, step in enumerate(view["steps"]) if step["kind"] == "chemical"],
            }
        )
    return {"sites": dict(sorted(sites.items())), "nodes": nodes, "cycles": cycles}


def _atom(atom_id, symbol, position):
    return f"{atom_id} {symbol} " + " ".join(f"{x:.2f}" for x in position)


def structure_data(campaign, network, read_json, read_poscar):
    """The reference slab in full and every starting structure as the atoms that differ from it.

    An atom is "id element x y z" (Angstrom, rounded to 0.01). A start lists the atoms it adds or
    moves (by more than 0.005 A) and the atom IDs of the slab it drops, with the kind of start as
    state.json records it (`variant.start_kind`).
    """
    states = campaign / "states"
    analysis = read_json(campaign / "surface_analysis.json")

    def load(state_id):
        state = read_json(states / state_id / "state.json")
        structure = read_poscar(states / state_id / "POSCAR")
        return state, dict(zip(state["atom_ids"], zip(structure.symbols, structure.positions))), structure

    _, ref_atoms, ref = load(network.get("reference", "ref"))
    sites = []
    for site in read_json(campaign / "sites.json")["sites"]:
        entry = {"id": site["id"], "kind": site["kind"], "native": site.get("native")}
        entry["position"] = [round(float(x), 2) for x in site["position_A"]]
        entry["metals"] = [m["id"] for m in site.get("metal_neighbors") or []]
        sites.append(entry)
    starts = {}
    for node in network["nodes"]:
        for state_id in node.get("state_ids") or []:
            if state_id == network.get("reference", "ref"):
                continue
            state, atoms, _ = load(state_id)
            changed = []
            for atom_id, (symbol, position) in atoms.items():
                old = ref_atoms.get(atom_id)
                if old is None or old[0] != symbol or max(abs(a - b) for a, b in zip(old[1], position)) > 0.005:
                    changed.append(_atom(atom_id, symbol, position))
            starts[state_id] = {
                "node": node["id"],
                "drop": [atom_id for atom_id in ref_atoms if atom_id not in atoms],
                "atoms": changed,
                "start_kind": (state.get("variant") or {}).get("start_kind") or {},
            }
    return {
        "about": "the reference slab and every starting structure; positions in Angstrom, rounded to 0.01",
        "cell": [[round(float(x), 4) for x in row] for row in ref.cell],
        "normal": [round(float(x), 4) for x in analysis["surface_normal"]],
        "ref": [_atom(atom_id, symbol, position) for atom_id, (symbol, position) in ref_atoms.items()],
        "sites": sites,
        "starts": starts,
    }


def _flat(value):
    return json.dumps(value, ensure_ascii=False, separators=(",", ":"))


def _rows(part):
    """A part of the snapshot with one key per line; a list or dict under a key gets one record per line."""
    lines = []
    for key, value in part.items():
        if isinstance(value, list) and value:
            text = "[\n" + ",\n".join(f"   {_flat(item)}" for item in value) + "\n  ]"
        elif isinstance(value, dict) and value:
            text = "{\n" + ",\n".join(f"   {_flat(k)}: {_flat(v)}" for k, v in value.items()) + "\n  }"
        else:
            text = _flat(value)
        lines.append(f"  {_flat(key)}: {text}")
    return "{\n" + ",\n".join(lines) + "\n }"


def snapshot_text(snapshot, rows=("explorer", "structures")):
    """The snapshot as JSON with one key per line; the parts named in `rows` with one record per line."""
    text = json.dumps({k: f"\0{k}" if k in rows else v for k, v in snapshot.items()}, ensure_ascii=False, indent=1)
    for key in rows:
        if key in snapshot:
            text = text.replace(json.dumps(f"\0{key}"), _rows(snapshot[key]))
    return text + "\n"


def private_pattern(*folders):
    """What no file of the documentation may name: this machine's user and host (as words), its home
    folder and the work folders."""
    names = [name for name in (getpass.getuser(), socket.gethostname()) if name and len(name) > 2]
    paths = {str(path) for path in (Path.home(), *folders)}
    paths |= {path.replace("\\", "/") for path in paths}
    parts = [rf"\b{re.escape(name)}\b" for name in names] + [re.escape(path) for path in sorted(paths) if len(path) > 2]
    return re.compile("|".join(parts), re.IGNORECASE)


def check_private(text, what, pattern):
    hits = sorted({match.group(0) for match in pattern.finditer(text)})
    if hits:
        raise SystemExit(f"{what} names {hits}: not written")


def copy_site_map(project, pattern, target):
    """The site map `mechanet init` wrote, copied for the documentation once it names nothing private."""
    text = (project / "slab" / "site_map.html").read_text(encoding="utf-8")
    check_private(text, "the site map", pattern)
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(text, encoding="utf-8", newline="\n")
    return len(text.encode("utf-8"))


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--src", default=str(ROOT / "src"), help="the src folder of mechanet (default: this checkout)")
    parser.add_argument("--out", default=str(HERE / "ruo2_snapshot.json"), help="the JSON file to write")
    parser.add_argument("--site-map", default=str(SITE_MAP), help="where the copy of the site map goes")
    parser.add_argument("--families", default="aem", help="families whose representative cycles are kept")
    parser.add_argument("--show", default="auto", help="cycle printed with show-cycle (auto: a BF-II cycle)")
    args = parser.parse_args()

    src = Path(args.src).resolve()
    env = dict(os.environ, PYTHONPATH=str(src), PYTHONDONTWRITEBYTECODE="1", PYTHONIOENCODING="utf-8")
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(src))
    from mechanet import __version__
    from mechanet.fileio import read_json
    from mechanet.notation import Notation
    from mechanet.plugins import campaign_registry
    from mechanet.reactions import electrons as vector_electrons
    from mechanet.structure import read_poscar

    with tempfile.TemporaryDirectory() as tmp:
        private = private_pattern(tmp, Path(tmp).resolve())
        mechanet(["examples", "RuO2_110"], tmp, env)
        mechanet(["init", "RuO2_110.vasp", "ruo2", "--yes"], tmp, env)
        project = Path(tmp) / "ruo2"
        site_map_bytes = copy_site_map(project, private, Path(args.site_map))
        mechanet(["generate"], project, env)
        campaign = project / "campaign"
        network = read_json(campaign / "network.json")
        registry = campaign_registry(campaign)
        notation = Notation.from_campaign(campaign, registry=registry, network=network)
        edges = {e["id"]: e for e in network["edges"]}
        # (H+ + e-) pairs released in forming each intermediate from the reference surface, as the surface
        # Pourbaix diagram counts them (pourbaix.py): the column of the network drawings
        reaction = registry.reaction(network.get("reaction") or "oer")
        electrons = {
            n["id"]: round(float(vector_electrons(reaction.formation_vector(n.get("delta_atoms") or {}))))
            for n in network["nodes"]
        }
        explorer = explorer_data(network, notation)
        structures = structure_data(campaign, network, read_json, read_poscar)

        families = set(args.families.split(","))
        views = {}
        for cycle in network["cycles"]:
            if cycle.get("family") in families and cycle.get("symmetry_representative"):
                view = notation.cycle(cycle)
                for step in view["steps"]:
                    step["reservoirs"] = edges[step["edge_id"]].get("reservoirs", {})
                views[cycle["id"]] = view

        show = args.show
        if show == "auto":
            representatives = [c["id"] for c in network["cycles"] if c.get("symmetry_representative")]
            show = next((c for c in representatives if c.endswith("_BF2")), None) or next(
                (c for c in representatives if c.startswith("bifunctional")), representatives[0]
            )
        shown = mechanet(["show-cycle", show], project, env)

        # One representative cycle (up to three, shortest first) of every family that writes cycles:
        # OER with every family of the reaction (`--scope all`) and chlorine evolution likewise.
        family_views = {}
        for name, extra in (("ruo2all", ["--scope", "all"]), ("ruo2cer", ["--reaction", "cer", "--scope", "all"])):
            mechanet(["init", "RuO2_110.vasp", name, "--yes", *extra], tmp, env)
            other = Path(tmp) / name
            mechanet(["generate"], other, env)
            family_views.update(representative_views(other / "campaign", read_json, Notation, campaign_registry))

        # What other scopes cost, for the table of docs/user-guide/scope.md: the counts `plan` gives
        def scope_counts(folder):
            plan = json.loads(mechanet(["plan", str(folder), "--json"], project, env))
            return {
                "intermediates": plan["network"]["nodes"],
                "starts": plan["starts"],
                "cycles": plan["network"]["cycles"],
                "displacements": plan["dft_runs"]["frequency_displacements (estimate)"],
            }

        scopes = {}
        for label, families in (("aem", "aem"), ("aem+bifunctional", "aem,bifunctional")):
            folder = project / f"campaign_{label.replace('+', '_')}"
            mechanet(["generate", "--families", families, "--out", str(folder)], project, env)
            scopes[label] = scope_counts(folder)
        scopes["core"] = scope_counts(campaign)
        # A bridging O and an open Ru of the example are 3.221 A apart: a pair limit of 3.15 A drops these pairs
        import yaml

        settings = yaml.safe_load((project / "project.yaml").read_text(encoding="utf-8"))
        settings.setdefault("scope", {})["pair_max_distance_A"] = 3.15
        (project / "project.yaml").write_text(yaml.safe_dump(settings, sort_keys=False), encoding="utf-8")
        mechanet(["generate", "--out", str(project / "campaign_pairs")], project, env)
        scopes["core-pairs-3.15"] = scope_counts(project / "campaign_pairs")
        scopes["all"] = scope_counts(Path(tmp) / "ruo2all" / "campaign")

        # The example projects of the repository, as `generate` builds them: the table of docs/tutorials/index.md
        examples = {}
        for folder in ("ruo2_110", "iro2_110", "pt_111", "ruo2_110_cer"):
            copy = Path(tmp) / "examples" / folder
            shutil.copytree(ROOT / "examples" / folder, copy)
            mechanet(["generate"], copy, env)
            plan = json.loads(mechanet(["plan", str(copy / "campaign"), "--json"], copy, env))
            examples[folder] = {
                "intermediates": plan["network"]["nodes"],
                "computed": plan["network"]["computed_nodes"],
                "steps": plan["network"]["edges"],
                "cycles": plan["network"]["cycles"],
                "starts": plan["starts"],
            }

        states = campaign / "states"
        snapshot = {
            "about": "RuO2(110) example of mechanet, built with `examples RuO2_110`, `init --yes`, `generate`",
            "mechanet": __version__,
            "date": datetime.date.today().isoformat(),
            "counts": {
                "intermediates": len(network["nodes"]),
                "steps": len(network["edges"]),
                "cycles": len(network["cycles"]),
                "unique_cycles": sum(1 for c in network["cycles"] if c.get("symmetry_representative")),
                "starts": len([p for p in states.iterdir() if p.is_dir()]) if states.is_dir() else None,
                "families": network.get("families", []),
                "cycles_by_family": {
                    f: sum(1 for c in network["cycles"] if c.get("family") == f) for f in network.get("families", [])
                },
            },
            "graph": {
                "nodes": [
                    {"id": n["id"], "family": n.get("family"), "electrons": electrons[n["id"]]}
                    for n in network["nodes"]
                ],
                "edges": [
                    {"id": e["id"], "from": e["from"], "to": e["to"], "family": e.get("family")}
                    for e in network["edges"]
                ],
            },
            "views": views,
            "family_views": family_views,
            "scopes": scopes,
            "examples": examples,
            "show_cycle": {"id": show, "text": shown.rstrip("\n")},
            "explorer": explorer,
            "structures": structures,
        }
        text = snapshot_text(snapshot)
        check_private(text, "the snapshot", private)
    out = Path(args.out)
    out.write_text(text, encoding="utf-8", newline="\n")
    c = snapshot["counts"]
    print(
        f"wrote {out}: {c['intermediates']} intermediates, {c['steps']} steps, {c['cycles']} cycles "
        f"({c['unique_cycles']} unique), {c['starts']} starts; views: {', '.join(views)}; show-cycle: {show}"
    )
    print(f"wrote {args.site_map} ({site_map_bytes} bytes)")


if __name__ == "__main__":
    main()
