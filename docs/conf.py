"""Sphinx configuration of the MechaNet documentation.

The pages are the Markdown files of this folder (MyST, with sphinx-design for cards and buttons),
in seven sections: get-started, tutorials, user-guide, science, reference, extend and about. The
theme is the PyData Sphinx Theme; _static/mechanet.css gives it MechaNet's colours. The changelog
(about/changelog.md) is CHANGELOG.md, included from the repository root. Figures live in images/,
and _extra/ holds pages served as they are (an example status page, the site map of the RuO2(110)
example).

Much of the reference is written at every build, from MechaNet itself, so it always matches the
installed version (see generate() at the end):

- reference/commands/, one page per command, from mechanet's argument parser and
  _data/commands.yaml (what a command can touch, examples);
- _generated/, the parts other pages include, among them the network drawing and the
  `show-cycle` text of the home page, from data/ruo2_snapshot.json (the RuO2(110) example as
  `mechanet generate` builds it; data/make_snapshot.py rewrites it). Pages quote the counts of
  that example as substitutions such as {{ n_intermediates }}.
- the showcase, from the same snapshot: the network explorer of science/network.md, the 3D views
  of the slab and its starts, the workflow and the method drawn inline with a link in every box.
  _static/mn-explorer.js and _static/mn-viewer.js make them interactive; their data are scripts
  in _generated/static/ (a page opened from disk cannot read a JSON file), copied to _static/.
  Every piece keeps a still picture for readers without JavaScript.
- the About pages: the summary of every version from CHANGELOG.md (what's new) and the citation
  of the software from CITATION.cff.

A command, setting or plugin that the code has and the pages do not describe stops the build.

Build locally:  pip install -r docs/requirements.txt -e .  then
                python -m sphinx -W -b html docs docs/_build/html
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import sys
from html import escape
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
DOCS = Path(__file__).resolve().parent
GENERATED = DOCS / "_generated"
COMMAND_PAGES = DOCS / "reference" / "commands"
FAMILY_PAGES = DOCS / "science" / "families"
REPOSITORY = "https://github.com/dhernandezcastillo/mechanet"
sys.path.insert(0, str(ROOT / "src"))


def _release():
    try:
        from mechanet import __version__

        return __version__
    except ImportError:  # the package's dependencies are missing: read pyproject.toml
        text = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
        return re.search(r'^version = "([^"]+)"', text, re.MULTILINE).group(1)


project = "MechaNet"
author = "David Hernández-Castillo and Kai S. Exner"
copyright = "2026, David Hernández-Castillo"  # noqa: A001 - the name Sphinx reads
release = version = _release()

extensions = ["myst_parser", "sphinx_design", "sphinx_copybutton", "sphinx.ext.autodoc"]
autodoc_member_order = "bysource"
autodoc_typehints = "none"
source_suffix = {".md": "markdown"}
smartquotes = False  # keep --options and quotes as typed (Sphinx would turn -- into a dash)
root_doc = "index"
exclude_patterns = ["_build", "_generated", "_skeletons", "_data", "data", "Thumbs.db", ".DS_Store", "requirements.txt"]
myst_heading_anchors = 3
myst_enable_extensions = [
    "colon_fence",
    "dollarmath",
    "amsmath",
    "attrs_inline",
    "attrs_block",
    "deflist",
    "substitution",
]

SNAPSHOT = json.loads((DOCS / "data" / "ruo2_snapshot.json").read_text(encoding="utf-8"))
_counts = SNAPSHOT["counts"]
myst_substitutions = {
    "version": release,
    "n_intermediates": _counts["intermediates"],
    "n_steps": _counts["steps"],
    "n_cycles": _counts["cycles"],
    "n_unique": _counts["unique_cycles"],
    "n_starts": _counts["starts"],
    "snapshot_version": SNAPSHOT["mechanet"],
}
# the aem scope of the same example, for the comparison in tutorial 1 (snapshot: scopes)
_aem = (SNAPSHOT.get("scopes") or {}).get("aem") or {}
myst_substitutions.update(n_aem_intermediates=_aem.get("intermediates", "?"), n_aem_starts=_aem.get("starts", "?"))

html_theme = "pydata_sphinx_theme"
html_title = f"MechaNet {release}"
# _generated/static: the data of the network explorer and the 3D views (scripts written at build time)
html_static_path = ["_static", "_generated/static"]
html_css_files = ["mechanet.css"]
html_js_files = ["filter.js"]
for _folder in ("extra", "static"):
    (GENERATED / _folder).mkdir(parents=True, exist_ok=True)  # must exist when the configuration is read
# _extra: status-example.html and site-map-ruo2.html, linked from the pages as they are;
# _generated/extra: the BibTeX file
html_extra_path = ["_extra", "_generated/extra"]
html_theme_options = {
    "logo": {"text": "MechaNet"},
    "navbar_align": "left",
    "header_links_before_dropdown": 7,
    "icon_links": [{"name": "GitHub", "url": REPOSITORY, "icon": "fa-brands fa-github"}],
    "show_toc_level": 2,
    "secondary_sidebar_items": {"**": ["page-toc"], "index": []},
    "footer_start": ["copyright"],
    "footer_center": [],
    "footer_end": [],
    "navigation_with_keys": False,
}
html_sidebars = {"index": []}
html_context = {"default_mode": "auto"}
copybutton_prompt_text = r"\$ "
copybutton_prompt_is_regexp = True


def _cell(text):
    """Text that is safe inside a Markdown table cell (the parser's help keeps its `code`)."""
    return " ".join(str(text).split()).replace("|", "\\|").replace("*", "\\*").replace("<", "&lt;")


def _write(path, text):
    """Write a generated file only when it changes, so Sphinx rebuilds only what changed."""
    path.parent.mkdir(parents=True, exist_ok=True)
    if not path.is_file() or path.read_text(encoding="utf-8") != text:
        path.write_text(text, encoding="utf-8")


# ---------------------------------------------------------------------------
# Commands: one page each, from the argument parser and _data/commands.yaml
# ---------------------------------------------------------------------------

BADGES = {
    "read": ("success", "Only reads"),
    "write": ("primary", "Writes files"),
    "submit": ("warning", "Submits jobs"),
    "delete": ("danger", "Deletes files"),
    "download": ("info", "Downloads files"),
}
POSITIONAL_HELP = {
    "campaign": "The campaign folder; by default the campaign of the project you are in.",
    "project": "The project; by default the one in the folder you are in.",
    "slab": "The slab file, in any format ASE reads.",
    "directory": "The folder of the new project.",
    "cycle_id": "A cycle ID, as `mechanet cycles` lists them.",
    "cycle": "A cycle ID, as `mechanet cycles` lists them.",
    "state_id": "A state ID, as `mechanet list` and `mechanet status` show them.",
}
HIDDEN_COMMANDS = {"run-state"}  # what every job runs on the HPC system; never called by hand


def _badge(badge):
    color, text = BADGES[badge["kind"]]
    if badge.get("when"):
        text += f" with {badge['when']}"
    if badge.get("note"):
        text += f" ({badge['note']})"
    return f"{{bdg-{color}}}`{text}`"


def _options_table(parser):
    formatter = parser._get_formatter()
    rows = ["| Option | What it does |", "|---|---|"]
    for action in parser._actions:
        if action.dest in ("help", "json", "traceback") or action.help == argparse.SUPPRESS:
            continue
        if isinstance(action, argparse._SubParsersAction):
            continue
        invocation = formatter._format_action_invocation(action)
        if action.option_strings:
            text = formatter._expand_help(action) if action.help else ""
            if action.default not in (None, False, [], argparse.SUPPRESS) and "default" not in text:
                text += f" (default: {action.default})"
        else:
            text = formatter._expand_help(action) if action.help else POSITIONAL_HELP.get(action.dest, "")
            if action.nargs == "?":
                invocation += " (optional)"
        rows.append(f"| `{invocation}` | {_cell(text)} |")
    return rows if len(rows) > 2 else []


def _usage_index(names):
    """Which pages use each command, so every command page can point back to them."""
    found = {}
    for path in sorted(DOCS.rglob("*.md")):
        rel = path.relative_to(DOCS)
        if rel.parts[0] in ("_build", "_generated", "_skeletons", "_data", "data") or rel.parts[:2] == (
            "reference",
            "commands",
        ):
            continue
        text = path.read_text(encoding="utf-8")
        title = next((line[2:].strip() for line in text.splitlines() if line.startswith("# ")), rel.stem)
        for name in names:
            if re.search(rf"mechanet {re.escape(name)}(?![\w-])", text):
                found.setdefault(name, []).append((rel.as_posix(), title))
    return found


def command_pages(logger):
    os.environ["COLUMNS"] = "88"  # the width argparse wraps the full help text at
    from mechanet.cli import build_parser
    from mechanet.plugins import default_registry

    data = yaml.safe_load((DOCS / "_data" / "commands.yaml").read_text(encoding="utf-8"))
    described = data["commands"]
    parser = build_parser(default_registry())
    sub = next(a for a in parser._actions if a.dest == "command")
    helps = {a.dest: a.help for a in sub._choices_actions}
    names = [n for n in sub.choices if n not in HIDDEN_COMMANDS]
    for name in names:
        if name not in described:
            logger.warning(
                f"mechanet {name}: the parser has this command, but _data/commands.yaml does not describe it"
            )
    for name in described:
        if name not in sub.choices:
            logger.warning(f"mechanet {name}: described in _data/commands.yaml, but the parser has no such command")
    used = _usage_index(names)

    for name in names:
        entry = described.get(name, {"group": "Plugins", "badges": [], "examples": []})
        child = sub.choices[name]
        out = [f"(command-{name})=", f"# mechanet {name}", ""]
        out += [" ".join(_badge(b) for b in entry.get("badges", [])), "", f"{helps.get(name, '').rstrip('.')}.", ""]
        if entry.get("examples"):
            out += ["```bash", *(f"$ {line}" for line in entry["examples"]), "```", ""]
        table = _options_table(child)
        if table:
            out += ["## Options", "", *table, ""]
        groups = [a for a in child._actions if isinstance(a, argparse._SubParsersAction)]
        for group in groups:  # cluster import / list / show / use
            child_helps = {a.dest: a.help for a in group._choices_actions}
            for child_name, grandchild in group.choices.items():
                out += [f"## {name} {child_name}", "", f"{(child_helps.get(child_name) or '').rstrip('.')}.", ""]
                out += _options_table(grandchild) + [""]
        out += ["Every command also takes `--json` (machine-readable output) and `--traceback`.", ""]
        out += [":::{dropdown} The full help text", "```text", child.format_help().rstrip(), "```", ":::", ""]
        if used.get(name):
            out += ["## Where the pages use it", ""]
            out += [f"- [{title}](../../{rel})" for rel, title in used[name]]
            out.append("")
        _write(COMMAND_PAGES / f"{name}.md", "\n".join(out))

    legend = " ".join(_badge({"kind": k}) for k in BADGES)
    index = [
        "# Commands",
        "",
        f"Every command of `mechanet {release}`, in the order of a study. Each page gives the options",
        "as the command's own help gives them, with examples and the pages that use the command.",
        "Nothing is submitted to SLURM without `--execute`.",
        "",
        f"What a command can touch: {legend}",
        "",
    ]
    order = [name for name in names if name in described]
    for group in data["groups"]:
        members = [n for n in order if described[n]["group"] == group["name"]]
        if not members:
            continue
        index += [f"## {group['name']}", "", group["about"], "", "| Command | What it does | Can |", "|---|---|---|"]
        for n in members:
            badges = " ".join(_badge(b) for b in described[n].get("badges", []))
            index.append(f"| [`mechanet {n}`]({n}.md) | {_cell((helps.get(n) or '').rstrip('.'))}. | {badges} |")
        index.append("")
    index += ["`mechanet run-state` is what every job runs on the HPC system; you never call it yourself.", ""]
    index += ["```{toctree}", ":hidden:", "", *order, "```", ""]
    _write(COMMAND_PAGES / "index.md", "\n".join(index))
    for stale in COMMAND_PAGES.glob("*.md"):
        if stale.stem not in names and stale.stem != "index":
            stale.unlink()
    return names


# ---------------------------------------------------------------------------
# project.yaml: one card per setting, from project.py and _data/settings.yaml
# ---------------------------------------------------------------------------


def _inline_code(text):
    """Escaped text in which `code` spans become <code> (for the raw HTML head of a card)."""
    return re.sub(r"`([^`]+)`", r"<code>\1</code>", escape(str(text)))


def _value(value):
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, float):
        return f"{value:g}"
    if isinstance(value, dict):
        return ", ".join(f"{k} {_value(v)}" for k, v in value.items()) if value else "{}"
    return str(value)


def settings_md(logger):
    from mechanet.plugins import default_registry
    from mechanet.project import DEFAULT_SECTIONS, INPUT_KEYS, SECTION_KEYS, SLAB_KEYS, TOP_LEVEL

    data = yaml.safe_load((DOCS / "_data" / "settings.yaml").read_text(encoding="utf-8"))
    scope_blocks = {f.scope_key for f in default_registry().families.values() if f.scope_key}
    accepted = {name: set(keys) for name, keys in SECTION_KEYS.items()}
    accepted.update(top=set(TOP_LEVEL), slab=set(SLAB_KEYS), inputs=set(INPUT_KEYS), surfaces=set(), sites=None)
    accepted["scope"] = accepted["scope"] | scope_blocks
    sections = {s["section"]: s for s in data["sections"]}
    for name in sorted(set(accepted) - set(sections)):
        logger.warning(
            f"project.yaml section {name}: the code accepts it, but _data/settings.yaml has no section for it"
        )

    out = []
    for section in data["sections"]:
        name = section["section"]
        keys = section.get("keys") or {}
        known = accepted.get(name, set())
        if known is not None:
            for key in sorted(known - set(keys)):
                logger.warning(
                    f"{name}.{key}: the code accepts this setting, but _data/settings.yaml does not describe it"
                )
            for key in sorted(set(keys) - known):
                logger.warning(f"{name}.{key}: described in _data/settings.yaml, but the code does not accept it")
        defaults = DEFAULT_SECTIONS.get(name, {})
        out += [f"## {section['title']}", "", section["about"], ""]
        for key, text in keys.items():
            if key in defaults and "default" in text:
                logger.warning(f"{name}.{key}: _data/settings.yaml gives a default, but the code has one; remove it")
            dotted = key if name == "top" else f"{name}.{key}"
            default = _value(defaults[key]) if key in defaults else text.get("default")
            meta = escape(text.get("type", ""))
            if text.get("unit"):
                meta += f" · {escape(text['unit'])}"
            if default is not None:
                meta += f" · default <b>{_inline_code(default)}</b>"
            out += [
                f"(setting-{dotted.replace('.', '-').lower()})=",
                "::::{container} mn-setting",
                f'<div class="mn-setting-head"><code class="mn-key">{escape(dotted)}</code>'
                f'<span class="mn-meta">{meta}</span></div>',
                "",
                text["summary"],
                "",
            ]
            if text.get("details"):
                out += [":::{dropdown} Details", ":class-container: mn-details", "", text["details"].strip(), ":::", ""]
            out += ["::::", ""]
    return "\n".join(out)


# ---------------------------------------------------------------------------
# Plugin catalog and literature, from the plugin registry and mechanet.literature
# ---------------------------------------------------------------------------


def _net_text(net, n_electrons):
    from mechanet.notation import species

    def side(items):
        return " + ".join(f"{abs(c):g} {species(s)}" if abs(c) != 1 else species(s) for s, c in items)

    left = [(s, c) for s, c in net.items() if c < 0]
    right = [(s, c) for s, c in net.items() if c > 0]
    electrons = f"{abs(n_electrons):g} e⁻" if abs(n_electrons) != 1 else "e⁻"
    if n_electrons > 0:
        return f"{side(left)} → {side(right)} + {electrons}"
    if n_electrons < 0:
        return f"{side(left)} + {electrons} → {side(right)}"
    return f"{side(left)} → {side(right)}"


def plugin_catalog_md():
    from mechanet.notation import citations, formula, species
    from mechanet.plugins import default_registry
    from mechanet.reactions import SPECIES

    registry = default_registry()
    out = [
        "## Reactions",
        "",
        "| Reaction | Per turnover | Marker | Scale | Default potentials |",
        "|---|---|---|---|---|",
    ]
    for name, cls in sorted(registry.reactions.items()):
        rx = cls()
        potentials = ", ".join(f"{u:g}" for u in rx.default_potentials)
        out.append(
            f"| `{name}`, {_cell(rx.title)} | {_cell(_net_text(rx.net, rx.electrons))} | {species(rx.release)} | "
            f"{rx.potential_scale} | {potentials} V |"
        )
    out += [
        "",
        "## Reservoir species",
        "",
        "| Species | Charge | Phase | Its chemical potential from |",
        "|---|---|---|---|",
    ]
    for name, sp in SPECIES.items():
        refs = ", ".join(formula(r) for r in sp.references) or "its own rule"
        charge = f"{sp.charge:+g}" if sp.charge else "0"
        out.append(f"| {species(name)} | {charge} | {sp.phase} | {refs} |")
    out += [
        "",
        "## Mechanism families",
        "",
        "| Family | Reaction | Built | What it builds | Sources |",
        "|---|---|---|---|---|",
    ]
    for f in sorted(registry.families.values(), key=lambda f: (f.reaction or "~", f.order, f.name)):
        built = "by default" if f.core else "on request"
        out.append(
            f"| `{f.name}` | {f.reaction or '—'} | {built} | {_cell(f.description)} | {_cell(citations(f.sources))} |"
        )
    out += ["", "## Adsorbates", "", "| Adsorbate | Bound through | What it is |", "|---|---|---|"]
    for a in registry.adsorbates.values():
        out.append(f"| `{a.name}` | {a.proximal or '—'} | {_cell(a.description)} |")
    out += ["", "## Calculators for pre-screening", "", "| Calculator | What it is | Relaxes with |", "|---|---|---|"]
    for c in registry.calculators.values():
        relax = ", ".join(f"{k} {v}" for k, v in (c.relax_settings or {}).items()) or "the defaults of `prescreen`"
        out.append(f"| `{c.name}` | {_cell(c.description)} | {_cell(relax)} |")
    out += ["", "## Commands from plugins", ""]
    out += [f"- [`mechanet {name}`](commands/{name}.md)" for name in sorted(registry.commands)]
    return "\n".join(out) + "\n"


def study_table_md():
    """get-started/what-you-can-study.md: each built-in reaction with its families, by default and on request."""
    from mechanet.plugins import default_registry

    registry = default_registry()

    def names(families):
        return ", ".join(f"[`{f.name}`](../science/families/{f.name}.md)" for f in families) or "—"

    rows = [
        "| Reaction | Per turnover | Scale | Families built by default | Families on request |",
        "|---|---|---|---|---|",
    ]
    for name, cls in sorted(registry.reactions.items()):
        rx = cls()
        families = sorted(
            (f for f in registry.families.values() if f.reaction == name), key=lambda f: (f.order, f.name)
        )
        title = rx.title[:1].lower() + rx.title[1:].removesuffix(" reaction")
        rows.append(
            f"| `{name}`, {_cell(title)} | {_cell(_net_text(rx.net, rx.electrons))} | {rx.potential_scale} | "
            f"{names([f for f in families if f.core])} | {names([f for f in families if not f.core])} |"
        )
    return "\n".join(rows) + "\n"


def _cited_by():
    from mechanet.plugins import default_registry

    found = {}
    for f in default_registry().families.values():
        for key in f.sources:
            found.setdefault(key, []).append(f.name)
    return found


def literature_md():
    from mechanet.literature import LITERATURE

    cited = _cited_by()
    out = []
    for key, rec in sorted(LITERATURE.items(), key=lambda kv: (kv[1]["authors"].lower(), kv[1]["year"])):
        if rec.get("doi"):
            link = f"[doi:{rec['doi']}](https://doi.org/{rec['doi']})"
        elif rec.get("url"):
            link = f"[link]({rec['url']})"
        else:
            link = "{bdg-warning}`no DOI recorded`"
        out += [f"(lit-{key})=", "::::{container} mn-ref"]
        out.append(
            f"**{_cell(rec['authors'])} ({rec['year']}).** {_cell(rec['title'])}. *{_cell(rec['journal'])}*. {link}"
        )
        out += ["", f"{{bdg-light}}`{key}` What MechaNet takes from it: {_cell(rec['supported_use'])}"]
        tail = []
        if rec.get("material"):
            tail.append(f"Studied on: {_cell(rec['material'])}")
        if cited.get(key):
            tail.append("Cited by the families " + ", ".join(f"`{name}`" for name in sorted(cited[key])))
        if tail:
            out += ["", " · ".join(tail)]
        out += ["::::", ""]
    return "\n".join(out)


def _md_text(text):
    """Markdown text in which <placeholders> and * outside `code` stay as typed."""
    parts = str(text).split("`")
    for i in range(0, len(parts), 2):  # outside code spans
        parts[i] = parts[i].replace("<", "&lt;").replace("*", "\\*").replace("|", "\\|")
    return "`".join(parts)


def files_md():
    """Every file and folder of a project, from _data/files.yaml, as filterable cards."""
    data = yaml.safe_load((DOCS / "_data" / "files.yaml").read_text(encoding="utf-8"))
    out = []
    for group in data["groups"]:
        out += [f"### `{group['folder']}`", "", _md_text(group["about"]), ""]
        for entry in group["files"]:
            yours = entry.get("edit") in (True, "yes")
            badge = ' <span class="sd-badge sd-bg-warning sd-bg-text-warning">you edit it</span>' if yours else ""
            out += [
                "::::{container} mn-setting",
                f'<div class="mn-setting-head"><code class="mn-key">{escape(entry["path"])}</code>{badge}</div>',
                "",
                _md_text(entry["holds"]),
                "",
                f"{{.mn-meta}}\nWritten by {_md_text(entry['written_by'])}. {_md_text(entry['when'])}",
                "",
            ]
            for extra in ("note", "unsure"):
                if entry.get(extra):
                    out += [f"{{.mn-meta}}\n{_md_text(entry[extra])}", ""]
            out += ["::::", ""]
    return "\n".join(out)


def _slug(text):
    """The anchor MyST gives a heading: GitHub style (lower case, punctuation dropped, spaces to -)."""
    return re.sub(r"[^\w\- ]", "", text.replace("`", "").strip().lower()).replace(" ", "-")


def _headings(rel):
    """(title, {anchor: heading text}) of a page, read from its Markdown outside code blocks."""
    title, anchors, fenced = None, {}, False
    for line in (DOCS / rel).read_text(encoding="utf-8").splitlines():
        if line.lstrip().startswith("```"):
            fenced = not fenced
            continue
        match = None if fenced else re.match(r"^(#{1,3}) (.+?)\s*$", line)
        if match:
            text = match.group(2).replace("`", "")
            title = title or text
            anchors.setdefault(_slug(match.group(2)), text)
    return title or rel, anchors


def glossary_md(logger):
    """The glossary from _data/glossary.yaml, as one Sphinx glossary: {term}`site` links to an entry."""
    entries = yaml.safe_load((DOCS / "_data" / "glossary.yaml").read_text(encoding="utf-8"))
    out = ["```{glossary}"]
    pages = {}
    for entry in entries:
        out += [entry["term"], f"   {entry['definition'].strip()}", ""]
        if entry.get("aliases"):
            out += ["   Also: " + ", ".join(f"`{a}`" for a in entry["aliases"]), ""]
        links = []
        for target in entry.get("see", []):
            rel, _, anchor = target.partition("#")
            if not (DOCS / rel).is_file():
                logger.warning(f"glossary {entry['term']!r}: no page {rel}")
                continue
            title, anchors = pages.setdefault(rel, _headings(rel))
            label = anchors.get(anchor, title) if anchor else title
            if anchor and anchor not in anchors and not rel.startswith("reference/"):
                logger.warning(f"glossary {entry['term']!r}: {rel} has no heading #{anchor}")
            links.append((label, title, target))
        labels = [label for label, _, _ in links]
        links = [
            f"[{label if labels.count(label) == 1 else f'{label} ({title})'}](../{target})"
            for label, title, target in links
        ]
        if links:
            out += ["   See: " + " · ".join(links), ""]
    out.append("```")
    return "\n".join(out) + "\n"


# ---------------------------------------------------------------------------
# Mechanism families: one page each, from the registry, the snapshot and _data/families.yaml
# ---------------------------------------------------------------------------

PRODUCTS = ("O2", "Cl2", "H2")


def _edge_point(center, half, toward):
    """Where the line from a box's centre toward a point leaves the box (plus a small gap)."""
    dx, dy = toward[0] - center[0], toward[1] - center[1]
    length = math.hypot(dx, dy) or 1.0
    ux, uy = dx / length, dy / length
    t = min(half[0] / abs(ux) if ux else math.inf, half[1] / abs(uy) if uy else math.inf) + 4
    return center[0] + ux * t, center[1] + uy * t


def ring_svg(view, key):
    """A cycle as a ring of intermediates, clockwise from the top; dashed arrows are chemical steps."""
    labels, steps = view["labels"], view["steps"]
    n = len(labels)
    half = (max(46.0, 4.6 * max(len(label) for label in labels) + 14), 19.0)
    radius = max(105.0, half[0] * 1.55 * n / math.pi) if n > 2 else 95.0
    cx, cy = radius + half[0] + 24, radius + half[1] + 22
    width, height = 2 * cx, 2 * cy
    points = [
        (
            cx + radius * math.cos(math.radians(-90 + 360 * k / n)),
            cy + radius * math.sin(math.radians(-90 + 360 * k / n)),
        )
        for k in range(n)
    ]
    release = next(
        (i for i, s in enumerate(steps) if any(s.get("reservoirs", {}).get(p, 0) > 0 for p in PRODUCTS)), None
    )
    out = [
        # at most a quarter above its own size, so that labels read the same size on every family page
        f'<svg class="mn-cycle mn-ring" viewBox="0 0 {width:.0f} {height:.0f}" '
        f'style="max-width: {min(640.0, 1.25 * width):.0f}px" role="img" '
        f'aria-label="{escape(view["title"])}: {escape(" → ".join(labels))}, back to {escape(labels[0])}">',
        f'<defs><marker id="mn-ring-{key}" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" '
        'orient="auto-start-reverse"><path d="M0 0 L10 5 L0 10 Z" class="mn-arrowhead"/></marker></defs>',
    ]
    for i, step in enumerate(steps):
        a, b = points[i], points[(i + 1) % n]
        dx, dy = b[0] - a[0], b[1] - a[1]
        bend = 0.38 if n == 2 else 0.16
        control = ((a[0] + b[0]) / 2 + dy * bend, (a[1] + b[1]) / 2 - dx * bend)
        start, end = _edge_point(a, half, control), _edge_point(b, half, control)
        dash = ' stroke-dasharray="5 4"' if step.get("kind") == "chemical" else ""
        out.append(
            f'<path class="mn-step" d="M{start[0]:.1f} {start[1]:.1f} Q{control[0]:.1f} {control[1]:.1f} '
            f'{end[0]:.1f} {end[1]:.1f}"{dash} marker-end="url(#mn-ring-{key})"/>'
        )
        mx = 0.25 * start[0] + 0.5 * control[0] + 0.25 * end[0]
        my = 0.25 * start[1] + 0.5 * control[1] + 0.25 * end[1]
        out.append(f'<circle class="mn-step-badge" cx="{mx:.1f}" cy="{my:.1f}" r="10"/>')
        out.append(f'<text class="mn-step-number" x="{mx:.1f}" y="{my + 4:.1f}" text-anchor="middle">{i + 1}</text>')
    for i, (x, y) in enumerate(points):
        cls = "mn-box mn-box-release" if i == release else "mn-box"
        out.append(
            f'<rect class="{cls}" x="{x - half[0]:.1f}" y="{y - half[1]:.1f}" width="{2 * half[0]:.1f}" '
            f'height="{2 * half[1]:.1f}" rx="9"/>'
        )
        out.append(
            f'<text class="mn-box-label mn-ring-label" x="{x:.1f}" y="{y + 5:.1f}" text-anchor="middle">'
            f"{escape(labels[i])}</text>"
        )
    out.append("</svg>")
    return "\n".join(out)


PRODUCT_NAMES = {"O2": "O₂", "Cl2": "Cl₂", "H2": "H₂"}


def ring_legend(view):
    """How to read a ring: the arrow styles it shows, and the box its product leaves from."""
    steps = view["steps"]
    if any(step.get("kind") == "chemical" for step in steps):
        text = "Solid arrows are electrochemical steps, dashed arrows chemical ones"
    else:
        text = "Every step is electrochemical"
    for step in steps:
        made = [p for p in PRODUCTS if step.get("reservoirs", {}).get(p, 0) > 0]
        if made:
            text += f"; the orange box is the intermediate {PRODUCT_NAMES[made[0]]} leaves from"
            break
    return text + "."


def steps_table(view):
    rows = ["| | Step | Kind |", "|---|---|---|"]
    for i, step in enumerate(view["steps"], 1):
        rows.append(f"| {i} | {_md_text(step['equation'])} | {step['kind']} |")
    return "\n".join(rows)


def family_pages(logger):
    from mechanet.notation import short_authors
    from mechanet.plugins import default_registry

    registry = default_registry()
    texts = yaml.safe_load((DOCS / "_data" / "families.yaml").read_text(encoding="utf-8"))["families"]
    views = SNAPSHOT.get("family_views", {})
    for name in sorted(set(registry.families) - set(texts)):
        logger.warning(f"family {name}: registered, but _data/families.yaml does not describe it")
    for name in sorted(set(texts) - set(registry.families)):
        logger.warning(f"family {name}: described in _data/families.yaml, but no plugin registers it")
    order = sorted(
        (f for f in registry.families.values() if f.name in texts), key=lambda f: (f.reaction or "~", f.order)
    )
    for family in order:
        text, name = texts[family.name], family.name
        built = "{bdg-primary}`built by default`" if family.core else "{bdg-secondary}`on request`"
        reaction = f"{{bdg-light}}`{family.reaction}`" if family.reaction else "{bdg-light}`no reaction of its own`"
        # "(`name`)" stays on one line with its parentheses (see .mn-name in mechanet.css)
        title = re.sub(r" \((`[^`]+`)\)$", r" [(\1)]{.mn-name}", text["title"])
        out = [f"(family-{name})=", f"# {title}", "", f"{reaction} {built}", ""]
        out += [":::{admonition} In one paragraph", ":class: mn-summary", text["summary"].strip(), ":::", ""]
        candidates = views.get(name, [])
        view = next(
            (v for v in candidates if v["cycle_id"] == text.get("cycle")), candidates[0] if candidates else None
        )
        if view:
            _write(GENERATED / "families" / f"{name}.svg", ring_svg(view, name))
            out += ["```{raw} html", f":file: ../../_generated/families/{name}.svg", "```", ""]
            out += [
                "{.mn-figcap}",
                f"{_md_text(view['title'])}, `{view['cycle_id']}`, as MechaNet writes it for the RuO2(110) example "
                f"(MechaNet {SNAPSHOT['mechanet']}), clockwise from the top. {ring_legend(view)}",
                "",
                "## The steps",
                "",
                steps_table(view),
                "",
            ]
        out += ["## What it builds", "", text["builds"].strip(), ""]
        if text.get("notes"):
            out += [text["notes"].strip(), ""]
        out += ["## In project.yaml", ""]
        if family.core:
            out += [
                f"`{name}` is one of the default families: a project made by `mechanet init` lists it in "
                "`scope.families`. To build it alone:"
            ]
        else:
            out += [f"`{name}` is not built by default. Name it in `scope.families`, or use the scope `all`:"]
        out += ["", "```yaml", "scope:", f"  families: [{name}]", "```", ""]
        if family.sources:
            out += ["## Sources", ""]
            for key in family.sources:
                rec = registry.sources.get(key)
                if rec is None:
                    out.append(f"- `{key}`")
                    continue
                out.append(
                    f"- [{_md_text(short_authors(rec['authors']))} {rec['year']}](../literature.md#lit-{key}): "
                    f"{_md_text(rec['title'])}. *{_md_text(rec['journal'])}*."
                )
            out.append("")
        _write(FAMILY_PAGES / f"{name}.md", "\n".join(out))
    toc = ["```{toctree}", ":hidden:", "", *(f.name for f in order), "```", ""]
    _write(GENERATED / "family_toc.md", "\n".join(toc))
    for stale in FAMILY_PAGES.glob("*.md"):
        if stale.stem not in texts and stale.stem != "index":
            stale.unlink()


def stages_svg():
    """The VASP stages of a state, in order; the final protocol goes past 03_refine."""
    stages = [
        ("01_loose", "loose relaxation"),
        ("02_final", "final relaxation"),
        ("03_refine", "tighter relaxation"),
        ("04_static", "single point"),
        ("05_freq", "frequencies"),
    ]
    box_w, box_h, gap, top = 132, 44, 34, 58
    width = 2 * 16 + len(stages) * box_w + (len(stages) - 1) * gap
    height = top + box_h + 64
    xs = [16 + i * (box_w + gap) for i in range(len(stages))]
    out = [
        f'<svg class="mn-cycle mn-stages" viewBox="0 0 {width} {height}" role="img" aria-label="The stages of a '
        "state: 01_loose, 02_final, 03_refine (refine protocol only), 04_static and 05_freq; the final protocol "
        'goes from 02_final straight to 04_static">',
        '<defs><marker id="mn-stage-arrow" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" '
        'orient="auto-start-reverse"><path d="M0 0 L10 5 L0 10 Z" class="mn-arrowhead"/></marker></defs>',
    ]
    for i, (name, note) in enumerate(stages):
        cls = "mn-stage-box mn-stage-optional" if name == "03_refine" else "mn-stage-box"
        x = xs[i]
        out.append(f'<rect class="{cls}" x="{x}" y="{top}" width="{box_w}" height="{box_h}" rx="9"/>')
        out.append(f'<text class="mn-stage-name" x="{x + box_w / 2}" y="{top + 28}" text-anchor="middle">{name}</text>')
        out.append(
            f'<text class="mn-stage-note" x="{x + box_w / 2}" y="{top + box_h + 20}" text-anchor="middle">{note}</text>'
        )
        if i < len(stages) - 1:
            out.append(
                f'<line class="mn-step" x1="{x + box_w + 4}" y1="{top + box_h / 2}" x2="{xs[i + 1] - 4}" '
                f'y2="{top + box_h / 2}" marker-end="url(#mn-stage-arrow)"/>'
            )
    a, b = xs[1] + box_w / 2, xs[3] + box_w / 2
    out.append(
        f'<path class="mn-step" d="M{a} {top - 4} C{a} {top - 44} {b} {top - 44} {b} {top - 6}" '
        'marker-end="url(#mn-stage-arrow)"/>'
    )
    out.append(
        f'<text class="mn-stage-note" x="{(a + b) / 2}" y="{top - 38}" text-anchor="middle">'
        "final protocol: straight on</text>"
    )
    out.append(
        f'<text class="mn-stage-note" x="{xs[2] + box_w / 2}" y="{top + box_h + 38}" text-anchor="middle">'
        "(refine protocol only)</text>"
    )
    out.append("</svg>")
    return "\n".join(out)


# ---------------------------------------------------------------------------
# Decision charts of the User guide: a question, then one row per answer and what to do
# ---------------------------------------------------------------------------

DECISIONS = {
    "decision-review": {
        "question": (
            "`mechanet review` lists a finished structure that gives its intermediate no energy. What does it say?"
        ),
        "rows": [
            (
                "green",
                "Relaxed into another intermediate",
                "Nothing to do: its energy counts for that intermediate. The one it was built for needs another "
                "start that stays intact, or is no minimum on this surface.",
            ),
            (
                "grey",
                "No bound minimum: a molecule left the surface, or formed on it",
                "Nothing to decide: the structure gives no energy. Run another start, or read it as a result "
                "about the mechanism.",
            ),
            (
                "red",
                "Needs your review",
                "Compare `02_final/CONTCAR` with `POSCAR`. Then `--accept` it (still its intermediate), "
                "`--assign` it to another one with the same atoms, `--discover` it as a new one, or run another start.",
            ),
            (
                "red",
                "Rejected",
                "Files changed after the run, or the convergence or forces fail: restore the files, or run the "
                "stage again.",
            ),
        ],
        "footer": "Decisions count from the next collect: run `mechanet thermo` again.",
    },
    "decision-stopped": {
        "question": "A structure did not reach its stage. What does `mechanet status` show for it?",
        "rows": [
            (
                "amber",
                "↻ to continue: stopped at the time limit or cancelled",
                "Run the same `mechanet submit ... --execute` again. It continues from the last ionic step, "
                "without `--retry`, up to 8 times per stage.",
            ),
            (
                "red",
                "! needs you: a failed attempt",
                "VASP ended, but the result is unusable. Read the stage's `OUTCAR` and `OSZICAR`, then "
                "`mechanet submit --retry --execute` runs it again with the same settings (2 attempts in all).",
            ),
            (
                "red",
                "! needs you: frequencies held back",
                "`04_static` failed its check (`05_freq/BLOCKED.json` has the values). Look at the structure; "
                "a raised threshold releases it at the next run.",
            ),
            (
                "red",
                "! needs you: a submission with unknown outcome",
                "Look for the job with `squeue` or `sacct`, then record what you found with "
                "`mechanet resolve-submission`.",
            ),
            (
                "grey",
                "VASP never started (a launcher error)",
                "Fix the environment (modules, the VASP command). The next submit starts the run again, without "
                "`--retry` and without using an attempt.",
            ),
        ],
        "footer": "Repeating the same submit command is always safe: what is finished is skipped.",
    },
}


def _svg_line(x, y, text, cls, code_cls="mn-dec-code"):
    """One line of SVG text; `code` spans in a monospace font."""
    parts = text.split("`")
    spans = "".join(
        f'<tspan class="{code_cls}">{escape(part)}</tspan>' if i % 2 else escape(part)
        for i, part in enumerate(parts)
        if part
    )
    return f'<text class="{cls}" x="{x:.0f}" y="{y:.0f}">{spans}</text>'


def _wrap(text, width):
    """Lines of at most about `width` characters; a `code` span is never split."""
    words, lines, line, open_code = [], [], "", False
    for word in text.split(" "):
        words.append(word)
    for word in words:
        trial = f"{line} {word}" if line else word
        if len(trial.replace("`", "")) > width and line and not open_code:
            lines.append(line)
            line = word
        else:
            line = trial
        open_code = line.count("`") % 2 == 1
    if line:
        lines.append(line)
    # a code span that crosses a line break is closed and reopened
    fixed, carry = [], False
    for line in lines:
        if carry:
            line = "`" + line
        carry = line.count("`") % 2 == 1
        fixed.append(line + "`" if carry else line)
    return fixed


def decision_svg(key):
    """A question on top, then one row per answer: what it is (a coloured bar) and what to do."""
    spec = DECISIONS[key]
    width, trunk, cond_x, cond_w, act_x = 780, 22, 44, 250, 330
    act_w = width - act_x - 8
    line_h, pad = 18, 11
    question = _wrap(spec["question"], 92)
    q_h = 2 * pad + line_h * len(question)
    out, y = [], 8
    out.append(f'<rect class="mn-dec-question" x="8" y="{y}" width="{width - 16}" height="{q_h}" rx="9"/>')
    for k, line in enumerate(question):
        out.append(_svg_line(22, y + pad + 13 + k * line_h, line, "mn-dec-head"))
    top = y + q_h
    y = top + 18
    centres = []
    for colour, condition, action in spec["rows"]:
        cond_lines, act_lines = _wrap(condition, 30), _wrap(action, 62)
        h = 2 * pad + line_h * max(len(cond_lines), len(act_lines))
        out.append(f'<rect class="mn-box" x="{cond_x}" y="{y}" width="{cond_w}" height="{h}" rx="7"/>')
        out.append(f'<rect class="mn-dec-{colour}" x="{cond_x}" y="{y}" width="6" height="{h}" rx="2"/>')
        for k, line in enumerate(cond_lines):
            out.append(_svg_line(cond_x + 16, y + pad + 13 + k * line_h, line, "mn-dec-head"))
        out.append(f'<rect class="mn-dec-action" x="{act_x}" y="{y}" width="{act_w}" height="{h}" rx="7"/>')
        for k, line in enumerate(act_lines):
            out.append(_svg_line(act_x + 14, y + pad + 13 + k * line_h, line, "mn-dec-text"))
        mid = y + h / 2
        centres.append(mid)
        out.append(
            f'<line class="mn-step" x1="{cond_x + cond_w + 4}" y1="{mid:.0f}" x2="{act_x - 6}" y2="{mid:.0f}" '
            f'marker-end="url(#mn-{key}-arrow)"/>'
        )
        out.append(
            f'<line class="mn-step" x1="{trunk}" y1="{mid:.0f}" x2="{cond_x - 6}" y2="{mid:.0f}" '
            f'marker-end="url(#mn-{key}-arrow)"/>'
        )
        y += h + 12
    out.insert(0, f'<line class="mn-step" x1="{trunk}" y1="{top}" x2="{trunk}" y2="{centres[-1]:.0f}"/>')
    footer = _wrap(spec["footer"], 92)
    for k, line in enumerate(footer):
        out.append(_svg_line(cond_x, y + 14 + k * line_h, line, "mn-dec-text"))
    height = y + 14 + line_h * len(footer)
    label = escape(spec["question"].replace("`", ""))
    head = [
        f'<svg class="mn-cycle mn-decision" viewBox="0 0 {width} {height:.0f}" role="img" aria-label="{label}">',
        f'<defs><marker id="mn-{key}-arrow" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" '
        'orient="auto-start-reverse"><path d="M0 0 L10 5 L0 10 Z" class="mn-arrowhead"/></marker></defs>',
    ]
    return "\n".join(head + out + ["</svg>"])


def bibtex():
    """Every literature record as BibTeX, for the reference manager of a reader."""
    from mechanet.literature import LITERATURE

    out = [
        "% The literature MechaNet's families and analyses cite, written from mechanet.literature at every",
        f"% build of the documentation (MechaNet {release}). Author lists can be shortened (and others), and",
        "% the journal field carries volume and pages as the table gives them: check each entry against",
        "% its DOI before you use it.",
        "",
    ]
    for key, rec in sorted(LITERATURE.items()):
        authors = rec["authors"].replace(" et al.", " and others").replace(", ", " and ")
        fields = [("author", authors), ("title", rec["title"]), ("journal", rec["journal"]), ("year", rec["year"])]
        if rec.get("doi"):
            fields.append(("doi", rec["doi"]))
        elif rec.get("url"):
            fields.append(("url", rec["url"]))
        body = ",\n".join(f"  {name} = {{{value}}}" for name, value in fields)
        out += [f"@article{{{key},", body, "}", ""]
    return "\n".join(out)


# ---------------------------------------------------------------------------
# About: what's new, from CHANGELOG.md; the citation, from CITATION.cff
# ---------------------------------------------------------------------------


def changelog_versions():
    """[(heading, summary)] of CHANGELOG.md in its order, newest first: every `## ` heading but
    "Unreleased", with the first paragraph under it, the summary of the version ("" when the
    version opens with a list, a heading, a table or code instead)."""
    versions, current, fenced = [], None, False
    for line in (ROOT / "CHANGELOG.md").read_text(encoding="utf-8").splitlines():
        if line.lstrip().startswith("```"):
            fenced = not fenced
        if not fenced and line.startswith("## "):
            heading = line[3:].strip()
            current = None if heading.lower().startswith("unreleased") else {"heading": heading, "lines": []}
            if current:
                versions.append(current)
        elif current is not None and not current.get("done"):
            if line.strip():
                current["lines"].append(line.strip())
            elif current["lines"]:  # the blank line after the first paragraph
                current["done"] = True
    summaries = []
    for version in versions:
        lines = version["lines"]
        prose = lines and not lines[0].startswith(("- ", "* ", "#", "|", ">", "```"))
        summaries.append((version["heading"], " ".join(lines) if prose else ""))
    return summaries


def whats_new_md(versions, latest=False):
    """about/whats-new.md (every version) or about/index.md (`latest`: the newest only); each links
    to the section of the version in about/changelog.md, by the anchor MyST gives its heading."""
    out = []
    for heading, summary in versions[:1] if latest else versions:
        number = heading.split()[0]
        out += [f"## What's new in {number}" if latest else f"## {heading}", ""]
        if summary:
            out += [summary, ""]
        out += [f"[Everything that changed in {number}](changelog.md#{_slug(heading)})", ""]
    return "\n".join(out)


def surface_table_md():
    """about/compatibility.md: what each list in tests/data holds, as tests/test_public_surface.py reads it."""
    files = sorted(
        (ROOT / "tests" / "data").glob("public_surface_*.json"),
        key=lambda path: [int(n) for n in re.findall(r"\d+", path.stem)],
    )
    rows = [
        "| Version | Commands | Options and arguments | Families | Literature keys | Public names |",
        "|---|---|---|---|---|---|",
    ]
    others = set()  # (reactions, adsorbates) of each list, said once under the table when all agree
    for path in files:
        data = json.loads(path.read_text(encoding="utf-8"))
        registry = data["registry"]
        names = sum(len(names) for names in data["modules"].values())
        rows.append(
            f"| {path.stem.removeprefix('public_surface_')} | {len(data['commands'])} | "
            f"{sum(len(options) for options in data['commands'].values())} | {len(registry['families'])} | "
            f"{len(registry['sources'])} | {names} in {len(data['modules'])} modules |"
        )
        others.add((len(registry["reactions"]), len(registry["adsorbates"])))
    caption = (
        "Written from the lists at every build of these pages. Options and arguments are counted over all "
        "commands, `--help` included."
    )
    if len(others) == 1:
        reactions, adsorbates = others.pop()
        caption += f" Every list also holds {reactions} reactions and {adsorbates} adsorbates."
    return "\n".join(rows) + "\n\n{.mn-figcap}\n" + caption + "\n"


CITATION_KEYS = ("title", "version", "date-released", "doi", "repository-code", "license")


def citation_md(logger):
    """about/citing.md: the software as CITATION.cff gives it, as a reference and as BibTeX.

    Only the fields named here are read (the names of the authors, not their e-mail addresses)."""
    cff = yaml.safe_load((ROOT / "CITATION.cff").read_text(encoding="utf-8"))
    fields = {key: str(cff[key]) for key in CITATION_KEYS if cff.get(key)}
    authors = [(a.get("family-names", ""), a.get("given-names", "")) for a in cff.get("authors", [])]
    if fields.get("version") != release:
        logger.warning(f"CITATION.cff names version {fields.get('version')}, but mechanet is {release}")
    year = fields.get("date-released", "")[:4]
    names = ", ".join(f"{given} {family}".strip() for family, given in authors)
    out = [
        "::::{container} mn-ref",
        f"**{_cell(names)} ({year}).** {_cell(fields.get('title', ''))}. Version {fields.get('version')}, "
        f"released {fields.get('date-released')}."
        + (f" [doi:{fields['doi']}](https://doi.org/{fields['doi']})." if fields.get("doi") else "")
        + f" <{fields.get('repository-code', '')}>",
        "::::",
        "",
        "```bibtex",
        "@software{mechanet,",
        "  author = {" + " and ".join(f"{family}, {given}" for family, given in authors) + "},",
        f"  title = {{{fields.get('title', '')}}},",
        f"  version = {{{fields.get('version')}}},",
        f"  year = {{{year}}},",
        *([f"  doi = {{{fields['doi']}}},"] if fields.get("doi") else []),
        f"  url = {{{fields.get('repository-code', '')}}},",
        f"  license = {{{fields.get('license', '')}}}",
        "}",
        "```",
        "",
    ]
    return "\n".join(out)


# ---------------------------------------------------------------------------
# Pictures and snippets from the RuO2(110) example (data/ruo2_snapshot.json)
# ---------------------------------------------------------------------------


HIGHLIGHT = "aem_m0038_AEM"  # the cycle the home page highlights and the explorer opens with
_LAYOUT = {}


def network_layout():
    """The graph of the RuO2(110) network and its node positions in [0, 1] x [0, 1].

    x is the column of the (H+ + e-) pairs released in forming the intermediate from the reference
    surface (`electrons` in the snapshot, counted as the surface Pourbaix diagram counts them), so an
    electrochemical step moves one column and a chemical step stays in its column. y is the order within
    a column, which only reduces crossings: barycentres of the neighbours in the next column, swept both
    ways from a Kamada-Kawai seed. The home page, the explorer of science/network.md and the pages that
    show the network draw this one layout.
    """
    if not _LAYOUT:
        import networkx as nx

        level = {n["id"]: int(n["electrons"]) for n in SNAPSHOT["graph"]["nodes"]}
        graph = nx.Graph()
        graph.add_nodes_from(level)
        graph.add_edges_from((e["from"], e["to"]) for e in SNAPSHOT["graph"]["edges"])
        try:
            seed = nx.kamada_kawai_layout(graph)  # needs scipy, which ase brings
        except ImportError:
            seed = nx.spring_layout(graph, seed=7)
        lo, hi = min(level.values()), max(level.values())
        columns = {
            c: sorted((n for n in level if level[n] == c), key=lambda n: (seed[n][1], n)) for c in range(lo, hi + 1)
        }

        def fractions():
            return {n: (i + 0.5) / len(nodes) for nodes in columns.values() for i, n in enumerate(nodes)}

        for _ in range(12):
            for sweep, step in ((range(lo + 1, hi + 1), -1), (range(hi - 1, lo - 1, -1), 1)):
                for c in sweep:
                    where = fractions()

                    def barycentre(n, side=c + step, where=where):
                        near = [where[m] for m in graph[n] if level[m] == side]
                        return (sum(near) / len(near) if near else where[n], where[n], n)

                    columns[c] = sorted(columns[c], key=barycentre)
        tallest = max(len(nodes) for nodes in columns.values())
        at = {}
        for c, nodes in columns.items():
            for i, n in enumerate(nodes):
                at[n] = ((c - lo) / max(hi - lo, 1), 0.5 + (i - (len(nodes) - 1) / 2) / max(tallest - 1, 1))
        _LAYOUT.update(graph=graph, at=at, levels=(lo, hi))
    return _LAYOUT["graph"], _LAYOUT["at"]


MINUS = "−"
AXIS_TITLE = "(H⁺ + e⁻) pairs released from the reference surface"


def _curve(a, b, colw, floor=None):
    """The control point of a step drawn from a to b, or None for a straight line (as mn-explorer.js
    draws it): a step within one column bends to the right, one across two or more columns bends down."""
    (ax, ay), (bx, by) = a, b
    span = round(abs(bx - ax) / colw) if colw else 0
    if span == 0:
        return ax + 16 + 0.3 * abs(by - ay), (ay + by) / 2
    if span >= 2:
        y = (ay + by) / 2 + 0.2 * abs(bx - ax)
        return (ax + bx) / 2, min(y, floor) if floor is not None else y
    return None


def _toward(p, q, distance):
    """The point `distance` from p in the direction of q."""
    dx, dy = q[0] - p[0], q[1] - p[1]
    length = math.hypot(dx, dy) or 1.0
    return p[0] + dx / length * distance, p[1] + dy / length * distance


def _edge_d(a, b, colw, floor=None):
    """The path of a step from dot to dot."""
    c = _curve(a, b, colw, floor)
    if c is None:
        return f"M{a[0]:.1f} {a[1]:.1f} L{b[0]:.1f} {b[1]:.1f}"
    return f"M{a[0]:.1f} {a[1]:.1f} Q{c[0]:.1f} {c[1]:.1f} {b[0]:.1f} {b[1]:.1f}"


def _columns(lo, hi, x0, colw, top, bottom):
    """Column guides and the axis under a network drawing (the columns of network_layout)."""
    out = ['<g class="mn-axis" aria-hidden="true">']
    for c in range(lo, hi + 1):
        x = x0 + (c - lo) * colw
        tick = str(c).replace("-", MINUS)
        out.append(f'<line class="mn-col" x1="{x:.1f}" y1="{top - 12}" x2="{x:.1f}" y2="{bottom + 12}"/>')
        out.append(f'<text class="mn-axis-tick" x="{x:.1f}" y="{bottom + 30}" text-anchor="middle">{tick}</text>')
    middle = x0 + (hi - lo) * colw / 2
    out.append(
        f'<text class="mn-axis-title" x="{middle:.1f}" y="{bottom + 50}" text-anchor="middle">{AXIS_TITLE}</text>'
    )
    out.append("</g>")
    return out


def hero_svg(door=None):
    """The network of the RuO2(110) example in the columns of network_layout, one adsorbate-evolution
    cycle highlighted and labelled.

    With `door` (the address of the explorer), the drawing is a link to it.
    """
    graph, unit = network_layout()
    lo, hi = _LAYOUT["levels"]
    width, height = 640, 446
    x0, x1, y0, y1 = 40, width - 28, 56, height - 74  # room above for the tag "Explore the network"
    colw = (x1 - x0) / max(hi - lo, 1)
    floor = y1 + 14
    at = {n: (x0 + u * (x1 - x0), y0 + v * (y1 - y0)) for n, (u, v) in unit.items()}
    view = SNAPSHOT["views"][HIGHLIGHT]
    cycle = view["node_ids"]
    ring = {frozenset((cycle[i], cycle[(i + 1) % len(cycle)])) for i in range(len(cycle))}
    what = (
        f"The reaction network MechaNet builds for RuO2(110): {graph.number_of_nodes()} intermediates joined by "
        f"{graph.number_of_edges()} steps, each intermediate in the column of the proton-electron pairs released in "
        f"forming it from the reference surface ({lo} to {hi}); highlighted, adsorbate evolution on site 38: "
        + " → ".join(view["labels"])
    )
    role = 'aria-hidden="true" focusable="false"' if door else f'role="img" aria-label="{escape(what)}"'
    out = [f'<svg class="mn-hero-net" viewBox="0 0 {width} {height}" {role}>']
    out += _columns(lo, hi, x0, colw, y0, y1)
    for a, b in graph.edges():
        if frozenset((a, b)) not in ring:
            out.append(f'<path class="mn-edge" d="{_edge_d(at[a], at[b], colw, floor)}"/>')
    for i, node in enumerate(cycle):
        after = cycle[(i + 1) % len(cycle)]
        out.append(f'<path class="mn-edge mn-edge-on" d="{_edge_d(at[node], at[after], colw, floor)}"/>')
    for node, (x, y) in at.items():
        cls = "mn-node mn-node-on" if node in cycle else "mn-node"
        r = 8 if node == "ref" else 6
        out.append(f'<circle class="{cls}" cx="{x:.1f}" cy="{y:.1f}" r="{r}"><title>{escape(node)}</title></circle>')
    for node, label in zip(cycle, view["labels"]):
        x, y = at[node]
        out.append(
            f'<text class="mn-hero-label" x="{x:.1f}" y="{y - 12:.1f}" text-anchor="middle">{escape(label)}</text>'
        )
    out.append("</svg>")
    if door:
        out = [
            f'<a class="mn-door" href="{door}" aria-label="Explore the network: {escape(what)}">',
            *out,
            '<span class="mn-door-tag" aria-hidden="true">Explore the network →</span>',
            "</a>",
        ]
    return "\n".join(out)


def show_cycle_md():
    shown = SNAPSHOT["show_cycle"]
    return f"```text\n$ mechanet show-cycle {shown['id']}\n{shown['text']}\n```\n"


SCOPE_LABELS = {
    "aem": "`aem`",
    "aem+bifunctional": "`aem+bifunctional`",
    "core": "`core`",
    "core-pairs-3.15": "`core`, pairs within 3.15 Å",
    "all": "`all`",
}


def scope_table_md(logger):
    """What each scope costs on the RuO2(110) example (user-guide/scope.md), from the snapshot."""
    scopes = SNAPSHOT.get("scopes") or {}
    if set(scopes) != set(SCOPE_LABELS):
        logger.warning("data/ruo2_snapshot.json has no scope counts: run docs/data/make_snapshot.py")
    core = scopes.get("core", {})
    if core and (core.get("intermediates"), core.get("starts")) != (_counts["intermediates"], _counts["starts"]):
        logger.warning("the scope counts of data/ruo2_snapshot.json disagree with its own counts")
    rows = [
        "| Scope | Intermediates | Starting structures | Cycles | Displacements (estimate) |",
        "|---|---|---|---|---|",
    ]
    for key, label in SCOPE_LABELS.items():
        if key in scopes:
            c = scopes[key]
            rows.append(f"| {label} | {c['intermediates']} | {c['starts']} | {c['cycles']} | {c['displacements']} |")
    return "\n".join(rows) + "\n"


# The example projects of the repository: what they are (by hand) and what `generate` builds (snapshot)
EXAMPLE_PROJECTS = {
    "ruo2_110": ("RuO2(110), 2×1: two bridging O, two open Ru", "OER, core families"),
    "iro2_110": ("IrO2(110), 2×1", "OER, core families"),
    "pt_111": ("Pt(111), 3×3, four layers", "OER, adsorbate evolution"),
    "ruo2_110_cer": ("RuO2(110), 2×1", "CER, core families"),
}


def examples_table_md(logger):
    """The example projects with the network `generate` builds of each (tutorials/index.md)."""
    built = SNAPSHOT.get("examples") or {}
    if set(built) != set(EXAMPLE_PROJECTS):
        logger.warning("data/ruo2_snapshot.json lacks example projects: run docs/data/make_snapshot.py")
    rows = [
        "| Folder | System | Reaction, scope | Intermediates (computed) | Steps | Cycles | Starting structures |",
        "|---|---|---|---|---|---|---|",
    ]
    for folder, (system, scope) in EXAMPLE_PROJECTS.items():
        c = built.get(folder)
        if c:
            rows.append(
                f"| `examples/{folder}` | {system} | {scope} | {c['intermediates']} ({c['computed']}) | "
                f"{c['steps']} | {c['cycles']} | {c['starts']} |"
            )
    return "\n".join(rows) + "\n"


# ---------------------------------------------------------------------------
# The showcase: the network explorer (science/network.md), 3D views of the slab and its starts,
# the clickable workflow and the method in one picture. Data and drawings from the snapshot;
# _static/mn-explorer.js and _static/mn-viewer.js make them interactive. A page opened from
# disk cannot read a JSON file, so the data are scripts too (_generated/static/, copied to
# _static/ with the rest).
# ---------------------------------------------------------------------------


def _scripts(root, *names):
    """The <script> tags of a page that uses the explorer or the 3D views (`root`: path to the top)."""
    return "\n".join(f'<script src="{root}_static/{name}" defer></script>' for name in names)


def _js_data(key, data):
    """A script that hands `data` to the page as window.MN[key]."""
    text = json.dumps(data, ensure_ascii=False, separators=(",", ":"))
    return (
        f"/* Written by docs/conf.py from data/ruo2_snapshot.json (MechaNet {SNAPSHOT['mechanet']}). */\n"
        f"(window.MN = window.MN || {{}}).{key} = {text};\n"
    )


def _family_titles():
    """family -> its title in _data/families.yaml, without the code marks."""
    texts = yaml.safe_load((DOCS / "_data" / "families.yaml").read_text(encoding="utf-8"))["families"]
    return {name: text["title"].replace("`", "") for name, text in texts.items()}


def _ring_paths(nodes, at, radius, chemical=(), colw=0.0, floor=None):
    """A cycle as arrows from dot to dot, on the curves of _edge_d (as mn-explorer.js draws it); dashed:
    chemical steps."""
    out = []
    for i, node in enumerate(nodes):
        after = nodes[(i + 1) % len(nodes)]
        a, b = at[node], at[after]
        c = _curve(a, b, colw, floor)
        start, end = _toward(a, c or b, radius[node] + 2), _toward(b, c or a, radius[after] + 5)
        middle = f"Q{c[0]:.1f} {c[1]:.1f} " if c else "L"
        cls = "mn-ring-step mn-ring-chemical" if i in chemical else "mn-ring-step"
        out.append(
            f'<path class="{cls}" d="M{start[0]:.1f} {start[1]:.1f} {middle}{end[0]:.1f} {end[1]:.1f}" '
            'marker-end="url(#mn-net-arrow)"/>'
        )
    return out


def _ring_labels(nodes, at, radius, labels):
    """The labels of a cycle's intermediates, pushed away from its middle (as mn-explorer.js does)."""
    mx = sum(at[n][0] for n in nodes) / len(nodes)
    my = sum(at[n][1] for n in nodes) / len(nodes)
    out = []
    for node in dict.fromkeys(nodes):
        x, y = at[node]
        dx, dy = x - mx, y - my
        length = math.hypot(dx, dy)
        if length < 1:
            dx, dy, length = 0.0, -1.0, 1.0
        reach = radius[node] + 7
        anchor = "start" if dx > 0.35 * length else "end" if dx < -0.35 * length else "middle"
        out.append(
            f'<text class="mn-net-label" x="{x + dx / length * reach:.1f}" y="{y + dy / length * reach + 4:.1f}" '
            f'text-anchor="{anchor}">{escape(labels[node])}</text>'
        )
    return out


def explorer_svg():
    """The network for the explorer: the layout of the home page, one dot per intermediate (filled:
    computed, a ring: a symmetry image), the cycle the explorer opens with drawn as arrows."""
    graph, unit = network_layout()
    explorer = SNAPSHOT["explorer"]
    nodes = {n["id"]: n for n in explorer["nodes"]}
    lo, hi = _LAYOUT["levels"]
    width, height = 640, 480
    x0, x1, y0, y1 = 36, width - 30, 26, height - 70
    colw = (x1 - x0) / max(hi - lo, 1)
    floor = y1 + 14
    at = {n: (x0 + u * (x1 - x0), y0 + v * (y1 - y0)) for n, (u, v) in unit.items()}
    radius = {n: 9.0 if n == "ref" else 6.5 if nodes[n]["computed"] else 5.5 for n in at}
    cycle = next(c for c in explorer["cycles"] if c["id"] == HIGHLIGHT)
    computed = sum(1 for n in nodes.values() if n["computed"])
    what = (
        f"The reaction network of RuO2(110): {len(nodes)} intermediates ({computed} computed, the others "
        f"symmetry images of them) joined by {graph.number_of_edges()} steps, each in the column of the "
        f"proton-electron pairs released in forming it from the reference surface. Highlighted: the cycle "
        f"{HIGHLIGHT}, " + " → ".join(nodes[n]["label"] for n in cycle["node_ids"])
    )
    out = [
        f'<svg class="mn-net mn-net-dim" viewBox="0 0 {width} {height}" role="img" aria-label="{escape(what)}" '
        f'data-colw="{colw:.2f}" data-floor="{floor}">',
        '<defs><marker id="mn-net-arrow" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="5.5" markerHeight="5.5" '
        'orient="auto-start-reverse"><path d="M0 0 L10 5 L0 10 Z" class="mn-ring-arrowhead"/></marker></defs>',
        *_columns(lo, hi, x0, colw, y0, y1),
        '<g class="mn-net-edges">',
    ]
    for a, b in graph.edges():
        d = _edge_d(at[a], at[b], colw, floor)
        out.append(f'<path class="mn-edge" data-a="{escape(a)}" data-b="{escape(b)}" d="{d}"/>')
    out += ["</g>", '<g class="mn-net-ring">']
    out += _ring_paths(cycle["node_ids"], at, radius, set(cycle["chemical_steps"]), colw, floor)
    out += ["</g>", '<g class="mn-net-nodes">']
    for n, (x, y) in at.items():
        cls = ["mn-node"]
        if not nodes[n]["computed"]:
            cls.append("mn-node-image")
        if n in cycle["node_ids"]:
            cls.append("mn-node-on")
        out.append(f'<circle class="{" ".join(cls)}" data-id="{escape(n)}" cx="{x:.1f}" cy="{y:.1f}" r="{radius[n]}"/>')
    out += ["</g>", '<g class="mn-net-labels">']
    out += _ring_labels(cycle["node_ids"], at, radius, {n: nodes[n]["label"] for n in nodes})
    out += ["</g>", '<g class="mn-net-hits">']
    for n, (x, y) in at.items():
        node = nodes[n]
        state = "computed" if node["computed"] else f"symmetry image of {nodes[node['computed_by']]['label']}"
        out.append(
            f'<circle class="mn-hit" data-id="{escape(n)}" cx="{x:.1f}" cy="{y:.1f}" r="12">'
            f"<title>{escape(node['label'])}: {escape(state)}</title></circle>"
        )
    out += ["</g>", "</svg>"]
    return "\n".join(out)


def explorer_html():
    """science/network.md: the two lists, the drawing with its legend, the panel the script fills."""
    explorer = SNAPSHOT["explorer"]
    titles = _family_titles()
    nodes = {n["id"]: n for n in explorer["nodes"]}
    cycle = next(c for c in explorer["cycles"] if c["id"] == HIGHLIGHT)
    opening = max(cycle["node_ids"], key=lambda n: len(nodes[n]["starts"]))  # the one with most starts
    families = list(dict.fromkeys(SNAPSHOT["counts"]["families"] + [c["family"] for c in explorer["cycles"]]))
    cycles = ['<option value="">No cycle</option>']
    for family in families:
        members = sorted(
            (c for c in explorer["cycles"] if c["family"] == family), key=lambda c: not c["symmetry_representative"]
        )
        if not members:
            continue
        cycles.append(f'<optgroup label="{escape(titles.get(family, family))}">')
        for c in members:
            text = f"{c['short']} · {c['site_key']}" + (f", {c['variant']}" if c["variant"] else "")
            text += "" if c["symmetry_representative"] else " (symmetry image)"
            chosen = " selected" if c["id"] == HIGHLIGHT else ""
            cycles.append(f'<option value="{escape(c["id"])}"{chosen}>{escape(text)}</option>')
        cycles.append("</optgroup>")
    choices = ['<option value="">No intermediate</option>']
    computed = [n for n in explorer["nodes"] if n["computed"]]
    images = [n for n in explorer["nodes"] if not n["computed"]]
    for title, group in ((f"Computed ({len(computed)})", computed), (f"Symmetry images ({len(images)})", images)):
        choices.append(f'<optgroup label="{title}">')
        for n in group:
            text = f"{n['label']} (ref)" if n["id"] == "ref" else n["label"]
            chosen = " selected" if n["id"] == opening else ""
            choices.append(f'<option value="{escape(n["id"])}"{chosen}>{escape(text)}</option>')
        choices.append("</optgroup>")
    legend = (
        '<p class="mn-ex-legend">'
        '<span><svg viewBox="0 0 16 16" aria-hidden="true"><circle class="mn-node" cx="8" cy="8" r="5.5"/></svg>'
        "computed intermediate</span>"
        '<span><svg viewBox="0 0 16 16" aria-hidden="true"><circle class="mn-node mn-node-image" cx="8" cy="8" '
        'r="5"/></svg>symmetry image (computed once, as its partner)</span>'
        '<span><svg viewBox="0 0 26 16" aria-hidden="true"><line class="mn-ring-step" x1="2" y1="8" x2="24" '
        'y2="8"/></svg>a catalytic cycle (dashed: a chemical step)</span>'
        "</p>"
    )
    return "\n".join(
        [
            f'<div class="mn-explorer" id="explorer" data-cycle="{HIGHLIGHT}" data-node="{escape(opening)}">',
            '<div class="mn-ex-controls">',
            '<label class="mn-ex-field"><span>Catalytic cycle</span><select class="mn-ex-cycle">',
            *cycles,
            "</select></label>",
            '<label class="mn-ex-field"><span>Intermediate</span><select class="mn-ex-node">',
            *choices,
            "</select></label>",
            "</div>",
            '<div class="mn-ex-main">',
            '<div class="mn-ex-graph">',
            explorer_svg(),
            legend,
            "</div>",
            '<div class="mn-ex-panel">',
            '<section class="mn-ex-cycle-info" aria-live="polite"></section>',
            '<section class="mn-ex-node-info" aria-live="polite"></section>',
            "</div>",
            "</div>",
            "</div>",
            _scripts("../", "mn-structures.js", "mn-network.js", "mn-viewer.js", "mn-explorer.js"),
            "",
        ]
    )


def network_js():
    """MN.network: every intermediate and cycle of the explorer, for mn-explorer.js."""
    explorer = SNAPSHOT["explorer"]
    titles = _family_titles()
    families = {}
    for c in explorer["cycles"]:
        name = c["family"]
        families[name] = {"title": titles.get(name, name), "page": f"families/{name}.html" if name in titles else None}
    data = {
        "families": families,
        "sites": explorer["sites"],
        "nodes": {
            n["id"]: {
                "label": n["label"],
                "computed": int(n["computed"]),
                "by": n["computed_by"],
                "starts": n["starts"],
            }
            for n in explorer["nodes"]
        },
        "cycles": [
            {
                "id": c["id"],
                "family": c["family"],
                "title": c["title"],
                "variant": c["variant"],
                "sites": c["sites"],
                "unique": int(c["symmetry_representative"]),
                "equivalent": c["symmetry_equivalent_cycles"],
                "nodes": c["node_ids"],
                "steps": c["steps"],
                "chemical": c["chemical_steps"],
            }
            for c in explorer["cycles"]
        ],
    }
    return _js_data("network", data)


# The default 3D view: the surface normal up, tilted towards the reader by VIEW_TILT degrees and
# turned about the normal by VIEW_TURN degrees. Atoms are drawn with ATOM_SCALE times their
# covalent radius (at least ATOM_MIN Angstrom); PERSPECTIVE sets how far away the eye is (in sizes
# of the structure); the neighbouring cells are shown IMAGE_MARGIN Angstrom around the cell. The
# view is centred on the reactive sites and frames the atoms within FRAME_DEPTH Angstrom of the top
# of the slab and FRAME_RADIUS Angstrom of the sites' centre in the plane of the surface.
VIEW_TILT, VIEW_TURN, ATOM_SCALE, ATOM_MIN, PERSPECTIVE, IMAGE_MARGIN = 50.0, -32.0, 0.62, 0.3, 6.0, 2.6
FRAME_DEPTH, FRAME_RADIUS = 5.5, 4.6


def _parse_atoms(lines):
    """[(atom ID, element, (x, y, z))] from the snapshot's "id element x y z" lines."""
    out = []
    for line in lines:
        atom_id, symbol, x, y, z = line.split()
        out.append((atom_id, symbol, (float(x), float(y), float(z))))
    return out


def structure_atoms(state_id):
    """[(atom ID, element, position, adsorbate)] of the reference slab ("ref") or of a start;
    an adsorbate atom is one the reference slab does not have."""
    data = SNAPSHOT["structures"]
    atoms = {a: (s, p, False) for a, s, p in _parse_atoms(data["ref"])}
    if state_id != "ref":
        start = data["starts"][state_id]
        slab = set(atoms)
        for atom_id in start["drop"]:
            atoms.pop(atom_id, None)
        for atom_id, symbol, position in _parse_atoms(start["atoms"]):
            atoms[atom_id] = (symbol, position, atom_id not in slab)
    return [(a, s, p, ads) for a, (s, p, ads) in atoms.items()]


def _display_radius(symbol):
    from mechanet.elements import covalent_radius

    return round(max(ATOM_MIN, ATOM_SCALE * covalent_radius(symbol)), 3)


def _dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def _unit(v):
    length = math.sqrt(_dot(v, v))
    return [x / length for x in v]


def _matmul(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def default_view():
    """The rotation of the default 3D view (rows: right, up, towards the reader)."""
    data = SNAPSHOT["structures"]
    n = _unit(data["normal"])
    across = max(range(3), key=lambda i: abs(_dot(data["cell"][i], n)))  # the cell vector across the vacuum
    a = data["cell"][min(i for i in range(3) if i != across)]
    t1 = _unit([a[k] - _dot(a, n) * n[k] for k in range(3)])
    t2 = [n[1] * t1[2] - n[2] * t1[1], n[2] * t1[0] - n[0] * t1[2], n[0] * t1[1] - n[1] * t1[0]]
    base = [t1, n, [-x for x in t2]]
    tilt, turn = math.radians(VIEW_TILT), math.radians(VIEW_TURN)
    rx = [[1, 0, 0], [0, math.cos(tilt), -math.sin(tilt)], [0, math.sin(tilt), math.cos(tilt)]]
    ry = [[math.cos(turn), 0, math.sin(turn)], [0, 1, 0], [-math.sin(turn), 0, math.cos(turn)]]
    return [[round(x, 5) for x in row] for row in _matmul(rx, _matmul(ry, base))]


def start_kind_text(kind):
    """What sets a start apart, in a few words: end-on or side-on, where its H points."""
    from mechanet.notation import site_number

    binding, hbond = kind.get("binding") or {}, kind.get("hbond") or {}
    sites = list(dict.fromkeys([*binding, *hbond]))
    parts = []
    for site in sites:
        words = [binding[site].replace("_", "-")] if site in binding else []
        h = hbond.get(site) or {}
        targets = h.get("donates_to") or {}
        if h.get("hbond") == "donating" and targets:
            names = [
                f"site {site_number(t)}" if str(what).startswith("site ") else f"{str(what).split(':')[0]} {t}"
                for t, what in targets.items()
            ]
            words.append("H-bond to " + " and ".join(names))
        elif h.get("hbond") == "free":
            words.append("H free")
        elif h.get("hbond") == "near":
            words.append("H near an acceptor")
        elif h.get("hbond"):
            words.append(f"H {h['hbond']}")
        if words:
            parts.append((f"{site_number(site)}: " if len(sites) > 1 else "") + ", ".join(words))
    return "; ".join(parts)


def structures_js():
    """MN.structures: the reference slab and every start (the atoms it adds, moves or drops), the
    reactive sites, the cell and the default view, for mn-viewer.js."""
    from mechanet.notation import site_number

    data = SNAPSHOT["structures"]
    elements = {s for _, s, _ in _parse_atoms(data["ref"])}
    elements |= {s for start in data["starts"].values() for _, s, _ in _parse_atoms(start["atoms"])}
    out = {
        "radius": {symbol: _display_radius(symbol) for symbol in sorted(elements)},
        "cell": data["cell"],
        "normal": data["normal"],
        "view": default_view(),
        "margin": IMAGE_MARGIN,
        "perspective": PERSPECTIVE,
        "frame": [FRAME_DEPTH, FRAME_RADIUS],
        "focus": _focus(),
        "sites": [
            {"id": s["id"], "kind": s["kind"], "n": site_number(s["id"]), "pos": s["position"]} for s in data["sites"]
        ],
        "ref": [[a, s, *p] for a, s, p in _parse_atoms(data["ref"])],
        "starts": {
            state_id: {
                "drop": start["drop"],
                "atoms": [[a, s, *p] for a, s, p in _parse_atoms(start["atoms"])],
                "kind": start_kind_text(start["start_kind"]),
            }
            for state_id, start in data["starts"].items()
        },
    }
    return _js_data("structures", out)


def _in_plane():
    """The two cell vectors in the plane of the surface (the third crosses the vacuum), and the normal."""
    data = SNAPSHOT["structures"]
    n = data["normal"]
    across = max(range(3), key=lambda i: abs(_dot(data["cell"][i], n)))
    a, b = (data["cell"][i] for i in range(3) if i != across)
    return a, b, n


def _focus():
    """The centre of the reactive sites, where the 3D views look."""
    sites = SNAPSHOT["structures"]["sites"]
    return [round(sum(s["position"][k] for s in sites) / len(sites), 3) for k in range(3)]


def with_images(atoms):
    """[(id, element, position, adsorbate, image)]: the atoms and their periodic images within
    IMAGE_MARGIN of the cell, in the plane of the surface (as mn-viewer.js makes them)."""
    a, b, _ = _in_plane()
    aa, bb, ab = _dot(a, a), _dot(b, b), _dot(a, b)
    det = aa * bb - ab * ab
    mu, mv = IMAGE_MARGIN / math.sqrt(aa), IMAGE_MARGIN / math.sqrt(bb)
    out = [(atom_id, s, p, ads, False) for atom_id, s, p, ads in atoms]
    for atom_id, s, p, ads in atoms:
        for i in (-1, 0, 1):
            for j in (-1, 0, 1):
                if i or j:
                    q = [p[k] + i * a[k] + j * b[k] for k in range(3)]
                    pa, pb = _dot(q, a), _dot(q, b)
                    fu, fv = (pa * bb - pb * ab) / det, (pb * aa - pa * ab) / det
                    if -mu <= fu <= 1 + mu and -mv <= fv <= 1 + mv:
                        out.append((atom_id, s, q, ads, True))
    return out


def structure_svg(state_id, label, key, size=360, defs=True):
    """The default view of the 3D viewer as a still picture, for readers without JavaScript: shaded
    spheres, the neighbouring cells faded, the adsorbate outlined, rings on the reactive sites."""
    from mechanet.notation import site_number

    data = SNAPSHOT["structures"]
    base = structure_atoms(state_id)
    atoms = with_images(base)
    view = default_view()
    a, b, n = _in_plane()
    focus = _focus()

    def aside(p):  # distance from the focus in the plane of the surface
        d = [p[k] - focus[k] for k in range(3)]
        h = _dot(d, n)
        return math.sqrt(_dot(d, d) - h * h)

    top = max(_dot(p, n) for _, _, p, ads in base if not ads)
    framed = [_dot(p, n) >= top - FRAME_DEPTH and aside(p) <= FRAME_RADIUS for _, _, p, _, _ in atoms]
    heights = [_dot(p, n) for (_, _, p, _, _), inside in zip(atoms, framed) if inside]
    shift = _dot(focus, n) - (min(heights) + max(heights)) / 2
    center = [focus[k] - shift * n[k] for k in range(3)]

    def camera(p):
        d = [p[k] - center[k] for k in range(3)]
        return [_dot(row, d) for row in view]

    radius = {s: _display_radius(s) for _, s, _, _, _ in atoms}
    cams = [(camera(p), radius[s]) for _, s, p, _, _ in atoms]
    ext_x = max(abs(c[0]) + r for (c, r), inside in zip(cams, framed) if inside)
    ext_y = max(abs(c[1]) + r for (c, r), inside in zip(cams, framed) if inside)
    reach = max(math.sqrt(_dot(c, c)) + r for c, r in cams)
    scale = min(size * 0.47 / ext_x, size * 0.47 / ext_y)
    depth = PERSPECTIVE * reach

    def project(p):
        c = camera(p)
        f = depth / (depth - c[2])
        return size / 2 + c[0] * scale * f, size / 2 - c[1] * scale * f, c[2], f

    out = [f'<svg class="mn-viewer-still" viewBox="0 0 {size} {size}" role="img" aria-label="{escape(label)}">']
    if defs:
        out.append(_gradients(key))
    # the cell, from the lowest to the highest atom along the normal
    heights = [_dot(p, n) for _, _, p, _ in base]
    h0, h1 = min(heights) - 0.6, max(heights) + 0.6

    def corner(u, v, h):
        return [u * a[k] + v * b[k] + h * n[k] for k in range(3)]

    square = [(0, 0), (1, 0), (1, 1), (0, 1)]
    for k, (u, v) in enumerate(square):
        nu, nv = square[(k + 1) % 4]
        for p, q in (
            (corner(u, v, h0), corner(nu, nv, h0)),
            (corner(u, v, h1), corner(nu, nv, h1)),
            (corner(u, v, h0), corner(u, v, h1)),
        ):
            (px, py, _, _), (qx, qy, _, _) = project(p), project(q)
            out.append(f'<line class="mn-cellbox" x1="{px:.0f}" y1="{py:.0f}" x2="{qx:.0f}" y2="{qy:.0f}"/>')
    items = []
    for _, symbol, position, ads, image in atoms:
        x, y, z, f = project(position)
        r = radius[symbol] * scale * f
        if x + r < 0 or x - r > size or y + r < 0 or y - r > size:
            continue  # out of the picture
        fill = f"mn-{key}-{symbol}-i" if image else f"mn-{key}-{symbol}"
        outline = ' class="mn-ads"' if ads and not image else ""
        items.append((z, f'<circle{outline} cx="{x:.0f}" cy="{y:.0f}" r="{r:.1f}" fill="url(#{fill})"/>'))
    by_id = {atom_id: (symbol, position) for atom_id, symbol, position, _ in base}
    tags = []
    for site in data["sites"]:
        held = by_id.get(site["id"])  # the site's own atom, or the one an adsorbate put on an open metal site
        position = held[1] if held else site["position"]
        x, y, z, f = project(position)
        r = (radius.get(held[0]) if held else _display_radius("O")) * scale * f + 4
        empty = "" if held else " mn-site-empty"
        items.append(
            (z + 0.01, f'<circle class="mn-site mn-site-{site["kind"]}{empty}" cx="{x:.0f}" cy="{y:.0f}" r="{r:.1f}"/>')
        )
        number = site_number(site["id"])
        tags.append(
            f'<text class="mn-site-tag mn-tag-{site["kind"]}" x="{x + r + 1:.0f}" y="{y - r + 1:.0f}">{number}</text>'
        )
    out += [svg for _, svg in sorted(items, key=lambda item: item[0])]
    out += tags
    out.append("</svg>")
    return "\n".join(out)


def _gradients(key):
    """The shading of every element of the snapshot's structures, for the still pictures (`key`
    prefixes the IDs): in the cell, and faded towards the background in the neighbouring cells."""
    data = SNAPSHOT["structures"]
    symbols = {s for _, s, _ in _parse_atoms(data["ref"])}
    symbols |= {s for start in data["starts"].values() for _, s, _ in _parse_atoms(start["atoms"])}
    out = ["<defs>"]
    for symbol in sorted(symbols):
        element = f"var(--mn-el-{symbol}, var(--mn-el-other))"
        for suffix, color in (("", element), ("-i", f"color-mix(in srgb, {element} 38%, var(--mn-viewer-bg))")):
            out.append(
                f'<radialGradient id="mn-{key}-{symbol}{suffix}" cx="0.5" cy="0.5" r="0.5" fx="0.33" fy="0.31">'
                f'<stop offset="0" style="stop-color: color-mix(in srgb, {color} 45%, #ffffff)"/>'
                f'<stop offset="0.5" style="stop-color: {color}"/>'
                f'<stop offset="1" style="stop-color: color-mix(in srgb, {color} 58%, #000000)"/></radialGradient>'
            )
    return "\n".join(out + ["</defs>"])


def viewer_figure(state_id, label, caption, key, group=None, compact=False, defs=True):
    """A <figure> that mn-viewer.js turns into a 3D view; its still picture stays without JavaScript."""
    cls = "mn-viewer mn-viewer-compact" if compact else "mn-viewer"
    grouped = f' data-group="{group}"' if group else ""
    return "\n".join(
        [
            f'<figure class="{cls}" data-structure="{escape(state_id)}" data-label="{escape(label)}"{grouped}>',
            '<div class="mn-viewer-stage">',
            structure_svg(state_id, label, key, defs=defs),
            "</div>",
            f'<figcaption class="mn-viewer-caption">{caption}</figcaption>',
            "</figure>",
        ]
    )


def _site_groups():
    """{"bridging O": ["16", "19"], "open Ru": ["38", "46"]}: the reactive sites by kind, as numbers."""
    from mechanet.notation import site_number

    data = SNAPSHOT["structures"]
    symbols = {a: s for a, s, _ in _parse_atoms(data["ref"])}
    groups = {}
    for site in data["sites"]:
        if site["kind"] == "open_metal":
            what = f"open {symbols.get((site.get('metals') or [''])[0], 'metal')}"
        elif site["kind"] in ("bridge", "terminal"):
            what = f"{'bridging' if site['kind'] == 'bridge' else 'terminal'} {symbols.get(site['id'], 'O')}"
        else:
            what = site["kind"].replace("_", " ")
        groups.setdefault(what, []).append(site_number(site["id"]))
    return groups


def _and(items):
    items = list(items)
    return items[0] if len(items) == 1 else ", ".join(items[:-1]) + " and " + items[-1]


SHOWN_STARTS = ("*OO₃₈", "*OOH₃₈")  # the intermediates whose starts science/starting-structures.md shows


def starts_html(logger):
    """science/starting-structures.md: every start of SHOWN_STARTS in 3D, side by side, turned together."""
    computed = {n["label"]: n for n in SNAPSHOT["explorer"]["nodes"] if n["computed"]}
    starts_data = SNAPSHOT["structures"]["starts"]
    out = [f'<svg class="mn-defs" width="0" height="0" aria-hidden="true" focusable="false">{_gradients("st")}</svg>']
    for g, label in enumerate(SHOWN_STARTS):
        node = computed.get(label)
        if node is None:
            logger.warning(f"data/ruo2_snapshot.json has no computed intermediate {label} to show in 3D")
            continue
        starts = [s for s in node["starts"] if s in starts_data]
        out.append(
            f'<p class="mn-starts-head"><b>{escape(label)}</b>: {len(starts)} starts '
            f"<span>(<code>{escape(node['id'])}</code>)</span></p>"
        )
        out.append(f'<div class="mn-viewer-grid" role="group" aria-label="The starts of {escape(label)}">')
        for k, state_id in enumerate(starts, 1):
            kind = start_kind_text(starts_data[state_id]["start_kind"])
            what = f"Start {k} of {len(starts)} of {label}" + (f" ({kind})" if kind else "")
            aria = f"{what}, as MechaNet writes it for RuO2(110): the adsorbate outlined, rings on the reactive sites"
            caption = f"<b>{k}</b> {escape(kind)}" if kind else f"<b>{k}</b>"
            out.append(viewer_figure(state_id, aria, caption, "st", group=f"starts{g}", compact=True, defs=False))
        out.append("</div>")
    out.append(_scripts("../", "mn-structures.js", "mn-viewer.js"))
    return "\n".join(out) + "\n"


def slab_html():
    """tutorials/first-network.md: the reference slab in 3D, its sites ringed."""
    groups = _site_groups()
    named = "; ".join(f"{_and(numbers)}, {what}" for what, numbers in groups.items())
    label = (
        f"The RuO2(110) slab of the example in 3D, the cell and its neighbours; rings mark the "
        f"{sum(len(v) for v in groups.values())} reactive sites ({named})"
    )
    caption = (
        f"The same slab in 3D. Rings mark the reactive sites, numbered as in the labels: {escape(named)}. "
        "A dashed ring has no atom yet."
    )
    return (
        viewer_figure("ref", label, caption, "ref") + "\n" + _scripts("../", "mn-structures.js", "mn-viewer.js") + "\n"
    )


def _load_workflow():
    import importlib.util

    spec = importlib.util.spec_from_file_location("mechanet_docs_workflow", DOCS / "images" / "workflow.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def workflow_html(root, commands, logger):
    """The workflow picture of images/workflow.py, drawn inline with a link from every box to its
    command's reference page (`root`: path to the top); a two-column drawing for phones."""
    workflow = _load_workflow()

    def link(cmd):
        name, *rest = cmd.split()
        if name not in commands:
            logger.warning(f"images/workflow.py: no command page for `mechanet {name}`")
        sub = rest[0] if rest and not rest[0].startswith("-") and not rest[0].isupper() else ""
        return f"{root}reference/commands/{name}.html" + (f"#{name}-{sub}" if sub else "")

    wide = workflow.draw(link=link, themed=True)
    narrow = workflow.draw(link=link, themed=True, narrow=True)
    return f'<div class="mn-wf-inline">\n{wide}{narrow}</div>\n'


# The command behind each step of the method (science/index.md): its band in the workflow picture
# says where the step runs.
METHOD_COMMANDS = {
    "sites.html": ["init"],
    "network.html": ["generate"],
    "starting-structures.html": ["generate"],
    "stages.html": ["submit"],
    "relaxed-structures.html": ["collect"],
    "thermodynamics.html": ["thermo"],
    "descriptors.html": ["pathways", "pourbaix"],
}


def method_steps(logger):
    """[(page, title, text)] of the seven steps at the top of science/index.md."""
    text = (DOCS / "science" / "index.md").read_text(encoding="utf-8")
    steps = re.findall(r'class="mn-chain-step"[^>]*href="([^"]+)"><b>([^<]+)</b><span>([^<]+)</span>', text)
    if len(steps) != len(METHOD_COMMANDS) or {s[0] for s in steps} != set(METHOD_COMMANDS):
        logger.warning("science/index.md: the steps of its chain do not match METHOD_COMMANDS in conf.py")
    return steps


def method_svg(steps, root, narrow=False):
    """The method in one picture: the steps as linked boxes in the bands of the workflow picture."""
    workflow = _load_workflow()
    band_of = {}
    for band in workflow.BANDS:
        for row in band["rows"]:
            for item in row:
                band_of.setdefault(item[0].split()[0], band)
    groups = []
    for number, (page, title, text) in enumerate(steps, 1):
        band = band_of[METHOD_COMMANDS.get(page, ["generate"])[0]]
        if not groups or groups[-1][0] is not band:
            groups.append((band, []))
        groups[-1][1].append((number, page, title, text))
    width = 360 if narrow else 760
    pad, gap, head, bottom, band_gap = (8, 14, 52, 14, 24) if narrow else (14, 26, 36, 14, 24)
    columns = 1 if narrow else max(len(members) for _, members in groups)
    ix, iw = pad + 12, width - 2 * pad - 24
    col_w = (iw - (columns - 1) * gap) / columns
    lines = {number: _wrap(text, int(col_w / 6.4)) for _, members in groups for number, _, _, text in members}
    command_y = 43 + 16 * max(len(v) for v in lines.values()) + 4  # under the longest text
    box_h = command_y + 12
    arrow = f"mn-mt-arrow-{'narrow' if narrow else 'wide'}"
    out, y = [], pad
    for g, (band, members) in enumerate(groups):
        rows = [members[k : k + columns] for k in range(0, len(members), columns)]
        height = head + len(rows) * box_h + (len(rows) - 1) * gap + bottom
        key = band["key"]
        out.append(
            f'<rect class="mn-wf-band mn-wf-{key}" x="{pad}" y="{y}" width="{width - 2 * pad}" '
            f'height="{height}" rx="12"/>'
        )
        out.append(f'<rect class="mn-wf-accent mn-wf-{key}" x="{ix}" y="{y + 10}" width="4" height="15" rx="2"/>')
        out.append(
            f'<text class="mn-wf-title" x="{ix + 11}" y="{y + 22.5}" font-size="13.5">{escape(band["title"])}</text>'
        )
        nx, ny, anchor = (ix + 11, y + 39, "start") if narrow else (ix + iw, y + 22.5, "end")
        out.append(
            f'<text class="mn-wf-note" x="{nx}" y="{ny}" font-size="11.5" text-anchor="{anchor}">'
            f"{escape(band['note'])}</text>"
        )
        places = []
        for r, row in enumerate(rows):
            top = y + head + r * (box_h + gap)
            for c, (number, page, title, text) in enumerate(row):
                x = ix + c * (col_w + gap)
                commands = " · ".join(f"mechanet {name}" for name in METHOD_COMMANDS.get(page, []))
                out += [
                    f'<a href="{root}science/{page}" aria-label="{number}. {escape(title)}: {escape(text)} '
                    f'({escape(commands)})">',
                    f'<rect class="mn-wf-box" x="{x:.1f}" y="{top}" width="{col_w:.1f}" height="{box_h}" rx="9"/>',
                    f'<text class="mn-mt-title" x="{x + 16:.1f}" y="{top + 24}" font-size="14">{escape(title)}</text>',
                    *(
                        f'<text class="mn-wf-line" x="{x + 16:.1f}" y="{top + 43 + 16 * k}" font-size="12">'
                        f"{escape(line)}</text>"
                        for k, line in enumerate(lines[number])
                    ),
                    f'<text class="mn-mt-cmd" x="{x + 16:.1f}" y="{top + command_y}" font-size="11">'
                    f"{escape(commands)}</text>",
                    f'<circle class="mn-wf-num mn-wf-{key}" cx="{x + 1:.1f}" cy="{top + 1}" r="9.5"/>',
                    f'<text class="mn-wf-numtext" x="{x + 1:.1f}" y="{top + 5}" font-size="11" '
                    f'text-anchor="middle">{number}</text>',
                    "</a>",
                ]
                places.append((x, top))
        for (x1, t1), (x2, t2) in zip(places, places[1:]):  # from box to box within the band
            if t1 == t2:
                d = f"M{x1 + col_w + 4:.1f} {t1 + box_h / 2}H{x2 - 5:.1f}"
            else:
                d = f"M{x1 + col_w / 2:.1f} {t1 + box_h + 3}V{t2 - 5}"
            out.append(f'<path class="mn-wf-arrow" d="{d}" marker-end="url(#{arrow})"/>')
        y += height
        if g < len(groups) - 1:  # a short arrow down to the next band
            out.append(
                f'<path class="mn-wf-arrow" d="M{width / 2} {y + 3}V{y + band_gap - 5}" marker-end="url(#{arrow})"/>'
            )
            y += band_gap
    height = y + pad
    what = "MechaNet in one picture: " + "; ".join(f"{n}. {title}" for n, (_, title, _) in enumerate(steps, 1))
    head_lines = [
        f'<svg class="mn-wf mn-method mn-wf-{"narrow" if narrow else "wide"}" viewBox="0 0 {width} {height:.0f}" '
        f'role="group" aria-label="{escape(what)}. Each box links to its page.">',
        f'<defs><marker id="{arrow}" viewBox="0 0 10 10" refX="8.5" refY="5" markerWidth="7" markerHeight="7" '
        'orient="auto-start-reverse"><path class="mn-wf-arrowhead" d="M0 0L10 5L0 10z"/></marker></defs>',
        f'<rect class="mn-wf-frame" x="0.5" y="0.5" width="{width - 1}" height="{height - 1:.0f}" rx="14"/>',
    ]
    return "\n".join(head_lines + out + ["</svg>"]) + "\n"


def method_html(logger):
    """get-started/index.md: the method in one picture, wide and for phones."""
    steps = method_steps(logger)
    return f'<div class="mn-wf-inline">\n{method_svg(steps, "../")}{method_svg(steps, "../", narrow=True)}</div>\n'


def plugin_flow_html():
    """extend/how-plugins-work.md: how a plugin reaches MechaNet, drawn by images/plugin_flow.py."""
    import importlib.util

    spec = importlib.util.spec_from_file_location("mechanet_docs_plugin_flow", DOCS / "images" / "plugin_flow.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.html()


# ---------------------------------------------------------------------------
# Everything generated, before the pages are read
# ---------------------------------------------------------------------------


def generate(app):
    from sphinx.util import logging

    logger = logging.getLogger("mechanet-docs")
    _write(GENERATED / "hero_network.svg", hero_svg())
    _write(GENERATED / "hero_door.html", hero_svg(door="science/network.html#explore-the-network"))
    _write(GENERATED / "show_cycle.md", show_cycle_md())
    _write(GENERATED / "scope_table.md", scope_table_md(logger))
    _write(GENERATED / "examples_table.md", examples_table_md(logger))
    commands = command_pages(logger)
    _write(GENERATED / "settings.md", settings_md(logger))
    _write(GENERATED / "plugin_catalog.md", plugin_catalog_md())
    _write(GENERATED / "study_table.md", study_table_md())
    _write(GENERATED / "literature.md", literature_md())
    _write(GENERATED / "files.md", files_md())
    _write(GENERATED / "glossary.md", glossary_md(logger))
    _write(GENERATED / "extra" / "mechanet-literature.bib", bibtex())
    versions = changelog_versions()
    _write(GENERATED / "whats_new.md", whats_new_md(versions))
    _write(GENERATED / "whats_new_latest.md", whats_new_md(versions, latest=True))
    _write(GENERATED / "citation.md", citation_md(logger))
    _write(GENERATED / "surface_table.md", surface_table_md())
    family_pages(logger)
    _write(GENERATED / "stages.svg", stages_svg())
    for key in DECISIONS:
        _write(GENERATED / f"{key}.svg", decision_svg(key))
    # the showcase: explorer, 3D views, clickable workflow, the method in one picture
    _write(GENERATED / "explorer.html", explorer_html())
    _write(GENERATED / "static" / "mn-network.js", network_js())
    _write(GENERATED / "static" / "mn-structures.js", structures_js())
    _write(GENERATED / "starts_3d.html", starts_html(logger))
    _write(GENERATED / "slab_3d.html", slab_html())
    _write(GENERATED / "workflow_home.html", workflow_html("", commands, logger))
    _write(GENERATED / "workflow_tutorials.html", workflow_html("../", commands, logger))
    _write(GENERATED / "method.html", method_html(logger))
    _write(GENERATED / "plugin_flow.html", plugin_flow_html())


def setup(app):
    app.connect("builder-inited", generate)
