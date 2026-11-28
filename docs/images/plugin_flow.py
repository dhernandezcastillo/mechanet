"""Draw how a plugin reaches MechaNet: where it comes from, how it is loaded, what uses it.

The documentation draws it inline on extend/how-plugins-work.md: conf.py calls draw() and
writes the result into _generated/plugin_flow.html, once as wide and once for phones. The
colours and fonts are classes of mechanet.css (those of the workflow drawing, images/workflow.py),
so the drawing follows light and dark mode; every box links to the section or page that explains it.

    python docs/images/plugin_flow.py out.html     (both drawings, for a look outside the build)
"""

import sys
from html import escape
from pathlib import Path

W, PAD, NARROW_W, NARROW_PAD = 760, 14, 360, 8
HEAD, NARROW_HEAD, BOTTOM, BAND_GAP, ROW_GAP = 36, 52, 14, 26, 14
CHAR_W = 5.9  # average width of a character of the 12 px text, for wrapping

# (title, title is code, text, command or "", link); the links are relative to extend/
BANDS = [
    dict(
        key="laptop",
        title="Where a plugin comes from",
        note="a package, a file, or both",
        arrows=False,
        narrow_columns=1,
        boxes=[
            (
                "An installed package",
                False,
                "Entry points in its pyproject.toml; after pip install every project has it.",
                "[project.entry-points]",
                "#an-installed-package",
            ),
            (
                "A local file",
                False,
                "A .py file listed under plugins: in project.yaml, copied into the project and every campaign.",
                "init SLAB --plugin FILE",
                "#a-local-file",
            ),
        ],
    ),
    dict(
        key="cluster",
        title="Loading",
        note="each piece is checked as it is added",
        arrows=True,
        narrow_columns=1,
        boxes=[
            (
                "register(registry)",
                True,
                "The plugin's own function hands over each piece.",
                "registry.add_family(...)",
                "#the-registry",
            ),
            (
                "The registry",
                False,
                "Reactions, species, adsorbates, families, commands, calculators and literature.",
                "",
                "#the-registry",
            ),
            (
                "mechanet plugins",
                True,
                "Lists what is loaded, and every plugin that failed to load.",
                "",
                "#what-mechanet-plugins-lists",
            ),
        ],
    ),
    dict(
        key="analysis",
        title="What uses it",
        note="as it uses the built-in chemistry",
        arrows=False,
        narrow_columns=2,
        boxes=[
            (
                "The network",
                False,
                "Families write it; the builder places the adsorbates.",
                "generate",
                "families.html",
            ),
            (
                "The analyses",
                False,
                "Structures are read back; free energies follow the reaction.",
                "collect, thermo, ...",
                "reactions.html",
            ),
            ("Plugin commands", False, "Each one a command of its own.", "mechanet NAME", "commands-calculators.html"),
            (
                "Calculators",
                False,
                "ML potentials relax the starts before DFT.",
                "prescreen",
                "commands-calculators.html#calculators",
            ),
        ],
    ),
]
DESCRIPTION = (
    "How a plugin reaches MechaNet. Where it comes from: an installed package, through the entry points "
    "of its pyproject.toml, or a local file listed under plugins: in project.yaml (init --plugin FILE), "
    "or both. Loading: the plugin's register(registry) function hands each piece to the registry, which "
    "holds the reactions, species, adsorbates, families, commands, calculators and literature, and "
    "mechanet plugins lists what is loaded and what failed. What uses it: generate builds the network "
    "from the families, the analyses read the structures and follow the reaction, plugin commands run "
    "as mechanet NAME, and calculators relax the starts in prescreen."
)


def wrap(text, width):
    """Lines of at most ``width`` characters, broken between words."""
    lines, line = [], ""
    for word in text.split():
        trial = f"{line} {word}" if line else word
        if len(trial) > width and line:
            lines.append(line)
            line = word
        else:
            line = trial
    return lines + [line] if line else lines


def label(x, y, s, size, css, anchor="start"):
    return f'<text class="{css}" x="{x:.1f}" y="{y:.1f}" font-size="{size}" text-anchor="{anchor}">{escape(s)}</text>'


def draw(narrow=False):
    """The drawing as SVG text: three bands, top to bottom; wide, or for phones (``narrow``)."""
    width, pad, head = (NARROW_W, NARROW_PAD, NARROW_HEAD) if narrow else (W, PAD, HEAD)
    gap = 14 if narrow else 26
    ix, iw = pad + 12, width - 2 * pad - 24
    arrow = f"mn-pf-arrow-{'narrow' if narrow else 'wide'}"
    out, y, band_boxes = [], pad, []
    for b, band in enumerate(BANDS):
        boxes = band["boxes"]
        columns = band["narrow_columns"] if narrow else len(boxes)
        box_gap = gap if band["arrows"] or narrow else 14
        col_w = (iw - (columns - 1) * box_gap) / columns
        texts = [wrap(text, int((col_w - 26) / CHAR_W)) for _, _, text, _, _ in boxes]
        rows = [list(range(k, min(k + columns, len(boxes)))) for k in range(0, len(boxes), columns)]
        # every box of a row as high as the fullest: its title, text lines and command
        heights = [
            41 + 16 * max(len(texts[k]) for k in row) + (18 if any(boxes[k][3] for k in row) else 0) for row in rows
        ]
        row_gap = ROW_GAP + 8 if band["arrows"] else ROW_GAP  # room for an arrow between rows
        height = head + sum(heights) + (len(rows) - 1) * row_gap + BOTTOM
        key = band["key"]
        out.append(
            f'<rect class="mn-wf-band mn-wf-{key}" x="{pad}" y="{y}" width="{width - 2 * pad}" '
            f'height="{height}" rx="12"/>'
        )
        out.append(f'<rect class="mn-wf-accent mn-wf-{key}" x="{ix}" y="{y + 10}" width="4" height="15" rx="2"/>')
        out.append(label(ix + 11, y + 22.5, band["title"], 13.5, "mn-wf-title"))
        if narrow:
            out.append(label(ix + 11, y + 39, band["note"], 11.5, "mn-wf-note"))
        else:
            out.append(label(ix + iw, y + 22.5, band["note"], 11.5, "mn-wf-note", anchor="end"))
        placed, top = [], y + head
        for row, box_h in zip(rows, heights):
            for c, k in enumerate(row):
                title, code, text, cmd, link = boxes[k]
                x = ix + c * (col_w + box_gap)
                words = f"{title}: {text}" + (f" ({cmd})" if cmd else "")
                out += [
                    f'<a href="{escape(link)}" aria-label="{escape(words)}">',
                    f'<rect class="mn-wf-box" x="{x:.1f}" y="{top}" width="{col_w:.1f}" height="{box_h}" rx="9"/>',
                    label(x + 14, top + 23, title, 13 if code else 14, "mn-wf-cmd" if code else "mn-mt-title"),
                    *(label(x + 14, top + 42 + 16 * n, line, 12, "mn-wf-line") for n, line in enumerate(texts[k])),
                ]
                if cmd:
                    out.append(label(x + 14, top + box_h - 11, cmd, 11, "mn-mt-cmd"))
                out.append("</a>")
                placed.append((x, top, box_h))
            top += box_h + row_gap
        if band["arrows"]:  # from box to box: across a row, or down a column
            for (x1, t1, h1), (x2, t2, _) in zip(placed, placed[1:]):
                if t1 == t2:
                    d = f"M{x1 + col_w + 4:.1f} {t1 + h1 / 2}H{x2 - 5:.1f}"
                else:
                    d = f"M{x1 + col_w / 2:.1f} {t1 + h1 + 3}V{t2 - 5}"
                out.append(f'<path class="mn-wf-arrow" d="{d}" marker-end="url(#{arrow})"/>')
        band_boxes.append((placed, col_w, y, y + height))
        y += height
        if b < len(BANDS) - 1:
            y += BAND_GAP
    (sources, src_w, _, src_end), (loading, load_w, load_top, load_end), (_, _, uses_top, _) = band_boxes
    if narrow:  # one column: a short arrow down from band to band
        for end, top in ((src_end, load_top), (load_end, uses_top)):
            out.append(f'<path class="mn-wf-arrow" d="M{width / 2} {end + 3}V{top - 5}" marker-end="url(#{arrow})"/>')
    else:  # every source into register(registry), and the registry on to what uses it
        (reg_x, reg_top, _), (registry_x, registry_top, registry_h) = loading[0], loading[1]
        bend = src_end + BAND_GAP / 2
        for x, top, h in sources:
            d = f"M{x + src_w / 2:.1f} {top + h + 3}V{bend:.1f}H{reg_x + load_w / 2:.1f}V{reg_top - 5}"
            out.append(f'<path class="mn-wf-arrow" d="{d}" marker-end="url(#{arrow})"/>')
        d = f"M{registry_x + load_w / 2:.1f} {registry_top + registry_h + 3}V{uses_top - 5}"
        out.append(f'<path class="mn-wf-arrow" d="{d}" marker-end="url(#{arrow})"/>')
    height = y + pad
    return (
        "\n".join(
            [
                f'<svg class="mn-wf mn-wf-{"narrow" if narrow else "wide"}" viewBox="0 0 {width} {height:.0f}" '
                f'role="group" aria-label="{escape(DESCRIPTION)} Each box links to its section.">',
                f'<defs><marker id="{arrow}" viewBox="0 0 10 10" refX="8.5" refY="5" markerWidth="7" markerHeight="7" '
                'orient="auto-start-reverse"><path class="mn-wf-arrowhead" d="M0 0L10 5L0 10z"/></marker></defs>',
                f'<rect class="mn-wf-frame" x="0.5" y="0.5" width="{width - 1}" height="{height - 1:.0f}" rx="14"/>',
                *out,
                "</svg>",
            ]
        )
        + "\n"
    )


def html():
    """Both drawings, as the page includes them (the narrow one shows on phones only)."""
    return f'<div class="mn-wf-inline">\n{draw()}{draw(narrow=True)}</div>\n'


if __name__ == "__main__":
    Path(sys.argv[1] if len(sys.argv) > 1 else "plugin_flow.html").write_text(html(), encoding="utf-8")
