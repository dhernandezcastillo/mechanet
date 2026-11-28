"""Draw workflow.svg: the commands of a study in three bands (set-up, calculations, analysis).

    python docs/images/workflow.py docs/images/workflow.svg

workflow.png, which the README shows (PyPI does not show every SVG), is the same drawing
rendered by a browser at twice the size. The documentation draws it inline instead: conf.py
calls draw() with a link for every box (its command's reference page), the colours of
mechanet.css (light and dark mode) and, for phones, two boxes a row.
"""

import sys
from html import escape
from pathlib import Path

W, PAD = 760, 14
BX, BW = PAD, W - 2 * PAD  # band rectangle
IX, IW = BX + 12, BW - 24  # band content
GAP, BOX_H, HEAD, BOTTOM, ROW_GAP, BAND_GAP = 20, 56, 36, 14, 26, 22
NARROW_W, NARROW_PAD, NARROW_GAP, NARROW_COLUMNS = 360, 8, 14, 2  # the drawing for phones
MONO = "ui-monospace,SFMono-Regular,Menlo,Consolas,'DejaVu Sans Mono','Liberation Mono',monospace"
SANS = "system-ui,-apple-system,'Segoe UI',Roboto,'Helvetica Neue',Arial,'DejaVu Sans',sans-serif"

BANDS = [
    dict(
        key="laptop",
        title="Set-up",
        note="any computer, no DFT",
        fill="#f1f0ec",
        stroke="#e1e0d9",
        accent="#52514e",
        rows=[
            [
                ("init SLAB", "finds the sites,", "writes project.yaml"),
                ("generate", "intermediates, steps,", "cycles, structures"),
                ("plan", "what the study", "will cost"),
                ("show-cycle ID", "one mechanism,", "as equations"),
            ]
        ],
    ),
    dict(
        key="cluster",
        title="Calculations",
        note="HPC system: SLURM, VASP, your PAW files",
        fill="#ebf2fb",
        stroke="#d3e2f4",
        accent="#1f62b4",
        rows=[
            [
                ("cluster import", "a profile from", "your job script"),
                ("references", "H₂ and H₂O with", "your settings"),
                ("submit --pilot", "test the protocol,", "get timings"),
                ("submit", "every structure;", "repeat any time"),
                ("status", "what is done, and", "what needs you"),
            ],
            [
                ("collect", "parse and check", "every run"),
                ("select", "the variants for", "frequencies"),
                ("submit --selected --through freq", "partial Hessians by finite displacements,", "restartable", 2),
            ],
        ],
    ),
    dict(
        key="analysis",
        title="Analysis",
        note="any computer, once results are in",
        fill="#ecf6ec",
        stroke="#d2e8d3",
        accent="#17761a",
        rows=[
            [
                ("pourbaix --plot", "stable surface", "terminations"),
                ("thermo", "free energies,", "limiting potentials"),
                ("plot-profile ID", "the free-energy", "diagram"),
                ("pathways --rank", "the best route", "over every cycle"),
                ("report", "everything in", "report.md"),
            ]
        ],
    ),
]
DESCRIPTION = (
    "Seventeen mechanet commands in three bands. Set-up, on any computer without DFT: init, generate, "
    "plan, show-cycle. Calculations, on an HPC system with SLURM and VASP: cluster import, references, "
    "submit --pilot, submit, status, collect, select, submit --selected --through freq. Analysis, on any "
    "computer once the results are in: pourbaix --plot, thermo, plot-profile, pathways --rank, report."
)


def text(x, y, s, size, fill, family=SANS, weight=None, anchor="middle", css=None):
    """An SVG text; with `css` its class gives the font and the colour (the drawing inside a page)."""
    w = f' font-weight="{weight}"' if weight else ""
    if css:
        return (
            f'<text class="{css}" x="{x:.1f}" y="{y:.1f}" font-size="{size}" text-anchor="{anchor}"{w}>'
            f"{escape(s)}</text>"
        )
    return (
        f'<text x="{x:.1f}" y="{y:.1f}" font-family="{family}" font-size="{size}" fill="{fill}"'
        f' text-anchor="{anchor}"{w}>{escape(s)}</text>'
    )


def band_rows(band, narrow=False):
    """The rows of boxes of a band: as written, or NARROW_COLUMNS boxes a row (a wide box alone)."""
    if not narrow:
        return band["rows"]
    rows, row, used = [], [], 0
    for item in (item for written in band["rows"] for item in written):
        span = item[3] if len(item) > 3 else 1
        if row and used + span > NARROW_COLUMNS:
            rows.append(row)
            row, used = [], 0
        row.append(item)
        used += span
    return rows + [row] if row else rows


def draw(link=None, themed=False, narrow=False):
    """The drawing as SVG text.

    link: a function from a box's command (e.g. "submit --pilot") to the address the box links to;
    without it no box is a link. themed: classes of mechanet.css give the colours and fonts, so that
    the drawing follows light and dark mode, and the page sizes it. narrow: two boxes a row.
    """
    width, pad, gap = (NARROW_W, NARROW_PAD, NARROW_GAP) if narrow else (W, PAD, GAP)
    bx, bw = pad, width - 2 * pad
    ix, iw = bx + 12, bw - 24
    head = HEAD + 16 if narrow else HEAD  # on a phone the note goes under the title
    arrow = f"mn-wf-arrow-{'narrow' if narrow else 'wide'}" if themed else "arrow"

    def paint(name, **colours):
        """class="name" in the themed drawing; the fixed colours of the file otherwise."""
        if themed:
            return f' class="{name}"'
        return "".join(f' {key.replace("_", "-")}="{value}"' for key, value in colours.items())

    def css(name):
        return name if themed else None

    out, y, number = [], pad, 0
    for b_index, band in enumerate(BANDS):
        rows = band_rows(band, narrow)
        key = band["key"]
        height = head + len(rows) * BOX_H + (len(rows) - 1) * ROW_GAP + BOTTOM
        band_paint = paint(f"mn-wf-band mn-wf-{key}", fill=band["fill"], stroke=band["stroke"])
        out.append(f'<rect x="{bx}" y="{y}" width="{bw}" height="{height}" rx="12"{band_paint}/>')
        accent = paint(f"mn-wf-accent mn-wf-{key}", fill=band["accent"])
        out.append(f'<rect x="{ix}" y="{y + 10}" width="4" height="15" rx="2"{accent}/>')
        out.append(
            text(ix + 11, y + 22.5, band["title"], 13.5, "#0b0b0b", weight=650, anchor="start", css=css("mn-wf-title"))
        )
        if narrow:
            out.append(text(ix + 11, y + 39, band["note"], 11.5, "#5f5e59", anchor="start", css=css("mn-wf-note")))
        else:
            out.append(text(ix + iw, y + 22.5, band["note"], 11.5, "#5f5e59", anchor="end", css=css("mn-wf-note")))
        row_boxes = []
        for r_index, row in enumerate(rows):
            top = y + head + r_index * (BOX_H + ROW_GAP)
            ncols = NARROW_COLUMNS if narrow else 4 if len(rows) == 1 and len(row) == 4 else 5
            col_w = (iw - (ncols - 1) * gap) / ncols
            col, placed = 0, []
            for item in row:
                cmd, line1, line2 = item[:3]
                span = item[3] if len(item) > 3 else 1
                number += 1
                x = ix + col * (col_w + gap)
                w = span * col_w + (span - 1) * gap
                cx = x + w / 2
                if link:
                    label = f"mechanet {cmd}: {line1} {line2} (its reference page)"
                    out.append(f'<a href="{escape(link(cmd))}" aria-label="{escape(label)}">')
                box = paint("mn-wf-box", fill="#ffffff", stroke="#d4d2ca")
                out.append(f'<rect x="{x:.1f}" y="{top}" width="{w:.1f}" height="{BOX_H}" rx="8"{box}/>')
                out.append(text(cx, top + 20.5, cmd, 12, "#0b0b0b", MONO, 600, css=css("mn-wf-cmd")))
                out.append(text(cx, top + 36.5, line1, 11, "#5f5e59", css=css("mn-wf-line")))
                out.append(text(cx, top + 50, line2, 11, "#5f5e59", css=css("mn-wf-line")))
                # step number on the top-left corner
                badge = paint(f"mn-wf-num mn-wf-{key}", fill=band["accent"], stroke=band["fill"], stroke_width="2")
                out.append(f'<circle cx="{x + 1:.1f}" cy="{top + 1}" r="8.5"{badge}/>')
                out.append(text(x + 1, top + 4.8, str(number), 10, "#ffffff", weight=700, css=css("mn-wf-numtext")))
                if link:
                    out.append("</a>")
                placed.append((x, top, w))
                col += span
            line = paint("mn-wf-arrow", stroke="#8d8b84", stroke_width="1.5", fill="none")
            for (x1, t1, w1), (x2, _, _) in zip(placed, placed[1:]):  # arrows along the row
                mid = t1 + BOX_H / 2
                out.append(f'<path d="M{x1 + w1 + 4:.1f} {mid}H{x2 - 5:.1f}"{line} marker-end="url(#{arrow})"/>')
            row_boxes.append(placed)
        for upper, lower in zip(row_boxes, row_boxes[1:]):  # wrap from the end of a row to the next row
            x1, t1, w1 = upper[-1]
            x2, t2, w2 = lower[0]
            sx, sy, ex = x1 + w1 / 2, t1 + BOX_H + 3, x2 + w2 / 2
            my = t1 + BOX_H + ROW_GAP / 2
            out.append(
                f'<path d="M{sx:.1f} {sy}V{my - 6}Q{sx:.1f} {my} {sx - 6:.1f} {my}H{ex + 6:.1f}'
                f'Q{ex:.1f} {my} {ex:.1f} {my + 6}V{t2 - 5}"{line} marker-end="url(#{arrow})"/>'
            )
        y += height
        if b_index < len(BANDS) - 1:  # a short arrow down to the next band
            down = paint("mn-wf-arrow", stroke="#8d8b84", stroke_width="1.5")
            out.append(f'<path d="M{width / 2} {y + 3}V{y + BAND_GAP - 5}"{down} marker-end="url(#{arrow})"/>')
            y += BAND_GAP
    H = y + pad
    marker = (
        f'<defs><marker id="{arrow}" viewBox="0 0 10 10" refX="8.5" refY="5" markerWidth="7" markerHeight="7"'
        f' orient="auto-start-reverse"><path d="M0 0L10 5L0 10z"{paint("mn-wf-arrowhead", fill="#8d8b84")}/>'
        "</marker></defs>"
    )
    frame_paint = paint("mn-wf-frame", fill="#fbfbf9", stroke="#e1e0d9")
    frame = f'<rect x="0.5" y="0.5" width="{width - 1}" height="{H - 1}" rx="14"{frame_paint}/>'
    if themed:
        what = "The MechaNet workflow. " + DESCRIPTION
        if link:
            what += " Each box links to its command's reference page."
        head_lines = [
            f'<svg class="mn-wf mn-wf-{"narrow" if narrow else "wide"}" viewBox="0 0 {width} {H}"'
            f' role="{"group" if link else "img"}" aria-label="{escape(what)}">'
        ]
    else:
        head_lines = [
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" role="img"'
            ' aria-labelledby="t d">',
            '<title id="t">The MechaNet workflow</title>',
            f'<desc id="d">{DESCRIPTION}</desc>',
        ]
    return "\n".join([*head_lines, marker, frame, *out, "</svg>"]) + "\n"


def main():
    return draw()


if __name__ == "__main__":
    Path(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).with_name("workflow.svg")).write_text(
        main(), encoding="utf-8"
    )
