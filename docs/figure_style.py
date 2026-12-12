#!/usr/bin/env python
#
# Author: Adrien CR Thob
# Copyright (C) 2026  Adrien CR Thob
#
# This file is part of the py-Galaxia-ananke project,
# <https://github.com/athob/py-Galaxia-ananke>, which is licensed
# under the GNU Affero General Public License v3.0 or later (AGPL-3.0-or-later).
#
# The full copyright notice, including terms governing use, modification,
# and redistribution, is contained in the files LICENSE and COPYRIGHT,
# which can be found at the root of the source code distribution tree:
# - LICENSE <https://github.com/athob/py-Galaxia-ananke/blob/main/LICENSE>
# - COPYRIGHT <https://github.com/athob/py-Galaxia-ananke/blob/main/COPYRIGHT>
#
"""
The style that the figures of the documentation share: their colors, their light and dark modes, the boxes of the schematics, the
formulas, and the head of an SVG. It is the style of the figures of py-ananke, whose documentation these figures are read with
(docs/make_*_figures.py there), copied from its modules for the figures of the age windows (the colors and the polylines), the
extinction (the CSS, the head, the texts and the boxes) and the kernels (the formulas), so that a figure of one repository cannot be
told from one of the other. It is not changed here: a change of the style is made in py-ananke and copied from there again.
Standard library only.
"""
from xml.sax.saxutils import escape

import numpy as np

# the colors of the windows, in the light mode and in the dark one
PALETTE = [("#257de0", "#338ced"), ("#f47230", "#e76624"), ("#00b894", "#00a888"),
           ("#f2a600", "#d28e05"), ("#ee7fac", "#e24d8b"), ("#6a4ce2", "#9887ef")]

INK, MUTED, RULE = ("#1a1a1a", "#efefef"), ("#666666", "#9c9c9c"), ("#c2c2c2", "#474747")

SURFACE, BORDER = ("#ffffff", "#0d1117"), ("#d3d1c7", "#30363d")


def simplify(points, tolerance=0.25):
    """The points of a curve without those that a straight line gets within ``tolerance`` of (Ramer-Douglas-Peucker)."""
    points = np.asarray(points, dtype=float)
    if len(points) < 3:
        return points
    start, end = points[0], points[-1]
    chord = end - start
    length = np.hypot(*chord)
    if length:
        distance = np.abs(chord[0] * (points[:, 1] - start[1]) - chord[1] * (points[:, 0] - start[0])) / length
    else:
        distance = np.hypot(*(points - start).T)
    i = int(np.argmax(distance))
    if distance[i] > tolerance:
        return np.vstack([simplify(points[:i + 1], tolerance)[:-1], simplify(points[i:], tolerance)])
    return np.vstack([start, end])


def polyline(points, classes):
    text = " ".join(f"{x:.1f},{y:.1f}" for x, y in simplify(points))
    return f'<polyline class="{classes}" points="{text}"/>'


# the colors of the boxes of the schematic, as those of the pipeline of docs/source/_static/pipeline.svg
GRAY = ("#F1EFE8", "#5F5E5A", "#444441"), ("#444441", "#B4B2A9", "#D3D1C7")      # fill, line, text; light mode, then dark
PURPLE = ("#EEEDFE", "#534AB7", "#3C3489"), ("#3C3489", "#AFA9EC", "#CECBF6")
SCHEMATIC_MUTED = ("#5F5E5A", "#B4B2A9")


def style():
    """The CSS of a figure: what does not depend on the color mode, then the colors of the light mode and of the dark one."""
    def colors(mode):
        rules = [f".bg{{fill:{SURFACE[mode]};stroke:{BORDER[mode]}}}",
                 f".th{{fill:{INK[mode]}}}", f".ts{{fill:{MUTED[mode]}}}", f".ann{{stroke:{SURFACE[mode]}}}",
                 f".axis{{stroke:{RULE[mode]}}}", f".edge{{stroke:{MUTED[mode]}}}",
                 f".gray rect{{fill:{GRAY[mode][0]};stroke:{GRAY[mode][1]}}}", f".gray .th{{fill:{GRAY[mode][2]}}}",
                 f".gray .ts{{fill:{GRAY[mode][1]}}}",
                 f".purple rect{{fill:{PURPLE[mode][0]};stroke:{PURPLE[mode][1]}}}", f".purple .th{{fill:{PURPLE[mode][2]}}}",
                 f".purple .ts{{fill:{PURPLE[mode][1]}}}",
                 f".knob rect{{fill:{SURFACE[mode]};stroke:{SCHEMATIC_MUTED[mode]}}}", f".knob .th{{fill:{INK[mode]}}}",
                 f".knob .ts{{fill:{MUTED[mode]}}}",
                 f".arr{{stroke:{SCHEMATIC_MUTED[mode]}}}", f".dash{{stroke:{SCHEMATIC_MUTED[mode]}}}",
                 f"#arrow path{{stroke:{SCHEMATIC_MUTED[mode]}}}",
                 f".sw-gray{{fill:{GRAY[mode][0]};stroke:{GRAY[mode][1]}}}",
                 f".sw-purple{{fill:{PURPLE[mode][0]};stroke:{PURPLE[mode][1]}}}",
                 f".sw-knob{{fill:{SURFACE[mode]};stroke:{SCHEMATIC_MUTED[mode]}}}",
                 f".out{{fill:{MUTED[mode]};stroke:none}}", f".hull{{fill:{MUTED[mode]};stroke:none}}",
                 f".dot{{fill:{SURFACE[mode]};stroke:{INK[mode]}}}", f".query{{stroke:{INK[mode]}}}",
                 f".tri{{stroke:{MUTED[mode]}}}", f".ring{{stroke:{MUTED[mode]}}}", f".ray{{stroke:{INK[mode]}}}",
                 f".ghost{{fill:none;stroke:{MUTED[mode]}}}", f".observer{{fill:{INK[mode]};stroke:{SURFACE[mode]}}}"]
        rules += [f".b{k}{{stroke:{colors_k[mode]}}}" for k, colors_k in enumerate(PALETTE)]
        rules += [f".s{k}{{fill:{colors_k[mode]};stroke:{colors_k[mode]}}}" for k, colors_k in enumerate(PALETTE)]
        return rules
    fixed = ['text{font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Helvetica,Arial,sans-serif}',
             ".th{font-size:14px;font-weight:500}", ".ts{font-size:12px}",
             ".ann{paint-order:stroke;stroke-width:3px;stroke-linejoin:round}",
             '.m{font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,"Liberation Mono",monospace}',
             ".axis{stroke-width:0.5}", ".edge{stroke-width:0.5;stroke-dasharray:3 3}", ".dot{stroke-width:1}",
             ".arr{stroke-width:1.5;fill:none;marker-end:url(#arrow)}",
             ".dash{stroke-width:1;stroke-dasharray:4 3;fill:none;marker-end:url(#arrow)}",
             ".knob rect{stroke-dasharray:4 3}", ".sw-knob{stroke-dasharray:4 3}",
             ".out{fill-opacity:0.12}", ".hull{fill-opacity:0.08}",
             ".tri{stroke-width:0.8;fill:none}", ".ring{stroke-width:0.8;stroke-dasharray:4 3;fill:none}",
             ".ray{stroke-width:1.2;stroke-dasharray:5 3;fill:none}", ".ghost{stroke-width:1}", ".observer{stroke-width:1}",
             ".fin{fill:none;stroke-width:2.2;stroke-linejoin:round;stroke-linecap:round}",
             ".thin{fill:none;stroke-width:1.2;stroke-linejoin:round}",
             ".query{fill:none;stroke-width:2.6;stroke-linejoin:round;stroke-linecap:round}"]
    return "\n".join(fixed + colors(0) + ["@media (prefers-color-scheme:dark){"] + colors(1) + ["}"])


def base_head(total, title, description):
    # (no width and no height, only the viewBox: the figure takes the width of what it is shown in, instead of its own 680)
    return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 680 {total}" role="img" aria-labelledby="title desc">\n'
            f'<title id="title">{escape(title)}</title>\n<desc id="desc">{escape(description)}</desc>\n'
            f'<style>\n{style()}\n</style>\n'
            f'<defs><marker id="arrow" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6" markerHeight="6" orient="auto">'
            f'<path d="M2 1L8 5L2 9" fill="none" stroke="#5F5E5A" stroke-width="1.5" stroke-linecap="round" '
            f'stroke-linejoin="round"/></marker></defs>\n'
            f'<rect class="bg" x="0.5" y="0.5" width="679" height="{total - 1}" rx="10"/>\n')


def text(x, y, content, classes="ts", anchor="start"):
    x = f"{x:.1f}" if isinstance(x, float) else x
    y = f"{y:.1f}" if isinstance(y, float) else y
    return f'<text class="{classes}" x="{x}" y="{y}" text-anchor="{anchor}">{escape(content)}</text>'


def box(kind, x, y, width, height, lines, first=22, step=17):
    """A box of a schematic: ``lines`` are ``(classes, content)``, from its top, the first being its title."""
    body = [f'<rect x="{x}" y="{y}" width="{width}" height="{height}" rx="8" stroke-width="0.5"/>']
    for i, (classes, content) in enumerate(lines):
        body.append(text(x + width / 2, y + first + step * i, content, classes, "middle"))
    return f'<g class="{kind}">' + "".join(body) + "</g>"


# the symbols of the formulas are drawn as formulas: in italics and in a serif font, with subscripts and superscripts. What is
# written between dollars in the text of a figure is a formula, as it is in the README and in the docstrings.
SIGNS = ("\u2295", "\u21d2")        # a circled plus, and a rightwards double arrow
# their size, and how far under the middle of the panels their baseline is: these glyphs are centered on the axis of the
# formulas of a font, about a quarter of its size over the baseline (a baseline is the one thing that all the renderers of
# SVG agree on, where they do not agree on ``dominant-baseline``)
SIGN_SIZE, SIGN_DROP = 30, 7.5
MATH_CSS = (".mt{font-family:\"STIX Two Math\",\"Cambria Math\",\"Latin Modern Math\",\"Times New Roman\",Times,serif}\n"
            ".mi{font-style:italic}\n"
            f".sign{{font-size:{SIGN_SIZE}px}}\n")
SYMBOLS = {"\\pi": "\u03c0", "\\rho": "\u03c1", "\\times": "\u00d7", "\\mu": "\u03bc", "\\epsilon": "\u03b5",
           "\\sigma": "\u03c3"}
# the shifts, in pixels, of a subscript and of a superscript, and the size of both, a fraction of the text
SUB, SUP = 3, -5
SCRIPT_SIZE = "75%"


def head(total, title, description):
    """The head of the figure: the base one, with what the formulas and the signs between the panels need."""
    return base_head(total, title, description).replace("</style>", MATH_CSS + "</style>", 1)


def formula(content):
    """The tspans of a formula, and how far from the line the end of it leaves the text: a letter is in italics, a digit and a
    sign are not, ``_`` and ``^`` give a subscript and a superscript (of one character, or of what is between braces), and
    ``\\pi``, ``\\rho`` and ``\\times`` are what they say."""
    tokens, i = [], 0
    while i < len(content):
        if content[i] in "_^":
            kind = "sub" if content[i] == "_" else "sup"
            if content[i + 1] == "{":
                end = content.index("}", i)
                script, i = content[i + 2:end], end + 1
            else:
                script, i = content[i + 1], i + 2
            tokens.append((kind, script))
        elif content[i] == "\\":
            name = next(symbol for symbol in SYMBOLS if content.startswith(symbol, i))
            tokens.append(("mi", SYMBOLS[name]))
            i += len(name)
        else:
            tokens.append(("mi" if content[i].isalpha() else "mn", content[i]))
            i += 1
    out, shift = [], 0
    for kind, value in tokens:
        want = {"sub": SUB, "sup": SUP}.get(kind, 0)
        shift_by, shift = want - shift, want       # (a script moves the text off the line, and what follows brings it back)
        attrs = f' dy="{shift_by}"' if shift_by else ""
        if kind in ("sub", "sup"):
            attrs += f' class="mi {kind}" font-size="{SCRIPT_SIZE}"'
        else:
            attrs += f' class="{kind}"'
        out.append(f"<tspan{attrs}>{escape(value)}</tspan>")
    return "".join(out), shift


def mtext(x, y, content, classes="ts", anchor="start"):
    """A text of the figure, in which what is between dollars is a formula."""
    x = f"{x:.1f}" if isinstance(x, float) else x
    y = f"{y:.1f}" if isinstance(y, float) else y
    parts, left = [], 0
    for k, piece in enumerate(content.split("$")):
        if k % 2:
            markup, left = formula(piece)
            parts.append(f'<tspan class="mt">{markup}</tspan>')
        elif piece:
            # (what follows a formula that ends in a script is brought back to the line by its first tspan)
            parts.append(f'<tspan dy="{-left}">{escape(piece)}</tspan>' if left else escape(piece))
            left = 0
    return f'<text class="{classes}" x="{x}" y="{y}" text-anchor="{anchor}" xml:space="preserve">{"".join(parts)}</text>'
