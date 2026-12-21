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
Makes the figures of the groups of an HDF5 file of the documentation, in docs/source/_static (group_starcatalog.svg):

    python docs/make_group_figures.py

Each figure illustrates one of the four groups that the figure of the files (output_files.svg, docs/make_output_figures.py) shows
in short: StarCatalog (where its columns come from). The names that a figure writes are checked by tests against the code that
writes the files (src/tests/test_group_figures.py), which also draw it again and compare it with the file of the repository, so that
when a change of this script changes it the script has to be run again. The style is the one of the figures of the files, which
this script loads for it, and so is that of the other figures of py-ananke (docs/figure_style.py).

The standard library is all that the script needs.
"""
import pathlib
import sys
import importlib.util

ROOT = pathlib.Path(__file__).resolve().parents[1]
STATIC = ROOT / "docs" / "source" / "_static"


def load_module(name, path):
    """The module of a file, loaded from it."""
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


OUTPUT = load_module("_output_figures_of_the_group_figures", ROOT / "docs" / "make_output_figures.py")
SPS = OUTPUT.SPS
text, head = OUTPUT.text, OUTPUT.head

OPTIONAL_CSS = ".opt rect{stroke-dasharray:4 3}\n.sw-opt{stroke-dasharray:4 3}\n"


def group_head(total, title, description):
    """The head of a figure of the groups: the one of the figures of the files, with the dashed boxes of what a file may not have."""
    return head(total, title, description).replace("</style>", OPTIONAL_CSS + "</style>", 1)


# -- StarCatalog: where the columns come from -------------------------------------------------------------------------------------
# the four places that the columns come from, in the order that a star goes through them: the particle that it is made of, the stellar
# population synthesis, what the isochrones give and the catalogue assembly. For each, the kind (the color) and the columns, a line of
# the box for each list. The columns that the input may not have are apart, and a magnitude is one column for each band of each system.
MAGNITUDES = "<system>_<band>"
ORIGINS = [("pink", "from particles", [["age", "feh"], ["parentid"], ["partitionid"]]),
           ("gray", "from synthesis", [["px", "py", "pz"], ["vx", "vy", "vz"], ["dmod", "minit"], ["partid"]]),
           ("amber", "from isochrones", [["mact", "mtip"], ["grav", "teff", "lum"], [MAGNITUDES]]),
           ("purple", "from assembly", [["rad", "pi", "vr"], ["glon", "glat"], ["ra", "dec"], ["mul", "mub"], ["mura", "mudec"]])]
OPTIONAL = ["satid", "dform", "helium", "carbon", "nitrogen", "oxygen", "neon", "magnesium", "silicon", "sulphur", "calcium", "alpha"]
OPTIONAL_LINES = [OPTIONAL[:6], OPTIONAL[6:]]
CATALOG_LEGEND = [("sw-pink sw-opt", "from particles, if the input has them")]


def mono_line(names):
    """The columns of a line of a box, two spaces apart."""
    return "  ".join(names)


def star_catalog():
    """The columns of the group StarCatalog, by where they come from: the particles, the synthesis, the isochrones and the assembly."""
    left, gap, top, height, step = 10, 22, 8, 102, 15
    widths = [150, 128, 150, 140]
    body, x = [], left
    for i, ((kind, title, lines), width) in enumerate(zip(ORIGINS, widths)):
        content = [("th", title)] + [("ts m", mono_line(names)) for names in lines]
        body.append(SPS.mbox(f"{kind} stp", x, top, width, height, content, 19, step))
        if i:
            body.append(f'<line class="arr" x1="{x - gap + 3}" y1="{top + height / 2}" x2="{x - 3}" y2="{top + height / 2}"/>')
        x += width + gap
    optional_top, optional_height = top + height + 12, 44
    optional = [("ts m", mono_line(names)) for names in OPTIONAL_LINES]
    body.append(f'<g class="pink stp opt"><rect x="{left}" y="{optional_top}" width="{x - gap - left}" height="{optional_height}" rx="8" '
                f'stroke-width="0.5"/>'
                + "".join(SPS.mtext((left + x - gap) / 2, optional_top + 18 + 15 * j, content, "ts m", "middle") for j, (_, content) in enumerate(optional))
                + "</g>")
    legend_y = optional_top + optional_height + 22
    lx = 14
    for cls, label in CATALOG_LEGEND:
        body.append(f'<rect class="{cls}" x="{lx}" y="{legend_y - 10}" width="14" height="14" rx="3" stroke-width="0.5"/>')
        body.append(text(lx + 22, legend_y + 2, label))
    total = legend_y + 14
    return (group_head(total, "Where the columns of the group StarCatalog come from",
                       "The columns of the group StarCatalog, by where they come from, in the order that a star goes through: the particle "
                       "gives its age, its metallicity and the indices of its parent and of its partition; the stellar population synthesis "
                       "writes the position, the velocity, the distance modulus, the initial mass and the flag of the star that sits at "
                       "the position of its particle; the isochrones give the present mass, the mass at the tip of the red giant branch, the "
                       "gravity, the temperature, the luminosity and the magnitudes; the catalogue assembly makes the distance, the parallax "
                       "and the sky coordinates and proper motions. A dashed box lists the properties of the particles that the catalogue "
                       "has only if the input has them.")
            + "\n".join(body) + "\n</svg>\n")


def figures():
    """The figures of the documentation: the file name of each, and what it holds."""
    return {"group_starcatalog.svg": star_catalog()}


def main():
    STATIC.mkdir(parents=True, exist_ok=True)
    for name, svg in figures().items():
        (STATIC / name).write_text(svg, encoding="utf-8")
        print(f"wrote {STATIC / name}")


if __name__ == "__main__":
    main()
