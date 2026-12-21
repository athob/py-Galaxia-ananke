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
Makes the figures of the groups of an HDF5 file of the documentation, in docs/source/_static (group_starcatalog.svg, group_parentparticles.svg):

    python docs/make_group_figures.py

Each figure illustrates one of the four groups that the figure of the files (output_files.svg, docs/make_output_figures.py) shows
in short: StarCatalog (where its columns come from) and ParentParticles (a toy example of the parents of one file, and the statistics
of their stars). The names that a figure writes are checked by tests against the code that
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

GROUP_CSS = (".opt rect{stroke-dasharray:4 3}\n.sw-opt{stroke-dasharray:4 3}\n"
             ".band{fill-opacity:0.14}\n.band.s0{stroke:none}\n.tiny{font-size:10px}\n.vert{font-size:11px}\n")


def group_head(total, title, description):
    """The head of a figure of the groups: the one of the figures of the files, with the dashed boxes of what a file may not have and
    the bands of the rows of a table."""
    return head(total, title, description).replace("</style>", GROUP_CSS + "</style>", 1)


def legend(entries, y, left=14):
    """The legend of a figure: ``entries`` are ``(kind, what, label)``, each a sign followed by its label. The sign is a swatch of the
    class ``what`` for a ``"swatch"``, the stars of the partitions ``what``, each followed by its number, for a ``"stars"``, a parent particle with its kernel for a
    ``"particle"`` and a mass as the figures write it for a ``"mass"`` (``what`` is the number)."""
    body, x = [], left
    for kind, what, label in entries:
        if kind == "swatch":
            body.append(f'<rect class="{what}" x="{x}" y="{y - 10}" width="14" height="14" rx="3" stroke-width="0.5"/>')
            advance = 22
        elif kind == "stars":
            for k, partition in enumerate(what):
                body.append(OUTPUT.star(x + 6 + 24 * k, y - 3, partition).replace('r="4.5"', 'r="5"'))
                body.append(text(x + 14 + 24 * k, y + 2, str(partition)))
            advance = 24 * len(what) + 10
        elif kind == "particle":
            body.append(f'<circle class="ring" cx="{x + 8}" cy="{y - 3}" r="8"/><circle class="observer" cx="{x + 8}" cy="{y - 3}" r="2"/>')
            advance = 24
        else:
            body.append(text(x, y, f"{what:.1f}", "ts tiny"))
            advance = 21
        body.append(text(x + advance, y + 2, label))
        x += advance + int(len(label) * 5.8) + 16
    return body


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
    body += legend([("swatch", "sw-pink sw-opt", "from particles, if the input has them")], legend_y)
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


# -- ParentParticles: the parents of a file, and the statistics of their stars -----------------------------------------------------
# a toy example: four parent particles, in the order of the input, with the stars that they make, each at an offset from its particle
# (in pixels) with the partition that it has and its initial mass (in solar masses). The figure draws the group of the file of
# the partition ``FILE_PARTITION``: the parents that have a star in it (the last parent has none, and is not in the file), the
# statistics of their stars in it, and over all the partitions. All of them are worked out from the toy and not drawn by hand.
TOY_PARENTS = [[(-12, -7, 0, 1.2), (10, -12, 0, 0.8), (2, 14, 1, 1.5)],
               [(-14, 5, 0, 2.1), (7, 7, 1, 0.9), (17, -5, 2, 1.4), (-3, -17, 2, 1.1), (0, 17, 2, 0.7)],
               [(-17, -4, 0, 0.6), (-2, 11, 0, 1.7), (14, -10, 0, 1.0), (7, 15, 2, 0.8)],
               [(-10, 0, 1, 1.3), (11, 6, 2, 1.0)]]
FILE_PARTITION = 0
INPUT_DATASETS = ["pos3", "vel3", "massinit", "age", "feh", "h_cubic"]          # what the input says of a parent (the kernels last)
# the datasets of the statistics, in the order of the rows, with the group of rows that each belongs to and what its label says
PARENT_STATISTICS = [("this", ["star_count", "minit_sum"]), ("all", ["parent_partition_count", "parent_star_count", "parent_minit_sum"])]
GROUP_LABELS = {"this": ["in this", "file"], "all": ["in all the", "partitions"]}      # the labels of the groups of rows, in two lines
PARENT_LEGEND = [("particle", None, "parent particle and its kernel"), ("stars", [0, 1, 2], "mock stars, by partition"),
                 ("mass", 1.2, "their initial mass")]


def parents_of_the_file():
    """The index of the parents that have a star in the partition of the file, in the order of the input."""
    return [i for i, stars in enumerate(TOY_PARENTS) if any(partition == FILE_PARTITION for _, _, partition, _ in stars)]


def parent_statistics(parent):
    """The statistics of a parent: its stars in the partition of the file and in all the partitions, by the name of their dataset."""
    stars = TOY_PARENTS[parent]
    here = [mass for _, _, partition, mass in stars if partition == FILE_PARTITION]
    return {"star_count": len(here), "minit_sum": sum(here), "parent_partition_count": len({partition for _, _, partition, _ in stars}),
            "parent_star_count": len(stars), "parent_minit_sum": sum(mass for _, _, _, mass in stars)}


def parent_particles():
    """The group ParentParticles of the file of one partition, with a toy example: the parents and their stars, and the datasets."""
    first, width, row, kernel, left_column = 212, 114, 21, 30, 40
    centers_x = first + width / 2
    parents = parents_of_the_file()
    body = [text(10, 24, f"file of partition {FILE_PARTITION}", "th"),
            text(10, 40, "the parents, in the order", "ts"), text(10, 54, "of the input", "ts")]
    # the particles, with their kernels and their stars, each with its initial mass
    for i, stars in enumerate(TOY_PARENTS):
        cx, cy = centers_x + i * width, 40
        body.append(f'<circle class="ring" cx="{cx}" cy="{cy}" r="{kernel}"/>')
        for dx, dy, partition, mass in stars:
            body.append(OUTPUT.star(cx + dx, cy + dy, partition))
            body.append(text(cx + dx + (7 if dx >= 0 else -7), cy + dy + 3.5, f"{mass:.1f}", "ts tiny", "start" if dx >= 0 else "end"))
        body.append(f'<circle class="observer" cx="{cx}" cy="{cy}" r="2.5"/>')
    for i in (i for i in range(len(TOY_PARENTS)) if i not in parents):
        body += [text(centers_x + i * width, 90 + 14 * k, line, "ts", "middle")
                 for k, line in enumerate(["not in this file:", "no star of", f"partition {FILE_PARTITION}"])]
    # the table: a dataset for each row, an element for each parent of the file; the rows of the statistics are in two groups, whose
    # bands have a label that reads upwards in a column of their own at the left
    table_top = 84
    rows = [("parentid", "ids")] + [("", "input")] + [(name, kind) for kind, names in PARENT_STATISTICS for name in names]
    right = first + len(parents) * width
    for k, (name, kind) in enumerate(rows):
        top = table_top + k * row
        band = {"this": '<rect class="band s0" x="{x}" y="{y}" width="{w}" height="{h}"/>',
                "all": '<rect class="out" x="{x}" y="{y}" width="{w}" height="{h}"/>'}.get(kind)
        if band:
            body.append(band.format(x=10, y=top, w=right - 10, h=row))
        # a line crosses the column of the labels only where a group of rows begins or ends (the last line is drawn under the rows), and
        # every other line starts at its right edge, so that no line goes over a label
        boundary = kind in ("this", "all") and rows[k - 1][1] != kind
        body.append(f'<line class="axis" x1="{10 if boundary else left_column}" y1="{top}" x2="{right}" y2="{top}"/>')
        if kind == "input":
            body.append(text(first - 8, top + 15, "from the input", "ts", "end"))
            body.append(SPS.mtext((first + right) / 2, top + 15, "  ".join(INPUT_DATASETS), "ts m", "middle"))
            continue
        body.append(SPS.mtext(first - 8, top + 15, name, "ts m", "end"))
        for j, parent in enumerate(parents):
            value = parent if kind == "ids" else parent_statistics(parent)[name]
            shown = str(value) if isinstance(value, int) else f"{value:.1f}"
            body.append(text(first + (j + 0.5) * width, top + 15, shown, "ts", "middle"))
    for kind, names in PARENT_STATISTICS:
        k = [kind_of for _, kind_of in rows].index(kind)
        middle = table_top + (k + len(names) / 2) * row
        for line, label in enumerate(GROUP_LABELS[kind]):
            x = 21 + 14 * line
            body.append(f'<text class="ts vert" transform="rotate(-90 {x} {middle})" x="{x}" y="{middle}" text-anchor="middle">{label}</text>')
        body.append(f'<line class="axis" x1="{left_column}" y1="{table_top + k * row}" x2="{left_column}" y2="{table_top + (k + len(names)) * row}"/>')
    bottom = table_top + len(rows) * row
    body.append(f'<line class="axis" x1="10" y1="{bottom}" x2="{right}" y2="{bottom}"/>')
    body += legend(PARENT_LEGEND, bottom + 26)
    total = bottom + 40
    return (group_head(total, "The group ParentParticles of the file of a partition, with a toy example",
                       "A toy example of the group ParentParticles in the file of partition 0: four parent particles, in the order of the "
                       "input, each with its kernel and the mock stars that it made, colored by their partition and labeled with their initial "
                       "mass. The three parents that have a star in partition 0 are in the file, and the fourth is not. The group has a dataset "
                       "for each row of a table with an element for each parent of the file: its index, what the input says of it, the number "
                       "of its stars in this file and the sum of their initial masses, and over all the partitions the number of partitions "
                       "that have stars of the parent, the number of its stars and the sum of their initial masses.")
            + "\n".join(body) + "\n</svg>\n")


def figures():
    """The figures of the documentation: the file name of each, and what it holds."""
    return {"group_starcatalog.svg": star_catalog(), "group_parentparticles.svg": parent_particles()}


def main():
    STATIC.mkdir(parents=True, exist_ok=True)
    for name, svg in figures().items():
        (STATIC / name).write_text(svg, encoding="utf-8")
        print(f"wrote {STATIC / name}")


if __name__ == "__main__":
    main()
