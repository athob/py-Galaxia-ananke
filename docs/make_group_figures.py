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
Makes the figures of the groups of an HDF5 file of the documentation, in docs/source/_static (group_starcatalog.svg, group_parentparticles.svg, group_photosystems.svg):

    python docs/make_group_figures.py

Each figure illustrates one of the four groups that the figure of the files (output_files.svg, docs/make_output_figures.py) shows
in short: StarCatalog (where its columns come from), ParentParticles (a toy example of the parents of one file, and the statistics
of their stars) and PhotoSystems (a toy example of its datasets, and what points to the columns of StarCatalog). The names that a figure writes are checked by tests against the code that
writes the files (src/tests/test_group_figures.py), which also draw it again and compare it with the file of the repository, so that
when a change of this script changes it the script has to be run again. The style is the one of the figures of the files, which
this script loads for it, and so is that of the other figures of py-ananke (docs/figure_style.py).

The standard library is all that the script needs.
"""
import pathlib
import sys
import importlib.util
from xml.sax.saxutils import escape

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

TABLE_ROW = 21        # the height of a row of the tables of the figures, in pixels

GROUP_CSS = (".opt rect{stroke-dasharray:4 3}\n.sw-opt{stroke-dasharray:4 3}\n"
             ".band{fill-opacity:0.14}\n.band.s0{stroke:none}\n.teal .noline{stroke:none}\n.tiny{font-size:10px}\n.vert{font-size:11px}\n")


# the units that the figures write after a value: the solar mass, as an upright M with the circled dot as its subscript, and the micron
MASS_UNIT, WAVELENGTH_UNIT = "M\u2299", "\u00b5m"
SUBSCRIPT_SHIFT = 3


def rich(x, y, content, classes="ts", anchor="start"):
    """A text of a figure in which the solar mass, ``MASS_UNIT``, is written as a unit: an upright M with its subscript."""
    pieces = content.split(MASS_UNIT)
    markup = escape(pieces[0])
    for piece in pieces[1:]:
        markup += f'M<tspan dy="{SUBSCRIPT_SHIFT}" font-size="75%">\u2299</tspan>' + (f'<tspan dy="-{SUBSCRIPT_SHIFT}">{escape(piece)}</tspan>' if piece else "")
    x = f"{x:.1f}" if isinstance(x, float) else x
    y = f"{y:.1f}" if isinstance(y, float) else y
    return f'<text class="{classes}" x="{x}" y="{y}" text-anchor="{anchor}">{markup}</text>'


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
        body.append(rich(x + advance, y + 2, label))
        x += advance + int(len(label.replace(MASS_UNIT, "M")) * 5.8) + 16
    return body


def grouped_rows(kinds, groups, top, right, left_column=40):
    """The frame of the rows of a table whose datasets are in groups: the band of each group, drawn once for all its rows (a band for
    each row leaves hairlines between them in some viewers), the line over each row, and then the labels of the groups, which read
    upwards in a column of their own at the left, with its line, and the line under the last row.

    ``kinds`` gives the group of each row (a row that is in none has a kind that ``groups`` does not have) and ``groups`` the template
    of the band (with ``{x}``, ``{y}``, ``{w}`` and ``{h}``, and no outline) and the lines of the label of each group. A line crosses the
    column of the labels only where a group of rows begins, and every other line starts at its right edge, so that no line goes over a
    label. Returns the bands, the elements of each row, and those that come after the rows."""
    row = TABLE_ROW
    bands, per_row = [], []
    for kind, (template, _) in groups.items():
        bands.append(template.format(x=10, y=top + kinds.index(kind) * row, w=right - 10, h=kinds.count(kind) * row))
    for k, kind in enumerate(kinds):
        y = top + k * row
        crossing = kind in groups and kinds[k - 1] != kind
        per_row.append(f'<line class="axis" x1="{10 if crossing else left_column}" y1="{y}" x2="{right}" y2="{y}"/>')
    after = []
    for kind, (_, labels) in groups.items():
        start = kinds.index(kind)
        count = kinds.count(kind)
        middle = top + (start + count / 2) * row
        for line, label in enumerate(labels):
            x = 21 + 14 * line
            after.append(f'<text class="ts vert" transform="rotate(-90 {x} {middle})" x="{x}" y="{middle}" text-anchor="middle">{label}</text>')
        after.append(f'<line class="axis" x1="{left_column}" y1="{top + start * row}" x2="{left_column}" y2="{top + (start + count) * row}"/>')
    bottom = top + len(kinds) * row
    after.append(f'<line class="axis" x1="10" y1="{bottom}" x2="{right}" y2="{bottom}"/>')
    return bands, per_row, after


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
MASS_ROWS = ["minit_sum", "parent_minit_sum"]                                 # the rows whose values are masses, which have their unit
PARENT_STATISTICS = [("this", ["star_count", "minit_sum"]), ("all", ["parent_partition_count", "parent_star_count", "parent_minit_sum"])]
GROUP_LABELS = {"this": ["in this", "file"], "all": ["in all the", "partitions"]}      # the labels of the groups of rows, in two lines
PARENT_LEGEND = [("particle", None, "parent particle and its kernel"), ("stars", [0, 1, 2], "mock stars, by partition"),
                 ("mass", 1.2, f"initial mass, in {MASS_UNIT}")]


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
    first, width, row, kernel, left_column = 212, 114, TABLE_ROW, 30, 40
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
    groups = {"this": ('<rect class="band s0" x="{x}" y="{y}" width="{w}" height="{h}" stroke-width="0"/>', GROUP_LABELS["this"]),
              "all": ('<rect class="out" x="{x}" y="{y}" width="{w}" height="{h}" stroke-width="0"/>', GROUP_LABELS["all"])}
    bands, frames, after = grouped_rows([kind for _, kind in rows], groups, table_top, right, left_column)
    body += bands
    for k, (name, kind) in enumerate(rows):
        top = table_top + k * row
        body.append(frames[k])
        if kind == "input":
            body.append(text(first - 8, top + 15, "from the input", "ts", "end"))
            body.append(SPS.mtext((first + right) / 2, top + 15, "  ".join(INPUT_DATASETS), "ts m", "middle"))
            continue
        body.append(SPS.mtext(first - 8, top + 15, name, "ts m", "end"))
        for j, parent in enumerate(parents):
            value = parent if kind == "ids" else parent_statistics(parent)[name]
            shown = str(value) if isinstance(value, int) else f"{value:.1f}" + (f" {MASS_UNIT}" if name in MASS_ROWS else "")
            body.append(rich(first + (j + 0.5) * width, top + 15, shown, "ts", "middle"))
    body += after
    bottom = table_top + len(rows) * row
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


# -- PhotoSystems: the legend of the magnitudes -----------------------------------------------------------------------------------
# a toy example: a survey with one band of Gaia DR2 (in the Vega system) and two of LSST (in the AB system), one magnitude for each
# column of the legend. The values are those of the code (the strings as the survey names them, and the numbers as the SVO Filter
# Profile Service gives them, which a test reads from the tables that the repository has of it), to two decimals.
PHOTO_DATASETS = OUTPUT.LEGEND_DATASETS                                       # the seven datasets of the legend, in order
PHOTO_SURVEY_ROWS = 4                                                         # the first four are made from the survey, the others come from the service
PHOTO_TOY = {"key": ["gaia__dr2_g", "lsst_u", "lsst_g"], "name": ["G", "u", "g"],
             "photometric_system": ["padova/GAIA__DR2", "padova/LSST", "padova/LSST"], "magnitude_system": ["Vega", "AB", "AB"],
             "offset_to_vega": [0.0, -0.63, 0.10], "offset_to_ab": [0.12, 0.0, 0.0], "effective_wavelength": [0.58, 0.38, 0.47]}
PHOTO_GROUP_LABELS = {"survey": ["from the", "survey"], "service": ["from", "SVO"]}


def photo_systems():
    """The group PhotoSystems, with a toy example: a dataset for each row, an element for each magnitude, and the column of StarCatalog
    that each of them is."""
    first, width, row, left_column = 200, 150, TABLE_ROW, 40
    right = first + len(PHOTO_TOY["key"]) * width
    box_top, box_height, table_top = 8, 46, 74
    body = [text(10, 24, "group PhotoSystems", "th"), text(10, 40, "the magnitudes of the survey,", "ts"),
            text(10, 54, "system by system", "ts")]
    # the group of the catalogue that holds the magnitudes: the legend points to its columns with the key
    body.append(f'<g class="teal stp"><rect x="{first}" y="{box_top}" width="{right - first}" height="{box_height}" rx="8" stroke-width="0.5"/>'
                + text(first + 10, box_top + 17, "StarCatalog", "th")
                + "".join(SPS.mtext(first + (j + 0.5) * width, box_top + 36, key, "ts m", "middle") for j, key in enumerate(PHOTO_TOY["key"]))
                + "</g>")
    body += [f'<line class="dash" x1="{first + (j + 0.5) * width}" y1="{table_top - 2}" x2="{first + (j + 0.5) * width}" y2="{box_top + box_height + 2}"/>'
             for j in range(len(PHOTO_TOY["key"]))]
    kinds = ["survey" if k < PHOTO_SURVEY_ROWS else "service" for k in range(len(PHOTO_DATASETS))]
    groups = {"survey": ('<g class="teal"><rect class="noline" x="{x}" y="{y}" width="{w}" height="{h}" stroke-width="0"/></g>',
                         PHOTO_GROUP_LABELS["survey"]),
              "service": ('<rect class="out" x="{x}" y="{y}" width="{w}" height="{h}" stroke-width="0"/>', PHOTO_GROUP_LABELS["service"])}
    bands, frames, after = grouped_rows(kinds, groups, table_top, right, left_column)
    body += bands
    for k, name in enumerate(PHOTO_DATASETS):
        top = table_top + k * row
        body.append(frames[k])
        body.append(SPS.mtext(first - 8, top + 15, name, "ts m", "end"))
        for j, value in enumerate(PHOTO_TOY[name]):
            shown = value if isinstance(value, str) else f"{value:.2f}" + (f" {WAVELENGTH_UNIT}" if name == "effective_wavelength" else "")
            body.append(SPS.mtext(first + (j + 0.5) * width, top + 15, shown, "ts m" if isinstance(value, str) else "ts", "middle"))
    body += after
    total = table_top + len(PHOTO_DATASETS) * row + 14
    return (group_head(total, "The group PhotoSystems, with a toy example",
                       "A toy example of the group PhotoSystems, for a survey with the Gaia DR2 band G, in the Vega system, and the LSST "
                       "bands u and g, in the AB system. The group has a dataset for each row of a table, with an element for each magnitude: "
                       "the key of the magnitude, which is the name of its column in the group StarCatalog and is pointed to by a dashed arrow, "
                       "its name in the isochrones, its photometric system, and its magnitude system, which come from the survey; and what to add "
                       "to the magnitude to have it in the Vega system and in the AB system, and the effective wavelength of its filter, which come "
                       "from the SVO Filter Profile Service.")
            + "\n".join(body) + "\n</svg>\n")


def figures():
    """The figures of the documentation: the file name of each, and what it holds."""
    return {"group_starcatalog.svg": star_catalog(), "group_parentparticles.svg": parent_particles(),
            "group_photosystems.svg": photo_systems()}


def main():
    STATIC.mkdir(parents=True, exist_ok=True)
    for name, svg in figures().items():
        (STATIC / name).write_text(svg, encoding="utf-8")
        print(f"wrote {STATIC / name}")


if __name__ == "__main__":
    main()
