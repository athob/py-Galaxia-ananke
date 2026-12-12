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
Makes the figures of the output files of the documentation, docs/source/_static/output_files.svg and output_chain.svg:

    python docs/make_output_figures.py

The figure shows how the files that the backend writes (one for each generation) become the files that a run gives back (one HDF5
file for each partition), and what one of those files holds: its four groups and its attributes, and what points to what. It is a
schematic, with no number in it: the names that it writes (the groups, the datasets of the legend of the photometric systems, the
attributes) are checked by tests against the code that writes the files (src/tests/test_output_figures.py), which also draw it again
and compare it with the file of the repository, so that when a change of this script changes it the script has to be run again.
The style is the one that the figures of py-ananke have (docs/figure_style.py), with the colors of the figures of the stellar
population synthesis (docs/make_sps_figures.py), which this script loads for them.

The second figure, output_chain.svg, develops the three boxes of the top of the first with a toy example: three generations of eight
stars, a partitioning rule that gives the stars of each of them to three partitions or leaves them out. Its three
dotted frames are the boxes of the first figure (in their colors): what the stellar population synthesis does (a process for each generation, all at
once), what the catalogue assembly does (the partitioning, the files, the pipelines, with the tasks that the workers share), and the files that come
out of it (the stars of each generation in turn). Like the first, it is a schematic that the tests check against the code, and
what it counts or orders (the stars of each partition, which generation a file starts with) is computed from the toy and not drawn
by hand.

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


SPS = load_module("_sps_figures_of_the_output_figures", ROOT / "docs" / "make_sps_figures.py")
text, head = SPS.text, SPS.head

# the names that the figure writes, which tests find in the code that writes the files
GROUPS = ["StarCatalog", "PhotoSystems", "Partitioning", "ParentParticles"]
ATTRIBUTES = ["Header", "Cat_partition_id", "All_partition_ids", "Photometric_system_legend", "Photometric_system_legend_source",
              "Galaxia_ebf_output_logs", "SurveyParam_*", "Input_*", "Survey_*"]
LEGEND_DATASETS = ["key", "name", "photometric_system", "magnitude_system", "offset_to_vega", "offset_to_ab", "effective_wavelength"]
PARTITION_DATASET = "partition_id"

# the three boxes of the top, from the files of the backend to the files of a run: (kind, title, lines)
FLOW = [("gray", "Stellar population synthesis", ["a file for each generation:", "stars, log, isochrone details"]),
        ("purple", "Catalogue assembly", ["partitions the stars, adds", "the sky coordinates, writes"]),
        ("teal", "One HDF5 file per partition", ["with the stars of every", "generation, and what is below"])]
FRAME_TITLE = "One of those files"
STARCATALOG_LINES = ["a row for each star:", "position, velocity, distance", "age, metallicity, masses", "gravity, temperature, luminosity",
                     "magnitudes, one for each band", "sky coordinates, parallax,", "proper motions, indices"]
LEGEND = [("sw-gray", "from the synthesis"), ("sw-purple", "made by the assembly"), ("sw-teal", "what a file holds"),
          ("sw-knob", "attributes of the file")]


def mono(x, y, content, anchor="middle"):
    return text(x, y, content, "ts m", anchor)


def output_files():
    """The schematic of the files: from the intermediary files to those of a run, and what one of them holds."""
    left, gap = 10, 24
    flow_top, flow_height = 8, 62
    flow_width = (660 - 2 * gap) / 3
    body = []
    for i, (kind, title, lines) in enumerate(FLOW):
        x = left + i * (flow_width + gap)
        content = [("th", title)] + [("ts", line) for line in lines]
        body.append(SPS.mbox(f"{kind} stp", round(x, 1), flow_top, round(flow_width, 1), flow_height, content, 19, 15))
        if i:
            body.append(f'<line class="arr" x1="{x - gap + 3:.1f}" y1="{flow_top + flow_height / 2}" x2="{x - 3:.1f}" '
                        f'y2="{flow_top + flow_height / 2}"/>')
    last_x = left + 2 * (flow_width + gap) + flow_width / 2
    frame_top = flow_top + flow_height + 22
    body.append(f'<path class="arr" d="M{last_x:.1f} {flow_top + flow_height + 2}V{frame_top - 2}"/>')
    attrs_top, attrs_height = frame_top + 28, 66
    groups_top, groups_height = attrs_top + attrs_height + 34, 146
    frame_bottom = groups_top + groups_height + 12
    body.append(f'<rect class="frame" x="4" y="{frame_top}" width="672" height="{frame_bottom - frame_top}" rx="12"/>')
    body.append(text(668, frame_top + 17, FRAME_TITLE, "th frame-title", "end"))
    # the attributes of the file
    attrs_x, attrs_width = 12, 656
    body.append(f'<g class="knob"><rect x="{attrs_x}" y="{attrs_top}" width="{attrs_width}" height="{attrs_height}" rx="8" '
                f'stroke-width="0.5"/>' + text(attrs_x + attrs_width / 2, attrs_top + 19, "Attributes of the file", "th", "middle")
                + mono(attrs_x + attrs_width / 2, attrs_top + 36, "  ".join(ATTRIBUTES[:4]))
                + mono(attrs_x + attrs_width / 2, attrs_top + 51, "  ".join(ATTRIBUTES[4:6]) + "  " + "  ".join(ATTRIBUTES[6:]))
                + "</g>")
    # the four groups: their widths, then what each says of what it holds
    widths, small_gap, big_gap = [206, 158, 108, 140], 8, 28
    xs = [attrs_x]
    for k in range(1, 4):
        xs.append(xs[-1] + widths[k - 1] + (big_gap if k == 1 else small_gap))
    group_lines = {
        "StarCatalog": [("ts", line) for line in STARCATALOG_LINES],
        "PhotoSystems": [("ts", "a row for each magnitude:")] + [("ts m", name) for name in LEGEND_DATASETS],
        "Partitioning": [("ts", "the numbers of"), ("ts", "all the partitions:"), ("ts m", PARTITION_DATASET)],
        "ParentParticles": [("ts", "the parents with stars"), ("ts", "in this partition:"), ("ts", "their properties,"),
                            ("ts", "their kernels, and the"), ("ts", "count and mass of"), ("ts", "their stars")]}
    for name, x, width in zip(GROUPS, xs, widths):
        content = [("th m", name)] + group_lines[name]
        body.append(SPS.mbox("teal", x, groups_top, width, groups_height, content, 19, 15))
    # what points to what: two attributes say where a group is, and the legend says which columns are magnitudes
    for name, label in (("PhotoSystems", "legend"), ("Partitioning", "all ids")):
        k = GROUPS.index(name)
        x = xs[k] + widths[k] / 2
        body.append(f'<line class="dash" x1="{x}" y1="{attrs_top + attrs_height + 2}" x2="{x}" y2="{groups_top - 2}"/>')
        body.append(text(x + 7, attrs_top + attrs_height + 20, label, "ts", "start"))
    y_key = groups_top + 19 + 15 + 15 * 1
    body.append(f'<line class="dash" x1="{xs[1] - 2}" y1="{y_key - 4}" x2="{xs[0] + widths[0] + 3}" y2="{y_key - 4}"/>')
    body.append(text(xs[0] + widths[0] + big_gap / 2, y_key - 9, "key", "ts", "middle"))
    legend_y = frame_bottom + 26
    x = 14
    for cls, label in LEGEND:
        body.append(f'<rect class="{cls}" x="{x}" y="{legend_y - 10}" width="14" height="14" rx="3" stroke-width="0.5"/>')
        body.append(text(x + 22, legend_y + 2, label))
        x += 22 + int(len(label) * 6.6) + 18
    total = legend_y + 14
    return (head(total, "From the stellar population synthesis to the files of a run",
                 "The stellar population synthesis writes one file for each generation, with the stars as arrays, the log of the run and what the isochrones say. "
                 "The catalogue assembly gives each star its partition, adds the sky coordinates, the parallax and the proper motions, and writes one HDF5 "
                 "file for each partition, with the stars of all the generations in it. One of those files has four groups, "
                 "StarCatalog, PhotoSystems, Partitioning and ParentParticles, and attributes. The attribute that is the legend of the "
                 "photometric systems says where the group PhotoSystems is, the attribute that is the list of all the partitions says "
                 "where the group Partitioning is, and the dataset key of PhotoSystems says which columns of StarCatalog are magnitudes.")
            + "\n".join(body) + "\n</svg>\n")


# -- the second figure: the chain of the three steps, with a toy example ----------------------------------------------------------
# the partition that the toy rule gives to each of the eight stars of each of the three generations (a negative one leaves a star out)
TOY_RULE = {0: [1, 0, -1, 2, 0, 1, 2, 0], 1: [2, 2, 0, 1, -1, 0, 2, 2], 2: [0, 1, 1, -1, 2, 0, 0, 1]}
TOY_PARTITIONS = [0, 1, 2]
PARTITION_COLORS = {0: 0, 1: 1, 2: 4}          # the index in the palette of the style (blue, orange, pink) of each partition
PIPELINES = ["Galactic", "ICRS", "last"]       # the built-in pipelines, in order, by what they add (see the README)
FRAME_TITLES = {"gray": "Stellar population synthesis: a process for each generation, all at once",
                "purple": "Catalogue assembly: at most max_pp_workers tasks at a time",
                "teal": "One HDF5 file per partition, and the catalogue is all of them"}
FLUSH_SETTINGS = [("pp_auto_flush = True (default)", ["Step 3 in worker processes, that open the file of",
                                                      "a partition and update it as the pipeline goes"]),
                  ("pp_auto_flush = False", ["Step 3 in threads, on the partitions in memory;", "the files are written after each pipeline"])]
PARENT_LINE = "Last, in the main process and one partition after the other, the parent particles are written."


def sorted_rule(generation):
    """The partitions of the stars of a generation once the assembly has sorted them by partition (numpy.argsort, the left out first)."""
    return sorted(TOY_RULE[generation])


def toy_counts():
    """The number of stars of each generation in each partition."""
    return {g: {p: TOY_RULE[g].count(p) for p in TOY_PARTITIONS} for g in TOY_RULE}


def generations_in_file(position):
    """The generations of the toy in the order that a file takes them: the file of the partition at ``position`` among the partitions
    starts with the generation that its position is, modulo the number of the generations, and goes on in turn."""
    generations = list(TOY_RULE)
    shift = position % len(generations)
    return generations[shift:] + generations[:shift]


def rich(x, y, parts, anchor="start"):
    """A text of which some parts are monospaced: ``parts`` are ``(is_mono, content)``."""
    spans = "".join(f'<tspan class="m">{escape(c)}</tspan>' if mono_part else escape(c) for mono_part, c in parts)
    return f'<text class="ts" x="{x}" y="{y}" text-anchor="{anchor}">{spans}</text>'


def star(x, y, partition=None):
    """A star of the toy: an outlined one before it has a partition, the color of its partition after, a dotted one if left out."""
    if partition is None:
        return f'<circle class="dot" cx="{x}" cy="{y}" r="4"/>'
    if partition < 0:
        return f'<circle class="gone" cx="{x}" cy="{y}" r="4"/>'
    return f'<circle class="s{PARTITION_COLORS[partition]}" cx="{x}" cy="{y}" r="4.5" stroke-width="0.5"/>'


def chip(x, y, width, partition, label=None):
    """A task of the workers, with the color of the partition it is for."""
    return (f'<rect class="s{PARTITION_COLORS[partition]} chip" x="{x}" y="{y}" width="{width}" height="15" rx="4" stroke-width="0.5"/>'
            + text(x + width / 2, y + 11.5, str(partition) if label is None else label, "ts", "middle"))


def frame(kind, top, height, title):
    """A dotted frame in the colors of a box of the first figure, with its title at the top right."""
    return (f'<rect class="frame f-{kind}" x="4" y="{top}" width="672" height="{height}" rx="12"/>'
            + text(668, top + 17, title, f"th frame-title t-{kind}", "end"))


def chain_css():
    """What this figure adds to the style: the frames in the colors of the boxes of the first figure, the stars that are left out,
    the tasks, and the stars of the files."""
    def rules(mode):
        out = []
        for kind, (fill, line, ink) in (("gray", SPS.STYLE.GRAY[mode]), ("purple", SPS.STYLE.PURPLE[mode]), ("teal", SPS.TEAL[mode])):
            out += [f".frame.f-{kind}{{stroke:{line}}}", f".t-{kind}{{fill:{ink}}}"]
        out += [f".stp rect.s{k}{{fill:{colors[mode]};stroke:{colors[mode]}}}" for k, colors in enumerate(SPS.STYLE.PALETTE)
                if k in PARTITION_COLORS.values()]
        return out + [f".gone{{stroke:{SPS.STYLE.MUTED[mode]}}}"]
    fixed = [".gone{fill:none;stroke-width:1.2;stroke-dasharray:2 2}", ".chip{fill-opacity:0.3}", ".blk{fill-opacity:0.35}"]
    return "\n".join(fixed + rules(0) + ["@media (prefers-color-scheme:dark){"] + rules(1) + ["}"]) + "\n"


def step_box(kind, x, y, width, height, title, content):
    """A box of the chain, with a title and its content (the texts and the stars, drawn by the caller, in the colors of its kind)."""
    return (f'<g class="{kind} stp"><rect x="{x}" y="{y}" width="{width}" height="{height}" rx="8" stroke-width="0.5"/>'
            + text(x + width / 2, y + 19, title, "th", "middle") + "".join(content) + "</g>")


def output_chain():
    """The schematic of the chain of the top of the first figure, with a toy example: what each of its three steps does."""
    body = []
    counts = toy_counts()
    n_gens = len(TOY_RULE)
    # -- the synthesis: a process for each generation
    a_top, a_height = 4, 108
    body.append(frame("gray", a_top, a_height, FRAME_TITLES["gray"]))
    box_width, gap = 100, 8
    for g, partitions in TOY_RULE.items():
        x, y = 14 + g * (box_width + gap), a_top + 30
        content = [star(x + 13 + j * 10.5, y + 38) for j in range(len(partitions))]
        content.append(text(x + box_width / 2, y + 56, f"{len(partitions)} stars", "ts", "middle"))
        body.append(step_box("gray", x, y, box_width, 64, f"generation {g}", content))
    lines = [[(True, "n_gens"), (False, f" = {n_gens}: a process for each generation,")],
             [(False, "all started at once, each with a third of")],
             [(True, "sampling_factor"), (False, ". A further photometric system")],
             [(False, "adds a process for each file, also all at once.")]]
    tx = 14 + n_gens * (box_width + gap) + 14
    body += [rich(tx, a_top + 44 + 15 * i, parts) for i, parts in enumerate(lines)]
    # -- the assembly: the three steps, and what sets how they are made
    b_top, b_height = a_top + a_height + 20, 232
    body.append(f'<path class="arr" d="M340 {a_top + a_height + 2}V{b_top - 2}"/>')
    body.append(frame("purple", b_top, b_height, FRAME_TITLES["purple"]))
    step_width, step_gap, step_top, step_height = 202, 22, b_top + 30, 116
    xs = [14 + i * (step_width + step_gap) for i in range(3)]
    middle = step_top + step_height / 2
    body += [f'<line class="arr" x1="{x - step_gap + 3}" y1="{middle}" x2="{x - 3}" y2="{middle}"/>' for x in xs[1:]]
    # step 1: the partitioning rule, a task for each generation file
    x = xs[0]
    content = [rich(x + 10, step_top + 35, [(False, "only with "), (True, "partitioning_rule")]),
               text(x + 10, step_top + 50, "a task for each generation file", "ts")]
    for g in TOY_RULE:
        y = step_top + 66 + 17 * g
        content.append(text(x + 12, y + 4, f"g{g}", "ts"))
        content += [star(x + 40 + j * 19, y, partition) for j, partition in enumerate(sorted_rule(g))]
    body.append(step_box("purple", x, step_top, step_width, step_height, "1  Partition the stars", content))
    # step 2: a file for each partition, a task for each
    x = xs[1]
    chip_width, chip_gap = 50, 10
    chips_x = x + (step_width - len(TOY_PARTITIONS) * chip_width - (len(TOY_PARTITIONS) - 1) * chip_gap) / 2
    content = [text(x + 10, step_top + 35, "a task for each partition,", "ts"),
               text(x + 10, step_top + 50, "a different generation first", "ts")]
    content += [chip(chips_x + k * (chip_width + chip_gap), step_top + 66, chip_width, partition, f"file {partition}")
                for k, partition in enumerate(TOY_PARTITIONS)]
    body.append(step_box("purple", x, step_top, step_width, step_height, "2  Write the files", content))
    # step 3: the pipelines, one after the other, a task for each partition in each
    x = xs[2]
    chip_width, chip_gap = 34, 6
    content = [text(x + 10, step_top + 35, "the pipelines, one after the other,", "ts"),
               text(x + 10, step_top + 50, "a task for each partition in each", "ts")]
    for row, label in enumerate(PIPELINES):
        y = step_top + 60 + 17 * row
        content.append(text(x + 12, y + 11.5, label, "ts"))
        content += [chip(x + 82 + k * (chip_width + chip_gap), y, chip_width, partition) for k, partition in enumerate(TOY_PARTITIONS)]
    body.append(step_box("purple", x, step_top, step_width, step_height, "3  Post-process", content))
    # the settings of the third step, and the last one
    knob_top, knob_height = step_top + step_height + 8, 52
    for i, (title, lines) in enumerate(FLUSH_SETTINGS):
        x = 14 + i * 334
        body.append(f'<g class="knob"><rect x="{x}" y="{knob_top}" width="318" height="{knob_height}" rx="8" stroke-width="0.5"/>'
                    + text(x + 159, knob_top + 18, title, "th m", "middle")
                    + "".join(text(x + 159, knob_top + 32 + 13 * j, line, "ts", "middle") for j, line in enumerate(lines)) + "</g>")
    body.append(text(340, knob_top + knob_height + 17, PARENT_LINE, "ts", "middle"))
    # -- the files: the stars of the generations, in turn
    c_top, c_height = b_top + b_height + 20, 106
    body.append(f'<path class="arr" d="M340 {b_top + b_height + 2}V{c_top - 2}"/>')
    body.append(frame("teal", c_top, c_height, FRAME_TITLES["teal"]))
    unit, file_width = 23, 212
    for position, partition in enumerate(TOY_PARTITIONS):
        x, y = 14 + position * (file_width + 8), c_top + 30
        content, bx = [], x + 14
        for g in generations_in_file(position):
            width = counts[g][partition] * unit
            content.append(f'<rect class="s{PARTITION_COLORS[partition]} blk" x="{bx}" y="{y + 30}" width="{width}" height="22" '
                           f'stroke-width="0.5"/>' + text(bx + width / 2, y + 45, f"g{g}", "ts", "middle"))
            bx += width
        body.append(step_box("teal", x, y, file_width, 68, f"file of partition {partition}", content))
    # the legend
    legend_y = c_top + c_height + 20
    x = 14
    for partition, label in [(0, "partition 0"), (1, "partition 1"), (2, "partition 2"), (-1, "left out: its partition is negative")]:
        body.append(star(x + 7, legend_y - 3, partition).replace('r="4"', 'r="5"').replace('r="4.5"', 'r="5"'))
        body.append(text(x + 18, legend_y + 1, label))
        x += 18 + int(len(label) * 6.4) + 20
    total = legend_y + 14
    return (head(total, "What the chain of three steps does, with a toy example",
                 f"A toy example of the three boxes at the top of the figure of the files of a run. The stellar population synthesis makes the stars of each of "
                 f"{n_gens} generations, in a process for each, all started at once. The catalogue assembly then partitions the stars, with a task "
                 f"for each generation file, writes a file for each partition, with a task for each of them, and runs the pipelines "
                 f"one after the other, with a task for each partition in each, where at most max_pp_workers tasks run at a time, "
                 f"in processes that update the files or in threads on the data in memory. What comes out is one file for each "
                 f"partition, with the stars of the generations in turn, starting with another generation for each file.")
            .replace("</style>", chain_css() + "</style>", 1) + "\n".join(body) + "\n</svg>\n")


def figures():
    """The figure of the documentation: its file name, and what it holds."""
    return {"output_files.svg": output_files(), "output_chain.svg": output_chain()}


def main():
    STATIC.mkdir(parents=True, exist_ok=True)
    for name, svg in figures().items():
        (STATIC / name).write_text(svg, encoding="utf-8")
        print(f"wrote {STATIC / name}")


if __name__ == "__main__":
    main()
