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
Tests of the figures of the groups of an HDF5 file of the documentation (docs/source/_static/group_*.svg), one for each group that the
figure of the files shows in short. The script docs/make_group_figures.py draws them again, and each has to be what is in the
repository, and to say what the code that writes the files writes: the names that a figure writes are checked against that code and
against the table of the README that it illustrates, so that when the files change the figure does not keep saying what they were.
When a change of the script makes these tests fail, the script has to be run again.
"""
import collections
import importlib.util
import pathlib
import re
import sys
import types
import xml.etree.ElementTree

import h5py
import numpy as np
from astropy import units

from ..galaxia_ananke import Input, Output
from ..galaxia_ananke import _constants
from ..galaxia_ananke._defaults import DEF_UNIT
from . import synthetic

ROOT = pathlib.Path(__file__).resolve().parents[2]
STATIC = ROOT / "docs" / "source" / "_static"
README = (ROOT / "README.md").read_text(encoding="utf-8")
NUMBER = r"-?\d+(?:\.\d+)?"
STARCATALOG = "group_starcatalog.svg"
PARENTPARTICLES = "group_parentparticles.svg"
PHOTOSYSTEMS = "group_photosystems.svg"
HEIGHT = {STARCATALOG: 220, PARENTPARTICLES: 290, PHOTOSYSTEMS: 260}     # the height that a figure is not to go over: the figures are 680 wide, and not so tall that one takes the screen


def load_generator():
    path = ROOT / "docs" / "make_group_figures.py"
    spec = importlib.util.spec_from_file_location("make_group_figures_of_the_tests", path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


GENERATOR = load_generator()
GENERATED = GENERATOR.figures()


def committed(name):
    return (STATIC / name).read_text(encoding="utf-8")


def sentences(svg):
    return ["".join(text.itertext()) for text in xml.etree.ElementTree.fromstring(svg).iter() if text.tag.endswith("}text")]


def starcatalog_table():
    """The table of the group StarCatalog in the README, by the names of its columns, with where each comes from."""
    start = README.index("**StarCatalog.**")
    rows = re.findall(r"^\| (.+?) \| (.+?) \| (.+?) \|$", README[start:README.index("**PhotoSystems.**")], flags=re.MULTILINE)
    return {name: source for names, _, source in rows[2:] for name in re.findall(r"`([^`]+)`", names)}


# -- all the figures ---------------------------------------------------------------------------------------------------------------

def test_the_figures_that_the_script_draws_are_the_figures_of_the_documentation():
    assert sorted(GENERATED) == [PARENTPARTICLES, PHOTOSYSTEMS, STARCATALOG] == sorted(path.name for path in STATIC.glob("group_*.svg"))


def test_each_figure_of_the_repository_is_what_the_script_draws():
    for name, svg in GENERATED.items():
        again = f"{name} has to be drawn again: python docs/make_group_figures.py"
        assert re.sub(NUMBER, "#", committed(name)) == re.sub(NUMBER, "#", svg), again
        differences = [abs(float(a) - float(b)) for a, b in zip(re.findall(NUMBER, committed(name)), re.findall(NUMBER, svg))]
        assert max(differences) < 0.11, again


def test_each_figure_is_well_formed_and_says_what_it_shows():
    for name in GENERATED:
        svg = committed(name)
        root = xml.etree.ElementTree.fromstring(svg)
        assert root.tag.endswith("svg") and root.get("role") == "img" and root.get("aria-labelledby") == "title desc"
        assert root.get("width") is None and root.get("height") is None          # (it takes the width of what it is shown in)
        ids = {element.get("id"): "".join(element.itertext()) for element in root.iter() if element.get("id")}
        assert len(ids["title"]) > 20 and len(ids["desc"]) > 100
        assert "$" not in svg
        assert "prefers-color-scheme:dark" in svg                                # (it has its dark mode)


def test_each_figure_is_680_wide_and_not_taller_than_the_figures_of_the_readme_are_meant_to_be():
    for name, limit in HEIGHT.items():
        _, _, width, height = (float(value) for value in xml.etree.ElementTree.fromstring(committed(name)).get("viewBox").split())
        assert width == 680
        assert 0.7 * limit < height <= limit


# -- StarCatalog -------------------------------------------------------------------------------------------------------------------

def test_the_columns_of_the_figure_are_the_columns_of_a_catalogue_each_once():
    drawn = [name for _, _, lines in GENERATOR.ORIGINS for line in lines for name in line] + GENERATOR.OPTIONAL
    keys = set(Output._export_keys) | set(Output._postprocess_keys) | {key for key, _ in Output._all_optional_properties}
    assert sorted(drawn) == sorted(keys | {GENERATOR.MAGNITUDES})
    shown = [name for sentence in sentences(committed(STARCATALOG)) for name in sentence.split()]
    assert sorted(name for name in shown if name in drawn) == sorted(drawn)


def test_the_properties_that_the_input_may_not_have_are_the_optional_ones_of_the_package_with_the_index_of_the_populations_first():
    assert set(GENERATOR.OPTIONAL) == {key for key, _ in Output._all_optional_properties}
    assert GENERATOR.OPTIONAL[0] == "satid" == Output._satindex
    assert 'class="pink stp opt"' in committed(STARCATALOG)


def test_the_places_that_the_columns_come_from_are_in_the_order_that_a_star_goes_through_them_and_have_their_colors():
    assert [(kind, title) for kind, title, _ in GENERATOR.ORIGINS] == [("pink", "from particles"), ("gray", "from synthesis"),
                                                                        ("amber", "from isochrones"), ("purple", "from assembly")]
    svg = committed(STARCATALOG)
    assert re.findall(r'<g class="(\w+) stp"><rect', svg) == ["pink", "gray", "amber", "purple"]
    assert [title in sentences(svg) for _, title, _ in GENERATOR.ORIGINS] == [True] * 4
    assert svg.count('class="arr"') == 3                                          # (an arrow from each place to the next)


def test_each_column_comes_from_where_the_table_of_the_readme_says():
    table = starcatalog_table()
    places = {"the particle": "from particles", "the particle, or the rule": "from particles", "the synthesis": "from synthesis",
              "the isochrone": "from isochrones", "the assembly": "from assembly"}
    drawn = {name: title for _, title, lines in GENERATOR.ORIGINS for line in lines for name in line}
    drawn.update({name: places["the particle"] for name in GENERATOR.OPTIONAL})
    assert set(table) == set(drawn)
    assert {name: places[source] for name, source in table.items()} == drawn


def test_the_columns_that_the_assembly_makes_are_those_that_the_post_processing_adds_and_the_distance_that_it_replaces():
    assembly = {name for _, title, lines in GENERATOR.ORIGINS if title == "from assembly" for line in lines for name in line}
    assert assembly == set(Output._postprocess_keys) | {"rad"}


def test_the_columns_of_the_isochrones_are_those_that_the_export_takes_from_them_and_the_magnitudes():
    isochrones = {name for _, title, lines in GENERATOR.ORIGINS if title == "from isochrones" for line in lines for name in line}
    assert isochrones == {Output._currentmass_prop[0], Output._trgbmass_prop[0], Output._surfacegravity_prop[0],
                          Output._temperature_prop[0], Output._luminosity_prop[0], GENERATOR.MAGNITUDES}


def test_the_figure_of_the_catalogue_is_named_after_its_group_and_is_in_the_readme_where_the_group_starts_with_a_caption():
    assert _constants.STARCATALOG_GROUP == "StarCatalog" and STARCATALOG == "group_starcatalog.svg"
    link = f"https://raw.githubusercontent.com/athob/py-Galaxia-ananke/main/docs/source/_static/{STARCATALOG})"
    assert README.count(link) == 1
    start, table = README.index("**StarCatalog.**"), README.index("| Column | What it holds | Comes from |")
    assert start < README.index(link) < table
    caption = re.search(r"^\*(Where the columns of StarCatalog come from\. .*)\*$", README, flags=re.MULTILINE)
    assert caption and README.index(link) < caption.start() < table
    assert all(title in caption.group(1) for title in ("particles", "synthesis", "isochrones", "assembly"))


# -- ParentParticles ---------------------------------------------------------------------------------------------------------------

def toy_file_of_the_code(tmp_path, monkeypatch):
    """The group ParentParticles of the file of the partition of the figure, as the code makes it from the stars of the toy of the
    script: its stars are written as the backend writes them, and the catalogue is made from them and post-processed."""
    stars = [(parent, partition, mass) for parent, toy in enumerate(GENERATOR.TOY_PARENTS) for _, _, partition, mass in toy]
    n = len(GENERATOR.TOY_PARENTS)
    monkeypatch.setattr(synthetic, "kernels", lambda: np.tile([1.0, 2.0], (n, 1)))
    particles = {"age": np.full(n, 9.5), "feh": np.full(n, -0.5), "massinit": np.full(n, 1000.0),
                 "pos3": np.arange(3.0 * n).reshape(n, 3), "vel3": np.arange(3.0 * n).reshape(n, 3) / 2}
    survey = synthetic.prepared_survey(tmp_path, monkeypatch, input_particles=particles)
    synthetic.write_backend_output(survey, n_stars=len(stars), parents=[parent for parent, _, _ in stars],
                                   partitions=[partition for _, partition, _ in stars], minit=[mass for _, _, mass in stars])
    survey.output.read_galaxia_output(None, 1, True)
    survey.output.post_process_output()
    with h5py.File(survey.output._hdf5s[GENERATOR.FILE_PARTITION], "r") as f5:
        group = f5[_constants.PARENTPARTICLE_GROUP]
        return {key: group[key][...] for key in group}


def test_the_parents_and_the_statistics_of_the_figure_are_those_that_the_code_makes_for_the_stars_of_the_toy(tmp_path, monkeypatch):
    made = toy_file_of_the_code(tmp_path, monkeypatch)
    parents = GENERATOR.parents_of_the_file()
    assert made["parentid"].tolist() == parents == [0, 1, 2]
    for name in ("star_count", "minit_sum", "parent_partition_count", "parent_star_count", "parent_minit_sum"):
        np.testing.assert_allclose(made[name], [GENERATOR.parent_statistics(parent)[name] for parent in parents], err_msg=name)


def test_the_datasets_of_the_figure_are_those_of_the_group_that_the_code_writes_with_the_kernels_last_of_the_input_ones(tmp_path, monkeypatch):
    made = toy_file_of_the_code(tmp_path, monkeypatch)
    statistics = [name for _, names in GENERATOR.PARENT_STATISTICS for name in names]
    assert set(made) == {"parentid"} | set(GENERATOR.INPUT_DATASETS) | set(statistics)
    assert set(GENERATOR.INPUT_DATASETS) == Input._required_keys_in_particles | {Input._kernels} and GENERATOR.INPUT_DATASETS[-1] == "h_cubic"
    shown = [name for sentence in sentences(committed(PARENTPARTICLES)) for name in sentence.split()]
    for name in ["parentid"] + GENERATOR.INPUT_DATASETS + statistics:
        assert name in shown
    assert [name for name in shown if name in statistics] == statistics            # (in the order that the rows have)


def test_the_statistics_in_the_figure_are_the_ones_of_this_file_then_those_of_all_the_partitions_each_with_a_label_that_reads_upwards():
    assert [kind for kind, _ in GENERATOR.PARENT_STATISTICS] == ["this", "all"]
    assert GENERATOR.PARENT_STATISTICS[0][1] == ["star_count", "minit_sum"]
    assert GENERATOR.PARENT_STATISTICS[1][1] == ["parent_partition_count", "parent_star_count", "parent_minit_sum"]
    svg = committed(PARENTPARTICLES)
    assert svg.count('class="band s0"') == 1 and svg.count('class="out"') == 1            # (a band for each group, and not for each of its rows)
    assert GENERATOR.GROUP_LABELS == {"this": ["in this", "file"], "all": ["in all the", "partitions"]}
    bands = {"this": [(float(y), float(h)) for y, h in re.findall(r'class="band s0" x="[\d.]+" y="([\d.]+)" width="[\d.]+" height="([\d.]+)" stroke-width="0"', svg)],
             "all": [(float(y), float(h)) for y, h in re.findall(r'class="out" x="[\d.]+" y="([\d.]+)" width="[\d.]+" height="([\d.]+)" stroke-width="0"', svg)]}
    labels = re.findall(r'<text class="ts vert" transform="rotate\(-90 ([\d.]+) ([\d.]+)\)" x="[\d.]+" y="[\d.]+" text-anchor="middle">([^<]+)</text>', svg)
    assert [label for _, _, label in labels] == ["in this", "file", "in all the", "partitions"]
    for kind, names in (("this", labels[:2]), ("all", labels[2:])):
        (top, height), = bands[kind]
        assert abs(float(names[0][1]) - (top + height / 2)) < 0.1 and abs(float(names[1][1]) - (top + height / 2)) < 0.1      # (centered on its rows)
        assert height == len(GENERATOR.PARENT_STATISTICS[kind != "this"][1]) * GENERATOR.TABLE_ROW


def test_the_numbers_of_the_figure_are_the_statistics_of_the_toy_with_the_unit_of_a_mass_after_the_masses():
    texts = sentences(committed(PARENTPARTICLES))
    for parent in GENERATOR.parents_of_the_file():
        for name, value in GENERATOR.parent_statistics(parent).items():
            assert (str(value) if isinstance(value, int) else f"{value:.1f} {GENERATOR.MASS_UNIT}") in texts
    assert {"2.0 M\u2299", "2.1 M\u2299", "3.3 M\u2299", "3.5 M\u2299", "6.2 M\u2299", "4.1 M\u2299"} <= set(texts)      # (worked out by hand from the toy)


def test_the_rows_with_the_unit_of_a_mass_are_the_sums_of_initial_masses_which_the_code_gives_in_solar_masses():
    minit = Output._initialmass_prop[0]
    assert GENERATOR.MASS_ROWS == [f"{minit}_sum", f"parent_{minit}_sum"] and "solar masses" in Output._initialmass_prop[1]
    assert GENERATOR.MASS_UNIT == "M\u2299"
    svg = committed(PARENTPARTICLES)
    assert svg.count('M<tspan dy="3" font-size="75%">\u2299</tspan>') == 3 + 3 + 1          # (the values of the two rows, and the legend)
    labels = [text for text in xml.etree.ElementTree.fromstring(svg).iter() if text.tag.endswith("}text") and text.get("class") == "ts tiny"]
    assert labels and not any("\u2299" in "".join(label.itertext()) for label in labels)      # (the labels of the stars say it once, in the legend)


def test_the_parent_that_has_no_star_in_the_partition_of_the_file_is_drawn_and_said_not_to_be_in_it():
    toy = GENERATOR.TOY_PARENTS
    assert len(toy) == 4 and GENERATOR.parents_of_the_file() == [0, 1, 2]
    assert all(partition != GENERATOR.FILE_PARTITION for _, _, partition, _ in toy[3])
    svg = committed(PARENTPARTICLES)
    assert svg.count('class="ring"') == len(toy) + 1                              # (a kernel for each parent, the absent one too, and the legend's)
    texts = sentences(svg)
    assert "not in this file:" in texts and f"partition {GENERATOR.FILE_PARTITION}" in texts and f"file of partition {GENERATOR.FILE_PARTITION}" in texts


def test_the_stars_of_the_toy_have_the_partitions_that_the_figure_colors_and_the_legend_says_what_the_signs_are():
    partitions = {partition for toy in GENERATOR.TOY_PARENTS for _, _, partition, _ in toy}
    legend = {kind: what for kind, what, _ in GENERATOR.PARENT_LEGEND}
    assert partitions == {0, 1, 2} == set(legend["stars"]) and list(legend) == ["particle", "stars", "mass"]
    svg = committed(PARENTPARTICLES)
    assert sum(len(toy) for toy in GENERATOR.TOY_PARENTS) + 3 == len(re.findall(r'<circle class="s\d"', svg))      # (the stars, and the legend's)
    assert sentences(svg)[-7:] == ["parent particle and its kernel", "0", "1", "2", "mock stars, by partition", "1.2", "initial mass, in M\u2299"]


def test_the_lines_of_the_table_cross_the_column_of_the_labels_only_where_a_group_of_rows_begins_or_ends():
    svg = committed(PARENTPARTICLES)
    lines = [(float(x1), float(y1), float(x2)) for x1, y1, x2, y2 in
             re.findall(r'<line class="axis" x1="([\d.]+)" y1="([\d.]+)" x2="([\d.]+)" y2="([\d.]+)"/>', svg) if y1 == y2]
    (first, first_height), (second, second_height) = [(float(y), float(h)) for y, h in re.findall(
        r'class="(?:band s0|out)" x="[\d.]+" y="([\d.]+)" width="[\d.]+" height="([\d.]+)"', svg)]
    group_edges = {first, second, second + second_height}          # (the top of the first group, where the second begins, the bottom of the second)
    assert first + first_height == second
    assert len({x2 for _, _, x2 in lines}) == 1 and len(lines) == 8                         # (the table has 7 rows: 8 lines, all as long)
    crossing = {y for x1, y, _ in lines if x1 == 10.0}
    assert crossing == group_edges and {x1 for x1, _, _ in lines} == {10.0, 40.0}
    label_x = [float(x) for x in re.findall(r'<text class="ts vert" transform="rotate\(-90 ([\d.]+)', svg)]
    assert all(10 < x < 40 for x in label_x)                         # (the labels are in the column that the other lines do not enter)


def test_each_mock_star_is_labeled_with_its_initial_mass_and_the_legend_says_so():
    root = xml.etree.ElementTree.fromstring(committed(PARENTPARTICLES))
    labels = ["".join(text.itertext()) for text in root.iter() if text.tag.endswith("}text") and text.get("class") == "ts tiny"]
    masses = [f"{mass:.1f}" for toy in GENERATOR.TOY_PARENTS for _, _, _, mass in toy]
    assert collections.Counter(labels) == collections.Counter(masses + [f"{legend:.1f}" for kind, legend, _ in GENERATOR.PARENT_LEGEND if kind == "mass"])


def test_the_figure_of_the_parents_is_in_the_readme_after_the_group_is_described_before_the_next_with_a_caption():
    link = f"https://raw.githubusercontent.com/athob/py-Galaxia-ananke/main/docs/source/_static/{PARENTPARTICLES})"
    assert README.count(link) == 1 and _constants.PARENTPARTICLE_GROUP == "ParentParticles"
    start, end = README.index("**ParentParticles.**"), README.index("**Partitioning and the attributes.**")
    assert start < README.index("`parent_minit_sum` of their initial masses.") < README.index(link) < end
    caption = re.search(r"^\*(A toy example of ParentParticles, for the file of partition 0\. .*)\*$", README, flags=re.MULTILINE)
    assert caption and README.index(link) < caption.start() < end
    assert "Three of them have a star in partition 0 and are in the file; the fourth has none and is not" in caption.group(1)
    for said in ("Four parent particles (the dotted centers)", "with their kernels (dashed) and the mock stars that they made",
                 "labeled with their initial mass in solar masses"):
        assert said in caption.group(1)                                              # (what the legend of the figure says of its signs)
    here = [mass for _, _, partition, mass in GENERATOR.TOY_PARENTS[0] if partition == GENERATOR.FILE_PARTITION]
    assert f"for the first parent, {' + '.join(f'{mass:.1f}' for mass in here)} = {sum(here):.1f}" in caption.group(1)


# -- PhotoSystems ------------------------------------------------------------------------------------------------------------------

def legend_of_the_code(monkeypatch):
    """The legend of the photometric systems of the toy of the script, as the code makes it: the rows that come from the survey, and
    what comes from the SVO service (which answers from the tables that the repository has saved of it)."""
    synthetic.use_photometry(monkeypatch, ("Vega", "AB"))
    gaia = synthetic.photo_system("GAIA__DR2", ["G"], "Vega")
    lsst = synthetic.photo_system("LSST", ["u", "g"], "AB")
    survey = types.SimpleNamespace(photosystems=[gaia, lsst], _photosystem_legend_columns=Output._photosystem_legend_columns,
                                   _ascii_array=Output._ascii_array)
    rows = Output._photosystem_legend.func(survey)["columns"]
    columns = {name: [value.decode() for value in values] for name, values in rows.items()}
    columns.update({name: list(values) for name, values in Output._make_photosystem_conversions([gaia, lsst])["columns"].items()})
    return columns


def test_the_datasets_of_the_figure_are_those_of_the_legend_in_the_order_that_the_code_writes_them_the_survey_ones_first():
    survey = [name for name, _ in Output._photosystem_legend_columns]
    service = [name for name, _, _ in Output._photosystem_conversion_columns]
    assert GENERATOR.PHOTO_DATASETS == survey + service and GENERATOR.PHOTO_SURVEY_ROWS == len(survey) == 4
    assert set(GENERATOR.PHOTO_TOY) == set(GENERATOR.PHOTO_DATASETS)
    shown = sentences(committed(PHOTOSYSTEMS))
    assert [name for name in shown if name in GENERATOR.PHOTO_DATASETS] == GENERATOR.PHOTO_DATASETS            # (one row for each, in order)


def test_the_values_of_the_toy_are_those_that_the_code_makes_for_its_magnitudes(monkeypatch):
    made = legend_of_the_code(monkeypatch)
    assert set(made) == set(GENERATOR.PHOTO_TOY)
    for name, values in GENERATOR.PHOTO_TOY.items():
        if isinstance(values[0], str):
            assert made[name] == values, name
        else:
            assert np.abs(np.asarray(made[name]) - np.asarray(values)).max() < 0.005, name         # (the figure writes two decimals)
    assert GENERATOR.PHOTO_TOY["offset_to_vega"][0] == 0 == GENERATOR.PHOTO_TOY["offset_to_ab"][1]   # (the offset to the system that a magnitude is in)


def test_the_figure_writes_the_values_of_the_toy_and_no_other_number_with_the_unit_of_the_wavelengths_after_them():
    """(Those of the figure of the repository, which the comparison with what the script draws only checks to a tenth.)"""
    texts = sentences(committed(PHOTOSYSTEMS))
    numbers = [text for text in texts if re.fullmatch(r"-?\d+\.\d\d(?: \u00b5m)?", text)]
    expected = [f"{value:.2f}" + (f" {GENERATOR.WAVELENGTH_UNIT}" if name == "effective_wavelength" else "") for name in GENERATOR.PHOTO_DATASETS
                if not isinstance(GENERATOR.PHOTO_TOY[name][0], str) for value in GENERATOR.PHOTO_TOY[name]]
    assert collections.Counter(numbers) == collections.Counter(expected) and len(expected) == 9
    assert sum(text.endswith(" \u00b5m") for text in numbers) == 3
    strings = [value for name in GENERATOR.PHOTO_DATASETS if isinstance(GENERATOR.PHOTO_TOY[name][0], str) for value in GENERATOR.PHOTO_TOY[name]]
    assert all(texts.count(value) >= strings.count(value) for value in set(strings))


def test_the_unit_of_the_wavelengths_is_the_one_that_the_code_gives_them_in_the_files():
    assert DEF_UNIT.wavelength == units.micron and GENERATOR.WAVELENGTH_UNIT == units.micron.to_string("unicode") == "\u00b5m"


def test_each_magnitude_points_with_its_key_to_the_column_of_starcatalog_that_has_its_name(monkeypatch):
    keys = legend_of_the_code(monkeypatch)["key"]
    svg = committed(PHOTOSYSTEMS)
    assert GENERATOR.PHOTO_TOY["key"] == keys and svg.count('class="dash"') == len(keys)
    texts = sentences(svg)
    assert [texts.count(key) for key in keys] == [2] * len(keys) and "StarCatalog" in texts       # (in the box of the group, and in the row of the key)
    assert _constants.STARCATALOG_GROUP == "StarCatalog"


def test_the_rows_of_the_figure_are_in_two_groups_with_labels_that_read_upwards_in_the_color_of_their_band():
    svg = committed(PHOTOSYSTEMS)
    survey = [(float(y), float(h)) for y, h in re.findall(r'class="noline" x="[\d.]+" y="([\d.]+)" width="[\d.]+" height="([\d.]+)" stroke-width="0"', svg)]
    service = [(float(y), float(h)) for y, h in re.findall(r'class="out" x="[\d.]+" y="([\d.]+)" width="[\d.]+" height="([\d.]+)" stroke-width="0"', svg)]
    assert len(survey) == len(service) == 1                                     # (a band for each group, and not for each of its rows)
    assert survey[0][1] == GENERATOR.PHOTO_SURVEY_ROWS * GENERATOR.TABLE_ROW
    assert service[0][1] == (len(GENERATOR.PHOTO_DATASETS) - GENERATOR.PHOTO_SURVEY_ROWS) * GENERATOR.TABLE_ROW
    assert survey[0][0] + survey[0][1] == service[0][0]
    labels = re.findall(r'<text class="ts vert" transform="rotate\(-90 ([\d.]+) ([\d.]+)\)" x="[\d.]+" y="[\d.]+" text-anchor="middle">([^<]+)</text>', svg)
    assert [label for _, _, label in labels] == ["from the", "survey", "from", "SVO"]
    for (top, height), names in ((survey[0], labels[:2]), (service[0], labels[2:])):
        assert all(abs(float(middle) - (top + height / 2)) < 0.1 for _, middle, _ in names)
    assert 'class="teal"><rect class="noline"' in svg


def test_the_lines_of_the_two_tables_cross_the_column_of_the_labels_only_where_a_group_of_rows_begins():
    svg = committed(PHOTOSYSTEMS)
    lines = [(float(x1), float(y1), float(x2)) for x1, y1, x2, y2 in
             re.findall(r'<line class="axis" x1="([\d.]+)" y1="([\d.]+)" x2="([\d.]+)" y2="([\d.]+)"/>', svg) if y1 == y2]
    rows = len(GENERATOR.PHOTO_DATASETS)
    assert len(lines) == rows + 1 and len({x2 for _, _, x2 in lines}) == 1
    tops = sorted(y for _, y, _ in lines)
    assert sorted(y for x1, y, _ in lines if x1 == 10.0) == [tops[0], tops[GENERATOR.PHOTO_SURVEY_ROWS], tops[-1]]
    assert {x1 for x1, _, _ in lines} == {10.0, 40.0}


def test_the_figure_of_the_legend_is_in_the_readme_after_the_group_is_described_before_the_next_with_a_caption():
    link = f"https://raw.githubusercontent.com/athob/py-Galaxia-ananke/main/docs/source/_static/{PHOTOSYSTEMS})"
    assert README.count(link) == 1 and _constants.PHOTOSYSTEM_GROUP == "PhotoSystems"
    start, end = README.index("**PhotoSystems.**"), README.index("**ParentParticles.**")
    assert start < README.index("each dataset has a `description` attribute.") < README.index(link) < end
    caption = re.search(r"^\*(A toy example of PhotoSystems, for a survey with .*)\*$", README, flags=re.MULTILINE)
    assert caption and README.index(link) < caption.start() < end
    said = caption.group(1)
    assert "Gaia DR2 band G (in the Vega system) and the LSST bands u and g (in AB)" in said
    assert GENERATOR.PHOTO_TOY["magnitude_system"] == ["Vega", "AB", "AB"] and GENERATOR.PHOTO_TOY["name"] == ["G", "u", "g"]
    assert "The last three come from the SVO Filter Profile Service" in said and "in microns" in said
