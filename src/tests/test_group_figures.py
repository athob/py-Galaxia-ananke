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
import importlib.util
import pathlib
import re
import sys
import xml.etree.ElementTree

from ..galaxia_ananke import Output
from ..galaxia_ananke import _constants

ROOT = pathlib.Path(__file__).resolve().parents[2]
STATIC = ROOT / "docs" / "source" / "_static"
README = (ROOT / "README.md").read_text(encoding="utf-8")
NUMBER = r"-?\d+(?:\.\d+)?"
STARCATALOG = "group_starcatalog.svg"
HEIGHT = {STARCATALOG: 220}     # the height that a figure is not to go over: the figures are 680 wide, and not so tall that one takes the screen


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
    assert sorted(GENERATED) == [STARCATALOG] == sorted(path.name for path in STATIC.glob("group_*.svg"))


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
