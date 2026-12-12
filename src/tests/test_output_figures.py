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
Tests of the first figure of the output files of the documentation (docs/source/_static/output_files.svg): from the files that the backend
writes to the HDF5 files of a run, and what one of those holds. The script docs/make_output_figures.py draws it again, and it has
to be what is in the repository, and to say what the code that writes the files writes: the names of the groups, of the datasets of
the legend of the photometric systems and of the attributes are checked against that code, so that when the files change the figure
does not keep saying what they were. When a change of the script makes these tests fail, the script has to be run again.
"""
import importlib.util
import inspect
import pathlib
import re
import sys
import xml.etree.ElementTree

import pytest

from ..galaxia_ananke import Output
from ..galaxia_ananke import _constants

ROOT = pathlib.Path(__file__).resolve().parents[2]
STATIC = ROOT / "docs" / "source" / "_static"
NAME = "output_files.svg"
CHAIN = "output_chain.svg"
NUMBER = r"-?\d+(?:\.\d+)?"
HEIGHT = 425      # the height that the figure is not to go over: the figures are 680 wide, and not so tall that one of them takes the screen


def load_generator():
    path = ROOT / "docs" / "make_output_figures.py"
    spec = importlib.util.spec_from_file_location("make_output_figures_of_the_tests", path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


GENERATOR = load_generator()
GENERATED = GENERATOR.figures()


def committed():
    return (STATIC / NAME).read_text(encoding="utf-8")


def sentences(svg):
    return ["".join(text.itertext()) for text in xml.etree.ElementTree.fromstring(svg).iter() if text.tag.endswith("}text")]


def code_of_the_output(*names):
    """The source of what the module of the output has under these names, which are its functions or the methods of its class."""
    module = sys.modules[Output.__module__]
    return "\n".join(inspect.getsource(getattr(module, name) if hasattr(module, name) else getattr(Output, name)) for name in names)


def test_the_figures_that_the_script_draws_are_the_figures_of_the_documentation():
    """The first figure and the one that develops its three boxes (tested in test_output_chain_figure.py)."""
    assert sorted(GENERATED) == [CHAIN, NAME] == sorted(path.name for path in STATIC.glob("output_*.svg"))


def test_the_figure_of_the_repository_is_what_the_script_draws():
    again = f"{NAME} has to be drawn again: python docs/make_output_figures.py"
    assert re.sub(NUMBER, "#", committed()) == re.sub(NUMBER, "#", GENERATED[NAME]), again
    differences = [abs(float(a) - float(b)) for a, b in zip(re.findall(NUMBER, committed()), re.findall(NUMBER, GENERATED[NAME]))]
    assert max(differences) < 0.11, again


def test_the_figure_is_well_formed_and_says_what_it_shows():
    root = xml.etree.ElementTree.fromstring(committed())
    assert root.tag.endswith("svg") and root.get("role") == "img" and root.get("aria-labelledby") == "title desc"
    assert root.get("width") is None and root.get("height") is None          # (it takes the width of what it is shown in)
    ids = {element.get("id"): "".join(element.itertext()) for element in root.iter() if element.get("id")}
    assert len(ids["title"]) > 20 and len(ids["desc"]) > 100
    assert "$" not in committed()
    assert "prefers-color-scheme:dark" in committed()                        # (it has its dark mode)


def test_the_figure_is_680_wide_and_not_taller_than_the_figures_of_the_readme_are_meant_to_be():
    _, _, width, height = (float(value) for value in xml.etree.ElementTree.fromstring(committed()).get("viewBox").split())
    assert width == 680
    assert 0.7 * HEIGHT < height <= HEIGHT


def test_the_groups_of_the_figure_are_the_four_groups_that_the_files_have():
    groups = {_constants.STARCATALOG_GROUP, _constants.PHOTOSYSTEM_GROUP, _constants.PARTITIONING_GROUP, _constants.PARENTPARTICLE_GROUP}
    assert set(GENERATOR.GROUPS) == groups and len(GENERATOR.GROUPS) == 4
    assert set(GENERATOR.GROUPS) <= set(sentences(committed()))
    written = code_of_the_output("_singlethread_ebf_to_hdf5", "_write_photosystem_legend")
    assert re.findall(r"create_group\((\w+)\)", written) == ["STARCATALOG_GROUP", "PARENTPARTICLE_GROUP", "PARTITIONING_GROUP", "PHOTOSYSTEM_GROUP"]


def test_the_datasets_of_the_legend_in_the_figure_are_those_that_the_code_writes_in_the_order_that_it_writes_them():
    legend = [name for name, _ in Output._photosystem_legend_columns] + [name for name, _, _ in Output._photosystem_conversion_columns]
    assert GENERATOR.LEGEND_DATASETS == legend
    for name in legend:
        assert name in sentences(committed())


def test_the_dataset_of_the_partitions_in_the_figure_is_the_one_that_the_code_writes():
    assert GENERATOR.PARTITION_DATASET == "partition_id" and "name='partition_id'" in code_of_the_output("_singlethread_ebf_to_hdf5")
    assert "partition_id" in sentences(committed())


def test_the_attributes_in_the_figure_are_those_that_the_code_writes_to_the_root_of_a_file():
    written = code_of_the_output("_singlethread_ebf_to_hdf5", "_write_photosystem_legend")
    assert re.findall(r"f5\.attrs\[(.+?)\]\s*=", written) == [
        '"Galaxia_ebf_output_logs"', 'METADATA_HEADER_KEY', 'f"Cat_partition_id"', 'f"All_partition_ids"', 'k',
        'PHOTOSYSTEM_LEGEND_KEY', 'PHOTOSYSTEM_LEGEND_SOURCE_KEY']            # (k: the metadata of the survey, below)
    assert _constants.METADATA_HEADER_KEY == "Header"
    assert (_constants.PHOTOSYSTEM_LEGEND_KEY, _constants.PHOTOSYSTEM_LEGEND_SOURCE_KEY) == (
        "Photometric_system_legend", "Photometric_system_legend_source")
    assert (_constants.PARAMETER_METADATA_PREFIX, _constants.INPUT_METADATA_PREFIX, _constants.SURVEY_METADATA_PREFIX) == (
        "SurveyParam_", "Input_", "Survey_")
    assert GENERATOR.ATTRIBUTES == ["Header", "Cat_partition_id", "All_partition_ids", "Photometric_system_legend",
                                    "Photometric_system_legend_source", "Galaxia_ebf_output_logs", "SurveyParam_*", "Input_*", "Survey_*"]
    shown = " ".join(sentences(committed()))
    for attribute in GENERATOR.ATTRIBUTES:
        assert attribute in shown


def test_the_two_attributes_that_the_figure_points_from_say_where_the_groups_that_it_points_to_are():
    """The legend of the photometric systems and the list of the partitions are what two attributes say where to find: those are the
    two dashed arrows of the figure that go from the attributes to a group (the third is that of the key of the legend)."""
    written = code_of_the_output("_singlethread_ebf_to_hdf5", "_write_photosystem_legend")
    assert 'f"Stored under group {PHOTOSYSTEM_GROUP}"' in written
    assert 'f"Stored under dataset {PARTITIONING_GROUP}/partition_id"' in written
    svg = committed()
    assert svg.count('class="dash"') == 3
    texts = sentences(svg)
    assert "legend" in texts and "all ids" in texts and "key" in texts


def test_the_key_of_the_legend_is_the_column_of_the_magnitude_that_it_describes():
    """The third arrow goes from the legend to the catalogue because the dataset key of the legend is the key of a column of the
    group of the catalogue."""
    assert Output._photosystem_legend_columns[0][0] == "key" and "StarCatalog" in Output._photosystem_legend_columns[0][1]


def test_the_boxes_of_the_flow_are_the_files_of_the_program_then_python_then_the_files_of_the_run_in_the_styles_of_their_kind():
    svg = committed()
    kinds = re.findall(r'<g class="(\w+) stp"><rect', svg)
    assert kinds == ["gray", "purple", "teal"] == [kind for kind, _, _ in GENERATOR.FLOW]
    titles = [title for _, title, _ in GENERATOR.FLOW]
    assert titles == ["Stellar population synthesis", "Catalogue assembly", "One HDF5 file per partition"]
    assert [title in sentences(svg) for title in titles] == [True, True, True]
    legend = sentences(svg)[-4:]
    assert legend == ["from the synthesis", "made by the assembly", "what a file holds", "attributes of the file"]
    for kind in ("gray", "purple", "teal"):
        assert f".sw-{kind}{{" in svg
    assert "sw-knob" in svg


def test_the_frame_of_the_figure_holds_the_attributes_and_the_four_groups_and_not_the_flow():
    svg = committed()
    frame = re.search(r'<rect class="frame" x="([\d.]+)" y="([\d.]+)" width="([\d.]+)" height="([\d.]+)"', svg)
    fx, fy, fw, fh = map(float, frame.groups())
    boxes = re.findall(r'<(?:g class="(?:teal stp|teal|knob|gray stp|purple stp)">)<rect x="([\d.]+)" y="([\d.]+)" width="([\d.]+)" height="([\d.]+)"', svg)
    inside = [fx < float(x) and float(x) + float(w) < fx + fw and fy < float(y) and float(y) + float(h) < fy + fh for x, y, w, h in boxes]
    assert inside == [False, False, False, True, True, True, True, True]      # (the three of the flow, then the attributes and the four groups)
    assert GENERATOR.FRAME_TITLE in sentences(svg)
