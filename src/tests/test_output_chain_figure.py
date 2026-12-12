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
Tests of the second figure of the output files of the documentation (docs/source/_static/output_chain.svg), which develops the three
boxes at the top of the first with a toy example: the files that the backend pipeline writes for three generations, what the catalogue assembly does with them
(its three steps, their tasks, the workers that share the tasks and the parameters that set it) and the files of the partitions that
come out of it. The script docs/make_output_figures.py draws it again, and it has to be what is in the repository. Each statement that
the code can check is checked against it, the toy included: the order that the stars of a generation have once Python has sorted
them, the generation that each file starts with and the number of stars that it takes of each are computed by the script from the
toy and compared with what the code does, so that when the code changes the figure does not keep saying what it did. When a change of
the script makes these tests fail, the script has to be run again.
"""
import importlib.util
import inspect
import io
import pathlib
import re
import sys
import textwrap
import tokenize
import xml.etree.ElementTree

import numpy as np
import pytest

from ..galaxia_ananke import Output, Survey
from ..galaxia_ananke import _constants

ROOT = pathlib.Path(__file__).resolve().parents[2]
STATIC = ROOT / "docs" / "source" / "_static"
NAME = "output_chain.svg"
NUMBER = r"-?\d+(?:\.\d+)?"
HEIGHT = 530      # the height that the figure is not to go over (the first figure is not taller than 425, the figures are 680 wide)


def load_generator():
    path = ROOT / "docs" / "make_output_figures.py"
    spec = importlib.util.spec_from_file_location("make_output_figures_of_the_chain_tests", path)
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


def squeezed(text):
    return re.sub(r"\s+", "", text)


def source_of(thing):
    for attribute in ("func", "fget", "__func__"):
        thing = getattr(thing, attribute, thing)
    source = textwrap.dedent(inspect.getsource(thing))
    tokens = [token for token in tokenize.generate_tokens(io.StringIO(source).readline) if token.type != tokenize.COMMENT]
    return squeezed(tokenize.untokenize(tokens))          # (what runs: without the comments, so that a line that was commented out is not taken for one that runs)


def code(*names):
    """The source, without its comments or its white space, of what the module of the output has under these names (its functions), or
    of what its class has (its methods and properties, the private ones by their mangled names)."""
    module = sys.modules[Output.__module__]
    return "".join(source_of(getattr(module, name) if hasattr(module, name) else Output.__dict__[name]) for name in names)


def frames(svg):
    return [(kind, float(y), float(height)) for kind, y, height in re.findall(
        r'<rect class="frame f-(\w+)" x="4" y="([\d.]+)" width="672" height="([\d.]+)"', svg)]


def boxes(svg, kinds=r"gray stp|purple stp|teal stp|knob"):
    return [(kind.split()[0], *map(float, rest)) for kind, *rest in re.findall(
        rf'<g class="({kinds})"><rect x="([\d.]+)" y="([\d.]+)" width="([\d.]+)" height="([\d.]+)"', svg)]


def in_frame(box, frame):
    _, x, y, width, height = box
    _, top, frame_height = frame
    return 4 < x and x + width < 676 and top < y and y + height < top + frame_height


# -- the figure and its place ---------------------------------------------------------------------------------------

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
    assert len(ids["title"]) > 20 and len(ids["desc"]) > 300
    assert "$" not in committed()
    assert "prefers-color-scheme:dark" in committed()                        # (it has its dark mode)
    description = ids["desc"]
    assert f"{len(GENERATOR.TOY_RULE)} generations" in description and "at most max_pp_workers tasks" in description


def test_the_figure_is_680_wide_and_not_taller_than_it_is_meant_to_be():
    _, _, width, height = (float(value) for value in xml.etree.ElementTree.fromstring(committed()).get("viewBox").split())
    assert width == 680
    assert 0.7 * HEIGHT < height <= HEIGHT


# -- the frames: the three boxes of the first figure, developed ----------------------------------------------------------

def test_the_three_frames_are_the_three_boxes_of_the_first_figure_in_their_order_and_are_stacked_with_an_arrow_between_them():
    svg = committed()
    assert [kind for kind, _, _ in frames(svg)] == ["gray", "purple", "teal"] == [kind for kind, _, _ in GENERATOR.FLOW]
    assert [GENERATOR.FRAME_TITLES[kind] in sentences(svg) for kind in ("gray", "purple", "teal")] == [True] * 3
    stack = frames(svg)
    for (_, top, height), (_, next_top, _) in zip(stack, stack[1:]):
        assert top + height < next_top                                       # (they do not overlap)
    assert svg.count('<path class="arr" d="M340 ') == 2
    boxes_of_the_first_figure = GENERATOR.FLOW
    assert [title for _, title, _ in boxes_of_the_first_figure] == ["Stellar population synthesis", "Catalogue assembly", "One HDF5 file per partition"]
    for kind, title, _ in boxes_of_the_first_figure:                         # (a frame is named after the box that it develops)
        assert GENERATOR.FRAME_TITLES[kind].startswith(title)


def test_the_boxes_and_the_stars_of_each_frame_are_inside_it_and_what_each_frame_holds_is_of_its_kind():
    svg = committed()
    stack = frames(svg)
    held = [[box[0] for box in boxes(svg) if in_frame(box, frame)] for frame in stack]
    assert held == [["gray"] * 3, ["purple"] * 3 + ["knob"] * 2, ["teal"] * 3]
    assert sum(len(kinds) for kinds in held) == len(boxes(svg))              # (no box is in two frames, or in none)
    for cx, cy in re.findall(r'<circle class="(?:dot|gone|s\d)" cx="([\d.]+)" cy="([\d.]+)"', svg):
        if float(cy) < stack[-1][1] + stack[-1][2]:                           # (the legend is below the frames)
            assert sum(frame[1] < float(cy) < frame[1] + frame[2] for frame in stack) == 1


def test_the_frames_have_the_colors_of_the_boxes_of_the_first_figure_in_both_modes():
    """The dotted line of a frame is the line color of the box that it develops, and its title has the color of the title of that box."""
    svg = committed()
    for kind in ("gray", "purple", "teal"):
        line = re.findall(rf"\.frame\.f-{kind}\{{stroke:(#\w+)\}}", svg)
        box_line = re.findall(rf"\.{kind} rect\{{fill:#\w+;stroke:(#\w+)\}}", svg)
        title = re.findall(rf"\.t-{kind}\{{fill:(#\w+)\}}", svg)
        box_title = re.findall(rf"\.{kind} \.th\{{fill:(#\w+)\}}", svg)
        assert len(line) == len(title) == 2 and line == box_line and title == box_title, kind


# -- the synthesis: a process for each generation, all at once -------------------------------------------------------------

def test_the_synthesis_runs_a_process_for_each_generation_all_at_once_whatever_the_number_of_workers_is():
    survey_code = "".join(squeezed(textwrap.dedent(inspect.getsource(Survey.__dict__[name]))) for name in ("_run_survey", "_vanilla_survey"))
    assert "forngeninn_gens" in survey_code and "execute(cmds,max_workers=max_gen_workers" in survey_code
    assert "all started at once" in " ".join(sentences(committed()))
    assert GENERATOR.TOY_RULE.keys() == {0, 1, 2}                            # (n_gens = 3)
    assert "n_gens = 3" in " ".join(sentences(committed()))


def test_the_generations_share_the_sampling_factor_and_the_figure_does_not_discuss_the_workers_of_the_generations():
    assert Survey._fsample_of_one_generation(1.0, range(3)) == pytest.approx(1 / 3)       # (a third of it)
    assert "a third of" in " ".join(sentences(committed()))
    vanilla = squeezed(inspect.getsource(Survey._vanilla_survey))
    assert "max_gen_workers" in inspect.signature(Survey._vanilla_survey).parameters
    assert "warn('Thekeywordargumentmax_gen_workersiscurrentlynotimplemented.'" in vanilla
    assert inspect.signature(Survey._vanilla_survey).parameters["max_gen_workers"].default is None
    assert "max_gen_workers" not in committed() and "TOY_WORKERS" not in inspect.getsource(GENERATOR)    # (the figure leaves it out, and has no number of workers)


def test_a_further_photometric_system_adds_a_command_for_each_file_all_at_once_after_the_runs():
    vanilla = squeezed(inspect.getsource(Survey._vanilla_survey))
    assert "forphotosysteminself.photosystems[1:]" in vanilla and vanilla.index("_run_survey") < vanilla.index("_append_survey")
    appended = squeezed(inspect.getsource(Survey._append_survey))
    assert "forfilenameinself.__ebf_output_files_glob]" in appended and "execute(cmds" in appended
    assert "adds a process for each file, also all at once" in " ".join(sentences(committed()))


def test_each_generation_of_the_toy_has_eight_stars_with_no_partition_yet():
    svg = committed()
    assert [len(partitions) for partitions in GENERATOR.TOY_RULE.values()] == [8, 8, 8]
    assert svg.count('<circle class="dot"') == 24 and sentences(svg).count("8 stars") == 3
    assert [text for text in sentences(svg) if text.startswith("generation ")] == ["generation 0", "generation 1", "generation 2"]


# -- Python: the three steps and the workers -------------------------------------------------------------------------------

def test_the_workers_are_at_most_those_of_max_pp_workers_and_the_toy_has_no_number_of_them():
    assert inspect.signature(Survey.make_survey).parameters["max_pp_workers"].default == 1
    assert inspect.signature(Survey.make_survey).parameters["pp_auto_flush"].default is True
    assert GENERATOR.FRAME_TITLES["purple"] == "Catalogue assembly: at most max_pp_workers tasks at a time"      # (no number: it is the parameter that is drawn)
    assert "max_pp_workers =" not in committed()
    assert code("read_galaxia_output").count("self._max_pp_workers=max_pp_workers") == 1


def test_the_first_step_gives_the_partitions_with_a_task_for_each_intermediary_file_only_with_a_rule_and_sorts_the_stars():
    assert code("read_galaxia_output").index("_redefine_partitions_in_ebfs") < code("read_galaxia_output").index("_ebf_to_hdf5")
    step = code("_redefine_partitions_in_ebfs")
    assert "ifpartitioning_ruleisnotNone:" in step and "pathos.pools.ProcessPool(self._max_pp_workers)" in step
    assert "executor.apipe(self._singlethread_redefine_partitions,ebf_file,partitioning_rule,export_keys)forebf_fileinebfs" in step
    assert "np.argsort(new_partition_id)" in code("_singlethread_redefine_partitions")
    for generation, partitions in GENERATOR.TOY_RULE.items():
        assert list(np.array(partitions)[np.argsort(partitions)]) == GENERATOR.sorted_rule(generation)
    assert "only with partitioning_rule" in " ".join(sentences(committed()))


def test_the_stars_that_the_toy_rule_leaves_out_are_the_negative_ones_and_come_first_once_sorted():
    svg = committed()
    left_out = sum(partition < 0 for partitions in GENERATOR.TOY_RULE.values() for partition in partitions)
    assert left_out == 3 and len(re.findall(r'<circle class="gone" cx="[\d.]+" cy="[\d.]+" r="4"', svg)) == left_out
    assert all(GENERATOR.sorted_rule(g)[0] == -1 for g in GENERATOR.TOY_RULE)
    assert ">=0" in squeezed(inspect.getsource(Output.__dict__["_Output__ebfs_partitions"].func))      # (the number is not negative: the star is kept)
    assert len(re.findall(r'<circle class="s\d" cx="[\d.]+" cy="[\d.]+" r="4.5"', svg)) == 24 - left_out


def test_the_second_step_writes_a_file_with_a_task_for_each_partition_and_a_file_starts_with_another_generation():
    step = code("_ebf_to_hdf5")
    assert "pathos.pools.ProcessPool(self._max_pp_workers)" in step
    assert "executor.apipe(self._singlethread_ebf_to_hdf5,i,partition_id,partition_ids,hdf5_file" in step
    assert "fori,(partition_id,hdf5_file,part_slices_in_ebfs,part_lengths_in_ebfs)inenumerate(common_entries(self._hdf5s" in step
    assert step.index("ifnot(self._pp_auto_flush):self.__reload_vaex()") > step.index("future.get()")
    written = code("_singlethread_ebf_to_hdf5")
    assert "ebfs=[ebf_pathforebf_pathinebfsifebf_path.nameinpart_lengths_in_ebfs]" in written
    assert "i_ebf:int=i%n_ebfs" in written and "ebfs=ebfs[i_ebf:]+ebfs[:i_ebf]" in written
    for position in range(len(GENERATOR.TOY_PARTITIONS)):
        generations = list(GENERATOR.TOY_RULE)
        i_ebf = position % len(generations)                                  # (the two lines above)
        assert generations[i_ebf:] + generations[:i_ebf] == GENERATOR.generations_in_file(position)
    texts = " ".join(sentences(committed()))
    assert "a task for each partition," in texts and "a different generation first" in texts


def test_the_third_step_runs_the_three_pipelines_one_after_the_other_with_a_task_for_each_partition_in_each():
    post = code("post_process_output")
    names = re.findall(r'description="(\w+)"\)\(self\.(_pp_\w+)\)\(hold_reload=True\)|description="(\w+)",level=1\)\(self\.(_pp_\w+)\)\(hold_reload=True\)', post)
    assert [(a or c, b or d) for a, b, c, d in names] == [
        ("pp_cartesian_to_galactic", "_pp_convert_cartesian_to_galactic"), ("pp_galactic_to_icrs", "_pp_convert_galactic_to_icrs"),
        ("pp_last_conversions", "_pp_last_conversions")]
    assert len(GENERATOR.PIPELINES) == 3
    assert "self.__reload_vaex()" in post
    assert "flush_with_columns=self._gal+(self._rad,)" in code("_pp_convert_cartesian_to_galactic")      # (to Galactic coordinates)
    assert "flush_with_columns=self._cel" in code("_pp_convert_galactic_to_icrs")                       # (to ICRS)
    assert "flush_with_columns=(self._teff,self._lum)" in code("_pp_last_conversions")                  # (the last conversions)
    for name in ("_pp_convert_cartesian_to_galactic", "_pp_convert_galactic_to_icrs", "_pp_last_conversions"):
        assert "self.apply_post_process_pipeline_and_flush(" in code(name) and "**kwargs" in code(name)
    applied = code("apply_post_process_pipeline_and_flush")
    assert "for vaex_df_or_hdf5_or_list in vaex_df_or_hdf5_or_list_s.values()".replace(" ", "") in applied
    assert inspect.signature(Output.apply_post_process_pipeline_and_flush).parameters["consolidate_partitions_per_process"].default is False
    figure = committed()
    assert len(re.findall(r'<rect class="s\d chip"', figure)) == len(GENERATOR.TOY_PARTITIONS) * (1 + len(GENERATOR.PIPELINES))
    assert [label for label in sentences(figure) if label in GENERATOR.PIPELINES] == GENERATOR.PIPELINES


def test_with_pp_auto_flush_the_workers_are_processes_on_the_files_and_without_it_threads_on_the_data_in_memory_that_are_written_after():
    applied = code("apply_post_process_pipeline_and_flush")
    assert "vaex_df_or_hdf5_or_list_s:Dict[Any,Any]=self._hdf5sifself._pp_auto_flushelseself._vaex_per_partition" in applied
    processes, threads = applied.split("else:with")
    assert "ifself._pp_auto_flush:withpathos.pools.ProcessPool(self._max_pp_workers)" in processes
    assert "concurrent.futures.ThreadPoolExecutor(max_workers=self._max_pp_workers)" in threads and "ProcessPool" not in threads
    assert "max_thread_workers=int(np.ceil((os.cpu_count()or1)/self._max_pp_workers))" in processes
    assert "ifnot(hold_flush)andnot(self._pp_auto_flush):self.flush_extra_columns_to_hdf5(" in threads
    for name in ("_pp_convert_cartesian_to_galactic", "_pp_convert_galactic_to_icrs", "_pp_last_conversions"):
        assert "hold_flush" not in code("post_process_output") and "hold_flush" not in code(name)   # (the files are written after each pipeline)
    figure = committed()
    assert [title for title, _ in GENERATOR.FLUSH_SETTINGS] == ["pp_auto_flush = True (default)", "pp_auto_flush = False"]
    assert [title in sentences(figure) for title, _ in GENERATOR.FLUSH_SETTINGS] == [True, True]
    texts = " ".join(sentences(figure))
    assert "worker processes, that open the file of" in texts and "in threads, on the partitions in memory" in texts
    assert "the files are written after each pipeline" in texts


def test_the_parent_particles_are_written_last_by_the_main_process_one_partition_after_the_other():
    assert re.findall(r'description="(\w+)"', code("post_process_output"))[-1] == "export_parent_data"
    exported = code("_Output__export_parent_particles_data")
    assert "for_,hdf5_file,parent_statsincommon_entries(self._hdf5s,self._parent_stats_per_partitionid):" in exported
    assert "Pool" not in exported and "Executor" not in exported and "apipe" not in exported
    assert GENERATOR.PARENT_LINE in sentences(committed())


def test_the_consolidation_gives_each_worker_a_group_of_partitions_of_about_the_same_number_of_stars():
    pd = pytest.importorskip("pandas")
    if not getattr(pd, "__file__", None):
        pytest.skip("pandas is replaced by a stand-in here")
    groups = Output._Output__consolidate_partitions_per_process(np.array([0, 1, 2, 3]), np.array([10, 10, 10, 10]), 2)
    assert sorted(len(group) for group in groups.values()) == [2, 2]
    assert sorted(int(i) for group in groups.values() for i in group) == [0, 1, 2, 3]


# -- the files that come out -----------------------------------------------------------------------------------------------

def test_the_blocks_of_a_file_are_the_stars_of_the_partition_in_each_generation_in_the_order_of_the_file_and_as_wide_as_their_number():
    svg = committed()
    blocks = re.findall(r'<rect class="s(\d) blk" x="[\d.]+" y="[\d.]+" width="([\d.]+)" height="22" stroke-width="0.5"/>'
                        r'<text class="ts" x="[\d.]+" y="[\d.]+" text-anchor="middle">g(\d)</text>', svg)
    counts = GENERATOR.toy_counts()
    expected = [(str(GENERATOR.PARTITION_COLORS[partition]), float(counts[g][partition] * 23), str(g))
                for position, partition in enumerate(GENERATOR.TOY_PARTITIONS) for g in GENERATOR.generations_in_file(position)]
    assert [(color, float(width), g) for color, width, g in blocks] == expected
    assert sum(width for _, width, _ in expected) / 23 == sum(partition >= 0 for toy in GENERATOR.TOY_RULE.values() for partition in toy)
    assert [counts[g][p] for g in counts for p in counts[g]] == [GENERATOR.TOY_RULE[g].count(p) for g in counts for p in counts[g]]
    assert [sum(counts[g][p] for g in counts) for p in GENERATOR.TOY_PARTITIONS] == [8, 6, 7]


def test_the_catalogue_is_all_the_files_together_and_each_file_is_named_after_its_partition():
    assert "all of them" in GENERATOR.FRAME_TITLES["teal"] and "One HDF5 file per partition" in GENERATOR.FRAME_TITLES["teal"]
    assert "vaex.open_many(map(str,self._hdf5s.values())" in code("_Output__reload_vaex")
    assert [text for text in sentences(committed()) if text.startswith("file of partition")] == [
        f"file of partition {partition}" for partition in GENERATOR.TOY_PARTITIONS]
    assert _constants.PARTITIONING_GROUP == "Partitioning"


def test_the_legend_names_the_colors_of_the_partitions_and_the_stars_that_are_left_out():
    svg = committed()
    legend = sentences(svg)[-4:]
    assert legend == ["partition 0", "partition 1", "partition 2", "left out: its partition is negative"]
    assert len(set(GENERATOR.PARTITION_COLORS.values())) == len(GENERATOR.PARTITION_COLORS) == 3             # (each partition has its own color)
    assert re.findall(r"\.stp rect\.s(\d)\{", svg)[:3] == sorted(str(k) for k in GENERATOR.PARTITION_COLORS.values())   # (and the boxes do not paint over it)
