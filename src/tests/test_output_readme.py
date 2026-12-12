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
Tests of what the README says of the output (the subsection "Output catalogue" of "What's under the hood"): the HDF5 files and the intermediary
files, the partitions, the workers, the groups of an HDF5 file and its attributes, and the columns of its catalogue. Each statement that the code can
check is checked against the Python package, or against the source of the backend (the submodule, which the tests that read it skip
when it is not checked out). What the package does with real HDF5 files is tested by the tests of the output (test_output_*.py), and
these tests check that the README says what those tests and the code say. When a statement stops being true, the test of it fails
and either the README or the code has to change.
"""
import importlib.util
import inspect
import pathlib
import io
import re
import sys
import textwrap
import tokenize
import types

import numpy as np
import pytest

from ..galaxia_ananke import Input, Output, Survey
from ..galaxia_ananke import _constants
from ..galaxia_ananke._builtin_utils import METADATA_MARK, create_compact_metadata, reconstruct_log
from ..galaxia_ananke.photometry.PhotoSystem import PhotoSystem

ROOT = pathlib.Path(__file__).resolve().parents[2]
BACKEND = ROOT / "Galaxia-ananke" / "src"
README = (ROOT / "README.md").read_text(encoding="utf-8")


def section():
    """The text of the subsection "Output catalogue" of the README, up to the next section."""
    start = README.index("\n### Output catalogue\n") + 1
    end = re.search(r"^#{1,2} ", README[start + 5:], flags=re.MULTILINE)
    return README[start:start + 5 + end.start()]


def paragraph(label):
    """The text of a paragraph of the section, from its bold label to the end of its text (the table and the list of attributes included)."""
    match = re.search(rf"^\*\*{re.escape(label)}\.\*\* .*?(?=^\*\*[A-Z][\w ]+\.\*\* |\Z)", section(), flags=re.MULTILINE | re.DOTALL)
    assert match, label
    return match.group(0)


def table():
    """The table of the columns: for each key that is in the first cell of a row, the text of the second cell and the one of the third."""
    rows = {}
    for line in section().splitlines():
        cells = [cell.strip() for cell in line.strip().strip("|").split(" | ")]
        if line.startswith("| `") and len(cells) == 3:
            for key in re.findall(r"`([^`]+)`", cells[0]):
                rows[key] = (cells[1], cells[2])
    return rows


def without_comments(source):
    """The source without its comments, so that a line that was commented out is not taken for the line that runs."""
    return re.sub(r"//[^\n]*|/\*.*?\*/", "", source, flags=re.DOTALL)


def backend(name):
    """The text of a source file of the backend at the commit that this repository pins, without its comments, or skip the test."""
    path = BACKEND / name
    if not path.is_file():
        pytest.skip(f"the backend is not checked out: its submodule folder has no src/{name}")
    return without_comments(path.read_text(encoding="utf-8"))


def squeezed(text):
    """The text without any white space, so that the layout of the source does not matter."""
    return re.sub(r"\s+", "", text)


def source_of(thing):
    """The source of a function, a method, a property or a cached property, whichever of them the class of the output has under a name."""
    for attribute in ("func", "fget", "__func__"):
        thing = getattr(thing, attribute, thing)
    return inspect.getsource(thing)


def code(*names):
    """The source of what the module of the output has under these names (its functions), or of what its class has (its methods and
    properties, the private ones by their mangled names)."""
    module = sys.modules[Output.__module__]
    return "\n".join(source_of(getattr(module, name) if hasattr(module, name) else Output.__dict__[name]) for name in names)


def running(*names):
    """What runs in what ``code`` gives, as one string without white space: the comments are left out, so that a line that was commented
    out is not taken for one that runs."""
    source = textwrap.dedent(code(*names))
    tokens = [token for token in tokenize.generate_tokens(io.StringIO(source).readline) if token.type != tokenize.COMMENT]
    return squeezed(tokenize.untokenize(tokens))


def backend_items():
    """The datasets that the backend pipeline writes for its stars, with their type code and their unit: what it writes as it keeps the stars
    (SurveyDesign.h), and what it appends from the isochrones (Galaxia.cpp)."""
    stars = re.findall(r'ebfA\[\d+\]\.Open\(outputFileR\+"\.tmp\d+","/(\w+)","w",(\d+)(?:,"([^"]*)")?\)', backend("SurveyDesign.h"))
    appended = re.findall(r'\.Open\(filename\+"\.Atmp\d","/(\w+)","w",(\d+),"([^"]*)"\)', backend("Galaxia.cpp"))
    return ({name: (int(code_), unit) for name, code_, unit in stars}, {name: (int(code_), unit) for name, code_, unit in appended})


# -- the place of the subsection and its figure ----------------------------------------------------------------------------

def test_the_subsection_comes_after_the_synthesis_in_the_section_about_what_is_under_the_hood_and_before_citing():
    assert README.index("\n## What's under the hood\n") < README.index("\n### Stellar Population Synthesis\n") < README.index("\n### Output catalogue\n") < README.index("\n## Citing\n")
    assert "what the files of the output hold" in README[README.index("\n## What's under the hood\n"):README.index("\n### Stellar Population Synthesis\n")]


def test_the_figures_of_the_subsection_are_those_that_the_script_draws_and_the_text_around_them_names_what_they_show():
    figures = re.findall(r"!\[([^\]]+)\]\((https://raw\.githubusercontent\.com/athob/py-Galaxia-ananke/main/docs/source/_static/(output_\w+\.svg))\)", section())
    assert [name for _, _, name in figures] == ["output_chain.svg", "output_files.svg"]
    assert all((ROOT / "docs" / "source" / "_static" / name).is_file() for _, _, name in figures)
    (chain_alt, _, _), (files_alt, _, _) = figures
    lead = paragraph("What an HDF5 file holds")
    for text in (files_alt, lead):
        for group in (_constants.STARCATALOG_GROUP, _constants.PHOTOSYSTEM_GROUP, _constants.PARTITIONING_GROUP, _constants.PARENTPARTICLE_GROUP):
            assert group in text
    assert "dashed arrows" in lead and "`key`" in lead
    assert "stellar population synthesis" in chain_alt and "catalogue assembly" in chain_alt          # (the names of the boxes of the figure)
    assert "the three steps in short" in files_alt.lower()


def test_the_figure_of_the_steps_comes_first_and_the_one_of_the_files_where_the_groups_start_each_with_its_caption():
    text = section()
    chain, files = (text.index(f"/_static/{name})") for name in ("output_chain.svg", "output_files.svg"))
    order = [text.index(label) for label in ("**The intermediary files.**", "**The partitions.**", "**The workers.**", "**What an HDF5 file holds.**", "**StarCatalog.**")]
    assert order == sorted(order)
    assert text.index("A run gives back a catalogue") < chain < order[0]            # (after the introduction, before the paragraphs that it sums up)
    assert order[3] < files < order[4]                                              # (after the paragraph that names the groups, before the first of them)
    chain_caption = re.search(r"^\*(From the intermediary files to the catalogue, with a toy example: .*)\*$", text, flags=re.MULTILINE).group(1)
    files_caption = re.search(r"^\*(What one HDF5 file holds\. .*)\*$", text, flags=re.MULTILINE).group(1)
    assert chain < text.index(chain_caption) < order[0] and files < text.index(files_caption) < order[4]
    assert "Its three frames have the colors of the three boxes at the top of the next figure" in chain_caption
    spec = importlib.util.spec_from_file_location("make_output_figures_of_the_readme_tests", ROOT / "docs" / "make_output_figures.py")
    generator = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = generator
    spec.loader.exec_module(generator)
    rule = len(generator.TOY_RULE), len(next(iter(generator.TOY_RULE.values()))), len(generator.TOY_PARTITIONS)
    assert "three generations of eight stars" in chain_caption and "one of three partitions" in chain_caption and rule == (3, 8, 3)
    assert "`max_pp_workers` workers share" in chain_caption and "max_pp_workers =" not in chain_caption and not hasattr(generator, "TOY_WORKERS")
    assert "`partitioning_rule` callable that the user may supply" in chain_caption
    assert all(group in files_caption for group in (_constants.STARCATALOG_GROUP, _constants.PHOTOSYSTEM_GROUP, _constants.PARTITIONING_GROUP, _constants.PARENTPARTICLE_GROUP))


def test_the_subsection_does_not_call_a_position_a_place_and_links_to_scix():
    assert not re.search(r"\bplaces?\b", section()), re.findall(r".{30}\bplaces?\b.{30}", section())
    assert "https://scixplorer.org/abs/2012ivoa.rept.1015R" in section() and "adsabs" not in section() and "doi.org" not in section()


# -- the intermediary files and the files of the partitions ----------------------------------------------------------------

def test_the_intermediary_files_and_the_files_of_the_partitions_are_named_after_the_survey_the_input_and_the_generation_or_the_partition(tmp_path):
    paragraph_text = paragraph("The intermediary files") + paragraph("The partitions")
    assert "`<survey>.<input>.<generation>.ebf`" in paragraph_text and "`<survey>.<input>.<partition>.h5`" in paragraph_text
    output = object.__new__(Output)
    output.__dict__.update({"_Output__vaex": None, "_Output__ebfs_partitions": {0: {}, 3: {}, 12: {}},
                            "_Output__survey": types.SimpleNamespace(surveyname_hash="survey_1234567", inputname_hash="sim_abcdefg",
                                                                     parameters={"output_dir": str(tmp_path)})})
    assert output._ebf_glob_pattern == tmp_path / "survey_1234567.sim_abcdefg.*.ebf"
    assert [path.name for path in output._hdf5s.values()] == ["survey_1234567.sim_abcdefg.00.h5", "survey_1234567.sim_abcdefg.03.h5",
                                                              "survey_1234567.sim_abcdefg.12.h5"]
    assert "padded with zeros to the number of digits of the largest" in paragraph_text


def test_the_generations_are_in_the_order_of_their_numbers_whatever_the_order_of_the_files():
    key = Output._ebf_generation_key
    names = [pathlib.Path(f"a.b.{n}.ebf") for n in (10, 2, 1)]
    assert sorted(names, key=key) == [pathlib.Path("a.b.1.ebf"), pathlib.Path("a.b.2.ebf"), pathlib.Path("a.b.10.ebf")]


def test_the_names_of_the_survey_and_of_the_input_end_with_the_first_seven_characters_of_their_hash_by_default():
    assert "kwargs.get('append_hash', True)" in inspect.getsource(Input.__init__)
    assert 'f"_{self.hash[:7]}"' in inspect.getsource(Input.name_hash.fget) and 'f"_{self.hash[:7]}"' in inspect.getsource(Survey.surveyname_hash.fget)
    assert "first seven characters of their hash when `append_hash` is true, which is the default" in paragraph("The intermediary files")


def test_a_star_is_in_the_partition_of_its_parent_which_is_0_for_all_without_one():
    assert "(0 for all of them if there is none, which makes a single partition)" in paragraph("The partitions")
    assert "particles[cls._partitionid] = np.zeros(particles[cls._massinit].shape[0], dtype='int')" in inspect.getsource(Input)
    assert "0 for all of them if there is none: a single partition" in re.sub(r"\s+", " ", inspect.getsource(Survey.make_survey))


def test_a_negative_partition_leaves_the_star_out_of_the_catalogue():
    assert "A negative number leaves the star out of the catalogue." in paragraph("The partitions")
    source = code("_Output__ebfs_partitions")
    assert "if cast(int, item[0])>=0" in source and "to only take partition id >= 0" in source
    assert "A negative\n                number puts the star in no partition" in inspect.getsource(Survey.make_survey)


def test_a_rule_is_applied_to_the_intermediary_files_before_the_post_processing_so_it_can_only_use_the_columns_that_they_have():
    text = paragraph("The partitions")
    assert "before the post-processing" in text and "and not those that the assembly adds" in text
    assert set(Output._export_keys).isdisjoint(Output._postprocess_keys)
    rule = code("_redefine_partitions_in_ebfs", "_singlethread_redefine_partitions")
    assert "export_keys: Tuple[str, ...] = self.export_keys" in rule and "columns=export_keys" in rule
    assert "np.argsort(new_partition_id)" in rule and "Modified by Python's" in rule
    order = squeezed(inspect.getsource(Survey.make_survey))
    assert order.index("self.output.read_galaxia_output(partitioning_rule,max_pp_workers,pp_auto_flush)") < order.index("self.output.post_process_output()")
    read = squeezed(code("read_galaxia_output"))
    assert read.index('description="redefine_partitions_in_ebfs"') < read.index('description="convert_ebf_to_hdf5"')
    assert "sorted by their partition in the intermediary files, and the log of each of them then says that Python modified it" in text


def test_the_partitioning_rule_is_a_function_of_the_user_for_any_partitioning_and_without_one_the_parent_particle_gives_the_partition():
    text = paragraph("The partitions")
    assert ("By default, a star is in the partition of its parent particle, which the key `partitionid` of the particles gives (0 for all of them if there is none, "
            "which makes a single partition). To partition the stars however you wish more finely, you may supply a `partitioning_rule` callable to `make_survey`: a function of your own "
            "that takes the table of the stars and returns an integer for each row, which is the partition of that star.") in text
    parameter = inspect.signature(Survey.make_survey).parameters["partitioning_rule"]
    assert parameter.default is None and "Callable" in str(parameter.annotation)       # (it is optional, and a function)
    doc = re.sub(r"\s+", " ", Survey.make_survey.__doc__)
    assert ("A function that gives the partition of each star of the catalogue. It takes the table of the stars, with the columns of the catalogue that it uses, "
            "and gives an integer for each row: the number of the partition of the star.") in doc
    assert "Without one, a star is in the partition of its parent particle, which the key" in doc
    assert "you supply a `partitioning_rule`" in paragraph("The workers")


def test_the_section_under_the_hood_calls_the_backend_a_backend_pipeline_and_never_a_program():
    """The word that the maintainer chose for the backend (the stars are made by a program of the backend, but it is a pipeline)."""
    under_the_hood = README[README.index("## What's under the hood"):README.index("## Citing")]
    assert not re.search(r"\bprograms?\b", under_the_hood, flags=re.IGNORECASE)
    assert "the C++ backend pipeline that makes the stars" in under_the_hood
    assert "The backend pipeline takes the particles of a simulated galaxy" in under_the_hood
    assert "prepares what the backend pipeline reads" in under_the_hood
    assert "**The intermediary files.** The backend pipeline writes one `.ebf` file" in under_the_hood
    assert "the stellar population synthesis (the backend pipeline) writes the stars of each generation" in under_the_hood


def test_the_hdf5_files_are_the_catalogue_and_the_other_files_of_the_pipeline_are_intermediary_ones_that_can_be_left_out_of_a_delivery():
    text = section()
    intro = text[text.index("A run gives back a catalogue"):text.index("![")]
    assert "one HDF5 file for each partition of the stars, and all of them together are the output, which `Output` opens as a single catalogue. They are the files to deliver." in intro
    assert "The other files of the pipeline are intermediary files, which it needs to work and which can be ignored when a catalogue is delivered" in intro
    assert "vaex.open_many(map(str,self._hdf5s.values())" in squeezed(code("_Output__reload_vaex"))             # (the catalogue is all the files together)
    files = paragraph("The intermediary files")
    assert "Besides them, the pipeline keeps the file `<survey>.<input>.state` in the same directory, the record of the last step that is done" in files
    assert '.with_suffix(".state")' in squeezed(inspect.getsource(Output._State.file_path.fget))
    assert "skip the work that the file says is done" in re.sub(r"\s+", " ", inspect.getdoc(Output._State.caching.fget))     # (a survey that is run again, with caching)
    assert "when it caches its results" in files
    # nothing of the catalogue is left in them: the HDF5 files hold the logs of the .ebf files, and the data of the parent particles
    whole = squeezed(inspect.getsource(Output))
    assert 'f5.attrs["Galaxia_ebf_output_logs"]=' in whole and "f5[PARENTPARTICLE_GROUP].create_dataset(" in whole
    assert "Neither the `.ebf` files nor this one is needed to use the catalogue: the HDF5 files hold the logs of the `.ebf` files, in an attribute, and the data of the parent particles, in a group." in files


def test_a_survey_without_a_star_has_one_file_for_the_partition_minus_one_with_no_row_and_it_warns_of_it():
    assert "in the single file of the partition -1" in paragraph("The partitions")
    assert squeezed("if not return_dict:\n            return_dict[-1] = {}") in squeezed(code("_Output__ebfs_partitions"))
    assert "its catalogue is empty" in code("post_process_output") and "UserWarning" in code("post_process_output")


def test_the_rows_of_a_file_are_the_stars_of_the_partition_from_the_files_that_have_some_those_of_one_generation_together():
    text = paragraph("The partitions")
    assert "those of one generation together, and the generation that comes first depends on the position of the partition" in text
    source = code("_singlethread_ebf_to_hdf5")
    assert "ebfs = [ebf_path for ebf_path in ebfs if ebf_path.name in part_lengths_in_ebfs]" in source
    assert "ebfs = ebfs[i_ebf:]+ebfs[:i_ebf]" in source and "i_ebf: int               = i % n_ebfs" in source
    assert "The catalogue that `Output` gives is all the files together." in text and "vaex.open_many(" in code("_Output__reload_vaex")


# -- what the backend pipeline writes -------------------------------------------------------------------------------------------------

def test_the_backend_pipeline_writes_the_stars_that_it_keeps_with_the_properties_that_the_subsection_says_and_appends_the_rest():
    stars, appended = backend_items()
    text = paragraph("The intermediary files")
    assert {"px", "py", "pz", "vx", "vy", "vz", "rad", "minit", "age", "feh", "parentid", "partitionid", "satid", "partid", "dmod", "dform"} <= set(stars)
    assert {"helium", "carbon", "nitrogen", "oxygen", "neon", "magnesium", "silicon", "sulphur", "calcium", "alpha"} <= set(stars)
    assert set(appended) == {"lum", "teff", "grav", "mact", "mtip"}
    assert "A star that the survey keeps (step 6) is written with its position, velocity and distance, its initial mass, age and metallicity" in text
    assert "the indices of its parent particle, of its partition and of the population of its parent" in text
    assert set(Output._export_keys) <= set(stars) | set(appended)


def test_the_backend_pipeline_reads_the_initial_mass_the_age_and_the_metallicity_back_and_appends_what_the_isochrones_give():
    source = squeezed(backend("Galaxia.cpp"))
    for read in ('ebf::EbfVector<float>age(filename,"/Age");', 'ebf::EbfVector<float>feh(filename,"/FeH");', 'ebf::EbfVector<float>smass(filename,"/Minit");'):
        assert read in source
    assert 'mags[k].Open(sout.str(),"/"+photosys+"_"+isofile_info.magnames[k],"w",4,"magnitude");' in source
    assert "Once the stars are made, the backend pipeline reads their initial mass, age and metallicity back, and appends what the isochrones give (step 5)" in paragraph("The intermediary files")


def test_the_backend_pipeline_appends_the_luminosity_the_temperature_the_gravity_the_present_mass_and_the_tip_once_and_the_magnitudes_of_each_system():
    """The properties that the first photometric system appends are skipped by the others, which append their magnitudes, and the description of their isochrones."""
    source = squeezed(backend("Galaxia.cpp"))
    assert 'if(ebf::ContainsKey(filename,"/teff",dinfo)==0){lum.SaveTo(filename,"a");teff.SaveTo(filename,"a");grav.SaveTo(filename,"a");}else{' in source
    assert 'if(ebf::ContainsKey(filename,"/mact",dinfo)==0){mact.SaveTo(filename,"a");mtip.SaveTo(filename,"a");}else{' in source
    assert "if(ebf::ContainsKey(filename,mags[0].getDataName(),dinfo)==0){for(size_t" in source
    assert 'if(ebf::ContainsKey(filename,"/"+photosys+"_isochrone_info",dinfo)==0)' in source
    assert "which the isochrone of the first photometric system gives, and its magnitudes, one for each band of each photometric system of the survey" in paragraph("The intermediary files")
    assert "The file also holds the log of the synthesis and, for each photometric system, the description of its isochrones." in paragraph("The intermediary files")
    assert "in the isochrone of the first photometric system (the other systems only add their magnitudes)" in README


def test_the_properties_from_the_isochrones_are_in_single_precision_the_indices_in_64_bits_and_the_other_columns_in_double_precision():
    stars, appended = backend_items()
    ebf_types = squeezed(backend("ebf.cpp"))
    assert 'case3:s="int64";' in ebf_types and 'case4:s="float32";' in ebf_types and 'case5:s="float64";' in ebf_types
    codes = {name: code_ for name, (code_, _) in {**stars, **appended}.items()}
    assert {name for name in codes if codes[name] == 3} == {"satid", "partid", "parentid", "partitionid", "fieldid"}
    assert {name for name in codes if codes[name] == 4} == {"lum", "teff", "grav", "mact", "mtip"}
    assert all(codes[name] == 5 for name in Output._export_keys if name not in ("satid", "partid", "parentid", "partitionid", "lum", "teff", "grav", "mact", "mtip"))
    assert 'mags[k].Open(sout.str(),"/"+photosys+"_"+isofile_info.magnames[k],"w",4,"magnitude")' in squeezed(backend("Galaxia.cpp"))
    assert "All the properties that come from the isochrones (`mact`, `mtip`, `grav`, `teff`, `lum` and the magnitudes) are in single precision, the indices are 64-bit integers and the other columns that the synthesis writes are in double precision." in paragraph("StarCatalog")


def test_the_mass_at_the_tip_of_the_red_giant_branch_is_the_one_that_the_table_says():
    source = squeezed(backend("Isochrone.cpp"))
    assert "mtip=m.front();for(unsignedinti=1;i<m.size();++i){if((Lum[i]<Lum[i-1])&&(Teff[i]>Teff[i-1])&&(m[i]>0.15)){mtip=m[i];break;}}" in source
    cell = table()["mtip"][0]
    assert "initial mass of its first row, above 0.15, whose luminosity is lower and whose temperature is higher than those of the row before" in cell
    assert "(the lowest mass of the isochrone if there is none)" in cell


# -- the columns of the catalogue --------------------------------------------------------------------------------------------

def test_the_columns_of_the_table_are_the_columns_of_a_catalogue():
    keys = set(table()) - {"<system>_<band>"}
    optional = {key for key, _ in Output._all_optional_properties}
    assert keys == set(Output._export_keys) | set(Output._postprocess_keys) | optional
    assert "<system>_<band>" in table() and "satid" in optional and "id" not in keys and "parentid" in keys and "partitionid" in keys
    assert len(Output._export_keys) == len(set(Output._export_keys))


def test_the_columns_that_come_from_python_are_those_that_the_post_processing_makes_and_the_distance_that_it_replaces():
    python = {key for key, (_, source) in table().items() if source == "the assembly"}
    assert python == set(Output._postprocess_keys) | {"rad"}
    assert {key for key, (_, source) in table().items() if source == "the isochrone"} == {"mact", "mtip", "grav", "teff", "lum", "<system>_<band>"}
    assert "flush_with_columns=self._gal+(self._rad,)" in code("_pp_convert_cartesian_to_galactic")
    assert "df[cls._rad]    = GC.spherical.distance.value" in code("_Output__pp_convert_cartesian_to_galactic")
    assert "which replaces the one of the synthesis" in table()["rad"][0]


def test_the_post_processing_is_made_in_three_steps_in_the_order_that_the_subsection_says_before_the_parents_are_written():
    source = squeezed(code("post_process_output"))
    steps = ['description="pp_cartesian_to_galactic"', 'description="pp_galactic_to_icrs"', 'description="pp_last_conversions"', 'description="export_parent_data"']
    assert [source.index(step) for step in steps] == sorted(source.index(step) for step in steps)
    text = paragraph("StarCatalog")
    assert "The sky coordinates are made in two other steps: the positions and velocities are converted to Galactic coordinates (`glon`, `glat`, `rad`, `mul`, `mub`, `vr`), and these to equatorial ones (`ra`, `dec`, `mura`, `mudec`)" in text
    assert code("_pp_convert_cartesian_to_galactic").count("flush_with_columns=self._gal+(self._rad,)") == 1
    assert "flush_with_columns=self._cel" in code("_pp_convert_galactic_to_icrs")


def test_the_positions_and_the_velocities_are_in_the_galactic_frame_of_astropy_and_the_longitude_is_in_minus_180_excluded_to_180():
    source = squeezed(code("_Output__pp_convert_cartesian_to_galactic"))
    assert "coordinates.Galactic(u=df[cls._pos[0]].to_numpy()*units.kpc,v=df[cls._pos[1]].to_numpy()*units.kpc,w=df[cls._pos[2]].to_numpy()*units.kpc," in source
    assert "U=df[cls._vel[0]].to_numpy()*units.km/units.s,V=df[cls._vel[1]].to_numpy()*units.km/units.s,W=df[cls._vel[2]].to_numpy()*units.km/units.s" in source
    assert "in the Cartesian Galactic frame of astropy: $x$ towards the Galactic center, $y$ towards the Galactic longitude of 90°, and $z$ towards the north Galactic pole" in paragraph("StarCatalog")
    shift = sys.modules[Output.__module__].shift_g_lon
    assert [float(shift(angle)) for angle in (0., 190., 180., -180., 360.)] == [0., -170., 180., 180., 0.]
    assert "from -180 (excluded) to 180" in table()["glon"][0]


def test_the_parallax_is_the_inverse_of_the_distance_in_kpc_and_the_proper_motions_have_the_cosine_of_the_latitude():
    assert "df[cls._pi]   = 1.0/df[cls._rad]  # parallax in mas (from distance in kpc)" in code("_Output__pp_last_conversions")
    assert "`pi` = 1 / `rad`, which is in milliarcseconds when the distance is in kpc" in paragraph("StarCatalog")
    assert "d_lon_coslat" in code("_Output__pp_convert_cartesian_to_galactic") and "pm_ra_cosdec" in code("_Output__pp_convert_galactic_to_icrs")
    assert "includes the cosine of the latitude" in table()["mul"][0] and "includes the cosine of the declination" in table()["mura"][0]
    assert "milliarcseconds per year" in table()["mul"][0] and "units.mas/units.yr" in code("_Output__pp_convert_galactic_to_icrs")
    assert "km/s" in table()["vr"][0] and "units.km/units.s" in code("_Output__pp_convert_cartesian_to_galactic")


def test_the_units_of_the_table_are_those_that_the_backend_pipeline_gives_its_items_and_that_the_descriptions_of_the_columns_give():
    stars, appended = backend_items()
    units = {**{name: unit for name, (_, unit) in stars.items()}, **{name: unit for name, (_, unit) in appended.items()}}
    rows = table()
    assert all(units[key] == "1000 parsec" for key in ("px", "py", "pz", "rad", "dform")) and "in kpc" in rows["px"][0] and "in kpc" in rows["rad"][0]
    assert all(units[key] == "1000 meter/second" for key in ("vx", "vy", "vz")) and "in km/s" in rows["vx"][0]
    assert units["age"] == "log year" and "decimal logarithm of the age, in years" in rows["age"][0]
    assert units["minit"] == units["mact"] == units["mtip"] == "solar_mass"
    assert all("in solar masses" in rows[key][0] for key in ("minit", "mact", "mtip"))
    assert units["grav"] == "log 0.01 meter/second/second" and "decimal logarithm of the surface gravity, in CGS units" in rows["grav"][0]
    for key, said in (("px", "kpc"), ("vx", "km/s"), ("rad", "kpc"), ("dmod", "magnitude"), ("minit", "solar masses"), ("mact", "solar masses"),
                      ("mtip", "solar masses"), ("grav", "CGS units"), ("feh", "dex"), ("age", "years"), ("teff", "Kelvin"), ("lum", "solar luminosities")):
        description = next(d for k, d in Output._export_properties if k == key or (isinstance(k, tuple) and key in k))
        assert said in description, (key, description)
    assert "in dex relative to solar" in rows["feh"][0] and "in dex" in rows["alpha"][0]
    assert "logarithmic" not in Output._temperature_prop[1] + Output._luminosity_prop[1]      # (the last conversions of Python make them K and solar luminosities)


def test_the_temperature_and_the_luminosity_are_logarithms_in_the_intermediary_files_and_the_last_conversions_turn_them_into_k_and_solar_luminosities():
    _, appended = backend_items()
    assert appended["teff"][1] == "log kelvin" and appended["lum"][1] == "log solar_luminosity"
    conversions = code("_Output__pp_last_conversions")
    assert "df[cls._teff] = 10**df[cls._teff]" in conversions and "df[cls._lum]  = 10**df[cls._lum]" in conversions
    assert "flush_with_columns=(self._teff, self._lum)" in code("_pp_last_conversions")
    assert table()["teff"][0] == "effective temperature, in K" and table()["lum"][0] == "luminosity, in solar luminosities"
    assert "The synthesis writes the temperature and the luminosity as decimal logarithms, and the last step of the post-processing of the assembly turns them into K and solar luminosities." in paragraph("StarCatalog")


def test_the_indices_and_the_flags_of_the_table_are_those_of_the_properties_of_the_package():
    rows = table()
    assert rows["partid"][0].startswith("0 for the star that is put at the position of its particle (step 4), and 1 for the others")
    assert "Flag = 1 if star not at center of its parent particle" == dict((k, d) for k, d in Output._export_properties)["partid"]
    assert Output._satindex == "satid" and "if the particles have the key `id`" in rows["satid"][0] and Input._populationindex_prop[0] == "id"
    assert rows["parentid"] == ("index of the parent particle", "the particle") and rows["partitionid"][1] == "the particle, or the rule"


def test_the_name_of_a_magnitude_is_the_system_and_the_band_in_lower_case_joined_by_an_underscore():
    system = PhotoSystem(types.SimpleNamespace(category="padova", name="GAIA__DR2", mag_names=["G", "Gbp", "Grp"], magnitude_system=None))
    assert system.to_export_keys == ["gaia__dr2_g", "gaia__dr2_gbp", "gaia__dr2_grp"] and system.key == "padova/GAIA__DR2"
    assert "(`gaia__dr2_g`)" in table()["<system>_<band>"][0] and "`padova/GAIA__DR2`" in paragraph("PhotoSystems")
    assert "both in lower case, joined by an underscore" in table()["<system>_<band>"][0]


# -- the legend of the photometric systems -----------------------------------------------------------------------------------

def test_the_legend_has_the_seven_datasets_that_the_subsection_names_in_the_order_that_the_code_writes_them():
    text = paragraph("PhotoSystems")
    names = [name for name, _ in Output._photosystem_legend_columns] + [name for name, _, _ in Output._photosystem_conversion_columns]
    assert len(names) == 7
    assert [text.index(f"`{name}`") for name in names] == sorted(text.index(f"`{name}`") for name in names)
    assert "seven datasets: `key`" in text and "`effective_wavelength` is the effective wavelength of the filter, in microns" in text
    assert "wavelength: units.Unit = units.micron" in (ROOT / "src" / "galaxia_ananke" / "_defaults.py").read_text(encoding="utf-8").replace("  ", " ")


def test_the_magnitude_systems_of_the_legend_are_vega_ab_or_st_and_the_text_none_when_the_isochrones_do_not_say_it():
    text = paragraph("PhotoSystems")
    assert "`Vega`, `AB` or `ST`, or the text `None` where the isochrones do not say it (an HDF5 string has no null)" in text
    assert [bytes(value) for value in Output._ascii_array([None, "Vega"])] == [b"None", b"Vega"] and Output._ascii_array(["a"]).dtype.kind == "S"
    assert "The strings are of fixed length and ASCII, and each dataset has a `description` attribute." in text
    assert all(isinstance(description, str) and description for _, description in Output._photosystem_legend_columns)
    assert all(description for _, description, _ in Output._photosystem_conversion_columns)


def test_the_offsets_are_nan_where_they_are_not_known_and_the_service_is_asked_once_for_the_survey():
    text = paragraph("PhotoSystems")
    assert "0 where it is in it already, and NaN where that is not known: the magnitude system is not said or is not Vega or AB, the service has no Vega zero point of the filter, or it could not be asked" in text
    for _, description, _ in Output._photosystem_conversion_columns[:2]:
        assert "zero where it is in it, NaN where it is not known (the magnitude system is not Vega or AB, or is not said, or the service has no Vega zero point of the filter, or could not be asked)" in description
    source = code("_make_photosystem_conversions", "_photosystem_conversions")
    assert "warn(f\"The SVO filter profile service could not be asked about" in source and "_make_photosystem_conversions(self.photosystems)" in source
    assert "which is asked once for the survey when the files are made, so that it needs the network: when it cannot be reached, a warning says so, and the values of the system are NaN" in text


def test_the_source_of_the_legend_says_what_the_subsection_says():
    keys = re.findall(r"'(service|url|astroquery_version|service_version)'", inspect.getsource(sys.modules[Output.__module__].SvoFpsDriver.service_source))
    assert keys == ["service", "url", "astroquery_version", "service_version"]
    assert "'date_utc'" in code("_make_photosystem_conversions") and "'unavailable_for'" in code("_make_photosystem_conversions")
    assert "'service_version': None" in inspect.getsource(sys.modules[Output.__module__].SvoFpsDriver.service_source)
    assert "the service, its address, the version of astroquery that asked it, the version of the service (null, as the service does not tell it), the date (in UTC) and the photometric systems that it could not be asked about" in paragraph("Partitioning and the attributes")
    assert "datetime.timezone.utc" in code("_make_photosystem_conversions")


# -- the group of the parent particles, the partitions and the attributes --------------------------------------------------------

def test_the_group_of_the_parent_particles_has_what_the_subsection_says_in_the_order_of_the_particles_of_the_input():
    text = paragraph("ParentParticles")
    assert Input._required_keys_in_particles == {"pos3", "vel3", "massinit", "age", "feh"}
    assert "(`pos3`, `vel3`, `massinit`, `age` and `feh`)" in text and Input._kernels == "h_cubic" and "`h_cubic` multiplied by the scaling factor of the input" in text
    assert "self.k_factor * self.kernels" in source_of(Input.__dict__["_Input__actual_kernels"])
    source = code("_parent_stats_per_partitionid", "_Output__export_parent_particles_data")
    for name in ("star_count", "parent_partition_count", "parent_star_count", "_sum"):
        assert name in source
    for name in ("parentid", "star_count", "minit_sum", "parent_partition_count", "parent_star_count", "parent_minit_sum"):
        assert f"`{name}`" in text
    assert "np.isin(self.survey.input.particle_parentids, parent_stats.index)" in source and "parent_stats.loc[particles_parentids]" in source
    assert "in the order of the particles of the input" in text and "that have at least one star in the partition" in text


def test_the_group_of_the_partitions_has_one_dataset_that_lists_all_of_them():
    text = paragraph("Partitioning and the attributes")
    assert "has one dataset, `partition_id`, which lists the numbers of all the partitions of the catalogue" in text
    source = code("_singlethread_ebf_to_hdf5")
    assert "name='partition_id'" in source and "data=partition_ids" in source and "partition_ids: List[int] = list(self._hdf5s.keys())" in code("_ebf_to_hdf5")


def test_the_attributes_that_the_subsection_names_are_those_that_the_code_writes_and_say_what_the_subsection_says():
    text = paragraph("Partitioning and the attributes")
    for attribute in (_constants.METADATA_HEADER_KEY, "Cat_partition_id", "All_partition_ids", _constants.PHOTOSYSTEM_LEGEND_KEY,
                      _constants.PHOTOSYSTEM_LEGEND_SOURCE_KEY, "Galaxia_ebf_output_logs", _constants.PARAMETER_METADATA_PREFIX,
                      _constants.INPUT_METADATA_PREFIX, _constants.SURVEY_METADATA_PREFIX):
        assert f"`{attribute}`" in text, attribute
    written = code("_singlethread_ebf_to_hdf5", "_write_photosystem_legend")
    assert 'f"Stored under dataset {PARTITIONING_GROUP}/partition_id"' in written and "(`Stored under dataset Partitioning/partition_id`)" in text
    assert 'f"Stored under group {PHOTOSYSTEM_GROUP}"' in written and "(`Stored under group PhotoSystems`)" in text
    assert "File generated by Python module" in written and "names the version of this package that made the file" in text
    assert "for k, v in metadata.items():" in written and "f5.attrs[k] = v" in written


def test_the_metadata_of_the_input_and_of_the_survey_are_those_that_the_subsection_says():
    marked = lambda cls: sorted(name for name, value in cls.__dict__.items() if isinstance(value, property) and getattr(value.fget, METADATA_MARK, False))
    assert marked(Input) == ["hash", "name", "ngb"] and marked(Survey) == ["hash", "sampling_factor", "surveyname"]
    text = paragraph("Partitioning and the attributes")
    assert "`Input_` (the name and the hash of the input, and the number of neighbours `ngb` of its kernels when it says it)" in text
    assert "`Survey_` (its name, its hash and its sampling factor)" in text
    assert "such as `rand_seed` and the limits of the CMD box" in text
    assert {"rand_seed", "app_mag_lim_lo", "abs_mag_lim_hi", "color_lim_lo"} <= set(_constants_parameters())
    assert "**{f\"{PARAMETER_METADATA_PREFIX}{k}\": v for k, v in self.parameters.items()}" in code("all_metadata")


def _constants_parameters():
    from ..galaxia_ananke._defaults import DEFAULTS_FOR_PARFILE
    return DEFAULTS_FOR_PARFILE


def test_the_logs_are_in_the_compact_form_that_the_subsection_describes_and_one_of_them_is_rebuilt_from_it():
    logs = [{"seed": "1", "fSample": "0.5", "log_footer": "a"}, {"seed": "2", "fSample": "0.5", "log_footer": "b"}, {"seed": "1", "fSample": "0.5", "log_footer": "a"}]
    compact = create_compact_metadata(logs, metadata_name="Galaxia_ebf_output_logs")
    assert set(compact) == {"metadata_name", "schema_version", "common_values", "varying_keys", "metadata_count", "variations"}
    assert compact["common_values"] == {"fSample": "0.5"} and sorted(compact["varying_keys"]) == ["log_footer", "seed"] and compact["metadata_count"] == 3
    for i, log in enumerate(logs):
        assert {**compact["common_values"], **compact["variations"][i]} == log == reconstruct_log(compact, i)
    text = paragraph("Partitioning and the attributes")
    for name in ("common_values", "varying_keys", "variations", "metadata_count"):
        assert f"`{name}`" in text
    assert "the log of the file number $i$ is `common_values` updated with `variations[i]`" in text
    assert "one for each file that has stars in the partition" in text and 'metadata_name = "Galaxia_ebf_output_logs"' in code("_singlethread_ebf_to_hdf5")


def test_each_log_has_the_text_before_and_after_its_parameters_its_parameters_and_the_descriptions_of_the_isochrones():
    source = code("_Output__parse_galaxia_ebf_log")
    assert '{"log_header": log_header, **log_dict, "log_footer": log_footer, **isochrone_info}' in source
    assert 'isochrone_info[f"isochrone_info_{name}"]' in source and 'item = f"/{name.lower()}_isochrone_info"' in source
    assert '"/"+photosys+"_isochrone_info"' in squeezed(backend("Galaxia.cpp"))
    text = paragraph("Partitioning and the attributes")
    assert "(`log_header` and `log_footer`)" in text and "an item `isochrone_info_` followed by the name of the system" in text
    assert "the raw descriptor of its isochrones, with their magnitude system, and the raw header of their files" in text


# -- the workers: how the synthesis and the assembly share their work ---------------------------------------------------------------

def test_the_paragraph_of_the_workers_names_parameters_that_exist_with_the_defaults_that_it_says():
    text = paragraph("The workers")
    survey = inspect.signature(Survey.make_survey).parameters
    assert survey["max_pp_workers"].default == 1 and survey["pp_auto_flush"].default is True and "(1 by default)" in text
    assert "`pp_auto_flush` true, which is the default" in text
    assert {"n_gens", "sampling_factor", "max_gen_workers", "partitioning_rule"} <= set(
        inspect.signature(Survey._vanilla_survey).parameters) | set(survey)
    assert inspect.signature(Output.apply_post_process_pipeline_and_flush).parameters["consolidate_partitions_per_process"].default is False
    for name in ("n_gens", "sampling_factor", "max_gen_workers", "max_pp_workers", "pp_auto_flush", "partitioning_rule",
                 "apply_post_process_pipeline_and_flush", "consolidate_partitions_per_process"):
        assert f"`{name}`" in text or f"`{name}=True`" in text, name


def test_the_workers_paragraph_says_what_the_synthesis_does_for_the_generations_as_the_code_does():
    text = paragraph("The workers")
    survey_code = squeezed(inspect.getsource(Survey._vanilla_survey))
    assert "isinstance(n_gens,int)" in survey_code and "n_gens=range(n_gens)" in survey_code          # (a number, or the numbers of the generations)
    assert "a number, or the numbers of the generations" in text
    assert Survey._fsample_of_one_generation(1.0, range(4)) == 0.25 and "one over the number of generations" in text
    assert "warn('Thekeywordargumentmax_gen_workersiscurrentlynotimplemented.'" in survey_code
    assert "does not limit them yet (it is not implemented, and `make_survey` warns when it is given)" in text
    assert "forphotosysteminself.photosystems[1:]" in survey_code and "forfilenameinself.__ebf_output_files_glob]" in squeezed(
        inspect.getsource(Survey._append_survey))
    assert text.startswith("**The workers.** The stellar population synthesis and the catalogue assembly do not share their work in the same way. "
                           "The synthesis is run once for each generation") and " The assembly shares its work among a pool of `max_pp_workers` processes" in text
    assert "Each photometric system after the first one" in text and "one command for each file, all started at once too" in text


def test_the_workers_paragraph_lists_the_tasks_of_python_in_the_order_that_the_code_runs_them():
    text = paragraph("The workers")
    assert text.index("`partitioning_rule`") < text.index("one task for each partition, which writes") < text.index("three post-processing pipelines") < text.index("parent particles")
    reading = running("read_galaxia_output")
    assert reading.index("redefine_partitions_in_ebfs") < reading.index("convert_ebf_to_hdf5")
    assert "ifpartitioning_ruleisnotNone:" in running("_redefine_partitions_in_ebfs")
    assert "forebf_fileinebfs" in running("_redefine_partitions_in_ebfs") and "enumerate(common_entries(self._hdf5s" in running("_ebf_to_hdf5")
    assert "np.argsort(new_partition_id)" in running("_singlethread_redefine_partitions")
    post = running("post_process_output")
    assert post.index("pp_cartesian_to_galactic") < post.index("pp_galactic_to_icrs") < post.index("pp_last_conversions") < post.index("export_parent_data")
    assert "(to Galactic coordinates, to equatorial ones, and the last conversions: the parallax, the temperature and the luminosity), with one task for each partition." in text
    assert "forvaex_df_or_hdf5_or_listinvaex_df_or_hdf5_or_list_s.values()" in running("apply_post_process_pipeline_and_flush")        # (the dictionary is by partition)
    assert "the parallax, the temperature and the luminosity" in re.sub(r"\s+", " ", inspect.getdoc(Output.__dict__["_pp_last_conversions"]))
    assert "i_ebf:int=i%n_ebfs" in running("_singlethread_ebf_to_hdf5") and "taking those files in turn, starting with another one for each partition" in text


def test_the_workers_paragraph_says_what_pp_auto_flush_changes_as_the_code_does():
    text = paragraph("The workers")
    applied = running("apply_post_process_pipeline_and_flush")
    processes, threads = applied.split("else:with")
    assert "pathos.pools.ProcessPool(self._max_pp_workers)" in processes and "ThreadPoolExecutor(max_workers=self._max_pp_workers)" in threads
    assert "max_thread_workers=int(np.ceil((os.cpu_count()or1)/self._max_pp_workers))" in processes
    assert "the number of cores divided by `max_pp_workers`, rounded up" in text
    assert "ifnot(hold_flush)andnot(self._pp_auto_flush):self.flush_extra_columns_to_hdf5(" in threads
    assert "written in the files after each pipeline" in text and "hold_flush" not in running("post_process_output")
    exported = running("_Output__export_parent_particles_data")
    assert "Pool" not in exported and "Executor" not in exported and "by the main process, one partition after the other" in text


def test_the_workers_paragraph_says_what_a_pipeline_of_your_own_and_the_notes_of_make_survey_say():
    text = paragraph("The workers")
    doc = re.sub(r"\s+", " ", Survey.make_survey.__doc__)
    consolidate = re.sub(r"\s+", " ", inspect.getdoc(Output.apply_post_process_pipeline_and_flush))
    assert "give each worker a group of partitions, of about the same total number of stars, instead of a task for each partition" in consolidate
    assert "This is for catalogues of many partitions" in consolidate
    assert "each worker gets instead a group of partitions that has about as many stars as the other groups, which suits a catalogue of many partitions" in text
    assert "stay alive and idle after ``make_survey`` returns" in doc
    assert "ask for the same ``max_pp_workers`` in all the surveys" in doc
    assert "guard its entry point with ``if __name__ == '__main__':`` whenever the workers are not started by ``fork``, as on macOS" in doc
    assert "the same number for all the surveys, and the guard `if __name__ == '__main__':` of the script when the workers are not forked, as on macOS" in text
