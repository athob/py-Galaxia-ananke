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
Tests of what the README says of the stellar population synthesis (the section "Stellar Population Synthesis" of "What's under the
hood"): each statement that the Python package can check is checked against the package, and the others are pinned as the README says
them. Nothing here reads the C++ sources or the data of the backend (the submodule): what a backend does is its own business, and a
sentence of the README about it is not tested. When a statement stops being true, the test of it fails and either the README or the
code has to change.
"""
import importlib.util
import pathlib
import re

import numpy as np
import pytest

from ..galaxia_ananke import Output, Survey
from ..galaxia_ananke._defaults import DEFAULTS_FOR_PARFILE
from ..galaxia_ananke._templates import FTTAGS

ROOT = pathlib.Path(__file__).resolve().parents[2]


def section():
    """The text of the section of the README about the synthesis, up to the next subsection ("Output catalogue") or the next section of the level above (its three subsections included)."""
    text = (ROOT / "README.md").read_text(encoding="utf-8")
    start = text.index("### Stellar Population Synthesis")
    rest = text[start:].split("\n", 1)[1]
    end = re.search(r"^#{1,2} |^### Output catalogue$", rest, flags=re.MULTILINE)       # (the next subsection, "Output catalogue", has its own tests)
    return text[start:start + len(text[start:]) - len(rest) + (end.start() if end else len(rest))]


def step(number):
    """The text of one numbered step of the section."""
    text = section()
    match = re.search(rf"^\*\*{number}\. .*?(?=^\*\*\d\. |^#{{3}} |\Z)", text, flags=re.MULTILINE | re.DOTALL)
    return match.group(0)


def generator():
    spec = importlib.util.spec_from_file_location("make_sps_figures_of_the_readme_tests", ROOT / "docs" / "make_sps_figures.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


# -- the section, its figures and the names that it uses -----------------------------------------------------------------------

def test_the_section_is_under_the_anchor_that_py_ananke_links_to():
    text = (ROOT / "README.md").read_text(encoding="utf-8")
    assert "\n## What's under the hood\n" in text and text.index("\n## What's under the hood\n") < text.index("### Stellar Population Synthesis")
    assert text.index("### Stellar Population Synthesis") < text.index("\n## Citing")


def test_the_figures_of_the_section_are_those_of_the_repository_by_their_path_in_it():
    figures = re.findall(r"!\[[^\]]+\]\((docs/source/_static/(sps_\w+\.svg))\)", section())
    assert [name for _, name in figures] == ["sps_steps.svg", "sps_samplers.svg", "sps_isochrone.svg"]
    assert all((ROOT / "docs" / "source" / "_static" / name).is_file() for _, name in figures)


def test_the_section_has_the_six_steps_of_the_figure_in_its_order():
    titles = re.findall(r"^\*\*(\d\. .+?)\.\*\*", section(), flags=re.MULTILINE)
    assert titles == ["1. Pre-synthesis CMD filter", "2. Population size", "3. Mass sampling", "4. Phase-space sampling",
                      "5. Isochrone interpolation", "6. Post-synthesis CMD filter"]
    figure = (ROOT / "docs" / "source" / "_static" / "sps_steps.svg").read_text(encoding="utf-8")
    assert titles == re.findall(r"\d\. [A-Z][A-Za-z -]+(?=</text>)", figure) == [title for title, _ in generator().STEPS]
    # (the steps of the first sampler are the first three, and the section says so under the heading of the sampler)
    headings = re.findall(r"^### (.+)$", section(), flags=re.MULTILINE)
    assert headings == ["Stellar Population Synthesis", "The initial mass sampler", "The phase-space sampler", "The isochrone and the limits"]
    text = section()
    assert text.index("### The initial mass sampler") < text.index(f"**{titles[0]}.**") < text.index(f"**{titles[2]}.**") < text.index("### The phase-space sampler")
    assert text.index("### The phase-space sampler") < text.index(f"**{titles[3]}.**") < text.index("### The isochrone and the limits")
    assert text.index("### The isochrone and the limits") < text.index(f"**{titles[4]}.**") < text.index(f"**{titles[5]}.**")


def test_the_parameters_that_the_section_names_are_those_of_the_package():
    text = section()
    parameters = set(re.findall(r"`((?:app_mag|abs_mag|color)_lim_(?:lo|hi)|r_min|r_max|rand_seed|photo_error|[rv]Sun\d)`", text))
    assert {"app_mag_lim_lo", "app_mag_lim_hi", "abs_mag_lim_lo", "abs_mag_lim_hi", "color_lim_lo", "color_lim_hi", "r_min", "r_max",
            "rand_seed", "photo_error", "rSun0", "vSun2"} <= parameters
    assert parameters <= set(DEFAULTS_FOR_PARFILE)
    for keyword in ("sampling_factor", "photo_sys", "cmd_magnames"):
        assert keyword in text
    assert "sampling_factor" in Survey._vanilla_survey.__code__.co_varnames and "photo_sys" in Survey.__init__.__code__.co_varnames
    for key in ("dmod", "rad", "partid"):
        assert f"`{key}`" in text
    assert (Output._dmod, Output._rad, Output._partid) == ("dmod", "rad", "partid")
    assert "as `dmod`, with `rad` the distance" in step(5) and "`partid` of the output is 0" in step(4)


def test_the_defaults_that_the_section_gives_are_those_of_the_package():
    text = step(6)
    assert (DEFAULTS_FOR_PARFILE[FTTAGS.r_min], DEFAULTS_FOR_PARFILE[FTTAGS.r_max]) == (0, 500) and "from 0 to 500 kpc" in text
    assert DEFAULTS_FOR_PARFILE[FTTAGS.abs_mag_lim_hi] == 20 and "at most 20" in text
    assert DEFAULTS_FOR_PARFILE[FTTAGS.app_mag_lim_lo] <= -1000 and DEFAULTS_FOR_PARFILE[FTTAGS.app_mag_lim_hi] >= 1000
    assert DEFAULTS_FOR_PARFILE[FTTAGS.color_lim_lo] <= -1000 and DEFAULTS_FOR_PARFILE[FTTAGS.color_lim_hi] >= 1000
    assert DEFAULTS_FOR_PARFILE[FTTAGS.photo_error] == 0 and "`photo_error` is left at 0" in step(5)


def test_the_sampling_factor_is_divided_among_the_generations_so_that_the_numbers_of_stars_add_up():
    assert Survey._fsample_of_one_generation(6.0, (0, 1, 2)) == 2.0 and Survey._fsample_of_one_generation(6.0, (0,)) == 6.0
    for n in (0.2, 0.3, 0.49, 0.5, 0.74, 1.3, 2.6):
        for generations in (1, 2, 3, 5):
            shares = [round((g + 1) * n) - round(g * n) for g in range(generations)]
            assert sum(shares) == round(generations * n) and min(shares) >= 0, (n, generations)       # (the formula of the README)
    assert "$\\mathrm{round}((g+1)N) - \\mathrm{round}(gN)$" in step(2)


def test_the_numbers_of_the_toy_particle_of_the_caption_are_those_of_the_figure_script():
    caption = re.search(r"\*The two samplers, with a toy particle.*?\*\n", section(), flags=re.DOTALL).group(0)
    synthesis = generator().synthesis()
    window = synthesis.window
    assert f"$f$ = {synthesis.fraction:.2f}" in caption and f"about {round(synthesis.stars, -2):,.0f} stars" in caption
    assert "$10^4$ solar masses" in caption and f"here {window.low:.2f} and {window.high:.2f} solar masses" in caption
    assert generator().PARTICLE_MASS == 1e4 and generator().CLOSEST_DISTANCE == 1.0 and "at a distance of 1 kpc" in caption
    assert "with kernels of 6 dimensions (`hdim` 6)" in caption                 # (the figure draws the radial profile of 6 dimensions)
    isochrone = re.search(r"\*An isochrone and the CMD box.*?\*\n", section(), flags=re.DOTALL).group(0)
    assert "docs/data/isochrone_gaia_dr2.dat" in isochrone and (ROOT / "docs" / "data" / "isochrone_gaia_dr2.dat").is_file()
    assert "plus 0.6 magnitude" in isochrone and generator().FAINT_MARGIN == 0.6
    assert f"{synthesis.mean:.2f} solar masses" in step(2)


def test_the_initial_mass_function_of_the_section_is_that_of_the_script():
    text = step(3)
    rows = re.findall(r"^\s*(?:([\d.]+)\\, )?m\^\{(-[\d.]+)\}\s+& ([\d.]+) (?:\\le|<) m (?:<|\\le) ([\d.]+)", text, flags=re.MULTILINE)
    pieces = generator().IMF_PIECES
    assert len(rows) == len(pieces) == 3
    edges = [float(low) for _, _, low, _ in rows] + [float(rows[-1][3])]
    assert edges == [0.01, pieces[0][2], pieces[1][2], 120.0] and edges[3] == generator().IMF_RANGE[1] and edges[0] == generator().IMF_RANGE[0]
    assert [float(high) for _, _, _, high in rows[:2]] == [pieces[0][2], pieces[1][2]]
    for (coefficient, exponent, _, _), (c_script, p_script, _) in zip(rows, pieces):
        assert float(coefficient or 1) == c_script and float(exponent) == p_script
    assert "10,000 points" in text and generator().IMF_POINTS == 10000
    assert "between 0.01 and 120 solar masses" in text


# -- what the section says of the synthesis -----------------------------------------------------------------------------------

def test_the_readme_says_what_a_particle_outside_of_the_grid_of_the_isochrones_gets_and_gives_the_grid_of_gaia_dr2():
    # (the README only: what the backend does is not tested here)
    text = " ".join(step(1).split())
    assert "nothing is interpolated between two of them" in text
    assert ("A particle whose age or `feh` is outside of the grid takes the isochrone at its edge, with no warning: the grid of Gaia DR2 goes "
            "from 4 Myr to 13.2 Gyr in age and from -2.18 to 0.30 in `feh`.") in text


def test_the_section_gives_the_closest_distance_of_the_kernel_and_the_margin_of_the_faint_limit_and_not_a_reason_for_it():
    assert "not less than 10 pc" in step(1) and "0.6 magnitude is added" in step(1)
    # (the section does not say why the margin is there: it says what it does, which is that the range of masses is the wider one)
    assert "color" not in step(1)[step(1).index("0.6 magnitude"):step(1).index("0.6 magnitude") + 300]


def test_the_section_says_that_the_radius_of_the_offset_is_drawn_from_the_density_of_the_dimensions_of_the_kernel():
    """The radius is drawn from x^(d-1) (1 - x^2) with d the dimensions of the kernel (``hdim``): x^2 (1 - x^2) for 3 and
    x^5 (1 - x^2) for 6."""
    text = step(4)
    assert "$x^{d-1} (1 - x^2)$, where $d$ is `hdim`" in text and "$x^5 (1 - x^2)$ with 6 dimensions" in text and "$x^2 (1 - x^2)$ with 3" in text
    assert "isotropic and independent of the radius" in text and "$x^{d-1}\\, \\mathrm{d}x$" in text
    assert "whatever `hdim` is" not in text and "are not distributed" not in text


def test_the_distances_of_the_kernels_of_3_and_6_dimensions_are_those_of_the_epanechnikov_kernel():
    """A direction that is isotropic in d dimensions and a distance drawn from x^(d-1) (1 - x^2) make a point whose density is
    proportional to 1 - r^2 in the ball: the mean distance is the one of that density, 5/8 in 3 dimensions and 24 (1/7 - 1/9) in 6."""
    generator = np.random.default_rng(5)
    for dimensions, expected in ((3, 5 / 8), (6, 24 * (1 / 7 - 1 / 9))):
        # the integrals of x^k (1 - x^2) from 0 to 1 are 1 / (k + 1) - 1 / (k + 3)
        mean = (1 / (dimensions + 1) - 1 / (dimensions + 3)) / (1 / dimensions - 1 / (dimensions + 2))
        assert mean == pytest.approx(expected, rel=1e-12)
        # (points of the kernel by rejection from the ball, with the density 1 - r^2)
        points = generator.uniform(-1, 1, size=(400000, dimensions))
        radius = np.linalg.norm(points, axis=1)
        kept = radius[(radius <= 1) & (generator.uniform(size=len(radius)) < 1 - radius ** 2)]
        assert kept.mean() == pytest.approx(expected, abs=3e-3)


def test_the_section_does_not_name_the_alpha_abundance_or_call_a_phase_space_position_a_place():
    text = section()
    assert "alpha" not in text.lower()
    assert not re.search(r"\bplaces?\b", text), re.findall(r".{30}\bplaces?\b.{30}", text)
    assert "abundances of the particle" in step(4)


def test_the_citations_of_the_section_link_to_scix():
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    text = readme[readme.index("## What's under the hood"):readme.index("## Citing")]       # (its introduction and its subsections)
    assert "[Kroupa](https://scixplorer.org/abs/2001MNRAS.322..231K)" in text
    assert "([Sharma et al. 2011](https://scixplorer.org/abs/2011ApJ...730....3S))" in text
    assert "doi.org" not in text and "adsabs" not in text


def test_the_section_says_that_the_other_geometries_are_not_implemented_yet():
    assert "other geometries are not implemented yet" in step(6) and "other geometries are not implemented yet" in step(1)


def test_the_section_says_that_the_magnitudes_are_interpolated_in_flux():
    assert "in flux, and not in magnitude" in step(5)


def test_the_first_photometric_system_makes_the_survey_and_the_others_are_appended_after_it():
    assert "for photosystem in self.photosystems[1:]" in (ROOT / "src" / "galaxia_ananke" / "Survey.py").read_text(encoding="utf-8")


def test_the_default_seed_is_that_of_the_package():
    assert DEFAULTS_FOR_PARFILE[FTTAGS.rand_seed] == 17052


def test_the_box_of_the_survey_is_the_one_that_gives_the_faint_limit_before_the_synthesis_and_the_cuts_after_it():
    """The section says that one box serves twice: the limits that step 1 reads (the faint ones, in absolute and in apparent
    magnitude) are among the six that step 6 applies."""
    box = re.search(r"\*\*The CMD box\.\*\*.*?(?=^!\[)", section(), flags=re.MULTILINE | re.DOTALL).group(0)
    for parameter in ("app_mag_lim_lo", "app_mag_lim_hi", "color_lim_lo", "color_lim_hi", "abs_mag_lim_lo", "abs_mag_lim_hi", "cmd_magnames"):
        assert f"`{parameter}`" in box
        assert parameter in DEFAULTS_FOR_PARFILE or parameter == "cmd_magnames"       # (the last is a keyword of the survey)
    assert "twice" in box and "step 1" in box and "step 6" in box
    assert "`abs_mag_lim_hi`" in step(1) and "`app_mag_lim_hi`" in step(1)
    assert all(f"`{parameter}`" in step(6) for parameter in ("app_mag_lim_lo", "app_mag_lim_hi", "color_lim_lo", "color_lim_hi", "abs_mag_lim_lo", "abs_mag_lim_hi"))


def test_the_captions_say_the_colors_of_the_steps_and_the_isochrone_that_the_figures_have():
    steps = re.search(r"\*What Galaxia does with a star particle.*?\*\n", section(), flags=re.DOTALL).group(0)
    kinds = generator().KINDS
    assert kinds == ["amber", "pink", "purple", "purple", "teal", "amber"]
    assert "filters (steps 1 and 6) are amber" in steps and "population size (2) is pink" in steps
    assert "samplers (3 and 4) are purple" in steps and "interpolation (5) is teal" in steps
    isochrone = re.search(r"\*An isochrone and the CMD box.*?\*\n", section(), flags=re.DOTALL).group(0)
    assert f"Z = {generator().load_isochrone(generator().EXCERPT_FILE).metallicity}" in isochrone and "4 Gyr" in isochrone
    assert "`Galaxia-ananke` submodule" in isochrone and "otherwise from the excerpt of the same rows that the repository keeps, `docs/data/isochrone_gaia_dr2.dat`" in isochrone
    assert generator().LIBRARY_FILE.relative_to(ROOT).parts[0] == "Galaxia-ananke"           # (the path of the script, not what is in the backend)
