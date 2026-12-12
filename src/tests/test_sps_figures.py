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
Tests of the figures of the stellar population synthesis of the documentation (docs/source/_static/sps_*.svg): the steps that
Galaxia makes of a star particle, its two samplers (of the masses, and of the phase-space positions), and an isochrone with the CMD box. The
script docs/make_sps_figures.py draws them again, and they have to be what is in the repository, and to show what the script has
made them of: its ports of the samplers and of the isochrone of the backend are read again from the source of the backend (the
submodule, which the tests that read it skip when it is not checked out), the excerpt of an isochrone that it draws is checked
against the file of the library, and its numbers are those that the formulas give. When a change of the script makes these tests
fail, the script has to be run again.
"""
import importlib.util
import inspect
import pathlib
import re
import xml.etree.ElementTree

import numpy as np
import pytest

from ..galaxia_ananke import Input, Survey

ROOT = pathlib.Path(__file__).resolve().parents[2]
STATIC = ROOT / "docs" / "source" / "_static"
BACKEND = ROOT / "Galaxia-ananke" / "src"
LIBRARY = ROOT / "Galaxia-ananke" / "GalaxiaData" / "Isochrones" / "padova" / "GAIA__DR2"
NUMBER = r"-?\d+(?:\.\d+)?"


def load_generator():
    path = ROOT / "docs" / "make_sps_figures.py"
    spec = importlib.util.spec_from_file_location("make_sps_figures_of_the_tests", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


GENERATOR = load_generator()
GENERATED = GENERATOR.figures()


def committed(name):
    return (STATIC / name).read_text(encoding="utf-8")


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
    return re.sub(r"\s+", "", text)


def sentences(svg):
    return ["".join(text.itertext()) for text in xml.etree.ElementTree.fromstring(svg).iter() if text.tag.endswith("}text")]


def test_the_figures_that_the_script_draws_are_the_figures_of_the_documentation():
    assert sorted(GENERATED) == sorted(path.name for path in STATIC.glob("sps_*.svg")) == ["sps_isochrone.svg", "sps_samplers.svg", "sps_steps.svg"]


@pytest.mark.parametrize("name", sorted(GENERATED))
def test_a_figure_of_the_repository_is_what_the_script_draws(name):
    drawn = GENERATED[name]
    again = f"{name} has to be drawn again: python docs/make_sps_figures.py"
    assert re.sub(NUMBER, "#", committed(name)) == re.sub(NUMBER, "#", drawn), again
    differences = [abs(float(a) - float(b)) for a, b in zip(re.findall(NUMBER, committed(name)), re.findall(NUMBER, drawn))]
    assert max(differences) < 0.11, again


@pytest.mark.parametrize("name", sorted(GENERATED))
def test_a_figure_is_well_formed_and_says_what_it_shows(name):
    root = xml.etree.ElementTree.fromstring(committed(name))
    assert root.tag.endswith("svg") and root.get("role") == "img" and root.get("aria-labelledby") == "title desc"
    assert root.get("width") is None and root.get("height") is None          # (it takes the width of what it is shown in)
    ids = {element.get("id"): "".join(element.itertext()) for element in root.iter() if element.get("id")}
    assert len(ids["title"]) > 20 and len(ids["desc"]) > 100
    assert "$" not in committed(name)


# The figures are 680 wide and a ratio of that high, which the README shows at the width of the page: not so tall that one of them
# takes the screen (the heights that they had before they were made 30 % lower were 554, 510 and 610).
HEIGHTS = {"sps_steps.svg": 410, "sps_samplers.svg": 370, "sps_isochrone.svg": 430}


@pytest.mark.parametrize("name", sorted(HEIGHTS))
def test_a_figure_is_680_wide_and_not_taller_than_70_to_75_percent_of_what_it_was(name):
    _, _, width, height = (float(value) for value in xml.etree.ElementTree.fromstring(committed(name)).get("viewBox").split())
    assert width == 680
    assert 0.65 * HEIGHTS[name] < height <= HEIGHTS[name]


# -- the initial mass function and the samplers, as the backend has them ---------------------------------------------------

def test_the_initial_mass_function_of_the_script_is_the_one_of_the_backend():
    source = backend("Galaxia.cpp")
    function = source[source.index("double Kroupa_imf(double m)"):]
    function = function[:function.index("\n}\n")]
    assert re.findall(r"if\s*\(m\s*>\s*([\d.]+)\)", function) == ["0.5"] and re.findall(r"else if\s*\(\s*m\s*<\s*([\d.]+)\)", function) == ["0.08"]
    returns = re.findall(r"return\s+(?:([\d.]+)\*)?pow\(m,\s*(-[\d.]+)\);", function)
    # the order of the file is the one of the branches: above 0.5, under 0.08, and the middle
    by_piece = {"above": returns[0], "under": returns[1], "middle": returns[2]}
    (a, p, first), (b, q, second), (c, r, _) = GENERATOR.IMF_PIECES
    assert (first, second) == (0.08, 0.5)
    assert (float(by_piece["above"][0]), float(by_piece["above"][1])) == (c, r)
    assert (float(by_piece["under"][0] or 1), float(by_piece["under"][1])) == (a, p)
    assert (float(by_piece["middle"][0]), float(by_piece["middle"][1])) == (b, q)


def test_the_samplers_of_the_script_are_the_ones_that_the_backend_makes():
    declaration = re.search(r"Sampler imf\(\s*(\d+),\s*([\d.]+),\s*([\d.]+),\s*Kroupa_imf,\s*(\d+)\s*\);", backend("Galaxia.cpp"))
    assert declaration, "the sampler of the masses is not declared as the script expects"
    points, low, high, spacing = declaration.groups()
    assert (int(points), (float(low), float(high))) == (GENERATOR.IMF_POINTS, GENERATOR.IMF_RANGE)
    assert spacing == "1"                                        # (the points are spaced in the logarithm, which 0 does not do)
    kernel = re.search(r"Sampler kerSampler\(\s*(\d+),\s*([\d.]+),\s*([\d.]+),\s*\(hdim==3\)\?kernel_func_3d:kernel_func_6d,\s*(\d+)\s*\);", backend("Satellite.cpp"))
    assert kernel, "the sampler of the radius is not declared as the script expects"
    assert (int(kernel.group(1)), (float(kernel.group(2)), float(kernel.group(3)))) == (GENERATOR.KERNEL_POINTS, GENERATOR.KERNEL_RANGE)
    assert kernel.group(4) == "0"                                # (the points are spaced linearly)
    assert re.search(r"double kernel_func_6d\(double x\)\s*\{\s*double x2=x\*x;\s*return \(1-x2\)\*x2\*x2\*x;\s*\}", backend("Satellite.cpp"))   # (hdim 6, the figure)
    assert re.search(r"double kernel_func_3d\(double x\)\s*\{\s*double x2=x\*x;\s*return \(1-x2\)\*x2;\s*\}", backend("Satellite.cpp"))
    sampler = backend("Sampler.cpp")
    assert "logspace(x,xmin1,xmax1,nsize)" in sampler and "linspace(x,xmin1,xmax1,nsize)" in sampler
    assert "meanx=int_tabulated(x,temp)" in sampler.replace(" ", "")        # (the mean of the variable, by the same trapezoid rule)


def test_the_initial_mass_function_is_continuous_where_its_pieces_meet():
    for edge in (0.08, 0.5):
        left, right = GENERATOR.kroupa(edge * (1 - 1e-9)), GENERATOR.kroupa(edge * (1 + 1e-9))
        assert left == pytest.approx(right, rel=1e-6), edge


def analytic(a, b, coefficient, exponent):
    """The integral of ``coefficient * m ** exponent`` from ``a`` to ``b``."""
    return coefficient * (b ** (exponent + 1) - a ** (exponent + 1)) / (exponent + 1)


PIECES = [(0.01, 0.08, 1.0, -0.3), (0.08, 0.5, 0.08, -1.3), (0.5, 120.0, 0.04, -2.3)]


def test_the_mean_mass_of_the_sampler_is_that_of_the_function_that_the_pieces_integrate_to():
    number = sum(analytic(a, b, c, p) for a, b, c, p in PIECES)
    mass = sum(analytic(a, b, c, p + 1) for a, b, c, p in PIECES)
    sampler = GENERATOR.Sampler()
    assert sampler.mean == pytest.approx(mass / number, rel=1e-6) and sampler.mean == pytest.approx(0.3797, abs=5e-5)
    assert np.sum((sampler.x[1:] - sampler.x[:-1]) * (sampler.px[1:] + sampler.px[:-1]) / 2) == pytest.approx(1.0)
    assert sampler.cpd[0] == 0.0 and sampler.cpd[-1] == pytest.approx(1.0)


def test_the_fraction_of_the_function_in_a_range_is_the_one_that_the_pieces_integrate_to():
    sampler = GENERATOR.Sampler()
    total = sum(analytic(a, b, c, p) for a, b, c, p in PIECES)
    assert sampler.fraction(0.5, 1.0) == pytest.approx(analytic(0.5, 1.0, 0.04, -2.3) / total, rel=1e-3)
    assert sampler.fraction(0.1, 0.3) == pytest.approx(analytic(0.1, 0.3, 0.08, -1.3) / total, rel=1e-3)
    assert sampler.fraction(0.01, 120.0) == pytest.approx(1.0)
    assert sampler.fraction(0.3, 0.9) == sampler.fraction(0.9, 0.3)         # (the order of the two masses does not matter)


def test_a_draw_is_inside_the_range_that_is_set_and_goes_up_with_the_number_that_is_drawn():
    sampler = GENERATOR.Sampler()
    sampler.set_range(0.45, 0.95)
    masses = [sampler.draw(u) for u in np.linspace(0.0, 1.0, 101)]
    assert masses[0] == pytest.approx(0.45, rel=1e-3) and masses[-1] == pytest.approx(0.95, rel=1e-3)
    assert all(a <= b for a, b in zip(masses[:-1], masses[1:]))


def test_the_masses_that_are_drawn_follow_the_function_inside_the_range():
    sampler = GENERATOR.Sampler()
    sampler.set_range(0.5, 1.0)                  # (inside one piece, where the mean is known: the density is m^-2.3)
    uniform = (np.arange(20000) + 0.5) / 20000
    mean = np.mean([sampler.draw(u) for u in uniform])
    expected = analytic(0.5, 1.0, 1.0, -1.3) / analytic(0.5, 1.0, 1.0, -2.3)
    assert mean == pytest.approx(expected, rel=2e-3)


def test_the_distances_that_the_sampler_of_the_phase_space_positions_draws_follow_the_density_of_the_kernel():
    sampler = GENERATOR.Sampler(GENERATOR.kernel_profile, GENERATOR.KERNEL_POINTS, GENERATOR.KERNEL_RANGE, logarithmic=False)
    uniform = (np.arange(20000) + 0.5) / 20000
    radii = np.array([sampler.draw(u) for u in uniform])
    assert radii.min() >= 0.0 and radii.max() <= 1.0
    assert radii.mean() == pytest.approx(24 * (1 / 7 - 1 / 9), abs=1e-3)      # the mean of the density r^5 (1 - r^2), normalized by 1/24
    assert np.median(radii) == pytest.approx(0.0, abs=1.0) and 4 * np.median(radii) ** 6 - 3 * np.median(radii) ** 8 == pytest.approx(0.5, abs=1e-3)


def test_the_phase_space_positions_that_are_drawn_are_those_of_the_epanechnikov_kernel_that_py_ananke_draws_in_a_plane():
    """The figure of py-ananke (stars_galaxia.svg) draws the stars of a kernel of 6 dimensions seen in a plane of two of them, where
    the density goes as (1 - r^2)^3 (its docstring says it), so that the distance in the plane has the distribution
    1 - (1 - r^2)^4: the sampler of the script has to give that, in the plane of a position and a velocity."""
    generator, radii = GENERATOR.Generator(1234), GENERATOR.Sampler(GENERATOR.kernel_profile, GENERATOR.KERNEL_POINTS, GENERATOR.KERNEL_RANGE, False)
    distances = []
    for _ in range(30000):
        radius, unit = radii.draw(generator.random()), GENERATOR.direction(generator)
        distances.append(radius * np.hypot(unit[0], unit[3]))
    distances = np.sort(distances)
    cdf = 1 - (1 - distances ** 2) ** 4
    assert np.max(np.abs(cdf - (np.arange(len(distances)) + 0.5) / len(distances))) < 0.01


def test_a_direction_has_the_length_of_one_in_6_dimensions_and_is_the_same_in_all_of_them():
    generator = GENERATOR.Generator(7)
    units = np.array([GENERATOR.direction(generator) for _ in range(6000)])
    assert np.allclose(np.linalg.norm(units, axis=1), 1.0)
    assert np.allclose(units.mean(axis=0), 0.0, atol=0.03) and np.allclose((units ** 2).mean(axis=0), 1 / 6, atol=0.01)
    assert len(GENERATOR.direction(generator, 3)) == 3


# -- the isochrone, as the library and the backend have it -------------------------------------------------------------------

def excerpt_lines():
    return GENERATOR.EXCERPT_FILE.read_text(encoding="utf-8").splitlines()


def test_the_excerpt_of_the_isochrone_has_the_columns_that_the_script_reads():
    lines = excerpt_lines()
    names = [line for line in lines if line.startswith("# Zini")][0].lstrip("# ").split()
    assert len(names) == 31
    expected = {"mini": "Mini", "mact": "Mass", "lum": "logL", "teff": "logTe", "grav": "logg", "g": "Gmag", "bp": "G_BPmag", "rp": "G_RPmag"}
    assert {key: names[column] for key, column in GENERATOR.COLUMNS.items()} == expected
    rows = [line.split() for line in lines if line[0] != "#"]
    assert len({row[2] for row in rows}) == 1 and abs(float(rows[0][2]) - 9.6) < 0.01          # one age: 4 Gyr
    assert all(len(row) == 31 for row in rows) and len({row[0] for row in rows}) == 1
    iso = GENERATOR.load_isochrone()
    assert np.all(np.diff(iso.mini) >= 0) and iso.lum[-1] < GENERATOR.LUM_NOT_A_STAR < iso.lum[-2]      # the last row is the remnants


def test_the_excerpt_of_the_isochrone_is_what_the_library_has():
    lines = excerpt_lines()
    metallicity = float(lines[14].split()[0])
    path = LIBRARY / f"output_{metallicity:.6f}.dat"
    if not path.is_file():
        pytest.skip("the isochrones of the library are not in the backend that is checked out")
    source = path.read_text(encoding="utf-8").splitlines()
    age = lines[14].split()[2][:6]
    # (the excerpt has no space at the end of its lines, which some lines of the library have)
    assert lines[:14] == [line.rstrip() for line in source[:14]]
    assert lines[14:] == [line.rstrip() for line in source if line[0] != "#" and line.split()[2].startswith(age)]
    descriptor = (LIBRARY / "IsoFileDescriptor.txt").read_text(encoding="utf-8").splitlines()[0].split()
    assert descriptor[:5] == ["GAIA__DR2", "31", str(GENERATOR.COLUMNS["g"]), "3", "G"] and descriptor[5:] == ["Gbp", "Grp"]
    assert (GENERATOR.COLUMNS["bp"], GENERATOR.COLUMNS["rp"]) == (GENERATOR.COLUMNS["g"] + 1, GENERATOR.COLUMNS["g"] + 2)


def test_the_script_reads_the_columns_of_the_isochrone_that_the_backend_reads():
    source = squeezed(backend("IsochroneBase.cpp"))
    mark = 'compare("GAIA__DR2")==0)'
    assert source.count(mark) == 2                            # (once where the age column is found, once where the columns are kept)
    assert "iage=2;" in source[source.index(mark):source.index(mark) + 400]
    branch = source[source.rindex(mark):]
    branch = branch[:branch.index('elseif(iso_fileinfo.photoSysName.compare("GAIA__0")')]
    for target, column in (("m", "mini"), ("Mact", "mact"), ("Lum", "lum"), ("Teff", "teff"), ("Grav", "grav")):
        assert f"icv.back().{target}.push_back(x[{GENERATOR.COLUMNS[column]}]);" in branch, target
    assert "icv.back().Mag0.push_back(x[iso_fileinfo.magid[0]]);" in source


def test_the_mass_window_is_what_the_backend_computes():
    isochrone = squeezed(backend("Isochrone.cpp"))
    assert "Vmon=Mag0;for(unsignedinti=1;i<m.size();++i){if(Vmon[i]>Vmon[i-1])Vmon[i]=Vmon[i-1];}" in isochrone
    database = squeezed(backend("IsochroneDB.cpp"))
    assert "imag=int(upper_bound(icv[ii].Vmon.begin(),icv[ii].Vmon.end(),maxV,greater<double>())-icv[ii].Vmon.begin()-1);" in database
    assert "imag=max(min(int(icv[ii].Vmon.size()),imag),0);*m_min=icv[ii].m[imag];*m_max=icv[ii].m.back();" in database
    assert "ic.min_max_m_new(Part->Age(),Part->FeH(),Part->Alpha(),&mmin,&mmax,min(sur.absMag[1],sur.appMag[1]-distMod)+0.6,sur.All->starType);" in squeezed(backend("Satellite.cpp"))
    assert "distMod=5.0*log10(max(distMod,0.01)*100.0);" in squeezed(backend("Satellite.cpp"))
    assert GENERATOR.FAINT_MARGIN == 0.6


def test_the_masses_below_the_window_are_all_too_faint_and_the_window_ends_at_the_last_row():
    toy = GENERATOR.synthesis()
    window, iso = toy.window, toy.iso
    assert window.faint == pytest.approx(min(GENERATOR.ABS_LIMIT, GENERATOR.APP_LIMIT - 5 * np.log10(GENERATOR.CLOSEST_DISTANCE * 100)))
    assert window.limit == pytest.approx(window.faint + GENERATOR.FAINT_MARGIN)
    assert np.all(np.diff(window.running) <= 0) and window.running[0] == iso.g[0]            # the brightest magnitude so far
    assert np.all(iso.g[:window.index + 1] >= window.limit) and window.running[window.index + 1] < window.limit
    assert window.low == iso.mini[window.index] and window.high == iso.mini[-1]
    rng = np.random.default_rng(3)
    for mass in rng.uniform(iso.mini[0], window.low, 300):                       # (below the window, a star is too faint)
        assert GENERATOR.interpolate(iso, mass)["g"] >= window.limit - 1e-9


def test_the_values_of_a_star_are_read_between_two_rows_as_the_backend_does_it():
    toy = GENERATOR.synthesis()
    iso, interpolate = toy.iso, GENERATOR.interpolate
    for i in (0, 10, 60, len(iso.mini) - 2):                                     # at the mass of a row, its values
        values = interpolate(iso, iso.mini[i])
        if iso.lum[i + 1] > GENERATOR.LUM_NOT_A_STAR:
            assert values["g"] == pytest.approx(iso.g[i]) and values["lum"] == pytest.approx(iso.lum[i])
    i = 30
    middle = interpolate(iso, (iso.mini[i] + iso.mini[i + 1]) / 2)
    assert middle["lum"] == pytest.approx((iso.lum[i] + iso.lum[i + 1]) / 2) and middle["mact"] == pytest.approx((iso.mact[i] + iso.mact[i + 1]) / 2)
    assert middle["teff"] == pytest.approx((iso.teff[i] + iso.teff[i + 1]) / 2) and middle["grav"] == pytest.approx((iso.grav[i] + iso.grav[i + 1]) / 2)
    flux = (10 ** (-iso.g[i] / 2.5) + 10 ** (-iso.g[i + 1] / 2.5)) / 2                  # the magnitude is the one of the mean flux
    assert middle["g"] == pytest.approx(-2.5 * np.log10(flux))
    assert middle["g"] != pytest.approx((iso.g[i] + iso.g[i + 1]) / 2, abs=1e-12)
    last_star = int(np.nonzero(iso.lum > GENERATOR.LUM_NOT_A_STAR)[0][-1])
    between = interpolate(iso, (iso.mini[last_star] + iso.mini[-1]) / 2)               # (in the gap before the last row: a remnant)
    for name in ("lum", "teff", "grav", "mact", "g", "bp", "rp"):
        # (a magnitude of 30 is made of a flux that is the difference of two that are a million times larger: it is the one of the row, to a few 1e-4)
        assert between[name] == pytest.approx(getattr(iso, name)[-1], abs=1e-2)
    assert interpolate(iso, iso.mini[-1] + 1)["g"] == iso.g[-1] and interpolate(iso, 0.0)["lum"] == iso.lum[0]


def test_the_toy_survey_keeps_the_stars_that_the_backend_would_keep():
    condition = squeezed(backend("SurveyDesign.cpp"))
    assert "(Star.mag(0)>=appMag[0])&&(Star.mag(0)<=appMag[1])&&((Star.mag(1)-Star.mag(2))>=color[0])&&((Star.mag(1)-Star.mag(2))<=color[1])" in condition
    assert "&&((Star.mag(0)-Star.dmod())>=absMag[0])&&((Star.mag(0)-Star.dmod())<=absMag[1])" in condition
    values = {"g": 5.0, "bp": 5.9, "rp": 4.9}                                    # a star of color 1.0, at a distance modulus of 10
    assert GENERATOR.accepted(values)
    assert not GENERATOR.accepted({**values, "g": 7.1})                          # (too faint: G = 17.1)
    assert not GENERATOR.accepted({**values, "bp": 6.5})                         # (too red: 1.6)
    assert not GENERATOR.accepted({**values, "bp": 5.1})                         # (too blue: 0.2)


# -- the toy particle of the figures ----------------------------------------------------------------------------------------

def test_the_toy_particle_makes_the_number_of_stars_that_the_figures_give():
    toy = GENERATOR.synthesis()
    assert toy.fraction == pytest.approx(GENERATOR.Sampler().fraction(toy.window.low, toy.window.high))
    assert toy.stars == pytest.approx(GENERATOR.PARTICLE_MASS / toy.mean * toy.fraction)
    assert 0.05 < toy.fraction < 0.5 and toy.mean == pytest.approx(0.3797, abs=5e-5)


def test_the_toy_stars_are_in_the_window_and_in_the_kernel_and_the_first_is_at_the_particle():
    toy, stars = GENERATOR.synthesis(), GENERATOR.toy_stars()
    assert len(stars) == GENERATOR.TOY_STARS and stars[0]["first"] and not any(star["first"] for star in stars[1:])
    assert stars[0]["radius"] == 0.0 and (stars[0]["position"], stars[0]["velocity"]) == (0.0, 0.0)
    assert all(toy.window.low <= star["mass"] <= toy.window.high for star in stars)
    assert all(0.0 < star["radius"] <= 1.0 for star in stars[1:]) and all(abs(star["position"]) <= 1 and abs(star["velocity"]) <= 1 for star in stars)
    assert sorted(star["mass"] for star in stars) == pytest.approx([toy.sampler.draw((i + 0.5) / len(stars)) for i in range(len(stars))])
    assert [GENERATOR.accepted(star["values"]) for star in stars] == [star["kept"] for star in stars]
    kept = [star["kept"] for star in stars]
    assert any(kept) and not all(kept)                    # (the figures show both a star that the box keeps and one that it leaves out)
    assert GENERATOR.toy_stars() == stars                 # (the same on any run)


def test_a_dot_is_larger_for_a_more_massive_star_and_the_figures_say_so():
    toy = GENERATOR.synthesis()
    sizes = [GENERATOR.dot_size(mass) for mass in np.linspace(toy.window.low, toy.window.high, 6)]
    assert sizes == sorted(sizes) and sizes[0] < sizes[-1]
    assert any("larger when more massive" in line for line in sentences(committed("sps_samplers.svg")))


def test_the_figures_write_the_numbers_that_the_script_makes():
    toy = GENERATOR.synthesis()
    written = sentences(committed("sps_samplers.svg"))
    stars = f"{round(toy.stars, -2):,.0f} stars for {GENERATOR.PARTICLE_MASS:,.0f} solar masses"
    for sentence in (f"the masses of the {GENERATOR.TOY_STARS} toy stars", f"between mmin = {toy.window.low:.2f} and mmax = {toy.window.high:.2f}",
                     f"the fraction f = {toy.fraction:.2f} of the function: about", stars, "Initial mass sampler", "Phase-space sampler",
                     "6D Epanechnikov", "kernel radial profile", "Kroupa initial", "mean mass", f"{toy.window.low:.2f}", f"{toy.window.high:.2f}"):
        assert any(sentence in line for line in written), sentence
    isochrone = sentences(committed("sps_isochrone.svg"))
    for sentence in (f"mmin = {toy.window.low:.2f}", "+ 0.6", "the faint limit of the box",
                     f"mmax = {toy.window.high:.2f}", "where the isochrone ends"):
        assert any(sentence in line for line in isochrone), sentence


# -- the steps ---------------------------------------------------------------------------------------------------------------

def test_the_figure_of_the_steps_names_the_six_steps_in_the_order_that_galaxia_goes_through_them():
    steps = [line for line in sentences(committed("sps_steps.svg")) if re.match(r"\d\. ", line)]
    assert [line[:2] for line in steps] == ["1.", "2.", "3.", "4.", "5.", "6."]
    assert [line[3:] for line in steps] == ["Pre-synthesis CMD filter", "Population size", "Mass sampling", "Phase-space sampling",
                                            "Isochrone interpolation", "Post-synthesis CMD filter"]
    assert [title for title, _ in GENERATOR.STEPS] == [line for line in steps]


def test_the_figure_of_the_steps_names_what_a_particle_and_a_survey_are_given():
    written = " ".join(sentences(committed("sps_steps.svg")))
    keys = [key.strip() for key in GENERATOR.INPUT_KEYS.split(",")]
    particle_keys = {prop[0] for prop in (Input._position_prop, Input._velocity_prop, Input._massinitial_prop, Input._age_prop,
                                          Input._metallicity_prop)}
    assert keys == ["pos3", "vel3", "massinit", "age", "feh"] and set(keys) == particle_keys
    for name in keys + ["photo_sys", "sampling_factor", "kernels", "cmd_magnames", "Initial mass sampler"]:
        assert name in written, name
    # (the parameters of the survey are those of the code: the photometric systems of the survey, and the selection and the
    # sampling factor of what it makes, which the survey documents)
    assert "photo_sys" in inspect.signature(Survey.__init__).parameters
    make = inspect.getsource(Survey._vanilla_survey)
    assert "cmd_magnames" in make and "sampling_factor" in make
    assert "kernels" in inspect.getsource(Input.__init__)


def test_the_steps_have_the_style_of_their_kind_and_the_first_three_are_in_the_frame_of_the_initial_mass_sampler():
    """A filter (steps 1 and 6), the population size (2), a sampler (3 and 4) and the interpolation (5) have each their style, and
    the steps of the initial mass sampler (1 to 3) are the ones inside the dotted frame."""
    svg = committed("sps_steps.svg")
    frame = re.search(r'<rect class="frame" x="([\d.]+)" y="([\d.]+)" width="([\d.]+)" height="([\d.]+)"', svg)
    assert frame
    fx, fy, fw, fh = map(float, frame.groups())
    boxes = re.findall(r'<g class="(\w+) stp"><rect x="([\d.]+)" y="([\d.]+)" width="([\d.]+)" height="([\d.]+)"', svg)
    assert [kind for kind, *_ in boxes] == ["amber", "pink", "purple", "purple", "teal", "amber"] == GENERATOR.KINDS
    inside = [fx < x and x + w < fx + fw and fy < y and y + h < fy + fh for _, x, y, w, h in ((k, *map(float, rest)) for k, *rest in boxes)]
    assert inside == [True, True, True, False, False, False]
    legend = sentences(svg)[-6:]
    assert legend == ["what you give", "a filter", "a count", "a sampler", "an interpolation", "a parameter"]
    assert "the steps of a sampler" not in sentences(svg)
    for kind in ("amber", "pink", "purple", "teal"):                      # (each style is defined in the figure, in the light and the dark mode)
        assert svg.count(f".sw-{kind}{{") >= 2 or kind == "purple"


def test_the_step_of_the_population_size_defines_its_symbols_with_an_equivalence_sign():
    lines = " ".join(GENERATOR.STEPS[1][1])
    assert "$f$ \u2261" in lines and "$s$ \u2261" in lines and "$f$:" not in lines


def test_the_step_of_the_phase_space_positions_names_the_kernel_that_the_backend_draws_from():
    assert "Epanechnikov" in " ".join(GENERATOR.STEPS[3][1])


# -- where the isochrone is read from ----------------------------------------------------------------------------------------

def test_the_isochrone_is_read_from_the_library_of_the_backend_when_it_is_there_and_from_the_excerpt_otherwise(tmp_path, monkeypatch):
    assert GENERATOR.LIBRARY_FILE == LIBRARY / "output_0.016000.dat" and GENERATOR.EXCERPT_FILE.is_file()
    assert GENERATOR.LIBRARY_FILE.is_relative_to(GENERATOR.ROOT / "Galaxia-ananke")           # (the submodule, relative to the script)
    monkeypatch.setattr(GENERATOR, "LIBRARY_FILE", tmp_path / "not-checked-out.dat")           # (the submodule folder is empty)
    assert GENERATOR.isochrone_file() == GENERATOR.EXCERPT_FILE
    library = tmp_path / "library.dat"
    library.write_text(GENERATOR.EXCERPT_FILE.read_text(encoding="utf-8"), encoding="utf-8")
    monkeypatch.setattr(GENERATOR, "LIBRARY_FILE", library)
    assert GENERATOR.isochrone_file() == library


def test_the_rows_of_one_age_are_those_that_are_read_from_a_file_of_the_library_that_has_all_the_ages(tmp_path):
    lines = excerpt_lines()
    other = [lines[14].replace(" 9.60003 ", " 9.62002 ")]                                   # (a row of another age, not to be read)
    path = tmp_path / "all.dat"
    path.write_text("\n".join(lines[:14] + other + lines[14:] + other) + "\n", encoding="utf-8")
    again, iso = GENERATOR.load_isochrone(path), GENERATOR.load_isochrone(GENERATOR.EXCERPT_FILE)
    assert again.log_age == iso.log_age == GENERATOR.ISOCHRONE_AGE and len(again.mini) == len(iso.mini) == len(lines) - 14
    assert np.array_equal(again.g, iso.g)


def test_the_isochrone_is_that_of_a_metallicity_that_is_not_low():
    iso = GENERATOR.load_isochrone(GENERATOR.EXCERPT_FILE)
    assert iso.metallicity == 0.016 and abs(np.log10(iso.metallicity / 0.0152)) < 0.1             # (the solar metallicity of the library)
