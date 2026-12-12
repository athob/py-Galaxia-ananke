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
Makes the figures of the stellar population synthesis of the documentation, docs/source/_static/sps_*.svg:

    python docs/make_sps_figures.py

The steps that they show are done by the C++ backend, Galaxia-ananke, which Python cannot call: the figures are drawn from a port
in this script of what the backend does with the numbers that they show (the initial mass function and the sampler of Galaxia.cpp
and Sampler.cpp, the sampler of the places of Satellite.cpp, and the isochrone of Isochrone.cpp and IsochroneDB.cpp, read from
an excerpt of a real isochrone of the library, docs/data/isochrone_gaia_dr2.dat), whose constants and formulas are read again from
the source of the backend by tests (src/tests/test_sps_figures.py), together with everything that the figures and the README say
of the backend. The tests also draw the figures again and compare them with the files of the repository, so that they cannot
drift from what the script makes, and when a change of the script changes them it has to be run again. The style is the one that
the figures of py-ananke have (docs/figure_style.py), and the numbers are those of a toy particle, written under the figures that
show them.

NumPy and the standard library are all that the script needs.
"""
import importlib.util
import pathlib
import sys
from types import SimpleNamespace

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
STATIC = ROOT / "docs" / "source" / "_static"
# the isochrone of the figures: the one of the library of the backend (the submodule Galaxia-ananke) for the photometric system
# GAIA__DR2, at the solar metallicity (the grid point Z = 0.016 is the nearest to it, [Fe/H] = +0.04) and at 4 Gyr (log age
# 9.60003), and, when the submodule is not checked out, the excerpt of the same rows that the repository keeps (the tests check
# that the two are the same)
LIBRARY_FILE = ROOT / "Galaxia-ananke" / "GalaxiaData" / "Isochrones" / "padova" / "GAIA__DR2" / "output_0.016000.dat"
EXCERPT_FILE = ROOT / "docs" / "data" / "isochrone_gaia_dr2.dat"
ISOCHRONE_AGE = 9.60003


def load_module(name, path):
    """The module of a file, loaded from it."""
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


STYLE = load_module("_figure_style_of_the_sps_figures", ROOT / "docs" / "figure_style.py")
PALETTE, SURFACE, INK, MUTED = STYLE.PALETTE, STYLE.SURFACE, STYLE.INK, STYLE.MUTED
text, mtext, box, polyline = STYLE.text, STYLE.mtext, STYLE.box, STYLE.polyline
SIGN_DROP, SIGNS = STYLE.SIGN_DROP, STYLE.SIGNS

# the colors of the teal box, as those of the pipeline of docs/source/_static/pipeline.svg in py-ananke (its figures of the
# magnitudes define it too), and what the figures of the stars of py-ananke add for the stars that the survey leaves out
TEAL = ("#E1F5EE", "#0F6E56", "#085041"), ("#085041", "#5DCAA5", "#9FE1CB")      # fill, line, text; light mode, then dark
# the amber of the CMD box, which is that of the filters, and the pink of the population size, in the same ramps as the teal
AMBER = ("#FAEEDA", "#BA7517", "#633806"), ("#633806", "#EF9F27", "#FAC775")
PINK = ("#FBEAF0", "#993556", "#72243E"), ("#72243E", "#ED93B1", "#F4C0D1")
HOLLOW_CSS = ".o{fill:none;stroke-width:1.2}\n"


def extra_css():
    """What these figures need on top of the style: the boxes of the steps in the colors of their kind (teal for the interpolation,
    amber for the filters, pink for the population size, and the purple of the style for the samplers), the frame of the initial
    mass sampler, the titles of the boxes of the steps (a little smaller, to fit their names) and the hollow stars."""
    def rules(mode):
        out = []
        for name, (fill, line, ink) in (("teal", TEAL[mode]), ("amber", AMBER[mode]), ("pink", PINK[mode])):
            out += [f".{name} rect{{fill:{fill};stroke:{line}}}", f".{name} .th{{fill:{ink}}}", f".{name} .ts{{fill:{line}}}",
                    f".sw-{name}{{fill:{fill};stroke:{line}}}"]
        purple = STYLE.PURPLE[mode]
        return out + [f".frame{{stroke:{purple[1]}}}", f".frame-title{{fill:{purple[2]}}}"]
    fixed = [".stp .th{font-size:13px}", ".frame{fill:none;stroke-width:1.5;stroke-dasharray:1.5 4.5;stroke-linecap:round}",
             ".row{fill:#8a8a8a;opacity:0.6}", ".win{fill-opacity:0.2;stroke-width:0.5}", ".pale{fill-opacity:0.08;stroke-width:0.5}"]
    return "\n".join(fixed + rules(0) + ["@media (prefers-color-scheme:dark){"] + rules(1) + ["}"]) + "\n" + HOLLOW_CSS


def head(total, title, description):
    """The head of a figure: the head of the style, with what these figures add."""
    return STYLE.head(total, title, description).replace("</style>", extra_css() + "</style>", 1)


class Generator:
    """A generator of pseudo-random numbers in [0, 1) that is the same on any machine (SplitMix64), as the figures have to be."""

    def __init__(self, seed):
        self.state = seed

    def random(self):
        mask = (1 << 64) - 1
        self.state = (self.state + 0x9E3779B97F4A7C15) & mask
        z = self.state
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & mask
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & mask
        return ((z ^ (z >> 31)) >> 11) / (1 << 53)

    def gaussian(self):
        """A number of the normal distribution (Box-Muller)."""
        return float(np.sqrt(-2 * np.log(1 - self.random())) * np.cos(2 * np.pi * self.random()))


# -- the initial mass function and the samplers of the backend -------------------------------------------------------------

# the initial mass function of Galaxia.cpp (Kroupa_imf): the coefficient and the exponent of each of its three pieces, and where
# they end (in solar masses), and the sampler that is made of it (``Sampler imf(10000, 0.01, 120.0, Kroupa_imf, 1)``): the number of
# points, the range, and that they are spaced in the logarithm of the mass
IMF_PIECES = [(1.0, -0.3, 0.08), (0.08, -1.3, 0.5), (0.04, -2.3, None)]
IMF_POINTS, IMF_RANGE = 10000, (0.01, 120.0)
# the sampler of the radius of the kernel of Satellite.cpp (``Sampler kerSampler(1000, 0.0, 1.0, kernel_func, 0)``): the number of
# points and the range, spaced linearly, and its function, x^5 (1 - x^2), the density of the radius in a kernel of 6 dimensions
# (r^5, the area of a sphere of that radius, times 1 - r^2, the profile of the kernel)
KERNEL_POINTS, KERNEL_RANGE = 1000, (0.0, 1.0)


def kroupa(mass):
    """The initial mass function of the backend, not normalized: the density of the number of stars per unit of mass."""
    mass = np.asarray(mass, dtype=float)
    (a, p, first), (b, q, second), (c, r, _) = IMF_PIECES
    return np.where(mass > second, c * mass ** r, np.where(mass < first, a * mass ** p, b * mass ** q))


def kernel_profile(x):
    """The function of the sampler of the radius of the kernel, ``kernel_func``: x^5 (1 - x^2)."""
    x = np.asarray(x, dtype=float)
    x2 = x * x
    return (1 - x2) * x2 * x2 * x


def trapezoid(x, y):
    """The integral of the table of ``y`` over ``x``, by the trapezoid rule, as the sampler of the backend does it."""
    return float(np.sum((x[1:] - x[:-1]) * (y[1:] + y[:-1]) / 2))


class Sampler:
    """
    The sampler of the backend (Sampler.cpp), as far as the figures use it: a density tabulated on points that are spaced in the
    logarithm or linearly, normalized, its cumulative distribution by the trapezoid rule, and the mean of the variable. The range
    of what is drawn is narrowed with ``set_range``, and a draw takes a uniform number ``u`` of [0, 1) to the point where the
    cumulative distribution is a fraction ``u`` of the way between the two ends of the range, by a linear interpolation between
    the points.
    """

    def __init__(self, function=kroupa, points=IMF_POINTS, bounds=IMF_RANGE, logarithmic=True):
        if logarithmic:
            self.x = np.logspace(np.log10(bounds[0]), np.log10(bounds[1]), points)
        else:
            self.x = np.linspace(bounds[0], bounds[1], points)
        density = function(self.x)
        self.px = density / trapezoid(self.x, density)
        self.cpd = np.concatenate([[0.0], np.cumsum((self.x[1:] - self.x[:-1]) * (self.px[1:] + self.px[:-1]) / 2)])
        self.mean = trapezoid(self.x, self.px * self.x)
        self.set_range(*bounds)

    def fraction(self, low, high):
        """The fraction of the stars that have a mass between ``low`` and ``high`` (``getFac``)."""
        return float(abs(np.interp(low, self.x, self.cpd) - np.interp(high, self.x, self.cpd)))

    def set_range(self, low, high):
        self.cpd_min, self.cpd_max = float(np.interp(low, self.x, self.cpd)), float(np.interp(high, self.x, self.cpd))

    def draw(self, u):
        """The value for the uniform number ``u`` (``rand``)."""
        level = self.cpd_min + u * (self.cpd_max - self.cpd_min)
        return float(np.interp(level, self.cpd, self.x))


# -- the isochrone, and the masses that it allows ----------------------------------------------------------------------------

# the columns of the isochrone files of the library for the photometric system GAIA__DR2 (IsochroneBase.cpp, readfile, and
# IsoFileDescriptor.txt): the initial mass, the present mass, the decimal logarithm of the luminosity, of the effective
# temperature and of the gravity, and the magnitudes G, G_BP and G_RP (the descriptor says: 31 fields, the magnitudes from the
# 28th, 3 of them), and the luminosity that the last row of an isochrone, which stands for the remnants, has instead
COLUMNS = {"mini": 3, "mact": 5, "lum": 6, "teff": 7, "grav": 8, "g": 28, "bp": 29, "rp": 30}
LUM_NOT_A_STAR = -9.0
# the toy survey: it limits the apparent magnitude G to 17, with the default limit of 20 in absolute magnitude, and the toy
# particle is, at its closest, 1 kpc from the observer; the backend adds 0.6 magnitude to the faintest magnitude that the survey
# allows (in absolute magnitude), to select the masses (Satellite.cpp), and the limits in color are those of the toy survey
APP_LIMIT, ABS_LIMIT, CLOSEST_DISTANCE, FAINT_MARGIN, COLOR_LIMITS = 17.0, 20.0, 1.0, 0.6, (0.4, 1.4)


def isochrone_file():
    """The file that the isochrone is read from: the one of the library of the backend when it is there, or else the excerpt."""
    return LIBRARY_FILE if LIBRARY_FILE.is_file() else EXCERPT_FILE


def load_isochrone(path=None):
    """The isochrone of the figures (the rows of the age ``ISOCHRONE_AGE`` of the file ``path``, by default that of
    ``isochrone_file``): its columns, as arrays, by the names of ``COLUMNS``."""
    path = isochrone_file() if path is None else path
    rows = [line.split() for line in pathlib.Path(path).read_text(encoding="utf-8").splitlines() if line and line[0] != "#"]
    rows = [row for row in rows if abs(float(row[2]) - ISOCHRONE_AGE) < 1e-4]
    table = np.array(rows, dtype=float)
    iso = SimpleNamespace(**{name: table[:, column] for name, column in COLUMNS.items()})
    iso.log_age = float(table[0, 2])
    iso.metallicity = float(table[0, 0])
    return iso


def mag2phys(magnitude):
    """The flux of a magnitude (Functions.h)."""
    return 10.0 ** (-np.asarray(magnitude, dtype=float) / 2.5)


def phys2mag(flux):
    """The magnitude of a flux (Functions.h)."""
    return -2.5 * np.log10(flux)


def interpolate(iso, mass):
    """The values of the star of an initial mass ``mass`` in the isochrone, as the backend gives them to a star of the final
    catalog (IsochroneDB.cpp, interpolateTGM): the magnitudes are interpolated in flux between the two rows that have the mass
    between them, and the others linearly; a mass that is in the gap before the last row, the remnants, takes the values of that
    row, and a mass out of the isochrone those of the row at the end of it."""
    names = ("lum", "teff", "grav", "mact", "g", "bp", "rp")
    if mass >= iso.mini[-1]:
        return {name: float(getattr(iso, name)[-1]) for name in names}
    if mass <= iso.mini[0]:
        return {name: float(getattr(iso, name)[0]) for name in names}
    i = int(np.searchsorted(iso.mini, mass, side="right") - 1)
    t = (mass - iso.mini[i]) / (iso.mini[i + 1] - iso.mini[i])
    if iso.lum[i] > LUM_NOT_A_STAR and iso.lum[i + 1] <= LUM_NOT_A_STAR:
        t = 1.0
    out = {}
    for name in names:
        values = getattr(iso, name)
        if name in ("g", "bp", "rp"):
            out[name] = float(phys2mag(mag2phys(values[i]) + (mag2phys(values[i + 1]) - mag2phys(values[i])) * t))
        else:
            out[name] = float(values[i] + (values[i + 1] - values[i]) * t)
    return out


def mass_window(iso):
    """The masses between which the stars of a particle are made (IsochroneDB.cpp, min_max_m_new, and Satellite.cpp): below the
    mass of the last row that is not brighter than the faint limit (the faintest magnitude that the survey allows, in absolute
    magnitude, plus a margin) the stars are too faint, where the running minimum of the magnitudes of the isochrone is the
    magnitude of its brightest star up to a row, and the isochrone ends at its last row."""
    distance_modulus = 5 * np.log10(max(CLOSEST_DISTANCE, 0.01) * 100)
    faint = min(ABS_LIMIT, APP_LIMIT - distance_modulus)
    limit = faint + FAINT_MARGIN
    running = np.minimum.accumulate(iso.g)
    first_brighter = int(np.argmax(running < limit)) if np.any(running < limit) else len(running)
    index = max(min(len(running), first_brighter - 1), 0)
    return SimpleNamespace(low=float(iso.mini[index]), high=float(iso.mini[-1]), faint=float(faint), limit=float(limit),
                           distance_modulus=float(distance_modulus), index=index, running=running)


def accepted(values):
    """Whether a star passes the limits in magnitude, in color and in absolute magnitude of the toy survey: ``values`` are those
    of ``interpolate``, and the distance is the closest one of the particle."""
    distance_modulus = 5 * np.log10(max(CLOSEST_DISTANCE, 0.01) * 100)
    color = values["bp"] - values["rp"]
    return bool(values["g"] + distance_modulus <= APP_LIMIT and values["g"] <= ABS_LIMIT
                and COLOR_LIMITS[0] <= color <= COLOR_LIMITS[1])


# -- the toy particle --------------------------------------------------------------------------------------------------------

# the toy particle of the figures: its initial mass in solar masses; the toy stars that the figures draw, and the seed of the
# generator of what is random in them (the place of the stars, and the order of their masses); the kernel of the toy particle, in
# pixels in the panel of the phase space (the size in position and the size in velocity)
PARTICLE_MASS = 10000.0
TOY_STARS, SEED = 24, 20261211
KERNEL_X, KERNEL_V = 106.0, 68.0


def synthesis():
    """What the figures show of the toy particle: the isochrone, the masses that it allows, the sampler of the masses with the
    fraction of the IMF that is in that range, and the number of stars that the particle gives to a sampling factor of 1."""
    iso = load_isochrone()
    window = mass_window(iso)
    sampler = Sampler()
    fraction = sampler.fraction(window.low, window.high)
    sampler.set_range(window.low, window.high)
    return SimpleNamespace(iso=iso, window=window, sampler=sampler, fraction=fraction, mean=sampler.mean,
                           stars=PARTICLE_MASS / sampler.mean * fraction)


def direction(generator, dimensions=6):
    """The direction of a star from its particle (Satellite.cpp): a number of the normal distribution for each dimension, that the
    norm of them all divides, a vector of length 1 that is the same in all the directions."""
    gaussians = [generator.gaussian() for _ in range(dimensions)]
    norm = float(np.sqrt(sum(g * g for g in gaussians)))
    return [g / norm for g in gaussians]


def toy_stars():
    """The toy stars of the figures, as a list of dictionaries: the initial mass (the quantiles of the sampler of the masses, in a
    random order, but the middle one that is the first star), the distance from the particle in the units of the kernel (drawn from
    the sampler of the radius), the direction, and so the place in the plane of the position and the velocity of the first of their
    dimensions: the first star is at the particle."""
    toy = synthesis()
    generator = Generator(SEED)
    radii = Sampler(kernel_profile, KERNEL_POINTS, KERNEL_RANGE, logarithmic=False)
    quantiles = [toy.sampler.draw((i + 0.5) / TOY_STARS) for i in range(TOY_STARS)]
    first = quantiles.pop(TOY_STARS // 2)
    for i in range(len(quantiles) - 1, 0, -1):                 # (a shuffle)
        j = int(generator.random() * (i + 1))
        quantiles[i], quantiles[j] = quantiles[j], quantiles[i]
    stars = []
    for k, mass in enumerate([first] + quantiles):
        radius = radii.draw(generator.random())
        unit = direction(generator)
        if k == 0:
            radius = 0.0
        stars.append({"mass": float(mass), "radius": float(radius), "direction": unit,
                      "position": float(radius * unit[0]), "velocity": float(radius * unit[3]),
                      "values": interpolate(toy.iso, mass), "first": k == 0})
        stars[-1]["kept"] = accepted(stars[-1]["values"])
    return stars


def dot_size(mass):
    """The radius of the dot of a star: it grows with the decimal logarithm of the mass, over the masses that the toy particle makes."""
    window = mass_window(load_isochrone())
    small, large = 2.4, 5.4
    return float(small + (large - small) * np.log10(mass / window.low) / np.log10(window.high / window.low))


# -- the steps from a particle to its stars --------------------------------------------------------------------------------

# what is given to the input of the survey, that the figure of the steps names (a test finds it in the package)
INPUT_KEYS = "pos3, vel3, massinit, age, feh, alpha"
SURVEY_KEYS = "photo_sys, cmd_magnames, sampling_factor"
# the names and the texts of the six steps of the figure, and of the boxes of what is set: (title, lines of the text)
STEPS = [
    ("1. Pre-synthesis CMD filter", ["the isochrone nearest in age", "and [Fe/H], and the faint limit", "of the CMD box give the range",
                                     "of masses that can pass:", "$m_{min}$ to $m_{max}$"]),
    ("2. Population size", ["$N$ = ($M$ / mean mass)", "\u00d7 $f$ \u00d7 $s$, then rounded", "$f$ \u2261 the fraction of the IMF",
                            "in $m_{min}$ to $m_{max}$", "$s$ \u2261 the sampling factor"]),
    ("3. Mass sampling", ["$N$ masses are drawn from", "the Kroupa initial mass", "function, between", "$m_{min}$ and $m_{max}$"]),
    ("4. Phase-space sampling", ["each star is put around the", "particle: a random direction", "and a distance from its",
                                 "Epanechnikov kernel; the first", "star is at the particle"]),
    ("5. Isochrone interpolation", ["at its initial mass, each star", "gets its magnitudes (in flux),", "luminosity, temperature,",
                                    "gravity and present mass"]),
    ("6. Post-synthesis CMD filter", ["the stars inside the same CMD", "box, and inside the shell of", "distances, are kept and",
                                      "written to the files"])]
# the kind of each step, which is its style: a filter, the population size, a sampler or an interpolation
KINDS = ["amber", "pink", "purple", "purple", "teal", "amber"]
KNOBS = [("kernels", ["3 or 6 dimensions: the", "velocity too, or not"]), ("photo_sys", ["the photometric systems,", "and so the isochrones"]),
         ("cmd_magnames", ["and the limits in magnitude,", "color and distance"])]
SAMPLER_NAME = "Initial mass sampler"


def mbox(kind, x, y, width, height, lines, first=22, step=17):
    """A box of a schematic, as ``box`` makes it, whose texts can have formulas."""
    body = [f'<rect x="{x}" y="{y}" width="{width}" height="{height}" rx="8" stroke-width="0.5"/>']
    for i, (classes, content) in enumerate(lines):
        body.append(mtext(x + width / 2, y + first + step * i, content, classes, "middle"))
    return f'<g class="{kind}">' + "".join(body) + "</g>"


def steps():
    """The schematic of what Galaxia makes of a particle: the steps, in what they do, and the parameters that set them."""
    width, gap, left = 200, 20, 20
    xs = [left + i * (width + gap) for i in range(3)]
    frame_top, sub_top, sub_height = 114, 144, 108
    frame_bottom = sub_top + sub_height + 12
    row_top, row_height = frame_bottom + 40, 108
    body = [box("gray", 14, 14, 320, 54, [("th", "A star particle"), ("ts m", INPUT_KEYS),
                                          ("ts", "and its kernel (sizes in position and velocity)")], 20, 16),
            box("gray", 346, 14, 320, 54, [("th", "The survey"), ("ts m", SURVEY_KEYS),
                                           ("ts", "and its limits: magnitude, color, distance")], 20, 16),
            f'<line class="arr" x1="74" y1="70" x2="74" y2="{sub_top - 2}"/>',
            f'<path class="arr" d="M506 70V92H190V{sub_top - 2}"/>',
            f'<rect class="frame" x="8" y="{frame_top}" width="664" height="{frame_bottom - frame_top}" rx="12"/>',
            text(660, frame_top + 20, SAMPLER_NAME, "th frame-title", "end")]
    for i in range(6):                                           # the steps of the sampler of the masses, then the others
        lines = [("th", STEPS[i][0])] + [("ts", line) for line in STEPS[i][1]]
        top_of_row, height = (sub_top, sub_height) if i < 3 else (row_top, row_height)
        body.append(mbox(f"{KINDS[i]} stp", xs[i % 3], top_of_row, width, height, lines, 21, 16))
    for row_y, height in ((sub_top, sub_height), (row_top, row_height)):
        for i in range(1, 3):
            x = xs[i]
            body.append(f'<line class="arr" x1="{x - gap + 1}" y1="{row_y + height / 2}" x2="{x - 2}" y2="{row_y + height / 2}"/>')
    # from the sampler of the masses to the sampler of the places
    body.append(f'<path class="arr" d="M{xs[2] + width / 2} {frame_bottom + 2}V{frame_bottom + 20}H{xs[0] + width / 2}V{row_top - 2}"/>')
    knob_top, knob_height = row_top + row_height + 34, 60
    for i, (name, lines) in enumerate(KNOBS):
        x = xs[i]
        body.append(mbox("knob", x, knob_top, width, knob_height, [("ts m", name)] + [("ts", line) for line in lines], 20, 16))
        body.append(f'<line class="dash" x1="{x + width / 2}" y1="{knob_top - 2}" x2="{x + width / 2}" y2="{row_top + row_height + 2}"/>')
    legend_y = knob_top + knob_height + 28
    items = [("sw-gray", "what you give"), ("sw-amber", "a filter"), ("sw-pink", "a count"), ("sw-purple", "a sampler"),
             ("sw-teal", "an interpolation"), ("sw-knob", "a parameter")]
    x = 14
    for cls, label in items:
        body.append(f'<rect class="{cls}" x="{x}" y="{legend_y - 10}" width="14" height="14" rx="3" stroke-width="0.5"/>')
        body.append(text(x + 22, legend_y + 2, label))
        x += 22 + int(len(label) * 6.6) + 18
    total = legend_y + 20
    return (head(total, "What Galaxia does with a star particle",
                 "Six steps, from a star particle and the settings of the survey to the stars that the survey keeps. The first three, "
                 "inside a dotted frame, are the initial mass sampler. Filters, the population size, the samplers and the interpolation each "
                 "have their own color. First, the pre-synthesis filter: the isochrone nearest in age "
                 "and metallicity, with the faint limit of the color-magnitude box, gives the masses that can pass. Second, the "
                 "population size: the number of stars is the mass of the particle over the mean mass, times the fraction of the "
                 "initial mass function in range and the sampling factor. Third, their masses are drawn from the function. Fourth, "
                 "the phase-space sampler puts them around the particle. Fifth, the isochrone interpolation gives their magnitudes "
                 "and physical properties. Sixth, the post-synthesis filter keeps the stars inside the same box and the shell of "
                 "distances. The parameters that set the steps are below.")
            + "\n".join(body) + "\n</svg>\n")


# -- the samplers ----------------------------------------------------------------------------------------------------------

def axis_x(low, high, left, right):
    """A function from a mass to the horizontal place of a panel in which the masses are in a logarithmic scale."""
    return lambda mass: left + (np.log10(mass) - np.log10(low)) / (np.log10(high) - np.log10(low)) * (right - left)


def star_dot(cx, cy, dx, dy, radius, classes="s1"):
    """A dot of a toy star."""
    return f'<circle class="{classes}" cx="{cx + dx:.1f}" cy="{cy + dy:.1f}" r="{radius:.1f}"/>'


def samplers():
    """The figure of the two samplers: on the left, the initial mass sampler, which draws the masses of the stars out of the initial
    mass function, between the masses that can pass the survey; on the right, the phase-space sampler, which puts the stars around
    their particle, with the two things that it draws, the distance and the direction, in insets."""
    toy = synthesis()
    stars = toy_stars()
    sampler, window = toy.sampler, toy.window
    top, bottom = 62, 392
    body = []
    # the left panel: the initial mass function, a sampler of masses, and below it a zoom on the masses that can pass
    left, right = 14, 334
    body += [text((left + right) / 2, 22, SAMPLER_NAME, "th", "middle"),
             text((left + right) / 2, 40, "draws the masses of the stars", "ts", "middle"),
             f'<rect class="ghost" x="{left}" y="{top}" width="{right - left}" height="{bottom - top}" rx="8" stroke-width="0.5"/>']
    x0, x1, plot_top, plot_bottom = left + 40, right - 14, top + 30, top + 164
    sx = axis_x(0.01, 120.0, x0, x1)
    y_low, y_high = -7.0, float(np.ceil(np.log10(sampler.px.max()) * 2) / 2) + 0.1
    sy = lambda value: plot_bottom - (np.log10(value) - y_low) / (y_high - y_low) * (plot_bottom - plot_top)
    body += [f'<line class="axis" x1="{x0}" y1="{plot_bottom}" x2="{x1}" y2="{plot_bottom}"/>',
             f'<line class="axis" x1="{x0}" y1="{plot_top}" x2="{x0}" y2="{plot_bottom}"/>',
             f'<rect class="s3 win" x="{sx(window.low):.1f}" y="{plot_top}" width="{sx(window.high) - sx(window.low):.1f}" '
             f'height="{plot_bottom - plot_top}"/>']
    for mass in (0.01, 0.1, 1.0, 10.0, 100.0):
        body.append(f'<line class="axis" x1="{sx(mass):.1f}" y1="{plot_bottom}" x2="{sx(mass):.1f}" y2="{plot_bottom + 4}"/>')
        body.append(text(float(sx(mass)), plot_bottom + 17, f"{mass:g}", "ts", "middle"))
    for exponent in (-6, -4, -2, 0):
        y = float(sy(10.0 ** exponent))
        body.append(f'<line class="axis" x1="{x0 - 4}" y1="{y:.1f}" x2="{x0}" y2="{y:.1f}"/>')
        body.append(mtext(x0 - 7, y + 4, f"$10^{{{exponent}}}$", "ts", "end"))
    body.append(polyline(np.stack([sx(sampler.x), sy(sampler.px)], axis=1), "fin b0"))
    body.append(f'<line class="edge" x1="{sx(sampler.mean):.1f}" y1="{plot_top}" x2="{sx(sampler.mean):.1f}" y2="{plot_bottom}"/>')
    body.append(text(float(sx(sampler.mean)) - 5, plot_bottom - 8, "mean mass", "ts ann", "end"))
    body.append(text(x0 + 10, plot_top + 52, "Kroupa initial", "ts ann", "start"))
    body.append(text(x0 + 10, plot_top + 66, "mass function", "ts ann", "start"))
    body.append(text(x0 + 4, plot_top - 10, "number of stars per unit of mass", "ts", "start"))
    body.append(mtext(x1, plot_bottom + 34, "$m$, in solar masses", "ts", "end"))
    # the zoom: the range of the masses that can pass, with the stars on the function at the masses that they have
    bracket_y = plot_bottom + 26
    body.append(f'<path class="axis" fill="none" stroke-width="1" d="M{sx(window.low):.1f} {bracket_y - 4}V{bracket_y}H{sx(window.high):.1f}V{bracket_y - 4}"/>')
    zoom_top, zoom_bottom_edge = plot_bottom + 52, bottom - 10
    body.append(f'<line class="dash" x1="{(sx(window.low) + sx(window.high)) / 2:.1f}" y1="{bracket_y + 2}" '
                f'x2="{(sx(window.low) + sx(window.high)) / 2:.1f}" y2="{zoom_top - 2}"/>')
    body.append(f'<rect class="s3 win" x="{x0 - 28}" y="{zoom_top}" width="{x1 - x0 + 28 + 6}" height="{zoom_bottom_edge - zoom_top}" rx="6"/>')
    body.append(text((x0 - 28 + x1 + 6) / 2, zoom_top + 16, "the masses that can pass the CMD box", "ts", "middle"))
    z_left, z_right, z_axis, z_peak = x0 - 8, x1 - 10, zoom_bottom_edge - 22, zoom_top + 34
    low_density = float(np.interp(window.low, sampler.x, sampler.px))
    sz = lambda mass: z_left + (mass - window.low) / (window.high - window.low) * (z_right - z_left)
    szy = lambda value: z_axis - value / low_density * (z_axis - z_peak)
    zoom_x = np.linspace(window.low, window.high, 40)
    body.append(f'<line class="axis" x1="{z_left}" y1="{z_axis}" x2="{z_right}" y2="{z_axis}"/>')
    body.append(polyline(np.stack([sz(zoom_x), szy(np.interp(zoom_x, sampler.x, sampler.px))], axis=1), "thin b0"))
    for star in sorted(stars, key=lambda s: (s["first"], -s["mass"])):
        body.append(star_dot(0, 0, float(sz(star["mass"])), float(szy(np.interp(star["mass"], sampler.x, sampler.px))),
                             dot_size(star["mass"]), "s1"))
    for mass in (window.low, window.high):
        body.append(f'<line class="axis" x1="{sz(mass):.1f}" y1="{z_axis}" x2="{sz(mass):.1f}" y2="{z_axis + 4}"/>')
        body.append(text(float(sz(mass)), z_axis + 17, f"{mass:.2f}", "ts", "middle"))
    notes = [mtext((left + right) / 2, bottom + 22, f"the masses of the {len(stars)} toy stars are drawn from the", "ts", "middle"),
             mtext((left + right) / 2, bottom + 38, f"function, between $m_{{min}}$ = {window.low:.2f} and $m_{{max}}$ = {window.high:.2f}", "ts", "middle"),
             mtext((left + right) / 2, bottom + 54, f"(the fraction $f$ = {toy.fraction:.2f} of the function, so about", "ts", "middle"),
             mtext((left + right) / 2, bottom + 70, f"{round(toy.stars, -2):,.0f} stars for a particle of {PARTICLE_MASS:,.0f} solar masses)", "ts", "middle")]
    body += notes
    # the right panel: the phase space
    left, right = 346, 666
    cx, cy = (left + right) / 2, (top + bottom) / 2 + 8
    body += [text(cx, 22, "Phase-space sampler", "th", "middle"),
             text(cx, 40, "puts the stars around their particle", "ts", "middle"),
             f'<rect class="ghost" x="{left}" y="{top}" width="{right - left}" height="{bottom - top}" rx="8" stroke-width="0.5"/>',
             f'<line class="axis" x1="{left + 4}" y1="{cy}" x2="{right - 4}" y2="{cy}"/>',
             f'<line class="axis" x1="{cx}" y1="{top + 4}" x2="{cx}" y2="{bottom - 4}"/>',
             mtext(right - 8, cy - 6, "$p$", "ts", "end"), mtext(cx + 6, top + 18, "$v$"),
             f'<ellipse class="fin b0" cx="{cx}" cy="{cy}" rx="{KERNEL_X}" ry="{KERNEL_V}"/>']
    body.append(text(cx - KERNEL_X + 4, cy + KERNEL_V + 18, "the kernel of the particle", "ts ann", "start"))
    for star in sorted(stars, key=lambda s: (s["first"], -s["mass"])):
        body.append(star_dot(cx, cy, star["position"] * KERNEL_X, star["velocity"] * KERNEL_V, dot_size(star["mass"]), "s1"))
    # the insets: the distance, and the direction
    iw, ih = 146, 92
    ax, ay = left + 8, top + 8
    body.append(f'<rect class="ghost" x="{ax}" y="{ay}" width="{iw}" height="{ih}" rx="6" stroke-width="0.5" fill="none"/>')
    radii = Sampler(kernel_profile, KERNEL_POINTS, KERNEL_RANGE, logarithmic=False)
    px0, px1, py0, py1 = ax + 12, ax + iw - 10, ay + ih - 22, ay + 36
    peak = float(radii.px.max())
    curve = np.stack([px0 + radii.x * (px1 - px0), py0 - radii.px / peak * (py0 - py1)], axis=1)
    body.append(f'<line class="axis" x1="{px0}" y1="{py0}" x2="{px1}" y2="{py0}"/>')
    body.append(polyline(curve, "thin b0"))
    body.append(text(ax + 8, ay + 16, "6D Epanechnikov", "ts ann", "start"))
    body.append(text(ax + 8, ay + 30, "kernel radial profile", "ts ann", "start"))
    body.append(mtext(ax + iw / 2, ay + ih - 6, "distance $r$", "ts", "middle"))
    iw, ih = 100, 80
    bx, by = right - 10 - iw, bottom - 10 - ih
    body.append(f'<rect class="ghost" x="{bx}" y="{by}" width="{iw}" height="{ih}" rx="6" stroke-width="0.5" fill="none"/>')
    ccx, ccy, cr = bx + iw / 2, by + 32, 25
    body.append(f'<circle class="ring" cx="{ccx}" cy="{ccy}" r="{cr}"/>')
    for star in stars[1::3]:
        ux, uy = star["direction"][0], star["direction"][3]
        norm = max(float(np.hypot(ux, uy)), 1e-9)
        body.append(f'<line class="thin b1" x1="{ccx}" y1="{ccy}" x2="{ccx + ux / norm * cr:.1f}" y2="{ccy + uy / norm * cr:.1f}"/>')
        body.append(f'<circle class="s1" cx="{ccx + ux / norm * cr:.1f}" cy="{ccy + uy / norm * cr:.1f}" r="2.4"/>')
    body.append(text(bx + iw / 2, by + ih - 6, "direction", "ts", "middle"))
    notes = [mtext(cx, bottom + 22, "each star is at a distance $r$ from the particle,", "ts", "middle"),
             mtext(cx, bottom + 38, "in the units of its kernel (density $r^5$(1 \u2212 $r^2$)),", "ts", "middle"),
             mtext(cx, bottom + 54, "and in a direction that is the same in all", "ts", "middle"),
             mtext(cx, bottom + 70, "the directions; the first star is at the particle", "ts", "middle")]
    body += notes
    legend_y = bottom + 70 + 28
    body += [f'<circle class="s1" cx="22" cy="{legend_y - 4}" r="4"/>', text(34, legend_y, "a star, larger when more massive"),
             f'<line class="fin b0" x1="262" y1="{legend_y - 4}" x2="290" y2="{legend_y - 4}"/>', text(298, legend_y, "what is sampled"),
             f'<rect class="s3 win" x="430" y="{legend_y - 10}" width="14" height="14" rx="3"/>', text(452, legend_y, "what passes the CMD box")]
    total = legend_y + 20
    return (head(total, "The two samplers of Galaxia: the initial mass sampler and the phase-space sampler",
                 "On the left, the initial mass sampler: the Kroupa initial mass function, in a log-log plot of the number of stars per unit "
                 "of mass against the initial mass, with its mean mass, a shaded range of the masses that can pass the CMD box of the survey, "
                 "and the masses of toy stars drawn from the function in that range. On the right, the phase-space sampler: a plane of a "
                 "position and a velocity, with the kernel of the particle as an ellipse and the toy stars around its center, and two "
                 "insets, the density of the distance from the particle, which grows then falls to zero at the edge of the kernel, and "
                 "the directions, which are the same in all the directions.")
            + "\n".join(body) + "\n</svg>\n")


# -- the isochrone and the CMD box -----------------------------------------------------------------------------------------

# the axis of the masses of the figure of the isochrone, which has a break: the first part goes from the lowest mass to a fraction
# of the last one, and the second from a fraction of the last one to it, where the stars evolve in a range of masses that is too
# small to be seen at the scale of the other (shares of the width of the panel, and the gap of the break, in pixels)
AXIS_FIRST_END, AXIS_SECOND_START, AXIS_SHARES, AXIS_GAP = 0.94, 0.955, (0.60, 0.40), 9
# the range of magnitudes and of colors of the CMD, and the rows of the panels of the isochrone
G_RANGE, COLOR_RANGE = (-3.5, 12.5), (-0.1, 3.1)


def mass_axis(iso, left, right):
    """The function from a mass to the horizontal place of a panel that has the broken axis of the masses (``None`` for a mass
    that the break hides), and the two parts of that axis, as pairs of the masses at the ends of each."""
    last = float(iso.mini[-1])
    first, second = (float(iso.mini[0]), AXIS_FIRST_END * last), (AXIS_SECOND_START * last, last)
    room = right - left - AXIS_GAP
    widths = [room * share for share in AXIS_SHARES]

    def place(mass):
        if mass <= first[1]:
            return left + (mass - first[0]) / (first[1] - first[0]) * widths[0]
        if mass >= second[0]:
            return left + widths[0] + AXIS_GAP + (mass - second[0]) / (second[1] - second[0]) * widths[1]
        return None
    return place, (first, second)


def curve_of(iso, name, parts, place):
    """The polylines of a quantity of the isochrone along the broken axis, one for each part of it, up to the last row of a star."""
    lines = []
    last_star = float(iso.mini[np.nonzero(iso.lum > LUM_NOT_A_STAR)[0][-1]])
    for low, high in parts:
        masses = np.linspace(low, min(high, last_star * (1 - 1e-9)), 400)
        if masses[-1] <= low:
            continue
        lines.append(np.array([[place(m), interpolate(iso, m)[name]] for m in masses]))
    return lines


def isochrone():
    """The figure of the isochrone: the CMD box, which is the one of the survey, the masses that it lets pass and the magnitude
    of a star in the isochrone, and what the isochrone gives of the star apart from its magnitudes."""
    toy = synthesis()
    iso, window = toy.iso, toy.window
    stars = toy_stars()
    top, height = 62, 262
    plot_top, plot_bottom = top + 32, top + height - 44
    sg = lambda g: plot_top + (g - G_RANGE[0]) / (G_RANGE[1] - G_RANGE[0]) * (plot_bottom - plot_top)
    body = []
    # the left panel: the CMD
    left, right = 14, 334
    body += [text((left + right) / 2, 22, "The CMD box", "th", "middle"), text((left + right) / 2, 40, "the same before and after the synthesis", "ts", "middle"),
             f'<rect class="ghost" x="{left}" y="{top}" width="{right - left}" height="{height}" rx="8" stroke-width="0.5"/>']
    x0, x1 = left + 40, right - 12
    sc = lambda c: x0 + (c - COLOR_RANGE[0]) / (COLOR_RANGE[1] - COLOR_RANGE[0]) * (x1 - x0)
    body += [f'<line class="axis" x1="{x0}" y1="{plot_bottom}" x2="{x1}" y2="{plot_bottom}"/>',
             f'<line class="axis" x1="{x0}" y1="{plot_top}" x2="{x0}" y2="{plot_bottom}"/>']
    for g in (-2, 2, 6, 10):
        body.append(f'<line class="axis" x1="{x0 - 4}" y1="{sg(g):.1f}" x2="{x0}" y2="{sg(g):.1f}"/>')
        body.append(text(x0 - 7, float(sg(g)) + 4, f"{g}".replace("-", "\u2212"), "ts", "end"))
    for c in (0.0, 1.0, 2.0, 3.0):
        body.append(f'<line class="axis" x1="{sc(c):.1f}" y1="{plot_bottom}" x2="{sc(c):.1f}" y2="{plot_bottom + 4}"/>')
        body.append(text(float(sc(c)), plot_bottom + 17, f"{c:g}", "ts", "middle"))
    body.append(mtext(x0 + 4, plot_top - 10, "$M_G$, in magnitudes", "ts", "start"))
    body.append(mtext(x1, plot_bottom + 34, "$G_{BP} \u2212 G_{RP}$", "ts", "end"))
    # the box: brighter than the faint limit and between the limits in color, open at the top (the default limit in absolute magnitude
    # is the faint one, and the bright limit of the toy survey is not set)
    box_x0, box_x1 = float(sc(COLOR_LIMITS[0])), float(sc(COLOR_LIMITS[1]))
    body.append(f'<rect class="s3 win" x="{box_x0:.1f}" y="{plot_top}" width="{box_x1 - box_x0:.1f}" height="{sg(window.faint) - plot_top:.1f}"/>')
    body.append(f'<line class="thin b3" x1="{box_x0:.1f}" y1="{sg(window.faint):.1f}" x2="{box_x1:.1f}" y2="{sg(window.faint):.1f}"/>')
    body.append(f'<line class="edge" x1="{x0}" y1="{sg(window.limit):.1f}" x2="{x1}" y2="{sg(window.limit):.1f}"/>')
    # the isochrone, and the stars
    track = np.stack([sc(iso.bp[:-1] - iso.rp[:-1]), sg(iso.g[:-1])], axis=1)
    body.append(f'<clipPath id="clip-cmd"><rect x="{x0}" y="{plot_top}" width="{x1 - x0}" height="{plot_bottom - plot_top}"/></clipPath>')
    body.append('<g clip-path="url(#clip-cmd)">' + polyline(track, "fin b0") + "</g>")
    for star in sorted(stars, key=lambda s: (s["first"], -s["mass"])):
        color = star["values"]["bp"] - star["values"]["rp"]
        classes = "s1" if star["kept"] else "o b1"
        body.append(star_dot(0, 0, float(sc(color)), float(sg(star["values"]["g"])), dot_size(star["mass"]), classes))
    body.append(text(box_x1 + 6, float(sg(window.faint)) - 6, "CMD box", "ts ann", "start"))
    body.append(text(x1, float(sg(window.limit)) + 14, "+ 0.6 magnitude", "ts ann", "end"))
    # the right panel: the magnitude of a star against its initial mass, with the broken axis of the masses
    left, right = 346, 666
    body += [text((left + right) / 2, 22, "The isochrone", "th", "middle"), text((left + right) / 2, 40, "its rows, and what is read between them", "ts", "middle"),
             f'<rect class="ghost" x="{left}" y="{top}" width="{right - left}" height="{height}" rx="8" stroke-width="0.5"/>']
    x0, x1 = left + 12, right - 12
    place, parts = mass_axis(iso, x0, x1)
    body += [f'<line class="axis" x1="{x0}" y1="{plot_bottom}" x2="{x0 + (x1 - x0 - AXIS_GAP) * AXIS_SHARES[0]:.1f}" y2="{plot_bottom}"/>',
             f'<line class="axis" x1="{place(parts[1][0]):.1f}" y1="{plot_bottom}" x2="{x1}" y2="{plot_bottom}"/>']
    break_x = float(x0 + (x1 - x0 - AXIS_GAP) * AXIS_SHARES[0] + AXIS_GAP / 2)
    for dx in (-3, 3):
        body.append(f'<line class="axis" x1="{break_x + dx - 2:.1f}" y1="{plot_bottom + 4}" x2="{break_x + dx + 2:.1f}" y2="{plot_bottom - 4}"/>')
    # the masses that can pass: from the lowest mass of the window to the last row
    wx0, wx1 = float(place(window.low)), float(x1)
    body.append(f'<rect class="s3 win" x="{wx0:.1f}" y="{plot_top}" width="{wx1 - wx0:.1f}" height="{plot_bottom - plot_top}"/>')
    for level, classes in ((window.faint, "thin b3"), (window.limit, "edge")):
        body.append(f'<line class="{classes}" x1="{x0}" y1="{sg(level):.1f}" x2="{x1}" y2="{sg(level):.1f}"/>')
    body.append(f'<line class="edge" x1="{wx0:.1f}" y1="{sg(window.limit):.1f}" x2="{wx0:.1f}" y2="{plot_bottom}"/>')
    # the running minimum of the magnitudes, and the track, in each part of the axis, with the rows (inside the frame of the panel)
    body.append(f'<clipPath id="clip-mass"><rect x="{x0}" y="{plot_top}" width="{x1 - x0}" height="{plot_bottom - plot_top}"/></clipPath>')
    body.append('<g clip-path="url(#clip-mass)">')
    for low, high in parts:
        selected = (iso.mini[:-1] >= low) & (iso.mini[:-1] <= high)
        points = np.stack([[place(m) for m in iso.mini[:-1][selected]], sg(window.running[:-1][selected])], axis=1)
        if len(points) > 1:
            body.append(polyline(points, "thin tri"))
    for line in curve_of(iso, "g", parts, place):
        body.append(polyline(np.stack([line[:, 0], sg(line[:, 1])], axis=1), "fin b0"))
    for m, g in zip(iso.mini[:-1], iso.g[:-1]):
        if place(m) is not None:
            body.append(f'<circle class="row" cx="{place(m):.1f}" cy="{sg(g):.1f}" r="1.3"/>')
    body.append("</g>")
    for star in sorted(stars, key=lambda s: (s["first"], -s["mass"])):
        if place(star["mass"]) is not None:
            classes = "s1" if star["kept"] else "o b1"
            body.append(star_dot(0, 0, float(place(star["mass"])), float(sg(star["values"]["g"])), dot_size(star["mass"]), classes))
    for mass, label in ((0.1, "0.1"), (0.5, "0.5"), (1.0, "1"), (1.31, "1.31"), (1.35, "1.35")):
        body.append(f'<line class="axis" x1="{place(mass):.1f}" y1="{plot_bottom}" x2="{place(mass):.1f}" y2="{plot_bottom + 4}"/>')
        body.append(text(float(place(mass)), plot_bottom + 17, label, "ts", "middle"))
    body.append(mtext(x1, plot_bottom + 34, "initial mass $m$, in solar masses", "ts", "end"))
    body.append(mtext(x0 + 4, plot_top - 10, "$M_G$", "ts", "start"))
    body.append(mtext(wx0 - 4, plot_bottom - 8, f"$m_{{min}}$ = {window.low:.2f}", "ts ann", "end"))
    body.append(mtext(x1 - 4, plot_bottom - 8, f"$m_{{max}}$ = {window.high:.2f}", "ts ann", "end"))
    notes = [mtext(174, top + height + 22, "one box, that of the survey, is used twice: before the", "ts", "middle"),
             mtext(174, top + height + 38, "synthesis its faint limit (+ 0.6) gives $m_{min}$, after it", "ts", "middle"),
             mtext(174, top + height + 54, "the stars inside are kept (dots) and the others are not", "ts", "middle"),
             mtext(506, top + height + 22, "the stars are made between $m_{min}$, under which they", "ts", "middle"),
             mtext(506, top + height + 38, "are too faint, and $m_{max}$, where the isochrone ends,", "ts", "middle"),
             mtext(506, top + height + 54, "and read between two rows of it", "ts", "middle")]
    body += notes
    # the panels of what else the isochrone gives
    row_top, panel_h = top + height + 100, 104
    names = [("lum", "log $L$", "luminosity"), ("teff", "log $T_{eff}$", "temperature"), ("grav", "log $g$", "gravity"),
             ("mact", "$M_{now}$", "present mass")]
    panel_w, gap = 152, 12
    for k, (name, symbol, label) in enumerate(names):
        px = 18 + k * (panel_w + gap)
        body.append(mtext(px + panel_w / 2, row_top - 14, f"{label}, {symbol}", "ts", "middle"))
        body.append(f'<rect class="ghost" x="{px}" y="{row_top}" width="{panel_w}" height="{panel_h}" rx="8" stroke-width="0.5"/>')
        qx0, qx1 = px + 38, px + panel_w - 10
        qtop, qbottom = row_top + 12, row_top + panel_h - 18
        place_q, parts_q = mass_axis(iso, qx0, qx1)
        lines = curve_of(iso, name, parts_q, place_q)
        values = np.concatenate([line[:, 1] for line in lines])
        low_v, high_v = float(values.min()), float(values.max())
        pad = (high_v - low_v) * 0.08
        sq = lambda v: qbottom - (v - (low_v - pad)) / (high_v - low_v + 2 * pad) * (qbottom - qtop)
        wq = float(place_q(window.low))
        body.append(f'<rect class="s3 pale" x="{wq:.1f}" y="{qtop}" width="{qx1 - wq:.1f}" height="{qbottom - qtop}"/>')
        body.append(f'<line class="axis" x1="{qx0}" y1="{qbottom}" x2="{qx1}" y2="{qbottom}"/>')
        body.append(f'<line class="axis" x1="{qx0}" y1="{qtop}" x2="{qx0}" y2="{qbottom}"/>')
        for v in (low_v, high_v):
            body.append(f'<line class="axis" x1="{qx0 - 3}" y1="{sq(v):.1f}" x2="{qx0}" y2="{sq(v):.1f}"/>')
            body.append(text(qx0 - 5, float(sq(v)) + 4, f"{v:.1f}".replace("-", "\u2212"), "ts", "end"))
        for line in lines:
            body.append(polyline(np.stack([line[:, 0], sq(line[:, 1])], axis=1), "fin b0"))
        for star in stars:
            if place_q(star["mass"]) is not None:
                body.append(star_dot(0, 0, float(place_q(star["mass"])), float(sq(star["values"][name])), 2.4, "s1"))
    legend_y = row_top + panel_h + 32
    body += [f'<circle class="s1" cx="22" cy="{legend_y - 4}" r="4"/>', text(34, legend_y, "a star that the box keeps"),
             f'<circle class="o b1" cx="214" cy="{legend_y - 4}" r="4"/>', text(226, legend_y, "a star that it leaves out"),
             f'<circle class="row" cx="408" cy="{legend_y - 4}" r="2"/>', text(418, legend_y, "a row of the isochrone")]
    second = legend_y + 26
    body += [f'<line class="thin b3" x1="14" y1="{second - 4}" x2="40" y2="{second - 4}"/>', text(48, second, "the faint limit of the box"),
             f'<line class="edge" x1="214" y1="{second - 4}" x2="240" y2="{second - 4}"/>', text(248, second, "that limit + 0.6 magnitude"),
             f'<line class="thin tri" x1="418" y1="{second - 4}" x2="444" y2="{second - 4}"/>', text(452, second, "brightest magnitude so far")]
    total = legend_y + 50
    return (head(total, "An isochrone of Galaxia: the CMD box and what the stars read from it",
                 "On the left, the color-magnitude diagram of a 4 gigayear isochrone of the library, with the color-magnitude box of a "
                 "toy survey, shaded, and toy stars inside it and outside it. On the right, the absolute magnitude G against the initial "
                 "mass, with a break in the axis of the masses; the faint limit of the box becomes the lowest mass that can pass, and the "
                 "isochrone ends at the highest. Below, the luminosity, the temperature, the gravity and the present mass against the "
                 "initial mass, which are interpolated linearly between the rows, and the same toy stars.")
            + "\n".join(body) + "\n</svg>\n")


def figures():
    """The figures of the documentation: their file names, and what they hold."""
    return {"sps_steps.svg": steps(), "sps_samplers.svg": samplers(), "sps_isochrone.svg": isochrone()}


def main():
    STATIC.mkdir(parents=True, exist_ok=True)
    for name, svg in figures().items():
        (STATIC / name).write_text(svg, encoding="utf-8")
        print(f"wrote {STATIC / name}")


if __name__ == "__main__":
    main()
