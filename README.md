# py-Galaxia-ananke

[![PyPI - Version](https://img.shields.io/pypi/v/galaxia_ananke)](https://pypi.org/project/galaxia-ananke/)
[![CI](https://github.com/athob/py-Galaxia-ananke/actions/workflows/ci.yml/badge.svg?branch=develop)](https://github.com/athob/py-Galaxia-ananke/actions/workflows/ci.yml)
[![Documentation Status](https://readthedocs.org/projects/py-galaxia-ananke/badge/?version=latest)](https://py-galaxia-ananke.readthedocs.io/en/latest/?badge=latest)
[![DOI](https://zenodo.org/badge/501369954.svg)](https://zenodo.org/badge/latestdoi/501369954)
[![License](https://img.shields.io/badge/license-AGPL--3.0--or--later-blue.svg)](https://github.com/athob/py-Galaxia-ananke/blob/main/LICENSE)
[![OpenSSF Best Practices](https://www.bestpractices.dev/projects/17109/badge)](https://www.bestpractices.dev/projects/17109)
[![Slack](https://img.shields.io/badge/slack-chat-green.svg)](https://join.slack.com/t/ananke-users/shared_invite/zt-37wmyn7ki-kmroxUul2W_VdFlEt0qCig)

Python wrapper for a modified version of Galaxia ([Sharma et al. 2011](http://ascl.net/1101.007)), to be used by [py-ananke](https://github.com/athob/py-ananke).

## Getting started

`py-Galaxia-ananke` is compatible with Python versions 3.9 to 3.14 (see Requirements below). The project is organized into three branches: [main](https://github.com/athob/py-Galaxia-ananke/tree/main), [stable](https://github.com/athob/py-Galaxia-ananke/tree/stable), and [develop](https://github.com/athob/py-Galaxia-ananke/tree/develop). The main branch contains the latest released version, while the stable and develop branches host versions currently in development, with stable being the most recent stable version. `py-Galaxia-ananke` is linked to a separate repository hosting the C++ backend software, [`Galaxia-ananke`](https://github.com/athob/Galaxia-ananke), a modified version of [`Galaxia`](http://ascl.net/1101.007). It is worth noting that [`Galaxia-ananke`](https://github.com/athob/Galaxia-ananke) incorporates several pre-installed photometric systems, represented by sets of isochrones generated from the [CMD web interface](http://stev.oapd.inaf.it/cgi-bin/cmd) (commonly referred to as Padova isochrones). Among the available options are HST, GAIA, Euclid, Rubin, JWST & Roman.

### Installation

`py-Galaxia-ananke` is available on the PyPI, so it may be installed using the command:

```bash
pip install galaxia_ananke
```

Alternatively, if you wish to run the latest version on the repository, you can use the following pip command, which pulls it directly from the repository's main branch:

```bash
pip install git+https://github.com/athob/py-Galaxia-ananke@main
```

You may also change the branch to use in the above command by replacing the `main` that follows the `@` symbol. If you prefer, you may clone the repository to your local machine and then install `py-Galaxia-ananke` using the following pip command, which installs it from your local copy of the repository:

```bash
git clone https://github.com/athob/py-Galaxia-ananke
cd py-Galaxia-ananke
pip install .
```

Please note that the command with flag `pip install . --no-cache-dir` may be necessary due to some dependencies issues.

<!-- ***Warning: DO NOT download the repository as a ZIP archive with intention to install it this way, the installation requires the git set up of the repository to propertly install its submodule dependencies.*** -->

After installation, the module can be imported in Python under the name `galaxia_ananke` and be ran as such.

#### With uv

`uv` builds `galaxia_ananke` in a temporary environment, which it deletes afterwards, and the build puts the backend in the environment that it runs in: the installation completes, and importing the package then fails with the `AssertionError` described in [Troubleshooting installation](#troubleshooting-installation). To have the backend built for the environment to install into, give the path of that environment (the one that `sys.prefix` gives in it) in the environment variable `ANANKE_SYSTEM_PREFIX`:

```bash
ANANKE_SYSTEM_PREFIX=/path/to/environment uv pip install --python /path/to/environment/bin/python galaxia_ananke
```

`uv` also keeps the wheel that it builds, and installs it in another environment without building it again: that environment has no backend, even with `ANANKE_SYSTEM_PREFIX` set. Before installing in another environment, remove that wheel from the cache of `uv`:

```bash
uv cache clean galaxia-ananke
```

If the package is already installed in an environment that has no backend (the import fails with the `AssertionError`), clear the cache as above and install again over it: `uv` does nothing for a package that is installed unless it is told to reinstall it.

```bash
ANANKE_SYSTEM_PREFIX=/path/to/environment uv pip install --reinstall --python /path/to/environment/bin/python galaxia_ananke
```

These steps were checked with `uv pip install` (uv 0.13.9, Python 3.14.10); the other commands of `uv` that install packages were not.

### Requirements

Python 3.9 to 3.14 (3.15 waits for pandas 3, which vaex 4.20 requires from that version), on a Unix system: Windows is not supported. Installing `py-Galaxia-ananke` builds its C++ backend, [`Galaxia-ananke`](https://github.com/athob/Galaxia-ananke), but the package does not carry that source: the installation fetches it from GitHub (it is a git submodule of this repository, pinned to one commit). It therefore needs network access and git, as well as GNU make (4.2 or later) and g++ (8.5 or later) to build it. The `Galaxia-ananke` repository is large, about 7.4 GB at the time of writing (most of it is data, such as the isochrones), and the installation copies its data into a cache directory under `sys.prefix`: make sure that there is enough free disk space before installing.

The backend has a version of its own, tied to the tags of its git repository. Its executable, `galaxia`, is not one of the commands that the installation makes available: it is in the `bin` directory of the cache (`.cache/galaxia_ananke/bin` under `sys.prefix`, or under the path that `ANANKE_SYSTEM_PREFIX` gives), and `<path_to_galaxia_bin>/galaxia --version` prints the version. A version of `py-Galaxia-ananke` builds the commit of the backend that it pins, so that version says which one was built.

### Troubleshooting installation

You may find yourself in a situation after installation where importing the package module errors out in an `AssertionError`. The installation compiles and installs the backend C++ submodule Galaxia-ananke which is required, this `AssertionError` means that process failed in some way at installation. When installing the Galaxia-ananke submodule, `galaxia_ananke`'s setup write log files in a cache location. The `AssertionError` at import that calls for the missing Galaxia executable gives the `bin` path where that executable should be located. The parent directory for that `bin` path should contain also a `log` directory, where those log files can be found and can help troubleshooting the missing executable. Below are some potential situations:

#### Galaxia-ananke submodule didn't pull appropriately

The installation of `galaxia_ananke` is supposed to automatically pull the Galaxia-ananke git submodule. However, if the directory of that submodule is empty, it means that the pull failed. Try to manually run `git submodule update --init` from the root of this repository before installing.

#### build-aux/install-sh: Permission denied

In the log files, check if `Galaxia-make-install.log` contains a mention regarding a file named `build-aux/install-sh` with permission denied. This file is an executable ran by the installer, and it may need executable permission to be ran. It is located in the `Galaxia-ananke` submodule.

#### no writing permission in sys.prefix directory

When you run in a python terminal the following `import sys; sys.prefix`, the resulting path is the path of the directory where the Galaxia-ananke cached data is meant to be stored. If this directory doesn't have write permission, the installation will not complete. It is ideal to let the installation use that directory, so troubleshooting that missing write permission should be the priority. That said in last resort, it is possible to set a custom prefix directory by exporting its full path in the environment variable `ANANKE_SYSTEM_PREFIX`.

#### Installed with uv, or from a wheel built before

The backend is built when the installer builds the wheel, in the environment where the installer builds it. `uv` builds in a temporary environment, and `uv` and `pip` install a wheel that they built before, from their cache, without building it again: in both cases the environment that the package is installed in has no backend. For `uv`, see [With uv](#with-uv). For `pip`, `pip install --no-cache-dir --force-reinstall` builds the wheel again, over the installation that has no backend: without `--force-reinstall`, pip finds the package installed and does nothing.

## Usage

Visit the [jupyter](https://github.com/athob/py-Galaxia-ananke/tree/main/jupyter) directory for example uses, and the [documentation](https://py-galaxia-ananke.readthedocs.io) for the API reference and for the [isochrone library](https://py-galaxia-ananke.readthedocs.io/en/latest/isochrones/): its photometric systems, how they were made and what to know of them.

## What's under the hood

`py-Galaxia-ananke` wraps [Galaxia-ananke](https://github.com/athob/Galaxia-ananke), the C++ program that makes the stars: a modified version of [Galaxia](http://ascl.net/1101.007) ([Sharma et al. 2011](https://scixplorer.org/abs/2011ApJ...730....3S)). The program takes the particles of a simulated galaxy, each of which stands for a whole population of stars, and gives back individual stars with their positions, velocities, ages, metallicities and magnitudes. The Python side prepares what the program reads (the files of the particles and of their kernels, and its parameters), runs it, and turns what it writes into the HDF5 files of the output. This section says how the stars are made.

### Stellar Population Synthesis

A star particle of a simulation does not hold stars: it holds the mass of a population that formed together, so all of its stars have the age and the metallicity of the particle, and what differs from one star to the next is its initial mass, and where it is. Galaxia makes the stars of a population one particle at a time, in the six steps of the first figure. The first three are the steps of one sampler, that of the initial masses, the fourth is a second sampler, that of the phase-space positions, and the last two read the isochrone and apply the limits of the survey. They are described after the figures, in the order that Galaxia goes through them, with the numbers that it uses.

![The six steps that Galaxia makes of a star particle: the pre-synthesis CMD filter, the population size and the mass sampling, which are the steps of the initial mass sampler, then the phase-space sampling, the isochrone interpolation and the post-synthesis CMD filter, with the parameters that set them](https://raw.githubusercontent.com/athob/py-Galaxia-ananke/main/docs/source/_static/sps_steps.svg)

*What Galaxia does with a star particle. The particle gives its position and velocity, its initial mass, its age and its metallicity, and the survey gives the photometric systems, the limits of its CMD box and the sampling factor. The steps in the dotted frame make the initial mass sampler. Each kind of step has its color: the filters (steps 1 and 6) are amber, the population size (2) is pink, the samplers (3 and 4) are purple, and the interpolation (5) is teal.*

What a particle gives is its position `pos3` (kpc) and velocity `vel3` (km/s), its initial mass `massinit` (solar masses, not the present-day mass that the kernels are made with), its age `age` (the decimal logarithm of the age in years), and its metallicity `feh`, and its size in position (kpc) and in velocity (km/s), which are its kernel. Particles that are given kernels of one size only (in position) have `hdim` equal to 3, and those with the two sizes have it equal to 6: it is the dimension of the space where the stars are spread.

**The CMD box.** The survey keeps the stars that are inside one box of the color-magnitude diagram, which is made of the limits in apparent magnitude (`app_mag_lim_lo`, `app_mag_lim_hi`), in color (`color_lim_lo`, `color_lim_hi`) and in absolute magnitude (`abs_mag_lim_lo`, `abs_mag_lim_hi`) of the bands `cmd_magnames`, of the first photometric system of `photo_sys`. Galaxia uses this one box twice: before the synthesis, to decide which masses are worth making (step 1), and after it, to keep the stars that are inside (step 6). The second figure shows both on an isochrone.

![The two samplers of Galaxia: the initial mass sampler, which draws the masses from the Kroupa initial mass function between the masses that the pre-synthesis CMD filter gives, and the phase-space sampler, which draws a distance and a direction in the kernel of the particle](https://raw.githubusercontent.com/athob/py-Galaxia-ananke/main/docs/source/_static/sps_samplers.svg)

*The two samplers, with a toy particle of $10^4$ solar masses at a distance of 1 kpc, and the survey of the figure of the isochrone. Left, the initial mass sampler: the masses are drawn from the initial mass function between $m_\mathrm{min}$ and $m_\mathrm{max}$, here 0.60 and 1.36 solar masses, which is the fraction $f$ = 0.08 of the function, so the particle makes about 2,000 stars. Right, the phase-space sampler: the stars are spread in the kernel of the particle, here with kernels of 6 dimensions (`hdim` 6), seen in the plane of one position and one velocity, with a distance and a direction that are drawn independently. The numbers are those of the code that draws the figure, which is a port of the samplers of Galaxia.*

### The initial mass sampler

**1. Pre-synthesis CMD filter.** For each photometric system, Galaxia has isochrones on a grid of ages and metallicities. A particle is given the isochrone of the grid point that is the nearest to its age and to its `feh`: nothing is interpolated between two of them. An isochrone lists, in order of their initial masses, the stars that are still alive at its age, with their magnitudes. Two masses limit those that Galaxia makes. The upper one, $m_\mathrm{max}$, is the initial mass of the last row of the isochrone. That row is not a star: it stands for the remnants (its luminosity is too low for any survey), and its mass is above that of the last star that is alive (by a few percent at most), since heavier stars have finished their life and the isochrone says nothing of them. The lower one, $m_\mathrm{min}$, is the mass under which a star is too faint for the box, and it is set particle by particle. The faintest absolute magnitude that a star of the particle can have is the smaller of the limit `abs_mag_lim_hi` and of `app_mag_lim_hi` minus the smallest distance modulus that a star of the particle can have (the one of the closest distance that its kernel reaches, which is the distance of the particle minus the kernel size in position, and not less than 10 pc), and 0.6 magnitude is added to it, a margin that is fixed in the code, which makes the range of masses a little wider than the limit needs: the stars that it adds, which are fainter than the limit, are made, counted in $N$ and then removed by step 6. The magnitude of the isochrone in the band of the selection is made monotonic (a star of a higher mass is never fainter than one of a lower mass: the running minimum of the magnitudes, which the second figure draws), and $m_\mathrm{min}$ is the mass at which that sequence crosses the faintest magnitude. A particle is left out altogether when no star of its kernel can be in the shell of distances `r_min` to `r_max` (in kpc, from the observer): the survey that Galaxia makes is of the whole sky, as the other geometries are not implemented yet.

**2. Population size.** A population of initial mass $m$ holds, on average, $m / \langle m \rangle$ stars, where $\langle m \rangle$ is the mean mass of the initial mass function, 0.38 solar masses (see below). Only those between $m_\mathrm{min}$ and $m_\mathrm{max}$ are made, and they are the fraction $f$ of the stars of the function that has such masses: the stars that are too faint would never be kept, and are not made. The number of stars of the particle is

$$
N = \frac{m}{\langle m \rangle}\, f\, s, \qquad
f = \frac{\int_{m_\mathrm{min}}^{m_\mathrm{max}} \xi(m)\, \mathrm{d}m}{\int_{0.01}^{120} \xi(m)\, \mathrm{d}m}
$$

where $s$ is the sampling factor that the run gives to the generation (`sampling_factor` is the one of the whole survey, and it is divided among the generations) and $\xi$ is the initial mass function. $N$ is rounded to the nearest integer, and not drawn, so that a particle makes the same number of stars whatever the seed (with one generation, none when $N < 0.5$). The generations share the stars of a particle without any left over: the generation $g$ makes $\mathrm{round}((g+1)N) - \mathrm{round}(gN)$ stars, so that the generations $0$ to $G-1$ together make $\mathrm{round}(GN)$, which is what one generation with a sampling factor $G$ times larger makes.

**3. Mass sampling.** The initial mass function is that of [Kroupa](https://scixplorer.org/abs/2001MNRAS.322..231K) in three pieces, between 0.01 and 120 solar masses,

$$
\xi(m) \propto
\begin{cases}
m^{-0.3}            & 0.01 \le m < 0.08 \\
0.08\, m^{-1.3}     & 0.08 \le m \le 0.5 \\
0.04\, m^{-2.3}     & 0.5 < m \le 120
\end{cases}
$$

normalized to a total of 1. It is tabulated on 10,000 points that are equally spaced in the logarithm of the mass, and its cumulative distribution is that of the trapezoid rule. The mass of a star is drawn by taking a number $u$ uniformly between the values of the cumulative distribution at $m_\mathrm{min}$ and at $m_\mathrm{max}$, and by reading the mass at which the distribution has that value, interpolating linearly between the points. All the masses of a particle are independent draws, and none of them is below $m_\mathrm{min}$ or above $m_\mathrm{max}$. This is the first sampler of the second figure.

### The phase-space sampler

**4. Phase-space sampling.** A star has the age, the metallicity and the abundances of the particle, with no spread. Its position is that of the particle plus an offset, and, when `hdim` is 6, so is its velocity. The offset comes from the kernel of the particle, with two independent draws: a direction, drawn uniformly in the space of `hdim` dimensions (by normalizing a vector of gaussian numbers), and a relative radius $x$ between 0 and 1, drawn from a density proportional to $x^{d-1} (1 - x^2)$, where $d$ is `hdim`: $x^5 (1 - x^2)$ with 6 dimensions, as in the inset of the second figure, and $x^2 (1 - x^2)$ with 3. The position of the star is then displaced by the kernel size in position times $x$ times the first three components of the direction, and, with `hdim` equal to 6, the velocity by the kernel size in velocity times $x$ times the last three. This density is the one that makes the stars follow an Epanechnikov kernel in the `hdim` dimensions of the kernel, whose density is proportional to $1 - x^2$ inside a ball, when the direction is isotropic and independent of the radius: the radius then has the density of the volume of the shells of the ball, $x^{d-1}\, \mathrm{d}x$, times $1 - x^2$. Seen in the plane of one position and one velocity, as in the figure, the stars fill the ellipse of the kernel, with a density that decreases from its center. Positions and velocities are those relative to the observer, whose position and velocity `rSun0`, `rSun1`, `rSun2` and `vSun0`, `vSun1`, `vSun2` give (by default, those of the Sun in the galactocentric frame of astropy). In the first generation (and only in it), a particle can also have one star that is not displaced (the `partid` of the output is 0 for it and 1 for the others), so that its own position is sampled: the first star that is drawn and that passes the limits of the survey (step 6) is replaced by a copy of it, with the same mass, that is put at the position and the velocity of the particle, with its magnitudes made again for that distance, and the copy is kept if it passes the limits too. If it does not, the star that was drawn is kept, and the next star that is drawn is the one that is tried again.

### The isochrone and the limits

![An isochrone of the Padova library for Gaia DR2 at 4 Gyr: the CMD box and its faint limit, how that limit gives the lowest mass that is made, and the way that the magnitudes, and the luminosity, the temperature, the gravity and the present-day mass of a star are read between the rows of the isochrone](https://raw.githubusercontent.com/athob/py-Galaxia-ananke/main/docs/source/_static/sps_isochrone.svg)

*An isochrone and the CMD box, for the toy particle of the figure of the samplers. Top left, the isochrone in the color-magnitude diagram, with the box and the stars that it keeps (dots) and leaves out (circles). Top right, the same in absolute magnitude against initial mass: the faint limit of the box, plus 0.6 magnitude, crosses the running minimum of the magnitudes at $m_\mathrm{min}$, and the stars are made up to $m_\mathrm{max}$, where the isochrone ends. Bottom, the other properties that are read between rows, with the stars of the toy particle. The isochrone is the one of the Padova library for Gaia DR2 at solar metallicity (Z = 0.016) and 4 Gyr: the script of the figure reads it from the library in the `Galaxia-ananke` submodule when that is checked out, and otherwise from the excerpt of the same rows that the repository keeps, `docs/data/isochrone_gaia_dr2.dat`.*

**5. Isochrone interpolation.** The magnitudes of a star are read from the isochrone of its particle, at its initial mass $m$. The first photometric system of `photo_sys` is the one that the survey is made with: its isochrone gives, with the survey, the three bands of the selection (the magnitude and the two bands of the color of `cmd_magnames`), which is what the limits of the next step need. Once the survey is made, the stars are given their magnitudes in every band of every photometric system, the first one included, from the isochrone of each system that is nearest to the age and the metallicity of the star, at its initial mass and by the same interpolation. Two neighbouring rows of the isochrone, of masses $m_i < m < m_{i+1}$, give the absolute magnitude $M$ by an interpolation in flux, and not in magnitude:

$$
M = -2.5 \log_{10}\left[ (1 - t)\, 10^{-0.4\, M_i} + t\, 10^{-0.4\, M_{i+1}} \right], \qquad t = \frac{m - m_i}{m_{i+1} - m_i}
$$

The luminosity, the effective temperature, the gravity and the present-day mass of the star are interpolated linearly between the same two rows. A star whose mass is between the last star of the isochrone and its last row is a remnant, and takes all the values of that last row, whose magnitudes are too faint for any survey: it is made, and counted in $N$, but no survey keeps it. The magnitudes that the output holds are these absolute magnitudes. The survey itself compares the apparent magnitude of the three bands of its selection to its limits, which is the absolute magnitude plus the distance modulus $\mu = 5 \log_{10}(100\, d)$, where $d$ is the distance in kpc between the star and the observer: $\mu$ is in the output, as `dmod`, with `rad` the distance, so that the apparent magnitude of a band is its absolute magnitude plus `dmod`. There is no extinction here and no photometric error (`photo_error` is left at 0), so the limits of the next step are those of magnitudes without them.

**6. Post-synthesis CMD filter.** A star is written to the output when it passes all the limits of the CMD box, which are tested as the star is made (a star that fails is gone, and its mass is not given to another): its apparent magnitude in the band of the selection is between `app_mag_lim_lo` and `app_mag_lim_hi`, its color (the difference of the two other bands of `cmd_magnames`) is between `color_lim_lo` and `color_lim_hi`, its absolute magnitude is between `abs_mag_lim_lo` and `abs_mag_lim_hi`, and its distance from the observer is greater than `r_min` and not more than `r_max`. By default the limits in apparent magnitude and in color are wide enough to keep everything, the absolute magnitude is at most 20, and the shell goes from 0 to 500 kpc. The sky is the whole sky, as the other geometries are not implemented yet.

The randomness of a run comes from one seed, `rand_seed`, that each generation shifts by its number, so that two generations do not draw the same stars and a run draws the same ones again.

## Citing

If you use py-Galaxia-ananke in your work, please cite, in this order:

1. The py-ananke article ([Thob et al. 2024](https://doi.org/10.21105/joss.06234)): this is the main citation. GitHub's "Cite this repository" button gives it in the usual formats, from [`CITATION.cff`](https://github.com/athob/py-Galaxia-ananke/blob/main/CITATION.cff).
2. The Zenodo record of py-Galaxia-ananke itself ([10.5281/zenodo.13942945](https://doi.org/10.5281/zenodo.13942945)). The article alone could suggest that the whole py-ananke pipeline was used; this one makes clear that py-Galaxia-ananke was the software. That DOI stands for all versions; each release also has a DOI of its own on Zenodo, which is the one to cite to name the version you used.
3. Galaxia ([Sharma et al. 2011](https://doi.org/10.1088/0004-637X/730/1/3), also [ASCL 1101.007](http://ascl.net/1101.007)), of which Galaxia-ananke, the C++ code this package wraps, is a modified version.

## Contributing

Bug reports and feature requests go to the [issue tracker](https://github.com/athob/py-Galaxia-ananke/issues), which has a form for each. Contributions are welcome: [CONTRIBUTING.md](https://github.com/athob/py-Galaxia-ananke/blob/main/CONTRIBUTING.md) says how to set up a copy, what the automatic checks do and how releases work, and everyone taking part is expected to follow the [code of conduct](https://github.com/athob/py-Galaxia-ananke/blob/main/CODE_OF_CONDUCT.md). Please report security problems privately, as described in [SECURITY.md](https://github.com/athob/py-Galaxia-ananke/blob/main/SECURITY.md).

## License

py-Galaxia-ananke is licensed under the GNU Affero General Public License v3.0 or later: see [LICENSE](https://github.com/athob/py-Galaxia-ananke/blob/main/LICENSE) and [COPYRIGHT](https://github.com/athob/py-Galaxia-ananke/blob/main/COPYRIGHT). Galaxia-ananke, the C++ code the package builds, is licensed under the GNU Affero General Public License v3.0 too: see [its repository](https://github.com/athob/Galaxia-ananke).
