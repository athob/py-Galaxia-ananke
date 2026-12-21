# py-Galaxia-ananke

[![PyPI - Version](https://img.shields.io/pypi/v/galaxia_ananke)](https://pypi.org/project/galaxia-ananke/)
[![CI](https://github.com/athob/py-Galaxia-ananke/actions/workflows/ci.yml/badge.svg?branch=develop)](https://github.com/athob/py-Galaxia-ananke/actions/workflows/ci.yml)
[![Documentation Status](https://readthedocs.org/projects/py-galaxia-ananke/badge/?version=latest)](https://py-galaxia-ananke.readthedocs.io/en/latest/?badge=latest)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.13942945.svg)](https://doi.org/10.5281/zenodo.13942945)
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

If you install into a second environment, `pip` may reuse a wheel that it built and cached for another one, which has no backend: see [Installed with uv, or from a wheel built before](#installed-with-uv-or-from-a-wheel-built-before) for what to do then.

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

Python 3.9 to 3.14 (with pandas 2 or 3: vaex 4.20 takes pandas 3.1 or later on 3.15 and below 3 on the other Pythons), on a Unix system: Windows is not supported. Installing `py-Galaxia-ananke` builds its C++ backend, [`Galaxia-ananke`](https://github.com/athob/Galaxia-ananke), but the package does not carry that source: the installation fetches it from GitHub (it is a git submodule of this repository, pinned to one commit). It therefore needs network access and git, as well as GNU make (4.2 or later) and g++ (8.5 or later) to build it. The `Galaxia-ananke` repository is large, about 7.4 GB at the time of writing (most of it is data, such as the isochrones), and the installation copies its data into a cache directory under `sys.prefix`: make sure that there is enough free disk space before installing.

Python 3.15 is allowed but not supported yet ([issue 9](https://github.com/athob/py-Galaxia-ananke/issues/9) follows what it waits for). To install the package on it, `pip` builds `h5py` from source, which needs the HDF5 library with its headers (the package `libhdf5-dev` on Debian and Ubuntu) and a C compiler, and `dill` has to come from its git master, where `code.co_lnotab` is handled: `pip install git+https://github.com/uqfoundation/dill.git`.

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

`py-Galaxia-ananke` wraps [Galaxia-ananke](https://github.com/athob/Galaxia-ananke), the C++ backend pipeline that makes the stars: a modified version of [Galaxia](http://ascl.net/1101.007) ([Sharma et al. 2011](https://scixplorer.org/abs/2011ApJ...730....3S)). The backend pipeline takes the particles of a simulated galaxy, each of which stands for a whole population of stars, and gives back individual stars with their positions, velocities, ages, metallicities and magnitudes. The Python side prepares what the backend pipeline reads (the files of the particles and of their kernels, and its parameters), runs it, and turns what it writes into the HDF5 files of the output. This section says how the stars are made, and what the files of the output hold.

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

The luminosity, the effective temperature, the gravity and the present-day mass of the star are interpolated linearly between the same two rows, in the isochrone of the first photometric system (the other systems only add their magnitudes). A star whose mass is between the last star of the isochrone and its last row is a remnant, and takes all the values of that last row, whose magnitudes are too faint for any survey: it is made, and counted in $N$, but no survey keeps it. The magnitudes that the output holds are these absolute magnitudes. The survey itself compares the apparent magnitude of the three bands of its selection to its limits, which is the absolute magnitude plus the distance modulus $\mu = 5 \log_{10}(100\, d)$, where $d$ is the distance in kpc between the star and the observer: $\mu$ is in the output, as `dmod`, with `rad` the distance, so that the apparent magnitude of a band is its absolute magnitude plus `dmod`. There is no extinction here and no photometric error (`photo_error` is left at 0), so the limits of the next step are those of magnitudes without them.

**6. Post-synthesis CMD filter.** A star is written to the output when it passes all the limits of the CMD box, which are tested as the star is made (a star that fails is gone, and its mass is not given to another): its apparent magnitude in the band of the selection is between `app_mag_lim_lo` and `app_mag_lim_hi`, its color (the difference of the two other bands of `cmd_magnames`) is between `color_lim_lo` and `color_lim_hi`, its absolute magnitude is between `abs_mag_lim_lo` and `abs_mag_lim_hi`, and its distance from the observer is greater than `r_min` and not more than `r_max`. By default the limits in apparent magnitude and in color are wide enough to keep everything, the absolute magnitude is at most 20, and the shell goes from 0 to 500 kpc. The sky is the whole sky, as the other geometries are not implemented yet.

The randomness of a run comes from one seed, `rand_seed`, that each generation shifts by its number, so that two generations do not draw the same stars and a run draws the same ones again.

### Output catalogue

A run gives back a catalogue: one HDF5 file for each partition of the stars, and all of them together are the output, which `Output` opens as a single catalogue. They are the files to deliver. The other files of the pipeline are intermediary files, which it needs to work and which can be ignored when a catalogue is delivered: the stellar population synthesis (the backend pipeline) writes the stars of each generation in a file of its own (an `.ebf` file), and the catalogue assembly makes the HDF5 files from them. The figure below follows the stars from the first to the second with a toy example, and shows how the work is shared and which parameters of `make_survey` set it. The paragraphs after it describe each part, and a second figure comes before those that describe what an HDF5 file holds.

![A toy example of the three steps from the intermediary files to the catalogue, with three generations of eight stars, a partitioning rule of the user that gives each star one of three partitions or leaves it out: the stellar population synthesis makes the generations in processes of its own, all at once; the catalogue assembly partitions the stars, writes the files and runs the post-processing pipelines in tasks that the workers share; each HDF5 file has the stars of every generation, starting with another one](https://raw.githubusercontent.com/athob/py-Galaxia-ananke/main/docs/source/_static/output_chain.svg)

*From the intermediary files to the catalogue, with a toy example: three generations of eight stars, and a `partitioning_rule` callable that the user may supply and that gives each star one of three partitions (or leaves it out, when the partition is negative). Its three frames have the colors of the three boxes at the top of the next figure. The stellar population synthesis makes the generations in processes of its own, all at once. The catalogue assembly then partitions the stars, writes the HDF5 files and runs the post-processing pipelines, in tasks that at most `max_pp_workers` workers share at a time. A file takes the generations in turn, from another one each time, and the width of its blocks is the number of stars that it has of each.*

**The intermediary files.** The backend pipeline writes one `.ebf` file for each generation, in the output directory of the survey, named after the survey, the input and the number of the generation: `<survey>.<input>.<generation>.ebf`, where the name of the survey and the one of the input are each followed by an underscore and the first seven characters of their hash when `append_hash` is true, which is the default. A star that the survey keeps (step 6) is written with its position, velocity and distance, its initial mass, age and metallicity, the indices of its parent particle, of its partition and of the population of its parent, and the other properties of the particle that the input has, if any (the formation distance and the abundances). Once the stars are made, the backend pipeline reads their initial mass, age and metallicity back, and appends what the isochrones give (step 5): the luminosity, temperature, gravity and present mass of the star and the mass at the tip of the red giant branch, which the isochrone of the first photometric system gives, and its magnitudes, one for each band of each photometric system of the survey. The file also holds the log of the synthesis and, for each photometric system, the description of its isochrones. Besides them, the pipeline keeps the file `<survey>.<input>.state` in the same directory, the record of the last step that is done, which a survey that is run again reads to skip the steps that are done when it caches its results. Neither the `.ebf` files nor this one is needed to use the catalogue: the HDF5 files hold the logs of the `.ebf` files, in an attribute, and the data of the parent particles, in a group.

**The partitions.** A partition is a set of stars that has a file of its own. By default, a star is in the partition of its parent particle, which the key `partitionid` of the particles gives (0 for all of them if there is none, which makes a single partition). To partition the stars however you wish more finely, you may supply a `partitioning_rule` callable to `make_survey`: a function of your own that takes the table of the stars and returns an integer for each row, which is the partition of that star. It is applied to the intermediary files, before the post-processing, so it can use the columns that these have (those of the table below that the synthesis makes, the magnitudes, and the optional properties of the particles), and not those that the assembly adds. A negative number leaves the star out of the catalogue. When there is a rule, the stars are also sorted by their partition in the intermediary files, and the log of each of them then says that Python modified it. The HDF5 file of a partition is named `<survey>.<input>.<partition>.h5`, in the same directory and with the same names as above, with the number of the partition padded with zeros to the number of digits of the largest one. Its rows are the stars of the partition from the files of all the generations, those of one generation together, and the generation that comes first depends on the position of the partition among all of them. A survey that makes no star has an empty catalogue, in the single file of the partition -1, which has the same columns and no row, and it warns of it. The catalogue that `Output` gives is all the files together.

**The workers.** The stellar population synthesis and the catalogue assembly do not share their work in the same way. The synthesis is run once for each generation, all the commands being started at once: `n_gens` (a number, or the numbers of the generations) sets how many there are, `sampling_factor` is shared among them (each draws the fraction of it that is one over the number of generations), and `max_gen_workers` does not limit them yet (it is not implemented, and `make_survey` warns when it is given). Each photometric system after the first one is then appended to the intermediary files, one system after the other, with one command for each file, all started at once too. The assembly shares its work among a pool of `max_pp_workers` processes (1 by default), which take the tasks as they come. When you supply a `partitioning_rule`, the first tasks are one for each intermediary file: the rule is applied to it and its stars are sorted by partition. Then comes one task for each partition, which writes its HDF5 file from the stars of that partition in the intermediary files, taking those files in turn, starting with another one for each partition. Then each of the three post-processing pipelines runs in turn (to Galactic coordinates, to equatorial ones, and the last conversions: the parallax, the temperature and the luminosity), with one task for each partition. With `pp_auto_flush` true, which is the default, the workers run the pipelines on the HDF5 file of the partition and update it as they go, and each of them computes with a number of threads that is the number of cores divided by `max_pp_workers`, rounded up. With it false, the pipelines run in `max_pp_workers` threads on the partitions that are in the memory of the process, and what they make is written in the files after each pipeline. The data of the parent particles is then written by the main process, one partition after the other. A pipeline of your own that you apply with `apply_post_process_pipeline_and_flush` shares its tasks in the same way, and with `consolidate_partitions_per_process=True` each worker gets instead a group of partitions that has about as many stars as the other groups, which suits a catalogue of many partitions. The workers stay alive after `make_survey` returns and the next survey that asks for the same number reuses them: the notes of `make_survey` say what to know about them (the same number for all the surveys, and the guard `if __name__ == '__main__':` of the script when the workers are not forked, as on macOS).

**What an HDF5 file holds.** A file has four groups, `StarCatalog`, `PhotoSystems`, `Partitioning` and `ParentParticles`, and attributes at its root, which the figure shows after the three steps in short. Two attributes say where a group is (dashed arrows), and the dataset `key` of `PhotoSystems` says which columns of `StarCatalog` are magnitudes. The paragraphs below describe each of them.

![The three steps in short, from the intermediary files, one for each generation, to the HDF5 files of a run, one for each partition, and what one of them holds: its attributes, and its four groups StarCatalog, PhotoSystems, Partitioning and ParentParticles, with what points to what](https://raw.githubusercontent.com/athob/py-Galaxia-ananke/main/docs/source/_static/output_files.svg)

*What one HDF5 file holds. The attributes at its root, and the four groups, `StarCatalog` with a row for each star, `PhotoSystems` with a row for each magnitude, `Partitioning` and `ParentParticles`.*

**StarCatalog.** This group has a dataset for each column of the catalogue and a row for each star. The positions and velocities are those relative to the observer (see step 4), in the Cartesian Galactic frame of astropy: $x$ towards the Galactic center, $y$ towards the Galactic longitude of 90°, and $z$ towards the north Galactic pole.

![The columns of the group StarCatalog by where they come from, in the order that a star goes through them: the particles, the stellar population synthesis, the isochrones and the catalogue assembly, with the properties that the input may not have in a dashed box](https://raw.githubusercontent.com/athob/py-Galaxia-ananke/main/docs/source/_static/group_starcatalog.svg)

*Where the columns of StarCatalog come from. They are listed by what gives them to a star, in the order that the star goes through them: the particle that it is made of (its age and metallicity, and the indices of its parent and of its partition), the stellar population synthesis (its position, velocity, distance modulus and initial mass), the isochrones (its present mass, gravity, temperature, luminosity and magnitudes) and the catalogue assembly (the distance, the parallax, the sky coordinates and the proper motions). The dashed box lists the properties of the particles that a star has only when its particle has them. The table below says what each column holds.*

| Column | What it holds | Comes from |
| --- | --- | --- |
| `px`, `py`, `pz` | position, in kpc | the synthesis |
| `vx`, `vy`, `vz` | velocity, in km/s | the synthesis |
| `rad` | distance from the observer, in kpc: the one that the assembly works out from the position, which replaces the one of the synthesis | the assembly |
| `dmod` | distance modulus, in magnitudes, so that the apparent magnitude of a band is its absolute magnitude plus `dmod` | the synthesis |
| `minit` | initial mass, in solar masses | the synthesis |
| `mact` | present mass, in solar masses | the isochrone |
| `mtip` | the mass at the tip of the red giant branch of the isochrone, in solar masses: the initial mass of its first row, above 0.15, whose luminosity is lower and whose temperature is higher than those of the row before (the lowest mass of the isochrone if there is none) | the isochrone |
| `age` | decimal logarithm of the age, in years | the particle |
| `feh` | metallicity [Fe/H], in dex relative to solar | the particle |
| `grav` | decimal logarithm of the surface gravity, in CGS units | the isochrone |
| `teff` | effective temperature, in K | the isochrone |
| `lum` | luminosity, in solar luminosities | the isochrone |
| `<system>_<band>` | absolute magnitude in a band of a photometric system: the name of the system and the one of the band, both in lower case, joined by an underscore (`gaia__dr2_g`), in the magnitude system of the isochrones | the isochrone |
| `parentid` | index of the parent particle | the particle |
| `partitionid` | partition of the star | the particle, or the rule |
| `partid` | 0 for the star that is put at the position of its particle (step 4), and 1 for the others | the synthesis |
| `satid` | index of the population of the parent, if the particles have the key `id` | the particle |
| `dform`, `helium`, `carbon`, `nitrogen`, `oxygen`, `neon`, `magnesium`, `silicon`, `sulphur`, `calcium`, `alpha` | the optional properties of the particles that the input has (the formation distance, in kpc, and the abundances, in dex), which the stars take from their parent particle | the particle |
| `glon`, `glat` | Galactic longitude, in degrees from -180 (excluded) to 180, and latitude | the assembly |
| `ra`, `dec` | equatorial (ICRS) coordinates, in degrees | the assembly |
| `pi` | parallax, in milliarcseconds | the assembly |
| `mul`, `mub` | proper motions in Galactic coordinates, in milliarcseconds per year (the first one includes the cosine of the latitude) | the assembly |
| `mura`, `mudec` | proper motions in equatorial coordinates, in milliarcseconds per year (the first one includes the cosine of the declination) | the assembly |
| `vr` | radial velocity, in km/s | the assembly |

The synthesis writes the temperature and the luminosity as decimal logarithms, and the last step of the post-processing of the assembly turns them into K and solar luminosities. The sky coordinates are made in two other steps: the positions and velocities are converted to Galactic coordinates (`glon`, `glat`, `rad`, `mul`, `mub`, `vr`), and these to equatorial ones (`ra`, `dec`, `mura`, `mudec`), and the parallax is the inverse of the distance, `pi` = 1 / `rad`, which is in milliarcseconds when the distance is in kpc. All the properties that come from the isochrones (`mact`, `mtip`, `grav`, `teff`, `lum` and the magnitudes) are in single precision, the indices are 64-bit integers and the other columns that the synthesis writes are in double precision.

**PhotoSystems.** The magnitudes of different photometric systems are not in the same magnitude system (Vega, AB or ST), and they are not told apart in the catalogue but by their names, so this group is the legend that says how to use them. It has a row for each magnitude, in the order of the photometric systems of the survey and then of their bands, and seven datasets: `key`, the column of the magnitude in `StarCatalog`; `name`, its name in the isochrones; `photometric_system`, the system, as the survey names it (the category and the name, with a slash: `padova/GAIA__DR2`); and `magnitude_system`, which is `Vega`, `AB` or `ST`, or the text `None` where the isochrones do not say it (an HDF5 string has no null). Then `offset_to_vega` and `offset_to_ab` give what to add to the magnitude to have it in that system (0 where it is in it already, and NaN where that is not known: the magnitude system is not said or is not Vega or AB, the service has no Vega zero point of the filter, or it could not be asked), and `effective_wavelength` is the effective wavelength of the filter, in microns (NaN where the service has none). These last three come from the [SVO Filter Profile Service](https://scixplorer.org/abs/2012ivoa.rept.1015R), which is asked once for the survey when the files are made, so that it needs the network: when it cannot be reached, a warning says so, and the values of the system are NaN. The strings are of fixed length and ASCII, and each dataset has a `description` attribute.

![A toy example of the group PhotoSystems, for a survey with the Gaia DR2 band G, in the Vega system, and the LSST bands u and g, in the AB system: a dataset for each row and an element for each magnitude, the key of the magnitude pointing to its column of StarCatalog, then its name, its photometric system and its magnitude system, which come from the survey, and its offsets to the Vega and AB systems and the effective wavelength of its filter, which come from the SVO Filter Profile Service](https://raw.githubusercontent.com/athob/py-Galaxia-ananke/main/docs/source/_static/group_photosystems.svg)

*A toy example of PhotoSystems, for a survey with the Gaia DR2 band G (in the Vega system) and the LSST bands u and g (in AB). The group has a dataset for each row of the table, with an element for each magnitude, in the order of the photometric systems of the survey and then of their bands. The dashed arrows say that the `key` of a magnitude is the name of its column in StarCatalog. The next three datasets say how to use the magnitude: its name in the isochrones, its photometric system and its magnitude system. The last three come from the SVO Filter Profile Service: what to add to the magnitude to have it in the Vega system and in the AB system (the offset to the system that a magnitude is in is 0, as for G in Vega) and the effective wavelength of its filter, in microns.*

**ParentParticles.** This group has the parent particles that have at least one star in the partition, in the order of the particles of the input: their index `parentid`, their properties that the input requires (`pos3`, `vel3`, `massinit`, `age` and `feh`), their kernels `h_cubic` multiplied by the scaling factor of the input (the sizes that the synthesis was given), and the statistics of their stars: the number `star_count` of the stars in the partition and the sum `minit_sum` of their initial masses, then, over all the partitions, the number `parent_partition_count` of the partitions that have stars of the particle, and the number `parent_star_count` of its stars and the sum `parent_minit_sum` of their initial masses.

![A toy example of the group ParentParticles in the file of partition 0: four parent particles, in the order of the input, each with its kernel and the mock stars that it made, colored by their partition and labeled with their initial mass; the three that have a star in partition 0 are in the file, with a table of their datasets: the index, what the input says of them, the number of their stars and the sum of their initial masses in this file, and over all the partitions the number of partitions, of stars and the sum of their initial masses](https://raw.githubusercontent.com/athob/py-Galaxia-ananke/main/docs/source/_static/group_parentparticles.svg)

*A toy example of ParentParticles, for the file of partition 0. Four parent particles (the dotted centers), in the order of the input, with their kernels (dashed) and the mock stars that they made, colored by their partition and labeled with their initial mass in solar masses. Three of them have a star in partition 0 and are in the file; the fourth has none and is not. The group has a dataset for each row of the table, with an element for each parent of the file: its index, what the input says of it (listed by name), the number of its stars in this file and the sum of their initial masses (`minit_sum`: for the first parent, 1.2 + 0.8 = 2.0), and, over all the partitions, the number of partitions that have a star of the parent, the number of its stars and the sum of their initial masses.*

**Partitioning and the attributes.** The group `Partitioning` has one dataset, `partition_id`, which lists the numbers of all the partitions of the catalogue, so that a file knows of the others. The attributes of the file, at its root, say where a file comes from and what it was made with:

- `Header` names the version of this package that made the file, `Cat_partition_id` is the partition that the file holds, and `All_partition_ids` says where the numbers of all of them are (`Stored under dataset Partitioning/partition_id`).
- `Photometric_system_legend` says where the legend of the photometric systems is (`Stored under group PhotoSystems`), and `Photometric_system_legend_source` is JSON text that says where the values that come from the SVO service come from: the service, its address, the version of astroquery that asked it, the version of the service (null, as the service does not tell it), the date (in UTC) and the photometric systems that it could not be asked about.
- The parameters and the metadata of the survey are under the prefixes `SurveyParam_` (the parameters of the parameter file of the synthesis, such as `rand_seed` and the limits of the CMD box), `Input_` (the name and the hash of the input, and the number of neighbours `ngb` of its kernels when it says it) and `Survey_` (its name, its hash and its sampling factor).
- `Galaxia_ebf_output_logs` is JSON text that holds the logs that the synthesis wrote in its `.ebf` files, one for each file that has stars in the partition, in a compact form: the items that are the same in all of them are under `common_values`, and the others are named in `varying_keys` and have their value for each file in `variations`, so that the log of the file number $i$ is `common_values` updated with `variations[i]` (`metadata_count` is the number of logs). Each log has the text of the synthesis before and after its parameters (`log_header` and `log_footer`), each parameter of the run by its name, and, for each photometric system of the survey, an item `isochrone_info_` followed by the name of the system, which is the raw descriptor of its isochrones, with their magnitude system, and the raw header of their files, which record the choices made when the isochrones were produced.

## Citing

If you use py-Galaxia-ananke in your work, please cite, in this order:

1. The py-ananke article ([Thob et al. 2024](https://doi.org/10.21105/joss.06234)): this is the main citation. GitHub's "Cite this repository" button gives it in the usual formats, from [`CITATION.cff`](https://github.com/athob/py-Galaxia-ananke/blob/main/CITATION.cff).
2. The Zenodo record of py-Galaxia-ananke itself ([10.5281/zenodo.13942945](https://doi.org/10.5281/zenodo.13942945)). The article alone could suggest that the whole py-ananke pipeline was used; this one makes clear that py-Galaxia-ananke was the software. That DOI stands for all versions; each release also has a DOI of its own on Zenodo, which is the one to cite to name the version you used.
3. Galaxia ([Sharma et al. 2011](https://doi.org/10.1088/0004-637X/730/1/3), also [ASCL 1101.007](http://ascl.net/1101.007)), of which Galaxia-ananke, the C++ code this package wraps, is a modified version.

## Contributing

Bug reports and feature requests go to the [issue tracker](https://github.com/athob/py-Galaxia-ananke/issues), which has a form for each. Contributions are welcome: [CONTRIBUTING.md](https://github.com/athob/py-Galaxia-ananke/blob/main/CONTRIBUTING.md) says how to set up a copy, what the automatic checks do and how releases work, and everyone taking part is expected to follow the [code of conduct](https://github.com/athob/py-Galaxia-ananke/blob/main/CODE_OF_CONDUCT.md). Please report security problems privately, as described in [SECURITY.md](https://github.com/athob/py-Galaxia-ananke/blob/main/SECURITY.md).

## License

py-Galaxia-ananke is licensed under the GNU Affero General Public License v3.0 or later: see [LICENSE](https://github.com/athob/py-Galaxia-ananke/blob/main/LICENSE) and [COPYRIGHT](https://github.com/athob/py-Galaxia-ananke/blob/main/COPYRIGHT). Galaxia-ananke, the C++ code the package builds, is licensed under the GNU Affero General Public License v3.0 too: see [its repository](https://github.com/athob/Galaxia-ananke).
