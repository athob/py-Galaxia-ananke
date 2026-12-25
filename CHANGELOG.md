# Changelog

All notable changes to py-Galaxia-ananke are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and
the project follows [Semantic Versioning](https://semver.org/). Up to `1.0.0` the major
number is `0` and anything may change between minor versions (the sections say so when the
interface did); from `1.0.0` on, a change that breaks the interface is a new major version.
A section is written for every release when it is made; those of the versions before
`1.0.0` were written afterwards, from the release notes and the history. The date of a version is the day it
was published: its upload to PyPI, which began with 0.6.0, or, for 0.4.0 and 0.5.0, its
GitHub release (in UTC). The package did not start with 0.4.0: it had been in development
since June 2022, in pre-releases that are summarized at the bottom, under
[Before 0.4.0](#before-040). The C++ backend, Galaxia-ananke, is a git submodule that has
no changelog of its own: its changes are told here, under the version that pins them, as
far as the commits of this package and of the backend say.

## [Unreleased]

### Added

- The first step of the stellar population synthesis in the README says what a particle outside of the grid of the isochrones gets: the isochrone at the edge of the grid, with no warning. It gives the grid of Gaia DR2 (4 Myr to 13.2 Gyr, `feh` from -2.18 to 0.30). A test checks the sentence.
- A figure of the group `StarCatalog` of the HDF5 files in the README, which lists its columns by what gives them
  to a star (the particle, the stellar population synthesis, the isochrones and the catalogue assembly). A script,
  `docs/make_group_figures.py`, draws it from the names that the code gives, and tests check it against the code and against
  the table that it illustrates.
- A figure of the group `ParentParticles` of the HDF5 files in the README, with a toy example: four parent particles and their
  stars, the parents that are in the file of one partition and the statistics of their stars in that partition and in all of them.
  Tests check its numbers against the group that the code makes from the stars of the toy.
- A figure of the group `PhotoSystems` of the HDF5 files in the README, with a toy example of a survey with the Gaia DR2 band G
  and the LSST bands u and g: the seven datasets of the legend, which of them come from the survey and which from the SVO service, and
  how the key of a magnitude points to its column of `StarCatalog`. Tests check its values against the legend that the code makes
  for the same bands.
- The package puts the addresses of the figures that its docstrings show on the commit of its sources, as it is imported: in the
  `:target:` of a figure, `https://raw.githubusercontent.com/athob/py-Galaxia-ananke/main/...` becomes the same address on the commit that
  versioneer gives (the one of the release for an installed package), so that `help` and the documentation show the figure that the
  version has, and not the one that `main` has later. It is on `main` where the commit is not known or would not show the sources (a tree
  with changes that are not committed). No docstring has such a figure yet, so nothing changes today; the text is changed in the
  memory of the process and not in the files, and only the docstrings of the functions, the classes, their methods and their properties,
  and of the modules, that are in the package. The rule of the commit and the pinning are in `_builtin_utils.py` of the package, which
  the translator of the README (`src/_readme_links.py`) loads by its path for the same rule, so that the two agree. Tests check them
  on fake modules and on the import of the package.
- The translator of the README (`src/_readme_links.py`) puts a link of the README to the page of a submodule (the address that `.gitmodules`
  gives, with its anchor if it has one) on the commit that the submodule is at, as it does for the links to the files of the repository:
  the page of PyPI and the documentation then show the sections that the submodule has at that commit. It does so for a submodule that has a
  versioneer of its own, which the backend, Galaxia-ananke (a C++ program), has not: the link of the README to its page is as it was, and
  nothing changes here (the translator is the same in the three repositories, and the links are those of py-ananke to its two siblings).
  Tests check it on made-up submodules.

### Changed

- The README points to its images and to its own files (`LICENSE`, `COPYRIGHT`, `CITATION.cff`, `CONTRIBUTING.md`, the `jupyter` folder
  and the like) by relative paths, and not by `raw.githubusercontent.com`, `blob/main` and `tree/main` addresses: GitHub follows them
  inside of the repository, so that a branch, a tag or a pull request shows its own figures and files, where the addresses showed
  those of `main`. PyPI and Read the Docs show the README without the repository, so `setup.py` (the long description) and
  `docs/source/conf.py` (the home page, where the include of the README is replaced by the README) make the links absolute:
  `src/_readme_links.py` does it, and is the same in the three repositories of the suite. They are the addresses of the commit that the
  page is built from (the one that versioneer gives, which the sdist carries to the wheel), so that the page of a release keeps the
  figures and the files that the release has, whatever is done to `main` later; where the commit is not known or would not show the
  README (a tree with changes that are not committed, a copy of the files without the history of git) they are those of `main`, as
  the addresses of the README were. Tests check the translation, the commit, the links of the README, the long description and the
  hook of the documentation, which was not run with Sphinx here.
- The images of the README have the class `dark-light` on the home page of the documentation, as the figures of the docstrings do: the
  theme gives a white background to an image without it in its dark mode, which shows around the rounded corners of the figures. The
  hook that puts the README in the home page adds it, with the attributes of MyST (`![...](...){.dark-light}`, an extension that the
  documentation enables already), to each image that does not have it. The long description of PyPI and the README on GitHub do not
  have it: it would show as text.
- What the package requires to run is in a file, `requirements.txt`, one package on each line with its bounds, and no more in a list of
  `setup.py`, which reads it (`read_requirements` in `src/_build_utils.py`, that refuses an option, a URL, an extra, a marker, a package that
  is there twice and a file without any requirement). The sdist holds the file (`MANIFEST.in`, and the check of the distributions asks for it),
  because the wheel is built from the sdist. The requirements are the same as they were, and so is the metadata of the package. Tests check the
  reader, the file, `setup.py`, the sdist and the README, which says the pin of vaex and the pandas majors that follow.
- The tests of the "Stellar Population Synthesis" part of the README (`test_sps_readme.py`) no longer read the C++ sources of the
  backend: what a backend does is not for the tests of this package, only the Python package and the README are. Those that checked
  the README against the sources are removed (the number of stars of a particle, the positions of the stars, the first star of the
  first generation, the limits of the survey) or kept for what they said of the README and of the Python package alone (the nearest
  isochrone, the closest distance and the margin of the faint limit, the radius of the offset, the interpolation in flux, the seed).
  The sentences of the README that they covered are as they were, and are not tested against the backend any more.
- The tests of the "Output catalogue" part of the README (`test_output_readme.py`) no longer read the C++ sources of the backend either.
  The tests of what the backend pipeline writes (the properties of the stars that it keeps, what it reads back and appends, their
  precision, the tip of the red giant branch, the units of the items) keep what they said of the README, of the table of columns and of
  the Python package, and no longer compare it with the backend. The sentences of the README are as they were.
- The tests of the figures of the stellar population synthesis (`test_sps_figures.py`) no longer read the C++ sources or the isochrone
  library of the backend either: the tests that compared the ports of the samplers, of the initial mass function and of the isochrone with
  them, and the excerpt with the library, are removed, and the figures of the tests are drawn from the excerpt of the repository whatever
  the backend has. The others, which check the figures against the script and its formulas, stay. The script that draws the figures
  (`docs/make_sps_figures.py`) is as it was: it still reads the isochrone from the library of the backend when the submodule is checked out.

## [1.0.1] - 2026-12-17

### Changed

- The test job of CI for Python 3.9 runs on `ubuntu-24.04` instead of `ubuntu-22.04`, whose runner
  image GitHub retires in April 2027.
- The sdist holds `COPYRIGHT` as well as `LICENSE`, and the check of the sdist in CI asks for both.

### Fixed

- `RELEASING.md` says that the TestPyPI and PyPI jobs do not wait for each other, where it
  said that PyPI comes after TestPyPI.
- The README no longer says that `pip install . --no-cache-dir` "may be necessary due to some dependencies issues"
  any more: it points to the section on a wheel built before, which tells when the cache of `pip` matters. A commented-out warning against installing from a ZIP archive is removed: the installation
  clones the backend when the sources are not a git repository.
- The Zenodo badge of the README is the stable one of the DOI of all versions, `10.5281/zenodo.13942945`, and a test
  keeps it so.

## [1.0.0] - 2026-12-14

The first stable release: its interface is stable from here on, Semantic Versioning applies, and a change that breaks it will
be a new major version. What a user gets: Python 3.9 to 3.14; type hints that type checkers read (`py.typed`) and docstrings
for everything in the package; a `sampling_factor` that is the sampling factor of the whole survey, whatever its number of
generations; the magnitude system of every photometric system (Vega, AB or ST) and the offsets to go from Vega to AB; the raw
descriptor and header of the isochrones of every photometric system in the logs of the HDF5 files; an isochrone library of 16
photometric systems, described in the documentation, with five of them made again (`Pan_STARRS1`, `Roman`, `LSST`, `GAIA__DR2`
and `HST__WFC3`) and one new (`2MASS+Spitzer+WISE`); surveys that no longer contain stars that are neither alive nor dead; a
backend whose version is tied to its tags; installation errors that say what failed; and vaex 4.20. What breaks for a user of
0.8.0 is under Changed (the entries that say **Breaking:**, and the isochrones that were replaced) and under Removed. The
details follow, and so does the work on the repository (tests, CI and CD, locked tools, documentation) that the release was
prepared with.

### Added

- Project files: a security policy, a code of conduct, issue forms and a pull request
  template, an editorconfig, a gitattributes that normalizes the line endings, a
  pre-commit configuration, a markdownlint configuration, and Dependabot for the GitHub
  Actions.
- `CITATION.cff`, with the py-ananke article as the preferred citation, the Zenodo record
  of this package, and Galaxia. The Zenodo record now points back to the article.
- A check in CI: ruff. CI also runs on pull requests, every week and on demand.
- A check of the workflow files in CI, with actionlint, whose download is verified against a
  checksum.
- A README that gives the installation requirements, the size of the C++ backend among
  them, and says how to cite the package.
- A script, `.github/scripts/release_meta.py`, that the CD workflow runs on the pushed tag,
  and tests of it.
- A job of CI, `package`, that builds the sdist and checks it with `twine check --strict` and
  `check_dist.py`, which `stable` waits for like for the others.
- A script, `.github/scripts/check_dist.py`, that checks the sdist before it is published: it
  has to hold what installing needs, which is the Python sources, `.gitmodules` and the version
  that versioneer baked in, with a revision id the installer can look up, and it must not hold
  the backend.
- The CD workflow can be run by hand: it builds the sdist and keeps it as an artifact,
  and publishes nothing.
- The CD workflow creates the GitHub release of each release once it is on PyPI, with its
  section of this changelog as the notes and the sdist attached. A release made by hand
  beforehand is completed, not refused.
- A releasing guide, `RELEASING.md`, which also says why the package is published as an sdist
  only, and what the pinned backend commit has to satisfy for an sdist to install.
- The requirements of the tools that CI and CD install, in `.github/requirements/`, with a
  script, `update.sh`, that locks them with hashes (`uv pip compile`) and writes the checksum
  of the actionlint download.
- Tests of the repository itself, in `src/tests/test_repository.py`, that keep the project
  files, the workflows and their habits, the locks of the CI requirements, the supported
  Pythons, the license and the citation files, the git submodule, the changelog and the
  contributing guide in agreement. They do not need Galaxia.
- Dependabot also watches the locked requirements of the CI and CD tools, with its `uv`
  ecosystem.
- The test coverage is measured by branch too, without the footer of the modules that no test
  can run, and it has a floor, 98% for now, which the Python 3.12 run of CI fails under.
- Tests of the utilities that the package is built on: the state that tracks the steps of a
  survey and lets a run with caching skip the ones already done, `execute`, the checks of the
  dictionaries of particles and of the lengths of their arrays, the symbolic links, the version
  of a command, the loading of a source file, and the metadata of the classes and the compact
  form of the logs of the backend. The known bug of `execute`, which cuts a command on its
  spaces, is an expected failure that fails the run on the day it is fixed.
- Tests of the templates that write the parameter file and the commands of the backend, with
  the parameter file in the format that the backend reads; of the constants, which name what the
  files of a survey are written with and where the cache is; of the metadata of the package,
  including its date when versioneer has none; of the defaults, including the position and the
  velocity of the Sun that astropy gives; of the hash that names the cache of an input; and of
  what importing the package does to vaex. The known bug of a prefix that cannot be written to,
  which is not refused, is an expected failure.
- Tests of the tools that build the package: what the system must have, the lookup on GitHub
  of the commit that a version pins, the cache of an earlier installation with the custom
  photometric systems in it, the build of a toy backend with the real make, and the fetch of the
  backend with the real git on repositories laid out as on GitHub, including the sources that are
  not a git repository, as an sdist unpacks them. The weaknesses that they found are expected
  failures: a step of the build, a clone, a checkout or a git that fails goes unnoticed, the
  backend is built from a name relative to the working directory, and the custom systems cannot be
  moved between two file systems.
- Tests of `Input`: how it is made, what it refuses and what it completes, its hash (pinned,
  since it names the cache of an input), the names of the files that follow from it, the files
  that it writes and how it prepares them for the backend. The weaknesses that they found are
  expected failures: an input that was just made cannot say its hash.
- Tests of `Survey`, without running the backend: its parameters and the colors of its diagram,
  the photometric systems after the first, the generations, the name that follows from its hash,
  the parameter file, the commands that run the backend and append a photometric system, running
  with and without caching, and what making a survey does in what order.
- Tests of the files and layouts of the isochrones (`IsochroneFile`, `Formatting`, `Isochrone`):
  the name of the files and the header that is read, the four layouts that are known, the tables
  of a star for each age with the radius that is made from its mass and gravity, the descriptor
  of an isochrone made in Python, and the points and values that are made of the tables.
- Tests of the photometric systems, without the network: the registry that is read from the
  installation, the dictionary with slashes that it is made of, the isochrones that are added
  and the clearing of them, what a system says about itself and the check of the colors of a
  diagram, the instruments that a system is asked about, and the effective wavelengths and zero
  points from the saved answers of the SVO filter profile service (Gaia, and LSST). The
  weakness that they found, the filters of LSST that were eight for six magnitudes, is fixed
  below.
- Tests of what `Output` is made of that needs no survey: the longitude within bounds, the
  partitions shared between processes, the keys of a catalogue, the conversions of the coordinates
  (checked against physics: a star at 1 kpc that moves across the sky at 4.74 km/s moves by 1
  mas/yr; the center and the pole of the Galaxy; formulas that do not use astropy; a round trip),
  the helpers that flush what a pipeline made into the HDF5 file of a catalogue, and the patch
  that the package makes to vaex to open the groups of its files and lists of files.
- Tests of `Output` on synthetic output of the backend (EBF files laid out as Galaxia writes
  them): what it says of itself, the files of the backend that it looks for and clears, the stars
  of each partition and the runs of them that are copied, the names of the HDF5 files, what those
  hold (the stars, the groups, the attributes, the logs of the backend), the redefinition of the
  partitions by a rule of the user, and the parser of the logs of the backend.
- More tests of `Output` on synthetic output of the backend: the post-processing of the
  catalogue end to end (the new columns checked against the pipelines applied to the table of
  the stars, what is flushed into the files, what is said when it runs), the group of the parent
  particles with the statistics of their stars worked out by hand, the use of an output like the
  vaex table that it holds, the pipelines of the user run on the file of each partition with
  their options, and the flushing of the columns of the loaded catalogue.
- Tests of the two functions that the processes of `Output` run, called in the process of the
  tests (the measure of the coverage does not follow a pool of processes): the HDF5 file of a
  partition, checked against the one that the processes wrote, what it says when asked to, the file
  of the stars that are in no partition, and the redefinition of the partitions with a rule, and
  the post-processing of a catalogue without any star.
- Integration tests that run a small survey with the compiled backend (skipped where it is not
  built), once for all the tests: the files, the keys and the types of the catalogue, the limits
  that were asked for, the relations between the columns, the consistency of what is said of the
  parent particles, and that the files of the backend are laid out as the synthetic ones that the
  other tests of `Output` use.
- Tests of `make_survey_from_particles`: it runs a survey end to end, the same input or the same
  files make the same survey, a survey without a single star, which has an empty catalogue, and
  a call that is none of the two documented ones, which is refused with a message that says what
  the calls are.
- The synthetic output of the backend that the tests of `Output` use has the types of the real
  one, as found by comparing the two in an integration test: double precision for the positions,
  the velocities, the distance, the masses, the age and the abundances, single precision for the
  magnitudes, the gravity, the luminosity and the temperature.
- Integration tests of the variants of a survey with the real backend: the files of the generations
  of a survey, and the stars of all of them in the file of the partition, with their logs kept and
  the keys that vary from one to the next, and a second photometric system that is appended to the
  first (its keys, their types, the attributes that say which systems were used), and partitioning
  rules (two partitions across two generations, and a rule that leaves stars out), a survey that
  is run again with caching, which makes nothing again, and the photometric systems that the
  backend comes with.
- Tests that use the network, only run where `GALAXIA_TEST_NETWORK` is set: the wavelengths and the
  zero points that the SVO service gives for Gaia are those of the saved table that the other
  tests replay, so that those do not go on checking a service that has changed.
- CodeQL code scanning of the Python source, on `develop`, on its pull requests and every
  week, which reports to Security > Code scanning and which `stable` does not wait for.
- OpenSSF Scorecard, which grades the supply-chain habits of the repository every week from
  `main`, reports to Security > Code scanning and which `stable` does not wait for.
- Dependabot also watches the pinned commit of the C++ backend, with its `gitsubmodule`
  ecosystem: it proposes the newer ones as pull requests that change the pin alone.
- A contributing guide, `CONTRIBUTING.md`: the branches, how to set up a copy with the C++
  backend that is a git submodule, how the package is built, what CI does, and how versions
  and releases work.
- A check in the `conftest.py` of the tests that fails the test that leaves a file in the directory
  that pytest was run from, where the package makes its files by default (the report names the
  file, and the file is removed): a test works in its own temporary directory.
- `Pan_STARRS1` works: its 34 isochrone files are those of CMD 3.9 (the system had 20 files of CMD 3.0,
  no descriptor, and no way to read them), the backend reads them as those of `Euclid` and `Roman`, and
  the package knows their layout, that of CMD 3.6 and later. The submodule has to be at the commit of
  the backend that has them.
- `2MASS+Spitzer+WISE` is a new photometric system, with the 34 isochrone files of the CMD 3.9 option
  2MASS + Spitzer (IRAC+MIPS) + WISE: 14 bands, `J`, `H` and `Ks` of 2MASS, `I1` to `I4` of IRAC,
  `24mu`, `70mu` and `160mu` of MIPS and `W1` to `W4` of WISE, named as SVO names them so that their
  effective wavelengths and zero points are found (a name with `+` is asked of SVO as the facilities
  that it joins). The keys of its magnitudes in the output keep the `+`, as `2mass+spitzer+wise_j`.
  The backend reads its files as those of `Euclid` and `Roman`, and the package knows their layout,
  that of CMD 3.6 and later. The submodule has to be at the commit of the backend that has them.
- The logs of the backend that the HDF5 files hold (the attribute `Galaxia_ebf_output_logs`) now include, for each photometric
  system of the survey, the raw descriptor and the raw header of its isochrones, as the backend writes them in an item
  `<system>_isochrone_info` of each ebf file (a backend that does not write it leaves it out). The text is the same for all the
  generations, so the compact form of the logs holds it once. Redefining the partitions with a rule leaves that item as it is: only the
  items that are arrays of stars are reordered. The submodule has to be at the commit of the backend that writes it.
- The magnitude system of the magnitudes of a photometric system, `Vega`, `AB` or `ST`, is the line `# Magnitude system: ...` that
  follows the first line of the descriptor of its isochrones (a comment, which the backend does not read): `PhotoSystem.magnitude_system`
  and `Isochrone.magnitude_system` read it (None where a descriptor does not say it, and an error for another value), and
  `Output.magnitude_systems` gives the system of each magnitude of a catalogue by its key. An isochrone that is added from its data
  can say it with the keyword `magnitude_system` of `Photometry().add_isochrone`, which writes that line. As it is in the
  descriptor, it is also in the logs of the backend of the ebf and the HDF5 files (`isochrone_info_<system>`).
- The HDF5 files have a fourth root group, `PhotoSystems` (the constant `PHOTOSYSTEM_GROUP`), that says which columns of
  `StarCatalog` are magnitudes and of which photometric system. It has one row per magnitude column in 1-D datasets of
  fixed-length ASCII, `key` (the column, e.g. `gaia__dr2_g`), `name` (the magnitude in the isochrones, e.g. `G`),
  `photometric_system` (e.g. `padova/GAIA__DR2`) and `magnitude_system` (`Vega`, `AB`, `ST`, or the text `None` where the
  descriptor does not say it, as HDF5 has no null), each with a `description` attribute. Every partition file holds the same
  group, and the root attribute `Photometric_system_legend` (the constant `PHOTOSYSTEM_LEGEND_KEY`) points to it, as
  `All_partition_ids` points to its dataset. The columns that a post-processing adds from a magnitude (`_Intrinsic`, `_Err`...)
  are not rows: they share the key of the magnitude as a stem. `Output.magnitude_systems` is unchanged.
- The group `PhotoSystems` of the HDF5 files has three more datasets that come from the SVO filter profile service, `offset_to_vega`
  and `offset_to_ab` (what to add to the magnitude to have it in that system: zero where it is in it already, NaN where the
  magnitude system is `ST`, is not said, or the service has no Vega zero point of the filter) with the unit `mag`, and
  `effective_wavelength` with its unit (micron). The service is asked once for each system when the files are made, which needs the
  network: when it cannot be reached a warning says so and the values of that system are NaN, and the files are made all the same.
  The root attribute `Photometric_system_legend_source` (the constant `PHOTOSYSTEM_LEGEND_SOURCE_KEY`) is JSON text that records
  where they come from: the service, its address, the version of astroquery that asked it, `service_version` (null: the service
  tells none, neither in astroquery nor in its answer, so the record has a place for it), the date, and the photometric systems that
  it could not be asked about (`unavailable_for`).
  A run used to touch the service nowhere: it does now, but it does not need it. The tests replay the service, and the
  conftest makes any other question of it an error.
- `PhotoSystem.vega_to_ab_offsets` gives, for each magnitude by its key in the output, what to add to a magnitude of the Vega system
  to have it in the AB system, `2.5 log10(3631 Jy / zero point of Vega)`, from the zero points of the SVO filter profile service (a
  filter that SVO has no Vega zero point of has NaN, with a warning); `PhotoSystem.offsets_to_magnitude_system` and
  `Output.offsets_to_magnitude_system` give what to add to have the magnitudes in `Vega` or `AB` whichever system they are in (zero for
  those that already are), and need the network only when something has to be converted.
- The README says how to install with `uv`, which builds in a temporary environment and reuses the wheels it built:
  give `ANANKE_SYSTEM_PREFIX` the path of the environment to install into, and run `uv cache clean galaxia-ananke`
  before installing in another one. The troubleshooting names `uv` and `pip` among what can leave the backend missing.
- A CI job checks the type hints of the package and of the tools that build it with mypy (the settings are in `pyproject.toml` and
  `.github/mypy-build.ini`), which `stable` waits for.
- A test checks that the annotations are valid on the oldest Python supported, 3.9, which mypy no longer checks against since its
  version 2.0: a union written `int | None` fails it, in a module that does not have `from __future__ import annotations`.
- Every function of the package and of the tools that build it has type hints, and a test checks it.
- The package ships a `py.typed` marker ([PEP 561](https://peps.python.org/pep-0561/)), and the `Typing :: Typed` classifier
  says so: the type checkers of the people who use it read its type hints. The check of the sdist before it is published
  requires the marker, and a test checks that setuptools ships it.
- Docstrings, in numpy style, for everything in the package and in the tools that build it, and tests that every function,
  class and method has one, with its parameters and its result documented.
- A CI job builds the documentation with Sphinx, with the tools of a lock (`.github/requirements/requirements-docs.txt`), and
  a warning fails the build: `stable` waits for it.
- Read the Docs builds the documentation with the Python and the locked tools of the CI job that builds it, and a warning
  fails the build there too.
- The documentation of `Output` says that the magnitudes of the catalogue are absolute.
- The documentation of `Output` lists the attributes of its HDF5 files (`Header`, `Cat_partition_id`, `All_partition_ids`, the
  prefixed metadata of the survey and of the input) and says that `Galaxia_ebf_output_logs` holds, for each photometric
  system, the raw descriptor and header of its isochrones (`isochrone_info_<system>`).
- The documentation of `Output` says what the catalogue of a survey that has no star is: empty, with a warning, in the file of
  the partition -1, with the types of any other catalogue in its file but float64 through vaex.
- The documentation of `make_survey_from_particles` and of `Survey.make_survey` says that the two calls are exclusive, that
  with files the number of neighbours is the one that the name of the kernels file says, if it does (and `simname`, `ngb`
  and `k_factor` are not used), and that a keyword that is not a survey parameter is refused.
- The documentation of `Photometry.add_isochrone` says what the data of a custom isochrone has to be: a table for each of the
  34 metallicities of the library, with the columns `Age` (decimal logarithm), `M_ini`, `M_act`, `Lum`, `T_eff`, `Grav` and
  the magnitudes, the same ages for every metallicity, and the order of the rows that share an age and a mass kept.
- The README says that the backend has a version of its own, tied to the tags of its repository, and how to read it
  (`<path_to_galaxia_bin>/galaxia --version`, as the executable is not on the `PATH`).
- A page of the documentation describes the isochrone library: its 16 photometric systems (the version of CMD, the date, the
  number of magnitudes, the size), the three generations, the recipe of the systems that were made again in November 2026,
  what changed in them, and what to know (the solar metallicity, the end of an isochrone, the size and how the data reaches an
  installation).
- Three figures of the stellar population synthesis, in `docs/source/_static`: `sps_steps.svg` (the six steps that Galaxia
  makes of a star particle, the first three being the initial mass sampler), `sps_samplers.svg` (the initial mass sampler and
  the phase-space sampler) and `sps_isochrone.svg` (an isochrone, the CMD box that the survey uses before and after the
  synthesis, and what is read between the rows of the isochrone). They come with the script that draws them,
  `docs/make_sps_figures.py`, the style that they share with the figures of py-ananke, `docs/figure_style.py`, and the excerpt
  of the isochrone that the third one draws, `docs/data/isochrone_gaia_dr2.dat` (the script reads that isochrone from the library
  in the submodule when it is checked out, and from the excerpt otherwise). Tests check that the figures are
  what the script draws, that the script has the samplers, the isochrone reader and the mass limits of the backend (they read
  its source and the isochrone library, and are skipped when the backend is not checked out), and that its numbers are those
  that the formulas give.
- A section of the README, "What's under the hood", whose first subsection, "Stellar Population Synthesis", says how Galaxia
  makes the stars of a particle, with the figures: the pre-synthesis CMD filter, the population size and the mass sampling
  (the initial mass sampler), the phase-space sampling, the isochrone interpolation and the post-synthesis CMD filter, with the
  numbers and the equations that it uses. Tests check what it says against the source of the backend and the defaults of the
  package.
- Two figures of the files of the output, with the script that draws them in the style of py-ananke,
  `docs/make_output_figures.py`: `output_files.svg` (from the files that the stellar population synthesis writes for each
  generation to the HDF5 file of each partition, and what one of those files holds: its attributes and its four groups) and
  `output_chain.svg` (the three boxes at the top of the first, developed with a toy example of three generations: the synthesis
  makes them in processes of its own, all at once; the catalogue assembly partitions the stars, writes the files and runs the
  pipelines in tasks that the workers share; each file takes the generations in turn). Tests check that the figures are what the
  script draws, that the first has the groups, the datasets of the legend and the attributes that the code writes, and that the
  second says what the code does (the tasks, the pools and the threads, the generation that a file starts with, the order of the
  stars once partitioned).
- The second subsection of that section of the README, "Output catalogue", says what a run gives back: the HDF5 files, one for each
  partition, which together are the catalogue to deliver, and the intermediary files that the pipeline needs to work (the
  `.ebf` files of the generations that the stellar population synthesis writes, and the `.state` file), which can be ignored
  when a catalogue is delivered. A figure of the steps from the intermediary files to the catalogue comes first, with a toy
  example; then the paragraphs on the intermediary files, on the partitions (by default those of the parent particles, or the
  ones that a `partitioning_rule` of the user gives) and on how the work is shared among the processes and the threads, and what
  sets it (`n_gens`, `sampling_factor`, `max_gen_workers`, `max_pp_workers`, `pp_auto_flush`,
  `consolidate_partitions_per_process`). The figure of what an HDF5 file holds comes before the paragraphs on its contents: the
  columns of `StarCatalog` (their units, and which come from the synthesis, from the isochrones, from the particles or from the
  catalogue assembly), the group `PhotoSystems` (the legend of the photometric systems), the group `ParentParticles`, the group
  `Partitioning`, and the attributes of the files, with the logs of the synthesis. Tests check the text against the code of the
  package and the source of the backend.
- A test checks that the README says what the code has for the version of vaex that is pinned, the majors of pandas that
  `setup.py` allows, and where the installation puts the backend. Others check that the Pythons that `python_requires` allows
  and the classifiers do not name are the newest ones, are tested in CI, and are the only ones that may fail there, and that
  the README says what they need for as long as CI has the steps that provide it.
- The OpenSSF Best Practices badge, shown in the README. The entry is in progress: the passing level is not reached yet.
- A test checks that the coverage has a floor, that the footers of the modules are not counted against it, and that CI
  enforces the floor in the report and not in pytest.
- A test checks that no docstring goes back to a less indented line straight after an indented block or a list, which Sphinx
  reports and the docs job only warns about; a number and a full stop at the start of a line of a paragraph is text, not a
  list.
- A test checks that the `[Unreleased]` section of the changelog gives one Python range, and that it is the one of
  `python_requires` in `setup.py`: the entries of a release say what it is and not the steps that were taken to get there.

### Changed

- **Breaking:** the list of all the partition ids of a survey, which the output files held
  in their metadata, is a dataset of its own, `partition_id`, in a new HDF5 group,
  `Partitioning`. The attribute `All_partition_ids` now says where to find it.
- `append_hash` defaults to `True`, where it defaulted to the value of `caching`: the names
  of the input and of the survey carry the first seven characters of their hash.
- The source file headers say AGPL v3.0 or later (AGPL-3.0-or-later), as the `COPYRIGHT`
  file and the package metadata do.
- The `CI/CD` workflow is now two: `CI` and `CD`. `stable` is moved forward to a commit
  that passed CI by a fast-forward, the actions are pinned to commit SHAs, and the
  workflows only get the permissions they need.
- The CD workflow refuses a tag that is not a plain PEP 440 version, and for a release it
  checks that `CHANGELOG.md` has the dated section of that version before anything is
  built or published.
- The CD workflow builds the sdist directly on the runner, with Python 3.12, instead of
  inside a manylinux2014 container that a package which compiles nothing when it is built
  has no use for, and lists what it built in the summary of the run.
- The install job of CI fetches the C++ backend in its checkout, shallow (only the commit
  this repository pins), instead of leaving the installer to clone it whole, and runs
  Python 3.9 on `ubuntu-22.04`.
- CI installs the tools it uses, ruff and pytest, from the hash-locked requirements: pip
  refuses anything that is not what the lock says. The Pythons past their end of life, 3.9
  and 3.10, use a lock of their own for the test tools. So does the CD workflow with the
  tools that build the sdist.
- A survey parameter that does not exist (a misspelled `rand_seeed`, say) is refused with a
  `TypeError` that names it and lists the parameters of a survey. It used to be put in the
  parameters, ignored by the parameter file and counted in the hash of the survey, so a typo
  silently changed nothing but its name.
- `Input`, `Survey` and `Output` are among the public names of the package (its `__all__`), as
  well as the functions that were: `from galaxia_ananke import *` provides them, and so do
  documentation tools and type checkers (which take a name imported in the package and not in its
  `__all__` for private).
- The tables that an isochrone makes (`qtables_dictionary`) have no `Label` column for now: the
  column that the layouts took for it is not a label in all the files (it is the bolometric
  magnitude in the files of the systems of CMD 2.x), and neither the package nor the backend uses
  it. Its logic is commented out in `Formatting` and in its tests, with the mark `CMD2-label`, to
  be restored once the systems of CMD 2.x are retired. The layouts of `Formatting` take one index
  fewer, and importing the package no longer adds `integer` to `astropy.units`.
- The layouts of the files of the isochrones, the `Formatting` objects of
  `galaxia_ananke.photometry.Formatting` (which the package does not export), are named after the
  CMD version that writes the files: `python_formatting`, `cmd_2_1_formatting`,
  `cmd_2_8_formatting`, `cmd_3_0_formatting` and `cmd_3_6_formatting`, where they were
  `default_formatting`, `oldpadova_fomatting_withlogage`, `oldpadova_fomatting` and
  `padova_formatting`.
- The isochrones of `Roman` are those of CMD 3.9 (they were those of CMD 3.7, with the OBC
  bolometric corrections), with the Roman filters of March 2024 (they were those of 2021) and the
  YBC bolometric corrections. The system has eight bands, `F062`, `F087`, `F106`, `F129`, `F158`,
  `F184`, `F146` and `F213`: the prism and the grism bands, which the filters of 2024 do not have,
  are gone, and with them the columns `roman_prism`, `roman_grism1st` and `roman_grism` of the
  catalogues. The submodule has to be at the commit of the backend that has the new files.
- The isochrones of `LSST` are those of CMD 3.9 (they were those of CMD 3.0, with the OBC
  bolometric corrections), with the filters of the LSST throughputs Release 1.9 of September 2023
  (they were those of March 2012) and the YBC bolometric corrections. For the same stars, the
  magnitudes of the new filters are brighter by 0.57 mag in `u`, and by 0.01 to 0.04 mag in `g`,
  `r`, `i` and `y`, and the same in `z` (the filters alone, at a metallicity of 0.016: the
  bolometric corrections add their own change). The last band is named `y` and not `Y`, and the
  column of the catalogues, `lsst_y`, is the same. `LSST_DP0` is not changed. The submodule has to
  be at the commit of the backend that has the new files.
- The isochrones of `GAIA__DR2` are those of CMD 3.9 (they were those of CMD 3.0 of April 2018, with
  the OBC bolometric corrections), with the passbands of Evans et al. (2018), as before, and the YBC
  bolometric corrections. In the old files the current mass of the stars of 8 solar masses or more,
  younger than about 14 Myr, was set to 1.000, and their surface gravity computed from it (wrong by
  1.2 to 1.6 dex, and negative for some of them): `mact` and `grav` of those stars are now those of the
  models. The magnitudes change with the bolometric corrections, mostly for the dwarfs: at a
  metallicity of 0.016, weighted by the IMF of the backend, the stars below 0.7 solar masses (about
  86% of the stars) are fainter by 0.08 to 0.23 mag in `G`, 0.14 to 0.38 mag in `G_BP` and 0.05 to
  0.18 mag in `G_RP` on average, the more the lighter they are; those from 0.7 to 1 solar mass by
  less than 0.05 mag, and those above 1 solar mass by 0.02 mag or less. The submodule has to be at
  the commit of the backend that has the new files.
- The isochrones of `HST__WFC3` are those of CMD 3.9 (they were those of CMD 3.0 of September 2017,
  with the OBC bolometric corrections), with the wide filters of the 2021 update of the calibration
  of the WFC3 (they were the UVIS1 final throughputs) and the YBC bolometric corrections. The three
  ultraviolet bands are renamed, `F218W1`, `F225W1` and `F275W1` becoming `F218W`, `F225W` and `F275W`,
  and so are their columns in the catalogues (`hst__wfc3_f218w1`, `hst__wfc3_f225w1` and
  `hst__wfc3_f275w1` become `hst__wfc3_f218w`, `hst__wfc3_f225w` and `hst__wfc3_f275w`): the new names
  are those of the Spanish Virtual Observatory, so that the bands now have an effective wavelength
  and a zero point, which the old names, that it does not know, did not. The magnitudes change in
  every band, with the filters and the bolometric corrections: at a metallicity of 0.016, weighted
  by the IMF of the backend, the stars below 0.7 solar masses (about 86% of the stars) are fainter
  by 0.13 to 0.27 mag in `F438W` to `F814W` and by 0.27 to 0.36 mag in `F218W` and `F225W`, and
  brighter by 0.23 mag in `F336W` and by 0.09 to 0.11 mag in
  `F140W` and `F160W`; the stars above 1 solar mass change by 0.03 mag or less in `F438W` to `F160W`,
  and are fainter by 0.04 to 0.19 mag in the ultraviolet bands, `F336W` and `F390W`. The submodule
  has to be at the commit of the backend that has the new files.
- The documentation of `make_survey` now recommends asking for the same `max_pp_workers` in all the surveys of a process,
  because a survey that needs a new pool of workers after another survey of the same process can hang when the workers are
  started by `fork` (found with a benchmark of the memory over repeated surveys, see [issue #6](https://github.com/athob/py-Galaxia-ananke/issues/6)).
  It also notes that the workers stay alive once the survey is made (about 150 MB each after a small survey), and that a
  script has to guard its entry point with `if __name__ == '__main__':` when the workers are not started by `fork`, as on
  macOS or after `multiprocess.set_start_method('forkserver')`.
- With `pp_auto_flush=True` (the default), an `Output` no longer opens a frame for each of its partitions in the main process:
  `_vaex_per_partition` is now a `cached_property` that opens them when it is asked for, and a reload forgets them (and closes them
  first without auto flush, as before). The workers open the files by path, so the main process holds 2 descriptors and 1 memory
  mapping per partition for the files of its table instead of 4 and 2, which halves the open files that a survey needs
  (`OSError: [Errno 24] Too many open files` on a system with a low limit). Without auto flush the frames are open while a pipeline
  runs.
- `make_survey_from_particles` and `Survey.make_survey` take a new keyword `sampling_factor`, the sampling factor of the whole survey
  over all its generations (1 is a full sample, 0.5 a 50% undersampling, 2 a 200% oversampling): the `fsample` of the backend, that
  of one generation, is the sampling factor divided by the number of generations, so that `n_gens` no longer has to be taken into
  account by hand. The keyword `fsample` is deprecated (it still means the sampling factor of one generation, and warns), and so is
  the property `Survey.fsample` in favour of `Survey.sampling_factor`, which is also recorded in the metadata of the catalogues
  (`Survey_sampling_factor`). The parameters of a survey, hence its hash and the names of its files, do not change.
- vaex is pinned to 4.20 (it was 4.19), which supports more Pythons and whose `export_hdf5` works with
  numpy 2 (it did not in 4.19 with numpy 2.4). The two functions that the package replaces in vaex, the loader of HDF5 files and
  `open_many`, are the same in the two versions, so the patch is unchanged.
- The documentation of the patch that the package makes to vaex now gives its two reasons: vaex 4.19.0 and later open a group
  as one that holds its columns in a subgroup `columns` (the catalogues have them in the group itself), and its `open_many` takes no
  keyword (the package gives it the `group`); leaving the comment and blank lines of a list out, which the documentation gave as
  the reason, vaex already does. Two tests that are expected to fail say what vaex alone does not do; when one passes, the patch,
  or the part of it, is no longer needed.
- Python 3.9 to 3.14 is supported: the Pythons that the tests of CI run on, where a failure holds a release back; the classifiers
  name them, so that PyPI shows them; and the README says so too, where it said Python 3.7.12 to 3.11. Python 3.15 is allowed by
  `python_requires` and not supported yet.
- The notes of `make_survey` no longer say that a survey that needs a new pool of workers after another one can hang (issue
  [6](https://github.com/athob/py-Galaxia-ananke/issues/6)): it did until vaex hashed with one thread in the processes made by
  `fork`. The recommendation of the same `max_pp_workers` stays, for the memory that each pool of workers keeps alive.
- The notes of `make_survey` say what a `forkserver` start method avoids: workers started by `fork` are copies of a process
  that has threads, which Python discourages.
- The `AssertionError` of the import, when the executable of the backend is missing, says what can leave it missing:
  `uv` builds in a temporary environment (give `ANANKE_SYSTEM_PREFIX` the path of the environment to install into), and
  `uv` and `pip` reuse a wheel that they built before without building it again (to have it built, install again over the
  installation that has no backend: `uv cache clean galaxia-ananke` and `uv pip install --reinstall`, or
  `pip install --no-cache-dir --force-reinstall`).
- The example notebook of the documentation is named after the package, in lower case, as the package is:
  `jupyter/testing_galaxia_ananke.ipynb` (it was `testing_Galaxia.ipynb`). The link in the title cell of
  `testing_isochrones.ipynb` pointed to the other notebook: it points to itself.
- The home page of the documentation is the README, included. It was a title and a table of contents, and the README was a
  page of its own, called Introduction: the table of contents (the example notebook and the API reference) is now under the
  README.
- The header of the documentation, and the title of its pages, say the name and the version of the project, without the word
  "documentation" that Sphinx adds to them, as in py-EnBiD-ananke: the header is shorter.
- `make_survey_from_particles` refuses `simname`, `ngb` and `k_factor` when it is given `pname` and `kname`, instead of
  ignoring them: with files, the name of the input is the one of the particles file, the number of neighbours is the one that
  the name of the kernels file says, if it does, and the kernels are used as they are. Their defaults are now `None`, which
  leaves the choice to the input: `'sim'`, none and 1.
- The number of neighbours `ngb` of an `Input` is a fact of its kernels, which Galaxia only records, and not a choice of
  Galaxia: the backend never used it but to name the file of the kernels, and it knew the files of 8, 32, 64 and 128 only
  (it read the one of 8 for any other number, without saying so), which the documentation turned into "only 8, 32, 64 and
  128 are supported". `ngb` is any positive integer, or `None`, its default, which says nothing: an `Input` refuses another
  value with a `TypeError` (not an integer) or a `ValueError` (below 1), and writes the number in the metadata of the
  output as `Input_ngb` when it has one, where `SurveyParam_nres` was. The kernels file is named after the file of the
  particles and the dimension of the kernels, `<name>_d<dim>_den.ebf`, where it was `<name>_d<dim>n<ngb>_den.ebf`: the
  files of an input that earlier versions wrote are written again, and kernels given with `pname` and `kname` can keep that
  name, which the backend finds under the new one through the link that is made for it. A survey has no parameter `nres`,
  so that the hash of a survey, and the names of its files, are not those of earlier versions.
- The three figures of the stellar population synthesis are about 30 % lower (680 wide by 404, 365 and 428 high, where they
  were 554, 510 and 610): their texts are shorter, the parameters of the first are on one line, and the notes under the
  figures are shorter. The step 4 of the first no longer says that the first star is at the particle, which the second figure
  and the README still say.
- Python 3.15 is allowed and not supported yet: `python_requires` is `>=3.9,<3.16`, and the classifiers, the README and the
  range of Pythons that are supported stay at 3.9 to 3.14. It is experimental in CI (`experimental: true` in the matrix of the
  install job, the only job that may fail without holding `stable` back), as two requirements have no release for it: `h5py` has
  no wheel for it and is built from source, and `dill` reads `code.co_lnotab`, which 3.15 removed, and is installed from its git
  master, where that is fixed. The README says how, the two steps of CI that do it say that they go when a release has what is
  missing, and [issue 9](https://github.com/athob/py-Galaxia-ananke/issues/9) follows them: 3.15 is then supported. The package
  takes pandas 3 as well (`pandas>=2,<4`, it was `<3`): which one is installed is up to vaex 4.20,
  which requires 3.1 or later on 3.15 and below 3 on the other Pythons.
- A weekly workflow, `python-3.15-ready.yml`, looks for what Python 3.15 waits for: it downloads (and installs nothing) the
  latest wheel of `h5py` for 3.15 and the latest release of `dill`, tries that `dill` on 3.15, and when both are there it says so,
  once, on [issue 9](https://github.com/athob/py-Galaxia-ananke/issues/9). It is a file of its own, with its test
  (`test_python_315_probe.py`): both are deleted when 3.15 is supported, and a test says so.
- The package works with pandas 3: the points and the values of the dead stars of an isochrone are copies of what pandas gives (with
  copy-on-write, which pandas 3 always has, those are read-only views, and they are changed in place), and the partitions are
  shared between the processes without the `inplace` keyword, which pandas 3.1 deprecates.

### Removed

- The parameter `nres` of the backend, which was the number of neighbours that the kernels were made with and named their
  file, and its option `--nres`: the backend reads the file of the kernels that is named after the file of the particles
  and the dimension of the kernels (`sim.ebf` gives `sim_d6_den.ebf`), and says which file it did not find, where it
  stopped with an error that does not name it. A parameter file that has `nres` is refused, and one that has not is the
  one that Galaxia writes. The submodule has to be at the commit of the backend that has it removed.
- The example `m81` of the backend, which came from the original ananke project (Sanderson et al. 2020): nine files of the
  old format `d3n8_metric.dat` (38 MB) and the list of inputs `m81.txt`, which nothing in the backend or in Galaxia read.
  The directory of the lists of inputs that the example gave is made by Galaxia now.
- The photometric systems `WFIRST`, `WFIRST+HST__WFC3` and `GAIA__0+TYCHO+2MASS` are no longer
  offered, and neither are their directories in the library nor their branches in the backend.
  `Roman` is the system of the mission that `WFIRST` named, with the filters of 2024, and
  `2MASS+Spitzer+WISE` is the system of 2MASS: `GAIA__0+TYCHO+2MASS` had no isochrone files. The
  submodule has to be at the commit of the backend that has them removed.
- The two files of `CTIO__DECam` and of `LSST_DP0` that the backend never read, because their
  metallicities are not in its grid of 34, are removed, so that the tables of these systems in
  Python have the 34 metallicities of the others. The submodule has to be at the commit of the
  backend that has them removed.

### Fixed

- The metadata of the package states its license in a `License` field, where only a
  classifier did.
- Building the package from files that have no git information, such as an archive of a commit
  that no tag names or a copy of the files made without `.git`, failed for want of a date, and so
  did importing a package built from them. The date is that of now when versioneer has none, and
  the version `0+unknown`: releases, which have both, are not affected.
- Two regular expressions and a docstring held a backslash that Python reads as an invalid
  escape sequence, and warns about (a `SyntaxWarning` on Python 3.12, a
  `DeprecationWarning` before): they are raw strings now, with the same value.
- The Zenodo record declared the license GPL-3.0-or-later: the package is
  AGPL-3.0-or-later.
- A survey that was made again with other parameters kept the name of the first one (the hash
  that is part of it was made once): the second survey was written under the name of the first
  and, with caching, taken for it. The hash is made again each time it is asked for.
- The stars of a survey of several generations, and the logs of the backend that the files of the
  partitions keep, came in the order in which the file system listed the files of the generations
  (the generations run together, so even the order of their creation changes): the output of a
  survey differed from a run to the next. They come in the order of the generations.
- Post-processing a survey whose partitions are not flushed by themselves (`pp_auto_flush=False`),
  with `post_process_output` or with `apply_post_process_pipeline_and_flush`, failed: the
  pipelines were applied to the numbers of the partitions and not to their tables.
- `apply_post_process_pipeline_and_flush` ignored its `update_metadata` when the partitions are
  not flushed by themselves: they are flushed at the end, which did not pass it on.
- A survey without a single star (or whose partitioning rule gives every star no partition)
  failed at the last step of the post-processing, after the backend had run, because vaex cannot
  group a table without a row, and left an incomplete file behind. It returns an empty catalogue
  with all its columns, the datasets of its parent particles are empty, and a warning says that
  the survey has no star.
- `Input` given a number of arguments that is not two (the particles and the kernels) failed
  with "No active exception to reraise": it raises a `TypeError` that says what it takes.
- A script that gave `Input` the present-day `mass` and not the initial mass got "No module named
  `__metadata__`" instead of the explanation of the change of the mass keys: it gets the explanation.
- `Input` did not check that there are as many kernels as particles, as its documentation says
  there must be, and the backend was given files that do not match: it raises a `ValueError`.
- `n_gens` and `fsample` of a survey that was not made failed on `None`: they say, like the other
  properties, to run `make_survey` first.
- A survey with no generation (`n_gens=()` or `n_gens=0`) failed on the largest of nothing: it
  raises a `ValueError` that says that `n_gens` must hold at least one generation.
- `make_survey_from_particles` called in a way that is none of the two documented ones (the
  particles and the kernels, or `pname` and `kname`) failed with `UnboundLocalError`: it raises a
  `TypeError` that says what the calls are.
- An isochrone whose oldest age does not end with a white dwarf (luminosity -9.999) failed on an
  index when its points and values were made: it raises a `ValueError` that says what the
  isochrone needs, an oldest age old enough for its most massive star to have died as a white
  dwarf, as completing the (mass, age) space assumes.
- The particles and the kernels of an `Input` can be given as lists, as their documentation says
  (`array_like`): they failed on the shape of a list.
- `len(output)` failed with a `TypeError`, as Python does not pass the methods that it looks up in
  the class on to the table that an `Output` holds: it is the number of stars. An output is false
  when it has no star, as an empty table is (its length and its truth need its catalogue to be
  loaded).
- The protection of the `padova` category of the registry compared the name by identity: it only
  held for the very same string, so a name made another way, or a path to a system in the
  category (`padova/Mine`), went through. It compares by value.
- A name with slashes (`category/name`) was set in a copy of the dictionary that it goes down to,
  so the registry did not get it and reading it back found nothing: it is set in the dictionary
  itself.
- `add_isochrone` put the isochrone itself in the registry, where all the other entries are
  photometric systems, so a survey that was given it failed on the first thing it asked of it:
  it puts the photometric system that is made of it.
- An isochrone made from Python data that was refused (a missing metallicity, a missing column...)
  left its directory behind, empty, and its name could not be used again without `overwrite`: the
  directory is removed, and so is what a failure to write the files had started.
- The names of the columns of an isochrone file were read wrongly when its header had white space
  at its ends (a tab first, spaces or a tab last): an empty name made every column one off. They
  are read whatever the white space is.
- A photometric system with a single magnitude gave its column and not a tuple of columns, and
  particles that all have the same nearest metallicity got too few tables: `itemgetter` gives the
  item itself, and not a tuple of one, when it has a single index. A helper that always gives a
  tuple is used at both places.
- A name with a dot (`m12i.res7100`, say) lost its hash in the names of the files of its input:
  the extensions replaced the last suffix of the name, which the hash is part of, so the particles,
  the kernels, the hash and the list of the files that the backend reads had the same names for
  two inputs of that name, whatever their content. The extensions are added to the name.
- The tables of an isochrone made in Python could not be made: its magnitudes start at the column
  that the layout took for the label, so the first one was selected twice and astropy refused the
  duplicate column names.
- The rows of an isochrone made in Python that share their age and their initial mass were written
  in another order than they were given, as the sort of the writer was not stable (5513 of the
  933476 rows of a copy of `GAIA__DR2` moved), so its tables differed from those of the original:
  the order is kept. A table that is given to the writer is no longer sorted in place.
- An isochrone made from Python data that was refused with `overwrite` took away the isochrone that
  it was to replace: the data is checked before anything is removed.
- An isochrone made from Python data whose metallicities do not have the same ages was given to
  the backend, which aborts without a message when the numbers of ages differ and reads the ages
  of the first metallicity for all of them when only those in the middle differ: it is refused
  with a `ValueError` that names the metallicities.
- The tables of the four systems of CMD 2.1 and 2.2 (`APO__SDSS`, `DCMC`, `Generic__Johnson_UBVRIJHK`
  and `Generic__Stroemgren`) took 0.0152 as the solar metallicity, which is that of PARSEC, where
  the backend and the CMD service take 0.019 for the models of Marigo et al. (2008) that they are
  made of: their metallicities were 0.097 dex off. They have a layout of their own for it,
  `cmd_2_1_formatting`.
- The backend took 0.019 as the solar metallicity of `LSST`, `Roman`, `Euclid`, `JWST__NIRCam` and
  `JWST__MIRI`, which are made of the PARSEC models, where the CMD service takes 0.0152 (0.019 is
  that of the models of Marigo et al. (2008), of the four systems of CMD 2.1 and 2.2, which keep it):
  the isochrones used for a given metallicity were 0.097 dex too metal-rich. The solar metallicity
  is taken from one function of the name of the system, 0.019 for the systems of CMD 2.1 and 2.2
  and 0.0152 for all the others. The submodule has to be at the commit of the backend that has it.
- The photometric systems `LSST` and `LSST_DP0` take the effective wavelengths and the zero points
  of their filters from the instrument `LSST` of the Spanish Virtual Observatory, and not from its
  whole facility `LSST`, which has two filters named `g` and two named `i` since the instrument
  `LSSTv19` was added there in October 2026: they had eight values for six magnitudes.
- A survey no longer contains stars that are neither alive nor dead. The isochrones of the systems of CMD 3.6 and later end with a row that is not a star, above the last star,
  and a star of a mass between the two was interpolated from both: it had the luminosity of a remnant (about 1e-10 solar luminosities) and the magnitudes of a star, so
  that no magnitude limit left it out. In 432 to 450 ages of each of these systems (of 6018 to 6372) that gap is above 0.1% of the mass, and in the largest, at log ages of
  10.06 to 10.12 and metallicities of 0.0005 to 0.0009, it is 44% (0.79 to 1.13 solar masses) and holds half of the bright stars of the isochrone. In the survey of the
  integration test (log age of 9.7 +- 0.4, [Fe/H] of -0.7 +- 0.4), 28% of the stars were of that kind (2695 stars, 1932 now). The backend gives such a mass the values of the
  row that ends the isochrone, a remnant that no magnitude limit lets through. The submodule has to be at the commit of the backend that has the fix.
  A survey that was made before this fix with any system of the library but `APO__SDSS`, `Generic__Johnson_UBVRIJHK`, `DCMC`, `Generic__Stroemgren` and `GAIA__0` (the
  ones of CMD 3.6 and later) contains these stars, more of them for an old and metal-poor population: it should be made again.
- A function of one's own that post-processes a survey no longer makes pandas warn that it doesn't
  allow columns to be created via a new attribute name: the frame that records which columns the
  function reads now sets its record apart from the attribute setting of pandas.
- A survey that is dropped no longer keeps the files of its partitions open. vaex keeps the progress tree of its last
  computation in a module global, which referred to the frames of the groupbys of the statistics of the parent particles
  and, through them, to the open file of every partition (2 descriptors per partition, 16 for the 8 partitions of a small
  survey) until another computation of vaex replaced it: the statistics now let it go. The progress bars are unchanged.
- A photometric system whose facility the SVO filter profile service cannot find no longer makes `PhotoSystem.effective_wavelengths`,
  `zeropoints` and `vega_to_ab_offsets` fail. The service has filters that have no facility in it, as those of `Generic` and `DENIS`
  (astroquery [issue 2899](https://github.com/astropy/astroquery/issues/2899)), which a question about their facility cannot find:
  astroquery then raises an `IndexError` or gives an empty table. The filters of that instrument now have NaN, with a warning that
  names the facility, and the other instruments of a system keep their values. Any other `IndexError`, and a service that cannot be
  reached, are still raised.
- A process that was made by `fork` after its parent had hashed large data with vaex no longer hangs when it hashes itself
  (issue [6](https://github.com/athob/py-Galaxia-ananke/issues/6)): vaex hashes large data with the thread pool of blake3
  (`max_threads=AUTO`), which a forked child inherits without its threads. `vaex.utils.create_hasher` is wrapped so that a
  forked process hashes with one thread, which gives the same digests; the parent keeps its threads. Reported to vaex
  ([2503](https://github.com/vaexio/vaex/issues/2503)) and to blake3-py
  ([127](https://github.com/oconnor663/blake3-py/issues/127)).
- `vaex.open` no longer makes a `ResourceWarning` for every file that it opens (shown in development mode and under
  `-W error`, hidden by default). vaex opens a file twice, once for h5py and once for the memory mapping, which it stores under
  the same key, so the file object that h5py was given was finalized unclosed when the HDF5 file was closed.
  `Hdf5MemoryMapped._open` is wrapped so that this file object is closed with the HDF5 file. Nothing was leaked (no descriptor
  and no mapping is left, and the memory is flat over 200 cycles, measured with vaex 4.19.0 and 4.20.0), and no descriptor is
  held longer than vaex holds it.
- A step of the build of the backend that fails (`configure`, `make` or `make install`) is now an error that names the step,
  says where its log is and gives its last lines, and stops the installation: the package no longer installs without a
  backend, which was only found out at the first import. A `make distclean` that fails, which only cleans the source tree,
  is a warning and the installation goes on.
- Installing again no longer removes the earlier installation of the backend before the new one is built. The earlier
  installation waits aside, next to the cache: if the build fails or is interrupted it is put back, with the logs of the build
  in its `log` folder, so that a failed upgrade no longer leaves a working package without its backend; if the build succeeds,
  the custom photometric systems are copied from it to the new installation, which also fixes an installation whose temporary
  directory was on another file system than the cache, and it is deleted. A build that was killed is recovered at the next one.
- The backend is built in the directory that was checked, the one of the submodule at the root of the repository, wherever the
  build runs from, and no longer in a directory that is taken from the working directory.
- When git cannot initialise the submodule of sources that are a git repository, the installation stops with an error about git
  (the command, the directory and its exit status, with what git says above) and no longer with an error about the install
  script of a backend that is not there. The backend is cloned only when the sources are not a git repository.
- A commit of the backend that cannot be checked out after the clone is now an error that names the commit, and no longer a
  build from the latest commit of the default branch of the backend without a word.
- A clone of the backend that fails is now an error that gives the last lines of what git said, and no longer goes on to a
  checkout that fails on a directory that is not there. The error of the rate limit of GitHub, which the installation meant to
  report as an error of the build, now is one. The pipe from which the output of the clone is read is closed when it is over.
- A GitHub that cannot be asked for the commit of the backend to clone (no network, a proxy, a certificate, a timeout, a
  refusal, an answer that is not GitHub's) is now an error of the build that says what GitHub answered or what to check,
  and no longer a bare error of `urllib`.
- A backend that an earlier run of the check cloned in the same unpacked sources is no longer cloned again, which failed on the
  folder that was there: `setup.py` can be run more than once in the sources that an sdist unpacks into, as `python -m build`
  and pip do, and the backend that is already cloned is only checked out at the commit that the revision pins.
- An installation in a directory that cannot be written to now stops, before anything is built, with the error that the
  installation meant to raise and only built: it says to give write permission to the directory that the cache is in, or to
  define another prefix with the environment variable `ANANKE_SYSTEM_PREFIX`. The check is made by the build and not when the
  package is imported, so that a prefix that is read-only still lets the package be imported.
- The commands that run the backend are now read as a shell reads them, and the paths that they hold are quoted, so that a path
  with a space (the directory of the output, the prefix of the installation) or with a quote is one argument of the command and
  no longer cut in two. `execute` reads all the commands before it starts any, and says so in its documentation: what a shell
  would take apart has to be quoted, with `shlex.quote` or `shlex.join`.
- The backend is built by the `build_py` command, and no longer by a `build_ext` command that setuptools ran because `setup.py`
  declared an extension that was not one (a program that the package runs is not an extension that Python loads). The wheel
  that is built is now tagged `py3-none-any`, there being no extension to make it specific to a platform; only the sdist is
  published.
- `execute` no longer prints `None` for a command that has finished: when the commands that it runs at the same time print
  different numbers of lines, the one that finished first left `JOB 1/2 | None` in the output, with no end of line, so that the next
  line was glued to it (the commands themselves ran correctly).
- `execute` now ends the last line of a command that does not end it, so that the line that a command printed after it is no longer glued
  to it (`JOB 1/2 | abcJOB 2/2 | x`).
- `Photometry._purge(hard=True)` no longer stops with an error, with part of the isochrones removed, when the directory of the
  isochrones holds a file or a link: it removes files and links as well as directories (a link is removed, not what it points to).
- The code of the package no longer raises when it is imported where Python removes the docstrings (`python -OO`): it fills
  some of its docstrings with its defaults when it is imported, and a function that has none is now left as it is. A
  dependency can still fail there: `pyvo`, which `astroquery` imports, did when this was checked.
- Importing the package with `python -O`, which removes the `assert` statements, no longer skips the check that the backend
  was built: it raises the same `AssertionError`, with the same message, as without `-O`.
- The docstrings that list the properties of the particles and of the output (`Input.particles_dictionary_description`, and
  the documentation of `Input` and of `Output`) list them in the alphabetical order of their descriptions, and no longer in an
  order that changed from one run of Python to the next.
- `Output.apply_post_process_pipeline_and_flush` no longer raises a `TypeError` on a machine where Python cannot tell its
  number of CPUs (`os.cpu_count()` is then `None`): it gives one thread to each process, as for a single CPU.
- The type of a partitioning rule (`CallableDFtoInt`) says that it gives the partition of each star, as an array, and no
  longer one integer: a rule that gives an array, as the package needs, did not match its type, and the package ships its type
  hints.
- The documentation of `Output` said that its files hold two root groups, and gave `partition_id` as the key of the input that
  sets the partitions: there are three groups, and the key is `partitionid`. The documentation of `Survey.make_survey`, of
  `Input` and of `make_survey_from_particles` had entries that said TODO (`input_sorter`, `pp_auto_flush`,
  `partitioning_rule`, `caching`, `append_hash`), as did that of `Output.apply_post_process_pipeline_and_flush` and of
  `Output.flush_extra_columns_to_hdf5` (`consolidate_partitions_per_process`, `update_metadata`): they are filled in.
- The documentation build warned of duplicate section labels, for the "Submodules" section that the API pages of a package and
  of its subpackage `photometry` both have: the labels are now made of the name of the page and the title of the section.
- The documentation build gave a warning for the example notebook, whose title was followed by a horizontal rule.
- `Photometry.add_isochrone` says why it refuses a name that has a slash: it raised a `ValueError` with no message.
- The documentation of `Output` named the first part of the key of a magnitude `photosys` in its format and `photo_sys` in the
  line that explains it: it is `photosys` in both.
- With kernels of 3 dimensions (the file of the kernels is named `_d3_den.ebf`, `hdim` is 3), the stars were spread around their
  particle with the distance of the kernels of 6 dimensions, a density proportional to $x^5 (1 - x^2)$ of the distance $x$ in units of
  the size of the kernel, and not that of a kernel of 3 dimensions, $x^2 (1 - x^2)$: the stars were farther from the center of
  the kernel than they have to be (the mean distance was 0.76 of the size of the kernel, and is 0.62). Catalogs made from kernels of
  3 dimensions are to be made again; those from kernels of 6 dimensions, the default, are the same. The backend is updated to
  have it.
- The descriptions of the properties `teff` and `lum` of the output, in its docstring, said that they are in a decimal logarithmic
  scale: they are, as the backend writes them, but the last conversions of the post-processing turn them into K and solar
  luminosities, which the files and the catalogue hold. They say "Surface temperature in Kelvin" and "Stellar luminosity in
  solar luminosities".
- A generation of the backend that sampled no star no longer stops a `partitioning_rule`: the redefinition of the partitions
  failed on its file with `ValueError: zero-size array to reduction operation maximum which has no identity`, from `ebf`, which
  cannot update an item with an empty array. The file is only logged now. With a small sampling factor the first generations
  sample few stars or none (a generation takes the stars of the particles whose expected number of stars, over the generations up
  to it, crosses a half-integer), so that the runs that did not fail had enough sampling for their first generation.

## [0.8.0] - 2026-08-10

### Added

- A grouped structure in the output files: the star catalog is in an HDF5 group of its own,
  `StarCatalog`, next to `ParentParticles`, the group of the parent particles.
- The data of the parent particles, their kernels included, are exported with the mock
  star catalogs, with a record of the mass budgeting properties of the parent stars. The
  export takes the caching into account.
- A monkey-patch of vaex that makes it open the HDF5 groups, which the grouped structure
  needs. Importing the package says so with a warning, and silences the log messages of
  vaex.
- Support of astropy 8.

### Changed

- **Breaking:** `Input` takes the mass of the particles under a new key, `massinit`, which is
  their initial mass, in place of the key `mass`, which it no longer accepts. A script that
  passes only `mass` fails: the error meant to explain the change fails itself, on a wrong
  import. The key of the initial mass in the output catalog is renamed too, in the backend.
- **Breaking:** the output files hold their catalog in a group within the HDF5 structure,
  rather than at the root of the file: whoever reads them directly will not find the former
  flat layout.
- vaex is pinned to one version (4.19), which the monkey-patch requires.

## [0.7.0] - 2026-04-15

### Added

- Support of output surveys that are empty: the pipeline goes through, and the backend
  warns, instead of failing, when it appends magnitudes to an empty star population.
- Metadata in the output files: the parameters of the survey, and the logs of the Galaxia
  runs, consolidated in a compact JSON form. The post-processing flags the EBF files it
  modifies in their logs, and can update the metadata when it flushes.
- Python 3.11 and 3.12 are supported, with numpy 2 and astropy 7, and the installation
  works on Python 3.9 and 3.10: a `pyproject.toml` declares the build requirements.
- A GitHub Actions workflow that publishes to TestPyPI and PyPI. For release candidates it
  waits for the CI run of the tagged commit.

### Changed

- **Breaking:** `Input` receives the sizes of the kernels directly, with the argument
  `kernels`, instead of the densities (`rho_pos` and `rho_vel`) it used to compute them
  from: the densities are no longer accepted, and `make_dummy_kernels_input` replaces
  `make_dummy_densities_input`.
- The `former_kernel` option, which kept the former determination of the smoothing
  lengths, is removed, and `k_factor` is plainly a scale factor applied to the kernel
  lengths.
- The license is the GNU Affero General Public License v3 or later, where it had been the
  GNU General Public License v3 or later, and every source file carries a copyright
  notice. The backend, a modified version of Galaxia, is under the original AGPL-3.0 of
  Galaxia as well: the GPL-3.0 text that had been added to it was superfluous and is
  removed, it carries copyright notices, and files of the original Galaxia were restored
  with updated headers.
- The default spectral unit of the photometric zero points is the jansky.
- The backend no longer uses `unary_function` and `binary_function`, which C++17
  removed: it builds with recent compilers.

### Removed

- Python 3.8 is no longer supported.

## [0.6.1] - 2025-06-28

### Added

- The installation stops with an error on Windows, which is not supported.
- Instructions to install from PyPI, in the README.

### Changed

- The installation no longer calls autotools when it compiles the backend: the generated
  files are touched, so that `make` does not try to regenerate them.
- The git submodule is `Galaxia-ananke`, with a capital, and the backend is updated, with
  its new name in particular.

### Fixed

- The photometric filters are found whatever the case of their names, among the filters
  of the SVO Filter Profile Service.

The release candidate 0.6.1rc0 was yanked from PyPI.

## [0.6.0] - 2025-06-20

### Changed

- **Breaking:** the module has a new name, `galaxia_ananke`, in lower case to comply with
  [PEP 8](https://peps.python.org/pep-0008/): imports have to be updated. The name of the
  package follows, in lower case, ahead of the first upload to PyPI.
- The build was reworked to work with versioneer, and so that the git submodule can be
  cloned on the fly from GitHub, at the commit this version pins, when the sources are not
  a git repository, as in an archive or a built tarball. It takes what was learned with
  enbid-ananke.

## [0.5.0] - 2025-05-28

### Added

- Caching: a survey can reuse the output of a previous run of the same input and
  parameters, which it recognizes by a hash of the input and a hash of the survey
  parameters (`caching`; `append_hash` adds the first characters of the hash to the names).
  It is marked as experimental.
- `partitioning_rule` and `input_sorter`, to choose how the particles and the output are
  split in partitions: the partitions are redefined after Galaxia has run, a partition id
  has to be positive, and a negative one marks stars that are left out of the output.
- Post-processing in a process pool instead of threads, with `max_pp_workers` and
  `pp_auto_flush`, which is on by default: it uses pathos, a new dependency, and
  `classproperty`, a decorator of the package that can be pickled.
- `n_gens`, which can also be an iterable of the numbers of the generations to run, and
  replaces `n_jobs`, now deprecated.
- Isochrone tracks: a `Formatting` class that handles the formats of the tracks, a query
  of the track of a given age and metallicity on `PhotoSystem`, and the data of an
  `Isochrone` consolidated as the inputs of a general photometric interpolator.

### Changed

- The spherical coordinates are computed by the post-processing, where they used to be
  expected properties of the output.
- `Input` copes with `rho_vel` being `None`, and the optional key `dform` is truly
  optional.
- The backend gets a new interpolation scheme, a fix of the HST isochrones that the
  package adapts to, and a more consistent determination of the number of stars.

### Fixed

- The JWST MIRI isochrones were missing one.
- The installation failed on a stray comma.

## [0.4.0] - 2024-10-17

### Added

- The documentation, built with Sphinx and hosted on Read the Docs, with the example
  notebook.
- `n_jobs`, to run several instances of Galaxia in parallel, each generating an
  independent catalog from the same input and parameters, and `verbose`, to control what
  the pipeline prints.
- A `partitionid` column in the input and the output: the catalog is written in one HDF5
  file per partition. The conversion from EBF to HDF5, the post-processing and the
  flushing of the output run in several threads, one per partition.
- A check that the system has what building the backend needs (git, GNU make and g++, with
  their minimum versions), before the build is attempted.
- The metadata of the module hold the full license text, and `.zenodo.json` holds the
  metadata of the Zenodo record.

### Changed

- The version is now derived from the git tags by versioneer.
- The modules `constants`, `defaults` and `templates` are private, so that the
  documentation leaves them out: `_constants`, `_defaults` and `_templates`.
- The querying of the SVO Filter Profile Service is improved, and each parent particle
  kernel has only one star at its center.

## Before 0.4.0

py-Galaxia-ananke was in development long before 0.4.0: the repository dates from June
2022, and the versions below are pre-releases, tagged while the package was taking shape
and not documented as they were made: their GitHub releases hold little more than a link to
the comparison. What follows is a rough history, put together afterwards from the commit
history: the dates are those of the tagged commits, and the descriptions are far from
exhaustive. None of these versions, nor 0.4.0 and 0.5.0, was uploaded to PyPI.

### Alpha versions, 2022-2023

- `v0.0.0-alpha`, 2022-12-14: the first implementation of the wrapper, from June 2022,
  with a `setup.py` that deals with the Galaxia git submodule, a testing notebook (from
  November), the adaptation to the new `photoCateg` parameter of Galaxia, the loading of
  new isochrones on the fly with more control over which isochrone to use (December), and
  the reorganization of the input, survey and output code into the `Input`, `Survey` and
  `Output` classes.
- `v0.1.0-alpha`, 2023-03-21: the output opened as a vaex DataFrame, the location of the
  cache chosen at installation to fit the Python environment, pre-generated Galaxia input
  files accepted by `Input`, the missing right ascension, declination, longitude and
  latitude added to the output, faster conversion from EBF to HDF5, the LSST photometric
  system corrected, a consolidated default color-magnitude box, vaex among the
  dependencies, and `git submodule update --init` forced at installation.
- `v0.1.1-alpha`, 2023-03-21: attempts at fixing an issue with `/dev/tty`, and the version
  number corrected.
- `v0.1.2-alpha`, 2023-04-07: the velocities among the exported keys, more of the output
  exposed as attributes of the vaex DataFrame, and `cmd_magnames` accepted as a
  dictionary.
- `v0.2.0-alpha` and `v0.2.1-alpha`, 2023-04-07, and `v0.2.2-alpha`, 2023-04-12: a change
  of name, from `Galaxia` to `Galaxia_ananke`, and the repository URL that goes with it
  (py-Galaxia became py-Galaxia-ananke), then the renaming of the git submodule (`galaxia`
  became `galaxia_ananke`, then `galaxia-ananke`) and a typo patched in it.
- `v0.2.3-alpha`, 2023-06-04: work on the installation: an error when `install-sh` has no
  permission to execute and the permission set on it, an error when `sys.prefix` cannot be
  written to, a function that compares sets of keys, and looser requirements on the input
  particles.
- `v0.2.4-alpha`, 2023-07-02: the Euclid (Padova) and the JWST (NIRCam and MIRI)
  isochrones, an attempt at Roman ones, `__setitem__` for `Output`, and class methods for
  what py-ananke needs (setting the isochrones, making the export keys).

### Beta versions, 2023-2024

- `v0.3.0-beta`, 2023-11-23: the first GitHub Actions workflow (August 2023), with flake8
  linting and the first tests, run with pytest; typing annotations; the post-processing of
  the output, and a method that converts ICRS coordinates to galactic ones; Gaia DR2
  isochrones, and GAIA as the default photometric system; dummy input generators; a new
  determination of the smoothing lengths, with a scale factor `k_factor` and a flag for the
  former one; checks of the lengths of the particle arrays and a default `parentid`; the
  tags of the file templates held in a singleton; a requirement of Python 3.7.12 to 3.10;
  and better documentation and error catching at installation.
- `v0.3.0-beta2`, 2023-11-30: a minimum version of vaex (4.17) among the dependencies.
- `v0.3.1-beta`, 2024-04-17: the versions of the dependencies constrained, the Python
  requirement aligned with numpy's (3.8 to 3.10), `PhotoSystem` objects in the
  `photometry` module that interface with the isochrones, a new naming convention for the
  photometric systems and their filters (which the release notes warn about) made safe for
  Python names, the SVO Filter Profile Service interface with band names that match it and
  the effective wavelength of each band, the solar position and velocity taken from
  astropy's Galactocentric frame by default, the constants split into templates and
  defaults, and `setuptools` in place of `distutils`.
- `v0.4.0-beta`, 2024-08-16, and `v0.4.0-beta2`, 2024-08-21: the first Sphinx documentation,
  on Read the Docs.
- `v0.4.0b3`, 2024-09-01: versioneer added, and the documentation formatting worked on.

Nothing was tagged between `v0.3.1-beta` (April 2024) and `v0.4.0-beta` (August 2024), but
the work went on: the commits of those months add the partition id to the input and the
output, run several instances of Galaxia in parallel, convert and post-process in several
threads, improve the metadata, and prepare the documentation, which 0.4.0 describes.

[Unreleased]: https://github.com/athob/py-Galaxia-ananke/compare/v1.0.1...develop
[1.0.1]: https://github.com/athob/py-Galaxia-ananke/compare/v1.0.0...v1.0.1
[1.0.0]: https://github.com/athob/py-Galaxia-ananke/compare/v0.8.0...v1.0.0
[0.8.0]: https://github.com/athob/py-Galaxia-ananke/compare/v0.7.0...v0.8.0
[0.7.0]: https://github.com/athob/py-Galaxia-ananke/compare/v0.6.1...v0.7.0
[0.6.1]: https://github.com/athob/py-Galaxia-ananke/compare/v0.6.0...v0.6.1
[0.6.0]: https://github.com/athob/py-Galaxia-ananke/compare/v0.5.0...v0.6.0
[0.5.0]: https://github.com/athob/py-Galaxia-ananke/compare/v0.4.0...v0.5.0
[0.4.0]: https://github.com/athob/py-Galaxia-ananke/compare/v0.3.1-beta...v0.4.0
