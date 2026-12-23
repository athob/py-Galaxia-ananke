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
Tests of the license files that .github/scripts/check_dist.py asks of the sdist: the headers of the files say that
LICENSE and COPYRIGHT are at the root of the source tree, so the sdist holds both, and setup.cfg names both as its
license files (setuptools only takes LICENSE by itself). They build nothing: the archive is made in a temporary directory.
"""
import configparser
import importlib.util
import pathlib
import tarfile

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[2]
_spec = importlib.util.spec_from_file_location("check_dist", ROOT / ".github" / "scripts" / "check_dist.py")
check_dist = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(check_dist)


def make_sdist(directory, leave_out=()):
    path = directory / "galaxia_ananke-1.0.0.tar.gz"
    with tarfile.open(path, "w:gz") as archive:
        for name in check_dist.SDIST_REQUIRED:
            if name not in leave_out:
                archive.addfile(tarfile.TarInfo(f"galaxia_ananke-1.0.0/{name}"))
    return path


@pytest.mark.parametrize("name", ["LICENSE", "COPYRIGHT", "requirements.txt"])
def test_the_script_asks_the_sdist_for_the_license_the_copyright_and_the_requirements(tmp_path, name):
    assert check_dist.check_sdist(make_sdist(tmp_path)) == []
    problems = check_dist.check_sdist(make_sdist(tmp_path, leave_out=(name,)))
    assert len(problems) == 1 and f"missing {name}" in problems[0]


def test_setup_cfg_names_the_license_and_the_copyright_as_the_license_files_of_the_sdist():
    config = configparser.ConfigParser()
    config.read(ROOT / "setup.cfg")
    assert config["metadata"]["license_files"].split() == ["LICENSE", "COPYRIGHT"]
