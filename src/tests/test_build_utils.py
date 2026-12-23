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
Tests of the tools that build the package (src/_build_utils.py): what the system must have, the lookup of the commit of the
backend that GitHub is asked for, what is done with the cache of a previous installation, and the commands that setuptools runs.
Tests that build a backend are in test_build_galaxia.py, and those that fetch one with git in test_check_galaxia_submodule.py.
"""
import contextlib
import errno
import io
import json
import os
import pathlib
import re
import urllib.error
import urllib.request
from unittest import mock

import pytest

pytest.importorskip('setuptools')
pytest.importorskip('distutils.errors')

from setuptools import Distribution
from setuptools.command.build_py import build_py

from .. import _build_utils as build
from .utils import in_tmp_wd, fake_commands, patch_cache

GOOD_COMMANDS = {'git': 'git version 2.43.0', 'make': 'GNU Make 4.3', 'g++': 'g++ (GCC) 11.2.0'}


@contextlib.contextmanager
def quiet():
    """The tools print to the terminal, even when the output is redirected: not in the tests."""
    with mock.patch.object(build, 'say', lambda text: None):
        yield


# -- the system has what is needed --------------------------------------------------

def test_a_system_with_everything_is_accepted():
    with fake_commands(GOOD_COMMANDS):
        build.verify_system_dependencies()


@pytest.mark.parametrize('missing, words', [('git', 'git'), ('make', 'gnumake'), ('g++', 'C++ compiler')])
def test_a_command_that_is_missing_is_refused_by_name(missing, words):
    with fake_commands({name: output for name, output in GOOD_COMMANDS.items() if name != missing}):
        with pytest.raises(OSError, match=f'does not have .*{re.escape(words)}'):
            build.verify_system_dependencies()


def test_the_system_is_checked_for_git_first():
    with fake_commands({}):
        with pytest.raises(OSError, match='does not have git'):
            build.verify_system_dependencies()


@pytest.mark.parametrize('make, accepted', [('4.2', True), ('4.1', False), ('4.2.1', True), ('4.4.1', True), ('3.82', False), ('4.10', True)])
def test_the_oldest_make_is_4_2(make, accepted):
    with fake_commands({**GOOD_COMMANDS, 'make': f'GNU Make {make}'}):
        if accepted:
            build.verify_system_dependencies()
        else:
            with pytest.raises(OSError, match=f'gnumake v{make} installed, but galaxia_ananke requires v4.2'):
                build.verify_system_dependencies()


@pytest.mark.parametrize('gpp, accepted', [('8.5.0', True), ('8.4.9', False), ('13.2.0', True), ('7.5.0', False), ('10.0.0', True)])
def test_the_oldest_gpp_is_8_5(gpp, accepted):
    with fake_commands({**GOOD_COMMANDS, 'g++': f'g++ (GCC) {gpp}'}):
        if accepted:
            build.verify_system_dependencies()
        else:
            with pytest.raises(OSError, match=f'g\\+\\+ v{gpp} installed, but galaxia_ananke requires v8.5'):
                build.verify_system_dependencies()


def test_the_oldest_versions_are_the_ones_the_readme_gives():
    assert (str(build.MIN_MAKE_VERSION), str(build.MIN_GPP_VERSION)) == ('4.2', '8.5')


# -- the helpers --------------------------------------------------------------------

def test_say_writes_the_text_and_a_space(capsys):
    # no terminal here: with one, say would also write to it, in the middle of the output of the tests
    with mock.patch.object(pathlib.Path, 'exists', return_value=False):
        build.say('Building')
    assert capsys.readouterr().out == 'Building '


def test_say_also_writes_to_the_terminal_when_the_output_is_redirected():
    with mock.patch.object(pathlib.Path, 'exists', return_value=True), mock.patch('builtins.open', mock.mock_open()) as opened:
        build.say('Building')
    opened.assert_called_once_with('/dev/tty', 'w')
    opened().write.assert_called_once_with('Building ')


def test_say_does_without_a_terminal():
    with mock.patch.object(pathlib.Path, 'exists', return_value=False), mock.patch('builtins.open', mock.mock_open()) as opened:
        build.say('Building')
    opened.assert_not_called()


@pytest.mark.parametrize('error', [OSError('no tty'), PermissionError('not allowed')])
def test_say_does_without_a_terminal_that_cannot_be_written_to(error):
    with mock.patch.object(pathlib.Path, 'exists', return_value=True), mock.patch('builtins.open', side_effect=error):
        build.say('Building')


def test_say_does_not_write_to_the_terminal_when_the_output_is_one():
    class Terminal(io.StringIO):
        def isatty(self):
            return True
    with mock.patch('sys.stdout', Terminal()), mock.patch('builtins.open', mock.mock_open()) as opened:
        build.say('Building')
    opened.assert_not_called()


def test_all_files_lists_the_files_of_the_directories_and_their_subdirectories_from_the_base(tmp_path):
    for name in ('a/x.txt', 'a/b/y.txt', 'c/z.txt', 'd/ignored.txt'):
        (tmp_path / name).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / name).write_text('')
    assert sorted(build.all_files('a', 'c', basedir=tmp_path)) == ['a/b/y.txt', 'a/x.txt', 'c/z.txt']


def test_all_files_of_a_directory_that_does_not_exist_is_nothing(tmp_path):
    assert build.all_files('nowhere', basedir=tmp_path) == []


@in_tmp_wd
def test_all_files_takes_the_base_to_be_the_working_directory():
    pathlib.Path('a').mkdir()
    pathlib.Path('a/x.txt').write_text('')
    assert build.all_files('a') == ['a/x.txt']


def test_the_package_data_is_the_marker_of_the_type_hints_and_the_license_of_the_package_and_builds_nothing(monkeypatch):
    calls = []
    monkeypatch.chdir(build.ROOT_DIR)
    with mock.patch.object(build, 'verify_system_dependencies', lambda: calls.append('verify')), \
            mock.patch.object(build, 'build_and_install_galaxia', lambda *a: calls.append('build')):
        data = build.make_package_data()
    assert calls == []                                                  # reading setup.py builds nothing
    assert list(data) == [build.NAME]
    assert data[build.NAME][0] == 'py.typed'                            # PEP 561: the marker of the type hints
    assert {'__license__/LICENSE', '__license__/__init__.py'} <= set(data[build.NAME])
    assert all(name.startswith('__license__/') for name in data[build.NAME][1:])


def test_setuptools_ships_the_marker_of_the_type_hints_with_the_package(monkeypatch):
    # what the wheel and the sdist hold of the package is what setuptools collects of it with its package data (alone: with
    # include_package_data, setuptools would also run egg_info, which writes in the tree)
    monkeypatch.chdir(build.ROOT_DIR)
    distribution = Distribution({'name': build.NAME, 'packages': [build.NAME], 'package_dir': {'': build.SRC_DIR},
                                 'package_data': build.make_package_data()})
    command = build_py(distribution)
    command.finalize_options()
    command.analyze_manifest()
    package_dir = build.ROOT_DIR / build.SRC_DIR / build.NAME
    shipped = command.find_data_files(build.NAME, str(package_dir))
    assert {'py.typed', '__license__/LICENSE'} <= {pathlib.Path(path).relative_to(package_dir).as_posix() for path in shipped}


def test_the_autotools_files_are_made_and_made_recent(tmp_path):
    # so that make does not try to remake them with autotools, which the system may not have
    build.touch_autotools_files(tmp_path)
    names = ['Makefile.am', 'configure.ac', 'aclocal.m4', 'Makefile.in', 'configure', 'config.h.in']
    assert all((tmp_path / name).is_file() for name in names)
    old = 1_000_000_000
    for name in names:
        os.utime(tmp_path / name, (old, old))
    build.touch_autotools_files(tmp_path)
    assert all((tmp_path / name).stat().st_mtime > old + 1_000 for name in names)


# -- the commit of the backend that GitHub knows ------------------------------------

class Response:
    """What urlopen gives: a context manager that reads the body and has headers."""
    def __init__(self, body, headers=None):
        self.body, self.headers = json.dumps(body).encode('utf-8'), headers or {}

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def read(self):
        return self.body

    def info(self):
        return mock.Mock(get_content_charset=lambda default: default)


def lookup(tree, headers=None, **call):
    """get_submodule_commit with GitHub answering with this tree: (what it returns, the url it asked)."""
    asked = []

    def urlopen(request, context=None):
        asked.append(request.full_url)
        return Response({'tree': tree}, headers)
    arguments = dict(repo_owner='athob', repo_name='py-Galaxia-ananke', commit_sha='abc123', submodule_path='Galaxia-ananke')
    arguments.update(call)
    with mock.patch.object(urllib.request, 'urlopen', urlopen):
        return build.get_submodule_commit(**arguments), asked[0]


TREE = [{'path': 'README.md', 'type': 'blob', 'sha': '1' * 40},
        {'path': 'Galaxia-ananke-notes.md', 'type': 'blob', 'sha': '3' * 40},       # the name of the submodule is the start of its name
        {'path': 'Galaxia-ananke', 'type': 'commit', 'sha': 'c' * 40},
        {'path': 'src', 'type': 'tree', 'sha': '2' * 40}]


def test_the_commit_of_the_submodule_is_the_one_that_github_gives_for_that_commit_of_the_repository():
    sha, url = lookup(TREE)
    assert sha == 'c' * 40
    assert url == 'https://api.github.com/repos/athob/py-Galaxia-ananke/git/trees/abc123?recursive=1'


def test_a_path_that_is_not_a_submodule_is_a_value_error():
    with pytest.raises(ValueError, match="'src' is not a submodule \\(type: tree\\)"):
        lookup(TREE, submodule_path='src')


@pytest.mark.parametrize('tree', [TREE, []])
def test_a_path_that_is_not_in_the_tree_is_a_file_not_found_error(tree):
    with pytest.raises(FileNotFoundError, match="Submodule path 'nowhere' not found"):
        lookup(tree, submodule_path='nowhere')


def test_a_response_that_says_that_the_limit_is_reached_is_an_error_that_says_when_it_resets():
    # even though this response itself is good: the one after it would not be
    with pytest.raises(RuntimeError, match='rate limit exceeded. Reset at 1700000000'):
        lookup(TREE, headers={'X-RateLimit-Remaining': '0', 'X-RateLimit-Reset': '1700000000'})


def test_a_response_with_requests_left_is_used():
    assert lookup(TREE, headers={'X-RateLimit-Remaining': '59'})[0] == 'c' * 40


def http_error(code, reason):
    return urllib.error.HTTPError('https://api.github.com', code, reason, {}, None)


def test_a_refusal_for_the_rate_limit_is_an_error_that_says_to_try_later():
    with mock.patch.object(urllib.request, 'urlopen', side_effect=http_error(403, 'API Rate Limit exceeded')):
        with pytest.raises(RuntimeError, match='Try again later'):
            build.get_submodule_commit('athob', 'py-Galaxia-ananke', 'abc123', 'Galaxia-ananke')


@pytest.mark.parametrize('code, reason', [(403, 'Forbidden'), (404, 'Not Found'), (500, 'Server Error')])
def test_any_other_http_error_is_raised_as_it_is(code, reason):
    with mock.patch.object(urllib.request, 'urlopen', side_effect=http_error(code, reason)):
        with pytest.raises(urllib.error.HTTPError) as error:
            build.get_submodule_commit('athob', 'py-Galaxia-ananke', 'abc123', 'Galaxia-ananke')
    assert error.value.code == code


# -- the cache of a previous installation -------------------------------------------

@pytest.fixture
def cache(tmp_path, monkeypatch):
    """The places of the cache, under a temporary directory: where the build puts what it makes."""
    return patch_cache(monkeypatch, tmp_path)


def make_old_installation(cache, custom=True):
    (cache.CACHE / 'bin').mkdir(parents=True)
    (cache.CACHE / 'bin' / 'galaxia').write_text('old')
    (cache.ISOCHRONES_PATH / 'padova').mkdir(parents=True)
    (cache.ISOCHRONES_PATH / 'padova' / 'iso.dat').write_text('old data')
    if custom:
        (cache.ISOCHRONES_PATH / build.CUSTOM_PHOTOCAT / 'Mine').mkdir(parents=True)
        (cache.ISOCHRONES_PATH / build.CUSTOM_PHOTOCAT / 'Mine' / 'isochrone.dat').write_text('my own system')


def make_new_installation(cache, isochrones=True):
    """What a build makes in the cache, which is where the earlier installation was."""
    (cache.CACHE / 'bin').mkdir(parents=True)
    (cache.CACHE / 'bin' / 'galaxia').write_text('new')
    if isochrones:
        (cache.ISOCHRONES_PATH / 'padova').mkdir(parents=True)
        (cache.ISOCHRONES_PATH / 'padova' / 'iso.dat').write_text('new data')


def my_systems(cache):
    return cache.ISOCHRONES_PATH / build.CUSTOM_PHOTOCAT / 'Mine' / 'isochrone.dat'


def test_the_earlier_installation_waits_next_to_the_cache_and_goes_to_be_deleted_next_to_it(cache):
    assert build.installation_aside().parent == build.installation_to_delete().parent == cache.CACHE.parent
    assert len({cache.CACHE, build.installation_aside(), build.installation_to_delete()}) == 3


def test_without_an_earlier_installation_there_is_nothing_to_put_aside(cache):
    build.put_earlier_installation_aside()
    assert not cache.CACHE.exists() and not build.installation_aside().exists()


def test_the_earlier_installation_is_put_aside_whole(cache):
    make_old_installation(cache)
    build.put_earlier_installation_aside()
    aside = build.installation_aside()
    assert not cache.CACHE.exists()
    assert (aside / 'bin' / 'galaxia').read_text() == 'old'
    assert (aside / cache.ISOCHRONES_PATH.relative_to(cache.CACHE) / 'padova' / 'iso.dat').read_text() == 'old data'
    assert (aside / cache.ISOCHRONES_PATH.relative_to(cache.CACHE) / build.CUSTOM_PHOTOCAT / 'Mine').is_dir()


# -- giving up the earlier installation

def test_the_custom_photometric_systems_go_to_the_new_installation_and_the_earlier_one_is_given_up(cache):
    make_old_installation(cache)
    build.put_earlier_installation_aside()
    make_new_installation(cache)
    build.give_up_earlier_installation()
    assert my_systems(cache).read_text() == 'my own system'
    assert (cache.ISOCHRONES_PATH / 'padova' / 'iso.dat').read_text() == 'new data'            # next to the new data
    assert (cache.CACHE / 'bin' / 'galaxia').read_text() == 'new'
    assert sorted(path.name for path in cache.CACHE.parent.iterdir()) == [cache.CACHE.name]    # nothing is left next to it


def test_the_custom_photometric_systems_go_to_a_new_installation_that_has_no_isochrones_directory(cache):
    make_old_installation(cache)
    build.put_earlier_installation_aside()
    make_new_installation(cache, isochrones=False)
    build.give_up_earlier_installation()
    assert my_systems(cache).read_text() == 'my own system'


def test_without_custom_photometric_systems_the_new_installation_gets_none(cache):
    make_old_installation(cache, custom=False)
    build.put_earlier_installation_aside()
    make_new_installation(cache)
    build.give_up_earlier_installation()
    assert not (cache.ISOCHRONES_PATH / build.CUSTOM_PHOTOCAT).exists()
    assert not build.installation_aside().exists() and not build.installation_to_delete().exists()


def test_giving_up_when_there_is_no_earlier_installation_does_nothing(cache):
    make_new_installation(cache)
    build.give_up_earlier_installation()
    assert (cache.CACHE / 'bin' / 'galaxia').read_text() == 'new' and not build.installation_to_delete().exists()


def test_the_custom_photometric_systems_are_merged_with_those_that_the_new_installation_has_in_their_place(cache):
    make_old_installation(cache)
    build.put_earlier_installation_aside()
    make_new_installation(cache)
    (cache.ISOCHRONES_PATH / build.CUSTOM_PHOTOCAT / 'Theirs').mkdir(parents=True)
    (cache.ISOCHRONES_PATH / build.CUSTOM_PHOTOCAT / 'Theirs' / 'isochrone.dat').write_text('their system')
    build.give_up_earlier_installation()
    assert my_systems(cache).read_text() == 'my own system'
    assert (cache.ISOCHRONES_PATH / build.CUSTOM_PHOTOCAT / 'Theirs' / 'isochrone.dat').read_text() == 'their system'


def test_the_earlier_installation_stays_aside_with_its_custom_systems_if_they_cannot_be_copied(cache):
    make_old_installation(cache)
    build.put_earlier_installation_aside()
    make_new_installation(cache)
    with mock.patch('shutil.copytree', side_effect=OSError(errno.ENOSPC, 'No space left on device')):
        with pytest.raises(OSError):
            build.give_up_earlier_installation()
    aside = build.installation_aside()
    custom = aside / cache.ISOCHRONES_PATH.relative_to(cache.CACHE) / build.CUSTOM_PHOTOCAT
    assert (custom / 'Mine' / 'isochrone.dat').is_file()
    assert not build.installation_to_delete().exists()


def test_an_earlier_installation_that_cannot_be_deleted_is_a_warning_and_is_deleted_by_the_next_build(cache):
    make_old_installation(cache)
    build.put_earlier_installation_aside()
    make_new_installation(cache)
    with mock.patch('shutil.rmtree', side_effect=PermissionError(errno.EACCES, 'Permission denied')):
        with pytest.warns(RuntimeWarning, match="Could not delete the earlier installation"):
            build.give_up_earlier_installation()
    assert not build.installation_aside().exists() and build.installation_to_delete().is_dir()
    assert my_systems(cache).read_text() == 'my own system'
    build.recover_from_a_stopped_build()
    assert not build.installation_to_delete().exists() and (cache.CACHE / 'bin' / 'galaxia').read_text() == 'new'


# -- restoring the earlier installation

def test_a_build_that_stopped_is_replaced_by_the_earlier_installation(cache):
    make_old_installation(cache)
    build.put_earlier_installation_aside()
    make_new_installation(cache)
    (cache.CACHE / 'bin' / 'partial').write_text('what the build made before it stopped')
    build.restore_earlier_installation()
    assert (cache.CACHE / 'bin' / 'galaxia').read_text() == 'old' and not (cache.CACHE / 'bin' / 'partial').exists()
    assert (cache.ISOCHRONES_PATH / 'padova' / 'iso.dat').read_text() == 'old data'
    assert my_systems(cache).read_text() == 'my own system'
    assert not build.installation_aside().exists()


def test_the_logs_of_the_build_that_stopped_take_the_place_of_the_earlier_ones(cache):
    make_old_installation(cache)
    (cache.GALAXIA_LOG).mkdir(parents=True)
    (cache.GALAXIA_LOG / 'Galaxia-configure.log').write_text('log of the earlier build')
    build.put_earlier_installation_aside()
    make_new_installation(cache)
    cache.GALAXIA_LOG.mkdir(parents=True)
    (cache.GALAXIA_LOG / 'Galaxia-make.log').write_text('log of the build that failed')
    build.restore_earlier_installation()
    assert sorted(path.name for path in cache.GALAXIA_LOG.iterdir()) == ['Galaxia-make.log']
    assert (cache.GALAXIA_LOG / 'Galaxia-make.log').read_text() == 'log of the build that failed'


def test_the_logs_of_the_earlier_installation_are_kept_if_the_build_that_stopped_made_none(cache):
    make_old_installation(cache)
    cache.GALAXIA_LOG.mkdir(parents=True)
    (cache.GALAXIA_LOG / 'Galaxia-make.log').write_text('log of the earlier build')
    build.put_earlier_installation_aside()
    make_new_installation(cache)
    build.restore_earlier_installation()
    assert (cache.GALAXIA_LOG / 'Galaxia-make.log').read_text() == 'log of the earlier build'


def test_without_an_earlier_installation_what_a_build_that_stopped_made_is_left(cache):
    make_new_installation(cache)
    cache.GALAXIA_LOG.mkdir(parents=True)
    (cache.GALAXIA_LOG / 'Galaxia-make.log').write_text('log of the build that failed')
    build.restore_earlier_installation()
    assert (cache.CACHE / 'bin' / 'galaxia').read_text() == 'new'
    assert (cache.GALAXIA_LOG / 'Galaxia-make.log').read_text() == 'log of the build that failed'


# -- recovering from a build that was killed

def test_there_is_nothing_to_recover_when_no_build_was_stopped(cache):
    make_old_installation(cache)
    build.recover_from_a_stopped_build()
    assert (cache.CACHE / 'bin' / 'galaxia').read_text() == 'old' and my_systems(cache).is_file()
    assert sorted(path.name for path in cache.CACHE.parent.iterdir()) == [cache.CACHE.name]


def test_an_installation_that_waits_aside_is_put_back_when_the_build_that_put_it_there_was_killed(cache):
    make_old_installation(cache)
    build.put_earlier_installation_aside()
    make_new_installation(cache)                                     # what the build made before it was killed
    build.recover_from_a_stopped_build()
    assert (cache.CACHE / 'bin' / 'galaxia').read_text() == 'old' and my_systems(cache).read_text() == 'my own system'
    assert sorted(path.name for path in cache.CACHE.parent.iterdir()) == [cache.CACHE.name]


def test_an_installation_that_waits_aside_is_put_back_when_the_build_was_killed_before_it_made_anything(cache):
    make_old_installation(cache)
    build.put_earlier_installation_aside()
    build.recover_from_a_stopped_build()
    assert (cache.CACHE / 'bin' / 'galaxia').read_text() == 'old' and my_systems(cache).is_file()


def test_an_installation_to_delete_is_deleted_and_the_complete_new_one_is_kept(cache):
    make_old_installation(cache)
    build.put_earlier_installation_aside()
    make_new_installation(cache)
    build.installation_aside().rename(build.installation_to_delete())            # the build was killed after this
    build.recover_from_a_stopped_build()
    assert (cache.CACHE / 'bin' / 'galaxia').read_text() == 'new'
    assert sorted(path.name for path in cache.CACHE.parent.iterdir()) == [cache.CACHE.name]


def test_nothing_is_renamed_to_another_directory_so_that_no_file_system_can_get_in_the_way(cache):
    real_rename, real_path_rename = os.rename, pathlib.Path.rename

    def only_in_the_same_directory(source, target, *arguments, **keywords):
        if pathlib.Path(source).parent != pathlib.Path(target).parent:
            raise OSError(errno.EXDEV, 'Invalid cross-device link')
        return real_rename(source, target, *arguments, **keywords)

    def path_rename(self, target):
        return only_in_the_same_directory(self, target)
    make_old_installation(cache)
    # pathlib calls os.rename in the recent versions of python, and the function that it kept when it was imported in the older
    # ones (3.9 and 3.10): the two are changed, so that nothing can be renamed from a directory to another
    with mock.patch('os.rename', only_in_the_same_directory), mock.patch.object(pathlib.Path, 'rename', path_rename):
        build.put_earlier_installation_aside()
        make_new_installation(cache)
        build.give_up_earlier_installation()
    assert my_systems(cache).read_text() == 'my own system' and (cache.CACHE / 'bin' / 'galaxia').read_text() == 'new'


# -- the cache has to be possible to make --------------------------------------------

def directories_asked_about(monkeypatch, answer):
    asked = []
    monkeypatch.setattr(os, 'access', lambda path, mode: asked.append((pathlib.Path(path), mode)) or answer)
    return asked


def test_a_cache_that_is_not_made_yet_in_a_directory_that_can_be_written_to_is_accepted(cache):
    assert not cache.CACHE.parent.exists()                               # the nearest directory that exists is asked about
    build.verify_cache_can_be_written()


def test_the_directory_that_has_to_be_writable_is_the_one_that_the_cache_is_in(cache, monkeypatch):
    cache.CACHE.mkdir(parents=True)
    asked = directories_asked_about(monkeypatch, True)
    build.verify_cache_can_be_written()
    assert asked == [(cache.CACHE.parent, os.W_OK | os.X_OK)]            # not the cache: it is renamed, and made again


def test_the_nearest_directory_that_exists_is_asked_about_when_the_one_of_the_cache_is_not_there(cache, monkeypatch):
    cache.CACHE.parent.parent.mkdir(parents=True, exist_ok=True)
    asked = directories_asked_about(monkeypatch, True)
    build.verify_cache_can_be_written()
    assert asked == [(cache.CACHE.parent.parent, os.W_OK | os.X_OK)]


def test_a_cache_that_cannot_be_made_is_refused_with_what_to_do(cache, monkeypatch):
    cache.CACHE.parent.mkdir(parents=True)
    directories_asked_about(monkeypatch, False)
    advice = (f"give write permission to directory {cache.CACHE.parent} or define a custom system prefix via the environment "
              "variable ANANKE_SYSTEM_PREFIX")
    with pytest.raises(PermissionError, match=re.escape(advice)):
        build.verify_cache_can_be_written()


@pytest.mark.skipif(os.geteuid() == 0, reason="root can write anywhere")
def test_a_directory_that_the_system_does_not_let_the_cache_be_made_in_is_refused(tmp_path, monkeypatch):
    prefix = tmp_path / "read-only"
    prefix.mkdir()
    prefix.chmod(0o555)
    patch_cache(monkeypatch, prefix)
    try:
        with pytest.raises(PermissionError, match="Installation cannot complete"):
            build.verify_cache_can_be_written()
    finally:
        prefix.chmod(0o755)


# -- the commands that setuptools runs ----------------------------------------------

def build_py_of_the_package():
    """The build_py command of the package, without the layer versioneer puts on it."""
    command = build.make_cmdclass()['build_py']
    return next(c for c in command.__mro__ if c.__name__ == '_build_py')


def run_build_py(**replaced):
    """Run the command with the steps replaced: the order in which they were called, and what they were given."""
    from setuptools import Distribution
    from setuptools.command.build_py import build_py
    calls = []
    steps = {'verify_system_dependencies': lambda: calls.append(('verify',)),
             'verify_cache_can_be_written': lambda: calls.append(('cache',)),
             'check_galaxia_submodule': lambda root: calls.append(('check', root)),
             'build_and_install_galaxia': lambda path: calls.append(('build', path))}
    steps.update(replaced)
    with contextlib.ExitStack() as stack:
        stack.enter_context(mock.patch.object(build_py, 'run', lambda self: calls.append(('python',))))
        for name, step in steps.items():
            stack.enter_context(mock.patch.object(build, name, step))
        build_py_of_the_package()(Distribution()).run()
    return calls


def test_build_py_goes_through_the_python_modules_the_system_the_cache_the_submodule_and_the_backend_in_that_order():
    assert run_build_py() == [('python',), ('verify',), ('cache',), ('check', build.ROOT_DIR),
                              ('build', build.ROOT_DIR / build.GALAXIA_SUBMODULE_NAME)]


def test_build_py_stops_when_the_system_lacks_what_is_needed():
    def refuse():
        raise OSError('no compiler')
    calls = []
    with pytest.raises(OSError, match='no compiler'):
        calls = run_build_py(verify_system_dependencies=refuse)
    assert calls == []


def test_build_py_stops_when_the_cache_cannot_be_written_before_it_asks_git_for_anything():
    def refuse():
        raise PermissionError('no write permission')
    checked = []
    with pytest.raises(PermissionError, match='no write permission'):
        run_build_py(verify_cache_can_be_written=refuse, check_galaxia_submodule=lambda root: checked.append(root))
    assert checked == []


def test_build_py_does_not_build_a_backend_that_cannot_be_used():
    built = []

    def refuse(root):
        raise PermissionError('install-sh cannot be run')
    with pytest.raises(PermissionError):
        run_build_py(check_galaxia_submodule=refuse, build_and_install_galaxia=lambda path: built.append(path))
    assert built == []


def test_build_py_builds_the_backend_it_checked_wherever_it_runs(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    calls = run_build_py()
    checked = [root for step, *rest in calls if step == 'check' for root in rest]
    built = [path for step, *rest in calls if step == 'build' for path in rest]
    assert pathlib.Path(built[0]).resolve() == (pathlib.Path(checked[0]) / build.GALAXIA_SUBMODULE_NAME).resolve()


def test_the_commands_of_the_build_are_those_of_versioneer_and_a_test_command_that_does_nothing():
    from setuptools import Distribution
    from setuptools.command.build_py import build_py
    commands = build.make_cmdclass()
    assert 'sdist' in commands and 'build_py' in commands              # what versioneer adds, over the build_py of the package
    assert issubclass(commands['build_py'], build_py)
    # the build_py of the package, under the one of versioneer
    assert [c.__name__ for c in commands['build_py'].__mro__].count('_build_py') == 1
    test = commands['test'](Distribution())
    assert test.user_options == [] and test.description == 'run tests'
    assert test.initialize_options() is None and test.finalize_options() is None and test.run() is None


if __name__ == '__main__':
    pass


# -- the requirements of the package, read from a file ----------------------------------------------------------------------------------------

def test_the_requirements_are_the_lines_of_the_file_without_the_comments_and_the_blank_lines(tmp_path):
    path = tmp_path / "requirements.txt"
    path.write_text("# a comment\n\nnumpy>=1.22,<3\n  pandas >= 2 , < 4   # why\n\n\tscikit-learn>=1.1,<2\n", encoding="utf-8")
    assert build.read_requirements(path) == ["numpy>=1.22,<3", "pandas >= 2 , < 4", "scikit-learn>=1.1,<2"]
    assert build.read_requirements(str(path)) == build.read_requirements(path)
    path.write_text("numpy", encoding="utf-8")                                      # (a name without bounds is a requirement)
    assert build.read_requirements(path) == ["numpy"]


@pytest.mark.parametrize("text, message", [
    ("-r other.txt\n", "line 1"),
    ("numpy>=1\n-e .\n", "line 2"),
    ("numpy>=1;python_version<'3.10'\n", "marker"),
    ("numpy[extra]>=1\n", "extra"),
    ("numpy @ https://example.org/numpy.whl\n", "URL"),
    ("numpy>=1\nNumPy<3\n", "twice"),
    ("numpy>=1\nnot a requirement at all\n", "line 2"),
    ("numpy>=1,<\n", "line 1"),
    ("# nothing but a comment\n\n", "no requirement"),
    ("", "no requirement"),
])
def test_a_line_that_is_not_the_name_of_a_package_with_its_bounds_a_package_twice_and_an_empty_file_are_refused(tmp_path, text, message):
    path = tmp_path / "requirements.txt"
    path.write_text(text, encoding="utf-8")
    with pytest.raises(ValueError, match=message):
        build.read_requirements(path)


def test_a_missing_requirements_file_is_a_file_not_found_error(tmp_path):
    with pytest.raises(FileNotFoundError):
        build.read_requirements(tmp_path / "requirements.txt")
