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
Tests of the small helpers of _builtin_utils that find things and load them: get_version_of_command,
import_source_file and classproperty. The first two are the ones that py-EnBiD-ananke has too, and are tested the same.
format_docstring, which fills the docstrings of the package with its defaults, is tested here too.
"""
import ast
import importlib
import pathlib
import subprocess
import sys
import textwrap
import types
from operator import itemgetter
from unittest import mock

import numpy as np
import pytest

from .. import _readme_links as links
from .. import galaxia_ananke
from ..galaxia_ananke import _builtin_utils as utils
from ..galaxia_ananke._builtin_utils import (classproperty, format_docstring, get_version_of_command, import_source_file,
                                            in_description_order, tuple_itemgetter)
from .utils import in_tmp_wd, fake_commands


@pytest.mark.parametrize('output, version', [
    ('GNU Make 4.3\nBuilt for x86_64-pc-linux-gnu', '4.3'),
    ('g++ (Ubuntu 11.4.0-1ubuntu1~22.04) 11.4.0', '11.4.0'),          # the first of the numbers: not 22.04
    ('tar (GNU tar) 1.34', '1.34'),
    ("it's a tool's version 5.2", '5.2'),                              # quotes are not a problem
    ('version 2.7.18.1 (build 5.3)', '2.7.18.1'),
    ('release 7 of the tool 2.1', '2.1'),                              # a number without a dot is not a version
])
def test_the_version_is_the_first_dotted_number_of_the_output(output, version):
    with fake_commands({'tool': output}):
        assert get_version_of_command('tool') == version


def test_the_command_is_asked_for_its_version_with_the_version_option(tmp_path):
    tool = tmp_path / "tool"
    tool.write_text('#!/bin/sh\nif [ "$1" = "--version" ]; then echo "tool 3.4"; else exit 2; fi\n')
    tool.chmod(0o755)
    assert get_version_of_command(str(tool)) == '3.4'


def test_an_output_without_a_version_is_an_index_error():
    # Not a friendly error, but the one there is: the callers only expect FileNotFoundError.
    with fake_commands({'tool': 'no number here'}):
        with pytest.raises(IndexError):
            get_version_of_command('tool')


def test_a_command_that_is_not_there_is_a_file_not_found_error():
    with fake_commands({}):
        with pytest.raises(FileNotFoundError):
            get_version_of_command('tool')


def test_a_command_that_fails_raises():
    with fake_commands({'tool': ('1.0', 4)}):                            # it prints a version, then exits with an error
        with pytest.raises(subprocess.CalledProcessError):
            get_version_of_command('tool')


@in_tmp_wd
def test_a_source_file_is_imported_as_the_module_of_that_name():
    with open('mine.py', 'w') as f:
        f.write('VALUE = 42\ndef double(x):\n    return 2 * x\n')
    try:
        module = import_source_file('a_module_made_for_this_test', 'mine.py')
        assert module.VALUE == 42 and module.double(4) == 8
        assert sys.modules['a_module_made_for_this_test'] is module
    finally:
        sys.modules.pop('a_module_made_for_this_test', None)


@in_tmp_wd
def test_importing_a_source_file_again_reads_it_again():
    # Python trusts the bytecode it cached for a file whose size and modification time (to the second) are those
    # it was made from, and the two versions of this file are written within the same second and have the same
    # size: no bytecode is written here, so that what is tested is the function, not that cache.
    try:
        with mock.patch.object(sys, 'dont_write_bytecode', True):
            with open('mine.py', 'w') as f:
                f.write('VALUE = 1\n')
            assert import_source_file('a_module_made_for_this_test', 'mine.py').VALUE == 1
            with open('mine.py', 'w') as f:
                f.write('VALUE = 2\n')
            assert import_source_file('a_module_made_for_this_test', 'mine.py').VALUE == 2
    finally:
        sys.modules.pop('a_module_made_for_this_test', None)


@in_tmp_wd
def test_a_source_file_that_does_not_exist_is_a_file_not_found_error():
    with pytest.raises(FileNotFoundError):
        import_source_file('a_module_made_for_this_test', 'nothing here.py')


def test_a_classproperty_is_read_from_the_class_and_from_an_instance():
    class Thing:
        @classproperty
        def label(cls):
            return cls.__name__.lower()
    assert Thing.label == 'thing'
    assert Thing().label == 'thing'


def test_a_classproperty_sees_the_class_it_is_read_from():
    class Thing:
        @classproperty
        def label(cls):
            return cls.__name__.lower()
    class Special(Thing):
        pass
    assert Special.label == 'special'
    assert Special().label == 'special'


if __name__ == '__main__':
    pass


# -- the items that are always a tuple ----------------------------------------------

@pytest.mark.parametrize("indices", [(1,), (0, 2), (2, 0, 1)], ids=["one", "two", "three"])
def test_the_items_are_always_given_as_a_tuple(indices):
    items = ['a', 'b', 'c']
    assert tuple_itemgetter(*indices)(items) == tuple(items[i] for i in indices)


def test_a_single_index_gives_a_tuple_of_one_where_itemgetter_gives_the_item():
    assert itemgetter(1)(['a', 'b']) == 'b' and tuple_itemgetter(1)(['a', 'b']) == ('b',)


def test_the_indices_can_be_arrays_as_the_groups_of_particles_are():
    ages = np.array([9.1, 8.2, 7.3])
    (group,) = tuple_itemgetter(np.array([2, 0]))(ages)
    assert group.tolist() == [7.3, 9.1]
    first, second = tuple_itemgetter(np.array([2, 0]), np.array([1]))(ages)
    assert first.tolist() == [7.3, 9.1] and second.tolist() == [8.2]


def test_no_index_is_a_type_error():
    with pytest.raises(TypeError):
        tuple_itemgetter()


# -- the docstrings that are filled with the defaults ---------------------------------

def test_the_placeholders_of_a_docstring_are_filled_with_the_values():
    def function():
        """The default is {default}, and the name {name}."""
    format_docstring(function, default=3, name='sim')
    assert function.__doc__ == "The default is 3, and the name sim."


def test_the_docstring_of_a_method_is_filled_through_its_function():
    class Example:
        @classmethod
        def made(cls):
            """Made with {default}."""
        def called(self):
            """Called with {default}."""
    format_docstring(Example.made, default=1)
    format_docstring(Example.called, default=2)
    assert Example.made.__doc__ == "Made with 1." and Example.called.__doc__ == "Called with 2."


def test_a_value_that_the_docstring_asks_for_and_is_not_given_is_a_key_error():
    def function():
        """The default is {missing}."""
    with pytest.raises(KeyError):
        format_docstring(function)


def test_a_function_that_has_no_docstring_is_left_without_it():
    def function():
        pass
    function.__doc__ = None
    format_docstring(function, anything=1)
    assert function.__doc__ is None


def test_python_that_removes_the_docstrings_can_fill_them():
    # python -OO removes every docstring, so the package is imported where each is None: the helper does nothing there, and
    # does not raise as `function.__doc__.format(...)` does. It is loaded from its file, in a process of its own.
    helper_file = sys.modules[format_docstring.__module__].__file__
    code = textwrap.dedent("""
        import importlib.util, sys
        spec = importlib.util.spec_from_file_location("helper_under_OO", sys.argv[1])
        module = importlib.util.module_from_spec(spec)
        sys.modules["helper_under_OO"] = module
        spec.loader.exec_module(module)
        def function():
            \"\"\"The default is {default}.\"\"\"
        if function.__doc__ is not None:
            raise SystemExit("the docstrings were not removed: this is not python -OO")
        module.format_docstring(function, default=1)
        print("left without docstring" if function.__doc__ is None else "made a docstring")
    """)
    result = subprocess.run([sys.executable, '-OO', '-c', code, helper_file], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == "left without docstring"


# -- the order of the properties that a docstring lists -------------------------------

def test_properties_are_put_in_the_alphabetical_order_of_their_descriptions():
    properties = {('b', 'Second'), (('x', 'y'), 'First'), ('a', 'Third')}
    assert in_description_order(properties) == [(('x', 'y'), 'First'), ('b', 'Second'), ('a', 'Third')]


def test_the_order_does_not_depend_on_the_order_in_which_the_properties_come():
    pairs = [(f'key{i}', f'Description {i % 3}') for i in range(9)]
    expected = in_description_order(pairs)
    for shuffled in (pairs[::-1], pairs[3:] + pairs[:3], set(pairs), frozenset(pairs)):
        assert in_description_order(shuffled) == expected


def test_keys_that_are_strings_and_tuples_are_put_in_order_together_by_how_they_are_written():
    # the same description: the keys are compared as the text that the docstring shows, not a string with a tuple
    assert in_description_order([('a', 'Same'), (('b', 'a'), 'Same')]) == [(('b', 'a'), 'Same'), ('a', 'Same')]


# -- the commit of the sources and the addresses of the figures of the docstrings ----------------------------------------------------------

COMMIT = "0123456789abcdef0123456789abcdef01234567"
URL = "https://github.com/athob/py-example"
RAW = "https://raw.githubusercontent.com/athob/py-example"


def figure_doc(name, repository=RAW):
    return f"""The {name}.

    .. figure:: /_static/{name}.svg
       :alt: The {name}
       :target: {repository}/main/docs/source/_static/{name}.svg
       :class: dark-light

       Its caption.
    """


@pytest.mark.parametrize("versions, expected", [
    ({"full-revisionid": COMMIT, "dirty": False, "error": None}, COMMIT),
    ({"full-revisionid": COMMIT, "dirty": False, "error": "no suitable tags"}, COMMIT),            # (an archive of a commit that no tag names)
    ({"full-revisionid": COMMIT[:20] * 3 + COMMIT[:4], "dirty": False}, COMMIT[:20] * 3 + COMMIT[:4]),   # (a repository with the hash of 64 characters)
    ({"full-revisionid": COMMIT, "dirty": True, "error": None}, "main"),                              # (changes that are not committed)
    ({"full-revisionid": None, "dirty": False, "error": "unable to compute version"}, "main"),        # (sources without the history of git)
    ({"full-revisionid": "$Format:%H$", "dirty": False}, "main"),                                     # (an archive that git did not fill)
    ({"full-revisionid": COMMIT[:12], "dirty": False}, "main"),                                       # (not a full hash)
    ({"full-revisionid": COMMIT.upper(), "dirty": False}, "main"),
    ({"full-revisionid": COMMIT + "0", "dirty": False}, "main"),                                      # (neither 40 nor 64 characters)
    ({"full-revisionid": "v1.0.1", "dirty": False}, "main"),
    ({}, "main"),
])
def test_the_ref_is_the_commit_of_the_sources_and_the_default_branch_where_that_commit_would_not_lead_to_what_they_show(versions, expected):
    assert utils.ref_of_versions(versions) == expected


def test_the_translator_of_the_readme_has_the_same_rule_and_the_same_addresses_as_the_docstrings():
    for versions in [{"full-revisionid": COMMIT, "dirty": False}, {"full-revisionid": COMMIT, "dirty": True}, {"full-revisionid": None}, {}]:
        assert links.current_ref(versions) == utils.ref_of_versions(versions)
    assert links.RAW_HOST == utils.RAW_HOST == "https://raw.githubusercontent.com" and links.BRANCH == utils.BRANCH == "main"


def test_the_target_of_a_figure_of_the_repository_is_put_on_the_commit_and_nothing_else_of_the_text_is_changed():
    pinned = utils.pin_raw_targets(figure_doc("figure"), URL, COMMIT)
    assert pinned == figure_doc("figure").replace(f"{RAW}/main/", f"{RAW}/{COMMIT}/") and pinned.count(COMMIT) == 1
    assert utils.pin_raw_targets(figure_doc("figure"), URL + "/", COMMIT) == pinned                   # (the address of the repository may end with a slash)
    assert utils.pin_raw_targets(pinned, URL, "other") == pinned                                      # (a text that has a commit already keeps it)
    two = figure_doc("first") + "\n" + figure_doc("second")
    assert utils.pin_raw_targets(two, URL, COMMIT).count(f"{RAW}/{COMMIT}/") == 2
    assert utils.pin_raw_targets(f"  :target: {RAW}/main/docs/main/x.svg\n\t:target:   {RAW}/main/y.svg", URL, "v2") == \
        f"  :target: {RAW}/v2/docs/main/x.svg\n\t:target:   {RAW}/v2/y.svg"                         # (only the branch, whatever the indentation)


def test_a_text_that_is_not_to_change_and_the_default_branch_and_no_text_are_left_as_they_are():
    assert utils.pin_raw_targets(figure_doc("figure"), URL, "main") == figure_doc("figure")
    assert utils.pin_raw_targets(None, URL, COMMIT) is None
    assert utils.pin_raw_targets("", URL, COMMIT) == ""


@pytest.mark.parametrize("line", [
    "   :target: https://raw.githubusercontent.com/athob/py-other/main/x.svg",                        # (another repository)
    "   :target: https://raw.githubusercontent.com/athob/py-example-two/main/x.svg",                  # (whose name starts with this one)
    "   :target: https://raw.githubusercontent.com/someone/py-example/main/x.svg",                    # (another owner)
    "   :target: https://raw.githubusercontent.com/athob/py-example/develop/x.svg",                   # (another branch)
    "   :target: https://raw.githubusercontent.com/athob/py-example/develop/main/x.svg",              # (a folder that is called main)
    "   :target: https://raw.githubusercontent.com/athob/py-example/mainline/x.svg",                  # (a branch whose name starts with main)
    "   :target: https://example.org/athob/py-example/main/x.svg",                                    # (another host)
    "   :target: https://github.com/athob/py-example/blob/main/x.svg",                                # (not a raw address)
    "   :alt: https://raw.githubusercontent.com/athob/py-example/main/x.svg",                         # (not the target)
    "See https://raw.githubusercontent.com/athob/py-example/main/x.svg for the figure.",              # (not in a directive)
    "   :target: x https://raw.githubusercontent.com/athob/py-example/main/x.svg",                    # (not an address that starts the target)
])
def test_an_address_that_is_not_the_raw_address_of_a_file_of_the_repository_in_the_target_of_a_figure_is_not_changed(line):
    assert utils.pin_raw_targets(line, URL, COMMIT) == line


def a_module(name, repository=RAW):
    """A module with a function, a class with its methods, a nested class, and an object of another module, each with a figure in its docstring."""
    module = types.ModuleType(name)
    exec("def function():\n    pass\n"
         "class Klass:\n"
         "    def method(self):\n        pass\n"
         "    @staticmethod\n    def static():\n        pass\n"
         "    @classmethod\n    def klass(cls):\n        pass\n"
         "    @property\n    def prop(self):\n        pass\n"
         "    class Nested:\n        def inner(self):\n            pass\n", module.__dict__)
    other = types.ModuleType(f"{name}_other")
    exec("def imported():\n    pass\n", other.__dict__)
    module.imported = other.imported
    klass = module.Klass
    module.__doc__ = figure_doc("module", repository)
    for owner in (module.function, klass, klass.method, klass.__dict__["static"].__func__, klass.__dict__["klass"].__func__, klass.Nested, klass.Nested.inner, other.imported):
        owner.__doc__ = figure_doc(owner.__qualname__.lower().replace(".", "_"), repository)
    klass.__dict__["prop"].fget.__doc__ = figure_doc("prop_fget", repository)
    klass.__dict__["prop"].__doc__ = figure_doc("prop", repository)
    return module


def documents(module):
    klass = module.Klass
    return [module, module.function, klass, klass.method, klass.__dict__["static"].__func__, klass.__dict__["klass"].__func__, klass.__dict__["prop"], klass.__dict__["prop"].fget,
            klass.Nested, klass.Nested.inner]


def test_the_docstrings_of_a_module_its_functions_its_classes_and_their_methods_and_properties_are_pinned_and_those_of_what_it_imports_are_not():
    module = a_module("a_module_for_the_tests")
    unpinned = module.imported.__doc__
    utils.pin_docstrings([module], URL, COMMIT)
    assert all(f"{RAW}/{COMMIT}/" in item.__doc__ and f"{RAW}/main/" not in item.__doc__ for item in documents(module))
    assert module.imported.__doc__ == unpinned and f"{RAW}/main/" in unpinned
    once = [item.__doc__ for item in documents(module)]
    utils.pin_docstrings([module], URL, COMMIT)
    assert [item.__doc__ for item in documents(module)] == once                                      # (a second time changes nothing)


def test_nothing_is_pinned_on_the_default_branch_and_no_docstring_is_made_of_a_missing_one():
    module = a_module("a_module_for_the_tests_on_main")
    before = [item.__doc__ for item in documents(module)]
    utils.pin_docstrings([module], URL, "main")
    assert [item.__doc__ for item in documents(module)] == before
    bare = types.ModuleType("a_bare_module_for_the_tests")
    exec("def function():\n    pass\nclass Klass:\n    pass\n", bare.__dict__)
    utils.pin_docstrings([bare], URL, COMMIT)
    assert bare.__doc__ is None and bare.function.__doc__ is None and bare.Klass.__doc__ is None     # (as with python -OO)


def test_the_modules_of_a_package_that_are_imported_are_pinned_on_the_commit_that_the_versions_give_and_no_other(monkeypatch):
    names = ["a_package_for_the_tests", "a_package_for_the_tests.module", "a_package_for_the_tests_other", "other.a_package_for_the_tests"]
    modules = {name: a_module(f"{name}_content") for name in names}
    for name, module in modules.items():
        monkeypatch.setitem(sys.modules, name, module)
    utils.pin_package_docstrings("a_package_for_the_tests", URL, {"full-revisionid": COMMIT, "dirty": True})
    assert all(f"{RAW}/main/" in module.__doc__ for module in modules.values())                     # (a tree with changes that are not committed: nothing)
    utils.pin_package_docstrings("a_package_for_the_tests", URL, {"full-revisionid": COMMIT, "dirty": False})
    assert [f"{RAW}/{COMMIT}/" in module.__doc__ for module in modules.values()] == [True, True, False, False]


def test_importing_the_package_pins_the_docstrings_of_its_modules_with_the_versions_of_its_sources(monkeypatch):
    raw = galaxia_ananke.__url__.replace("https://github.com", utils.RAW_HOST)
    module = a_module("a_module_of_the_package_for_the_tests", raw)
    monkeypatch.setitem(sys.modules, f"{galaxia_ananke.__name__}.a_module_for_the_tests", module)
    monkeypatch.setattr(galaxia_ananke._version, "get_versions", lambda: {"full-revisionid": COMMIT, "dirty": False, "error": None})
    pin_docstrings = utils.pin_docstrings
    monkeypatch.setattr(utils, "pin_docstrings", lambda modules, url, ref: pin_docstrings([item for item in modules if item is module], url, ref))   # (the docstrings of the real modules stay as they are)
    importlib.reload(galaxia_ananke)
    assert all(f"{raw}/{COMMIT}/" in item.__doc__ for item in documents(module))


def test_the_built_in_utilities_import_nothing_relative_so_that_setup_can_load_the_file_by_its_path():
    tree = ast.parse(pathlib.Path(utils.__file__).read_text(encoding="utf-8"))
    assert not [node.lineno for node in ast.walk(tree) if isinstance(node, ast.ImportFrom) and node.level]
