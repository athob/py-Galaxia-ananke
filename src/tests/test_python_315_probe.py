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
The weekly check of what Python 3.15 waits for, .github/workflows/python-3.15-ready.yml.

It is independent of the rest: when 3.15 is supported, delete the workflow and this file. The tests are about its shape (what it may
touch, that it speaks once, where it says it) and not about the releases that it looks for, which no test here can see.
"""
import pathlib
import re

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[2]
WORKFLOW = ROOT / ".github" / "workflows" / "python-3.15-ready.yml"


def read(path):
    return (ROOT / path).read_text(encoding="utf-8")


def python_3_15_is_experimental():
    """Whether the matrix of the install job of ci.yml marks 3.15 as experimental: allowed, and not supported yet."""
    return re.search(r'-\s*python-version:\s*"3\.15"\s*\n\s*experimental:\s*true\b', read(".github/workflows/ci.yml")) is not None


def test_the_weekly_check_is_there_for_as_long_as_python_3_15_is_experimental():
    # the day 3.15 is supported, it has nothing left to look for
    assert WORKFLOW.is_file() == python_3_15_is_experimental()


needs_the_workflow = pytest.mark.skipif(not WORKFLOW.is_file(), reason="the weekly check of Python 3.15 is gone: this file can go too")


def text():
    return WORKFLOW.read_text(encoding="utf-8")


@needs_the_workflow
def test_it_runs_every_week_and_on_demand():
    assert re.search(r"^on:\n  schedule:\n    #[^\n]*\n    - cron: \"[^\"]+\"\n  workflow_dispatch:\n", text(), flags=re.MULTILINE)


@needs_the_workflow
def test_it_runs_on_python_3_15():
    assert 'python-version: "3.15"' in text()


@needs_the_workflow
def test_it_installs_nothing():
    # the wheels are downloaded and looked at: what would be installed could not be told from the environment of the runner
    assert not re.search(r"\b(pip|uv) install\b|\bpip3 install\b|setup\.py", "\n".join(line.split("#", 1)[0] for line in text().splitlines()))


@needs_the_workflow
def test_it_has_the_permission_to_write_on_issues_and_no_other_write_permission():
    permissions = re.findall(r"^\s*([\w-]+):\s*(read|write)\b", "\n".join(re.findall(r"^\s*permissions:\n(?:\s{4,}[\w-]+:.*\n)+", text(), flags=re.MULTILINE)),
                             flags=re.MULTILINE)
    assert [name for name, level in permissions if level == "write"] == ["issues"]
    assert re.search(r"^permissions:\n  contents: read\n", text(), flags=re.MULTILINE), "the permissions at the top are read only"


@needs_the_workflow
def test_it_speaks_on_the_issue_that_the_readme_links():
    linked = re.search(r"\[issue (\d+)\]\(https://github\.com/athob/py-Galaxia-ananke/issues/(\d+)\)", read("README.md"))
    assert linked and linked.group(1) == linked.group(2)
    assert re.search(r'^\s+ISSUE: "%s"$' % linked.group(1), text(), flags=re.MULTILINE)
    assert f"https://github.com/athob/py-Galaxia-ananke/issues/{linked.group(1)}" in text().split("\nname:")[0], "the header does not say which issue"


@needs_the_workflow
def test_it_speaks_only_when_both_releases_are_there_and_only_once():
    step = text().split("- name: Say on the issue that both are there")[1]
    assert "if: steps.h5py.outputs.ready == 'true' && steps.dill.outputs.ready == 'true'" in step
    assert 'marker="<!-- python-3.15-ready -->"' in step
    assert 'grep -qF "$marker" <<< "$comments"' in step, "the comments are searched for what it said before"
    assert '[ "$state" != "OPEN" ]' in step, "an issue that is closed is left alone"
    assert step.count("gh issue comment") == 1
    # a pipe into grep -q stops gh early, and with pipefail that fails the test of the comments: it would say it every week
    assert not re.search(r"(?<!\|)\|\s*grep -q", step)


@needs_the_workflow
def test_it_says_what_it_found_in_the_summary_of_the_run_whatever_it_finds():
    for step in ("Look for a wheel of h5py for Python 3.15", "Look for a release of dill that handles Python 3.15"):
        body = text().split(f"- name: {step}")[1].split("\n    - name:")[0]
        assert body.count("$GITHUB_STEP_SUMMARY") == 2, step
        assert 'echo "ready=true" >> "$GITHUB_OUTPUT"' in body, step


@needs_the_workflow
def test_it_tries_the_dill_that_it_found_on_this_python():
    body = text().split("- name: Look for a release of dill that handles Python 3.15")[1].split("\n    - name:")[0]
    assert "dill.dumps(lambda" in body and "dill.loads" in body
    assert 'PYTHONPATH="$RUNNER_TEMP/dill"' in body
