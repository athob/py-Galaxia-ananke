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
"""The legend of the photometric systems: what it holds, and how it is written, without the files.

The writer is given stand-ins of an HDF5 file, so these tests do not need the library; the files themselves are read
in ``test_output_export.py``.
"""
import numpy as np

from ..galaxia_ananke._constants import PHOTOSYSTEM_GROUP, PHOTOSYSTEM_LEGEND_KEY
from ..galaxia_ananke.Output import _write_photosystem_legend
from .synthetic import prepared_survey


class Dataset:
    def __init__(self, data):
        self.data, self.attrs = data, {}


class Group:
    def __init__(self):
        self.datasets = {}

    def create_dataset(self, name, data):
        self.datasets[name] = Dataset(data)
        return self.datasets[name]


class File:
    def __init__(self):
        self.groups, self.attrs = {}, {}

    def create_group(self, name):
        self.groups[name] = Group()
        return self.groups[name]


def test_the_legend_has_one_row_per_magnitude_and_its_writer_writes_it(tmp_path, monkeypatch):
    survey = prepared_survey(tmp_path, monkeypatch, photo_sys=['padova/GAIA__DR2', 'padova/LSST'], magnitude_systems=('Vega', 'AB'))
    legend = survey.output._photosystem_legend
    cols = {k: v.astype(str).tolist() for k, v in legend['columns'].items()}
    assert cols['key'] == ['gaia__dr2_g', 'gaia__dr2_gbp', 'gaia__dr2_grp', 'lsst_u', 'lsst_g']
    assert cols['name'] == ['G', 'Gbp', 'Grp', 'u', 'g']
    assert cols['photometric_system'] == ['padova/GAIA__DR2'] * 3 + ['padova/LSST'] * 2
    assert cols['magnitude_system'] == ['Vega'] * 3 + ['AB'] * 2
    assert all(v.dtype.kind == 'S' for v in legend['columns'].values())
    assert survey.output._photosystem_legend is legend
    f5 = File()
    _write_photosystem_legend(f5, legend)
    assert set(f5.groups[PHOTOSYSTEM_GROUP].datasets) == set(cols)
    assert f5.attrs == {PHOTOSYSTEM_LEGEND_KEY: f"Stored under group {PHOTOSYSTEM_GROUP}"}
    assert all(d.attrs['description'] for d in f5.groups[PHOTOSYSTEM_GROUP].datasets.values())


def test_the_ascii_arrays_escape_what_is_not_ascii_and_may_be_empty(tmp_path, monkeypatch):
    from ..galaxia_ananke.Output import Output
    out = Output._ascii_array(['Gé', 'None', 'x'])
    assert out.dtype.kind == 'S' and out.astype(str).tolist() == ['G\\xe9', 'None', 'x']
    assert Output._ascii_array([]).dtype.kind == 'S' and len(Output._ascii_array([])) == 0


def test_a_magnitude_system_that_the_isochrones_do_not_say_is_the_text_none(tmp_path, monkeypatch):
    survey = prepared_survey(tmp_path, monkeypatch, photo_sys=['padova/GAIA__DR2', 'padova/LSST'], magnitude_systems=('Vega', None))
    systems = survey.output._photosystem_legend['columns']['magnitude_system'].astype(str).tolist()
    assert systems == ['Vega'] * 3 + ['None'] * 2
