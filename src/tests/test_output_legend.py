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
import datetime
import json
import sys
import types
import warnings

import numpy as np
import pytest

from ..galaxia_ananke._constants import PHOTOSYSTEM_GROUP, PHOTOSYSTEM_LEGEND_KEY, PHOTOSYSTEM_LEGEND_SOURCE_KEY
from ..galaxia_ananke.Output import Output, _write_photosystem_legend
from ..galaxia_ananke.photometry.SvoFpsDriver import SvoFpsDriver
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
    out = Output._ascii_array(['Gé', 'None', 'x'])
    assert out.dtype.kind == 'S' and out.astype(str).tolist() == ['G\\xe9', 'None', 'x']
    assert Output._ascii_array([]).dtype.kind == 'S' and len(Output._ascii_array([])) == 0


def test_a_magnitude_system_that_the_isochrones_do_not_say_is_the_text_none(tmp_path, monkeypatch):
    survey = prepared_survey(tmp_path, monkeypatch, photo_sys=['padova/GAIA__DR2', 'padova/LSST'], magnitude_systems=('Vega', None))
    systems = survey.output._photosystem_legend['columns']['magnitude_system'].astype(str).tolist()
    assert systems == ['Vega'] * 3 + ['None'] * 2


# -- what the SVO filter profile service gives of the systems ------------------------

VEGA_TO_AB = [0.1, 0.2, 0.3]


class Wavelengths:
    """What astropy gives of the wavelengths: values that are given in a unit."""
    def __init__(self, values):
        self.values = values

    def to_value(self, unit):
        return np.array(self.values)


class Service:
    """A photometric system as far as the legend uses it: its magnitude system, and what the SVO service gives of it. Asked for
    what is not Vega or AB, or what is not said, it answers as the real one does. ``error`` is what the service raises."""
    def __init__(self, name, native, error=None, wavelengths=(0.4, 0.5, 0.6)):
        self.key, self.mag_names, self.magnitude_system = f"padova/{name}", ['a', 'b', 'c'], native
        self.error, self.questions, self.wavelengths = error, 0, wavelengths

    @property
    def effective_wavelengths(self):
        self.questions += 1
        if self.error:
            raise self.error
        return Wavelengths(self.wavelengths)

    def offsets_to_magnitude_system(self, target):
        if self.magnitude_system is None:
            raise ValueError("not stated")
        if self.magnitude_system == target:
            return dict.fromkeys('abc', 0.0)
        if {self.magnitude_system, target} != {'Vega', 'AB'}:
            raise NotImplementedError("only Vega and AB")
        self.questions += 1
        if self.error:
            raise self.error
        sign = 1 if self.magnitude_system == 'Vega' else -1
        return {key: sign * offset for key, offset in zip('abc', VEGA_TO_AB)}


REAL_SERVICE_SOURCE = SvoFpsDriver.service_source           # before the fixture below replaces it


@pytest.fixture(autouse=True)
def where_the_service_is(monkeypatch):
    """What the legend says of the service is its own test: here it is the same for all."""
    monkeypatch.setattr(SvoFpsDriver, 'service_source', staticmethod(
        lambda: {'service': 'SVO Filter Profile Service', 'url': 'https://svo.example/fps', 'astroquery_version': '0.0',
         'service_version': None}))


def conversions(*systems):
    with warnings.catch_warnings():
        warnings.simplefilter('error')
        return Output._make_photosystem_conversions(systems)


def test_the_offsets_of_a_system_are_zero_to_the_system_it_is_in_and_the_offsets_of_the_service_to_the_other():
    result = conversions(Service('V', 'Vega'), Service('A', 'AB'))['columns']
    assert result['offset_to_vega'].tolist() == [0.0] * 3 + [-0.1, -0.2, -0.3]
    assert result['offset_to_ab'].tolist() == [0.1, 0.2, 0.3] + [0.0] * 3
    assert result['effective_wavelength'].tolist() == [0.4, 0.5, 0.6] * 2
    assert all(array.dtype == float for array in result.values())


@pytest.mark.parametrize('native', [None, 'ST'])
def test_the_offsets_of_a_system_that_is_not_vega_or_ab_or_is_not_said_are_nan_without_a_warning_and_it_has_wavelengths(native):
    result = conversions(Service('X', native))['columns']
    assert np.isnan(result['offset_to_vega']).all() and np.isnan(result['offset_to_ab']).all()
    assert result['effective_wavelength'].tolist() == [0.4, 0.5, 0.6]


def test_the_rows_of_the_systems_are_in_order():
    result = conversions(Service('V', 'Vega'), Service('X', None))['columns']
    assert result['offset_to_ab'][:3].tolist() == VEGA_TO_AB and np.isnan(result['offset_to_ab'][3:]).all()


def test_a_service_that_cannot_be_reached_gives_nan_and_a_warning_that_names_the_system_and_what_it_said():
    service = Service('V', 'Vega', error=OSError("no network"))
    with pytest.warns(UserWarning, match=r"could not be asked about padova/V \(OSError: no network\)"):
        result = Output._make_photosystem_conversions([service])
    columns = result['columns']
    assert columns['offset_to_vega'].tolist() == [0.0] * 3                        # known without the service
    assert np.isnan(columns['offset_to_ab']).all() and np.isnan(columns['effective_wavelength']).all()
    assert json.loads(result['source'])['unavailable_for'] == ['padova/V']


def test_a_service_that_cannot_be_reached_is_asked_once_for_a_system():
    service = Service('A', 'AB', error=TimeoutError("slow"))
    with pytest.warns(UserWarning):
        Output._make_photosystem_conversions([service])
    assert service.questions == 1                          # not again for the other offsets or for the wavelengths


def test_the_systems_that_the_service_could_be_asked_about_are_not_unavailable_when_another_is():
    systems = [Service('A', 'AB', error=OSError("no")), Service('V', 'Vega')]
    with pytest.warns(UserWarning):
        result = Output._make_photosystem_conversions(systems)
    assert json.loads(result['source'])['unavailable_for'] == ['padova/A']
    assert result['columns']['offset_to_ab'][3:].tolist() == VEGA_TO_AB


def test_the_source_says_the_service_where_it_is_and_the_date_of_the_question():
    before = datetime.datetime.now(datetime.timezone.utc).replace(microsecond=0)
    source = json.loads(conversions(Service('V', 'Vega'))['source'])
    after = datetime.datetime.now(datetime.timezone.utc)
    assert set(source) == {'service', 'url', 'astroquery_version', 'service_version', 'date_utc', 'unavailable_for'}
    assert source['service'] == 'SVO Filter Profile Service' and source['unavailable_for'] == []
    assert source['service_version'] is None
    assert source['url'] == 'https://svo.example/fps' and source['astroquery_version'] == '0.0'
    assert before <= datetime.datetime.fromisoformat(source['date_utc']) <= after


def test_the_datasets_of_the_service_have_a_description_and_the_offsets_have_their_unit():
    attributes = conversions(Service('V', 'Vega'))['attributes']
    assert list(attributes) == ['offset_to_vega', 'offset_to_ab', 'effective_wavelength']
    assert all(attribute['description'] for attribute in attributes.values())
    assert attributes['offset_to_vega']['unit'] == attributes['offset_to_ab']['unit'] == 'mag'
    assert 'unit' in attributes['effective_wavelength']


def test_the_legend_to_write_has_its_rows_then_what_the_service_gives_and_the_source(tmp_path, monkeypatch):
    survey = prepared_survey(tmp_path, monkeypatch, photo_sys=['padova/GAIA__DR2', 'padova/LSST'])
    canned = {'columns': {'offset_to_ab': np.zeros(5)}, 'attributes': {'offset_to_ab': {'description': 'd'}}, 'source': '{}'}
    monkeypatch.setattr(Output, '_make_photosystem_conversions', classmethod(lambda cls, photosystems: canned))
    legend = survey.output._photosystem_legend_to_write
    assert list(legend['columns']) == ['key', 'name', 'photometric_system', 'magnitude_system', 'offset_to_ab']
    assert list(legend['attributes']) == list(legend['columns'])
    assert legend['source'] == '{}' and legend['columns']['key'].shape == legend['columns']['offset_to_ab'].shape
    assert survey.output._photosystem_legend_to_write is legend


def test_the_writer_writes_the_source_as_an_attribute_of_the_file():
    f5 = File()
    _write_photosystem_legend(f5, {'columns': {'key': np.array([b'a'])}, 'attributes': {'key': {}}, 'source': '{"a": 1}'})
    assert f5.attrs == {PHOTOSYSTEM_LEGEND_KEY: f"Stored under group {PHOTOSYSTEM_GROUP}",
                        PHOTOSYSTEM_LEGEND_SOURCE_KEY: '{"a": 1}'}


def test_where_the_service_is_says_its_name_its_address_and_the_version_of_astroquery(monkeypatch):
    monkeypatch.setitem(sys.modules, 'astroquery', types.SimpleNamespace(__version__='9.9'))
    monkeypatch.setattr(sys.modules[REAL_SERVICE_SOURCE.__module__], 'SvoFps', types.SimpleNamespace(SVO_MAIN_URL='https://svo.example/fps'))
    assert REAL_SERVICE_SOURCE() == {'service': 'SVO Filter Profile Service', 'url': 'https://svo.example/fps', 'astroquery_version': '9.9',
                                      'service_version': None}


def test_where_the_service_is_says_unknown_when_astroquery_does_not_say_its_address(monkeypatch):
    monkeypatch.setitem(sys.modules, 'astroquery', types.SimpleNamespace(__version__='9.9'))
    monkeypatch.setattr(sys.modules[REAL_SERVICE_SOURCE.__module__], 'SvoFps', types.SimpleNamespace())
    assert REAL_SERVICE_SOURCE()['url'] == 'unknown'
