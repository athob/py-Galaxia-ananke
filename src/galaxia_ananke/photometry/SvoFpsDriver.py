#!/usr/bin/env python
#
# Author: Adrien CR Thob
# Copyright (C) 2022  Adrien CR Thob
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
The questions that the SVO Filter Profile Service is asked for one instrument of a photometric system.
"""
from __future__ import annotations
from typing import TYPE_CHECKING, Dict, List, Optional
from functools import cached_property
import warnings

import numpy as np
from astroquery.svo_fps import SvoFps
from astropy.table import Table

from .._constants import *

if TYPE_CHECKING:
    from .InterfaceSvoFpsDriver import InterfaceSvoFpsDriver

__all__ = ['SvoFpsDriver']


class SvoFpsDriver:
    """
    The questions that the SVO Filter Profile Service is asked for one instrument of a photometric system.

    The name of an instrument of the service is its facility, then ``__``, then the instrument of the facility if there is
    one.
    """
    _slash_in_isochrone_name: str = '__'

    @staticmethod
    def service_source() -> Dict[str, Optional[str]]:
        """
        What tells where the answers of the service come from, for a record that has to be understood later: the name of the
        service, its address, the version of astroquery that asked it, and the version of the service. The service does not tell
        its own: astroquery only parses the table that it answers, and the answer (a VOTable, whose own version is 1.1) has no field
        for the version of the service or for a date of its data (checked on 11 December 2026). The version of the service is None
        until that changes, so that a record has a place for it.

        Returns
        -------
        source : dict
            The ``service``, its ``url`` ('unknown' if the installed astroquery does not say it), the ``astroquery_version``, and
            the ``service_version``, which is None.
        """
        import astroquery
        url = getattr(SvoFps, 'SVO_MAIN_URL', None)
        return {'service': 'SVO Filter Profile Service',
                'url': 'unknown' if url is None else str(url),
                'astroquery_version': str(astroquery.__version__),
                'service_version': None}

    def __init__(self, interface: InterfaceSvoFpsDriver, instrument_index: int = 0) -> None:
        """
        Make the driver of an instrument of a photometric system.

        Parameters
        ----------
        interface : InterfaceSvoFpsDriver
            The interface of the system, which knows the instruments and the magnitudes.
        instrument_index : int, optional
            The place of the instrument among those of the system. Default to 0.
        """
        self.__interface: InterfaceSvoFpsDriver = interface
        self.__instrument_index: int = instrument_index
    
    @property
    def _interface(self) -> InterfaceSvoFpsDriver:
        """The interface of the photometric system that the instrument is one of."""
        return self.__interface

    @cached_property
    def __facility_instrument(self) -> List[str]:
        """
        The name of the instrument of the service, split at ``__``: the facility,
        and the instrument of the facility if there is one.
        """
        return self._instrument_name.split(self._slash_in_isochrone_name)
    
    @property
    def _instrument_name(self) -> str:
        """The name that the service has for the instrument."""
        return self._interface.list_of_instruments[self.__instrument_index]

    @cached_property
    def facility(self) -> str:
        """The facility of the instrument."""
        return self.__facility_instrument[0]
    
    @cached_property
    def instrument(self) -> Optional[str]:
        """The instrument of the facility, or None where the name of the instrument has no such part."""
        if len(self.__facility_instrument) > 1:
            return self.__facility_instrument[1]
        return None

    @cached_property
    def svo_filter_list(self) -> Optional[Table]:
        """
        The filters of the instrument, one for each magnitude in their order, or None (with a warning) where the service has
        no filter for the facility: it has some that have no facility at all (those of `Generic`, of `DENIS`...), which a
        question about their facility cannot find, and astroquery then raises an IndexError or gives an empty table.
        """
        # TODO ideally the following would be enough, but SVO seems to not be consistent with instrument
        # facility_filter_list = SvoFps.get_filter_list(facility=self.facility,
        #                                               instrument=self.instrument)
        try:
            facility_filter_list: Table = SvoFps.get_filter_list(facility=self.facility)
        except IndexError as error:
            if not str(error).startswith('No filter found'):  # astroquery's words, another IndexError is not that
                raise
            facility_filter_list = None
        if facility_filter_list is not None and self.instrument is not None and len(facility_filter_list) > 0:
            facility_filter_list = facility_filter_list[(facility_filter_list.to_pandas().filterID.str.split('[/.]').str[1] == self.instrument).tolist()]
        if facility_filter_list is None or len(facility_filter_list) == 0:
            of = f"the facility '{self.facility}'"
            if self.instrument is not None:
                of += f" and the instrument '{self.instrument}'"
            warnings.warn(f"The SVO filter profile service has no filter for {of}, which {self._interface.name} needs: the "
                          f"wavelengths and the zero points of its filters are NaN. The service has filters that have no "
                          f"facility in it (those of 'Generic' or of 'DENIS', see "
                          f"https://github.com/astropy/astroquery/issues/2899), which a question about their facility "
                          f"cannot find.", stacklevel=2)
            return None
        _temp = facility_filter_list.to_pandas().filterID.str.split('[/.]')
        facility_filter_list['Instrument'] = np.ma.array(_temp.str[1], dtype='object')
        facility_filter_list['Band'] = np.ma.array(_temp.str[2], dtype='object')
        lower_case_bands = [band.lower() for band in facility_filter_list['Band']]
        for mag_name in set(self._interface.mag_names) - set(facility_filter_list['Band']):
            if mag_name.lower() in lower_case_bands:
                lower_case_bands.index(mag_name.lower())
                facility_filter_list.add_row(facility_filter_list[lower_case_bands.index(mag_name.lower())])
            else:
                facility_filter_list.add_row(len(facility_filter_list.keys())*[None])
            facility_filter_list[-1][['Instrument','Facility']] = facility_filter_list[0][['Instrument','Facility']]
            facility_filter_list[-1][['Band']] = [mag_name]
        facility_filter_list = facility_filter_list[facility_filter_list.to_pandas().Band.reset_index().set_index('Band').loc[self._interface.mag_names].to_numpy().T[0]]
        return facility_filter_list


if __name__ == '__main__':
    raise NotImplementedError()
