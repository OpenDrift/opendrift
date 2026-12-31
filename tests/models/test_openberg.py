#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
# This file is part of OpenDrift.
#
# OpenDrift is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, version 2
#
# OpenDrift is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with OpenDrift.  If not, see <https://www.gnu.org/licenses/>.
#
# Copyright 2015, Knut-Frode Dagestad, MET Norway
# Copyright 2025 Achref Othmani, NERSC, Norway

from datetime import datetime, timedelta
import numpy as np
import xarray as xr
from opendrift import test_data_folder as tdf
from opendrift.models.openberg import OpenBerg
from opendrift.readers import reader_netCDF_CF_generic
from opendrift.readers import reader_oscillating

"""Tests for OpenBerg module."""


def test_openberg_constant_forcing():

    # No current and wind, waves from west
    o = OpenBerg(loglevel=50)
    o.set_config('environment:constant:x_sea_water_velocity', 0)
    o.set_config('environment:constant:y_sea_water_velocity', 0)
    o.set_config('environment:constant:x_wind', 0)
    o.set_config('environment:constant:y_wind', 0)
    o.set_config('environment:constant:sea_surface_wave_significant_height', 2)
    o.set_config('environment:constant:sea_surface_wave_from_direction', 270)
    o.set_config('environment:constant:horizontal_diffusivity', 0)
    o.set_config('drift:coriolis', False)
    o.seed_elements(4, 60, time=datetime.now())
    o.run(steps=2)
    np.testing.assert_almost_equal(o.result.lon.isel(time=-1), 4.055, 3)
    np.testing.assert_almost_equal(o.result.lat.isel(time=-1), 60.0, 3)

    # No current and wind, waves from south
    o = OpenBerg(loglevel=50)
    o.set_config('environment:constant:x_sea_water_velocity', 0)
    o.set_config('environment:constant:y_sea_water_velocity', 0)
    o.set_config('environment:constant:x_wind', 0)
    o.set_config('environment:constant:y_wind', 0)
    o.set_config('environment:constant:sea_surface_wave_significant_height', 2)
    o.set_config('environment:constant:sea_surface_wave_from_direction', 180)
    o.set_config('environment:constant:horizontal_diffusivity', 0)
    o.set_config('drift:coriolis', False)
    o.seed_elements(4, 60, time=datetime.now())
    o.run(steps=2)
    np.testing.assert_almost_equal(o.result.lon.isel(time=-1), 4.0, 3)
    np.testing.assert_almost_equal(o.result.lat.isel(time=-1), 60.027, 3)

    # No current and wind, waves from east
    o = OpenBerg(loglevel=50)
    o.set_config('environment:constant:x_sea_water_velocity', 0)
    o.set_config('environment:constant:y_sea_water_velocity', 0)
    o.set_config('environment:constant:x_wind', 0)
    o.set_config('environment:constant:y_wind', 0)
    o.set_config('environment:constant:sea_surface_wave_significant_height', 3)
    o.set_config('environment:constant:sea_surface_wave_from_direction', 90)
    o.set_config('environment:constant:horizontal_diffusivity', 0)
    o.set_config('drift:coriolis', False)
    o.seed_elements(4, 60, time=datetime.now())
    o.run(steps=2)
    np.testing.assert_almost_equal(o.result.lon.isel(time=-1), 3.915, 3)
    np.testing.assert_almost_equal(o.result.lat.isel(time=-1), 60.0, 3)

    # Northwards current, no wind, no Coriolis
    o = OpenBerg(loglevel=50)
    o.set_config('environment:constant:x_sea_water_velocity', 0)
    o.set_config('environment:constant:y_sea_water_velocity', 1)
    o.set_config('environment:constant:x_wind', 0)
    o.set_config('environment:constant:y_wind', 0)
    o.set_config('environment:constant:horizontal_diffusivity', 0)
    o.set_config('drift:coriolis', False)
    o.seed_elements(4, 60, time=datetime.now())
    o.run(steps=2)
    np.testing.assert_almost_equal(o.result.lon.isel(time=-1), 4.0, 3)
    np.testing.assert_almost_equal(o.result.lat.isel(time=-1), 60.063, 3)

    # Northwards current, no wind, with Coriolis
    o = OpenBerg(loglevel=50)
    o.set_config('environment:constant:x_sea_water_velocity', 0)
    o.set_config('environment:constant:y_sea_water_velocity', 1)
    o.set_config('environment:constant:x_wind', 0)
    o.set_config('environment:constant:y_wind', 0)
    o.set_config('environment:constant:horizontal_diffusivity', 0)
    o.set_config('drift:coriolis', True)
    o.seed_elements(4, 60, time=datetime.now())
    o.run(steps=2)
    np.testing.assert_almost_equal(o.result.lon.isel(time=-1), 4.034, 3)
    np.testing.assert_almost_equal(o.result.lat.isel(time=-1), 60.060, 3)

    # Northwards current, eastwards wind, with Coriolis
    o = OpenBerg(loglevel=50)
    o.set_config('environment:constant:x_sea_water_velocity', 0)
    o.set_config('environment:constant:y_sea_water_velocity', 1)
    o.set_config('environment:constant:x_wind', 10)
    o.set_config('environment:constant:y_wind', 0)
    o.set_config('environment:constant:horizontal_diffusivity', 0)
    o.set_config('drift:coriolis', True)
    o.seed_elements(4, 60, time=datetime.now())
    o.run(steps=2)
    np.testing.assert_almost_equal(o.result.lon.isel(time=-1), 4.083, 3)
    np.testing.assert_almost_equal(o.result.lat.isel(time=-1), 60.058, 3)

    # No current, eastwards wind
    o = OpenBerg(loglevel=50)
    o.set_config('environment:constant:x_sea_water_velocity', 0)
    o.set_config('environment:constant:y_sea_water_velocity', 0)
    o.set_config('environment:constant:x_wind', 10)
    o.set_config('environment:constant:y_wind', 0)
    o.set_config('environment:constant:horizontal_diffusivity', 0)
    o.set_config('drift:coriolis', False)
    o.seed_elements(4, 60, time=datetime.now())
    o.run(steps=2)
    np.testing.assert_almost_equal(o.result.lon.isel(time=-1), 4.075, 3)
    np.testing.assert_almost_equal(o.result.lat.isel(time=-1), 60.000, 3)

    # No current, weaker eastwards wind
    o = OpenBerg(loglevel=50)
    o.set_config('environment:constant:x_sea_water_velocity', 0)
    o.set_config('environment:constant:y_sea_water_velocity', 0)
    o.set_config('environment:constant:x_wind', 5)
    o.set_config('environment:constant:y_wind', 0)
    o.set_config('environment:constant:horizontal_diffusivity', 0)
    o.set_config('drift:coriolis', False)
    o.seed_elements(4, 60, time=datetime.now())
    o.run(steps=2)
    # TODO: Half wind gives only 25% of eastwards movement. Should be checked.
    np.testing.assert_almost_equal(o.result.lon.isel(time=-1), 4.022, 3)
    np.testing.assert_almost_equal(o.result.lat.isel(time=-1), 60.000, 3)

    # No current, westwards wind
    o = OpenBerg(loglevel=50)
    o.set_config('environment:constant:x_sea_water_velocity', 0)
    o.set_config('environment:constant:y_sea_water_velocity', 0)
    o.set_config('environment:constant:x_wind', -10)
    o.set_config('environment:constant:y_wind', 0)
    o.set_config('environment:constant:horizontal_diffusivity', 0)
    o.set_config('drift:coriolis', False)
    o.seed_elements(4, 60, time=datetime.now())
    o.run(steps=2)
    np.testing.assert_almost_equal(o.result.lon.isel(time=-1), 3.924, 3)
    np.testing.assert_almost_equal(o.result.lat.isel(time=-1), 60.000, 3)

    # No current, northwards wind
    o = OpenBerg(loglevel=50)
    o.set_config('environment:constant:x_sea_water_velocity', 0)
    o.set_config('environment:constant:y_sea_water_velocity', 0)
    o.set_config('environment:constant:x_wind', 0)
    o.set_config('environment:constant:y_wind', 10)
    o.set_config('environment:constant:horizontal_diffusivity', 0)
    o.set_config('drift:coriolis', False)
    o.seed_elements(4, 60, time=datetime.now())
    o.run(steps=2)
    np.testing.assert_almost_equal(o.result.lon.isel(time=-1), 4, 3)
    np.testing.assert_almost_equal(o.result.lat.isel(time=-1), 60.039, 3)

    # No current, southwards wind
    o = OpenBerg(loglevel=50)
    o.set_config('environment:constant:x_sea_water_velocity', 0)
    o.set_config('environment:constant:y_sea_water_velocity', 0)
    o.set_config('environment:constant:x_wind', 0)
    o.set_config('environment:constant:y_wind', -10)
    o.set_config('environment:constant:horizontal_diffusivity', 0)
    o.set_config('drift:coriolis', False)
    o.seed_elements(4, 60, time=datetime.now())
    o.run(steps=2)
    np.testing.assert_almost_equal(o.result.lon.isel(time=-1), 4, 3)
    np.testing.assert_almost_equal(o.result.lat.isel(time=-1), 59.962, 3)


def test_openberg_norkyst():
    o = OpenBerg()
    reader_current = reader_netCDF_CF_generic.Reader(tdf +
            '14Jan2016_NorKyst_z_3d/NorKyst-800m_ZDEPTHS_his_00_3Dsubset.nc')
    o.add_reader(reader_current)
    o.set_config('environment:constant:x_wind', 0)
    o.set_config('environment:constant:y_wind', 0)
    o.set_config('environment:constant:horizontal_diffusivity', 0)
    o.seed_elements(4., 62., time=reader_current.start_time)
    o.run(steps=3)

    np.testing.assert_almost_equal(o.result.lon[0][1], 3.998, 3)
    np.testing.assert_almost_equal(o.result.lat[0][1], 62.013, 3)


def test_grounding_and_degrounding():
    o = OpenBerg(loglevel=0)
    reader_osc = reader_oscillating.Reader('sea_surface_height',
                                                amplitude=2,
                                                period=timedelta(hours=6),
                                                zero_time=datetime(2020,1,1))
    o.add_reader(reader_osc)
    o.set_config('environment:constant:x_sea_water_velocity', 0)
    o.set_config('environment:constant:y_sea_water_velocity', 0)
    o.set_config('environment:constant:x_wind', 0)
    o.set_config('environment:constant:y_wind', 0)
    o.set_config('environment:constant:sea_floor_depth_below_sea_level', 20)
    o.set_config('environment:constant:horizontal_diffusivity', 0)
    o.set_config('processes:roll_over', False)

    drafts=np.arange(15,23)
    o.seed_elements(lon=18.127, lat=74.776, time=reader_osc.zero_time,
                    number=len(drafts),
                    sail=10,draft=drafts,length=40,width=20)
    o.run(duration=timedelta(hours=12), time_step=3600)
    np.testing.assert_array_equal(o.result.moving.sum(dim='time'), [13., 13., 13., 12.,  8.,  6.,  4.,  1.])


def run_with_profiles(temperature_below_iceberg, melting):
    """Iceberg with draft 90m, uniform current of 0.5 m/s, and 2 degrees water down to 100m depth."""
    time = np.datetime64('2026-01-01', 'ns') + np.arange(4)*np.timedelta64(1, 'D')
    depth = np.array([0., 10, 25, 50, 100, 200, 300])
    lat, lon = np.arange(59, 61.1, .5), np.arange(1, 5.1, .5)
    ones = np.ones((len(time), len(depth), len(lat), len(lon)))
    temperature = np.where(depth <= 100, 2, temperature_below_iceberg)[None, :, None, None]
    dims = ('time', 'depth', 'lat', 'lon')
    ds = xr.Dataset(
        {name: (dims, ones*value, {'standard_name': name}) for name, value in [
            ('x_sea_water_velocity', .5), ('y_sea_water_velocity', 0),
            ('sea_water_temperature', temperature), ('sea_water_salinity', 34)]},
        coords={'time': time,
                'depth': ('depth', depth, {'standard_name': 'depth', 'units': 'm', 'positive': 'down', 'axis': 'Z'}),
                'lat': ('lat', lat, {'standard_name': 'latitude', 'units': 'degrees_north'}),
                'lon': ('lon', lon, {'standard_name': 'longitude', 'units': 'degrees_east'})})

    o = OpenBerg(loglevel=50)
    o.add_reader(reader_netCDF_CF_generic.Reader(ds))
    for var in ['x_wind', 'y_wind', 'horizontal_diffusivity', 'land_binary_mask']:
        o.set_config(f'environment:constant:{var}', 0)
    o.set_config('drift:coriolis', False)
    o.set_config('drift:vertical_profile', True)
    o.set_config('drift:profiles_depth', 300)
    o.set_config('processes:roll_over', False)
    o.set_config('processes:melting', melting)
    o.seed_elements(2, 60, time=datetime(2026, 1, 1), draft=90, length=100, width=100)
    o.run(duration=timedelta(hours=24))
    return o.result.isel(time=-1)


def test_depth_averaged_current():
    # The mean of a uniform current is the same current
    result = run_with_profiles(temperature_below_iceberg=2, melting=False)
    np.testing.assert_allclose(result.iceb_x_velocity, 0.5, atol=0.02)


def test_water_below_iceberg_does_not_melt_it():
    cold = run_with_profiles(temperature_below_iceberg=2, melting=True)
    warm = run_with_profiles(temperature_below_iceberg=8, melting=True)
    assert cold.length < 100
    np.testing.assert_allclose(warm.length, cold.length, rtol=1e-4)
