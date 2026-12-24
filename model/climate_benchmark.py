"""Measure full-grid climate, sampling every step without writing checkpoints.

    python climate_benchmark.py planet.toml > climate.json
    python climate_benchmark.py planet.toml --start-day 365 --reference stations.csv

The interval starts at the later of --start-day, the restart and the end
of spin-up. Days in the settings are local. Rain rates use 86400 seconds.
For meaningful comparisons use matching years after the climate has settled.

Optional CSV columns: latitude,longitude,t2m_c,rain_mm_day. Coordinates
are degrees north and east. Supply period means, one row per station, with
blank observations allowed. Each station counts once, even in a shared
cell. No elevation or coastline correction is applied.
"""
import argparse
import contextlib
import csv
import json
from pathlib import Path
import sys

import numpy as np
from scipy.spatial import cKDTree

import claude_constants as constants
from model_run import ModelRun
import run_settings


def unit_vectors(latitude, longitude):
    """Map degrees to a unit sphere so nearest cells wrap at the dateline."""
    lat, lon = np.radians(latitude), np.radians(longitude)
    return np.column_stack((np.cos(lat) * np.cos(lon),
                            np.cos(lat) * np.sin(lon), np.sin(lat)))


def station_scores(atmosphere, means, path):
    """Compare period means with independent station observations."""
    with open(path, encoding='utf-8-sig', newline='') as source:
        rows = list(csv.DictReader(source))
    if not rows:
        raise ValueError('Empty station file')
    latitude = np.array([float(row['latitude']) for row in rows])
    longitude = np.array([float(row['longitude']) for row in rows])
    if not np.all(np.abs(latitude) <= 90) or not np.isfinite(longitude).all():
        raise ValueError('Invalid station coordinates')
    cells = unit_vectors(90 - np.degrees(atmosphere.pixel_colatitude),
                         np.degrees(atmosphere.pixel_longitude))
    _, indices = cKDTree(cells).query(unit_vectors(latitude, longitude))
    scores = {}
    for name in ('t2m_c', 'rain_mm_day'):
        observed = np.array([float(row[name] or 'nan') for row in rows])
        valid = np.isfinite(observed)
        if valid.any():
            errors = means[name][indices[valid]] - observed[valid]
            scores[name] = dict(count=len(errors), bias=float(errors.mean()),
                                rmse=float(np.sqrt(np.mean(errors**2))))
    if not scores:
        raise ValueError('No finite station observations')
    return scores


def measure(run, start_day=0., reference=None):
    """Time-weight the overlap of each full-grid step with the requested interval."""
    start = max(run.time, run.switch_time or 0., start_day * constants.DAY)
    if not np.isfinite(start_day) or start >= run.end_time:
        raise ValueError('No measurement interval before the end of the run')
    totals = {}
    duration = steps = 0
    while not run.finished:
        before = run.time
        atm = run.atmosphere
        run.step()
        seconds = min(run.time, run.end_time) - max(before, start)
        # A grid switch happens at the end of a step. The old fields
        # describe the coarse interval and cannot be averaged on the new grid.
        if atm is not run.atmosphere or seconds <= 0:
            continue
        fields = atm.pixel_fields
        values = dict(t2m_c=fields.air_temp_2m - 273.15,
                      rain_mm_day=fields.precipitation * constants.EARTH_DAY,
                      outgoing_w_m2=fields.outgoing_longwave,
                      ice_fraction=fields.sea_ice,
                      surface_pressure_hpa=np.exp(fields.surface_pressure) / 100,
                      surface_wind_m_s=fields.surface_wind_speed)
        for name, field in values.items():
            if not np.isfinite(field).all():
                raise ValueError(f'Non-finite {name} at day {run.day:g}')
            if name not in totals:
                totals[name] = np.zeros_like(field)
            totals[name] += seconds * field
        duration += seconds
        steps += 1
    if not steps:
        raise ValueError('No steps on the full grid')
    means = {key: value / duration for key, value in totals.items()}
    latitude = 90 - np.degrees(atm.pixel_colatitude)
    regions = {'global': np.ones_like(latitude, dtype=bool),
               'tropics': np.abs(latitude) < 25, 'north_45': latitude >= 45,
               'south_45': latitude <= -45}
    result = dict(steps=steps, cells=len(latitude), seconds=duration,
                  first_day=(run.end_time - duration) / constants.DAY,
                  last_day=run.end_time / constants.DAY)
    for region, mask in regions.items():
        if mask.any():
            result[region] = {
                name: float(np.average(field[mask], weights=atm.pixel_area[mask]))
                for name, field in means.items()}
    if reference:
        result['stations'] = station_scores(atm, means, reference)
    return result


def main():
    """Keep progress messages on stderr and write a single JSON report."""
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('settings', type=Path)
    parser.add_argument('--start-day', type=float, default=0.)
    parser.add_argument('--reference', type=Path)
    args = parser.parse_args()
    settings = run_settings.load(args.settings)
    settings['output'].update(save_every_days=0, save_plots=False, plot='none')
    run_settings.apply_planet(settings)
    with contextlib.redirect_stdout(sys.stderr):
        run = ModelRun(settings, settings_folder=str(args.settings.resolve().parent))
        result = measure(run, args.start_day, args.reference)
    print(json.dumps(dict(settings=settings, results=result), indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
