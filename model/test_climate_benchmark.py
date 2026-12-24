"""Check sampling intervals, weights and station matching."""
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import numpy as np

import claude_constants as constants
import climate_benchmark as benchmark
import run_settings
from model_run import ModelRun


class ClimateTests(unittest.TestCase):
    def test_interval(self):
        """Exercise clipping, unequal cell areas and both sides of the dateline."""
        fields = SimpleNamespace()
        atm = SimpleNamespace(pixel_fields=fields, pixel_area=np.array([1., 3.]),
                              pixel_colatitude=np.radians([90., 90.]),
                              pixel_longitude=np.radians([179., 0.]))
        run = SimpleNamespace(time=0., end_time=25., finished=False,
                              switch_time=None, atmosphere=atm)

        def step():
            run.time += 10
            run.finished = run.time >= run.end_time
            fields.air_temp_2m = 273.15 + np.array([run.time, run.time + 4])
            fields.precipitation = np.array([2., 3.]) / constants.EARTH_DAY
            fields.outgoing_longwave = fields.sea_ice = np.zeros(2)
            fields.surface_pressure = fields.surface_wind_speed = np.zeros(2)

        run.step = step
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / 'stations.csv'
            path.write_text('latitude,longitude,t2m_c,rain_mm_day\n0,-179,19,\n0,0,25,2\n')
            report = benchmark.measure(run, 5 / constants.DAY, path)
        self.assertEqual(report['seconds'], 20.)
        self.assertAlmostEqual(report['global']['t2m_c'], 23.)
        self.assertAlmostEqual(report['stations']['t2m_c']['bias'], 0.)
        self.assertAlmostEqual(report['stations']['t2m_c']['rmse'], 1.)
        self.assertEqual(report['stations']['rain_mm_day']['count'], 1)
        self.assertAlmostEqual(report['stations']['rain_mm_day']['bias'], 1.)

    def test_spin_up(self):
        """Only collect the final grid, even when a step straddles the switch."""
        settings = run_settings.load()
        settings['spin_up'].update(points=42, levels=5, days=15 / constants.DAY)
        settings['grid'].update(points=60, levels=5, timestep=10.)
        settings['run']['days'] = 48 / constants.DAY
        run = ModelRun(settings)
        result = benchmark.measure(run)
        self.assertEqual(result['cells'], 60)
        self.assertEqual(result['steps'], 3)
        self.assertAlmostEqual(result['seconds'], 28)
        with self.assertRaises(ValueError):
            benchmark.measure(run)
