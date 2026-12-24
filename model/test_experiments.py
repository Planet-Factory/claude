"""Exercise opt-in physics through the same settings as the main program."""
import unittest
from pathlib import Path

import numpy as np

import claude_constants as constants
import grid
import land_sea_processes
import moisture
import ocean
import run_settings
import simulation
import snow


class ExperimentsTests(unittest.TestCase):
    def setUp(self):
        self.addCleanup(run_settings.apply_physics, run_settings.load())
        self.settings = run_settings.load(Path(__file__).with_name('settings.toml'))
        self.settings['physics']['ocean_transport'] = True
        self.options = self.settings['experiments']

    def test_schemes(self):
        """Run all spectral options over mixed terrain, then restore defaults."""
        self.options.update(gyres=True, upwelling='thermocline', cloud_depth=0.5,
                            surface_stability=True, entrainment_per_km=0.1,
                            cloud_scheme='diagnostic', dry_land_albedo=0.35)
        for scheme in ('window', 'bands', 'planck'):
            self.options['longwave'] = scheme
            run_settings.check(self.settings)
            run_settings.apply_physics(self.settings)
            self.assertAlmostEqual(moisture.CONVECTION_ENTRAINMENT, 1e-4)
            atm = grid.build_atmosphere(150, n_levels=10)
            land = (np.cos(atm.pixel_longitude) > 0.7).astype(float)
            grid.set_terrain(atm, np.zeros(150), land)
            fields = atm.pixel_fields
            fields.snow[:] = snow.SNOW_MASKING_DEPTH
            fields.soil_water[:] = 0
            fields.ground_temp[:] = 260.
            land_sea_processes.surface_properties(atm)
            np.testing.assert_allclose(fields.albedo[land > 0], snow.SNOW_ALBEDO)
            sun = time = 0.
            for _ in range(5):
                sun, time, _ = simulation.run(sun, time, atm, None)
            self.assertTrue(np.isfinite(fields.outgoing_longwave).all())
            self.assertTrue(np.isfinite(fields.ground_temp).all())
        run_settings.apply_physics(run_settings.load())
        self.assertFalse(constants.PLANCK_BANDS or ocean.GYRES or constants.SURFACE_STABILITY)
        self.assertEqual(constants.LONGWAVE_BANDS, 1)
        self.assertEqual(moisture.CLOUD_SCHEME, 'humidity')
        self.assertEqual(ocean.UPWELLING_SOURCE, 'contrast')

    def test_validation(self):
        """Reject incompatible options and nonphysical inputs."""
        for name, value in [('longwave', 'bad'), ('gyres', 'false'), ('dry_land_albedo', 1.1),
                            ('cloud_depth', float('nan')), ('entrainment_per_km', -1)]:
            with self.subTest(name=name), self.assertRaises(ValueError):
                self.settings['experiments'] = {**self.options, name: value}
                run_settings.check(self.settings)
        self.settings['physics']['ocean_transport'] = False
        self.settings['experiments'] = {**self.options, 'gyres': True}
        with self.assertRaises(ValueError):
            run_settings.check(self.settings)
