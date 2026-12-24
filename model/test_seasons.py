"""Check orbital geometry and the snow calendar on short and long years."""
import unittest
from unittest.mock import patch

import numpy as np

import claude_constants as constants
import grid
import run_settings
import snow
from thermodynamics import solar_declination


class SeasonsTests(unittest.TestCase):
    def test_polar_orbit(self):
        """At 90 degrees the subsolar latitude moves uniformly between poles."""
        with patch.multiple(constants, AXIAL_TILT=90., SEASONS='circular', YEAR=80.):
            angles = [np.degrees(solar_declination(t)) for t in range(0, 81, 10)]
            np.testing.assert_allclose(angles, [0, 45, 90, 45, 0, -45, -90, -45, 0], atol=1e-10)
            constants.AXIAL_TILT = 0.
            self.assertEqual(solar_declination(20.), 0.)

    def test_local_calendar(self):
        """A fixed fraction of an orbit has the same effect on either world."""
        atm = grid.build_atmosphere(42, n_levels=5)
        fields = atm.pixel_fields
        with patch.multiple(constants, SEASONS='circular', YEAR=1.):
            for days in (12, 600):
                constants.YEAR = days * constants.EARTH_DAY
                atm.dt = constants.YEAR / 120
                fields.air_temp_2m[:] = 270.
                fields.month_temp[:] = 260.
                fields.warmest_month[:] = 290.
                snow.update(atm)
                np.testing.assert_allclose(fields.month_temp, 261.)
                np.testing.assert_allclose(fields.warmest_month, 290. - 5 / 120)

    def test_legacy_and_validation(self):
        """Older settings preserve the historical declination."""
        settings = run_settings.load()
        self.assertEqual(settings['planet']['seasons'], 'sinusoidal')
        self.assertAlmostEqual(solar_declination(constants.YEAR / 8),
                               np.radians(constants.AXIAL_TILT) / np.sqrt(2))
        settings['planet']['seasons'] = 'invalid'
        with self.assertRaisesRegex(ValueError, 'planet.seasons'):
            run_settings.check(settings)
