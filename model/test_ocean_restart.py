"""Check equatorial Ekman transport and ocean state across checkpoints."""
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

import claude_constants as constants
import grid
import ocean
import saving


class OceanTests(unittest.TestCase):
    def test_reverse_rotation(self):
        """Reversing rotation changes the sign but preserves the cutoff."""
        sine = np.sin(np.radians([-60., -1., 0., 1., 60.]))
        original = ocean.ekman_coriolis(sine)
        with patch.object(constants, 'ANGULAR_SPEED', -constants.ANGULAR_SPEED):
            reverse = ocean.ekman_coriolis(sine)
        np.testing.assert_array_equal(reverse, -original)
        cutoff = 2 * constants.ANGULAR_SPEED * np.sin(np.radians(ocean.EKMAN_LATITUDE))
        np.testing.assert_allclose(np.abs(original[1:4]), cutoff, atol=0.)
        self.assertGreater(original[-1], cutoff)

    def test_resume(self):
        """A restart halfway between target updates must retain the lag."""
        atm = grid.build_atmosphere(60, n_levels=5)
        grid.set_terrain(atm, np.zeros(60), np.zeros(60))
        atm.thermocline = dict(depth=np.full(60, 100.), target=np.full(60, 300.), steps=3)
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / 'ocean.npz'
            saving.save_state(path, atm, 0., 0.)
            loaded, _, _ = saving.load_state(path)
        stress = np.zeros((len(atm.boundaries), 3))
        for _ in range(25):
            np.testing.assert_array_equal(ocean.thermocline_depth(atm, stress),
                                          ocean.thermocline_depth(loaded, stress))
        self.assertEqual(atm.thermocline['steps'], loaded.thermocline['steps'])

    def test_frozen_flux(self):
        """An ice-covered ocean cannot retain a stale transport diagnostic."""
        atm = grid.build_atmosphere(42, n_levels=5)
        fields = atm.pixel_fields
        fields.land_fraction.fill(0.)
        fields.sea_ice.fill(1.)
        fields.ocean_heat_flux.fill(7.)
        with patch.object(ocean, 'OCEAN_TRANSPORT', True):
            ocean.update(atm)
        np.testing.assert_array_equal(fields.ocean_heat_flux, 0.)
