"""Check the array-only step and the implicit diffusion solver."""
import unittest

import numpy as np

import boundary_layer
import grid
import simulation


class FastStepTests(unittest.TestCase):
    def test_snapshot_parity(self):
        """Compare every field with and without the plotting snapshots."""
        original, fast = [grid.build_atmosphere(42, n_levels=5) for _ in range(2)]
        for atm in (original, fast):
            grid.set_terrain(atm, np.zeros(42), np.zeros(42))
        sun = time = 0.
        for _ in range(5):
            simulation.run(sun, time, original, None)
            sun, time, _ = simulation.run(sun, time, fast, None, collect_lists=False)
        for fields in (grid.PIXEL_FIELDS, grid.BOUNDARY_FIELDS):
            attr = 'pixel_fields' if fields is grid.PIXEL_FIELDS else 'boundary_fields'
            for name in fields:
                np.testing.assert_array_equal(getattr(getattr(original, attr), name),
                                              getattr(getattr(fast, attr), name))
        self.assertIsInstance(original.wind_u, list)

    def test_diffusion(self):
        """Compare with dense solves for non-uniform layers and zero mixing."""
        rng = np.random.default_rng(3)
        for layers in (2, 5, 20):
            mass = rng.uniform(1, 10, (4, layers))
            values = rng.normal(size=mass.shape)
            conductance = rng.random((4, layers - 1))
            conductance[0] = 0.
            actual = boundary_layer.diffuse(values, mass, conductance, 10.)
            difference = np.diff(np.eye(layers), axis=0)
            for i in range(len(values)):
                matrix = np.diag(mass[i]) + difference.T @ np.diag(10 * conductance[i]) @ difference
                expected = np.linalg.solve(matrix, mass[i] * values[i])
                np.testing.assert_allclose(actual[i], expected, atol=1e-13)
