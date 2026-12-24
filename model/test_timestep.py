"""Exercise the restart path with a real saved state and grid."""
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import claude_constants as constants
import grid
import run_settings
import saving
from model_run import ModelRun


class TimestepTests(unittest.TestCase):
    def test_resume(self):
        """Use the override immediately, even during an unfinished spin-up."""
        settings = run_settings.load()
        settings['grid'].update(points=42, levels=5)
        settings['output']['save_every_days'] = 0
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / 'state.npz'
            saving.save_state(path, grid.build_atmosphere(42, n_levels=5, dt=120), 600, 0.)
            settings['run']['start_from'] = str(path)
            self.assertEqual(ModelRun(settings).atmosphere.dt, 120)
            settings['grid']['timestep'] = 30
            for points in (42, 60):
                settings['grid']['points'] = points
                run = ModelRun(settings)
                run.step()
                self.assertEqual(run.time, 630)
            run.switch_to_full_grid()
            self.assertEqual(run.atmosphere.dt, 30)
            self.assertEqual(saving.load_state(path)[0].dt, 120)

    def test_small_planet(self):
        """Even the automatic sub-minute step respects the spacing limit."""
        with patch.object(constants, 'PLANETARY_RADIUS', 30000.):
            atmosphere = grid.build_atmosphere(42, n_levels=5)
            self.assertTrue(0 < atmosphere.dt <= atmosphere.max_timestep < 60)

    def test_invalid_setting(self):
        """Reject invalid TOML numbers and booleans."""
        settings = run_settings.load()
        for value in (True, 0, -1, float('nan'), float('inf')):
            settings['grid']['timestep'] = value
            with self.assertRaisesRegex(ValueError, 'grid.timestep'):
                run_settings.check(settings)
