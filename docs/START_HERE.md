# CLAuDE: updated version

CLAuDE is a simple climate model of a planet's atmosphere, written in Python for readability and teaching. This folder contains a reworked version that is stable, tested and much faster than the original.

## Where things are

| | |
|---|---|
| [CHANGES.md](research/CHANGES.md) | What changed from the original: physics, code structure and speed |
| [PERFORMANCE.md](PERFORMANCE.md) | How long runs take at different settings, and what you'll see in them |
| [HISTORY.md](research/HISTORY.md) | What has been done so far, in order, with what was tried and dropped |
| [NEXT_STEPS.md](NEXT_STEPS.md) | The model's current weaknesses, and candidate fixes |
| [`model/`](../model) | The model code; [CODE_GUIDE.md](CODE_GUIDE.md) explains every file and [HOW_IT_WORKS.md](HOW_IT_WORKS.md) every piece of physics |

## Quick start

### Easiest: double-click

Install Python 3.11 or later from [python.org](https://www.python.org/downloads/) if you don't have it (on Windows, tick "Add python.exe to PATH"). Then double-click:
- **Windows:** `start_claude.bat`
- **Mac:** `start_claude.command` (the first time, right-click it and choose Open)
- **Linux:** `start_claude.sh` (or run `./start_claude.sh` in a terminal)

It checks your Python version and the packages CLAuDE needs (numpy, scipy, matplotlib, pillow, and tkinter for the window), offers to install anything missing, and opens CLAuDE's window. (`python model/start_claude.py --check` just checks.)

If there are older copies of CLAuDE in the same folder (for example earlier downloads in your Downloads folder, as folders or zips), it lists them with their dates and sizes and offers to move each one to the Recycle Bin (or Trash). Only the ones you say yes to are removed, and ones you keep aren't asked about again. It never touches the copy you are running, or copies that are git repositories. (`--no-cleanup` skips this.)

### From a terminal

Needs Python 3.11 or later.

```
cd model
pip install -r requirements.txt
python check_model.py                          # physics checks, ~2 minutes: should print "all checks passed"
python main.py                                 # the default run: 120 days, 1200 pixels after a 90-day spin-up on 300, ~15 minutes
python main.py examples/weather_1200.toml      # mid-latitude weather systems: ~30 minutes
python main.py examples/earth.toml             # Earth with its mountains and seas: 1 year's spin-up + 2 years, ~3.5 hours
python main.py --gui                           # the same settings, shown in a window first
```

Everything about a run is set in a settings file: the grid, how long to run, a cheaper "spin-up" grid to start on, what to save and plot, which physics to switch on, and the planet itself. `model/settings.toml` explains every setting; copy it to set up your own runs. `model/examples/` has a few more.

The state of the model is saved every 10 simulated days (in `output/`, with a picture of the plot), and a run can carry on from any saved state, at the same or a different resolution.

The live plot shows the atmosphere averaged around each line of latitude. Latitude runs along the bottom and height up the side: σ = 1 is the ground and σ = 0.2 is about 12 km up.
- **Colours:** temperature.
- **White lines:** east–west wind speed in m/s. Solid lines are westerly, dashed lines easterly.
- **Black arrows:** the large-scale overturning circulation.

Set `plot = "map"` in the settings for a weather map of the middle layer instead.

### Mountains and seas

The default planet is flat and all land. To give it terrain, supply a greyscale height map of the whole planet (brighter = higher, latitude-longitude layout, twice as wide as tall) and the heights of black and white, and optionally a land map (white land, black sea): in the `[terrain]` settings, or in the Terrain tab of the window, which explains what is needed and shows a preview of the result. `examples/earth.toml` uses the bundled Earth maps (`model/maps/`); in the window, the Terrain tab's **Use Earth** button does the same. Seas hold far more heat than land, so the Earth example spins up for a year (on a cheaper grid, with a shallower sea) before its two years at full resolution. The seas freeze below 271 K. On the map and globe plots, the **Coastlines** box draws the outline of the land.

Known limits with terrain: the dry model's seas are far too warm (it has no evaporation, which on Earth is how the oceans mostly lose heat; this comes with water vapour), and winds over the Antarctic ice sheet in winter are too strong. See [HOW_IT_WORKS.md, Current issues](HOW_IT_WORKS.md#current-issues).

## Without installing Python (Windows)

`python build_app.py` (after `pip install pyinstaller`) builds a stand-alone Windows program in `model/dist/CLAuDE_model/`. Double-clicking `CLAuDE_model.exe` opens the graphical interface, with nothing else needed. Zip the whole `CLAuDE_model` folder to share it (about 150 MB); keep the `_internal` folder next to the program. Edit the `settings.toml` beside it to change what it starts with.

## Checks

`.github/workflows/model_checks.yml` runs `check_model.py` (the physics against exact answers) and `regression_test.py` (that the results haven't changed) on GitHub for every push and pull request. If a change is meant to change the results, update the baseline with `python regression_test.py --update`, and say why in the commit.

## Not included

- `Satoh_atmospheric_modelling.pdf`, the textbook the code's equation numbers refer to. It is copyrighted; see [References in HOW_IT_WORKS.md](HOW_IT_WORKS.md#references).
