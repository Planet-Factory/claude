# CLAuDE: updated version

CLAuDE is a simple climate model of a planet's atmosphere, written in Python for readability and teaching. This folder contains a reworked version that is stable, tested and much faster than the original.

## What's in this folder

| | |
|---|---|
| `CHANGES.md` | What changed from the original: physics, code structure and speed |
| `PERFORMANCE.md` | How long runs take at different settings, and what you'll see in them |
| `NEXT_STEPS.md` | Roadmap: what's done, and what's next (water vapour and rain, land/sea maps, ...) |
| `model/` | The model code; `model/README.md` explains every file and every piece of physics |

## Quick start

### Easiest: double-click

Install Python 3.11 or later from [python.org](https://www.python.org/downloads/) if you don't have it (on Windows, tick "Add python.exe to PATH"). Then double-click:
- **Windows:** `start_claude.bat`
- **Mac:** `start_claude.command` (the first time, right-click it and choose Open)
- **Linux:** `start_claude.sh` (or run `./start_claude.sh` in a terminal)

It checks your Python version and the packages CLAuDE needs (numpy, scipy, matplotlib, and tkinter for the window), offers to install anything missing, and opens CLAuDE's window. (`python model/start_claude.py --check` just checks.)

If there are older copies of CLAuDE in the same folder (for example earlier downloads in your Downloads folder, as folders or zips), it lists them with their dates and sizes and offers to move each one to the Recycle Bin (or Trash). Only the ones you say yes to are removed, and ones you keep aren't asked about again. It never touches the copy you are running, or copies that are git repositories. (`--no-cleanup` skips this.)

### From a terminal

Needs Python 3.11 or later.

```
cd model
pip install -r requirements.txt
python check_model.py                          # physics checks, ~30 seconds: should print "all checks passed"
python main.py                                 # the default run: 120 days, 1200 pixels after a 90-day spin-up on 300, ~15 minutes
python main.py examples/weather_1200.toml      # mid-latitude weather systems: ~30 minutes
python main.py --gui                           # the same settings, shown in a window first
```

Everything about a run is set in a settings file: the grid, how long to run, a cheaper "spin-up" grid to start on, what to save and plot, which physics to switch on, and the planet itself. `model/settings.toml` explains every setting; copy it to set up your own runs. `model/examples/` has a few more.

The state of the model is saved every 10 simulated days (in `output/`, with a picture of the plot), and a run can carry on from any saved state, at the same or a different resolution.

The live plot shows the atmosphere averaged around each line of latitude. Latitude runs along the bottom and height up the side: σ = 1 is the ground and σ = 0.2 is about 12 km up.
- **Colours:** temperature.
- **White lines:** east–west wind speed in m/s. Solid lines are westerly, dashed lines easterly.
- **Black arrows:** the large-scale overturning circulation.

Set `plot = "map"` in the settings for a weather map of the middle layer instead.

## Without installing Python (Windows)

`python build_app.py` (after `pip install pyinstaller`) builds a stand-alone Windows program in `model/dist/CLAuDE_model/`. Double-clicking `CLAuDE_model.exe` opens the graphical interface, with nothing else needed. Zip the whole `CLAuDE_model` folder to share it (about 150 MB); keep the `_internal` folder next to the program. Edit the `settings.toml` beside it to change what it starts with.

## Checks

`.github/workflows/model_checks.yml` runs `check_model.py` (the physics against exact answers) and `regression_test.py` (that the results haven't changed) on GitHub for every push and pull request. If a change is meant to change the results, update the baseline with `python regression_test.py --update`, and say why in the commit.

## Not included

- `Satoh_atmospheric_modelling.pdf`, the textbook the code's equation numbers refer to. It is copyrighted; see References in `model/README.md`.
