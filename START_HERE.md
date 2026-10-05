# CLAuDE: updated version

CLAuDE is a simple climate model of a planet's atmosphere, written in Python for readability and teaching. This folder contains a reworked version that is stable, tested and much faster than the original.

## What's in this folder

| | |
|---|---|
| `CHANGES.md` | What changed from the original: physics, code structure and speed |
| `PERFORMANCE.md` | How long runs take at different settings, and what you'll see in them |
| `NEXT_STEPS.md` | Proposed roadmap: water vapour and rain, land/sea maps, low-to-high-resolution spin-up, and more |
| `model/` | The model code; `model/README.md` explains every file and every piece of physics |

## Quick start

```
cd model
pip install -r requirements.txt
python check_model.py                          # physics checks, ~1 minute, should print "all checks passed"
python run_zonal.py --points 150 --days 60     # quick look: ~2 minutes
python run_zonal.py --points 1200 --days 120   # weather systems appear after ~55 days: ~25 minutes
```

`run_zonal.py` opens a live plot of the atmosphere averaged around each line of latitude. Latitude runs along the bottom and height up the side: σ = 1 is the ground and σ = 0.2 is about 12 km up.
- **Colours:** temperature.
- **White lines:** east–west wind speed in m/s. Solid lines are westerly, dashed lines easterly.
- **Black arrows:** the large-scale overturning circulation.

`python main.py` runs the original 3D view, and `python main.py --gui` the GUI.

## Not included

- `Satoh_atmospheric_modelling.pdf`, the textbook the code's equation numbers refer to. It is copyrighted; see References in `model/README.md`.
- `data.json`, an old saved state that doesn't match the current data layout.
