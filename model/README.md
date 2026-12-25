# CLimate Analysis using Digital Estimations (CLAuDE)

This folder relates to a project to model the climates of hypothetical planets, which could be Earth with slightly different parameters or entirely alien worlds.

The tool which we'll use to accomplish this is CLimate Analysis using Digital Estimations (CLAuDE), an intuitive, simplistic model of atmospheric dynamics. For simplicity this is usually written as CLAUDE.

**The purpose of CLAuDE is to be:**

- versatile, such that users customise which modules of code will be used in a given simulation
- a teaching tool, both for programming and climate physics
- accessible, designed to run even on basic machines with appropriate parameters
- understandable, such that users can clearly see a key dynamic/equation (e.g. acceleration of air parcels) in a single function

**Objectives**

- Modular, so users can customise the complexity of the model and write their own modules.
- To answer questions through YouTube videos about hypothetical planets, that would use the output of CLAuDE

Beyond these goals, we hope that it can become a useful resource for teachers and students discussing climate and atmospheric dynamics.

It is because of both of these goals that the project is written in python, which is perhaps the most accessible language even if it is not the fastest.

## Running it

Python 3.11 or later, with the packages in requirements.txt (pip install -r requirements.txt). Tested with Python 3.11 (numpy 1.24, scipy 1.10, matplotlib 3.7) and Python 3.14 (numpy 2.5, scipy 1.18, matplotlib 3.11).

Everything about a run - the grid, how long to run, a spin-up at lower resolution, what to save and plot, which physics to switch on, and the planet - is set in a settings file. settings.toml explains each setting.

- python main.py: run with the settings in settings.toml (150 pixels for 120 days, with a live zonal-mean plot).
- python main.py examples/weather_1200.toml: run with another settings file (see the examples folder).
- python main.py --gui: the same, but showing the settings in a window first, where they can be changed, and running in the window.
- python check_model.py: checks of the physics against exact answers (about 2 minutes).
- python regression_test.py: checks that the model's results haven't changed (about 15 seconds).

## Where to read more

- [Guide to the existing files](../docs/CODE_GUIDE.md): what each file in this folder does
- [How the code works](../docs/HOW_IT_WORKS.md): the physics, saving and loading, missing features, current issues, and references
