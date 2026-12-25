# The research record

These documents record how CLAuDE reached its current form: what was tested, what was measured, what was kept and what was dropped. You don't need them to run the model or to learn how it works; for that, start at the [documentation index](../README.md).

They are kept as they were written, so an early document can describe a default that has since changed. The current defaults are in [`model/settings.toml`](../../model/settings.toml), and [HISTORY.md](HISTORY.md) shows the order of events. Comments in the code cite these files by name and section number, so neither is changed.

## The documents

| Document | What it covers | Written | What came after |
|---|---|---|---|
| [HISTORY.md](HISTORY.md) | A dated record of the work: what each step fixed, and what was tried and dropped | October to December 2026 | The best place to start |
| [CHANGES.md](CHANGES.md) | Every change to the code and the settings | October to December 2026 | |
| [DRY_CORE_ASSESSMENT.md](DRY_CORE_ASSESSMENT.md) | How well the winds work without water, and their weaknesses | 9 October 2026 | The radiation was calibrated and the default resolution raised the next day; water and terrain followed |
| [MOISTURE_ASSESSMENT.md](MOISTURE_ASSESSMENT.md) | Water vapour, rain and clouds: how they were added and checked | 16-18 October 2026 | Its greenhouse settings were replaced: see the next document |
| [RADIATION_ASSESSMENT.md](RADIATION_ASSESSMENT.md) | Sunlight absorbed in the air, the greenhouse effect from the gases, the layers | 19-20 October 2026; section 10 in November | The computed greenhouse effect became the default on 18 November |
| [SURFACE_PRESSURE_OPTIONS.md](SURFACE_PRESSURE_OPTIONS.md) | Why the subtropical highs and the surface westerlies were too weak, and the options | 20-21 October 2026 | Continued in the next document |
| [DYNAMICS_ASSESSMENT.md](DYNAMICS_ASSESSMENT.md) | The circulation, energy flows, deserts, ocean and ice, in 42 sections | 21 October to 9 December 2026 | Section 42 set the current defaults |

What is still wrong, and what might fix it, is in [NEXT_STEPS.md](../NEXT_STEPS.md).

## Files these documents mention that are not here

- **`WORK_REPORT.md`** and the **`Diagnostic-tools/`** folder, including `earth_score.py`, which gave the biome scores, are not in this repository.
- **Scripts in a "scratchpad"**, and folders such as `night2/`, `polar/` and `terrain/`, were working files and were not kept here.
- **"The README's Water section"** and other mentions of `model/README.md` mean text that is now in [HOW_IT_WORKS.md](../HOW_IT_WORKS.md) and [CODE_GUIDE.md](../CODE_GUIDE.md).
