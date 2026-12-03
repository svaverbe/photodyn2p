# photodyn module for exoplanetpie

Adds a window **Photodynamics (photodyn)** to exoplanetpie (P. Vuylsteke) for TTV / photodynamical fits of
2 to 8 planets with photodyn (this branch, `nplanet`): transiting planets with their exoplanetpie mid-times,
plus non-transiting perturbers, with a known period or with a period to be found by `perturber_search.py`.

| file | content |
|---|---|
| `PhotoDyn.py` | the PySide6 module (MDI sub-window, same pattern as the TTV module) |
| `photodyn_adapters.py` | exoplanetpie data -> photodyn input (no Qt): mid-time XML, planet CSV, configuration |
| `install_photodyn_module.py` | installs the module into an exoplanetpie folder (step 2 below) |
| `ExoPlanetPie_photodyn.patch` | the change in `ExoPlanetPie.py`: import, menu item in DashBoard, `PhotoDyn_Open` |
| `fixes/` | two fixes for exoplanetpie itself (hang on exit; '?' help buttons under WSL), see fixes/README.md |
| `help/` | help page `help_PhotoDyn` (.ipynb and .html, exoplanetpie style) with its figures, and `ExoPlanetPie_help.pdf` (all exoplanetpie help pages with this module, as one PDF) |
| `test_data/` | a mid-time XML and a planet CSV in exoplanetpie format (synthetic system) |

## Installation

1. Install the photodyn dependencies in the exoplanetpie environment:
   `pip install ttvfast batman-package celerite2 emcee h5py`
2. Run the installer with the exoplanetpie folder as argument:
   `python install_photodyn_module.py /path/to/exoplanetpie`
   It copies `PhotoDyn.py` and `photodyn_adapters.py`, adds the import, the menu item and `PhotoDyn_Open` to
   `ExoPlanetPie.py` (backup: `ExoPlanetPie.py.before_photodyn`), keeps line endings and encoding, and can be
   run again safely. (`ExoPlanetPie_photodyn.patch` shows the same change as a diff.) It also installs the help page
   (opened by the '?' button of STEP 5) and adds "6. Photodynamical Modelling" to the overview help_ExoPlanetPie.
3. Start exoplanetpie: the DashBoard shows **STEP 5 : Photodynamical Modelling** with the button *Photodynamics (photodyn)* (also in the menu DashBoard), and set *photodyn folder* to the folder
   that contains `photodyn2p.py` and `perturber_search.py` (remembered for the next session).

## Use

- **Add planet from exoplanetpie...** reads a planet CSV from `planets/` (period, impact parameter from the
  inclination and a/R*) and picks up the mid-time XML in `<midtimesFolder>/<planet>_midtimes/` if there is
  exactly one; otherwise choose it with **Mid-times XML...**. Only mid-times with `ok = True` are used; the
  error is the mean of `|transit_midtime_min|` and `|transit_midtime_plus|`.
- **Add non-transiting perturber**: a planet without transits; give a period guess, or tick *Search P* and
  run **Perturber search** (the TTV super-period of the transiting planet gives candidate periods near the
  main resonances; each candidate is screened with a prefit, the best are refined). The setting
  *Perturber search* chooses how:
  - *Thorough* (default, `--geometry-grid 3 --ml`): for the 3 best candidates a grid over the orientation of the
    perturber's orbit (mutual inclination 0-15 deg x tilt direction), a full prefit with free orientation, and a
    maximum-likelihood fit of the winner (`perturber_search/ml/`). Period, mass and orbit; ~2.5 h on 8 cores in
    the synthetic test.
  - *Quick* (`--refine 2`): a full prefit of the 2 best candidates with the orientation fixed at the configured
    cos i. Period and resonance only (the mass can be far off); ~1 h on 8 cores.
- **Prior ranges: Edit...** lists the fit parameters of the current configuration with their default ranges
  (`photodyn2p.py --list-params`) and lets you change any of them, plus the general limits: maximum eccentricity,
  maximum |b|, and the maximum mutual inclination of non-transiting planets (default 15 deg; also the range of
  the orientation grid of the Thorough search). Written to `config.json` as `bounds`, `ecc_max`, `b_max`,
  `i_mut_bounds_nontransiting`.
- **Save settings... / Load settings...** store the whole window (planets, files, settings, prior ranges) as
  JSON; it is also saved automatically as `photodyn_window.json` in the work folder with every configuration
  and when the window closes.
- **Stop** sends SIGTERM (Windows: kills the process tree) and kills after 15 s; the perturber search stops its
  photodyn sub-processes, which on Linux also stop by themselves if the search dies (PR_SET_PDEATHSIG).
- **Check ln p** verifies that everything is read correctly (counts of mid-times and RVs in the log).
- **Prefit + ML** runs the global search and the maximum-likelihood fit; results (summary, figures) appear
  under *Output files*.
- **MCMC** samples the posterior (emcee) from the most recent fit of the chosen mode (`output_<mode>/start.json`
  or `perturber_search/ml/start.json`, else the start file) into `output_<mode>_mcmc/` (summary with medians and
  1-sigma limits, `corner.png`, `chain.h5`). Walkers (auto = 4 x parameters) and steps per run are set on the
  window; with *Continue the existing chain* a next run (also after Stop) adds its steps to `chain.h5`.
- The configuration is written to the work folder (default `<ttvfitterFolder>/photodyn`) and can also be run
  from the command line or opened in the photodyn GUI.

## Status

Modes `ttv` (mid-times + RVs) and `photodyn` (light curves), perturber search and MCMC on this window. Tested offscreen: configuration from exoplanetpie files gives the same ln p as the
original synthetic configuration (407.33); a check run from the window; the menu item in a mock main window.
Not yet tested inside the full exoplanetpie application.

Note for exoplanetpie: the mid-time errors are combined differently in different modules (TTV.py adds
`|min| + |plus|`, Visualizer.py averages them); photodyn uses the average.
