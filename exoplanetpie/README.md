# photodyn module for exoplanetpie

Adds a window **Photodynamics (photodyn)** to exoplanetpie (P. Vuylsteke) for TTV / photodynamical fits of
2 to 8 planets with photodyn (this branch, `nplanet`): transiting planets with their exoplanetpie mid-times,
plus non-transiting perturbers, with a known period or with a period to be found by `perturber_search.py`.

| file | content |
|---|---|
| `PhotoDyn.py` | the PySide6 module (MDI sub-window, same pattern as the TTV module) |
| `photodyn_adapters.py` | exoplanetpie data -> photodyn input (no Qt): mid-time XML, planet CSV, configuration |
| `ExoPlanetPie_photodyn.patch` | the change in `ExoPlanetPie.py`: import, menu item in DashBoard, `PhotoDyn_Open` |
| `test_data/` | a mid-time XML and a planet CSV in exoplanetpie format (synthetic system) |

## Installation

1. Copy `PhotoDyn.py` and `photodyn_adapters.py` into the exoplanetpie folder (next to `TTV.py`).
2. Apply the patch in the exoplanetpie folder: `git apply ExoPlanetPie_photodyn.patch`
   (or add the three lines and the function `PhotoDyn_Open` by hand; the patch shows exactly where).
3. Install the photodyn dependencies in the exoplanetpie environment:
   `pip install ttvfast batman-package celerite2 emcee h5py`
4. Start exoplanetpie, choose **DashBoard -> Photodynamics (photodyn)**, and set *photodyn folder* to the folder
   that contains `photodyn2p.py` and `perturber_search.py` (remembered for the next session).

## Use

- **Add planet from exoplanetpie...** reads a planet CSV from `planets/` (period, impact parameter from the
  inclination and a/R*) and picks up the mid-time XML in `<midtimesFolder>/<planet>_midtimes/` if there is
  exactly one; otherwise choose it with **Mid-times XML...**. Only mid-times with `ok = True` are used; the
  error is the mean of `|transit_midtime_min|` and `|transit_midtime_plus|`.
- **Add non-transiting perturber**: a planet without transits; give a period guess, or tick *Search P* and
  run **Perturber search** (the TTV super-period of the transiting planet gives candidate periods near the
  main resonances; each candidate is screened with a prefit, the best are refined).
- **Check ln p** verifies that everything is read correctly (counts of mid-times and RVs in the log).
- **Prefit + ML** runs the global search and the maximum-likelihood fit; results (summary, figures) appear
  under *Output files*.
- The configuration is written to the work folder (default `<ttvfitterFolder>/photodyn`) and can also be run
  from the command line or opened in the photodyn GUI.

## Status

Mode `ttv` (mid-times + RVs). The photodynamical mode (light curves) and the MCMC are available in the core but
not yet on this window. Tested offscreen: configuration from exoplanetpie files gives the same ln p as the
original synthetic configuration (407.33); a check run from the window; the menu item in a mock main window.
Not yet tested inside the full exoplanetpie application.

Note for exoplanetpie: the mid-time errors are combined differently in different modules (TTV.py adds
`|min| + |plus|`, Visualizer.py averages them); photodyn uses the average.
