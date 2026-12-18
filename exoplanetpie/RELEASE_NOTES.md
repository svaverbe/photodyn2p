# Release notes: ExoPlanetPie with the photodyn module (18 December 2026)

The archive ExoPlanetPie_photodyn_2026-12-18.zip (sent to P. Vuylsteke) is the complete exoplanetpie source with the photodyn module installed, the documentation and the
build files for Windows. It is ready to run: `python ExoPlanetPie.py` in this folder, in an environment with the
packages (see *Installation*). The empty folders 1_RawFiles ... 4_TTVFitter, f_fitResults and figures are the work
folders named in ExoPlanetPie.ini; your own data are not included.

## What is new

- **STEP 5 : Photodynamical Modelling** (DashBoard and menu): the window *Photodynamics (photodyn)*, files
  `PhotoDyn.py`, `photodyn_adapters.py`, `photodyn_cloud.py`, `photodyn_launch.py`, and the computing scripts in
  `photodyn/` (`photodyn2p.py`, `perturber_search.py`, `photodyn_dynamics.py`, `chain_diagnostics.py`).
  - fits of 2-8 planets to mid-times (TTV), radial velocities and light curves (N-body model TTVFast + batman),
  - search for a non-transiting perturber (perturber search),
  - MCMC (also on Kaggle / in the cloud), long-term dynamics (REBOUND, MEGNO, resonant angles).
- **Help**: `help_PhotoDyn.html/.ipynb` (formulas rendered, works offline) and the complete manual
  `ExoPlanetPie_help.pdf` (all help pages, 124 pages; the photodyn chapter from p. 70, worked example Kepler-88).
- **Smaller fixes in existing files** (in DashBoard.py, ExoPlanetPie.py, Console.py, TTV.py, the fitters and a
  few help pages): help buttons ('?') that also work under WSL (`open_help.py`), the hang on exit, the photodyn menu
  item, and an early start-up block in ExoPlanetPie.py that the Windows .exe needs to run the photodyn scripts.

## Installation: three ways

1. **Windows .exe (users without Python)**: `windows_build/` contains the PyInstaller spec and `build_exe.bat`;
   see `windows_build/README.md` and `WINDOWS.md`. Tested on Windows 11: the program starts, and the check, the
   perturber search and the parallel processes give the same results as under Linux.
2. **WSL / Linux (recommended for heavy photodyn work: faster)**: `setup_wsl.sh` installs everything in one step
   (conda environment, packages, module, test); see `WSL_INSTALL.md`.
3. **Your own Python environment**: `pip install -r requirements.txt`, then
   `pip install ttvfast rebound celerite2 emcee h5py corner batman-package psutil`, and
   `python windows_build/patch_eleanor.py` (see below).

## Things we found in requirements.txt and in the .exe build (worth knowing)

- **eleanor 2.0.5 does not import with photutils 2.2.0** (both pinned in requirements.txt): eleanor imports
  `CircularAperture`, `RectangularAperture`, `aperture_photometry` and `MMMBackground` from the top level of
  photutils, which photutils 2.x no longer offers (they are in `photutils.aperture` and `photutils.background`).
  `windows_build/patch_eleanor.py` corrects the two import lines in the installed eleanor. Without it
  `import eleanor` (Workers.py) fails, also outside the .exe.
- **ultranest 4.4.0 has no Windows wheel on PyPI**: pip on Windows then needs the Microsoft C++ Build Tools.
  build_exe.bat takes it from conda-forge (or from a wheel built on GitHub); on Linux pip compiles it.
- **PyInstaller misses data files** of several packages; the spec file collects them: exotethys (passbands),
  photutils (`CITATION.rst`, read at import), astroquery, arviz, lightkurve, eleanor, and SciPy
  (`scipy/stats/_sobol_direction_numbers.npz`: without it every differential-evolution fit silently fails).
- `pywin32` and `pywin32-ctypes` exist only on Windows (left out by setup_wsl.sh).
- The .exe starts via `windows_build/epp_main.py`: it changes to the folder of the .exe (so that ./ExoPlanetPie.ini,
  ./ui etc. are found from any start folder) and writes a start-up error to `ExoPlanetPie_error.txt`.

## Source

The photodyn code and this module are also on GitHub: https://github.com/svaverbe/photodyn2p (branch `nplanet`,
folder `exoplanetpie/`).
