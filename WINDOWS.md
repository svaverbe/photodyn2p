# photodyn on Windows 11 (without WSL)

photodyn and its exoplanetpie module were developed under WSL (Linux). This page lists what was changed so that
they also run natively on Windows, and how to include them in a frozen exoplanetpie (a PyInstaller .exe for
users without Python).

For heavy photodyn work (perturber search *Thorough*, light-curve fits, MCMC) WSL is faster; a one-step
installation is described in exoplanetpie/WSL_INSTALL.md.

## What differs on Windows, and what the code now does

| Topic | Linux / WSL | Windows | In the code |
|---|---|---|---|
| Worker processes (prefit, ML, MCMC) | `fork`: workers inherit the model | only `spawn`: the model is pickled to every worker | `photodyn2p.mp_context()`; tested identical results with `PHOTODYN_MP_START=spawn` on Linux (mid-time mode and light-curve mode) |
| Stop button | SIGTERM, which photodyn catches | no catchable SIGTERM: `terminate()` kills at once | a stop file: the window writes `.photodyn_stop` in the work folder; photodyn checks it (`PHOTODYN_STOP_FILE`) every DE generation, ML iteration and MCMC step; the MCMC then analyses the chain so far. After 45 s the window kills the whole process tree (`taskkill /T /F`) |
| Perturber search sub-processes | stop with the search (PR_SET_PDEATHSIG) | no such signal | they see the same stop file; and a thread in every sub-process ends it when the search process is gone (`watch_parent`) |
| Starting a photodyn script | `python script.py ...` | the same with Python; in a frozen .exe there is no python.exe | `photodyn_launch.py`: the .exe starts itself with `--photodyn-script script.py ...` and `dispatch()` runs the script |
| TTVFast | `pip install ttvfast` compiles it | PyPI has no Windows wheel (source only, needs Microsoft C++ Build Tools) | GitHub workflow `.github/workflows/ttvfast-windows-wheels.yml` builds wheels for Python 3.10-3.13 |
| Help pages | opened in the Windows browser via `wslpath` | `QDesktopServices` | unchanged (already handled) |

rebound, batman-package, celerite2, h5py, emcee and numba have Windows wheels on PyPI.

## Running with Python on Windows

    conda create -n exoplanetpie python=3.12
    conda activate exoplanetpie
    pip install numpy scipy matplotlib pandas PySide6 batman-package celerite2 emcee h5py rebound corner requests
    pip install ttvfast-0.3.0-cp312-cp312-win_amd64.whl        # from the workflow above

Then install the module as before: `python install_photodyn_module.py C:\path\to\exoplanetpie`.

## Building the frozen exoplanetpie (.exe)

A ready test build: `exoplanetpie/windows_build/` (spec file, `build_exe.bat`, test list in its README).

1. `install_photodyn_module.py` adds at the top of ExoPlanetPie.py (before the other imports, so that a photodyn
   process or worker does not load the whole program):

        import sys                                                            # photodyn: early dispatch
        if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] in ("--photodyn-script",
                                                                             "--multiprocessing-fork"):
            import multiprocessing
            multiprocessing.freeze_support()
            import photodyn_launch
            photodyn_launch.dispatch()

   These lines do nothing in a normal start. The photodyn runs get PYINSTALLER_SUPPRESS_SPLASH_SCREEN=1, so the
   splash screen of the program appears only once.

2. Copy the photodyn scripts into a folder `photodyn` next to the .exe (the window uses it when no other photodyn
   folder is set): `photodyn2p.py`, `perturber_search.py`, `photodyn_dynamics.py`, `chain_diagnostics.py`,
   `photodyn_launch.py`. Keeping them as files (not inside the .exe) also lets *Export for cloud (Kaggle)* copy
   `photodyn2p.py` into the bundle.

3. PyInstaller does not see the imports of these scripts, so add them to the .spec file:

        from PyInstaller.utils.hooks import collect_all
        hidden = ["ttvfast", "ttvfast._ttvfast", "batman", "celerite2", "celerite2.driver", "emcee", "h5py",
                  "rebound", "corner", "scipy.optimize", "scipy.optimize._differentialevolution",
                  "scipy.special", "scipy.stats", "concurrent.futures", "photodyn_launch", "photodyn_cloud",
                  "photodyn_adapters", "matplotlib.backends.backend_agg", "matplotlib.backends.backend_pdf"]
        datas, binaries = [], []
        for pkg in ("rebound", "ttvfast", "batman", "celerite2"):
            d, b, h = collect_all(pkg)
            datas += d; binaries += b; hidden += h
        # pass hiddenimports=hidden, datas=datas, binaries=binaries to Analysis(...)

   A windowed build (no console) is fine: the window reads the output of photodyn through a pipe.

4. Test in the built program: *Check* (ln p at the start), a short fit with 2 processes, *Stop* during an MCMC
   (the log must show "stop requested: the MCMC ends after ... steps"), and a perturber search stopped with *Stop*
   (no photodyn processes left in the Task Manager).

## Licences

photodyn2p is MIT. TTVFast and its Python wrapper `ttvfast`, and REBOUND, are GPL: a frozen program that contains
them is distributed under the terms of the GPL as well (source available on request / with the program).

## Not yet tested on real Windows

The changes were tested on Linux, with `spawn` forced and with a simulated frozen program (an executable that
starts itself with `--photodyn-script`), including spawned worker pools. The first run on Windows 11 should check
the four points of step 4 above.
