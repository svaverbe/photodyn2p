# -*- mode: python -*-
# PyInstaller spec for exoplanetpie with the photodyn module (Windows, one folder, no console, splash screen).
# Used by build_exe.bat; expects this folder (windows_build) inside the exoplanetpie folder.
import os
from PyInstaller.utils.hooks import collect_all, collect_data_files

EPP = os.path.abspath(os.path.join(SPECPATH, ".."))          # the exoplanetpie folder

# photodyn runs its scripts (photodyn2p.py, perturber_search.py, ...) from the folder 'photodyn' next to the .exe;
# PyInstaller cannot see their imports, so they are listed here
hidden = ["ExoPlanetPie", "photodyn_launch", "photodyn_cloud", "photodyn_adapters", "PhotoDyn",
          "ttvfast", "ttvfast._ttvfast", "batman", "celerite2", "celerite2.driver", "emcee", "emcee.backends",
          "h5py", "rebound", "corner", "concurrent.futures",
          "scipy.optimize", "scipy.optimize._differentialevolution", "scipy.special", "scipy.stats",
          "scipy.interpolate", "scipy.linalg",
          "matplotlib.backends.backend_agg", "matplotlib.backends.backend_pdf"]
datas, binaries = [], []
# packages that read data files of their own (passbands, model grids, configuration, templates) or load
# sub-modules dynamically: collect everything of them. exotethys needs its passband files at start-up,
# photutils its CITATION.rst (read at import, via eleanor).
for pkg in ("rebound", "ttvfast", "batman", "celerite2", "emcee", "corner",
            "exotethys", "lightkurve", "astroquery", "transitleastsquares", "wotan", "ultranest", "arviz",
            "celerite", "lmfit", "uncertainties", "photutils", "eleanor", "tess_stars2px"):
    try:
        d, b, h = collect_all(pkg)
        datas += d
        binaries += b
        hidden += h
    except Exception as e:                                   # a package that is not installed: reported, not fatal
        print(f"collect_all({pkg}) failed: {e}")

# data files of SciPy, above all scipy/stats/_sobol_direction_numbers.npz: without it the Sobol sequence that starts
# the differential evolution returns the same point for every member (no error!), and every prefit fails
datas += collect_data_files("scipy")

# the entry point is epp_main.py (this folder): it starts in the folder of the .exe, runs ExoPlanetPie.py and writes
# an error at start-up to ExoPlanetPie_error.txt
a = Analysis([os.path.join(SPECPATH, "epp_main.py")],
             pathex=[EPP],
             binaries=binaries,
             datas=datas,
             hiddenimports=hidden,
             excludes=[],
             noarchive=False)
pyz = PYZ(a.pure)
splash = Splash(os.path.join(EPP, "Splash.png"), binaries=a.binaries, datas=a.datas, text_pos=None)
exe = EXE(pyz, a.scripts, splash, [],
          exclude_binaries=True,
          name="ExoPlanetPie",
          icon=os.path.join(EPP, "icoontje.ico"),
          console=False,
          upx=False)
coll = COLLECT(exe, a.binaries, a.datas, splash.binaries, name="ExoPlanetPie", upx=False)
