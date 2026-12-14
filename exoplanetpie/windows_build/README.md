# Test build of exoplanetpie + photodyn for Windows (no Python needed on the test computer)

1. **Wheels of ttvfast and ultranest.** PyPI has both only as source code (compiling needs the Microsoft C++ Build
   Tools). The GitHub workflow "ttvfast Windows wheels" builds them; it runs by itself when its file is pushed to
   `nplanet` (GitHub -> Actions; a manual *Run workflow* button appears only once the file is on `main`). When it
   has finished, download the artifacts `ttvfast-windows-wheels` and `ultranest-windows-wheels`, unzip them and put
   `ttvfast-0.3.0-cp312-cp312-win_amd64.whl` and `ultranest-4.4.0-cp312-cp312-win_amd64.whl` in this folder.
   (Without the ultranest wheel, `build_exe.bat` takes ultranest from conda-forge, which can be very slow.)
2. **Build** (on the desktop, in an *Anaconda Prompt*, in this folder): `build_exe.bat`. The first time it creates the
   conda environment `epp_build` (Python 3.12, the packages of `requirements.txt`, rebound, celerite2, ttvfast,
   PyInstaller); this takes a while. Adjust `PHOTODYN` at the top of the file if photodyn2p.py is elsewhere.
3. **Copy** `dist\ExoPlanetPie_test.zip` to the laptop, unzip it, start `ExoPlanetPie\ExoPlanetPie.exe`.

## Tests on the laptop

Use a work folder on the laptop, and in the photodyn window the files in `ExoPlanetPie\photodyn\test_data`
(help page, *Example : a planet with a hidden perturber*). The photodyn folder of the window should already be
`...\ExoPlanetPie\photodyn`.

1. *Check*: ln p at the start appears in the log (the program starts itself for the run; no second window and no
   splash screen should appear).
2. A fit with 2 or more processes (prefit + ML): the log shows the generations; in the Task Manager several
   ExoPlanetPie.exe processes work in parallel.
3. A short MCMC, then *Stop* during the sampling: the log shows "stop requested: the MCMC ends after ... steps"
   and the chain is analysed (summary, figures).
4. A perturber search (*Quick*), *Stop* after a minute: the log shows that the search stopped; after at most a
   minute no extra ExoPlanetPie.exe processes are left in the Task Manager.
5. *Long-term dynamics* on the fit of test 2.
6. The '?' button opens the help page.

Report anything that differs, with the log (photodyn_log.txt in the work folder).
