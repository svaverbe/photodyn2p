@echo off
rem ============================================================================================================
rem  Test build of exoplanetpie with the photodyn module as a Windows program (no Python needed to run it).
rem  Run in an "Anaconda Prompt" from this folder:   build_exe.bat
rem  Before: put the ttvfast wheel for Python 3.12 (ttvfast-0.3.0-cp312-cp312-win_amd64.whl) in this folder,
rem          and set PHOTODYN below to the folder with photodyn2p.py (your git clone, after the pull).
rem  Result: dist\ExoPlanetPie\ExoPlanetPie.exe and dist\ExoPlanetPie_test.zip (copy the zip to the laptop).
rem ============================================================================================================
setlocal
set HERE=%~dp0
set EPP=%HERE%..
set PHOTODYN=D:\EXPLORE\TOI3686\photodyn2p\github\photodyn2p
set ENVNAME=epp_build
set WHEEL=%HERE%ttvfast-0.3.0-cp312-cp312-win_amd64.whl

if not exist "%WHEEL%" (
  echo ttvfast wheel not found: %WHEEL%
  echo Get it from the GitHub workflow "ttvfast Windows wheels" ^(see WINDOWS.md^).
  exit /b 1
)
if not exist "%PHOTODYN%\photodyn2p.py" (
  echo photodyn2p.py not found in %PHOTODYN% - adjust PHOTODYN in this file.
  exit /b 1
)

rem --- 1. a clean Python 3.12 environment with the packages of exoplanetpie and photodyn ----------------------------
call conda env list | findstr /B /C:"%ENVNAME% " >nul
if errorlevel 1 call conda create -y -n %ENVNAME% python=3.12 || exit /b 1
call conda activate %ENVNAME% || exit /b 1
python -m pip install --upgrade pip
rem the packages of exoplanetpie with pip: requirements.txt without ultranest (no Windows wheel on PyPI; pip would
rem need the Microsoft C++ Build Tools) and without the pinned PyInstaller (a newer one is installed below)
python "%HERE%filter_requirements.py" "%EPP%\requirements.txt" "%HERE%requirements_build.txt" ultranest pyinstaller pyinstaller-hooks-contrib || exit /b 1
python -m pip install -r "%HERE%requirements_build.txt" || exit /b 1
rem ultranest: the wheel of the GitHub workflow (ultranest-4.4.0-cp312-cp312-win_amd64.whl in this folder) if it
rem is there, otherwise from conda-forge (slow to solve with an old conda); its dependencies are already installed
set UNWHEEL=
for %%W in ("%HERE%ultranest-*-cp312-cp312-win_amd64.whl") do set "UNWHEEL=%%~fW"
if defined UNWHEEL (
  python -m pip install --no-deps "%UNWHEEL%" || exit /b 1
) else (
  call conda install -y -c conda-forge --no-deps ultranest || exit /b 1
)
python -m pip install rebound celerite2 "%WHEEL%" || exit /b 1
rem a recent PyInstaller: PYINSTALLER_SUPPRESS_SPLASH_SCREEN keeps the splash screen away from the photodyn runs
python -m pip install --upgrade "pyinstaller>=6.18" pyinstaller-hooks-contrib || exit /b 1
rem eleanor 2.0.5 does not import with photutils 2.x: change its imports
python "%HERE%patch_eleanor.py" || exit /b 1
python -c "import ttvfast, rebound, batman, celerite2, emcee, h5py, PySide6, ultranest, eleanor; print('packages OK')" || exit /b 1

rem --- 2. PyInstaller --------------------------------------------------------------------------------------------
pyinstaller --noconfirm --clean --distpath "%HERE%dist" --workpath "%HERE%build" "%HERE%ExoPlanetPie_photodyn.spec" || exit /b 1

rem --- 3. files that exoplanetpie reads next to the program -------------------------------------------------------
set OUT=%HERE%dist\ExoPlanetPie
for %%F in ("%EPP%\help_*.html" "%EPP%\*.ini" "%EPP%\*.ico" "%EPP%\*.png" "%EPP%\ExoPlanetPie_help.pdf") do copy /Y %%F "%OUT%\" >nul
for %%D in (ui help_figures data figures exotethys limbdarkening planets) do if exist "%EPP%\%%D" xcopy /E /I /Q /Y "%EPP%\%%D" "%OUT%\%%D" >nul
for %%D in (1_RawFiles 2_MidtimesFiles 3_MidTimes 4_TTVFitter f_fitResults HOPS NASA\Raw) do if not exist "%OUT%\%%D" mkdir "%OUT%\%%D"

rem --- 4. the photodyn scripts, in the folder 'photodyn' next to the program ------------------------------------
mkdir "%OUT%\photodyn" 2>nul
for %%F in (photodyn2p.py perturber_search.py photodyn_dynamics.py chain_diagnostics.py photodyn_launch.py) do copy /Y "%PHOTODYN%\%%F" "%OUT%\photodyn\" >nul
rem the small synthetic example of the help page (Example : a planet with a hidden perturber)
if exist "%PHOTODYN%\exoplanetpie\test_data" xcopy /E /I /Q /Y "%PHOTODYN%\exoplanetpie\test_data" "%OUT%\photodyn\test_data" >nul
for %%F in (rv.dat truth.json) do copy /Y "%PHOTODYN%\examples_nplanet\example_2p_hidden\%%F" "%OUT%\photodyn\test_data\" >nul

rem --- 5. zip for the laptop (skipped with: build_exe.bat nozip) --------------------------------------------------
if /I "%~1"=="nozip" goto :done
powershell -NoProfile -Command "Compress-Archive -Force -Path '%OUT%' -DestinationPath '%HERE%dist\ExoPlanetPie_test.zip'"
:done
echo.
echo Done: %OUT%\ExoPlanetPie.exe
echo       %HERE%dist\ExoPlanetPie_test.zip
endlocal
