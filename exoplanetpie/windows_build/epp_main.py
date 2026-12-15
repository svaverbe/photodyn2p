"""Entry point of the frozen ExoPlanetPie.exe (PyInstaller).

- starts in the folder of the .exe, so that the relative paths of exoplanetpie (./ExoPlanetPie.ini, ./ui, ./data,
  ...) are found also when the program is started from another folder or from a shortcut;
- runs ExoPlanetPie.py as the main program;
- if the program stops with an error, the full error message is written to ExoPlanetPie_error.txt next to the .exe
  (the error window of PyInstaller does not allow copying its text).
"""
import os
import runpy
import sys
import traceback


def _main():
    here = os.path.dirname(os.path.abspath(sys.executable if getattr(sys, "frozen", False) else __file__))
    started_as_program = not (len(sys.argv) > 1 and sys.argv[1] in ("--photodyn-script", "--multiprocessing-fork"))
    if getattr(sys, "frozen", False) and started_as_program:
        os.chdir(here)
    try:
        runpy.run_module("ExoPlanetPie", run_name="__main__", alter_sys=False)   # sys.argv[0] stays the .exe
    except SystemExit:
        raise
    except BaseException:
        text = traceback.format_exc()
        log = os.path.join(here, "ExoPlanetPie_error.txt")
        try:
            with open(log, "w", encoding="utf-8") as f:
                f.write(f"working folder: {os.getcwd()}\nargs: {sys.argv}\n\n{text}")
        except OSError:
            log = None
        if started_as_program and os.name == "nt":
            try:
                import ctypes
                last = text.strip().splitlines()[-1]
                ctypes.windll.user32.MessageBoxW(
                    None, f"{last}\n\nThe full message is in\n{log}" if log else text, "ExoPlanetPie: error", 0x10)
            except Exception:
                pass
        sys.exit(1)


_main()
