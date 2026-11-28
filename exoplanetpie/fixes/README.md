# Fixes for exoplanetpie itself (independent of photodyn)

Two problems found while running exoplanetpie under WSL (Windows Subsystem for Linux). Both scripts take the
exoplanetpie folder as argument, keep backups, keep line endings and encoding, and are safe to run again.

## 1. The program hangs on exit — `fix_console_shutdown.py`

`Console.py` redirects stdout/stderr to two queues that are read by two QThreads in an endless loop
(`while True: queue.get()`). The loops never stop, so on exit Qt reports
"QThread: Destroyed while thread '' is still running" and the program hangs (or aborts).
Fix: the loop stops on a `None` sentinel; a new method `Console.shutdown()`, connected to
`QApplication.aboutToQuit`, restores the standard streams, sends the sentinel and waits for both threads.
`Console_shutdown.patch` shows the change. Tested: exit code 134 (aborted) before, 0 after.

    python fix_console_shutdown.py /path/to/exoplanetpie

## 2. The '?' help buttons do nothing — `fix_help_links.py`

The help buttons call `QDesktopServices.openUrl(QUrl.fromLocalFile("./help_X.html"))`. On Windows this works;
under WSL there is usually no Linux browser that can open a window, and the relative path gives the invalid link
`file:./help_X.html`. Fix: a small module `open_help.py` with `open_help(path)`, which makes the path absolute and,
under WSL, opens it in the Windows browser (`wslpath -w` + `explorer.exe`); elsewhere it uses Qt as before.
The script replaces the 18 calls in 11 files by `open_help("./help_X.html")`.

    python fix_help_links.py /path/to/exoplanetpie

On Windows nothing changes in practice. Both fixes can be taken into the exoplanetpie code as they are.

## 3. Five figures missing under Linux/WSL (capitalisation)

Linux file names are case-sensitive, Windows file names are not. Five figure references in the help pages differ
in capitalisation from the file in help_figures/, so these figures are missing under Linux/WSL:

| help page | reference | file in help_figures/ |
|---|---|---|
| help_TransitFitter | Transit_parameters.png | Transit_Parameters.png |
| help_TransitFitter | Transit_Data.png | Transit_data.png |
| help_Batman_TransitFitter | Batman_Fitter_parameters.png | Batman_Fitter_Parameters.png |
| help_Batman_TransitFitter | Batman_Fitter_Test.png | Batman_Fitter_test.png |
| help_TTV | TTV_Wasp12_decay_KFold.png | TTV_Wasp12_decay_Kfold.png |

Fix: correct the reference in the notebook (.ipynb) and regenerate the HTML.
