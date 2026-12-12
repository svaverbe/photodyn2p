"""photodyn_launch.py - start a photodyn script as a separate process, from Python or from a frozen program.

The photodyn scripts (photodyn2p.py, perturber_search.py, photodyn_dynamics.py, chain_diagnostics.py) always run
in a process of their own. With a Python installation that process is `python script.py ...`. In a frozen
program (a PyInstaller .exe of exoplanetpie, for users without Python) there is no python.exe: the program
starts itself with `--photodyn-script script.py ...`, and dispatch() then runs the script inside the program.

In the frozen program, put these lines at the very top of the entry script (ExoPlanetPie.py), before the other
imports, so that a photodyn process or one of its worker processes does not first load the whole program:

    import sys                                                            # photodyn: early dispatch
    if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] in ("--photodyn-script",
                                                                         "--multiprocessing-fork"):
        import multiprocessing
        multiprocessing.freeze_support()      # a worker process of a photodyn pool: runs it and exits
        import photodyn_launch
        photodyn_launch.dispatch()            # a photodyn script: runs it and exits

The same file lives in the photodyn folder (used by perturber_search.py) and in the exoplanetpie folder
(used by the window, PhotoDyn.py).
"""
import importlib
import os
import sys

FLAG = "--photodyn-script"


def frozen():
    """True in a program made with PyInstaller (or a similar tool)."""
    return bool(getattr(sys, "frozen", False))


def command(script, args):
    """(program, arguments) that run the script `script` (path of a .py file) with the arguments `args`."""
    script = os.path.abspath(script)
    if frozen():
        return sys.executable, [FLAG, script, *[str(a) for a in args]]
    return sys.executable, [script, *[str(a) for a in args]]


def command_list(script, args):
    """The same as one list, for subprocess."""
    prog, rest = command(script, args)
    return [prog, *rest]


def environment(extra=None):
    """Environment for a photodyn process: output not buffered (the window shows it live), no splash screen of
    a frozen program, plus `extra`."""
    env = dict(os.environ, PYTHONUNBUFFERED="1", PYINSTALLER_SUPPRESS_SPLASH_SCREEN="1")
    env.update({k: str(v) for k, v in (extra or {}).items()})
    return env


def _ensure_streams():
    """A windowed frozen program (no console) may start with sys.stdout/stderr = None even when the window reads
    its output through a pipe: attach them to the inherited handles, else to os.devnull."""
    for attr, std in (("stdout", -11), ("stderr", -12)):
        if getattr(sys, attr) is not None:
            continue
        stream = None
        if sys.platform == "win32":
            try:
                import ctypes
                import msvcrt
                h = ctypes.windll.kernel32.GetStdHandle(std)
                if h not in (None, 0, -1):
                    stream = open(msvcrt.open_osfhandle(h, os.O_WRONLY), "w", buffering=1, encoding="utf-8",
                                  errors="replace")
            except OSError:
                stream = None
        setattr(sys, attr, stream or open(os.devnull, "w"))


def dispatch(argv=None):
    """When the program was started with --photodyn-script PATH ARGS: run the script PATH with ARGS and exit.
    Otherwise return without doing anything."""
    argv = sys.argv if argv is None else argv
    if len(argv) < 3 or argv[1] != FLAG:
        return
    path = os.path.abspath(argv[2])
    folder, name = os.path.dirname(path), os.path.splitext(os.path.basename(path))[0]
    if folder not in sys.path:
        sys.path.insert(0, folder)          # the photodyn folder: its modules, also for the worker processes
    sys.argv = [path, *argv[3:]]
    os.environ.setdefault("PYINSTALLER_SUPPRESS_SPLASH_SCREEN", "1")     # also for its own sub-processes
    _ensure_streams()
    try:
        sys.stdout.reconfigure(line_buffering=True)
        sys.stderr.reconfigure(line_buffering=True)
    except (AttributeError, ValueError):
        pass
    # imported as a module (not run as __main__): the functions that the worker pools pickle then belong to
    # 'photodyn2p', which the spawned workers can import from the same folder
    mod = importlib.import_module(name)
    if not hasattr(mod, "main"):
        sys.exit(f"{path}: no main() function")
    code = mod.main()
    sys.exit(code if isinstance(code, int) else 0)
