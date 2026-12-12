"""photodyn_launch.py - start a photodyn script as a separate process, from Python or from a frozen program.

The photodyn scripts (photodyn2p.py, perturber_search.py, photodyn_dynamics.py, chain_diagnostics.py) always run
in a process of their own. With a Python installation that process is `python script.py ...`. In a frozen
program (a PyInstaller .exe of exoplanetpie, for users without Python) there is no python.exe: the program
starts itself with `--photodyn-script script.py ...`, and dispatch() then runs the script inside the program.

In the frozen program, call at the very start of the entry script, before anything else:

    if __name__ == "__main__":
        import multiprocessing
        multiprocessing.freeze_support()          # the worker processes of the photodyn pools (spawn)
        import photodyn_launch
        photodyn_launch.dispatch()                # returns at once unless started with --photodyn-script
        ...                                       # the normal start of exoplanetpie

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
    """Environment for a photodyn process: output not buffered (the window shows it live), plus `extra`."""
    env = dict(os.environ, PYTHONUNBUFFERED="1")
    env.update({k: str(v) for k, v in (extra or {}).items()})
    return env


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
