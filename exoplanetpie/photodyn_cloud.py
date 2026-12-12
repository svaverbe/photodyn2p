"""
photodyn_cloud.py - run the MCMC of the photodyn module in the cloud (Kaggle), and bring the results back.

export_bundle() packs everything an MCMC run needs into one zip: photodyn2p.py, the configuration (with its file
paths made local), the data files it refers to, the start file, the existing chain (to continue it), a runner
script and a Kaggle notebook. import_results() puts the downloaded results back into output_<mode>_mcmc/.

No Qt here, so it can be tested and used without the window.
"""
import datetime
import json
import os
import shutil
import zipfile

SKIP_KEYS = {"outdir", "backend", "checkpoint", "name", "mode", "_base"}

RUNNER = r'''#!/usr/bin/env python3
"""run_cloud.py - run the photodyn MCMC of this bundle (Kaggle, Colab or any Linux machine).

    python run_cloud.py [--hours 11.5] [--nproc N]

Runs photodyn2p.py config.json --mcmc in this folder. The chain is saved step by step in OUTDIR/chain.h5; at the time
limit (default 11.5 h, below Kaggle's 12 h) the sampling is stopped cleanly and the chain so far is analysed
(summary.txt, corner plot; at most 20 minutes). The log of the run is kept in OUTDIR/run_log.txt. The results are then zipped into
results_<OUTDIR>.zip (in /kaggle/working on Kaggle, else here): download that file and import it in exoplanetpie
(photodyn window, 'Import cloud results...', or: python photodyn_cloud.py import results_<OUTDIR>.zip WORK_FOLDER).
"""
import argparse, os, signal, subprocess, sys, time, zipfile

ap = argparse.ArgumentParser()
ap.add_argument("--hours", type=float, default=11.5)
ap.add_argument("--nproc", type=int, default=os.cpu_count() or 1)
a = ap.parse_args()
here = os.path.dirname(os.path.abspath(__file__))
info = {}
exec(open(os.path.join(here, "bundle_info.py")).read(), info)
outdir, steps = info["OUTDIR"], info["STEPS"]
cmd = [sys.executable, "-u", os.path.join(here, "photodyn2p.py"), os.path.join(here, "config.json"), "--mcmc",
       "--steps", str(steps), "--nproc", str(a.nproc), "--outdir", outdir]
print("$", " ".join(cmd), flush=True)
# the log of the run also goes into OUTDIR/run_log.txt, so that it comes back in the results zip
os.makedirs(os.path.join(here, outdir), exist_ok=True)
logf = open(os.path.join(here, outdir, "run_log.txt"), "a")
p = subprocess.Popen(cmd, cwd=here, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1)
t0, limit = time.time(), a.hours * 3600
state = {"sent": None}


def watchdog():
    # at the time limit: SIGTERM, after which photodyn2p ends the sampling and analyses the chain
    # (summary, figures); if that takes more than 20 minutes, kill it (the chain itself is kept)
    while p.poll() is None:
        time.sleep(10)
        now = time.time()
        if state["sent"] is None and now - t0 > limit:
            msg = f"time limit of {a.hours} h reached: stopping the MCMC (the chain so far is kept and analysed)"
            print(msg, flush=True); logf.write(msg + "\n"); logf.flush()
            p.send_signal(signal.SIGTERM)
            state["sent"] = now
        elif state["sent"] is not None and now - state["sent"] > 1200:
            p.kill()


import threading
threading.Thread(target=watchdog, daemon=True).start()
try:
    for line in p.stdout:
        print(line, end="", flush=True)
        logf.write(line); logf.flush()
    p.wait()
except KeyboardInterrupt:
    p.send_signal(signal.SIGTERM)
    p.wait(1200)
logf.close()
dest = "/kaggle/working" if os.path.isdir("/kaggle/working") else here
zpath = os.path.join(dest, f"results_{outdir}.zip")
with zipfile.ZipFile(zpath, "w", zipfile.ZIP_DEFLATED) as z:
    for root, _, files in os.walk(os.path.join(here, outdir)):
        for f in files:
            full = os.path.join(root, f)
            z.write(full, os.path.relpath(full, here))
print(f"results: {zpath}  ({time.time() - t0:.0f} s; exit code {p.returncode})", flush=True)
'''

README = """photodyn MCMC bundle: {name}, mode {mode}, {steps} steps, made {date}

Contents: photodyn2p.py, config.json (paths made local), the data files, the start file{cont},
run_cloud.py (the runner) and kaggle_photodyn_mcmc.ipynb (a ready Kaggle notebook).

On Kaggle (free, about 4 CPU cores, at most 12 h per session):
 1. kaggle.com > Datasets > New Dataset: upload this zip (Kaggle unpacks it). Note the dataset name.
 2. kaggle.com > Code > New Notebook > File > Import Notebook: kaggle_photodyn_mcmc.ipynb from this zip.
 3. In the notebook: Add Input > your dataset. Settings: Internet ON (needed once to install the packages;
    requires a verified phone number on Kaggle), Accelerator: None (CPU).
 4. Run all, or better: Save Version > Save & Run All (Commit): it then runs in the background up to 12 h, also
    with the browser closed.
 5. When it has finished: Output > download results_{outdir}.zip.
 6. In exoplanetpie, photodyn window: 'Import cloud results...' and choose that zip, or without the window:
        python photodyn_cloud.py import results_{outdir}.zip WORK_FOLDER
    To extend the chain, export a new bundle (window: 'Continue the existing chain' ticked; command line:
        python photodyn_cloud.py export WORK_FOLDER) and repeat.

Anywhere else (Linux, Python 3.10+):
    pip install numpy scipy matplotlib batman-package celerite2 ttvfast emcee h5py corner
    python run_cloud.py --hours 11.5 --nproc 8
"""


def _notebook(outdir):
    cells = [
        ("markdown", "# photodyn MCMC on Kaggle\n\nAdd the dataset with the bundle as input (Add Input), switch "
                     "Internet on (Settings), then *Save Version > Save & Run All*. The result is "
                     f"`/kaggle/working/results_{outdir}.zip` (tab Output)."),
        ("code", "%pip install -q batman-package celerite2 ttvfast emcee h5py corner"),
        ("code", "import glob, os, shutil\n"
                 "hits = glob.glob('/kaggle/input/**/run_cloud.py', recursive=True)\n"
                 "assert hits, 'bundle not found: add the dataset with the bundle as input (Add Input)'\n"
                 "src = os.path.dirname(hits[0])\n"
                 "run = '/kaggle/working/run'\n"
                 "shutil.rmtree(run, ignore_errors=True)\n"
                 "shutil.copytree(src, run)          # /kaggle/input is read-only\n"
                 "print(src, '->', run); print(sorted(os.listdir(run)))"),
        ("code", "# The output of a committed run ('Save & Run All') only reaches the notebook when it has finished;\n"
                 "# every line is therefore also written to the kernel's own stderr, which Kaggle shows in the Logs\n"
                 "# while the run is going.\n"
                 "import subprocess, sys\n"
                 "cmd = [sys.executable, '-u', 'run_cloud.py', '--hours', '11.5', '--nproc', str(os.cpu_count())]\n"
                 "p = subprocess.Popen(cmd, cwd=run, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1)\n"
                 "for line in p.stdout:\n"
                 "    print(line, end='')\n"
                 "    sys.__stderr__.write(line); sys.__stderr__.flush()\n"
                 "p.wait(); print('exit code', p.returncode)"),
        ("code", "import os; print(os.listdir('/kaggle/working'))"),
    ]
    nb = dict(nbformat=4, nbformat_minor=5, metadata=dict(kernelspec=dict(name="python3", display_name="Python 3",
                                                                            language="python")), cells=[])
    for kind, src in cells:
        c = dict(cell_type=kind, metadata={}, source=src.splitlines(keepends=True))
        if kind == "code":
            c.update(outputs=[], execution_count=None)
        nb["cells"].append(c)
    return json.dumps(nb, indent=1)


def _localise(obj, base, files, key=None):
    """Replace every string that names an existing file by its bare name, and collect the files."""
    if isinstance(obj, dict):
        return {k: (v if k in SKIP_KEYS else _localise(v, base, files, k)) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_localise(v, base, files, key) for v in obj]
    if isinstance(obj, str) and obj and len(obj) < 1000:
        p = obj if os.path.isabs(obj) else os.path.join(base, obj)
        if os.path.isfile(p):
            name = os.path.basename(p)
            if name in files and os.path.abspath(files[name]) != os.path.abspath(p):
                stem, ext = os.path.splitext(name)
                k = 2
                while f"{stem}_{k}{ext}" in files:
                    k += 1
                name = f"{stem}_{k}{ext}"
            files[name] = p
            return name
    return obj


def export_bundle(cfg_path, core_path, out_zip, outdir, continue_chain=True):
    """Pack the MCMC run of the configuration cfg_path into out_zip. Returns a short report (str)."""
    cfg = json.load(open(cfg_path))
    base = os.path.dirname(os.path.abspath(cfg_path))
    files = {}
    cfg2 = _localise(cfg, base, files)
    cfg2["outdir"] = outdir
    # The start file is already a fitted solution: do not spend hours of the cloud session on a new ML fit
    # before the MCMC (photodyn2p runs one before every new chain). One iteration of each step remains, as a
    # check that the start values are a sensible point; the MCMC starts from the Laplace approximation there.
    cfg2["optimize"] = dict(cfg2.get("optimize") or {}, maxiter_nuis=1, maxiter=1, restarts=0)
    mc = cfg2.get("mcmc") or {}
    steps = int(mc.get("steps", 3000))
    chain = os.path.join(base, outdir, "chain.h5")
    extra = {}
    if continue_chain and os.path.isfile(chain):
        extra[f"{outdir}/chain.h5"] = chain
        if os.path.isfile(chain + ".names.json"):
            extra[f"{outdir}/chain.h5.names.json"] = chain + ".names.json"
    os.makedirs(os.path.dirname(os.path.abspath(out_zip)), exist_ok=True)
    with zipfile.ZipFile(out_zip, "w", zipfile.ZIP_DEFLATED) as z:
        z.write(core_path, "photodyn2p.py")
        z.writestr("config.json", json.dumps(cfg2, indent=1))
        for name, p in files.items():
            z.write(p, name)
        for arc, p in extra.items():
            z.write(p, arc)
        z.writestr("bundle_info.py", f"OUTDIR = {outdir!r}\nSTEPS = {steps}\n")
        z.writestr("run_cloud.py", RUNNER)
        z.writestr("kaggle_photodyn_mcmc.ipynb", _notebook(outdir))
        z.writestr("README.txt", README.format(name=cfg.get("name", ""), mode=cfg.get("mode", ""), steps=steps,
                                               date=datetime.date.today().isoformat(), outdir=outdir,
                                               cont=", the chain to continue" if extra else ""))
    size = os.path.getsize(out_zip) / 1e6
    lines = [f"cloud bundle written: {out_zip} ({size:.1f} MB)",
             f"  {steps} MCMC steps into {outdir}/; data: {', '.join(sorted(files)) or 'none'}"]
    lines.append("  continues the existing chain" if extra else "  starts a new chain")
    lines.append("  next: upload it to Kaggle as a dataset and run kaggle_photodyn_mcmc.ipynb (see README.txt in the "
                 "zip); then 'Import cloud results...' (or: python photodyn_cloud.py import <results zip> <work folder>)")
    return "\n".join(lines)


def import_results(zip_path, workdir):
    """Unpack results_<outdir>.zip (from run_cloud.py) into workdir; an existing chain is kept as chain.h5.bak.
    Returns a short report (str)."""
    with zipfile.ZipFile(zip_path) as z:
        names = [n for n in z.namelist() if not n.endswith("/")]
        tops = {n.split("/")[0] for n in names}
        if len(tops) != 1 or not next(iter(tops)).startswith("output_") or not any(n.endswith("chain.h5") for n in names):
            raise ValueError(f"{zip_path} is not a results zip of run_cloud.py (expected output_<mode>_mcmc/ with "
                             f"chain.h5; found {sorted(tops)})")
        outdir = next(iter(tops))
        dest = os.path.join(workdir, outdir)
        os.makedirs(dest, exist_ok=True)
        old = os.path.join(dest, "chain.h5")
        if os.path.isfile(old):
            shutil.copy2(old, old + ".bak")
        for n in names:
            target = os.path.normpath(os.path.join(workdir, n))
            if not target.startswith(os.path.normpath(workdir) + os.sep):
                raise ValueError(f"unsafe path in zip: {n}")
            os.makedirs(os.path.dirname(target), exist_ok=True)
            with z.open(n) as src, open(target, "wb") as dst:
                shutil.copyfileobj(src, dst)
    rep = [f"cloud results imported into {dest}: {len(names)} files"]
    s = os.path.join(dest, "summary.txt")
    if os.path.isfile(s):
        rep += [ln for ln in open(s, encoding="utf-8", errors="replace").read().splitlines() if ln.startswith("MCMC:")]
    if os.path.isfile(old + ".bak"):
        rep.append("  the previous local chain is kept as chain.h5.bak")
    return "\n".join(rep)


# ---------------------------------------------------------------------------------------------------------------
# Command line: the same export and import without the window
# ---------------------------------------------------------------------------------------------------------------
CLI_HELP = """photodyn_cloud.py - MCMC of the photodyn module in the cloud (Kaggle), without the exoplanetpie window.

  python photodyn_cloud.py export WORK_FOLDER [--mode ttv|photodyn] [--steps N] [--walkers N] [--new-chain]
                                              [--start START.json] [--config CONFIG.json] [--core photodyn2p.py]
                                              [--out BUNDLE.zip]
  python photodyn_cloud.py import RESULTS.zip [WORK_FOLDER]

export: makes the same bundle as 'Export for cloud (Kaggle)...' in the window, in WORK_FOLDER/cloud/.
  configuration: --config, else WORK_FOLDER/output_<mode>_mcmc/config_used.json when an existing chain is continued
                 (the configuration that made that chain), else WORK_FOLDER/config.json (written by the window)
  start values : --start, else the most recent fit of the mode (output_<mode>/start.json, or in mode ttv
                 perturber_search/ml/start.json), else the start file of the configuration
  mode         : --mode, else the mode of the configuration
  steps/walkers: --steps / --walkers, else the values in the configuration (3000 steps; walkers 0 = 4 x parameters)
  chain        : the existing chain output_<mode>_mcmc/chain.h5 is continued, unless --new-chain
  photodyn2p.py: --core, else the photodyn folder set in the window (settings), else next to this script
import: puts results_output_<mode>_mcmc.zip (from Kaggle) into WORK_FOLDER (default: the current folder);
  an existing local chain is kept as chain.h5.bak.
"""


def _core_from_settings():
    try:
        from PySide6.QtCore import QSettings
        folder = QSettings("exoplanetpie", "PhotoDyn").value("photodyn_folder", "")
    except Exception:
        folder = ""
    cand = [os.path.join(folder, "photodyn2p.py")] if folder else []
    cand.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), "photodyn2p.py"))
    return next((c for c in cand if os.path.isfile(c)), None)


def cli_export(a):
    import time
    wd = os.path.abspath(a.workdir)
    if not os.path.isdir(wd):
        raise SystemExit(f"work folder not found: {wd}")
    base_cfg = os.path.join(wd, "config.json")
    mode = a.mode
    if mode is None and os.path.isfile(base_cfg):
        mode = json.load(open(base_cfg)).get("mode")
    mode = mode or "ttv"
    outdir = f"output_{mode}_mcmc"
    chain = os.path.join(wd, outdir, "chain.h5")
    cont = os.path.isfile(chain) and not a.new_chain
    used = os.path.join(wd, outdir, "config_used.json")
    src = a.config or (used if cont and os.path.isfile(used) else base_cfg)
    if not os.path.isfile(src):
        raise SystemExit(f"configuration not found: {src} (write it from the window, or give --config)")
    cfg = json.load(open(src))
    start = a.start
    if not start:
        cand = [os.path.join(wd, f"output_{mode}", "start.json")]
        if mode == "ttv":
            cand.append(os.path.join(wd, "perturber_search", "ml", "start.json"))
        cand = [c for c in cand if os.path.isfile(c)]
        start = max(cand, key=os.path.getmtime) if cand else cfg.get("start_json")
    if not start:
        raise SystemExit("no start values: run 'Prefit + ML' first, or give --start")
    start = start if os.path.isabs(start) else os.path.join(os.path.dirname(os.path.abspath(src)), start)
    if not os.path.isfile(start):
        raise SystemExit(f"start file not found: {start}")
    mc = dict(cfg.get("mcmc") or {})
    mc.update(enabled=True)
    if a.steps:
        mc["steps"] = a.steps
    if a.walkers is not None:
        mc["nwalkers"] = a.walkers
    mc.setdefault("backend", "chain.h5")
    cfg.update(mode=mode, start_json=start, mcmc=mc)
    cfg.pop("start_seed", None)
    core = a.core or _core_from_settings()
    if not core or not os.path.isfile(core):
        raise SystemExit("photodyn2p.py not found: give --core /path/to/photodyn2p.py")
    # relative data paths in the configuration are relative to the folder of the configuration it came from:
    # config_used.json lies one level deeper than config.json, so write the temporary copy next to its source's base
    base = wd if os.path.dirname(os.path.abspath(src)) == os.path.join(wd, outdir) else os.path.dirname(os.path.abspath(src))
    tmp = os.path.join(base, ".cloud_export_config.json")
    with open(tmp, "w") as fh:
        json.dump(cfg, fh, indent=1)
    name = "".join(ch if ch.isalnum() or ch in "_-" else "_" for ch in (cfg.get("name") or "system"))
    out = a.out or os.path.join(wd, "cloud", f"photodyn_{name}_{mode}_{time.strftime('%Y%m%d_%H%M')}.zip")
    try:
        rep = export_bundle(tmp, core, out, outdir, continue_chain=cont)
    finally:
        os.remove(tmp)
    print(f"configuration: {src}\nstart values : {start}\nphotodyn2p.py: {core}")
    print(rep)


def main(argv=None):
    import argparse
    import sys
    argv = sys.argv[1:] if argv is None else argv
    if not argv or argv[0] in ("-h", "--help"):
        print(CLI_HELP)
        return
    if argv[0] == "export":
        ap = argparse.ArgumentParser(prog="photodyn_cloud.py export")
        ap.add_argument("workdir")
        ap.add_argument("--mode", choices=["ttv", "photodyn"])
        ap.add_argument("--steps", type=int)
        ap.add_argument("--walkers", type=int)
        ap.add_argument("--new-chain", action="store_true")
        ap.add_argument("--start")
        ap.add_argument("--config")
        ap.add_argument("--core")
        ap.add_argument("--out")
        cli_export(ap.parse_args(argv[1:]))
    elif argv[0] == "import":
        ap = argparse.ArgumentParser(prog="photodyn_cloud.py import")
        ap.add_argument("zip")
        ap.add_argument("workdir", nargs="?", default=os.getcwd())
        a = ap.parse_args(argv[1:])
        print(import_results(os.path.abspath(a.zip), os.path.abspath(a.workdir)))
    else:
        raise SystemExit(f"unknown command {argv[0]!r}: use export or import (see --help)")


if __name__ == "__main__":
    main()
