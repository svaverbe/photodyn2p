#!/usr/bin/env python3
"""
perturber_search.py - find the period of a non-transiting perturber from the TTVs of a transiting planet.

A planet near an a:b mean-motion resonance with a perturber shows TTVs with the 'super-period'
    S = 1 / | a/P_out - b/P_in |          (P_out/P_in close to a/b, a > b)
(Lithwick, Xie & Wu 2012 for first-order resonances; the same beat frequency holds for higher orders).
Given the period P of the transiting planet and S measured from its O-C, every resonance and side gives two
candidate periods for the perturber (just wide or just narrow of exact resonance):
    perturber outside:  P' = a / (b/P -+ 1/S)
    perturber inside:   P' = b / (a/P +- 1/S)
The candidates are degenerate in the TTV period alone; the full dynamical fit separates them (TTV shape and
amplitude, other planets, RVs). This tool
  1. fits a linear ephemeris to the mid-times of the transiting planet and finds S in a periodogram of the O-C;
  2. lists the candidate periods for the chosen resonances, each with a search window set by the frequency
     resolution of the data (|dP'| = P'^2 / (a T) for a baseline T, times --window-factor);
  3. runs a short photodyn prefit (global search + polishing) per candidate and seed (--screen-seeds 3, all
     runs in parallel, one process each; the best seed counts), with the period of the perturber restricted to
     that window and a small eccentricity box (--screen-ecc 0.1), and ranks the candidates by their prefit
     total. A single short search is luck-dependent, hence the seeds; the screening geometry is only
     approximate, so pass the best 3-4 candidates to the geometry search;
  4. optionally (--geometry-grid) searches the orbital orientation of the perturber for the best candidate(s):
     a grid over the mutual inclination i_mut (within its prior bounds) and the tilt direction psi relative to
     the transiting planet, with a short prefit per grid point at that fixed geometry (in parallel), then a
     full prefit with the geometry free, started from the best grid solutions. The TTVs can depend strongly
     on this geometry, and a free search over it alone tends to stall in a wrong mode;
  5. writes perturber_search.md / .json and the start file of the best candidate (best_start.json), and with
     --ml runs the maximum-likelihood fit from it (ml/).

The configuration must contain the transiting planet(s) and one non-transiting planet: the perturber. Its
period in the configuration is ignored. Choose its cos i (start) large enough that it does not transit for
any candidate (cos i > R*/a for the shortest candidate period), its mass bounds wide, and give RVs if
available: they break the degeneracy between the mass and the eccentricity of the perturber.

Usage:
  python perturber_search.py config.json --perturber c [--transiting b] [--resonances 2:1 3:2 4:3 5:4 3:1]
                             [--sides outer inner] [--screen-popsize 10 --screen-maxiter 60] [--nproc 4]
  recommended:  python perturber_search.py config.json --perturber c --geometry-grid 3 --ml --nproc 8
"""
import argparse
import copy
import json
import os
import signal
import subprocess
import sys
import threading
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import photodyn2p as P2  # noqa: E402


def oc_periodogram(t, ep, sig, S_min, S_max, n=20000):
    """Weighted least-squares periodogram of the O-C after a linear ephemeris: for each trial super-period the
    reduction in chi^2 by a sinusoid (fitted together with the linear ephemeris)."""
    w = 1.0 / sig**2
    X0 = np.c_[np.ones_like(t), ep]
    c0, *_ = np.linalg.lstsq(X0 * np.sqrt(w)[:, None], t * np.sqrt(w), rcond=None)
    chi0 = float(np.sum(w * (t - X0 @ c0) ** 2))
    freqs = np.linspace(1.0 / S_max, 1.0 / S_min, n)
    dchi = np.empty(n)
    for k, f in enumerate(freqs):
        X = np.c_[X0, np.sin(2 * np.pi * f * t), np.cos(2 * np.pi * f * t)]
        c, *_ = np.linalg.lstsq(X * np.sqrt(w)[:, None], t * np.sqrt(w), rcond=None)
        dchi[k] = chi0 - float(np.sum(w * (t - X @ c) ** 2))
    P, T0 = c0[1], c0[0]
    return freqs, dchi, chi0, P, T0


def peaks(freqs, power, n_peaks, min_sep):
    """Highest local maxima, at least min_sep apart in frequency."""
    idx = [i for i in range(1, len(power) - 1) if power[i] >= power[i - 1] and power[i] >= power[i + 1]]
    idx.sort(key=lambda i: -power[i])
    out = []
    for i in idx:
        if all(abs(freqs[i] - freqs[j]) > min_sep for j in out):
            out.append(i)
        if len(out) == n_peaks:
            break
    return out


def candidates(P, S, T, resonances, sides, window_factor):
    out = []
    for res in resonances:
        a, b = (int(x) for x in res.split(":"))
        if a <= b:
            raise SystemExit(f"resonance {res}: use a:b with a > b (e.g. 3:2)")
        for side in sides:
            for sgn in (-1, 1):
                if side == "outer":
                    den = b / P + sgn / S
                    Pp = a / den if den > 0 else None
                else:
                    den = a / P - sgn / S
                    Pp = b / den if den > 0 else None
                if not Pp or Pp <= 0:
                    continue
                ratio = Pp / P if side == "outer" else P / Pp
                hw = max(window_factor * Pp**2 / (a * T), 1e-3 * Pp)      # frequency resolution 1/T
                out.append(dict(resonance=res, side=side, sign="narrow" if sgn > 0 else "wide", P=float(Pp),
                                window=[float(Pp - hw), float(Pp + hw)], ratio=float(ratio)))
    out.sort(key=lambda c: c["P"])
    return out


_CHILDREN = set()                    # running photodyn2p.py sub-processes
_CHILD_LOCK = threading.Lock()
_STOPPING = False


def core_cmd(*args):
    """Command that runs photodyn2p.py (next to this file) with `args`; also inside a frozen exoplanetpie."""
    script = os.path.join(HERE, "photodyn2p.py")
    try:
        if HERE not in sys.path:
            sys.path.insert(0, HERE)
        import photodyn_launch
        return photodyn_launch.command_list(script, args)
    except ImportError:
        return [sys.executable, script, *[str(x) for x in args]]


def run_child(args, capture=False):
    """Run photodyn2p.py as a sub-process that stops together with this search: stop_children() terminates it on
    SIGTERM, and on Linux it also gets SIGTERM when this process dies (PHOTODYN_PARENT_PID, see photodyn2p.py)."""
    env = dict(os.environ, PHOTODYN_PARENT_PID=str(os.getpid()))
    kw = dict(stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True) if capture else {}
    with _CHILD_LOCK:
        if _STOPPING or stop_requested():
            raise SystemExit("perturber search stopped")
        p = subprocess.Popen(args, env=env, **kw)
        _CHILDREN.add(p)
    try:
        out, err = p.communicate()
    finally:
        with _CHILD_LOCK:
            _CHILDREN.discard(p)
    return subprocess.CompletedProcess(args, p.returncode, out or "", err or "")


def stop_children(timeout=10.0, wait_first=0.0):
    """Terminate all running sub-processes (they close their own worker pools), kill those that do not stop.
    wait_first: seconds to let them end by themselves first (after a stop file, which they also see)."""
    global _STOPPING
    with _CHILD_LOCK:
        _STOPPING = True
        kids = list(_CHILDREN)
    t_wait = time.time() + wait_first
    for p in kids:
        try:
            p.wait(max(0.0, t_wait - time.time()))
        except subprocess.TimeoutExpired:
            pass
    for p in kids:
        if p.poll() is None:
            p.terminate()
    t_end = time.time() + timeout
    for p in kids:
        try:
            p.wait(max(0.1, t_end - time.time()))
        except subprocess.TimeoutExpired:
            p.kill()
    return len(kids)


def stop_requested():
    """The window asks to stop: the file named by PHOTODYN_STOP_FILE exists (works on Windows too). The
    photodyn2p.py sub-processes inherit the variable and stop by themselves."""
    f = os.environ.get("PHOTODYN_STOP_FILE")
    return bool(f) and os.path.exists(f)


def _watch_stop(every=2.0):
    def run():
        while not stop_requested():
            time.sleep(every)
        n = stop_children(timeout=10.0, wait_first=30.0)   # the sub-processes see the same file and end themselves
        print(f"\nperturber search stopped (stop requested); {n} sub-process(es) ended", flush=True)
        os._exit(1)
    threading.Thread(target=run, daemon=True).start()


def _on_sigterm(*_):
    n = stop_children()
    print(f"\nperturber search stopped (SIGTERM); {n} sub-process(es) terminated", flush=True)
    os._exit(1)


def run_candidate(cfg_path, cfg, pert, cand, k, outroot, a, stage="screen", nproc=None, geometry=None,
                  init=None, subdir=None, seed=None):
    """One prefit for a candidate period window. stage: screen | refine | grid (geometry fixed at
    geometry = (i_mut, psi)) | geometry (geometry free, population seeded with the start files `init`)."""
    c = copy.deepcopy(cfg)
    for p in c["planets"]:
        if p["name"] == pert:
            p["P"] = cand["P"]
            p["P_bounds"] = cand["window"]
    (c.get("bounds") or {}).pop("P_" + pert, None)    # the candidate window sets the period of the perturber
    if stage == "screen":
        pop, mi, top, pol = a.screen_popsize, a.screen_maxiter, a.screen_top, a.screen_polish
    elif stage == "grid":
        pop, mi, top, pol = a.grid_popsize, a.grid_maxiter, a.grid_top, a.grid_polish
    else:
        pop, mi, top, pol = a.refine_popsize, a.refine_maxiter, a.refine_top, a.refine_polish
    c["search"] = dict(c.get("search") or {}, enabled=True, popsize=pop, maxiter=mi, seed=a.seed if seed is None
                       else seed, top=top, polish_nfev=pol, checkpoint="prefit_checkpoint.npz")
    ecc = {"grid": a.grid_ecc, "screen": a.screen_ecc}.get(stage, 0.0)
    if ecc:                                     # small eccentricity box: avoids the mass-eccentricity trap
        for p in c["planets"]:
            p["ecc_search"] = [ecc, 1.125 * ecc]
    if geometry is None and stage in ("screen", "refine"):     # geometry of the perturber in screening/refinement
        sg = a.screen_geometry
        if sg == "config":
            c["search"]["free_nontransiting_geometry"] = False
        elif sg != "free":
            geometry = [float(u) for u in sg.split(",")]
    if geometry is not None:
        c["search"]["fix_geometry"] = {pert: [float(geometry[0]), float(geometry[1])]}
    if init:
        c["search"]["init_json"] = [os.path.abspath(p) for p in init]
    tag = {"screen": "cand", "refine": "refine", "grid": "grid", "geometry": "geom"}[stage]
    od = os.path.join(outroot, subdir or
                      f"{tag}{k:02d}_{cand['resonance'].replace(':', '-')}_{cand['side']}_{cand['sign']}")
    os.makedirs(od, exist_ok=True)
    ck = os.path.join(od, "prefit_checkpoint.npz")     # a checkpoint of an earlier search would be resumed: start anew
    if os.path.isfile(ck):
        os.remove(ck)
    c["outdir"] = os.path.abspath(od)
    base = os.path.dirname(os.path.abspath(cfg_path))
    for p in c["planets"]:                       # make data paths absolute (the candidate config lives elsewhere)
        if p.get("midtimes"):
            p["midtimes"] = os.path.join(base, p["midtimes"]) if not os.path.isabs(p["midtimes"]) else p["midtimes"]
    for sec, key in (("rv", "file"), ("photometry", "csv"), ("photometry", "residuals_csv")):
        v = (c.get(sec) or {}).get(key)
        if v and not os.path.isabs(v):
            c[sec][key] = os.path.join(base, v)
    c.pop("start_json", None)
    cp = os.path.join(od, "config.json")
    json.dump(c, open(cp, "w"), indent=2)
    t0 = time.time()
    r = run_child(core_cmd(cp, "--prefit-only", "--nproc", str(nproc or a.nproc)), capture=True)
    res = dict(cand, outdir=od, seconds=round(time.time() - t0, 1), total=None, ecc_box=ecc or None,
               seed=c["search"]["seed"])
    if geometry is not None and stage == "grid":
        res["grid_point"] = [float(geometry[0]), float(geometry[1])]
    try:
        pr = json.load(open(os.path.join(od, "prefit_results.json")))
        best = (pr.get("results") or pr)[0]
        res.update(total=float(best["total"]), solution={t: best.get(t) for t in [p["name"] for p in c["planets"]]},
                   P_pert=float(best["x"]["P_" + pert]))
        if best.get("geometry", {}).get(pert):
            res["geometry"] = best["geometry"][pert]
    except Exception as e:                       # failed run: keep the log tail
        tail = (r.stdout + r.stderr).strip()
        reason = next((ln.strip() for ln in reversed(tail.splitlines()) if ln.startswith("prefit:")), "")
        if reason.startswith("prefit: no usable solution"):
            res["error"] = ("no valid solution in the prior ranges (e.g. orbits too close for stability with "
                            "the allowed masses)")
        else:
            res["error"] = f"{type(e).__name__}: {e}; " + tail[-400:]
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("config")
    ap.add_argument("--perturber", required=True, help="name of the non-transiting planet to search for")
    ap.add_argument("--transiting", default=None, help="planet whose TTVs set the super-period (default: the "
                                                       "first transiting planet with mid-times)")
    ap.add_argument("--resonances", nargs="+", default=["2:1", "3:2", "4:3", "5:4", "3:1", "5:3"])
    ap.add_argument("--sides", nargs="+", default=["outer", "inner"], choices=["outer", "inner"])
    ap.add_argument("--super-period", type=float, default=None, help="use this S [d] instead of the periodogram")
    ap.add_argument("--n-peaks", type=int, default=1, help="number of periodogram peaks to use as S")
    ap.add_argument("--window-factor", type=float, default=2.0)
    ap.add_argument("--screen-popsize", type=int, default=10)
    ap.add_argument("--screen-maxiter", type=int, default=60)
    ap.add_argument("--screen-top", type=int, default=2)
    ap.add_argument("--screen-polish", type=int, default=120)
    ap.add_argument("--screen-seeds", type=int, default=3, help="prefits (seeds) per candidate; the best counts")
    ap.add_argument("--screen-ecc", type=float, default=0.1,
                    help="eccentricity search box of the screening (0 = as configured)")
    ap.add_argument("--refine", type=int, default=0, help="full prefit for the K best candidates (in parallel)")
    ap.add_argument("--refine-only", action="store_true", help="skip the screening; use perturber_search.json")
    ap.add_argument("--refine-popsize", type=int, default=15)
    ap.add_argument("--refine-maxiter", type=int, default=250)
    ap.add_argument("--refine-top", type=int, default=4)
    ap.add_argument("--refine-polish", type=int, default=200)
    ap.add_argument("--screen-geometry", default="config", metavar="config|free|I_MUT,PSI",
                    help="geometry of the perturber in the screening and refinement: 'config' = its cos i and "
                         "dOm = 0 from the configuration, fixed (default); 'free' = searched (i_mut, psi); "
                         "'I_MUT,PSI' = fixed at this mutual inclination and tilt direction [deg]. The geometry "
                         "search (--geometry-grid) frees it afterwards.")
    ap.add_argument("--geometry-grid", type=int, default=0, metavar="K",
                    help="geometry search for the K best candidates: grid over (i_mut, psi), then a full prefit")
    ap.add_argument("--grid-imut", type=int, default=None,
                    help="number of i_mut values within the prior bounds (default: spacing of at most 3 deg, at "
                         "least 5 values: 5 for the default bound of 15 deg, 10 for 30 deg)")
    ap.add_argument("--grid-psi", type=int, default=8, help="number of psi values over 360 deg")
    ap.add_argument("--grid-popsize", type=int, default=10)
    ap.add_argument("--grid-maxiter", type=int, default=60)
    ap.add_argument("--grid-top", type=int, default=2)
    ap.add_argument("--grid-polish", type=int, default=120)
    ap.add_argument("--grid-best", type=int, default=3, help="grid solutions that seed the full prefit")
    ap.add_argument("--grid-ecc", type=float, default=0.1,
                    help="search box |e cos w|, |e sin w| of all planets in the grid prefits (0: as configured); "
                         "the full prefit afterwards uses the configured box")
    ap.add_argument("--grid-seeds", type=int, default=2, help="prefits (seeds) per grid point; the best counts")
    ap.add_argument("--ml", action="store_true", help="maximum-likelihood fit from best_start.json (in ml/)")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--nproc", type=int, default=4)
    ap.add_argument("--outdir", default="perturber_search")
    a = ap.parse_args()
    signal.signal(signal.SIGTERM, _on_sigterm)
    _watch_stop()

    cfg = P2.load_config(a.config)
    pl = {p["name"]: p for p in cfg["planets"]}
    if a.perturber not in pl or pl[a.perturber]["transiting"]:
        raise SystemExit("--perturber must name a non-transiting planet of the configuration")
    tr = a.transiting or next(p["name"] for p in cfg["planets"] if p["transiting"] and p.get("midtimes"))
    d = P2.load_midtimes(P2.resolve(cfg, pl[tr]["midtimes"]), float(pl[tr]["P"]), "mid-times " + tr)
    floor = float(cfg["midtimes"].get("floor_min") or 0.0) / 1440.0
    sig = np.hypot(d["sig"], floor)
    t, ep = d["t"], d["epoch"].astype(float)
    T = float(t.max() - t.min())
    os.makedirs(a.outdir, exist_ok=True)

    freqs, dchi, chi0, P, T0 = oc_periodogram(t, ep, sig, S_min=4.0 * P2_period(pl[tr]), S_max=2.0 * T)
    if a.super_period:
        S_list = [a.super_period]
    else:
        S_list = [1.0 / freqs[i] for i in peaks(freqs, dchi, a.n_peaks, min_sep=0.5 / T)]
    print(f"transiting planet {tr}: {len(t)} mid-times over {T:.0f} d, linear P = {P:.6f} d, chi2 linear = {chi0:.1f}")
    for S in S_list:
        k = int(np.argmin(np.abs(freqs - 1.0 / S)))
        print(f"  super-period S = {S:.1f} d   (chi2 reduction by a sinusoid: {dchi[k]:.1f})")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(8, 3.2))
        ax.plot(1.0 / freqs, dchi, lw=1)
        for S in S_list:
            ax.axvline(S, ls=":", c="C1")
        ax.set_xscale("log"); ax.set_xlabel("super-period [d]"); ax.set_ylabel("chi2 reduction")
        ax.set_title(f"O-C periodogram of planet {tr}")
        fig.tight_layout(); fig.savefig(os.path.join(a.outdir, "oc_periodogram.png"), dpi=130); plt.close(fig)
    except Exception:
        pass

    cands = []
    for S in S_list:
        for c in candidates(P, S, T, a.resonances, a.sides, a.window_factor):
            c["S"] = S
            cands.append(c)
    print(f"\n{len(cands)} candidate periods for {a.perturber}:")
    for k, c in enumerate(cands):
        print(f"  {k:2d}  {c['resonance']:>4s} {c['side']:5s} {c['sign']:6s}  P' = {c['P']:9.4f} d  "
              f"window {c['window'][0]:.4f}-{c['window'][1]:.4f}")
    results = []
    jpath = os.path.join(a.outdir, "perturber_search.json")
    if a.refine_only:
        results = json.load(open(jpath))["results"]
        cands = []
        print(f"\nscreening results read from {jpath}")
    if cands:
        results = screen(a, cfg, cands, pl[a.perturber]["mass_unit"])
    screened = list(results)                    # all screened candidates, also those without a solution

    ecc_cut = float(cfg["planets"][[p["name"] for p in cfg["planets"]].index(a.perturber)]["ecc_search"][1])

    def flag(r):
        """Solutions with an eccentricity near the edge of the search box are suspect (mass-eccentricity
        degeneracy: the fit compensates a wrong period with an extreme orbit)."""
        es = [v["e"] for v in r["solution"].values() if isinstance(v, dict) and "e" in v]
        cut = 1.125 * r["ecc_box"] if r.get("ecc_box") else ecc_cut
        return "e at bound" if es and max(es) > 0.85 * cut else ""

    ok = sorted([r for r in results if r["total"] is not None], key=lambda r: r["total"])
    if a.refine:
        from concurrent.futures import ThreadPoolExecutor
        todo = ok[:a.refine]
        per = max(1, a.nproc // len(todo))
        print(f"\nrefining the {len(todo)} best candidates with a full prefit (popsize {a.refine_popsize}, "
              f"{a.refine_maxiter} generations, {per} process(es) each, in parallel) ...", flush=True)
        with ThreadPoolExecutor(len(todo)) as ex:
            futs = [ex.submit(run_candidate, a.config, cfg, a.perturber,
                              {k: r[k] for k in ("resonance", "side", "sign", "P", "window", "ratio", "S")},
                              i, a.outdir, a, "refine", per) for i, r in enumerate(todo)]
            refined = [f.result() for f in futs]
        for r in refined:
            r["stage"] = "refined"
        ok = sorted([r for r in refined if r["total"] is not None], key=lambda r: r["total"]) + \
            [dict(r, stage="screen") for r in ok[a.refine:]]
        results = ok
    if a.geometry_grid:
        geo = [geometry_search(a, cfg, pert_cfg=pl[a.perturber], cand=r, k=i) for i, r in
               enumerate(ok[:a.geometry_grid])]
        done = [g for g in geo if g["total"] is not None]      # a failed geometry search keeps the candidate
        ok = sorted(done, key=lambda r: r["total"]) + [r for r in ok if all(r is not g.get("_from") for g in done)]
        for g in geo:
            g.pop("_from", None)
        results = ok
    for r in ok:
        r["flag"] = flag(r)
        if r.get("geometry"):
            g = r["geometry"]
            r["flag"] = (r["flag"] + "; " if r["flag"] else "") + \
                f"i_mut {g['i_mut']:.1f}, psi {g['psi']:.0f} deg (cos i {g['cosi']:.3f}, dOm {g['dOm']:.1f})"
    lines = [f"# Perturber search for planet {a.perturber}", "",
             f"Transiting planet {tr}: {len(t)} mid-times over {T:.0f} d; linear P = {P:.6f} d; "
             f"super-period(s) S = " + ", ".join(f"{S:.1f} d" for S in S_list) + ".", "",
             "| rank | resonance | side | P' [d] | prefit total | Delta total | mass | e | stage | note |",
             "|---|---|---|---|---|---|---|---|---|---|"]
    for i, r in enumerate(ok):
        m = r["solution"][a.perturber]
        lines.append(f"| {i + 1} | {r['resonance']} | {r['side']} ({r['sign']}) | {r['P_pert']:.4f} | "
                     f"{r['total']:.1f} | {r['total'] - ok[0]['total']:.1f} | {m['mass']:.3g} "
                     f"{pl[a.perturber]['mass_unit']} | {m['e']:.3f} | {r.get('stage', 'screen')} | "
                     f"{r.get('flag', '')} |")
    lines += ["", "Lower is better; a difference of a few units is not decisive. 'e at bound': the eccentricity of "
                  "a planet is near the edge of the search box, usually a wrong period compensated by an extreme "
                  "orbit. Compare refined candidates (stage 'refined' or 'geometry') only with each other: a screening "
                  "total is an upper limit. Stage 'geometry': grid over the orientation of the perturber (i_mut, "
                  "psi relative to the transiting planet) followed by a full prefit with the geometry free."]
    open(os.path.join(a.outdir, "perturber_search.md"), "w").write("\n".join(lines) + "\n")
    if not a.refine_only:
        json.dump(dict(transiting=tr, perturber=a.perturber, S=S_list, P_linear=P, baseline=T, results=results),
                  open(jpath, "w"), indent=2, default=str)
    else:
        json.dump(dict(transiting=tr, perturber=a.perturber, S=S_list, P_linear=P, baseline=T, results=results),
                  open(os.path.join(a.outdir, "perturber_search_refined.json"), "w"), indent=2, default=str)
    if ok:
        src = os.path.join(ok[0]["outdir"], "prefit_start.json")
        if os.path.exists(src):
            import shutil
            shutil.copy(src, os.path.join(a.outdir, "best_start.json"))
    print("\n" + "\n".join(lines))
    try:
        plot_search(a, cfg, tr, d, sig, P, T0, ok, screened, S_list, pl[a.perturber])
        print(f"\nsummary figure: {os.path.join(a.outdir, 'perturber_search.png')}", flush=True)
    except Exception as e:                      # the figure must never stop the search
        print(f"\n(summary figure not made: {type(e).__name__}: {e})", flush=True)
    if a.ml and ok:
        od = os.path.join(a.outdir, "ml")
        print(f"\nmaximum-likelihood fit from best_start.json -> {od}", flush=True)
        run_child(core_cmd(os.path.join(ok[0]["outdir"], "config.json"),
                           "--start-json", os.path.abspath(os.path.join(a.outdir, "best_start.json")),
                           "--outdir", os.path.abspath(od), "--no-mcmc", "--nproc", str(a.nproc)))


def screen(a, cfg, cands, unit):
    """Short prefit per candidate and seed (--screen-seeds), all runs in parallel with one process each; the
    best seed counts. A single short global search is luck-dependent (the same window gave totals from 316 to
    3464 in example_2p_hidden), so several seeds are needed for a reliable ranking."""
    from concurrent.futures import ThreadPoolExecutor, as_completed
    seeds = list(range(a.seed, a.seed + a.screen_seeds))
    tag = lambda c: f"{c['resonance'].replace(':', '-')}_{c['side']}_{c['sign']}"
    jobs = [(k, c, sd) for k, c in enumerate(cands) for sd in seeds]
    print(f"\nprefit per candidate: {len(cands)} candidates x {len(seeds)} seed(s), e box "
          f"{a.screen_ecc or 'as configured'}, geometry {a.screen_geometry}, {a.nproc} in parallel ...", flush=True)
    t0 = time.time()
    runs = {}
    with ThreadPoolExecutor(max(1, a.nproc)) as ex:
        futs = {ex.submit(run_candidate, a.config, cfg, a.perturber, c, k, a.outdir, a, "screen", 1, None, None,
                          f"cand{k:02d}_{tag(c)}_s{sd}", sd): (k, sd) for k, c, sd in jobs}
        for n, f in enumerate(as_completed(futs)):
            runs[futs[f]] = f.result()
            if (n + 1) % max(1, len(jobs) // 10) == 0:
                print(f"  {n + 1}/{len(jobs)} runs done ({time.time() - t0:.0f} s)", flush=True)
    results = []
    for k, c in enumerate(cands):
        rs = [runs[(k, sd)] for sd in seeds]
        good = [r for r in rs if r["total"] is not None]
        r = min(good, key=lambda r: r["total"]) if good else rs[0]
        r["seed_totals"] = [x["total"] for x in rs]
        results.append(r)
        if r["total"] is None:
            print(f"  {k:2d}  P' = {c['P']:8.4f}  FAILED ({r.get('error', '')[:120]})")
        else:
            m = r["solution"][a.perturber]
            st = " ".join("-" if x is None else f"{x:.0f}" for x in r["seed_totals"])
            print(f"  {k:2d}  {c['resonance']:>4s} {c['side']:5s} {c['sign']:6s}  P' = {r['P_pert']:8.4f}  total "
                  f"{r['total']:10.1f}  m = {m['mass']:.3g} {unit}  e = {m['e']:.3f}  (seeds: {st})", flush=True)
    print(f"  screening done ({time.time() - t0:.0f} s)")
    return results


def geometry_search(a, cfg, pert_cfg, cand, k):
    """Staged search of the orientation of the perturber for one candidate: a grid over (i_mut, psi) with a
    short prefit per point at fixed geometry (in parallel, one process each), then a full prefit with the
    geometry free, seeded with the best grid solutions."""
    from concurrent.futures import ThreadPoolExecutor
    keys = ("resonance", "side", "sign", "P", "window", "ratio", "S")
    cd = {key: cand[key] for key in keys}
    bnd = pert_cfg.get("i_mut_bounds") or cfg.get("i_mut_bounds_nontransiting") or [0.0, 15.0]
    lo, hi = float(bnd[0]), float(bnd[1])
    n_imut = a.grid_imut or max(5, int(np.ceil((hi - lo) / 3.0 - 1e-9)))
    imuts = [lo + (hi - lo) * (i + 0.5) / n_imut for i in range(n_imut)]
    psis = [-180.0 + 360.0 * j / a.grid_psi for j in range(a.grid_psi)]
    pts = [(im, ps) for im in imuts for ps in psis]
    name = f"geo{k:02d}_{cd['resonance'].replace(':', '-')}_{cd['side']}_{cd['sign']}"
    root = os.path.join(a.outdir, name)
    print(f"\ngeometry search for {cd['resonance']} {cd['side']} ({cd['sign']}): {len(pts)} grid points x "
          f"{a.grid_seeds} seed(s), e box {a.grid_ecc or 'as configured'} "
          f"(i_mut {', '.join(f'{v:.1f}' for v in imuts)} deg x psi {', '.join(f'{v:.0f}' for v in psis)} deg), "
          f"{a.nproc} in parallel ...", flush=True)
    t0 = time.time()
    with ThreadPoolExecutor(a.nproc) as ex:
        futs = [ex.submit(run_candidate, a.config, cfg, a.perturber, cd, j, root, a, "grid", 1, pt, None,
                          f"grid_i{pt[0]:05.2f}_psi{pt[1]:+04.0f}_s{sd}", sd)
                for j, pt in enumerate(pts) for sd in range(a.seed, a.seed + a.grid_seeds)]
        runs = [f.result() for f in futs]
    grid = []                                   # best seed per grid point
    for pt in pts:
        rs = [r for r in runs if tuple(r["grid_point"]) == pt]
        okr = [r for r in rs if r["total"] is not None]
        grid.append(min(okr, key=lambda r: r["total"]) if okr else rs[0])
    print(f"  grid done ({time.time() - t0:.0f} s); total per grid point (rows i_mut, columns psi; '-': no "
          "solution, e.g. the perturber transits):")
    tab = {tuple(g["grid_point"]): g["total"] for g in grid}
    print("    i_mut \\ psi " + "".join(f"{p:>9.0f}" for p in psis))
    for im in imuts:
        print(f"    {im:9.1f}   " + "".join(f"{tab[(im, p)]:9.1f}" if tab[(im, p)] is not None else f"{'-':>9s}"
                                        for p in psis))
    good = sorted([g for g in grid if g["total"] is not None], key=lambda g: g["total"])
    json.dump(dict(candidate=cd, grid=grid), open(os.path.join(root, "grid.json"), "w"), indent=2, default=str)
    if not good:
        print("  no grid point gave a solution")
        return dict(cd, total=None, _from=cand)
    init = [os.path.join(g["outdir"], "prefit_start.json") for g in good[:a.grid_best]]
    print(f"  best grid points: " + "; ".join(f"i_mut {g['grid_point'][0]:.1f}, psi {g['grid_point'][1]:.0f}: "
                                              f"{g['total']:.1f}" for g in good[:a.grid_best]))
    print(f"  full prefit with free geometry (popsize {a.refine_popsize}, {a.refine_maxiter} generations), seeded "
          f"with these ...", flush=True)
    r = run_candidate(a.config, cfg, a.perturber, cd, k, root, a, "geometry", a.nproc, None, init, "full")
    r.update(stage="geometry", best_grid=[dict(point=g["grid_point"], total=g["total"]) for g in good[:a.grid_best]],
             _from=cand)
    if r["total"] is None:
        print(f"  full prefit failed: {r.get('error', '')[:200]}")
    else:
        g = r.get("geometry", {})
        print(f"  full prefit: total {r['total']:.1f}, P' = {r['P_pert']:.4f}, m = {r['solution'][a.perturber]['mass']:.3g}, "
              f"i_mut {g.get('i_mut', float('nan')):.1f} deg, psi {g.get('psi', float('nan')):.0f} deg "
              f"({r['seconds']:.0f} s)", flush=True)
    return r


RES_COLORS = {"2:1": "#1f77b4", "3:2": "#d62728", "4:3": "#2ca02c", "5:4": "#9467bd", "3:1": "#ff7f0e",
              "5:3": "#8c564b"}


def _model_oc(r, P, T0, t_end):
    """Model transit times of the transiting planet for the solution of candidate r, up to t_end."""
    import contextlib
    import io
    c = P2.load_config(os.path.join(r["outdir"], "config.json"))
    c["t_end"] = t_end
    with contextlib.redirect_stdout(io.StringIO()):            # no data summary in the log for each model
        prob = P2.Problem(c)
        x = P2.apply_start(prob, prob.x0.copy(), os.path.join(r["outdir"], "prefit_start.json"), c, quiet=True)
    _, dd, _ = prob.derive(x)
    tr = next(p["name"] for p in prob.planets if p["transiting"])
    ev = P2.run_ttvfast(dd, prob.tags, prob.t_start, prob.t_end, prob.dt)
    tm = np.asarray(ev["times_" + tr])
    return tm, (tm - (T0 + np.round((tm - T0) / P) * P)) * 24.0


def plot_search(a, cfg, tr, d, sig, P, T0, ok, screened, S_list, pert):
    """One summary figure (perturber_search.png): (a) the ranking of all candidates, (b) the mass of the perturber
    with the prior range, (c) the orientation grid of the best candidate, (d) the O-C data with the models of the
    three best candidates, extended two years beyond the data."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    unit = pert["mass_unit"]
    best = min(r["total"] for r in ok) if ok else 0.0
    failed = [r for r in screened if r.get("total") is None]
    fig = plt.figure(figsize=(13, 8.6))
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.05], hspace=0.38, wspace=0.32)
    ax1, ax2, ax3 = (fig.add_subplot(gs[0, i]) for i in range(3))
    ax4 = fig.add_subplot(gs[1, :])

    from matplotlib.ticker import FuncFormatter, LogLocator
    plain = FuncFormatter(lambda v, _: f"{v:g}")

    def style(r):
        refined = r.get("stage") in ("refined", "geometry")
        col = RES_COLORS.get(r["resonance"], "0.4")
        return dict(marker="o" if r["side"] == "inner" else "s", ms=9 if refined else 7, color=col,
                    mfc=col if refined else "white", mec=col, mew=1.5, ls="none")

    def point(ax, x, y, r):
        ax.plot(x, y, **style(r))
        if "e at bound" in (r.get("flag") or ""):        # suspect solution: a small black cross in the marker
            ax.plot(x, y, marker="x", ms=4, mew=1.2, color="k", ls="none")

    def logx(ax):
        ax.set_xscale("log")
        ax.xaxis.set_major_locator(LogLocator(subs=(1, 2, 5)))
        ax.xaxis.set_major_formatter(plain)
        ax.xaxis.set_minor_formatter(FuncFormatter(lambda v, _: ""))

    # (a) ranking
    for r in ok:
        point(ax1, r["P_pert"], r["total"] - best + 1.0, r)
    for i, r in enumerate(ok[:3]):
        ax1.annotate(f"{i + 1}", (r["P_pert"], r["total"] - best + 1.0), xytext=(4, 4),
                     textcoords="offset points", fontsize=9, fontweight="bold")
    top = max([r["total"] - best + 1.0 for r in ok] + [10.0])
    for r in failed:
        ax1.plot(r["P"], top * 3, marker="x", color=RES_COLORS.get(r["resonance"], "0.4"), ls="none", ms=7)
    if failed:
        ax1.text(0.02, 0.97, "x: no valid solution", transform=ax1.transAxes, fontsize=8, va="top")
    ax1.axhline(5.0, color="0.5", ls=":", lw=1)
    ax1.text(0.98, 5.0, "difference 4 ", transform=ax1.get_yaxis_transform(), ha="right", va="bottom",
             fontsize=8, color="0.4")
    ax1.axvline(P, color="0.7", lw=1)
    logx(ax1); ax1.set_yscale("log")
    ax1.set_xlabel(f"period of {a.perturber} [d]"); ax1.set_ylabel("prefit total - best + 1")
    ax1.set_title("(a) ranking (lower = better; numbers: rank)", loc="left", fontsize=10)

    # (b) mass of the perturber, with the prior range
    for r in ok:
        point(ax2, r["P_pert"], r["solution"][a.perturber]["mass"], r)
    mb = pert.get("mass_bounds")
    if mb:
        for v in mb:
            ax2.axhline(float(v), color="k", ls="--", lw=1)
        ax2.text(0.02, 0.93, f"dashed: prior range {mb[0]:g}-{mb[1]:g} {unit}", transform=ax2.transAxes,
                 fontsize=8, ha="left", va="top")
    ax2.axvline(P, color="0.7", lw=1)
    logx(ax2); ax2.set_yscale("log"); ax2.yaxis.set_major_formatter(plain)
    ax2.set_xlabel(f"period of {a.perturber} [d]"); ax2.set_ylabel(f"mass of {a.perturber} [{unit}]")
    ax2.set_title("(b) mass of the perturber", loc="left", fontsize=10)

    # (c) orientation grid of the best candidate (if the geometry search ran)
    grid = None
    if ok and ok[0].get("stage") == "geometry":
        gpath = os.path.join(os.path.dirname(ok[0]["outdir"]), "grid.json")
        if os.path.exists(gpath):
            grid = json.load(open(gpath))["grid"]
    if grid:
        ims = sorted({g["grid_point"][0] for g in grid}); pss = sorted({g["grid_point"][1] for g in grid})
        Z = np.full((len(ims), len(pss)), np.nan)
        for g in grid:
            if g.get("total") is not None:
                Z[ims.index(g["grid_point"][0]), pss.index(g["grid_point"][1])] = g["total"]
        dp = (pss[1] - pss[0]) if len(pss) > 1 else 45.0
        di = (ims[1] - ims[0]) if len(ims) > 1 else 3.0
        im = ax3.imshow(np.log10(Z - np.nanmin(Z) + 1.0), origin="lower", aspect="auto", cmap="viridis_r",
                        extent=[pss[0] - dp / 2, pss[-1] + dp / 2, ims[0] - di / 2, ims[-1] + di / 2])
        fig.colorbar(im, ax=ax3, label="log10(total - min + 1)")
        geo = ok[0].get("geometry") or {}
        if geo:
            psi = (geo.get("psi") - pss[0] + dp / 2) % 360.0 + pss[0] - dp / 2     # into the plotted range
            ax3.plot(psi, geo.get("i_mut"), marker="*", ms=15, color="w", mec="k")
        ax3.set_xlabel("tilt direction psi [deg]"); ax3.set_ylabel("mutual inclination [deg]")
        ax3.set_title(f"(c) orientation grid, {ok[0]['resonance']} {ok[0]['side']}  (*: best fit; "
                      "white: no solution)", loc="left", fontsize=10)
    else:
        ax3.axis("off")
        ax3.text(0.0, 0.5, "(c) orientation grid: only with\n'Thorough' (geometry search)", fontsize=10)

    # (d) O-C with the models of the three best candidates, two years beyond the data
    t, ep = d["t"], d["epoch"].astype(float)
    oc = (t - (T0 + np.round((t - T0) / P) * P)) * 24.0
    t_end = float(t.max()) + 730.0
    shown, seen = 0, set()
    for i, r in enumerate(ok):
        key = (r["resonance"], r["side"], r["sign"])
        if key in seen or shown >= 3:
            continue
        seen.add(key)
        try:
            tm, moc = _model_oc(r, P, T0, t_end)
        except Exception:
            continue
        col = RES_COLORS.get(r["resonance"], "0.4")
        m = r["solution"][a.perturber]["mass"]
        ax4.plot(tm, moc, "-", color=col, lw=2.2 - 0.5 * shown, alpha=0.9,
                 label=f"{i + 1}. {r['resonance']} {r['side']}: P' = {r['P_pert']:.3f} d, {m:.3g} {unit}, "
                       f"total {r['total']:.1f}")
        shown += 1
    ax4.errorbar(t, oc, yerr=sig * 24.0, fmt="o", color="k", ms=4, zorder=5, label=f"observed ({len(t)})")
    ax4.axvspan(t.max(), t_end, color="0.92", zorder=0)
    ax4.text(t.max() + 10, ax4.get_ylim()[1], "prediction", va="top", fontsize=9, color="0.4")
    ax4.axhline(0, color="0.6", ls=":", lw=1)
    ax4.set_xlabel("BTJD [d]" if t.max() < 1e5 else "BJD [d]")
    ax4.set_ylabel(f"O-C of {tr} [h]")
    ax4.set_title(f"(d) O-C of {tr} against the linear ephemeris (P = {P:.6f} d); super-period S = "
                  + ", ".join(f"{S:.0f} d" for S in S_list), loc="left", fontsize=10)
    ax4.legend(fontsize=8, loc="best")

    hand = [Line2D([], [], marker="o", ls="none", color="0.3", mfc="0.3", label="inner"),
            Line2D([], [], marker="s", ls="none", color="0.3", mfc="0.3", label="outer"),
            Line2D([], [], marker="o", ls="none", color="0.3", mfc="white", label="screening only"),
            Line2D([], [], marker="o", ls="none", color="0.3", mfc="0.3", label="refined / geometry"),
            Line2D([], [], marker="x", ls="none", color="k", ms=5, label="e at bound (suspect)")]
    hand += [Line2D([], [], marker="s", ls="none", color=c, label=k) for k, c in RES_COLORS.items()
             if k in {r["resonance"] for r in screened}]
    fig.legend(handles=hand, loc="upper center", ncol=len(hand), fontsize=8, frameon=False,
               bbox_to_anchor=(0.5, 0.995))
    fig.suptitle(f"Perturber search for {a.perturber} ({cfg.get('name', '')})", y=1.03, fontsize=12)
    fig.savefig(os.path.join(a.outdir, "perturber_search.png"), dpi=110, bbox_inches="tight")
    plt.close(fig)


def P2_period(p):
    return float(p["P"])


if __name__ == "__main__":
    main()
