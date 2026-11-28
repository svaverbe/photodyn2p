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
  3. runs the photodyn prefit (global search + polishing) once per candidate, with the period of the
     perturber restricted to that window, and ranks the candidates by their prefit total;
  4. writes perturber_search.md / .json and the start file of the best candidate (best_start.json).

The configuration must contain the transiting planet(s) and one non-transiting planet: the perturber. Its
period in the configuration is ignored. Choose its cos i (start) large enough that it does not transit for
any candidate (cos i > R*/a for the shortest candidate period), its mass bounds wide, and give RVs if
available: they break the degeneracy between the mass and the eccentricity of the perturber.

Usage:
  python perturber_search.py config.json --perturber c [--transiting b] [--resonances 2:1 3:2 4:3 5:4 3:1]
                             [--sides outer inner] [--screen-popsize 10 --screen-maxiter 60] [--nproc 4]
"""
import argparse
import copy
import json
import os
import subprocess
import sys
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


def run_candidate(cfg_path, cfg, pert, cand, k, outroot, a, stage="screen", nproc=None):
    c = copy.deepcopy(cfg)
    for p in c["planets"]:
        if p["name"] == pert:
            p["P"] = cand["P"]
            p["P_bounds"] = cand["window"]
    if stage == "screen":
        pop, mi, top, pol = a.screen_popsize, a.screen_maxiter, a.screen_top, a.screen_polish
    else:
        pop, mi, top, pol = a.refine_popsize, a.refine_maxiter, a.refine_top, a.refine_polish
    c["search"] = dict(c.get("search") or {}, enabled=True, popsize=pop, maxiter=mi, seed=a.seed, top=top,
                       polish_nfev=pol, checkpoint="prefit_checkpoint.npz")
    tag = "cand" if stage == "screen" else "refine"
    od = os.path.join(outroot, f"{tag}{k:02d}_{cand['resonance'].replace(':', '-')}_{cand['side']}_{cand['sign']}")
    os.makedirs(od, exist_ok=True)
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
    r = subprocess.run([sys.executable, os.path.join(HERE, "photodyn2p.py"), cp, "--prefit-only",
                        "--nproc", str(nproc or a.nproc)], capture_output=True, text=True)
    res = dict(cand, outdir=od, seconds=round(time.time() - t0, 1), total=None)
    try:
        pr = json.load(open(os.path.join(od, "prefit_results.json")))
        best = (pr.get("results") or pr)[0]
        res.update(total=float(best["total"]), solution={t: best.get(t) for t in [p["name"] for p in c["planets"]]},
                   P_pert=float(best["x"]["P_" + pert]))
    except Exception as e:                       # failed run: keep the log tail
        res["error"] = f"{e}; " + r.stdout[-400:] + r.stderr[-400:]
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
    ap.add_argument("--refine", type=int, default=0, help="full prefit for the K best candidates (in parallel)")
    ap.add_argument("--refine-only", action="store_true", help="skip the screening; use perturber_search.json")
    ap.add_argument("--refine-popsize", type=int, default=15)
    ap.add_argument("--refine-maxiter", type=int, default=250)
    ap.add_argument("--refine-top", type=int, default=4)
    ap.add_argument("--refine-polish", type=int, default=200)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--nproc", type=int, default=4)
    ap.add_argument("--outdir", default="perturber_search")
    a = ap.parse_args()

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
    else:
        print("\nprefit per candidate:")
    for k, c in enumerate(cands):
        r = run_candidate(a.config, cfg, a.perturber, c, k, a.outdir, a)
        results.append(r)
        if r["total"] is None:
            print(f"  {k:2d}  P' = {c['P']:8.4f}  FAILED ({r.get('error', '')[:120]})")
        else:
            m = r["solution"][a.perturber]
            print(f"  {k:2d}  {c['resonance']:>4s} {c['side']:5s} {c['sign']:6s}  P' = {r['P_pert']:8.4f}  total "
                  f"{r['total']:10.1f}  m = {m['mass']:.3g} {pl[a.perturber]['mass_unit']}  e = {m['e']:.3f}  "
                  f"({r['seconds']:.0f} s)", flush=True)

    ecc_cut = float(cfg["planets"][[p["name"] for p in cfg["planets"]].index(a.perturber)]["ecc_search"][1])

    def flag(r):
        """Solutions with an eccentricity near the edge of the search box are suspect (mass-eccentricity
        degeneracy: the fit compensates a wrong period with an extreme orbit)."""
        es = [v["e"] for v in r["solution"].values() if isinstance(v, dict) and "e" in v]
        return "e at bound" if es and max(es) > 0.85 * ecc_cut else ""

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
    for r in ok:
        r["flag"] = flag(r)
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
                  "orbit. Compare refined candidates (stage 'refined') only with each other: a screening total is "
                  "an upper limit."]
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


def P2_period(p):
    return float(p["P"])


if __name__ == "__main__":
    main()
