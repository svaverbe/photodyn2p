#!/usr/bin/env python3
"""
Synthetic N-planet test systems for photodyn (version 2): data generated with the physics of the core itself.

example_3p_2tr1nt:  planets b and c transit (near 2:1), planet d does not transit (outside c, near 2:1 with c);
                    mid-times of b and c + RVs (mode ttv). Tests scenario 3: transiting planets with TTVs plus a
                    non-transiting perturber.
example_2p_hidden:  planet b transits (P = 3.5 d); planet c does not transit (P = 5.31 d, near 3:2 outside b).
                    Mid-times of b + RVs. Its configuration gives NO period for c: test of perturber_search.py
                    (scenario 1).

Usage: python make_nplanet_example.py [--outdir examples_nplanet] [--seed 7]
"""
import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import photodyn2p as P2  # noqa: E402

T_START, T_END = 999.0, 1900.0
MSUN_ME, MSUN_MJ = 332946.0, 1047.57

TRUTH = dict(
    mstar=1.0, rstar=1.0,
    planets=[
        dict(name="b", transiting=True, P=5.000, T0=1001.30, m=12.0, unit="Mearth", ecosw=0.02, esinw=-0.03,
             b=0.25, rp=0.030, dOm=0.0),
        dict(name="c", transiting=True, P=10.150, T0=1004.80, m=25.0, unit="Mearth", ecosw=0.01, esinw=0.02,
             b=0.35, rp=0.045, dOm=1.5),
        dict(name="d", transiting=False, P=20.700, T0=1012.40, m=0.35, unit="Mjup", ecosw=0.015, esinw=0.0,
             b=2.6, rp=0.0, dOm=-4.0),
    ])


TRUTH_HIDDEN = dict(
    mstar=1.0, rstar=1.0,
    planets=[
        dict(name="b", transiting=True, P=3.500, T0=1000.70, m=8.0, unit="Mearth", ecosw=0.01, esinw=0.015,
             b=0.30, rp=0.028, dOm=0.0),
        dict(name="c", transiting=False, P=5.310, T0=1003.10, m=0.12, unit="Mjup", ecosw=0.02, esinw=-0.01,
             b=2.4, rp=0.0, dOm=2.0),
    ])


def dyn_dict(truth):
    ms, rs = truth["mstar"], truth["rstar"]
    d = dict(mstar=ms, rstar=rs)
    for k, p in enumerate(truth["planets"]):
        t = p["name"]
        m = p["m"] / (MSUN_ME if p["unit"] == "Mearth" else MSUN_MJ)
        e = float(np.hypot(p["ecosw"], p["esinw"]))
        w = float(np.degrees(np.arctan2(p["esinw"], p["ecosw"])))
        aR = P2.a_over_rstar(p["P"], ms, m, rs)
        d.update({f"mp_{t}": m, f"P_{t}": p["P"], f"T0_{t}": p["T0"], f"e_{t}": e, f"w_{t}": w, f"aR_{t}": aR,
                  f"i_{t}": P2.inc_from_b(p["b"], aR, e, w), f"dOm_{t}": p["dOm"]})
    return d


def truth_start(truth, d):
    tags = [p["name"] for p in truth["planets"]]
    st = dict(t_start=T_START, source="synthetic truth", mstar=truth["mstar"], rstar=truth["rstar"])
    for p in truth["planets"]:
        t = p["name"]
        st.update({f"log_q_{t}": float(np.log10(d["mp_" + t] / truth["mstar"])), f"P_{t}": p["P"], f"T0_{t}": p["T0"],
                   f"ecosw_{t}": p["ecosw"], f"esinw_{t}": p["esinw"]})
        if p["transiting"]:
            st[f"b_{t}"], st[f"rp_{t}"] = p["b"], p["rp"]
        else:
            st[f"cosi_{t}"] = float(np.cos(np.radians(d["i_" + t])))
        if t != tags[0]:
            st[P2.dom_name(tags, t)] = p["dOm"]
    return st


def make_hidden(outdir, rng):
    """Scenario 1: one transiting planet, one hidden perturber whose period must be found."""
    ex = os.path.join(outdir, "example_2p_hidden")
    os.makedirs(ex, exist_ok=True)
    tags = [p["name"] for p in TRUTH_HIDDEN["planets"]]
    d = dyn_dict(TRUTH_HIDDEN)
    rv_t = np.sort(1500.0 + rng.uniform(0, 70, 30))
    ev = P2.run_ttvfast(d, tags, T_START, T_END, 0.02, rv_times=rv_t)
    tt, ep = ev["times_b"], ev["epoch_b"]
    sel = np.sort(rng.choice(len(tt), 90, replace=False))
    s = 1.5 / 1440
    with open(os.path.join(ex, "midtimes_b.dat"), "w") as fh:
        fh.write("# synthetic mid-transit times of planet b (sigma 1.5 min)\n"
                 "# epoch  BTJD  sigma_stat[d]  sigma_sys[d]  facility\n")
        for n, ti in zip(ep[sel], tt[sel]):
            fh.write(f"{int(n):5d}  {ti + rng.normal(0, s):.6f}  {s:.6f}  0.000000  Ground\n")
    with open(os.path.join(ex, "rv.dat"), "w") as fh:
        fh.write("# time[BTJD]  rv[m/s]  err[m/s]  instrument\n")
        for ti, v in zip(rv_t, ev["rv"]):
            fh.write(f"{ti:.6f}  {v - 8.0 + rng.normal(0, 3.0):.3f}  3.000  SPEC\n")
    planets = [dict(name="b", transiting=True, P=3.5, P_range=0.003, midtimes="midtimes_b.dat", mass_unit="Mearth",
                    mass_bounds=[0.5, 100.0], rp=0.028, b=0.3),
               dict(name="c", transiting=False, P=1.0, mass_unit="Mjup", mass_bounds=[0.003, 3.0], cosi=0.25,
                    forbid_transit=True)]          # P of c unknown: set by perturber_search.py
    cfg = dict(name="Synthetic: transiting b + hidden perturber c (period to be found)", mode="ttv", outdir="output",
               t_start=T_START, t_end=T_END, dt=0.05, star=dict(mstar=[1.0, 0.05], rstar=[1.0, 0.03]),
               planets=planets, midtimes=dict(floor_min=0.3, jitter="none"),
               rv=dict(file="rv.dat", gp=False, search_jitter=3.0), search=dict(enabled=False, phase_window=0.1),
               optimize=dict(maxiter_nuis=50, maxiter=400), mcmc=dict(enabled=False))
    json.dump(cfg, open(os.path.join(ex, "config.json"), "w"), indent=2)
    json.dump(truth_start(TRUTH_HIDDEN, d), open(os.path.join(ex, "truth_start.json"), "w"), indent=2)
    e = P2.mean_ephemeris(tt, ep)
    tr = dict(TRUTH_HIDDEN, b_TTV_halfamp_min=e["oc_halfamp_min"], b_P_mean=e["P"],
              super_period_expected=1.0 / abs(3 / 5.310 - 2 / e["P"]))
    json.dump(tr, open(os.path.join(ex, "truth.json"), "w"), indent=2)
    print(f"-> {ex}: transits b {len(tt)}, c {len(ev['times_c'])} (must be 0); TTV half-amplitude b "
          f"{e['oc_halfamp_min']:.1f} min; expected super-period {tr['super_period_expected']:.1f} d")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", default="examples_nplanet")
    ap.add_argument("--seed", type=int, default=7)
    a = ap.parse_args()
    make_hidden(a.outdir, np.random.default_rng(a.seed + 1))
    rng = np.random.default_rng(a.seed)
    ex = os.path.join(a.outdir, "example_3p_2tr1nt")
    os.makedirs(ex, exist_ok=True)
    tags = [p["name"] for p in TRUTH["planets"]]
    d = dyn_dict(TRUTH)
    rv_t = np.sort(1400.0 + rng.uniform(0, 90, 40))
    ev = P2.run_ttvfast(d, tags, T_START, T_END, 0.02, rv_times=rv_t)
    sig = {"b": 3.0, "c": 2.0}
    for t in ("b", "c"):
        tt, ep = ev["times_" + t], ev["epoch_" + t]
        sel = np.sort(rng.choice(len(tt), min(60, len(tt)), replace=False))
        s = sig[t] / 1440
        with open(os.path.join(ex, f"midtimes_{t}.dat"), "w") as fh:
            fh.write(f"# synthetic mid-transit times of planet {t} (sigma {sig[t]} min)\n"
                     "# epoch  BTJD  sigma_stat[d]  sigma_sys[d]  facility\n")
            for n, ti in zip(ep[sel], tt[sel]):
                fh.write(f"{int(n):5d}  {ti + rng.normal(0, s):.6f}  {s:.6f}  0.000000  Ground\n")
    with open(os.path.join(ex, "rv.dat"), "w") as fh:
        fh.write("# time[BTJD]  rv[m/s]  err[m/s]  instrument\n")
        for ti, v in zip(rv_t, ev["rv"]):
            fh.write(f"{ti:.6f}  {v + 15.0 + rng.normal(0, 3.0):.3f}  3.000  SPEC\n")
    planets = []
    for p in TRUTH["planets"]:
        pc = dict(name=p["name"], transiting=p["transiting"], P=p["P"], P_range=0.01,
                  midtimes=f"midtimes_{p['name']}.dat" if p["transiting"] else None, mass_unit=p["unit"],
                  mass_bounds=[1.0, 100.0] if p["unit"] == "Mearth" else [0.03, 3.0], rp=p["rp"] or 0.02, b=0.3)
        if not p["transiting"]:
            pc.update(cosi=0.1, forbid_transit=True)
        planets.append(pc)
    cfg = dict(name="Synthetic 3-planet system (b, c transiting; d non-transiting)", mode="ttv", outdir="output",
               t_start=T_START, t_end=T_END, dt=0.08, star=dict(mstar=[1.0, 0.05], rstar=[1.0, 0.03]),
               planets=planets, dOm_bounds=[-30.0, 30.0], midtimes=dict(floor_min=0.5, jitter="none"),
               rv=dict(file="rv.dat", gp=False, search_jitter=3.0), search=dict(enabled=False),
               optimize=dict(maxiter_nuis=50, maxiter=400), mcmc=dict(enabled=False))
    json.dump(cfg, open(os.path.join(ex, "config.json"), "w"), indent=2)
    json.dump(truth_start(TRUTH, d), open(os.path.join(ex, "truth_start.json"), "w"), indent=2)
    # truth in readable form
    tr = dict(TRUTH)
    for t in tags:
        e = P2.mean_ephemeris(ev["times_" + t], ev["epoch_" + t]) if len(ev["times_" + t]) else None
        if e:
            tr[t + "_TTV_halfamp_min"] = e["oc_halfamp_min"]
            tr[t + "_P_mean"] = e["P"]
    json.dump(tr, open(os.path.join(ex, "truth.json"), "w"), indent=2)
    print(f"-> {ex}: transits b {len(ev['times_b'])}, c {len(ev['times_c'])}, d {len(ev['times_d'])} (d must be 0)")
    for t in ("b", "c"):
        print(f"   TTV half-amplitude {t}: {tr[t + '_TTV_halfamp_min']:.1f} min")


if __name__ == "__main__":
    main()
