#!/usr/bin/env python
"""Long-term dynamics of a photodyn2p solution: stability, chaos (MEGNO) and resonant angles.

Usage:
    python photodyn_dynamics.py OUTPUT_FOLDER [--years 1e4] [--samples 0] [--nproc 1]

OUTPUT_FOLDER is a folder written by photodyn2p (output_ttv, output_ttv_mcmc, output_photodyn, ...);
it must contain config_used.json and start.json (and chain.npy for --samples).

What it does
  1. It sets up the planetary system of start.json (the best fit) with the same osculating Jacobi
     elements at t_start as photodyn2p (and TTVFast) and checks that the transit times of the new
     integration agree with those of TTVFast over the span of the data.
  2. It integrates the system for --years years with the symplectic WHFast integrator of REBOUND
     (step P_min/40) together with the variational equations, which give the MEGNO chaos indicator
     <Y> and the Lyapunov time:
        <Y> -> 2       quasi-periodic (regular) motion
        <Y> grows      chaotic motion; 1/lambda is then the Lyapunov time
     The orbits are unstable when a planet escapes, two planets come closer than one mutual Hill
     radius or a semi-major axis changes by more than 10 %.
  3. For every pair of neighbouring planets close to a mean-motion resonance j:k (outer period / inner
     period near j/k, order j-k = 1 to 3) it computes the resonant angles
        phi_in  = j lambda_out - k lambda_in - (j-k) varpi_in
        phi_out = j lambda_out - k lambda_in - (j-k) varpi_out
     and for every pair the secular angle Delta varpi = varpi_in - varpi_out, in the invariable plane.
     An angle librates when it stays within an arc smaller than 360 degrees (centre and half-width
     = amplitude are given) and circulates when it takes every value.
  4. With --samples N it repeats 2 and 3 for N random samples of the MCMC posterior (chain.npy) and
     gives the fraction that is stable, regular and librating.

Output in OUTPUT_FOLDER/dynamics/: dynamics_summary.txt, dynamics.json, dynamics.png and, with
--samples, dynamics_samples.csv.

Requires: pip install rebound
"""
import argparse
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import photodyn2p as pd  # noqa: E402

G_TTVFAST = 0.000295994511      # AU^3 / (Msun day^2), the value used inside TTVFast
YEAR = 365.25
DEG = 180.0 / math.pi


# ---------------------------------------------------------------------------------------------------
# Setting up
# ---------------------------------------------------------------------------------------------------
def load_problem(outdir):
    cu = os.path.join(outdir, "config_used.json")
    if not os.path.isfile(cu):
        sys.exit(f"{cu} not found: give a folder written by photodyn2p")
    cfg_user = json.load(open(cu))
    # photodyn2p wrote this folder to <base>/<outdir>; the data paths are relative to <base>
    rel = cfg_user.get("outdir") or ""
    base = outdir
    if rel and not os.path.isabs(rel):
        tail = os.path.normpath(rel)
        if os.path.normpath(outdir).endswith(tail):
            base = os.path.normpath(outdir)[: -len(tail)].rstrip(os.sep) or os.sep
    tmp = os.path.join(base, ".photodyn_dynamics_config.json")
    with open(tmp, "w") as fh:
        json.dump(cfg_user, fh)
    try:
        cfg = pd.load_config(tmp)
    finally:
        os.remove(tmp)
    cfg["mcmc"]["enabled"] = False
    prob = pd.Problem(cfg)
    return cfg, prob


def start_vector(prob, cfg, outdir):
    st = os.path.join(outdir, "start.json")
    if not os.path.isfile(st):
        sys.exit(f"{st} not found")
    return pd.apply_start(prob, prob.x0.copy(), st, cfg, quiet=True)


def _cartesian(gm, P, e, inc, node, argp, M):
    """Orbital elements -> position and velocity, exactly as TTVFast does it (kepcart2.c)."""
    a = (gm * (P / (2 * math.pi)) ** 2) ** (1 / 3)
    E = M
    for _ in range(200):
        E1 = M + e * math.sin(E)
        if abs(E1 - E) < 1e-15:
            break
        E = E1
    n, f, den = 2 * math.pi / P, math.sqrt(1 - e * e), 1 - e * math.cos(E)
    r = np.array([a * (math.cos(E) - e), f * a * math.sin(E), 0.0])
    v = np.array([-a * n * math.sin(E) / den, f * a * n * math.cos(E) / den, 0.0])

    def rz(t):
        c, s_ = math.cos(t), math.sin(t)
        return np.array([[c, -s_, 0], [s_, c, 0], [0, 0, 1]])

    def rx(t):
        c, s_ = math.cos(t), math.sin(t)
        return np.array([[1, 0, 0], [0, c, -s_], [0, s_, c]])
    R = rz(node) @ rx(inc) @ rz(argp)
    return R @ r, R @ v


def build_sim(prob, x, integrator="whfast", dt_frac=1 / 40.0):
    """REBOUND simulation of the system at t_start, set up exactly like TTVFast with input_flag 0:
    Jacobi elements with GM_k = G M* eta_k / eta_(k-1) (eta_k = M* + the masses up to planet k),
    then TTVFast's Jacobi -> heliocentric transformation. (REBOUND's own Jacobi elements use
    G eta_k; for Kepler-88 that difference alone shifts the transit times by more than 10 minutes.)"""
    import rebound
    _, d, _ = prob.derive(x)
    G = G_TTVFAST
    GMs = G * d["mstar"]
    geta = GMs
    jac, gms = [], []
    for tag in prob.tags:
        gm = G * d["mp_" + tag]
        geta0, geta = geta, geta + gm
        M0 = pd.mean_anomaly_at_start(d["T0_" + tag], d["P_" + tag], prob.t_start, d["e_" + tag], d["w_" + tag])
        jac.append(_cartesian(GMs * geta / geta0, d["P_" + tag], d["e_" + tag], math.radians(d["i_" + tag]),
                              math.radians(d["dOm_" + tag]), math.radians(d["w_" + tag]), math.radians(M0)))
        gms.append(gm)
    sr, sv, getac = np.zeros(3), np.zeros(3), GMs
    sim = rebound.Simulation()
    sim.G = G
    sim.add(m=d["mstar"])
    for (r, v), gm, tag in zip(jac, gms, prob.tags):
        rh, vh = r + sr, v + sv
        sim.add(m=d["mp_" + tag], x=rh[0], y=rh[1], z=rh[2], vx=vh[0], vy=vh[1], vz=vh[2])
        getac += gm
        sr, sv = sr + gm / getac * r, sv + gm / getac * v
    sim.move_to_com()
    sim.t = prob.t_start
    sim.integrator = integrator
    sim.dt = dt_frac * min(d["P_" + t] for t in prob.tags)
    return sim, d


# ---------------------------------------------------------------------------------------------------
# Check against TTVFast
# ---------------------------------------------------------------------------------------------------
def rebound_transits(sim, tag_index, t_end, rstar_au, step):
    """Mid-transit times (observer along +z, as in photodyn2p) by a sign change of the
    sky-plane radial velocity, refined with a few Newton steps."""
    times = []
    s = sim.copy()
    s.integrator = "ias15"
    p, st = s.particles[tag_index], s.particles[0]

    def g(sim_):
        pp, ss = sim_.particles[tag_index], sim_.particles[0]
        dx, dy = pp.x - ss.x, pp.y - ss.y
        return dx * (pp.vx - ss.vx) + dy * (pp.vy - ss.vy), pp.z - ss.z, math.hypot(dx, dy)

    g0, _, _ = g(s)
    while s.t < t_end:
        t0 = s.t
        s.integrate(t0 + step, exact_finish_time=1)
        g1, z1, _ = g(s)
        if g0 < 0 <= g1 and z1 > 0:
            # bisection on [t0, t0 + step] with a copy
            lo, hi = t0, s.t
            c = s.copy()
            for _ in range(40):
                mid = 0.5 * (lo + hi)
                c.integrate(mid, exact_finish_time=1)
                gm, _, _ = g(c)
                if gm < 0:
                    lo = mid
                else:
                    hi = mid
                if hi - lo < 1e-7:
                    break
            _, zc, rsky = g(c)
            if rsky < 1.5 * rstar_au:
                times.append(0.5 * (lo + hi))
        g0 = g1
    del p, st
    return np.array(times)


def check_against_ttvfast(prob, x):
    _, d, _ = prob.derive(x)
    ev = prob.events(x, d, rv=False)
    sim, _ = build_sim(prob, x, integrator="ias15")
    rs_au = d["rstar"] * pd.RSUN_AU
    out = {}
    for k, tag in enumerate(prob.tags):
        if not prob.pl[tag]["transiting"]:
            continue
        tt = np.asarray(ev["times_" + tag])
        if len(tt) == 0:
            continue
        span_end = min(prob.t_end, tt.max() + 1.0)
        rb = rebound_transits(sim, k + 1, span_end, rs_au, d["P_" + tag] / 200.0)
        if len(rb) == 0:
            out[tag] = dict(n=0, max_diff_min=float("nan"))
            continue
        idx = np.searchsorted(rb, tt).clip(1, len(rb) - 1)
        near = np.where(np.abs(rb[idx] - tt) < np.abs(rb[idx - 1] - tt), rb[idx], rb[idx - 1])
        diff = (near - tt) * 1440.0
        out[tag] = dict(n=int(len(tt)), max_diff_min=float(np.max(np.abs(diff))),
                        rms_diff_min=float(np.sqrt(np.mean(diff ** 2))))
    return out


# ---------------------------------------------------------------------------------------------------
# Resonances and angles
# ---------------------------------------------------------------------------------------------------
def nearest_resonance(ratio, max_order=3, max_k=7, tol=0.05):
    best = None
    for k in range(1, max_k + 1):
        for q in range(1, max_order + 1):
            j = k + q
            if math.gcd(j, k) != 1:
                continue
            dev = ratio / (j / k) - 1.0
            if abs(dev) < tol and (best is None or abs(dev) < abs(best[2])):
                best = (j, k, dev)
    return best


def angle_state(a_deg):
    """Libration or circulation of an angle series (degrees): largest empty arc on the circle.
    An angle that drifts monotonically through less than a full turn during the integration is
    'undetermined' (its cycle is longer than the integration)."""
    a = np.asarray(a_deg, float)
    a = a[np.isfinite(a)]
    if len(a) < 3:
        return dict(state="undetermined")
    u = np.degrees(np.unwrap(np.radians(a)))
    if np.ptp(u) >= 360.0:
        return dict(state="circulates")
    w = max(3, len(u) // 100)
    sm = np.convolve(u, np.ones(w) / w, mode="valid")
    crossings = int(np.count_nonzero(np.diff(np.sign(sm - np.mean(sm))) != 0))
    if crossings < 3:                                  # fewer than about 1.5 oscillations: a slow drift
        return dict(state="undetermined (no full cycle within the integration)")
    v = np.sort(np.mod(a, 360.0))
    gaps = np.diff(np.concatenate([v, [v[0] + 360.0]]))
    i = int(np.argmax(gaps))
    gap = float(gaps[i])
    if gap < 20.0:
        return dict(state="circulates")
    start = v[(i + 1) % len(v)]                       # the occupied arc starts after the gap
    width = 360.0 - gap
    centre = (start + width / 2.0) % 360.0
    if centre > 180:
        centre -= 360.0
    return dict(state="librates", centre_deg=float(centre), amplitude_deg=float(width / 2.0))


def angle_windows(a_deg, n=10):
    """Fraction of n consecutive windows in which the angle librates (intermittent behaviour)."""
    parts = np.array_split(np.asarray(a_deg), n)
    return float(np.mean([angle_state(p)["state"] == "librates" for p in parts if len(p) > 3]))


def pairs_and_angles(prob, d):
    tags = prob.tags
    order = sorted(tags, key=lambda t: d["P_" + t])
    pairs = []
    for t1, t2 in zip(order[:-1], order[1:]):
        r = d["P_" + t2] / d["P_" + t1]
        res = nearest_resonance(r)
        pairs.append(dict(inner=t1, outer=t2, ratio=r, res=res))
    return order, pairs


# ---------------------------------------------------------------------------------------------------
# Long integration
# ---------------------------------------------------------------------------------------------------
def integrate(prob, x, years, n_out=20000, with_megno=True, dense_years=None):
    import rebound
    sim, d = build_sim(prob, x, integrator="whfast")
    order, pairs = pairs_and_angles(prob, d)
    index = {t: k + 1 for k, t in enumerate(prob.tags)}
    # dynamics do not depend on the orientation: work in the invariable plane
    sim.rotate(rebound.Rotation.to_new_axes(newz=sim.angular_momentum()))
    if with_megno:
        sim.init_megno()
    a_out = max(o.a for o in sim.orbits())
    sim.exit_max_distance = 20.0 * a_out
    t0 = sim.t
    T = years * YEAR
    times = t0 + np.linspace(0.0, T, n_out + 1)[1:]
    if dense_years:                                    # a densely sampled first stretch, for the figure
        td = t0 + np.linspace(0.0, dense_years * YEAR, 4001)[1:]
        times = np.unique(np.concatenate([td, times]))
    n = len(times)
    keys = ["t", "megno"] + [f"{q}_{t}" for t in prob.tags for q in ("a", "e", "inc", "l", "pomega")]
    rec = {k: np.full(n, np.nan) for k in keys}
    status, reason = "stable", ""
    o0 = sim.orbits()
    a0 = {t: o0[index[t] - 1].a for t in prob.tags}
    hill = []
    for t1, t2 in zip(order[:-1], order[1:]):
        m1, m2 = d["mp_" + t1], d["mp_" + t2]
        rh = 0.5 * (a0[t1] + a0[t2]) * ((m1 + m2) / (3 * d["mstar"])) ** (1 / 3)
        hill.append((t1, t2, rh))
    tic = time.time()
    k_done = 0
    for k, t in enumerate(times):
        try:
            sim.integrate(t, exact_finish_time=0)
        except rebound.Escape:
            status, reason = "unstable", f"a planet escaped near t = {(sim.t - t0) / YEAR:.0f} yr"
            break
        orbs = sim.orbits()
        rec["t"][k] = (sim.t - t0) / YEAR
        rec["megno"][k] = sim.megno() if with_megno else np.nan
        for t_ in prob.tags:
            o = orbs[index[t_] - 1]
            rec["a_" + t_][k], rec["e_" + t_][k] = o.a, o.e
            rec["inc_" + t_][k], rec["l_" + t_][k], rec["pomega_" + t_][k] = o.inc, o.l, o.pomega
        k_done = k + 1
        bad = [t_ for t_ in prob.tags if not (0 < rec["a_" + t_][k] < 1e9)
               or abs(rec["a_" + t_][k] / a0[t_] - 1) > 0.1 or rec["e_" + t_][k] >= 0.99]
        if bad:
            status, reason = "unstable", (f"orbit of {', '.join(bad)} changed strongly (a by > 10 % or e > 0.99) "
                                          f"near t = {rec['t'][k]:.0f} yr")
            break
        for t1, t2, rh in hill:
            p1, p2 = sim.particles[index[t1]], sim.particles[index[t2]]
            if (p1 ** p2) < rh:                         # rebound: distance between particles
                status, reason = "unstable", f"close encounter {t1}-{t2} near t = {rec['t'][k]:.0f} yr"
                break
        if status != "stable":
            break
    for kk in rec:
        rec[kk] = rec[kk][:k_done]
    out = dict(status=status, reason=reason, years=float(rec["t"][-1]) if k_done else 0.0,
               cpu_s=time.time() - tic)
    if with_megno and k_done:
        out["megno"] = float(rec["megno"][-1])
        lam = sim.lyapunov()                            # per day
        out["lyapunov_time_yr"] = float(1.0 / lam / YEAR) if lam > 0 else float("inf")
        y = out["megno"]
        out["regime"] = ("regular (quasi-periodic)" if y < 2.2 else
                         "weakly chaotic or not yet settled" if y < 4.0 else "chaotic")
    # angles
    ang = {}
    for pr in pairs:
        t1, t2 = pr["inner"], pr["outer"]
        dv = np.degrees(rec["pomega_" + t1] - rec["pomega_" + t2])
        ang[f"dvarpi_{t1}{t2}"] = dict(series=dv, label=f"Δϖ {t1}-{t2} = ϖ_{t1} - ϖ_{t2}")
        if pr["res"]:
            j, kk, _ = pr["res"]
            q = j - kk
            base = j * rec["l_" + t2] - kk * rec["l_" + t1]
            ang[f"phi_{t1}{t2}_{t1}"] = dict(series=np.degrees(base - q * rec["pomega_" + t1]),
                                             label=f"φ = {j}λ_{t2} - {kk}λ_{t1} - {q}ϖ_{t1}" if q > 1 else
                                             f"φ = {j}λ_{t2} - {kk}λ_{t1} - ϖ_{t1}")
            ang[f"phi_{t1}{t2}_{t2}"] = dict(series=np.degrees(base - q * rec["pomega_" + t2]),
                                             label=f"φ = {j}λ_{t2} - {kk}λ_{t1} - {q}ϖ_{t2}" if q > 1 else
                                             f"φ = {j}λ_{t2} - {kk}λ_{t1} - ϖ_{t2}")
    for name, a in ang.items():
        a.update(angle_state(a["series"]))
        a["libration_window_fraction"] = angle_windows(a["series"])
    out["angles"] = {k: {kk: vv for kk, vv in v.items() if kk != "series"} for k, v in ang.items()}
    out["pairs"] = [dict(inner=p["inner"], outer=p["outer"], period_ratio_osc=p["ratio"],
                         resonance=(f"{p['res'][0]}:{p['res'][1]}" if p["res"] else None),
                         offset=(p["res"][2] if p["res"] else None)) for p in pairs]
    out["ranges"] = {t: dict(a_min=float(np.nanmin(rec["a_" + t])), a_max=float(np.nanmax(rec["a_" + t])),
                             e_min=float(np.nanmin(rec["e_" + t])), e_max=float(np.nanmax(rec["e_" + t])),
                             inc_min_deg=float(np.nanmin(rec["inc_" + t]) * DEG),
                             inc_max_deg=float(np.nanmax(rec["inc_" + t]) * DEG)) for t in prob.tags} if k_done else {}
    return out, rec, ang


def _sample_worker(args):
    outdir, x, years = args
    prob = _WORKER["prob"]
    try:
        res, _, _ = integrate(prob, x, years, n_out=4000)
    except Exception as e:  # noqa: BLE001
        res = dict(status="failed", reason=str(e))
    return res


_WORKER = {}


def _init_worker(outdir):
    cfg, prob = load_problem(outdir)
    _WORKER.update(cfg=cfg, prob=prob)


# ---------------------------------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------------------------------
def plot(prob, rec, ang, res, path, title, rec_d=None, ang_d=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    na = len(ang)
    nrow = 3 + int(math.ceil(na / 2))
    fig = plt.figure(figsize=(8.3, 2.3 * nrow + 0.6), constrained_layout=True)
    gs = fig.add_gridspec(nrow, 2)
    t = rec["t"]
    ax = fig.add_subplot(gs[0, :])
    for tag in prob.tags:
        a = rec["a_" + tag]
        ax.plot(t, a / np.nanmean(a) - 1, lw=0.6, label=tag)
    ax.set_ylabel("a / <a> - 1")
    leg = ax.legend(fontsize=8, ncol=len(prob.tags))
    for h in leg.get_lines():
        h.set_linewidth(2.0)
    ax.set_title(title, fontsize=9)
    ax = fig.add_subplot(gs[1, :])
    for tag in prob.tags:
        ax.plot(t, rec["e_" + tag], lw=0.6, label=tag)
    ax.set_ylabel("e")
    ax = fig.add_subplot(gs[2, :])
    if np.any(np.isfinite(rec["megno"])):
        ax.plot(t, rec["megno"], lw=0.8, color="k")
        ax.axhline(2.0, color="0.5", ls="--", lw=0.8)
        ax.set_ylabel("MEGNO <Y>")
        ax.set_ylim(0, max(4.0, float(np.nanmax(rec["megno"])) * 1.05))
    ax.set_xlabel("time [yr]")
    dense = rec_d is not None and ang_d is not None and len(rec_d["t"]) > 3
    for k, (name, a) in enumerate(ang.items()):
        ax = fig.add_subplot(gs[3 + k // 2, k % 2])
        src, tt_ = (ang_d[name], rec_d["t"]) if dense and name in ang_d else (a, t)
        y = (np.asarray(src["series"]) + 180.0) % 360.0 - 180.0
        ax.plot(tt_, y, ".", ms=1.2, alpha=0.7)
        ax.set_ylim(-180, 180)
        ax.set_yticks([-180, -90, 0, 90, 180])
        st = a["state"] if a["state"] != "librates" else \
            f"librates around {a['centre_deg']:.0f}°, amplitude {a['amplitude_deg']:.0f}°"
        ax.set_title(f"{a['label']}\n{st} (over {res['years']:.0f} yr)", fontsize=8)
        ax.set_xlabel(f"time [yr]{' (first ' + format(rec_d['t'][-1], '.0f') + ' yr shown)' if dense else ''}",
                      fontsize=8)
        ax.tick_params(labelsize=7)
    fig.savefig(path, dpi=130)
    plt.close(fig)


def fmt(res, check, label):
    L = [f"Long-term dynamics: {label}", "=" * 70]
    if check:
        L.append("Check of the set-up against TTVFast (transit times over the data span):")
        for tag, c in check.items():
            L.append(f"  planet {tag}: {c['n']} transits, largest difference {c['max_diff_min']:.3f} min")
        L.append("")
    L.append(f"Integration: {res['years']:.0f} yr with WHFast ({res['cpu_s']:.0f} s CPU)")
    L.append(f"Stability: {res['status']}" + (f" ({res['reason']})" if res["reason"] else ""))
    if "megno" in res:
        lt = res["lyapunov_time_yr"]
        L.append(f"MEGNO <Y> = {res['megno']:.3f}  -> {res['regime']}"
                 + (f";  Lyapunov time {lt:.3g} yr" if math.isfinite(lt) else ""))
        L.append("  (<Y> = 2 for quasi-periodic motion; a Lyapunov time much longer than the integration")
        L.append("   only means that no chaos was detected within the integration)")
    L.append("")
    for p in res["pairs"]:
        r = f"near {p['resonance']} (offset {100 * p['offset']:+.2f} %)" if p["resonance"] else "no resonance of order <= 3 nearby"
        L.append(f"Pair {p['inner']}-{p['outer']}: osculating period ratio {p['period_ratio_osc']:.4f}, {r}")
    L.append("")
    for name, a in res["angles"].items():
        s = (f"librates around {a['centre_deg']:+.1f} deg with amplitude {a['amplitude_deg']:.1f} deg"
             if a["state"] == "librates" else a["state"])
        L.append(f"  {a['label']:32s} {s}")
    if res.get("ranges"):
        L.append("")
        L.append("Ranges over the integration:")
        for tag, r in res["ranges"].items():
            L.append(f"  {tag}: a {r['a_min']:.6f}-{r['a_max']:.6f} AU   e {r['e_min']:.4f}-{r['e_max']:.4f}   "
                     f"i (invariable plane) {r['inc_min_deg']:.2f}-{r['inc_max_deg']:.2f} deg")
    return "\n".join(L) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description="Long-term stability, MEGNO and resonant angles of a photodyn2p fit")
    ap.add_argument("outdir", help="folder written by photodyn2p (with config_used.json and start.json)")
    ap.add_argument("--years", type=float, default=1e4, help="length of the integration [yr] (default 1e4)")
    ap.add_argument("--samples", type=int, default=0, help="also integrate N posterior samples (chain.npy)")
    ap.add_argument("--sample-years", type=float, default=None, help="length for the samples (default --years)")
    ap.add_argument("--nproc", type=int, default=1)
    ap.add_argument("--no-check", action="store_true", help="skip the check against TTVFast")
    a = ap.parse_args(argv)
    try:
        import rebound  # noqa: F401
    except ImportError:
        sys.exit("REBOUND is missing: pip install rebound")
    outdir = os.path.abspath(a.outdir)
    cfg, prob = load_problem(outdir)
    x = start_vector(prob, cfg, outdir)
    dyn_dir = os.path.join(outdir, "dynamics")
    os.makedirs(dyn_dir, exist_ok=True)
    label = f"{cfg['name']} ({os.path.basename(outdir)}/start.json)"
    print(f"photodyn_dynamics: {label}", flush=True)

    check = {}
    if not a.no_check:
        print("Checking the set-up against TTVFast over the data span...", flush=True)
        check = check_against_ttvfast(prob, x)
        for tag, c in check.items():
            print(f"  planet {tag}: {c['n']} transits, largest difference {c['max_diff_min']:.3f} min", flush=True)
        if any(not (c["max_diff_min"] < 1.0) for c in check.values()):
            print("  [WARNING] the transit times differ by more than 1 minute from TTVFast: the set-up may not "
                  "match photodyn2p", flush=True)

    print(f"Integrating {a.years:.3g} yr...", flush=True)
    res, rec, ang = integrate(prob, x, a.years, dense_years=None)
    res["check_ttvfast"] = check
    txt = fmt(res, check, label)

    if a.samples > 0:
        cp = os.path.join(outdir, "chain.npy")
        if not os.path.isfile(cp):
            sys.exit(f"--samples needs {cp} (an MCMC output folder)")
        chain = np.load(cp)
        if chain.shape[1] != prob.ndim:
            sys.exit(f"chain.npy has {chain.shape[1]} parameters, the configuration {prob.ndim}")
        rng = np.random.default_rng(1)
        pick = chain[rng.choice(len(chain), size=min(a.samples, len(chain)), replace=False)]
        yrs = a.sample_years or a.years
        print(f"Integrating {len(pick)} posterior samples for {yrs:.3g} yr each ({a.nproc} process(es))...",
              flush=True)
        jobs = [(outdir, xx, yrs) for xx in pick]
        results = []
        if a.nproc > 1:
            import multiprocessing as mp
            with mp.get_context("spawn").Pool(a.nproc, initializer=_init_worker, initargs=(outdir,)) as pool:
                for k, r in enumerate(pool.imap(_sample_worker, jobs)):
                    results.append(r)
                    print(f"  sample {k + 1}/{len(jobs)}: {r['status']}, MEGNO {r.get('megno', float('nan')):.2f}",
                          flush=True)
        else:
            _WORKER.update(cfg=cfg, prob=prob)
            for k, j in enumerate(jobs):
                r = _sample_worker(j)
                results.append(r)
                print(f"  sample {k + 1}/{len(jobs)}: {r['status']}, MEGNO {r.get('megno', float('nan')):.2f}",
                      flush=True)
        import csv
        names = sorted({n for r in results for n in r.get("angles", {})})
        with open(os.path.join(dyn_dir, "dynamics_samples.csv"), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["sample", "status", "megno", "lyapunov_time_yr"] +
                       [f"{n}_{c}" for n in names for c in ("state", "centre_deg", "amplitude_deg")] + list(prob.names))
            for k, (r, xx) in enumerate(zip(results, pick)):
                row = [k, r["status"], r.get("megno", ""), r.get("lyapunov_time_yr", "")]
                for n in names:
                    an = r.get("angles", {}).get(n, {})
                    row += [an.get("state", ""), an.get("centre_deg", ""), an.get("amplitude_deg", "")]
                w.writerow(row + list(map(float, xx)))
        n = len(results)
        ok = [r for r in results if r["status"] == "stable"]
        reg = [r for r in ok if r.get("megno", 99) < 2.2]
        L = ["", f"Posterior samples: {n} integrated for {yrs:.3g} yr",
             f"  stable: {len(ok)}/{n}   regular (MEGNO < 2.2): {len(reg)}/{n}"]
        for nm in names:
            lib = [r["angles"][nm] for r in ok if nm in r.get("angles", {}) and r["angles"][nm]["state"] == "librates"]
            lab = next(r["angles"][nm]["label"] for r in results if nm in r.get("angles", {}))
            und = sum(1 for r in ok if r.get("angles", {}).get(nm, {}).get("state", "").startswith("undetermined"))
            s = f"  {lab:32s} librates in {len(lib)}/{len(ok)} stable samples"
            if und:
                s += f" ({und} undetermined: integrate longer)"
            if lib:
                amp = np.array([v["amplitude_deg"] for v in lib])
                s += f"; amplitude median {np.median(amp):.0f} deg (16-84 %: {np.percentile(amp, 16):.0f}-{np.percentile(amp, 84):.0f})"
            L.append(s)
        txt += "\n".join(L) + "\n"
        res["samples"] = dict(n=n, years=yrs, stable=len(ok), regular=len(reg))

    rec_d = ang_d = None
    if res["years"] > 60:                              # a densely sampled stretch to show the fast angles
        _, rec_d, ang_d = integrate(prob, x, min(50.0, res["years"]), n_out=5000, with_megno=False)
    plot(prob, rec, ang, res, os.path.join(dyn_dir, "dynamics.png"), label, rec_d, ang_d)
    with open(os.path.join(dyn_dir, "dynamics_summary.txt"), "w") as fh:
        fh.write(txt)
    with open(os.path.join(dyn_dir, "dynamics.json"), "w") as fh:
        json.dump(res, fh, indent=2, default=float)
    print("\n" + txt)
    print(f"Done -> {dyn_dir}  (dynamics_summary.txt, dynamics.json, dynamics.png)", flush=True)


if __name__ == "__main__":
    main()
