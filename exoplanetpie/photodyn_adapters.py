"""
photodyn_adapters.py - convert exoplanetpie data to photodyn input (no Qt; usable and testable on its own).

exoplanetpie stores
  * mid-transit times per planet as XML (pandas.to_xml) in <midtimesFolder>/<planet>_midtimes/, with the columns
    ok, cycle, transit_midtime [BJD_TDB], transit_midtime_min, transit_midtime_plus (lower / upper error [d]),
    mission, author, year, notes;
  * planet parameters as CSV in planets/<planet>.csv: ephem_mid_time [BJD], ephem_period [d], inclination [deg],
    sma_over_rs, rp_over_rs, eccentricity, periastron, ...
photodyn needs per planet a mid-time file "epoch time sigma_stat sigma_sys facility" and a JSON configuration.
"""
import json
import math
import os
import re

import numpy as np
import pandas as pd


def read_epp_midtimes(path, only_ok=True):
    """Mid-times of one planet from an exoplanetpie XML file -> DataFrame(epoch, t, sig, facility)."""
    df = pd.read_xml(path, parser="etree")
    need = {"cycle", "transit_midtime"}
    if not need <= set(df.columns):
        raise ValueError(f"{path}: not an exoplanetpie mid-time file (columns {sorted(df.columns)})")
    if only_ok and "ok" in df.columns:
        ok = df["ok"].astype(str).str.lower().isin(["true", "1", "yes"])
        df = df[ok]
    lo = df["transit_midtime_min"].abs() if "transit_midtime_min" in df else np.nan
    hi = df["transit_midtime_plus"].abs() if "transit_midtime_plus" in df else np.nan
    sig = (lo + hi) / 2.0                       # symmetric error: mean of the lower and upper error
    fac = df["mission"].astype(str) if "mission" in df else pd.Series(["unknown"] * len(df), index=df.index)
    out = pd.DataFrame(dict(epoch=df["cycle"].astype(int), t=df["transit_midtime"].astype(float),
                            sig=sig.astype(float), facility=fac.str.replace(r"\s+", "_", regex=True)))
    out = out.dropna(subset=["t", "sig"])
    out = out[out["sig"] > 0].sort_values("t").reset_index(drop=True)
    if len(out) == 0:
        raise ValueError(f"{path}: no usable mid-times (ok = True, with errors)")
    return out


def write_photodyn_midtimes(df, path, planet=""):
    """Write a photodyn mid-time file (times in BJD are accepted by photodyn and converted to BTJD)."""
    with open(path, "w") as fh:
        fh.write(f"# mid-transit times of planet {planet} (from exoplanetpie)\n"
                 "# epoch  BJD_TDB  sigma_stat[d]  sigma_sys[d]  facility\n")
        for r in df.itertuples():
            fh.write(f"{int(r.epoch):6d}  {r.t:.6f}  {r.sig:.6f}  0.000000  {r.facility or 'unknown'}\n")
    return path


def read_epp_planet(path):
    """Planet parameters from an exoplanetpie planet CSV -> dict with P, T0, rp, b (where possible)."""
    df = pd.read_csv(path, sep=None, engine="python")
    r = df.iloc[0]
    out = dict(name=str(r.get("planet", os.path.splitext(os.path.basename(path))[0])),
               P=float(r["ephem_period"]), T0=float(r["ephem_mid_time"]))
    rp = float(r.get("rp_over_rs", float("nan")))
    if 0 < rp < 0.5:
        out["rp"] = rp
    aR, inc = float(r.get("sma_over_rs", float("nan"))), float(r.get("inclination", float("nan")))
    if aR > 1.5 and 0 < inc <= 90:
        out["b"] = round(aR * math.cos(math.radians(inc)), 4)
        out["aR"] = aR
    return out


def segment_number(name, fallback):
    """Segment number from an exoplanetpie light-curve name: 'TESS Sector 18' -> 18, 'Kepler Quarter 5' -> 5."""
    m = re.search(r"(?:sector|quarter|campaign)\s*_?(\d+)", str(name), re.I)
    return int(m.group(1)) if m else int(fallback)


def read_epp_lightcurves(paths):
    """Light curves downloaded by exoplanetpie (CSV per sector in <rawFilesFolder>/<star>_download_data/, columns
    time [JD], flux (normalised), flux_err, mission, ...) -> DataFrame(time, flux, err, segment)."""
    parts, used = [], set()
    for k, path in enumerate(paths):
        df = pd.read_csv(path)
        if not {"time", "flux", "flux_err"} <= set(df.columns):
            raise ValueError(f"{path}: not an exoplanetpie light curve (columns {sorted(df.columns)})")
        label = str(df["mission"].iloc[0]) if "mission" in df and len(df) else os.path.basename(path)
        seg = segment_number(label, 1000 + k)
        if seg in used:                          # two files of the same sector (e.g. 120 s and 20 s cadence)
            raise ValueError(f"{path}: segment {seg} occurs twice; choose one light curve per sector")
        used.add(seg)
        d = pd.DataFrame(dict(time=df["time"].astype(float), flux=df["flux"].astype(float),
                              err=df["flux_err"].abs().astype(float), segment=seg))
        d = d[np.isfinite(d.time) & np.isfinite(d.flux) & np.isfinite(d.err) & (d.flux > 0) & (d.err > 0)]
        parts.append(d.sort_values("time"))
    if not parts:
        raise ValueError("no light curves given")
    return pd.concat(parts, ignore_index=True)


def write_photodyn_photometry(df, path):
    """photodyn photometry file: time (JD is converted by photodyn), flux, err, segment."""
    with open(path, "w") as fh:
        fh.write("# time,flux,flux_err,segment  (from exoplanetpie light curves)\n")
        for r in df.itertuples():
            fh.write(f"{r.time:.7f},{r.flux:.8f},{r.err:.8f},{int(r.segment)}\n")
    return path


def safe_name(name, used):
    """photodyn planet names are simple identifiers: 'Kepler-88 b' -> 'b' or 'Kepler88b'."""
    s = str(name).strip()
    last = s.split()[-1] if " " in s else s[-1]
    cand = last if last.isidentifier() and len(last) <= 3 else "".join(ch for ch in s if ch.isalnum()) or "p"
    if not cand[0].isalpha():
        cand = "p" + cand
    base, k = cand, 2
    while cand in used:
        cand, k = f"{base}{k}", k + 1
    used.add(cand)
    return cand


def build_config(system, workdir):
    """
    system: dict with
      name, star = dict(mstar=[mu, sig], rstar=[mu, sig]),
      planets = list of dict(name, transiting, P, midtimes_xml (transiting), mass_unit, mass_bounds,
                             rp, b, cosi (non-transiting), P_range or P_bounds),
      rv_file (optional), floor_min, mode ('ttv' or 'photodyn'), search (dict, optional), mcmc (dict, optional),
      photodyn mode: lightcurves (list of exoplanetpie light-curve CSV files), gp (bool), prot_bounds, dilution
      ('fixed' or 'free'); optional start_json (its t_start is used, so that the elements are compatible),
      t_start / t_end / dt;
      prior ranges (optional): bounds = {parameter: [lo, hi]} (photodyn names, internal units), ecc_max,
      b_max, imut_max (upper bound [deg] of the mutual inclination of non-transiting planets; None = no bound).
    Writes the photodyn mid-time files into workdir and returns (config dict, path of config.json).
    """
    os.makedirs(workdir, exist_ok=True)
    used, planets = set(), []
    for p in system["planets"]:
        tag = safe_name(p["name"], used)
        pc = dict(name=tag, transiting=bool(p["transiting"]), P=float(p["P"]),
                  mass_unit=p.get("mass_unit", "Mearth"),
                  mass_bounds=list(p.get("mass_bounds") or ([0.5, 300.0] if p.get("mass_unit", "Mearth") == "Mearth"
                                                            else [0.003, 5.0])))
        if p.get("P_bounds"):
            pc["P_bounds"] = list(p["P_bounds"])
        else:
            pc["P_range"] = float(p.get("P_range", 0.003))
        if pc["transiting"]:
            pc["rp"] = float(p.get("rp") or 0.03)
            pc["b"] = float(p.get("b") if p.get("b") is not None else 0.3)
            if p.get("midtimes_xml"):
                df = read_epp_midtimes(p["midtimes_xml"])
                fn = f"midtimes_{tag}.dat"
                write_photodyn_midtimes(df, os.path.join(workdir, fn), p["name"])
                pc["midtimes"] = fn
        else:
            pc["cosi"] = float(p.get("cosi", 0.25))
            pc["forbid_transit"] = True
        planets.append(pc)
    mode = system.get("mode", "ttv")
    cfg = dict(name=system.get("name", "exoplanetpie system"), mode=mode, outdir="output_" + mode,
               star=dict(mstar=list(system["star"]["mstar"]), rstar=list(system["star"]["rstar"])),
               planets=planets, midtimes=dict(floor_min=float(system.get("floor_min", 1.0)), jitter="none"),
               search=dict(dict(enabled=True, popsize=15, maxiter=200, top=6, polish_nfev=150, phase_window=0.1),
                           **(system.get("search") or {})),
               optimize=dict(maxiter_nuis=50, maxiter=400),
               mcmc=dict(dict(enabled=False, nwalkers=0, steps=3000, init_hessian=True, backend="chain.h5"),
                         **(system.get("mcmc") or {})))
    for k in ("t_start", "t_end", "dt", "ecc_max", "b_max"):
        if system.get(k) is not None:
            cfg[k] = float(system[k])
    if system.get("bounds"):
        searched = {"P_" + pc["name"] for p, pc in zip(system["planets"], planets) if p.get("search")}
        lc_only = re.compile(r"^(rp_.+|q1|q2|s\d+_.+)$")    # light-curve parameters: photodynamical mode only
        cfg["bounds"] = {k: [float(v[0]), float(v[1])] for k, v in system["bounds"].items()
                         if k not in searched                  # a searched period is set by the perturber search
                         and (mode == "photodyn" or not lc_only.match(k))}
    if "imut_max" in system:
        cfg["i_mut_bounds_nontransiting"] = None if system["imut_max"] is None else [0.0, float(system["imut_max"])]
    if system.get("start_json"):
        st = os.path.abspath(system["start_json"])
        cfg["start_json"] = st
        try:
            cfg["t_start"] = float(json.load(open(st))["t_start"])    # elements of the start file hold at its t_start
        except (OSError, KeyError, ValueError):
            pass
    if mode == "photodyn":
        lc = read_epp_lightcurves(system.get("lightcurves") or [])
        write_photodyn_photometry(lc, os.path.join(workdir, "photometry.csv"))
        cfg["photometry"] = dict(csv="photometry.csv", trend="ignore", gp=bool(system.get("gp", True)),
                                 prot_bounds=list(system.get("prot_bounds") or [1.0, 30.0]),
                                 dilution=system.get("dilution", "fixed"))
        cfg["midtimes"]["exclude_facility_in_photodyn"] = "TESS"
    if system.get("rv_file"):
        cfg["rv"] = dict(file=os.path.abspath(system["rv_file"]), gp=bool(system.get("rv_gp", False)),
                         search_jitter=float(system.get("rv_jitter", 5.0)))
    path = os.path.join(workdir, "config.json")
    json.dump(cfg, open(path, "w"), indent=2)
    return cfg, path
