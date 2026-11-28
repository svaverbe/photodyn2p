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
      rv_file (optional), floor_min, mode ('ttv'), search (dict, optional), mcmc (dict, optional)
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
    cfg = dict(name=system.get("name", "exoplanetpie system"), mode=system.get("mode", "ttv"), outdir="output",
               star=dict(mstar=list(system["star"]["mstar"]), rstar=list(system["star"]["rstar"])),
               planets=planets, midtimes=dict(floor_min=float(system.get("floor_min", 1.0)), jitter="none"),
               search=dict(dict(enabled=True, popsize=15, maxiter=200, top=6, polish_nfev=150, phase_window=0.1),
                           **(system.get("search") or {})),
               optimize=dict(maxiter_nuis=50, maxiter=400),
               mcmc=dict(dict(enabled=False, nwalkers=0, steps=3000, init_hessian=True, backend="chain.h5"),
                         **(system.get("mcmc") or {})))
    if system.get("rv_file"):
        cfg["rv"] = dict(file=os.path.abspath(system["rv_file"]), gp=bool(system.get("rv_gp", False)),
                         search_jitter=float(system.get("rv_jitter", 5.0)))
    path = os.path.join(workdir, "config.json")
    json.dump(cfg, open(path, "w"), indent=2)
    return cfg, path
