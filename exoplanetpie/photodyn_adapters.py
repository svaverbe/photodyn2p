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
    parts, used = [], {}                         # segment -> list of (path, t_min, t_max, cadence [s])
    for k, path in enumerate(paths):
        df = pd.read_csv(path)
        if not {"time", "flux", "flux_err"} <= set(df.columns):
            raise ValueError(f"{path}: not an exoplanetpie light curve (columns {sorted(df.columns)})")
        label = str(df["mission"].iloc[0]) if "mission" in df and len(df) else os.path.basename(path)
        seg = segment_number(label, 1000 + k)
        d = pd.DataFrame(dict(time=df["time"].astype(float), flux=df["flux"].astype(float),
                              err=df["flux_err"].abs().astype(float), segment=seg))
        d = d[np.isfinite(d.time) & np.isfinite(d.flux) & np.isfinite(d.err) & (d.flux > 0) & (d.err > 0)]
        d = d.sort_values("time")
        if not len(d):
            continue
        cad = float(np.median(np.diff(d.time))) * 86400 if len(d) > 1 else 0.0
        t0, t1 = float(d.time.iloc[0]), float(d.time.iloc[-1])
        # Several files of one sector/quarter are allowed when they cover different times (Kepler short cadence
        # comes per month); files that overlap in time are the same data at another cadence (e.g. Kepler 60 s and
        # 1800 s, TESS 120 s and 20 s): only one of those may be used.
        for (p2, a0, a1, c2) in used.get(seg, []):
            if t0 < a1 and a0 < t1:
                raise ValueError(f"segment {seg} occurs twice with overlapping times:\n  {os.path.basename(p2)} "
                                 f"(cadence {c2:.0f} s)\n  {os.path.basename(path)} (cadence {cad:.0f} s)\n"
                                 + ("the same data twice: keep one of the two files" if abs(c2 - cad) < 1
                                    else "the same data at two cadences: keep one of them (the shortest cadence)"))
        used.setdefault(seg, []).append((path, t0, t1, cad))
        parts.append(d)
    if not parts:
        raise ValueError("no light curves given")
    return pd.concat(parts, ignore_index=True)


def window_lightcurves(lc, centers, halfwidth_d):
    """Keep only the points within halfwidth_d [d] of one of the transit times in centers (same time system as
    lc.time). Returns (windowed DataFrame, number of windows that hold data)."""
    if halfwidth_d is None or halfwidth_d <= 0 or not len(centers):
        return lc, 0
    t = lc["time"].to_numpy()
    c = np.sort(np.asarray(centers, float))
    k = np.clip(np.searchsorted(c, t), 1, len(c) - 1) if len(c) > 1 else np.zeros(len(t), int)
    near = np.minimum(np.abs(t - c[k - 1]) if len(c) > 1 else np.abs(t - c[0]), np.abs(t - c[k]))
    keep = near <= halfwidth_d
    used = sum(1 for x in c if np.any(np.abs(t - x) <= halfwidth_d))
    return lc[keep].reset_index(drop=True), used


def lightcurve_facility(lc_paths):
    """The facility whose mid-times are replaced by the light curves: 'Kepler' (also K2) or 'TESS'."""
    for path in lc_paths:
        try:
            m = str(pd.read_csv(path, nrows=1).get("mission", pd.Series([""])).iloc[0]).upper()
        except Exception:
            continue
        if "KEPLER" in m or m.startswith("K2"):
            return "Kepler" if "KEPLER" in m else "K2"
    return "TESS"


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


ARCHIVE_TAP = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"


def host_candidates(text):
    """Possible archive host names for what the user typed as system name ('Kepler-88b' -> 'Kepler-88b', 'Kepler-88')."""
    s = str(text).split(" (")[0].strip()
    out = [s]
    m = re.match(r"^(.*?\d)\s*[b-i]$", s)          # a trailing planet letter after a number
    if m:
        out.append(m.group(1).strip())
    return [c for i, c in enumerate(out) if c and c not in out[:i]]


def _strip_html(x):
    return re.sub(r"<[^>]+>", "", str(x)).strip() if isinstance(x, str) else ""


def star_rows_from_csv(text):
    """Parse the archive answer (CSV of the ps table) -> list of dicts, one per distinct reference, default first.

    Keys: ref, default, mstar, mstar_sig, rstar, rstar_sig (NaN where the reference gives no value).
    sigma = mean of the absolute upper and lower error.
    """
    from io import StringIO
    df = pd.read_csv(StringIO(text))
    rows, seen = [], set()
    for _, r in df.iterrows():
        def val(c):
            v = r.get(c)
            return float(v) if v is not None and pd.notna(v) else float("nan")

        def sig(c):
            e = [abs(val(c + "err1")), abs(val(c + "err2"))]
            e = [x for x in e if not math.isnan(x)]
            return sum(e) / len(e) if e else float("nan")

        d = dict(ref=_strip_html(r.get("st_refname")), default=bool(r.get("default_flag") == 1),
                 mstar=val("st_mass"), mstar_sig=sig("st_mass"), rstar=val("st_rad"), rstar_sig=sig("st_rad"))
        if math.isnan(d["mstar"]) and math.isnan(d["rstar"]):
            continue
        key = (d["ref"], round(d["mstar"], 4) if not math.isnan(d["mstar"]) else None,
               round(d["rstar"], 4) if not math.isnan(d["rstar"]) else None)
        if key in seen:
            for x in rows:                     # the same reference for another planet: keep the default flag
                if (x["ref"], x["mstar"], x["rstar"]) == (d["ref"], d["mstar"], d["rstar"]):
                    x["default"] = x["default"] or d["default"]
            continue
        seen.add(key)
        rows.append(d)
    rows.sort(key=lambda d: not d["default"])
    return rows


def fetch_star_rows(text, timeout=30):
    """Stellar mass and radius of the host from the NASA Exoplanet Archive (Planetary Systems table, all references).

    The archive files some systems under another host name (Kepler-88 is 'KOI-142'). When the name gives no host,
    the host is looked up through the planet names ('Kepler-88 d' -> host 'KOI-142').
    Returns (host name used, rows) or raises RuntimeError with a message for the user.
    """
    import requests
    cols = "pl_name,hostname,default_flag,st_mass,st_masserr1,st_masserr2,st_rad,st_raderr1,st_raderr2,st_refname"

    def tap(q):
        try:
            r = requests.get(ARCHIVE_TAP, params={"query": q, "format": "csv"}, timeout=timeout)
        except Exception as err:
            raise RuntimeError(f"NASA Exoplanet Archive not reachable: {err}")
        if r.status_code != 200:
            raise RuntimeError(f"NASA Exoplanet Archive answered {r.status_code}: {r.text[:300]}")
        return r.text

    def esc(x):
        return x.replace("'", "''")

    tried = []
    for name in host_candidates(text):
        hosts = [name]
        rows = star_rows_from_csv(tap(f"select {cols} from ps where hostname = '{esc(name)}'"))
        if not rows:            # not a host name: find the host through the planet names
            from io import StringIO
            h = pd.read_csv(StringIO(tap(f"select distinct hostname from ps where pl_name like '{esc(name)} %' "
                                         f"or pl_name = '{esc(name)}'")))
            hosts = [x for x in h.get("hostname", pd.Series(dtype=str)).dropna().astype(str) if x != name]
            for host in hosts:
                rows = star_rows_from_csv(tap(f"select {cols} from ps where hostname = '{esc(host)}'"))
                if rows:
                    return (host if host == name else f"{host} (= {name})"), rows
        if rows:
            return name, rows
        tried.append(name)
    raise RuntimeError("No stellar mass or radius found in the NASA Exoplanet Archive for "
                       + " or ".join(f"'{h}'" for h in tried)
                       + ", neither as host name nor through the planet names. Type the host star's name as the "
                         "archive spells it (e.g. KOI-142 for Kepler-88, TOI-3686) in System name.")


def build_config(system, workdir):
    """
    system: dict with
      name, star = dict(mstar=[mu, sig], rstar=[mu, sig]),
      planets = list of dict(name, transiting, P, midtimes_xml (transiting), mass_unit, mass_bounds,
                             rp, b, cosi (non-transiting), P_range or P_bounds),
      rv_file (optional), floor_min, mode ('ttv' or 'photodyn'), search (dict, optional), mcmc (dict, optional),
      photodyn mode: lightcurves (list of exoplanetpie light-curve CSV files), gp (bool), prot_bounds, dilution
      ('fixed' or 'free'), gp_share ('segment' or 'all'), gp_fix ({GP parameter: value}, e.g. {'ln_dQ': 0.0}); optional start_json (its t_start is used, so that the elements are compatible),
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
               optimize=dict(dict(maxiter_nuis=50, maxiter=400, restarts=3, restart_tol=0.05),
                             **(system.get("optimize") or {})),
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
        if system.get("start_seed"):
            # the start file seeds a new global search (e.g. a planet was added): its planets start from the file,
            # the prefit searches on, so the new planet is searched too
            cfg["search"]["init_json"] = [st]
        else:
            cfg["start_json"] = st
        try:
            cfg["t_start"] = float(json.load(open(st))["t_start"])    # elements of the start file hold at its t_start
        except (OSError, KeyError, ValueError):
            pass
    if mode == "photodyn":
        lc = read_epp_lightcurves(system.get("lightcurves") or [])
        n_all = len(lc)
        hw = float(system.get("lc_window_h") or 0.0) / 24.0
        if hw > 0:
            centers = []
            for p in system["planets"]:
                if p.get("transiting") and p.get("midtimes_xml"):
                    centers += list(read_epp_midtimes(p["midtimes_xml"])["t"])
            if centers:
                lc, n_win = window_lightcurves(lc, centers, hw)
                if not len(lc):
                    raise ValueError("no light-curve points within the windows around the mid-times; check that the "
                                     "light curves and the mid-times are of the same star and time system")
                cfg["photometry_note"] = (f"windows of +-{hw * 24:.1f} h around {n_win} measured transits: "
                                          f"{len(lc)} of {n_all} points kept")
        write_photodyn_photometry(lc, os.path.join(workdir, "photometry.csv"))
        cfg["photometry"] = dict(csv="photometry.csv", trend="ignore", gp=bool(system.get("gp", True)),
                                 prot_bounds=list(system.get("prot_bounds") or [1.0, 30.0]),
                                 dilution=system.get("dilution", "fixed"),
                                 gp_share=system.get("gp_share", "segment"),
                                 gp_fix=dict(system.get("gp_fix") or {}))
        # mid-times measured on the same light curves would count those transits twice
        cfg["midtimes"]["exclude_facility_in_photodyn"] = lightcurve_facility(system.get("lightcurves") or [])
    if system.get("rv_file"):
        cfg["rv"] = dict(file=os.path.abspath(system["rv_file"]), gp=bool(system.get("rv_gp", False)),
                         search_jitter=float(system.get("rv_jitter", 5.0)))
    path = os.path.join(workdir, "config.json")
    json.dump(cfg, open(path, "w"), indent=2)
    return cfg, path
