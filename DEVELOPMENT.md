# Branch `nplanet` — photodyn for N planets (work in progress)

Goal: extend photodyn from exactly two planets to N planets (2–8), each transiting or not, and integrate it
into exoplanetpie (P. Vuylsteke) as a photodynamical module. Target scenarios:
1. one transiting planet with TTVs plus one or more non-transiting perturbers;
2. several transiting planets with TTVs;
3. combinations of 1 and 2.

## Status (version 2.0.dev)

**Step 1 — N-planet core: done and tested.**
- Planets: 2 to 8, each transiting (b) or non-transiting (cos i).
- Node angles: the first planet is the reference (Omega = 0); every other planet has its own node parameter.
  With exactly two planets it is still called `dOm`, so version-1 configurations, start files and MCMC
  back-ends remain valid; with more planets the names are `dOm_<planet>`.
- Hill stability is checked for every pair of neighbouring planets (sorted by period).
- Derived output per neighbouring pair: mean period ratio, Delta Omega and mutual inclination (`pairs` in
  results.json; the version-1 fields `dOm`, `i_mut`, `period_ratio_mean` are kept for two planets).

Tests:
- Regression, two planets: identical log-posterior to version 1.1 for synthetic example 1 (325.60), synthetic
  example 3 (-7048.98) and TOI-3686 (-80467.84; `examples_toi3686/toi3686_photodyn_check.json` with
  start_bounds_ml.json, `--eval-only`; its `../../` paths resolve only when run from
  `/mnt/d/EXPLORE/TOI3686/photodyn2p/examples_toi3686`). An earlier version of this file gave -80479.68:
  that is the ML lnP of the old v3 run `run_global`, not the value of this check (version 1.1 on `main` also
  gives -80467.84).
- Three planets (`examples_nplanet/example_3p_2tr1nt`: b and c transiting near 2:1, d non-transiting outside
  c; mid-times of b and c, RVs): the global prefit (15 free parameters, 250 generations, ~10 min with 4
  processes) finds the true solution, including the mass and period of the non-transiting planet:

  | | truth | prefit + ML |
  |---|---|---|
  | m_b | 12.0 M_E | 11.8 M_E |
  | m_c | 25.0 M_E | 25.1 M_E |
  | m_d (non-transiting) | 0.350 M_J | 0.348 M_J |
  | P_d (osculating) | 20.700 d | 20.6997 d |

  The other polished candidates had totals above 2600 (best 116.4), so the solution is unique.
  A maximum-likelihood fit started from perturbed values (masses 20-40% off) instead ended in a wrong mode
  (ln p 12.7 against 486 at the truth): with several interacting planets the global prefit is essential.
- The node angles stay at their starting value 0 in ttv mode (weakly constrained by timings alone).

**Step 2 — search for a non-transiting perturber with unknown period: tool done, test in progress.**

`perturber_search.py config.json --perturber c [--refine 3]`
1. fits a linear ephemeris to the mid-times of the transiting planet and finds the TTV super-period S in a
   periodogram of the O-C (`oc_periodogram.png`);
2. lists candidate periods for the perturber: for an a:b resonance S = 1/|a/P' - b/P|, which gives two
   candidates (wide and narrow of resonance) per resonance and side (perturber outside or inside); default
   resonances 2:1, 3:2, 4:3, 5:4, 3:1, 5:3; the period window of each candidate follows from the frequency
   resolution 1/T of the data;
3. screens every candidate with a short prefit (the core's own global search, period of the perturber
   restricted to the window), ranks them, flags solutions with an eccentricity near the edge of the search box
   ("e at bound"), and refines the best K candidates with a full prefit (`--refine K`, in parallel;
   `--refine-only` reuses an earlier screening);
4. writes `perturber_search.md` / `.json` and `best_start.json` (start file for the maximum-likelihood fit).

The period of the perturber in the configuration is ignored; its cos i must exclude transits for all
candidates. RVs help: they break the mass-eccentricity degeneracy of the perturber.

Test `examples_nplanet/example_2p_hidden` (scenario 1): planet b transits (P = 3.5 d, 90 mid-times over 891 d,
TTV half-amplitude 52 min), planet c does not (truth P = 5.310 d, 0.12 M_J, near 3:2 outside b), 30 RVs; the
configuration gives no period for c.
- Super-period found: S = 135.5 d -> 24 candidate periods.
- Screening (popsize 10, 60 generations; ~80 s per candidate on one CPU): the true candidate ranks first,
  3:2 outer (wide) at P' = 5.307 d, total 315.6; next 2:1 outer (wide) 424.1 and 3:1 inner (narrow) 434.5.
  Many wrong candidates only fit with e = 0.4-0.45, at the edge of the search box.
- The screening does not fully converge (best candidate: 0.058 M_J and e = 0.13 against the true 0.12 M_J and
  0.02; total 316 where about 120 is expected): the short search stalls in the mass-eccentricity degeneracy.
  Hence the refinement step.
- Refinement (full prefit, popsize 15, 200 generations) of the three best candidates confirms the ranking:
  3:2 outer at P' = 5.3097 d, total 164.2; next 3:1 inner 413.5 and 2:1 outer 427.4 (both "e at bound").
  The period and the resonance of the hidden perturber are found correctly.
- The mass is not yet recovered: the maximum-likelihood fit from the best candidate ends at ln p = 386.5,
  against 407.3 for the true parameters (m_c 0.093 against 0.12 M_J; e_b 0.11 against 0.02).

**Key finding: the TTVs depend strongly on the orbital orientation of the non-transiting perturber.**
- In the prefit the geometry was fixed at the configured values (cos i_c = 0.25, Delta Omega = 0). With those,
  the prefit objective at the true parameters is 1.0e6; with the true cos i_c = 0.186 and Delta Omega = 2 deg
  it is 110.7, better than the solution found (164.2). The search was looking with the wrong geometry.
- Sensitivity of the transit times of b (max over 900 d): cos i_c 0.186 -> 0.190 (0.25 deg in i): 5.9 min;
  -> 0.250 (3.8 deg): 110 min; Delta Omega 2.0 -> 2.5 deg: 37 min; -> 0 deg: 165 min. Not numerical (the
  same with a 5x smaller TTVFast step), and not a shift along the orbit (0.5 deg in longitude: 2.4 min).
- Confirmed with an independent N-body code: REBOUND (IAS15, same Jacobi elements, observer along +z) gives
  36.7 min for Delta Omega 2.0 -> 2.5 deg, against 36.9 min with TTVFast. The effect is physical.
  (TTVFast and REBOUND transit times drift apart by 14.6 min over 900 d, linearly: a slightly different
  period convention, absorbed by the period parameter in a fit.)
- Change in the prefit: cos i and the node of non-transiting planets are now free by default
  (search.free_nontransiting_geometry = true). The objective then ranks the truth correctly (110.7 < 164.2).
- But the larger search space is harder: a full refinement with 12 free parameters (Delta Omega over
  -180..180 deg, cos i over its full range) ended at 274.4, with unrealistic eccentricities (0.27).

## Step 2b — work in progress

**Step 2b.1 — bounded geometry (done).**
- Prior: the mutual inclination of a planet relative to the reference (first transiting) planet must lie within
  `i_mut_bounds` (per planet, [deg]); default for non-transiting planets `i_mut_bounds_nontransiting` =
  [0, 15] (null: no bound). A hard box, so the posterior density inside it is unchanged. It applies to the full
  model (ML, MCMC) and to the prefit.
- Prefit: with `search.geometry = "mutual"` (default) the geometry of a non-transiting planet is searched as
  i_mut (within its prior bounds) and the tilt direction psi in [-180, 180) relative to the reference orbit
  (psi = 0: i = i_ref + i_mut at the same node; psi = 90: tilt along the node), converted to cos i and dOm
  for the model (`geometry_from_mutual` / `mutual_from_geometry`; round trip exact to 1e-10 deg). The model
  parameters stay cos i and dOm, so start files and chains remain valid. `"direct"` searches cos i and dOm as
  before. `search.fix_geometry = {planet: [i_mut, psi]}` fixes the geometry in the prefit (for a staged search).
  `prefit_results.json` gives i_mut, psi, cos i and dOm per solution (`geometry`).
- example_2p_hidden: truth at i_mut = 9.11 deg, psi = 167.5 deg; prefit objective at the truth unchanged
  (110.68; 1000922.6 with the geometry fixed at the configured cos i = 0.25, dOm = 0).
- Mutual inclination of the non-transiting planets of the examples (truth): example2_ttv_nontransiting 4.7 deg,
  example_3p_2tr1nt (d relative to b) 5.4 deg, example_2p_hidden 9.1 deg: all inside the default bound.
- Regression (eval at the truth, unchanged): example1 325.60, example2 180.56, example3 -7048.98,
  example_3p_2tr1nt 486.40, example_2p_hidden 407.33 (window config), TOI-3686 -80467.84.

**Step 2b.2 — staged geometry search (done, tested on the true window).**
- `perturber_search.py --geometry-grid K`: for the best K candidates, a grid over the geometry of the perturber
  (`--grid-imut 5` values of i_mut inside its prior bounds x `--grid-psi 8` values of psi); per grid point a
  short prefit with the geometry fixed (`--grid-popsize 10 --grid-maxiter 60`, `--grid-seeds 2`, best seed
  kept), the eccentricity box reduced to `--grid-ecc 0.1`; then a full prefit with free geometry, seeded with
  the best `--grid-best 3` grid points. `--ml` runs the maximum-likelihood fit from the winner.
  `--screen-geometry config|free|I_MUT,PSI` sets the geometry of the screening (default: configured, fixed).
- Why the small eccentricity box: at a grid point 4 deg from the true geometry, polishing from the truth gives
  121.6 (m_c 0.135 M_J), but the short search found 42352 / 29705 (two seeds) with e < 0.4: it stalls in the
  mass-eccentricity degeneracy (e 0.2-0.4, m_c 0.003-0.007 M_J). With e < 0.1: 567.0 / 129.8 (m_c 0.13 M_J).
  Still seed-dependent, hence 2 seeds.
- First test without the small box (e < 0.4, 1 seed): the true window wins (263.4 against 516.0), but the
  solution sits at the bound i_mut = 15 deg (m_c 0.076 M_J, e_b 0.29) and the ML fit ends at ln p = 344.4.
- Test example_2p_hidden, 3:2 outer narrow and wide windows (`--resonances 3:2 --sides outer --geometry-grid 2
  --ml --nproc 8`; ~22 min per grid of 80 prefits, ~4 min per full prefit):

  | | 3:2 outer wide (true) | 3:2 outer narrow |
  |---|---|---|
  | best grid point | 107.7 (i_mut 7.5, psi -180) | 494.5 (13.5, -45) |
  | full prefit | **100.5** | 428.8 |
  | P' | 5.3103 d | 5.1769 d |
  | m_c | 0.126 M_J | 0.100 M_J |
  | i_mut, psi | 8.6, -16 deg | 15.0 (bound), -13 deg |

  The objective at the truth is 110.7, so the search reaches the global level. ML from the winner:
  ln p = 421.91 (truth: 407.33), m_c 0.1258 M_J, P_c 5.3103 d, e_c 0.011, m_b 6.08 M_E, rms 1.47 min.
- Mirror geometry: the solution has i_c = 96.4 deg, Delta Omega = -2.4 deg (psi -16), the truth i_c = 79.3 deg,
  Delta Omega = +2.0 deg (psi 167.5): the same mutual inclination (8.6 against 9.1 deg) tilted the opposite
  way. With b nearly edge-on (i_b = 88.2 deg) the mid-times hardly distinguish the two. An ML fit started at
  the truth ends at 416.61 (parameters hardly move), so the mirror solution is at least as good.
- MCMC from the ML solution (68 walkers x 3000 steps, Laplace start): m_c = 0.1271 +0.0060 -0.0054 M_J
  (truth 0.12, 1.3 sigma), m_b = 6.4 +1.3 -1.3 M_E (truth 8.0), cos i_c = -0.111 +- 0.020,
  Delta Omega = -2.3 +0.5 -0.6 deg. Not converged (tau_max 326, acceptance 0.046) and the chain stays in the
  mirror mode: the uncertainties are indicative.
- The L-BFGS-B step of the ML fit ended with ABNORMAL line search in both runs (narrow, curved ridges).
  Fixed in step 2b.4.
- Screening was not reliable: the true candidate (3:2 outer wide) got 315.6 (handoff run, rank 1), 3464.5
  (free bounded geometry, rank 14), 3316.0 (configured geometry, 8 processes, rank 18) and 709.4 (the same with
  1 process): a single short prefit per candidate is luck-dependent. Fixed in step 2b.3.

**Step 2b.3 — screening with several seeds (done).**
- `--screen-seeds 3` short prefits per candidate (the best counts), `--screen-ecc 0.1` eccentricity box, all
  runs in parallel with one process each (72 runs for 24 candidates: ~46 min on 8 CPUs, ~20 min more than a
  single seed would take, partly because another job was running at the same time).
- example_2p_hidden, all 24 candidates, configured geometry (fixed): the true candidate ranks first,
  3:2 outer wide 323.2 (seeds 873 / 532 / 323); next 5:4 outer wide 366.6, 4:3 outer wide 394.7,
  4:3 inner narrow 416.2. The margin is small: the screening geometry is wrong, so the screening is a
  preselection and the geometry search (`--geometry-grid 3`) decides.
- With free bounded geometry in the screening (`--screen-geometry free`) it is worse: the true candidate ranks
  second (423.0 behind 4:3 outer wide 366.1), with a larger spread between seeds (511 / 12438 / 423).
  Default stays `config`.

**Step 2b.4 — ML restarts (done).**
- `optimize.restarts` (default 3): after the L-BFGS-B step, restart it with central finite differences while
  ln p improves by more than `optimize.restart_tol` (0.05). Costs ~25000 extra evaluations here (~2 min
  on 8 CPUs).
- example_2p_hidden: ML from the truth 416.61 -> 423.31 (m_c 0.1225 M_J, i_c 79.6 deg, Delta Omega +1.5);
  from the found (mirror) solution 421.91 -> 423.98 (m_c 0.1283 M_J, i_c 96.3 deg, Delta Omega -2.6).
  The two mirror modes differ by 0.7 in ln p: a real near-degeneracy. Both are above the truth (407.33).
- Regression (eval at the truth) unchanged: 325.60, 180.56, -7048.98, 486.40, 407.33, -80467.84.

**Step 2b.5 — end-to-end test of the search (done, 2026-12-02).**
- `perturber_search.py config.json --perturber c --refine-only --geometry-grid 3 --ml --nproc 8` on
  example_2p_hidden, reusing the 3-seed screening of step 2b.3 (the first attempt on 2026-12-01 died after
  2 min when WSL shut down; rerun 16:15-18:01, 1 h 46 min).

  | candidate (screening rank) | best grid point | full prefit | P' | m_c |
  |---|---|---|---|---|
  | 3:2 outer wide (1, true) | 107.7 (7.5, -180) | **100.5** | 5.3103 d | 0.126 M_J |
  | 5:4 outer wide (2) | 372.2 (13.5, 0) | 361.9 | 4.3968 d | 0.026 M_J |
  | 4:3 outer wide (3) | 387.2 (13.5, 0) | 373.4 | 4.6976 d | 0.037 M_J |

  25-35 min per grid (80 prefits; 1481, 1790, 2118 s) + 4-6 min per full prefit. Grid points as (i_mut, psi) [deg]. The geometry search turns the small screening margin
  (323 / 367 / 395) into a clear one (100 against 362).
- ML from the winner (with restarts): 411.61 -> 421.9 (L-BFGS-B, ABNORMAL) -> 424.0 (restart 1, iteration
  limit 400) -> 424.0 (restart 2, converged); ln p = 423.98, m_c 0.1283 M_J, P_c 5.3103 d, e_c 0.001,
  i_mut 8.52 deg (mirror mode, as in step 2b.4), m_b 6.31 M_E. Matches the expectation (~423, 0.12-0.13 M_J).
- Total run time from scratch on 8 CPUs: screening ~46 min + 3 x ~35 min + ML ~2 min, about 2.5 h.
- Fix: the log of the ML fit showed `aborted (SIGTERM)` although the run finished normally. The pool workers
  inherited the SIGTERM handler of the main process, and `close_pool` terminates them with SIGTERM, so each
  worker printed it. The workers now reset SIGTERM to the default (`_init_pool_worker`,
  `_init_prefit_worker`). A SIGTERM to the main process still prints the message once and stops the workers.
  Regression unchanged: 325.60, -7048.98, 486.40, 407.33, -80467.84.

**exoplanetpie: choice of the perturber search (2026-12-02).**
- `PhotoDyn.py`: setting *Perturber search* under *Data and run settings* (remembered with QSettings):
  *Thorough* (default) = `--geometry-grid 3 --ml`, *Quick* = `--refine 2` (the former behaviour). The output
  list also shows `perturber_search/ml/`; the status line follows the screening, grid and ML stages.
- Help page help_PhotoDyn: the search section explains both options (table, why the orientation matters, which
  to choose, what to do after the search); example and limitations updated with the results above.
- Known issue: *Stop* kills perturber_search.py, but its running photodyn2p.py sub-processes (one per
  candidate / grid point) keep running until they finish (verified). Documented on the help page; to fix: a
  process group per search, or a SIGTERM handler in perturber_search.py that terminates its children, and
  `terminate()` before `kill()` in the window.

**Prior ranges of all fit parameters (2026-12-02).**
- Core: configuration key `bounds` = {parameter: [lo, hi]} replaces the default box of any fit parameter (internal
  names and units, as listed by `photodyn2p.py config.json --list-params`, which prints one line
  `PARAMS_JSON {...}` with the default and used bounds, without creating an output folder). The log of every run
  lists the changed ranges; unknown names give a warning and are ignored; lo >= hi stops with an error. The prefit
  eccentricity box is now the intersection of `ecc_search` and the prior bounds of ecosw / esinw.
- `perturber_search.py`: a `bounds` entry for the period of the perturber is dropped (the candidate window sets it);
  `--grid-imut` defaults to a spacing of at most 3 deg (5 values for the default 15 deg, 10 for 30 deg).
- Adapter: `bounds`, `ecc_max`, `b_max`, `imut_max` (-> `i_mut_bounds_nontransiting`, None = no bound); the
  bound of a searched period is dropped.
- PhotoDyn.py: row *Prior ranges* (summary + *Edit...*) under *Data and run settings*. The dialog shows the
  general limits (maximum eccentricity, |b|, mutual inclination of non-transiting planets up to 90 deg or no
  limit) and a table of all parameters (description, unit, default range, Min / Max; ln parameters entered as
  values; masses stay in the planet table, phases are not listed). Help page section *Prior ranges*, README.
- Tests (offscreen, short): dialog -> config.json (bounds, i_mut [0, 30], ecc_max), refusal of Min >= Max,
  P bound kept for a planet with a period and dropped with *Search P*; the core logs the ranges; a 3-generation
  prefit uses i_mut in [0, 30] and the narrowed ecc box. Regression unchanged: 325.60, -7048.98, 486.40,
  407.33, -80467.84.
- Not yet: the ranges are not saved with the window (only in config.json); in a *Perturber search* (always
  mode ttv) ranges of light-curve parameters give an 'ignored' warning in the log.

**Short items of the plan (2026-12-02, evening).**
1. Stop of the perturber search: `perturber_search.py` runs its photodyn2p.py sub-processes through `run_child`
   (registered); on SIGTERM `stop_children` terminates them (they close their own pools), kills those still
   running after 10 s, prints "perturber search stopped (SIGTERM); N sub-process(es) terminated" and exits 1.
   The sub-processes get `PHOTODYN_PARENT_PID`; photodyn2p.py then asks Linux for SIGTERM when its parent dies
   (prctl PR_SET_PDEATHSIG) and stops at once if the parent is already gone, so also a hard kill of the search
   leaves nothing behind. PhotoDyn.py: *Stop* = terminate (Windows: `taskkill /T /F`), kill after 15 s; closing
   the window during a run asks, stops and waits; the last output lines are read when the process ends.
   Tests: SIGTERM and SIGKILL of the search (2 sub-processes each: none left), SIGKILL of the parent of a
   photodyn2p run with 3 pool workers (none left), Stop and close in the window (offscreen, real QProcess).
2. Window state: `get_state` / `set_state` (star, planets incl. Search P, mode, light curves, start file, RVs,
   run settings, search mode, prior ranges, work folder); saved automatically as `photodyn_window.json` in the
   work folder with every configuration and on close; buttons *Save settings...* / *Load settings...*.
   Test: round trip gives an identical state and an identical config.json.
3. `bounds` filtered by mode in the adapter: rp_*, q1, q2, s<N>_* only in photodynamical mode.
- Help page, README updated. Regression unchanged: 325.60, -7048.98, 486.40, 407.33, -80467.84.

**State at the end of 2026-12-02 (resume here).** No long runs were started.
- Plan, long runs (one at a time, WSL terminal kept open):
  1. re-check example_3p_2tr1nt prefit + ML (m_d = 0.35 M_J), since the prefit geometry default changed
     (mutual, bounded) and ML now restarts;
  2. Thorough search with maximum mutual inclination 30 deg on example_2p_hidden (~4 h): does it still find
     3:2 outer wide and m_c ~0.12-0.13 M_J, and how much does the run time grow?
  3. Kepler-88 (b transiting, c non-transiting; Nesvorny et al. 2013) with the mid-times from exoplanetpie.
- Later: MCMC on the window; test of the window inside the full exoplanetpie on Windows (Stop via taskkill).

**Long runs, 2026-12-03.**
- Run 1 done: example_3p_2tr1nt, prefit (250 generations) + ML with restarts, 8 processes, 12 min
  (`config_recheck_20261203.json`, output in `output_recheck_20261203/`). Best prefit total 107.6 (next distinct
  solutions 114.0, 116.5, then > 1190); ML ln p = 520.79 (prefit solution 494.11). m_b 11.92 M_E (12.0),
  m_c 25.11 M_E (25.0), m_d 0.3466 M_J (0.350), P_d 20.7007 d (20.700), i_mut(c-d) 6.4 deg. The changed prefit
  geometry default (mutual, bounded) and the ML restarts still find the true solution.
- Run 2 done: Thorough search with i_mut <= 30 deg on example_2p_hidden from scratch
  (`config_imut30_20261203.json`, `--geometry-grid 3 --ml --nproc 8`, output `perturber_search_imut30_20261203/`;
  `--grid-imut` 10 values 1.5-28.5 deg x 8 psi = 80 grid points x 2 seeds per candidate). 14:10-18:22, 4 h 12 min
  (i_mut <= 15: ~2.5 h). Screening unchanged (45 min; 3:2 outer wide 323.2, 5:4 outer wide 366.6, 4:3 outer wide
  394.7: it uses the configured geometry). Grids 3946 / 3914 / 3649 s (15 deg: 1481 / 1790 / 2118 s).

  | candidate | best grid point | full prefit | P' | m | i_mut |
  |---|---|---|---|---|---|
  | 3:2 outer wide (true) | 107.7 (7.5, -180) | **100.5** | 5.3103 d | 0.125 M_J | 8.6 deg |
  | 5:4 outer wide | 372.2 (13.5, 0) | 372.2 | 4.3932 d | 0.021 M_J | 13.5 deg |
  | 4:3 outer wide | 374.0 (28.5, 0) | 374.0 | 4.7015 d | 0.038 M_J | 28.5 deg (bound) |

  The true candidate gives exactly the 15-deg result (the grid points above 15 deg are all worse, 260-3500);
  the wrong candidates drift to large i_mut but stay far behind. ML: ln p = 423.85 (15 deg: 423.98),
  m_c 0.1265 M_J, P_c 5.31035 d, i_mut 8.50 deg (mirror mode). Conclusion: a 30-deg limit is safe, at ~1.7 x the
  run time (the grids double).

**MCMC on the window (2026-12-03).**
- PhotoDyn.py: group *MCMC* (walkers, auto = 4 x ndim; steps per run; *Continue the existing chain*), button
  *MCMC*. Start = the newest of `output_<mode>/start.json` and (mode ttv) `perturber_search/ml/start.json`, else
  the start file; the configuration is written with that start file (its t_start) and `mcmc` settings; run
  `photodyn2p.py config.json --mcmc --steps N --nproc P --outdir output_<mode>_mcmc`. Unticked *Continue*
  deletes `chain.h5`. MCMC settings saved with the window state; the output folders are listed.
- Fix in the core: resuming an existing `chain.h5` failed (`initial = None` -> emcee "incompatible input
  dimensions"); now `backend.get_last_sample()`. Resuming had never worked before.
- Tests (offscreen window, example_2p_hidden from the run-2 ML start, 68 walkers, 8 processes): 200 steps in
  56 s incl. ML (m_c 0.1281 +0.0055 -0.0057 M_J); continue +200 -> 400 steps; Stop after 40 s -> 569 steps kept;
  continue +100 -> 669 (m_c 0.1281 +0.0071 -0.0062); *Continue* unticked -> old chain deleted, new chain of 100.
- Regression unchanged: 325.60, -7048.98, 486.40, 407.33 (with P_c set; the example's config.json has the
  placeholder P_c = 1.0 and gives -inf), -80467.84.
- Help page: section *MCMC : the uncertainties*, reference emcee; README.
- Next: Kepler-88 with mid-times of b from exoplanetpie (made by the user).

**State at the end of 2026-12-03 (resume here).** Nothing is running. Done today: runs 1 and 2 of the plan
(both pass), MCMC on the window, the resume fix of the core, manuals, help PDF (85 pages) and a new screenshot of
the window (commits 546a644, 49a9aca). Next: the user runs Kepler-88 (b transiting, c non-transiting; Nesvorny
et al. 2013) in the exoplanetpie window on 2026-12-04, with the mid-times of b fitted in exoplanetpie from the
Kepler light curves; then check the result against the published solution (m_c ~0.67 M_J, P_c ~22.3 d) and, if
useful, an own test run (perturber search, MCMC). Later: test of the window inside exoplanetpie on Windows (Stop
via taskkill). The run outputs of 2026-12-03 are in examples_nplanet/ (not committed).

## Open problem and options (step 2b)

The prefit must search the perturber geometry without making the search space unmanageable. Options:
1. Physically motivated bounds: compact systems have small mutual inclinations. Restrict the perturber to a
   mutual inclination of at most ~15 deg relative to the transiting planet (bounds on cos i and Delta Omega,
   or a parameterisation in mutual inclination and its node angle). The no-transit condition sets the lower
   limit of the mutual inclination.
2. Staged search: a coarse grid over (cos i, Delta Omega) of the perturber; per grid point a fast prefit with
   that geometry fixed; then a full prefit around the best grid points.
3. More generations and several seeds per candidate (simple, but expensive with 12+ dimensions).
4. Use RVs more strongly (they constrain the perturber mass independently of the geometry, through m sin i).

**Steps 3-4 — exoplanetpie integration: first version (folder `exoplanetpie/`).**
- `photodyn_adapters.py`: exoplanetpie mid-time XML (only `ok = True`; error = mean of the lower and upper
  error), planet CSV (period, impact parameter from inclination and a/R*), configuration for 2-8 planets.
  Round trip: a configuration built from exoplanetpie-format files gives the same ln p as the original
  synthetic configuration (407.33).
- `PhotoDyn.py`: PySide6 module (MDI sub-window) with star, planet table, RVs, run settings; runs photodyn as a
  separate process (check, prefit + ML, perturber search) with a live log and output viewer. Tested offscreen,
  also inside a mock main window with the menu code of the patch.
- `ExoPlanetPie_photodyn.patch`: import, menu item in DashBoard, `PhotoDyn_Open`.
- Tested inside the full exoplanetpie (WSL): STEP 5 on the DashBoard, the module starts and closes correctly.
- Documentation: help page help_PhotoDyn (.ipynb/.html, exoplanetpie style, with screenshots of real output), '?'
  button on STEP 5, section '6. Photodynamical Modelling' in the overview help_ExoPlanetPie; all installed by
  install_photodyn_module.py.
- Fix for exoplanetpie itself (separate): Console.py listener threads never stopped -> hang on exit
  (fix_console_shutdown.py / Console_shutdown.patch, for P. Vuylsteke).
- Light-curve fit (photodynamical mode) on the window: choice 'What to fit', light curves downloaded by
  exoplanetpie (CSV per sector -> one segment per sector), GP per segment, rotation-period range, dilution,
  column Rp/R*, start file ('Use the last mid-time fit'); outputs separated (output_ttv/, output_photodyn/).
  Test: synthetic example 3 converted to exoplanetpie files gives the same ln p as the original
  configuration (-7048.98), also when run from the window.
- Not yet: MCMC on the window.

**State at 2026-12-12 — the module is functionally complete.**
- MCMC on the window and in the core: emcee DE/snooker moves, Laplace initialisation, *Continue* (resume a chain,
  ML skipped, walkers reseeded), automatic thinning (`thin_by`, about 25 kB per stored step), stop with SIGTERM
  -> sampling ends and the chain is analysed, stability check (two halves after burn-in: median shift < 0.3
  sigma, width ratio 0.82-1.22).
- `chain_diagnostics.py`: acceptance per block, stuck walkers, tau at increasing N, split-half test, traces,
  correlated pairs.
- MCMC in the cloud: `exoplanetpie/photodyn_cloud.py` exports a Kaggle bundle (notebook + run_cloud.py with a
  watchdog at the time limit) and imports the results; also from the command line without the window.
- `photodyn_dynamics.py` + window group *Long-term dynamics*: REBOUND integration of a solution (stability,
  MEGNO, resonant angles, TTVFast-exact Jacobi set-up).
- Help: chapter *Photodynamical Modelling* in `exoplanetpie/help/` (html, ipynb and the combined
  ExoPlanetPie_help.pdf) with a complete worked example, Kepler-88: mid-times, RVs, light curves, MCMC on
  Kaggle (54 222 steps; planets agree with Weiss et al. 2020 within 1 sigma; chain not formally converged
  because of the GP noise model), long-term dynamics and a blind perturber search that finds c.
- Runs under WSL (Linux); native Windows 11 support added the same day (WINDOWS.md), not yet tested on Windows.

## Next steps

1. Native Windows 11 version (no WSL): code changes done 2026-12-12 (see WINDOWS.md: spawn, stop file, launcher for a
   frozen .exe, TTVFast wheel workflow); first test on real Windows pending. Nested sampling (UltraNest or dynesty) as an alternative to the MCMC;
   a simpler GP noise model for the light-curve mode (shared or fixed GP parameters).
2. Finish the perturber search (step 2b above), then test on Kepler-88 (b transiting, c non-transiting;
   published solution by Nesvorny et al. 2013) with the mid-times from exoplanetpie.
3. Adapters for exoplanetpie data: mid-times XML (transit_midtime with asymmetric errors), planet CSV
   (ephemeris, inclination, a/R*, Rp/R*), stellar mass and radius (to be added to the NASA query), light curves.
4. PySide6 module "Photodynamics" in exoplanetpie (MDI sub-window; core run as a separate process).
5. GUI of photodyn itself for N planets (the current GUI shows two planet columns), documentation.

## Running the 3-planet example

    python make_nplanet_example.py                     # regenerates examples_nplanet/
    cd examples_nplanet/example_3p_2tr1nt
    python ../../photodyn2p.py config.json --start-json truth_start.json --eval-only   # ln p = 486.40
