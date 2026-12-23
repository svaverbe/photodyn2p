# The perturber search

### Finding a non-transiting planet from the transit-timing variations of a transiting one

ExoPlanetPie, module *Photodynamics* (photodyn2p, branch nplanet) · version of 23 December 2026

This document explains the perturber search completely: the physics it rests on, every step of the algorithm with its formulas and default settings, how to run it from ExoPlanetPie or from the command line, every output file and figure, a worked example with real output, and how to judge the result. It can be read on its own. The ExoPlanetPie help (chapter *Photodynamics*) gives the rest of the module.

<!-- cell -->

## Contents

1. What the search does, in one page
2. Physical background
3. The fit used in every stage
4. The algorithm step by step
5. The three kinds of fit compared
6. Running the search
7. Output files and the summary figure
8. Worked example: a planet with a hidden perturber
9. How to judge the result
10. Run time and computing
11. Troubleshooting
12. References

Appendix A: all command-line options · Appendix B: the 24 candidates of the example

<!-- cell -->

## 1. What the search does, in one page

**The problem.** A transiting planet shows transit-timing variations (TTVs): its transits come early or late by minutes to hours. The usual cause is a second planet near a mean-motion resonance. If that planet does not transit, its period is unknown, and a dynamical fit started at a wrong period cannot find it: the likelihood has many separate maxima, and a local or even a global fit only explores the neighbourhood of the period it is given.

**The idea.** Near an $a\!:\!b$ resonance the TTVs oscillate with a *super-period* $S$ that is fixed by the two periods. Measuring $S$ in the O−C of the transiting planet therefore restricts the period of the perturber to a short list of candidates: for each resonance two on the outside and two on the inside. The search fits every candidate, ranks them by the quality of the fit, and studies the best ones in depth.

**The steps.**

| step | what is done | result |
|---|---|---|
| 1. periodogram | sinusoid + linear ephemeris fitted to the mid-times, for 20 000 trial periods | the super-period $S$ (`oc_periodogram.png`) |
| 2. candidates | the periods $P'$ that give this $S$ for the resonances 2:1, 3:2, 4:3, 5:4, 3:1, 5:3 | 24 candidate periods, each with a narrow search window |
| 3. screening | a short global fit per candidate, 3 random starts, orientation of the perturber fixed, small eccentricities | a first ranking of all 24 |
| 4a. refinement (*Quick*) | a full global fit of the 2 best candidates | the best period and resonance |
| 4b. orientation search (*Thorough*) | for the 3 best: a grid of 40 orientations of the perturber's orbit, then a full fit with free orientation | period, resonance, **mass and orbit** of the perturber |
| 5. ML fit (*Thorough*) | maximum-likelihood fit of the winner | `perturber_search/ml/`: a start for the MCMC |

**What you get.** A ranking (`perturber_search.md`), a summary figure (`perturber_search.png`), the start file of the best solution (`best_start.json`) and, with *Thorough*, its maximum-likelihood fit (`ml/summary.txt`). The measure throughout is the *prefit total*, the chi-square of the fit to the mid-times (plus an RV term): lower is better.

**What it does not do.** It does not prove that the perturber exists, and it does not give uncertainties: the MCMC does that, starting from the result. It assumes the TTVs come from one perturber near one of the listed resonances; a perturber far from resonance, or two perturbers, need other methods (section 9).

<!-- cell -->

## 2. Physical background

### 2.1 TTVs near a resonance

Two planets with periods $P_\mathrm{in} < P_\mathrm{out}$ near the $a\!:\!b$ resonance ($a > b$, $P_\mathrm{out}/P_\mathrm{in} \approx a/b$) pull on each other at conjunctions that repeat at nearly the same orbital longitudes. The resonant angle $\theta = a\lambda_\mathrm{out} - b\lambda_\mathrm{in} - \ldots$ (with $\lambda$ the mean longitudes) drifts slowly, and the transit times oscillate at its frequency. Lithwick, Xie & Wu (2012) [2] showed that the TTVs are then nearly sinusoidal, with the **super-period**
$$S = \frac{1}{\left|\,a/P_\mathrm{out} - b/P_\mathrm{in}\,\right|} .$$
The closer the pair is to exact resonance, the longer $S$ and the larger the TTV amplitude. The formula is derived for first-order resonances (2:1, 3:2, 4:3, 5:4); the same beat frequency holds for the second-order resonances 3:1 and 5:3, whose TTVs are weaker for the same masses.

The **amplitude** of the TTVs of the transiting planet grows with the mass of the perturber, and also with the *free eccentricities* of both planets. The **phase** of the sinusoid depends on the eccentricity vectors. Hence the main degeneracy: a smaller mass with larger eccentricities can give the same TTVs as a larger mass with smaller eccentricities (the *mass-eccentricity degeneracy*). RVs break it, because the RV signal of the perturber depends on its mass and not on its eccentricity in the same way.

### 2.2 From the super-period to candidate periods

If the transiting planet has period $P$ and the TTVs have super-period $S$, every resonance $a\!:\!b$ allows four periods $P'$ of the perturber, two for each side:

perturber outside ($P_\mathrm{in} = P$, $P_\mathrm{out} = P'$):
$$P' = \frac{a}{b/P - 1/S} \;\text{(wide of resonance)} \qquad\text{or}\qquad P' = \frac{a}{b/P + 1/S} \;\text{(narrow)},$$

perturber inside ($P_\mathrm{in} = P'$, $P_\mathrm{out} = P$):
$$P' = \frac{b}{a/P + 1/S} \;\text{(wide)} \qquad\text{or}\qquad P' = \frac{b}{a/P - 1/S} \;\text{(narrow)}.$$

*Wide* means a period ratio $P_\mathrm{out}/P_\mathrm{in}$ just above $a/b$, *narrow* just below. Observed systems are more often wide than narrow of resonance, but the search treats both alike.

*Example.* For $P = 3.496033$ d and $S = 135.53$ d, the 3:2 resonance with an outer perturber gives $b/P = 0.572077$ d$^{-1}$ and $1/S = 0.007379$ d$^{-1}$, so $P' = 3/0.564698 = 5.3126$ d (wide) or $P' = 3/0.579456 = 5.1773$ d (narrow).

All these candidates give TTVs of the same period. They differ in the **amplitude** the TTVs reach for a plausible mass, in the **shape** of the TTVs (harmonics, the "chopping" signal at each conjunction), in the **RVs**, and in **stability** (some candidates require orbits too close together). Only a full dynamical fit uses all of this, which is why every candidate is fitted.

### 2.3 Why the orientation of the perturber's orbit matters

Transits fix the inclination of the transiting planet, but the orbit of a non-transiting perturber can be tilted in any direction by up to many degrees without ever transiting. The TTVs depend on this tilt: the mutual inclination changes the strength of the interaction at conjunctions, and the node changes where the conjunctions occur relative to the line of sight. In the example of section 8, turning the node of the perturber by half a degree shifts the predicted transit times by more than half an hour. A fit at a wrong orientation can still find the right period, but it compensates with a wrong mass and wrong eccentricities. This is why the *Thorough* search explores the orientation systematically (step 4b).

### 2.4 Mirror solutions

The transit times cannot tell on which side of the sky plane the perturber's orbit is tilted: an orbit with inclination $90^\circ + x$ and one with $90^\circ - x$ (with the corresponding node) give the same transit times to high accuracy. The search finds one of the two; both are equally good, and the mass and mutual inclination are the same.

<!-- cell -->

## 3. The fit used in every stage

Every stage of the search runs the same *prefit* of photodyn (`photodyn2p.py --prefit-only`) with a modified configuration. This section summarises what that prefit does; the ExoPlanetPie help (*How the fit works*) gives more detail.

### 3.1 The model

For a trial set of parameters the orbits of the star and all planets are integrated with **TTVFast** [1], a symplectic N-body integrator with a fixed step of 1/32 of the shortest period, in Jacobi coordinates. TTVFast returns every transit of every planet (with its time and impact parameter) and the velocity of the star at the RV times. Each observed mid-time is compared with the nearest model transit of the same planet; each RV with the model velocity, which contains the reflex motion due to all planets, including their mutual perturbations.

### 3.2 The parameters

Per planet: `log_q` (log10 of the mass ratio $m/M_\star$), `P` (osculating period at the start time), `phi` (phase of the first conjunction), `ecosw` and `esinw` ($e\cos\omega$, $e\sin\omega$). For a transiting planet the impact parameter `b`; for a non-transiting one the inclination `cosi` and the node `dOm` relative to the first planet. In the prefit the orientation of a non-transiting planet is searched in two other coordinates:

- the **mutual inclination** $i_\mathrm{mut}$: the angle between its orbit normal and that of the reference planet (the first transiting planet);
- the **tilt direction** $\psi$: where on the cone of half-opening $i_\mathrm{mut}$ around the reference normal its orbit normal lies. $\psi = 0$: $i = i_\mathrm{ref} + i_\mathrm{mut}$ with the same node; $\psi = 180^\circ$: $i = i_\mathrm{ref} - i_\mathrm{mut}$, same node; $\psi = \pm 90^\circ$: about the same inclination, node turned by about $\pm i_\mathrm{mut}$. For small angles $i - i_\mathrm{ref} \approx i_\mathrm{mut}\cos\psi$ and $(\Omega - \Omega_\mathrm{ref})\sin i_\mathrm{ref} \approx i_\mathrm{mut}\sin\psi$.

The program converts $(i_\mathrm{mut}, \psi)$ to `cosi` and `dOm` and back; the mutual inclination follows from $\cos i_\mathrm{mut} = \cos i_1\cos i_2 + \sin i_1\sin i_2\cos(\Omega_2 - \Omega_1)$.

### 3.3 The prefit total

The prefit minimises
$$\chi^2_\mathrm{prefit} = \sum_n \frac{(t_{\mathrm{obs},n} - t_{\mathrm{mod},n})^2}{\sigma_n^2 + \sigma_\mathrm{floor}^2} \;+\; \chi^2_\mathrm{RV},$$
the chi-square of all mid-times ($\sigma_\mathrm{floor}$ is the *Mid-time error floor*). With a non-transiting planet in the fit the RV term compares the measured RVs with the N-body velocity of the star,
$$\chi^2_\mathrm{RV} = \sum_n \frac{(v_{\mathrm{obs},n} - v_{\mathrm{mod},n} - \hat\gamma_{k})^2}{\sigma_n^2 + \sigma_\mathrm{s}^2},$$
with the offset $\hat\gamma_k$ of each instrument computed directly (the weighted mean of $v_\mathrm{obs} - v_\mathrm{mod}$) and a fixed jitter $\sigma_\mathrm{s}$ (*RV jitter in the search*). This $\chi^2_\mathrm{prefit}$ is the **prefit total** in the log, in `perturber_search.md` and in the figure.

A trial is **rejected** (total $10^9$) when:

- a parameter lies outside its range, or an eccentricity exceeds the search limit;
- two neighbouring planets are closer than $2\sqrt{3}$ mutual Hill radii (Gladman 1993 [7]),
$$a_2 - a_1 < 2\sqrt{3}\,R_\mathrm{H}, \qquad R_\mathrm{H} = \left(\frac{m_1 + m_2}{3M_\star}\right)^{1/3}\frac{a_1 + a_2}{2};$$
- the non-transiting perturber would transit (it is marked non-transiting, so its transits would have been seen);
- a transiting planet has fewer than 80 % of the expected transits in the model;
- the integration fails.

### 3.4 The global search: differential evolution

The prefit uses **differential evolution** (DE, Storn & Price 1997 [5]; SciPy, strategy *best1bin*). A population of $N_\mathrm{pop}$ trial solutions (the *popsize* times the number of parameters) evolves over a number of *generations*. In every generation each member $\mathbf x_j$ gets a trial vector built from the current best member and the difference of two random members,
$$\mathbf y = \mathbf x_\mathrm{best} + F\,(\mathbf x_{r_1} - \mathbf x_{r_2}),$$
mixed component by component with $\mathbf x_j$ (crossover); the trial replaces $\mathbf x_j$ only if its total is lower. Two properties matter for the search:

- **the best member is never lost**: the lowest total in the population can only go down from generation to generation. A solution placed in the initial population therefore guarantees that the final result is at least as good. The search uses this to carry the best solution of one stage into the next (section 5);
- **the initial population** is a scrambled **Sobol sequence** [6], a quasi-random set of points that covers the search box evenly. The *seed* sets the scrambling and the random choices of DE; different seeds explore differently.

After DE the best distinct solutions are **polished** with a local least-squares fit (`least_squares`, a limited number of evaluations). The lowest polished total is the result of the prefit; its parameters are written to `prefit_start.json`.

<!-- cell -->

## 4. The algorithm step by step

### Step 1: the super-period

The search takes the mid-times $t_n$ (epochs $n$, uncertainties $s_n$ including the error floor) of the transiting planet. For each trial frequency $\nu = 1/S$ it fits by weighted least squares a linear ephemeris together with a sinusoid,
$$t_n \approx T_0 + nP + A\sin(2\pi\nu t_n) + B\cos(2\pi\nu t_n),$$
and records the drop in chi-square against the linear ephemeris alone,
$$\Delta\chi^2(\nu) = \chi^2_\mathrm{lin} - \chi^2_\mathrm{lin+sin}(\nu).$$
The trial super-periods run from $4P$ to twice the time span $T$ of the mid-times, at 20 000 frequencies evenly spaced in $\nu$. The highest peak gives $S$; the periodogram is saved as `oc_periodogram.png`. With `--n-peaks k` the $k$ highest peaks are all used (each with its own candidates), and `--super-period S` overrides the periodogram.

*Precision of S.* A peak has a width of about $1/T$ in frequency, so $S$ is known to roughly $\delta S \approx S^2/T$. With $S = 135.5$ d and $T = 891$ d this is about 20 d. The windows of step 2 take this into account.

### Step 2: the candidate periods and their windows

For each resonance in `--resonances` (default 2:1 3:2 4:3 5:4 3:1 5:3) and each side in `--sides` (default outer and inner) the formulas of section 2.2 give two candidates: 6 resonances × 2 sides × 2 = **24 candidates**.

*The window.* Because $1/S$ is uncertain by about $1/T$, and $|\partial(1/S)/\partial P'| = a/P'^2$ for an outer perturber, each candidate gets the window
$$P' \pm \Delta P', \qquad \Delta P' = \max\left(f\,\frac{P'^2}{a\,T},\; 10^{-3}P'\right),$$
with $f = 2$ (`--window-factor`). Inside its window the period of the perturber is a free search parameter. For the 3:2 outer (wide) candidate of the example, $\Delta P' = 2 \times 5.3126^2 / (3 \times 891.5) = 0.0211$ d, so the window is 5.2915–5.3337 d. The period range of the perturber in the planet table is not used.

### Step 3: the screening

Every candidate gets a short prefit with a simplified configuration:

- **period** of the perturber inside the window of the candidate;
- **short search**: popsize 10 (`--screen-popsize`), 60 generations (`--screen-maxiter`), the 2 best distinct solutions polished (`--screen-top`) with at most 120 evaluations each (`--screen-polish`);
- **small eccentricity box** for all planets: $|e\cos\omega| \le 0.1$ and $|e\sin\omega| \le 0.1$ (`--screen-ecc 0.1`), with solutions above $e = 1.125 \times 0.1 = 0.1125$ rejected. Near-resonant systems usually have low eccentricities, and in a wide box a short search often lands on a wrong period where an extreme eccentricity mimics the observed TTV amplitude (the mass-eccentricity degeneracy of section 2.1). The small box prevents this;
- **fixed orientation of the perturber**: the *cos i* of the planet table and the same node as the reference planet (`--screen-geometry config`);
- the other ranges as in a normal prefit: the phase of the transiting planet within ±0.1 of a period around its linear ephemeris, the phase of the perturber over a full period, the masses over their prior range, the RV term with the N-body RVs.

A short global search depends on luck: in the example the same candidate gave totals of 481, 318 and 167 with three different seeds. Each candidate is therefore fitted with **3 seeds** (`--screen-seeds`), and the lowest total counts. All runs (24 × 3 = 72) are independent and run in parallel, one process each.

A candidate for which no seed finds any valid solution is reported as **no valid solution in the prior ranges**: every trial was rejected (section 3.3). The usual cause is a mass range that does not fit this period, for instance a lower mass limit so high that the orbits are not Hill-stable at this period ratio, or a perturber that would transit for every allowed orientation.

The **flag *e at bound*** marks a solution whose largest eccentricity exceeds 85 % of the limit of its search (above $0.85 \times 0.1125 = 0.096$ in the screening, above $0.85 \times 0.45 = 0.38$ in a full fit). Such a solution usually compensates a wrong period with an extreme orbit.

### Step 4a: the refinement (*Quick*, `--refine 2`)

The 2 best candidates of the screening get a full prefit: popsize 15 (`--refine-popsize`), 250 generations (`--refine-maxiter`), 4 solutions polished with up to 200 evaluations (`--refine-top`, `--refine-polish`), the eccentricities over their full range (default $|e\cos\omega|, |e\sin\omega| \le 0.4$, $e < 0.45$). The orientation of the perturber stays fixed as in the screening. The **best screening solution of the candidate is placed in the start population**, so the refined total is never higher than the screening total. The available processes are divided over the candidates.

### Step 4b: the orientation search (*Thorough*, `--geometry-grid 3`)

For each of the 3 best candidates of the screening:

1. **Grid.** The mutual inclination takes the centres of equal intervals between 0 and its maximum (*Maximum mutual inclination of non-transiting planets*, default 15°): for 15° the values 1.5, 4.5, 7.5, 10.5 and 13.5° (`--grid-imut`; by default intervals of at most 3°, at least 5 values). The tilt direction takes 8 values, −180, −135, …, 135° (`--grid-psi`). Together 40 grid points.
2. **Short fits per grid point.** At each point a short prefit with the orientation fixed at that point: popsize 10, 60 generations, 2 seeds (`--grid-popsize`, `--grid-maxiter`, `--grid-seeds`), the small eccentricity box of the screening (`--grid-ecc 0.1`). All 80 runs run in parallel.
3. **Full fit with free orientation.** A full prefit (popsize 15, 250 generations) with $i_\mathrm{mut}$ and $\psi$ free within their bounds and the full eccentricity range. Its start population contains the **3 best grid solutions** (`--grid-best`) and the **screening solution** of the candidate.

The grid is needed because a free search over the orientation alone tends to stall in a wrong mode: the total as a function of $(i_\mathrm{mut}, \psi)$ has several separate valleys (figure 2 in section 8). A candidate that ranked only second or third in the screening (at a wrong, fixed orientation) can win here.

Grid points where the perturber would transit for every trial give no solution; they are shown as `-` in the log and hatched in figure 2. With a transiting planet seen nearly edge-on these are the small mutual inclinations and the tilts towards $i = 90^\circ$.

### Step 5: the ranking and the maximum-likelihood fit

All candidates are sorted by their total, whatever their stage, and written to `perturber_search.md` and `.json`. The start file of the best candidate becomes `best_start.json`. With `--ml` (*Thorough*) photodyn then runs the **maximum-likelihood fit** from it (`photodyn2p.py` with `best_start.json` as start, output in `perturber_search/ml/`): a local optimisation of the full ln p, which also frees the impact parameter, $M_\star$, $R_\star$ and the RV offsets and jitters. Finally the summary figure `perturber_search.png` is drawn (section 7.3).

<!-- cell -->

## 5. The three kinds of fit compared

| | **screening** (all candidates) | **refinement** (*Quick*: the 2 best) | **orientation search** (*Thorough*: the 3 best) |
|---|---|---|---|
| question | which resonances deserve a closer look? | what is the best fit in this window? | how is the perturber's orbit tilted, and what does that do to its mass? |
| orientation of the perturber | fixed (the *cos i* of the table, same node as the transiting planet) | fixed (as in the screening) | searched: a grid of 40 fixed orientations, then free |
| eccentricities | small box: $e\cos\omega$, $e\sin\omega$ within ±0.1 | full range | small box on the grid, full range in the final fit |
| size | popsize 10, 60 generations, 3 seeds | popsize 15, 250 generations, started with the screening solution | grid: popsize 10, 60 generations, 2 seeds per point; final fit: popsize 15, 250 generations, started with the 3 best grid solutions and the screening solution |
| stage in `perturber_search.md` | *screen* | *refined* | *geometry* |
| in the figure | **screening**: hatched open bar, grey label | **FULL FIT**: solid dark-blue bar | **FULL FIT**: solid dark-blue bar |
| what its total means | an upper limit: a quick fit that can miss the best solution and cannot try another orientation | the best fit at the fixed orientation | the best fit found, orientation included |

**Why the totals can be compared.** All three use the same data and the same measure, the prefit total. Every later round has more freedom, and its start population contains the best solution of the round before; because DE never loses its best member (section 3.4), a later round can **only lower** the total of a candidate. A full fit is therefore always at least as good as the screening of the same candidate, and a screening total is an upper limit.

**Consequence for reading the ranking.** A candidate that was only screened, with a total close to that of a full fit, is not excluded: it might win if it were fitted fully too. Run the search again with more candidates in the refinement or the orientation search (command line: `--refine K` or `--geometry-grid K`), or enter its period in the planet table and run *Prefit + ML*.

**Why not fit everything fully?** One full fit with free orientation takes about as long as the screening of all 24 candidates together. The screening removes most windows cheaply; the expensive work goes to the few that remain.

*Note on versions before 23 December 2026.* The refinement and the final orientation fit did not yet start from the screening solution; a refinement could then end worse than its own screening. Section 8.6 shows such a case. Update the program if your version is older.

<!-- cell -->

## 6. Running the search

### 6.1 In ExoPlanetPie

Window *Photodynamics* of ExoPlanetPie (button *Photodynamics (photodyn)*).

**Planet table.**

- The **transiting planet**: *Transiting* ticked, its period (the mean period from the TTV module), its mid-time file (button *Mid-times XML...*, or a `.dat` file), a mass range.
- The **perturber**: a row with *Transiting* unticked and **Search P** ticked. Its period in the table is ignored. Choose:
    - *Mass unit* and a **wide mass range** (*Mass min*, *Mass max*), for instance 0.003 to 3 Mjup. The range must include all plausible masses for all candidate periods: an outer perturber at a 3:1 period ratio needs a larger mass for the same TTVs than one at 3:2. Too high a lower limit makes close candidates impossible (Hill stability) and they end with *no valid solution*;
    - **b / cos i**: the cosine of its start inclination, large enough that it does not transit at any candidate period: $|\cos i| > R_\star/a$ for the shortest candidate. 0.25 is a safe value for most compact systems. The screening and the refinement keep this inclination; the orientation search frees it.
- Exactly one perturber may have *Search P* ticked. Other planets (transiting or not, with known periods) can be in the table and are fitted along.

**Data and run settings.**

- **RV file** (optional but strongly recommended): RVs break the mass-eccentricity degeneracy and measure the mass of the perturber directly. **RV jitter in the search**: the fixed jitter of the RV term (e.g. the typical RV error).
- **Mid-time error floor [min]**: added in quadrature to each mid-time error (e.g. 0.3 min).
- **Processes**: the number of runs in parallel. The default is the number of physical cores; more than that gains little.
- **Perturber search**: *Thorough* (recommended; `--geometry-grid 3 --ml`) or *Quick* (`--refine 2`).
- **Prior ranges** (button *Edit...*): the maximum eccentricity (default 0.5) and the **maximum mutual inclination of non-transiting planets** (default 15°), which sets the range of the orientation search.
- **Work folder**: all output goes to its subfolder `perturber_search/`.

**Buttons.** First **Check ln p**: it writes the configuration and evaluates the model once, which catches errors in the input at once. Then **Perturber search**. The log shows the progress (runs done, totals per candidate, the grid tables). **Stop** ends the search and all its runs. A new search always starts afresh: results of an earlier search in the same folder are overwritten, and checkpoints of earlier runs are not resumed.

**When it is done** the window selects `perturber_search/perturber_search.png` in the file list and shows it; a double-click on any file opens it full size. Afterwards:

- *Thorough*: enter the period of the winner in the planet table (untick *Search P*) and use `perturber_search/ml/start.json` as *Start file* for further fits (MCMC, light-curve fit). The **MCMC** button also finds this file by itself.
- *Quick*: enter the period of the best candidate in the table (untick *Search P*), use `perturber_search/best_start.json` as *Start file* and run **Prefit + ML**. Its mass is not reliable (fixed orientation).

### 6.2 From the command line

The search is the script `perturber_search.py` in the photodyn folder; it needs a photodyn configuration file (ExoPlanetPie writes one, `config.json`, in the work folder at every run). From the work folder:

```
python /path/to/photodyn/perturber_search.py config.json --perturber c --geometry-grid 3 --ml --nproc 8
python /path/to/photodyn/perturber_search.py config.json --perturber c --refine 2 --nproc 8
```

The first line is *Thorough*, the second *Quick*. Appendix A lists all options. In the configuration the perturber is a planet with `"transiting": false`, a `cosi`, `mass_bounds`, `mass_unit` and `"forbid_transit": true`; its `P` is ignored. Useful variations:

- `--resonances 2:1 3:2` and `--sides outer`: fewer candidates, when other information excludes the rest;
- `--geometry-grid 5` or `--refine 4`: more candidates fitted fully, when the screening totals are close;
- `--super-period 135.5` or `--n-peaks 2`: another or a second peak of the periodogram (aliases, section 9.4);
- `--screen-geometry free`: the orientation already free in the screening (slower, noisier);
- `--transiting b`: which transiting planet's TTVs set $S$, when several have mid-times.

<!-- cell -->

## 7. Output files and the summary figure

### 7.1 The folder `perturber_search/`

| file or folder | content |
|---|---|
| `oc_periodogram.png` | the periodogram of step 1, with the chosen $S$ |
| `perturber_search.md` | the ranking as a table (below) |
| `perturber_search.json` | the same with all details: per candidate its window, totals, solution, stage, geometry, run time, output folder |
| `perturber_search.png` | the summary figure (7.3) |
| `best_start.json` | the parameters of the best candidate: a start file for photodyn |
| `candNN_<res>_<side>_<wide/narrow>_sK/` | the screening run of candidate NN with seed K (`config.json`, `prefit_results.json`, `prefit_start.json`) |
| `refineNN_.../` | the refinement runs (*Quick*) |
| `geoNN_.../grid_iX_psiY_sK/` | the grid runs of the orientation search; `grid.json` collects them |
| `geoNN_.../full/` | the final fit with free orientation |
| `ml/` | (*Thorough*) the maximum-likelihood fit: `summary.txt`, `results.json`, `start.json`, `ttv_oc.png`, `rv.png` |

### 7.2 The ranking `perturber_search.md`

| column | meaning |
|---|---|
| rank | position, lowest total first |
| resonance, side | e.g. 3:2, *outer (wide)*: perturber outside the transiting planet, period ratio just above 3/2 |
| P' [d] | the period of the perturber in the solution (inside its window) |
| prefit total | $\chi^2_\mathrm{prefit}$ of the solution: lower is better |
| Delta total | difference with rank 1 |
| mass, e | mass and largest eccentricity of the perturber in the solution |
| stage | *screen*, *refined* or *geometry* (section 5) |
| note | *e at bound* (step 3); for *geometry* the orientation found: $i_\mathrm{mut}$, $\psi$, and the corresponding cos i and node difference |

### 7.3 The summary figure `perturber_search.png`

Figure 3 in section 8 is an example. Two panels:

**(a) Ranking.** One bar per candidate (the best 12), best at the top, in the order of `perturber_search.md`. The bar length is the prefit total on a logarithmic scale (shorter is better), with the value at its end. The columns on the left: rank, kind of fit, resonance and side, period $P'$ and mass of the perturber. The two kinds of fit look different on purpose:

- **FULL FIT** — solid dark-blue bar, black label: refined or orientation searched; the total is reliable;
- **screening** — hatched open bar with a dashed outline, grey label: only the short screening fit; its total can still go down.

Further: **red text** after the total is a warning (*e at bound*; *mass at prior limit*: the mass within 2 % of an end of its range, which should then be widened); the **coloured, bold labels** are the three best different candidates whose models are drawn in (b) in the same colour. The title lists candidates without a valid solution.

**(b) O−C** of the transiting planet against its linear ephemeris (black: the observed mid-times), with the models of the three best candidates, continued two years beyond the data (grey band: prediction). Where the curves separate, new transits can decide between the candidates.

<!-- cell -->

## 8. Worked example: a planet with a hidden perturber

### 8.1 The system and the data

A synthetic system, made with photodyn itself so that the true answer is known; star of 1 $M_\odot$ and 1 $R_\odot$.

| | planet b (transiting) | planet c (hidden perturber) |
|---|---|---|
| mass | 8.0 $M_\oplus$ | 0.12 $M_\mathrm{J}$ (38 $M_\oplus$) |
| period | 3.500 d | 5.310 d (ratio 1.517: just wide of 3:2) |
| $e\cos\omega$, $e\sin\omega$ | 0.010, 0.015 ($e = 0.018$) | 0.020, −0.010 ($e = 0.022$) |
| impact parameter, inclination | $b = 0.30$, $i = 88.2^\circ$ | $b = 2.4$ (no transit), $i = 79.3^\circ$ |
| node | 0 (reference) | 2° |
| mutual inclination | | 9.1° |

Data: 90 mid-times of b over 891 days (with noise; TTV half-amplitude 52 minutes) and 30 RVs with errors of 3 m/s. The files come with photodyn: `exoplanetpie/test_data/SynthB_midtimes.xml` (mid-times in ExoPlanetPie format, 93 lines of which 90 are ticked *ok*), `examples_nplanet/example_2p_hidden/rv.dat` (RVs) and `truth.json` (the true parameters).

Settings: planet b transiting, P = 3.5, mass 0.5–300 $M_\oplus$; planet c non-transiting, *Search P*, mass 0.003–3 $M_\mathrm{J}$, cos i = 0.25; RV jitter in the search 3 m/s; error floor 0.3 min; maximum mutual inclination 15°; *Thorough*.

The output below is from a run of the Windows program (ExoPlanetPie.exe) on 16 December 2026, with 7 processes on a laptop with 4 physical cores.

### 8.2 Steps 1 and 2: super-period and candidates

The linear ephemeris gives $P = 3.496033$ d with $\chi^2_\mathrm{lin} = 47\,322.6$ for 90 points: the TTVs are obvious. The periodogram (figure 1) has one dominant peak at $S = 135.5$ d, where a sinusoid lowers $\chi^2$ by 46 704.3. The value expected from the true mean periods is 140.8 d; the difference is well within the precision $S^2/T \approx 20$ d.

![Figure 1](fig/oc_periodogram.png)

*Figure 1. `oc_periodogram.png`: drop in chi-square by a sinusoid at each trial super-period; the dotted line marks the chosen S = 135.5 d.*

This $S$ gives the 24 candidate periods of Appendix B, from 1.155 d (3:1 inside) to 10.766 d (3:1 outside). The true period, 5.310 d, lies in the window of **3:2 outer (wide)**, 5.2915–5.3337 d.

### 8.3 Step 3: the screening

The 72 runs took 2195 s (37 min). The best screening totals:

| candidate | P' [d] | best of 3 seeds | the 3 seeds | mass of c |
|---|---|---|---|---|
| 3:2 outer (wide) | 5.3071 | **167.3** | 481, 318, 167 | 0.091 $M_\mathrm{J}$ |
| 4:3 outer (wide) | 4.6988 | 383.2 | 439, 407, 383 | 0.030 $M_\mathrm{J}$ |
| 4:3 inner (narrow) | 2.6387 | 436.3 | 4862, 476, 436 | 0.017 $M_\mathrm{J}$ |
| 2:1 inner (narrow) | 1.7700 | 438.5 | 14050, 439, 438 | 0.053 $M_\mathrm{J}$ |
| 5:4 inner (narrow) | 2.8108 | 446.1 | 11185, 13760, 446 | 0.013 $M_\mathrm{J}$ |

The true candidate is already first, but with a mass 24 % too low (at the fixed, wrong orientation), and the spread of the seeds (481 to 167) shows how much a single short search depends on luck. Most other candidates are flagged *e at bound*: they need the largest eccentricity the screening allows.

### 8.4 Step 4b: the orientation search

![Figure 2](fig/geometry_grid.png)

*Figure 2. Orientation grids of the three candidates of the orientation search: per grid point the lowest prefit total of 2 short fits with the orientation fixed (number in the cell; colour: logarithmic). Hatched: no valid solution, because c would transit. White circles: the 3 best grid points, which together with the screening solution start the final fit with free orientation; star: its result. Drawn from `grid.json` of each candidate.*

For **3:2 outer (wide)** (a) the totals over the grid range from 109 to 3830: the orientation changes the quality of the fit by more than an order of magnitude. There are two separate low valleys, around $\psi = -180^\circ$ to $-135^\circ$ and around $\psi = -45^\circ$. The final fit, started from the three best grid points and the screening solution, ended at $i_\mathrm{mut} = 8.6^\circ$, $\psi = -19^\circ$, with total **100.6** and mass 0.126 $M_\mathrm{J}$. For the two other candidates (b, c) no grid point comes below 360; their final totals are 347.9 and 390.4 (the latter with *e at bound*, $e = 0.43$). The three grids took 22, 22 and 17 minutes, the final fits 5, 3 and 3 minutes.

The row $i_\mathrm{mut} = 1.5^\circ$ is empty for every candidate: b is seen almost edge-on ($i = 88.2^\circ$), so c in nearly the same plane would transit. The columns $\psi = \pm 90^\circ$ are empty at every $i_\mathrm{mut}$: these tilts turn the orbit in the plane of the sky and keep $i \approx 88^\circ$. Tilts towards $i = 90^\circ$ ($\psi$ near 0) are empty at small $i_\mathrm{mut}$ for the same reason.

### 8.5 The result

![Figure 3](fig/perturber_search.png)

*Figure 3. `perturber_search.png` of the example: (a) ranking of the best 12 of the 24 candidates; (b) O−C of b with the models of the three best candidates and a two-year prediction.*

The ranking (`perturber_search.md`, first lines):

| rank | resonance | side | P' [d] | total | Δ total | mass | e | stage | note |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 3:2 | outer (wide) | 5.3099 | 100.6 | 0.0 | 0.126 Mjup | 0.013 | geometry | i_mut 8.6, psi −19 deg |
| 2 | 4:3 | outer (wide) | 4.6964 | 347.9 | 247.3 | 0.0406 Mjup | 0.178 | geometry | i_mut 11.7, psi −174 deg |
| 3 | 4:3 | inner (narrow) | 2.6384 | 390.4 | 289.8 | 0.0225 Mjup | 0.428 | geometry | e at bound; i_mut 15.0, psi −121 deg |
| 4 | 2:1 | inner (narrow) | 1.7700 | 438.5 | 337.9 | 0.0528 Mjup | 0.112 | screen | e at bound |
| 5 | 5:4 | inner (narrow) | 2.8108 | 446.1 | 345.5 | 0.0128 Mjup | 0.044 | screen | |

The winner is clear: 247 units of chi-square ahead of the next full fit, for 90 mid-times and 30 RVs. In figure 3b all three models fit the observed O−C closely by eye, which shows why the TTV period alone cannot decide; the differences lie in the details and in the RVs, and they grow in the prediction.

The maximum-likelihood fit of the winner (`ml/summary.txt`), against the truth:

| | ML fit | true |
|---|---|---|
| ln p | 423.86 | |
| mid-times of b | rms 1.48 min, $\chi^2 = 83.7$ (90 points) | |
| $M_\star$, $R_\star$ | 0.9998 $M_\odot$, 0.9993 $R_\odot$ | 1, 1 |
| **mass of c** | **0.130 $M_\mathrm{J}$** | 0.12 |
| period of c (osculating) | 5.30985 d | 5.310 |
| e of c | 0.001 | 0.022 |
| inclination of c | 96.1° | 79.3° (mirror: 100.7°) |
| mutual inclination b–c | 8.4° | 9.1° |
| mass of b | 6.28 $M_\oplus$ | 8.0 |
| e of b | 0.026 | 0.018 |
| impact parameter of b | 0.301 | 0.30 |
| TTV half-amplitude of b | 51.7 min | 51.5 min |
| RV semi-amplitudes K (b, c) | 2.64, 15.09 m/s | |

![Figure 4](fig/ttv_oc.png)

*Figure 4. `ml/ttv_oc.png`: O−C of b against the mean ephemeris of the model, with the ML model.*

![Figure 5](fig/rv.png)

*Figure 5. `ml/rv.png`: the RVs with the N-body model of the ML fit (top) and the residuals (bottom).*

**Discussion.** The search finds the right resonance and the period of c to 0.0002 d. The mass of c is 9 % above the true value; the mutual inclination is recovered to 0.7°, but on the other side of the sky plane (a mirror solution, section 2.4). The mass of b (6.3 against 8.0 $M_\oplus$) is the least certain number: only the RVs depend on it directly, and its RV semi-amplitude (2.6 m/s) is below the RV errors (3 m/s); with 30 RVs it is measured to roughly $\sigma_\mathrm{RV}\sqrt{2/N} \approx 0.8$ m/s, about 30 % of the signal, so the difference is about one standard deviation. The small eccentricities are poorly determined; the TTVs constrain mainly the difference of the eccentricity vectors. An MCMC from `ml/start.json` gives these uncertainties properly.

Total run time: 1 h 50 min (17:43 to 19:33).

### 8.6 The same data with *Quick*, and why the seeding matters

A *Quick* run on the same data with the program version of 16 December (before the refinement started from the screening solution) refined the two best screening candidates:

| candidate | screening | refinement (not seeded) |
|---|---|---|
| 3:2 outer (wide) — the true one | 167.3 | 451.2 (*e at bound*) |
| 4:3 outer (wide) | 383.2 | 365.0 |

The fresh refinement of the true candidate did not find the valley the screening had found, ended *worse* than its own screening, and the wrong candidate 4:3 came out on top. Since 23 December the refinement starts with the screening solution in its population and can only improve on it (section 5): 3:2 then stays at 167.3 or lower and wins. Two lessons remain valid: a single global search can miss the right valley, and with a fixed orientation the mass is not reliable (0.091 $M_\mathrm{J}$ in the screening against 0.12 true). Use *Thorough* when the perturber itself matters.

<!-- cell -->

## 9. How to judge the result

### 9.1 Is the winner clear?

Compare the totals of **full fits** (stage *refined* or *geometry*) with each other. For a correct model the total is roughly the number of data points (here 120: 90 mid-times + 30 RVs; the winner has 100.6). Differences:

- a few units: not decisive; treat the candidates as equivalent and use the MCMC, the stability and new data to decide;
- tens to hundreds: decisive (the example: 247).

A **screening** total is an upper limit. If a screened candidate lies within some tens of the best full fit, fit it fully as well (section 5) before excluding it.

### 9.2 Warnings

- **e at bound**: the solution needs an eccentricity at the edge of its search range. Usually a wrong period compensated by an extreme orbit; be suspicious, especially of a winner with this flag.
- **mass at prior limit** (figure): the mass lies at an end of its range. Widen the range and run again; otherwise the candidate is judged at an artificial mass.
- **no valid solution** (log, figure title): every trial was rejected for this period, usually because the mass range makes the orbits Hill-unstable or because c would transit at every allowed orientation. Check the mass range when this happens for many candidates: a lower mass limit of 1 $M_\mathrm{J}$, for instance, excludes the close resonances 4:3 and 5:4 for a planet of a few days.
- **total near the number of points for several candidates**: the data do not discriminate; more mid-times, a longer baseline or RVs are needed.

### 9.3 Checks after the search

1. **ML fit**: does the O−C model follow the data without systematic residuals (`ml/ttv_oc.png`)? Are the RV residuals at the level of the errors (`ml/rv.png`)?
2. **Plausibility**: mass, eccentricities and mutual inclination physically reasonable? Is the mass compatible with the RV semi-amplitude?
3. **MCMC** from `ml/start.json` for the uncertainties (button *MCMC*).
4. **Long-term dynamics** (button *Long-term dynamics*): is the solution stable over $10^5$–$10^6$ years (MEGNO)?
5. **Prediction**: where the models of the best candidates separate (figure 3b), new transit times decide. Plan observations there.

### 9.4 Limitations

- **One perturber, near a listed resonance.** A perturber far from resonance gives weak, non-sinusoidal TTVs that the super-period method does not describe; add other resonances with `--resonances` or fit candidate periods directly with *Prefit + ML*.
- **Aliases of S.** With sparse or seasonal data (e.g. TESS sectors a year apart), the periodogram can have aliases of similar height. Look at `oc_periodogram.png`; use `--n-peaks 2` (candidates for both peaks) or `--super-period`.
- **A super-period longer than the data.** If the O−C shows less than one full cycle, $S$ is poorly determined and the windows can miss the true period. The periodogram runs up to $2T$; treat such results as tentative.
- **Chopping-dominated TTVs.** For a perturber far from resonance but massive, short-term "chopping" at each conjunction can dominate; the search may still find it, since every candidate is fitted with the full N-body model, but the candidate list need not contain the right period.
- **Mirror solutions** (section 2.4): both are equally valid.

<!-- cell -->

## 10. Run time and computing

The run time is dominated by the number of N-body integrations: proportional to the number of candidates, seeds, population size and generations, and to the length of the data span (integration time) divided by the period of the innermost planet (step size). It scales roughly with 1 / *Processes* up to the number of physical cores.

| example (90 mid-times, 30 RVs, 891 d) | screening | per orientation grid | per final fit | ML fit | total |
|---|---|---|---|---|---|
| Windows program, 7 processes, 4-core laptop | 37 min | 17–22 min | 3–5 min | ~1 min | 1 h 50 min (*Thorough*) |
| Linux / WSL, 8 cores (ExoPlanetPie help) | 46 min | ~35 min with its final fit | | 2 min | ~2.5 h (*Thorough*), ~1 h (*Quick*) |

Practical points:

- Leave the computer on during a *Thorough* search (and, under WSL, the terminal open). Sleep or a closed lid stops the runs.
- **Stop** ends all runs cleanly. A new search starts from scratch; partial results of a stopped search are not reused.
- Under Windows the search runs in the Windows program or under WSL (Ubuntu; installation: `WSL_INSTALL.md`); the results agree.
- For many targets the work can be moved to a cloud machine with the command-line version (section 6.2).

<!-- cell -->

## 11. Troubleshooting

| symptom | cause and remedy |
|---|---|
| all candidates abort at once after the start (Windows, program from a venv) | the runs checked their parent process wrongly under the Windows Python launcher; fixed on 23 December 2026 (update `photodyn2p.py`) |
| many candidates *FAILED* / *no valid solution* | the mass range of the perturber does not allow these periods (e.g. a lower limit of 1 $M_\mathrm{J}$); widen it |
| `prefit: the initial population has identical members` | the frozen Windows program lacks SciPy's Sobol data (`_sobol_direction_numbers.npz`); rebuild with the current build script |
| `Tick 'Search P' for exactly one non-transiting perturber.` | exactly one non-transiting planet must have *Search P* ticked |
| `--perturber must name a non-transiting planet` | command line: the name after `--perturber` is not a non-transiting planet of the configuration |
| the winner has *e at bound* | the right period may not be among the candidates, or the eccentricity range is too narrow; check the periodogram for aliases and the prior ranges |
| the totals of all candidates are close | the data do not discriminate (short baseline, few mid-times, no RVs); fit more candidates fully and wait for new data |
| no figure `perturber_search.png` | the figure is drawn at the very end; a stopped search has none. Errors in drawing are reported in the log and do not affect the ranking |

The complete log of every run in a work folder is in `photodyn_log.txt`.

<!-- cell -->

## 12. References

[1] Deck K. M., Agol E., Holman M. J., Nesvorný D., 2014, ApJ 787, 132: TTVFast, a fast and accurate code for transit timing inversion problems.

[2] Lithwick Y., Xie J., Wu Y., 2012, ApJ 761, 122: extracting planet mass and eccentricity from TTV data (super-period, free eccentricity).

[3] photodyn2p: https://github.com/svaverbe/photodyn2p (branch nplanet); user manual `photodyn2p_manual.pdf`; ExoPlanetPie help, chapter *Photodynamics*.

[4] Foreman-Mackey D., Hogg D. W., Lang D., Goodman J., 2013, PASP 125, 306: emcee (the MCMC).

[5] Storn R., Price K., 1997, J. Global Optim. 11, 341: differential evolution.

[6] Sobol' I. M., 1967, USSR Comput. Math. Math. Phys. 7(4), 86: Sobol sequences.

[7] Gladman B., 1993, Icarus 106, 247: dynamics of systems of two close planets (Hill stability, $2\sqrt3$ mutual Hill radii).

<!-- cell -->

## Appendix A: all command-line options of `perturber_search.py`

| option | default | meaning |
|---|---|---|
| `config` | | photodyn configuration (JSON) with the transiting planet(s) and the perturber |
| `--perturber NAME` | (required) | the non-transiting planet whose period is searched |
| `--transiting NAME` | first transiting planet with mid-times | the planet whose TTVs give $S$ |
| `--resonances` | 2:1 3:2 4:3 5:4 3:1 5:3 | resonances to consider |
| `--sides` | outer inner | perturber outside and/or inside the transiting planet |
| `--super-period S` | from the periodogram | use this $S$ [d] |
| `--n-peaks K` | 1 | use the K highest periodogram peaks as $S$ |
| `--window-factor f` | 2.0 | half-width of the window in units of $P'^2/(aT)$ |
| `--screen-popsize`, `--screen-maxiter` | 10, 60 | size of the screening fits |
| `--screen-top`, `--screen-polish` | 2, 120 | solutions polished, evaluations each |
| `--screen-seeds` | 3 | seeds per candidate; the best counts |
| `--screen-ecc` | 0.1 | eccentricity box of the screening: $e\cos\omega$ and $e\sin\omega$ within ± this value (0: as configured) |
| `--screen-geometry` | config | orientation of the perturber in screening and refinement: `config` (cos i of the table, same node), `free`, or `I_MUT,PSI` |
| `--refine K` | 0 (*Quick*: 2) | full prefit of the K best candidates |
| `--refine-only` | off | skip the screening; take it from `perturber_search.json` |
| `--refine-popsize`, `--refine-maxiter` | 15, 250 | size of the full fits (refinement and final orientation fit) |
| `--refine-top`, `--refine-polish` | 4, 200 | solutions polished, evaluations each |
| `--geometry-grid K` | 0 (*Thorough*: 3) | orientation search for the K best candidates |
| `--grid-imut N` | intervals ≤ 3°, at least 5 | number of mutual-inclination values |
| `--grid-psi N` | 8 | number of tilt directions over 360° |
| `--grid-popsize`, `--grid-maxiter` | 10, 60 | size of the grid fits |
| `--grid-top`, `--grid-polish` | 2, 120 | solutions polished, evaluations each |
| `--grid-seeds` | 2 | seeds per grid point |
| `--grid-best` | 3 | grid solutions that start the final fit |
| `--grid-ecc` | 0.1 | eccentricity box of the grid fits |
| `--ml` | off (*Thorough*: on) | maximum-likelihood fit of the winner in `ml/` |
| `--seed` | 1 | first seed |
| `--nproc` | 4 (GUI: *Processes*) | runs in parallel |
| `--outdir` | perturber_search | output folder |

<!-- cell -->

## Appendix B: the 24 candidates of the example

$P = 3.496033$ d, $S = 135.5$ d, $T = 891$ d. Screening totals: best of 3 seeds (run of 16 December 2026).

| # | resonance | side | P' [d] | window [d] | screening total | flag |
|---|---|---|---|---|---|---|
| 0 | 3:1 | inner wide | 1.1554 | 1.1543–1.1566 | 1560.7 | e at bound |
| 1 | 3:1 | inner narrow | 1.1755 | 1.1743–1.1766 | 988.0 | e at bound |
| 2 | 2:1 | inner wide | 1.7258 | 1.7224–1.7291 | 545.6 | e at bound |
| 3 | 2:1 | inner narrow | 1.7709 | 1.7673–1.7744 | 438.5 | e at bound |
| 4 | 5:3 | inner wide | 2.0869 | 2.0848–2.0889 | 691.8 | e at bound |
| 5 | 5:3 | inner narrow | 2.1085 | 2.1064–2.1106 | 478.5 | e at bound |
| 6 | 3:2 | inner wide | 2.3108 | 2.3068–2.3148 | 478.1 | e at bound |
| 7 | 3:2 | inner narrow | 2.3509 | 2.3468–2.3550 | 3453.9 | e at bound |
| 8 | 4:3 | inner wide | 2.6052 | 2.6014–2.6090 | 453.7 | e at bound |
| 9 | 4:3 | inner narrow | 2.6390 | 2.6351–2.6430 | 436.3 | e at bound |
| 10 | 5:4 | inner wide | 2.7825 | 2.7790–2.7859 | 469.9 | e at bound |
| 11 | 5:4 | inner narrow | 2.8113 | 2.8078–2.8149 | 446.1 | |
| 12 | 5:4 | outer narrow | 4.3420 | 4.3336–4.3505 | 905.0 | e at bound |
| 13 | 5:4 | outer wide | 4.3984 | 4.3897–4.4071 | 579.9 | |
| 14 | 4:3 | outer narrow | 4.6216 | 4.6097–4.6336 | 626.0 | e at bound |
| 15 | 4:3 | outer wide | 4.7018 | 4.6894–4.7142 | 383.2 | (fitted further) |
| 16 | 3:2 | outer narrow | 5.1773 | 5.1572–5.1973 | 638.4 | |
| **17** | **3:2** | **outer wide** | **5.3126** | **5.2915–5.3337** | **167.3** | (fitted further) |
| 18 | 5:3 | outer narrow | 5.7770 | 5.7621–5.7920 | 1078.4 | e at bound |
| 19 | 5:3 | outer wide | 5.8773 | 5.8618–5.8928 | 472.3 | e at bound |
| 20 | 2:1 | outer narrow | 6.8162 | 6.7641–6.8684 | 752.3 | e at bound |
| 21 | 2:1 | outer wide | 7.1772 | 7.1194–7.2350 | 616.1 | |
| 22 | 3:1 | outer narrow | 10.2244 | 10.1462–10.3025 | 3951.5 | e at bound |
| 23 | 3:1 | outer wide | 10.7658 | 10.6791–10.8525 | 6439.0 | e at bound |

The flag is that of the screening solution (largest eccentricity of b or c above 0.096); for the candidates that were fitted further it is not recorded separately. The true period of c, 5.310 d, lies in the window of candidate 17.
