# Study design: is the Texas Ogallala in GMA 2 on track, and how much monitoring does it take to know?

Status: written before any model was fitted (2026-11-12). Changes after that date are listed at
the end with the reason.

## 1. Why this study

Groundwater conservation districts in Texas manage aquifers against **desired future
conditions (DFCs)**. Districts in each groundwater management area (GMA) adopt them every five
years, and TWDB turns them into the pumping volumes used in planning. A DFC is a legal target
with a number, an area and a deadline, which gives the study a decision to inform rather than
only a map to draw.

GMA 2 (Southern High Plains, 23 counties, seven districts) suits a decisive analysis:

- The aquifer (Ogallala with the Edwards-Trinity (High Plains)) is a single unconfined unit,
  so water levels are not confounded by layering and screen depth the way they are in a
  confined, multi-layer aquifer.
- The network is dense and measured every winter. In the TWDB Groundwater Database, 1,580 to
  1,930 Ogallala wells in GMA 2 have a publishable winter (December to March) measurement in
  every year from 2000 to 2026; 1,756 wells have 15 or more winters since 2000 and 1,400 have
  20 or more (checked 2026-11-12).
- The DFC is a single number with a published interim path (below).

## 2. The decision target (from the GMA 2 explanatory report, 2026 draft 1)

- **DFC (proposed March 25, 2026, Scenario 23):** "A GMA 2 wide average drawdown of 23 feet
  between 2020 and 2080" for the Ogallala and Edwards-Trinity (High Plains) aquifers. Final
  adoption is to be confirmed; earlier DFCs were 23 to 27 ft from end-2012 to 2070 (adopted
  October 19, 2016) and 28 ft to 2080 (2021; the HPWD page and the 2026 report disagree on its
  start year, 2013 vs 2020).
- **Definition:** drawdown is averaged over **all active cells of the High Plains Aquifer
  System groundwater availability model (HPAS)** in the unit (county, district or GMA), not over
  the official aquifer boundary (Technical Memorandum 20-01, as cited in the report).
- **Interim path:** the report's Table 1 gives simulated average drawdown from 2020 by decade
  for each county and for GMA 2: 8 ft by 2030, 13 by 2040, 17 by 2050, 20 by 2060, 21 by 2070,
  23 by 2080 for GMA 2. Districts compare monitoring data with these model results in their
  management plans.

**Benchmark used here:** the Scenario 23 path, linearly interpolated within each decade, gives
the expected drawdown in each year since 2020 (GMA 2: 0.8 ft per year to 2030). Linear
interpolation within a decade is an assumption; the decadal values are not.

## 3. Questions

| | Question | Reported as |
|---|---|---|
| Q1 | Is measured drawdown since 2020 in GMA 2, and in each county, at or below the DFC path? | Area-averaged drawdown from winter 2021 (end-2020 conditions) to the latest winter, with a 90% credible interval, and P(drawdown <= path value) |
| Q2 | Where is decline concentrated? | Map of decline rate (ft/yr) with uncertainty; P(rate > 1 ft/yr) by 10 km cell and by county |
| Q3 | How many measured wells a year are needed to make the Q1 call reliably, and does choosing which wells to measure adaptively beat a fixed network? | Smallest annual budget that reproduces the full-network answer (criteria in section 6), by strategy |

A Q1 answer is called **decisive** if P(on path) < 0.10 or > 0.90, and **undetermined**
otherwise. Undetermined is a valid outcome; Q3 then says what would resolve it.

## 4. Data

- Water levels: TWDB Groundwater Database (`WaterLevelsDownloads.csv`, `WellDataDownloads.csv`),
  wells with `GMA` = 2 and `Aquifer` in {Ogallala, Edwards-Trinity (High Plains),
  Ogallala/Edwards-Trinity (High Plains)}; status Publishable; winter window December to March,
  labelled by the January year; 2000 to 2026.
- Area for averaging: the Ogallala and Edwards-Trinity (High Plains) outlines (TWDB major and
  minor aquifer files) within the GMA 2 counties, as a stand-in for the active HPAS cells; the
  difference is reported.
- County boundaries: US Census cartographic boundary files.
- Location check: USGS 3DEP elevation (as in the existing pipeline).
- Owner and driller names are dropped on read and never written.

## 5. Model

*Superseded on 2026-11-13 by a model of changes; see "Changes after 2026-11-12" below.*

Water level of well *i* in winter *t*:

    y_it = a_i + b(s_i) * (t - t0) + u_t(s_i) + e_it

- `a_i`: well offset (random intercept). Absorbs everything specific to a well (land-surface
  datum, local conditions), so the model learns change, not absolute level.
- `b(s)`: spatially varying decline rate, a Gaussian process (Hilbert-space approximation, as
  already used in the repository's PyMC model).
- `u_t(s)`: year-specific spatial anomaly (drought years, incomplete recovery from irrigation
  pumping), a Gaussian process per winter sharing one set of hyperparameters.
- `e_it`: measurement error, Student-t, scale by measurement method.
- Quantity of interest: the area average of `b(s) * (t - t0) + u_t(s) - u_t0(s)` over the
  averaging area, from posterior draws, so declustering is automatic.

Workflow: prior predictive checks; convergence (R-hat <= 1.01, effective sample size >= 400,
no divergences after reparameterization); posterior predictive checks; PSIS-LOO.

If the full model is too slow, the fallback is a two-stage model: per-well changes from the
panel, then a spatial model of those changes. The fallback is stated in the results if used.

## 6. Validation and success criteria (fixed before fitting)

**V1. Forward test.** Fit on winters through 2019; predict winters 2020 to 2026 at every well
measured then. Baselines: (a) per-well linear trend, (b) per-well last value, (c) the simple
average of measured changes that districts publish, applied to each well.
- Pass: 90% predictive intervals cover between 0.85 and 0.95 of held-out measurements, and
  CRPS is at least 10% lower than the best baseline.

**V2. Spatial block CV** (50 km blocks) of the decline rate map.
- Pass: 90% coverage between 0.85 and 0.95.

**V3. Independent cross-checks.** Compare GMA 2 and county drawdown with the Scenario 23
path and, where available, published district averages. Differences are reported, not tuned
away.

**V4. Sensitivity.** Wells that stop being measured after a falling trend (possibly dry) are
imputed as at or below their last level, and Q1 is recomputed. Q1 is also recomputed with the
2016 DFC (2012 baseline) for comparison.

**V5. Monitoring replay (Q3).** For each winter from 2006, a strategy chooses which N wells to
"measure" using only data from earlier winters; the model is updated with the chosen wells'
real values; the next winter repeats. Every network well was in fact measured, so each choice
can be scored against the full-network answer.
- Strategies: random; a fixed spatially balanced subset; longest records; adaptive greedy
  (choose the wells that most reduce the posterior variance of the Q1 quantity).
- Budgets N: 100, 200, 400 and 800 wells a year (the full network is about 1,800).
- Metrics: absolute error of the GMA 2 drawdown against the full-network posterior mean; ratio
  of posterior SDs; agreement of the Q1 call over 2021 to 2026.
- A budget is **sufficient** if the drawdown error is within 1 ft, the SD ratio is at most 1.5,
  and the Q1 call agrees in at least 95% of replicates.
- Adaptive greedy is claimed to **beat** another strategy only if its paired advantage exceeds
  two standard errors across replicates.

## 7. Stop rules

- If quality control leaves fewer than 800 wells with 15 or more winters, revisit the design
  before modelling.
- If the model fails the convergence criteria after reparameterization, use the two-stage
  fallback.
- If V1 fails, Q1 and Q2 are reported with that failure stated, and V5 claims wait until it is
  fixed.

## 8. Deliverables

1. Q1: GMA 2 and county drawdown since 2020 against the DFC path, with probabilities.
2. Q2: decline-rate map and county table.
3. Q3: wells needed per year and the comparison of strategies.
4. Validation results against every criterion above, pass or fail.
5. Reproducible pipeline (`make` targets), tests, and continuous integration.

## Sources

- GMA 2 explanatory report for the 2026 DFCs (draft 1), W. R. Hutchison:
  https://gma2.hpwd.org/files/archives/2026/ExplanatoryReport.pdf
- TWDB summary of the 2016 GMA 2 DFC:
  https://www.twdb.texas.gov/groundwater/dfc/docs/summary/GMA2_DFC_2016.pdf
- GMA 2 and HPWD DFC pages: https://gma2.hpwd.org/ and https://hpwd.org/dfcs
- HPAS groundwater availability model (Deeds and Jigmond, 2015):
  https://www.twdb.texas.gov/groundwater/models/gam/hpas/HPAS_GAM_Numerical_Report.pdf

## Changes after 2026-11-12

### 2026-11-13: level model failed V1; replaced by a change model

**What happened.** The model in section 5 (levels with a per-well offset and linear trend)
was fitted to winters 2000-2019 and scored on 2020-2026 (11,392 readings, 1,831 wells). It
failed both V1 criteria: CRPS 3.16 ft against 2.29 ft for the best baseline (last value +
mean annual change), and 90% coverage 0.70. It was worse even one winter ahead (CRPS 2.01
against 1.03), and its per-well terms did not converge (R-hat up to 1.74, ESS 6). The full
output is kept in `results/ogallala_gma2/v1_level_model/`.

**Why.** Departures of a well from its own straight-line trend persist: the median lag-1
autocorrelation of those residuals is 0.51 (1,660 wells with 12 or more winters, 2000-2019),
so the level model forecasts from the line and ignores where the well now stands. Annual
changes are close to uncorrelated (median lag-1 autocorrelation -0.16).

**Change.** The model is now fitted to each well's changes between consecutive measured
winters (gaps up to 4 winters); see the docstring of `src/aquifer_monitoring/trend.py`. It
keeps the spatial decline-rate field, the per-well rate deviation, the region-wide and
spatial year terms and Student-t errors, drops the per-well offset, adds a linear change in
the regional rate over time (`b1`), and splits the error into reading error and per-year
process noise. A forecast is the well's last reading plus the predicted change. The DFC
quantity (area-average drawdown) is unchanged. The V5 surrogate was changed to match.

**Effect on the test.** V1 on 2020-2026 has now been seen, so passing it again is weaker
evidence. Criteria are unchanged, and an extra forward test is added that the change model
was not tuned against: **V1b**, fit on winters 2000-2013 and score 2014-2019, with the same
criteria as V1. Both must pass. The change model was checked once, on a 500-well subset
with short chains, before the full runs; that check scored 2020-2026 and is not counted.

### 2026-11-13: V1b result (change model)

V1b (fit 2000-2013, score 2014-2019) **fails the CRPS criterion**: CRPS 2.516 against 2.534
for the best baseline there (last value, random walk), 0.7% better where 10% is required.
Coverage passes (0.878). The model is clearly better one and two winters ahead (0.99 against
1.35 and 1.44 against 1.99) and worse four to six winters ahead (2.92 to 4.01 against 2.81 to
3.68), where its 90% coverage falls to 0.82-0.86. The raw mean annual change of panel wells
was -0.90 ft over 2001-2013 and -0.43 ft over 2014-2019 (wet winters 2015-2017), so the
model carried a decline rate forward that the next six years did not follow. Its year terms
are independent from year to year, so it does not represent multi-year wet or dry spells and
its long-horizon intervals are too narrow. Under section 7, V1 counts as failed: Q1 and Q2
are reported with this stated, and V5 claims are provisional. No change was made in
response; any further change would need a forecast window not yet used.

### 2026-11-13: V5 surrogate made robust and batched

Before V5 was run, the surrogate's full-network answer was checked against the MCMC fit, as
section 6 requires. With Gaussian errors it gave 3.30 +/- 0.08 ft against the MCMC 2.95 ft
(2.81-3.10): outlier readings, which the MCMC model's Student-t error (nu about 1.8)
discounts, pulled it toward the raw well mean. The surrogate now writes the Student-t error
as a scale mixture, with each change's weight set to its expectation given the residual from
the full MCMC fit (`replay.py`, module docstring), and gives 3.05 +/- 0.07 ft, inside the
MCMC interval. The weights come from the full fit, so the replay knows in advance which
readings are outliers; strategies do not use the weights to choose wells. The replay also
now conditions on all changes in a winter at once (same result, much faster) and computes
the shared history before 2006 once.

### 2026-11-13: posterior predictive checks and PSIS-LOO (section 5 workflow)

Run on the full fit after all validation steps (`ppc.py`). The regional year signal is
reproduced and residuals in the Q1 winters average zero, but the noise between wells is not
constant: it is smaller after 2014 than before, and larger in the southern counties, while
the model has one noise scale. PSIS-LOO is reliable (one Pareto k above 0.7). No change was
made. A version with noise scales by period and region would be a new model and would need
the forecast tests repeated on a window not yet used.

### 2026-11-13: noise scale varying by winter and district (model B, after seeing results)

The posterior predictive checks above showed one noise scale is wrong. The model was
refitted with the scale multiplied by exp(a_t + g_district): a_t a centred Gaussian random
walk over winters (step SD tau_a ~ HalfNormal(0.2)), g a centred effect per groundwater
district (SD tau_g ~ HalfNormal(0.5)); `trend.noise: varying` in the config. Districts come
from the TWDB well record. Forecasts beyond the last fitted winter continue the random walk.
The replay surrogate uses the posterior-mean multipliers.

This is a change made after seeing the results, and no unused forecast window remains to
test it on; the V1, V1b, V2, V4 and V5 checks were rerun under it and are reported against
the constant-noise model, which is kept as model A (results in
`results/ogallala_gma2/model_a_constant_noise/`). Model B is the primary model because its
paired PSIS-LOO is better by 1,745 log units (SE 64) and its in-sample 90% coverage is
0.89-0.90 in every period instead of 0.86-0.93. Q1 moves from 2.95 to 2.98 ft and keeps its
call; among counties only Gaines changes (beyond path, P = 0.04, to undetermined, P = 0.13).

Drawbacks, recorded here so they are not lost: the change was chosen from checks on the same
data it is judged on; on the only held-back window (V1b, 2014-2019) model B's CRPS is
slightly worse than model A's (2.559 vs 2.516), so the case for it is in-sample; the
district effects mix measurement practice with geography and local pumping; the Gaines call
and the V5 greedy-over-random result change with the noise model and are therefore fragile;
model B samples slightly worse (4 divergences, min ESS 424). Side-by-side table and full
list: RESULTS.md, "Before and after the refit".

### 2026-11-14: blind forecast of winter 2027 (pre-registered test of model B)

Because model B was chosen after its checks were seen, the only clean test left is data
that did not exist when it was chosen. On 2026-11-14, before any winter-2027 reading
(December 2026 to March 2027) was taken, both models and the four V1 baselines forecast the
winter-2027 water level of the 1,923 wells last measured in 2023-2026, and the GMA-wide
drawdown from winter 2021 to 2027 (`src/aquifer_monitoring/forecast.py`,
`results/ogallala_gma2/forecast_2027/`). The draws file's SHA-256 is recorded in
`forecast.json` (e7620cdc...920071) and the commit that adds it fixes the issue date.

Scoring rules, fixed now: CRPS of the elevation averaged over wells measured in winter 2027,
and 90% coverage. Model B is better than model A if its mean CRPS is lower by more than two
standard errors of the paired per-well difference, worse if higher by more than two,
otherwise a tie. Each model passes against the baselines on the V1 criteria (CRPS at least
10% below the best baseline, coverage 0.85-0.95). The GMA-wide forecast (model A 3.53 ft,
90% interval 2.58-4.44; model B 3.54 ft, 2.60-4.48; DFC path 4.8 ft) is compared with a
refit including 2027 and reported without a pass mark. Run `make gma2 STEPS=score` once
winter 2027 is in the TWDB database (it re-downloads the TWDB files and builds the panel in
a separate folder with the same QA). Neither the forecast nor the rules may be changed
after issue; a second forecast would be a new, separately dated file.
