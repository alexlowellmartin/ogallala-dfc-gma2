# Is GMA 2 on its desired-future-condition path? Results

Study design, criteria and every deviation: [DESIGN.md](DESIGN.md). Numbers below are read
from the files in `results/ogallala_gma2/`.

## Answer

**From winter 2021 to winter 2026 the Ogallala in GMA 2 drew down 2.98 ft on average (90%
credible interval 2.84-3.11 ft). The 2026 desired future condition (DFC) path allows 4.0 ft
by then (8 ft by 2030, linear within the decade). The probability that drawdown is at or
below the path is above 0.999: on path, decisively.**

![GMA 2 trajectory](../results/ogallala_gma2/figures/q1_trajectory.png)

| Winter | DFC path (ft) | Estimated drawdown (ft) | 90% interval |
|---:|---:|---:|---|
| 2022 | 0.8 | 0.48 | 0.43-0.53 |
| 2023 | 1.6 | 1.09 | 1.01-1.17 |
| 2024 | 2.4 | 1.85 | 1.76-1.95 |
| 2025 | 3.2 | 2.49 | 2.37-2.60 |
| 2026 | 4.0 | 2.98 | 2.84-3.11 |

These numbers come from model B, whose noise scale varies by winter and by groundwater
district. It replaced the constant-noise model A after the posterior predictive checks
(below; DESIGN.md, changes log). Model A gave 2.95 ft (2.81-3.10) and the same call; its
results are kept in `results/ogallala_gma2/model_a_constant_noise/`.

What "on path" means: the area-average decline since 2020 is smaller than the schedule the
districts proposed in March 2026 (final adoption was on the October 20, 2026 agenda; the GMA 2
site still listed it as proposed in late November). It says nothing about whether that schedule is the right one.

### The call depends on which DFC is applied

Measured from end-2012, the baseline of the 2016 DFC (23-27 ft by 2070), drawdown to winter
2026 is **7.1 ft (6.8-7.4)**. At a constant pace that DFC would allow 5.2-6.1 ft by now, so
under the 2016 DFC the aquifer is **beyond its path with near certainty**. The 2026 DFC's
schedule is front-loaded (8 ft in its first decade, 23 ft over sixty years), which is why the
same water levels pass it comfortably. The constant pace for the 2016 DFC is an assumption:
the sources used give only its end totals.

### Counties

![Counties](../results/ogallala_gma2/figures/q1_counties.png)

Against the county values in the 2026 explanatory report's Table 1 (2030 value, scaled linearly
to winter 2026). The DFC itself is one GMA-wide number; these county values are the simulated
drawdowns from the model run behind it (Scenario 23), which the districts compare with
monitoring data in their management plans:

- **Beyond their path (P(on path) < 0.10):** Terry (3.4 ft vs 2.5, P < 0.001), Lynn (3.2 vs
  2.0, P < 0.001), Martin (2.9 vs 2.0, P = 0.03).
- **On path (P > 0.90):** Castro, Hale, Lamb, Crosby, Floyd, Swisher, Deaf Smith, Lubbock,
  Hockley, Briscoe.
- **Undetermined:** Andrews, Bailey, Borden, Cochran, Dawson, Gaines, Garza, Howard, Parmer,
  Yoakum. Most of these sit within about 0.5 ft of their path value (Gaines 4.3 vs 4.0,
  P = 0.13; Parmer 5.6 vs 5.5); Borden (4 wells) and Garza (8 wells) have too few wells.

The heavily irrigated northern counties have the largest allowances (Castro 9.5 ft, Hale 9.0
ft for 2021-2026) and are within them; the counties beyond their path are southern counties
with small allowances (2.0-2.5 ft). Model A called Gaines beyond its path (P = 0.04); with
noise that is larger in the south, it becomes undetermined. No other county call changes.
County results are less certain than the GMA-wide result and carry the same caveats.

Under model B, county intervals cover 88-91% of changes in the southern counties where model
A covered 77-83% (posterior predictive checks, below), so these calls rest on better-
calibrated intervals; Lynn (83% coverage) is the exception.

### Where the decline is

![Decline maps](../results/ogallala_gma2/figures/q2_decline_maps.png)

The regional decline rate over 2000-2026 averages 0.67 ft/yr (0.65-0.69). It is highest in
the irrigated core around Castro, Parmer, Lamb and Hale (county averages 1.2-1.7 ft/yr, up to
about 3.5 ft/yr locally) and mostly below 1 ft/yr in the south. `q2_county_decline.csv` gives
county averages and the share of each county's area where P(decline > 1 ft/yr) exceeds 0.9.

### How many wells it takes (Q3)

The network measured about 1,770 wells a winter over 2006-2026 (1,573-1,896). V5 replays
those winters: each winter a strategy picks N wells using only earlier data, the model is
updated with their real readings, and the 2021-2026 answer is compared with the answer from
all wells. A random 10% of wells is unavailable each winter. Ten replicates per budget.

| Wells a winter | Random | Fixed, spatially balanced | Longest records | Greedy (most variance reduction) |
|---:|---|---|---|---|
| 100 | 4.17 / 0.19 / 0.82 | 4.05 / 0.16 / 1.00 | 4.47 / 0.47 / 1.00 | 2.39 / 0.08 / 1.00 |
| 200 | 2.51 / 0.11 / 0.98 | 3.06 / 0.17 / 1.00 | 3.17 / 0.30 / 1.00 | 1.79 / 0.11 / 1.00 |
| 400 | 1.62 / 0.07 / 1.00 | 2.33 / 0.10 / 1.00 | 2.46 / 0.27 / 1.00 | **1.37 / 0.03 / 1.00** |
| 800 | **1.16 / 0.03 / 1.00** | 1.85 / 0.08 / 1.00 | 1.92 / 0.18 / 1.00 | **1.16 / 0.05 / 1.00** |

Each cell: SD ratio (posterior SD of 2021-2026 drawdown against the full network's) / mean
absolute error in ft / share of winters 2022-2026 where the call (on path if P > 0.9, off path if
P < 0.1, otherwise undetermined) matches the full network's. Bold:
sufficient by the pre-set criteria. From `v5_replay.json` (model B; model A's table is in
`model_a_constant_noise/v5_replay.json`).

- **The call is cheap; precision is not.** With 100 wells a winter (about 6% of the network)
  every non-random strategy reproduces the on-path call in every replicate and winter, and
  no strategy at any budget misses the drawdown by more than 0.47 ft, against a 1 ft margin
  to the path. What takes wells is matching the full network's uncertainty: within 1.5x
  needs about 400 wells chosen for variance reduction (about a quarter of the network), or
  800 at random.
- **Choosing adaptively beats random at small budgets, not at large ones.** On the pre-set
  accuracy test greedy's paired gain over random is 0.11 +/- 0.04 ft at 100 wells and
  0.04 +/- 0.01 at 400 (both above two standard errors), 0.00 +/- 0.04 at 200, and
  -0.02 +/- 0.01 at 800, where random is slightly more accurate. It beats the fixed network
  at 100-400 wells (0.06-0.08 ft) and longest records at every budget (0.13-0.39 ft), but
  part of that is attrition: wells in a fixed list are not all measured each winter, so
  those strategies obtained about 70% of their budget. Under model A greedy never beat
  random; the difference is that model B knows which districts' wells are noisier, and
  greedy uses that.
- **Keeping only the longest records biases the answer low** (0.18-0.45 ft less drawdown than
  the full network), the one strategy here with a consistent bias.

Limits: the replay uses a Gaussian surrogate of the MCMC model with smaller spatial bases
and the posterior-mean noise multipliers, whose full-network answer is 3.06 +/- 0.07 ft
against the MCMC 2.98 ft (2.84-3.11). Its outlier weights come from the full fit, so the
replay knows in advance which readings are outliers (strategies do not use this to choose
wells). And because V1b failed, these budgets are provisional (DESIGN.md, section 7).

## How much to trust it

### Validation results

| Check | Criterion | Result | Verdict |
|---|---|---|---|
| Convergence, full fit | R-hat <= 1.01, ESS >= 400, no divergences | R-hat 1.014, ESS 424, 4 divergences (of 2,000 draws) | Marginal on R-hat and divergences |
| Posterior predictive checks and PSIS-LOO, full fit | No pre-set pass mark (workflow step) | Model A: noise between wells too wide after 2014, too narrow before and in the southern counties. Model B: 90% coverage 0.89-0.90 in every period; paired LOO better than model A by 1,745 (SE 64); no bias in the Q1 winters (mean residual +0.002 ft summed over 2022-2026); LOO reliable (1 of 45,101 Pareto k > 0.7) | Model B adopted (after seeing results) |
| V1 forward test, fit 2000-2019, score 2020-2026 | CRPS >= 10% below best baseline; 90% coverage 0.85-0.95 | CRPS 1.960 vs 2.289 (14% better); coverage 0.914 (model A: 2.015, 12%; 0.920) | Pass, but the window was seen before both model changes |
| V1b forward test, fit 2000-2013, score 2014-2019 | Same | CRPS 2.559 vs 2.532 (1% worse); coverage 0.906 (model A: 2.516, 0.7% better; 0.878) | **Fail** (CRPS), under both models |
| V2 spatial block CV, 50 km blocks, one-winter changes at held-out wells | 90% coverage 0.85-0.95 | Coverage 0.866 (folds 0.84-0.90); 42,579 changes, 2,663 wells (model A: 0.873) | Pass |
| V3 cross-check with HPWD | Report differences | See below | Agrees in direction, differs 0.1-0.3 ft |
| V4 dry-well sensitivity: 182 wells that stopped being measured after falling at least 0.5 ft/yr continue their own trend to 2026 (1,710 readings added) | Call unchanged | Drawdown 3.24 ft (3.11-3.37) vs 2.98; P(on path) > 0.999 | Pass: +0.26 ft, call unchanged |
| V5 monitoring replay, 2006-2026, 10 replicates | Sufficient: error <= 1 ft, SD ratio <= 1.5, call agreement >= 0.95; greedy beats another strategy if its paired gain > 2 SE | Sufficient: greedy at 400 and 800 wells a winter, random at 800. Greedy beats random at 100 and 400, fixed at 100-400, longest records at all budgets | Reported; **provisional**, because V1b failed |

Convergence of the validation fits under model B: R-hat up to 1.023 for V1b and up to 1.050
(ESS 102) for one V2 fold, with 0-2 divergences; their scores are averages over thousands of
held-out changes and are not sensitive to this, but they are not clean fits by the pre-set
standard.

**The first model failed, and that is kept in the record.** A model of levels (per-well
offset and straight-line trend) lost to the simplest baseline by 38% on V1, because wells
stay above or below their own trend line for years (median lag-1 autocorrelation of
residuals 0.51). The model was rebuilt on year-to-year changes, which are close to
uncorrelated (-0.16). The failed run is in `results/ogallala_gma2/v1_level_model/`.

**The rebuilt model forecasts well for one to three years and poorly beyond.** On V1b it
beats every baseline one and two winters ahead (model B: CRPS 0.99 vs 1.20, 1.45 vs 1.76)
and loses four to six winters ahead (2.96 vs 2.80, 3.73 vs 3.14, 4.09 vs 3.66 for the random
walk). Model B's varying noise brings 90% coverage on V1b to 0.91 overall (model A 0.88) but
does not change the ranking. Declines halved after
2013 (raw mean change -0.90 ft/yr over 2001-2013, -0.43 ft/yr over 2014-2019, wet winters
2015-2017), and the model treats each year's weather as independent, so it cannot anticipate
a multi-year wet or dry spell. **Q1 does not depend on forecasting**: it estimates 2021-2026
from readings taken in those winters. The forecast weakness matters for any projection
toward 2030 or 2080, which this study does not make.

**Between wells, the year's regional signal does most of the work.** In V2 the model's CRPS
for a held-out well's one-winter change is 1.044 ft. A simple reference (Normal with that
winter's mean and SD of changes at wells in the other blocks; not a pre-set criterion)
scores 1.088 ft, so the spatial terms improve on it by only 4% at a location 50 km from the
nearest training well. A single well's annual change is mostly local. What the model adds
for Q1 is the area weighting and an uncertainty for the area average, not sharper
predictions at individual unmeasured places.

### Cross-check with published district averages (V3)

| Winter | Model, area-average (90% interval) | Raw mean of panel wells | HPWD published |
|---:|---|---:|---:|
| 2018 | -0.42 (-0.48, -0.37) | -0.39 | -0.16 |
| 2020 | -0.51 (-0.56, -0.46) | -0.58 | -0.62 |
| 2021 | -1.08 (-1.13, -1.02) | -1.38 | -1.33 |

HPWD averages its own observation wells over its own district, which covers only part of
GMA 2, so the numbers should differ; they agree in direction and in which years are bad.
The model's area average is milder than the raw well mean in 2020 and 2021 because wells
cluster where declines are steepest, and area weighting corrects for that.

### The districts' own comparison (not yet available)

The explanatory report (section 5.8) cites Hutchison (2026), *Comparison of Measured Drawdown
with Simulated Drawdowns from Scenario 22 (2012 Baseline) and Scenario 23 (2020 Baseline) in
Groundwater Management Area 2* (March 6, 2026, 10 p.; GMA 2 TM 26-01), and says only that it
"demonstrated the feasibility of achieving the desired future conditions". That agrees in
direction with this study, but the memo is not posted on the GMA 2 site (checked
2026-11-13: home page, 2026 archive, March 2026 minutes, May 2026 comments), so its numbers
could not be compared.

### Does the model reproduce its own data? (posterior predictive checks)

For 400 posterior draws, every observed change was replicated from the fitted model, and
summaries of the real changes were compared with the same summaries of the replicates
(`src/aquifer_monitoring/ppc.py`; `ppc_statistics.csv`, `ppc_calibration.csv`,
`ppc_residual_by_method.csv`, `ppc_summary.json`). The checks were first run on model A,
which has one noise scale; what they found led to model B.

**Model A (constant noise).**

- **The regional signal is reproduced.** The median one-winter change tracks the replicates
  through wet and dry years. Residuals average +0.003 ft summed over the five Q1 winters.
- **The noise is not constant, and model A assumes it is.** The spread of one-winter changes
  between wells (IQR) was about 2.0-2.5 ft before 2014 and 1.2-1.8 ft after; model A
  predicts about 1.8-2.2 ft throughout. Its in-sample 90% intervals cover 86% of changes in
  2001-2013, 92% in 2014-2019 and 93% in 2020-2026. The decline in spread coincides with
  the districts' switch from steel tape (about 90% of readings before 2014) to electric line
  (about 90% after), but the method does not explain it: before 2014 electric-line pairs
  were no quieter than steel-tape pairs (residual IQR 1.76 vs 1.46 ft).
- **The noise also differs by place.** Model A's 90% intervals cover 77-83% of changes in
  Martin, Garza, Dawson, Howard and Gaines and 94-96% in Lubbock, Cochran and Hockley.
- PSIS-LOO: -84,929 (SE 269), one Pareto k above 0.7.

**Model B (noise varying by winter and district).** The noise scale is multiplied by
exp(a_t + g_district): a random walk over winters and an effect per groundwater district
(the district that holds the well record).

![Noise multipliers](../results/ogallala_gma2/figures/noise_multipliers.png)

- **Fitted noise.** The winter multiplier averages about 1.2 over 2001-2013 and 0.8 over
  2014-2026, a third lower; its largest value (1.68) is the change across the 2011 drought.
  Wells of High Plains UWCD #1 (1,740 of 2,669) have a multiplier of 0.66 (0.64-0.67),
  South Plains 0.74, and Mesa and Permian Basin 1.19 and 1.31: about half the scatter in
  the north that there is in the south. `noise_multipliers.csv`. The "noise" is everything
  the model does not explain, so this mixes reading error with very local effects such as
  nearby pumping; the data cannot separate the two.
- **Calibration.** In-sample 90% coverage is 0.898, 0.898 and 0.894 in the three periods,
  and 0.88-0.91 in the five southern counties model A undercovered. Lynn (0.83) is now the
  most undercovered county; Hockley (0.94) the most overcovered. Changes over gaps of two
  or more winters are covered 83% of the time (model A 80%).
- **Predictive score.** PSIS-LOO -83,184 (SE 265), one Pareto k above 0.7. The paired
  difference from model A is +1,745 (SE 64), about 27 standard errors, and is positive in
  each period (largest per change in 2020-2026).
- **What model B does not fix.** Observed medians still sit 0.1-0.2 ft above the replicate
  medians with a heavier left shoulder (5% quantile -4.8 vs -4.3 ft): large drops are more
  common than large rises, which a symmetric Student-t cannot reproduce. The between-well
  spread in 2020-2026 is still overpredicted (replicate IQR 1.4-1.6 ft vs 1.2-1.4
  observed), consecutive changes of a well are still slightly too alike (0.19 vs 0.14), and
  36 of 62 summary statistics have posterior predictive p-values outside 0.025-0.975, many
  of them per-year medians and spreads where 45,000 changes make small misfits detectable.

![Posterior predictive checks, model B](../results/ogallala_gma2/figures/ppc_checks.png)

**What this means for the answer.** Neither model is biased in the Q1 winters, and the
GMA-wide answer moved by 0.03 ft between them. The county calls are where the noise matters:
Gaines moved from beyond its path to undetermined. Model B is a change made after seeing
the results, with no unused forecast window left to test it on (DESIGN.md, changes log), so
its advantage rests on the in-sample checks and LOO above and on V1 and V2, which it passes
as model A did.

### Before and after the refit: model A vs model B

Model A has one noise scale; model B multiplies it by a random walk over winters and an
effect per groundwater district (DESIGN.md, changes log, 2026-11-13). Everything was rerun
under model B. Model A's outputs are in `results/ogallala_gma2/model_a_constant_noise/`.

| | Model A (constant noise) | Model B (varying noise) |
|---|---|---|
| Q1 drawdown 2021-2026 | 2.95 ft (2.81-3.10), P(on path) > 0.999 | 2.98 ft (2.84-3.11), P(on path) > 0.999 |
| 2016-DFC sensitivity (from 2012) | 7.0 ft (6.7-7.3) | 7.1 ft (6.8-7.4) |
| County calls beyond path | Terry, Lynn, Gaines (P = 0.04), Martin (P = 0.08) | Terry, Lynn, Martin (P = 0.03); Gaines undetermined (P = 0.13) |
| Regional decline rate 2000-2026 | 0.66 ft/yr (0.64-0.69) | 0.67 ft/yr (0.65-0.69) |
| Full fit convergence | R-hat 1.013, ESS 695, 0 divergences, 62 min | R-hat 1.014, ESS 424, 4 divergences, 69 min |
| PSIS-LOO (full fit) | -84,929 (SE 269) | -83,184 (SE 265); paired difference +1,745 (SE 64) |
| In-sample 90% coverage by period | 0.86 / 0.92 / 0.93 | 0.90 / 0.90 / 0.89 |
| In-sample 90% coverage, 5 worst southern counties | 0.77-0.83 | 0.88-0.91 (Lynn now 0.83) |
| V1 forward test 2020-2026 | CRPS 2.015, 12% better than baseline; coverage 0.920 (pass) | CRPS 1.960, 14% better; coverage 0.914 (pass) |
| V1b forward test 2014-2019 | CRPS 2.516 vs 2.534, 0.7% better; coverage 0.878 (fail) | CRPS 2.559 vs 2.532, 1.1% worse; coverage 0.906 (fail) |
| V2 spatial block CV | CRPS 1.055, coverage 0.873 (pass) | CRPS 1.044, coverage 0.866 (pass) |
| V3 area average 2021 | -1.07 ft | -1.08 ft |
| V4 dry wells imputed | 3.20 ft | 3.24 ft |
| V5 surrogate full network | 3.05 +/- 0.07 ft | 3.06 +/- 0.07 ft |
| V5 greedy gain over random, 100/200/400/800 wells | 0.05+/-0.05, -0.01+/-0.03, 0.03+/-0.02, 0.02+/-0.01 ft (never > 2 SE) | 0.11+/-0.04, 0.00+/-0.04, 0.04+/-0.01, -0.02+/-0.01 ft (beats random at 100 and 400) |
| V5 sufficient budgets | Greedy 400 and 800, random 800 | Same |

**Observations.** The GMA-wide answer, its call, the decline map and the HPWD cross-check are
insensitive to the noise model (all move by 0.01-0.04 ft). What changes is calibration, which
is much better in-sample and in the 2020-2026 forecast; the borderline county calls (Gaines);
and the monitoring replay, where the advantage of choosing wells adaptively over random
selection depends on the model knowing that some districts' wells are noisier.

**Drawbacks of the refit.**

1. **It was chosen after seeing the data.** The change was motivated by posterior predictive
   checks on the same data it is then judged on, so the in-sample coverage and LOO gains are
   partly self-fulfilling: a model built to fix a misfit will fix it. LOO penalises the
   added parameters, but not the choice of which model to try.
2. **No clean out-of-sample test supports it.** The 2020-2026 window was seen before both
   the change model and this refit. On 2014-2019, the only window held back, model B scores
   slightly *worse* than model A (CRPS 2.559 vs 2.516) and still fails, although its
   coverage is better (0.906 vs 0.878). V2 is a near tie (CRPS 1.044 vs 1.055, coverage
   0.866 vs 0.873). The case for model B is in-sample, not predictive.
3. **"Noise" is not only measurement error.** The multipliers absorb anything the model does
   not explain, including local pumping near a well. The district effects partly stand in
   for geography (each district is a contiguous area with its own pumping and geology), so
   they should not be read as differences in the districts' measuring practice. Garza
   (8 wells) is poorly determined: 1.35 (1.17-1.55), `noise_multipliers.csv`.
4. **Conclusions that flip with the noise model are fragile.** Gaines changed call, and
   greedy's advantage over random in V5 appeared only under model B. Both should be read as
   dependent on how noise is modelled. In particular, greedy may favour wells in low-noise
   districts, which could thin coverage of the noisier south; the replay scores the GMA-wide
   number only and did not check where the chosen wells were.
5. **Simplifications in the extension.** Forecasts past 2026 extrapolate the noise random walk,
   so their noise level is uncertain and widens with horizon. The V5 surrogate uses
   posterior-mean multipliers and ignores their uncertainty.
6. **Sampling is slightly worse.** Model B has 4 divergences and a lower minimum ESS (424 vs
   695) in the full fit, and some validation fits reach R-hat 1.02-1.05; model A's full fit
   had no divergences.
7. **Misfits remain.** The left skew of the changes, the slightly overpredicted spread in
   2020-2026 and Lynn County's undercoverage are not fixed.

Model B is reported as primary because it is the better description of the data and changes
no GMA-wide conclusion. The question of which one predicts better is left to a blind test: on
2026-11-14, before any winter-2027 reading existed, both models and the simple baselines
forecast winter 2027 at 1,923 wells, with scoring rules fixed in advance (DESIGN.md, changes
log; `results/ogallala_gma2/forecast_2027/`). It will be scored in 2027. A reader who weights drawback 2 most heavily can use model A's
numbers, which give the same answer.

### What the interval does not include

The 2.84-3.11 ft interval is the model's uncertainty given its structure and data. It does
not include:

1. **Averaging area.** The DFC is averaged over the active cells of the High Plains Aquifer
   System groundwater availability model. This study averages over the Ogallala outline
   within the 23 DFC counties (50,235 km^2), a stand-in that has not been checked against
   the model's cell mask.
2. **Measured wells vs modelled cells.** The DFC is a model output; this study compares it
   with measurements, as the districts' own monitoring comparisons do.
3. **Representativeness.** Wells cluster in irrigated areas. The spatial model weights by
   area, but areas with few wells lean on the regional field.
4. **The shape of the noise.** Model B lets the noise scale vary by winter and district,
   but its error is symmetric while real changes have a heavier left shoulder (see above),
   and Lynn County remains undercovered.
5. **Wells that went dry.** V4 continues the falling trend of 182 wells that dropped out of
   the network, a deliberately pessimistic assumption; drawdown rises by 0.26 ft, to 3.24 ft,
   still well below the 4.0 ft path.

The gap between the estimate and the path (about 1 ft) is about seven times the interval's
half-width, and the raw unweighted well mean (about 3.2 ft over the same winters) is also
below the path, so the GMA-wide call would survive a sizeable bias from any of these.

## Model in one paragraph

Each well's change between consecutive measured winters is modelled as its decline rate
times the gap, plus region-wide and spatially varying year effects, plus Student-t noise
split into reading error and per-year process noise, scaled by a multiplier that drifts
from winter to winter and differs by groundwater district. The decline rate is a spatial Gaussian
process (Hilbert-space approximation) plus a per-well deviation, with a linear change over
time. Area-average drawdown is computed from posterior draws over a 5 km grid, which removes
the clustering of wells. PyMC, sampled with nutpie (4 chains x 500 draws). Details:
`src/aquifer_monitoring/trend.py`.

## Reproduce

```bash
make all                        # every step for model B and the figures (about 12 hours)
make gma2 STEPS="q1 ppc loo v3" # headline, predictive checks, A-vs-B LOO, cross-check (minutes)
make gma2 MODEL=a STEPS="q1"    # the same steps for model A (archived results)
make score-2027                 # score the blind forecast once winter 2027 is published
```

The well panel and the posterior draws of both full-data fits are committed, so every step
that does not refit runs in minutes. Step list and options: `scripts/run_gma2.py`.
