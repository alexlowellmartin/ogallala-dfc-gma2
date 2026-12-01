# ogallala-dfc-gma2

**Is the Ogallala aquifer in Texas Groundwater Management Area 2 declining no faster than
the schedule its groundwater districts set, how sure can we be, and how much monitoring
does it take to know?**

Texas groundwater districts adopt *desired future conditions* (DFCs): legal targets for the
condition of an aquifer at a future date, set jointly by the districts in each groundwater
management area every five years (Texas Water Code §36.108). In GMA 2, the 23 counties of the
Southern High Plains around Lubbock, the target is a decline: the 2026 DFC (proposed March 25,
2026) allows the Ogallala's area-average water level to fall 23 ft between 2020 and 2080, 8 ft
of it in the first decade. This repository tests that schedule
against public monitoring data with a Bayesian spatio-temporal model, checks the model
against criteria fixed before it was fitted, and replays 20 winters of monitoring to find out
how many wells the answer needs. Every failure and every change of plan is kept in the record.

Full write-up: **[study/RESULTS.md](study/RESULTS.md)**. Design, pass/fail criteria and the
log of changes: **[study/DESIGN.md](study/DESIGN.md)**.

## The answer

**From winter 2021 to winter 2026 the Ogallala in GMA 2 fell 2.98 ft on average (90%
credible interval 2.84-3.11 ft). The DFC schedule allows 4.0 ft by then, so the aquifer is on
schedule, with probability above 0.999.**

![GMA 2 drawdown since winter 2021 against the DFC path](results/ogallala_gma2/figures/q1_trajectory.png)

- **The schedule matters as much as the water.** Against the 2016 DFC (23-27 ft from 2012
  to 2070; the 2021 round kept its approach and extended it to 2080), the same water levels are behind an even pace: 7.1 ft since 2012
  against 5.2-6.1 ft. The 2026 DFC restarts from the 2020 level and front-loads its decline,
  but ends near the same place by 2070 (about 25 ft since 2012). The aquifer has fallen about
  0.67 ft/yr since 2000; the 2026 schedule averages 0.3 ft/yr after 2030.
- **Counties differ.** Terry, Lynn and Martin, in the south, are beyond their county values
  (2.0-2.5 ft allowed for 2021-2026). The DFC itself is one GMA-wide number; the county values
  are the simulated drawdowns from the model run behind it (explanatory report, Table 1). The heavily irrigated north (Castro, Hale, Lamb)
  declines fastest but within much larger allowances (6.5-9.5 ft). Ten counties are within
  their allowance and ten cannot be called either way, Gaines and Parmer among them.
- **A plain average of wells is biased.** Wells cluster where pumping is heaviest, so the
  raw mean exaggerates both dry and wet years (2021: -1.38 ft raw, -1.08 ft area-weighted).

![Both DFC schedules measured from 2012, with the measured decline](results/ogallala_gma2/figures/explain/gma2_dfc_schedules.png)

## How much to trust it

| Check (criteria fixed in advance) | Result |
|---|---|
| Forecast test, fit to 2019, score 2020-2026 | **Pass**: CRPS 14% better than the best simple forecast; 90% intervals cover 91% |
| Forecast test, fit to 2013, score 2014-2019 (held back) | **Fail**: 1% worse than the best simple forecast; good one to three winters ahead, poor four to six |
| Spatial cross-validation, 50 km blocks | **Pass**: 90% intervals cover 87% |
| Wells that went dry (pessimistic imputation) | Drawdown 3.24 ft instead of 2.98; call unchanged |
| District published averages (High Plains UWCD) | Same direction and the same bad years; differences of 0.1-0.3 ft (different wells and area) |
| Posterior predictive checks | The first model assumed one noise level; the scatter between wells fell by a third after 2014 and is about twice as large in the southern districts. The refit (model B) lets noise vary by winter and district: 90% coverage 0.89-0.90 in every period, PSIS-LOO better by 1,745 ± 64. It moved the answer by 0.03 ft and changed one county call (Gaines). It was chosen after seeing the data and is no better on the held-back forecast, so its advantage is in-sample; both models are reported ([comparison and drawbacks](study/RESULTS.md#before-and-after-the-refit-model-a-vs-model-b)) |
| Blind forecast of winter 2027 | Issued 2026-11-14, before any 2027 reading existed, for 1,923 wells from both models and four baselines, with scoring rules fixed in advance (`results/ogallala_gma2/forecast_2027/`). Scored once the data are published, about mid-2027 |

The first model, of water levels, failed its forecast test by 38% because wells stay above
or below their own trend line for years; it was replaced by a model of year-to-year changes
(the failed run is kept in `results/ogallala_gma2/v1_level_model/`). The headline estimates
2021-2026 from readings taken in those winters, so it does not rest on forecasting, but the
failed 2014-2019 test rules out using the model to project toward 2030.

## How many wells it takes

The network measures about 1,770 wells a winter. Replaying 2006-2026 with fewer wells, each
winter chosen using only earlier data:

![Uncertainty relative to the full network, by wells measured per winter](results/ogallala_gma2/figures/explain/gma2_v5_budget.png)

- **The call is cheap; precision is not.** With 100 wells a winter, every strategy except pure
  random sampling reproduces the on-path call in every winter. Matching the full network's
  uncertainty within 1.5x takes about 400 wells chosen to cut uncertainty, or 800 at random.
- **Choosing wells adaptively** beats random selection at 100 and 400 wells, but only under the
  refitted noise model, so that result is fragile.
- **Keeping only the longest records biases the answer low** by 0.2-0.45 ft (survivorship: a
  well only builds a long record if it has not gone dry).

These budgets concern the GMA-wide number only; county questions and local management need
the density.

## Step through it

Four notebooks explain each step before running it, with commented code and a note on what
each result shows. They read the committed results and posterior draws, so each runs in a few
minutes on a laptop.

1. [The question and the data](notebooks/01_question_and_data.ipynb): the DFC as a testable
   number, the well panel, year-to-year changes, and why a plain average of wells is biased.
2. [A model of changes](notebooks/02_a_model_of_changes.ipynb): why the levels model failed,
   the change model term by term, a small version fitted in PyMC, and the answer computed
   from posterior draws.
3. [Checking the model](notebooks/03_checking_the_model.ipynb): CRPS, the two forecast tests,
   a posterior predictive check that exposes the first model's noise misfit, why changing a
   model after looking spoils a test set, and the blind 2027 forecast.
4. [How many wells](notebooks/04_how_many_wells.ipynb): the value of a measurement before it
   is taken, greedy selection, one replay of 20 winters run live, and the full results.

## Reproduce

Requires [uv](https://docs.astral.sh/uv/) and GNU make.

```bash
make install                 # Python environment (uv sync)
make test                    # unit tests (synthetic data, seconds)
make figures                 # explanatory figures from the committed draws (minutes)
make notebooks               # re-run the four notebooks in place
make gma2 STEPS="q1 ppc v3"  # headline, posterior predictive checks, district cross-check (minutes)
make all                     # every step, including all model fits (about 12 hours on a laptop CPU)
make score-2027              # score the blind forecast, once winter 2027 is published
```

Steps (`scripts/run_gma2.py`): `fit` (the model, about 70 minutes), `q1` (headline and
counties), `ppc` (posterior predictive checks), `loo` (model A against model B), `v1` and
`v1b` (forecast tests), `v2` (spatial cross-validation), `v3` (district cross-check), `v4`
(dry wells), `v5` (monitoring replay, about 3 hours). Add `MODEL=a` to run a step for the
first, constant-noise model. The well
panel (`data/processed/ogallala_gma2/`) and the posterior draws of both models
(`models/ogallala_gma2/`) are committed, so everything except the validation refits runs
without fitting. `make prepare` rebuilds the panel from a fresh download of the TWDB
database (about 700 MB); the database is revised over time, so a rebuilt panel can differ
slightly from the committed one.

## Data

| Source | Use |
|---|---|
| TWDB Groundwater Database bulk downloads (`WaterLevelsDownloads.csv`, `WellDataDownloads.csv`) | winter water levels 2000-2026, well locations, land-surface elevation, district |
| TWDB major aquifers shapefile | Ogallala outline |
| US Census 2023 cartographic county boundaries | DFC counties and the averaging area |
| USGS 3DEP elevation (500 m) | checking recorded well elevations |
| GMA 2 DFC explanatory report (2026 draft); High Plains UWCD news releases | the DFC schedule and county values; published annual averages for the cross-check |

From 371,254 readings to 47,899 well-winters at 2,669 wells with at least three winters
(`results/ogallala_gma2/panel_qa.md`). Problems found along the way:

- **The water-level file is not valid CSV.** It is written without quoting, but free-text
  fields contain commas and stray `"` characters (inch marks), so standard readers mis-split
  rows. The parser anchors each row on the `STATUS` field, which comes from a closed code
  set (`tests/test_twdb_parser.py`).
- **The well file has unescaped quotes** inside quoted free text, which shift later fields.
  Only fields before `Remarks` are used.
- **Dictionary and file disagree** on some column names and status codes (`Non-Publishable`
  in the file, `Not Publishable` in the dictionary), and no horizontal datum is documented
  (NAD83 assumed).
- **Checks applied:** one value per well and winter; winters whose readings span more than
  15 ft dropped; wells whose recorded ground elevation is more than 50 ft from 3DEP dropped;
  readings more than 10 ft from the median of the same well's readings within two winters
  either side dropped (listed in `data/processed/ogallala_gma2/flagged_spikes.csv`). The identity water elevation = land
  surface - depth to water holds for every reading.
- **Personal names.** The well file includes owner and driller names. They are dropped on
  read and never written to this repository.

## Repository layout

```
study/              DESIGN.md (plan, criteria, change log) and RESULTS.md (full write-up)
configs/            ogallala_gma2.yaml: data filters, DFC schedule, model and replay settings
src/aquifer_monitoring/
  data/             TWDB parser (twdb.py), panel builder and QA (panel.py), GIS inputs (gis.py)
  trend.py          the change model (PyMC, sampled with nutpie) and its predictions
  gma.py            headline, counties, forecast tests, cross-validation, dry-well check
  ppc.py            posterior predictive checks and PSIS-LOO
  replay.py         monitoring replay (Gaussian surrogate of the model, greedy selection)
  forecast.py       the blind winter-2027 forecast and its scoring
  gma_explain.py    explanatory figures; style.py shared figure style
scripts/run_gma2.py runs the steps in order
data/processed/     the cleaned well panel (committed); raw downloads are not committed
models/             posterior draws of the two full-data fits (models A and B)
results/            every number and figure in the write-up, with run logs
notebooks/          the four walkthrough notebooks (executed; outputs included)
tests/              parser, panel, model and study-helper tests (synthetic data)
```

## License

MIT. Data are public: Texas Water Development Board, U.S. Geological Survey, U.S. Census
Bureau.
