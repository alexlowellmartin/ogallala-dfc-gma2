"""Run the GMA 2 study steps in order (study/DESIGN.md).

    uv run python scripts/run_gma2.py                   # all default steps, model B
    uv run python scripts/run_gma2.py fit q1 ppc        # chosen steps, in the order given
    uv run python scripts/run_gma2.py --model a fit q1  # the same steps for model A

Default steps, in order:
  v1     forecast test: fit to 2019, score 2020-2026 (refits the model)
  v1b    forecast test: fit to 2013, score 2014-2019 (refits)
  fit    full-data fit (about 70 minutes)
  q1     drawdown since winter 2021 against the DFC path, counties, decline maps
  ppc    posterior predictive checks, PSIS-LOO and the noise figure
  loo    paired PSIS-LOO comparison of models A and B (needs both full fits)
  v3     cross-check with the High Plains district's published annual averages
  v2     spatial block cross-validation (five refits)
  v4     sensitivity to wells that went dry (refits)
  v5     monitoring replay, 2006-2026 (about 3 hours)

Other steps, never run by default:
  panel     rebuild the well panel from a fresh TWDB download
  forecast  issue the blind winter-2027 forecast (done once, 2026-11-14; refuses to rerun)
  score     score that forecast once winter 2027 is in the TWDB database

Model B (noise varying by winter and district) is the primary model. ``--model a`` runs
steps for model A (one noise scale) with its draws in ``models/ogallala_gma2/model_a/`` and
its outputs in ``results/ogallala_gma2/model_a_constant_noise/``. Each fit runs on its own
to limit memory use.
"""

import dataclasses
import sys
import time
import warnings

from aquifer_monitoring import config, gma

STEPS = ["v1", "v1b", "fit", "q1", "ppc", "loo", "v3", "v2", "v4", "v5"]
MODEL_B_ONLY = {"loo", "forecast", "score", "panel"}


def main(argv: list[str]) -> None:
    warnings.filterwarnings("ignore")
    cfg = config.load("configs/ogallala_gma2.yaml")
    p = config.paths(cfg)
    model = "b"
    if argv[:1] == ["--model"]:
        model, argv = argv[1].lower(), argv[2:]
        if model not in ("a", "b"):
            sys.exit("--model must be a or b")
    steps = argv or STEPS
    if model == "a":
        bad = MODEL_B_ONLY.intersection(steps)
        if bad:
            sys.exit(f"steps {sorted(bad)} apply to the study as a whole; run them without --model a")
        steps = [s for s in steps if s != "loo"]
        cfg["trend"]["noise"] = "constant"
        res = p.results / "model_a_constant_noise"
        p = dataclasses.replace(p, models=p.models / "model_a", results=res,
                                figures=res / "figures")

    def log(m):
        print(m, flush=True)

    for s in steps:
        t = time.time()
        log(f"[gma2{' model A' if model == 'a' else ''}] {s} ...")
        if s == "panel":
            from aquifer_monitoring.data import panel

            panel.build(cfg, p)
        elif s == "ppc":
            from aquifer_monitoring import ppc

            ppc.run(cfg, p, "full", log)
        elif s == "loo":
            from aquifer_monitoring import ppc

            ppc.loo_compare(cfg, p, log)
        elif s in ("forecast", "score"):
            from aquifer_monitoring import forecast

            (forecast.issue if s == "forecast" else forecast.score)(cfg, p, log=log)
        elif s == "v5":
            from aquifer_monitoring import replay

            replay.replay(cfg, p, log)
        else:
            gma.run(cfg, p, s, log)
        log(f"[gma2] {s} done in {time.time() - t:.0f}s")


if __name__ == "__main__":
    main(sys.argv[1:])
