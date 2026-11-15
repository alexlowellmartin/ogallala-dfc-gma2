# GMA 2 study (study/DESIGN.md). Every step reads the committed well panel
# (data/processed/ogallala_gma2/), so results reproduce without downloading anything except
# the aquifer outline and county boundaries (fetched once, a few MB).
#
#   make all                       every model step and figure (several hours on a laptop CPU)
#   make gma2 STEPS="fit q1 ppc"   a subset of steps, in the order given (scripts/run_gma2.py)
#   make gma2 MODEL=a STEPS="..."  the same for model A (one noise scale; archived results)
#   make figures                   explanatory figures only (minutes; no refit)
#   make notebooks                 re-run the walkthrough notebooks in place
#   make prepare                   rebuild the panel from a fresh TWDB download (about 700 MB;
#                                  the database is revised over time, so the panel may change)
#   make score-2027                score the blind winter-2027 forecast (once the data exist)

.PHONY: all install prepare gma2 figures notebooks score-2027 test lint

all: gma2 figures

install:
	uv sync --frozen

prepare:
	uv run python scripts/run_gma2.py panel

gma2:
	uv run python scripts/run_gma2.py $(if $(MODEL),--model $(MODEL)) $(STEPS)

figures:
	uv run python -m aquifer_monitoring.gma_explain

notebooks:
	uv run jupyter nbconvert --to notebook --execute --inplace \
		--ExecutePreprocessor.timeout=1800 notebooks/0*.ipynb

score-2027:
	uv run python scripts/run_gma2.py score

test:
	uv run pytest -q

lint:
	uv run ruff check src tests scripts
