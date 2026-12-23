PYTHON ?= $(if $(wildcard .venv/bin/python),.venv/bin/python,python3)

.PHONY: verify results figures check check-bundled fetch
verify: figures
	$(PYTHON) -B analysis/verify.py --results

check-bundled:
	$(PYTHON) -B analysis/verify.py --bundled
	$(PYTHON) -B web/check.py

fetch:
	$(PYTHON) -B analysis/fetch.py

results:
	$(PYTHON) -B analysis/verify.py --inputs
	$(PYTHON) -B run.py results

figures: results
	$(PYTHON) -B run.py figures

check:
	$(PYTHON) -B analysis/verify.py --inputs --results
