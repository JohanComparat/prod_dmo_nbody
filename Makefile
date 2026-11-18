# Checks and documentation.  The maintainer's interpreter is the shared `dev` env; anyone else's `python`.
MAINTAINER_PY := $(HOME)/software/miniforge3/envs/dev/bin/python
PY ?= $(if $(wildcard $(MAINTAINER_PY)),$(MAINTAINER_PY),python)
RUFF ?= $(PY) -m ruff
ifneq ($(wildcard $(dir $(MAINTAINER_PY))ruff),)
RUFF := $(dir $(MAINTAINER_PY))ruff
endif

.PHONY: check test lint suite-check check-codes check-gpu check-c8 docs

check: lint suite-check test

test:
	@echo "--- tests (not codes, not cluster) ---"
	$(PY) -m pytest -q -m "not codes and not cluster and not gpu" --cov=prod_dmo_nbody

lint:
	@echo "--- ruff ---"
	$(RUFF) check .

suite-check:
	@echo "--- suite/suite.yaml ---"
	$(PY) -m prod_dmo_nbody.cli suite check

check-codes:
	@echo "--- tests with the external codes ---"
	$(PY) -m pytest -q -m "codes and not cluster and not gpu and not c8"

check-gpu:
	@echo "--- tests with PKDGRAV3 on the GPU and the external codes ---"
	$(PY) -m pytest -q -s -m "codes and gpu and not cluster"

check-c8:
	@echo "--- the cancellation test C8 at small size, with the external codes ---"
	$(PY) -m pytest -q -s -m c8

docs:
	@echo "--- sphinx ---"
	$(PY) -m sphinx -W --keep-going -b html docs docs/_build/html
