# Build the documentation of prod_dmo_nbody with Sphinx, from this folder:
#   make html        the HTML pages in _build/html (warnings are errors, as on ReadTheDocs)
#   make clean       remove _build and _generated
#   make validation  write the pages of the laptop validation runs again (needs its data, see tools/validation_page.py)
#   make accretion   write the page of the accretion rates again (tools/accretion_page.py)
#   make c8          write the page of the laptop cancellation test C8 again (tools/c8_page.py)
#   make explorations  write again the pages that follow the fetched runs: universality, universality-stats, campaign
#   make status STATUS=<dir>  write status.md and the D38 page from the files made on the frontend (tools/status_page.py)
#   make simulations  write the page of the simulations run and their products from the fetched data (KRAKEN=<dir>)
#   make c8-blind, make kraken  write the pages of the blind test and of the Kraken runs of November again
#   make timing      write the timing of the pipeline from the fetched data and the benchmarks of R28 (tools/timing_report.py)
DEV_PY := $(HOME)/software/miniforge3/envs/dev/bin/python
PY ?= $(if $(wildcard $(DEV_PY)),$(DEV_PY),python)
SPHINXOPTS ?= -W --keep-going
BUILDDIR = _build
VALID ?= $(HOME)/data/prod_dmo_nbody_validation
KRAKEN ?= $(HOME)/data/prod_dmo_nbody/kraken-cpu

.PHONY: html clean validation validation-L0200 validation-L0369 accretion c8 explorations universality \
	universality-stats campaign status simulations c8-blind r1-cut error-budget ratio-variants kraken timing help

html:
	$(PY) -m sphinx $(SPHINXOPTS) -b html . $(BUILDDIR)/html
	@echo "open $(BUILDDIR)/html/index.html"

clean:
	rm -rf $(BUILDDIR) _generated

validation: validation-L0200 validation-L0369

validation-L0200:
	cd .. && $(PY) tools/validation_page.py $(VALID)/L0200_N0256/data $(VALID)/L0200_N0256/suite.yaml c00_L0200_N0256 \
		c00_L0500_N0256:$(VALID)/L0500_N0256/data:$(VALID)/L0500_N0256/suite.yaml

validation-L0369:
	cd .. && $(PY) tools/validation_page.py $(VALID)/L0369_N0256/data $(VALID)/L0369_N0256/suite.yaml c00_L0369_N0256 \
		c00_L0200_N0256:$(VALID)/L0200_N0256/data:$(VALID)/L0200_N0256/suite.yaml \
		c00_L0500_N0256:$(VALID)/L0500_N0256/data:$(VALID)/L0500_N0256/suite.yaml

accretion:
	cd .. && $(PY) tools/accretion_page.py \
		$(VALID)/L0200_N0256/data:$(VALID)/L0200_N0256/suite.yaml:c00_L0200_N0256 \
		$(VALID)/accretion_L0100_N0128/data:$(VALID)/accretion_L0100_N0128/suite.yaml:c00_L0100_N0128

c8:
	cd .. && $(PY) tools/c8_page.py $(VALID)/c8_L0120/data $(VALID)/c8_L0120/c8.yaml c8_L0120

explorations: universality universality-stats campaign

universality:
	cd .. && $(PY) tools/universality_page.py --c8 $(VALID) --kraken $(KRAKEN)

universality-stats:
	cd .. && $(PY) tools/universality_stats_page.py --c8 $(VALID) --kraken $(KRAKEN)

campaign:
	cd .. && $(PY) tools/campaign_page.py --c8 $(VALID) --kraken $(KRAKEN)

simulations:
	cd .. && $(PY) tools/simulations_page.py $(KRAKEN)

status:
	@test -n "$(STATUS)" || { echo "give STATUS=<dir> (tools/status_page.py)"; exit 2; }
	cd .. && $(PY) tools/status_page.py $(STATUS) && $(PY) tools/d38_page.py $(STATUS) --data $(KRAKEN)

r1-cut:
	cd .. && $(PY) tools/r1_cut_page.py --kraken $(KRAKEN) --validation $(VALID)

error-budget:
	cd .. && $(PY) tools/error_budget_page.py

ratio-variants:
	cd .. && $(PY) tools/ratio_variants_page.py

c8-blind:
	cd .. && $(PY) tools/c8_blind_page.py --dir $(VALID)/c8_L0480

kraken:
	cd .. && $(PY) tools/kraken_l1334_page.py --data $(KRAKEN)

timing:
	cd .. && $(PY) tools/timing_report.py --data $(KRAKEN) --bench $(VALID)/timing

help:
	@sed -n "1,11p" Makefile
