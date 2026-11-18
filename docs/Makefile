# Build the documentation of prod_dmo_nbody with Sphinx, from this folder:
#   make html        the HTML pages in _build/html (warnings are errors, as on ReadTheDocs)
#   make clean       remove _build and _generated
#   make validation  write the pages of the laptop validation runs again (needs its data, see tools/validation_page.py)
#   make c8          write the page of the laptop cancellation test C8 again (tools/c8_page.py)
DEV_PY := $(HOME)/software/miniforge3/envs/dev/bin/python
PY ?= $(if $(wildcard $(DEV_PY)),$(DEV_PY),python)
SPHINXOPTS ?= -W --keep-going
BUILDDIR = _build
VALID ?= $(HOME)/data/prod_dmo_nbody_validation

.PHONY: html clean validation validation-L0200 validation-L0369 c8 help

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

c8:
	cd .. && $(PY) tools/c8_page.py $(VALID)/c8_L0120/data $(VALID)/c8_L0120/c8.yaml c8_L0120

help:
	@sed -n "1,5p" Makefile
