PYTHON ?= python3
MDTEXPDF ?= mdtexpdf

.PHONY: check figures pdf lean verify-sums

check:
	OMP_NUM_THREADS=1 $(PYTHON) code/run_all.py

figures:
	$(PYTHON) code/make_figures.py

pdf:
	$(MDTEXPDF) convert --read-metadata --lint=report paper.md annulus-radial-two-sector-conditional-ratio-envelope.pdf
	cd intro && $(MDTEXPDF) convert --read-metadata --lint=report intro.md intro.pdf

lean:
	cd lean && lake build && lake env lean AxiomsCheck.lean && lake env leanchecker AnnulusTwoSector.Comparison

verify-sums:
	sha256sum -c results/SHA256SUMS
