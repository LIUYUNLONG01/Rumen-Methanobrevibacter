PYTHON ?= python3

.PHONY: figures supplementary audit dry-run verify-figshare release-check figshare-metadata

figures:
	$(PYTHON) scripts/reproduce_figures.py --figures all

supplementary:
	$(PYTHON) scripts/reproduce_supplementary.py

audit:
	$(PYTHON) scripts/audit_release.py

dry-run:
	$(PYTHON) scripts/reproduce_figures.py --figures all --dry-run
	$(PYTHON) scripts/reproduce_supplementary.py --dry-run

verify-figshare:
	$(PYTHON) scripts/verify_figshare_release.py figshare_genomes/server_release_v01

release-check: dry-run verify-figshare audit

figshare-metadata:
	@test -n "$(PROJECT_ROOT)" || (echo "Set PROJECT_ROOT to the server project root"; exit 2)
	@test -n "$(FIGSHARE_OUTPUT)" || (echo "Set FIGSHARE_OUTPUT to the release directory"; exit 2)
	$(PYTHON) figshare_genomes/build_figshare_genome_release.py --project-root "$(PROJECT_ROOT)" --output-dir "$(FIGSHARE_OUTPUT)"
