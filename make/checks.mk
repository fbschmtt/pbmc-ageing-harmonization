$(VENV_PYTHON):
	python3 -m venv --copies .venv

$(VENV_DEPS): $(VENV_PYTHON) pyproject.toml requirements.lock requirements.dev.lock
	$(VENV_PYTHON) -m pip install -r requirements.dev.lock
	$(VENV_PYTHON) -m pip install --no-deps --no-build-isolation -e '.[dev,qc]'
	touch $(VENV_DEPS)

install: $(VENV_DEPS) ## Install development/QC dependencies into the local .venv

lint: image-python-dev ## Run Ruff in the locked Python development image
	$(DOCKER_WORKSPACE) -e PYTHONPATH=/work/src $(PYTHON_DEV_IMAGE) python -m ruff check src scripts tests
	$(DOCKER_WORKSPACE) -e PYTHONPATH=/work/src $(PYTHON_DEV_IMAGE) python -m ruff check --select F821 reports

workflow-lint: ## Lint the Nextflow workflow (requires Nextflow >=25.04)
	$(NXF) lint tests/workflows/configuration_preflight.nf
	$(NXF) lint main.nf
	$(NXF) lint cell_type_analysis.nf
	$(NXF) lint differential_expression.nf
	$(NXF) lint integration_benchmark.nf
	$(NXF) lint gene_profiles.nf
	$(NXF) lint age_clocks.nf
	$(NXF) lint tests/workflows/de_publication.nf
	$(NXF) lint tests/workflows/cell_type_selection.nf
	$(NXF) lint tests/workflows/tissue_cell_type_dispatch.nf
	$(NXF) lint tests/workflows/integration_benchmark.nf
	$(NXF) lint tests/workflows/analysis_failures.nf
	$(NXF) lint tests/workflows/gene_resume.nf

docs-check: image-python-dev ## Validate repository Markdown links and documented Make targets
	$(DOCKER_WORKSPACE) $(PYTHON_DEV_IMAGE) python scripts/check_docs.py

docs-update: ## Update generated documentation from config/pipeline.json
	python3 scripts/check_docs.py --write

# Select a test file, node, or marker for focused iteration; default runs the suite.
PYTEST_ARGS ?=
test-unit: image-python-dev ## Run deterministic unit and output-contract tests in Docker
	$(DOCKER_WORKSPACE) -e PYTHONPATH=/work/src -e NUMBA_CACHE_DIR=/tmp $(PYTHON_DEV_IMAGE) python -m pytest -q $(PYTEST_ARGS)

CHECKS ?= publication,selection,tissues,benchmark,modes,preflight,failures,main-failures,resume,shards
test-workflow: $(VENV_DEPS) ## Run named Nextflow contract checks; set CHECKS to run a subset
	$(VENV_PYTHON) -m scripts.run_workflow_tests --nextflow "$(NXF)" --checks "$(CHECKS)"

verify: lint test-unit workflow-lint docs-check site-test site-test-browser ## Run code/site checks and a fresh multi-tissue composed workflow
	$(MAKE) run-all-test OUTDIR="$(OUTDIR)" STUDIES="$(VERIFY_STUDIES)"
	$(MAKE) site-test-workflow OUTDIR="$(OUTDIR)"
	@printf '\nFull verification passed: code, multi-tissue workflows, synthetic tissue and cross-tissue trajectories, and site checks succeeded.\n'

.PHONY: check-workflow-inventory

WORKFLOW_INVENTORY_CHECK = python3 -m scripts.check_workflow_inventory --outdir "$(OUTDIR)" --mode "$(or $(PIPELINE_MODE),full)" --cell-types "$(VERIFY_CELL_TYPES)" --clock-cell-type "$(CELL_TYPE)" --studies "$(STUDIES)"
check-workflow-inventory: OUTDIR = output/test
check-workflow-inventory: ## Validate current composed test tasks and every selected gene profile without rerunning science
	$(WORKFLOW_INVENTORY_CHECK)

.PHONY: workflow-failures
workflow-failures: ## Show task errors and failed DE models from the latest saved workflow; optional OUTDIR
	python3 -m scripts.show_workflow_failures --outdir "$(OUTDIR)"
