$(VENV_PYTHON):
	python3 -m venv --copies .venv

$(VENV_DEPS): $(VENV_PYTHON) pyproject.toml requirements.lock requirements.dev.lock
	$(VENV_PYTHON) -m pip install -r requirements.dev.lock
	$(VENV_PYTHON) -m pip install --no-deps --no-build-isolation -e '.[dev,qc]'
	touch $(VENV_DEPS)

install: $(VENV_DEPS) ## Install development/QC dependencies into the local .venv

.PHONY: lint-local test-unit-local
lint-local test-unit-local: $(VENV_DEPS)
lint-local: ## Run Ruff in the locked local .venv
test-unit-local: ## Run focused tests in the local .venv with PYTEST_ARGS
lint: image-python-dev ## Run Ruff in the locked Python development image
test-unit: image-python-dev ## Run deterministic unit and output-contract tests in Docker

lint test-unit: CHECK_PYTHON = $(DOCKER_WORKSPACE) -e PYTHONPATH=/work/src -e NUMBA_CACHE_DIR=/tmp $(PYTHON_DEV_IMAGE) python
lint-local test-unit-local: CHECK_PYTHON = PYTHONPATH=src NUMBA_CACHE_DIR=/tmp $(VENV_PYTHON)
lint lint-local:
	$(CHECK_PYTHON) -m ruff check src scripts tests
	$(CHECK_PYTHON) -m ruff check --select F821 reports

PYTEST_ARGS ?=
test-unit test-unit-local:
	$(CHECK_PYTHON) -m pytest -q $(PYTEST_ARGS)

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

# The Python runner owns the complete list of checks.
test-workflow: $(VENV_DEPS) ## Run workflow checks, optionally selecting CHECKS=name,name
	$(VENV_PYTHON) -m scripts.run_workflow_tests --nextflow "$(NXF)" $(if $(filter undefined,$(origin CHECKS)),,--checks "$(CHECKS)")

verify: lint test-unit workflow-lint docs-check site-test site-test-browser ## Run code/site checks and a fresh multi-tissue composed workflow
	$(MAKE) run-all-test OUTDIR="output/test" STUDIES="$(VERIFY_STUDIES)"
	$(MAKE) site-test-workflow OUTDIR="output/test"
	@printf '\nFull verification passed: code, multi-tissue workflows, synthetic tissue and cross-tissue trajectories, and site checks succeeded.\n'

.PHONY: check-workflow-inventory

WORKFLOW_INVENTORY_CHECK = python3 -m scripts.check_workflow_inventory --outdir "$(OUTDIR)" --mode "$(or $(PIPELINE_MODE),full)" --cell-types "$(VERIFY_CELL_TYPES)" --clock-cell-type "$(CELL_TYPE)" --studies "$(STUDIES)"
check-workflow-inventory: OUTDIR = output/test
check-workflow-inventory: ## Validate current composed test tasks and every selected gene profile without rerunning science
	$(WORKFLOW_INVENTORY_CHECK)

.PHONY: workflow-failures
workflow-failures: ## Show task errors and failed DE models from the latest saved workflow; optional OUTDIR
	python3 -m scripts.show_workflow_failures --outdir "$(OUTDIR)"
