.PHONY: help validate inventory catalog sync research-preview research-sync research-validate

help:
	@printf '%s\n' \
	  'AIVC Benchmark maintenance commands:' \
	  '  make validate   Validate configs, scripts, links, and repository size' \
	  '  make inventory  Rebuild manifests/file_inventory.tsv' \
	  '  make catalog    Rebuild docs/code_catalog.md from source files' \
	  '  make sync       Refresh selected artifacts from the original workspace'

validate:
	bash tools/validate_benchmark_repo.sh

inventory:
	bash tools/build_inventory.sh

catalog:
	python3 tools/build_code_catalog.py

sync:
	bash tools/sync_selected_artifacts.sh

research-preview:
	python3 tools/sync_research_extensions.py

research-sync:
	python3 tools/sync_research_extensions.py --apply

research-validate:
	python3 tools/validate_research_extensions.py
