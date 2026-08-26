# PPT QA summary (2026-08-26)

- Slides: 10
- Structural inspection: passed
- Accessibility errors: 0; warnings: 82
- Layout lint: 12 heuristic errors, 10 warnings across the full legacy deck
- New four-layer held-out-context slide: 0 errors, 2 warnings
- Inventory issues: 0

The layout linter's full-deck errors are pre-existing rail/card heuristic matches. The new slide has no layout errors; its warnings treat the thin header divider and capability-title boxes as rail/card patterns. The accessibility warnings are predominantly pre-existing small labels and filename-derived image alt text.

Visual QA performed on the generated four-layer context figure: contexts are consistently ordered by real test perturbed-cell count (more to fewer) with counts shown in tick labels. Shared legend, capability headers, axes, baseline shading, metric directions, and Stack Energy N/A note are readable without overlap. PowerPoint slide rendering was not available because LibreOffice/soffice is not installed on this server.
