# Changelog

## 3.0.1 (2026-11-28)

Fixes in natural abundance correction (`khipu.analysis.correct_natural_abundance_khipu`):

- Features found by the extended search (e.g. `M+H+,H2O`, exported since 3.0.0) are skipped.
  They raised `KeyError` in 3.0.0.
- The charge of a khipu is used (from `khipugram`, or from modifications such as
  `M+H+, 2x charged`). Before, the charge was always 1.
- Only isotopologues of the tracer are corrected. Before, other isotopes (e.g. 37Cl/35Cl)
  were counted as the tracer's M1.

New: `khipu.ion_patterns.is_extended_modification()`, to tell features found by the extended
search (which can belong to several empirical compounds) from the core features of a khipu
(which belong to one).

## 3.0.0 (2026-11-28)

khipu 3 separates two workflows, regular data and isotope tracing; adds an interactive
dashboard of khipugrams; makes results reproducible; and makes the heavy dependencies
optional. Public functions used by asari and JMS keep their names and parameters.

### Upgrade notes

- **CLI default workflow is now `regular`** (natural isotopes only, 13C up to 3 atoms),
  the same as the old `-r`. For isotope-labeled data, add `--workflow tracing`.
- **Results differ slightly from 2.0.7.** On the test datasets, a few percent of
  khipus change, and more features are assigned to khipus. This comes from
  deterministic output, the new feature selection in `clean()`, and the fixes below.
- **JSON/TSV exports now include features found by the extended search** (e.g.
  `M+H+,H2O`). One such feature can belong to several khipus, so it appears in each,
  and the TSV has fewer singletons.
- **Exported values are trimmed:** `neutral_formula_mass` to 6 decimals,
  `representative_intensity` to an integer. Exported features are copies; the input
  feature dicts are still annotated in place (`isotope`, `modification`, `ion_relation`).
- **Optional dependencies:** isocor and matplotlib are no longer installed by default.
  Use `pip install "khipu-metabolomics[tracing]"` (natural abundance correction),
  `[plot]` (matplotlib khipugrams), `[viz]` (dashboard), or `[all]`.
- **Python 3.10 or newer** is required.
- `khipu.tree_formulas` was removed. Code importing it needs khipu <= 2.0.7.
- `--ratio false` now turns the ratio check off. Before, any value turned it on.

### New

- **Workflows:** `--workflow regular|tracing` and `--list_workflows`, as in asari.
  In the library: `KhipuParameters(workflow=...)` and a trailing `workflow=` parameter
  on `peaklist_to_khipu_list` and `epdsConstructor.peaks_to_epdDict`. The library
  default stays `None`, which keeps the khipu 2 behavior for asari and JMS.
- **Rules for regular data:** within each adduct, isotopologue intensities must
  decrease (M0 > M1 > M2 ...). An isotopologue that breaks this, or whose lower
  isotopologue is missing, is dismissed and can seed a new khipu. `--ratio` (isotope
  abundance ranges) applies to the regular workflow only. In tracing it is ignored;
  filter ratios after khipus are built. Set custom ranges via `isotope_search_patterns`.
- **Dashboard:** `khipu --viz results.json` opens interactive khipugrams in a browser.
  Hover shows feature details; you can zoom, play through all khipus, and search by
  neutral mass, formula or feature m/z. It also reads JSON from khipu 2 and asari.
- **Khipugrams** show only the rows and columns that have features
  (`only_occupied=False` draws the full grid). The JSON records each khipu's grid
  order (`khipugram`), so plots from JSON get the right order (13C*2 before 13C*10).
- **`KhipuParameters`:** one dataclass for mode, tolerances, patterns, charges and
  workflow. Adduct patterns follow `mode` unless given.
- **Typed patterns:** `IsotopePattern(mz_diff, name, ratio_range)` and
  `AdductPattern(mz_diff, name)`. They are still tuples, so existing pattern lists work.
- A warning when `mode='neg'` is used with the default positive-mode adducts.

### Improved algorithms

- **Feature selection in `clean()`:** among features of the same m/z (mass track),
  khipu keeps the combination with the smallest retention time variation, instead of
  choosing each feature by closeness to the median retention time. If that leaves the
  network split, the largest connected piece is kept and the rest is released. A khipu
  left with a single feature is dismissed.
- Features released from a khipu are now rebuilt from every piece. Before, only the
  last piece was followed, and the others stayed unassigned.

### Fixes

- Results no longer depend on Python's hash seed. The same input used to give e.g.
  625 or 626 khipus from run to run.
- Natural abundance correction works with the built-in isotope table. It used to need
  `isotope_data_path`.
- `snap_features_to_grid_by_best_mz` works with NumPy >= 1.24.
- `--ratio` on plain feature tables no longer crashes with `KeyError: 'height'`. It
  uses `representative_intensity` when `height` is absent.
- The library no longer writes `khipu.log` in the working directory (e.g. during asari
  runs). The CLI still does; `--log` sets the file.
- `--ppm` accepts decimals, and `-m` accepts only `pos` or `neg`.

### Packaging and development

- `pyproject.toml` replaces `setup.py`. The wheel contains only the `khipu` package
  (the 7 MB `tree_formulas.py` was removed).
- `import khipu` is fast (submodules load on use). `import khipu.extended` no longer
  loads matplotlib or isocor.
- Progress output can be silenced with `verbose=False`, and diagnostics use Python
  logging.
- Test suite with regression snapshots and API checks; CI on Python 3.10–3.13 and
  macOS, without optional extras, and against asari and JMS.
