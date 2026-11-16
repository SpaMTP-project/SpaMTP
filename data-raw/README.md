# Maintainer data recipes

SpaMTP loads annotation databases through SpaMTPdb. Large RaMP tables,
pathway graphs and experimental resources are not bundled in this software
package. SpaMTPdb owns annotation manifests and publication recipes;
SpaMTPData owns experimental datasets.

## Current recipes

* `create_spamtp_example.R` regenerates `data/spamtp_example.rda`, the compact
  synthetic dataset used in offline help-page examples.
* `inst/workflows/prepare_vignette_data.R` reproduces the compact real-tissue
  examples in `inst/extdata/`. See `help("vignetteData", package = "SpaMTP")`
  for their provenance and selection rules.
* `inst/workflows/prepare_mouse_brain.R` and `inst/workflows/run_mouse_brain.R`
  prepare mouse-brain inputs and run the complete workflow; see
  [the workflow guide](../inst/workflows/README.md).

For annotation resource updates, follow
[SpaMTPdb's maintainer guide](https://github.com/BCRL-tylu/SpaMTPdb/blob/main/CONTRIBUTING.md).
New content needs a new resource version and verified external files.

## Local output

This directory is excluded from R package builds. Do not add large SQLite
databases, downloaded resources or generated reports to the package source.
