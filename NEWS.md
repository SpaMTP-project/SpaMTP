# SpaMTP 0.99.21

* Remove uncalibrated `pval`/`pval_adj` columns from
  `calculateSingleAnnotationStatistics()` and `calculateAnnotationStatistics()`,
  renaming `n_sig_path` to `n_pos_path` and adding a within-feature `rank`
  column so the heuristic pathway-correlation prioritization score is not
  mistaken for a calibrated hypothesis test.
* Default `findRegionalPathways()` (`deList` interface) to `pvalCutoffMets = 1`
  and `pvalCutoffGenes = 1` (warning when `< 1`) so complete ranked lists enter
  `fgsea()`, remove a stray `gc()`, and compute `group_importance` per region
  (`Cluster_id`) instead of one global constant across all rows.
* Default `createPathwayAssay()` to `metaboliteAmbiguity = "exclude"` (preventing
  ambiguous multi-compound peaks from inflating pathway coverage),
  `outputExperiment = "pathway_features"` (preventing chained calls into
  `createPathwayObject()` from overwriting the identity assay), and
  `assayName = "logcounts"`.
* Compute per-group feature means (`rowMeans`) rather than region-size-dependent
  sums (`rowSums`) in `statPlot()`, `mzBoxPlot()`, `mzViolinPlot()` (when
  `mzs = NULL`), and `mzRidgePlot()`.
* Default log-scale analytical functions to `"logcounts"` instead of raw
  `"counts"`: `findAllDEMs()` (`"markers"`/`"replicate"` modes, also rejecting
  untransformed `"counts"`), `runMetabolicPCA()`, `findCorrelatedFeatures()`,
  `findSpatiallyVariableMetabolites()`, `summarizeFeatures()`,
  `createPathwayAssay()`, `findRegionalPathways()`,
  `calculateSingleAnnotationStatistics()`, and `calculateAnnotationStatistics()`.
* Store `runMetabolicPCA(altExp = ...)` embeddings and reduction metadata inside
  the selected alternative experiment rather than overwriting the primary
  experiment's `"pca"`, allowing `multiOmicIntegration()` to reuse per-modality
  reductions directly; preserve pre-existing `reducedDims()` when
  `multiOmicIntegration(returnIntermediate = TRUE)` runs.
* Implement `getKmeanClusters()` via `bluster::clusterRows()` and
  `bluster::KmeansParam()` with `iterMax = 100` and `nstart = 20`, returning
  factor cluster labels.
* Default `annotateSM()` to `returnOnlyAnnotated = FALSE` so unannotated
  features are preserved unless subsetting is requested, and respect
  `verbose = FALSE` when writing CSV exports.
* Protect user container metadata and structure: update only target columns on
  `rowData()`/`colData()` (preserving `CharacterList`, nested `DataFrame`, and
  `mcols()` in `annotateSM()`, `addCustomMZAnnotations()`,
  `addFMP10Annotations()`, `findSpatiallyVariableMetabolites()`, and
  `getKmeanClusters()`); reject expression assay names passed to `altExp`;
  reserve `"main"`/`"primary"` and require `overwrite = TRUE` to replace an
  existing `altExp` in `addTranscriptome()`; preserve `assayName` and clear all
  stale peak-level metadata in `binSpaMTP()`; reuse stored `pathway_coverage`
  in `plotRegionalPathways()` when `database = NULL`; and tighten argument
  validation in `plotSpatialFeature()`, `flagMatrixPeaks()`,
  `flagIsotopePeaks()`, `groupAdductPeaks()`, and `runSpatialGraphPCA()`.
* Treat datasets without `colData(x)$sample_id` as a single sample during
  spatial-block sensitivity analysis (`spatialBlocks > 0`) instead of silently
  skipping block partitioning, and reject partial missing `sample_id` values.
* Support `S4Vectors::DataFrame` inputs across tabular functions (including
  `annotateSMILESStructure()`, returning a `DataFrame` when given one, plus
  `buildMZAnnotationIndex()`, `annotateMZ()`, `addCustomMZAnnotations()`,
  `addFMP10Annotations()`, `buildGeneMappingIndex()`, `findRegionalPathways()`,
  `markerRanks()`, `pathwayNetworkPlots()`, and `applySpatialAlignment()`).
* Improve `DelayedArray` and sparse-matrix interoperability: use
  `DelayedArray::blockApply()` and non-densifying sparse checks in
  `.allFiniteAssay()` / `.allNonNegativeAssay()`, use block-processed delayed
  scaling (`delayed = TRUE`) in `createMergedModalityAssay()`, accept
  `DelayedArray` inputs in `addTranscriptome()`, preserve sparse and
  `DelayedMatrix` assays in `asCardinal()` and `asSpatialExperiment()`,
  compact overly dense (>50% nonzero) `dgCMatrix` assays on load in
  `loadSpaMTPData()`, and avoid full densification in `flagIsotopePeaks()`.
* Move optional interactive and specialized helper dependencies (`ggridges`,
  `htmlwidgets`, `plotly`, `rgoslin`, `shiny`) from `Imports` to `Suggests`
  with runtime guards, reducing hard `Imports` from 48 to 43.
* Expand statistical documentation in help pages (`findAllDEMs()`, `runDE()`,
  `fishersPathwayAnalysis()`, `findRegionalPathways()`, `runRAMPGeseca()`,
  `findCorrelatedFeatures()`, and `findSpatiallyVariableMetabolites()`) with
  explicit descriptions of test statistics, null hypotheses (or descriptive
  non-test status), multiple-testing adjustment families, and statistical
  assumptions.
* Expand scientific explanations and reproducibility across the vignettes:
  document the physical/statistical rationale for `log2(1 + x)`, normalization,
  and scaling (Guides 1–2); make Guide 1 self-contained with Römpp *et al.*
  (2010) bladder lipids and note `ggspavis::plotCoords()` interoperability;
  inspect automatic provenance instead of manual `metadata()$analysis` (Guide 2);
  distinguish the published *Nature Methods* workflow from the new heuristic
  scoring model, benchmark on MS/MS-validated bladder lipids, and detail
  `metaboliteAmbiguity` handling (Guide 4); and clarify within-pathway
  co-variation in `runRAMPGeseca()` (Guide 5).

# SpaMTP 0.99.20

Spatial metabolomics and spatial multi-omics analysis using native Bioconductor
containers.

## Containers and Companion Packages

* Uses `SpatialExperiment` and `SingleCellExperiment` as primary containers for
  aligned/binned mass spectrometry imaging (MSI) and paired transcriptomics
  (`altExp(x, "transcriptome")`), `Cardinal` (`MSImagingExperiment` and
  `MSImagingArrays`) for raw or profile spectra, and optional explicit Seurat
  converters (`seuratToSpatialExperiment()`, `seuratToSingleCellExperiment()`,
  `spatialExperimentToSeurat()`, `convertSeuratToCardinal()`).
* Retrieves versioned, checksum-verified RaMP 3.0.7 chemical/pathway tables and
  HGNC gene references through `SpaMTPdb` (`loadSpaMTPDatabase()`,
  `spaMTPDatabaseInfo()`), and reference spatial multi-omics datasets through
  `SpaMTPData` (`loadSpaMTPData()`).

## Interface and Migration from Earlier GitHub Releases

* Standardises exported functions and arguments to lower `camelCase`, retaining
  `BPPARAM` for `BiocParallel` execution.
* Uses `assayName` (`smAssayName`, `stAssayName`, `mzAssayName`,
  `pathwayAssayName`) to select expression matrices within an experiment, and
  `altExp` (`smAltExp`, `stAltExp`, `mzAltExp`, `pathwayAltExp`, `modalities`)
  to select alternative experiments.
* Rejects unused or retired argument names passed through `...` with an explicit
  migration hint. See `help("argumentNaming")`, `help("experimentAccess")` and
  `system.file("extdata", "argument-renames.csv", package = "SpaMTP")` for the
  complete argument mapping table.

## Preprocessing, Matrix Storage and Embeddings

* Provides MSI import, binning, normalization and scaling via `loadSM()`,
  `readSMMatrix()`, `getMetaspace()`, `binSpaMTP()`, `normalizeSMData()`,
  `tmmNormalize()` and `scaleSMData()`.
* `normalizeSMData(..., "LogNormalize")` and TMM log output use base-2 log units
  and accept external `libSizes`; mostly nonzero results are stored as ordinary
  `matrix` objects, sparse results stay sparse, and `DelayedArray` inputs stay
  delayed.
* `scaleSMData()` returns a lazily evaluated, block-processed `DelayedMatrix`
  by default (`delayed = FALSE` materialises an in-memory matrix).
* Computes embeddings and spatial representations with `runMetabolicPCA()` and
  `multiOmicIntegration()` (via `scrapper::runPca()` and `scrapper::runUmap()`),
  `runSpatialGraphPCA()`, and `findSpatiallyVariableMetabolites()`.

## MS1 Metabolite Annotation and Quality Control

* Provides indexed `ppm`-bounded MS1 annotation via `buildMZAnnotationIndex()`,
  `queryMZAnnotationIndex()`, `annotateSM()`, `annotateMZ()`,
  `addFMP10Annotations()` and `addCustomMZAnnotations()`, using
  `MetaboCoreUtils` adduct definitions (`adductRules()`, `maldiAdductPreset()`)
  and SMILES structure priors (`deconvolveSMILES()`,
  `predictAdductsFromSMILES()`).
* Exposes ranked candidate tables and diagnostics through
  `annotationCandidates()`, `summarizeAnnotationScores()`,
  `plotAnnotationScores()`, `annotationIndexIons()` and `searchAnnotations()`
  with a unified `snake_case` candidate schema (`score`, `adduct`, `ppm_error`,
  `metabolite_names`, `ramp_ids`, `formula_status`).
* Includes opt-in peak QC and grouping helpers: `flagIsotopePeaks()`,
  `flagMatrixPeaks()`, `matrixIonTable()`, `groupAdductPeaks()`,
  `annotateAdductGroups()`, `estimateAnnotationFDR()` and
  `annotationScoreCutoff()`.

## Regional Analysis, Gene Mapping and Multi-Omic Pathways

* `findAllDEMs()` ranks descriptive regional markers (`feature` and `group`
  columns) by default, while `runDE()` and `runPooling()` support explicit
  replicate contrasts with `foldChangeThreshold`; `markerRanks()` formats rank
  matrices for pathway enrichment.
* Maps human gene symbols and identifiers against versioned HGNC archives via
  `buildGeneMappingIndex()`, `mapGeneIdentifiers()`,
  `annotateGeneIdentifiers()` and `buildPathwayIndex()`.
* Supports metabolite, gene and joint multi-omic pathway analysis and network
  visualisation via `fishersPathwayAnalysis()`, `findRegionalPathways()`,
  `createPathwayAssay()`, `createPathwayObject()`, `pathwayMapping()`,
  `visualisePathways()`, `plotPathwaysSpatially()`, `pathwayNetworkPlots()` and
  `embedPathwayNetwork()`.

## Spatial Alignment, Plotting and End-to-End Workflows

* Registers and pairs spatial modalities with `applySpatialAlignment()` and
  `mapSpatialOmics()`.
* Provides spatial and diagnostic plots (`plotSpatialFeature()`,
  `plotSpatialLabels()`, `imageMZPlot()`, `imageMZAnnotationPlot()`,
  `plot3DFeature()`, `densityMap()`, `summarizeFeatures()`) and reproducible
  multi-omic workflows and HTML reports (`runSpaMTPWorkflow()`,
  `analyzeSpaMTPRegions()`, `workflowMarkers()`, `workflowMetrics()`,
  `plotSpaMTPWorkflow()`, `renderSpaMTPReport()`).
