# SpaMTP 0.99.22

* Relax wall-clock unit-test bounds on permutation Moran's *I*, SMILES cache
  fallback, and pathway Jaccard precomputation so shared CI runners do not fail
  on sub-second runner scheduling jitter, and refine methodological structure
  and statistical interpretation boundaries across Guides 1–4 and 6.

# SpaMTP 0.99.21

* Remove uncalibrated `pval`/`pval_adj` columns from
  `calculateSingleAnnotationStatistics()` and `calculateAnnotationStatistics()`,
  renaming `n_sig_path` to `n_pos_path`, using signed `max_cor` (storing
  centered correlation differences `mean_cor - mean(mean_cor)` for
  two-candidate features, standardizing by `sd` when three or more candidates
  exist, and setting `z_score` to `NA` when fewer than two finite candidates
  exist), adding a within-feature `rank` column with
  `1e-12` numerical tie snapping so the heuristic pathway-correlation
  prioritization score is not mistaken for a calibrated hypothesis test,
  defaulting `pathwayAltExp = NULL` (resolving to `"pathway_features"` when
  `pathwayScores = FALSE` and `"pathway"` when `pathwayScores = TRUE`) and
  `pathwayAssayName = NULL` (resolving to `"logcounts"` or `"pathwayScores"`
  accordingly), and adding direct gene-mapping and pathway arguments
  (`pathwayIndex`, `geneMapping`, `geneReference`, `geneIndex`,
  `geneReferenceVersion`, `geneReferenceLocalDir`, `organism`, and
  `duplicateGenes`).
* Upgrade SMILES structure deconvolution (`SMILES` engine `2.2.0`): strip both
  inorganic and organic salt counter-ions (retaining the largest organic
  fragment with deterministic canonical tie-breaking and de-duplicating repeated
  salt components before atom counting and class inference), neutralise
  deprotonated anionic sites while assigning positive-mode ionisation priors to
  permanent organic cation zwitterions (`>= 0.88` for PC, SM, and
  acylcarnitines; `0.85` for amine N-oxides such as TMAO), recompute all derived
  site-atom and evidence columns on upgrade, enforce engine-version provenance
  checks in `annotateSMILESStructure()` (warning when `overwrite = FALSE` skips
  stale columns) and `buildMZAnnotationIndex()` reuse, and cache upgraded
  `SpaMTPdb` `smiles_features` tables via `BiocFileCache` with
  attribute-invariant keys, corrupt-entry replacement, and read-only cache
  tolerance.
* Prevent m/z ambiguity inflation and improve ergonomics in
  `fishersPathwayAnalysis()`: accept an annotated `SpatialExperiment` /
  `SummarizedExperiment` (`object`, or directly via `analytes` + `features`) to
  reuse stored `annotationCandidates()`, MALDI matrix rules, measured `m/z`
  background, and `organism` metadata; require an explicit measured
  `universe = list(mzs = ...)` for standalone `mzs` input (with sub-ppm snapping
  to the measured feature universe); apply `minScore = 0.05` before mapping;
  default `ambiguity` to conservative `"exclude"` (mapping deprecated
  `"feature"` to `"exclude"` and warning when more than half of mapped peaks are
  excluded while reporting retained/excluded counts) alongside mummichog-style
  monomeric adduct and `13C` isotope empirical-compound grouping (`"empirical"`
  exact hypergeometric and `"permutation"` Monte Carlo without claiming MS1
  calibration) and legacy `"expand"`; add `pathwaySources` (defaulting
  non-human `organism` values to multi-species `kegg`, `reactome`, and
  `wikipathways`); and fall back automatically from `"auto"` `geneMapping` to
  `"ramp"` for non-human organisms or metabolite-only queries.
* Key, select, de-duplicate, and match pathway topologies in
  `pathwayNetworkPlots()` by canonical `pathwayRampId` / normalised `sourceId`
  (checking SMPDB identifiers before restricted KEGG prefixes, normalising
  broader KEGG organism prefixes, and reporting PFOCR figure-only entries
  explicitly) rather than display name, warning on ambiguous display-name
  queries, and using non-colliding `tempfile()` output paths (or user-supplied
  `file` with `overwrite = FALSE` protection).
* Fix `visualisePathways()` synonym collapsing to preserve explicit lipid class
  shorthand stems, resolve pathway members when `pathwayAllInfo = FALSE`, guard
  missing values, and replace the O(n^2) RaMP Jaccard scan with pre-split sparse
  matrix intersections; keep `plotRegionalPathways()` `pathway_coverage`
  subset-invariant when filtering enriched tables.
* Default `findRegionalPathways()` (`deList` interface) to `pvalCutoffMets = 1`
  and `pvalCutoffGenes = 1` (comparing completeness against `object`'s measured
  features rather than only rows present in `deList` and warning when
  incomplete), add `metaboliteAmbiguity = c("exclude", "expand")` (default
  `"exclude"`) and deterministic
  `duplicateMetabolites = c("max_abs", "mean")` collapsing so complete
  unambiguous ranked lists enter `fgsea()`, remove a stray `gc()`, and compute
  `group_importance` per region (`Cluster_id`).
* Default `createPathwayAssay()` to `metaboliteAmbiguity = "exclude"`,
  `outputExperiment = "pathway_features"`, and `assayName = "logcounts"`, using
  readable unique pathway names as feature rownames while recording canonical
  `pathwayRampId` and `pathwayName` in `rowData()`; require explicit
  `"logcounts"` (removing silent `"counts"` fallbacks) in
  `createPathwayObject()`, `multiOmicIntegration()`, and
  `createMergedModalityAssay()`.
* Add a `ppm` tolerance (`ppm = 50`, `action = c("error", "na")`) to
  `findNearestMZ()` and route feature matching across spatial (`imageMZPlot()`,
  `spatialMZPlot()`, `massIntensityPlot()`) and distribution (`mzBoxPlot()`,
  `mzRidgePlot()`, `mzViolinPlot()`) plotting functions through
  `findNearestMZ()` so numeric `m/z` queries resolve within `ppm` and unknown
  feature IDs raise a clear error; remove the unused `ppm` parameter and clarify
  `plusminus` Da-window summing on `imageMZAnnotationPlot()` and
  `spatialMZAnnotationPlot()`.
* Introduce `estimateDecoyRatio()` (retaining `estimateAnnotationFDR()` as a
  warned compatibility alias), rename the decoy-to-target
  diagnostic column and threshold parameter in `estimateDecoyRatio()` and
  `annotationScoreCutoff()` from `fdr`/`targetFdr` to
  `decoy_ratio`/`targetDecoyRatio`, and emit `.checkDots()` migration hints
  across renamed arguments listed in `extdata/argument-renames.csv`.
* Improve `asCardinal()` and `asSpatialExperiment()` round-trip fidelity:
  record per-pixel UIDs in `Cardinal::pixelData()` (falling back to `(x, y, run)`
  matching) so original pixel names and `colData` rows restore 1-to-1 even when
  duplicate `(x, y, run)` pixels are subsetted or reordered, preserve custom
  `assayName` and original feature/pixel order across subsetting or reordering,
  and document container slots not represented in `MSImagingExperiment`. Remove
  unused Seurat-era Cardinal wrappers (`addSSCAnnotation()`,
  `cardinalToSeurat()`, `binnedCardinalToSeurat()`).
* Replace dense O(n^2) distance weights in `findSpatiallyVariableMetabolites()`
  with sparse kNN inverse-squared distance weights (`k = 10L`, eliminating dense
  `n x n` weight-matrix allocation), change the `maxSpots` default from `5000`
  to `NULL`, add `BPPARAM` parallel execution, default to one-sided positive
  spatial autocorrelation (`alternative = "greater"`), `minDetected = 5L`, and
  row-permutation p-values (`pValueMethod = "permutation"`,
  `nPermutations = 999L` with worker-invariant per-permutation L'Ecuyer-CMRG
  RNG seeding across `BPPARAM` backends, documenting the `1 / (nPermutations + 1)`
  floor), and store per-sample results in `metadata(object)$moransi_by_sample`
  retrievable via the new `sampleId` argument of
  `getSpatiallyVariableMetabolites()`.
* Rename `refineLipids()`'s `database` argument to `grammar` (`grammar = NULL`
  checking all supported grammars by default), default
  `annotationColumn = "all_IsomerNames"`, split `;`-delimited isomer strings
  with or without trailing whitespace while preserving LIPID MAPS `;O` hydroxyl
  annotations (`"Cer 18:1;O2/16:0"`), return `NA` cleanly on non-lipid names
  without suppressing messages, guard existing columns with `overwrite = FALSE`,
  and preserve `DataFrame` inputs.
* Harden the METASPACE client (`metaspaceClient()`, `getMetaspace()`,
  `loadMetaspace()`): migrate from `httr` to `httr2` with timeout and retry,
  cache downloaded PNG ion images via `BiocFileCache` with resilient fallback
  warnings so cache write errors never discard downloaded matrices, enforce
  case-insensitive HTTPS checks before sending API keys, and mask alpha-0
  off-tissue pixels as `NA` rather than zero intensities.
* Default `mapSpatialOmics()` to `dropUnmapped = TRUE` (filling unmapped spots
  with `NA` instead of `0` when `dropUnmapped = FALSE`); guard `selectROIs()`
  (`launch = TRUE` default; set `launch = FALSE` to return the Shiny app object)
  against non-interactive sessions; and rename `addSMImage()`'s `interactive`
  argument to `launch` (`launch = interactive()` default, also raising a clear
  error if `launch = TRUE` in a non-interactive session).
* Add `fallbackUrl`, `cacheDir`, `timeout`, `retries`, and `verify` arguments to
  `loadSpaMTPData()` with upfront input validation and camelCase `localDir`
  forwarding to `SpaMTPData::spaMTPData()`.
* Share unified name + empirical value-scale assay classification
  (`.classifyAssayScale()`) across `findAllDEMs()`, `runMetabolicPCA()`, and
  `annotateSM()`; default `runMetabolicPCA()` `binMethod = NULL` (averaging
  log-scale assays instead of summing them when `binResolution` is supplied and
  warning if `binMethod = "sum"` is forced on log-scale values), default
  `assayName = "logcounts"`, and store `altExp` PCA embeddings/metadata inside
  the selected `altExp`.
* Preserve unrelated `altExp`s and `reducedDim`s in `runSpaMTPWorkflow()`
  (`preserveUnrelated = TRUE`), add configurable `workflowAssay` and
  `integratedName` output names with `overwrite = FALSE` collision protection
  (including `workflow_cluster`, `workflow_ids_*`, and `workflow_pathways_*`),
  add a concise `print.spamtp_workflow()` method (`c("spamtp_workflow", "list")`)
  so printing workflow results summarises stages instead of dumping nested
  matrices, route workflow resource acquisition through `loadSpaMTPData()`, and
  default `renderSpaMTPReport()` to `saveObject = FALSE` and `tableRows = 1000`
  (`tableRows = Inf` for uncapped CSVs) while deduplicating colocalization CSV
  labels and guarding single-observation `geom_line()` panels.
* Store `annotateSM()` candidate tables once in `metadata(data)$mz_annotation`
  instead of writing redundant copies, add formal `index = NULL` and
  `offline = FALSE` arguments with in-session LRU index reuse on `annotateSM()`
  and `annotateMZ()`, default named MALDI matrices in `maldiMatrixRules()` to
  singly charged MALDI-plausible rules (`includeComplex = FALSE`), return
  resolved `raw_mz_column` and `adducts` from `annotationInfo()` with a concise
  `print.spamtp_annotation_info()` method, default
  `returnOnlyAnnotated = FALSE`, support built-in `ms1Spectrum =
  "auto"`/`"mean"`/`"sum"`/`"median"` derivation directly from linear-intensity
  assays (rejecting log-transformed matrices), and respect `verbose = FALSE` on
  CSV export.
* Guard `buildMZAnnotationIndex()` against accidental loss of
  `attr(db, "spamtp_database")` (e.g. after `dplyr::filter()` or
  `as.data.frame()` on `chem_props`) by automatically recovering cached or
  staged `SpaMTPdb` `smiles_features` by SMILES match (and warning explicitly
  when unavailable offline).
* Add a `?SpaMTP` (`SpaMTP-package`) task-map help page and `@seealso`
  navigation links across exported functions; default `plotSpatialFeature()` to
  `assayName = NULL` (preferring `"counts"`, `"intensity"`, `"logcounts"`,
  `"normcounts"`, `"area"`, `"area_baseline_corrected"`, or `"area_raw"`), add
  `altExp`, `ppm = 50` (numeric `m/z` lookup via `findNearestMZ()`), `colours`,
  rounded four-decimal `m/z` titles, and common plotting aliases (`cols`,
  `colours`, `size`, `pointSize`) with actionable container, missing-assay, and
  `.checkDots()` stem/synonym error hints.
* Compute per-group feature means (`rowMeans`) rather than region-size-dependent
  sums (`rowSums`) in `statPlot()`, `mzBoxPlot()`, `mzViolinPlot()` (when
  `mzs = NULL`), and `mzRidgePlot()`, and auto-detect descriptive `"markers"`
  tables (`foldchange`/`p_val_adj`) alongside replicate DE tables in
  `demsHeatmap()`.
* Default log-scale analytical functions to `"logcounts"` instead of raw
  `"counts"`: `findAllDEMs()` (`"markers"`/`"replicate"` modes, also rejecting
  untransformed `"counts"`), `runMetabolicPCA()`, `findCorrelatedFeatures()`,
  `findSpatiallyVariableMetabolites()`, `summarizeFeatures()`,
  `createPathwayAssay()`, `createPathwayObject()`, `findRegionalPathways()`,
  `visualisePathways()`, `multiOmicIntegration()`,
  `createMergedModalityAssay()`, `calculateSingleAnnotationStatistics()`, and
  `calculateAnnotationStatistics()`.
* Implement `getKmeanClusters()` via `bluster::clusterRows()` and
  `bluster::KmeansParam()` with `iterMax = 100` and `nstart = 20`, returning
  factor cluster labels.
* Protect user container metadata and structure across `rowData()`/`colData()`
  updates, reject expression assay names passed to `altExp`, reserve
  `"main"`/`"primary"` and require `overwrite = TRUE` in `addTranscriptome()`,
  preserve `assayName` and clear stale metadata in `binSpaMTP()`, reuse
  `pathway_coverage` in `plotRegionalPathways()`, and treat single-sample
  objects without `sample_id` consistently during spatial-block sensitivity
  analysis.
* Support `S4Vectors::DataFrame` inputs across tabular functions and align
  `SpaMTPdb` calls with camelCase `SpaMTPdb` `>= 0.99.7` arguments.
* Improve `DelayedArray` and sparse-matrix interoperability via block-applied
  assay validation, delayed scaling (`delayed = TRUE`) in
  `createMergedModalityAssay()`, sparse/delayed preservation in `asCardinal()`
  and `asSpatialExperiment()`, >50%-nonzero dense compaction in
  `loadSpaMTPData()` and `inst/extdata/human_demo.rds`, and non-densifying
  isotope detection in `flagIsotopePeaks()`.
* Move optional interactive and specialized helper dependencies (`ggridges`,
  `htmlwidgets`, `plotly`, `rgoslin`, `shiny`) from `Imports` to `Suggests`
  with runtime guards, replace deprecated `scran::scoreMarkers()` calls with
  `scrapper::scoreMarkers()` (dropping `scran` from `Imports`), and replace
  `httr` with `httr2` and `BiocFileCache`.
* Expand statistical documentation in help pages (`findAllDEMs()`, `runDE()`,
  `fishersPathwayAnalysis()`, `findRegionalPathways()`, `runRAMPGeseca()`,
  `findCorrelatedFeatures()`, and `findSpatiallyVariableMetabolites()`).
* Improve scientific clarity and reproducibility across vignettes: document
  the rationale for `log2(1 + x)`, normalization, and scaling (Guides 1–2); add
  an own-data `SpatialExperiment` quickstart (6 core MSI calls) and parameter
  selection table (Guide 1) plus a cache directory, disk footprint, and offline
  HPC recipe section (Guide 2); replace tutorial-origin rationales with direct
  biological justifications and compute sparsity metrics inline; add an
  empirical score-cutoff sensitivity benchmark and inline top-candidate
  comparison on mouse bladder lipids from Römpp *et al.* (2010) / PRIDE
  `PXD001283` and clarify `rawMzColumn` fallback behavior (Guide 4); and clarify
  `rowData()$commonName` pathway-assay labels and within-pathway co-variation in
  `runRAMPGeseca()` (Guide 5).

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
