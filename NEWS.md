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
