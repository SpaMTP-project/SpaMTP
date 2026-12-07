#' SpaMTP: Spatial Metabolomics and Multi-Omics Analysis
#'
#' `SpaMTP` analyses mass spectrometry imaging (MSI) data and integrates them
#' with paired spatial transcriptomics using Bioconductor containers
#' (`SpatialExperiment`, `SingleCellExperiment`, and `Cardinal`). Reference
#' chemical/pathway tables and experimental datasets are provided by the
#' companion packages `SpaMTPdb` and `SpaMTPData`.
#'
#' # 1. Containers, Data Access and IO
#'
#' * **Datasets and reference tables:** [loadSpaMTPData()],
#'   [loadSpaMTPDatabase()], [spaMTPDatabaseInfo()].
#' * **MSI import and export:** [readSMMatrix()], [loadSM()],
#'   [loadMetaspace()], [getMetaspace()], [saveSpaMTPData()].
#' * **Container conversion and pairing:** [asSpatialExperiment()],
#'   [asCardinal()], [cardinalToSpatialExperiment()],
#'   [spatialExperimentToCardinal()], [seuratToSpatialExperiment()],
#'   [addTranscriptome()], [addSpatialImage()].
#' * **Container and naming conventions:** [experimentAccess],
#'   [argumentNaming].
#'
#' # 2. Preprocessing, Normalization, Binning and Alignment
#'
#' * **Normalization and scaling:** [normalizeSMData()] (per-pixel TIC, RC, or
#'   `LogNormalize`), [tmmNormalize()] (between-group TMM scaling),
#'   [scaleSMData()] (lazy `DelayedMatrix` feature centring/scaling).
#' * **Mass binning:** [binSpaMTP()] (primary mass-axis binning on `Cardinal`
#'   or `SpatialExperiment` containers; contrast with [binMetabolites()], which
#'   sums selected features into `colData()`).
#' * **Spatial registration, pairing and ROIs:** [applySpatialAlignment()],
#'   [alignSpatialOmics()], [mapSpatialOmics()], [selectROIs()], [addSMImage()].
#'
#' # 3. MS1 Annotation, SMILES Priors and Lipid Refinement
#'
#' * **Container and vector MS1 annotation:** [annotateSM()] (primary container
#'   entry point), [buildMZAnnotationIndex()], [queryMZAnnotationIndex()],
#'   [annotateMZ()] (direct numeric `m/z` vector lookup),
#'   [addFMP10Annotations()], [addCustomMZAnnotations()].
#' * **Candidate inspection and QC diagnostics:** [annotationCandidates()],
#'   [summarizeAnnotationScores()], [annotationInfo()], [estimateDecoyRatio()],
#'   [annotationScoreCutoff()], [flagIsotopePeaks()], [flagMatrixPeaks()].
#' * **Chemical priors and lipid nomenclature:** [deconvolveSMILES()],
#'   [annotateSMILESStructure()], [predictAdductsFromSMILES()],
#'   [refineLipids()].
#'
#' # 4. Spatial Structure, Autocorrelation and Differential Analysis
#'
#' * **Embeddings and multi-omic integration:** [runMetabolicPCA()],
#'   [runSpatialGraphPCA()], [multiOmicIntegration()], [getKmeanClusters()].
#' * **Spatial autocorrelation:** [findSpatiallyVariableMetabolites()],
#'   [getSpatiallyVariableMetabolites()].
#' * **Regional markers, replicate DE and cross-omic correlation:**
#'   [findAllDEMs()] (descriptive regional markers or biological-replicate
#'   contrasts; contrast with low-level [runDE()]), [findCorrelatedFeatures()],
#'   [summarizeFeatures()].
#'
#' # 5. Pathway Assays, Enrichment and Networks
#'
#' * **Identity mapping and pathway assays:** [buildGeneMappingIndex()],
#'   [mapGeneIdentifiers()], [annotateGeneIdentifiers()], [buildPathwayIndex()],
#'   [createPathwayAssay()], [createPathwayObject()].
#' * **Enrichment, co-variation and candidate ranking:**
#'   [findRegionalPathways()] (complete-rank regional GSEA),
#'   [fishersPathwayAnalysis()] (foreground vs measured-universe ORA),
#'   [runRAMPGeseca()] (within-pathway spatial co-variation),
#'   [calculateSingleAnnotationStatistics()].
#' * **Interactive pathway networks:** [pathwayNetworkPlots()],
#'   [embedPathwayNetwork()].
#'
#' # 6. Spatial and Statistical Visualization
#'
#' * **Coordinate feature and label maps:** [plotSpatialFeature()] (general
#'   feature or numeric `m/z` maps across primary and `altExp` layers),
#'   [plotSpatialLabels()] (categorical region/cluster maps),
#'   [findNearestMZ()].
#' * **MSI mass-window and optical-overlay maps:** [imageMZPlot()],
#'   [spatialMZPlot()], [imageMZAnnotationPlot()],
#'   [spatialMZAnnotationPlot()], [plot3DFeature()],
#'   [interactiveSpatialPlot()].
#' * **Spectra, distributions and heatmaps:** [massIntensityPlot()],
#'   [mzViolinPlot()], [mzBoxPlot()], [mzRidgePlot()], [demsHeatmap()].
#' * **Pathway summaries:** [plotRegionalPathways()], [visualisePathways()],
#'   [plotPathwaysSpatially()].
#'
#' # 7. Automated Workflows and Reproducible Reports
#'
#' * **End-to-end execution and HTML reporting:** [runSpaMTPWorkflow()],
#'   [renderSpaMTPReport()], [plotSpaMTPWorkflow()],
#'   [analyzeSpaMTPRegions()], [workflowMarkers()], [workflowMetrics()].
#'
#' @keywords internal
#' @name SpaMTP-package
#' @aliases SpaMTP SpaMTP-package
"_PACKAGE"

.onLoad <- function(libname, pkgname) {
    registerS3method(
        "print",
        "spamtp_workflow",
        print.spamtp_workflow,
        envir = asNamespace("base")
    )
}
