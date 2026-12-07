test_that("CSV import chooses storage without changing values or metadata", {
    cases <- list(
        dense = rbind(c(1, 2, 3), c(4, 5, 6)),
        sparse = rbind(c(0, 2, 0), c(0, 0, 6)),
        half = rbind(c(1, 0, 3), c(0, 5, 0)),
        zero = matrix(0, 2, 3),
        missing = rbind(c(NA, 0, 0), c(0, 0, 6))
    )
    for (name in names(cases)) {
        values <- cases[[name]]
        table <- data.frame(
            x = c(1, 2, 1), y = c(1, 1, 2),
            mz100.1 = values[1, ], mz200.2 = values[2, ]
        )
        path <- withr::local_tempfile(fileext = ".csv")
        utils::write.csv(table, path, row.names = FALSE)
        object <- readSMMatrix(path,
            mzPrefix = "mz", sampleId = "sample", verbose = FALSE
        )
        counts <- SummarizedExperiment::assay(object, "counts")
        if (name == "dense") {
            expect_true(is.matrix(counts))
            expect_type(counts, "double")
        } else {
            expect_s4_class(counts, "dgCMatrix")
        }
        expect_equal(unname(as.matrix(counts)), values)
        expect_identical(rownames(object), c("mz-100.1", "mz-200.2"))
        expect_identical(colnames(object), c("1_1", "2_1", "1_2"))
        expect_equal(SummarizedExperiment::rowData(object)$mz, c(100.1, 200.2))
        expect_equal(
            unname(SpatialExperiment::spatialCoords(object)),
            unname(as.matrix(table[c("x", "y")]))
        )
        expect_false("orig.ident" %in% colnames(SummarizedExperiment::colData(object)))
        expect_identical(object$sample_id, rep("sample", 3))
        expect_null(SingleCellExperiment::mainExpName(object))
        expect_null(S4Vectors::metadata(object)$spamtp_assay_name)
    }
    named_path <- withr::local_tempfile(fileext = ".csv")
    utils::write.csv(data.frame(x = 1:2, y = 1, mz100 = c(1, 2)), named_path, row.names = FALSE)
    named_obj <- readSMMatrix(named_path, mzPrefix = "mz", mainExpName = "MSI", verbose = FALSE)
    expect_identical(SingleCellExperiment::mainExpName(named_obj), "MSI")
})

test_that("single-feature CSVs retain a two-dimensional assay", {
    path <- withr::local_tempfile(fileext = ".csv")
    table <- data.frame(
        ignored = letters[1:3], x = 1:3, y = 1,
        mz100.1 = c(0, 7, 0)
    )
    utils::write.csv(table, path, row.names = FALSE)
    object <- readSMMatrix(path,
        featureStartColumn = 2, mzPrefix = "mz", verbose = FALSE
    )
    expect_identical(dim(object), c(1L, 3L))
    counts <- SummarizedExperiment::assay(object, "counts")
    expect_s4_class(counts, "dgCMatrix")
    expect_equal(unname(as.matrix(counts)), matrix(c(0, 7, 0), nrow = 1))
    expect_identical(rownames(object), "mz-100.1")
    expect_identical(colnames(object), c("1_1", "2_1", "3_1"))
})

test_that("square sparse CSVs retain all values in a general sparse matrix", {
    path <- withr::local_tempfile(fileext = ".csv")
    table <- data.frame(
        x = 1:3, y = 1,
        mz100 = c(1, 0, 0), mz200 = c(2, 3, 0), mz300 = c(0, 0, 4)
    )
    utils::write.csv(table, path, row.names = FALSE)
    object <- readSMMatrix(path, mzPrefix = "mz", verbose = FALSE)
    counts <- SummarizedExperiment::assay(object, "counts")
    expect_s4_class(counts, "dgCMatrix")
    expect_equal(unname(as.matrix(counts)), unname(t(as.matrix(table[3:5]))))
})

test_that("large integer intensities are read as double values", {
    path <- withr::local_tempfile(fileext = ".csv")
    writeLines(c("x,y,mz100", "1,1,3000000000", "2,1,4000000000"), path)
    object <- readSMMatrix(path, mzPrefix = "mz", verbose = FALSE)
    counts <- SummarizedExperiment::assay(object, "counts")
    expect_type(counts, "double")
    expect_equal(unname(counts), matrix(c(3e9, 4e9), nrow = 1))
})

test_that("CSV import diagnoses missing and nonnumeric intensity columns", {
    path <- withr::local_tempfile(fileext = ".csv")
    writeLines(c("x,y", "1,1", "2,1"), path)
    expect_error(readSMMatrix(path, verbose = FALSE), "at least one m/z")
    writeLines(c("x,y,mz100", "1,1,text", "2,1,3"), path)
    expect_error(
        readSMMatrix(path, mzPrefix = "mz", verbose = FALSE),
        "Intensity columns must contain numeric"
    )
})

test_that("compaction preserves delayed assays and default dense storage", {
    values <- matrix(c(0, 0, 0, 1), 2)
    expect_identical(.compactAssay(values), values)
    delayed <- DelayedArray::DelayedArray(values)
    expect_identical(.compactAssay(delayed, sparsify = TRUE), delayed)
    denseMissing <- matrix(c(NA, NA, 1, 0), 2)
    expect_identical(.compactAssay(denseMissing, sparsify = TRUE), denseMissing)
})

test_that("normalization rejects invalid sparse and delayed intensities", {
    for (value in c(Inf, -Inf, NA_real_, NaN, -1)) {
        sparse <- Matrix::sparseMatrix(
            i = c(1, 2), j = c(1, 4), x = c(value, 1), dims = c(2, 4)
        )
        for (counts in list(sparse, DelayedArray::DelayedArray(sparse))) {
            object <- SingleCellExperiment::SingleCellExperiment(
                assays = list(counts = counts),
                colData = S4Vectors::DataFrame(group = c("A", "A", "B", "B"))
            )
            expect_error(normalizeSMData(object, verbose = FALSE),
                "finite, non-negative"
            )
            expect_error(tmmNormalize(object, ident = "group", refIdent = "A"), "finite, non-negative")
        }
    }
})

test_that("DelayedArray and sparse checks, delayed merging, and Cardinal conversion avoid densification", {
    sp <- Matrix::Matrix(c(1, 0, 2, 0, 3, 4, 0, 5), nrow = 2, ncol = 4, sparse = TRUE,
        dimnames = list(c("mz-100", "mz-200"), paste0("p", 1:4)))
    da <- DelayedArray::DelayedArray(sp)
    expect_true(.allFiniteAssay(sp))
    expect_true(.allFiniteAssay(da))
    expect_true(.allNonNegativeAssay(sp))
    expect_true(.allNonNegativeAssay(da))
    expect_false(.allNonNegativeAssay(DelayedArray::DelayedArray(matrix(c(1, -1, 2, 3), 2))))

    spe <- SpatialExperiment::SpatialExperiment(
        assays = list(counts = da),
        rowData = S4Vectors::DataFrame(mz = c(100, 200), row.names = c("mz-100", "mz-200")),
        colData = S4Vectors::DataFrame(row.names = paste0("p", 1:4)),
        spatialCoords = cbind(x = 1:4, y = c(1, 1, 2, 2))
    )
    card_da <- asCardinal(spe)
    expect_true(methods::is(Cardinal::spectra(card_da), "DelayedMatrix"))
    spe_roundtrip <- asSpatialExperiment(card_da)
    expect_true(methods::is(SummarizedExperiment::assay(spe_roundtrip, "counts"), "DelayedMatrix"))

    SummarizedExperiment::assay(spe, "counts") <- sp
    card_sp <- asCardinal(spe)
    expect_true(methods::is(Cardinal::spectra(card_sp), "dgCMatrix"))

    rna <- Matrix::Matrix(c(2, 0, 4, 6), nrow = 1, ncol = 4, sparse = TRUE,
        dimnames = list("gene1", paste0("p", 1:4)))
    spe <- addTranscriptome(spe, rna)
    merged_obj <- createMergedModalityAssay(
        spe,
        modalities = c("main", "transcriptome"),
        assayName = "counts"
    )
    merged_assay <- SummarizedExperiment::assay(
        SingleCellExperiment::altExp(merged_obj, "merged"), "scaled"
    )
    expect_true(methods::is(merged_assay, "DelayedMatrix"))
    expect_equal(dim(merged_assay), c(3L, 4L))
})

test_that("multiOmicIntegration preserves pre-existing reducedDims when returnIntermediate = TRUE", {
    withr::local_seed(42)
    spe <- SpatialExperiment::SpatialExperiment(
        assays = list(logcounts = matrix(stats::rnorm(40), nrow = 5,
            dimnames = list(paste0("mz-", 1:5), paste0("p", 1:8)))),
        rowData = S4Vectors::DataFrame(mz = seq(100, 500, by = 100)),
        colData = S4Vectors::DataFrame(region = rep(c("A", "B"), each = 4),
            row.names = paste0("p", 1:8)),
        spatialCoords = cbind(x = 1:8, y = rep(1:2, 4))
    )
    SingleCellExperiment::reducedDim(spe, "custom_umap") <- matrix(seq_len(16), nrow = 8, ncol = 2)
    rna <- SingleCellExperiment::SingleCellExperiment(
        assays = list(logcounts = matrix(stats::rnorm(32), nrow = 4,
            dimnames = list(paste0("g", 1:4), paste0("p", 1:8))))
    )
    SingleCellExperiment::reducedDim(rna, "rna_custom") <- matrix(seq_len(16), nrow = 8, ncol = 2)
    SingleCellExperiment::altExp(spe, "transcriptome") <- rna

    out <- multiOmicIntegration(
        spe, dimsList = list(1:2, 1:2), returnIntermediate = TRUE, verbose = FALSE
    )
    expect_true(all(c("custom_umap", "pca", "integrated") %in% SingleCellExperiment::reducedDimNames(out)))
    expect_true(all(c("rna_custom", "pca") %in%
        SingleCellExperiment::reducedDimNames(SingleCellExperiment::altExp(out, "transcriptome"))))
})

test_that("findAllDEMs handles missing sample_id in spatial blocks and guards untransformed counts", {
    withr::local_seed(11)
    spe <- SpatialExperiment::SpatialExperiment(
        assays = list(
            counts = matrix(stats::rpois(120, 20), nrow = 4,
                dimnames = list(paste0("mz-", 1:4), paste0("p", 1:30))),
            logcounts = matrix(stats::rnorm(120, mean = 5), nrow = 4,
                dimnames = list(paste0("mz-", 1:4), paste0("p", 1:30)))
        ),
        colData = S4Vectors::DataFrame(region = rep(c("A", "B"), each = 15),
            row.names = paste0("p", 1:30)),
        spatialCoords = cbind(x = rep(1:6, 5), y = rep(1:5, each = 6))
    )
    SummarizedExperiment::colData(spe)$sample_id <- NULL
    expect_error(findAllDEMs(spe, "region", assayName = "counts"), "untransformed.*counts")
    res <- findAllDEMs(spe, "region", spatialBlocks = 3, verbose = FALSE)
    expect_identical(res$status, "completed")
    expect_true(all(res$DEMs$stability_fits > 0L))
    spe_bad <- SpatialExperiment::SpatialExperiment(
        assays = SummarizedExperiment::assays(spe),
        colData = S4Vectors::DataFrame(
            region = rep(c("A", "B"), each = 15),
            sample_id = c(NA_character_, rep("s1", 29)),
            row.names = paste0("p", 1:30)
        ),
        spatialCoords = SpatialExperiment::spatialCoords(spe)
    )
    expect_error(findAllDEMs(spe_bad, "region", spatialBlocks = 3, verbose = FALSE), "sample_id")
})

test_that("S4Vectors::DataFrame inputs work across annotation and mapping utilities", {
    compounds <- S4Vectors::DataFrame(
        smiles = c("CCO", "CC(O)C(O)=O"),
        row.names = c("ethanol", "lactic_acid")
    )
    annotated <- annotateSMILESStructure(compounds)
    expect_s4_class(annotated, "DataFrame")
    expect_identical(rownames(annotated), c("ethanol", "lactic_acid"))
    expect_equal(annotated$alcohol_hydroxyl_sites, c(1L, 1L))
    expect_equal(annotated$carboxyl_sites, c(0L, 1L))

    db_df <- S4Vectors::DataFrame(
        id = "c1", name = "2HG", formula = "C5H8O5",
        exactmass = 148.037173366, iso_smiles = "OC(CCC(=O)O)C(=O)O"
    )
    idx <- buildMZAnnotationIndex(db_df, polarity = "positive", adducts = "M+H")
    expect_s3_class(idx, "spamtp_mz_index")

    data(spamtp_example, package = "SpaMTP")
    spe <- spamtp_example$experiment
    custom <- S4Vectors::DataFrame(annotation = "custom_hit", mass = 500)
    spe2 <- addCustomMZAnnotations(spe, custom)
    expect_true(any(grepl("custom_hit", SummarizedExperiment::rowData(spe2)$all_IsomerNames)))
})

test_that("loadSpaMTPData metadata sanitizer compacts overly dense sparse assays", {
    dense_sp <- Matrix::Matrix(seq_len(20), nrow = 4, ncol = 5, sparse = TRUE,
        dimnames = list(paste0("mz-", 1:4), paste0("p", 1:5)))
    sparse_rna <- Matrix::Matrix(c(1, rep(0, 19)), nrow = 4, ncol = 5, sparse = TRUE,
        dimnames = list(paste0("g", 1:4), paste0("p", 1:5)))
    spe <- SpatialExperiment::SpatialExperiment(
        assays = list(counts = dense_sp),
        spatialCoords = cbind(x = 1:5, y = 1)
    )
    SingleCellExperiment::altExp(spe, "transcriptome") <-
        SingleCellExperiment::SingleCellExperiment(assays = list(counts = sparse_rna))
    cleaned <- SpaMTP:::.sanitizeExperimentMetadata(spe, sampleLabel = "test")
    expect_true(is.matrix(SummarizedExperiment::assay(cleaned, "counts")))
    expect_true(methods::is(
        SummarizedExperiment::assay(SingleCellExperiment::altExp(cleaned, "transcriptome"), "counts"),
        "dgCMatrix"
    ))
})

test_that("findRegionalPathways ranks full DE tables by default and computes per-region group_importance", {
    data(spamtp_example, package = "SpaMTP")
    spe <- spamtp_example$experiment
    db <- spamtp_example$database
    genes_all <- rownames(SingleCellExperiment::altExp(spe, "transcriptome"))
    de_df <- S4Vectors::DataFrame(
        feature = c(genes_all, genes_all),
        group = rep(c("left", "right"), each = length(genes_all)),
        avg_log2FC = c(seq(3, -3, length.out = length(genes_all)), seq(-2, 4, length.out = length(genes_all))),
        p_val_adj = rep(c(0.01, 0.5), length.out = 2L * length(genes_all))
    )
    seen <- list()
    testthat::local_mocked_bindings(fgsea = function(pathways, stats, ...) {
        seen[[length(seen) + 1L]] <<- stats
        data.table::data.table(
            pathway = names(pathways),
            pval = rep(0.02, length(pathways)),
            padj = rep(0.04, length(pathways)),
            log2err = rep(0.1, length(pathways)),
            ES = rep(0.5, length(pathways)),
            NES = if (length(seen) == 1L) seq_along(pathways) else seq_along(pathways) * 2,
            size = lengths(pathways),
            leadingEdge = unname(pathways)
        )
    }, .package = "fgsea")
    res <- findRegionalPathways(
        spe, ident = "region", deList = list(genes = de_df),
        analyteTypes = "genes", database = db, geneMapping = "ramp",
        organism = "custom", minPathSize = 1, verbose = FALSE
    )
    expect_equal(length(seen[[1L]]), length(genes_all))
    expect_true("group_importance" %in% names(res))
    imp_by_cluster <- tapply(res$group_importance, res$Cluster_id, unique)
    expected_by_cluster <- tapply(abs(res$NES), res$Cluster_id, sum)
    expect_equal(as.numeric(imp_by_cluster), as.numeric(expected_by_cluster[names(imp_by_cluster)]))
    expect_gt(length(unique(res$group_importance)), 1L)

    expect_warning(
        findRegionalPathways(
            spe, ident = "region", deList = list(genes = de_df),
            analyteTypes = "genes", database = db, geneMapping = "ramp",
            organism = "custom", minPathSize = 1, pvalCutoffGenes = 0.05, verbose = FALSE
        ),
        "Pre-filtering"
    )

    p <- plotRegionalPathways(res)
    expect_s3_class(p, "ggplot")
})

test_that("createPathwayAssay defaults exclude ambiguity and chain cleanly into createPathwayObject", {
    data(spamtp_example, package = "SpaMTP")
    spe <- spamtp_example$experiment
    db <- spamtp_example$database
    index <- buildPathwayIndex(db)
    chained <- createPathwayAssay(
        spe, analyteType = "genes", altExp = "transcriptome",
        pathwayIndex = index, verbose = FALSE
    )
    expect_true("pathway_features" %in% SingleCellExperiment::altExpNames(chained))
    expect_identical(
        SummarizedExperiment::assayNames(SingleCellExperiment::altExp(chained, "pathway_features")),
        "logcounts"
    )
    chained <- createPathwayObject(chained, altExp = "pathway_features", pathwayIndex = index)
    expect_true(all(c("pathway_features", "pathway") %in% SingleCellExperiment::altExpNames(chained)))

    # Metabolite default excludes multi-compound ambiguous mass features
    E <- matrix(seq_len(12), nrow = 3, dimnames = list(c("mz-10", "mz-20", "mz-30"), paste0("p", 1:4)))
    obj <- SingleCellExperiment::SingleCellExperiment(
        assays = list(logcounts = E),
        rowData = S4Vectors::DataFrame(mz = c(10, 20, 30))
    )
    ann <- data.frame(
        observed_mz = c(10, 20, 30), adduct = "M+H",
        ramp_ids = c("RAMP_C_1", "RAMP_C_2", "RAMP_C_1; RAMP_C_2"),
        score = 0.9, mass_score = 0.99, chemical_score = 1,
        isotope_score = NA_real_, adduct_network_score = NA_real_
    )
    S4Vectors::metadata(obj)$mz_annotation <- list(
        results = ann, metadata = list(engine = "indexed-chemical-v2", ramp_version = "fixture")
    )
    mini_db <- list(
        chem_props = data.frame(ramp_id = c("RAMP_C_1", "RAMP_C_2"), common_name = c("a", "b"), chem_source_id = c("h1", "h2")),
        source_df = data.frame(rampId = c("RAMP_C_1", "RAMP_C_2"))
    )
    mapped <- createPathwayAssay(obj, database = mini_db, verbose = FALSE)
    audit <- pathwayMapping(mapped, "pathway_features")
    expect_identical(audit$ambiguity, "exclude")
    expect_identical(audit$excluded_conflicts, "mz-30")
})

test_that("statPlot uses per-group means rather than sums across unequal region sizes", {
    mat <- matrix(rep(c(10, 20), each = 12), nrow = 2, byrow = TRUE,
        dimnames = list(c("ion1", "ion2"), paste0("p", 1:12)))
    spe <- SpatialExperiment::SpatialExperiment(
        assays = list(counts = mat),
        colData = S4Vectors::DataFrame(region = c(rep("small", 2), rep("large", 10)), row.names = colnames(mat)),
        spatialCoords = cbind(x = 1:12, y = 1)
    )
    stats <- statPlot(spe, groupBy = "region")
    expect_equal(stats$x[stats$mz == "ion1" & stats$var == "small"], 10)
    expect_equal(stats$x[stats$mz == "ion1" & stats$var == "large"], 10)
    expect_equal(stats$x[stats$mz == "ion2" & stats$var == "small"], 20)
    expect_equal(stats$x[stats$mz == "ion2" & stats$var == "large"], 20)
})

test_that("rowData and colData updates preserve CharacterList columns and mcols", {
    data(spamtp_example, package = "SpaMTP")
    spe <- spamtp_example$experiment
    SummarizedExperiment::rowData(spe)$tags <- IRanges::CharacterList(
        lapply(seq_len(nrow(spe)), function(i) c("t1", paste0("t", i)))
    )
    S4Vectors::mcols(SummarizedExperiment::rowData(spe))$source <- "user"
    SummarizedExperiment::colData(spe)$cell_tags <- IRanges::CharacterList(
        lapply(seq_len(ncol(spe)), function(i) c("c1", paste0("c", i)))
    )
    S4Vectors::mcols(SummarizedExperiment::colData(spe))$origin <- "experiment"

    # getKmeanClusters preserves colData CharacterList and returns factor
    clustered <- getKmeanClusters(spe, reduction = "pca", clusters = 2)
    expect_true(is.factor(clustered$spatial_clusters))
    expect_s4_class(SummarizedExperiment::colData(clustered)$cell_tags, "CharacterList")
    expect_identical(
        S4Vectors::mcols(SummarizedExperiment::colData(clustered))$origin[1],
        "experiment"
    )

    # annotateSM preserves rowData CharacterList, defaults returnOnlyAnnotated = FALSE, respects verbose = FALSE
    idx <- buildMZAnnotationIndex(spamtp_example$metabolites, adducts = "M+H")
    prefix <- tempfile("ann-")
    expect_silent(
        ann <- annotateSM(spe, index = idx, rawMzColumn = "mz", ppm = 5, filepath = prefix, verbose = FALSE)
    )
    expect_identical(nrow(ann), nrow(spe))
    expect_s4_class(SummarizedExperiment::rowData(ann)$tags, "CharacterList")
    expect_true(file.exists(paste0(prefix, "_annotated_mz_peaks.csv")))
    unlink(paste0(prefix, "_annotated_mz_peaks.csv"))

    # addCustomMZAnnotations and addFMP10Annotations (with DataFrame) preserve CharacterList
    custom <- S4Vectors::DataFrame(annotation = "custom_hit", mass = 500)
    c_spe <- addCustomMZAnnotations(spe, custom)
    expect_s4_class(SummarizedExperiment::rowData(c_spe)$tags, "CharacterList")

    fmp_ref <- data.frame(
        mass = 500, annotation = "base_hit", Adduct = "M+FMP10",
        Formula = "C10H10O2", Isomers = "ex", Isomers_IDs = "ex:1", IsomerNames = "base_hit"
    )
    extra_fmp <- S4Vectors::DataFrame(
        mass = 149.04445, annotation = "df_hit", Adduct = "M+FMP10",
        Formula = "C5H8O5", Isomers = "ex2", Isomers_IDs = "ex:2"
    )
    f_spe <- addFMP10Annotations(
        spe, addCustomAnnotation = extra_fmp,
        database = list(filtered_fmp10 = fmp_ref, chem_props = spamtp_example$metabolites)
    )
    expect_s4_class(SummarizedExperiment::rowData(f_spe)$tags, "CharacterList")

    # findSpatiallyVariableMetabolites preserves CharacterList
    sv <- findSpatiallyVariableMetabolites(spe, nfeatures = 2, verbose = FALSE)
    expect_s4_class(SummarizedExperiment::rowData(sv)$tags, "CharacterList")
})

test_that("binSpaMTP preserves assayName and clears stale metadata; addTranscriptome guards names and accepts DelayedMatrix", {
    data(spamtp_example, package = "SpaMTP")
    spe <- spamtp_example$experiment
    S4Vectors::metadata(spe)$modality_annotations <- list(main = list())
    S4Vectors::metadata(spe)$reduction_inputs <- list(pca = list())
    S4Vectors::metadata(spe)$spamtp_scaling <- list(method = "z")
    binned <- binSpaMTP(spe, resolution = 100, units = "ppm", assayName = "logcounts")
    expect_identical(SummarizedExperiment::assayNames(binned), "logcounts")
    expect_null(S4Vectors::metadata(binned)$modality_annotations)
    expect_null(S4Vectors::metadata(binned)$reduction_inputs)
    expect_null(S4Vectors::metadata(binned)$spamtp_scaling)

    rna <- DelayedArray::DelayedArray(matrix(seq_len(2 * ncol(spe)), nrow = 2,
        dimnames = list(c("g1", "g2"), colnames(spe))))
    expect_error(addTranscriptome(spe, rna, name = "main"), "reserved")
    expect_error(addTranscriptome(spe, rna, name = "primary"), "reserved")
    expect_error(addTranscriptome(spe, rna, name = "transcriptome"), "already exists")
    added <- addTranscriptome(spe, rna, name = "delayed_rna")
    expect_true(methods::is(
        SummarizedExperiment::assay(SingleCellExperiment::altExp(added, "delayed_rna"), "counts"),
        "DelayedMatrix"
    ))
})

test_that("markerRanks accepts DataFrame and input validators reject malformed arguments", {
    markers <- list(
        expression = matrix(0, 2, 2, dimnames = list(c("f1", "f2"), c("A", "B"))),
        DEMs = S4Vectors::DataFrame(
            feature = c("f1", "f2", "f1"), group = c("A", "A", "B"),
            logFC = c(1.5, -0.5, 0.2)
        )
    )
    ranks <- markerRanks(markers)
    expect_equal(ranks["f1", "A"], 1.5)

    data(spamtp_example, package = "SpaMTP")
    spe <- spamtp_example$experiment
    expect_error(plotSpatialFeature(spe, "ion1", minCutoff = "high"), "Cutoffs must be")
    expect_error(flagMatrixPeaks(c(137.0238, 200.1), "DHB", ppm = "5"), "ppm must be")
    expect_error(flagIsotopePeaks(c(399.1436, 400.1466), c(100, 14), ppm = "3"), "ppm must be")
    expect_error(runSpatialGraphPCA(spe, platform = "invalid"), "Incorrect value for platform")

    # R3-7: Shared .classifyAssayScale works without densifying sparse/DelayedMatrix inputs
    lin_sp <- Matrix::sparseMatrix(i = c(1L, 2L), j = c(1L, 3L), x = c(500, 1200), dims = c(4L, 5L))
    lin_da <- DelayedArray::DelayedArray(lin_sp)
    expect_identical(SpaMTP:::.classifyAssayScale(lin_sp, "custom"), "linear")
    expect_identical(SpaMTP:::.classifyAssayScale(lin_da, "custom"), "linear")
    expect_identical(SpaMTP:::.classifyAssayScale(NULL, "raw_intensity"), "linear")
    expect_identical(SpaMTP:::.classifyAssayScale(NULL, "log_tic"), "log")
    expect_identical(SpaMTP:::.classifyAssayScale(NULL, "z_score"), "scaled")
    neg_da <- DelayedArray::DelayedArray(matrix(c(-1.2, 0.5, -0.3, 1.4), 2L, 2L))
    expect_identical(SpaMTP:::.classifyAssayScale(neg_da, "custom"), "scaled")
})
