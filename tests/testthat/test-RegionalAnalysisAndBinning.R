test_that("unequal pixel populations do not create technical fold changes", {
    withr::local_seed(90)
    x <- matrix(stats::rpois(40 * 3300, 100), 40,
        dimnames = list(paste0("f", 1:40), paste0("p", 1:3300)))
    object <- SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = x),
        colData = S4Vectors::DataFrame(region = factor(rep(c("large", "small"), c(3000, 300)))))
    expect_warning(null <- findAllDEMs(object, "region", method = "technical", verbose = FALSE), "technical subdivisions")
    expect_true(all(null$DEMs$FDR > 0.05))
    expect_lt(max(abs(null$DEMs$logFC)), 0.05)
    SummarizedExperiment::assay(object)[1:4, 1:3000] <- x[1:4, 1:3000] * 2
    expect_warning(signal <- findAllDEMs(object, "region", method = "technical", verbose = FALSE), "technical subdivisions")
    hit <- signal$DEMs[signal$DEMs$group == "large" & signal$DEMs$feature %in% paste0("f", 1:4), ]
    expect_equal(nrow(hit), 4L)
    expect_true(all(hit$FDR < 0.05 & hit$logFC > 0.9 & hit$logFC < 1.1))
    expect_error(findAllDEMs(object, "region", verbose = FALSE), "logcounts")
    expect_error(
        findAllDEMs(object, "region", assayName = "counts", verbose = FALSE),
        "untransformed.*`counts`"
    )
    object <- normalizeSMData(object, "LogNormalize", verbose = FALSE)
    default <- findAllDEMs(object, "region", verbose = FALSE)
    expect_true(all(c("mean_auc", "mean_cohen") %in% names(default$DEMs)))
    expect_false(any(c("FDR", "p_val_adj", "P.Value") %in% names(default$DEMs)))
})

test_that("numeric spectral tolerances have explicit mass units", {
    x <- matrix(1:6, 3, dimnames = list(NULL, c("a", "b")))
    absolute <- spectralBinning(x, c(100, 200), c(100, 100.01, 200), tolerance = .02)
    expect_equal(unname(absolute), rbind(c(3, 9), c(3, 6)))
    expect_identical(colnames(absolute), colnames(x))
    expect_equal(absolute, spectralBinning(x, c(100, 200), c(100, 100.01, 200), tolerance = c(relative = 2e-4)))
    expect_error(spectralBinning(x, 100, 1:2, tolerance = .02), "per matrix row")
    expect_error(spectralBinning(x, 100, 1:3, tolerance = NA_real_), "positive finite")
})

test_that("unnamed observations work through PCA, clustering and ion plots", {
    withr::local_seed(17)
    object <- SpatialExperiment::SpatialExperiment(
        assays = list(
            counts = matrix(stats::runif(30), 3, dimnames = list(c("a", "b", "c"), NULL)),
            logcounts = log2(1 + matrix(stats::runif(30), 3, dimnames = list(c("a", "b", "c"), NULL)))
        ),
        rowData = S4Vectors::DataFrame(mz = c(100, 200, 300)),
        spatialCoords = cbind(x = 1:10, y = rep(1:2, 5)))
    before <- object
    object <- runMetabolicPCA(object, npcs = 2, verbose = FALSE)
    clustered <- getKmeanClusters(object, clusters = 2)
    expect_true(is.factor(clustered$spatial_clusters))
    expect_equal(length(clustered$spatial_clusters), 10L)
    expect_null(colnames(clustered))
    plot <- imageMZPlot(before, 100)
    expect_s3_class(plot, "ggplot")
    expect_equal(plot$data$score, as.numeric(SummarizedExperiment::assay(before)[1, ]))
    expect_null(colnames(before))
})

test_that("finite validation does not allocate a dense copy of a sparse assay", {
    x <- Matrix::sparseMatrix(i = seq_len(5000), j = rep(1:1000, 5), x = 1, dims = c(5000, 1000))
    expect_true(.allFiniteAssay(x))
    for (value in c(NA_real_, NaN, Inf, -Inf)) {
        bad <- x
        bad[1, 1] <- value
        expect_false(.allFiniteAssay(bad))
    }
    if (capabilities("profmem")) {
        path <- withr::local_tempfile()
        utils::Rprofmem(path)
        .allFiniteAssay(x)
        utils::Rprofmem(NULL)
        bytes <- suppressWarnings(as.numeric(sub(" .*", "", readLines(path))))
        expect_lt(max(c(0, bytes), na.rm = TRUE), 8e6)
    }
})

test_that("regional pathway selection works without a source ID column", {
    pathways <- data.frame(pathwayRampId = c("P1", "P2"), pathwayName = c("one", "two"),
        Cluster_id = "A", NES = c(2, -1), size = 3, padj = .01)
    db <- list(pathway = pathways[, 1:2], analytehaspathway = data.frame(pathwayRampId = c("P1", "P2"), rampId = c("C1", "C2")))
    plot <- plotRegionalPathways(pathways, selectedPathways = "P1", database = db)
    expect_identical(unique(plot$data$pathwayRampId), "P1")
    expect_error(plotRegionalPathways(pathways, selectedPathways = "absent", database = db), "No selected pathways")
})

test_that("pathway thumbnails handle small, constant and irregular panels", {
    coords <- data.frame(x = c(0, 2, 0), y = c(0, 0, 2))
    for (n in 1:2) {
        image <- .pathwayFeatureRaster(matrix(1, 3, n), coords)
        expect_s3_class(image, "raster")
        expect_equal(dim(image), c(2L, 2L))
        expect_equal(sum(grDevices::col2rgb(as.vector(image), alpha = TRUE)[4, ] == 0), 1L)
    }
    expect_s3_class(.pathwayFeatureRaster(matrix(1), coords[1, ]), "raster")
})

test_that("pathway dendrograms cluster shared membership first", {
    object <- SpatialExperiment::SpatialExperiment(
        assays = list(
            counts = matrix(1:6, 1, dimnames = list("mz-100.1", paste0("p", 1:6))),
            logcounts = log1p(matrix(1:6, 1, dimnames = list("mz-100.1", paste0("p", 1:6))))
        ),
        spatialCoords = cbind(x = 1:6, y = 0))
    pathways <- data.frame(pathway_name = c("one", "two", "three"), pathway_id = c("S1", "S2", "S3"),
        p_val = .01, analytes_in_pathways = 1L, total_in_pathways = 3L, adduct_info = "mz-100.1")
    db <- list(pathway = data.frame(pathwayRampId = c("P1", "P2", "P3"), sourceId = c("S1", "S2", "S3")),
        analytehaspathway = data.frame(pathwayRampId = c("P1", "P1", "P2", "P2", "P3"), rampId = c("A", "B", "A", "B", "C")))
    distances <- NULL
    testthat::local_mocked_bindings(hclust = function(d, ...) {
        distances <<- as.matrix(d)
        stats::hclust(d, ...)
    })
    expect_s3_class(visualisePathways(object, pathways, altExp = "main", minN = 1,
        database = db, verbose = FALSE), "ggplot")
    expect_equal(unname(distances), matrix(c(0, 0, 1, 0, 0, 1, 1, 1, 0), 3))
})

test_that("normalization has the same log2 units in both interfaces", {
    data(spamtp_example)
    object <- spamtp_example$experiment
    normalized <- normalizeSMData(object, "LogNormalize", verbose = FALSE)
    expected <- .wf_normalize(SummarizedExperiment::assay(object, "counts"), list(normalization = "library_log", scale_factor = 1e4))
    expect_equal(SummarizedExperiment::assay(normalized, "logcounts"), expected)
    expect_identical(S4Vectors::metadata(normalized)$spamtp_normalization$log_base, 2)
    summary <- summarizeFeatures(list(first = object, second = object), features = rownames(object)[1], groupBy = "region")
    expect_equal(summary$mean[1:2], summary$mean[3:4])
    expect_equal(sum(summary$n), ncol(object) * 2)
    expect_error(summarizeFeatures(object, features = 1, groupBy = "region"), "features")
    expect_error(pathwayMapping(object), "No pathway mapping")
    expect_error(workflowMarkers(list()), "No regional markers")
})

test_that("named differential tables are independent of list ordering", {
    data(spamtp_example)
    object <- spamtp_example$experiment
    db <- spamtp_example$database
    genes <- data.frame(feature = rownames(SingleCellExperiment::altExp(object, "transcriptome")),
        group = "left", avg_log2FC = seq_len(8), p_val_adj = .01)
    metabolites <- data.frame(feature = rownames(object), group = "left",
        avg_log2FC = seq_len(nrow(object)), p_val_adj = .01)
    seen <- list()
    testthat::local_mocked_bindings(fgsea = function(pathways, stats, ...) {
        seen[[length(seen) + 1L]] <<- stats
        data.table::data.table(pathway = character(), pval = numeric(), padj = numeric(),
            NES = numeric(), leadingEdge = list())
    }, .package = "fgsea")
    ordered <- list(genes = genes, metabolites = metabolites)
    for (tables in list(ordered, rev(ordered))) {
        findRegionalPathways(object, ident = "region", deList = tables,
            database = db, geneMapping = "ramp", organism = "custom",
            minPathSize = 1, verbose = FALSE)
    }
    half <- length(seen) / 2
    expect_gt(half, 0)
    expect_identical(seen[seq_len(half)], seen[half + seq_len(half)])
    expect_true(any(startsWith(names(seen[[1]]), "RAMP_C_")))
    expect_true(any(startsWith(names(seen[[1]]), "RAMP_G_")))
})

test_that("rendered pathway dendrograms retain all branches and align bar labels", {
    data(spamtp_example)
    result <- fishersPathwayAnalysis(list(metabolites = c("RAMP_C_1", "RAMP_C_2")),
        universe = list(metabolites = paste0("RAMP_C_", 1:3)),
        database = spamtp_example$database, minPathSize = 1,
        pathwayAllInfo = TRUE, verbose = FALSE)
    plots <- NULL
    testthat::local_mocked_bindings(plot_grid = function(...) {
        if (is.null(plots)) plots <<- list(...)[1:2]
        ggplot2::ggplot()
    }, .package = "cowplot")
    expect_no_warning(visualisePathways(spamtp_example$experiment, result,
        minN = 1, pValThreshold = 1,
        database = spamtp_example$database, verbose = FALSE))
    tree <- ggplot2::ggplot_build(plots[[2]])
    segments <- tree$data[[1]][, c("x", "xend", "y", "yend")]
    expect_false(anyNA(segments))
    expect_no_warning(ggplot2::ggplotGrob(plots[[2]]))
    leaves <- plots[[2]]$scales$get_scales("y")$labels
    bars <- plots[[1]]$scales$get_scales("x")$limits
    expect_equal(length(bars), length(leaves))
    expect_identical(bars, leaves)
    labels <- plots[[1]]$scales$get_scales("x")$labels
    expect_true(all(endsWith(labels, paste0("\n", leaves))))
})

test_that("runMetabolicPCA averages logcounts bins by default and warns on forced sum", {
    withr::local_seed(42)
    counts <- matrix(
        stats::rpois(6 * 12, lambda = 20) + 1,
        nrow = 6L, ncol = 12L,
        dimnames = list(paste0("f", 1:6), paste0("p", 1:12))
    )
    spe <- SpatialExperiment::SpatialExperiment(
        assays = list(counts = counts, logcounts = log2(1 + counts)),
        rowData = S4Vectors::DataFrame(
            mz = c(100.000, 100.002, 200.000, 200.004, 300.000, 400.000)
        ),
        spatialCoords = cbind(x = seq_len(12L), y = 1)
    )
    default_log <- runMetabolicPCA(spe, npcs = 2L, binResolution = 50, verbose = FALSE)
    mean_log <- runMetabolicPCA(
        spe, npcs = 2L, binResolution = 50, binMethod = "mean", verbose = FALSE
    )
    expect_equal(
        SingleCellExperiment::reducedDim(default_log, "pca"),
        SingleCellExperiment::reducedDim(mean_log, "pca")
    )
    expect_identical(S4Vectors::metadata(default_log)$reduction_inputs$pca$bin_method, "mean")

    default_counts <- runMetabolicPCA(
        spe, npcs = 2L, assayName = "counts", binResolution = 50, verbose = FALSE
    )
    expect_identical(S4Vectors::metadata(default_counts)$reduction_inputs$pca$bin_method, "sum")

    # R2-24: Linear intensity assays ("normcounts", "intensity", "area") use "sum",
    # whereas scaled/log assays ("scaled") use "mean"
    SummarizedExperiment::assay(spe, "intensity") <- counts * 10
    SummarizedExperiment::assay(spe, "normcounts") <- sweep(counts, 2L, colSums(counts), "/") * 1e4
    SummarizedExperiment::assay(spe, "scaled") <- t(scale(t(log2(1 + counts))))
    for (lin_assay in c("intensity", "normcounts")) {
        res_lin <- runMetabolicPCA(
            spe, npcs = 2L, assayName = lin_assay, binResolution = 50, verbose = FALSE
        )
        expect_identical(
            S4Vectors::metadata(res_lin)$reduction_inputs$pca$bin_method,
            "sum"
        )
    }
    res_scaled <- runMetabolicPCA(
        spe, npcs = 2L, assayName = "scaled", binResolution = 50, verbose = FALSE
    )
    expect_identical(
        S4Vectors::metadata(res_scaled)$reduction_inputs$pca$bin_method,
        "mean"
    )

    expect_warning(
        runMetabolicPCA(
            spe, npcs = 2L, assayName = "logcounts",
            binResolution = 50, binMethod = "sum", verbose = FALSE
        ),
        "non-additive"
    )

    # R3-7: Shared scale classifier detects log_tic, z_score, raw_intensity, and negative custom assays
    SummarizedExperiment::assay(spe, "log_tic") <- log2(1 + counts)
    SummarizedExperiment::assay(spe, "raw_intensity") <- counts * 50
    SummarizedExperiment::assay(spe, "custom_centered") <- scale(log2(1 + counts))

    res_log_tic <- runMetabolicPCA(
        spe, npcs = 2L, assayName = "log_tic", binResolution = 50, verbose = FALSE
    )
    expect_identical(S4Vectors::metadata(res_log_tic)$reduction_inputs$pca$bin_method, "mean")
    expect_warning(
        runMetabolicPCA(
            spe, npcs = 2L, assayName = "log_tic",
            binResolution = 50, binMethod = "sum", verbose = FALSE
        ),
        "non-additive"
    )

    res_raw_int <- runMetabolicPCA(
        spe, npcs = 2L, assayName = "raw_intensity", binResolution = 50, verbose = FALSE
    )
    expect_identical(S4Vectors::metadata(res_raw_int)$reduction_inputs$pca$bin_method, "sum")

    res_centered <- runMetabolicPCA(
        spe, npcs = 2L, assayName = "custom_centered", binResolution = 50, verbose = FALSE
    )
    expect_identical(S4Vectors::metadata(res_centered)$reduction_inputs$pca$bin_method, "mean")

    expect_error(
        SpaMTP:::.resolve_ms1_assay(spe, assayName = "log_tic"),
        "isotope ratios require linear intensities"
    )
    expect_error(
        SpaMTP:::.resolve_ms1_assay(spe, assayName = "custom_centered"),
        "isotope ratios require linear intensities"
    )
    expect_identical(
        SpaMTP:::.resolve_ms1_assay(spe, assayName = "raw_intensity"),
        "raw_intensity"
    )

    # E7: Unknown names ("norm", "normalised", "SCT") infer scale from values;
    # contradictory explicit names warn and return empirically supported scale
    SummarizedExperiment::assay(spe, "norm") <- log2(1 + counts)
    SummarizedExperiment::assay(spe, "SCT") <- log1p(counts)
    SummarizedExperiment::assay(spe, "tic_prop_unknown") <- sweep(counts, 2L, colSums(counts) * 50, "/")
    expect_identical(SpaMTP:::.classifyAssayScale(SummarizedExperiment::assay(spe, "norm"), "norm"), "log")
    expect_identical(SpaMTP:::.classifyAssayScale(SummarizedExperiment::assay(spe, "SCT"), "SCT"), "log")
    expect_identical(
        SpaMTP:::.classifyAssayScale(SummarizedExperiment::assay(spe, "tic_prop_unknown"), "tic_prop_unknown"),
        "linear"
    )
    res_norm_pca <- runMetabolicPCA(spe, npcs = 2L, assayName = "norm", binResolution = 50, verbose = FALSE)
    expect_identical(S4Vectors::metadata(res_norm_pca)$reduction_inputs$pca$bin_method, "mean")

    SummarizedExperiment::assay(spe, "intensity") <- log2(1 + counts)
    expect_warning(
        sc_contradict <- SpaMTP:::.classifyAssayScale(SummarizedExperiment::assay(spe, "intensity"), "intensity"),
        "log-compressed"
    )
    expect_identical(sc_contradict, "log")

    SummarizedExperiment::assay(spe, "counts_neg") <- scale(log2(1 + counts))
    expect_warning(
        sc_neg <- SpaMTP:::.classifyAssayScale(SummarizedExperiment::assay(spe, "counts_neg"), "counts"),
        "negative values"
    )
    expect_identical(sc_neg, "scaled")

    expect_warning(
        sc_biglog <- SpaMTP:::.classifyAssayScale(counts * 20, "logcounts"),
        "> 100"
    )
    expect_identical(sc_biglog, "linear")
})

test_that("demsHeatmap supports default marker output, reports per-filter counts, and markers avoid deprecated scran calls (U9, P3)", {
    skip_if_not_installed("pheatmap")
    withr::local_seed(101)
    mat <- rbind(
        m1 = c(rep(6, 8), rep(1, 8)),
        m2 = c(rep(5, 8), rep(1.2, 8)),
        m3 = c(rep(1, 8), rep(5.5, 8)),
        m4 = c(rep(2.0, 8), rep(2.1, 8))
    ) + matrix(stats::rnorm(64, sd = 0.1), nrow = 4)
    colnames(mat) <- paste0("p", seq_len(16))
    spe <- SpatialExperiment::SpatialExperiment(
        assays = list(logcounts = mat),
        colData = S4Vectors::DataFrame(region = factor(rep(c("R1", "R2"), each = 8))),
        spatialCoords = cbind(x = rep(1:4, 4), y = rep(1:4, each = 4))
    )
    markers <- findAllDEMs(spe, ident = "region", method = "markers", verbose = FALSE)
    # P3: zero deprecated scran calls recorded
    expect_length(markers$provenance$upstream_deprecations, 0L)

    # U9: demsHeatmap works with default arguments (orderBy = "FDR", fdrThreshold = 0.05) on markers!
    hm <- demsHeatmap(markers, n = 2, silent = TRUE)
    expect_true(all(c("m1", "m2", "m3") %in% hm$selected_features))

    # Plain unclassed marker-like list lacking FDR also auto-selects mean_auc
    plain_markers <- list(DEMs = markers$DEMs, expression = markers$expression)
    hm_plain <- demsHeatmap(plain_markers, n = 2, silent = TRUE)
    expect_identical(hm_plain$selected_features, hm$selected_features)

    # Informative per-filter count error when 0 features survive
    expect_error(
        demsHeatmap(markers, logFCThreshold = 50, silent = TRUE),
        "input: 8 marker rows.*after \\|logFC\\| > 50: 0"
    )
})
