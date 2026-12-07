makeCardinalFixture <- function(nFeatures = 8L, nPixels = 6L) {
    mz <- 100 + seq_len(nFeatures) / 100
    coordinates <- data.frame(
        x = seq_len(nPixels),
        y = rep(seq_len(2L), length.out = nPixels)
    )
    Cardinal::MSImagingExperiment(
        spectraData = matrix(
            seq_len(nFeatures * nPixels),
            nrow = nFeatures,
            ncol = nPixels
        ),
        featureData = Cardinal::MassDataFrame(
            mz = mz,
            annotation = paste0("feature", seq_len(nFeatures))
        ),
        pixelData = Cardinal::PositionDataFrame(
            coord = coordinates,
            run = factor(rep(c("run1", "run2"), length.out = nPixels)),
            tissue = rep(TRUE, nPixels)
        )
    )
}

test_that("Cardinal and SpatialExperiment use formal S4 coercions", {
    cardinal <- makeCardinalFixture()
    spatial <- asSpatialExperiment(cardinal)

    expect_s4_class(spatial, "SpatialExperiment")
    expect_equal(dim(spatial), c(8L, 6L))
    expect_equal(
        unname(SpatialExperiment::spatialCoords(spatial)[, "x"]),
        seq_len(6L)
    )
    expect_equal(
        SummarizedExperiment::rowData(spatial)$mz,
        Cardinal::mz(cardinal)
    )
    expect_true(methods::is(
        methods::as(cardinal, "SpatialExperiment"),
        "SpatialExperiment"
    ))

    roundTrip <- methods::as(spatial, "MSImagingExperiment")
    expect_s4_class(roundTrip, "MSImagingExperiment")
    expect_equal(Cardinal::mz(roundTrip), Cardinal::mz(cardinal))
    expect_equal(
        unname(as.matrix(Cardinal::spectra(roundTrip))),
        unname(as.matrix(Cardinal::spectra(cardinal)))
    )

    # Round-trip SpatialExperiment -> Cardinal -> SpatialExperiment with unsorted m/z
    # and custom feature/pixel names preserves order, dimnames, values, and clean colData.
    unsorted_counts <- matrix(
        seq_len(12L), nrow = 3L, ncol = 4L,
        dimnames = list(c("ion_high", "ion_low", "ion_mid"), c("spotA", "spotB", "spotC", "spotD"))
    )
    spe_unsorted <- SpatialExperiment::SpatialExperiment(
        assays = list(counts = unsorted_counts),
        rowData = S4Vectors::DataFrame(
            mz = c(300.3, 100.1, 200.2),
            label = c("high", "low", "mid"),
            row.names = rownames(unsorted_counts)
        ),
        colData = S4Vectors::DataFrame(
            region = c("R1", "R1", "R2", "R2"),
            row.names = colnames(unsorted_counts)
        ),
        spatialCoords = cbind(x = c(10, 20, 10, 20), y = c(1, 1, 2, 2))
    )
    msi_sorted <- asCardinal(spe_unsorted)
    expect_s4_class(msi_sorted, "MSImagingExperiment")
    expect_equal(Cardinal::mz(msi_sorted), c(100.1, 200.2, 300.3))

    spe_restored <- asSpatialExperiment(msi_sorted)
    expect_identical(rownames(spe_restored), rownames(spe_unsorted))
    expect_identical(colnames(spe_restored), colnames(spe_unsorted))
    expect_equal(
        as.matrix(SummarizedExperiment::assay(spe_restored, "counts")),
        unsorted_counts
    )
    expect_equal(
        SummarizedExperiment::rowData(spe_restored)$mz,
        c(300.3, 100.1, 200.2)
    )
    expect_identical(
        SummarizedExperiment::rowData(spe_restored)$label,
        c("high", "low", "mid")
    )
    expect_false(any(c("x", "y", "run") %in% colnames(SummarizedExperiment::colData(spe_restored))))
    expect_false(".spamtp_roundtrip" %in% names(S4Vectors::metadata(spe_restored)))

    # R2-2: Reordering pixels in Cardinal never mislabels pixel1 onto another coordinate
    spe_pix <- SpatialExperiment::SpatialExperiment(
        assays = list(
            counts = matrix(
                c(30, 11, 12, 26),
                nrow = 1L,
                dimnames = list("ion1", c("pixel1", "pixel2", "pixel3", "pixel4"))
            ),
            logcounts = matrix(
                log2(1 + c(30, 11, 12, 26)),
                nrow = 1L,
                dimnames = list("ion1", c("pixel1", "pixel2", "pixel3", "pixel4"))
            )
        ),
        rowData = S4Vectors::DataFrame(
            mz = 250.125,
            mz_names = "custom_ion_label",
            row.names = "ion1"
        ),
        colData = S4Vectors::DataFrame(
            region = c("edge", "edge", "core", "core"),
            row.names = c("pixel1", "pixel2", "pixel3", "pixel4")
        ),
        spatialCoords = cbind(x = c(0, 1, 2, 3), y = c(0, 0, 2, 2))
    )
    msi_rev <- asCardinal(spe_pix)[, rev(seq_len(ncol(spe_pix)))]
    spe_rev <- asSpatialExperiment(msi_rev)
    expect_identical(colnames(spe_rev), rev(colnames(spe_pix)))
    expect_equal(
        unname(SpatialExperiment::spatialCoords(spe_rev)["pixel1", ]),
        c(0, 0)
    )
    expect_identical(
        as.character(SummarizedExperiment::colData(spe_rev)["pixel1", "region"]),
        "edge"
    )
    expect_equal(
        as.numeric(SummarizedExperiment::assay(spe_rev, "counts")["ion1", "pixel1"]),
        30
    )

    # R2-34: Assay name ("logcounts") and custom rowData$mz_names survive round-trip
    spe_log_rt <- asSpatialExperiment(asCardinal(spe_pix, assayName = "logcounts"))
    expect_identical(SummarizedExperiment::assayNames(spe_log_rt), "logcounts")
    expect_equal(
        as.matrix(SummarizedExperiment::assay(spe_log_rt, "logcounts")),
        as.matrix(SummarizedExperiment::assay(spe_pix, "logcounts"))
    )
    expect_identical(
        SummarizedExperiment::rowData(spe_log_rt)$mz_names,
        "custom_ion_label"
    )

    # R2-34: Feature + pixel subsetting preserves exact subset names and values
    # msi_sorted has sorted mz = c(100.1, 200.2, 300.3) -> ("ion_low", "ion_mid", "ion_high")
    msi_sub <- msi_sorted[c(1L, 3L), c(4L, 2L)]
    spe_sub <- asSpatialExperiment(msi_sub)
    expect_identical(rownames(spe_sub), c("ion_low", "ion_high"))
    expect_identical(colnames(spe_sub), c("spotD", "spotB"))
    expect_equal(
        as.matrix(SummarizedExperiment::assay(spe_sub, "counts")),
        unsorted_counts[c("ion_low", "ion_high"), c("spotD", "spotB"), drop = FALSE]
    )
    expect_equal(
        unname(SpatialExperiment::spatialCoords(spe_sub)),
        unname(SpatialExperiment::spatialCoords(spe_unsorted)[c(4L, 2L), , drop = FALSE])
    )
    expect_identical(
        SummarizedExperiment::colData(spe_sub)$region,
        SummarizedExperiment::colData(spe_unsorted)[c("spotD", "spotB"), "region"]
    )

    # R3-13: Duplicate (x, y) coordinates within the same sample_id preserve pixel names
    # and metadata alignment on Cardinal round-trip (and under stable tie-preserving permutation).
    dup_counts <- matrix(
        c(10, 20, 30, 40, 50, 60, 70, 80),
        nrow = 2L,
        ncol = 4L,
        dimnames = list(c("ionA", "ionB"), c("dup_p1", "dup_p2", "uniq_p3", "dup_p4"))
    )
    spe_dup <- SpatialExperiment::SpatialExperiment(
        assays = list(counts = dup_counts),
        rowData = S4Vectors::DataFrame(
            mz = c(250.2, 150.1),
            row.names = c("ionA", "ionB")
        ),
        colData = S4Vectors::DataFrame(
            region = c("R1", "R2", "R3", "R4"),
            row.names = colnames(dup_counts)
        ),
        spatialCoords = cbind(x = c(5, 5, 10, 5), y = c(2, 2, 8, 2)),
        sample_id = "sample_dup"
    )
    spe_dup_rt <- asSpatialExperiment(asCardinal(spe_dup))
    expect_identical(colnames(spe_dup_rt), colnames(spe_dup))
    expect_identical(rownames(spe_dup_rt), rownames(spe_dup))
    expect_equal(
        as.matrix(SummarizedExperiment::assay(spe_dup_rt, "counts")),
        dup_counts
    )
    expect_identical(
        SummarizedExperiment::colData(spe_dup_rt)$region,
        c("R1", "R2", "R3", "R4")
    )

    msi_dup_perm <- asCardinal(spe_dup)[, c(3L, 1L, 2L, 4L)]
    spe_dup_perm <- asSpatialExperiment(msi_dup_perm)
    expect_identical(colnames(spe_dup_perm), c("uniq_p3", "dup_p1", "dup_p2", "dup_p4"))
    expect_identical(
        SummarizedExperiment::colData(spe_dup_perm)$region,
        c("R3", "R1", "R2", "R4")
    )

    # E8: Reordering duplicate-(x, y, run) pixels themselves preserves exact 1-to-1 values and names
    msi_dup_swap <- asCardinal(spe_dup)[, c(4L, 2L, 3L, 1L)]
    spe_dup_swap <- asSpatialExperiment(msi_dup_swap)
    expect_identical(colnames(spe_dup_swap), c("dup_p4", "dup_p2", "uniq_p3", "dup_p1"))
    expect_equal(
        as.matrix(SummarizedExperiment::assay(spe_dup_swap, "counts")),
        dup_counts[, c(4L, 2L, 3L, 1L), drop = FALSE]
    )
    expect_identical(
        SummarizedExperiment::colData(spe_dup_swap)$region,
        c("R4", "R2", "R3", "R1")
    )
    expect_false(".spamtp_pixel_uid" %in% colnames(SummarizedExperiment::colData(spe_dup_swap)))
})

test_that("matrix import returns SpatialExperiment by default", {
    path <- tempfile(fileext = ".csv")
    table <- data.frame(
        x = c(1, 2, 1),
        y = c(1, 1, 2),
        `100.1` = c(1, 2, 3),
        `101.2` = c(4, 5, 6),
        check.names = FALSE
    )
    utils::write.csv(table, path, row.names = FALSE)
    object <- readSMMatrix(path, verbose = FALSE)

    expect_s4_class(object, "SpatialExperiment")
    expect_equal(dim(object), c(2L, 3L))
    expect_equal(SummarizedExperiment::rowData(object)$mz, c(100.1, 101.2))
    expect_equal(
        unname(SpatialExperiment::spatialCoords(object)),
        unname(as.matrix(table[, c("x", "y")]))
    )
    expect_false(any(c("x", "y", "x_coord", "y_coord") %in%
        colnames(SummarizedExperiment::colData(object))))
    expect_false("orig.ident" %in% colnames(SummarizedExperiment::colData(object)))
    expect_identical(object$sample_id, rep("sample01", ncol(object)))
})

test_that("binning and normalization dispatch on SpatialExperiment", {
    spatial <- asSpatialExperiment(makeCardinalFixture())
    binned <- binSpaMTP(
        spatial,
        resolution = 0.02,
        units = "mz",
        method = "sum"
    )
    expect_s4_class(binned, "SpatialExperiment")
    expect_lt(nrow(binned), nrow(spatial))
    expect_equal(ncol(binned), ncol(spatial))

    normalized <- normalizeSMData(spatial, "LogNormalize", verbose = FALSE)
    expect_true("logcounts" %in% SummarizedExperiment::assayNames(normalized))
    expect_length(SingleCellExperiment::sizeFactors(normalized), ncol(spatial))
})

test_that("paired transcriptomes use altExp and Bioconductor reductions", {
    spatial <- normalizeSMData(
        asSpatialExperiment(makeCardinalFixture(12L, 8L)),
        "LogNormalize",
        verbose = FALSE
    )
    transcriptome <- SingleCellExperiment::SingleCellExperiment(
        assays = list(
            counts = matrix(
                seq_len(80L),
                nrow = 10L,
                dimnames = list(paste0("gene", seq_len(10L)), rev(colnames(spatial)))
            ),
            logcounts = log1p(matrix(
                seq_len(80L),
                nrow = 10L,
                dimnames = list(paste0("gene", seq_len(10L)), rev(colnames(spatial)))
            ))
        )
    )
    spatial <- addTranscriptome(spatial, transcriptome)
    expect_identical(SingleCellExperiment::altExpNames(spatial), "transcriptome")
    expect_identical(
        colnames(SingleCellExperiment::altExp(spatial, "transcriptome")),
        colnames(spatial)
    )

    integrated <- suppressWarnings(multiOmicIntegration(
        spatial,
        reductionList = list("spm.pca", "spt.pca"),
        dimsList = list(1:2, 1:2),
        verbose = FALSE
    ))
    expect_equal(
        dim(SingleCellExperiment::reducedDim(integrated, "integrated")),
        c(8L, 4L)
    )
})

test_that("images are stored through SpatialExperiment imgData", {
    spatial <- asSpatialExperiment(makeCardinalFixture())
    imagePath <- tempfile(fileext = ".png")
    png::writePNG(array(1, dim = c(2, 2, 3)), imagePath)
    spatial <- addSpatialImage(
        spatial,
        imageSource = imagePath,
        sampleId = unique(spatial$sample_id)[[1L]],
        imageId = "optical",
        load = FALSE
    )
    expect_equal(nrow(SpatialExperiment::imgData(spatial)), 1L)
    expect_identical(SpatialExperiment::imgData(spatial)$image_id, "optical")

    skip_if_not_installed("DropletUtils")
    output <- tempfile()
    saveSpaMTPData(
        spatial,
        output,
        altExp = "main",
        assayName = "counts",
        image = "optical",
        generateH5 = FALSE,
        verbose = FALSE
    )
    expect_true(file.exists(file.path(output, "spatial", "tissue_lowres_image.png")))
    expect_true(file.exists(file.path(output, "spatial", "tissue_positions_list.csv")))
})

test_that("feature utilities and spatial plots use Bioconductor accessors", {
    spatial <- asSpatialExperiment(makeCardinalFixture())
    nearest <- findNearestMZ(spatial, 100.031)
    expect_identical(nearest, rownames(spatial)[[3L]])

    spatial <- binMetabolites(
        spatial,
        mzs = rownames(spatial)[1:2],
        altExp = "main",
        assayName = "counts",
        binName = "combined"
    )
    expect_true("combined" %in% colnames(SummarizedExperiment::colData(spatial)))
    expect_s3_class(
        plotSpatialFeature(spatial, rownames(spatial)[[1L]]),
        "ggplot"
    )
    expect_s3_class(
        plotSpatialFeature(spatial, 100.031, cols = c("navy", "gold"), size = 2),
        "ggplot"
    )
    expect_error(
        plotSpatialFeature(spatial, character(0)),
        "Supply at least one feature"
    )
    expect_error(
        plotSpatialFeature(structure(list(), class = "Seurat"), "ion1"),
        "seuratToSpatialExperiment"
    )
    expect_error(
        plotSpatialFeature(list(), "ion1"),
        "SpatialExperiment or MSImagingExperiment"
    )
    expect_error(
        plotSpatialFeature(spatial, rownames(spatial)[[1L]], assayName = "missing_assay"),
        "Available assays"
    )

    spe_float <- SpatialExperiment::SpatialExperiment(
        assays = list(counts = matrix(1:4, nrow = 1, dimnames = list("mz-798.541137695312", paste0("p", 1:4)))),
        rowData = S4Vectors::DataFrame(mz = 798.541137695312, row.names = "mz-798.541137695312"),
        spatialCoords = cbind(x = 1:4, y = 1)
    )
    p_float <- plotSpatialFeature(spe_float, "mz-798.541137695312")
    expect_identical(p_float$labels$title, "m/z 798.5411")

    SingleCellExperiment::altExp(spe_float, "transcriptome") <-
        SingleCellExperiment::SingleCellExperiment(
            assays = list(logcounts = matrix(4:1, nrow = 1, dimnames = list("Penk", paste0("p", 1:4))))
        )
    p_alt <- plotSpatialFeature(spe_float, "Penk", altExp = "transcriptome", assayName = "logcounts")
    expect_s3_class(p_alt, "ggplot")
    expect_equal(p_alt$data$intensity, 4:1)
    expect_s3_class(
        spatialMZPlot(spatial, mzs = 100.01, altExp = "main"),
        "ggplot"
    )
})

test_that("TMM and expression plotting reuse edgeR and scater", {
    spatial <- asSpatialExperiment(makeCardinalFixture(12L, 8L))
    spatial$sample <- rep(c("reference", "test"), each = 4L)
    normalized <- tmmNormalize(
        spatial,
        ident = "sample",
        refIdent = "reference",
        altExp = "main",
        assayName = "counts"
    )
    expect_true("normcounts" %in% SummarizedExperiment::assayNames(normalized))
    expect_named(S4Vectors::metadata(normalized)$tmm$factors, c("reference", "test"))
    skip_if_not_installed("scater")
    expect_s3_class(
        mzViolinPlot(
            normalized,
            groupBy = "sample",
            mzs = rownames(normalized)[[1L]],
            altExp = "main",
            assayName = "normcounts"
        ),
        "ggplot"
    )
})

test_that("merged modalities are represented as an altExp", {
    spatial <- normalizeSMData(
        asSpatialExperiment(makeCardinalFixture(12L, 8L)),
        "LogNormalize",
        verbose = FALSE
    )
    transcriptome <- SingleCellExperiment::SingleCellExperiment(
        assays = list(
            counts = matrix(
                seq_len(80L),
                nrow = 10L,
                dimnames = list(paste0("gene", seq_len(10L)), colnames(spatial))
            ),
            logcounts = log1p(matrix(
                seq_len(80L),
                nrow = 10L,
                dimnames = list(paste0("gene", seq_len(10L)), colnames(spatial))
            ))
        )
    )
    spatial <- addTranscriptome(spatial, transcriptome)
    spatial <- createMergedModalityAssay(
        spatial,
        modalities = c("main", "transcriptome")
    )
    expect_true("merged" %in% SingleCellExperiment::altExpNames(spatial))
    expect_equal(
        nrow(SingleCellExperiment::altExp(spatial, "merged")),
        nrow(spatial) + nrow(transcriptome)
    )
})

test_that("pathway scores are represented as an altExp", {
    spatial <- asSpatialExperiment(makeCardinalFixture(6L, 6L))
    rownames(spatial) <- paste0("RAMP_C_", seq_len(nrow(spatial)))
    database <- list(
        analytehaspathway = data.frame(
            pathwayRampId = c("RAMP_P_1", "RAMP_P_1", "RAMP_P_2"),
            rampId = rownames(spatial)[1:3]
        ),
        pathway = data.frame(
            pathwayRampId = c("RAMP_P_1", "RAMP_P_2"),
            pathwayName = c("pathway one", "pathway two")
        )
    )
    spatial <- createPathwayObject(
        spatial,
        assayName = "counts",
        database = database
    )
    expect_true("pathway" %in% SingleCellExperiment::altExpNames(spatial))
    pathway <- SingleCellExperiment::altExp(spatial, "pathway")
    expect_identical(SummarizedExperiment::assayNames(pathway), "pathwayScores")
    expect_equal(ncol(pathway), ncol(spatial))
})

test_that("precomputed alignment updates spatialCoords", {
    spatial <- asSpatialExperiment(makeCardinalFixture())
    original <- SpatialExperiment::spatialCoords(spatial)
    aligned <- data.frame(
        cell = colnames(spatial),
        x_aligned = original[, "x"] + 10,
        y_aligned = original[, "y"] - 5
    )
    output <- applySpatialAlignment(
        spatial,
        alignment = aligned,
        coordinateColumns = c("x_aligned", "y_aligned"),
        verbose = FALSE
    )
    expect_equal(
        unname(SpatialExperiment::spatialCoords(output)[, "x"]),
        unname(original[, "x"] + 10)
    )
    expect_true("spatial_alignment" %in% names(S4Vectors::metadata(output)))
})

test_that("dimensionality reduction uses reducedDims", {
    spatial <- asSpatialExperiment(makeCardinalFixture(8L, 8L))
    spatial <- runMetabolicPCA(
        spatial,
        npcs = 2L,
        altExp = "main",
        assayName = "counts",
        reductionName = "metabolicPCA",
        verbose = FALSE
    )
    expect_true("metabolicPCA" %in% SingleCellExperiment::reducedDimNames(spatial))

    spatial <- runSpatialGraphPCA(
        spatial,
        nComponents = 2L,
        altExp = "main",
        assayName = "counts",
        platform = "ST",
        nNeighbors = 2L,
        reductionName = "spatialPCA",
        verbose = FALSE
    )
    expect_true("spatialPCA" %in% SingleCellExperiment::reducedDimNames(spatial))
    expect_true("SpatialKNN" %in% names(S4Vectors::metadata(spatial)$spatialGraphs))

    spatial <- getKmeanClusters(
        spatial,
        reduction = "spatialPCA",
        clusters = 2L,
        clusterName = "region"
    )
    expect_true("region" %in% colnames(SummarizedExperiment::colData(spatial)))
})

test_that("Seurat interoperability is explicit and round-trips altExps", {
    skip_if_not_installed("SeuratObject")
    spatial <- asSpatialExperiment(makeCardinalFixture())
    transcriptome <- matrix(
        seq_len(30L),
        nrow = 5L,
        dimnames = list(paste0("gene", seq_len(5L)), colnames(spatial))
    )
    spatial <- addTranscriptome(spatial, transcriptome)
    seurat <- spatialExperimentToSeurat(spatial)
    restored <- seuratToSpatialExperiment(seurat)

    expect_s4_class(seurat, "Seurat")
    expect_s4_class(restored, "SpatialExperiment")
    expect_true("transcriptome" %in% SingleCellExperiment::altExpNames(restored))
    expected <- spatial[, colnames(restored), drop = FALSE]
    expect_equal(
        as.matrix(SummarizedExperiment::assay(restored)),
        as.matrix(SummarizedExperiment::assay(expected))
    )
    expect_equal(
        unname(SpatialExperiment::spatialCoords(restored)),
        unname(SpatialExperiment::spatialCoords(expected))
    )
    expect_equal(
        SummarizedExperiment::rowData(restored)$mz,
        SummarizedExperiment::rowData(expected)$mz
    )

    # Seurat can keep its own cell order when subsetting. Compare by the
    # returned IDs, not by the requested index order.
    seurat <- seurat[, rev(colnames(seurat))]
    restored <- seuratToSpatialExperiment(seurat)
    expected <- spatial[, colnames(restored), drop = FALSE]
    expect_equal(
        as.matrix(SummarizedExperiment::assay(restored)),
        as.matrix(SummarizedExperiment::assay(expected))
    )
    expect_equal(
        unname(SpatialExperiment::spatialCoords(restored)),
        unname(SpatialExperiment::spatialCoords(expected))
    )
    expect_equal(
        as.matrix(SummarizedExperiment::assay(
            SingleCellExperiment::altExp(restored, "transcriptome")
        )),
        as.matrix(SummarizedExperiment::assay(
            SingleCellExperiment::altExp(expected, "transcriptome")
        ))
    )
})
