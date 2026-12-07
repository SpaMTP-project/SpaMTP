test_that("multiOmicIntegration restores future connection diagnostics", {
    previous <- getOption("future.connections.onMisuse")

    suppressWarnings(
        try(
            multiOmicIntegration(
                NULL,
                reductionList = list("missing-a", "missing-b"),
                dimsList = list(1, 1)
            ),
            silent = TRUE
        )
    )

    expect_identical(getOption("future.connections.onMisuse"), previous)
})

test_that("integration and modality merging require logcounts by default without falling back to counts", {
    counts <- rbind(a = 1:6, b = c(2, 1, 5, 3, 6, 4), c = c(6, 5, 4, 3, 2, 1))
    colnames(counts) <- paste0("p", 1:6)
    spe <- SpatialExperiment::SpatialExperiment(
        assays = list(counts = counts),
        rowData = S4Vectors::DataFrame(mz = c(100, 200, 300)),
        spatialCoords = cbind(x = 1:6, y = rep(0:1, 3))
    )
    rna <- rbind(g1 = 6:1, g2 = c(1, 3, 2, 4, 3, 5))
    colnames(rna) <- colnames(spe)
    spe <- addTranscriptome(spe, rna)

    expect_error(SpaMTP:::.integrationAssay(spe), "logcounts")
    expect_error(
        multiOmicIntegration(spe, dimsList = list(1, 1), verbose = FALSE),
        "logcounts"
    )
    expect_error(
        createMergedModalityAssay(spe, c("main", "transcriptome")),
        "logcounts"
    )

    # Explicit assayName override works cleanly
    explicit_int <- suppressWarnings(multiOmicIntegration(
        spe, dimsList = list(1, 1), assayName = "counts", verbose = FALSE
    ))
    expect_equal(ncol(SingleCellExperiment::reducedDim(explicit_int, "integrated")), 2L)
    explicit_merge <- createMergedModalityAssay(
        spe, c("main", "transcriptome"), assayName = "counts"
    )
    expect_true("merged" %in% SingleCellExperiment::altExpNames(explicit_merge))

    # With logcounts present on both modalities, defaults succeed cleanly
    spe <- normalizeSMData(spe, "LogNormalize", verbose = FALSE)
    spe <- normalizeSMData(spe, "LogNormalize", altExp = "transcriptome", verbose = FALSE)
    default_int <- suppressWarnings(multiOmicIntegration(
        spe, dimsList = list(1, 1), verbose = FALSE
    ))
    expect_equal(ncol(SingleCellExperiment::reducedDim(default_int, "integrated")), 2L)
    default_merge <- createMergedModalityAssay(spe, c("main", "transcriptome"))
    expect_true("merged" %in% SingleCellExperiment::altExpNames(default_merge))
})
