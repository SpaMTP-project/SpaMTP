test_that("annotateSM supports built-in ms1Spectrum summary modes across matrix types", {
    db <- data.frame(
        formula = c("C6H12O6", "C4H9NO2"),
        exactmass = c(180.063388104, 103.063328537),
        isomers_names = c("hexose", "GABA"),
        iso_smiles = c("OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O", "NCCCC(=O)O"),
        stringsAsFactors = FALSE
    )
    index <- buildMZAnnotationIndex(db, polarity = "positive", adducts = c("M+H", "M+Na"))
    mh <- index$expected_mz[index$rules$name[index$rule_idx] == "M+H" &
        index$compounds$isomers_names[index$compound_idx] == "hexose"][[1L]]
    m1 <- mh + 1.00335483507
    mna <- index$expected_mz[index$rules$name[index$rule_idx] == "M+Na" &
        index$compounds$isomers_names[index$compound_idx] == "hexose"][[1L]]

    counts <- matrix(
        c(
            100, 120, 80, 100,
            6.6, 7.9, 5.3, 6.6,
            40, 50, 30, 40
        ),
        nrow = 3L, byrow = TRUE,
        dimnames = list(paste0("mz-", 1:3), paste0("px", 1:4))
    )
    spe <- SpatialExperiment::SpatialExperiment(
        assays = list(counts = counts),
        rowData = S4Vectors::DataFrame(
            mz = c(mh, m1, mna),
            raw_mz = c(mh, m1, mna),
            row.names = rownames(counts)
        ),
        spatialCoords = cbind(x = 1:4, y = c(1, 1, 2, 2))
    )

    manual_df <- data.frame(
        mz = c(mh, m1, mna),
        intensity = rowMeans(counts)
    )
    res_manual <- annotateSM(
        spe, index = index, ppm = 5, ms1Spectrum = manual_df, verbose = FALSE
    )
    res_mean <- annotateSM(
        spe, index = index, ppm = 5, ms1Spectrum = "mean", verbose = FALSE
    )
    res_auto <- annotateSM(
        spe, index = index, ppm = 5, ms1Spectrum = "auto", verbose = FALSE
    )
    res_sum <- annotateSM(
        spe, index = index, ppm = 5, ms1Spectrum = "sum", verbose = FALSE
    )
    res_none <- annotateSM(
        spe, index = index, ppm = 5, ms1Spectrum = "none", verbose = FALSE
    )

    expect_equal(
        annotationCandidates(res_mean)$score,
        annotationCandidates(res_manual)$score,
        tolerance = 1e-12
    )
    expect_equal(
        annotationCandidates(res_auto)$score,
        annotationCandidates(res_manual)$score,
        tolerance = 1e-12
    )
    expect_equal(
        annotationCandidates(res_sum)$score,
        annotationCandidates(res_manual)$score,
        tolerance = 1e-12
    )
    expect_identical(
        S4Vectors::metadata(res_mean)$mz_annotation$metadata$ms1_spectrum$mode,
        "mean"
    )
    expect_identical(
        S4Vectors::metadata(res_mean)$mz_annotation$metadata$ms1_spectrum$assay,
        "counts"
    )
    expect_null(
        S4Vectors::metadata(res_none)$mz_annotation$metadata$ms1_spectrum
    )

    # Works identically on sparse dgCMatrix and DelayedArray (including median)
    spe_sp <- spe
    SummarizedExperiment::assay(spe_sp, "counts") <- Matrix::Matrix(counts, sparse = TRUE)
    res_sp <- annotateSM(spe_sp, index = index, ppm = 5, ms1Spectrum = "median", verbose = FALSE)
    expect_equal(
        annotationCandidates(res_sp)$score,
        annotationCandidates(res_manual)$score,
        tolerance = 1e-6
    )

    spe_da <- spe
    SummarizedExperiment::assay(spe_da, "counts") <- DelayedArray::DelayedArray(counts)
    res_da_mean <- annotateSM(spe_da, index = index, ppm = 5, ms1Spectrum = "mean", verbose = FALSE)
    res_da_med <- annotateSM(spe_da, index = index, ppm = 5, ms1Spectrum = "median", verbose = FALSE)
    expect_equal(
        annotationCandidates(res_da_mean)$score,
        annotationCandidates(res_manual)$score,
        tolerance = 1e-12
    )
    expect_equal(
        annotationCandidates(res_da_med)$score,
        annotationCandidates(res_sp)$score,
        tolerance = 1e-12
    )

    # Never silently uses logcounts for linear MS1 context; strict on explicit assayName
    spe_log_only <- SpatialExperiment::SpatialExperiment(
        assays = list(logcounts = log2(1 + counts)),
        rowData = SummarizedExperiment::rowData(spe),
        spatialCoords = SpatialExperiment::spatialCoords(spe)
    )
    expect_error(
        annotateSM(spe_log_only, index = index, ms1Spectrum = "mean", verbose = FALSE),
        "linear intensity assay"
    )
    for (log_nm in c("logcounts", "lognorm", "scaled", "scale.data")) {
        spe_bad <- spe
        SummarizedExperiment::assay(spe_bad, log_nm) <- log2(1 + counts)
        expect_error(
            annotateSM(spe_bad, index = index, ms1Spectrum = "auto", assayName = log_nm, verbose = FALSE),
            "isotope ratios require linear intensities",
            info = log_nm
        )
    }
    expect_error(
        annotateSM(spe, index = index, ms1Spectrum = "mean", assayName = "absent", verbose = FALSE),
        "not found"
    )
})

test_that("buildMZAnnotationIndex recovers smiles_features when spamtp_database attribute is dropped", {
    smiles <- "O=P([O-])([O-])OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@@H]1O"
    chem_subset <- data.frame(
        ramp_id = "RAMP_C_000001",
        common_name = "Glucose 6-phosphate",
        mol_formula = "C6H13O9P",
        monoisotop_mass = 260.029719,
        iso_smiles = smiles,
        stringsAsFactors = FALSE
    )
    # Simulate dplyr::filter() / as.data.frame() having stripped spamtp_database
    expect_null(attr(chem_subset, "spamtp_database", exact = TRUE))

    stale_sf <- annotateSMILESStructure(
        data.frame(smiles = smiles, stringsAsFactors = FALSE),
        smilesColumn = "smiles"
    )
    # Mark as pre-2.0.0 with wrong phosphate score to verify both recovery + refresh
    attr(stale_sf, "spamtp_smiles_engine_version") <- NULL
    stale_sf$negative_mode_score <- 0.36
    stale_sf$phosphate_acid_sites <- 0L
    stale_sf$strong_acid_sites <- 0L
    stale_sf$acidic_sites <- 0L

    local_mocked_bindings(
        .spamtp_db_resource = function(resource, ...) {
            if (identical(resource, "smiles_features")) return(stale_sf)
            stop("Unexpected resource: ", resource)
        },
        .package = "SpaMTP"
    )
    withr::local_options(SpaMTP.max_runtime_smiles = 0L)

    expect_message(
        idx <- buildMZAnnotationIndex(
            chem_subset, polarity = "negative", adducts = "M-H"
        ),
        "Joined precomputed SpaMTPdb smiles_features"
    )
    expect_true(isTRUE(idx$compounds$structure_valid[[1L]]))
    expect_gte(idx$compounds$negative_mode_score[[1L]], 0.90)

    # When offline smiles_features is unavailable on a RaMP-like table above limit,
    # warn explicitly about the missing spamtp_database attribute.
    local_mocked_bindings(
        .spamtp_db_resource = function(...) stop("not cached"),
        .package = "SpaMTP"
    )
    expect_warning(
        buildMZAnnotationIndex(
            chem_subset, polarity = "negative", adducts = "M-H"
        ),
        "spamtp_database"
    )
})

test_that("imzMLCache-style SpatialExperiment works through annotateSM and plotSpatialFeature with zero glue", {
    db <- data.frame(
        formula = c("C6H12O6", "C4H9NO2"),
        exactmass = c(180.063388104, 103.063328537),
        isomers_names = c("hexose", "GABA"),
        iso_smiles = c("OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O", "NCCCC(=O)O"),
        stringsAsFactors = FALSE
    )
    index <- buildMZAnnotationIndex(db, polarity = "positive", adducts = c("M+H", "M+Na"))
    mh_hex <- index$expected_mz[index$rules$name[index$rule_idx] == "M+H" &
        index$compounds$isomers_names[index$compound_idx] == "hexose"][[1L]]
    mh_gaba <- index$expected_mz[index$rules$name[index$rule_idx] == "M+H" &
        index$compounds$isomers_names[index$compound_idx] == "GABA"][[1L]]

    area <- Matrix::Matrix(
        c(10, 20, 30, 40, 5, 15, 25, 35),
        nrow = 2L, byrow = TRUE, sparse = TRUE,
        dimnames = list(c("peak-000001", "peak-000002"), paste0("s1-pixel-", 1:4))
    )
    intensity <- area * 0.5
    height <- area * 2

    # Mirrors imzMLCache::openPeakMatrix() sparse output (no `counts` assay)
    spe <- SpatialExperiment::SpatialExperiment(
        assays = list(intensity = intensity, area = area, height = height),
        rowData = S4Vectors::DataFrame(
            featureId = rownames(area),
            mz = c(mh_hex, mh_gaba),
            raw_mz = c(mh_hex, mh_gaba),
            row.names = rownames(area)
        ),
        spatialCoords = cbind(x = 1:4, y = c(1, 1, 2, 2)),
        sample_id = "s1"
    )

    spe <- annotateSM(spe, index = index, ppm = 5, ms1Spectrum = "mean", verbose = FALSE)
    expect_identical(
        S4Vectors::metadata(spe)$mz_annotation$metadata$ms1_spectrum$assay,
        "area"
    )
    feat <- findNearestMZ(spe, mh_hex)
    expect_identical(feat, "peak-000001")

    p <- plotSpatialFeature(spe, feat)
    expect_s3_class(p, "ggplot")
    expect_equal(p$data$intensity, as.numeric(intensity[feat, ]))
    expect_identical(p$labels$colour %||% ggplot2::get_labs(p)$colour, "intensity")
    expect_error(plotSpatialFeature(spe, feat, assayName = "counts"), "not found")

    # Mirrors HDF5-backed dense openPeakMatrix() assays (DelayedArray, no `counts`)
    spe_dense <- SpatialExperiment::SpatialExperiment(
        assays = list(
            intensity = DelayedArray::DelayedArray(as.matrix(intensity)),
            area_raw = DelayedArray::DelayedArray(as.matrix(area)),
            area_baseline_corrected = DelayedArray::DelayedArray(as.matrix(area))
        ),
        rowData = SummarizedExperiment::rowData(spe),
        spatialCoords = SpatialExperiment::spatialCoords(spe),
        sample_id = "s1"
    )
    spe_dense <- annotateSM(spe_dense, index = index, ppm = 5, ms1Spectrum = "auto", verbose = FALSE)
    expect_identical(
        S4Vectors::metadata(spe_dense)$mz_annotation$metadata$ms1_spectrum$assay,
        "area_baseline_corrected"
    )
    p_dense <- plotSpatialFeature(spe_dense, "peak-000002")
    expect_s3_class(p_dense, "ggplot")
    expect_equal(p_dense$data$intensity, as.numeric(intensity["peak-000002", ]))
})

test_that("index is a formal argument and session index cache avoids rebuilding unchanged tables", {
    expect_true("index" %in% names(formals(annotateSM)))
    expect_true("index" %in% names(formals(annotateMZ)))
    expect_true("index" %in% names(formals(SpaMTP:::annotateTable)))
    expect_true("index" %in% names(formals(annotateBigData)))

    db <- data.frame(
        formula = c("C6H12O6", "C3H6O3"),
        exactmass = c(180.063388104, 90.031694),
        isomers_names = c("hexose", "lactic acid"),
        iso_smiles = c("OCC(O)C(O)C(O)C(O)C=O", "CC(O)C(=O)O"),
        stringsAsFactors = FALSE
    )
    spe <- SpatialExperiment::SpatialExperiment(
        assays = list(counts = matrix(c(10, 20, 30, 40), nrow = 2,
            dimnames = list(c("mz-203.0526", "mz-113.0209"), c("p1", "p2")))),
        rowData = S4Vectors::DataFrame(mz = c(203.052609, 113.020915)),
        spatialCoords = cbind(x = 1:2, y = c(0, 0))
    )

    cache_env <- asNamespace("SpaMTP")$.spamtp_index_cache
    rm(list = ls(cache_env, all.names = TRUE), envir = cache_env)
    build_calls <- 0L
    orig_build <- getFromNamespace("buildMZAnnotationIndex", "SpaMTP")
    local_mocked_bindings(
        buildMZAnnotationIndex = function(...) {
            build_calls <<- build_calls + 1L
            orig_build(...)
        },
        .package = "SpaMTP"
    )

    ann1 <- annotateSM(spe, db = db, maldiMatrix = "DHB", ppm = 5, verbose = FALSE)
    ann2 <- annotateSM(spe, db = db, maldiMatrix = "DHB", ppm = 5, verbose = FALSE)
    expect_equal(build_calls, 1L)
    expect_equal(annotationCandidates(ann1), annotationCandidates(ann2))

    # Provenance records actual resolved m/z source ('mz' fallback, not 'raw_mz') and active DHB adducts
    info <- annotationInfo(ann1)
    expect_identical(info$raw_mz_column, "mz")
    expect_identical(info$maldi_matrix, "dhb")
    expect_setequal(info$adducts, maldiMatrixRules("DHB")$name)
    expect_output(SpaMTP:::print.spamtp_annotation_info(info), "MALDI matrix: dhb")
    expect_output(SpaMTP:::print.spamtp_annotation_info(info), "m/z source: mz")

    # Rowname fallback provenance records 'rownames'
    spe_rn <- SpatialExperiment::SpatialExperiment(
        assays = list(counts = matrix(c(10, 20), nrow = 1,
            dimnames = list("mz-203.052609", c("p1", "p2")))),
        spatialCoords = cbind(x = 1:2, y = c(0, 0))
    )
    ann_rn <- annotateSM(spe_rn, db = db, maldiMatrix = "DHB", ppm = 5, verbose = FALSE)
    expect_identical(annotationInfo(ann_rn)$raw_mz_column, "rownames")
})
