annotationStatisticsFixture <- function() {
    object <- nativeFixture()
    SummarizedExperiment::rowData(object)$all_Ramp_IDs <-
        c("RAMP_C_1; RAMP_C_2; RAMP_C_3; RAMP_C_1", "RAMP_C_1", "RAMP_C_1; RAMP_C_2")
    pathways <- rbind(pA = 1:6, pB = c(2, 1, 5, 3, 6, 4), pC = 6:1, pD = rep(2, 6))
    colnames(pathways) <- colnames(object)
    SingleCellExperiment::altExp(object, "scores") <-
        SingleCellExperiment::SingleCellExperiment(
            assays = list(pathwayScores = pathways, negative = -pathways)
        )
    database <- list(
        analytehaspathway = data.frame(
            rampId = c("RAMP_C_1", "RAMP_C_1", "RAMP_C_2", "RAMP_C_3"),
            pathwayRampId = c("pA", "pB", "pB", "pC")
        ),
        source_df = data.frame(
            rampId = paste0("RAMP_C_", 1:3),
            sourceId = paste0("id", 1:3), commonName = c("First", "Second", "Third")
        ),
        pathway = data.frame(
            pathwayRampId = c("pA", "pB", "pC"),
            pathwayName = c("A", "B", "C")
        )
    )
    list(object = object, database = database)
}

test_that("native annotation ranking preserves the heuristic score and drops fake P values", {
    fixture <- annotationStatisticsFixture()
    object <- fixture$object
    before <- object
    result <- calculateSingleAnnotationStatistics(100, object,
        mzAssayName = "counts", pathwayAltExp = "scores", database = fixture$database
    )
    correlation <- stats::cor(1:6, c(2, 1, 5, 3, 6, 4))
    maximum <- c(1, correlation, -1)
    number <- c(2L, 1L, 0L)
    expected <- as.numeric(scale(abs(maximum))) + as.numeric(scale(number))
    result <- result[match(paste0("RAMP_C_", 1:3), result$ramp_id), ]
    expect_equal(result$max_cor, maximum)
    expect_equal(result$n_pos_path, number)
    expect_equal(result$z_score, expected)
    expect_identical(result$rank, as.integer(rank(-expected, ties.method = "min")))
    expect_false(any(c("pval", "pval_adj", "n_sig_path") %in% names(result)))
    expect_identical(result$metabolite, c("First", "Second", "Third"))
    default_log <- calculateSingleAnnotationStatistics(100, object,
        pathwayAltExp = "scores", database = fixture$database
    )
    explicit_log <- calculateSingleAnnotationStatistics(100, object,
        mzAssayName = "logcounts", pathwayAltExp = "scores", database = fixture$database
    )
    expect_equal(default_log, explicit_log)
    reordered <- calculateSingleAnnotationStatistics("a", object[, 6:1],
        mzAssayName = "counts", pathwayAltExp = "scores", database = fixture$database
    )
    expect_equal(reordered$z_score[match(result$ramp_id, reordered$ramp_id)], result$z_score)
    negative <- calculateSingleAnnotationStatistics("a", object,
        mzAssayName = "counts", pathwayAltExp = "scores", pathwayAssayName = "negative",
        database = fixture$database
    )
    expect_equal(negative$max_cor[match(result$ramp_id, negative$ramp_id)], -maximum)
    expect_identical(object, before)
    expect_error(calculateSingleAnnotationStatistics("a", object,
        pathwayAltExp = "scores",
        pathwayAssayName = "absent", database = fixture$database
    ), "was not found")
})

test_that("constant, absent and duplicated candidates do not create invalid ranks", {
    fixture <- annotationStatisticsFixture()
    object <- fixture$object
    result <- calculateSingleAnnotationStatistics("constant", object,
        pathwayAltExp = "scores", database = fixture$database
    )
    expect_true(all(is.na(result$max_cor)))
    expect_true(all(is.na(result$z_score)))
    expect_true(all(is.na(result$rank)))
    expect_error(calculateSingleAnnotationStatistics("b", object,
        pathwayAltExp = "scores", database = fixture$database
    ), "two candidate")
    expect_error(calculateSingleAnnotationStatistics("a", object,
        corrWeight = -1,
        pathwayAltExp = "scores", database = fixture$database
    ), "Weights")
    expect_error(calculateSingleAnnotationStatistics("a", object,
        corrThreshold = 2,
        pathwayAltExp = "scores", database = fixture$database
    ), "between")
    fixture$database$analytehaspathway$pathwayRampId[] <- "pA"
    equal <- calculateSingleAnnotationStatistics("a", object,
        pathwayAltExp = "scores", database = fixture$database
    )
    expect_equal(equal$z_score, c(0, 0, 0))
    expect_identical(equal$rank, c(1L, 1L, 1L))
})

test_that("batch ranking reuses pathway scores and preserves feature metadata", {
    fixture <- annotationStatisticsFixture()
    object <- fixture$object
    top <- calculateAnnotationStatistics(object,
        pathwayAltExp = "scores",
        pathwayScores = TRUE, database = fixture$database
    )
    expect_identical(top$mz_names, rownames(object))
    expect_identical(top$annotation, letters[1:3])
    expect_identical(top$mz, c(100, 200, 300))
    expect_identical(top$ramp_id[1], "RAMP_C_1")
    expect_identical(top$rank[1], 1L)
    expect_true(all(is.na(top$ramp_id[2:3])))
    expect_false(any(c("pval", "pval_adj", "n_sig_path") %in% names(top)))
    all <- calculateAnnotationStatistics(object,
        pathwayAltExp = "scores",
        pathwayScores = TRUE, returnTop = FALSE,
        database = fixture$database
    )
    expect_identical(names(all), rownames(object))
    expect_null(all$b)
    analytes <- rbind(RAMP_C_1 = 1:6, RAMP_C_2 = c(2, 1, 5, 3, 6, 4), RAMP_C_3 = 6:1)
    colnames(analytes) <- colnames(object)
    SingleCellExperiment::altExp(object, "analytes") <-
        SingleCellExperiment::SingleCellExperiment(assays = list(counts = analytes, logcounts = log1p(analytes)))
    scored <- createPathwayObject(object,
        altExp = "analytes", assayName = "logcounts",
        outputExperiment = "expected", database = fixture$database
    )
    expected <- calculateAnnotationStatistics(scored,
        pathwayAltExp = "expected",
        pathwayScores = TRUE, database = fixture$database
    )
    actual <- calculateAnnotationStatistics(object,
        pathwayAltExp = "analytes",
        database = fixture$database
    )
    expect_equal(actual, expected)
    expect_false(".annotationPathways" %in% SingleCellExperiment::altExpNames(object))
})

test_that("current RaMP candidates take precedence over legacy rowData", {
    fixture <- annotationStatisticsFixture()
    object <- fixture$object
    current <- data.frame(
        observed_mz = 100, adduct = "M+H",
        ramp_ids = "RAMP_C_2; RAMP_C_3", score = 1, mass_score = 1,
        chemical_score = 1, isotope_score = NA_real_, adduct_network_score = NA_real_
    )
    object <- .setStoredData(
        object, "mz_annotation",
        list(results = current, metadata = list(schema_version = 2L))
    )
    result <- calculateSingleAnnotationStatistics("a", object,
        pathwayAltExp = "scores", database = fixture$database
    )
    expect_setequal(result$ramp_id, c("RAMP_C_2", "RAMP_C_3"))
    object <- fixture$object
    SummarizedExperiment::rowData(object)$all_Ramp_IDs <- NULL
    SummarizedExperiment::rowData(object)$all_Isomers_IDs <- c("id1; id2; id3", "id1", "id1; id2")
    result <- calculateSingleAnnotationStatistics("a", object,
        pathwayAltExp = "scores", database = fixture$database
    )
    expect_setequal(result$ramp_id, paste0("RAMP_C_", 1:3))
})

test_that("Pearson correlation agrees with Cardinal colocalization", {
    object <- nativeFixture()
    cardinal <- asCardinal(object, assayName = "counts")
    result <- suppressWarnings(Cardinal::colocalized(cardinal,
        mz = 100,
        verbose = FALSE, BPPARAM = BiocParallel::SerialParam()
    ))
    observed <- result$cor[match(200, result$mz)]
    expect_equal(observed, stats::cor(1:6, c(2, 1, 5, 3, 6, 4)), tolerance = 1e-6)
})

multiModalityStatisticsFixture <- function() {
    fixture <- annotationStatisticsFixture()
    object <- fixture$object
    SingleCellExperiment::altExp(object, "otherMSI") <-
        SingleCellExperiment::SingleCellExperiment(
            assays = list(
                counts = SummarizedExperiment::assay(object, "counts"),
                logcounts = SummarizedExperiment::assay(object, "logcounts")
            ),
            rowData = SummarizedExperiment::rowData(object)
        )
    store <- function(assay, ids) {
        results <- data.frame(
            mz_name = "a", observed_mz = 100, adduct = "M+H",
            ramp_ids = paste(ids, collapse = "; "), score = 1, mass_score = 1,
            chemical_score = 1, isotope_score = NA_real_, adduct_network_score = NA_real_
        )
        list(mz_annotation = list(
            results = results,
            metadata = list(schema_version = 2L, assay = assay)
        ), db_3 = results)
    }
    fixture$stores <- list(
        main = store("Spatial", paste0("RAMP_C_", 1:2)),
        otherMSI = store("otherMSI", paste0("RAMP_C_", 2:3))
    )
    fixture$object <- .setStoredData(object, "modality_annotations", fixture$stores)
    fixture
}

test_that("single and batch annotation ranks use the requested modality store", {
    fixture <- multiModalityStatisticsFixture()
    expected <- list(
        main = paste0("RAMP_C_", 1:2),
        otherMSI = paste0("RAMP_C_", 2:3)
    )
    for (latest in names(fixture$stores)) {
        object <- fixture$object
        for (field in names(fixture$stores[[latest]])) {
            object <- .setStoredData(object, field, fixture$stores[[latest]][[field]])
        }
        before <- object
        for (assay in c("main", "Spatial", "otherMSI")) {
            ids <- expected[[if (assay == "Spatial") "main" else assay]]
            single <- calculateSingleAnnotationStatistics("a", object,
                mzAltExp = assay, pathwayAltExp = "scores", database = fixture$database
            )
            batch <- calculateAnnotationStatistics(object,
                mzAltExp = assay,
                pathwayAltExp = "scores", pathwayAssayName = "pathwayScores",
                pathwayScores = TRUE, returnTop = FALSE, database = fixture$database
            )
            expect_setequal(single$ramp_id, ids)
            expect_equal(batch$a, single)
        }
        expect_identical(object, before)
    }
})

test_that("assay-local and historical stores cannot borrow unrelated candidates", {
    fixture <- multiModalityStatisticsFixture()
    object <- .setStoredData(fixture$object, "modality_annotations", NULL)
    for (field in names(fixture$stores$otherMSI)) {
        object <- .setStoredData(object, field, fixture$stores$otherMSI[[field]])
    }
    # A matching explicitly labelled root store remains usable for older objects.
    other <- calculateSingleAnnotationStatistics("a", object,
        mzAltExp = "otherMSI", pathwayAltExp = "scores", database = fixture$database
    )
    expect_setequal(other$ramp_id, paste0("RAMP_C_", 2:3))
    # The root store belongs to otherMSI; main must use its own rowData candidates.
    main <- calculateSingleAnnotationStatistics("a", object,
        pathwayAltExp = "scores", database = fixture$database
    )
    expect_setequal(main$ramp_id, paste0("RAMP_C_", 1:3))

    child <- SingleCellExperiment::altExp(object, "otherMSI")
    for (field in names(fixture$stores$otherMSI)) {
        child <- .setStoredData(child, field, fixture$stores$otherMSI[[field]])
    }
    SingleCellExperiment::altExp(object, "otherMSI") <- child
    for (field in names(fixture$stores$main)) {
        object <- .setStoredData(object, field, fixture$stores$main[[field]])
    }
    other <- calculateSingleAnnotationStatistics("a", object,
        mzAltExp = "otherMSI", pathwayAltExp = "scores", database = fixture$database
    )
    main <- calculateSingleAnnotationStatistics("a", object,
        pathwayAltExp = "scores", database = fixture$database
    )
    expect_setequal(other$ramp_id, paste0("RAMP_C_", 2:3))
    expect_setequal(main$ramp_id, paste0("RAMP_C_", 1:2))

    extracted <- SingleCellExperiment::altExp(object, "otherMSI")
    SingleCellExperiment::altExp(extracted, "scores") <-
        SingleCellExperiment::altExp(object, "scores")
    standalone <- calculateSingleAnnotationStatistics("a", extracted,
        pathwayAltExp = "scores", database = fixture$database
    )
    expect_setequal(standalone$ramp_id, paste0("RAMP_C_", 2:3))

    # A saved compatibility-only store must clear an unrelated current root store.
    object <- .setStoredData(
        object, "modality_annotations",
        list(main = list(db_3 = fixture$stores$otherMSI$db_3))
    )
    main <- calculateSingleAnnotationStatistics("a", object,
        pathwayAltExp = "scores", database = fixture$database
    )
    expect_setequal(main$ramp_id, paste0("RAMP_C_", 2:3))
})

test_that("single-feature annotation statistics bound numeric mass lookup", {
    fixture <- annotationStatisticsFixture()
    expect_error(calculateSingleAnnotationStatistics(500, fixture$object,
        pathwayAltExp = "scores", database = fixture$database), "within 5 ppm")
    close <- calculateSingleAnnotationStatistics(100.0001, fixture$object,
        pathwayAltExp = "scores", database = fixture$database)
    exact <- calculateSingleAnnotationStatistics("a", fixture$object,
        pathwayAltExp = "scores", database = fixture$database)
    expect_equal(close, exact)
    expect_error(calculateSingleAnnotationStatistics(100.0001, fixture$object,
        mzPpm = 0, pathwayAltExp = "scores", database = fixture$database), "within 0 ppm")
    SummarizedExperiment::rowData(fixture$object)$mz[2] <- 100
    expect_error(calculateSingleAnnotationStatistics(100, fixture$object,
        pathwayAltExp = "scores", database = fixture$database), "equally close")
})
