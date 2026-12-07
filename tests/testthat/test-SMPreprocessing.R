test_that("mzBoxPlot, mzRidgePlot, and mzViolinPlot resolve numeric m/z values and reject unknown IDs", {
    spe <- SpatialExperiment::SpatialExperiment(
        assays = list(
            counts = matrix(
                c(
                    10, 12, 14, 20, 22, 24,
                    5, 7, 9, 15, 17, 19,
                    30, 32, 34, 40, 42, 44
                ),
                nrow = 3L,
                ncol = 6L,
                byrow = TRUE,
                dimnames = list(c("ion1", "ion2", "ion3"), paste0("p", 1:6))
            )
        ),
        rowData = S4Vectors::DataFrame(
            mz = c(500.05, 600.06, 700.07),
            row.names = c("ion1", "ion2", "ion3")
        ),
        colData = S4Vectors::DataFrame(
            region = c("A", "A", "A", "B", "B", "B"),
            row.names = paste0("p", 1:6)
        ),
        spatialCoords = cbind(x = 1:6, y = rep(1:2, 3))
    )

    # Numeric m/z within 50 ppm plots non-empty labeled feature points in mzBoxPlot
    bp_num <- mzBoxPlot(spe, groupBy = "region", mzs = 500.05, showPoints = FALSE)
    bp_built <- ggplot2::ggplot_build(bp_num)
    expect_equal(length(bp_built$data), 2L)
    expect_equal(nrow(bp_built$data[[2L]]), 2L)
    expect_equal(sort(bp_built$data[[2L]]$y), c(12, 22))

    # Numeric string and exact character IDs both resolve cleanly
    bp_str_num <- mzBoxPlot(spe, groupBy = "region", mzs = "500.05", showPoints = FALSE)
    expect_equal(nrow(ggplot2::ggplot_build(bp_str_num)$data[[2L]]), 2L)
    bp_ids <- mzBoxPlot(spe, groupBy = "region", mzs = c("ion1", "ion3"), showPoints = FALSE)
    expect_equal(nrow(ggplot2::ggplot_build(bp_ids)$data[[2L]]), 4L)

    # Out-of-tolerance numeric m/z errors unless ppm = Inf, and typos raise Unknown feature ID
    expect_error(mzBoxPlot(spe, groupBy = "region", mzs = 999.99), "within 50 ppm")
    bp_inf <- mzBoxPlot(spe, groupBy = "region", mzs = 999.99, ppm = Inf, showPoints = FALSE)
    expect_equal(nrow(ggplot2::ggplot_build(bp_inf)$data[[2L]]), 2L)
    expect_error(mzBoxPlot(spe, groupBy = "region", mzs = "typo_id"), "Unknown feature ID")
    expect_error(mzBoxPlot(spe, ppm = -1), "non-negative")
    expect_s3_class(
        mzBoxPlot(spe, groupBy = "region", colours = c("steelblue", "tomato"), showPoints = FALSE),
        "ggplot"
    )
    expect_error(
        normalizeSMData(matrix(1:6, 2, 3)),
        "not a bare matrix"
    )
    if (requireNamespace("scater", quietly = TRUE)) {
        expect_error(
            mzViolinPlot(spe, groupBy = "region", mzs = 500.05, assayName = "absent"),
            "Available assays"
        )
    }

    if (requireNamespace("ggridges", quietly = TRUE)) {
        rp_num <- mzRidgePlot(spe, groupBy = "region", mzs = 500.05)
        rp_built <- ggplot2::ggplot_build(rp_num)
        expect_equal(length(rp_built$data), 2L)
        expect_equal(nrow(rp_built$data[[2L]]), 2L)
        expect_equal(sort(rp_built$data[[2L]]$x), c(12, 22))

        rp_ids <- mzRidgePlot(spe, groupBy = "region", mzs = c("ion1", "ion3"))
        expect_equal(nrow(ggplot2::ggplot_build(rp_ids)$data[[2L]]), 4L)

        expect_error(mzRidgePlot(spe, groupBy = "region", mzs = 999.99), "within 50 ppm")
        rp_inf <- mzRidgePlot(spe, groupBy = "region", mzs = 999.99, ppm = Inf)
        expect_equal(nrow(ggplot2::ggplot_build(rp_inf)$data[[2L]]), 2L)
        expect_error(mzRidgePlot(spe, groupBy = "region", mzs = "typo_id"), "Unknown feature ID")
    }

    if (requireNamespace("scater", quietly = TRUE)) {
        vp_num <- mzViolinPlot(spe, groupBy = "region", mzs = 500.05, showPoints = TRUE)
        vp_built <- ggplot2::ggplot_build(vp_num)
        expect_equal(nrow(vp_num$data), ncol(spe))
        point_rows <- vapply(vp_built$data, nrow, integer(1))
        expect_true(any(point_rows == ncol(spe)))

        expect_error(mzViolinPlot(spe, groupBy = "region", mzs = 999.99), "within 50 ppm")
        vp_inf <- mzViolinPlot(spe, groupBy = "region", mzs = 999.99, ppm = Inf)
        expect_equal(nrow(vp_inf$data), ncol(spe))
        expect_error(mzViolinPlot(spe, groupBy = "region", mzs = "typo_id"), "Unknown feature ID")
    }
})
