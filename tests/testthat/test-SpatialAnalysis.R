test_that("findSpatiallyVariableMetabolites validates sampling and permutation controls", {
    expect_error(
        findSpatiallyVariableMetabolites(NULL, maxSpots = 1),
        "maxSpots must be NULL or one finite number >= 2",
        fixed = TRUE
    )
    expect_error(
        findSpatiallyVariableMetabolites(NULL, seed = Inf),
        "seed must be one finite number",
        fixed = TRUE
    )
    expect_error(
        findSpatiallyVariableMetabolites(NULL, nPermutations = 0),
        "nPermutations must be a positive integer",
        fixed = TRUE
    )
    expect_error(
        findSpatiallyVariableMetabolites(NULL, minDetected = 0),
        "minDetected must be a positive integer",
        fixed = TRUE
    )
    expect_error(
        findSpatiallyVariableMetabolites(NULL, max_spots = 100),
        "maxSpots"
    )
    expect_error(
        findSpatiallyVariableMetabolites(NULL, assay = "main"),
        "altExp"
    )
    expect_error(
        getSpatiallyVariableMetabolites(NULL, assay = "main"),
        "altExp"
    )
})

test_that("analytic Moran's I matches ape without 1 - p underflow and respects alternative", {
    skip_if_not_installed("ape")
    # On a 12x12 grid, smooth gradient z-score is ~18: naive `1 - pnorm(z)`
    # underflows to 0 (for z > 8.3), whereas `pnorm(..., lower.tail = FALSE)`
    # retains exact tail probability (~1e-70 > 0).
    grid <- expand.grid(x = seq_len(12L), y = seq_len(12L))
    n <- nrow(grid)
    expr_mat <- rbind(
        smooth = grid$x * 2 + grid$y * 3,
        checker = ifelse((grid$x + grid$y) %% 2L == 0L, 5, 1)
    )
    colnames(expr_mat) <- paste0("p", seq_len(n))
    spe <- SpatialExperiment::SpatialExperiment(
        assays = list(logcounts = expr_mat),
        rowData = S4Vectors::DataFrame(mz = c(100, 200)),
        spatialCoords = as.matrix(grid)
    )

    res_gt <- findSpatiallyVariableMetabolites(
        spe,
        k = 8L,
        alternative = "greater",
        pValueMethod = "analytic",
        verbose = FALSE
    )
    res_ts <- findSpatiallyVariableMetabolites(
        spe,
        k = 8L,
        alternative = "two.sided",
        pValueMethod = "analytic",
        verbose = FALSE
    )

    rd_gt <- SummarizedExperiment::rowData(res_gt)
    rd_ts <- SummarizedExperiment::rowData(res_ts)
    expect_gt(rd_gt["smooth", "MoransI_p.value"], 0)
    expect_lt(rd_gt["smooth", "MoransI_p.value"], 1e-20)
    expect_gt(rd_ts["smooth", "MoransI_p.value"], 0)
    expect_equal(
        rd_ts["smooth", "MoransI_p.value"],
        2 * rd_gt["smooth", "MoransI_p.value"],
        tolerance = 1e-12
    )
    # Negative autocorrelation ("checker") is non-significant under alternative = "greater"
    expect_gt(rd_gt["checker", "MoransI_p.value"], 0.99)
    expect_identical(getSpatiallyVariableMetabolites(res_gt, n = 1L), "smooth")

    # Exact match to ape::Moran.I on smaller grid where 1 - p does not underflow in ape
    small_grid <- expand.grid(x = 1:5, y = 1:5)
    small_expr <- rbind(
        f1 = small_grid$x + 0.3 * small_grid$y,
        f2 = ifelse((small_grid$x + small_grid$y) %% 2L == 0L, 3, 1)
    )
    colnames(small_expr) <- paste0("p", seq_len(nrow(small_grid)))
    spe_small <- SpatialExperiment::SpatialExperiment(
        assays = list(logcounts = small_expr),
        rowData = S4Vectors::DataFrame(mz = c(100, 200)),
        spatialCoords = as.matrix(small_grid)
    )
    W_dense <- as.matrix(SpaMTP:::.sparseKnnSpatialWeights(as.matrix(small_grid), k = 6L)$weights)
    for (alt in c("greater", "two.sided")) {
        fit <- findSpatiallyVariableMetabolites(
            spe_small, k = 6L, alternative = alt,
            pValueMethod = "analytic", verbose = FALSE
        )
        for (feat in rownames(small_expr)) {
            ref <- ape::Moran.I(as.numeric(small_expr[feat, ]), W_dense, alternative = alt)
            expect_equal(
                SummarizedExperiment::rowData(fit)[feat, "MoransI_observed"],
                ref$observed,
                tolerance = 1e-12
            )
            expect_equal(
                SummarizedExperiment::rowData(fit)[feat, "MoransI_p.value"],
                ref$p.value,
                tolerance = 1e-10
            )
        }
    }
})

test_that("permutation Moran's I controls sparse-peak false positives and preserves RNG state", {
    withr::local_seed(20261201)
    coords <- as.matrix(expand.grid(x = seq_len(40L), y = seq_len(40L)))
    n_pix <- nrow(coords)
    n_null <- 400L
    mat <- matrix(
        0,
        nrow = n_null + 2L,
        ncol = n_pix,
        dimnames = list(
            c(paste0("null_", seq_len(n_null)), "clustered_hotspot", "too_sparse"),
            paste0("p", seq_len(n_pix))
        )
    )
    for (i in seq_len(n_null)) {
        mat[i, sample.int(n_pix, 6L)] <- stats::rexp(6L)
    }
    hotspot_idx <- which(coords[, 1L] <= 3L & coords[, 2L] <= 2L)
    mat["clustered_hotspot", hotspot_idx] <- c(4.2, 4.8, 5.1, 4.5, 5.0, 4.9)
    mat["too_sparse", c(1L, 2L, 3L)] <- c(5, 6, 7)

    spe <- SpatialExperiment::SpatialExperiment(
        assays = list(logcounts = mat),
        rowData = S4Vectors::DataFrame(mz = 100 + seq_len(nrow(mat)) * 0.1),
        spatialCoords = coords
    )

    seed_before <- .Random.seed
    elapsed <- system.time({
        res <- findSpatiallyVariableMetabolites(spe, seed = 42L, verbose = FALSE)
    })[["elapsed"]]
    expect_identical(.Random.seed, seed_before)
    expect_lt(elapsed, 20)

    rd <- SummarizedExperiment::rowData(res)
    null_rows <- paste0("null_", seq_len(n_null))
    expect_equal(sum(!is.na(rd[null_rows, "MoransI_p.value"])), n_null)
    expect_equal(sum(rd[null_rows, "MoransI_p.adjust"] < 0.05, na.rm = TRUE), 0L)
    expect_equal(rd["clustered_hotspot", "MoransI_p.value"], 1 / 1000)
    expect_identical(getSpatiallyVariableMetabolites(res, n = 1L), "clustered_hotspot")
    expect_true(is.na(rd["too_sparse", "MoransI_observed"]))
    expect_true(is.na(rd["too_sparse", "MoransI_p.value"]))

    # On a 30-feature panel, the clustered 6-pixel hotspot reaches BH < 0.05 at 999 perms
    spe_panel <- spe[c(paste0("null_", seq_len(30L)), "clustered_hotspot"), ]
    res_panel <- findSpatiallyVariableMetabolites(spe_panel, seed = 42L, verbose = FALSE)
    expect_lt(
        SummarizedExperiment::rowData(res_panel)["clustered_hotspot", "MoransI_p.adjust"],
        0.05
    )

    # Dense Gaussian null calibration + BPPARAM worker consistency
    n_dense <- 200L
    dense_mat <- matrix(
        stats::rnorm(n_dense * n_pix),
        nrow = n_dense,
        ncol = n_pix,
        dimnames = list(paste0("dnull_", seq_len(n_dense)), paste0("p", seq_len(n_pix)))
    )
    spe_dense <- SpatialExperiment::SpatialExperiment(
        assays = list(logcounts = dense_mat),
        rowData = S4Vectors::DataFrame(mz = 200 + seq_len(n_dense) * 0.1),
        spatialCoords = coords
    )
    res_dense <- findSpatiallyVariableMetabolites(spe_dense, seed = 7L, verbose = FALSE)
    p_dense <- SummarizedExperiment::rowData(res_dense)$MoransI_p.value
    expect_gte(mean(p_dense < 0.05), 0.015)
    expect_lte(mean(p_dense < 0.05), 0.10)

    if (.Platform$OS.type == "unix") {
        seed_pre_mp <- .Random.seed
        res_mp <- findSpatiallyVariableMetabolites(
            spe_panel,
            seed = 42L,
            BPPARAM = BiocParallel::MulticoreParam(workers = 2L),
            verbose = FALSE
        )
        expect_identical(.Random.seed, seed_pre_mp)
        expect_equal(
            SummarizedExperiment::rowData(res_mp)$MoransI_observed,
            SummarizedExperiment::rowData(res_panel)$MoransI_observed,
            tolerance = 1e-12
        )
        expect_identical(
            getSpatiallyVariableMetabolites(res_mp, n = 1L),
            "clustered_hotspot"
        )
    }
})

test_that("per-sample Moran's I storage is keyed by experiment so altExp runs never overwrite main", {
    grid <- expand.grid(x = 1:4, y = 1:4)
    n <- nrow(grid)
    grid_multi <- rbind(grid, grid)
    met_s1 <- rbind(m1 = grid$x + grid$y, m2 = rep(c(1, 2), length.out = n))
    met_s2 <- rbind(m1 = rep(c(1, 2), length.out = n), m2 = grid$x * 2 + grid$y)
    rna_s1 <- rbind(g1 = rep(c(1, 2), length.out = n), g2 = grid$y * 3 + grid$x)
    rna_s2 <- rbind(g1 = grid$x * 3 + grid$y, g2 = rep(c(1, 2), length.out = n))
    met_mat <- cbind(met_s1, met_s2)
    rna_mat <- cbind(rna_s1, rna_s2)
    colnames(met_mat) <- colnames(rna_mat) <- paste0("p", seq_len(2L * n))

    spe <- SpatialExperiment::SpatialExperiment(
        assays = list(logcounts = met_mat),
        rowData = S4Vectors::DataFrame(mz = c(100, 200)),
        spatialCoords = as.matrix(grid_multi),
        sample_id = rep(c("s1", "s2"), each = n)
    )
    spe <- addTranscriptome(spe, rna_mat, assayName = "logcounts")

    spe <- findSpatiallyVariableMetabolites(spe, sampleId = "s1", k = 4L, verbose = FALSE)
    spe <- findSpatiallyVariableMetabolites(spe, sampleId = "s2", k = 4L, verbose = FALSE)
    main_by_sample_before <- S4Vectors::metadata(spe)$moransi_by_sample
    main_rd_before <- SummarizedExperiment::rowData(spe)

    spe <- findSpatiallyVariableMetabolites(
        spe, altExp = "transcriptome", sampleId = "s1", k = 4L, verbose = FALSE
    )
    spe <- findSpatiallyVariableMetabolites(
        spe, altExp = "transcriptome", sampleId = "s2", k = 4L, verbose = FALSE
    )

    expect_identical(S4Vectors::metadata(spe)$moransi_by_sample, main_by_sample_before)
    expect_identical(SummarizedExperiment::rowData(spe), main_rd_before)
    expect_identical(getSpatiallyVariableMetabolites(spe, sampleId = "s1", n = 1L), "m1")
    expect_identical(getSpatiallyVariableMetabolites(spe, sampleId = "s2", n = 1L), "m2")
    expect_identical(
        getSpatiallyVariableMetabolites(spe, altExp = "transcriptome", sampleId = "s1", n = 1L),
        "g2"
    )
    expect_identical(
        getSpatiallyVariableMetabolites(spe, altExp = "transcriptome", sampleId = "s2", n = 1L),
        "g1"
    )
})

test_that("Moran's I permutation p-values are bit-for-bit worker-independent and square-grid kNN is isotropic (E4, E8)", {
    # E8: Isotropic kNN weights on a symmetric square grid at default k = 10L
    grid_iso <- expand.grid(x = seq_len(12L), y = seq_len(12L))
    coords_iso <- as.matrix(grid_iso)
    w_iso <- SpaMTP:::.sparseKnnSpatialWeights(coords_iso, k = 10L)
    # Interior pixel (6, 6) has 8 Moore neighbours (d=1, sqrt(2)) + all 4 tied d=2 axial neighbours = 12
    interior_idx <- which(grid_iso$x == 6L & grid_iso$y == 6L)
    expect_equal(sum(w_iso$nn_index[interior_idx, ] > 0L), 12L)

    expr_iso <- rbind(
        grad_x = as.numeric(grid_iso$x),
        grad_y = as.numeric(grid_iso$y),
        grad_neg_x = as.numeric(-grid_iso$x)
    )
    colnames(expr_iso) <- paste0("px", seq_len(nrow(grid_iso)))
    spe_iso <- SpatialExperiment::SpatialExperiment(
        assays = list(logcounts = expr_iso),
        rowData = S4Vectors::DataFrame(mz = c(100, 200, 300)),
        spatialCoords = coords_iso
    )
    fit_iso <- findSpatiallyVariableMetabolites(
        spe_iso, k = 10L, pValueMethod = "analytic", verbose = FALSE
    )
    obs_iso <- SummarizedExperiment::rowData(fit_iso)$MoransI_observed
    expect_equal(obs_iso[[1L]], obs_iso[[2L]], tolerance = 1e-14)
    expect_equal(obs_iso[[1L]], obs_iso[[3L]], tolerance = 1e-14)

    # E4: Exact worker-independent MoransI_observed and MoransI_p.value across 1, 2, and 4 workers
    # Use 160 features (> 2 fixed 64-feature blocks) mixing sparse, dense, and hotspot features
    withr::local_seed(20261203)
    n_pix <- nrow(coords_iso)
    n_feat <- 160L
    mat_w <- matrix(
        0, nrow = n_feat, ncol = n_pix,
        dimnames = list(paste0("f_", seq_len(n_feat)), colnames(expr_iso))
    )
    for (i in 1:80) {
        mat_w[i, sample.int(n_pix, 8L)] <- stats::rexp(8L)
    }
    for (i in 81:155) {
        mat_w[i, ] <- stats::rnorm(n_pix)
    }
    spot_ix <- which(grid_iso$x <= 4L & grid_iso$y <= 4L)
    for (i in 156:160) {
        mat_w[i, spot_ix] <- stats::runif(length(spot_ix), 3, 6)
    }
    spe_w <- SpatialExperiment::SpatialExperiment(
        assays = list(logcounts = mat_w),
        rowData = S4Vectors::DataFrame(mz = 100 + seq_len(n_feat) * 0.5),
        spatialCoords = coords_iso
    )
    r_ser <- findSpatiallyVariableMetabolites(
        spe_w, seed = 99L, nPermutations = 299L,
        BPPARAM = BiocParallel::SerialParam(), verbose = FALSE
    )
    if (.Platform$OS.type == "unix") {
        r_mp2 <- findSpatiallyVariableMetabolites(
            spe_w, seed = 99L, nPermutations = 299L,
            BPPARAM = BiocParallel::MulticoreParam(workers = 2L), verbose = FALSE
        )
        r_mp4 <- findSpatiallyVariableMetabolites(
            spe_w, seed = 99L, nPermutations = 299L,
            BPPARAM = BiocParallel::MulticoreParam(workers = 4L), verbose = FALSE
        )
        rd_ser <- SummarizedExperiment::rowData(r_ser)
        rd_mp2 <- SummarizedExperiment::rowData(r_mp2)
        rd_mp4 <- SummarizedExperiment::rowData(r_mp4)
        expect_equal(max(abs(rd_ser$MoransI_observed - rd_mp2$MoransI_observed), na.rm = TRUE), 0)
        expect_equal(max(abs(rd_ser$MoransI_observed - rd_mp4$MoransI_observed), na.rm = TRUE), 0)
        expect_equal(max(abs(rd_ser$MoransI_p.value - rd_mp2$MoransI_p.value), na.rm = TRUE), 0)
        expect_equal(max(abs(rd_ser$MoransI_p.value - rd_mp4$MoransI_p.value), na.rm = TRUE), 0)
        expect_identical(rd_ser$moransi.spatially.variable.rank, rd_mp4$moransi.spatially.variable.rank)
    }
})
