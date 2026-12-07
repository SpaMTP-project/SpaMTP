#' Find features correlated with a metabolite, gene, or pixel group
#'
#' Computes exploratory Pearson and optional covariate-residualized partial
#' Pearson correlations across matched pixels. Genes are read from `altExp()`
#' without assigning artificial m/z values. Constant features return `NA`.
#'
#' @details
#' **Statistic:** Computes raw Pearson correlation (`correlation_raw`) across
#' all matched observations for every finite, non-constant feature. When
#' `covariates` are supplied, both target and candidate features are linearly
#' residualized via QR decomposition of `stats::model.matrix(~ ., covariates)`
#' and `correlation` reports the partial Pearson correlation of those residuals
#' (`NA` when the residual sum of squares is `< 1e-12` of total). For `ident`
#' queries, each group level is encoded as a binary `0/1` indicator, yielding
#' point-biserial correlations.
#'
#' **Null hypothesis and multiple testing:** None. No hypothesis tests, P
#' values, or confidence intervals are computed; results are ranked
#' descriptively by `abs(correlation)`.
#'
#' **Assumptions and caveats:** Pearson correlation measures linear association
#' and is sensitive to skewed raw intensities and extreme hotspots, so
#' `smAssayName` and `stAssayName` default to `"logcounts"`. Pixel-level
#' correlations can be inflated by spatial autocorrelation and shared tissue
#' compartment structure; supply sample or region columns in `covariates` to
#' inspect conditional within-compartment associations.
#' @param data A SpatialExperiment or aligned MSImagingExperiment.
#' @param mz Numeric m/z or exact primary feature name.
#' @param gene Exact feature name in `stAltExp`.
#' @param ident A colData column defining groups. Supply exactly one of mz,
#'   gene and ident. Groups are compared with binary membership vectors.
#' @param smAltExp Metabolomics experiment selector (`NULL` or `"main"` for the
#'   primary experiment, or an `altExp` name). See [experimentAccess].
#' @param stAltExp Transcriptomics alternative experiment name, or `NULL`
#'   (default) for metabolites only. See [experimentAccess].
#' @param smAssayName Assay containing metabolite values (default = `"logcounts"`).
#'   See [experimentAccess] for the experiment/matrix distinction.
#' @param stAssayName Assay containing transcriptomic values (default = `"logcounts"`).
#'   See [experimentAccess] for the experiment/matrix distinction.
#' @param nfeatures Maximum results per reference; NULL returns all features.
#' @param covariates Optional colData fields to regress from both features
#'   before
#'   correlation, for example sample and annotated region. Raw correlations are
#'   also returned. This is a descriptive conditional association, not a causal
#'   or spatial significance test.
#' @param features Optional named list of exact target IDs, with entries
#'   `metabolite` and/or `gene`. Selection does not change the reference vector.
#' @param ... Unused; retired argument names raise an error with a migration
#'   hint (see [argumentNaming]).
#' @return A data frame with features, correlation, modality, mz, rank and,
#'   for multiple reference groups, ident.
#' @export
#' @examples
#' x <- SpatialExperiment::SpatialExperiment(
#'     assays = list(logcounts = rbind(a = 1:4, b = 4:1)),
#'     rowData = S4Vectors::DataFrame(mz = c(100, 200)),
#'     spatialCoords = cbind(x = 1:4, y = 0),
#'     colData = S4Vectors::DataFrame(row.names = paste0("p", 1:4))
#' )
#' findCorrelatedFeatures(x, mz = 100)
findCorrelatedFeatures <- function(
    data, mz = NULL, gene = NULL, ident = NULL, smAltExp = NULL,
    stAltExp = NULL, smAssayName = "logcounts", stAssayName = "logcounts", nfeatures = 10,
    covariates = NULL, features = NULL, ...
) {
    .checkDots(
        ...,
        fn = "findCorrelatedFeatures",
        formalNames = setdiff(names(formals(findCorrelatedFeatures)), "...")
    )
    data <- .nativeSpatialObject(data)
    if (sum(!vapply(list(mz, gene, ident), is.null, logical(1))) != 1L) {
        stop("Supply exactly one of mz, gene, and ident.", call. = FALSE)
    }
    .validateFeatureCount(nfeatures, "nfeatures", allowNull = TRUE)
    metabolites <- .assayData(data, smAltExp, smAssayName)
    matrices <- list(metabolite = metabolites)
    if (!is.null(stAltExp)) {
        if (!stAltExp %in% SingleCellExperiment::altExpNames(data)) {
            stop("stAltExp must name an alternative experiment.", call. = FALSE)
        }
        transcripts <- .assayData(data, stAltExp, stAssayName)
        if (is.null(colnames(transcripts)) ||
            !setequal(colnames(transcripts), colnames(metabolites))) {
            stop(
                "Modalities must contain the same named pixels.",
                call. = FALSE
            )
        }
        matrices$gene <- transcripts[, colnames(metabolites), drop = FALSE]
    }
    if (!is.null(mz)) {
        feature <- if (is.numeric(mz)) findNearestMZ(data, mz, smAltExp) else mz
        if (length(feature) != 1L || !feature %in% rownames(metabolites)) {
            stop("mz must identify one primary feature.", call. = FALSE)
        }
        references <- list(reference = as.numeric(metabolites[feature, ]))
    } else if (!is.null(gene)) {
        if (is.null(stAltExp) || length(gene) != 1L ||
            !gene %in% rownames(matrices$gene)) {
            stop("gene must identify one feature in stAltExp.", call. = FALSE)
        }
        references <- list(reference = as.numeric(matrices$gene[gene, ]))
    } else {
        metadata <- SummarizedExperiment::colData(data)
        if (length(ident) != 1L || !ident %in% colnames(metadata)) {
            stop("ident must name a colData column.", call. = FALSE)
        }
        groups <- as.character(metadata[[ident]])
        if (anyNA(groups)) stop("Group labels must not be missing.", call. = FALSE)
        levels <- unique(groups)
        references <- stats::setNames(
            lapply(levels, function(level) as.numeric(groups == level)), levels
        )
    }
    # Exact feature queries also support RNA/protein as the first modality.
    # Numeric m/z queries were already validated by findNearestMZ above.
    masses <- tryCatch(
        .massValues(
            .featureMetadata(data, smAltExp),
            rownames(metabolites)
        ),
        error = function(e) rep(NA_real_, nrow(metabolites))
    )
    adjustment <- NULL
    if (length(covariates)) {
        md <- as.data.frame(SummarizedExperiment::colData(data))
        if (!is.character(covariates) || anyDuplicated(covariates) ||
            !all(covariates %in% names(md)) || anyNA(md[, covariates, drop = FALSE])) {
            stop(
                "covariates must name complete, distinct colData fields.",
                call. = FALSE
            )
        }
        varying <- covariates[vapply(
            md[, covariates, drop = FALSE],
            function(z) length(unique(z)) > 1L,
            logical(1)
        )]
        design <- if (length(varying)) stats::model.matrix(~., md[, varying, drop = FALSE]) else matrix(1, ncol(data), 1)
        adjustment <- qr(design)
        if (adjustment$rank >= ncol(data) - 2L) {
            stop(
                "Covariate model leaves fewer than three residual dimensions.",
                call. = FALSE
            )
        }
    }
    if (!is.null(features)) {
        if (!is.list(features) || is.null(names(features)) || anyDuplicated(names(features)) ||
            any(!names(features) %in% names(matrices))) {
            stop("Invalid target features list.", call. = FALSE)
        }
        for (m in names(features)) {
            f <- features[[m]]
            if (anyNA(f) || anyDuplicated(f) || !all(f %in% rownames(matrices[[m]]))) {
                stop(
                    "Target features must be distinct, observed IDs.",
                    call. = FALSE
                )
            }
            matrices[[m]] <- matrices[[m]][f, , drop = FALSE]
        }
    }
    results <- lapply(names(references), function(reference) {
        tables <- lapply(names(matrices), function(modality) {
            expression <- matrices[[modality]]
            correlations <- .featureCorrelations(
                expression, references[[reference]],
                adjustment
            )
            data.frame(
                features = rownames(expression), correlation = correlations[1, ],
                correlation_raw = correlations[2, ],
                modality = modality,
                assay = if (modality == "metabolite") (smAltExp %||% "main") else stAltExp,
                mz = if (modality == "metabolite") masses[match(rownames(expression), rownames(metabolites))] else NA_real_
            )
        })
        result <- do.call(rbind, tables)
        result <- result[order(-abs(result$correlation), na.last = TRUE), ]
        result$rank <- seq_len(nrow(result))
        if (length(references) > 1L) result$ident <- reference
        if (!is.null(nfeatures)) result <- utils::head(result, nfeatures)
        result
    })
    result <- do.call(rbind, results)
    rownames(result) <- NULL
    attr(result, "association") <- list(
        covariates = covariates,
        residual_df = if (is.null(adjustment)) ncol(data) - 1L else ncol(data) - adjustment$rank,
        observations = colnames(data), method = "Pearson correlation; optional linear residualization of both features"
    )
    result
}

# Read sparse or delayed assays in bounded blocks instead of extracting each
# row repeatedly. QR residualization accepts multiple responses, so the model
# and reference residual need not be recomputed for every target feature.
.featureCorrelations <- function(expression, target, adjustment = NULL) {
    result <- matrix(NA_real_, nrow = 2L, ncol = nrow(expression))
    if (length(target) < 3L || any(!is.finite(target)) ||
        stats::sd(target) == 0 || !nrow(expression)) {
        return(result)
    }
    target_ss <- sum((target - mean(target))^2)
    residual_target <- if (!is.null(adjustment)) qr.resid(adjustment, target)
    usable_target <- is.null(adjustment) ||
        sum(residual_target^2) >= 1e-12 * target_ss
    # At most one million values per block, except when a single feature is
    # larger. Never densify the complete expression matrix.
    block_size <- max(1L, min(256L, floor(1e6 / length(target))))
    for (start in seq.int(1L, nrow(expression), by = block_size)) {
        rows <- seq.int(start, min(nrow(expression), start + block_size - 1L))
        values <- t(as.matrix(expression[rows, , drop = FALSE]))
        finite <- colSums(!is.finite(values)) == 0L
        values <- values[, finite, drop = FALSE]
        rows <- rows[finite]
        if (!length(rows)) next
        centered <- sweep(values, 2L, colMeans(values))
        total_ss <- colSums(centered^2)
        varying <- total_ss > 0
        values <- values[, varying, drop = FALSE]
        total_ss <- total_ss[varying]
        rows <- rows[varying]
        if (!length(rows)) next
        raw <- as.numeric(stats::cor(values, target))
        result[2L, rows] <- raw
        if (is.null(adjustment)) {
            result[1L, rows] <- raw
        } else if (usable_target) {
            residuals <- qr.resid(adjustment, values)
            retained <- colSums(residuals^2) >= 1e-12 * total_ss
            if (any(retained)) {
                result[1L, rows[retained]] <- as.numeric(
                    stats::cor(
                        residuals[, retained, drop = FALSE],
                        residual_target
                    )
                )
            }
        }
    }
    result
}

.validateFeatureCount <- function(value, argument, allowNull = FALSE) {
    if (is.null(value) && allowNull) {
        return(invisible(NULL))
    }
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
        value < 1 || value > .Machine$integer.max || value != floor(value)) {
        stop(argument, " must be a positive integer.", call. = FALSE)
    }
    invisible(NULL)
}

.sparseKnnSpatialWeights <- function(coordinates, k = 10L) {
    n <- nrow(coordinates)
    k_use <- min(as.integer(k), n - 1L)
    k_query <- min(n - 1L, k_use + 12L)
    knn <- FNN::get.knn(coordinates, k = k_query)
    if (any(knn$nn.dist[, 1L] == 0)) {
        stop(
            "Pixels within a sample must have distinct coordinates.",
            call. = FALSE
        )
    }
    d_k <- knn$nn.dist[, k_use]
    include_mask <- knn$nn.dist <= d_k * (1 + 1e-12)
    k_max <- max(k_use, which(base::colSums(include_mask) > 0L))
    include_sub <- include_mask[, seq_len(k_max), drop = FALSE]
    idx_sub <- knn$nn.index[, seq_len(k_max), drop = FALSE]
    dist_sub <- knn$nn.dist[, seq_len(k_max), drop = FALSE]

    nn_index <- matrix(0L, nrow = n, ncol = k_max)
    nn_index[include_sub] <- as.integer(idx_sub[include_sub])

    w_raw <- matrix(0, nrow = n, ncol = k_max)
    w_raw[include_sub] <- 1 / (dist_sub[include_sub]^2)
    row_sums <- base::rowSums(w_raw)
    row_sums[row_sums == 0] <- 1
    nn_weight <- w_raw / row_sums

    nz <- base::which(nn_index > 0L, arr.ind = TRUE)
    W <- Matrix::sparseMatrix(
        i = nz[, 1L],
        j = nn_index[nz],
        x = nn_weight[nz],
        dims = c(n, n)
    )
    list(weights = W, nn_index = nn_index, nn_weight = nn_weight, k = k_use)
}

.lookupKnnWeights <- function(nn_index, nn_weight, rows_p, cols_q) {
    out <- numeric(length(rows_p))
    if (!length(rows_p)) {
        return(out)
    }
    k_cols <- ncol(nn_index)
    for (cc in seq_len(k_cols)) {
        hit <- nn_index[rows_p, cc] == cols_q
        if (any(hit)) {
            out[hit] <- nn_weight[rows_p[hit], cc]
        }
    }
    out
}

.besagSchedule <- function(n_perm) {
    raw_steps <- c(25L, 55L, 170L)
    batches <- integer()
    rem <- as.integer(n_perm)
    for (st in raw_steps) {
        if (rem <= 0L) break
        take <- min(st, rem)
        batches <- c(batches, take)
        rem <- rem - take
    }
    if (rem > 0L) {
        batches <- c(batches, rem)
    }
    cum_m <- cumsum(batches)
    hard_cap <- as.integer(floor(0.08 * (n_perm + 1L))) + 1L
    stops <- vapply(seq_along(batches), function(idx) {
        if (idx == length(batches)) {
            return(as.integer(n_perm + 1L))
        }
        m_here <- cum_m[[idx]]
        h_stat <- as.integer(ceiling(
            0.05 * m_here + 3.8 * sqrt(0.05 * 0.95 * m_here) + 3
        ))
        max(8L, min(hard_cap, h_stat))
    }, integer(1))
    list(batches = batches, stops = stops)
}

.buildSparsePairs <- function(shifted_sp, sd_inv_sp) {
    m_sp <- nrow(shifted_sp)
    X_shift_sc <- shifted_sp * sd_inv_sp
    nz_rc <- base::which(shifted_sp > 0, arr.ind = TRUE)
    nz_rc <- nz_rc[order(nz_rc[, 1L]), , drop = FALSE]
    feat_id <- nz_rc[, 1L]
    pix_id <- nz_rc[, 2L]
    val_nz <- X_shift_sc[nz_rc]
    counts_f <- tabulate(feat_id, nbins = m_sp)
    n2 <- counts_f * counts_f
    starts <- cumsum(c(1L, counts_f[-length(counts_f)]))
    seq_0 <- sequence(n2, from = 0L)
    rep_c <- rep.int(counts_f, n2)
    rep_s <- rep.int(starts, n2)
    pair_f <- rep.int(seq_len(m_sp), n2)
    idx_a <- rep_s + (seq_0 %/% rep_c)
    idx_b <- rep_s + (seq_0 %% rep_c)
    keep_off <- idx_a != idx_b
    list(
        nz_f = feat_id,
        nz_pix = pix_id,
        nz_val = val_nz,
        pair_f = pair_f[keep_off],
        u_pix = pix_id[idx_a[keep_off]],
        v_pix = pix_id[idx_b[keep_off]],
        uv_wt = val_nz[idx_a[keep_off]] * val_nz[idx_b[keep_off]]
    )
}

.rowMinsBase <- function(mat) {
    if (!nrow(mat) || !ncol(mat)) return(numeric(nrow(mat)))
    mat[base::cbind(seq_len(nrow(mat)), max.col(-mat, ties.method = "first"))]
}

.moranExceedances <- function(ip_mat, obs_vec, ei, alternative) {
    # ip_mat has dimensions (m_features x b_n)
    if (identical(alternative, "greater")) {
        tol <- 1e-12 * pmax(1, abs(obs_vec))
        base::rowSums(ip_mat >= (obs_vec - tol))
    } else {
        target_dev <- abs(obs_vec - ei)
        tol <- 1e-12 * pmax(1, target_dev)
        base::rowSums(abs(ip_mat - ei) >= (target_dev - tol))
    }
}

.moranAnalyticP <- function(obs, ei, sdi, alternative) {
    pv <- rep(NA_real_, length(obs))
    ok_sd <- is.finite(sdi)
    if (any(ok_sd)) {
        if (identical(alternative, "greater")) {
            pv[ok_sd] <- stats::pnorm(
                obs[ok_sd],
                mean = ei,
                sd = sdi[ok_sd],
                lower.tail = FALSE
            )
        } else {
            pv[ok_sd] <- 2 * stats::pnorm(
                -abs(obs[ok_sd] - ei),
                mean = 0,
                sd = sdi[ok_sd]
            )
        }
    }
    pv
}

.moranPermuteSparseBatch <- function(
    active_sp, sp_all, sp_info, alpha, const_term,
    perms, nn_index, nn_weight, rw_cw, scale_i, obs, ei, alternative
) {
    b_n <- ncol(perms)
    m_sp <- length(active_sp)
    # Note: the inverse of a uniform random permutation of 1..n is itself a
    # uniform random permutation of 1..n, so indexing `perms` directly avoids
    # allocating and scattering an n x b_n inverse matrix at large n.
    act_map <- match(sp_info$pair_f, active_sp, nomatch = 0L)
    in_act <- act_map > 0L
    f_act <- act_map[in_act]
    u_act <- sp_info$u_pix[in_act]
    v_act <- sp_info$v_pix[in_act]
    w_act <- sp_info$uv_wt[in_act]
    n_pairs_act <- length(f_act)

    nz_map <- match(sp_info$nz_f, active_sp, nomatch = 0L)
    in_nz <- nz_map > 0L
    fnz_act <- nz_map[in_nz]
    pnz_act <- sp_info$nz_pix[in_nz]
    vnz_act <- sp_info$nz_val[in_nz]
    n_nz_act <- length(fnz_act)

    sub_step <- max(1L, min(b_n, floor(8e5 / max(1L, n_pairs_act))))
    global_sp <- sp_all[active_sp]
    ex_sp <- integer(m_sp)
    b_off <- 0L
    while (b_off < b_n) {
        sb <- min(sub_step, b_n - b_off)
        p_sub <- perms[, seq.int(b_off + 1L, b_off + sb), drop = FALSE]
        u_mapped <- c(p_sub[u_act, , drop = FALSE])
        v_mapped <- c(p_sub[v_act, , drop = FALSE])
        w_vals <- .lookupKnnWeights(nn_index, nn_weight, u_mapped, v_mapped)
        W_looked <- matrix(w_vals, nrow = n_pairs_act, ncol = sb) * w_act
        quad_sub <- rowsum.default(W_looked, f_act, reorder = FALSE)

        p_mapped <- c(p_sub[pnz_act, , drop = FALSE])
        L_looked <- matrix(rw_cw[p_mapped], nrow = n_nz_act, ncol = sb) * vnz_act
        lin_sub <- rowsum.default(L_looked, fnz_act, reorder = FALSE)

        ip_sub <- scale_i * (
            quad_sub - alpha[active_sp] * lin_sub + const_term[active_sp]
        )
        ex_sp <- ex_sp + .moranExceedances(ip_sub, obs[global_sp], ei, alternative)
        b_off <- b_off + sb
    }
    ex_sp
}

.moranPermuteDenseBatch <- function(
    active_dn, U, Wt, perms, scale_i, obs, ei, alternative
) {
    n <- nrow(perms)
    b_n <- ncol(perms)
    m_dn <- length(active_dn)
    # Bound temporary matrices to ~48 MB (6e6 doubles) so parallel workers stay
    # well within cgroup / SLURM memory limits even at n = 40k-100k pixels.
    f_step <- min(m_dn, 16L)
    ex_dn <- integer(m_dn)
    f_off <- 0L
    while (f_off < m_dn) {
        fb <- min(f_step, m_dn - f_off)
        sub_idx <- seq.int(f_off + 1L, f_off + fb)
        feat_here <- active_dn[sub_idx]
        U_sub <- U[, feat_here, drop = FALSE]
        p_step <- max(1L, min(b_n, floor(max(32L, floor(6e6 / n)) / fb)))
        ex_here <- integer(fb)
        b_done <- 0L
        while (b_done < b_n) {
            sb <- min(p_step, b_n - b_done)
            p_sub <- perms[, seq.int(b_done + 1L, b_done + sb), drop = FALSE]
            U_big <- if (sb == 1L && fb == 1L) {
                matrix(U_sub[p_sub[, 1L], 1L], nrow = n, ncol = 1L)
            } else if (sb == 1L) {
                U_sub[p_sub[, 1L], , drop = FALSE]
            } else {
                matrix(U_sub[c(p_sub), , drop = FALSE], nrow = n, ncol = sb * fb)
            }
            WU_big <- base::as.matrix(Matrix::crossprod(Wt, U_big))
            quad_dn <- base::colSums(U_big * WU_big)
            ip_dn <- base::t.default(scale_i * matrix(quad_dn, nrow = sb, ncol = fb))
            ex_here <- ex_here + .moranExceedances(
                ip_dn, obs[feat_here], ei, alternative
            )
            b_done <- b_done + sb
        }
        ex_dn[sub_idx] <- ex_here
        f_off <- f_off + fb
    }
    ex_dn
}

.moranBlockWorker <- function(item, precomp) {
    mat_sub <- item$mat
    m_block <- nrow(mat_sub)
    observed <- rep(NA_real_, m_block)
    p_value <- rep(NA_real_, m_block)
    if (!m_block) {
        return(rbind(observed = observed, p.value = p_value))
    }

    n <- precomp$n
    Wt <- precomp$Wt
    ei <- precomp$ei
    scale_i <- precomp$scale_i
    A <- precomp$A
    B <- precomp$B
    denom_var <- precomp$denom_var
    ei_sq <- precomp$ei_sq
    alternative <- precomp$alternative

    rows <- seq_len(m_block)
    finite <- base::rowSums(!is.finite(mat_sub)) == 0L
    if (!any(finite)) {
        return(rbind(observed = observed, p.value = p_value))
    }
    mat_sub <- mat_sub[finite, , drop = FALSE]
    rows <- rows[finite]
    r_min <- .rowMinsBase(mat_sub)
    shifted_r <- mat_sub - r_min
    n_pos <- base::rowSums(shifted_r > 0)
    detected <- n_pos >= precomp$eff_min_detected
    if (!any(detected)) {
        return(rbind(observed = observed, p.value = p_value))
    }
    shifted_r <- shifted_r[detected, , drop = FALSE]
    rows <- rows[detected]
    n_pos <- n_pos[detected]

    mu_shift <- base::rowMeans(shifted_r)
    centered_r <- shifted_r - mu_shift
    v <- base::rowSums(centered_r * centered_r)
    varying <- is.finite(v) & v > 0
    if (!any(varying)) {
        return(rbind(observed = observed, p.value = p_value))
    }
    shifted_r <- shifted_r[varying, , drop = FALSE]
    centered_r <- centered_r[varying, , drop = FALSE]
    mu_shift <- mu_shift[varying]
    v <- v[varying]
    rows <- rows[varying]
    n_pos <- n_pos[varying]

    sd_inv <- 1 / sqrt(v)
    U <- base::t.default(centered_r * sd_inv)
    WU <- base::as.matrix(Matrix::crossprod(Wt, U))
    obs <- scale_i * base::colSums(U * WU)
    kurt <- n * base::colSums(U^4)
    var_i <- (A - kurt * B) / denom_var - ei_sq
    sdi <- ifelse(is.finite(var_i) & var_i > 0, sqrt(var_i), NA_real_)
    pv_analytic <- .moranAnalyticP(obs, ei, sdi, alternative)

    if (identical(precomp$pValueMethod, "analytic")) {
        observed[rows] <- obs
        p_value[rows] <- pv_analytic
        return(rbind(observed = observed, p.value = p_value))
    }

    n_perm <- precomp$n_perm
    schedule <- precomp$schedule
    m_valid <- length(rows)
    pv_block <- rep(NA_real_, m_valid)
    # Pre-screen low-kurtosis non-sparse features clearly in the null bulk
    # (p > 0.10, P(Bin(999, 0.10) <= 49) = 5.4e-9) or extreme upper tail
    # (p < 1e-4 / (n_perm + 1), zero expected exceedances).
    # Sparse or high-kurtosis features are ALWAYS evaluated by exact permutation.
    well_behaved <- (n >= 100L) & (n_pos >= 50L) & is.finite(kurt) &
        (kurt <= 12) & is.finite(pv_analytic)
    screened_bulk <- well_behaved & (pv_analytic > 0.10)
    screened_floor <- well_behaved & (n >= 200L) & (kurt <= 10) &
        (pv_analytic < (1e-4 / (n_perm + 1)))
    if (any(screened_bulk)) {
        pv_block[screened_bulk] <- pv_analytic[screened_bulk]
    }
    if (any(screened_floor)) {
        pv_block[screened_floor] <- 1 / (n_perm + 1)
    }

    perm_targets <- base::which(!(screened_bulk | screened_floor))
    if (length(perm_targets)) {
        n_pos_p <- n_pos[perm_targets]
        use_pairs <- precomp$has_knn & (n_pos_p >= 2L) & (n_pos_p <= 24L)
        sp_all <- perm_targets[use_pairs]
        dn_all <- perm_targets[!use_pairs]
        sp_info <- alpha <- const_term <- NULL
        if (length(sp_all)) {
            sp_info <- .buildSparsePairs(
                shifted_r[sp_all, , drop = FALSE],
                sd_inv[sp_all]
            )
            alpha <- mu_shift[sp_all] * sd_inv[sp_all]
            const_term <- (alpha^2) * precomp$S0
        }

        exceed <- integer(m_valid)
        done <- integer(m_valid)
        withr::with_seed(
            item$seed,
            {
                active_sp <- seq_along(sp_all)
                active_dn <- dn_all
                for (step_idx in seq_along(schedule$batches)) {
                    if (!length(active_sp) && !length(active_dn)) break
                    b_n <- schedule$batches[[step_idx]]
                    stop_here <- schedule$stops[[step_idx]]
                    perms <- replicate(b_n, sample.int(n))
                    if (!is.matrix(perms)) {
                        perms <- matrix(perms, nrow = n, ncol = b_n)
                    }

                    if (length(active_sp)) {
                        global_sp <- sp_all[active_sp]
                        ex_sp <- .moranPermuteSparseBatch(
                            active_sp, sp_all, sp_info, alpha, const_term,
                            perms, precomp$nn_index, precomp$nn_weight,
                            precomp$rw_cw, scale_i, obs, ei, alternative
                        )
                        exceed[global_sp] <- exceed[global_sp] + ex_sp
                        done[global_sp] <- done[global_sp] + b_n
                        active_sp <- active_sp[exceed[global_sp] < stop_here]
                    }

                    if (length(active_dn)) {
                        ex_dn <- .moranPermuteDenseBatch(
                            active_dn, U, Wt, perms, scale_i,
                            obs, ei, alternative
                        )
                        exceed[active_dn] <- exceed[active_dn] + ex_dn
                        done[active_dn] <- done[active_dn] + b_n
                        active_dn <- active_dn[exceed[active_dn] < stop_here]
                    }
                }
            },
            .rng_kind = "Mersenne-Twister",
            .rng_normal_kind = "Inversion",
            .rng_sample_kind = "Rejection"
        )
        pv_block[perm_targets] <- (exceed[perm_targets] + 1) / (done[perm_targets] + 1)
    }

    observed[rows] <- obs
    p_value[rows] <- pv_block
    rbind(observed = observed, p.value = p_value)
}

.sparseMoranI <- function(
    expression,
    retained,
    W,
    alternative = c("greater", "two.sided"),
    pValueMethod = c("permutation", "analytic"),
    nPermutations = 999L,
    minDetected = 5L,
    seed = 1L,
    nn_index = NULL,
    nn_weight = NULL,
    BPPARAM = BiocParallel::SerialParam()
) {
    alternative <- match.arg(alternative)
    pValueMethod <- match.arg(pValueMethod)
    n <- ncol(W)
    eff_min_detected <- if (n < 2L * minDetected) {
        min(as.integer(minDetected), max(2L, as.integer(floor(n / 2))))
    } else {
        as.integer(minDetected)
    }
    n_features <- nrow(expression)
    if (!n_features) {
        return(rbind(observed = numeric(0), p.value = numeric(0)))
    }

    S0 <- sum(W)
    ei <- -1 / (n - 1)
    scale_i <- n / S0
    Wt <- Matrix::t(W)
    W_sym <- W + Wt
    S1 <- 0.5 * sum(W_sym * W_sym)
    rw_cw <- Matrix::rowSums(W) + Matrix::colSums(W)
    S2 <- sum(rw_cw^2)
    S0_sq <- S0^2
    denom_var <- (n - 1) * (n - 2) * (n - 3) * S0_sq
    A <- n * ((n^2 - 3 * n + 3) * S1 - n * S2 + 3 * S0_sq)
    B <- n * (n - 1) * S1 - 2 * n * S2 + 6 * S0_sq
    ei_sq <- 1 / ((n - 1)^2)
    rm(W_sym)

    n_perm <- as.integer(nPermutations)
    precomp <- list(
        n = n,
        eff_min_detected = eff_min_detected,
        S0 = S0,
        ei = ei,
        scale_i = scale_i,
        Wt = Wt,
        rw_cw = rw_cw,
        denom_var = denom_var,
        A = A,
        B = B,
        ei_sq = ei_sq,
        alternative = alternative,
        pValueMethod = pValueMethod,
        n_perm = n_perm,
        schedule = if (identical(pValueMethod, "permutation")) .besagSchedule(n_perm) else NULL,
        has_knn = !is.null(nn_index) && !is.null(nn_weight),
        nn_index = nn_index,
        nn_weight = nn_weight
    )

    # Fixed 64-feature block partition independent of bpnworkers(BPPARAM):
    # guarantees identical observed statistics and Monte Carlo p-values across
    # SerialParam and multi-worker MulticoreParam/SnowParam, while sending
    # compact plain numeric matrices (<= 64 x n) to workers.
    fixed_block_size <- 64L
    blocks <- split(
        seq_len(n_features),
        ceiling(seq_len(n_features) / fixed_block_size)
    )
    seed_int <- as.integer(seed)
    work_items <- lapply(seq_along(blocks), function(b) {
        rows_b <- blocks[[b]]
        list(
            mat = base::as.matrix(expression[rows_b, retained, drop = FALSE]),
            seed = as.integer(
                (as.double(seed_int) + (b - 1L)) %% .Machine$integer.max
            )
        )
    })

    n_workers <- BiocParallel::bpnworkers(BPPARAM)
    block_results <- if (n_workers > 1L && length(work_items) > 1L) {
        withr::with_seed(
            seed_int,
            BiocParallel::bplapply(
                work_items,
                .moranBlockWorker,
                precomp = precomp,
                BPPARAM = BPPARAM
            )
        )
    } else {
        lapply(work_items, .moranBlockWorker, precomp = precomp)
    }
    do.call(base::cbind, block_results)
}

#' Find spatially variable metabolites using Moran's I
#'
#' Screens measured features within a single tissue section for global spatial
#' autocorrelation using Moran's *I* with row-standardized sparse
#' k-nearest-neighbour inverse squared Euclidean distance weights and Monte
#' Carlo spatial permutation or normal-approximation p-values. Samples and
#' experiments (`"main"` vs `altExp`) are stored separately so sequential runs
#' never overwrite earlier results; constant or ultra-sparse features return
#' `NA`.
#'
#' @details
#' **Statistic and null hypothesis:** For each finite feature in the selected
#' `sampleId` with at least `minDetected` non-minimum observations, builds a
#' sparse row-standardized inverse squared Euclidean distance weight matrix over
#' the `k` nearest spatial neighbours of each pixel (`k` is clamped to `n - 1`
#' when a sample has `<= k` pixels) via `FNN::get.knn()` and
#' `Matrix::sparseMatrix()`, and computes global Moran's *I*
#' (`MoransI_observed`) in `O(n * k)` memory and time. By default
#' (`alternative = "greater"`, `pValueMethod = "permutation"`), tests the
#' one-sided null hypothesis of complete spatial randomness against positive
#' spatial autocorrelation (`I > E[I]`) via Monte Carlo spatial coordinate
#' permutations (`nPermutations = 999L`, with Besag-Clifford sequential stopping
#' for clearly non-significant features while evaluating all `nPermutations` for
#' tail candidates), avoiding normal-approximation anti-conservatism on sparse
#' MSI peaks. Setting `pValueMethod = "analytic"` uses the Cliff-Ord
#' randomization variance normal approximation (`lower.tail = FALSE`, avoiding
#' `1 - p` underflow).
#'
#' **Per-sample and per-experiment storage:** Each run stores a `DataFrame` of
#' per-feature results in `S4Vectors::metadata(target)$moransi_by_sample[[sampleId]]`
#' on the selected experiment (`object` for the primary experiment, or
#' `SingleCellExperiment::altExp(object, altExp)` for an alternative experiment)
#' so sequential analyses across tissue sections or `altExp` modalities never
#' overwrite earlier results. The latest run's columns are also written to
#' `rowData()` of the selected experiment, and `metadata(target)$moransi`
#' records run settings and all analysed `samples`. Retrieve any sample's and
#' modality's top features with
#' `getSpatiallyVariableMetabolites(object, altExp = ..., sampleId = ...)`.
#'
#' **Multiple testing and Monte Carlo p-value floor:** Benjamini-Hochberg
#' adjustment (`MoransI_p.adjust`) is applied across all `m` tested features in
#' the selected experiment and `sampleId`. Under `pValueMethod = "permutation"`,
#' exact Monte Carlo p-values `(exceed + 1) / (done + 1)` have a discrete floor
#' of `1 / (nPermutations + 1)` (`0.001` at `nPermutations = 999L`). Across `m`
#' tested features, Benjamini-Hochberg `MoransI_p.adjust` can reach target FDR
#' `q` only when at least `ceiling(m / ((nPermutations + 1) * q))` features
#' attain that floor (for example, at least 40 of 2,000 tested features for
#' `BH <= 0.05` at `nPermutations = 999L`). Increase `nPermutations` (for
#' example `9999L`) or set `pValueMethod = "analytic"` when finer tail
#' resolution is required on small candidate sets. Features are ranked by
#' ascending `MoransI_p.value` and then descending `MoransI_observed` (for
#' `alternative = "greater"`) or descending `abs(MoransI_observed)` (for
#' `alternative = "two.sided"`).
#'
#' **Runtime scaling:** Spatial neighbour search and sparse weight construction
#' scale as `O(n log n + n * k)` in `O(n * k)` memory (never allocating a dense
#' `n x n` matrix). Under `pValueMethod = "permutation"`, ultra-sparse features
#' (`<= 24` non-minimum pixels) evaluate permutations via `O(m_+^2 * k)` sparse kNN index
#' lookups, low-kurtosis bulk null (`p > 0.10`) or extreme upper-tail features
#' are screened analytically using exact Cliff-Ord randomization moments, and
#' remaining candidate features use graduated Besag-Clifford sequential stopping across
#' L3-cache-bounded blocks; pass a multi-worker `BPPARAM` (for example
#' `BiocParallel::MulticoreParam(4)`) to parallelize across feature blocks on
#' large `40k`-`100k` pixel sections.
#'
#' **Assumptions and caveats:** Defaults to `"logcounts"` to reduce sensitivity
#' to heavy right-skew and extreme single-pixel intensity hotspots. Requires at
#' least four pixels with distinct finite 2D coordinates in one tissue sample.
#' Features with fewer than `minDetected` non-minimum values (clamped to
#' `min(minDetected, max(2L, floor(n / 2)))` only when `n < 2 * minDetected`)
#' receive `NA` statistics and p-values. When `maxSpots` subsamples a large
#' section, effective spatial density changes and the sampled pixel IDs are
#' recorded in `metadata(target)$moransi$pixels`. Results are exploratory
#' single-section screens and do not establish biological-replicate
#' reproducibility across specimens.
#' @param object A SpatialExperiment or aligned MSImagingExperiment.
#' @param altExp Alternative experiment name, or `NULL` (default) / `"main"`
#'   for the primary experiment. See [experimentAccess].
#' @param assayName Assay containing expression values (default = `"logcounts"`).
#'   See [experimentAccess] for the experiment/matrix distinction.
#' @param nfeatures Maximum variable features selected.
#' @param maxSpots Optional maximum pixels to sample per section; `NULL`
#'   (default) uses all pixels with sparse kNN weights.
#' @param seed Random seed for pixel subsampling and spatial permutations;
#'   caller RNG state is restored.
#' @param verbose Show progress messages.
#' @param sampleId A `sample_id` in `colData`. Required for multiple samples.
#' @param k Positive integer number of spatial nearest neighbours for sparse
#'   inverse-squared-distance weights (default = `10L`, clamped to `n - 1`).
#' @param alternative Alternative hypothesis: `"greater"` (default, positive
#'   spatial autocorrelation `I > E[I]`) or `"two.sided"`.
#' @param pValueMethod Method for p-value calculation: `"permutation"` (default,
#'   Monte Carlo spatial coordinate permutation) or `"analytic"` (normal
#'   approximation under randomization variance).
#' @param nPermutations Positive integer maximum number of spatial coordinate
#'   permutations when `pValueMethod = "permutation"` (default = `999L`;
#'   minimum attainable permutation p-value is `1 / (nPermutations + 1)`).
#' @param minDetected Minimum number of non-minimum pixel observations required
#'   to test a feature (default = `5L`; clamped on tiny fixtures with fewer than
#'   `2 * minDetected` pixels).
#' @param BPPARAM BiocParallel execution parameters used to parallelize feature
#'   blocks when `BiocParallel::bpnworkers(BPPARAM) > 1L` (default =
#'   `BiocParallel::SerialParam()`).
#' @param ... Unused; retired argument names (such as `max_spots` or `assay`)
#'   raise an error with a migration hint (see [argumentNaming]).
#' @return A SpatialExperiment with per-sample Moran's *I* tables stored in
#'   `metadata(target)$moransi_by_sample[[sampleId]]` of the selected
#'   experiment, latest-run statistics in `rowData()` of the selected
#'   experiment, and run metadata in `metadata(target)$moransi`.
#' @export
#' @examples
#' x <- SpatialExperiment::SpatialExperiment(
#'     assays = list(logcounts = rbind(a = 1:6, b = c(1, 3, 5, 2, 4, 6))),
#'     rowData = S4Vectors::DataFrame(mz = c(100, 200)),
#'     spatialCoords = cbind(x = 1:6, y = 0),
#'     colData = S4Vectors::DataFrame(row.names = paste0("p", 1:6))
#' )
#' x <- findSpatiallyVariableMetabolites(x)
#' getSpatiallyVariableMetabolites(x)
findSpatiallyVariableMetabolites <- function(
    object, altExp = NULL, assayName = "logcounts", nfeatures = 2000,
    maxSpots = NULL, seed = 1, verbose = TRUE, sampleId = NULL, k = 10L,
    alternative = c("greater", "two.sided"),
    pValueMethod = c("permutation", "analytic"),
    nPermutations = 999L,
    minDetected = 5L,
    BPPARAM = BiocParallel::SerialParam(),
    ...
) {
    raw_arg_names <- names(as.list(sys.call())[-1L])
    if (!is.null(raw_arg_names) && "assay" %in% raw_arg_names) {
        stop(
            "Unused argument(s) in findSpatiallyVariableMetabolites(): assay. ",
            "Use `altExp` instead of `assay`.",
            call. = FALSE
        )
    }
    .checkDots(
        ...,
        fn = "findSpatiallyVariableMetabolites",
        formalNames = setdiff(names(formals(findSpatiallyVariableMetabolites)), "...")
    )
    if (!is.null(maxSpots) &&
        (!is.numeric(maxSpots) || length(maxSpots) != 1L ||
            !is.finite(maxSpots) || maxSpots < 2 || maxSpots != floor(maxSpots))) {
        stop("maxSpots must be NULL or one finite number >= 2.", call. = FALSE)
    }
    if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
        abs(seed) > .Machine$integer.max) {
        stop("seed must be one finite number.", call. = FALSE)
    }
    if (!methods::is(BPPARAM, "BiocParallelParam")) {
        stop("BPPARAM must be a BiocParallelParam object.", call. = FALSE)
    }
    .validateFeatureCount(nfeatures, "nfeatures")
    .validateFeatureCount(k, "k")
    alternative <- match.arg(alternative)
    pValueMethod <- match.arg(pValueMethod)
    .validateFeatureCount(nPermutations, "nPermutations")
    .validateFeatureCount(minDetected, "minDetected")
    object <- .nativeSpatialObject(object)
    expression <- .assayData(object, altExp, assayName)
    coordinates <- SpatialExperiment::spatialCoords(object)
    samples <- as.character(SummarizedExperiment::colData(object)$sample_id)
    if (is.null(sampleId)) {
        if (length(unique(samples)) > 1L) {
            stop(
                "Choose sampleId when analysing multiple tissue samples.",
                call. = FALSE
            )
        }
        sampleId <- unique(samples)
    }
    if (length(sampleId) != 1L || !sampleId %in% samples) {
        stop("sampleId must identify one sample in colData.", call. = FALSE)
    }
    retained <- which(samples == sampleId)
    if (!is.null(maxSpots) && length(retained) > maxSpots) {
        retained <- withr::with_seed(
            as.integer(seed),
            sort(sample(retained, maxSpots))
        )
    }
    if (length(retained) < 4L) {
        stop("Moran's I requires at least four selected pixels.", call. = FALSE)
    }
    coordinates <- coordinates[retained, , drop = FALSE]
    if (ncol(coordinates) < 2L || any(!is.finite(coordinates))) {
        stop(
            "Spatial coordinates must be finite and have at least two axes.",
            call. = FALSE
        )
    }
    spatial_weights <- .sparseKnnSpatialWeights(coordinates, k = k)
    verbose_message(
        paste0(
            "Computing Moran's I with sparse ", spatial_weights$k,
            "-NN inverse-square distance weights (", pValueMethod, ")."
        ),
        verbose = verbose
    )
    statistics <- .sparseMoranI(
        expression,
        retained,
        spatial_weights$weights,
        alternative = alternative,
        pValueMethod = pValueMethod,
        nPermutations = nPermutations,
        minDetected = minDetected,
        seed = as.integer(seed),
        nn_index = spatial_weights$nn_index,
        nn_weight = spatial_weights$nn_weight,
        BPPARAM = BPPARAM
    )
    valid <- which(is.finite(statistics["observed", ]) &
        is.finite(statistics["p.value", ]))
    tie_stat <- if (identical(alternative, "greater")) {
        -statistics["observed", valid]
    } else {
        -abs(statistics["observed", valid])
    }
    ordered <- valid[order(
        statistics["p.value", valid],
        tie_stat
    )]
    ranks <- rep(NA_integer_, nrow(expression))
    ranks[ordered] <- seq_along(ordered)
    p_adj <- stats::p.adjust(unname(statistics["p.value", ]), "BH")
    is_var <- !is.na(ranks) & ranks <= nfeatures

    object <- .updateRowData(
        object,
        list(
            MoransI_observed = unname(statistics["observed", ]),
            MoransI_p.value = unname(statistics["p.value", ]),
            MoransI_p.adjust = p_adj,
            moransi.spatially.variable.rank = ranks,
            moransi.spatially.variable = is_var
        ),
        assay = altExp
    )

    is_alt <- !is.null(altExp) &&
        inherits(object, "SingleCellExperiment") &&
        altExp %in% SingleCellExperiment::altExpNames(object)
    exp_key <- if (is_alt) altExp else "main"
    sample_table <- S4Vectors::DataFrame(
        MoransI_observed = unname(statistics["observed", ]),
        MoransI_p.value = unname(statistics["p.value", ]),
        MoransI_p.adjust = p_adj,
        moransi.spatially.variable.rank = ranks,
        moransi.spatially.variable = is_var,
        row.names = rownames(expression)
    )
    run_info <- list(
        backend = "sparse_knn_moran_i",
        weights = "row-standardized sparse kNN inverse squared Euclidean distance",
        k = spatial_weights$k,
        alternative = alternative,
        p_value_method = pValueMethod,
        n_permutations = if (identical(pValueMethod, "permutation")) as.integer(nPermutations) else NA_integer_,
        min_detected = as.integer(minDetected),
        sample_id = sampleId,
        altExp = exp_key,
        layer = assayName,
        pixels = colnames(object)[retained],
        seed = seed
    )
    S4Vectors::metadata(sample_table) <- run_info
    target_experiment <- .experimentForAssay(object, altExp)
    by_sample <- S4Vectors::metadata(target_experiment)$moransi_by_sample %||% list()
    by_sample[[sampleId]] <- sample_table
    S4Vectors::metadata(target_experiment)$moransi_by_sample <- by_sample
    run_info$samples <- names(by_sample)
    S4Vectors::metadata(target_experiment)$moransi <- run_info
    .replaceExperiment(object, target_experiment, altExp)
}

#' Get the top spatially variable metabolites
#' @param object A SpatialExperiment returned by
#'   [findSpatiallyVariableMetabolites()].
#' @param altExp Alternative experiment containing results, or `NULL` (default)
#'   / `"main"` for the primary experiment. See [experimentAccess].
#' @param n Maximum number of feature names.
#' @param sampleId Optional `sample_id` to retrieve from
#'   `metadata(target)$moransi_by_sample` of the selected experiment. When
#'   `NULL` (default), reads the latest-run columns in `rowData()` of `altExp`.
#' @param ... Unused; retired argument names raise an error with a migration
#'   hint (see [argumentNaming]).
#' @return Feature names in Moran's I rank order, excluding untested features.
#' @export
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' spe <- findSpatiallyVariableMetabolites(spe, nfeatures = 3, verbose = FALSE)
#' getSpatiallyVariableMetabolites(spe, n = 3)
getSpatiallyVariableMetabolites <- function(
    object, altExp = NULL, n = 10, sampleId = NULL, ...
) {
    .checkDots(
        ...,
        fn = "getSpatiallyVariableMetabolites",
        formalNames = setdiff(names(formals(getSpatiallyVariableMetabolites)), "...")
    )
    .validateFeatureCount(n, "n")
    if (!is.null(sampleId)) {
        if (!is.character(sampleId) || length(sampleId) != 1L ||
            is.na(sampleId) || !nzchar(sampleId)) {
            stop("sampleId must be NULL or one sample identifier.", call. = FALSE)
        }
        target_experiment <- .experimentForAssay(object, altExp)
        by_sample <- S4Vectors::metadata(target_experiment)$moransi_by_sample
        if (is.null(by_sample) || !sampleId %in% names(by_sample)) {
            available <- if (length(by_sample)) paste(names(by_sample), collapse = ", ") else "<none>"
            exp_label <- if (is.null(altExp)) "main" else altExp
            alt_arg <- if (!is.null(altExp)) sprintf("altExp = \"%s\", ", altExp) else ""
            stop(
                "No stored Moran's I results for sampleId `", sampleId,
                "` in experiment `", exp_label,
                "`. Analysed samples: ", available,
                ". Run findSpatiallyVariableMetabolites(object, ",
                alt_arg,
                "sampleId = \"", sampleId, "\") first.",
                call. = FALSE
            )
        }
        tbl <- by_sample[[sampleId]]
        ranks <- tbl$moransi.spatially.variable.rank
        tested <- which(!is.na(ranks))
        return(utils::head(rownames(tbl)[tested[order(ranks[tested])]], n))
    }
    metadata <- .featureMetadata(object, altExp)
    ranks <- metadata$moransi.spatially.variable.rank
    if (is.null(ranks)) {
        stop("Run findSpatiallyVariableMetabolites() first.", call. = FALSE)
    }
    tested <- which(!is.na(ranks))
    utils::head(rownames(metadata)[tested[order(ranks[tested])]], n)
}

list_to_pprcomp <- function(lst) {
    structure(
        lst[c("sdev", "rotation", "center", "scale", "x")],
        class = "prcomp"
    )
}

RowVar <- function(x) {
    if (ncol(x) < 2L) {
        return(rep(NA_real_, nrow(x)))
    }
    means <- rowMeans(x)
    pmax(0, (rowSums(x * x) - ncol(x) * means * means) / (ncol(x) - 1L))
}
