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
    covariates = NULL, features = NULL
) {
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

#' Find spatially variable metabolites using Moran's I
#'
#' Screens measured features within a single tissue section for global spatial
#' autocorrelation using `ape::Moran.I()` with row-standardized inverse squared
#' Euclidean distance weights. Samples are analysed separately and constant
#' features return `NA`.
#'
#' @details
#' **Statistic and null hypothesis:** For each finite, non-constant feature in
#' the selected `sampleId`, computes global Moran's *I* (`MoransI_observed`)
#' using inverse squared Euclidean distance weights (`w_ij = 1 / d_ij^2`, zero
#' diagonal, row-standardized internally by `ape::Moran.I()`). Tests the
#' two-sided null hypothesis of complete spatial randomness (zero linear
#' spatial autocorrelation) via `ape::Moran.I()`'s normal approximation
#' (`MoransI_p.value`).
#'
#' **Multiple testing:** Benjamini-Hochberg adjustment (`MoransI_p.adjust`) is
#' applied across all tested features in the selected experiment and
#' `sampleId`. Features are ranked by ascending `MoransI_p.value` and then
#' descending `abs(MoransI_observed)`.
#'
#' **Assumptions and caveats:** Defaults to `"logcounts"` because the normal
#' approximation in `ape::Moran.I()` is sensitive to heavy right-skew, extreme
#' intensity hotspots, and zero-inflation on untransformed counts. Requires at
#' least four pixels with distinct finite 2D coordinates in one tissue sample.
#' When `maxSpots` subsamples a large section (default `5000`), effective
#' spatial density changes and the sampled pixel IDs are recorded in
#' `metadata(object)$moransi$pixels`. Results are exploratory single-section
#' screens and do not establish biological-replicate reproducibility across
#' specimens.
#' @param object A SpatialExperiment or aligned MSImagingExperiment.
#' @param altExp Alternative experiment name, or `NULL` (default) / `"main"`
#'   for the primary experiment. See [experimentAccess].
#' @param assayName Assay containing expression values (default = `"logcounts"`).
#'   See [experimentAccess] for the experiment/matrix distinction.
#' @param nfeatures Maximum variable features selected.
#' @param maxSpots Maximum pixels for the dense distance matrix; NULL uses all.
#' @param seed Random seed for sampling; caller RNG state is restored.
#' @param verbose Show progress messages.
#' @param sampleId A sample_id in colData. Required for multiple samples.
#' @return A SpatialExperiment with statistics, BH-adjusted p-values, flags and
#'   ranks in rowData of the selected experiment. Settings and sampled pixel
#'   IDs are stored in metadata(object)$moransi.
#' @export
#' @examples
#' x <- SpatialExperiment::SpatialExperiment(
#'     assays = list(logcounts = rbind(a = 1:6, b = c(1, 3, 5, 2, 4, 6))),
#'     rowData = S4Vectors::DataFrame(mz = c(100, 200)),
#'     spatialCoords = cbind(x = 1:6, y = 0),
#'     colData = S4Vectors::DataFrame(row.names = paste0("p", 1:6))
#' )
#' if (requireNamespace("ape", quietly = TRUE)) {
#'     x <- findSpatiallyVariableMetabolites(x)
#'     getSpatiallyVariableMetabolites(x)
#' }
findSpatiallyVariableMetabolites <- function(
    object, altExp = NULL, assayName = "logcounts", nfeatures = 2000,
    maxSpots = 5000, seed = 1, verbose = TRUE, sampleId = NULL
) {
    if (!is.null(maxSpots) &&
        (!is.numeric(maxSpots) || length(maxSpots) != 1L ||
            !is.finite(maxSpots) || maxSpots < 2 || maxSpots != floor(maxSpots))) {
        stop("maxSpots must be NULL or one finite number >= 2.", call. = FALSE)
    }
    if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
        abs(seed) > .Machine$integer.max) {
        stop("seed must be one finite number.", call. = FALSE)
    }
    .validateFeatureCount(nfeatures, "nfeatures")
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
    distances <- as.matrix(stats::dist(coordinates))
    if (any(distances[upper.tri(distances)] == 0)) {
        stop(
            "Pixels within a sample must have distinct coordinates.",
            call. = FALSE
        )
    }
    weights <- 1 / distances^2
    diag(weights) <- 0
    verbose_message("Computing Moran's I with inverse-square distance weights.",
        verbose = verbose
    )
    statistics <- vapply(seq_len(nrow(expression)), function(index) {
        values <- as.numeric(expression[index, retained])
        if (any(!is.finite(values)) || stats::sd(values) == 0) {
            return(c(observed = NA_real_, p.value = NA_real_))
        }
        .requireSuggested("ape")
        result <- ape::Moran.I(values, weights)
        c(observed = result$observed, p.value = result$p.value)
    }, c(observed = 0, p.value = 0))
    valid <- which(is.finite(statistics["observed", ]) &
        is.finite(statistics["p.value", ]))
    ordered <- valid[order(
        statistics["p.value", valid],
        -abs(statistics["observed", valid])
    )]
    ranks <- rep(NA_integer_, nrow(expression))
    ranks[ordered] <- seq_along(ordered)
    object <- .updateRowData(
        object,
        list(
            MoransI_observed = unname(statistics["observed", ]),
            MoransI_p.value = unname(statistics["p.value", ]),
            MoransI_p.adjust = stats::p.adjust(unname(statistics["p.value", ]), "BH"),
            moransi.spatially.variable.rank = ranks,
            moransi.spatially.variable = !is.na(ranks) & ranks <= nfeatures
        ),
        assay = altExp
    )
    S4Vectors::metadata(object)$moransi <- list(
        backend = "ape::Moran.I", weights = "row-standardized inverse squared Euclidean distance",
        sample_id = sampleId, altExp = altExp %||% "main", layer = assayName,
        pixels = colnames(object)[retained], seed = seed
    )
    object
}

#' Get the top spatially variable metabolites
#' @param object A SpatialExperiment returned by
#'   findSpatiallyVariableMetabolites.
#' @param altExp Alternative experiment containing results, or `NULL` (default)
#'   / `"main"` for the primary experiment. See [experimentAccess].
#' @param n Maximum number of feature names.
#' @return Feature names in Moran's I rank order, excluding untested features.
#' @export
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' if (requireNamespace("ape", quietly = TRUE)) {
#'     spe <- findSpatiallyVariableMetabolites(spe, nfeatures = 3, verbose = FALSE)
#'     getSpatiallyVariableMetabolites(spe, n = 3)
#' }
getSpatiallyVariableMetabolites <- function(object, altExp = NULL, n = 10) {
    .validateFeatureCount(n, "n")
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
