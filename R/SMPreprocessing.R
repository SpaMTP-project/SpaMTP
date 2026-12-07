#' Normalize spatial metabolomics intensity data
#'
#' SingleCellExperiment methods store the result in the standard `normcounts` or
#' `logcounts` assays. Cardinal input delegates TIC normalization to Cardinal
#' and remains file-backed. Convert Seurat inputs explicitly before analysis.
#' Cardinal normalization follows Cardinal's deferred-processing model;
#' queued steps are executed by Cardinal::process(), binSpaMTP(), or conversion
#' of an aligned experiment to SpatialExperiment.
#'
#' @param data A SingleCellExperiment (including SpatialExperiment), Cardinal
#'   MSImagingArrays/MSImagingExperiment.
#' @param normalizationType `"TIC"` (default) or `"RC"` divides each pixel's
#'   intensities by its total and multiplies by `scaleFactor`, storing
#'   `normcounts`. `"LogNormalize"` additionally applies `log2(1 + x)`
#'   and stores `logcounts`. Cardinal input supports only `"TIC"`.
#' @param scaleFactor Positive target total before log transformation. When
#'   NULL, native TIC uses the number of features and RC/LogNormalize use
#'   10000. Set to 1e6 explicitly for counts/intensities per million. Zero-total
#'   pixels remain zero. Cardinal requires NULL and uses its own TIC scaling.
#' @param altExp Alternative experiment name, or `NULL` (default) / `"main"`
#'   for the primary experiment. See [experimentAccess].
#' @param assayName Expression assay name within the selected experiment.
#'   See [experimentAccess] for the experiment/matrix distinction.
#' @param verbose Boolean indicating whether to show the message. If TRUE the
#'   message will be shown, else the message will be suppressed (default = TRUE).
#' @param libSizes Optional pixel totals used instead of the column sums of
#'   `assayName`: one non-negative number per pixel, or the name of a numeric
#'   `colData()` column. Use this when the assay holds a feature subset but the
#'   full-spectrum total ion current (TIC) was recorded, so that subsetting does
#'   not change the normalization denominator.
#' @param ... Reserved for method dispatch; unused or misspelt arguments raise
#'   an error with a rename hint (see [argumentNaming]).
#'
#' @details Sparse input stays sparse while at most half of the normalized
#'   values are nonzero; otherwise the result is stored as an ordinary
#'   `matrix`, which needs less memory than a dense-valued `dgCMatrix`.
#'   `DelayedArray` input (for example an `HDF5Array`) returns a delayed
#'   result, so file-backed intensities are not loaded into memory.
#'
#' @return An object of the same container family with normalized values.
#' @seealso [scaleSMData()], [tmmNormalize()], [binSpaMTP()], [experimentAccess]
#' @export
#'
#' @examples
#' spe <- SpatialExperiment::SpatialExperiment(
#'     assays = list(counts = matrix(c(1, 0, 3, 2, 2, 0),
#'         nrow = 2,
#'         dimnames = list(c("mz-100", "mz-200"), paste0("p", 1:3))
#'     )),
#'     spatialCoords = cbind(x = 1:3, y = 1)
#' )
#' spe <- normalizeSMData(spe, "LogNormalize", verbose = FALSE)
#' SummarizedExperiment::assay(spe, "logcounts")
#'
#' ## Normalize a feature subset by recorded full-spectrum totals
#' spe$tic <- c(10, 20, 5)
#' spe <- normalizeSMData(spe, "RC", libSizes = "tic", verbose = FALSE)
#' SummarizedExperiment::assay(spe, "normcounts")
methods::setGeneric(
    "normalizeSMData",
    function(
        data,
        normalizationType = "TIC",
        scaleFactor = NULL,
        altExp = NULL,
        assayName = "counts",
        verbose = TRUE,
        libSizes = NULL,
        ...
    ) {
        standardGeneric("normalizeSMData")
    }
)

.normalizationType <- function(normalizationType) {
    match.arg(normalizationType, c("TIC", "LogNormalize", "RC"))
}

.normalizationTotals <- function(data, counts, libSizes) {
    if (is.null(libSizes)) {
        return(as.numeric(.columnTotals(counts)))
    }
    if (is.character(libSizes)) {
        if (length(libSizes) != 1L || !libSizes %in% names(SummarizedExperiment::colData(data))) {
            stop("libSizes must name one colData() column.", call. = FALSE)
        }
        libSizes <- SummarizedExperiment::colData(data)[[libSizes]]
    }
    if (!is.numeric(libSizes) || length(libSizes) != ncol(counts) ||
        any(!is.finite(libSizes)) || any(libSizes < 0)) {
        stop(
            "libSizes must hold one finite, non-negative total per pixel.",
            call. = FALSE
        )
    }
    as.numeric(libSizes)
}

#' @rdname normalizeSMData
#' @export
methods::setMethod(
    "normalizeSMData",
    "SummarizedExperiment",
    function(
        data,
        normalizationType = "TIC",
        scaleFactor = NULL,
        altExp = NULL,
        assayName = "counts",
        verbose = TRUE,
        libSizes = NULL,
        ...
    ) {
        .checkDots(
            ...,
            fn = "normalizeSMData",
            formalNames = setdiff(names(formals(normalizeSMData)), "...")
        )
        normalizationType <- .normalizationType(normalizationType)
        counts <- .assayData(data, assay = altExp, layer = assayName)
        if (!nrow(counts) || !ncol(counts) || anyNA(counts) ||
            any(is.infinite(counts)) || any(counts < 0)) {
            stop("Normalization requires non-empty, finite, non-negative intensities.",
                call. = FALSE
            )
        }
        librarySizes <- .normalizationTotals(data, counts, libSizes)
        if (is.null(scaleFactor)) {
            scaleFactor <- if (identical(normalizationType, "TIC")) {
                nrow(counts)
            } else {
                10000
            }
        }
        if (!is.numeric(scaleFactor) || length(scaleFactor) != 1L ||
            !is.finite(scaleFactor) || scaleFactor <= 0) {
            stop(
                "scaleFactor must be one positive finite number.",
                call. = FALSE
            )
        }
        experiment <- .experimentForAssay(data, altExp)
        sizeFactors <- librarySizes / scaleFactor
        sizeFactors[!is.finite(sizeFactors) | sizeFactors <= 0] <- 1
        transform <- if (identical(normalizationType, "LogNormalize")) {
            "log"
        } else {
            "none"
        }
        normalized <- .divideColumns(counts, sizeFactors)
        if (identical(transform, "log")) {
            normalized <- log1p(normalized) / log(2)
        }
        normalized <- .compactAssay(normalized)
        outputName <- if (identical(transform, "log")) "logcounts" else "normcounts"
        SummarizedExperiment::assay(
            experiment,
            outputName,
            withDimnames = FALSE
        ) <- normalized
        if (methods::is(experiment, "SingleCellExperiment")) {
            SingleCellExperiment::sizeFactors(experiment) <- sizeFactors
        }
        S4Vectors::metadata(experiment)$spamtp_normalization <- list(
            method = normalizationType,
            log_base = if (identical(transform, "log")) 2 else NA_real_,
            source_assay = assayName,
            output_assay = outputName,
            scale_factor = scaleFactor,
            library_sizes = if (is.null(libSizes)) "column sums" else if (is.character(libSizes)) libSizes else "supplied"
        )
        verbose_message(
            paste0(
                "Stored ",
                normalizationType,
                " values in assay `",
                outputName,
                "`."
            ),
            verbose = verbose
        )
        .replaceExperiment(data, experiment, altExp)
    }
)

#' @rdname normalizeSMData
#' @export
methods::setMethod(
    "normalizeSMData",
    "MSImagingExperiment",
    function(
        data,
        normalizationType = "TIC",
        scaleFactor = NULL,
        altExp = NULL,
        assayName = "counts",
        verbose = TRUE,
        libSizes = NULL,
        ...
    ) {
        .checkDots(
            ...,
            fn = "normalizeSMData",
            formalNames = setdiff(names(formals(normalizeSMData)), "...")
        )
        if (!is.null(altExp) && !identical(altExp, "main")) {
            stop("Cardinal objects do not contain alternative experiments.", call. = FALSE)
        }
        .normalizeCardinal(
            data,
            normalizationType,
            scaleFactor,
            verbose,
            libSizes
        )
    }
)

.normalizeCardinal <- function(
    data, normalizationType, scaleFactor, verbose,
    libSizes = NULL
) {
    normalizationType <- .normalizationType(normalizationType)
    if (!identical(normalizationType, "TIC") || !is.null(scaleFactor) ||
        !is.null(libSizes)) {
        stop(
            "Cardinal input supports TIC with Cardinal's default scaling only. ",
            "For RC, LogNormalize, a custom scaleFactor or libSizes, bin the Cardinal ",
            "object and convert it to SpatialExperiment first.",
            call. = FALSE
        )
    }
    Cardinal::normalize(data, method = "tic", verbose = verbose)
}

#' @rdname normalizeSMData
#' @export
methods::setMethod(
    "normalizeSMData", "MSImagingArrays",
    function(
        data, normalizationType = "TIC", scaleFactor = NULL,
        altExp = NULL, assayName = "counts", verbose = TRUE,
        libSizes = NULL, ...
    ) {
        .checkDots(
            ...,
            fn = "normalizeSMData",
            formalNames = setdiff(names(formals(normalizeSMData)), "...")
        )
        if (!is.null(altExp) && !identical(altExp, "main")) {
            stop("Cardinal objects do not contain alternative experiments.", call. = FALSE)
        }
        .normalizeCardinal(
            data,
            normalizationType,
            scaleFactor,
            verbose,
            libSizes
        )
    }
)

#' @rdname normalizeSMData
#' @export
methods::setMethod(
    "normalizeSMData",
    "ANY",
    function(
        data,
        normalizationType = "TIC",
        scaleFactor = NULL,
        altExp = NULL,
        assayName = "counts",
        verbose = TRUE,
        libSizes = NULL,
        ...
    ) {
        .checkDots(
            ...,
            fn = "normalizeSMData",
            formalNames = setdiff(names(formals(normalizeSMData)), "...")
        )
        if (is.matrix(data) || inherits(data, "Matrix") || .isDelayed(data)) {
            stop(
                "normalizeSMData() requires a SpatialExperiment or SummarizedExperiment container, not a bare matrix.",
                call. = FALSE
            )
        }
        .requireExperiment(data, "SingleCellExperiment")
    }
)

#' Performs TMM normalization between categories based on a specified ident
#'
#' This function is mainly used for normalising a merged Bioconductor experiment
#' containing multiple samples.
#'
#' @param combinedObj Bioconductor experiment that contains groups being
#'   normalized.
#' @param ident Character string defining the column name or ident group to
#'   normalize between.
#' @param refIdent Character string specifying one class/group type to use as a
#'   reference for TMM normalisation.
#' @param normalizationType Character string defining the normalization method
#'   to run. Options are either c("CPM", "TIC", "LogNormalize") which represent
#'   counts per million (CPM), Total Ion Current (TIC) normalization or Log
#'   Normalization, respectively (default = "CPM").
#' @param cpmScaleFactor Numeric value that sets the scale factor for
#'   pixel/spot level normalization. Following normalization the total intensity
#'   value across each pixel will equal this value (default = 1e6).
#' @param altExp Alternative experiment name, or `NULL` (default) / `"main"`
#'   for the primary experiment. See [experimentAccess].
#' @param assayName Expression assay name within the selected experiment.
#'   See [experimentAccess] for the experiment/matrix distinction.
#' @param ... Unused; misspelt or retired arguments raise an error with a
#'   rename hint (see [argumentNaming]).
#'
#' @return Bioconductor experiment with count values normalised and corrected
#'   for between categories
#' @seealso [normalizeSMData()], [scaleSMData()], [runDE()], [experimentAccess]
#' @export
#'
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' normalized <- tmmNormalize(spe, ident = "region", refIdent = "left")
#' SummarizedExperiment::assayNames(normalized)
tmmNormalize <- function(
    combinedObj,
    ident,
    refIdent,
    normalizationType = "CPM",
    cpmScaleFactor = 1e6,
    altExp = NULL,
    assayName = "counts",
    ...) {
    .checkDots(
        ...,
        fn = "tmmNormalize",
        formalNames = setdiff(names(formals(tmmNormalize)), "...")
    )
    .requireExperiment(combinedObj, "SummarizedExperiment")
    normalizationType <- match.arg(
        normalizationType,
        c("CPM", "TIC", "LogNormalize")
    )
    if (length(cpmScaleFactor) != 1L || !is.finite(cpmScaleFactor) ||
        cpmScaleFactor <= 0) {
        stop(
            "cpmScaleFactor must be one positive finite number.",
            call. = FALSE
        )
    }
    metadata <- .cellMetadata(combinedObj)
    if (!ident %in% colnames(metadata)) {
        stop(
            "Grouping column `",
            ident,
            "` was not found in colData.",
            call. = FALSE
        )
    }
    groups <- factor(metadata[[ident]])
    if (anyNA(groups)) {
        stop("The grouping column must not contain missing values.",
            call. = FALSE
        )
    }
    if (nlevels(groups) <= 1L) {
        stop("TMM normalization requires at least two groups.", call. = FALSE)
    }
    if (!refIdent %in% levels(groups)) {
        stop("`refIdent` is not present in the grouping column.", call. = FALSE)
    }
    counts <- .assayData(combinedObj, altExp, assayName)
    if (!nrow(counts) || anyNA(counts) ||
        any(is.infinite(counts)) || any(counts < 0)) {
        stop("TMM requires finite, non-negative intensities.", call. = FALSE)
    }
    groupIndices <- split(seq_len(ncol(counts)), groups)
    pseudoBulk <- vapply(
        groupIndices,
        function(index) Matrix::rowSums(counts[, index, drop = FALSE]),
        numeric(nrow(counts))
    )
    rownames(pseudoBulk) <- rownames(counts)
    if (any(colSums(pseudoBulk) <= 0)) {
        stop(
            "Every TMM group must have positive total intensity.",
            call. = FALSE
        )
    }
    factors <- edgeR::normLibSizes(
        pseudoBulk,
        method = "TMM",
        refColumn = match(refIdent, colnames(pseudoBulk))
    )
    librarySizes <- Matrix::colSums(counts)
    target <- if (identical(normalizationType, "TIC")) nrow(counts) else cpmScaleFactor
    multipliers <- target / (librarySizes * factors[as.character(groups)])
    multipliers[!is.finite(multipliers)] <- 0
    normalized <- counts %*% Matrix::Diagonal(x = multipliers)
    outputName <- if (identical(normalizationType, "LogNormalize")) "logcounts" else "normcounts"
    if (identical(normalizationType, "LogNormalize")) {
        normalized <- log1p(normalized) / log(2)
    }
    dimnames(normalized) <- dimnames(counts)
    experiment <- .experimentForAssay(combinedObj, altExp)
    SummarizedExperiment::assay(experiment, outputName) <- normalized
    if (methods::is(experiment, "SingleCellExperiment")) {
        SingleCellExperiment::sizeFactors(experiment) <- ifelse(
            multipliers > 0, 1 / multipliers, 1
        )
    }
    S4Vectors::metadata(experiment)$tmm <- list(
        log_base = if (identical(normalizationType, "LogNormalize")) 2 else NA_real_,
        group = ident,
        reference = refIdent,
        factors = factors,
        target = target
    )
    return(.replaceExperiment(combinedObj, experiment, altExp))
}


########### Pre-processing plots #############


#' Helper function for QC plots by generating intensity count data
#'
#' @param data A SingleCellExperiment, including SpatialExperiment.
#' @param groupBy Name of the `colData()` column to group by (default = NULL).
#' @param altExp Alternative experiment name, or `NULL` (default) / `"main"`
#'   for the primary experiment. See [experimentAccess].
#' @param assayName Expression assay name within the selected experiment.
#'   See [experimentAccess] for the experiment/matrix distinction.
#' @param bottomCutoff Numeric value defining the percent of data to exclude
#'   for the lower end of the distribution. A bottomCutoff = 0.05 will remove
#'   the bottom 5% of data point (default = NULL).
#' @param topCutoff Numeric value defining the percent of data to exclude for
#'   the upper end of the distribution. A topCutoff = 0.05 will remove the top
#'   5% of data point (default = NULL).
#' @param logData Boolean value indicating whether to log transform the y-axis
#'   values (default = FALSE).
#' @param verbose Boolean indicating whether to show the message. If TRUE the
#'   message will be shown, else the message will be suppressed (default =
#'   FALSE).
#' @param ... Unused; misspelt or retired arguments raise an error with a
#'   rename hint.
#'
#' @return A data.frame containing per-group mean intensities (optionally
#'   filtered by quantile cutoffs and log10-transformed) required for QC plots.
#' @seealso [mzViolinPlot()], [mzBoxPlot()], [mzRidgePlot()],
#'   [summarizeFeatures()]
#' @export
#'
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' statPlot(spe, groupBy = "region")
statPlot <- function(
    data,
    groupBy = NULL,
    altExp = NULL,
    assayName = "counts",
    bottomCutoff = NULL,
    topCutoff = NULL,
    logData = FALSE,
    verbose = FALSE,
    ...
) {
    .checkDots(
        ...,
        fn = "statPlot",
        formalNames = setdiff(names(formals(statPlot)), "...")
    )
    assayMatrix <- .assayData(data, assay = altExp, layer = assayName)
    metadata <- .cellMetadata(data)
    groups <- if (is.null(groupBy)) {
        factor(rep("data", ncol(assayMatrix)))
    } else {
        if (!groupBy %in% colnames(metadata)) {
            stop(
                "Grouping column `",
                groupBy,
                "` was not found.",
                call. = FALSE
            )
        }
        factor(metadata[[groupBy]])
    }
    data_list <- split(seq_len(ncol(assayMatrix)), groups)
    df <- data.frame(mz = rownames(assayMatrix))
    rownames(df) <- df$mz

    for (dataset in names(data_list)) {
        indices <- data_list[[dataset]]
        sub <- assayMatrix[, indices, drop = FALSE]
        df[[dataset]] <- as.numeric(
            if (.isDelayed(sub)) {
                DelayedArray::rowMeans(sub)
            } else {
                Matrix::rowMeans(sub)
            }
        )
    }

    df2 <- tidyr::pivot_longer(
        df,
        cols = names(data_list),
        names_to = "var",
        values_to = "x"
    )

    df2 <- df2 %>% dplyr::arrange(.data$x)

    if (!(is.null(bottomCutoff))) {
        df2 <- df2 %>%
            dplyr::group_by(.data$var) %>%
            dplyr::mutate(bottom_cutoff = stats::quantile(.data$x, bottomCutoff))

        df2 <- df2 %>%
            dplyr::group_by(.data$var) %>%
            dplyr::filter(.data$x >= .data$bottom_cutoff)

        verbose_message(
            messageText = paste0(
                "Removing bottom ",
                bottomCutoff * 100,
                "% of datapoints"
            ),
            verbose = verbose
        )
    }

    if (!(is.null(topCutoff))) {
        df2 <- df2 %>%
            dplyr::group_by(.data$var) %>%
            dplyr::mutate(top_cutoff = quantile(.data$x, 1 - topCutoff))

        df2 <- df2 %>%
            dplyr::group_by(.data$var) %>%
            dplyr::filter(.data$x <= .data$top_cutoff)

        verbose_message(
            messageText = paste0("Removing top ", topCutoff * 100, "% of datapoints"),
            verbose = verbose
        )
    }

    if (logData) {
        df2$x <- log10(df2$x + 1)
    }

    return(df2)
}

.resolveDistributionMZs <- function(data, mzs, altExp = NULL, ppm = 50) {
    if (!is.numeric(ppm) || length(ppm) != 1L || is.na(ppm) || ppm < 0) {
        stop("`ppm` must be a single non-negative number (or Inf).", call. = FALSE)
    }
    if (is.null(mzs)) {
        return(NULL)
    }
    if ((!is.numeric(mzs) && !is.character(mzs)) || is.complex(mzs) ||
        !length(mzs) || anyNA(mzs)) {
        stop(
            "`mzs` must be NULL or a non-empty vector of numeric m/z values or character feature IDs.",
            call. = FALSE
        )
    }
    if (is.numeric(mzs) && any(!is.finite(mzs))) {
        stop("`mzs` must contain finite numeric values.", call. = FALSE)
    }
    if (is.character(mzs) && any(!nzchar(trimws(mzs)))) {
        stop("`mzs` must not contain blank feature IDs.", call. = FALSE)
    }
    experiment <- .experimentForAssay(data, altExp)
    feat_ids <- rownames(experiment)
    if (is.null(feat_ids) || !length(feat_ids)) {
        stop("Selected experiment has no named features.", call. = FALSE)
    }
    masses <- tryCatch(
        .massValues(.featureMetadata(data, altExp), feat_ids),
        error = function(e) NULL
    )
    format_mz_label <- function(id, exact_id) {
        if (is.null(masses)) {
            return(id)
        }
        idx <- match(id, feat_ids)
        mz_val <- if (!is.na(idx)) masses[[idx]] else NA_real_
        if (!is.finite(mz_val)) {
            return(id)
        }
        if (grepl("^mz-", id)) {
            return(paste0("m/z ", format(round(mz_val, 4), trim = TRUE, scientific = FALSE)))
        }
        if (exact_id) {
            return(id)
        }
        paste0(id, " (m/z ", format(round(mz_val, 4), trim = TRUE, scientific = FALSE), ")")
    }
    if (is.numeric(mzs)) {
        ids <- findNearestMZ(data, as.numeric(mzs), altExp = altExp, ppm = ppm)
        labels <- vapply(ids, format_mz_label, character(1), exact_id = FALSE)
    } else {
        ids <- character(length(mzs))
        labels <- character(length(mzs))
        for (i in seq_along(mzs)) {
            tok <- mzs[[i]]
            if (tok %in% feat_ids) {
                ids[[i]] <- tok
                labels[[i]] <- tok
            } else {
                num_tok <- .parseNumeric(tok)
                if (is.finite(num_tok)) {
                    ids[[i]] <- findNearestMZ(data, num_tok, altExp = altExp, ppm = ppm)
                    labels[[i]] <- format_mz_label(ids[[i]], exact_id = FALSE)
                } else {
                    stop("Unknown feature ID in `mzs`: ", tok, call. = FALSE)
                }
            }
        }
    }
    keep <- !duplicated(ids)
    list(ids = unname(ids[keep]), labels = unname(labels[keep]))
}


#' Generates a ridge plot of spatial metabolic intensity data
#'
#' @param data Bioconductor experiment containing the metabolomic intensity
#'   data.
#' @param groupBy Name of the `colData()` column to group by (default = NULL).
#' @param mzs Numeric `m/z` values (resolved via [findNearestMZ()] within `ppm`)
#'   or character feature IDs to label on the plot. If `NULL`, no features are
#'   labeled (default = `NULL`).
#' @param altExp Alternative experiment name, or `NULL` (default) / `"main"`
#'   for the primary experiment. See [experimentAccess].
#' @param assayName Expression assay name within the selected experiment.
#'   See [experimentAccess] for the experiment/matrix distinction.
#' @param title Character string of the plot title (default = "RidgePlot").
#' @param xLab Character string of the x-axis label (default = "intensity").
#' @param yLab Character string of the y-axis label (default = "var").
#' @param bottomCutoff Numeric value defining the percent of data to exclude
#'   for the lower end of the distribution. A bottomCutoff = 0.05 will remove
#'   the bottom 5% of data point (default = NULL).
#' @param topCutoff Numeric value defining the percent of data to exclude for
#'   the upper end of the distribution. A topCutoff = 0.05 will remove the top
#'   5% of data point (default = NULL).
#' @param bins number of bins to group
#' @param logData Boolean value indicating whether to log transform the y-axis
#'   values (default = FALSE).
#' @param cols Vector of strings defining the colours to use for plotting. This
#'   vector should match the length of unique groups (default = NULL).
#' @param verbose Boolean indicating whether to show the message. If TRUE the
#'   message will be shown, else the message will be suppressed (default =
#'   FALSE).
#' @param ppm Maximum relative mass error in parts per million for numeric `mzs`
#'   lookups (default = `50`; use `Inf` for unbounded lookup). Passed to
#'   [findNearestMZ()].
#' @param ... Additional arguments; legacy aliases (such as `colours` or
#'   `group.by`) are validated or emit migration hints.
#'
#' @return A `ggplot` ridge-plot object.
#' @seealso [mzViolinPlot()], [mzBoxPlot()], [statPlot()], [findNearestMZ()]
#' @export
#'
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' if (requireNamespace("ggridges", quietly = TRUE)) {
#'     mzRidgePlot(spe, groupBy = "region", mzs = c("ion1", "ion3"))
#' }
mzRidgePlot <- function(
    data,
    groupBy = NULL,
    mzs = NULL,
    altExp = NULL,
    assayName = "counts",
    title = "RidgePlot",
    xLab = "intensity",
    yLab = "var",
    bottomCutoff = NULL,
    topCutoff = NULL,
    bins = 1000,
    logData = FALSE,
    cols = NULL,
    verbose = FALSE,
    ppm = 50,
    ...
) {
    .checkDots(
        ...,
        allowed = "colours",
        fn = "mzRidgePlot",
        formalNames = setdiff(names(formals(mzRidgePlot)), "...")
    )
    dots <- list(...)
    if ("colours" %in% names(dots)) {
        if (!missing(cols) && !identical(cols, dots$colours)) {
            stop("Supply either `cols` or `colours`, not both.", call. = FALSE)
        }
        cols <- dots$colours
    }
    .requireSuggested("ggridges")
    resolved <- .resolveDistributionMZs(data, mzs, altExp = altExp, ppm = ppm)
    stat_df <- statPlot(
        data = data,
        groupBy = groupBy,
        altExp = altExp,
        assayName = assayName,
        bottomCutoff = bottomCutoff,
        topCutoff = topCutoff,
        logData = logData,
        verbose = verbose
    )

    ridge_plot <- ggplot2::ggplot(
        stat_df,
        ggplot2::aes(y = .data$var, x = .data$x, fill = .data$var)
    ) +
        ggridges::geom_density_ridges(
            alpha = 0.6,
            stat = "binline",
            bins = bins
        ) +
        ggridges::theme_ridges() +
        ggplot2::labs(title = title, x = xLab, y = yLab)

    if (!is.null(cols)) {
        ridge_plot <- ridge_plot + ggplot2::scale_fill_manual(values = cols)
    }

    if (!is.null(resolved)) {
        idx <- match(stat_df$mz, resolved$ids)
        keep <- !is.na(idx)
        label_data <- stat_df[keep, , drop = FALSE]
        label_data$Features <- factor(
            resolved$labels[idx[keep]],
            levels = resolved$labels
        )

        ridge_plot <- ridge_plot +
            ggplot2::geom_point(
                data = label_data,
                ggplot2::aes(
                    x = .data$x,
                    y = .data$var,
                    color = .data$Features
                ),
                size = 3,
                shape = 19
            ) +
            ggplot2::guides(
                fill = ggplot2::guide_legend(override.aes = list(shape = NA)),
                color = ggplot2::guide_legend(override.aes = list(size = 3))
            )
    }

    return(ridge_plot)
}


#' Generates a violin plot of spatial metabolic intensity data
#'
#' @param data Bioconductor experiment containing the metabolomic intensity
#'   data.
#' @param groupBy Name of the `colData()` column to group by (default = NULL).
#' @param mzs Numeric `m/z` values (resolved via [findNearestMZ()] within `ppm`)
#'   or character feature IDs to plot. If `NULL`, plots per-group feature means
#'   across all features (default = `NULL`).
#' @param altExp Alternative experiment name, or `NULL` (default) / `"main"`
#'   for the primary experiment. See [experimentAccess].
#' @param assayName Expression assay name within the selected experiment.
#'   See [experimentAccess] for the experiment/matrix distinction.
#' @param title Character string of the plot title (default = "Expression").
#' @param xLab Character string of the x-axis label (default = "var").
#' @param yLab Character string of the y-axis label (default = "intensity").
#' @param showPoints Boolean value describing whether to show each individual
#'   data point (default = TRUE).
#' @param bottomCutoff Numeric value defining the percent of data to exclude
#'   for the lower end of the distribution. A bottomCutoff = 0.05 will remove
#'   the bottom 5% of data point (default = NULL).
#' @param topCutoff Numeric value defining the percent of data to exclude for
#'   the upper end of the distribution. A topCutoff = 0.05 will remove the top
#'   5% of data point (default = NULL).
#' @param logData Boolean value indicating whether to log transform the y-axis
#'   values (default = FALSE).
#' @param cols Vector of strings defining the colours to use for plotting. This
#'   vector should match the length of unique groups (default = NULL).
#' @param verbose Boolean indicating whether to show the message. If TRUE the
#'   message will be shown, else the message will be suppressed (default =
#'   FALSE).
#' @param ppm Maximum relative mass error in parts per million for numeric `mzs`
#'   lookups (default = `50`; use `Inf` for unbounded lookup). Passed to
#'   [findNearestMZ()].
#'
#' @param ... Optional plotting alias (`colours` for `cols`); unused or retired
#'   arguments raise an error with a rename hint.
#'
#' @return A `ggplot` violin-plot object.
#' @seealso [mzBoxPlot()], [mzRidgePlot()], [statPlot()], [findNearestMZ()]
#' @export
#'
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' if (requireNamespace("scater", quietly = TRUE)) {
#'     mzViolinPlot(spe, groupBy = "region", mzs = c("ion1", "ion3"))
#' }
mzViolinPlot <- function(
    data,
    groupBy = NULL,
    mzs = NULL,
    altExp = NULL,
    assayName = "counts",
    title = "Expression",
    xLab = "var",
    yLab = "intensity",
    showPoints = TRUE,
    bottomCutoff = NULL,
    topCutoff = NULL,
    logData = FALSE,
    cols = NULL,
    verbose = FALSE,
    ppm = 50,
    ...
) {
    .checkDots(
        ...,
        allowed = "colours",
        fn = "mzViolinPlot",
        formalNames = setdiff(names(formals(mzViolinPlot)), "...")
    )
    dots <- list(...)
    if ("colours" %in% names(dots)) {
        if (!missing(cols) && !identical(cols, dots$colours)) {
            stop("Supply either `cols` or `colours`, not both.", call. = FALSE)
        }
        cols <- dots$colours
    }
    resolved <- .resolveDistributionMZs(data, mzs, altExp = altExp, ppm = ppm)
    if (!is.null(resolved)) {
        .requireExperiment(data, "SingleCellExperiment")
        experiment <- .experimentForAssay(data, altExp)
        if (!methods::is(experiment, "SingleCellExperiment")) {
            experiment <- methods::as(experiment, "SingleCellExperiment")
        }
        SummarizedExperiment::colData(experiment) <- SummarizedExperiment::colData(data)
        avail_assays <- SummarizedExperiment::assayNames(experiment)
        if (!assayName %in% avail_assays) {
            stop(
                "Assay `", assayName, "` was not found. Available assays: ",
                paste(avail_assays, collapse = ", "), ".",
                call. = FALSE
            )
        }
        .requireSuggested("scater")
        pointFunction <- if (isTRUE(showPoints)) ggplot2::geom_point else NULL
        plot <- scater::plotExpression(
            experiment,
            features = resolved$ids,
            x = groupBy,
            exprs_values = assayName,
            point_fun = pointFunction
        ) +
            ggplot2::labs(title = title, x = xLab, y = yLab)
        if (!is.null(cols)) {
            plot <- plot + ggplot2::scale_fill_manual(values = cols)
        }
        return(plot)
    }

    stat_df <- statPlot(
        data = data,
        groupBy = groupBy,
        altExp = altExp,
        assayName = assayName,
        bottomCutoff = bottomCutoff,
        topCutoff = topCutoff,
        logData = logData,
        verbose = verbose
    )

    violin_plot <- ggplot2::ggplot(
        stat_df,
        ggplot2::aes(x = .data$var, y = .data$x, fill = .data$var)
    ) +
        ggplot2::geom_violin() +
        ggplot2::theme_classic() +
        ggplot2::labs(title = title, x = xLab, y = yLab)

    if (showPoints) {
        violin_plot <- violin_plot + ggplot2::geom_point(
            position = ggplot2::position_jitter(width = 0.2),
            alpha = 0.5
        )
    }

    if (!is.null(cols)) {
        violin_plot <- violin_plot + ggplot2::scale_fill_manual(values = cols)
    }

    return(violin_plot)
}


#' Generates a Boxplot of spatial metabolic intensity data
#'
#' @param data Bioconductor experiment containing the metabolomic intensity
#'   data.
#' @param groupBy Name of the `colData()` column to group by (default = NULL).
#' @param mzs Numeric `m/z` values (resolved via [findNearestMZ()] within `ppm`)
#'   or character feature IDs to label on the plot. If `NULL`, no features are
#'   labeled (default = `NULL`).
#' @param altExp Alternative experiment name, or `NULL` (default) / `"main"`
#'   for the primary experiment. See [experimentAccess].
#' @param assayName Expression assay name within the selected experiment.
#'   See [experimentAccess] for the experiment/matrix distinction.
#' @param title Character string of the plot title (default = "BoxPlot").
#' @param xLab Character string of the x-axis label (default = "var").
#' @param yLab Character string of the y-axis label (default = "intensity").
#' @param showPoints Boolean value describing whether to show each individual
#'   data point (default = TRUE).
#' @param bottomCutoff Numeric value defining the percent of data to exclude
#'   for the lower end of the distribution. A bottomCutoff = 0.05 will remove
#'   the bottom 5% of data point (default = NULL).
#' @param topCutoff Numeric value defining the percent of data to exclude for
#'   the upper end of the distribution. A topCutoff = 0.05 will remove the top
#'   5% of data point (default = NULL).
#' @param logData Boolean value indicating whether to log transform the y-axis
#'   values (default = FALSE).
#' @param cols Vector of strings defining the colours to use for plotting. This
#'   vector should match the length of unique groups (default = NULL).
#' @param verbose Boolean indicating whether to show the message. If TRUE the
#'   message will be shown, else the message will be suppressed (default =
#'   FALSE).
#' @param ppm Maximum relative mass error in parts per million for numeric `mzs`
#'   lookups (default = `50`; use `Inf` for unbounded lookup). Passed to
#'   [findNearestMZ()].
#'
#' @param ... Optional plotting alias (`colours` for `cols`); unused or retired
#'   arguments raise an error with a rename hint.
#'
#' @return A `ggplot` box-plot object.
#' @seealso [mzViolinPlot()], [mzRidgePlot()], [statPlot()], [findNearestMZ()]
#' @export
#'
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' mzBoxPlot(spe, groupBy = "region", mzs = c("ion1", "ion3"))
mzBoxPlot <- function(
    data,
    groupBy = NULL,
    mzs = NULL,
    altExp = NULL,
    assayName = "counts",
    title = "BoxPlot",
    xLab = "var",
    yLab = "intensity",
    showPoints = TRUE,
    bottomCutoff = NULL,
    topCutoff = NULL,
    logData = FALSE,
    cols = NULL,
    verbose = FALSE,
    ppm = 50,
    ...
) {
    .checkDots(
        ...,
        allowed = "colours",
        fn = "mzBoxPlot",
        formalNames = setdiff(names(formals(mzBoxPlot)), "...")
    )
    dots <- list(...)
    if ("colours" %in% names(dots)) {
        if (!missing(cols) && !identical(cols, dots$colours)) {
            stop("Supply either `cols` or `colours`, not both.", call. = FALSE)
        }
        cols <- dots$colours
    }
    resolved <- .resolveDistributionMZs(data, mzs, altExp = altExp, ppm = ppm)
    stat_df <- statPlot(
        data = data,
        groupBy = groupBy,
        altExp = altExp,
        assayName = assayName,
        bottomCutoff = bottomCutoff,
        topCutoff = topCutoff,
        logData = logData,
        verbose = verbose
    )

    box_plot <- ggplot2::ggplot(
        stat_df,
        ggplot2::aes(x = .data$var, y = .data$x, fill = .data$var)
    ) +
        ggplot2::geom_boxplot() +
        ggplot2::theme_classic() +
        ggplot2::labs(title = title, x = xLab, y = yLab)

    if (showPoints) {
        box_plot <- box_plot + ggplot2::geom_point(
            position = ggplot2::position_jitter(width = 0.2),
            alpha = 0.5
        )
    }

    if (!is.null(cols)) {
        box_plot <- box_plot + ggplot2::scale_fill_manual(values = cols)
    }

    if (!is.null(resolved)) {
        idx <- match(stat_df$mz, resolved$ids)
        keep <- !is.na(idx)
        label_data <- stat_df[keep, , drop = FALSE]
        label_data$Features <- factor(
            resolved$labels[idx[keep]],
            levels = resolved$labels
        )

        box_plot <- box_plot +
            ggplot2::geom_point(
                data = label_data,
                ggplot2::aes(
                    x = .data$var,
                    y = .data$x,
                    color = .data$Features
                ),
                size = 3,
                shape = 19
            ) +
            ggplot2::guides(
                fill = ggplot2::guide_legend(override.aes = list(shape = NA)),
                color = ggplot2::guide_legend(override.aes = list(size = 3))
            )
    }

    return(box_plot)
}
