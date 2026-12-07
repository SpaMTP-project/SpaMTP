# MSI plotting and feature queries for native Bioconductor containers.

#' Find the measured features nearest to target m/z values
#'
#' @param data A SummarizedExperiment, including SingleCellExperiment or
#'   SpatialExperiment, with feature m/z values in `rowData()` or feature names.
#' @param mz Numeric vector of target m/z values.
#' @param altExp Alternative experiment name, or `NULL` (default) / `"main"`
#'   for the primary experiment. The mass lookup uses the selected experiment's
#'   `rowData()`, not an expression layer; see [experimentAccess].
#' @param ppm Maximum relative mass error in parts per million (default = `50`).
#'   Use `Inf` for unbounded nearest-mass lookup.
#' @param action Action when a target m/z exceeds `ppm`: `"error"` (default)
#'   aborts with the offending target, nearest measured m/z, and ppm difference;
#'   `"na"` returns `NA_character_` for out-of-tolerance targets.
#'
#' @returns A character vector with the feature identifier of the nearest
#'   measured m/z for each target within `ppm` (or `NA_character_` when
#'   `action = "na"`), not a numeric mass. Ties select the first feature in the
#'   stored order.
#' @seealso [plotSpatialFeature()], [imageMZPlot()], [spatialMZPlot()],
#'   [massIntensityPlot()]
#' @export
#'
#' @examples
#' spe <- SpatialExperiment::SpatialExperiment(
#'     assays = list(counts = matrix(1, 3, 2,
#'         dimnames = list(c("mz-100.01", "mz-200.02", "mz-300.03"), c("p1", "p2"))
#'     )),
#'     rowData = S4Vectors::DataFrame(mz = c(100.01, 200.02, 300.03)),
#'     spatialCoords = cbind(x = 1:2, y = 1)
#' )
#' findNearestMZ(spe, c(200.02, 300.03))
#' findNearestMZ(spe, c(200, 299.9), ppm = 500)
findNearestMZ <- function(
    data, mz, altExp = NULL, ppm = 50, action = c("error", "na")
) {
    action <- match.arg(action)
    if (!is.numeric(ppm) || length(ppm) != 1L || is.na(ppm) || ppm < 0) {
        stop("`ppm` must be a single non-negative number (or Inf).", call. = FALSE)
    }
    featureMetadata <- .featureMetadata(data, altExp)
    featureNames <- rownames(featureMetadata)
    if (is.null(featureNames)) {
        featureNames <- rownames(.experimentForAssay(data, altExp))
    }
    numbers <- .massValues(featureMetadata, featureNames)
    if (is.character(mz) && length(mz)) {
        parsed <- .parseNumeric(trimws(mz))
        if (all(is.finite(parsed))) {
            stop(
                "`mz` must contain finite numeric mass values, not character strings; ",
                "pass unquoted numeric values (e.g. ", parsed[[1L]], ") instead of \"",
                mz[[1L]], "\".",
                call. = FALSE
            )
        }
        bad_tok <- mz[!is.finite(parsed)][[1L]]
        stop(
            "`mz` must contain finite numeric mass values (got non-numeric string '",
            bad_tok,
            "'). Use feature rownames directly if selecting by ID.",
            call. = FALSE
        )
    }
    if (!is.numeric(mz) || is.complex(mz) || !length(mz) || any(!is.finite(mz))) {
        stop("`mz` must contain finite numeric mass values.", call. = FALSE)
    }
    idx <- vapply(
        mz,
        function(target) which.min(abs(numbers - target)),
        integer(1)
    )
    matched <- featureNames[idx]
    matched_mz <- numbers[idx]
    if (is.finite(ppm)) {
        ppm_diff <- ifelse(
            mz != 0,
            abs(matched_mz - mz) / abs(mz) * 1e6,
            ifelse(matched_mz == 0, 0, Inf)
        )
        exceeded <- which(ppm_diff > ppm)
        if (length(exceeded)) {
            if (identical(action, "error")) {
                offenders <- vapply(exceeded, function(i) {
                    sprintf(
                        "target %.5f -> nearest %.5f (%.1f ppm)",
                        mz[[i]], matched_mz[[i]], ppm_diff[[i]]
                    )
                }, character(1))
                stop(
                    "No measured m/z within ", ppm, " ppm for ",
                    paste(offenders, collapse = "; "),
                    ". Adjust `ppm`, use `ppm = Inf` for unbounded lookup, or set `action = \"na\"`.",
                    call. = FALSE
                )
            }
            matched[exceeded] <- NA_character_
        }
    }
    matched
}


#' Sum selected metabolite features per pixel
#'
#' The sum is stored in colData without modifying the expression assays.
#' @param data A SpatialExperiment or aligned Cardinal experiment.
#' @param mzs Character feature IDs to sum. Duplicates count once.
#' @param altExp Alternative experiment name, or `NULL` (default) / `"main"`
#'   for the primary experiment. See [experimentAccess].
#' @param assayName Expression assay.
#'   See [experimentAccess] for the experiment/matrix distinction.
#' @param binName Output colData column name. Existing columns are protected.
#' @return The updated SpatialExperiment.
#' @seealso [binSpaMTP()], [summarizeFeatures()], [imageMZPlot()]
#' @export
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' binned <- binMetabolites(spe, c("ion1", "ion2"), binName = "combined")
#' head(binned$combined)
binMetabolites <- function(
    data, mzs, altExp = NULL, assayName = "counts",
    binName = "Binned_Metabolites"
) {
    data <- .nativeSpatialObject(data)
    values <- .nativeExpression(data, altExp, assayName)
    if (!length(mzs) || anyNA(mzs) || any(!mzs %in% rownames(values))) {
        stop("Supply existing feature IDs.", call. = FALSE)
    }
    if (length(binName) != 1L || is.na(binName) || !nzchar(binName) ||
        binName %in% colnames(SummarizedExperiment::colData(data))) {
        stop("Choose a new colData column name.", call. = FALSE)
    }
    SummarizedExperiment::colData(data)[[binName]] <-
        as.numeric(Matrix::colSums(values[unique(mzs), , drop = FALSE]))
    data
}

#' Convert point symbols to squares without changing coordinates or scales
#'
#' For combined feature panels, request combine=FALSE from the original plot
#' function and pass the resulting list. This function changes point symbols,
#' not tissue geometry or the physical pixel footprint.
#' @param plot A ggplot with point layers, or a list of such plots.
#' @return The ggplot or list, retaining images, coordinates, scales and labels.
#' @seealso [imageMZPlot()], [spatialMZPlot()], [plotSpatialFeature()]
#' @export
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' pixelPlot(imageMZPlot(spe, "ion1"))
pixelPlot <- function(plot) {
    if (is.list(plot) && !inherits(plot, "ggplot")) {
        return(lapply(plot, pixelPlot))
    }
    if (!inherits(plot, "ggplot")) stop("Supply a ggplot or list of ggplots.", call. = FALSE)
    points <- which(vapply(
        plot$layers, function(layer) inherits(layer$geom, "GeomPoint"),
        logical(1)
    ))
    if (!length(points)) {
        stop(
            "No point layers; use combine=FALSE for multi-panel feature plots.",
            call. = FALSE
        )
    }
    for (i in points) {
        layer <- plot$layers[[i]]
        filled <- !is.null(layer$mapping$fill %||% plot$mapping$fill)
        parameters <- utils::modifyList(
            layer$aes_params,
            list(shape = if (filled) 22 else 15)
        )
        plot$layers[[i]] <- ggplot2::ggproto(NULL, layer, aes_params = parameters)
    }
    plot
}


.checkUnsupportedPlotDots <- function(..., allowed = character(), fn, formalNames) {
    if (!...length()) {
        return(invisible(NULL))
    }
    argNames <- ...names()
    if (is.null(argNames) || any(!nzchar(argNames))) {
        stop("Unnamed plotting arguments in `...` are unsupported in ", fn, "().", call. = FALSE)
    }
    duplicates <- unique(argNames[duplicated(argNames)])
    if (length(duplicates)) {
        stop(
            "Duplicate argument name(s) in ", fn, "(): ",
            paste(duplicates, collapse = ", "), ".",
            call. = FALSE
        )
    }
    invalid <- setdiff(argNames, allowed)
    if (!length(invalid)) {
        return(invisible(NULL))
    }
    candidates <- c(formalNames, allowed)
    hints <- vapply(invalid, function(arg) {
        replacement <- .suggestArgumentName(arg, fn = fn, candidates = candidates)
        if (is.null(replacement) || identical(replacement, arg)) {
            ""
        } else {
            paste0("Use `", replacement, "` instead of `", arg, "`.")
        }
    }, character(1))
    hints <- hints[nzchar(hints)]
    suffix <- if (length(hints)) paste0(" ", paste(hints, collapse = " ")) else ""
    stop(
        "Argument(s) unsupported in ", fn, "(): ",
        paste(invalid, collapse = ", "), ".", suffix,
        call. = FALSE
    )
}

#' Plot MSI features from a Bioconductor spatial container
#'
#' These functions read the primary experiment or a named altExp without
#' modifying the object. Numeric m/z queries select the nearest measured mass;
#' character feature IDs select exact rows. A mass tolerance sums all peaks
#' within that distance of the selected measured mass. Overlapping annotation
#' windows count each peak once. Multiple samples are plotted separately.
#'
#' @param object A SpatialExperiment or aligned Cardinal MSImagingExperiment.
#' @param mzs Numeric m/z values or character feature IDs.
#' @param plusminus Optional non-negative absolute m/z tolerance.
#' @param fov Optional sample IDs from colData(object)$sample_id.
#' @param cols Gradient colours.
#' @param size Point size.
#' @param minCutoff,maxCutoff One cutoff or one per query; numeric or
#'   quantile strings such as "q10". NA uses the observed range.
#' @param splitBy Optional colData column for separate panels within samples.
#' @param alpha Point opacity, or a two-value range mapped to expression.
#' @param borderColor,borderSize Point border colour and width.
#' @param darkBackground Use a black plot background.
#' @param crop Crop to the selected pixels.
#' @param cells Optional pixel IDs to display.
#' @param scale Colour limits: "feature" across samples, "all" across all
#'   queries, or "none" separately for each panel.
#' @param axes Show axes.
#' @param combine Combine panels; FALSE returns a list of ggplots.
#' @param coordFixed Use a fixed coordinate aspect ratio.
#' @param altExp Alternative experiment name, or `NULL` (default) / `"main"`
#'   for the primary experiment. See [experimentAccess].
#' @param assayName Expression assay name, e.g. "counts" or "logcounts".
#'   See [experimentAccess] for the experiment/matrix distinction.
#' @param plotPixel Draw square rather than circular point symbols.
#' @param ppm Maximum relative mass error in parts per million for numeric
#'   `mzs` lookups when `plusminus` is `NULL` (default = `50`; use `Inf` for
#'   unbounded lookup). Passed to [findNearestMZ()].
#' @param ... Optional aliases (`colours` for `cols`, `pointSize` for `size`).
#'   Former Seurat segmentation, molecule and blending arguments are
#'   unsupported and cause an error.
#' @return A ggplot, or a list of panels when combine is FALSE.
#' @seealso [spatialMZPlot()], [plotSpatialFeature()],
#'   [imageMZAnnotationPlot()], [findNearestMZ()]
#' @export
#' @examples
#' x <- SpatialExperiment::SpatialExperiment(
#'     assays = list(counts = rbind(a = 1:4, b = 4:1)),
#'     rowData = S4Vectors::DataFrame(mz = c(100, 200)),
#'     colData = S4Vectors::DataFrame(row.names = paste0("p", 1:4)),
#'     spatialCoords = cbind(x = 1:4, y = c(0, 1, 0, 1))
#' )
#' imageMZPlot(x, mzs = 100)
imageMZPlot <- function(
    object, mzs, plusminus = NULL, fov = NULL,
    cols = c("lightgrey", "firebrick1"), size = 0.5,
    minCutoff = NA, maxCutoff = NA, splitBy = NULL, alpha = 1,
    borderColor = "white", borderSize = 0, darkBackground = TRUE,
    crop = FALSE, cells = NULL, scale = c("feature", "all", "none"),
    axes = FALSE, combine = TRUE, coordFixed = TRUE,
    altExp = NULL, assayName = "counts", plotPixel = FALSE, ppm = 50, ...
) {
    .checkUnsupportedPlotDots(
        ...,
        allowed = c("colours", "pointSize"),
        fn = "imageMZPlot",
        formalNames = setdiff(names(formals(imageMZPlot)), "...")
    )
    dots <- list(...)
    if ("colours" %in% names(dots)) {
        if (!missing(cols) && !identical(cols, dots$colours)) {
            stop("Supply either `cols` or `colours`, not both.", call. = FALSE)
        }
        cols <- dots$colours
    }
    if ("pointSize" %in% names(dots)) {
        if (!missing(size) && !identical(size, dots$pointSize)) {
            stop("Supply either `size` or `pointSize`, not both.", call. = FALSE)
        }
        size <- dots$pointSize
    }
    object <- .nativeSpatialObject(object)
    values <- .mzPlotValues(object, mzs, altExp, assayName, plusminus, ppm = ppm)
    .plotNativeExpression(object, values,
        sampleIds = fov, colors = cols,
        pointSize = size, minCutoff = minCutoff, maxCutoff = maxCutoff,
        splitBy = splitBy, alpha = alpha, borderColor = borderColor,
        stroke = borderSize %||% 0, dark = darkBackground, crop = crop,
        cells = cells, scale = match.arg(scale), axes = axes, combine = combine,
        coordFixed = coordFixed, pixel = plotPixel
    )
}

#' Plot annotated metabolites without an optical image
#'
#' All matching peaks are summed per metabolite. When `plusminus` is supplied,
#' overlapping Da windows around multiple peaks of the same metabolite count each
#' peak once per metabolite panel, without de-duplicating across separate
#' metabolite panels. No temporary metadata is written.
#' @inheritParams imageMZPlot
#' @param metabolites Metabolite names to search in feature annotations.
#' @param plusminus Optional non-negative absolute mass window in Da (`m/z`
#'   units). When supplied, every measured peak within `+/- plusminus` Da of any
#'   peak annotated to a given metabolite is summed once for that metabolite
#'   panel (without de-duplicating across separate metabolite panels).
#' @param columnName Annotation column in rowData.
#' @param plotExact Match complete semicolon-delimited names
#'   (case-insensitive).
#' @return A ggplot or list of panels.
#' @seealso [spatialMZAnnotationPlot()], [imageMZPlot()], [annotateSM()],
#'   [searchAnnotations()]
#' @export
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' imageMZAnnotationPlot(spe, "Glucose")
imageMZAnnotationPlot <- function(
    object, metabolites, plusminus = NULL, fov = NULL,
    cols = c("lightgrey", "firebrick1"), size = 0.5,
    minCutoff = NA, maxCutoff = NA, splitBy = NULL, alpha = 1,
    borderColor = "white", borderSize = 0, darkBackground = TRUE,
    crop = FALSE, cells = NULL, scale = c("feature", "all", "none"),
    axes = FALSE, combine = TRUE, coordFixed = TRUE,
    altExp = NULL, assayName = "counts", columnName = "all_IsomerNames",
    plotExact = TRUE, plotPixel = FALSE, ...
) {
    .checkUnsupportedPlotDots(
        ...,
        allowed = c("colours", "pointSize"),
        fn = "imageMZAnnotationPlot",
        formalNames = setdiff(names(formals(imageMZAnnotationPlot)), "...")
    )
    dots <- list(...)
    if ("colours" %in% names(dots)) {
        if (!missing(cols) && !identical(cols, dots$colours)) {
            stop("Supply either `cols` or `colours`, not both.", call. = FALSE)
        }
        cols <- dots$colours
    }
    if ("pointSize" %in% names(dots)) {
        if (!missing(size) && !identical(size, dots$pointSize)) {
            stop("Supply either `size` or `pointSize`, not both.", call. = FALSE)
        }
        size <- dots$pointSize
    }
    object <- .nativeSpatialObject(object)
    values <- .mzPlotValues(
        object, NULL, altExp, assayName, plusminus,
        metabolites, columnName, plotExact
    )
    .plotNativeExpression(object, values,
        sampleIds = fov, colors = cols,
        pointSize = size, minCutoff = minCutoff, maxCutoff = maxCutoff,
        splitBy = splitBy, alpha = alpha, borderColor = borderColor,
        stroke = borderSize %||% 0, dark = darkBackground, crop = crop,
        cells = cells, scale = match.arg(scale), axes = axes, combine = combine,
        coordFixed = coordFixed, pixel = plotPixel
    )
}

#' Plot MSI features with optional optical images
#'
#' Images come from imgData and use its scaleFactor to place the raster in
#' spatialCoords units. Each sample/image is a separate panel. With images=NULL
#' all samples are plotted without an image.
#' @inheritParams imageMZPlot
#' @param images Optional image IDs in imgData.
#' @param keepScale Colour scaling: "feature", "all" or "none"; NULL means
#'   "none".
#' @param ncol Number of columns in combined plots.
#' @param ptSizeFactor Point size.
#' @param imageAlpha Optical image opacity.
#' @param stroke Point border width.
#' @param interactive Return Plotly widgets rather than static plots.
#' @param information Deprecated Seurat hover data; non-NULL is unsupported.
#' @param cols Gradient colours (default `c("lightgrey", "firebrick1")`).
#' @param ... Optional plotting aliases (`colours` for `cols`, `pointSize` or
#'   `size` for `ptSizeFactor`).
#' @return A ggplot or Plotly widget; a list when combine=FALSE.
#' @seealso [imageMZPlot()], [plotSpatialFeature()],
#'   [spatialMZAnnotationPlot()], [addSpatialImage()]
#' @export
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' spatialMZPlot(spe, c("ion1", "ion3"))
spatialMZPlot <- function(
    object, mzs, plusminus = NULL, images = NULL, crop = TRUE,
    altExp = NULL, assayName = "counts", keepScale = "feature",
    minCutoff = NA, maxCutoff = NA, ncol = NULL, combine = TRUE,
    ptSizeFactor = 1.6, alpha = c(1, 1), imageAlpha = 1,
    stroke = 0.25, interactive = FALSE, information = NULL, ppm = 50,
    cols = c("lightgrey", "firebrick1"), ...) {
    if (!is.null(information)) {
        stop(
            "information is a retired Seurat hover-data argument.",
            call. = FALSE
        )
    }
    .checkDots(
        ...,
        allowed = c("colours", "pointSize", "size"),
        fn = "spatialMZPlot",
        formalNames = setdiff(names(formals(spatialMZPlot)), "...")
    )
    dots <- list(...)
    if ("colours" %in% names(dots)) {
        if (!missing(cols) && !identical(cols, dots$colours)) {
            stop("Supply either `cols` or `colours`, not both.", call. = FALSE)
        }
        cols <- dots$colours
    }
    for (sz_alias in intersect(c("pointSize", "size"), names(dots))) {
        if (!missing(ptSizeFactor) && !identical(ptSizeFactor, dots[[sz_alias]])) {
            stop("Supply either `ptSizeFactor` or `", sz_alias, "`, not both.", call. = FALSE)
        }
        ptSizeFactor <- dots[[sz_alias]]
    }
    object <- .nativeSpatialObject(object)
    values <- .mzPlotValues(object, mzs, altExp, assayName, plusminus, ppm = ppm)
    .plotNativeExpression(object, values,
        images = images, crop = crop, colors = cols,
        scale = keepScale %||% "none", minCutoff = minCutoff,
        maxCutoff = maxCutoff, ncol = ncol, combine = combine,
        pointSize = ptSizeFactor, alpha = alpha, imageAlpha = imageAlpha,
        stroke = stroke, interactive = interactive
    )
}

#' Plot annotated metabolites with optional optical images
#'
#' Matching peaks are summed using the same rules as [imageMZAnnotationPlot()].
#' @inheritParams imageMZAnnotationPlot
#' @inheritParams spatialMZPlot
#' @return A ggplot or Plotly widget; a list when combine=FALSE.
#' @seealso [imageMZAnnotationPlot()], [spatialMZPlot()], [annotateSM()],
#'   [searchAnnotations()]
#' @export
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' spatialMZAnnotationPlot(spe, "Glucose")
spatialMZAnnotationPlot <- function(
    object, metabolites, plusminus = NULL, images = NULL, crop = TRUE,
    altExp = NULL, assayName = "counts", keepScale = "feature",
    minCutoff = NA, maxCutoff = NA, ncol = NULL, combine = TRUE,
    ptSizeFactor = 1.6, alpha = c(1, 1), imageAlpha = 1,
    stroke = 0.25, interactive = FALSE, information = NULL,
    columnName = "all_IsomerNames", plotExact = TRUE,
    cols = c("lightgrey", "firebrick1"), ...) {
    if (!is.null(information)) {
        stop(
            "information is a retired Seurat hover-data argument.",
            call. = FALSE
        )
    }
    .checkDots(
        ...,
        allowed = c("colours", "pointSize", "size"),
        fn = "spatialMZAnnotationPlot",
        formalNames = setdiff(names(formals(spatialMZAnnotationPlot)), "...")
    )
    dots <- list(...)
    if ("colours" %in% names(dots)) {
        if (!missing(cols) && !identical(cols, dots$colours)) {
            stop("Supply either `cols` or `colours`, not both.", call. = FALSE)
        }
        cols <- dots$colours
    }
    for (sz_alias in intersect(c("pointSize", "size"), names(dots))) {
        if (!missing(ptSizeFactor) && !identical(ptSizeFactor, dots[[sz_alias]])) {
            stop("Supply either `ptSizeFactor` or `", sz_alias, "`, not both.", call. = FALSE)
        }
        ptSizeFactor <- dots[[sz_alias]]
    }
    object <- .nativeSpatialObject(object)
    values <- .mzPlotValues(
        object, NULL, altExp, assayName, plusminus,
        metabolites, columnName, plotExact
    )
    .plotNativeExpression(object, values,
        images = images, crop = crop, colors = cols,
        scale = keepScale %||% "none", minCutoff = minCutoff,
        maxCutoff = maxCutoff, ncol = ncol, combine = combine,
        pointSize = ptSizeFactor, alpha = alpha, imageAlpha = imageAlpha,
        stroke = stroke, interactive = interactive
    )
}


#' Plot mean mass spectra from a native spatial experiment
#'
#' Feature masses come from rowData, so arbitrary feature IDs are supported.
#' @param data A SpatialExperiment or aligned Cardinal experiment.
#' @param groupBy Optional colData column defining overlaid groups.
#' @param splitBy Optional colData column defining separate panels; mutually
#'   exclusive with groupBy.
#' @param cols Optional group colours.
#' @param altExp Alternative experiment name, or `NULL` (default) / `"main"`
#'   for the primary experiment. See [experimentAccess].
#' @param assayName Expression assay.
#'   See [experimentAccess] for the experiment/matrix distinction.
#' @param labelAnnotations Display annotations instead of m/z labels.
#' @param annotationColumn Annotation column in rowData.
#' @param mzLabels Numeric m/z values to label using nearest measured peaks.
#' @param metaboliteLabels Metabolite names to label; mutually exclusive with
#'   mzLabels.
#' @param xlab,ylab Axis labels.
#' @param massRange Optional two-value displayed mass range.
#' @param yLim Optional y-axis limits.
#' @param labelCex Text size.
#' @param labelAdj,labelOffset Vertical and horizontal text justification.
#' @param labelCol Text colour.
#' @param nlabelsToShow Maximum annotations displayed per feature.
#' @param ppm Maximum relative mass error in parts per million for `mzLabels`
#'   lookups (default = `50`; use `Inf` for unbounded lookup). Passed to
#'   [findNearestMZ()].
#' @param ... Optional plotting alias (`colours` for `cols`); unused or retired
#'   arguments raise an error with a rename hint.
#' @return A ggplot.
#' @seealso [findNearestMZ()], [mzViolinPlot()], [mzBoxPlot()], [mzRidgePlot()]
#' @export
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' massIntensityPlot(spe, groupBy = "region")
massIntensityPlot <- function(
    data, groupBy = NULL, splitBy = NULL, cols = NULL, altExp = NULL,
    assayName = "counts", labelAnnotations = FALSE, annotationColumn = "all_IsomerNames",
    mzLabels = NULL, metaboliteLabels = NULL, xlab = "m/z", ylab = "intensity",
    massRange = NULL, yLim = NULL, labelCex = 5, labelAdj = -1,
    labelOffset = 0, labelCol = "#eb4034", nlabelsToShow = NULL, ppm = 50, ...
) {
    .checkDots(
        ...,
        allowed = "colours",
        fn = "massIntensityPlot",
        formalNames = setdiff(names(formals(massIntensityPlot)), "...")
    )
    dots <- list(...)
    if ("colours" %in% names(dots)) {
        if (!missing(cols) && !identical(cols, dots$colours)) {
            stop("Supply either `cols` or `colours`, not both.", call. = FALSE)
        }
        cols <- dots$colours
    }
    if (!is.numeric(ppm) || length(ppm) != 1L || is.na(ppm) || ppm < 0) {
        stop("`ppm` must be a single non-negative number (or Inf).", call. = FALSE)
    }
    data <- .nativeSpatialObject(data)
    expression <- .nativeExpression(data, altExp, assayName)
    metadata <- .featureMetadata(data, altExp)
    masses <- .massValues(metadata, rownames(expression))
    if (!is.null(groupBy) && !is.null(splitBy)) {
        stop("Choose groupBy or splitBy, not both.", call. = FALSE)
    }
    if (!is.null(mzLabels) && !is.null(metaboliteLabels)) {
        stop("Choose mzLabels or metaboliteLabels, not both.", call. = FALSE)
    }
    grouping <- groupBy %||% splitBy
    if (is.null(grouping)) {
        groups <- rep("Sample mean", ncol(data))
    } else {
        if (length(grouping) != 1L || !grouping %in% colnames(SummarizedExperiment::colData(data))) {
            stop("Grouping column was not found in colData.", call. = FALSE)
        }
        groups <- as.character(SummarizedExperiment::colData(data)[[grouping]])
        if (anyNA(groups)) stop("Grouping contains missing values.", call. = FALSE)
    }
    selected <- integer()
    if (!is.null(mzLabels)) {
        if (!is.numeric(mzLabels) || any(!is.finite(mzLabels))) {
            stop("mzLabels must be finite numeric masses.", call. = FALSE)
        }
        matched_ids <- findNearestMZ(data, mzLabels, altExp = altExp, ppm = ppm)
        selected <- match(matched_ids, rownames(expression))
    }
    if (!is.null(metaboliteLabels)) {
        selected <- unique(unlist(lapply(metaboliteLabels, function(metabolite) {
            rows <- searchAnnotations(data, metabolite, altExp = altExp,
                searchExact = TRUE,
                columnName = annotationColumn
            )
            if (!nrow(rows)) stop("No annotation for: ", metabolite, call. = FALSE)
            match(rows$mz_names, rownames(expression))
        })))
    }
    labels <- rep(NA_character_, nrow(expression))
    if (length(selected)) {
        if (labelAnnotations) {
            if (is.null(annotationColumn) || !annotationColumn %in% names(metadata)) {
                stop(
                    "Annotation column was not found in rowData.",
                    call. = FALSE
                )
            }
            labels[selected] <- as.character(metadata[[annotationColumn]][selected])
            if (!is.null(nlabelsToShow)) {
                labels[selected] <- labels_to_show(labels[selected], n = nlabelsToShow)
            }
        } else {
            labels[selected] <- paste0(
                "m/z ",
                format(round(masses[selected], 4), trim = TRUE, scientific = FALSE)
            )
        }
    }
    frames <- lapply(unique(groups), function(group) {
        data.frame(
            mass = masses, intensity = as.numeric(Matrix::rowMeans(
                expression[, groups == group, drop = FALSE]
            )),
            variable = group, annotation = labels
        )
    })
    frame <- do.call(rbind, frames)
    if (any(!is.finite(frame$intensity))) stop("Expression must be finite.", call. = FALSE)
    if (!is.null(massRange)) {
        if (length(massRange) != 2L || any(!is.finite(massRange)) || diff(massRange) < 0) {
            stop(
                "massRange must contain increasing finite limits.",
                call. = FALSE
            )
        }
        frame <- frame[frame$mass >= massRange[1L] & frame$mass <= massRange[2L], ]
    }
    annotations <- frame[!is.na(frame$annotation), , drop = FALSE]
    if (is.null(splitBy)) {
        annotations <- annotations[order(annotations$mass, -annotations$intensity), ]
        annotations <- annotations[!duplicated(annotations$mass), ]
    }
    plot <- ggplot2::ggplot(
        frame,
        ggplot2::aes(
            x = .data$mass,
            y = .data$intensity,
            colour = .data$variable
        )
    ) +
        ggplot2::geom_line() +
        ggplot2::theme_classic() +
        ggplot2::labs(x = xlab, y = ylab, colour = grouping %||% "Group")
    if (nrow(annotations)) {
        plot <- plot + ggplot2::geom_text(
            data = annotations, ggplot2::aes(label = .data$annotation), size = labelCex,
            vjust = labelAdj, hjust = labelOffset, colour = labelCol
        )
    }
    if (!is.null(splitBy)) plot <- plot + ggplot2::facet_wrap(~variable, ncol = 1, scales = "free_y")
    if (!is.null(cols)) plot <- plot + ggplot2::scale_colour_manual(values = cols)
    if (!is.null(yLim)) plot <- plot + ggplot2::coord_cartesian(ylim = yLim)
    plot
}


#' Compare two spatial features in 3D
#'
#' Expression comes from the primary or alternative experiment; numeric
#' colData columns can also be plotted. Coordinates and images use
#' SpatialExperiment accessors. Only one sample is displayed at a time.
#' @param data A SpatialExperiment or aligned Cardinal experiment.
#' @param features One or two feature IDs or numeric colData column names.
#'   A single feature is repeated for comparison across two experiments.
#' @param modalities One or two primary (`"main"`) / `altExp` names. See
#'   [experimentAccess].
#' @param assayNames One or two expression assay names.
#'   See [experimentAccess] for the experiment/matrix distinction.
#' @param betweenLayerHeight Distance between layers.
#' @param names Optional layer labels.
#' @param size Marker size.
#' @param colPalette One or two Plotly colour palettes.
#' @param xAxisLabel,yAxisLabel,zAxisLabel Axis labels.
#' @param showXTicks,showYTicks,showZTicks Show axis tick labels.
#' @param showImage Optional image ID from imgData.
#' @param plotHeight,plotWidth Widget dimensions.
#' @param downscaleImage Optional positive integer raster sampling stride.
#' @param sampleId Sample ID; required when data contains multiple samples.
#' @return A Plotly widget.
#' @seealso [plotSpatialFeature()], [spatialMZPlot()],
#'   [interactiveSpatialPlot()]
#' @export
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' if (requireNamespace("plotly", quietly = TRUE)) {
#'     plot3DFeature(spe,
#'         features = c("GENE1", "ion1"),
#'         modalities = c("transcriptome", "main")
#'     )
#' }
plot3DFeature <- function(
    data, features, modalities = c("transcriptome", "main"), assayNames = "counts",
    betweenLayerHeight = 100, names = NULL, size = 3, colPalette = "Reds",
    xAxisLabel = "x", yAxisLabel = "y", zAxisLabel = "z",
    showXTicks = FALSE, showYTicks = FALSE, showZTicks = FALSE,
    showImage = NULL, plotHeight = 800, plotWidth = 1500,
    downscaleImage = NULL, sampleId = NULL
) {
    .requireSuggested("plotly")
    data <- .nativeSingleSample(data, sampleId)
    arguments <- list(features, modalities, assayNames, colPalette)
    if (any(!lengths(arguments) %in% c(1L, 2L))) {
        stop(
            "Supply one or two features, modalities, assay names and palettes.",
            call. = FALSE
        )
    }
    features <- rep(features, length.out = 2L)
    modalities <- rep(modalities, length.out = 2L)
    assayNames <- rep(assayNames, length.out = 2L)
    palettes <- rep(as.list(colPalette), length.out = 2L)
    if (!is.null(names) && !length(names) %in% c(1L, 2L)) {
        stop("Supply one or two layer labels.", call. = FALSE)
    }
    labels <- if (is.null(names)) {
        paste(features, modalities, sep = " | ")
    } else {
        rep(names, length.out = 2L)
    }
    coordinates <- .nativeCoordinates(data)
    metadata <- .cellMetadata(data)
    plot <- plotly::plot_ly(height = plotHeight, width = plotWidth)
    for (i in seq_len(2L)) {
        if (features[i] %in% colnames(metadata)) {
            values <- metadata[[features[i]]]
        } else {
            expression <- .nativeExpression(data, modalities[i], assayNames[i])
            if (!features[i] %in% rownames(expression)) stop("Unknown feature: ", features[i], call. = FALSE)
            values <- as.numeric(expression[features[i], ])
        }
        if (!is.numeric(values) || any(!is.finite(values))) {
            stop("Features must contain finite numeric values.", call. = FALSE)
        }
        plot <- plotly::add_trace(plot,
            x = coordinates$x, y = coordinates$y,
            z = rep((2L - i) * betweenLayerHeight, nrow(coordinates)),
            text = coordinates$cell, type = "scatter3d", mode = "markers",
            name = labels[i], marker = list(
                color = values, size = size,
                colorscale = palettes[[i]], showscale = TRUE,
                colorbar = list(x = (i - 1L) * 1.1, title = list(text = labels[i]))
            )
        )
    }
    if (!is.null(showImage)) {
        image <- .nativeImage(data, showImage, unique(data$sample_id))
        stride <- downscaleImage %||% 1L
        if (length(stride) != 1L || !is.finite(stride) || stride < 1 || stride != floor(stride)) {
            stop("downscaleImage must be a positive integer.", call. = FALSE)
        }
        rows <- seq.int(1L, nrow(image$raster), by = stride)
        columns <- seq.int(1L, ncol(image$raster), by = stride)
        # Match the row-major colour vector returned by the raster subset.
        grid <- expand.grid(column = columns, row = rows)
        colours <- as.vector(image$raster[rows, columns, drop = FALSE])
        plot <- plotly::add_trace(plot,
            x = (grid$column - 0.5) / image$scaleFactor,
            y = (grid$row - 0.5) / image$scaleFactor,
            z = rep(-betweenLayerHeight, nrow(grid)),
            type = "scatter3d", mode = "markers", name = showImage,
            marker = list(color = colours, size = size, showscale = FALSE)
        )
    }
    plotly::layout(plot, scene = list(
        aspectmode = "data",
        xaxis = list(title = xAxisLabel, showticklabels = showXTicks),
        yaxis = list(
            title = yAxisLabel, showticklabels = showYTicks,
            autorange = "reversed"
        ),
        zaxis = list(title = zAxisLabel, showticklabels = showZTicks)
    ))
}


#' Interactively inspect mass windows in a spatial experiment
#'
#' The app sums every measured feature within the selected mass window without
#' changing the input assays or annotations. The mass-axis controls use rowData
#' masses, never mean intensities. No browser is launched by this function.
#' @param obj A SpatialExperiment or aligned Cardinal experiment.
#' @param altExp Alternative experiment name, or `NULL` (default) / `"main"`
#'   for the primary experiment. See [experimentAccess].
#' @param assayName Expression assay.
#'   See [experimentAccess] for the experiment/matrix distinction.
#' @param image Optional image ID from imgData.
#' @param sampleId Optional sample ID. NULL displays separate sample panels.
#' @return A Shiny application object; use shiny::runApp to launch.
#' @seealso [spatialMZPlot()], [imageMZPlot()], [massIntensityPlot()]
#' @export
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' if (requireNamespace("shiny", quietly = TRUE) &&
#'     requireNamespace("plotly", quietly = TRUE)) {
#'     app <- interactiveSpatialPlot(spe)
#'     if (interactive()) shiny::runApp(app)
#' }
interactiveSpatialPlot <- function(
    obj, altExp = NULL, assayName = "counts",
    image = NULL, sampleId = NULL
) {
    .requireSuggested("shiny")
    .requireSuggested("plotly")
    obj <- if (is.null(sampleId)) {
        .nativeSpatialObject(obj)
    } else {
        .nativeSingleSample(obj, sampleId)
    }
    expression <- .nativeExpression(obj, altExp, assayName)
    masses <- .massValues(.featureMetadata(obj, altExp), rownames(expression))
    if (!length(masses)) stop("No features to plot.", call. = FALSE)
    means <- as.numeric(Matrix::rowMeans(expression))
    if (any(!is.finite(means))) stop("Expression must be finite.", call. = FALSE)
    centre <- stats::median(masses)
    width <- max(diff(range(masses)) / 100, 0.001)
    ui <- shiny::fluidPage(
        shiny::titlePanel("Interactive Spatial Intensity Plot"),
        shiny::sidebarLayout(
            shiny::sidebarPanel(
                shiny::numericInput("curve_center", "m/z value",
                    value = centre,
                    min = min(masses), max = max(masses)
                ),
                shiny::radioButtons("bin_mode", "Window units",
                    choices = c("Absolute (m/z)" = "mz", "Relative (ppm)" = "ppm"),
                    selected = "mz"
                ),
                shiny::numericInput(
                    "curve_width",
                    "Half-width",
                    value = width,
                    min = 0
                ),
                shiny::numericInput(
                    "spot_size",
                    "Point size",
                    value = 1.6,
                    min = 0
                ),
                shiny::numericInput(
                    "x_min",
                    "Minimum m/z",
                    value = min(masses)
                ),
                shiny::numericInput("x_max", "Maximum m/z", value = max(masses))
            ),
            shiny::mainPanel(
                plotly::plotlyOutput("plot"),
                shiny::verbatimTextOutput("selected_indices"),
                shiny::plotOutput("spatial_plot")
            )
        )
    )
    server <- function(input, output, session) {
        window <- shiny::reactive({
            shiny::req(
                input$curve_center,
                !is.null(input$curve_width),
                input$bin_mode
            )
            .mzWindow(input$curve_center, input$curve_width, input$bin_mode)
        })
        selectedRows <- shiny::reactive({
            bounds <- window()
            which(masses >= bounds[1L] & masses <= bounds[2L])
        })
        selectedValues <- shiny::reactive({
            as.numeric(Matrix::colSums(expression[selectedRows(), , drop = FALSE]))
        })
        output$plot <- plotly::renderPlotly({
            bounds <- window()
            plot <- plotly::plot_ly(
                x = masses,
                y = means,
                type = "bar",
                name = "Mean intensity"
            )
            plotly::layout(plot,
                xaxis = list(title = "m/z", range = c(input$x_min, input$x_max)),
                yaxis = list(title = "Mean intensity"),
                shapes = list(list(
                    type = "rect", x0 = bounds[1L], x1 = bounds[2L],
                    y0 = 0, y1 = 1, yref = "paper", fillcolor = "lightblue",
                    opacity = 0.3, line = list(width = 0)
                ))
            )
        })
        output$selected_indices <- shiny::renderText({
            if (!length(selectedRows())) {
                return("No features in this mass window.")
            }
            paste(
                "Selected features:",
                paste(rownames(expression)[selectedRows()], collapse = ", ")
            )
        })
        output$spatial_plot <- shiny::renderPlot({
            shiny::validate(shiny::need(
                length(selectedRows()) > 0,
                "No selected features."
            ))
            values <- matrix(selectedValues(),
                nrow = 1L,
                dimnames = list(
                    paste0("m/z ", input$curve_center, " window"),
                    colnames(obj)
                )
            )
            .plotNativeExpression(
                obj,
                values,
                images = image,
                pointSize = input$spot_size
            )
        })
    }
    shiny::shinyApp(ui, server)
}

.mzWindow <- function(centre, width, units) {
    if (length(centre) != 1L || !is.finite(centre) || length(width) != 1L ||
        !is.finite(width) || width < 0 || !units %in% c("mz", "ppm")) {
        stop(
            "Supply a finite m/z centre and non-negative window width.",
            call. = FALSE
        )
    }
    if (units == "ppm") {
        if (centre <= 0) stop("ppm windows require a positive mass.", call. = FALSE)
        width <- width * centre * 1e-6
    }
    c(centre - width, centre + width)
}
