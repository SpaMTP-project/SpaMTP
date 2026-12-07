.requireExperiment <- function(object, class = "SummarizedExperiment") {
    if (!methods::is(object, class)) {
        if (inherits(object, "Seurat")) {
            stop(
                "Use a ", class, ". Convert Seurat input explicitly with ",
                "seuratToSpatialExperiment() or seuratToSingleCellExperiment() first.",
                call. = FALSE
            )
        }
        if (is.matrix(object) || inherits(object, "Matrix") ||
            methods::is(object, "DelayedArray")) {
            stop(
                "Expected a ", class, " container, not a bare matrix.",
                call. = FALSE
            )
        }
        stop(
            "Use a ", class, ". Convert Seurat input explicitly with ",
            "seuratToSpatialExperiment() or seuratToSingleCellExperiment() first.",
            call. = FALSE
        )
    }
    invisible(TRUE)
}

.isSummarizedExperiment <- function(object) {
    inherits(object, "SummarizedExperiment")
}

.experimentForAssay <- function(object, assay = NULL, argName = "altExp") {
    .requireExperiment(object)
    if (is.null(assay)) return(object)
    .validateAssayName(assay, argName)
    alternatives <- if (inherits(object, "SingleCellExperiment")) {
        SingleCellExperiment::altExpNames(object)
    } else {
        character()
    }
    if (!is.null(assay) && assay %in% alternatives) {
        return(SingleCellExperiment::altExp(object, assay))
    }
    primary <- c("main", "primary", "Spatial", "SPM")
    if (inherits(object, "SingleCellExperiment")) {
        primary <- c(primary, SingleCellExperiment::mainExpName(object))
    }
    if (!is.null(assay) && !assay %in% primary) {
        assay_hint <- if (assay %in% SummarizedExperiment::assayNames(object)) {
            paste0(
                " (`", assay, "` is an expression assay, not an altExp; ",
                "use `assayName = \"", assay, "\"`.)"
            )
        } else {
            ""
        }
        stop(
            "Unknown alternative experiment `", assay, "`. Use `NULL` (or ",
            "`\"main\"`) for the primary experiment, or an `altExp` name: ",
            paste(alternatives, collapse = ", "), ".", assay_hint,
            call. = FALSE
        )
    }
    object
}

.replaceExperiment <- function(object, experiment, assay = NULL) {
    if (!is.null(assay) && inherits(object, "SingleCellExperiment") &&
        assay %in% SingleCellExperiment::altExpNames(object)) {
        SingleCellExperiment::altExp(object, assay) <- experiment
        return(object)
    }
    experiment
}

.alignMetadata <- function(value, target, what) {
    value <- S4Vectors::DataFrame(value)
    identifiers <- rownames(value)
    if (is.null(identifiers) ||
        identical(identifiers, as.character(seq_len(nrow(value))))) {
        if (nrow(value) != length(target)) {
            stop(
                what,
                " must contain one row for every identifier.",
                call. = FALSE
            )
        }
        rownames(value) <- target
    } else if (anyDuplicated(identifiers) ||
        !setequal(identifiers, target)) {
        stop(
            what,
            " row names must match the object identifiers.",
            call. = FALSE
        )
    }
    value[target, , drop = FALSE]
}

.nativeSpatialObject <- function(object) {
    if (methods::is(object, "MSImagingExperiment")) {
        return(asSpatialExperiment(object))
    }
    if (!methods::is(object, "SpatialExperiment")) {
        stop(
            "Use a SpatialExperiment or aligned MSImagingExperiment; convert ",
            "Seurat input explicitly with seuratToSpatialExperiment().",
            call. = FALSE
        )
    }
    object
}

.cellMetadata <- function(object) {
    .requireExperiment(object)
    as.data.frame(SummarizedExperiment::colData(object), optional = TRUE)
}

.setCellMetadata <- function(object, value) {
    .requireExperiment(object)
    if (is.null(colnames(object))) {
        value <- S4Vectors::DataFrame(value)
        if (nrow(value) != ncol(object)) {
            stop("Cell metadata must contain one row per observation.", call. = FALSE)
        }
    } else {
        value <- .alignMetadata(value, colnames(object), "Cell metadata")
    }
    existing <- SummarizedExperiment::colData(object)
    for (column in colnames(value)) {
        existing[[column]] <- value[[column]]
    }
    SummarizedExperiment::colData(object) <- existing
    object
}

.featureMetadata <- function(object, assay = NULL) {
    experiment <- .experimentForAssay(object, assay)
    as.data.frame(SummarizedExperiment::rowData(experiment), optional = TRUE)
}

.setFeatureMetadata <- function(object, value, assay = NULL) {
    experiment <- .experimentForAssay(object, assay)
    SummarizedExperiment::rowData(experiment) <-
        .alignMetadata(value, rownames(experiment), "Feature metadata")
    .replaceExperiment(object, experiment, assay)
}

# Mutate only named columns on colData/rowData without round-tripping
# untouched columns (such as CharacterList, nested DataFrame, or mcols)
# through base as.data.frame().
.updateColData <- function(object, columns, drop = character()) {
    .requireExperiment(object)
    existing <- SummarizedExperiment::colData(object)
    for (column in names(columns)) {
        value <- columns[[column]]
        if (length(value) != ncol(object)) {
            stop(
                "Cell metadata must contain one value per observation.",
                call. = FALSE
            )
        }
        existing[[column]] <- value
    }
    for (column in intersect(drop, colnames(existing))) {
        existing[[column]] <- NULL
    }
    SummarizedExperiment::colData(object) <- existing
    object
}

.updateRowData <- function(object, columns, assay = NULL, drop = character()) {
    experiment <- .experimentForAssay(object, assay)
    existing <- SummarizedExperiment::rowData(experiment)
    for (column in names(columns)) {
        value <- columns[[column]]
        if (length(value) != nrow(experiment)) {
            stop(
                "Feature metadata must contain one value per feature.",
                call. = FALSE
            )
        }
        existing[[column]] <- value
    }
    for (column in intersect(drop, colnames(existing))) {
        existing[[column]] <- NULL
    }
    SummarizedExperiment::rowData(experiment) <- existing
    .replaceExperiment(object, experiment, assay)
}

.assayData <- function(object, assay = NULL, layer = "counts") {
    .validateAssayName(layer, "layer")
    experiment <- .experimentForAssay(object, assay)
    available <- SummarizedExperiment::assayNames(experiment)
    if (!layer %in% available) {
        alt_hint <- if (is.null(assay) &&
            inherits(object, "SingleCellExperiment") &&
            length(layer) == 1L &&
            layer %in% SingleCellExperiment::altExpNames(object)) {
            paste0(
                " (`", layer,
                "` is an altExp; use `altExp = \"", layer, "\"`.)"
            )
        } else {
            ""
        }
        stop(
            "Assay `", paste(layer, collapse = ", "), "` was not found. Available assays: ",
            paste(available, collapse = ", "), ".", alt_hint,
            call. = FALSE
        )
    }
    SummarizedExperiment::assay(experiment, layer)
}

.setAssayData <- function(object, value, assay = NULL, layer = "counts") {
    .validateAssayName(layer, "layer")
    experiment <- .experimentForAssay(object, assay)
    SummarizedExperiment::assay(experiment, layer) <- value
    .replaceExperiment(object, experiment, assay)
}

.validateAssayName <- function(value, argument) {
    if (!is.character(value) || !is.null(dim(value)) || length(value) != 1L ||
        is.na(value) || !nzchar(value)) {
        stop(argument, " must be one non-empty character name.", call. = FALSE)
    }
    invisible(TRUE)
}

.assayNames <- function(object) {
    .requireExperiment(object)
    SummarizedExperiment::assayNames(object)
}

.storedDataNames <- function(object) {
    .requireExperiment(object)
    names(S4Vectors::metadata(object))
}

.storedData <- function(object, name) {
    .requireExperiment(object)
    S4Vectors::metadata(object)[[name]]
}

.setStoredData <- function(object, name, value) {
    .requireExperiment(object)
    metadata <- S4Vectors::metadata(object)
    metadata[[name]] <- value
    S4Vectors::metadata(object) <- metadata
    object
}

.parseNumeric <- function(x) {
    if (is.null(x)) return(numeric())
    if (is.numeric(x) && !is.complex(x)) return(as.double(x))
    if (is.logical(x)) return(rep(NA_real_, length(x)))
    s <- trimws(as.character(x))
    out <- rep(NA_real_, length(s))
    num <- !is.na(s) & grepl(
        "^[+-]?([0-9]+([.][0-9]*)?|[.][0-9]+)([eE][+-]?[0-9]+)?$",
        s
    )
    if (any(num)) out[num] <- as.numeric(s[num])
    pos_inf <- !is.na(s) & s %in% c("Inf", "+Inf")
    neg_inf <- !is.na(s) & s == "-Inf"
    if (any(pos_inf)) out[pos_inf] <- Inf
    if (any(neg_inf)) out[neg_inf] <- -Inf
    out
}

.parseInteger <- function(x) {
    val <- .parseNumeric(x)
    bad <- is.na(val) | !is.finite(val) | val != floor(val) |
        abs(val) > .Machine$integer.max
    out <- rep(NA_integer_, length(val))
    if (any(!bad)) out[!bad] <- as.integer(val[!bad])
    out
}
