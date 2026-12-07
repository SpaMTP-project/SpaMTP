#' Convert an object to a SpatialExperiment
#'
#' `asSpatialExperiment()` is the Bioconductor-native conversion entry point
#' used by SpaMTP. Continuous or unaligned raw spectra should remain in a
#' Cardinal `MSImagingArrays` or `MSImagingExperiment`; conversion is intended
#' for data with a
#' common feature-by-pixel matrix, typically after peak alignment or binning.
#'
#' @param x An object to convert.
#' @param coordinates Column names in `colData(x)` containing x/y coordinates
#'   when converting a `SummarizedExperiment`.
#' @param ... Arguments passed to the class-specific method.
#'
#' @return A `SpatialExperiment`.
#' @seealso [asCardinal()], [cardinalToSpatialExperiment()],
#'   [seuratToSpatialExperiment()], [experimentAccess]
#' @importClassesFrom Cardinal MSImagingArrays MSImagingExperiment
#' @importClassesFrom SpatialExperiment SpatialExperiment
#' @importClassesFrom SingleCellExperiment SingleCellExperiment
#' @importClassesFrom SummarizedExperiment SummarizedExperiment
#' @export
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' msi <- spatialExperimentToCardinal(spe)
#' asSpatialExperiment(msi)
methods::setGeneric(
    "asSpatialExperiment",
    function(x, ...) standardGeneric("asSpatialExperiment")
)

#' Convert a SpatialExperiment to a Cardinal experiment
#'
#' @details Cardinal `MSImagingExperiment` stores a single intensity matrix with
#'   sorted feature `mz` values, feature metadata, pixel metadata, coordinates,
#'   run identifiers, and `metadata()`. Fields that have no `MSImagingExperiment`
#'   representation — `reducedDims()`, `altExps()`, `colPairs()`, `rowPairs()`,
#'   and `imgData()` — are dropped during conversion. Unsorted m/z features are
#'   sorted ascending for Cardinal compatibility; the original ordering and
#'   dimnames are recorded in `metadata()` and restored automatically by
#'   [asSpatialExperiment()] / [cardinalToSpatialExperiment()] when dimensions
#'   and masses remain unchanged.
#'
#' @param x An object to convert.
#' @param ... Arguments passed to the class-specific method.
#'
#' @return A Cardinal `MSImagingExperiment`, or unchanged `MSImagingArrays`
#'   input.
#' @seealso [asSpatialExperiment()], [spatialExperimentToCardinal()],
#'   [binSpaMTP()]
#' @export
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' asCardinal(spe)
methods::setGeneric(
    "asCardinal",
    function(x, ...) standardGeneric("asCardinal")
)

.requireOptionalPackage <- function(package, purpose) {
    if (!requireNamespace(package, quietly = TRUE)) {
        stop(
            "Package `", package, "` is required to ", purpose,
            ". Install it with BiocManager::install(\"", package, "\").",
            call. = FALSE
        )
    }
}

.massValues <- function(rowData, featureNames = NULL) {
    rowData <- as.data.frame(rowData)
    for (column in c("mz", "raw_mz")) {
        if (column %in% colnames(rowData)) {
            values <- .parseNumeric(rowData[[column]])
            if (length(values) && all(is.finite(values))) {
                return(values)
            }
        }
    }
    values <- .parseNumeric(sub("^mz-", "", featureNames))
    if (!length(values) || any(!is.finite(values))) {
        stop(
            "Feature m/z values must be stored in `rowData(x)$mz`, ",
            "`rowData(x)$raw_mz`, or feature names beginning with `mz-`.",
            call. = FALSE
        )
    }
    values
}

.pixelNamesFromCardinal <- function(x, coordinates) {
    identifiers <- paste(coordinates[, "x"], coordinates[, "y"], sep = "_")
    runs <- as.character(Cardinal::run(x))
    if (length(unique(runs)) > 1L) {
        identifiers <- paste(identifiers, runs, sep = "-")
    }
    make.unique(identifiers)
}

#' Convert an aligned Cardinal experiment to SpatialExperiment
#'
#' The intensity matrix is stored as an assay, Cardinal `featureData()` becomes
#' `rowData()`, `pixelData()` becomes `colData()`, and `coord()` becomes
#' `spatialCoords()`. This conversion materialises a matter-backed intensity
#' matrix; raw continuous data should be binned with Cardinal before conversion.
#'
#' @param x A Cardinal `MSImagingExperiment` with a shared feature axis.
#' @param assayName Name of the assay in the returned object. When `NULL`
#'   (default), restores the source assay name recorded by [asCardinal()] /
#'   [spatialExperimentToCardinal()], or `"counts"` for fresh Cardinal objects.
#' @param materialize Whether a non-matrix Cardinal assay may be materialised.
#'
#' @return A `SpatialExperiment`.
#' @seealso [asSpatialExperiment()], [spatialExperimentToCardinal()],
#'   [asCardinal()]
#' @export
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' msi <- spatialExperimentToCardinal(spe)
#' converted <- cardinalToSpatialExperiment(msi)
#' dim(converted)
cardinalToSpatialExperiment <- function(
    x,
    assayName = NULL,
    materialize = TRUE
) {
    if (methods::is(x, "MSImagingArrays")) {
        stop("Unaligned MSImagingArrays must be binned first with binSpaMTP() or Cardinal::bin().",
            call. = FALSE
        )
    }
    if (!methods::is(x, "MSImagingExperiment")) {
        stop("`x` must be a Cardinal MSImagingExperiment.", call. = FALSE)
    }
    meta <- S4Vectors::metadata(x)
    roundtrip <- meta$.spamtp_roundtrip
    meta$.spamtp_roundtrip <- NULL
    if (is.null(assayName)) {
        assayName <- if (is.list(roundtrip) && !is.null(roundtrip$assay_name)) {
            roundtrip$assay_name
        } else {
            "counts"
        }
    }
    .validateAssayName(assayName, "assayName")

    x <- Cardinal::process(x, verbose = FALSE)
    spectra <- Cardinal::spectra(x)
    if (!is.matrix(spectra) && !inherits(spectra, "Matrix") &&
        !.isDelayed(spectra)) {
        if (!isTRUE(materialize)) {
            stop(
                "The Cardinal intensity data are file-backed. Bin the data in Cardinal ",
                "or set `materialize = TRUE` explicitly before conversion.",
                call. = FALSE
            )
        }
        spectra <- as.matrix(spectra)
    }

    featureData <- as.data.frame(Cardinal::featureData(x))
    pixelData <- as.data.frame(Cardinal::pixelData(x))
    uid_col <- if (".spamtp_pixel_uid" %in% colnames(pixelData)) {
        as.integer(pixelData[[".spamtp_pixel_uid"]])
    } else {
        NULL
    }
    if (!isTRUE(roundtrip$had_pixel_uid) && ".spamtp_pixel_uid" %in% colnames(pixelData)) {
        pixelData[[".spamtp_pixel_uid"]] <- NULL
    }
    coordinates <- as.matrix(Cardinal::coord(x))
    if (!all(c("x", "y") %in% colnames(coordinates))) {
        stop(
            "Cardinal coordinates must contain `x` and `y` columns.",
            call. = FALSE
        )
    }
    coordinates <- coordinates[, c("x", "y"), drop = FALSE]
    mz <- .massValues(featureData, rownames(spectra))

    runs <- as.character(Cardinal::run(x))
    if (!length(runs)) {
        runs <- rep("sample01", ncol(spectra))
    }

    pix_idx <- NULL
    if (!is.null(uid_col) && is.list(roundtrip) &&
        length(uid_col) == ncol(spectra) &&
        !anyNA(uid_col) &&
        length(roundtrip$colnames) > 0L &&
        all(uid_col >= 1L & uid_col <= length(roundtrip$colnames))) {
        pix_idx <- uid_col
    } else if (is.list(roundtrip) &&
        length(roundtrip$coord_x) > 0L &&
        length(roundtrip$coord_x) == length(roundtrip$coord_y) &&
        length(roundtrip$coord_x) == length(roundtrip$runs)) {
        rt_pix_keys <- paste(
            as.numeric(roundtrip$coord_x),
            as.numeric(roundtrip$coord_y),
            as.character(roundtrip$runs),
            sep = "\r"
        )
        cur_pix_keys <- paste(
            as.numeric(coordinates[, "x"]),
            as.numeric(coordinates[, "y"]),
            runs,
            sep = "\r"
        )
        if (identical(cur_pix_keys, rt_pix_keys)) {
            pix_idx <- seq_along(cur_pix_keys)
        } else {
            rt_ranked_keys <- make.unique(rt_pix_keys, sep = "\r#")
            cur_ranked_keys <- make.unique(cur_pix_keys, sep = "\r#")
            matched_pix <- match(cur_ranked_keys, rt_ranked_keys)
            if (!anyNA(matched_pix) && !anyDuplicated(matched_pix)) {
                pix_idx <- matched_pix
            }
        }
    }
    pixelNames <- if (!is.null(pix_idx) &&
        !is.null(roundtrip$colnames) &&
        length(roundtrip$colnames) == length(roundtrip$coord_x)) {
        make.unique(roundtrip$colnames[pix_idx])
    } else {
        .pixelNamesFromCardinal(x, coordinates)
    }

    feat_idx <- NULL
    if (is.list(roundtrip)) {
        is_full_sorted <- identical(as.integer(roundtrip$nrow), nrow(spectra)) &&
            length(roundtrip$order) == nrow(spectra) &&
            length(roundtrip$mz_sorted) == nrow(spectra) &&
            isTRUE(all.equal(as.numeric(mz), as.numeric(roundtrip$mz_sorted), tolerance = 1e-12))
        if (is_full_sorted) {
            inv_order <- order(roundtrip$order)
            if (!identical(inv_order, seq_len(nrow(spectra)))) {
                spectra <- spectra[inv_order, , drop = FALSE]
                featureData <- featureData[inv_order, , drop = FALSE]
                mz <- mz[inv_order]
            }
            feat_idx <- seq_len(nrow(spectra))
        } else if (length(roundtrip$mz_orig) > 0L &&
            !anyDuplicated(roundtrip$mz_orig) &&
            !anyDuplicated(mz)) {
            matched_feat <- match(as.numeric(mz), as.numeric(roundtrip$mz_orig))
            if (anyNA(matched_feat)) {
                matched_feat <- vapply(as.numeric(mz), function(m) {
                    hits <- which(abs(as.numeric(roundtrip$mz_orig) - m) <= 1e-12)
                    if (length(hits) == 1L) hits else NA_integer_
                }, integer(1))
            }
            if (!anyNA(matched_feat) && !anyDuplicated(matched_feat)) {
                if (length(matched_feat) == length(roundtrip$mz_orig) &&
                    setequal(matched_feat, seq_along(roundtrip$mz_orig))) {
                    inv_perm <- order(matched_feat)
                    if (!identical(inv_perm, seq_len(nrow(spectra)))) {
                        spectra <- spectra[inv_perm, , drop = FALSE]
                        featureData <- featureData[inv_perm, , drop = FALSE]
                        mz <- mz[inv_perm]
                    }
                    feat_idx <- seq_len(nrow(spectra))
                } else {
                    feat_idx <- matched_feat
                }
            }
        }
    }

    orig_feat_len <- length(roundtrip$mz_orig %||% roundtrip$mz_sorted)
    featureNames <- if (!is.null(feat_idx) &&
        !is.null(roundtrip$rownames) &&
        length(roundtrip$rownames) == orig_feat_len) {
        roundtrip$rownames[feat_idx]
    } else {
        make.unique(paste0("mz-", format(mz, digits = 15, trim = TRUE)))
    }

    if (is.list(roundtrip)) {
        drop_pixel_cols <- setdiff(c("x", "y", "run"), roundtrip$coldata_had %||% character())
        pixelData <- pixelData[, setdiff(colnames(pixelData), drop_pixel_cols), drop = FALSE]
        if (!"mz" %in% colnames(featureData)) {
            featureData$mz <- mz
        }
        if (!is.null(feat_idx)) {
            if ("raw_mz" %in% (roundtrip$rowdata_had %||% character()) &&
                !"raw_mz" %in% colnames(featureData)) {
                featureData$raw_mz <- mz
            }
            if ("mz_names" %in% (roundtrip$rowdata_had %||% character()) &&
                !"mz_names" %in% colnames(featureData)) {
                featureData$mz_names <- if (!is.null(roundtrip$orig_mz_names)) {
                    roundtrip$orig_mz_names[feat_idx]
                } else {
                    featureNames
                }
            }
        } else {
            if (!"raw_mz" %in% colnames(featureData)) {
                featureData$raw_mz <- mz
            }
            if (!"mz_names" %in% colnames(featureData)) {
                featureData$mz_names <- featureNames
            }
        }
    } else {
        if (!"mz" %in% colnames(featureData)) {
            featureData$mz <- mz
        }
        if (!"raw_mz" %in% colnames(featureData)) {
            featureData$raw_mz <- mz
        }
        if (!"mz_names" %in% colnames(featureData)) {
            featureData$mz_names <- featureNames
        }
    }

    rownames(spectra) <- featureNames
    colnames(spectra) <- pixelNames
    rownames(featureData) <- featureNames
    rownames(pixelData) <- pixelNames
    rownames(coordinates) <- pixelNames

    object <- SpatialExperiment::SpatialExperiment(
        assays = stats::setNames(list(spectra), assayName),
        rowData = S4Vectors::DataFrame(featureData),
        colData = S4Vectors::DataFrame(pixelData),
        spatialCoords = coordinates,
        sample_id = runs,
        metadata = meta
    )
    S4Vectors::metadata(object)$spamtp_source <- list(
        class = "MSImagingExperiment",
        converted = Sys.time()
    )
    object
}

#' @rdname asSpatialExperiment
#' @export
methods::setMethod(
    "asSpatialExperiment",
    "MSImagingExperiment",
    function(x, ...) cardinalToSpatialExperiment(x, ...)
)

#' @rdname asSpatialExperiment
#' @export
methods::setMethod(
    "asSpatialExperiment", "MSImagingArrays",
    function(x, ...) cardinalToSpatialExperiment(x, ...)
)

#' @rdname asSpatialExperiment
#' @export
methods::setMethod(
    "asSpatialExperiment",
    "SpatialExperiment",
    function(x, ...) {
        .checkDots(..., fn = "asSpatialExperiment", formalNames = "x")
        x
    }
)

#' @rdname asSpatialExperiment
#' @export
methods::setMethod(
    "asSpatialExperiment",
    "SummarizedExperiment",
    function(x, coordinates = c("x", "y"), ...) {
        .checkDots(
            ...,
            fn = "asSpatialExperiment",
            formalNames = c("x", "coordinates")
        )
        columnData <- as.data.frame(SummarizedExperiment::colData(x))
        if (length(coordinates) != 2L || anyNA(coordinates) || anyDuplicated(coordinates)) {
            stop(
                "coordinates must name two distinct x/y columns in colData.",
                call. = FALSE
            )
        }
        if (!all(coordinates %in% colnames(columnData))) {
            stop(
                "`colData(x)` must contain coordinate columns: ",
                paste(coordinates, collapse = ", "), ".",
                call. = FALSE
            )
        }
        samples <- if ("sample_id" %in% colnames(columnData)) {
            as.character(columnData$sample_id)
        } else {
            rep("sample01", ncol(x))
        }
        spatialCoordinates <- as.matrix(columnData[, coordinates, drop = FALSE])
        if (!is.numeric(spatialCoordinates) || any(!is.finite(spatialCoordinates))) {
            stop(
                "Coordinate columns must contain finite numeric values.",
                call. = FALSE
            )
        }
        colnames(spatialCoordinates) <- c("x", "y")
        object <- SpatialExperiment::SpatialExperiment(
            assays = SummarizedExperiment::assays(x),
            rowData = SummarizedExperiment::rowData(x),
            colData = SummarizedExperiment::colData(x),
            spatialCoords = spatialCoordinates,
            sample_id = samples,
            metadata = S4Vectors::metadata(x)
        )
        if (methods::is(x, "SingleCellExperiment")) {
            SingleCellExperiment::reducedDims(object) <- SingleCellExperiment::reducedDims(x)
            SingleCellExperiment::altExps(object) <- SingleCellExperiment::altExps(x)
            SingleCellExperiment::mainExpName(object) <- SingleCellExperiment::mainExpName(x)
            SingleCellExperiment::colPairs(object) <- SingleCellExperiment::colPairs(x)
            SingleCellExperiment::rowPairs(object) <- SingleCellExperiment::rowPairs(x)
        }
        object
    }
)

#' Convert a SpatialExperiment to Cardinal
#'
#' @details Cardinal `MSImagingExperiment` requires ascending feature `mz`
#'   values and does not represent `reducedDims()`, `altExps()`, `colPairs()`,
#'   `rowPairs()`, or `imgData()`, which are dropped during conversion. When
#'   input features are not sorted by `mz`, they are sorted ascending and the
#'   original permutation, dimnames, and `colData`/`rowData` column presence are
#'   recorded in `metadata(result)$.spamtp_roundtrip` so
#'   [cardinalToSpatialExperiment()] / [asSpatialExperiment()] restores them
#'   when converting back without changing dimensions or feature masses.
#'
#' @param x A `SpatialExperiment` containing aligned MSI features.
#' @param assayName Name of the assay to convert.
#'
#' @return A Cardinal `MSImagingExperiment`.
#' @seealso [asCardinal()], [cardinalToSpatialExperiment()],
#'   [asSpatialExperiment()]
#' @export
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' msi <- spatialExperimentToCardinal(spe)
#' Cardinal::mz(msi)
spatialExperimentToCardinal <- function(x, assayName = "counts") {
    if (!methods::is(x, "SpatialExperiment")) {
        stop("`x` must be a SpatialExperiment.", call. = FALSE)
    }
    assayNames <- SummarizedExperiment::assayNames(x)
    if (!assayName %in% assayNames) {
        stop(
            "Assay `", assayName, "` was not found. Available assays: ",
            paste(assayNames, collapse = ", "), ".",
            call. = FALSE
        )
    }
    featureData <- as.data.frame(SummarizedExperiment::rowData(x))
    pixelData <- as.data.frame(SummarizedExperiment::colData(x))
    coordinates <- as.data.frame(SpatialExperiment::spatialCoords(x))
    if (!all(c("x", "y") %in% colnames(coordinates))) {
        stop(
            "`spatialCoords(x)` must contain `x` and `y` columns.",
            call. = FALSE
        )
    }
    mz_before_sort <- .massValues(featureData, rownames(x))
    orig_rowdata_had <- intersect(c("mz", "raw_mz", "mz_names"), colnames(featureData))
    orig_mz_names <- if ("mz_names" %in% colnames(featureData)) {
        as.character(featureData$mz_names)
    } else {
        NULL
    }
    mz <- mz_before_sort
    ord <- if (is.unsorted(mz)) order(mz) else seq_along(mz)
    intensity <- SummarizedExperiment::assay(x, assayName)
    if (!identical(ord, seq_along(mz))) {
        mz <- mz[ord]
        featureData <- featureData[ord, , drop = FALSE]
        intensity <- intensity[ord, , drop = FALSE]
    }
    featureExtras <- featureData[setdiff(colnames(featureData), c("mz", "raw_mz"))]
    featureFrame <- do.call(
        Cardinal::MassDataFrame,
        c(list(mz = mz), as.list(featureExtras))
    )

    runs <- if ("sample_id" %in% colnames(pixelData)) {
        factor(pixelData$sample_id)
    } else if ("run" %in% colnames(pixelData)) {
        pixelData$run
    } else {
        factor(rep("run0", ncol(x)))
    }
    had_pixel_uid <- ".spamtp_pixel_uid" %in% colnames(pixelData)
    pixelExtras <- pixelData[
        setdiff(colnames(pixelData), c("x", "y", "run", "sample_id"))
    ]
    pixelExtras[[".spamtp_pixel_uid"]] <- seq_len(ncol(x))
    pixelFrame <- do.call(
        Cardinal::PositionDataFrame,
        c(
            list(coord = coordinates[, c("x", "y"), drop = FALSE], run = runs),
            as.list(pixelExtras)
        )
    )
    dimnames(intensity) <- NULL
    meta <- S4Vectors::metadata(x)
    meta$.spamtp_roundtrip <- list(
        assay_name = assayName,
        nrow = nrow(x),
        ncol = ncol(x),
        order = ord,
        mz_orig = as.numeric(mz_before_sort),
        mz_sorted = as.numeric(mz),
        rownames = rownames(x),
        colnames = colnames(x),
        coord_x = as.numeric(coordinates[, "x"]),
        coord_y = as.numeric(coordinates[, "y"]),
        runs = as.character(runs),
        coldata_had = intersect(c("x", "y", "run"), colnames(pixelData)),
        had_pixel_uid = had_pixel_uid,
        rowdata_had = orig_rowdata_had,
        orig_mz_names = orig_mz_names
    )
    Cardinal::MSImagingExperiment(
        spectraData = intensity,
        featureData = featureFrame,
        pixelData = pixelFrame,
        metadata = meta
    )
}

#' @rdname asCardinal
#' @export
methods::setMethod(
    "asCardinal",
    "SpatialExperiment",
    function(x, ...) spatialExperimentToCardinal(x, ...)
)

#' @rdname asCardinal
#' @export
methods::setMethod(
    "asCardinal",
    "MSImagingExperiment",
    function(x, ...) {
        .checkDots(..., fn = "asCardinal", formalNames = "x")
        x
    }
)

#' @rdname asCardinal
#' @export
methods::setMethod(
    "asCardinal", "MSImagingArrays",
    function(x, ...) {
        .checkDots(..., fn = "asCardinal", formalNames = "x")
        x
    }
)

methods::setAs(
    "MSImagingExperiment",
    "SpatialExperiment",
    function(from) cardinalToSpatialExperiment(from)
)

methods::setAs(
    "SpatialExperiment",
    "MSImagingExperiment",
    function(from) spatialExperimentToCardinal(from)
)

#' Store a paired transcriptome as an alternative experiment
#'
#' The transcriptome must contain the same spatial pixels as the metabolomics
#' object. It is stored with `SingleCellExperiment::altExp()` rather than as a
#' second Seurat assay.
#'
#' @param x A `SpatialExperiment` containing the primary MSI experiment.
#' @param transcriptome A dense, sparse, or `DelayedArray` matrix, or a
#'   `SummarizedExperiment` with matching columns.
#' @param name Name used in `altExpNames(x)`. Cannot be `"main"` or `"primary"`.
#' @param assayName Assay name used when `transcriptome` is a matrix.
#' @param overwrite Logical; replace an existing alternative experiment with the
#'   same `name` (default = `FALSE`).
#' @param ... Reserved for class-specific methods.
#'
#' @return The updated `SpatialExperiment`.
#' @seealso [mapSpatialOmics()], [multiOmicIntegration()], [experimentAccess]
#' @export
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' rna <- matrix(1:48, 2, dimnames = list(c("geneA", "geneB"), colnames(spe)))
#' paired <- addTranscriptome(spe, rna, name = "extraRNA")
#' SingleCellExperiment::altExpNames(paired)
methods::setGeneric(
    "addTranscriptome",
    function(
        x, transcriptome, name = "transcriptome", assayName = "counts",
        overwrite = FALSE, ...
    ) {
        standardGeneric("addTranscriptome")
    }
)

#' @rdname addTranscriptome
#' @export
methods::setMethod(
    "addTranscriptome",
    "SpatialExperiment",
    function(
        x, transcriptome, name = "transcriptome", assayName = "counts",
        overwrite = FALSE, ...
    ) {
        .checkDots(
            ...,
            fn = "addTranscriptome",
            formalNames = names(formals(addTranscriptome))
        )
        .validateAssayName(name, "name")
        if (name %in% c("main", "primary")) {
            stop(
                "`name` cannot use the reserved primary experiment alias `",
                name, "`.",
                call. = FALSE
            )
        }
        if (!is.logical(overwrite) || length(overwrite) != 1L || is.na(overwrite)) {
            stop("overwrite must be TRUE or FALSE.", call. = FALSE)
        }
        if (!isTRUE(overwrite) && name %in% SingleCellExperiment::altExpNames(x)) {
            stop(
                "Alternative experiment `", name,
                "` already exists. Set `overwrite = TRUE` to replace it.",
                call. = FALSE
            )
        }
        if (is.matrix(transcriptome) || inherits(transcriptome, "Matrix") ||
            .isDelayed(transcriptome)) {
            transcriptome <- SingleCellExperiment::SingleCellExperiment(
                assays = stats::setNames(list(transcriptome), assayName)
            )
        }
        if (!methods::is(transcriptome, "SummarizedExperiment")) {
            stop(
                "`transcriptome` must be a matrix, DelayedArray, or SummarizedExperiment.",
                call. = FALSE
            )
        }
        if (is.null(colnames(x)) || is.null(colnames(transcriptome)) ||
            anyNA(colnames(x)) || anyNA(colnames(transcriptome)) ||
            anyDuplicated(colnames(x)) || anyDuplicated(colnames(transcriptome))) {
            stop("Both experiments must have unique, non-missing column names for pixel matching.",
                call. = FALSE
            )
        }
        order <- match(colnames(x), colnames(transcriptome))
        if (anyNA(order) || length(order) != ncol(transcriptome)) {
            stop(
                "The transcriptome must contain exactly the same paired pixels as `x`.",
                call. = FALSE
            )
        }
        transcriptome <- transcriptome[, order, drop = FALSE]
        SingleCellExperiment::altExp(x, name, withColData = FALSE) <- transcriptome
        x
    }
)

#' Add an image using SpatialExperiment infrastructure
#'
#' This is a small SpaMTP generic around `SpatialExperiment::addImg()`. Images
#' are stored in `imgData()` and may remain path-backed by setting
#' `load = FALSE`.
#'
#' @param x A `SpatialExperiment`.
#' @param imageSource Local PNG/JPEG path or supported URL.
#' @param scaleFactor Image scale factor.
#' @param sampleId Sample identifier represented by the image.
#' @param imageId Image identifier.
#' @param load Whether to load the raster immediately.
#' @param ... Reserved for class-specific methods.
#'
#' @return The updated object.
#' @seealso [addSMImage()], [spatialMZPlot()], [plotSpatialFeature()]
#' @export
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' image_file <- tempfile(fileext = ".png")
#' png::writePNG(matrix(seq(0, 1, length.out = 24), 4, 6), image_file)
#' spe <- addSpatialImage(spe, image_file, imageId = "optical")
#' SpatialExperiment::imgData(spe)
#' unlink(image_file)
methods::setGeneric(
    "addSpatialImage",
    function(
        x,
        imageSource,
        scaleFactor = 1,
        sampleId = unique(x$sample_id)[[1L]],
        imageId = tools::file_path_sans_ext(basename(imageSource)),
        load = FALSE,
        ...
    ) {
        standardGeneric("addSpatialImage")
    }
)

#' @rdname addSpatialImage
#' @export
methods::setMethod(
    "addSpatialImage",
    "SpatialExperiment",
    function(
        x,
                     imageSource,
                     scaleFactor = 1,
                     sampleId = unique(x$sample_id)[[1L]],
                     imageId = tools::file_path_sans_ext(basename(imageSource)),
                     load = FALSE,
                     ...
    ) {
        .checkDots(
            ...,
            fn = "addSpatialImage",
            formalNames = names(formals(addSpatialImage))
        )
        SpatialExperiment::addImg(
            x,
            imageSource = imageSource,
            scaleFactor = scaleFactor,
            sample_id = sampleId,
            image_id = imageId,
            load = load
        )
    }
)

#' Plot spatial features from a Bioconductor container
#'
#' This S4 plotting entry point reads feature values from an assay (or numeric
#' `colData(x)` columns) and pixel positions from
#' `SpatialExperiment::spatialCoords()`. When `altExp = NULL`, features are
#' looked up in the primary experiment first and then in paired alternative
#' experiments (`SingleCellExperiment::altExps()`) that contain `assayName`, so
#' mass features and paired transcripts can be shown side by side. Numeric `m/z`
#' values in `features` are resolved via [findNearestMZ()] within `ppm`. Each
#' panel has its own colour scale; the y axis is reversed to follow image
#' orientation.
#'
#' @param x A `SpatialExperiment` or aligned Cardinal `MSImagingExperiment`.
#' @param features Character feature names, numeric `colData(x)` column names,
#'   or numeric `m/z` values (resolved via [findNearestMZ()] within `ppm`).
#' @param assayName Assay containing the feature values. When `NULL` (default),
#'   selects `"counts"` if present, otherwise the first available assay from
#'   `c("intensity", "logcounts", "normcounts", "area",
#'   "area_baseline_corrected", "area_raw")` (or the first assay of the selected
#'   experiment). An explicit assay name must exist. See [experimentAccess] for
#'   the experiment/matrix distinction.
#' @param labels Optional panel titles corresponding to `features`. When `NULL`,
#'   numeric `m/z` features and `mz-*` feature IDs display rounded to four
#'   decimal places (e.g. `"m/z 798.5411"`), and RaMP pathway-assay IDs use
#'   their `rowData` display name when available.
#' @param pointSize Point size.
#' @param alpha Point opacity.
#' @param minCutoff,maxCutoff Numeric cutoffs, or strings such as `"q05"` and
#'   `"q95"`, recycled over features.
#' @param combine Whether to combine multiple panels.
#' @param ncol Number of columns in a combined plot.
#' @param legendTitle Title of the colour bar (defaults to the resolved
#'   `assayName`).
#' @param altExp Optional alternative experiment name, or `NULL` (default) to
#'   search the primary experiment followed by paired `altExps()`. Pass `"main"`
#'   to restrict lookup to the primary experiment; see [experimentAccess].
#' @param ppm Maximum relative mass error in parts per million for numeric
#'   `features` lookups (default = `50`; use `Inf` for unbounded lookup). Passed
#'   to [findNearestMZ()].
#' @param colours Optional continuous colour vector for the colour bar (`NULL`
#'   uses `viridis`).
#' @param ... Optional plotting aliases (`cols` for `colours`, `size` for
#'   `pointSize`) and method arguments.
#'
#' @return A `ggplot`, a combined plot, or a list of plots.
#' @seealso [plotSpatialLabels()], [imageMZPlot()], [spatialMZPlot()],
#'   [findNearestMZ()]
#' @export
#' @examples
#' spe <- SpatialExperiment::SpatialExperiment(
#'     assays = list(counts = rbind(`mz-100` = 1:6, `mz-200` = 6:1)),
#'     rowData = S4Vectors::DataFrame(mz = c(100, 200)),
#'     spatialCoords = cbind(x = rep(1:3, 2), y = rep(1:2, each = 3))
#' )
#' plotSpatialFeature(spe, c(100, 200))
methods::setGeneric(
    "plotSpatialFeature",
    function(
        x,
        features,
        assayName = NULL,
        labels = NULL,
        pointSize = 1.6,
        alpha = 1,
        minCutoff = NA,
        maxCutoff = NA,
        combine = TRUE,
        ncol = NULL,
        legendTitle = NULL,
        altExp = NULL,
        ppm = 50,
        colours = NULL,
        ...
    ) {
        standardGeneric("plotSpatialFeature")
    }
)

.spatialCutoff <- function(values, cutoff, default) {
    if (!length(cutoff) || is.na(cutoff[[1L]])) {
        return(default)
    }
    cutoff <- cutoff[[1L]]
    if (is.character(cutoff) && grepl("^q[0-9]+([.][0-9]+)?$", cutoff)) {
        probability <- as.numeric(sub("^q", "", cutoff)) / 100
        if (!is.finite(probability) || probability < 0 || probability > 1) {
            stop(
                "Quantile cutoffs must lie between q0 and q100.",
                call. = FALSE
            )
        }
        return(as.numeric(stats::quantile(values, probability, na.rm = TRUE)))
    }
    cutoff <- .parseNumeric(cutoff)
    if (!is.finite(cutoff)) {
        stop(
            "Cutoffs must be finite numbers, NA, or q0 through q100.",
            call. = FALSE
        )
    }
    cutoff
}

# Shared look of spatial maps: axes kept, grid removed, legend below the map.
.spatialPlotTheme <- function() {
    ggplot2::theme_minimal(base_size = 11) +
        ggplot2::theme(
            panel.grid = ggplot2::element_blank(),
            legend.position = "bottom",
            plot.title = ggplot2::element_text(size = 11, face = "bold")
        )
}

.plotSpatialValues <- function(
    x,
    values,
    labels = names(values),
    pointSize = 1.6,
    alpha = 1,
    minCutoff = NA,
    maxCutoff = NA,
    combine = TRUE,
    ncol = NULL,
    legendTitle = NULL,
    colours = NULL
) {
    coordinates <- .nativeCoordinates(x, requireNames = FALSE)
    if (!is.list(values)) {
        values <- list(values)
    }
    if (length(labels) != length(values)) {
        stop("`labels` must have one value per plotted feature.", call. = FALSE)
    }
    minCutoff <- rep(minCutoff, length.out = length(values))
    maxCutoff <- rep(maxCutoff, length.out = length(values))
    colourScale <- if (is.null(colours)) {
        ggplot2::scale_colour_viridis_c()
    } else {
        ggplot2::scale_colour_gradientn(colours = colours)
    }
    plots <- Map(
        function(value, label, lower, upper) {
            if (length(value) != nrow(coordinates)) {
                stop(
                    "Every feature must have one value per spatial pixel.",
                    call. = FALSE
                )
            }
            lower <- .spatialCutoff(value, lower, min(value, na.rm = TRUE))
            upper <- .spatialCutoff(value, upper, max(value, na.rm = TRUE))
            if (lower > upper) {
                stop(
                    "Minimum cutoff exceeds maximum cutoff.",
                    call. = FALSE
                )
            }
            value <- pmax(lower, pmin(upper, as.numeric(value)))
            frame <- data.frame(coordinates, intensity = value)
            plot <- ggplot2::ggplot(frame, ggplot2::aes(
                x = .data$x, y = .data$y, colour = .data$intensity
            )) +
                ggplot2::geom_point(size = pointSize, alpha = alpha) +
                ggplot2::coord_fixed() +
                ggplot2::scale_y_reverse() +
                colourScale +
                ggplot2::guides(colour = ggplot2::guide_colourbar(
                    title.position = "top", barwidth = grid::unit(3.8, "cm"),
                    barheight = grid::unit(0.3, "cm")
                )) +
                ggplot2::labs(title = label, colour = legendTitle %||% label) +
                .spatialPlotTheme()
            if (length(unique(frame$sample_id)) > 1L) {
                plot <- plot + ggplot2::facet_wrap(~sample_id)
            }
            plot
        },
        values,
        labels,
        minCutoff,
        maxCutoff
    )
    if (!isTRUE(combine)) {
        return(unname(plots))
    }
    if (length(plots) == 1L) {
        return(plots[[1L]])
    }
    cowplot::plot_grid(plotlist = plots, ncol = ncol, align = "hv")
}

.formatSpatialFeatureTitle <- function(exp, featureId, isMzQuery = FALSE) {
    rd <- as.data.frame(SummarizedExperiment::rowData(exp), optional = TRUE)
    idx <- match(featureId, rownames(exp))
    if (grepl("^RAMP_[GC]_", featureId) && !is.na(idx)) {
        for (nm_col in c("commonName", "name", "common_name", "symbol", "spamtp_gene_symbol")) {
            if (nm_col %in% colnames(rd)) {
                val <- as.character(rd[[nm_col]][[idx]])
                if (!is.na(val) && nzchar(trimws(val))) {
                    return(trimws(val))
                }
            }
        }
    }
    if (isMzQuery || grepl("^mz-", featureId)) {
        mz_val <- NA_real_
        if (!is.na(idx)) {
            for (mc in c("mz", "raw_mz")) {
                if (mc %in% colnames(rd)) {
                    v <- .parseNumeric(rd[[mc]][[idx]])
                    if (is.finite(v)) {
                        mz_val <- v
                        break
                    }
                }
            }
        }
        if (!is.finite(mz_val) && grepl("^mz-", featureId)) {
            mz_val <- .parseNumeric(sub("^mz-", "", featureId))
        }
        if (is.finite(mz_val)) {
            return(paste0("m/z ", format(round(mz_val, 4), trim = TRUE, scientific = FALSE)))
        }
    }
    featureId
}

# Values for each feature from the selected experiment (when altExp is supplied)
# or from the primary experiment followed by paired alternative experiments.
.spatialFeatureValues <- function(x, features, assayName, altExp = NULL, ppm = 50) {
    if (missing(features) || is.null(features) || !length(features) ||
        (!is.character(features) && !is.numeric(features)) ||
        is.complex(features) || anyNA(features)) {
        stop(
            "Supply at least one feature name, colData column, or numeric m/z value.",
            call. = FALSE
        )
    }
    if (is.numeric(features) && any(!is.finite(features))) {
        stop("Numeric `features` (m/z values) must be finite.", call. = FALSE)
    }
    if (is.character(features) && any(!nzchar(trimws(features)))) {
        stop(
            "Supply at least one feature name, colData column, or numeric m/z value.",
            call. = FALSE
        )
    }
    if (!is.numeric(ppm) || length(ppm) != 1L || is.na(ppm) || ppm < 0) {
        stop("`ppm` must be a single non-negative number (or Inf).", call. = FALSE)
    }

    if (!is.null(altExp)) {
        target_exp <- .experimentForAssay(x, altExp)
        experiments <- stats::setNames(list(target_exp), altExp)
        all_available <- SummarizedExperiment::assayNames(target_exp)
    } else {
        experiments <- list(main = x)
        if (inherits(x, "SingleCellExperiment")) {
            experiments <- c(experiments, as.list(SingleCellExperiment::altExps(x)))
        }
        all_available <- unique(unlist(lapply(
            experiments, SummarizedExperiment::assayNames
        )))
    }
    experiments_with_assay <- Filter(
        function(e) assayName %in% SummarizedExperiment::assayNames(e),
        experiments
    )

    col_meta <- SummarizedExperiment::colData(x)
    out_values <- vector("list", length(features))
    out_labels <- character(length(features))

    for (i in seq_along(features)) {
        feat <- features[[i]]
        if (is.numeric(feat)) {
            if (!length(experiments_with_assay)) {
                stop(
                    "Assay `", assayName, "` was not found. Available assays: ",
                    paste(all_available, collapse = ", "), ".",
                    call. = FALSE
                )
            }
            mz_alt <- if (!is.null(altExp)) altExp else NULL
            matched_id <- findNearestMZ(x, as.numeric(feat), altExp = mz_alt, ppm = ppm)
            src_exp <- if (!is.null(altExp)) {
                target_exp
            } else {
                experiments_with_assay[["main"]] %||% .experimentForAssay(x, NULL)
            }
            if (!assayName %in% SummarizedExperiment::assayNames(src_exp)) {
                stop(
                    "Assay `", assayName, "` was not found in the m/z experiment. Available assays: ",
                    paste(SummarizedExperiment::assayNames(src_exp), collapse = ", "), ".",
                    call. = FALSE
                )
            }
            out_values[[i]] <- as.numeric(SummarizedExperiment::assay(src_exp, assayName)[matched_id, ])
            out_labels[[i]] <- .formatSpatialFeatureTitle(src_exp, matched_id, isMzQuery = TRUE)
            next
        }

        feat_chr <- as.character(feat)
        found <- names(experiments_with_assay)[vapply(
            experiments_with_assay,
            function(e) feat_chr %in% rownames(e),
            logical(1)
        )]
        if (length(found)) {
            if (is.null(altExp) && !"main" %in% found && length(found) > 1L) {
                stop(
                    "Feature `", feat_chr, "` occurs in several alternative experiments: ",
                    paste(found, collapse = ", "), ".",
                    call. = FALSE
                )
            }
            source <- if ("main" %in% found) "main" else found[[1L]]
            src_exp <- experiments_with_assay[[source]]
            out_values[[i]] <- as.numeric(SummarizedExperiment::assay(src_exp, assayName)[feat_chr, ])
            out_labels[[i]] <- .formatSpatialFeatureTitle(src_exp, feat_chr, isMzQuery = FALSE)
            next
        }

        if (is.null(altExp) && feat_chr %in% colnames(col_meta)) {
            col_val <- col_meta[[feat_chr]]
            if (!is.numeric(col_val)) {
                stop(
                    "`", feat_chr, "` is a categorical colData column; use ",
                    "plotSpatialLabels(x, \"", feat_chr, "\") instead.",
                    call. = FALSE
                )
            }
            out_values[[i]] <- as.numeric(col_val)
            out_labels[[i]] <- feat_chr
            next
        }

        if (!length(experiments_with_assay)) {
            stop(
                "Assay `", assayName, "` was not found. Available assays: ",
                paste(all_available, collapse = ", "), ".",
                call. = FALSE
            )
        }

        num_cand <- .parseNumeric(feat_chr)
        if (is.finite(num_cand)) {
            mz_alt <- if (!is.null(altExp)) altExp else NULL
            matched_id <- findNearestMZ(x, num_cand, altExp = mz_alt, ppm = ppm)
            src_exp <- if (!is.null(altExp)) target_exp else experiments_with_assay[[1L]]
            out_values[[i]] <- as.numeric(SummarizedExperiment::assay(src_exp, assayName)[matched_id, ])
            out_labels[[i]] <- .formatSpatialFeatureTitle(src_exp, matched_id, isMzQuery = TRUE)
            next
        }

        stop("Features were not found: ", feat_chr, ".", call. = FALSE)
    }

    names(out_values) <- as.character(features)
    attr(out_values, "display_labels") <- out_labels
    out_values
}

.resolveSpatialPlotAssay <- function(x, assayName = NULL, altExp = NULL) {
    target <- if (is.null(altExp)) x else .experimentForAssay(x, altExp)
    if (!is.null(assayName)) {
        .validateAssayName(assayName, "assayName")
        return(assayName)
    }
    available <- SummarizedExperiment::assayNames(target)
    if (!length(available)) {
        stop("Experiment contains no assays to plot.", call. = FALSE)
    }
    preferred <- c(
        "counts", "intensity", "logcounts", "normcounts",
        "area", "area_baseline_corrected", "area_raw"
    )
    matched <- intersect(preferred, available)
    if (length(matched)) matched[[1L]] else available[[1L]]
}

#' @rdname plotSpatialFeature
#' @export
methods::setMethod(
    "plotSpatialFeature",
    "SpatialExperiment",
    function(
        x,
        features,
        assayName = NULL,
        labels = NULL,
        pointSize = 1.6,
        alpha = 1,
        minCutoff = NA,
        maxCutoff = NA,
        combine = TRUE,
        ncol = NULL,
        legendTitle = NULL,
        altExp = NULL,
        ppm = 50,
        colours = NULL,
        ...
    ) {
        .checkDots(
            ...,
            allowed = c("cols", "size"),
            fn = "plotSpatialFeature",
            formalNames = setdiff(names(formals(plotSpatialFeature)), "...")
        )
        dots <- list(...)
        if ("cols" %in% names(dots)) {
            if (!missing(colours) && !identical(colours, dots$cols)) {
                stop("Supply either `colours` or `cols`, not both.", call. = FALSE)
            }
            colours <- dots$cols
        }
        if ("size" %in% names(dots)) {
            if (!missing(pointSize) && !identical(pointSize, dots$size)) {
                stop("Supply either `pointSize` or `size`, not both.", call. = FALSE)
            }
            pointSize <- dots$size
        }
        if (missing(features)) {
            stop(
                "Supply at least one feature name, colData column, or numeric m/z value.",
                call. = FALSE
            )
        }
        resolvedAssay <- .resolveSpatialPlotAssay(x, assayName, altExp = altExp)
        values <- .spatialFeatureValues(
            x, features, resolvedAssay,
            altExp = altExp, ppm = ppm
        )
        defaultLabels <- attr(values, "display_labels") %||% names(values)
        .plotSpatialValues(
            x,
            values = values,
            labels = labels %||% defaultLabels,
            pointSize = pointSize,
            alpha = alpha,
            minCutoff = minCutoff,
            maxCutoff = maxCutoff,
            combine = combine,
            ncol = ncol,
            legendTitle = legendTitle %||% resolvedAssay,
            colours = colours
        )
    }
)

#' @rdname plotSpatialFeature
#' @export
methods::setMethod(
    "plotSpatialFeature",
    "MSImagingExperiment",
    function(
        x,
        features,
        assayName = NULL,
        labels = NULL,
        pointSize = 1.6,
        alpha = 1,
        minCutoff = NA,
        maxCutoff = NA,
        combine = TRUE,
        ncol = NULL,
        legendTitle = NULL,
        altExp = NULL,
        ppm = 50,
        colours = NULL,
        ...
    ) {
        resolvedAssay <- assayName %||% "counts"
        plotSpatialFeature(
            asSpatialExperiment(x, assayName = resolvedAssay),
            features = features,
            assayName = resolvedAssay,
            labels = labels,
            pointSize = pointSize,
            alpha = alpha,
            minCutoff = minCutoff,
            maxCutoff = maxCutoff,
            combine = combine,
            ncol = ncol,
            legendTitle = legendTitle %||% resolvedAssay,
            altExp = altExp,
            ppm = ppm,
            colours = colours,
            ...
        )
    }
)

#' @rdname plotSpatialFeature
#' @export
methods::setMethod(
    "plotSpatialFeature",
    "ANY",
    function(
        x,
        features,
        assayName = NULL,
        labels = NULL,
        pointSize = 1.6,
        alpha = 1,
        minCutoff = NA,
        maxCutoff = NA,
        combine = TRUE,
        ncol = NULL,
        legendTitle = NULL,
        altExp = NULL,
        ppm = 50,
        colours = NULL,
        ...
    ) {
        if (inherits(x, "Seurat")) {
            stop(
                "Seurat objects cannot be plotted directly by plotSpatialFeature(); ",
                "convert first with seuratToSpatialExperiment().",
                call. = FALSE
            )
        }
        stop(
            "x must be a SpatialExperiment or MSImagingExperiment.",
            call. = FALSE
        )
    }
)
