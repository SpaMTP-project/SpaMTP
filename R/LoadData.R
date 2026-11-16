#' Load imzML data into a Bioconductor-native spatial container
#'
#' Raw spectra remain in Cardinal's file-backed `MSImagingArrays`, without
#' asking the reader to infer a shared mass axis.
#' Once a resolution is supplied and Cardinal has
#' produced a common binned feature axis, the default return value is a
#' `SpatialExperiment`. Seurat conversion is explicit and optional.
#'
#' @param file Character string defining the directory path of the file and the
#'   file name.
#' @param massRange Optional two-element mass range for binning. Requires
#'   resolution; raw spectral filtering should be performed in Cardinal.
#' @param resolution Numeric value defining the accuracy to which the m/z
#'   values will be binned after reading. This value can be in either "ppm" or
#'   "mz" depending on the units type specified. Default `NA` preserves raw spectra.
#' @param units Character string defining the resolution value unit type, either
#'   c("ppm", "mz") (default = "ppm")
#' @param verbose Boolean indicating whether to show informative processing
#'   messages. If TRUE, messages are shown; otherwise they are
#'   suppressed (default = TRUE)
#' @param mainExpName Optional character string stored in
#'   `SingleCellExperiment::mainExpName()` when returning a
#'   `SpatialExperiment` (default = `NULL`). Intensities are stored in the
#'   `counts` assay.
#' @param returnType Output container. `"auto"` returns Cardinal for raw data
#' and SpatialExperiment after binning. SpatialExperiment output requires
#'   resolution.
#'
#' @return A Cardinal `MSImagingArrays`/`MSImagingExperiment`, or a
#'   `SpatialExperiment`.
#' @export
#'
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' msi <- spatialExperimentToCardinal(spe)
#' folder <- tempfile("imzml-")
#' dir.create(folder)
#' file <- file.path(folder, "example.imzML")
#' Cardinal::writeImzML(msi, file = file, verbose = FALSE)
#' raw <- loadSM(file, returnType = "Cardinal", verbose = FALSE)
#' dim(raw)
#' rm(raw)
#' unlink(folder, recursive = TRUE)
loadSM <- function(
    file,
    massRange = NULL,
    resolution = NA,
    units = "ppm",
    verbose = TRUE,
    mainExpName = NULL,
    returnType = c("auto", "Cardinal", "SpatialExperiment")
) {
    returnType <- match.arg(returnType)
    if (length(resolution) != 1L || (!is.na(resolution) &&
        (!is.numeric(resolution) || !is.finite(resolution) || resolution <= 0))) {
        stop(
            "resolution must be NA (raw input) or one positive finite number.",
            call. = FALSE
        )
    }
    binned <- length(resolution) == 1L && !is.na(resolution)
    if (!binned && (!is.null(massRange) || identical(returnType, "SpatialExperiment"))) {
        stop("Supply resolution for massRange filtering or a rectangular output container.",
            call. = FALSE
        )
    }
    data <- Cardinal::readImzML(
        file = file,
        memory = FALSE,
        as = "MSImagingArrays",
        verbose = verbose
    )
    if (binned) {
        data <- .binCardinalData(
            data = data,
            massRange = massRange,
            resolution = resolution,
            units = units,
            method = "sum",
            verbose = verbose
        )
    }
    if (identical(returnType, "auto")) {
        returnType <- if (binned) "SpatialExperiment" else "Cardinal"
    }
    if (identical(returnType, "Cardinal")) {
        return(data)
    }
    data <- cardinalToSpatialExperiment(data)
    if (!is.null(mainExpName)) {
        .validateAssayName(mainExpName, "mainExpName")
        SingleCellExperiment::mainExpName(data) <- mainExpName
    }
    data
}


#' Read a binned spatial metabolomics matrix
#'
#' This function reads SM data stored in a table format, with one row per
#' pixel and two columns named 'x' and 'y' storing its coordinates.
#' All other columns should be the relative m/z values containing the intensity
#' values of each pixel.
#' Coordinates are stored only in `spatialCoords()`, not duplicated in
#' pixel metadata where a later alignment could leave them out of date.
#' Intensities use a plain matrix when more than half of the entries are
#' nonzero, and a sparse matrix otherwise. Missing entries count as stored
#' values when choosing the representation.
#'
#' @param mtxFile Character string defining the path of the spatial metabolomic
#'   image matrix .csv file.
#' @param mainExpName Optional character string stored in
#'   `SingleCellExperiment::mainExpName()` (default = `NULL`). Intensities are
#'   stored in the `counts` assay.
#' @param verbose Boolean indicating whether to show the message. If TRUE, the
#'   message will be shownn; else, it will be suppressed (default = TRUE).
#' @param featureStartColumn Numeric value defining the start index containing
#'   the x, y, and m/z value columns within the table (default = 1).
#' @param mzPrefix Character string matching the prefix string in front of each
#'   m/z name (default = NULL).
#' @param sampleId Character string defining the sample identifier stored in
#'   `colData()$sample_id` (default = `"sample01"`).
#' @param returnType Output container; only `"SpatialExperiment"` is supported.
#'
#' @details
#' **NOTE:** The input file must be in a format similar to the table below:
#'
#' ```r
#' A data.frame: 5 × 5
#'    x   y   mz1  mz2  mz3
#' 1  0   1    0    0   11
#' 2  0   2    0    0    0
#' 3  0   3    0    0    0
#' 4  0   4   20    0    0
#' 5  0   5    0    0    0
#' ```
#'
#' - The first two columns (`x`, `y`) contain the respective spatial
#' coordinates.
#' - The subsequent columns contain the m/z values and their intensities for
#' each spatial pixel.
#'
#' @return A `SpatialExperiment`.
#' @export
#'
#' @examples
#' file <- tempfile(fileext = ".csv")
#' utils::write.csv(data.frame(
#'     x = 1:4, y = c(0, 0, 1, 1),
#'     mz100 = c(1, 3, 2, 4), mz200 = c(4, 2, 3, 1)
#' ), file, row.names = FALSE)
#' spe <- readSMMatrix(file, mzPrefix = "mz", sampleId = "example_section", verbose = FALSE)
#' SpatialExperiment::spatialCoords(spe)
#' unlink(file)
readSMMatrix <- function(
    mtxFile,
    mainExpName = NULL,
    verbose = TRUE,
    featureStartColumn = 1,
    mzPrefix = NULL,
    sampleId = "sample01",
    returnType = "SpatialExperiment"
) {
    returnType <- match.arg(returnType)

    verbose_message(messageText = "Reading mtx file.... ", verbose = verbose)

    data <- as.data.frame(data.table::fread(mtxFile, integer64 = "double"))

    if (featureStartColumn > 0) {
        verbose_message(
            messageText = paste0(
                "Spliting matrix data from column ",
                featureStartColumn,
                " onwards .... "
            ),
            verbose = verbose
        )
        data <- data[, featureStartColumn:dim(data)[2]]
    }

    if ("x" %in% colnames(data) && "y" %in% colnames(data)) {
        coords <- data[c("x", "y")]

        data <- data[, !(names(data) %in% c("x", "y")), drop = FALSE]
    } else {
        stop("X and Y Tissue coordinates not found. Expecting columns 'x' and 'y'")
    }

    if (!ncol(data)) {
        stop("The table must contain at least one m/z intensity column.",
            call. = FALSE
        )
    }
    numericColumns <- vapply(data, function(column) {
        is.numeric(column) || is.logical(column)
    }, logical(1))
    if (!all(numericColumns)) {
        stop("Intensity columns must contain numeric values.", call. = FALSE)
    }

    barcodes <- paste0(coords$x, "_", coords$y)

    rownames(data) <- barcodes
    rownames(coords) <- barcodes

    rawNames <- colnames(data)
    if (!is.null(mzPrefix)) {
        rawNames <- sub(mzPrefix, "", rawNames)
    }
    rawNames <- sub("^mz-", "", rawNames)
    mz <- .parseNumeric(rawNames)
    if (any(!is.finite(mz))) {
        stop(
            "All feature columns must resolve to numeric m/z values.",
            call. = FALSE
        )
    }
    featureNames <- make.unique(paste0("mz-", rawNames))

    if (is.null(sampleId)) {
        sampleId <- "sample01"
    }
    .validateAssayName(sampleId, "sampleId")

    intensity <- t(as.matrix(data))
    storage.mode(intensity) <- "double"
    intensity <- .compactAssay(intensity, sparsify = TRUE)
    rownames(intensity) <- featureNames
    colnames(intensity) <- barcodes
    featureData <- S4Vectors::DataFrame(
        mz = mz,
        raw_mz = mz,
        mz_names = featureNames,
        row.names = featureNames
    )
    pixelData <- S4Vectors::DataFrame(row.names = barcodes)
    object <- SpatialExperiment::SpatialExperiment(
        assays = list(counts = intensity),
        rowData = featureData,
        colData = pixelData,
        spatialCoords = as.matrix(coords[, c("x", "y"), drop = FALSE]),
        sample_id = sampleId
    )
    if (!is.null(mainExpName)) {
        .validateAssayName(mainExpName, "mainExpName")
        SingleCellExperiment::mainExpName(object) <- mainExpName
    }
    object
}
