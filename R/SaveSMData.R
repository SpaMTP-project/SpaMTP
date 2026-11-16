#### SpaMTP Saving Data Objects ########################################################################################################################################################################################

#' Export an experiment's expression matrix and metadata
#'
#' This function saves a Bioconductor experiment into a standard
#' single-cell/spatial file format.
#' This includes a filtered_feature_bc_matrix folder containing files storing
#' the features, barcode/pixels and intensity matrix.
#' Pixel metadata are also stored. Feature annotations and spatial image files
#' are optional exports; the export does not preserve every alternative
#' experiment or analysis result. Use `saveRDS()` for an entire R container.
#'
#' @param data A SummarizedExperiment, including SingleCellExperiment or
#'   SpatialExperiment. Image export requires SpatialExperiment.
#' @param outdir Character string of the directory to save the mtx.mtx,
#'   barcode.tsv, features.tsv, barcode_metadata.csv and feature_metadata.csv
#'   in.
#' @param altExp Alternative experiment name in
#'   `SingleCellExperiment::altExpNames(data)`, or `NULL` (default) / `"main"`
#'   for the primary experiment. See [experimentAccess].
#' @param assayName Expression assay name within the selected experiment
#'   (default = `"counts"`), read with `SummarizedExperiment::assay()`.
#'   See [experimentAccess] for the experiment/matrix distinction.
#' @param image Image ID identifying exactly one imgData row; NULL omits image
#'   export.
#' @param annotations Boolean values defining if the Bioconductor experiment
#'   contains annotations to be saved (default = FALSE).
#' @param generateH5 Boolean value indicating whether to generate a
#'   filtered_feature_bc_matrix.h5 file. Often used by data loading functions
#'   (e.g. scanpy.load_visium). If `FALSE`, only a filtered_feature_bc_matrix
#'   folder will be generated (default = TRUE).
#' @param verbose Boolean indicating whether to show informative processing
#'   messages. If TRUE, messages are shown; otherwise they are suppressed
#'   (default = TRUE).
#'
#' @details
#' * This can be used for saving data for transfer to Python. It can be read in
#'   as AnnData using `scanpy.read_10x_mtx()`.
#' * For saving in R, `saveRDS()` is recommended.
#'
#' @return The output-directory path, invisibly.
#'
#' @export
#'
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' if (requireNamespace("DropletUtils", quietly = TRUE)) {
#'     folder <- tempfile("export-")
#'     saveSpaMTPData(spe, folder, generateH5 = FALSE, verbose = FALSE)
#'     list.files(folder)
#'     unlink(folder, recursive = TRUE)
#' }
saveSpaMTPData <- function(
    data,
    outdir,
    altExp = NULL,
    assayName = "counts",
    image = NULL,
    annotations = FALSE,
    generateH5 = TRUE,
    verbose = TRUE
) {
    .requireSuggested("DropletUtils")
    .requireExperiment(data)
    if (!is.null(image)) .requireExperiment(data, "SpatialExperiment")


    if (!dir.exists(outdir)) {
        verbose_message(
            messageText = paste0(
                "Generating new directory to store output here: ",
                outdir
            ),
            verbose = verbose
        )
        dir.create(outdir)
    } else {
        verbose_message(
            messageText = paste0(
                "Directory already exists, storing output here: ",
                outdir
            ),
            verbose = verbose
        )
    }

    verbose_message(messageText = paste0(
        "Writing expression assay ", assayName,
        " to filtered_feature_bc_matrix"
    ), verbose = verbose)
    assayMatrix <- .assayData(data, altExp, assayName)
    if (!inherits(assayMatrix, "sparseMatrix")) {
        assayMatrix <- Matrix::Matrix(assayMatrix, sparse = TRUE)
    }
    DropletUtils::write10xCounts(
        assayMatrix,
        path = paste0(outdir, "/filtered_feature_bc_matrix/"),
        overwrite = TRUE
    )

    verbose_message(
        messageText = "Writing cell metadata to metadata.csv",
        verbose = verbose
    )
    data.table::fwrite(
        .cellMetadata(data),
        paste0(outdir, "/barcode_metadata.csv")
    )

    if (generateH5) {
        DropletUtils::write10xCounts(
            assayMatrix,
            path = paste0(outdir, "/filtered_feature_bc_matrix.h5"),
            type = "HDF5",
            overwrite = TRUE
        )
    }


    if (!is.null(image)) {
        verbose_message(
            messageText = "Generating 'spatial' directory ... ",
            verbose = verbose
        )
        dir.create(paste0(outdir, "/spatial/"))

        imageData <- as.data.frame(SpatialExperiment::imgData(data))
        selected <- which(imageData$image_id == image)
        if (length(selected) != 1L) {
            stop(
                "`image` must identify exactly one row of imgData(data).",
                call. = FALSE
            )
        }
        sampleId <- imageData$sample_id[[selected]]
        scaleFactor <- imageData$scaleFactor[[selected]]
        scaleFactors <- list(
            tissue_hires_scalef = scaleFactor,
            tissue_lowres_scalef = scaleFactor
        )
        sfJSON <- jsonlite::toJSON(
            rapply(
                scaleFactors,
                function(x) if (length(x) == 1L) jsonlite::unbox(x) else x,
                how = "replace"
            )
        )
        write(sfJSON, file = paste0(outdir, "/spatial/scalefactors_json.json"))

        imagePath <- paste0(outdir, "/spatial/tissue_lowres_image.png")
        source <- SpatialExperiment::imgSource(
            data,
            sample_id = sampleId,
            image_id = image
        )
        copied <- length(source) == 1L && !is.na(source) && file.exists(source) &&
            file.copy(source, imagePath, overwrite = TRUE)
        if (!isTRUE(copied)) {
            raster <- SpatialExperiment::imgRaster(
                data,
                sample_id = sampleId,
                image_id = image
            )
            .writeRasterPNG(raster, imagePath)
        }

        keep <- as.character(data$sample_id) == sampleId
        coords <- as.data.frame(SpatialExperiment::spatialCoords(data)[keep, , drop = FALSE])
        coords$cell <- colnames(data)[keep]
        coords$in_tissue <- 1L
        coords$arrayrow <- match(coords$x, sort(unique(coords$x)))
        coords$arraycol <- match(coords$y, sort(unique(coords$y)))
        coords <- coords[c("cell", "in_tissue", "arrayrow", "arraycol", "x", "y")]
        colnames(coords) <- NULL
        data.table::fwrite(
            coords,
            paste0(outdir, "/spatial/tissue_positions_list.csv"),
            col.names = FALSE
        )
    }
    if (annotations) {
        verbose_message(
            messageText = "Writing feature metadata annotations to feature_metadata.csv",
            verbose = verbose
        )
        data.table::fwrite(
            .featureMetadata(data, altExp),
            paste0(outdir, "/feature_metadata.csv")
        )
    }

    invisible(normalizePath(outdir, mustWork = FALSE))
}

.writeRasterPNG <- function(raster, path) {
    rgba <- grDevices::col2rgb(as.vector(raster), alpha = TRUE) / 255
    pixels <- array(0, c(nrow(raster), ncol(raster), 4L))
    for (channel in seq_len(4L)) {
        pixels[, , channel] <- matrix(rgba[channel, ],
            nrow = nrow(raster),
            byrow = TRUE
        )
    }
    png::writePNG(pixels, path)
}

########################################################################################################################################################################################################################
