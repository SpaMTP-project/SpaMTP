#' Integrate paired modalities using native PCA embeddings
#'
#' SpatialExperiment input uses paired alternative experiments and combines
#' equal-weight PCA embeddings generated with [scrapper::runPca()] (distinct
#' from Seurat weighted-nearest-neighbour integration).
#'
#' @param multiomicData A SpatialExperiment with a primary modality and paired
#'   alternative experiments in `SingleCellExperiment::altExps()`.
#' @param reductionList Reduction names for the primary MSI and alternative
#'   modalities (default = `list("pca", "pca")`).
#' @param dimsList List containing the numeric range of principal component
#'   dimensions to include for each modality (default = `list(1:30, 1:30)`).
#' @param returnIntermediate Retain per-modality PCA results in reducedDims().
#' @param verbose Show progress messages (default = FALSE).
#' @param modalities Primary experiment (`"main"`) followed by alternative
#'   experiments to integrate. Derived pathway and merged experiments are not
#'   included automatically.
#' @param assayName Expression assay name(s) used when a modality's requested
#'   PCA reduction must be computed (default = `"logcounts"`). Supply one name
#'   shared across modalities or one per modality. Never silently falls back to
#'   untransformed `"counts"`.
#'   See [experimentAccess] for the experiment/matrix distinction.
#' @param ... Additional arguments passed to [scrapper::runPca()], such as
#'   `scale`.
#'
#' @return The input container with an integrated representation. For
#'   SpatialExperiment this is `reducedDim(x, "integrated")`.
#' @export
#'
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' integrated <- multiOmicIntegration(spe, dimsList = list(1:2, 1:2))
#' head(SingleCellExperiment::reducedDim(integrated, "integrated"))
methods::setGeneric(
    "multiOmicIntegration",
    function(
        multiomicData,
                     reductionList = list("pca", "pca"),
                     dimsList = list(seq_len(30), seq_len(30)),
                     returnIntermediate = FALSE,
                     verbose = FALSE,
                     modalities = c("main", "transcriptome"),
                     assayName = "logcounts",
                     ...
    ) {
        methods::standardGeneric("multiOmicIntegration")
    }
)

.integrationAssay <- function(experiment, assayName = "logcounts") {
    .validateAssayName(assayName, "assayName")
    available <- SummarizedExperiment::assayNames(experiment)
    if (!assayName %in% available) {
        stop(
            "Assay `", assayName, "` was not found. Available assays: ",
            if (length(available)) paste(available, collapse = ", ") else "<none>",
            ". Normalize first with normalizeSMData() or specify `assayName` explicitly.",
            call. = FALSE
        )
    }
    assayName
}

.modalityPca <- function(
    experiment, reductionName, dimensions, assayName = "logcounts", ...
) {
    if (!length(dimensions) || anyNA(dimensions) || any(dimensions < 1L) ||
        anyDuplicated(dimensions)) {
        stop(
            "Each dimsList entry must contain unique positive dimensions.",
            call. = FALSE
        )
    }
    if (!methods::is(experiment, "SingleCellExperiment")) {
        experiment <- methods::as(experiment, "SingleCellExperiment")
    }
    available <- SingleCellExperiment::reducedDimNames(experiment)
    if (!reductionName %in% available) {
        maximum <- min(nrow(experiment), ncol(experiment)) - 1L
        if (maximum < 1L) {
            stop(
                "Each modality needs at least two features and pixels.",
                call. = FALSE
            )
        }
        ncomponents <- min(max(as.integer(dimensions)), maximum)
        values <- SummarizedExperiment::assay(
            experiment,
            .integrationAssay(experiment, assayName = assayName)
        )
        SingleCellExperiment::reducedDim(experiment, reductionName) <-
            .scrapperPca(values, ncomponents, ntop = 500, ...)
    }
    embedding <- SingleCellExperiment::reducedDim(experiment, reductionName)
    retained <- dimensions[dimensions <= ncol(embedding)]
    if (!length(retained)) {
        stop(
            "Requested dimensions are absent from reduction `",
            reductionName,
            "`.",
            call. = FALSE
        )
    }
    list(
        experiment = experiment,
        embedding = embedding[, retained, drop = FALSE]
    )
}

#' @rdname multiOmicIntegration
#' @export
methods::setMethod(
    "multiOmicIntegration",
    "SpatialExperiment",
    function(
        multiomicData,
                     reductionList = list("pca", "pca"),
                     dimsList = list(seq_len(30), seq_len(30)),
                     returnIntermediate = FALSE,
                     verbose = FALSE,
                     modalities = c("main", "transcriptome"),
                     assayName = "logcounts",
                     ...
    ) {
        .checkDots(
            ...,
            allowed = union(
                "scale",
                setdiff(
                    names(formals(scrapper::runPca)),
                    c("x", "number", "...")
                )
            ),
            fn = "multiOmicIntegration",
            formalNames = names(formals(multiOmicIntegration))
        )
        if (length(modalities) < 2L || !identical(modalities[[1L]], "main") ||
            anyNA(modalities) || anyDuplicated(modalities)) {
            stop("modalities must start with main and contain distinct altExp names.",
                call. = FALSE
            )
        }
        alternatives <- modalities[-1L]
        if (!all(alternatives %in% SingleCellExperiment::altExpNames(multiomicData))) {
            stop(
                "Requested alternative modality was not found. Use addTranscriptome() ",
                "or supply modalities matching altExpNames(x).",
                call. = FALSE
            )
        }
        modalityNames <- c("main", alternatives)
        experiments <- c(
            list(main = multiomicData),
            stats::setNames(
                lapply(alternatives, function(name) {
                    SingleCellExperiment::altExp(multiomicData, name)
                }),
                alternatives
            )
        )
        if (length(reductionList) != length(experiments)) {
            stop(
                "Provide one reductionList entry per modality.",
                call. = FALSE
            )
        }
        if (length(dimsList) != length(experiments)) {
            stop("Provide one dimsList entry per modality.", call. = FALSE)
        }
        if (!is.character(assayName) || !length(assayName) %in% c(1L, length(experiments)) ||
            anyNA(assayName) || any(!nzchar(assayName))) {
            stop(
                "assayName must be one assay name or one name per modality.",
                call. = FALSE
            )
        }
        assayNames <- rep_len(assayName, length(experiments))

        results <- lapply(seq_along(experiments), function(index) {
            .modalityPca(
                experiments[[index]],
                reductionName = as.character(reductionList[[index]])[[1L]],
                dimensions = as.integer(dimsList[[index]]),
                assayName = assayNames[[index]],
                ...
            )
        })
        embeddings <- lapply(seq_along(results), function(index) {
            embedding <- scale(results[[index]]$embedding)
            embedding[!is.finite(embedding)] <- 0
            embedding <- embedding / sqrt(ncol(embedding))
            colnames(embedding) <- paste(
                modalityNames[[index]],
                colnames(embedding) %||% seq_len(ncol(embedding)),
                sep = "_"
            )
            embedding
        })
        integrated <- do.call(cbind, embeddings)
        SingleCellExperiment::reducedDim(
            multiomicData,
            "integrated"
        ) <- integrated

        if (isTRUE(returnIntermediate)) {
            mainReductionName <- as.character(reductionList[[1L]])[[1L]]
            SingleCellExperiment::reducedDim(
                multiomicData,
                mainReductionName
            ) <- SingleCellExperiment::reducedDim(
                results[[1L]]$experiment,
                mainReductionName
            )
            for (index in seq_along(alternatives)) {
                altName <- alternatives[[index]]
                altReductionName <- as.character(reductionList[[index + 1L]])[[1L]]
                altObj <- SingleCellExperiment::altExp(multiomicData, altName)
                SingleCellExperiment::reducedDim(
                    altObj,
                    altReductionName
                ) <- SingleCellExperiment::reducedDim(
                    results[[index + 1L]]$experiment,
                    altReductionName
                )
                SingleCellExperiment::altExp(multiomicData, altName) <- altObj
            }
        }
        S4Vectors::metadata(multiomicData)$spamtp_integration <- list(
            method = "equal-weight concatenated PCA",
            modalities = modalityNames,
            reductions = unlist(reductionList),
            dimensions = dimsList
        )
        verbose_message(
            paste0(
                "Stored a ", ncol(integrated),
                "-dimensional joint embedding in reducedDim(x, `integrated`)."
            ),
            verbose = verbose
        )
        multiomicData
    }
)

#' @rdname multiOmicIntegration
#' @export
methods::setMethod(
    "multiOmicIntegration",
    "ANY",
    function(
        multiomicData,
                     reductionList = list("pca", "pca"),
                     dimsList = list(seq_len(30), seq_len(30)),
                     returnIntermediate = FALSE,
                     verbose = FALSE,
                     modalities = c("main", "transcriptome"),
                     assayName = "logcounts",
                     ...
    ) {
        .requireExperiment(multiomicData, "SpatialExperiment")
    }
)


#' Combine paired modalities in a scaled alternative experiment
#'
#' Combines selected modalities as a scaled alternative experiment.
#' Accepts paired transcriptomic, proteomic or metabolomic measurements and
#' reuses existing scaled assays where available.
#'
#' @param object A SpatialExperiment containing at least two paired modalities.
#' @param modalities At least two distinct modality names: `"main"` and/or
#'   names in `SingleCellExperiment::altExpNames(object)`. Multiple aliases for
#'   the same primary experiment are not distinct modalities. See
#'   [experimentAccess].
#' @param outputExperiment Name of the output alternative experiment, not an expression
#'   matrix (default = `"merged"`).
#' @param returnOriginal TRUE adds an altExp; FALSE returns only the merged
#'   feature space.
#' @param delayed Logical; when `TRUE` (default), modalities requiring centring
#'   and scaling are returned as lazily evaluated `DelayedMatrix` objects via
#'   block processing rather than materialising dense centred matrices in
#'   memory. Set `delayed = FALSE` to materialise an in-memory matrix.
#' @param assayName Expression assay name(s) to centre and scale when a modality
#'   does not already have `"scaled"` or `"scale.data"`, or the exact assay to
#'   use when explicitly supplied (default = `"logcounts"`). Supply one name or
#'   one per modality. Never silently falls back to `"counts"`.
#'   See [experimentAccess] for the experiment/matrix distinction.
#'
#' @return If `returnOriginal = TRUE`, the input SpatialExperiment with
#'   `altExp(object, outputExperiment)` containing a `scaled` assay. Otherwise a new
#'   SpatialExperiment with merged rows, the same pixels and a `scaled` assay.
#' @export
#'
#' @details
#' When `assayName` is omitted, prefers the native `scaled` assay, then the
#' legacy `scale.data` assay, and otherwise centres and scales `logcounts`
#' across pixels using block-processed row statistics without dense
#' transposition. Supply `assayName` explicitly to merge a different assay (such
#' as `"normcounts"` or `"counts"`).
#' Constant features become zero.
#' The merged values are stored as `scaled`, never relabelled as `counts`.
#'
#' With `delayed = TRUE` (default), unscaled modalities remain lazily evaluated
#' `DelayedMatrix` objects combined with `rbind()`. Downstream consumers that
#' require dense matrices (such as [runSpatialGraphPCA()]) may still materialise
#' the merged values; subset features or pixels beforehand on large datasets.
#'
#' @examples
#' x <- SpatialExperiment::SpatialExperiment(
#'     assays = list(logcounts = log1p(rbind(a = 1:4, b = 4:1))),
#'     spatialCoords = cbind(x = 1:4, y = 0),
#'     colData = S4Vectors::DataFrame(row.names = paste0("p", 1:4))
#' )
#' rna <- log1p(matrix(c(1, 3, 2, 4),
#'     nrow = 1,
#'     dimnames = list("gene1", colnames(x))
#' ))
#' x <- addTranscriptome(x, rna, assayName = "logcounts")
#' x <- createMergedModalityAssay(x, modalities = c("main", "transcriptome"))
#' merged <- SingleCellExperiment::altExp(x, "merged")
#' SummarizedExperiment::assay(merged, "scaled")
createMergedModalityAssay <- function(
    object,
    modalities,
    outputExperiment = "merged",
    returnOriginal = TRUE,
    delayed = TRUE,
    assayName = "logcounts") {
    .requireExperiment(object, "SpatialExperiment")
    if (!is.logical(delayed) || length(delayed) != 1L || is.na(delayed)) {
        stop("delayed must be TRUE or FALSE.", call. = FALSE)
    }
    modalityNames <- SingleCellExperiment::altExpNames(object)
    if (!is.character(modalities) || length(modalities) < 2L ||
        anyNA(modalities) || any(!nzchar(modalities)) ||
        anyDuplicated(modalities)) {
        stop(
            "At least two distinct modalities must be supplied.",
            call. = FALSE
        )
    }
    explicitAssay <- !missing(assayName)
    if (!is.character(assayName) || !length(assayName) %in% c(1L, length(modalities)) ||
        anyNA(assayName) || any(!nzchar(assayName))) {
        stop(
            "assayName must be one assay name or one name per modality.",
            call. = FALSE
        )
    }
    assayNames <- rep_len(assayName, length(modalities))
    experiments <- lapply(modalities, function(name) {
        .experimentForAssay(object, name)
    })
    if (anyDuplicated(match(modalities, modalityNames, nomatch = 0L))) {
        stop("Supply distinct modalities, not aliases of the same experiment.",
            call. = FALSE
        )
    }
    matrices <- Map(
        function(modality, name, requested) {
            available <- SummarizedExperiment::assayNames(modality)
            if (explicitAssay) {
                if (!requested %in% available) {
                    stop(
                        "Assay `", requested, "` was not found in modality `",
                        name, "`. Available assays: ",
                        if (length(available)) paste(available, collapse = ", ") else "<none>",
                        ".",
                        call. = FALSE
                    )
                }
                selected <- requested
            } else {
                preferred <- c("scaled", "scale.data", requested)
                selected <- intersect(preferred, available)
                if (!length(selected)) {
                    stop(
                        "Modality `", name, "` is missing assay `", requested,
                        "` (and has no pre-scaled `scaled` or `scale.data` assay). Available assays: ",
                        if (length(available)) paste(available, collapse = ", ") else "<none>",
                        ". Normalize first with normalizeSMData() or specify `assayName` explicitly.",
                        call. = FALSE
                    )
                }
                selected <- selected[[1L]]
            }
            mat <- SummarizedExperiment::assay(modality, selected)
            if (!selected %in% c("scale.data", "scaled")) {
                mat <- .delayedScaleMatrix(
                    mat,
                    center = TRUE,
                    scale = TRUE,
                    delayed = delayed
                )$scaled
            } else if (!isTRUE(delayed) && .isDelayed(mat)) {
                mat <- as.matrix(mat)
            }
            rownames(mat) <- make.unique(paste(name, rownames(mat), sep = "::"))
            mat
        },
        experiments,
        modalities,
        assayNames
    )
    if (any(vapply(matrices, .isDelayed, logical(1)))) {
        matrices <- lapply(matrices, DelayedArray::DelayedArray)
    }
    merged <- do.call(rbind, matrices)
    featureData <- S4Vectors::DataFrame(
        modality = rep(modalities, vapply(matrices, nrow, integer(1))),
        original_feature = unlist(lapply(
            matrices,
            function(x) sub("^[^:]+::", "", rownames(x))
        ))
    )
    rownames(featureData) <- rownames(merged)
    mergedExperiment <- SingleCellExperiment::SingleCellExperiment(
        assays = list(scaled = merged),
        rowData = featureData
    )
    if (isTRUE(returnOriginal)) {
        SingleCellExperiment::altExp(object, outputExperiment) <- mergedExperiment
        return(object)
    }
    return(SpatialExperiment::SpatialExperiment(
        assays = list(scaled = merged),
        rowData = featureData,
        colData = SummarizedExperiment::colData(object),
        spatialCoords = SpatialExperiment::spatialCoords(object),
        imgData = SpatialExperiment::imgData(object),
        metadata = S4Vectors::metadata(object)
    ))
}
