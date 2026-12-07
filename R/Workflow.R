# Internal helpers deliberately share the native container and pathway APIs.
.wf_named <- function(x, what) {
    if (!is.list(x) || !length(x) || is.null(names(x)) || anyNA(names(x)) ||
        any(!nzchar(names(x))) || anyDuplicated(names(x))) {
        stop(what, " must be a non-empty, uniquely named list.", call. = FALSE)
    }
    invisible(x)
}

.wf_number <- function(x, name, minimum = 0, integer = FALSE) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < minimum ||
        (integer && x != floor(x))) {
        stop("Invalid ", name, ".", call. = FALSE)
    }
    x
}

.wf_load <- function(x) {
    origin <- list(kind = "in-memory")
    if (is.character(x) && length(x) == 1L) {
        if (!file.exists(x)) stop("Input RDS does not exist: ", x, call. = FALSE)
        origin <- list(
            kind = "RDS",
            path = normalizePath(x),
            md5 = unname(tools::md5sum(x))
        )
        x <- readRDS(x)
    } else if (is.list(x) && !is.null(x$resource)) {
        if (!requireNamespace("SpaMTPData", quietly = TRUE)) {
            stop(
                "Install SpaMTPData to acquire registered resources.",
                call. = FALSE
            )
        }
        if (is.null(x$version) || identical(x$version, "latest")) {
            stop("Pin a SpaMTPData version in resource inputs.", call. = FALSE)
        }
        allowed <- c("resource", "version", "local_dir", "localDir", "offline")
        if (length(setdiff(names(x), allowed)) ||
            all(c("local_dir", "localDir") %in% names(x))) {
            stop("Unknown resource input fields.", call. = FALSE)
        }
        origin <- c(list(kind = "SpaMTPData"), x)
        x <- loadSpaMTPData(
            resource = x$resource,
            version = x$version,
            localDir = x$localDir %||% x$local_dir,
            offline = x$offline %||% TRUE
        )
    }
    if (!methods::is(x, "SpatialExperiment")) {
        stop("Workflow inputs must be SpatialExperiment objects or RDS/resource specifications. ",
            "Convert and bin raw spectra first with an explicit mass resolution.",
            call. = FALSE
        )
    }
    origin$metadata <- S4Vectors::metadata(x)[intersect(
        c(
            "SpaMTPData", "native_resource", "example", "spamtp_mapping", "spatial_alignment",
            "image_provenance", "registered_pairing", "input_exclusions"
        ),
        names(S4Vectors::metadata(x))
    )]
    list(object = x, origin = origin)
}

.wf_spec <- function(x) {
    if (!is.list(x) || is.null(x$type) || is.null(x$layer)) {
        stop(
            "Each modality needs explicit type and layer fields.",
            call. = FALSE
        )
    }
    allowed <- c(
        "type", "layer", "normalization", "scale_factor", "min_detected",
        "species", "annotation", "pathways"
    )
    if (length(setdiff(names(x), allowed))) {
        stop("Unknown modality specification fields: ",
            paste(setdiff(names(x), allowed), collapse = ", "),
            call. = FALSE
        )
    }
    x$type <- match.arg(
        x$type,
        c("metabolomics", "transcriptomics", "proteomics", "other")
    )
    if (!is.character(x$layer) || length(x$layer) != 1L || !nzchar(x$layer)) {
        stop("layer must name one input assay.", call. = FALSE)
    }
    x$normalization <- match.arg(
        x$normalization %||% "auto",
        c("auto", "library_log", "log1p", "none")
    )
    if (x$normalization == "auto") {
        x$normalization <- if (x$layer != "counts") {
            "none"
        } else if (x$type %in% c("metabolomics", "transcriptomics")) {
            "library_log"
        } else if (x$type == "proteomics") {
            "log1p"
        } else {
            "none"
        }
    }
    x$scale_factor <- .wf_number(
        x$scale_factor %||% 10000,
        "scale_factor",
        .Machine$double.eps
    )
    x$min_detected <- .wf_number(x$min_detected %||% 1, "min_detected", 0, TRUE)
    x
}

.wf_matrix <- function(object, spec) {
    E <- .assayData(object, layer = spec$layer)
    if (nrow(E) < 1L || ncol(E) < 1L || is.null(rownames(E)) ||
        is.null(colnames(E)) || anyNA(rownames(E)) || anyNA(colnames(E)) ||
        any(!nzchar(rownames(E))) || any(!nzchar(colnames(E))) ||
        anyDuplicated(rownames(E)) || anyDuplicated(colnames(E))) {
        stop(
            "Inputs need non-empty, unique feature and observation identifiers.",
            call. = FALSE
        )
    }
    if (!.allFiniteAssay(E)) {
        stop(
            "Input layer contains non-finite values.",
            call. = FALSE
        )
    }
    if (spec$normalization != "none" && !.allNonNegativeAssay(E)) {
        stop(
            "Log normalization requires non-negative input; choose normalization='none' for transformed data.",
            call. = FALSE
        )
    }
    E
}

.wf_qc <- function(expression, name, spec) {
    detected <- as.numeric(Matrix::colSums(expression != 0))
    total <- as.numeric(Matrix::colSums(expression))
    data.frame(
        modality = name, observation = colnames(expression), total = total,
        detected = detected, pass = detected >= spec$min_detected,
        layer = spec$layer, stringsAsFactors = FALSE
    )
}

.wf_normalize <- function(expression, spec) {
    if (spec$normalization == "none") {
        return(expression)
    }
    if (spec$normalization == "library_log") {
        e <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = expression))
        e <- normalizeSMData(e,
            normalizationType = "LogNormalize",
            scaleFactor = spec$scale_factor, verbose = FALSE
        )
        return(SummarizedExperiment::assay(e, "logcounts"))
    }
    log1p(expression) / log(2)
}

.wf_map <- function(source, target, spec) {
    if (!is.list(spec) || is.null(spec$method)) {
        stop(
            "Each moving modality needs a mapping method and geometry.",
            call. = FALSE
        )
    }
    src <- .nativeCoordinates(source)
    dst <- .nativeCoordinates(target)
    if (spec$method == "nearest") {
        .wf_number(
            spec$max_distance,
            "mapping max_distance",
            .Machine$double.eps
        )
        if (length(setdiff(names(spec), c("method", "max_distance")))) {
            stop("Unknown nearest mapping settings.", call. = FALSE)
        }
        from <- rep(NA_integer_, nrow(dst))
        distance <- rep(NA_real_, nrow(dst))
        for (sample in unique(dst$sample_id)) {
            si <- which(src$sample_id == sample)
            ti <- which(dst$sample_id == sample)
            if (!length(si)) next
            nn <- FNN::get.knnx(as.matrix(src[si, c("x", "y")]),
                as.matrix(dst[ti, c("x", "y")]),
                k = 1
            )
            distance[ti] <- nn$nn.dist[, 1]
            keep <- nn$nn.dist[, 1] <= spec$max_distance
            from[ti[keep]] <- si[nn$nn.index[keep, 1]]
        }
        hits <- which(!is.na(from))
        weights <- Matrix::sparseMatrix(
            i = from[hits], j = hits, x = 1,
            dims = c(nrow(src), nrow(dst)), dimnames = list(src$cell, dst$cell)
        )
        matches <- lapply(from, function(i) if (is.na(i)) integer() else i)
    } else if (spec$method == "pixel") {
        allowed <- c(
            "method",
            "width",
            "target_radius",
            "target_polygons",
            "overlap_threshold"
        )
        if (length(setdiff(names(spec), allowed))) stop("Unknown pixel mapping settings.", call. = FALSE)
        .wf_number(spec$width, "pixel width", .Machine$double.eps)
        threshold <- .wf_number(
            spec$overlap_threshold %||% 0.2,
            "overlap_threshold"
        )
        if (threshold > 1) stop("overlap_threshold must be <= 1.", call. = FALSE)
        mapped <- .mappingWeights(
            src, dst, spec$width,
            is.null(spec$target_radius) && is.null(spec$target_polygons),
            spec$target_radius, spec$target_polygons, threshold
        )
        weights <- mapped$weights
        matches <- mapped$matches
        distance <- vapply(seq_along(matches), function(i) {
            s <- matches[[i]]
            if (!length(s)) {
                return(NA_real_)
            }
            min(sqrt((src$x[s] - dst$x[i])^2 + (src$y[s] - dst$y[i])^2))
        }, numeric(1))
    } else {
        stop("Mapping method must be nearest or pixel.", call. = FALSE)
    }
    list(
        weights = weights, settings = spec,
        observations = data.frame(
            observation = dst$cell, sample_id = dst$sample_id,
            mapped = lengths(matches) > 0, n_source = lengths(matches), distance = distance
        ),
        matches = stats::setNames(
            lapply(matches, function(i) src$cell[i]),
            dst$cell
        )
    )
}

.wf_pca <- function(expression, npcs, maxFeatures) {
    variance <- as.numeric(Matrix::rowMeans(expression * expression) - Matrix::rowMeans(expression)^2)
    selected <- which(is.finite(variance) & variance > 1e-12)
    selected <- head(
        selected[order(variance[selected], decreasing = TRUE)],
        maxFeatures
    )
    if (length(selected) < 2L || ncol(expression) < 3L) {
        return(list(
            status = "skipped",
            reason = "Fewer than two variable features or three observations."
        ))
    }
    x <- SingleCellExperiment::SingleCellExperiment(assays = list(workflow = expression))
    x <- runMetabolicPCA(x,
        npcs = npcs, assayName = "workflow",
        features = rownames(expression)[selected], scale = TRUE, verbose = FALSE
    )
    scores <- SingleCellExperiment::reducedDim(x, "pca")
    list(
        status = "completed", scores = scores, features = rownames(expression)[selected],
        percent_variance = attr(scores, "percentVar"), feature_scale = TRUE,
        provenance = S4Vectors::metadata(x)$reduction_inputs$pca
    )
}

# Compatibility adapter: the analysis itself is owned by the native DE API.
.wf_contrasts <- function(expression, metadata, group, replicate, contrasts) {
    if (is.null(group)) {
        return(list())
    }
    x <- SingleCellExperiment::SingleCellExperiment(
        assays = list(workflow = expression), colData = S4Vectors::DataFrame(metadata)
    )
    findAllDEMs(x,
        ident = group, altExp = NULL, assayName = "workflow",
        method = "replicate", replicate = replicate, contrasts = contrasts
    )
}

#' Run a reproducible spatial multi-omics workflow and HTML report
#'
#' Acquires native inputs, audits QC, aligns and maps independent modalities,
#' normalizes explicitly selected layers, computes per-modality PCA and an
#' equal-weight joint representation, and produces descriptive associations,
#' optional replicate-level contrasts, annotations and shared-index pathways.
#' See the End_to_End_Workflow vignette for the input and configuration schema.
#' @param input A SpatialExperiment, its RDS path, a pinned SpaMTPData resource
#'   specification, or a named list of independent inputs of these forms.
#' @param modalities Named list of specifications with type and layer, plus
#'   optional normalization, scale_factor, min_detected, species, annotation,
#' and pathways. Paired input names are main followed by selected altExp names.
#' @param outputDir Optional new directory for report, tables and result RDS.
#' @param reference Name of the reference modality for independent inputs.
#' @param alignment Named settings for each moving modality: method='identity'
#'   explicitly declares registered coordinates; otherwise arguments for
#'   applySpatialAlignment (e.g. method='affine', alignment or landmarks).
#' @param mapping Named per-moving-modality specifications: method='nearest'
#'   with max_distance, or method='pixel' with width and optional target_radius,
#'   target_polygons and overlap_threshold, in aligned coordinate units.
#' @param group Optional colData field for descriptive summaries and plot
#'   colour.
#' @param replicate Optional colData field identifying biological replicates.
#' @param contrasts Named list of numerator, denominator and paired settings.
#'   Tests require at least three independent biological replicates per group.
#' @param observationUnit Description of what a column represents.
#' @param coordinateUnits Description of reference coordinate units; required
#'   when independent inputs are mapped.
#' @param npcs,maxFeatures Maximum PCs and variable features per modality.
#' @param clusters Optional explicit k for exploratory k-means in joint space,
#'   or in PCA space when exactly one modality is selected.
#'   NULL does not choose a biological partition automatically.
#' @param associationFeatures Maximum regional-marker/variable-feature anchors
#'   for each modality pair. Targets are the other modality's PCA-selected
#'   features. Raw and covariate-residual correlations have no pixel P values.
#' @param seed Random seed, restored on exit.
#' @param title Report title.
#' @param regions Region metadata column, defaulting to group. NULL can use
#'   requested workflow clusters when group is absent.
#' @param native Named native spatial settings; see analyzeSpaMTPRegions.
#' @param structure Native representation/evaluation settings: spatial, primary
#'   (pca or spatial), neighbors, lambda, platform, external reference metadata,
#'   kGrid, stabilityBlocks and umap. Graph PCA uses all retained observations
#'   and the same selected, scaled features as ordinary PCA. Clustering stability
#'   conditions on full-data embeddings; it is not independent-specimen
#'   validation.
#' @param workflowAssay Name of the assay storing normalized workflow values in
#'   each selected modality (default `"workflow"`).
#' @param integratedName Name of the `reducedDim()` entry storing the joint
#'   multi-omic embedding (default `"integrated"`).
#' @param preserveUnrelated Logical; if `TRUE` (default), retain pre-existing
#'   `altExps()` and `reducedDims()` on the input object that are not replaced
#'   by workflow outputs.
#' @param overwrite Logical; if `FALSE` (default), error instead of silently
#'   overwriting a pre-existing assay named `workflowAssay` or a pre-existing
#'   `reducedDim()` named `integratedName`.
#' @return A spamtp_workflow list containing object, QC, alignment/mapping
#'   audit,
#'   analysis, settings, stage log and session information. `outputDir` also
#'   receives a self-contained report.html and CSV tables (and `workflow.rds`
#'   when rendered with `saveObject = TRUE`).
#' @seealso [renderSpaMTPReport()], [plotSpaMTPWorkflow()],
#'   [analyzeSpaMTPRegions()], [workflowMarkers()], [workflowMetrics()]
#' @details Only observations passing QC in every selected modality and having
#'   mappings in every moving modality enter joint analysis. Excluded positions
#' remain in the audit. Raw input assays are preserved. Automatic normalization
#'   uses log2(1 + 10000 * value / column sum) for metabolomics/transcriptomics
#'   counts, log2(1 + value) for protein counts, and preserves other layers.
#' This is a configurable baseline, not a batch correction or platform-specific
#'   raw-signal preprocessing method. Spatial mapping can reuse source pixels;
#'   correlations and clusters are exploratory. Contrasts average workflow
#'   values within biological replicate and group, not random pixel pools.
#' @export
#' @importFrom utils capture.output head str
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment[1:4, c(1:6, 13:18)]
#' fit <- runSpaMTPWorkflow(spe,
#'     modalities = list(
#'         main = list(type = "metabolomics", layer = "logcounts"),
#'         transcriptome = list(type = "transcriptomics", layer = "logcounts")
#'     ),
#'     npcs = 2, maxFeatures = 4, associationFeatures = 0, clusters = NULL,
#'     structure = list(spatial = FALSE, umap = FALSE, stabilityBlocks = 0)
#' )
#' fit$stages
runSpaMTPWorkflow <- function(
    input, modalities, outputDir = NULL,
    reference = NULL, alignment = list(), mapping = list(), group = NULL,
    replicate = NULL, contrasts = list(), observationUnit = "spatial observation",
    coordinateUnits = NULL, npcs = 15, maxFeatures = 2000, clusters = NULL,
    associationFeatures = 20, seed = 1, title = "SpaMTP multi-omics report",
    regions = group, native = list(), structure = list(),
    workflowAssay = "workflow", integratedName = "integrated",
    preserveUnrelated = TRUE, overwrite = FALSE
) {
    .wf_named(modalities, "modalities")
    modalities <- lapply(modalities, .wf_spec)
    .wf_number(npcs, "npcs", 1, TRUE)
    .wf_number(maxFeatures, "maxFeatures", 2, TRUE)
    .wf_number(associationFeatures, "associationFeatures", 0, TRUE)
    .wf_number(seed, "seed", 0, TRUE)
    if (!is.character(workflowAssay) || length(workflowAssay) != 1L ||
        is.na(workflowAssay) || !nzchar(workflowAssay)) {
        stop("workflowAssay must be a single non-empty assay name.", call. = FALSE)
    }
    if (!is.character(integratedName) || length(integratedName) != 1L ||
        is.na(integratedName) || !nzchar(integratedName)) {
        stop("integratedName must be a single non-empty reducedDim name.", call. = FALSE)
    }
    if (!is.logical(preserveUnrelated) || length(preserveUnrelated) != 1L ||
        is.na(preserveUnrelated)) {
        stop("preserveUnrelated must be TRUE or FALSE.", call. = FALSE)
    }
    if (!is.logical(overwrite) || length(overwrite) != 1L || is.na(overwrite)) {
        stop("overwrite must be TRUE or FALSE.", call. = FALSE)
    }
    withr::local_seed(seed)
    if (length(contrasts) && is.null(group)) {
        stop("Contrasts require a group field.", call. = FALSE)
    }
    conditions <- new.env(parent = emptyenv())
    conditions$warnings <- character()
    capture <- function(expr) {
        withCallingHandlers(expr, warning = function(w) {
            conditions$warnings <- unique(c(conditions$warnings, conditionMessage(w)))
        })
    }
    if (!is.null(outputDir) && dir.exists(outputDir) && length(list.files(outputDir, all.files = TRUE, no.. = TRUE))) {
        stop(
            "outputDir must be new or empty; existing reports are preserved.",
            call. = FALSE
        )
    }
    stages <- .workflowRecords(c("stage", "status", "detail"))
    record <- stages$add
    independent <- is.list(input) && is.null(input$resource)
    origins <- list()
    align_audit <- list()
    map_audit <- list()
    sources <- list()
    if (independent) {
        .wf_named(input, "independent inputs")
        if (!setequal(names(input), names(modalities)) || length(reference) != 1L || !reference %in% names(input)) {
            stop(
                "Independent inputs and modality names must match; choose a reference.",
                call. = FALSE
            )
        }
        if (is.null(coordinateUnits) || !nzchar(coordinateUnits)) {
            stop(
                "Declare coordinateUnits for independent input mapping.",
                call. = FALSE
            )
        }
        moving <- setdiff(names(input), reference)
        if (!setequal(names(alignment), moving) || !setequal(names(mapping), moving)) {
            stop(
                "Provide alignment and mapping settings for exactly the moving modalities.",
                call. = FALSE
            )
        }
        for (name in names(modalities)) {
            acquired <- .wf_load(input[[name]])
            sources[[name]] <- acquired$object
            origins[[name]] <- acquired$origin
        }
    } else {
        if (length(alignment) || length(mapping)) stop(
            "Alignment/mapping settings require independent inputs.",
            call. = FALSE
        )
        acquired <- .wf_load(input)
        parent <- acquired$object
        if (names(modalities)[1] != "main") stop(
            "Paired modalities must start with main.",
            call. = FALSE
        )
        reference <- "main"
        origins$paired <- acquired$origin
        for (name in names(modalities)) sources[[name]] <- .experimentForAssay(parent, name)
    }
    modalities <- modalities[c(reference, setdiff(names(modalities), reference))]
    if (independent && "main" %in% setdiff(names(modalities), reference)) {
        stop(
            "The name main is reserved for the reference modality.",
            call. = FALSE
        )
    }
    record(
        "acquisition",
        "completed",
        paste(
            length(sources),
            "modalities loaded; input metadata and resource versions retained."
        )
    )
    qc <- list()
    matrices <- list()
    for (name in names(modalities)) {
        matrices[[name]] <- .wf_matrix(sources[[name]], modalities[[name]])
        if (!is.null(modalities[[name]]$species)) {
            S4Vectors::metadata(sources[[name]])$organism <- modalities[[name]]$species
        }
        qc[[name]] <- .wf_qc(matrices[[name]], name, modalities[[name]])
    }
    if (independent) {
        for (name in names(sources)) {
            sources[[name]] <- sources[[name]][, qc[[name]]$pass, drop = FALSE]
            matrices[[name]] <- matrices[[name]][, qc[[name]]$pass, drop = FALSE]
            if (!ncol(sources[[name]])) stop("No observations pass QC in ", name, call. = FALSE)
        }
        parent <- sources[[reference]]
        keep <- rep(TRUE, ncol(parent))
        for (name in setdiff(names(sources), reference)) {
            cfg <- alignment[[name]]
            if (is.null(cfg$method)) stop("Declare alignment settings for ", name, call. = FALSE)
            before <- .nativeCoordinates(sources[[name]])
            if (identical(cfg$method, "identity")) {
                if (length(setdiff(names(cfg), "method"))) stop(
                    "identity alignment takes no transform arguments.",
                    call. = FALSE
                )
                detail <- list(
                    method = "identity",
                    declaration = "User declared coordinates already registered."
                )
            } else {
                if (any(names(cfg) %in% c("smData", "stData", "return", "store"))) {
                    stop(
                        "Alignment container/return arguments are managed by the workflow.",
                        call. = FALSE
                    )
                }
                .singleAlignmentSample(sources[[name]])
                .singleAlignmentSample(parent)
                fit <- do.call(
                    applySpatialAlignment,
                    c(
                        list(
                            smData = sources[[name]],
                            stData = parent,
                            return = "result"
                        ),
                        cfg
                    )
                )
                sources[[name]] <- fit$object
                detail <- fit[setdiff(names(fit), "object")]
            }
            align_audit[[name]] <- list(
                before = before,
                after = .nativeCoordinates(sources[[name]]),
                result = detail
            )
            mapped <- .wf_map(sources[[name]], parent, mapping[[name]])
            map_audit[[name]] <- mapped
            matrices[[name]] <- matrices[[name]] %*% mapped$weights
            colnames(matrices[[name]]) <- colnames(parent)
            keep <- keep & mapped$observations$mapped
        }
        record("alignment_mapping", "completed", paste(
            sum(keep), "of", length(keep),
            "QC-passing reference observations have all modalities; unmatched positions excluded from analysis."
        ))
    } else {
        keep <- Reduce(`&`, lapply(qc, `[[`, "pass"))
        if (any(vapply(
            sources,
            function(x) !identical(colnames(x), colnames(parent)),
            logical(1)
        ))) {
            stop(
                "Paired modality observation IDs/order must match.",
                call. = FALSE
            )
        }
        record(
            "alignment_mapping",
            "provided",
            "Pairing supplied in altExp; no new registration validation was performed."
        )
    }
    retained <- data.frame(observation = colnames(parent), included = keep)
    if (sum(keep) < 3L) stop(
        "Fewer than three observations have complete modalities after QC/mapping.",
        call. = FALSE
    )
    object <- parent[, keep, drop = FALSE]
    if (!isTRUE(overwrite) && !is.null(clusters) &&
        "workflow_cluster" %in% colnames(SummarizedExperiment::colData(object))) {
        stop(
            "colData column 'workflow_cluster' already exists on the input object. ",
            "Set overwrite = TRUE to replace it.",
            call. = FALSE
        )
    }
    if (!isTRUE(preserveUnrelated)) {
        SingleCellExperiment::altExps(object) <- S4Vectors::SimpleList()
        SingleCellExperiment::reducedDims(object) <- S4Vectors::SimpleList()
    } else if (!isTRUE(overwrite)) {
        existing_alts <- SingleCellExperiment::altExpNames(object)
        for (name in names(modalities)) {
            wf_red <- paste0("workflow_", name)
            if (wf_red %in% SingleCellExperiment::reducedDimNames(object)) {
                stop(
                    "reducedDim '", wf_red,
                    "' already exists on the input object. Set overwrite = TRUE to replace it.",
                    call. = FALSE
                )
            }
            if (!independent && name != reference &&
                inherits(sources[[name]], "SingleCellExperiment") &&
                wf_red %in% SingleCellExperiment::reducedDimNames(sources[[name]])) {
                stop(
                    "reducedDim '", wf_red,
                    "' already exists in modality '", name,
                    "'. Set overwrite = TRUE to replace it.",
                    call. = FALSE
                )
            }
            if (!is.null(modalities[[name]]$pathways)) {
                if (identical(modalities[[name]]$type, "metabolomics")) {
                    wf_ids <- paste0("workflow_ids_", name)
                    if (wf_ids %in% existing_alts) {
                        stop(
                            "altExp '", wf_ids,
                            "' already exists on the input object. Set overwrite = TRUE to replace it.",
                            call. = FALSE
                        )
                    }
                }
                wf_pw <- paste0("workflow_pathways_", name)
                if (wf_pw %in% existing_alts) {
                    stop(
                        "altExp '", wf_pw,
                        "' already exists on the input object. Set overwrite = TRUE to replace it.",
                        call. = FALSE
                    )
                }
            }
        }
    }
    analysis <- list()
    pcas <- list()
    values <- list()
    assay_names <- stats::setNames(
        ifelse(names(modalities) == reference, "main", names(modalities)),
        names(modalities)
    )
    for (name in names(modalities)) {
        spec <- modalities[[name]]
        E <- matrices[[name]][, keep, drop = FALSE]
        normalized <- .wf_normalize(E, spec)
        dimnames(normalized) <- dimnames(E)
        values[[name]] <- normalized
        if (name == reference) {
            experiment <- object
        } else if (!independent) {
            experiment <- sources[[name]][, keep, drop = FALSE]
            if (!isTRUE(preserveUnrelated) && inherits(experiment, "SingleCellExperiment")) {
                SingleCellExperiment::reducedDims(experiment) <- S4Vectors::SimpleList()
            }
        } else {
            experiment <- SingleCellExperiment::SingleCellExperiment(
                assays = stats::setNames(list(E), spec$layer),
                rowData = SummarizedExperiment::rowData(sources[[name]]),
                metadata = S4Vectors::metadata(sources[[name]])
            )
        }
        if (!isTRUE(overwrite) && workflowAssay %in% SummarizedExperiment::assayNames(experiment)) {
            stop(
                "Assay '", workflowAssay, "' already exists in modality '", name,
                "'. Choose a different workflowAssay or set overwrite = TRUE.",
                call. = FALSE
            )
        }
        SummarizedExperiment::assay(experiment, workflowAssay) <- normalized
        if (!is.null(spec$species)) S4Vectors::metadata(experiment)$organism <- spec$species
        pcas[[name]] <- .wf_pca(normalized, npcs, maxFeatures)
        if (pcas[[name]]$status == "completed") {
            SingleCellExperiment::reducedDim(
                experiment,
                paste0("workflow_", name)
            ) <- pcas[[name]]$scores
        }
        if (name == reference) {
            object <- experiment
        } else {
            SingleCellExperiment::altExp(object, name) <- experiment
            if (pcas[[name]]$status == "completed") {
                SingleCellExperiment::reducedDim(
                    object,
                    paste0("workflow_", name)
                ) <- pcas[[name]]$scores
            }
        }
        analysis[[name]] <- list(
            pca = pcas[[name]],
            comparisons = capture(.wf_contrasts(
                normalized,
                as.data.frame(SummarizedExperiment::colData(object)),
                group,
                replicate,
                contrasts
            ))
        )
    }
    record(
        "qc_normalization",
        "completed",
        paste(
            sum(keep),
            "observations retained across all selected modalities; raw layers preserved."
        )
    )
    record(
        "single_modality",
        "completed",
        "Variable-feature PCA and configured group summaries computed; constants excluded from PCA only."
    )
    joint <- NULL
    if (length(pcas) >= 2L && all(vapply(
        pcas,
        function(x) x$status == "completed",
        logical(1)
    ))) {
        if (!isTRUE(overwrite) &&
            integratedName %in% SingleCellExperiment::reducedDimNames(object)) {
            stop(
                "reducedDim '", integratedName,
                "' already exists on the input object. Choose a different integratedName or set overwrite = TRUE.",
                call. = FALSE
            )
        }
        order <- c(reference, setdiff(names(modalities), reference))
        had_integrated <- "integrated" %in% SingleCellExperiment::reducedDimNames(object)
        prev_integrated <- if (had_integrated) {
            SingleCellExperiment::reducedDim(object, "integrated")
        } else {
            NULL
        }
        object <- multiOmicIntegration(object,
            modalities = unname(assay_names[order]),
            reductionList = as.list(paste0("workflow_", order)),
            dimsList = lapply(pcas[order], function(x) seq_len(ncol(x$scores))),
            returnIntermediate = FALSE
        )
        embedding <- SingleCellExperiment::reducedDim(object, "integrated")
        if (!identical(integratedName, "integrated")) {
            if (had_integrated) {
                SingleCellExperiment::reducedDim(object, "integrated") <- prev_integrated
            } else {
                SingleCellExperiment::reducedDim(object, "integrated") <- NULL
            }
            SingleCellExperiment::reducedDim(object, integratedName) <- embedding
        }
        joint <- list(
            embedding = embedding,
            display = stats::prcomp(embedding, rank. = 2)$x[, c(1L, 2L), drop = FALSE],
            method = "Equal-weight concatenated standardized modality PCs; display is a PCA of the entire joint representation. No batch correction."
        )
        record("integration", "completed", joint$method)
    } else {
        record(
            "integration",
            "skipped",
            "Requires at least two modalities with estimable PCA."
        )
    }
    clustering <- NULL
    if (!is.null(clusters)) {
        .wf_number(clusters, "clusters", 2, TRUE)
        cluster_input <- if (!is.null(joint)) joint$embedding else if (length(pcas) == 1L && identical(pcas[[1]]$status, "completed")) pcas[[1]]$scores else NULL
        if (is.null(cluster_input)) stop(
            "Clustering requires an estimable joint embedding or a single-modality PCA.",
            call. = FALSE
        )
        if (clusters >= nrow(unique(cluster_input))) stop(
            "clusters must be smaller than the number of distinct observations.",
            call. = FALSE
        )
        labels <- .wf_native_cluster(cluster_input, clusters, seed)
        object$workflow_cluster <- factor(labels)
        if (!is.null(joint)) joint$clusters <- labels
        clustering <- list(
            labels = labels, centers = clusters,
            input = if (!is.null(joint)) "joint embedding" else paste(names(pcas)[1], "PCA"),
            method = "k-means; requested number of exploratory clusters, not validated anatomical regions"
        )
        record(
            "clustering",
            "completed",
            paste(clustering$method, "using", clustering$input)
        )
    }
    associations <- list()
    record(
        "associations", if (length(associations)) "completed" else "skipped",
        "Descriptive Pearson correlations of selected variable features; spatial dependence and reused pixels preclude pixel-based significance claims."
    )
    for (name in names(modalities)) {
        spec <- modalities[[name]]
        assay <- assay_names[[name]]
        if (!is.null(spec$annotation)) {
            if (spec$type != "metabolomics" || is.null(spec$annotation$index)) {
                stop(
                    "Workflow annotation requires a metabolomics modality and an explicit MZ index.",
                    call. = FALSE
                )
            }
            args <- spec$annotation
            if (any(names(args) %in% c(
                "data",
                "assay",
                "altExp",
                "returnOnlyAnnotated",
                "saveIntermediate",
                "filepath"
            ))) {
                stop(
                    "Annotation input/output arguments are managed by the workflow.",
                    call. = FALSE
                )
            }
            object <- capture(do.call(annotateSM, c(list(
                data = object, altExp = assay,
                returnOnlyAnnotated = FALSE, saveIntermediate = TRUE
            ), args)))
            analysis[[name]]$annotation <- .featureMetadata(object, assay)
            record(
                paste0("annotation_", name),
                "completed",
                "Accurate-mass candidates with configured index; identities remain putative."
            )
        } else {
            record(
                paste0("annotation_", name),
                "not_requested",
                "Existing feature metadata retained; no new mass annotation configured."
            )
        }
        if (!is.null(spec$pathways)) {
            cfg <- spec$pathways
            if (is.null(cfg$index) || length(setdiff(
                names(cfg),
                c(
                    "index",
                    "database",
                    "min_size",
                    "max_size",
                    "foreground",
                    "duplicate_genes",
                    "regional",
                    "geseca",
                    "network",
                    "annotation_source",
                    "metabolite_ambiguity"
                )
            ))) {
                stop(
                    "pathways needs index and optional minSize/maxSize/foreground/duplicate_genes.",
                    call. = FALSE
                )
            }
            if (spec$type == "metabolomics") {
                identity_assay <- paste0("workflow_ids_", name)
                object <- capture(createPathwayAssay(object,
                    analyteType = "metabolites", altExp = assay,
                    assayName = workflowAssay, outputExperiment = identity_assay, pathwayIndex = cfg$index, database = cfg$database,
                    annotationSource = cfg$annotation_source %||% "current",
                    metaboliteAmbiguity = cfg$metabolite_ambiguity %||% "exclude", verbose = FALSE
                ))
                target <- paste0("workflow_pathways_", name)
                context <- .pathway_score_context(
                    object, identity_assay, workflowAssay, NULL, cfg$index,
                    "auto", NULL, NULL, "latest", NULL, spec$species %||% "custom", "latest", "auto", NULL,
                    "error", cfg$min_size %||% 5, cfg$max_size %||% 500
                )
                if (!any(context$coverage$eligible)) {
                    analysis[[name]]$pathways <- list(
                        status = "skipped", identity_assay = identity_assay,
                        reason = "No compound pathway meets measured member limits after the declared ambiguity policy.",
                        coverage = context$coverage, mapping = context$audit$inputs, provenance = context$audit$provenance,
                        compound_mapping = S4Vectors::metadata(SingleCellExperiment::altExp(object, identity_assay))$pathway_mapping
                    )
                    record(
                        paste0("pathways_", name),
                        "skipped",
                        "No compound pathway meets measured member limits after the declared ambiguity policy."
                    )
                    next
                }
                object <- capture(createPathwayObject(object,
                    altExp = identity_assay, assayName = workflowAssay,
                    outputExperiment = target, pathwayIndex = cfg$index, organism = spec$species %||% "custom",
                    minPathSize = cfg$min_size %||% 5, maxPathSize = cfg$max_size %||% 500
                ))
                audit <- S4Vectors::metadata(SingleCellExperiment::altExp(object, target))$pathway_mapping
                analysis[[name]]$pathways <- list(
                    assay = target, identity_assay = identity_assay,
                    coverage = audit$coverage, mapping = audit$inputs, provenance = audit$provenance,
                    compound_mapping = S4Vectors::metadata(SingleCellExperiment::altExp(object, identity_assay))$pathway_mapping
                )
                record(
                    paste0("pathways_", name),
                    "completed",
                    "Explicit compound identities, configured ambiguity policy, measured members and original features retained."
                )
                next
            }
            if (spec$type != "transcriptomics") stop(
                "Pathways require genes or explicitly annotated metabolites.",
                call. = FALSE
            )
            if (is.null(spec$species)) stop(
                "Declare species before gene pathway mapping.",
                call. = FALSE
            )
            target <- paste0("workflow_pathways_", name)
            scored <- capture(tryCatch(createPathwayObject(object,
                altExp = assay, assayName = workflowAssay, outputExperiment = target,
                pathwayIndex = cfg$index, organism = spec$species,
                minPathSize = cfg$min_size %||% 5, maxPathSize = cfg$max_size %||% 500,
                duplicateGenes = cfg$duplicate_genes %||% "error"
            ), error = function(e) {
                if (startsWith(conditionMessage(e), "No pathways contain")) {
                    return(NULL)
                }
                stop(e)
            }))
            if (is.null(scored)) {
                context <- capture(.pathway_score_context(
                    object, assay, workflowAssay, NULL, cfg$index,
                    "auto", NULL, NULL, "latest", NULL, spec$species, "latest", "auto", NULL,
                    cfg$duplicate_genes %||% "error", cfg$min_size %||% 5, cfg$max_size %||% 500
                ))
                analysis[[name]]$pathways <- list(
                    status = "skipped", coverage = context$coverage,
                    reason = "No mapped pathways satisfy the configured measured size limits.",
                    mapping = context$audit$inputs, provenance = context$audit$provenance
                )
                record(
                    paste0("pathways_", name),
                    "skipped",
                    "No mapped pathways satisfy the configured measured size limits."
                )
                next
            }
            object <- scored
            p <- SingleCellExperiment::altExp(object, target)
            audit <- S4Vectors::metadata(p)$pathway_mapping
            analysis[[name]]$pathways <- list(
                assay = target, coverage = audit$coverage,
                mapping = audit$inputs, provenance = audit$provenance
            )
            if (!is.null(cfg$foreground)) {
                analysis[[name]]$pathways$enrichment <- capture(fishersPathwayAnalysis(
                    list(genes = cfg$foreground),
                    universe = list(genes = rownames(values[[name]])),
                    pathwayIndex = cfg$index, organism = spec$species,
                    minPathSize = cfg$min_size %||% 5, maxPathSize = cfg$max_size %||% 500,
                    verbose = FALSE
                ))
            }
            record(
                paste0("pathways_", name),
                "completed",
                "Shared identity index; measured-universe coverage, used members and conflicts retained. Scores are descriptive."
            )
        } else {
            record(
                paste0("pathways_", name),
                "not_requested",
                "No species-specific pathway index configured."
            )
        }
    }
    test_count <- sum(vapply(analysis, function(x) {
        sum(vapply(
            x$comparisons$tests,
            function(t) identical(t$status, "completed"), logical(1)
        ))
    }, integer(1)))
    record(
        "replicate_contrasts", if (test_count) "completed" else if (length(contrasts)) "skipped" else "not_requested",
        paste(
            test_count,
            "replicate-level tests completed; per-test design and skipped reasons are retained."
        )
    )
    settings <- list(
        modalities = lapply(modalities, function(x) {
            if (!is.null(x$pathways$database)) {
                x$pathways$database <- list(
                    resources = names(x$pathways$database), fingerprint = rlang::hash(x$pathways$database)
                )
            }
            if (!is.null(x$pathways$index)) x$pathways$index <- x$pathways$index$provenance
            if (!is.null(x$annotation$index)) {
                idx <- x$annotation$index
                x$annotation$index <- list(
                    fingerprint = rlang::hash(idx), polarity = idx$polarity,
                    maldi_matrix = idx$maldi_matrix, compounds = nrow(idx$compounds), rules = nrow(idx$rules)
                )
            }
            x
        }), reference = reference, independent = independent, group = group, replicate = replicate,
        contrasts = contrasts, observation_unit = observationUnit, coordinate_units = coordinateUnits,
        npcs = npcs, max_features = maxFeatures, clusters = clusters,
        association_features = associationFeatures, seed = seed, assay_names = assay_names,
        workflow_assay = workflowAssay, integrated_name = integratedName,
        preserve_unrelated = preserveUnrelated, overwrite = overwrite
    )
    result <- structure(
        list(
            schema_version = 1L, title = title, object = object,
            qc = do.call(rbind, qc), retained = retained, alignment = align_audit, mapping = map_audit,
            analysis = analysis, joint = joint, clustering = clustering, associations = associations, settings = settings,
            stages = stages$collect(), warnings = conditions$warnings, origins = origins,
            resources = lapply(modalities, function(x) {
                list(
                    mass_index = x$annotation$index,
                    pathway_index = x$pathways$index, pathway_database = x$pathways$database
                )
            }),
            created = format(Sys.time(), tz = "UTC", usetz = TRUE),
            session = utils::sessionInfo(), package_version = as.character(utils::packageVersion("SpaMTP"))
        ),
        class = c("spamtp_workflow", "list")
    )
    S4Vectors::metadata(result$object)$spamtp_workflow <- list(settings = settings, stages = stages$collect())
    result <- capture(.wf_structure(result, structure))
    result <- capture(analyzeSpaMTPRegions(
        result,
        regions = regions,
        native = native,
        spatialBlocks = result$structure$config$stabilityBlocks
    ))
    result <- capture(.wf_associations(result))
    result <- capture(.wf_regional_pathways(result))
    result$warnings <- conditions$warnings
    if (!is.null(outputDir)) result$report <- renderSpaMTPReport(result, outputDir)
    class(result) <- c("spamtp_workflow", "list")
    result
}

#' Print a concise summary of a SpaMTP workflow result
#'
#' Summarizes retained observations, samples, modalities, spatial alignment,
#' joint embeddings, regional partitions, per-modality PCA/markers/Moran's *I*
#' and pathway enrichment results, and report status without printing the raw
#' nested matrices stored in `x`.
#'
#' @param x A `spamtp_workflow` object returned by [runSpaMTPWorkflow()].
#' @param ... Unused; included for S3 [base::print()] compatibility.
#' @return `x`, invisibly.
#' @seealso [runSpaMTPWorkflow()], [renderSpaMTPReport()],
#'   [plotSpaMTPWorkflow()], [workflowMarkers()], [workflowMetrics()]
#' @export
print.spamtp_workflow <- function(x, ...) {
    title_str <- x$title %||% "SpaMTP multi-omics workflow"
    obj <- x$object
    n_obs <- if (!is.null(obj)) ncol(obj) else NA_integer_
    n_input <- if (is.data.frame(x$retained)) nrow(x$retained) else n_obs
    cd <- if (!is.null(obj) && methods::is(obj, "SummarizedExperiment")) {
        SummarizedExperiment::colData(obj)
    } else {
        NULL
    }
    n_samples <- if (!is.null(cd) && "sample_id" %in% colnames(cd)) {
        length(unique(cd$sample_id))
    } else {
        1L
    }

    mod_names <- names(x$settings$modalities %||% x$analysis)
    mod_desc <- vapply(mod_names, function(m) {
        spec <- x$settings$modalities[[m]]
        exp_name <- x$settings$assay_names[[m]] %||% m
        n_feat <- if (!is.null(obj)) {
            tryCatch(
                nrow(.experimentForAssay(obj, exp_name)),
                error = function(e) NA_integer_
            )
        } else {
            NA_integer_
        }
        feat_lbl <- if (is.finite(n_feat)) paste0(n_feat, " features") else "features"
        sprintf("%s (%s, %s)", m, spec$type %||% "modality", feat_lbl)
    }, character(1))

    align_line <- if (length(x$mapping)) {
        mv <- vapply(names(x$mapping), function(m) {
            method_lbl <- x$alignment[[m]]$result$method %||% "registered"
            used <- lengths(x$mapping[[m]]$matches) > 0L
            sprintf("%s [%s, %d/%d mapped]", m, method_lbl, sum(used), length(used))
        }, character(1))
        paste("independent registration:", paste(mv, collapse = "; "))
    } else {
        "paired input container (no new registration)"
    }

    joint_line <- if (!is.null(x$joint) && !is.null(x$joint$embedding)) {
        sprintf(
            "completed (%d dims, '%s')",
            ncol(x$joint$embedding),
            x$settings$integrated_name %||% "integrated"
        )
    } else {
        "not applicable / skipped"
    }

    reg_field <- x$region_analysis$field %||% x$settings$regions %||%
        (if (!is.null(x$clustering)) "workflow_cluster" else NULL)
    region_line <- if (!is.null(reg_field) && !is.null(cd) && reg_field %in% colnames(cd)) {
        vals <- as.character(cd[[reg_field]])
        vals <- vals[!is.na(vals) & nzchar(vals)]
        sprintf("'%s' (%d groups)", reg_field, length(unique(vals)))
    } else if (!is.null(x$clustering)) {
        sprintf("k-means (k = %d)", as.integer(x$clustering$centers))
    } else {
        "none configured"
    }

    lines <- c(
        paste0("SpaMTP workflow: ", title_str),
        sprintf(
            "  Observations: %s retained (of %s input) across %d sample(s)",
            if (is.finite(n_obs)) as.character(n_obs) else "NA",
            if (is.finite(n_input)) as.character(n_input) else "NA",
            n_samples
        ),
        sprintf(
            "  Modalities (%d): %s",
            length(mod_names),
            paste(mod_desc, collapse = "; ")
        ),
        paste0("  Alignment: ", align_line),
        paste0("  Joint embedding: ", joint_line),
        paste0("  Regions / clusters: ", region_line)
    )

    if (length(mod_names)) {
        lines <- c(lines, "  Per-modality summary:")
        for (m in mod_names) {
            pca <- x$analysis[[m]]$pca
            pca_str <- if (identical(pca$status, "completed") && !is.null(pca$scores)) {
                sprintf("PCA (%d PCs, %d var features)", ncol(pca$scores), length(pca$features))
            } else {
                "PCA skipped"
            }

            mk <- x$region_analysis$modalities[[m]]$markers
            mk_str <- if (identical(mk$status, "completed") && is.data.frame(mk$DEMs)) {
                sprintf(
                    "markers (%d rows, %d regions)",
                    nrow(mk$DEMs),
                    length(unique(mk$DEMs$group))
                )
            } else {
                "markers skipped"
            }

            tests <- x$analysis[[m]]$comparisons$tests
            done_tests <- Filter(function(t) identical(t$status, "completed"), tests %||% list())
            if (length(done_tests)) {
                n_de_sig <- sum(vapply(done_tests, function(t) {
                    if (is.data.frame(t$table) && "adj.P.Val" %in% names(t$table)) {
                        sum(t$table$adj.P.Val < 0.05, na.rm = TRUE)
                    } else {
                        0L
                    }
                }, integer(1)))
                mk_str <- paste0(
                    mk_str,
                    sprintf("; %d DE contrast(s) (%d FDR < 0.05)", length(done_tests), n_de_sig)
                )
            }

            samples <- x$native_analysis$modalities[[m]]$samples
            moran_tabs <- Filter(
                is.data.frame,
                lapply(samples %||% list(), function(s) s$moran)
            )
            moran_str <- if (length(moran_tabs)) {
                n_m_test <- sum(vapply(moran_tabs, nrow, integer(1)))
                n_m_sig <- sum(vapply(moran_tabs, function(tb) {
                    sum(tb$FDR < 0.05, na.rm = TRUE)
                }, integer(1)))
                sprintf("Moran's I (%d tested, %d FDR < 0.05)", n_m_test, n_m_sig)
            } else {
                "Moran's I not run"
            }

            pw <- x$analysis[[m]]$pathways
            pw_str <- if (!is.null(pw$regional) && is.data.frame(pw$regional)) {
                sprintf(
                    "regional GSEA (%d pathways, %d padj < 0.05)",
                    length(unique(pw$regional$pathwayRampId)),
                    sum(pw$regional$padj < 0.05, na.rm = TRUE)
                )
            } else if (!is.null(pw$enrichment) && is.data.frame(pw$enrichment)) {
                sprintf(
                    "ORA (%d tested, %d FDR < 0.05)",
                    nrow(pw$enrichment),
                    sum(pw$enrichment$fdr < 0.05, na.rm = TRUE)
                )
            } else if (!is.null(pw$assay)) {
                sprintf("pathway scores ('%s')", pw$assay)
            } else if (identical(pw$status, "skipped")) {
                "pathways skipped"
            } else {
                "pathways not configured"
            }

            lines <- c(
                lines,
                sprintf("    - %s: %s | %s", m, pca_str, mk_str),
                sprintf("      %s | %s", moran_str, pw_str)
            )
        }
    }

    if (length(x$associations)) {
        n_pairs <- sum(vapply(x$associations, nrow, integer(1)))
        lines <- c(
            lines,
            sprintf(
                "  Cross-omic associations: %d modality pair(s) (%d screened feature pairs)",
                length(x$associations),
                n_pairs
            )
        )
    }
    if (is.data.frame(x$joint_pathways) && nrow(x$joint_pathways)) {
        lines <- c(
            lines,
            sprintf(
                "  Joint pathways: %d tested, %d padj < 0.05",
                length(unique(x$joint_pathways$pathwayRampId)),
                sum(x$joint_pathways$padj < 0.05, na.rm = TRUE)
            )
        )
    }
    if (length(x$warnings)) {
        lines <- c(
            lines,
            sprintf("  Warnings: %d recorded (inspect $warnings)", length(x$warnings))
        )
    }
    report_str <- if (!is.null(x$report) && nzchar(x$report)) {
        x$report
    } else {
        "not rendered (use renderSpaMTPReport(fit, outputDir))"
    }
    lines <- c(
        lines,
        paste0("  Report: ", report_str),
        "  Accessors: $object, $analysis, $joint, $stages, plotSpaMTPWorkflow(), renderSpaMTPReport()"
    )
    cat(paste(lines, collapse = "\n"), "\n", sep = "")
    invisible(x)
}
