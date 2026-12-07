.wf_structure_config <- function(config, clusters) {
    defaults <- list(
        spatial = TRUE, primary = "pca", neighbors = 6L, lambda = 0.5,
        platform = "Visium", reference = NULL, kGrid = clusters,
        stabilityBlocks = 6L, umap = TRUE
    )
    if (!is.list(config) || length(setdiff(names(config), names(defaults)))) {
        stop("Unknown structure settings.", call. = FALSE)
    }
    config <- utils::modifyList(defaults, config)
    config$primary <- match.arg(config$primary, c("pca", "spatial"))
    config$platform <- match.arg(config$platform, c("Visium", "ST"))
    for (n in c("spatial", "umap")) {
        if (!is.logical(config[[n]]) ||
            length(config[[n]]) != 1L || is.na(config[[n]])) {
            stop("Invalid ", n, call. = FALSE)
        }
    }
    .wf_number(config$neighbors, "structure neighbors", 1, TRUE)
    .wf_number(config$lambda, "structure lambda", 0)
    .wf_number(config$stabilityBlocks, "stabilityBlocks", 0, TRUE)
    if (length(config$kGrid) && (!is.numeric(config$kGrid) || anyNA(config$kGrid) ||
        any(config$kGrid < 2 | config$kGrid != floor(config$kGrid)))) {
        stop("Invalid kGrid.", call. = FALSE)
    }
    config$kGrid <- sort(unique(c(config$kGrid, clusters)))
    config
}

.wf_native_cluster <- function(z, k, seed) {
    as.integer(.kmeanLabels(z, k, seed = seed))
}

.wf_structure <- function(result, config) {
    config <- .wf_structure_config(config, result$settings$clusters)
    object <- result$object
    xy <- SpatialExperiment::spatialCoords(object)
    spatial <- ncol(xy) >= 2L && all(is.finite(xy))
    if (config$primary == "spatial" && (!spatial || !config$spatial)) {
        stop(
            "A spatial primary representation requires coordinates and spatial=TRUE.",
            call. = FALSE
        )
    }
    if (!is.null(config$reference) && (length(config$reference) != 1L ||
        !config$reference %in% colnames(SummarizedExperiment::colData(object)))) {
        stop(
            "structure reference must name external annotation metadata.",
            call. = FALSE
        )
    }
    reference <- if (is.null(config$reference)) NULL else as.character(object[[config$reference]])
    if (identical(config$reference, "workflow_cluster")) {
        stop(
            "The evaluated partition cannot also be its reference.",
            call. = FALSE
        )
    }
    representations <- list()
    graph_names <- list()
    graph <- NULL
    wf_assay <- result$settings$workflow_assay %||% "workflow"
    integrated_name <- result$settings$integrated_name %||% "integrated"
    for (name in names(result$analysis)) {
        p <- result$analysis[[name]]$pca
        if (!identical(p$status, "completed")) next
        representations[[paste(name, "PCA", sep = " / ")]] <- list(
            embedding = p$scores,
            modality = name, method = "PCA", features = p$features,
            reduction = paste0("workflow_", name)
        )
        if (config$spatial && spatial) {
            small <- .wf_modality_spatial(
                object,
                result$settings$assay_names[[name]],
                p$features,
                assayName = wf_assay
            )
            small <- scaleSMData(small, assayName = "workflow")
            small <- runSpatialGraphPCA(small,
                nComponents = ncol(p$scores),
                platform = config$platform, nNeighbors = config$neighbors, lambda = config$lambda,
                verbose = FALSE
            )
            scores <- SingleCellExperiment::reducedDim(small, "SpatialPCA")
            reduction <- paste0("workflow_graph_", name)
            SingleCellExperiment::reducedDim(object, reduction) <- scores
            assay <- result$settings$assay_names[[name]]
            if (assay != "main") {
                e <- SingleCellExperiment::altExp(object, assay)
                SingleCellExperiment::reducedDim(e, reduction) <- scores
                SingleCellExperiment::altExp(object, assay) <- e
            }
            graph_names[[name]] <- reduction
            result$analysis[[name]]$spatial_pca <- list(
                scores = scores,
                features = p$features, loadings = S4Vectors::metadata(small)$reductionLoadings$SpatialPCA,
                provenance = S4Vectors::metadata(small)$reduction_inputs$SpatialPCA
            )
            representations[[paste(name, "Graph PCA", sep = " / ")]] <- list(
                embedding = scores, modality = name, method = "Graph PCA", features = p$features, reduction = reduction
            )
            graph <- S4Vectors::metadata(small)$spatialGraphs$SpatialKNN
        }
    }
    if (!is.null(result$joint)) {
        representations[["Joint / PCA"]] <- list(
            embedding = result$joint$embedding, modality = "Joint", method = "PCA", reduction = integrated_name
        )
    }
    if (length(graph_names) >= 2L && length(graph_names) == length(result$analysis)) {
        had_integrated <- "integrated" %in% SingleCellExperiment::reducedDimNames(object)
        previous <- if (had_integrated) {
            SingleCellExperiment::reducedDim(object, "integrated")
        } else {
            NULL
        }
        object <- multiOmicIntegration(object,
            modalities = unname(result$settings$assay_names),
            reductionList = unname(graph_names), dimsList = lapply(graph_names, function(n) {
                seq_len(ncol(SingleCellExperiment::reducedDim(object, n)))
            }), returnIntermediate = FALSE
        )
        z <- SingleCellExperiment::reducedDim(object, "integrated")
        SingleCellExperiment::reducedDim(object, "workflow_joint_spatial") <- z
        if (had_integrated) {
            SingleCellExperiment::reducedDim(object, "integrated") <- previous
        } else {
            SingleCellExperiment::reducedDim(object, "integrated") <- NULL
        }
        representations[["Joint / Graph PCA"]] <- list(
            embedding = z, modality = "Joint",
            method = "Graph PCA", reduction = "workflow_joint_spatial"
        )
    }
    blocks <- .nativeSpatialBlocks(
        object,
        config$stabilityBlocks,
        result$settings$seed
    )
    omissions <- unique(stats::na.omit(blocks))
    withr::local_seed(result$settings$seed)
    evaluated <- Map(function(name, representation) {
        z <- as.matrix(representation$embedding)
        # UMAP is a display of the entire representation; clustering never uses it.
        display <- if (ncol(z) == 1L) {
            cbind(z[, 1], 0)
        } else if (config$umap && nrow(z) >= 30L) {
            scrapper::runUmap(t(z),
                num.neighbors = min(15L, nrow(z) - 1L), num.threads = 1L
            )
        } else {
            stats::prcomp(z, rank. = 2)$x[, c(1L, 2L), drop = FALSE]
        }
        rownames(display) <- rownames(z)
        representation$display <- display
        representation$display_method <- if (config$umap && nrow(z) >= 30L && ncol(z) > 1L) "UMAP" else "PCA display"
        kGrid <- config$kGrid[config$kGrid < nrow(unique(z))]
        fits <- lapply(kGrid, function(k) {
            label <- .wf_native_cluster(z, k, result$settings$seed)
            silhouette <- bluster::approxSilhouette(z, factor(label))$width
            ari <- NA_real_
            if (!is.null(reference)) {
                valid <- !is.na(reference) & nzchar(trimws(reference))
                if (sum(valid) > 2L && length(unique(reference[valid])) > 1L) {
                    ari <- bluster::pairwiseRand(
                        label[valid],
                        reference[valid],
                        mode = "index"
                    )
                }
            }
            omitted <- Filter(function(b) {
                k < nrow(unique(z[which(is.na(blocks) | blocks != b), , drop = FALSE]))
            }, omissions)
            conditional <- numeric()
            conditional[omitted] <- vapply(omitted, function(b) {
                keep <- which(is.na(blocks) | blocks != b)
                predicted <- .wf_native_cluster(
                    z[keep, , drop = FALSE],
                    k,
                    result$settings$seed
                )
                bluster::pairwiseRand(label[keep], predicted, mode = "index")
            }, numeric(1))
            spatial_agreement <- NA_real_
            if (!is.null(graph)) {
                edges <- summary(methods::as(graph, "generalMatrix"))
                if (nrow(edges)) spatial_agreement <- stats::weighted.mean(
                    label[edges$i] == label[edges$j],
                    edges$x
                )
            }
            list(
                label = label, key = paste(name, k, sep = "::"), conditional = conditional,
                metrics = data.frame(
                    representation = name, k = k,
                    approx_silhouette = mean(silhouette), reference_ARI = ari,
                    conditional_stability = if (length(conditional)) stats::median(conditional) else NA_real_,
                    stability_omissions = length(conditional), spatial_neighbor_agreement = spatial_agreement,
                    smallest_cluster = min(table(label))
                )
            )
        })
        labels <- list()
        labels[as.character(kGrid)] <- lapply(fits, `[[`, "label")
        list(representation = representation, labels = labels, fits = fits)
    }, names(representations), representations)
    representations <- lapply(evaluated, `[[`, "representation")
    assignments <- lapply(evaluated, `[[`, "labels")
    fits <- unlist(
        lapply(evaluated, `[[`, "fits"),
        recursive = FALSE,
        use.names = FALSE
    )
    stability <- list()
    stability[vapply(fits, `[[`, character(1), "key")] <- lapply(fits, `[[`, "conditional")
    metrics <- lapply(fits, `[[`, "metrics")
    primary <- paste(if (!is.null(result$joint)) "Joint" else names(result$analysis)[1],
        if (config$primary == "spatial") "Graph PCA" else "PCA",
        sep = " / "
    )
    if (!is.null(result$settings$clusters) && primary %in% names(assignments)) {
        label <- assignments[[primary]][[as.character(result$settings$clusters)]]
        object$workflow_cluster <- factor(label)
        result$clustering <- list(
            labels = label, centers = result$settings$clusters,
            input = primary, method = "getKmeanClusters on the full primary representation; k specified before evaluation"
        )
        if (!is.null(result$joint)) result$joint$clusters <- label
    }
    if (!is.null(result$joint) && config$primary == "spatial") {
        result$joint$embedding <- representations[[primary]]$embedding
        result$joint$display <- representations[[primary]]$display
        result$joint$method <- "multiOmicIntegration of full-observation, feature-matched graph PCA embeddings; equal modality weights"
        SingleCellExperiment::reducedDim(object, integrated_name) <- result$joint$embedding
    }
    result$object <- object
    result$structure <- list(
        config = config, representations = representations,
        metrics = if (length(metrics)) do.call(rbind, metrics) else data.frame(),
        assignments = assignments, stability = stability,
        blocks = data.frame(observation = colnames(object), block = blocks),
        primary = primary, graph = graph,
        interpretation = paste(
            "Feature selection and scaling are identical for PCA and Graph PCA within each modality.",
            "Graph PCA uses all retained observations with separate spatial graphs per sample.",
            "UMAP is for display only. K and the primary method are not selected using reference ARI.",
            "Approximate silhouettes use centroid distances. Spatial agreement rewards smoothness by construction.",
            "Block omission refits clustering conditional on full-data embeddings; it does not validate preprocessing or generalization to new specimens."
        )
    )
    result$settings$structure <- config
    result$stages <- rbind(result$stages, data.frame(
        stage = "structure_evaluation", status = "completed",
        detail = paste(
            length(representations), "full-observation representations; primary:", primary,
            "; reference is used only for evaluation; K is not selected from reference ARI."
        )
    ))
    if (!is.null(result$joint)) result$stages$detail[result$stages$stage == "integration"] <- result$joint$method
    result
}
