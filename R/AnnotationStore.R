.spamtp_annotation_schema <- 2L
.spamtp_annotation_engine <- "indexed-chemical-v2"

.annotation_ramp_version <- function(resource = NULL) {
    metadata <- if (inherits(resource, "spamtp_mz_index")) {
        resource$database_metadata
    } else {
        attr(resource, "spamtp_database", exact = TRUE)
    }
    # Provenance describes the resource actually used. Reading a store must
    # never download an unrelated current RaMP release or consult .GlobalEnv.
    if (is.list(metadata) && length(metadata$version) == 1L) {
        return(as.character(metadata$version))
    }
    NA_character_
}

.normalise_candidate_columns <- function(x) {
    if (!is.data.frame(x)) {
        return(x)
    }
    legacy_map <- c(
        ID = "id",
        Match = "match",
        Reference_mz = "expected_mz",
        Error = "ppm_error",
        Adduct = "adduct",
        Formula = "formula",
        FormulaStatus = "formula_status",
        Exactmass = "neutral_mass",
        Isomers = "metabolite_ids",
        InchiKeys = "inchikeys",
        IsomerNames = "metabolite_names",
        Isomers_IDs = "isomer_ids",
        Ramp_IDs = "ramp_ids",
        Score = "score",
        MassScore = "mass_score",
        ChemicalScore = "chemical_score",
        WaterLoss = "water_loss",
        DehydrationSites = "dehydration_sites",
        MaxWaterLosses = "max_water_losses",
        DehydrationStatus = "dehydration_status",
        StructureScore = "structure_score",
        StructureStatus = "structure_status",
        StructureRuleEvidence = "structure_rule_evidence",
        StructureEvidence = "structure_evidence",
        PositiveSiteAtoms = "positive_site_atoms",
        NegativeSiteAtoms = "negative_site_atoms",
        AlkaliSiteAtoms = "alkali_site_atoms",
        ReactiveSiteScore = "reactive_site_score",
        ReactiveSiteStatus = "reactive_site_status",
        IsotopeScore = "isotope_score",
        AdductNetworkScore = "adduct_network_score",
        MALDIMatrix = "maldi_matrix",
        RuleClass = "rule_class",
        RuleSource = "rule_source",
        ReactiveGroup = "reactive_group",
        MinimumReactiveSites = "min_reactive_sites",
        MatrixTargetGroups = "matrix_target_groups",
        MatrixTargetSites = "matrix_target_sites",
        MatrixTargetStatus = "matrix_target_status"
    )
    cols <- names(x)
    present <- intersect(names(legacy_map), cols)
    if (!length(present)) {
        return(x)
    }
    for (old_name in present) {
        new_name <- legacy_map[[old_name]]
        if (!new_name %in% cols) {
            cols[cols == old_name] <- new_name
        }
    }
    names(x) <- cols
    x
}

.annotation_has_current_schema <- function(x) {
    if (!is.data.frame(x)) {
        return(FALSE)
    }
    x <- .normalise_candidate_columns(x)
    required <- c(
        "observed_mz", "adduct", "ramp_ids", "score", "mass_score",
        "chemical_score", "isotope_score", "adduct_network_score"
    )
    all(required %in% names(x))
}

.annotation_store <- function(results, metadata = list()) {
    metadata <- utils::modifyList(
        list(
            schema_version = .spamtp_annotation_schema,
            engine = .spamtp_annotation_engine,
            ramp_version = .annotation_ramp_version(),
            generated_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
            candidates = nrow(results)
        ),
        metadata
    )
    list(metadata = metadata, results = results)
}

.select_mz_annotations <- function(
    tools,
    annotationSource = c("current", "auto", "legacy"),
    warnLegacy = TRUE
) {
    annotationSource <- match.arg(annotationSource)
    current <- tools[["mz_annotation"]]
    if (annotationSource != "legacy" && is.list(current) &&
        .annotation_has_current_schema(current$results)) {
        result <- .normalise_candidate_columns(current$results)
        attr(result, "annotation_metadata") <- current$metadata
        attr(result, "annotation_source") <- "mz_annotation"
        return(result)
    }

    compatibility <- tools[["db_3"]]
    if (annotationSource != "legacy" &&
        .annotation_has_current_schema(compatibility)) {
        compatibility <- .normalise_candidate_columns(compatibility)
        attr(compatibility, "annotation_metadata") <- list(
            schema_version = .spamtp_annotation_schema,
            engine = .spamtp_annotation_engine,
            ramp_version = .annotation_ramp_version(),
            provenance = "current-compatible db_3"
        )
        attr(compatibility, "annotation_source") <- "db_3-current"
        return(compatibility)
    }

    if (annotationSource == "current") {
        stop(
            "No current indexed RaMP annotation result was found. Run annotateSM() ",
            "again (db = chemProps, saveIntermediate = TRUE), or explicitly set ",
            "annotationSource = 'legacy' for an older stored db3 result."
        )
    }
    if (!is.data.frame(compatibility)) {
        stop("No metabolite annotation result was found in the SpaMTP object.")
    }
    if (isTRUE(warnLegacy) && !.annotation_has_current_schema(compatibility)) {
        warning(
            "Using a legacy db3 annotation without scored RaMP IDs. ",
            "Re-run annotateSM() to use the current indexed annotation pipeline.",
            call. = FALSE
        )
    }
    compatibility <- .normalise_candidate_columns(compatibility)
    attr(compatibility, "annotation_metadata") <- list(
        schema_version = 1L,
        engine = "legacy-mass-match",
        ramp_version = NA_character_,
        provenance = "legacy db_3"
    )
    attr(compatibility, "annotation_source") <- "db_3-legacy"
    compatibility
}

.get_mz_annotations <- function(
    object,
    annotationSource = c("current", "auto", "legacy"),
    warnLegacy = TRUE
) {
    .select_mz_annotations(
        list(
            mz_annotation = .storedData(object, "mz_annotation"),
            db_3 = .storedData(object, "db_3")
        ),
        annotationSource = annotationSource,
        warnLegacy = warnLegacy
    )
}

# Select the annotation store associated with an explicit modality. Current
# annotateSM stores its modality key alongside the root-level candidate table.
.pathwayAnnotationObject <- function(object, altExp = NULL) {
    selected <- .experimentForAssay(object, altExp)
    alternatives <- if (inherits(object, "SingleCellExperiment")) SingleCellExperiment::altExpNames(object) else character()
    key <- if (!is.null(altExp) && length(altExp) && altExp %in% alternatives) altExp else "main"
    fields <- c("mz_annotation", "db_3")
    store <- .storedData(object, "modality_annotations")[[key]]
    if (!is.null(store)) {
        # Clear missing fields too: main still carries the latest root-level store,
        # which may belong to another modality.
        for (name in fields) selected <- .setStoredData(selected, name, store[[name]])
        return(selected)
    }
    if (key != "main" && any(vapply(fields, function(name) {
        !is.null(.storedData(selected, name))
    }, logical(1)))) {
        return(selected)
    }
    current <- .storedData(object, "mz_annotation")
    declared <- current$metadata$assay %||% "main"
    # Match annotateSM's modality keys. An extracted alternative experiment may
    # retain its former assay label, but is now the primary experiment itself.
    declared_key <- if (declared %in% alternatives) declared else "main"
    # Unlabelled historical root stores belong to main, never an arbitrary altExp.
    for (name in fields) {
        value <- if (identical(key, declared_key)) .storedData(object, name) else NULL
        selected <- .setStoredData(selected, name, value)
    }
    selected
}

.expand_annotation_column <- function(x, column) {
    if (!column %in% names(x)) {
        stop("Annotation result is missing required column: ", column)
    }
    x <- tidyr::separate_rows(
        as.data.frame(x, stringsAsFactors = FALSE),
        dplyr::all_of(column),
        sep = "\\s*;\\s*"
    )
    x[[column]] <- trimws(as.character(x[[column]]))
    x[!is.na(x[[column]]) & nzchar(x[[column]]), , drop = FALSE]
}

.preferred_chemical_metadata <- function(chemicalProperties, rampIds) {
    if (is.null(chemicalProperties) || !length(rampIds)) {
        return(data.frame(
            ramp_id = character(), common_name = character(),
            chem_source_id = character(), stringsAsFactors = FALSE
        ))
    }
    required <- c("ramp_id", "chem_source_id", "common_name")
    missing <- setdiff(required, names(chemicalProperties))
    if (length(missing)) {
        stop(
            "chemProps is missing required column(s): ",
            paste(missing, collapse = ", ")
        )
    }
    value <- as.data.frame(
        chemicalProperties[chemicalProperties$ramp_id %in% rampIds, required],
        stringsAsFactors = FALSE
    )
    if (!nrow(value)) {
        return(value)
    }
    source_type <- tolower(sub(":.*$", "", value$chem_source_id))
    source_priority <- match(
        source_type,
        c("hmdb", "chebi", "kegg", "lipidmaps", "refmet", "pubchem", "wikidata")
    )
    source_priority[is.na(source_priority)] <- 99L
    has_name <- !is.na(value$common_name) & nzchar(trimws(value$common_name))
    value <- value[order(value$ramp_id, !has_name, source_priority), , drop = FALSE]
    value <- value[!duplicated(value$ramp_id), , drop = FALSE]
    rownames(value) <- NULL
    value
}

.resolve_pathway_metabolite_annotations <- function(
    object,
    annotationSource = c("current", "auto", "legacy"),
    scoreThreshold = 0,
    chemicalProperties = NULL,
    warnLegacy = TRUE
) {
    annotationSource <- match.arg(annotationSource)
    if (!is.numeric(scoreThreshold) || length(scoreThreshold) != 1L ||
        !is.finite(scoreThreshold) || scoreThreshold < 0) {
        stop("scoreThreshold must be one non-negative finite number.")
    }
    annotations <- .get_mz_annotations(
        object,
        annotationSource = annotationSource, warnLegacy = warnLegacy
    )
    source_used <- attr(annotations, "annotation_source")
    metadata <- attr(annotations, "annotation_metadata")

    if (.annotation_has_current_schema(annotations)) {
        annotations <- .normalise_candidate_columns(annotations)
        annotations$mz_name <- .candidateFeatures(object, annotations)
        score <- .parseNumeric(annotations$score)
        annotations <- annotations[
            !is.na(annotations$mz_name) &
                is.finite(score) & score >= scoreThreshold, ,
            drop = FALSE
        ]
        value <- .expand_annotation_column(annotations, "ramp_ids")
        value$ramp_id <- toupper(as.character(value$ramp_ids))
        value <- value[grepl("^RAMP_C_", value$ramp_id), , drop = FALSE]
        if (!"adduct" %in% names(value)) value$adduct <- ""
        if (!"metabolite_names" %in% names(value)) value$metabolite_names <- NA_character_

        chemical <- .preferred_chemical_metadata(
            chemicalProperties, unique(value$ramp_id)
        )
        if (nrow(chemical)) {
            names(chemical)[names(chemical) == "common_name"] <- ".current_name"
            names(chemical)[names(chemical) == "chem_source_id"] <- ".current_source_id"
            value <- merge(
                value,
                chemical,
                by = "ramp_id",
                all.x = TRUE,
                sort = FALSE
            )
            named <- !is.na(value$.current_name) & nzchar(trimws(value$.current_name))
            value$metabolite_names[named] <- value$.current_name[named]
            value$chem_source_id <- value$.current_source_id
            value$.current_name <- NULL
            value$.current_source_id <- NULL
        } else {
            value$chem_source_id <- NA_character_
        }
        value$inputid <- value$ramp_id
    } else {
        if (scoreThreshold > 0) {
            warning(
                "scoreThreshold cannot be applied to a legacy unscored annotation.",
                call. = FALSE
            )
        }
        if (is.null(chemicalProperties)) {
            stop("Legacy metabolite annotations require the chemProps lookup table.")
        }
        annotations <- .normalise_candidate_columns(annotations)
        value <- .expand_annotation_column(annotations, "isomer_ids")
        value$chem_source_id <- trimws(as.character(value$isomer_ids))
        value$inputid <- value$chem_source_id
        value <- merge(
            chemicalProperties,
            value,
            by = "chem_source_id",
            sort = FALSE
        )
        if (!"mz_name" %in% names(value)) {
            value$mz_name <- paste0("mz-", value$observed_mz)
        }
        if (!"adduct" %in% names(value)) value$adduct <- ""
        if (!"metabolite_names" %in% names(value)) value$metabolite_names <- NA_character_
        canonical <- !is.na(value$common_name) & nzchar(trimws(value$common_name))
        value$metabolite_names[canonical] <- value$common_name[canonical]
    }

    if (!nrow(value)) {
        stop(
            "The selected annotation result contains no current RaMP compound IDs ",
            "for retained features at scoreThreshold = ", scoreThreshold, "."
        )
    }
    order_columns <- intersect(c("score", "ppm_error"), names(value))
    if (length(order_columns)) {
        score <- if ("score" %in% names(value)) {
            -.parseNumeric(value$score)
        } else {
            rep(0, nrow(value))
        }
        error <- if ("ppm_error" %in% names(value)) {
            .parseNumeric(value$ppm_error)
        } else {
            rep(0, nrow(value))
        }
        value <- value[order(
            value$mz_name,
            value$ramp_id,
            score,
            error,
            na.last = TRUE
        ), , drop = FALSE]
    }
    # The same neutral metabolite can match one observed feature through several
    # adduct hypotheses. Keep the highest-scoring interpretation so pathway
    # statistics and labels consume the ranking instead of arbitrary row order.
    key <- paste(value$mz_name, value$ramp_id, sep = "\r")
    value <- value[!duplicated(key), , drop = FALSE]
    attr(value, "annotation_source") <- source_used
    if (is.null(metadata)) metadata <- list()
    metadata$analysis_score_threshold <- scoreThreshold
    attr(value, "annotation_metadata") <- metadata
    rownames(value) <- NULL
    value
}

#' Inspect stored metabolite annotation provenance
#'
#' Reports whether downstream pathway functions will use the current indexed,
#' scored RaMP annotation pipeline or a legacy mass-match result.
#'
#' @param object A SingleCellExperiment, including SpatialExperiment.
#'
#' @return A named list (class `spamtp_annotation_info`) containing annotation
#'   schema, engine, RaMP version, resolved `raw_mz_column`, `maldi_matrix`,
#'   active `adducts`, provenance, and candidate count where available.
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' annotationInfo(spe)
#' @export
annotationInfo <- function(object) {
    current <- .storedData(object, "mz_annotation")
    if (is.list(current) && .annotation_has_current_schema(current$results)) {
        info <- current$metadata
        if (is.null(info$adducts) && "adduct" %in% names(current$results)) {
            info$adducts <- sort(unique(as.character(current$results$adduct)))
        }
        return(structure(info, class = "spamtp_annotation_info"))
    }
    compatibility <- .storedData(object, "db_3")
    if (.annotation_has_current_schema(compatibility)) {
        compat_norm <- .normalise_candidate_columns(compatibility)
        return(structure(
            list(
                schema_version = .spamtp_annotation_schema,
                engine = .spamtp_annotation_engine,
                ramp_version = .annotation_ramp_version(),
                provenance = "current-compatible db_3",
                adducts = if ("adduct" %in% names(compat_norm)) {
                    sort(unique(as.character(compat_norm$adduct)))
                } else {
                    character()
                },
                candidates = nrow(compatibility)
            ),
            class = "spamtp_annotation_info"
        ))
    }
    structure(
        list(
            schema_version = if (is.data.frame(compatibility)) 1L else NA_integer_,
            engine = if (is.data.frame(compatibility)) "legacy-mass-match" else NA_character_,
            ramp_version = NA_character_,
            provenance = if (is.data.frame(compatibility)) "legacy db_3" else "not annotated",
            candidates = if (is.data.frame(compatibility)) nrow(compatibility) else 0L
        ),
        class = "spamtp_annotation_info"
    )
}

#' Print stored metabolite annotation provenance
#'
#' @param x A `spamtp_annotation_info` list returned by [annotationInfo()].
#' @param ... Additional arguments reserved for print-method compatibility.
#'
#' @return `x`, invisibly.
#' @method print spamtp_annotation_info
#' @export
print.spamtp_annotation_info <- function(x, ...) {
    cat("SpaMTP metabolite annotation provenance\n")
    cat("  engine: ", x$engine %||% "none", " (schema ", x$schema_version %||% "NA", ")\n", sep = "")
    if (!is.null(x$provenance)) {
        cat("  provenance: ", x$provenance, "\n", sep = "")
    }
    if (!is.null(x$assay)) {
        cat("  experiment: ", x$assay, "\n", sep = "")
    }
    if (!is.null(x$raw_mz_column)) {
        cat("  m/z source: ", x$raw_mz_column, "\n", sep = "")
    }
    if (!is.null(x$polarity)) {
        cat("  polarity: ", x$polarity, "\n", sep = "")
    }
    if (!is.null(x$maldi_matrix)) {
        cat("  MALDI matrix: ", x$maldi_matrix, "\n", sep = "")
    }
    if (!is.null(x$adducts)) {
        add_chr <- as.character(x$adducts)
        if (length(add_chr) == 0L) {
            cat("  adducts: none\n")
        } else {
            cat("  adducts (", length(add_chr), "): ", paste(add_chr, collapse = ", "), "\n", sep = "")
        }
    }
    if (!is.null(x$ppm)) {
        cat("  ppm tolerance: ", x$ppm, "\n", sep = "")
    }
    if (!is.null(x$min_score)) {
        cat("  min score: ", x$min_score, "\n", sep = "")
    }
    if (!is.null(x$database)) {
        cat("  database: ", x$database, "\n", sep = "")
    }
    if (!is.null(x$ramp_version) && !is.na(x$ramp_version)) {
        cat("  RaMP version: ", x$ramp_version, "\n", sep = "")
    }
    cat("  stored candidates: ", x$candidates %||% 0L, "\n", sep = "")
    invisible(x)
}
