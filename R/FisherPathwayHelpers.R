.fisher_validate_input <- function(x, label) {
    allowed <- c("genes", "metabolites", "mzs")
    if (!is.list(x) || is.data.frame(x) || !length(x) ||
        is.null(names(x)) || anyNA(names(x)) || anyDuplicated(names(x)) ||
        !all(names(x) %in% allowed)) {
        stop(label, " must be a named list with unique keys: genes, metabolites, mzs.",
            call. = FALSE
        )
    }
    for (key in names(x)) {
        value <- x[[key]]
        if ((!is.null(value) && !is.character(value) && !is.numeric(value)) ||
            !is.null(dim(value)) || anyNA(value) ||
            any(!nzchar(trimws(as.character(value))))) {
            stop(label, "$", key, " must be a vector without missing or blank values.",
                call. = FALSE
            )
        }
        if (key == "mzs") {
            value <- .parseNumeric(sub(
                "^mz[-_]", "", trimws(as.character(value)),
                ignore.case = TRUE
            ))
            if (any(!is.finite(value) | value <= 0)) {
                stop(label, "$mzs must contain positive finite masses, optionally prefixed by mz- or mz_.",
                    call. = FALSE
                )
            }
        } else {
            value <- trimws(as.character(value))
        }
        x[key] <- list(unique(value))
    }
    x
}

.fisher_modalities <- function(x) {
    unique(ifelse(names(x) == "genes", "G", "C"))
}

# Map source IDs first, then common names for otherwise unmatched queries.
# Keep all distinct RaMP mappings, but never count aliases as separate analytes.
.fisher_map_ids <- function(ids, type, source, knownIds) {
    query <- unique(tolower(ids))
    source <- source[grepl(paste0("^RAMP_", type, "_"), source$rampId), , drop = FALSE]
    key <- tolower(source$sourceId)
    selected <- key %in% query
    result <- data.frame(
        input = key[selected],
        rampId = source$rampId[selected]
    )
    direct <- knownIds[grepl(paste0("^RAMP_", type, "_"), knownIds) &
        tolower(knownIds) %in% query]
    result <- rbind(
        result,
        data.frame(input = tolower(direct), rampId = direct)
    )
    if ("commonName" %in% names(source)) {
        key <- tolower(source$commonName)
        selected <- key %in% setdiff(query, result$input)
        result <- rbind(
            result,
            data.frame(input = key[selected], rampId = source$rampId[selected])
        )
    }
    unique(result)
}

.fisher_map_inputs <- function(
    foreground,
    universe,
    resources,
    args,
    verbose,
    geneIndex = NULL
) {
    source <- as.data.frame(resources$source_df)
    known_ids <- unique(c(
        source$rampId, resources$analyte$rampId,
        resources$analytehaspathway$rampId
    ))
    source <- source[!is.na(source$rampId) & nzchar(source$rampId), , drop = FALSE]
    known_ids <- known_ids[!is.na(known_ids) & nzchar(known_ids)]
    inputs <- list(Analyte = foreground, universe = universe)
    maps <- list()
    gene_audit <- NULL
    for (key in c("genes", "metabolites")) {
        ids <- unique(c(foreground[[key]], universe[[key]]))
        if (key == "genes" && !is.null(geneIndex)) {
            gene_audit <- .map_gene_index(
                as.character(ids),
                geneIndex,
                verbose = FALSE
            )
            keep <- gene_audit$status %in% c("mapped", "mapped_ramp_only")
            maps[[key]] <- data.frame(
                input = tolower(gene_audit$input[keep]),
                rampId = gene_audit$canonical_ramp_id[keep]
            )
        } else {
            maps[[key]] <- .fisher_map_ids(
                ids, if (key == "genes") "G" else "C", source, known_ids
            )
        }
    }
    masses <- unique(c(foreground$mzs, universe$mzs))
    mz_map <- data.frame(
        input = numeric(),
        rampId = character(),
        adduct = character()
    )
    if (length(masses)) {
        verbose_message(
            "Annotating foreground and universe m/z values together ...",
            verbose
        )
        if (is.null(args$db) && is.null(args$index)) args$db <- resources$chem_props
        annotations <- .normalise_candidate_columns(do.call(annotateTable, c(list(
            mzDf = data.frame(row_id = seq_along(masses), mz = masses),
            verbose = verbose
        ), args)))
        # The current engine can also wrap legacy chemical databases without RaMP
        # IDs. Use source identifiers only for rows lacking a current RaMP ID.
        expanded <- .expand_annotation_column(annotations, "ramp_ids")
        expanded$ramp_ids <- toupper(expanded$ramp_ids)
        expanded <- expanded[expanded$ramp_ids %in% known_ids &
            grepl("^RAMP_C_", expanded$ramp_ids), , drop = FALSE]
        mz_map <- data.frame(
            input = expanded$observed_mz, rampId = expanded$ramp_ids,
            adduct = expanded$adduct
        )
        legacy <- annotations[is.na(annotations$ramp_ids) |
            !nzchar(trimws(annotations$ramp_ids)), , drop = FALSE]
        if (nrow(legacy)) {
            legacy <- .expand_annotation_column(legacy, "isomer_ids")
            mapping <- .fisher_map_ids(legacy$isomer_ids, "C", source, known_ids)
            legacy$input <- tolower(legacy$isomer_ids)
            legacy <- merge(legacy, mapping, by = "input")
            mz_map <- rbind(mz_map, data.frame(
                input = legacy$observed_mz,
                rampId = legacy$rampId, adduct = legacy$adduct
            ))
        }
    }
    map_input <- function(label, x) {
        map_key <- function(key, values) {
            if (key == "mzs") {
                selected <- mz_map[mz_map$input %in% values, , drop = FALSE]
                rows <- data.frame(
                    rampId = selected$rampId, sourceId = selected$rampId,
                    mz = selected$input, adduct = selected$adduct
                )
                missing <- setdiff(values, selected$input)
            } else {
                selected <- maps[[key]][maps[[key]]$input %in% tolower(values), , drop = FALSE]
                rows <- data.frame(
                    rampId = selected$rampId, sourceId = selected$input,
                    mz = rep(NA_real_, nrow(selected)),
                    adduct = rep(NA_character_, nrow(selected))
                )
                missing <- values[!tolower(values) %in% selected$input]
            }
            if (length(missing)) {
                warning(label, "$", key, ": ", length(missing),
                    " unmapped value(s) excluded; see attr(result, 'enrichment')$unmapped.",
                    call. = FALSE
                )
            }
            list(rows = rows, missing = missing)
        }
        keys <- Map(map_key, names(x), x)
        rows <- do.call(rbind, c(
            list(data.frame(
                rampId = character(), sourceId = character(),
                mz = numeric(), adduct = character()
            )),
            unname(lapply(keys, `[[`, "rows"))
        ))
        rows <- unique(rows)
        rows$commonName <- if ("commonName" %in% names(source)) {
            as.character(source$commonName[match(rows$rampId, source$rampId)])
        } else {
            rep(NA_character_, nrow(rows))
        }
        missing_name <- is.na(rows$commonName) | !nzchar(rows$commonName)
        rows$commonName[missing_name] <- rows$rampId[missing_name]
        list(rows = rows, missing = lapply(keys, `[[`, "missing"))
    }
    results <- Map(map_input, names(inputs), inputs)
    list(
        mapped = lapply(results, `[[`, "rows"),
        unmapped = lapply(results, `[[`, "missing"), gene_audit = gene_audit
    )
}

.fisher_pathway_details <- function(sets, foreground, mapped) {
    hits <- lapply(sets, intersect, y = foreground)
    collapse <- function(ids, type, column) {
        value <- mapped[mapped$rampId %in% ids &
            grepl(paste0("^RAMP_", type, "_"), mapped$rampId), column]
        paste(unique(value[!is.na(value) & nzchar(value)]), collapse = ";")
    }
    result <- data.frame(row.names = seq_along(sets))
    for (type in c("C", "G")) {
        prefix <- if (type == "C") "metabolite" else "gene"
        result[[paste0(prefix, "_name_list")]] <- vapply(
            hits, collapse, character(1),
            type = type, column = "commonName"
        )
        result[[paste0(prefix, "_id_list")]] <- vapply(
            hits, collapse, character(1),
            type = type, column = "sourceId"
        )
    }
    result$adduct_info <- vapply(hits, function(ids) {
        x <- mapped[mapped$rampId %in% ids & !is.na(mapped$mz) &
            !is.na(mapped$adduct), , drop = FALSE]
        if (!nrow(x)) {
            return("")
        }
        paste(unique(paste0(x$mz, "[", x$adduct, "]")), collapse = ";")
    }, character(1))
    result
}
