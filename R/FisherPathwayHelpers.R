.fisher_validate_input <- function(x, label) {
    allowed <- c("genes", "metabolites", "mzs")
    if (!is.list(x) || is.data.frame(x) || !length(x) ||
        is.null(names(x)) || anyNA(names(x)) || anyDuplicated(names(x)) ||
        !all(names(x) %in% allowed)) {
        stop(
            label,
            " must be a named list with unique keys: genes, metabolites, mzs.",
            call. = FALSE
        )
    }
    for (key in names(x)) {
        value <- x[[key]]
        if ((!is.null(value) && !is.character(value) && !is.numeric(value)) ||
            !is.null(dim(value)) || anyNA(value) ||
            any(!nzchar(trimws(as.character(value))))) {
            stop(
                label, "$", key,
                " must be a vector without missing or blank values.",
                call. = FALSE
            )
        }
        if (key == "mzs") {
            value <- if (is.numeric(value)) {
                as.numeric(value)
            } else {
                .parseNumeric(sub(
                    "^mz[-_]", "", trimws(as.character(value)),
                    ignore.case = TRUE
                ))
            }
            if (any(!is.finite(value) | value <= 0)) {
                stop(
                    label,
                    "$mzs must contain positive finite masses, optionally prefixed by mz- or mz_.",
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

.fisher_mz_key <- function(mz) {
    if (!length(mz)) {
        return(character())
    }
    num <- as.numeric(mz)
    u <- unique(num)
    keys <- paste0("MZ:", sprintf("%.17g", u))
    keys[match(num, u)]
}

# Snap foreground m/z values to universe$mzs when separated only by sub-uDa
# floating-point representation jitter (<= max(1e-6 Da, 0.1 ppm)), while leaving
# genuinely distinct masses untouched so out-of-universe peaks still error.
.fisher_snap_vector <- function(values, referenceMzs) {
    if (!length(values) || !length(referenceMzs)) {
        return(as.numeric(values))
    }
    u_sorted <- sort(unique(as.numeric(referenceMzs)))
    fg <- as.numeric(values)
    exact <- fg %in% u_sorted
    if (all(exact)) {
        return(fg)
    }
    need <- which(!exact)
    pos <- findInterval(fg[need], u_sorted)
    lo <- pmax(1L, pos)
    hi <- pmin(length(u_sorted), pos + 1L)
    d_lo <- abs(fg[need] - u_sorted[lo])
    d_hi <- abs(fg[need] - u_sorted[hi])
    nearest <- ifelse(d_lo <= d_hi, u_sorted[lo], u_sorted[hi])
    dist <- pmin(d_lo, d_hi)
    tol <- pmax(1e-6, abs(nearest) * 1e-7)
    snap <- dist <= tol
    fg[need[snap]] <- nearest[snap]
    fg
}

.fisher_snap_foreground_mzs <- function(foregroundMzs, universeMzs) {
    unique(.fisher_snap_vector(foregroundMzs, universeMzs))
}

.fisher_dedup_rows <- function(df, cols = names(df)) {
    n <- nrow(df)
    if (n <= 1L) {
        return(df)
    }
    codes <- lapply(cols, function(col) {
        v <- df[[col]]
        u <- unique(v)
        match(v, u)
    })
    if (length(codes) == 1L) {
        keep <- !duplicated.default(codes[[1L]])
    } else {
        # Combine integer codes into exact double keys when product < 2^53, else paste integers
        max_bases <- vapply(codes, max, integer(1), na.rm = TRUE)
        if (prod(as.double(max_bases) + 1) < 4.5e15) {
            acc <- as.double(codes[[1L]])
            for (j in 2:length(codes)) {
                acc <- acc * (as.double(max_bases[[j]]) + 1) + as.double(codes[[j]])
            }
            keep <- !duplicated.default(acc)
        } else {
            keep <- !duplicated.default(do.call(paste, c(codes, list(sep = ":"))))
        }
    }
    df[keep, , drop = FALSE]
}

.fisher_has_reusable_annotations <- function(annExp) {
    if (is.null(annExp) || !methods::is(annExp, "SummarizedExperiment")) {
        return(FALSE)
    }
    current <- .storedData(annExp, "mz_annotation")
    if (is.list(current) && .annotation_has_current_schema(current$results)) {
        return(TRUE)
    }
    compat <- .storedData(annExp, "db_3")
    .annotation_has_current_schema(compat)
}

.fisher_object_feature_mzs <- function(annExp) {
    rd <- SummarizedExperiment::rowData(annExp)
    rn <- rownames(annExp)
    declared <- .storedData(annExp, "mz_annotation")$metadata$raw_mz_column
    mz_cols <- intersect(c(declared, "raw_mz", "mz"), colnames(rd))
    masses <- if (length(mz_cols)) {
        as.numeric(rd[[mz_cols[[1L]]]])
    } else {
        .massValues(rd, rn)
    }
    if (!is.null(rn) && length(masses) == length(rn)) {
        names(masses) <- rn
    }
    if (.fisher_has_reusable_annotations(annExp) && !is.null(rn) &&
        !anyDuplicated(rn) && all(nzchar(rn))) {
        cands <- .currentAnnotationCandidates(annExp)
        if (nrow(cands) && all(c("feature", "observed_mz") %in% names(cands))) {
            cands_first <- cands[!duplicated(cands$feature), , drop = FALSE]
            idx <- match(cands_first$feature, rn)
            ok <- !is.na(idx) & is.finite(cands_first$observed_mz)
            masses[idx[ok]] <- as.numeric(cands_first$observed_mz[ok])
        }
    }
    masses
}

.fisher_features_to_mzs <- function(features, annExp, expMzs, label) {
    if (is.null(features) || (!is.character(features) && !is.numeric(features)) ||
        !is.null(dim(features)) || anyNA(features) ||
        any(!nzchar(trimws(as.character(features))))) {
        stop(
            label,
            " must be a vector of feature names or positive finite m/z values without missing values.",
            call. = FALSE
        )
    }
    if (!length(features)) {
        return(numeric())
    }
    rn <- rownames(annExp)
    if (is.numeric(features)) {
        vals <- as.numeric(features)
        if (any(!is.finite(vals) | vals <= 0)) {
            stop(label, " must contain positive finite m/z values.", call. = FALSE)
        }
        snapped <- .fisher_snap_foreground_mzs(vals, expMzs)
        unmatched <- setdiff(snapped, expMzs)
        if (length(unmatched) && !is.null(rn)) {
            matched_rn <- findNearestMZ(annExp, unmatched)
            snapped[match(unmatched, snapped)] <- unname(expMzs[match(matched_rn, rn)])
        }
        return(unique(as.numeric(snapped)))
    }
    feats <- trimws(as.character(features))
    if (!is.null(rn) && all(feats %in% rn)) {
        return(unique(unname(as.numeric(expMzs[match(feats, rn)]))))
    }
    in_rn <- if (!is.null(rn)) feats %in% rn else rep(FALSE, length(feats))
    out_mzs <- numeric(length(feats))
    if (any(in_rn)) {
        out_mzs[in_rn] <- unname(as.numeric(expMzs[match(feats[in_rn], rn)]))
    }
    rem <- feats[!in_rn]
    parsed <- .parseNumeric(sub("^mz[-_]", "", rem, ignore.case = TRUE))
    if (any(!is.finite(parsed) | parsed <= 0)) {
        bad <- unique(rem[!is.finite(parsed) | parsed <= 0])
        stop(
            "Unknown feature(s) in `object`: ",
            paste(utils::head(bad, 10L), collapse = ", "),
            ".",
            call. = FALSE
        )
    }
    snapped_rem <- .fisher_snap_foreground_mzs(parsed, expMzs)
    still_out <- !snapped_rem %in% expMzs
    if (any(still_out)) {
        stop(
            "Unknown feature(s) in `object`: ",
            paste(utils::head(rem[still_out], 10L), collapse = ", "),
            ".",
            call. = FALSE
        )
    }
    out_mzs[!in_rn] <- snapped_rem
    unique(out_mzs)
}

.fisher_resolve_experiment_inputs <- function(
    analytes,
    universe,
    object,
    features,
    altExp,
    verbose
) {
    if (methods::is(analytes, "SummarizedExperiment")) {
        if (!is.null(object) && !identical(object, analytes)) {
            stop(
                "Supply the experiment in either `analytes` or `object`, not both.",
                call. = FALSE
            )
        }
        if (is.null(features)) {
            stop(
                "When passing a SummarizedExperiment or SpatialExperiment as `analytes`, ",
                "supply foreground feature IDs or m/z values in `features`.",
                call. = FALSE
            )
        }
        object <- analytes
        analytes <- list(features = features)
    } else if (!is.null(features)) {
        stop(
            "Use `features` only when `analytes` is a SummarizedExperiment or SpatialExperiment; ",
            "otherwise supply `analytes = list(features = ...)` with `object` or `list(mzs = ...)`.",
            call. = FALSE
        )
    }

    if (is.null(object)) {
        if ((is.list(analytes) && "features" %in% names(analytes)) ||
            (is.list(universe) && "features" %in% names(universe))) {
            stop(
                "`features` entries require supplying an annotated SummarizedExperiment or SpatialExperiment in `object`.",
                call. = FALSE
            )
        }
        return(list(
            analytes = analytes,
            universe = universe,
            ann_exp = NULL,
            exp_mzs = NULL,
            reuse_annotations = FALSE
        ))
    }

    if (!methods::is(object, "SummarizedExperiment")) {
        stop(
            "`object` must be NULL or a SummarizedExperiment / SpatialExperiment.",
            call. = FALSE
        )
    }
    ann_exp <- if (methods::is(object, "SingleCellExperiment")) {
        .pathwayAnnotationObject(object, altExp)
    } else {
        object
    }
    exp_mzs <- .fisher_object_feature_mzs(ann_exp)
    valid_exp_mzs <- unique(as.numeric(exp_mzs[is.finite(exp_mzs) & exp_mzs > 0]))
    if (!length(valid_exp_mzs)) {
        stop("`object` contains no positive finite feature m/z values.", call. = FALSE)
    }

    convert_features_entry <- function(lst, label) {
        if (is.list(lst) && !is.data.frame(lst) && "features" %in% names(lst)) {
            f_mzs <- .fisher_features_to_mzs(
                lst$features, ann_exp, exp_mzs, paste0(label, "$features")
            )
            lst$features <- NULL
            lst$mzs <- unique(c(lst$mzs, f_mzs))
        }
        lst
    }
    analytes <- convert_features_entry(analytes, "analytes")
    universe <- convert_features_entry(universe, "universe")

    if (is.null(universe) && is.list(analytes) && !is.data.frame(analytes) &&
        identical(names(analytes), "mzs")) {
        universe <- list(mzs = valid_exp_mzs)
        verbose_message(
            paste0(
                "Using ", length(valid_exp_mzs),
                " measured m/z features from `object` as background universe."
            ),
            verbose
        )
    }
    if (is.list(analytes) && !is.null(analytes$mzs)) {
        analytes$mzs <- .fisher_snap_foreground_mzs(analytes$mzs, valid_exp_mzs)
    }
    if (is.list(universe) && !is.null(universe$mzs)) {
        universe$mzs <- .fisher_snap_foreground_mzs(universe$mzs, valid_exp_mzs)
    }

    list(
        analytes = analytes,
        universe = universe,
        ann_exp = ann_exp,
        exp_mzs = valid_exp_mzs,
        reuse_annotations = .fisher_has_reusable_annotations(ann_exp)
    )
}

.fisher_filter_pathway_sources <- function(
    pathwayIndex,
    resources,
    pathwaySources,
    organism,
    verbose
) {
    meta <- as.data.frame(pathwayIndex$metadata)
    if (!nrow(meta) || !"type" %in% names(meta)) {
        if (!is.null(pathwaySources) &&
            !(is.character(pathwaySources) && length(pathwaySources) == 1L &&
                tolower(trimws(pathwaySources)) == "all")) {
            stop(
                "Cannot filter by `pathwaySources` because pathway metadata has no `type` column.",
                call. = FALSE
            )
        }
        return(list(pathway_index = pathwayIndex, resources = resources))
    }

    types_lc <- tolower(trimws(as.character(meta$type)))
    types_lc[is.na(types_lc)] <- ""
    cats_lc <- if ("pathwayCategory" %in% names(meta)) {
        v <- tolower(trimws(as.character(meta$pathwayCategory)))
        v[is.na(v)] <- ""
        v
    } else {
        rep("", nrow(meta))
    }

    canonical_map <- list(
        kegg = "kegg",
        reactome = "reactome",
        wiki = c("wiki", "wikipathways", "wikipathway"),
        wikipathways = c("wiki", "wikipathways", "wikipathway"),
        wikipathway = c("wiki", "wikipathways", "wikipathway"),
        hmdb = c("hmdb", "smpdb", "smpdb3"),
        smpdb = c("hmdb", "smpdb", "smpdb3"),
        smpdb3 = c("hmdb", "smpdb", "smpdb3"),
        pfocr = "pfocr"
    )

    keep_mask <- NULL
    if (is.null(pathwaySources)) {
        org_lc <- if (is.character(organism) && length(organism) == 1L && !is.na(organism)) {
            tolower(trimws(organism))
        } else {
            "homo sapiens"
        }
        is_nonhuman <- nzchar(org_lc) && !org_lc %in% c("homo sapiens", "human", "custom")
        has_human_centric <- any(types_lc %in% c("hmdb", "pfocr") | cats_lc == "smpdb3")
        has_curated <- any(types_lc %in% c("kegg", "reactome", "wiki", "wikipathways"))
        if (is_nonhuman && has_human_centric && has_curated) {
            keep_mask <- !(types_lc %in% c("hmdb", "pfocr") | cats_lc == "smpdb3")
            verbose_message(
                paste0(
                    "Restricting pathway enrichment for organism '", organism,
                    "' to curated multi-species pathway sources (kegg, reactome, wikipathways; ",
                    "excluding human-centric hmdb/SMPDB and pfocr sets). ",
                    "Set pathwaySources = 'all' to test all RaMP pathway sets."
                ),
                verbose
            )
        }
    } else {
        if (!is.character(pathwaySources) || !length(pathwaySources) ||
            anyNA(pathwaySources) || any(!nzchar(trimws(pathwaySources)))) {
            stop(
                "`pathwaySources` must be NULL, 'all', or a non-empty character vector of pathway sources ",
                "(e.g. c('kegg', 'reactome', 'wikipathways')).",
                call. = FALSE
            )
        }
        req <- unique(tolower(trimws(pathwaySources)))
        if (!("all" %in% req)) {
            observed <- unique(c(types_lc[nzchar(types_lc)], cats_lc[nzchar(cats_lc)]))
            valid_tokens <- unique(c(names(canonical_map), observed))
            unknown <- setdiff(req, valid_tokens)
            if (length(unknown)) {
                stop(
                    "Unknown `pathwaySources` value(s): ",
                    paste(unknown, collapse = ", "),
                    ". Available sources: ",
                    paste(sort(unique(c("all", names(canonical_map), observed))), collapse = ", "),
                    ".",
                    call. = FALSE
                )
            }
            expanded <- unique(unlist(lapply(req, function(tok) {
                if (tok %in% names(canonical_map)) canonical_map[[tok]] else tok
            }), use.names = FALSE))
            keep_mask <- (types_lc %in% expanded) | (cats_lc %in% expanded)
        }
    }

    if (is.null(keep_mask) || all(keep_mask)) {
        return(list(pathway_index = pathwayIndex, resources = resources))
    }

    kept_pids <- as.character(meta$pathwayRampId[keep_mask])
    pathwayIndex$metadata <- meta[keep_mask, , drop = FALSE]
    rownames(pathwayIndex$metadata) <- NULL
    pathwayIndex$members <- pathwayIndex$members[kept_pids]
    pathwayIndex$raw_members <- pathwayIndex$raw_members[kept_pids]
    pathwayIndex$conflicting_members <- pathwayIndex$conflicting_members[kept_pids]
    if (!is.null(resources$pathway)) {
        resources$pathway <- resources$pathway[
            resources$pathway$pathwayRampId %in% kept_pids, ,
            drop = FALSE
        ]
    }
    if (!is.null(resources$analytehaspathway)) {
        resources$analytehaspathway <- resources$analytehaspathway[
            resources$analytehaspathway$pathwayRampId %in% kept_pids, ,
            drop = FALSE
        ]
    }
    list(pathway_index = pathwayIndex, resources = resources)
}

# Map source IDs first, then common names for otherwise unmatched queries.
# Keep all distinct RaMP mappings, but never count aliases as separate analytes.
.fisher_map_ids <- function(ids, type, source, knownIds) {
    if (!length(ids)) {
        return(data.frame(input = character(), rampId = character()))
    }
    query <- unique(tolower(ids))
    prefix <- paste0("RAMP_", type, "_")
    source <- source[!is.na(source$rampId) & startsWith(source$rampId, prefix), , drop = FALSE]
    key <- tolower(source$sourceId)
    selected <- key %in% query
    result <- data.frame(
        input = key[selected],
        rampId = source$rampId[selected]
    )
    direct <- knownIds[startsWith(knownIds, prefix) & (tolower(knownIds) %in% query)]
    result <- rbind(
        result,
        data.frame(input = tolower(direct), rampId = direct)
    )
    if ("commonName" %in% names(source)) {
        rem_query <- setdiff(query, result$input)
        if (length(rem_query)) {
            key <- tolower(source$commonName)
            selected <- key %in% rem_query
            result <- rbind(
                result,
                data.frame(input = key[selected], rampId = source$rampId[selected])
            )
        }
    }
    unique(result)
}

.fisher_normalize_adduct <- function(adduct) {
    a <- trimws(as.character(adduct))
    a[is.na(a)] <- ""
    gsub("^\\[|\\][0-9]*[+-]?$", "", a)
}

# Parse semicolon-delimited ramp_ids once per unique string instead of running
# tidyr::separate_rows() across tens of thousands of wide candidate rows.
.fisher_parse_ramp_c_strings <- function(rampStrings, knownIds) {
    raw_chr <- as.character(rampStrings)
    raw_chr[is.na(raw_chr)] <- ""
    uniq_str <- unique(raw_chr)
    parts_u <- strsplit(toupper(uniq_str), "\\s*;\\s*", perl = TRUE)
    lens_u <- lengths(parts_u)
    if (!sum(lens_u)) {
        return(rep(list(character()), length(raw_chr)))
    }
    flat_u <- trimws(unlist(parts_u, use.names = FALSE))
    valid_u <- startsWith(flat_u, "RAMP_C_") & (flat_u %in% knownIds)
    grp_u <- rep.int(seq_along(uniq_str), lens_u)[valid_u]
    cleaned_u <- vector("list", length(uniq_str))
    cleaned_u[] <- list(character())
    if (length(grp_u)) {
        split_v <- split(flat_u[valid_u], grp_u)
        cleaned_u[as.integer(names(split_v))] <- lapply(split_v, unique)
    }
    cleaned_u[match(raw_chr, uniq_str)]
}

# Partition mapped m/z peaks into disjoint empirical adduct/isotope groups (ECs)
# without transitive isomer chaining:
# 1. Non-chaining 3-ppm neutral-mass bins collapse exact-mass isomers.
# 2. Core monomeric adducts anchored by a primary ion greedily group co-occurring
#    [M+H]+ / [M+Na]+ / [M+K]+ / [M-H]- / [M+Cl]- peaks sharing a neutral mass.
# 3. Unassigned +1.003355 / |z| (13C M+1) peaks attach to their parent peak's EC.
# 4. Multi-peak groups keep their shared anchor neutral mass's RAMP_C_* IDs so
#    accidental secondary-adduct hypotheses do not inflate multi-peak groups.
.fisher_build_empirical_groups <- function(
    masses,
    universeMzs,
    annotations,
    knownIds,
    source,
    ppm = 5,
    buildFullMap = TRUE,
    keepAdducts = TRUE
) {
    known_c <- knownIds[startsWith(knownIds, "RAMP_C_")]
    empty_map <- data.frame(
        input = numeric(),
        rampId = character(),
        adduct = character(),
        ecKey = character(),
        stringsAsFactors = FALSE
    )
    if (!nrow(annotations) || !length(masses) || !length(known_c)) {
        return(list(
            mz_map_all = empty_map,
            mz_map_ec = empty_map,
            mapped_mzs = numeric(),
            ambiguous_mzs = numeric(),
            n_groups = 0L
        ))
    }

    parsed_c <- .fisher_parse_ramp_c_strings(annotations$ramp_ids, known_c)
    lens_c <- lengths(parsed_c)

    # Legacy fallback for rows without current RaMP IDs
    no_ramp <- which(lens_c == 0L)
    if (length(no_ramp) && "isomer_ids" %in% names(annotations)) {
        iso_chr <- as.character(annotations$isomer_ids[no_ramp])
        iso_chr[is.na(iso_chr)] <- ""
        has_iso <- nzchar(trimws(iso_chr))
        if (any(has_iso)) {
            leg_rows <- no_ramp[has_iso]
            parts_iso <- strsplit(iso_chr[has_iso], "\\s*;\\s*", perl = TRUE)
            flat_iso <- trimws(unlist(parts_iso, use.names = FALSE))
            iso_map <- .fisher_map_ids(flat_iso, "C", source, known_c)
            if (nrow(iso_map)) {
                by_inp <- split(iso_map$rampId, iso_map$input)
                for (ii in seq_along(leg_rows)) {
                    r_hits <- unique(unlist(
                        by_inp[tolower(trimws(parts_iso[[ii]]))],
                        use.names = FALSE
                    ))
                    if (length(r_hits)) {
                        parsed_c[[leg_rows[[ii]]]] <- r_hits
                    }
                }
                lens_c <- lengths(parsed_c)
            }
        }
    }

    has_c <- which(lens_c > 0L)
    if (!length(has_c)) {
        return(list(
            mz_map_all = empty_map,
            mz_map_ec = empty_map,
            mapped_mzs = numeric(),
            ambiguous_mzs = numeric(),
            n_groups = 0L
        ))
    }

    sub_ann <- annotations[has_c, , drop = FALSE]
    parts_c <- parsed_c[has_c]
    lens_sub <- lengths(parts_c)

    # Compute mapped_mzs and ambiguous_mzs directly without materialising 400k rows
    obs_num <- as.numeric(sub_ann$observed_mz)
    obs_keys_all <- .fisher_mz_key(obs_num)
    uniq_obs_keys <- unique(obs_keys_all)
    mapped_mzs <- obs_num[match(uniq_obs_keys, obs_keys_all)]
    obs_grp <- match(obs_keys_all, uniq_obs_keys)
    is_ambig_grp <- logical(length(uniq_obs_keys))
    if (any(lens_sub > 1L)) {
        is_ambig_grp[unique(obs_grp[lens_sub > 1L])] <- TRUE
    }
    rem_rows <- which(!is_ambig_grp[obs_grp])
    if (length(rem_rows)) {
        rem_g <- obs_grp[rem_rows]
        rem_r <- vapply(parts_c[rem_rows], `[[`, character(1), 1L)
        ord_g <- order(rem_g)
        rem_g_s <- rem_g[ord_g]
        rem_r_s <- rem_r[ord_g]
        diff_same_g <- c(FALSE, (rem_g_s[-1L] == rem_g_s[-length(rem_g_s)]) &
            (rem_r_s[-1L] != rem_r_s[-length(rem_r_s)]))
        if (any(diff_same_g)) {
            is_ambig_grp[unique(rem_g_s[diff_same_g])] <- TRUE
        }
    }
    ambiguous_mzs <- sort(unique(mapped_mzs[is_ambig_grp]))

    mz_map_all <- if (isTRUE(buildFullMap)) {
        .fisher_dedup_rows(data.frame(
            input = rep.int(obs_num, lens_sub),
            rampId = unlist(parts_c, use.names = FALSE),
            adduct = if (isTRUE(keepAdducts)) {
                rep.int(as.character(sub_ann$adduct), lens_sub)
            } else {
                rep.int(NA_character_, sum(lens_sub))
            },
            stringsAsFactors = FALSE
        ))
    } else {
        empty_map
    }

    # Build empirical groups over mapped universe peaks
    u_mzs <- if (length(universeMzs)) unique(as.numeric(universeMzs)) else unique(as.numeric(masses))
    u_keys <- .fisher_mz_key(u_mzs)
    p_idx <- match(obs_keys_all, u_keys)
    in_u <- which(!is.na(p_idx))
    if (!length(in_u)) {
        if (nrow(mz_map_all)) mz_map_all$ecKey <- .fisher_mz_key(mz_map_all$input)
        return(list(
            mz_map_all = mz_map_all,
            mz_map_ec = mz_map_all,
            mapped_mzs = mapped_mzs,
            ambiguous_mzs = ambiguous_mzs,
            n_groups = 0L
        ))
    }

    sub_u <- data.frame(
        peak_idx = p_idx[in_u],
        adduct_raw = as.character(sub_ann$adduct[in_u]),
        adduct = .fisher_normalize_adduct(sub_ann$adduct[in_u]),
        neutral_mass = if ("neutral_mass" %in% names(sub_ann)) {
            as.numeric(sub_ann$neutral_mass[in_u])
        } else {
            rep(NA_real_, length(in_u))
        },
        charge = if ("charge" %in% names(sub_ann)) {
            pmax(1L, abs(as.integer(sub_ann$charge[in_u])))
        } else {
            rep(1L, length(in_u))
        },
        score = if ("score" %in% names(sub_ann)) {
            as.numeric(sub_ann$score[in_u])
        } else {
            rep(1, length(in_u))
        },
        mass_score = if ("mass_score" %in% names(sub_ann)) {
            as.numeric(sub_ann$mass_score[in_u])
        } else {
            rep(NA_real_, length(in_u))
        },
        stringsAsFactors = FALSE
    )
    sub_u$charge[is.na(sub_u$charge) | sub_u$charge < 1L] <- 1L
    sub_u$score[!is.finite(sub_u$score)] <- 0
    bad_ms <- !is.finite(sub_u$mass_score)
    sub_u$mass_score[bad_ms] <- sub_u$score[bad_ms]
    parts_u <- parts_c[in_u]

    mapped_peaks <- sort(unique(sub_u$peak_idx))
    n_mapped <- length(mapped_peaks)
    sub_u$lp <- match(sub_u$peak_idx, mapped_peaks)
    m_mzs <- u_mzs[mapped_peaks]

    # Non-chaining 3-ppm neutral-mass bins so isomers share one candidate mass ID
    has_nm <- is.finite(sub_u$neutral_mass) & sub_u$neutral_mass > 0
    nm_id <- integer(nrow(sub_u))
    if (any(has_nm)) {
        nm_uniq <- sort(unique(sub_u$neutral_mass[has_nm]))
        bin_uniq <- integer(length(nm_uniq))
        cur_bin <- 1L
        anchor_m <- nm_uniq[1L]
        bin_uniq[1L] <- 1L
        if (length(nm_uniq) > 1L) {
            for (k in 2:length(nm_uniq)) {
                if (nm_uniq[k] - anchor_m <= max(1e-4, anchor_m * 3e-6)) {
                    bin_uniq[k] <- cur_bin
                } else {
                    cur_bin <- cur_bin + 1L
                    anchor_m <- nm_uniq[k]
                    bin_uniq[k] <- cur_bin
                }
            }
        }
        nm_id[has_nm] <- bin_uniq[match(sub_u$neutral_mass[has_nm], nm_uniq)]
    }
    if (any(!has_nm)) {
        sig <- vapply(parts_u[!has_nm], function(v) paste(sort(v), collapse = ";"), character(1))
        nm_id[!has_nm] <- max(0L, nm_id) + as.integer(factor(sig))
    }
    sub_u$nm_id <- nm_id

    core_adducts <- c(
        "M+H", "M+Na", "M+K", "M+NH4", "M+Li", "M+H-H2O", "M+H-2H2O",
        "M-H", "M+Cl", "M+Br", "M+FA-H", "M+Hac-H", "M+CH3COO-H", "M-H-H2O"
    )
    primary_adducts <- c("M+H", "M+Na", "M+K", "M+NH4", "M-H", "M+Cl", "M+FA-H")
    anchor_adducts <- c("M+H", "M-H")

    core_idx <- which(sub_u$adduct %in% core_adducts)
    grp_of_lp <- integer(n_mapped)
    grp_anchor_nm <- integer(0)
    g_cnt <- 0L

    if (length(core_idx)) {
        cr <- sub_u[core_idx, c("nm_id", "lp", "adduct", "score", "mass_score"), drop = FALSE]
        cr$pair_wt <- 0.5 * cr$score + 0.5 * cr$mass_score
        cr <- cr[order(cr$nm_id, cr$lp, -cr$pair_wt), , drop = FALSE]
        cr <- cr[!duplicated(cr[, c("nm_id", "lp")]), , drop = FALSE]
        cr <- cr[order(cr$nm_id, cr$adduct, -cr$pair_wt), , drop = FALSE]
        cr <- cr[!duplicated(cr[, c("nm_id", "adduct")]), , drop = FALSE]

        cnt_nm <- tabulate(cr$nm_id)
        multi_ids <- which(cnt_nm >= 2L)
        if (length(multi_ids)) {
            cr_m <- cr[cr$nm_id %in% multi_ids, , drop = FALSE]
            by_nm <- split(seq_len(nrow(cr_m)), cr_m$nm_id)
            has_prim <- vapply(
                by_nm,
                function(ix) any(cr_m$adduct[ix] %in% primary_adducts),
                logical(1)
            )
            by_nm <- by_nm[has_prim]
            if (length(by_nm)) {
                has_anc <- vapply(
                    by_nm,
                    function(ix) any(cr_m$adduct[ix] %in% anchor_adducts),
                    logical(1)
                )
                sum_wt <- vapply(
                    by_nm,
                    function(ix) sum(cr_m$pair_wt[ix]),
                    numeric(1)
                )
                by_nm <- by_nm[order(-has_anc, -sum_wt)]
                for (ix in by_nm) {
                    lps <- cr_m$lp[ix]
                    unassigned <- grp_of_lp[lps] == 0L
                    if (sum(unassigned) >= 2L &&
                        any(cr_m$adduct[ix[unassigned]] %in% primary_adducts)) {
                        g_cnt <- g_cnt + 1L
                        grp_of_lp[lps[unassigned]] <- g_cnt
                        grp_anchor_nm[g_cnt] <- cr_m$nm_id[ix[[1L]]]
                    }
                }
            }
        }
    }

    # Attach unassigned +1.003355 / |z| (13C M+1) isotope peaks to parent EC
    c13_delta <- 1.003354835
    ppm_tol <- if (is.numeric(ppm) && length(ppm) == 1L && is.finite(ppm) && ppm > 0) {
        max(ppm, 5)
    } else {
        5
    }
    charges_present <- sort(unique(sub_u$charge))
    ord_mz <- order(m_mzs)
    m_sorted <- m_mzs[ord_mz]
    if (length(m_sorted) > 1L) {
        for (idx_s in seq_along(m_sorted)) {
            lp_child <- ord_mz[[idx_s]]
            if (grp_of_lp[[lp_child]] != 0L) next
            matched_parent <- NA_integer_
            best_err <- Inf
            for (z_val in charges_present) {
                target_parent <- m_sorted[[idx_s]] - (c13_delta / z_val)
                if (target_parent <= 0) next
                pos <- findInterval(target_parent, m_sorted)
                cand_p <- unique(pmax(1L, pmin(length(m_sorted), c(pos, pos + 1L))))
                dists_ppm <- abs(m_sorted[cand_p] - target_parent) / target_parent * 1e6
                k_min <- which.min(dists_ppm)
                if (length(k_min) && dists_ppm[[k_min]] <= ppm_tol &&
                    dists_ppm[[k_min]] < best_err) {
                    lp_p <- ord_mz[[cand_p[[k_min]]]]
                    if (lp_p != lp_child) {
                        matched_parent <- lp_p
                        best_err <- dists_ppm[[k_min]]
                    }
                }
            }
            if (!is.na(matched_parent)) {
                if (grp_of_lp[[matched_parent]] == 0L) {
                    g_cnt <- g_cnt + 1L
                    grp_of_lp[[matched_parent]] <- g_cnt
                    grp_anchor_nm[g_cnt] <- NA_integer_
                }
                grp_of_lp[[lp_child]] <- grp_of_lp[[matched_parent]]
            }
        }
    }

    rem <- which(grp_of_lp == 0L)
    if (length(rem)) {
        new_ids <- seq.int(g_cnt + 1L, g_cnt + length(rem))
        grp_of_lp[rem] <- new_ids
        grp_anchor_nm[new_ids] <- NA_integer_
        g_cnt <- g_cnt + length(rem)
    }

    sub_u$grp <- grp_of_lp[sub_u$lp]
    anc_row <- grp_anchor_nm[sub_u$grp]
    has_core_lp <- seq_len(n_mapped) %in% sub_u$lp[core_idx]
    keep_ec <- ifelse(
        !is.na(anc_row),
        sub_u$nm_id == anc_row,
        ifelse(has_core_lp[sub_u$lp], sub_u$adduct %in% core_adducts, TRUE)
    )
    # Guarantee every mapped peak retains >= 1 row in mz_map_ec
    retained_lps <- unique(sub_u$lp[keep_ec])
    if (length(retained_lps) < n_mapped) {
        missing_lps <- setdiff(seq_len(n_mapped), retained_lps)
        keep_ec[sub_u$lp %in% missing_lps] <- TRUE
    }

    ec_sub <- sub_u[keep_ec, , drop = FALSE]
    ec_parts <- parts_u[keep_ec]
    ec_lens <- lengths(ec_parts)
    mz_map_ec <- .fisher_dedup_rows(data.frame(
        input = rep.int(m_mzs[ec_sub$lp], ec_lens),
        rampId = unlist(ec_parts, use.names = FALSE),
        adduct = if (isTRUE(keepAdducts)) {
            rep.int(ec_sub$adduct_raw, ec_lens)
        } else {
            rep.int(NA_character_, sum(ec_lens))
        },
        ecKey = rep.int(paste0("EC:", ec_sub$grp), ec_lens),
        stringsAsFactors = FALSE
    ))

    # Any out-of-universe foreground masses stay distinguishable via MZ:* keys
    outside_sub_idx <- which(is.na(p_idx))
    if (length(outside_sub_idx)) {
        out_ann <- sub_ann[outside_sub_idx, , drop = FALSE]
        out_parts <- parts_c[outside_sub_idx]
        out_lens <- lengths(out_parts)
        out_inp <- rep.int(as.numeric(out_ann$observed_mz), out_lens)
        outside_rows <- .fisher_dedup_rows(data.frame(
            input = out_inp,
            rampId = unlist(out_parts, use.names = FALSE),
            adduct = if (isTRUE(keepAdducts)) {
                rep.int(as.character(out_ann$adduct), out_lens)
            } else {
                rep.int(NA_character_, sum(out_lens))
            },
            ecKey = .fisher_mz_key(out_inp),
            stringsAsFactors = FALSE
        ))
        mz_map_ec <- .fisher_dedup_rows(rbind(mz_map_ec, outside_rows))
    }
    if (nrow(mz_map_all)) {
        all_keys <- .fisher_mz_key(mz_map_all$input)
        lp_match_all <- match(all_keys, u_keys[mapped_peaks])
        mz_map_all$ecKey <- ifelse(
            is.na(lp_match_all),
            all_keys,
            paste0("EC:", grp_of_lp[lp_match_all])
        )
    }

    list(
        mz_map_all = mz_map_all,
        mz_map_ec = mz_map_ec,
        mapped_mzs = mapped_mzs,
        ambiguous_mzs = ambiguous_mzs,
        n_groups = g_cnt
    )
}

.fisher_map_inputs <- function(
    foreground,
    universe,
    resources,
    args,
    verbose,
    geneIndex = NULL,
    ambiguity = c("exclude", "empirical", "permutation", "expand"),
    minScore = 0.05,
    annExp = NULL,
    expMzs = NULL,
    reuseAnnotations = FALSE,
    needNames = FALSE
) {
    ambiguity <- match.arg(ambiguity)
    if (!is.null(foreground$mzs) && !is.null(universe) && !is.null(universe$mzs)) {
        foreground$mzs <- .fisher_snap_foreground_mzs(foreground$mzs, universe$mzs)
    }
    has_id_queries <- length(c(
        foreground$genes, universe$genes,
        foreground$metabolites, universe$metabolites
    )) > 0L
    raw_source <- resources$source_df
    # Avoid copying/scanning 8.5M-row source_df on pure m/z queries when analyte table is present
    if (!has_id_queries && !is.null(resources$analyte) && nrow(resources$analyte) > 0L &&
        !is.null(raw_source) && nrow(raw_source) > 100000L) {
        known_ids <- unique(c(
            as.character(resources$analyte$rampId),
            as.character(resources$analytehaspathway$rampId)
        ))
    } else {
        known_ids <- unique(c(
            as.character(raw_source$rampId),
            as.character(resources$analyte$rampId),
            as.character(resources$analytehaspathway$rampId)
        ))
    }
    known_ids <- known_ids[!is.na(known_ids) & nzchar(known_ids)]
    source <- if (has_id_queries || isTRUE(needNames) ||
        (!is.null(raw_source) && nrow(raw_source) <= 100000L)) {
        s_df <- as.data.frame(raw_source)
        s_df[!is.na(s_df$rampId) & nzchar(s_df$rampId), , drop = FALSE]
    } else {
        raw_source
    }
    inputs <- list(Analyte = foreground, universe = universe)
    maps <- list()
    gene_audit <- NULL
    for (key in c("genes", "metabolites")) {
        ids <- unique(c(foreground[[key]], universe[[key]]))
        if (!length(ids)) {
            maps[[key]] <- data.frame(input = character(), rampId = character())
        } else if (key == "genes" && !is.null(geneIndex)) {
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
        adduct = character(),
        ecKey = character(),
        stringsAsFactors = FALSE
    )
    ambiguous_keys <- character()
    ambiguous_mzs <- numeric()
    outside_mz_keys <- character()
    n_ec_groups <- 0L
    mz_counts <- list(
        universe_mapped = 0L,
        universe_retained = 0L,
        universe_excluded = 0L,
        universe_empirical_groups = 0L,
        foreground_mapped = 0L,
        foreground_retained = 0L,
        foreground_excluded = 0L
    )
    use_ec_mode <- ambiguity %in% c("empirical", "permutation")
    if (length(masses)) {
        can_reuse <- isTRUE(reuseAnnotations) && !is.null(annExp) && !length(args)
        if (can_reuse) {
            masses <- .fisher_snap_foreground_mzs(masses, expMzs)
            exp_keys <- .fisher_mz_key(expMzs)
            mass_keys <- .fisher_mz_key(masses)
            if (!all(mass_keys %in% exp_keys)) {
                stop(
                    "Supplied m/z value(s) were not found in `object`. ",
                    "Pass features/masses measured in `object` or omit `object` to annotate de novo.",
                    call. = FALSE
                )
            }
            verbose_message("Reusing stored m/z annotations from `object` ...", verbose)
            annotations <- .currentAnnotationCandidates(annExp)
            sc_num <- .parseNumeric(annotations$score)
            annotations <- annotations[
                is.finite(sc_num) & sc_num >= minScore, ,
                drop = FALSE
            ]
            if (nrow(annotations)) {
                annotations$observed_mz <- .fisher_snap_vector(
                    annotations$observed_mz, masses
                )
            }
            annotations <- annotations[
                .fisher_mz_key(annotations$observed_mz) %in% mass_keys, ,
                drop = FALSE
            ]
            if (nrow(annotations)) {
                annotations <- annotations[order(
                    annotations$feature,
                    -annotations$score,
                    abs(annotations$ppm_error)
                ), , drop = FALSE]
                annotations <- .fisher_dedup_rows(
                    annotations,
                    c("feature", "ramp_ids", "adduct")
                )
            }
            ann_ppm <- .storedData(annExp, "mz_annotation")$metadata$ppm %||% 5
        } else {
            verbose_message(
                "Annotating foreground and universe m/z values together ...",
                verbose
            )
            if (is.null(args$db) && is.null(args$index)) args$db <- resources$chem_props
            if (is.null(args$minScore)) args$minScore <- minScore
            annotations <- .normalise_candidate_columns(do.call(annotateTable, c(list(
                mzDf = data.frame(row_id = seq_along(masses), mz = masses),
                verbose = verbose
            ), args)))
            ann_ppm <- args$ppm %||% 5
        }

        ec_built <- .fisher_build_empirical_groups(
            masses = masses,
            universeMzs = universe$mzs,
            annotations = annotations,
            knownIds = known_ids,
            source = source,
            ppm = ann_ppm,
            buildFullMap = !use_ec_mode,
            keepAdducts = isTRUE(needNames)
        )
        n_ec_groups <- ec_built$n_groups
        mz_map <- if (use_ec_mode) ec_built$mz_map_ec else ec_built$mz_map_all
        ambiguous_mzs <- ec_built$ambiguous_mzs
        ambiguous_keys <- .fisher_mz_key(ambiguous_mzs)

        if (length(ec_built$mapped_mzs)) {
            uniq_mapped_keys <- unique(.fisher_mz_key(ec_built$mapped_mzs))
            fg_mapped_keys <- intersect(
                unique(.fisher_mz_key(foreground$mzs)),
                uniq_mapped_keys
            )
            uv_mapped_keys <- intersect(
                unique(.fisher_mz_key(universe$mzs)),
                uniq_mapped_keys
            )
            outside_mz_keys <- setdiff(fg_mapped_keys, uv_mapped_keys)
            if (identical(ambiguity, "exclude")) {
                uv_excl <- as.integer(sum(uv_mapped_keys %in% ambiguous_keys))
                fg_excl <- as.integer(sum(fg_mapped_keys %in% ambiguous_keys))
                if (length(ambiguous_keys)) {
                    mz_map <- mz_map[
                        !.fisher_mz_key(mz_map$input) %in% ambiguous_keys, ,
                        drop = FALSE
                    ]
                }
            } else {
                uv_excl <- 0L
                fg_excl <- 0L
            }
            mz_counts <- list(
                universe_mapped = length(uv_mapped_keys),
                universe_retained = length(uv_mapped_keys) - uv_excl,
                universe_excluded = uv_excl,
                universe_empirical_groups = as.integer(n_ec_groups),
                foreground_mapped = length(fg_mapped_keys),
                foreground_retained = length(fg_mapped_keys) - fg_excl,
                foreground_excluded = fg_excl
            )
        }
    }
    mz_map_keys <- .fisher_mz_key(mz_map$input)
    map_input <- function(label, x) {
        if (is.null(x)) {
            return(list(
                rows = data.frame(
                    rampId = character(), sourceId = character(),
                    mz = numeric(), adduct = character(),
                    featureKey = character(), commonName = character(),
                    stringsAsFactors = FALSE
                ),
                missing = list(),
                excluded_ambiguous = numeric()
            ))
        }
        map_key <- function(key, values) {
            excluded_ambiguous <- numeric()
            if (key == "mzs") {
                val_keys <- .fisher_mz_key(values)
                selected <- mz_map[mz_map_keys %in% val_keys, , drop = FALSE]
                sel_keys <- .fisher_mz_key(selected$input)
                f_key <- if (use_ec_mode) selected$ecKey else selected$rampId
                rows <- data.frame(
                    rampId = selected$rampId, sourceId = selected$rampId,
                    mz = selected$input, adduct = selected$adduct,
                    featureKey = f_key, stringsAsFactors = FALSE
                )
                if (identical(ambiguity, "exclude") && length(ambiguous_keys)) {
                    excluded_ambiguous <- values[val_keys %in% ambiguous_keys]
                    missing <- values[!val_keys %in% c(sel_keys, ambiguous_keys)]
                } else {
                    missing <- values[!val_keys %in% sel_keys]
                }
            } else {
                selected <- maps[[key]][maps[[key]]$input %in% tolower(values), , drop = FALSE]
                rows <- data.frame(
                    rampId = selected$rampId, sourceId = selected$input,
                    mz = rep(NA_real_, nrow(selected)),
                    adduct = rep(NA_character_, nrow(selected)),
                    featureKey = selected$rampId, stringsAsFactors = FALSE
                )
                missing <- values[!tolower(values) %in% selected$input]
            }
            if (length(missing)) {
                warning(
                    label, "$", key, ": ", length(missing),
                    " unmapped value(s) excluded; see attr(result, 'enrichment')$unmapped.",
                    call. = FALSE
                )
            }
            list(
                rows = rows, missing = missing,
                excluded_ambiguous = excluded_ambiguous
            )
        }
        keys <- Map(map_key, names(x), x)
        rows <- do.call(rbind, c(
            list(data.frame(
                rampId = character(), sourceId = character(),
                mz = numeric(), adduct = character(),
                featureKey = character(), stringsAsFactors = FALSE
            )),
            unname(lapply(keys, `[[`, "rows"))
        ))
        rows <- .fisher_dedup_rows(rows)
        if (isTRUE(needNames) && !is.null(source) && "commonName" %in% names(source) && nrow(rows)) {
            src_sub <- source[source$rampId %in% unique(rows$rampId), c("rampId", "commonName"), drop = FALSE]
            rows$commonName <- as.character(src_sub$commonName[match(rows$rampId, src_sub$rampId)])
        } else {
            rows$commonName <- rep(NA_character_, nrow(rows))
        }
        missing_name <- is.na(rows$commonName) | !nzchar(rows$commonName)
        rows$commonName[missing_name] <- rows$rampId[missing_name]
        excluded_ambig <- if ("mzs" %in% names(keys)) {
            keys$mzs$excluded_ambiguous
        } else {
            numeric()
        }
        list(
            rows = rows,
            missing = lapply(keys, `[[`, "missing"),
            excluded_ambiguous = excluded_ambig
        )
    }
    results <- Map(map_input, names(inputs), inputs)
    mapped <- lapply(results, `[[`, "rows")
    list(
        mapped = mapped,
        unmapped = lapply(results, `[[`, "missing"),
        excluded_ambiguous_mzs = lapply(results, `[[`, "excluded_ambiguous"),
        ambiguous_mzs = ambiguous_mzs,
        outside_mz_keys = outside_mz_keys,
        mz_counts = mz_counts,
        gene_audit = gene_audit
    )
}

.fisher_exact_pvalues <- function(a, M, K, U, alternative) {
    n <- length(a)
    if (!n) {
        return(numeric(0))
    }
    if (K == 0L || K == U) {
        return(rep(1, n))
    }
    if (identical(alternative, "greater")) {
        return(stats::phyper(a - 1L, M, U - M, K, lower.tail = FALSE))
    }
    if (identical(alternative, "less")) {
        return(stats::phyper(a, M, U - M, K, lower.tail = TRUE))
    }
    vapply(seq_len(n), function(i) {
        stats::fisher.test(
            matrix(
                c(a[[i]], M[[i]] - a[[i]], K - a[[i]], U - K - M[[i]] + a[[i]]),
                nrow = 2L
            ),
            alternative = "two.sided"
        )$p.value
    }, numeric(1))
}

# Vectorised sparse empirical-compound group enrichment for m/z inputs.
# Supports both exact hypergeometric testing on empirical adduct/isotope groups
# (mode = "empirical") and memory-bounded Monte Carlo group permutation
# (mode = "permutation"), with zero character-list pathway loops.
.fisher_group_enrichment <- function(
    pathwayIndex,
    universeRows,
    foregroundRows,
    types = c("G", "C"),
    minSize = 1,
    maxSize = Inf,
    alternative = c("greater", "less", "two.sided"),
    mode = c("empirical", "permutation"),
    nPermutations = 999L,
    seed = 1L
) {
    alternative <- match.arg(alternative)
    mode <- match.arg(mode)
    universe_ids <- unique(universeRows$featureKey)
    foreground_ids <- unique(foregroundRows$featureKey)
    if (!length(universe_ids)) {
        stop("The mapped universe is empty.", call. = FALSE)
    }
    outside <- setdiff(foreground_ids, universe_ids)
    if (length(outside)) {
        stop(
            "Mapped foreground IDs are outside universe: ",
            paste(outside, collapse = ", "),
            ". Supply the complete measured background.",
            call. = FALSE
        )
    }
    U <- length(universe_ids)
    K <- length(foreground_ids)

    coverage <- .pathway_coverage(
        pathwayIndex,
        measuredIds = unique(universeRows$rampId),
        foregroundIds = character(),
        types = types,
        minSize = 1,
        maxSize = Inf,
        computeUsed = FALSE
    )

    p_ids <- as.character(coverage$pathwayRampId)
    n_path <- length(p_ids)
    u_pairs <- .fisher_dedup_rows(universeRows[, c("featureKey", "rampId"), drop = FALSE])
    all_ramps <- unique(u_pairs$rampId)
    members_filt <- unclass(coverage$measured_members)

    if (n_path > 0L && length(all_ramps) > 0L) {
        mem_lens <- lengths(members_filt)
        nz_p <- which(mem_lens > 0L)
        if (length(nz_p)) {
            mem_sub <- members_filt[nz_p]
            sub_lens <- mem_lens[nz_p]
            mem_flat <- unlist(mem_sub, use.names = FALSE)
            m_ramp <- match(mem_flat, all_ramps)
            ok_m <- !is.na(m_ramp)
            P_ramp_sub <- Matrix::sparseMatrix(
                i = rep.int(seq_along(nz_p), sub_lens)[ok_m],
                j = m_ramp[ok_m],
                x = 1,
                dims = c(length(nz_p), length(all_ramps))
            )
            R_unit <- Matrix::sparseMatrix(
                i = match(u_pairs$rampId, all_ramps),
                j = match(u_pairs$featureKey, universe_ids),
                x = 1,
                dims = c(length(all_ramps), U)
            )
            P_sub <- 1 * ((P_ramp_sub %*% R_unit) > 0)
            used_sizes <- integer(n_path)
            used_sizes[nz_p] <- as.integer(Matrix::rowSums(P_sub))

            s_t <- Matrix::summary(Matrix::t(P_sub))
            unit_sets <- rep(list(character()), n_path)
            fg_sets <- rep(list(character()), n_path)
            if (nrow(s_t)) {
                is_fg_u <- universe_ids %in% foreground_ids
                by_p <- split(s_t$i, s_t$j)
                p_pos <- nz_p[as.integer(names(by_p))]
                unit_sets[p_pos] <- lapply(by_p, function(ix) universe_ids[ix])
                s_fg <- s_t[is_fg_u[s_t$i], , drop = FALSE]
                if (nrow(s_fg)) {
                    by_p_fg <- split(s_fg$i, s_fg$j)
                    fg_sets[nz_p[as.integer(names(by_p_fg))]] <- lapply(
                        by_p_fg,
                        function(ix) universe_ids[ix]
                    )
                }
            }
        } else {
            P_sub <- NULL
            nz_p <- integer(0)
            used_sizes <- integer(n_path)
            unit_sets <- rep(list(character()), n_path)
            fg_sets <- rep(list(character()), n_path)
        }
    } else {
        P_sub <- NULL
        nz_p <- integer(0)
        used_sizes <- integer(n_path)
        unit_sets <- rep(list(character()), n_path)
        fg_sets <- rep(list(character()), n_path)
    }

    coverage$used_size <- used_sizes
    coverage$eligible <- coverage$used_size >= minSize &
        coverage$used_size <= maxSize &
        coverage$used_size > 0L &
        coverage$measured_size >= minSize
    coverage$used_members <- I(unit_sets)
    coverage$foreground_members <- I(fg_sets)

    elig_rows <- which(coverage$eligible)
    sets <- stats::setNames(unit_sets[elig_rows], p_ids[elig_rows])
    n_elig <- length(elig_rows)
    M <- used_sizes[elig_rows]
    is_fg <- as.numeric(universe_ids %in% foreground_ids)

    if (!n_elig) {
        a <- integer(0)
        p <- numeric(0)
    } else {
        P_elig <- P_sub[match(elig_rows, nz_p), , drop = FALSE]
        a <- as.integer(round(as.numeric(P_elig %*% is_fg)))
        if (identical(mode, "empirical")) {
            p <- .fisher_exact_pvalues(a, M, K, U, alternative)
        } else if (K == 0L || K == U) {
            p <- rep(1, n_elig)
        } else {
            B <- as.integer(nPermutations)
            b_step <- max(1L, min(B, 250L, floor(1e7 / max(1L, n_elig))))
            exceed <- integer(n_elig)
            mu_p <- K * (M / U)
            dev_obs <- abs(a - mu_p)
            tol_ts <- 1e-12 * pmax(1, dev_obs)
            withr::with_seed(as.integer(seed), {
                b_done <- 0L
                while (b_done < B) {
                    sb <- min(b_step, B - b_done)
                    draws <- replicate(sb, sample.int(U, K))
                    if (!is.matrix(draws)) {
                        draws <- matrix(draws, nrow = K, ncol = sb)
                    }
                    perm_mat <- Matrix::sparseMatrix(
                        i = as.vector(draws),
                        j = rep.int(seq_len(sb), rep.int(K, sb)),
                        x = 1,
                        dims = c(U, sb)
                    )
                    K_perm <- base::as.matrix(P_elig %*% perm_mat)
                    if (identical(alternative, "greater")) {
                        exceed <- exceed + base::rowSums(K_perm >= a)
                    } else if (identical(alternative, "less")) {
                        exceed <- exceed + base::rowSums(K_perm <= a)
                    } else {
                        exceed <- exceed + base::rowSums(
                            abs(K_perm - mu_p) >= (dev_obs - tol_ts)
                        )
                    }
                    b_done <- b_done + sb
                }
            })
            p <- (exceed + 1) / (B + 1)
        }
    }

    list(
        coverage = coverage,
        sets = sets,
        M = M,
        K = K,
        U = U,
        a = a,
        p = p,
        universe_ids = universe_ids,
        foreground_ids = foreground_ids,
        outside = outside
    )
}

.fisher_pathway_details <- function(sets, foreground, mapped, pathwayMembers = NULL) {
    hits <- lapply(sets, intersect, y = foreground)
    key_col <- if ("featureKey" %in% names(mapped)) "featureKey" else "rampId"
    matched_rows <- lapply(seq_along(sets), function(i) {
        ids <- hits[[i]]
        if (!length(ids)) {
            return(mapped[0, , drop = FALSE])
        }
        keep <- mapped[[key_col]] %in% ids
        if (!is.null(pathwayMembers)) {
            keep <- keep & mapped$rampId %in% pathwayMembers[[i]]
        }
        mapped[keep, , drop = FALSE]
    })
    collapse <- function(rows, type, column) {
        value <- rows[grepl(paste0("^RAMP_", type, "_"), rows$rampId), column]
        paste(unique(value[!is.na(value) & nzchar(value)]), collapse = ";")
    }
    result <- data.frame(row.names = seq_along(sets))
    for (type in c("C", "G")) {
        prefix <- if (type == "C") "metabolite" else "gene"
        result[[paste0(prefix, "_name_list")]] <- vapply(
            matched_rows, collapse, character(1),
            type = type, column = "commonName"
        )
        result[[paste0(prefix, "_id_list")]] <- vapply(
            matched_rows, collapse, character(1),
            type = type, column = "sourceId"
        )
    }
    result$adduct_info <- vapply(matched_rows, function(rows) {
        x <- rows[!is.na(rows$mz) & !is.na(rows$adduct), , drop = FALSE]
        if (!nrow(x)) {
            return("")
        }
        paste(unique(paste0(x$mz, "[", x$adduct, "]")), collapse = ";")
    }, character(1))
    result
}
