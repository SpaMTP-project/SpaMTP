#### SpaMTP m/z Annotation Functions #####################################################################################################################################################################################

#' Subset a Bioconductor experiment by a list of m/z's
#'
#' @param data A Bioconductor experiment for subsetting.
#' @param features A list of character strings defining the features/mz values
#'   to subset against.
#' @param altExp Primary (`NULL` or `"main"`) or alternative experiment
#'   containing the count data being subset. Defaults to `NULL`. See
#'   [experimentAccess].
#'
#' @returns A subset Bioconductor experiment containing only m/z values that
#'   were specified
#' @export
#'
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' subsetMZFeatures(spe, c("ion1", "ion3"))
subsetMZFeatures <- function(data, features, altExp = NULL) {
    experiment <- .experimentForAssay(data, altExp)
    features <- as.character(features)
    if (anyNA(features) || anyDuplicated(features) ||
        !all(features %in% rownames(experiment))) {
        stop(
            "features must be unique names in the selected experiment.",
            call. = FALSE
        )
    }
    .replaceExperiment(data, experiment[features, , drop = FALSE], altExp)
}


.store_mz_annotation <- function(object, key, store, legacy = NULL) {
    stores <- .storedData(object, "modality_annotations")
    if (is.list(stores) && key %in% names(stores)) {
        stores[[key]] <- NULL
        object <- .setStoredData(
            object,
            "modality_annotations",
            if (length(stores)) stores else NULL
        )
    }
    if (!identical(key, "main")) {
        alt <- SingleCellExperiment::altExp(object, key)
        alt <- .setStoredData(alt, "mz_annotation", store)
        alt <- .setStoredData(alt, "db_3", legacy)
        SingleCellExperiment::altExp(object, key) <- alt
        return(object)
    }
    previous <- .storedData(object, "mz_annotation")
    alternatives <- if (inherits(object, "SingleCellExperiment")) {
        SingleCellExperiment::altExpNames(object)
    } else {
        character()
    }
    previous_assay <- if (is.list(previous)) previous$metadata$assay else NULL
    if (!is.null(previous) && length(previous_assay) == 1L &&
        !identical(previous_assay, "main") && previous_assay %in% alternatives) {
        prev_alt <- SingleCellExperiment::altExp(object, previous_assay)
        if (is.null(.storedData(prev_alt, "mz_annotation"))) {
            prev_alt <- .setStoredData(prev_alt, "mz_annotation", previous)
            SingleCellExperiment::altExp(object, previous_assay) <- prev_alt
        }
    }
    object <- .setStoredData(object, "mz_annotation", store)
    object <- .setStoredData(object, "db_3", legacy)
    object
}

#' Filters the annotation list to only include the first n number of annotations
#' per m/z
#'
#' @param annotationColumn Vector from the `rowData()` column containing m/z
#'   annotations.
#' @param n Numeric value defining the number of annotations to keep (default =
#'   3).
#'
#' @return Vector containing the first n number of annotations
#'
#' @noRd
labels_to_show <- function(annotationColumn, n = 3) {
    new_column <- vapply(strsplit(annotationColumn, "; "), function(x) {
        # Filter out NA values and select the first three entries
        non_na_values <- x[!is.na(x)]
        paste(utils::head(non_na_values, n), collapse = "; ")
    }, character(1))
    return(new_column)
}


.resolve_ms1_assay <- function(experiment, assayName = NULL, altExp = NULL) {
    available <- SummarizedExperiment::assayNames(experiment)
    if (!is.null(assayName)) {
        .validateAssayName(assayName, "assayName")
        probe_mat <- if (assayName %in% available) {
            SummarizedExperiment::assay(experiment, assayName)
        } else {
            NULL
        }
        if (.classifyAssayScale(probe_mat, assayName) %in% c("log", "scaled")) {
            stop(
                "ms1Spectrum summary mode cannot use log-transformed or scaled assay `",
                assayName, "` because isotope ratios require linear intensities. ",
                "Supply a linear intensity assay (e.g. counts, area, intensity) or ",
                "pass a data.frame to `ms1Spectrum`.",
                call. = FALSE
            )
        }
        if (!assayName %in% available) {
            stop(
                "Assay `", assayName, "` was not found in `", altExp %||% "main",
                "`. Available assays: ", paste(available, collapse = ", "), ".",
                call. = FALSE
            )
        }
        return(assayName)
    }
    preferred <- c("counts", "area", "area_baseline_corrected", "area_raw", "intensity")
    matched <- intersect(preferred, available)
    if (!length(matched)) {
        matched <- available[vapply(available, function(nm) {
            identical(
                .classifyAssayScale(SummarizedExperiment::assay(experiment, nm), nm),
                "linear"
            )
        }, logical(1))]
    }
    if (!length(matched)) {
        stop(
            "ms1Spectrum summary mode requires a linear intensity assay (",
            paste(preferred, collapse = ", "),
            "). Available assays: ", paste(available, collapse = ", "),
            ". Supply `assayName` explicitly or pass a data.frame to `ms1Spectrum`.",
            call. = FALSE
        )
    }
    matched[[1L]]
}

.resolve_ms1_spectrum_arg <- function(
    experiment,
    mzValues,
    ms1Spectrum = NULL,
    assayName = NULL,
    altExp = NULL,
    verbose = TRUE
) {
    if (is.null(ms1Spectrum)) {
        return(list(spectrum = NULL, metadata = NULL))
    }
    if (is.character(ms1Spectrum) && length(ms1Spectrum) == 1L &&
        is.null(dim(ms1Spectrum))) {
        mode <- match.arg(
            tolower(trimws(ms1Spectrum)),
            c("none", "auto", "mean", "sum", "median")
        )
        if (identical(mode, "none")) {
            return(list(spectrum = NULL, metadata = NULL))
        }
        agg <- if (identical(mode, "auto")) "mean" else mode
        resolved_assay <- .resolve_ms1_assay(
            experiment,
            assayName = assayName,
            altExp = altExp
        )
        mat <- SummarizedExperiment::assay(experiment, resolved_assay)
        intensities <- switch(
            agg,
            mean = as.numeric(DelayedArray::rowMeans(mat, na.rm = TRUE)),
            sum = as.numeric(DelayedArray::rowSums(mat, na.rm = TRUE)),
            median = if (.isDelayed(mat)) {
                unlist(
                    DelayedArray::blockApply(
                        mat,
                        function(block) {
                            MatrixGenerics::rowMedians(
                                as.matrix(block),
                                na.rm = TRUE
                            )
                        },
                        grid = DelayedArray::rowAutoGrid(mat)
                    ),
                    use.names = FALSE
                )
            } else {
                as.numeric(MatrixGenerics::rowMedians(
                    if (inherits(mat, "sparseMatrix")) as.matrix(mat) else mat,
                    na.rm = TRUE
                ))
            }
        )
        spectrum <- data.frame(
            mz = as.numeric(mzValues),
            intensity = intensities,
            stringsAsFactors = FALSE
        )
        keep <- is.finite(spectrum$mz) & spectrum$mz > 0 &
            is.finite(spectrum$intensity) & spectrum$intensity > 0
        spectrum <- spectrum[keep, , drop = FALSE]
        if (!nrow(spectrum)) {
            warning(
                "No positive finite peaks were found in assay `", resolved_assay,
                "` for ms1Spectrum = '", ms1Spectrum,
                "'; continuing without MS1 spectrum context.",
                call. = FALSE
            )
            return(list(spectrum = NULL, metadata = NULL))
        }
        verbose_message(
            paste0(
                "Derived MS1 context spectrum (", agg, " of assay '",
                resolved_assay, "', ", nrow(spectrum), " positive peaks) ... "
            ),
            verbose = verbose
        )
        return(list(
            spectrum = spectrum,
            metadata = list(
                mode = agg,
                assay = resolved_assay,
                n_peaks = nrow(spectrum)
            )
        ))
    }
    list(spectrum = ms1Spectrum, metadata = list(mode = "user-supplied"))
}

#' Annotate m/z features in a SpatialExperiment
#'
#' This function assigns each valid m/z peak with one/multiple metabolite names
#' based on the mass difference between the observed value and the theoretical
#' value documented in the reference database.
#' Versioned RaMP, HMDB, LIPID MAPS, ChEBI, and GNPS resources are provided by
#' SpaMTPdb and can be combined with user-supplied reference tables.
#'
#' @param data Bioconductor experiment containing m/z values for annotation.
#' @param db Reference metabolite dataset in the form of a data.frame. When
#'   `NULL`, the versioned SpaMTPdb `chem_props` table is used unless a
#'   pre-built `index` is supplied. Versioned resources are loaded from
#'   SpaMTPdb and may be staged locally for offline use.
#' @param index Optional pre-built `spamtp_mz_index` from
#'   [buildMZAnnotationIndex()]. When `NULL` (default), SpaMTP builds an index
#'   from `db` and caches it for the current R session. `adducts` can restrict
#'   the index's rule space; omit `db`, `rules` and `BPPARAM` when reusing an
#'   index.
#' @param altExp Primary (`NULL` or `"main"`) or alternative experiment
#'   containing the m/z counts being annotated. Defaults to `NULL`. See
#'   [experimentAccess].
#' @param rawMzColumn Character string naming the feature-metadata column
#'   containing raw m/z values without the `mz-` prefix. This is created by
#'   `cardinalToSpatialExperiment()` (default = "raw_mz"). If omitted, mass
#'   metadata or numeric feature names are used as a fallback. An explicitly
#'   named column must exist. Feature rownames must be unique and non-empty.
#' @param ppm Mass tolerance in ppm (default 5). Set to zero
#'   for exact numerical matches.
#' @param adducts Optional adduct names/notations; see `adductRules()`. If
#'   `NULL`, use the complete rule space selected from `maldiMatrix`, or all
#'   validated general rules for the selected polarity when no matrix is given.
#' @param polarity Character string defining the ion mode. When `NULL`, use the
#'   MALDI matrix profile default, a supplied index's mode, or positive mode
#'   when neither is available.
#' @param filepath Optional output filename prefix, including its directory.
#'   For example, `file.path("results", "sample")` writes
#'   `results/sample_annotated_mz_peaks.csv`. NULL disables export.
#' @param returnOnlyAnnotated Boolean value indicating if the annotated
#'   Bioconductor experiment should drop unannotated features and retain only
#'   m/z values that received at least one annotation (default = FALSE,
#'   preserving all measured features).
#' @param saveIntermediate Boolean indicating whether to store the scored
#'   annotation result and its pipeline/RaMP provenance once in
#'   `S4Vectors::metadata(data)$mz_annotation` (or in the selected alternative
#'   experiment's metadata when `altExp` names an `altExp`) (default = TRUE).
#' @param minScore Minimum annotation score retained in the stored candidate
#'   table. The default `0` applies no post-query score filter (though default
#'   index-time structural pruning via `minStructureScore = 0.05`,
#'   ionization-site checks, and water-loss checks still apply), so downstream
#'   pathway functions can apply a user-defined threshold without re-running
#'   annotation.
#' @param verbose Boolean indicating whether to show the message. If TRUE the
#'   message will be shown, else the message will be suppressed (default = TRUE).
#' @param maldiMatrix Optional MALDI matrix or derivatization reagent name.
#'   When supplied, SpaMTP selects validated matrix-specific rules
#'   automatically. `adducts` is optional and only restricts that automatic
#'   search space when explicitly supplied.
#' @param databaseVersion SpaMTPdb/RaMP version used when `db = NULL`.
#' @param databaseSource Database source used when `db = NULL`; see
#'   [loadSpaMTPDatabase()].
#' @param databaseLocalDir Optional staged SpaMTPdb resource directory.
#' @param offline Logical; if `TRUE`, use only staged local files or a verified
#'   local `BiocFileCache` when `db = NULL` (default = `FALSE`).
#' @param ms1Spectrum Optional contextual MS1 spectrum used for isotope and
#'   adduct-network scoring. Supply `NULL` or `"none"` (default) to disable,
#'   a summary shorthand (`"auto"`/`"mean"`, `"sum"`, or `"median"`) to derive
#'   a per-feature spectrum directly from `data`, a numeric vector of m/z
#'   values, or a data frame with `mz` and `intensity` columns.
#' @param assayName Optional linear-intensity assay in the selected experiment
#'   used when `ms1Spectrum` is `"auto"`, `"mean"`, `"sum"`, or `"median"`.
#'   When `NULL` (default), selects the first available assay from
#'   `c("counts", "area", "area_baseline_corrected", "area_raw", "intensity")`.
#'   See [experimentAccess] for the experiment/matrix distinction.
#' @param ... Additional indexed annotation/scoring arguments passed to
#'   `annotateTable()`, such as `rules`, `inferStructure`, `structureBackend`,
#'   `BPPARAM`, `minStructureScore`, or `includeComplex`.
#'
#' @returns A Bioconductor experiment with m/z values annotated. These
#'   annotations are stored in the selected experiment's rowData().
#'   Stored candidates include `formula_status`: `"parsed"`, `"unavailable"`,
#'   or `"not_checked"`. One warning summarizes unavailable formula-based
#'   evidence; inspect these records with [annotationCandidates()].
#' @export
#'
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' index <- buildMZAnnotationIndex(spamtp_example$metabolites, adducts = "M+H")
#' annotated <- annotateSM(spe,
#'     index = index, rawMzColumn = "mz", ppm = 5,
#'     returnOnlyAnnotated = FALSE, verbose = FALSE
#' )
#' head(annotationCandidates(annotated))
annotateSM <- function(
    data,
    db = NULL,
    index = NULL,
    altExp = NULL,
    rawMzColumn = "raw_mz",
    ppm = 5,
    adducts = NULL,
    polarity = NULL,
    filepath = NULL,
    returnOnlyAnnotated = FALSE,
    saveIntermediate = TRUE,
    minScore = 0,
    verbose = TRUE,
    maldiMatrix = NULL,
    databaseVersion = "latest",
    databaseSource = c("auto", "spamtpdb"),
    databaseLocalDir = NULL,
    offline = FALSE,
    ms1Spectrum = NULL,
    assayName = NULL,
    ...
) {
    experiment <- .experimentForAssay(data, altExp)
    if (is.null(rownames(experiment)) || anyNA(rownames(experiment)) ||
        any(!nzchar(rownames(experiment))) || anyDuplicated(rownames(experiment))) {
        stop("Annotation requires unique, non-empty feature rownames; set rownames() before annotateSM().",
            call. = FALSE)
    }

    supplied_index <- index
    if (!is.null(supplied_index) && !inherits(supplied_index, "spamtp_mz_index")) {
        stop("index must be created by buildMZAnnotationIndex().", call. = FALSE)
    }
    polarity <- if (is.null(polarity) &&
        inherits(supplied_index, "spamtp_mz_index")) {
        supplied_index$polarity
    } else {
        .resolve_maldi_polarity(polarity, maldiMatrix)
    }
    resolved_matrix <- if (!is.null(maldiMatrix)) {
        .normalise_maldi_matrix(maldiMatrix)
    } else if (inherits(supplied_index, "spamtp_mz_index")) {
        supplied_index$maldi_matrix
    } else {
        "unspecified"
    }
    default_ramp <- is.null(db) && is.null(supplied_index)
    if (default_ramp) {
        db <- .spamtp_db_resource(
            "chem_props",
            version = databaseVersion,
            source = match.arg(databaseSource),
            localDir = databaseLocalDir,
            offline = offline
        )
        verbose_message(
            messageText = paste0(
                "Using ",
                .spamtp_db_label(db),
                " for annotation ... "
            ),
            verbose = verbose
        )
    }

    ## Extract m/z values from experiment feature metadata.
    featureMetadata <- .featureMetadata(data, altExp)
    preserve_ids <- saveIntermediate ||
        ".spamtp_feature_id" %in% names(featureMetadata)
    featureMetadata$.spamtp_feature_id <- .annotationFeatureIds(
        featureMetadata,
        initialize = TRUE
    )
    mzValues <- featureMetadata[[rawMzColumn]]
    resolved_mz_source <- rawMzColumn
    if (is.null(mzValues)) {
        if (!missing(rawMzColumn)) {
            stop("Feature metadata column '", rawMzColumn, "' is absent from experiment '", altExp %||% "main", "'.",
                call. = FALSE)
        }
        fd_df <- as.data.frame(featureMetadata)
        resolved_mz_source <- "rownames"
        for (cand_col in c("mz", "raw_mz")) {
            if (cand_col %in% colnames(fd_df)) {
                cand_vals <- .parseNumeric(fd_df[[cand_col]])
                if (length(cand_vals) && all(is.finite(cand_vals))) {
                    resolved_mz_source <- cand_col
                    break
                }
            }
        }
        mzValues <- .massValues(featureMetadata, rownames(experiment))
    }
    if (!is.numeric(mzValues) || length(mzValues) != nrow(experiment) ||
        any(!is.finite(mzValues))) {
        stop(
            "Annotation requires one finite numeric m/z value per feature.",
            call. = FALSE
        )
    }
    mz_df <- data.frame(row_id = seq_along(mzValues), mz = mzValues)
    ms1_resolved <- .resolve_ms1_spectrum_arg(
        experiment = experiment,
        mzValues = mzValues,
        ms1Spectrum = ms1Spectrum,
        assayName = assayName,
        altExp = altExp,
        verbose = verbose
    )

    db_3 <- annotateTable(
        mzDf = mz_df,
        db = db,
        ppm = ppm,
        adducts = adducts,
        polarity = polarity,
        verbose = verbose,
        index = supplied_index,
        ms1Spectrum = ms1_resolved$spectrum,
        minScore = minScore,
        maldiMatrix = maldiMatrix,
        offline = offline,
        ...
    )
    active_adducts <- attr(db_3, "active_adducts", exact = TRUE)
    attr(db_3, "active_adducts") <- NULL
    attr(db_3, "active_maldi_matrix") <- NULL
    # Keep identity separate from the display name, which users may rename.
    db_3$feature <- rownames(experiment)[db_3$id]
    db_3$feature_id <- featureMetadata$.spamtp_feature_id[db_3$id]

    if (saveIntermediate) {
        alternatives <- if (inherits(data, "SingleCellExperiment")) SingleCellExperiment::altExpNames(data) else character()
        key <- if (!is.null(altExp) && length(altExp) && altExp %in% alternatives) altExp else "main"
        store <- .annotation_store(
            db_3,
            metadata = list(
                assay = key,
                raw_mz_column = resolved_mz_source,
                polarity = polarity,
                maldi_matrix = resolved_matrix,
                ppm = ppm,
                min_score = minScore,
                ms1_spectrum = ms1_resolved$metadata,
                ramp_version = .annotation_ramp_version(supplied_index %||% db),
                adducts = if (!is.null(active_adducts)) {
                    sort(unique(as.character(active_adducts)))
                } else if (!is.null(adducts)) {
                    sort(unique(.normalise_adduct_name(adducts)))
                } else {
                    character()
                },
                database = if (default_ramp) {
                    .spamtp_db_label(db)
                } else if (!is.null(supplied_index)) {
                    "pre-built annotation index"
                } else {
                    "user-supplied database"
                }
            )
        )
        data <- .store_mz_annotation(data, key, store)
    }

    if (!(is.null(filepath))) {
        path <- paste0(filepath, "_annotated_mz_peaks.csv")
        verbose_message(
            paste0("Writing annotated m/z file to: '", path, "'"),
            verbose = verbose
        )
        data.table::fwrite(db_3, path)
    }

    verbose_message(
        messageText = "Adding annotations to rowData .... ",
        verbose = verbose
    )

    summary_cols <- c(
        "all_IsomerNames", "all_Isomers", "all_Isomers_IDs",
        "all_Adducts", "all_Formulas", "all_Errors",
        "all_Scores", "all_Ramp_IDs"
    )
    if (!nrow(db_3)) {
        result_df <- stats::setNames(
            as.data.frame(
                replicate(length(summary_cols) + 1L, character(), simplify = FALSE),
                stringsAsFactors = FALSE
            ),
            c("feature_id", summary_cols)
        )
    } else {
        grp_rows <- split(seq_len(nrow(db_3)), db_3$feature_id)
        collapse_col <- function(vals) {
            vapply(
                grp_rows,
                function(idx) paste(vals[idx], collapse = "; "),
                character(1),
                USE.NAMES = FALSE
            )
        }
        collapse_ucol <- function(vals) {
            vapply(
                grp_rows,
                function(idx) paste(unique(vals[idx]), collapse = "; "),
                character(1),
                USE.NAMES = FALSE
            )
        }
        err_round <- as.character(round(db_3$ppm_error, 4))
        scr_round <- as.character(round(db_3$score, 4))
        result_df <- data.frame(
            feature_id = names(grp_rows),
            all_IsomerNames = collapse_col(db_3$metabolite_names),
            all_Isomers = collapse_col(db_3$metabolite_ids),
            all_Isomers_IDs = collapse_col(db_3$isomer_ids),
            all_Adducts = collapse_ucol(db_3$adduct),
            all_Formulas = collapse_ucol(db_3$formula),
            all_Errors = collapse_col(err_round),
            all_Scores = collapse_col(scr_round),
            all_Ramp_IDs = vapply(
                grp_rows,
                function(idx) {
                    r <- db_3$ramp_ids[idx]
                    paste(unique(r[!is.na(r)]), collapse = "; ")
                },
                character(1),
                USE.NAMES = FALSE
            ),
            stringsAsFactors = FALSE
        )
    }
    matched <- match(featureMetadata$.spamtp_feature_id, result_df$feature_id)
    updates <- list(mz_names = rownames(experiment))
    if (preserve_ids) {
        updates$.spamtp_feature_id <- featureMetadata$.spamtp_feature_id
    }
    for (column in setdiff(colnames(result_df), "feature_id")) {
        value <- result_df[[column]][matched]
        value[is.na(value)] <- "No Annotation"
        updates[[column]] <- value
    }
    data <- .updateRowData(
        data,
        updates,
        assay = altExp,
        drop = if (!preserve_ids) ".spamtp_feature_id" else character()
    )
    if (isTRUE(returnOnlyAnnotated)) {
        data <- subsetMZFeatures(
            data,
            rownames(experiment)[!is.na(matched)],
            altExp
        )
    }

    return(data)
}


#' @noRd
annotateTable <- function(
    mzDf, db = NULL, ppm = 5, adducts = NULL,
    polarity = NULL,
    verbose = TRUE, index = NULL, rules = NULL,
    ms1Spectrum = NULL, checkFormulaMass = TRUE,
    checkIsotopes = TRUE,
    checkAdductNetwork = TRUE, minScore = 0,
    maldiMatrix = NULL,
    databaseVersion = "latest",
    databaseSource = c("auto", "spamtpdb"),
    databaseLocalDir = NULL,
    offline = FALSE,
    inferStructure = c("auto", "never", "always"),
    structureBackend = c("auto", "native"),
    BPPARAM = BiocParallel::SerialParam(),
    minStructureScore = 0.05,
    includeComplex = NULL
) {
    if (!.isTabular(mzDf) || !all(c("row_id", "mz") %in% names(mzDf))) {
        stop("mzDf must be a data.frame or S4Vectors::DataFrame containing row_id and mz columns.")
    }
    mzDf <- .asDataFrameInput(mzDf)
    mzDf$mz <- .parseNumeric(mzDf$mz)
    if (anyNA(mzDf$row_id) || anyDuplicated(mzDf$row_id)) {
        stop("mzDf$row_id must contain unique, non-missing feature identifiers.", call. = FALSE)
    }
    if (any(!is.finite(mzDf$mz) | mzDf$mz <= 0)) {
        stop("mzDf$mz must contain positive finite values.")
    }
    polarity <- if (is.null(polarity) && inherits(index, "spamtp_mz_index")) {
        index$polarity
    } else {
        .resolve_maldi_polarity(polarity, maldiMatrix)
    }

    if (is.null(index)) {
        if (is.null(db)) {
            db <- .spamtp_db_resource(
                "chem_props",
                version = databaseVersion,
                source = match.arg(databaseSource),
                localDir = databaseLocalDir,
                offline = offline
            )
        }
        index <- .get_or_build_mz_index(
            db = db, polarity = polarity, adducts = adducts, rules = rules,
            maldiMatrix = maldiMatrix, inferStructure = inferStructure,
            structureBackend = structureBackend,
            BPPARAM = BPPARAM,
            minStructureScore = minStructureScore,
            includeComplex = includeComplex,
            verbose = verbose
        )$index
    } else if (!inherits(index, "spamtp_mz_index")) {
        stop("index must be created by buildMZAnnotationIndex().")
    } else if (!identical(index$polarity, polarity)) {
        stop("The supplied index polarity does not match polarity.")
    } else if (!is.null(maldiMatrix) &&
        !identical(index$maldi_matrix, .normalise_maldi_matrix(maldiMatrix))) {
        stop("The supplied index MALDI matrix profile does not match maldiMatrix.", call. = FALSE)
    } else {
        index <- .reuse_mz_index(index, adducts, db, rules,
            inferStructure = if (!missing(inferStructure)) match.arg(inferStructure),
            structureBackend = if (!missing(structureBackend)) match.arg(structureBackend),
            minStructureScore = if (!missing(minStructureScore)) minStructureScore,
            includeComplex = if (!missing(includeComplex)) includeComplex,
            suppliedBpparam = !missing(BPPARAM))
    }
    active_adducts <- sort(unique(as.character(index$rules$name)))

    verbose_message(
        messageText = paste0(
            "Searching candidate index at ",
            ppm,
            " ppm ... "
        ),
        verbose = verbose
    )
    candidates <- if (!nrow(mzDf)) .empty_annotation_result() else queryMZAnnotationIndex(
        observedMz = unique(mzDf$mz),
        index = index,
        ppm = ppm,
        ms1Spectrum = ms1Spectrum,
        checkFormulaMass = checkFormulaMass,
        checkIsotopes = checkIsotopes,
        checkAdductNetwork = checkAdductNetwork,
        minScore = minScore
    )

    empty_result <- function() {
        data.frame(
            id = mzDf$row_id[0], match = logical(), observed_mz = numeric(),
            expected_mz = numeric(), ppm_error = numeric(), score = numeric(),
            mass_score = numeric(), rule_prior = numeric(),
            water_loss = integer(), dehydration_sites = numeric(),
            max_water_losses = numeric(), dehydration_status = character(),
            chemical_score = numeric(), structure_score = numeric(),
            structure_status = character(), structure_rule_evidence = character(),
            structure_evidence = character(),
            positive_site_atoms = character(), negative_site_atoms = character(),
            alkali_site_atoms = character(),
            reactive_site_score = numeric(), reactive_site_status = character(),
            isotope_score = numeric(), adduct_network_score = numeric(),
            adduct = character(), charge = integer(),
            maldi_matrix = character(), rule_class = character(),
            rule_source = character(), reactive_group = character(),
            min_reactive_sites = integer(),
            matrix_target_groups = character(), matrix_target_sites = numeric(),
            matrix_target_status = character(),
            formula = character(), formula_status = character(),
            neutral_mass = numeric(), metabolite_ids = character(),
            isomer_ids = character(), inchikeys = character(),
            metabolite_names = character(), ramp_ids = character(),
            stringsAsFactors = FALSE
        )
    }
    if (!nrow(candidates)) {
        out_empty <- empty_result()
        attr(out_empty, "active_adducts") <- active_adducts
        attr(out_empty, "active_maldi_matrix") <- index$maldi_matrix
        return(out_empty)
    }

    row_map <- data.frame(id = mzDf$row_id, observed_mz = mzDf$mz)
    candidates$.candidate_order <- seq_len(nrow(candidates))
    matched <- merge(
        row_map, candidates,
        by = "observed_mz", all = FALSE, sort = FALSE
    )
    matched <- matched[order(matched$id, matched$.candidate_order), , drop = FALSE]

    standardise_id_vec <- function(values) {
        n_v <- length(values)
        if (!n_v) return(character())
        out_v <- character(n_v)
        ok <- !is.na(values) & nzchar(values)
        if (!any(ok)) return(out_v)
        parts <- strsplit(values[ok], ";", fixed = TRUE)
        lens <- lengths(parts)
        raw_toks <- trimws(unlist(parts, use.names = FALSE))
        u_toks <- unique(raw_toks[nzchar(raw_toks)])
        if (!length(u_toks)) return(out_v)
        norm_u <- u_toks
        m_hmdb_p <- grepl("^hmdb:", norm_u, ignore.case = TRUE)
        norm_u[m_hmdb_p] <- paste0("hmdb:", sub("^[^:]+:", "", norm_u[m_hmdb_p]))
        rem <- !m_hmdb_p
        m_chebi <- rem & grepl("^CHEBI:", norm_u, ignore.case = TRUE)
        norm_u[m_chebi] <- paste0("chebi:", sub("^[^:]+:", "", norm_u[m_chebi]))
        rem <- rem & !m_chebi
        m_lm_p <- rem & grepl("^LIPIDMAPS:", norm_u, ignore.case = TRUE)
        norm_u[m_lm_p] <- paste0("LIPIDMAPS:", sub("^[^:]+:", "", norm_u[m_lm_p]))
        rem <- rem & !m_lm_p
        m_hmdb <- rem & grepl("^HMDB", norm_u, ignore.case = TRUE)
        norm_u[m_hmdb] <- paste0("hmdb:", norm_u[m_hmdb])
        rem <- rem & !m_hmdb
        m_lm <- rem & grepl("^LM", norm_u)
        norm_u[m_lm] <- paste0("LIPIDMAPS:", norm_u[m_lm])
        tok_idx <- match(raw_toks, u_toks)
        mapped_flat <- ifelse(is.na(tok_idx), "", norm_u[tok_idx])
        offsets <- c(0L, cumsum(lens))
        out_v[ok] <- vapply(seq_along(parts), function(k) {
            if (lens[[k]] == 0L) return("")
            seg <- mapped_flat[seq.int(offsets[[k]] + 1L, offsets[[k + 1L]])]
            seg <- seg[nzchar(seg)]
            paste(unique(seg), collapse = "; ")
        }, character(1))
        out_v
    }

    unique_mids <- unique(matched$metabolite_ids)
    mapped_mids <- standardise_id_vec(unique_mids)
    out_df <- data.frame(
        id = matched$id,
        match = TRUE,
        observed_mz = matched$observed_mz,
        expected_mz = matched$expected_mz,
        ppm_error = matched$ppm_error,
        score = matched$score,
        mass_score = matched$mass_score,
        rule_prior = matched$rule_prior,
        water_loss = matched$water_loss,
        dehydration_sites = matched$dehydration_sites,
        max_water_losses = matched$max_water_losses,
        dehydration_status = matched$dehydration_status,
        chemical_score = matched$chemical_score,
        structure_score = matched$structure_score,
        structure_status = matched$structure_status,
        structure_rule_evidence = matched$structure_rule_evidence,
        structure_evidence = matched$structure_evidence,
        positive_site_atoms = matched$positive_site_atoms,
        negative_site_atoms = matched$negative_site_atoms,
        alkali_site_atoms = matched$alkali_site_atoms,
        reactive_site_score = matched$reactive_site_score,
        reactive_site_status = matched$reactive_site_status,
        isotope_score = matched$isotope_score,
        adduct_network_score = matched$adduct_network_score,
        adduct = matched$adduct,
        charge = matched$charge,
        maldi_matrix = matched$maldi_matrix,
        rule_class = matched$rule_class,
        rule_source = matched$rule_source,
        reactive_group = matched$reactive_group,
        min_reactive_sites = matched$min_reactive_sites,
        matrix_target_groups = matched$matrix_target_groups,
        matrix_target_sites = matched$matrix_target_sites,
        matrix_target_status = matched$matrix_target_status,
        formula = matched$formula,
        formula_status = matched$formula_status,
        neutral_mass = matched$neutral_mass,
        metabolite_ids = matched$metabolite_ids,
        isomer_ids = mapped_mids[match(matched$metabolite_ids, unique_mids)],
        inchikeys = matched$inchikeys,
        metabolite_names = matched$metabolite_names,
        ramp_ids = matched$ramp_ids,
        row.names = NULL,
        stringsAsFactors = FALSE
    )
    attr(out_df, "active_adducts") <- active_adducts
    attr(out_df, "active_maldi_matrix") <- index$maldi_matrix
    out_df
}


.annotation_terms <- function(x) {
    terms <- trimws(unlist(strsplit(as.character(x), ";", fixed = TRUE), use.names = FALSE))
    unique(terms[!is.na(terms) & nzchar(terms) & terms != "No Annotation"])
}

#' Refines and reduces m/z annotations
#'
#' Used to subset dataset to only include annotations that have n number of
#' entries.
#' For example some peaks can have multiple annotations. Peaks which have above
#' n number of annotations assigned will be removed from Bioconductor
#' experiment.
#'
#' @param obj A SummarizedExperiment, including SingleCellExperiment or
#' SpatialExperiment. The selected experiment must have annotations in
#'   `rowData()`.
#' @param altExp Primary (`NULL` or `"main"`) or alternative experiment whose
#'   `rowData()` contains the annotations (default = `NULL`). See
#'   [experimentAccess].
#' @param n Integer defining the number of entries an annotation can have
#'   assigned. Any higher counts will be removed (default = 1).
#'
#' @return The input container with the selected experiment restricted to
#'   annotated features having at most `n` candidate rows. `n = 0` returns
#'   no features. Stored candidates are counted when available, so semicolons
#'   within one candidate's isomer names do not inflate the count. For legacy
#'   objects without stored candidates, distinct semicolon-separated names
#'   are counted. Unannotated features are excluded. Pixel columns are unchanged.
#' @export
#'
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' head(getRefinedAnnotations(spe, n = 1))
#'
getRefinedAnnotations <- function(obj, altExp = NULL, n = 1) {
    if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 0 || n != floor(n)) {
        stop("n must be one non-negative integer.", call. = FALSE)
    }
    metadata <- .featureMetadata(obj, altExp)
    selected <- .pathwayAnnotationObject(obj, altExp)
    store <- .storedData(selected, "mz_annotation")
    if (.annotation_has_current_schema(store$results) ||
        .annotation_has_current_schema(.storedData(selected, "db_3"))) {
        candidates <- .currentAnnotationCandidates(selected)
        counts <- as.integer(table(factor(candidates$feature, levels = rownames(metadata))))
    } else {
        if (!"all_IsomerNames" %in% names(metadata)) {
            stop("No annotation labels or stored candidates were found.", call. = FALSE)
        }
        counts <- lengths(lapply(as.character(metadata$all_IsomerNames), .annotation_terms))
    }
    subset.obj <- subsetMZFeatures(
        data = obj,
        features = rownames(metadata)[counts > 0L & counts <= n],
        altExp = altExp
    )
    return(subset.obj)
}

########################################################################################################################################################################################################################


#### SpaMTP Find m/z Annotation Functions #####################################################################################################################################################################################

#' Adds in backslashes required to take into account special using grepl such as
#' brackets and +
#'
#' @param inputString Character string requiring additional backslashes
#'
#' @return Character string containing double backslashes around special
#'   features
#' @noRd
add_backslashes_to_specialfeatures <- function(inputString) {
    special <- c("\\", ".", "^", "$", "|", "(", ")", "[", "]", "{", "}", "*", "+", "?")
    vapply(as.character(inputString), function(value) {
        if (is.na(value)) return(NA_character_)
        chars <- strsplit(value, "", fixed = TRUE)[[1]]
        chars[chars %in% special] <- paste0("\\", chars[chars %in% special])
        paste(chars, collapse = "")
    }, character(1), USE.NAMES = FALSE)
}


#' Find Annotation
#'
#' Searches through annotated m/z values to return all which contain the
#' metabolite search term provided
#'
#' @param data Bioconductor experiment containing annotated m/z values.
#' @param metabolite One literal, case-insensitive metabolite search term.
#'   Punctuation is matched as text, not as a regular expression.
#' @param altExp Primary (`NULL` or `"main"`) or alternative experiment
#'   containing the annotated m/z metadata. Defaults to `NULL`. See
#'   [experimentAccess].
#' @param searchExact Boolean value defining if to only return m/z values which
#'   contain the exact match to the metabolite search term (default = FALSE).
#' @param columnName Character string defining the feature-metadata column
#'   where annotations are stored (default = "all_IsomerNames").
#'
#' @return A Data.Frame containing the peak metadata corresponding to the
#'   metabolite search term provided
#' @export
#'
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' searchAnnotations(spe, "Glucose", searchExact = TRUE)
searchAnnotations <- function(
    data,
    metabolite,
    altExp = NULL,
    searchExact = FALSE,
    columnName = "all_IsomerNames"
) {
    if (!is.character(metabolite) || length(metabolite) != 1L ||
        is.na(metabolite) || !nzchar(metabolite)) {
        stop("metabolite must be one non-empty search term.", call. = FALSE)
    }
    search_term <- tolower(metabolite)
    feature_metadata <- .featureMetadata(data, altExp)
    if (!"mz_names" %in% names(feature_metadata)) {
        feature_metadata$mz_names <- rownames(feature_metadata)
    }

    if (!columnName %in% names(feature_metadata)) {
        compatible_columns <- c(
            "all_IsomerNames", "all_Isomers", "IsomerNames", "annotation"
        )
        available <- compatible_columns[compatible_columns %in% names(feature_metadata)]
        if (identical(columnName, "all_IsomerNames") && length(available)) {
            columnName <- available[[1]]
        } else {
            # Current serialized/mapped objects can retain the versioned annotation
            # store even when an older feature-label column was not propagated.
            annotation_object <- .pathwayAnnotationObject(data, altExp)
            annotations <- tryCatch(
                .get_mz_annotations(annotation_object,
                    annotationSource = "current"
                ),
                error = function(e) NULL
            )
            if (!is.null(annotations) &&
                all(c("observed_mz", "metabolite_names") %in% names(annotations))) {
                annotations$mz_name <- .candidateFeatures(
                    annotation_object, annotations
                )
                annotations <- annotations[!is.na(annotations$mz_name), ,
                    drop = FALSE
                ]
                feature_metadata$mz_names <- rownames(feature_metadata)
                annotation_labels <- annotations %>%
                    dplyr::group_by(.data$mz_name) %>%
                    dplyr::summarise(
                        .annotation_search = paste(unique(.data$metabolite_names), collapse = "; "),
                        .groups = "drop"
                    )
                annotation_labels$mz_names <- annotation_labels$mz_name
                feature_metadata <- dplyr::left_join(
                    feature_metadata,
                    annotation_labels[c("mz_names", ".annotation_search")],
                    by = "mz_names"
                )
                rownames(feature_metadata) <- feature_metadata$mz_names
                columnName <- ".annotation_search"
            } else {
                stop(
                    "Annotation column '", columnName, "' is not present in experiment '",
                    altExp %||% "main", "', and no current mz_annotation labels are available."
                )
            }
        }
    }

    annotation_values <- as.character(feature_metadata[[columnName]])
    indexs <- which(!is.na(annotation_values) &
        grepl(search_term, tolower(annotation_values), fixed = TRUE))

    if (searchExact) {
        exact <- vapply(annotation_values[indexs], function(annotationList) {
            split_list <- trimws(unlist(strsplit(annotationList, ";")))
            tolower(metabolite) %in% tolower(split_list)
        }, logical(1))
        indexs <- indexs[exact]
    }

    return(feature_metadata[indexs, , drop = FALSE])
}


#' Finds if any metabolite is duplicated across multiple m/z values.
#'
#' @param data Bioconductor experiment containing annotated m/z values.
#' @param altExp Primary (`NULL` or `"main"`) or alternative experiment
#'   containing the annotated m/z metadata. Defaults to `NULL`. See
#'   [experimentAccess].
#'
#' @return Vector of character strings describing metabolites that are assigned
#'   to multiple m/z values
#' @export
#'
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' findDuplicateAnnotations(spe)
findDuplicateAnnotations <- function(data, altExp = NULL) {
    all_annotations <- .featureMetadata(data, altExp)$all_IsomerNames
    all_terms <- unlist(lapply(as.character(all_annotations), .annotation_terms), use.names = FALSE)
    terms_counts <- table(all_terms)
    return(names(terms_counts[terms_counts > 1]))
}

#' Gets values from a single metadata column for a respective m/z value.
#'
#' @param obj Bioconductor experiment containing annotated m/z values.
#' @param mz Character string specifying the m/z value to return the metadata
#'   for.
#' @param altExp Primary (`NULL` or `"main"`) or alternative experiment
#'   containing the annotated m/z metadata. Defaults to `NULL`. See
#'   [experimentAccess].
#' @param metadataColumn Character string corresponding to the feature
#'   metadata column to extract (default = "all_IsomerNames").
#' @param separate Boolean indicating whether to separate the metadata string
#'   and return a vector. Note, if `TRUE` the metadata column should contain
#'   values separate by "; " (default = TRUE).
#'
#' @return Vector of character strings containing the metadata for a specific mz
#'   value.
#' @export
#'
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' getMZMetadata(spe, mz = "ion1")
getMZMetadata <- function(
    obj,
    mz,
    altExp = NULL,
    metadataColumn = "all_IsomerNames",
    separate = TRUE
) {
    df <- .featureMetadata(obj, altExp)
    if (length(mz) != 1L || is.na(mz)) stop("Supply one feature name in mz.", call. = FALSE)
    if (!metadataColumn %in% names(df)) {
        stop("Unknown feature metadata column: '", metadataColumn, "'.", call. = FALSE)
    }
    ids <- rownames(df)
    position <- match(as.character(mz), ids)
    if (is.na(position) && "mz_names" %in% names(df)) position <- match(mz, df$mz_names)
    if (is.na(position)) stop("Unknown m/z feature: '", mz, "'.", call. = FALSE)
    mz_row <- df[[metadataColumn]][position]
    if (separate) {
        return(trimws(strsplit(as.character(mz_row), split = ";", fixed = TRUE)[[1]]))
    } else {
        return(mz_row)
    }
}

########################################################################################################################################################################################################################

# !! ALL CODE BELOW WAS WRITEN BY Christopher Fitzgerald github https://github.com/ChemCharles !!#


#' Checks if the complete adduct is in the data base, else returns a truncated
#' adduct
#'
#' @param adduct Character string defining the adduct to be checked.
#' @param db DataFrame of the current reference database.
#' @param verbose Boolean indicating whether to show the message. If TRUE the
#'   message will be shown, else the message will be suppressed (default = TRUE).
#'
#' @return Character string of the complete or truncated adduct
#'
#' @examples
#' # HMDB_db <- load("data/HMDB_1_names.rds")
#' # check_and_truncate_adduct_vector(c("M+H"), HMDB_db)
#' @noRd
check_and_truncate_adduct_vector <- function(adduct, db, verbose = TRUE) {
    element_exists <- adduct %in% colnames(db)
    missing_elements <- adduct[!element_exists]
    if (length(missing_elements) > 0) {
        for (missing_element in missing_elements) {
            verbose_message(messageText = paste0(
                "Adduct ",
                missing_element,
                " is not in the DB, it has been removed from the search."
            ), verbose = verbose)
        }
        truncated_adduct <- adduct[element_exists]
        return(truncated_adduct)
    } else {
        return(adduct)
    }
}


#' Filters the provided metabolomic database by polarity and adducts
#'
#' @param adduct Character string defining the adduct to be checked.
#' @param db DataFrame of the current reference database.
#' @param polarity Character string defining the polarity of the adducts
#'   (default = "neg").
#' @param verbose Boolean indicating whether to show the message. If TRUE the
#'   message will be shown, else the message will be suppressed (default = TRUE).
#'
#' @return A filtered reference metabolomic database DataFrame
#'
#' @examples
#' # HMDB_db <- load("data/HMDB_1_names.rds")
#' # db_adduct_filter(HMDB_db,c("M+H"), polarity = "pos")
#' @noRd
db_adduct_filter <- function(db, adduct, polarity = "neg", verbose = TRUE) {
    # only include adducts from either neg or pos polarity
    if (polarity == "neg") {
        neg_adducts_1 <-
            c(
                "M-H2O-H",
                "M-H",
                "M+Na-2H",
                "M+Cl",
                "M+K-2H",
                "M+FA-H",
                "M+Hac-H",
                "M+Br",
                "M+TFA-H",
                "2M-H",
                "2M+FA-H",
                "2M+Hac-H",
                "3M-H"
            )
        pol <- neg_adducts_1
    } else if (polarity == "pos") {
        pos_adducts_1 <-
            c(
                "M+H",
                "M+NH4",
                "M+Na",
                "M+CH3OH+H",
                "M+K",
                "M+ACN+H",
                "M+2Na-H",
                "M+IsoProp+H",
                "M+ACN+Na",
                "M+2K+H",
                "M+DMSO+H",
                "M+2ACN+H",
                "M+IsoProp+Na+H",
                "2M+H",
                "2M+NH4",
                "2M+Na",
                "2M+K",
                "2M+ACN+H",
                "2M+ACN+Na"
            )
        pol <- pos_adducts_1
    } else {
        stop("Invalid polarity. Choose 'neg' or 'pos'.")
    }

    # get rid of spaces in the adduct names
    # in col names
    db <- db %>%
        dplyr::rename_all(~ gsub(" ", "", .))

    # Filter the db by polarity
    db <- db %>%
        dplyr::select(
            tidyr::all_of(c(
                "formula",
                "exactmass",
                "isomers",
                "isomers_inchikey",
                "isomers_names"
            )),
            tidyr::all_of(pol)
        )

    # in adduct entry
    adduct <- gsub(" ", "", adduct)

    adduct <- check_and_truncate_adduct_vector(adduct, db, verbose = verbose)

    db_filtered <- db %>%
        dplyr::select(
            tidyr::all_of(c(
                "formula",
                "exactmass",
                "isomers",
                "isomers_inchikey",
                "isomers_names"
            )),
            tidyr::any_of(adduct)
        ) %>%
        as.data.frame()
    return(db_filtered)
}


#' Checks if a formula contains only the allowed elements
#'
#' @param formula Character string defining t
#' @param allowedElements Vector of character strings defining allowed elements
#'
#' @noRd
is_formula_valid <- function(formula, allowedElements) {
    elements <-
        stringr::str_extract_all(formula, "[A-Z][a-z]*")[[1]] # defines an element as a Uppercase immediately followed by none or more lowercase letters.

    all(elements %in% allowedElements) # Then checks if they are in the vector of allowed elements.
}


#' Filters reference Database to only select natural elements
#'
#' @param df DataFrame of the reference database.
#' @param elements Vector of character strings of elements to include (default =
#'   c("H", "C", "N", "O", "S", "Cl", "Br", "F", "Na", "P", "I", "Si")).
#'
#' @return A refined DataFrame which only includes annotations containing the
#'   specified elements
#'
#' @examples
#' ## Get filtered DB by adduct
#' # db_1 <- db_adduct_filter(db, test_add_pos, polarity = "pos")
#'
#' ## Refine to only include natural elements
#' # db_2 <- formula_filter(db_1)
#' @noRd
formula_filter <- function(df, elements = NULL) {
    if (is.null(elements)) {
        elements <- c(
            "H", "C", "N", "O", "S", "Cl", "Br",
            "F", "Na", "P", "I", "Si"
        )
    }

    # Elements to allow
    allowed_elements <- elements

    # Filter rows based on allowed elements
    filtered_df <- df %>%
        dplyr::filter(vapply(
            .data$formula,
            is_formula_valid,
            logical(1),
            allowedElements = allowed_elements
        ))

    return(filtered_df)
}


#' @noRd
calculate_bounds <- function(inputDf) {
    lower_bound <- min(inputDf$mz, na.rm = TRUE)
    upper_bound <- max(inputDf$mz, na.rm = TRUE)

    bounds <-
        list(lower_bound = lower_bound, upper_bound = upper_bound)

    return(bounds)
}


#' @noRd
ppm_error <- function(observedMz, referenceMz, ppm) {
    abs_diff_ppm <-
        abs(observedMz - referenceMz) / abs(referenceMz) * 1e6
    if (abs_diff_ppm <= ppm) {
        return(abs_diff_ppm)
    } else {
        return("Out")
    }
}


#' @noRd
ppm_range_match <- function(observedMz, referenceMz, ppm) {
    abs_diff_ppm <-
        abs(observedMz - referenceMz) / abs(referenceMz) * 1e6
    abs_diff_ppm <= ppm
}


########################################################################################################################################################################################################################

#' Assign custom annotations to m/z values
#'
#' Adds custom metabolite annotations to respective m/z values (ideal for
#' specific matrices such as FMP10).
#' If several features are exactly tied for the nearest mass, all receive the
#' annotation. Features at unequal distances retain the nearest-mass rule.
#' Existing labels are preserved by default, including on unmatched features.
#' Custom labels are display metadata: they do not add scored candidates or
#' change pathway evidence. Use a separate `annotationColumn` to keep manual
#' labels apart from the candidate summaries produced by `annotateSM()`.
#'
#' @param data Bioconductor experiment containing m/z intensity values.
#' @param annotations data.frame containing two columns named 'annotation' and
#'   'mass'. These columns should contain the custom metabolite annotation and
#'   the relative m/z mass respectively.
#' @param altExp Primary (`NULL` or `"main"`) or alternative experiment whose
#'   `rowData()` receives the annotations (default = `NULL`). See
#'   [experimentAccess].
#' @param returnOnlyAnnotated Boolean defining whether to return a
#'   Bioconductor experiment containing only successfully annotated m/z values
#'   (default = FALSE).
#' @param massThreshold Numeric value defining the acceptable threshold
#'   (plus-minus) between the custom annotations and the actual m/z values
#'   contained within the experiment, in Da (default = 0.05). The boundary
#'   is inclusive; zero keeps exact matches and NULL disables the distance limit.
#' @param annotationColumn Name of the `rowData()` column receiving annotations
#'   (default = "all_IsomerNames").
#' @param append Append distinct labels and metadata values on matched features
#'   (default TRUE). FALSE replaces values only on matched features.
#'
#' @return Bioconductor experiment containing the custom annotations stored in
#'   the feature metadata dataframe. `mass_diff_da` is the absolute mass
#'   difference in Da; `ppm_diff` is that difference divided by reference mass
#'   and multiplied by one million.
#' @export
#'
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' custom <- data.frame(annotation = "candidate A", mass = 500)
#' annotated <- addCustomMZAnnotations(spe, custom)
#' SummarizedExperiment::rowData(annotated)["ion7", ]
addCustomMZAnnotations <- function(
    data,
    annotations,
    altExp = NULL,
    returnOnlyAnnotated = FALSE,
    massThreshold = 0.05,
    annotationColumn = "all_IsomerNames",
    append = TRUE
) {
    experiment <- .experimentForAssay(data, altExp)
    if (!.isTabular(annotations) || !all(c("annotation", "mass") %in% colnames(annotations)) ||
        !is.numeric(annotations$mass) || any(!is.finite(annotations$mass) | annotations$mass <= 0)) {
        stop(
            "annotations must contain annotation and positive finite numeric mass columns.",
            call. = FALSE
        )
    }
    annotations <- .asDataFrameInput(annotations)
    if (!is.null(massThreshold) && (!is.numeric(massThreshold) || length(massThreshold) != 1L ||
        !is.finite(massThreshold) || massThreshold < 0)) {
        stop(
            "massThreshold must be NULL or a finite non-negative number.",
            call. = FALSE
        )
    }
    if (!is.logical(append) || length(append) != 1L || is.na(append)) {
        stop("append must be TRUE or FALSE.", call. = FALSE)
    }
    if (length(annotationColumn) != 1L || is.na(annotationColumn) ||
        !nzchar(annotationColumn) || annotationColumn %in%
        c("mz", "raw_mz", "mz_names", ".spamtp_feature_id")) {
        stop(
            "annotationColumn must not replace the feature mass or identifier.",
            call. = FALSE
        )
    }
    featureData <- .featureMetadata(data, altExp)
    # A custom label does not replace the candidate store. Never recreate
    # missing keys, which could reconnect stale candidates to different rows.
    if (".spamtp_feature_id" %in% names(featureData)) {
        .annotationFeatureIds(featureData)
    }
    masses <- .massValues(featureData, rownames(experiment))
    matches <- .match_custom_masses(annotations$mass, masses, massThreshold)
    annotations <- annotations[matches$reference_row, , drop = FALSE]
    matched <- matches$feature_row
    annotations$true_mzs <- masses[matched]
    annotations$mass_diff_da <- matches$mass_diff_da
    annotations$ppm_diff <- matches$ppm_diff
    annotations[[annotationColumn]] <- as.character(annotations$annotation)
    if (annotationColumn != "annotation") annotations$annotation <- NULL
    groups <- split(seq_len(nrow(matches)), matched)
    updates <- list(mz_names = rownames(experiment))
    protected <- c("mz", "raw_mz", "mz_names", ".spamtp_feature_id")
    for (column in setdiff(colnames(annotations), protected)) {
        values <- if (column %in% names(featureData)) {
            as.character(featureData[[column]])
        } else rep("No Annotation", nrow(experiment))
        positions <- as.integer(names(groups))
        additions <- vapply(groups, function(rows) {
            value <- annotations[[column]][rows]
            paste(unique(value[!is.na(value)]), collapse = "; ")
        }, character(1), USE.NAMES = FALSE)
        if (append) {
            additions <- vapply(seq_along(positions), function(i) {
                paste(.annotation_terms(c(values[positions[i]], additions[i])), collapse = "; ")
            }, character(1))
        }
        values[positions] <- additions
        updates[[column]] <- values
    }
    data <- .updateRowData(data, updates, assay = altExp)
    if (isTRUE(returnOnlyAnnotated)) {
        selected <- sort(unique(matched))
        data <- subsetMZFeatures(data, rownames(experiment)[selected], altExp)
    }
    data
}

# Match references to the nearest measured mass, preserving exact ties and
# numeric row identities. Never reconstruct these links from display strings.
.match_custom_masses <- function(reference, masses, threshold) {
    empty <- data.frame(reference_row = integer(), feature_row = integer(),
        mass_diff_da = numeric(), ppm_diff = numeric())
    valid <- which(is.finite(masses) & masses > 0)
    if (!length(reference) || !length(valid)) return(empty)
    ordered <- sort(unique(masses[valid]))
    features <- split(valid, match(masses[valid], ordered))
    position <- findInterval(reference, ordered)
    matches <- lapply(seq_along(reference), function(i) {
        neighbours <- unique(pmax(1L, pmin(length(ordered), c(position[i], position[i] + 1L))))
        difference <- abs(ordered[neighbours] - reference[i])
        nearest <- neighbours[difference == min(difference)]
        if (!is.null(threshold) && min(difference) > threshold) return(integer())
        sort(as.integer(unlist(features[as.character(nearest)], use.names = FALSE)))
    })
    ref <- rep(seq_along(reference), lengths(matches))
    feature <- as.integer(unlist(matches, use.names = FALSE))
    difference <- abs(reference[ref] - masses[feature])
    data.frame(reference_row = ref, feature_row = feature,
        mass_diff_da = difference, ppm_diff = difference / reference[ref] * 1e6)
}


#' Annotates FMP10 matrix data
#'
#' Adds metabolite annotations to respective m/z values generated using an FMP10
#' matrix. This is done based on a curated FMP10 matrix database. This
#' annotation pass replaces the selected experiment's candidate summaries
#' and stored candidates with the curated matches. Use `addCustomMZAnnotations()`
#' to add display labels without replacing a candidate annotation pass.
#' Exact nearest-mass ties annotate all tied features, with names, scores and
#' stored candidates kept together under the preserved feature identity.
#'
#' @param obj Bioconductor experiment containing m/z intensity values for
#'   annotation. Data should be generated with a FMP10 matrix.
#' @param onlyFmpAdduct Boolean indicating if only metabolites with FMP10+
#'   adducts (`+FMP10`, +`2FMP10`, etc.) should be assigned to m/z values
#'   (default = FALSE).
#' @param addCustomAnnotation data.frame containing addition FMP10 metabolite
#'   annotations that are not in the current FMP10 database. Note: this
#'   data.frame must contain these column c("mass", "annotation", "Adduct",
#'   "Formula", "Isomers", "Isomers_IDs"). If set to NULL, only reference FMP10
#'   database will be used (default = NULL).
#' @param altExp Primary (`NULL` or `"main"`) or alternative experiment whose
#'   `rowData()` receives the annotations (default = `NULL`). See
#'   [experimentAccess].
#' @param returnOnlyAnnotated Boolean defining whether to return a
#'   Bioconductor experiment containing only successfully annotated m/z values
#'   (default = FALSE).
#' @param massThreshold Numeric value defining the acceptable threshold
#'   (plus-minus) between the custom annotations and the actual m/z values
#'   contained within the experiment, in Da (default = 0.05). The boundary
#'   is inclusive; zero keeps exact matches and NULL disables the distance limit.
#'   Choose this tolerance for the calibrated instrument accuracy; 0.05 Da
#'   can be permissive for high-resolution data. `all_Errors` is reported in ppm.
#' @param annotationColumn Name of the `rowData()` column receiving annotations
#'   (default = "all_IsomerNames").
#' @param database Optional named list of database resources, normally created
#'   by [loadSpaMTPDatabase()].
#' @param databaseVersion SpaMTPdb/RaMP version used for annotation lookup.
#' @param databaseSource Database source; see [loadSpaMTPDatabase()].
#' @param databaseLocalDir Optional staged SpaMTPdb resource directory.
#'
#' @return Bioconductor experiment containing the relative metabolite
#'   annotations stored in the feature metadata dataframe.
#' @export
#'
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' # A miniature supplied reference keeps the example offline.
#' reference <- data.frame(
#'     mass = 500, annotation = "example derivative",
#'     Adduct = "M+FMP10", Formula = "C10H10O2", Isomers = "example",
#'     Isomers_IDs = "example:1", IsomerNames = "example derivative"
#' )
#' annotated <- addFMP10Annotations(spe,
#'     database = list(filtered_fmp10 = reference, chem_props = spamtp_example$metabolites)
#' )
#' SummarizedExperiment::rowData(annotated)["ion7", ]
addFMP10Annotations <- function(
    obj, onlyFmpAdduct = FALSE,
    addCustomAnnotation = NULL,
    altExp = NULL,
    returnOnlyAnnotated = FALSE,
    massThreshold = 0.05,
    annotationColumn = "all_IsomerNames",
    database = NULL,
    databaseVersion = "latest",
    databaseSource = c("auto", "spamtpdb"),
    databaseLocalDir = NULL
) {
    database_resources <- .spamtp_db_bundle(
        c("filtered_fmp10", "chem_props"),
        database = database,
        version = databaseVersion,
        source = match.arg(databaseSource),
        localDir = databaseLocalDir
    )
    filtered_fmp10 <- database_resources$filtered_fmp10
    chem_props <- database_resources$chem_props

    if (!is.null(massThreshold) &&
        (!is.numeric(massThreshold) || length(massThreshold) != 1L ||
            !is.finite(massThreshold) || massThreshold < 0)) {
        stop("massThreshold must be NULL or one non-negative finite number.")
    }

    if (onlyFmpAdduct) {
        filtered_fmp10 <- filtered_fmp10[grepl(x = filtered_fmp10$Adduct, pattern = "FMP10"), ]
    }

    if (!is.null(addCustomAnnotation)) {
        if (!.isTabular(addCustomAnnotation)) {
            stop(
                "`addCustomAnnotation` must be a data.frame or S4Vectors::DataFrame.",
                call. = FALSE
            )
        }
        addCustomAnnotation <- .asDataFrameInput(addCustomAnnotation)
        required_columns <- c(
            "mass",
            "annotation",
            "Adduct",
            "Formula",
            "Isomers",
            "Isomers_IDs"
        )

        if (all(required_columns %in% colnames(addCustomAnnotation))) {
            addCustomAnnotation$IsomerNames <- addCustomAnnotation$annotation
            addCustomAnnotation <- addCustomAnnotation[c(required_columns, "IsomerNames")]
            filtered_fmp10 <- dplyr::bind_rows(filtered_fmp10, addCustomAnnotation)
        } else {
            stop("data.frame provided in `addCustomAnnotation` does not contain the correct column names. Column names must be: c('mass', 'annotation', 'Adduct', 'Formula', 'Isomers', 'Isomers_IDs')")
        }
    }


    featureMetadata <- .featureMetadata(obj, altExp)
    featureMetadata$.spamtp_feature_id <- .annotationFeatureIds(
        featureMetadata,
        initialize = TRUE
    )
    if (!is.character(annotationColumn) || length(annotationColumn) != 1L ||
        is.na(annotationColumn) || !nzchar(annotationColumn) ||
        annotationColumn %in% c("mz", "raw_mz", "mz_names", ".spamtp_feature_id")) {
        stop("annotationColumn must not replace the feature mass or identifier.", call. = FALSE)
    }
    if (!is.numeric(filtered_fmp10$mass) ||
        any(!is.finite(filtered_fmp10$mass) | filtered_fmp10$mass <= 0)) {
        stop("FMP10 reference masses must be positive finite numbers.", call. = FALSE)
    }
    masses <- .massValues(featureMetadata, rownames(featureMetadata))
    matches <- .match_custom_masses(filtered_fmp10$mass, masses, massThreshold)
    db_3 <- filtered_fmp10[matches$reference_row, , drop = FALSE]
    db_3$feature <- rownames(featureMetadata)[matches$feature_row]
    db_3$feature_id <- featureMetadata$.spamtp_feature_id[matches$feature_row]
    db_3$observed_mz <- masses[matches$feature_row]

    # Store scored RaMP-mapped candidates once per modality without duplicating
    # across modality_annotations. Retain the compact raw FMP10 panel match in
    # db_3 for callers inspecting panel-specific columns.
    alternatives <- if (inherits(obj, "SingleCellExperiment")) {
        SingleCellExperiment::altExpNames(obj)
    } else character()
    key <- if (!is.null(altExp) && length(altExp) && altExp %in% alternatives) altExp else "main"
    current_annotations <- .fmp10_current_annotations(
        db_3,
        massThreshold = massThreshold,
        chemicalProperties = chem_props
    )
    store <- .annotation_store(
        current_annotations,
        metadata = list(
            engine = "curated-fmp10-v2",
            assay = key,
            mass_tolerance_da = massThreshold,
            ramp_version = .annotation_ramp_version(chem_props),
            database = paste0(
                "curated FMP10 panel mapped to ", .spamtp_db_label(chem_props)
            ),
            mapped_candidates = sum(nzchar(current_annotations$ramp_ids))
        )
    )
    obj <- .store_mz_annotation(obj, key, store, legacy = db_3)

    annotation_summary <- current_annotations %>%
        dplyr::group_by(.data$feature_id) %>%
        dplyr::summarise(
            all_IsomerNames = paste(.data$metabolite_names, collapse = "; "),
            all_Isomers = paste(.data$metabolite_ids, collapse = "; "),
            all_Isomers_IDs = paste(.data$isomer_ids, collapse = "; "),
            all_Adducts = paste(.data$adduct, collapse = "; "),
            all_Formulas = paste(.data$formula, collapse = "; "),
            all_Errors = paste(round(.data$ppm_error, 4), collapse = "; "),
            all_Ramp_IDs = paste(
                unique(.data$ramp_ids[nzchar(.data$ramp_ids)]),
                collapse = "; "
            ),
            all_Scores = paste(round(.data$score, 4), collapse = "; "),
            .groups = "drop"
        )
    matched <- match(
        featureMetadata$.spamtp_feature_id,
        annotation_summary$feature_id
    )
    updates <- list(
        .spamtp_feature_id = featureMetadata$.spamtp_feature_id,
        mz_names = rownames(featureMetadata)
    )
    for (column in setdiff(names(annotation_summary), "feature_id")) {
        value <- annotation_summary[[column]][matched]
        value[is.na(value)] <- "No Annotation"
        updates[[column]] <- value
    }

    updates[[annotationColumn]] <- updates$all_IsomerNames
    obj <- .updateRowData(obj, updates, assay = altExp)
    if (isTRUE(returnOnlyAnnotated)) {
        obj <- subsetMZFeatures(obj, rownames(featureMetadata)[!is.na(matched)], altExp)
    }
    return(obj)
}


.fmp10_current_annotations <- function(
    db3, massThreshold,
    chemicalProperties
) {
    required <- c(
        "mass", "observed_mz", "Adduct", "Formula", "Isomers",
        "Isomers_IDs", "IsomerNames"
    )
    missing <- setdiff(required, names(db3))
    if (length(missing)) {
        stop(
            "FMP10 annotation result is missing required column(s): ",
            paste(missing, collapse = ", ")
        )
    }
    if (!all(c("ramp_id", "chem_source_id") %in% names(chemicalProperties))) {
        stop("chemicalProperties must contain ramp_id and chem_source_id columns.")
    }

    result <- tidyr::separate_rows(
        as.data.frame(db3, stringsAsFactors = FALSE),
        "Isomers_IDs",
        sep = "\\s*;\\s*"
    )
    n <- nrow(result)
    source_key <- toupper(trimws(as.character(result$Isomers_IDs)))

    source_map <- unique(data.frame(
        .source_key = toupper(trimws(as.character(chemicalProperties$chem_source_id))),
        ramp_id = toupper(trimws(as.character(chemicalProperties$ramp_id))),
        stringsAsFactors = FALSE
    ))
    source_map <- source_map[
        nzchar(source_map$.source_key) & grepl("^RAMP_C_", source_map$ramp_id), ,
        drop = FALSE
    ]
    ramp_lookup <- vapply(
        split(source_map$ramp_id, source_map$.source_key),
        function(x) paste(unique(x), collapse = "; "),
        character(1)
    )
    ramp_ids <- unname(ramp_lookup[source_key])
    ramp_ids[is.na(ramp_ids)] <- ""

    observed_mz <- .parseNumeric(result$observed_mz)
    expected_mz <- .parseNumeric(result$mass)
    absolute_error <- abs(observed_mz - expected_mz)
    ppm_error <- absolute_error / expected_mz * 1e6
    mass_score <- if (is.null(massThreshold) || massThreshold == 0) {
        rep(1, n)
    } else {
        exp(-0.5 * (absolute_error / (massThreshold / 3))^2)
    }
    feature <- if ("feature_id" %in% names(result)) {
        result$feature_id
    } else {
        observed_mz
    }
    id <- match(feature, unique(feature))
    inchikeys <- if ("InchiKeys" %in% names(result)) {
        as.character(result$InchiKeys)
    } else if ("inchikeys" %in% names(result)) {
        as.character(result$inchikeys)
    } else {
        rep(NA_character_, n)
    }
    adduct <- as.character(result$Adduct)
    rule_class <- rep("curated_panel", n)
    rule_class[grepl("FMP10", adduct, fixed = TRUE)] <- "reactive_product"

    # For derivatised FMP10 entries expected_mz is the curated panel mass, not a
    # re-derived neutral mass; retain it as the best available exact reference.
    out <- data.frame(
        id = id,
        match = rep(TRUE, n),
        observed_mz = observed_mz,
        expected_mz = expected_mz,
        ppm_error = ppm_error,
        score = mass_score,
        mass_score = mass_score,
        rule_prior = rep(1, n),
        water_loss = rep(0L, n),
        dehydration_sites = rep(NA_real_, n),
        max_water_losses = rep(NA_real_, n),
        dehydration_status = rep("not_required", n),
        chemical_score = rep(1, n),
        structure_score = rep(NA_real_, n),
        structure_status = rep("unavailable", n),
        structure_rule_evidence = rep(NA_character_, n),
        structure_evidence = rep(NA_character_, n),
        positive_site_atoms = rep(NA_character_, n),
        negative_site_atoms = rep(NA_character_, n),
        alkali_site_atoms = rep(NA_character_, n),
        reactive_site_score = rep(1, n),
        reactive_site_status = rep("curated", n),
        isotope_score = rep(NA_real_, n),
        adduct_network_score = rep(NA_real_, n),
        adduct = adduct,
        charge = rep(1L, n),
        maldi_matrix = rep("fmp10", n),
        rule_class = rule_class,
        rule_source = rep("curated FMP10 panel", n),
        reactive_group = rep(NA_character_, n),
        min_reactive_sites = rep(0L, n),
        matrix_target_groups = rep(NA_character_, n),
        matrix_target_sites = rep(NA_real_, n),
        matrix_target_status = rep("not_checked", n),
        formula = as.character(result$Formula),
        formula_status = rep("not_checked", n),
        neutral_mass = expected_mz,
        metabolite_ids = as.character(result$Isomers),
        isomer_ids = as.character(result$Isomers_IDs),
        inchikeys = inchikeys,
        metabolite_names = as.character(result$IsomerNames),
        ramp_ids = ramp_ids,
        row.names = NULL,
        stringsAsFactors = FALSE
    )
    for (extra in intersect(c("feature", "feature_id"), names(result))) {
        out[[extra]] <- result[[extra]]
    }
    out
}


#' Annotates vector of m/z values
#'
#' This function assigns each valid m/z peak with one/multiple metabolite names
#' based on the mass difference between the observed value and the theoretical
#' value documented in the reference database.
#' This function is to be used when dealing with large datasets as a
#' preprocessing step. Users can annotate m/z values first and then subset their
#' data accordingly before loading it into a Bioconductor experiment.
#'
#' @param mzs Vector containing m/z values for annotation.
#' @param db Reference metabolite dataset in the form of a data.frame. SpaMTP
#'   loads versioned reference resources through SpaMTPdb when `db = NULL` and
#'   `index = NULL`.
#' @param index Optional pre-built `spamtp_mz_index` from
#'   [buildMZAnnotationIndex()].
#' @param ppm Mass tolerance in ppm (default 5). Set to zero
#'   for exact numerical matches.
#' @param adducts Optional adduct names/notations; see `adductRules()`. If
#'   `NULL`, use the complete rule space selected from `maldiMatrix`, or all
#'   validated general rules for the selected polarity when no matrix is given.
#' @param polarity Character string defining the ion mode. When `NULL`, infer
#'   it from a supplied index or MALDI matrix profile, otherwise use positive.
#' @param verbose Boolean indicating whether to show the message. If TRUE the
#'   message will be shown, else the message will be suppressed (default = TRUE).
#' @param maldiMatrix Optional MALDI matrix/reagent profile used for automatic
#'   rule selection. The `adducts` argument remains an optional restriction.
#' @param databaseVersion SpaMTPdb/RaMP version used when `db = NULL`.
#' @param databaseSource Database source used when `db = NULL`; see
#'   [loadSpaMTPDatabase()].
#' @param databaseLocalDir Optional staged SpaMTPdb resource directory.
#' @param offline Logical; if `TRUE`, use only staged local files or a verified
#'   local `BiocFileCache` when `db = NULL` (default = `FALSE`).
#' @param ... Additional indexed annotation/scoring arguments passed to
#'   `annotateTable()`, such as `rules`, `ms1Spectrum`, or `includeComplex`.
#'
#' @returns A data.frame containing all successfully annotated m/z values, with
#'   their corresponding annotation.
#' @export
#'
#' @examples
#' data(spamtp_example)
#' annotateBigData(c(149.04445, 181.07066),
#'     db = spamtp_example$metabolites,
#'     adducts = "M+H", ppm = 5, verbose = FALSE
#' )
annotateBigData <- function(
    mzs, db = NULL, index = NULL, ppm = 5, adducts = NULL,
    polarity = NULL,
    verbose = TRUE, maldiMatrix = NULL,
    databaseVersion = "latest",
    databaseSource = c("auto", "spamtpdb"),
    databaseLocalDir = NULL,
    offline = FALSE, ...
) {
    mz_df <- data.frame(mz = unique(mzs))
    mz_df$row_id <- seq_along(mz_df[["mz"]])
    mz_df <- mz_df[c("row_id", "mz")]

    annotations <- annotateTable(
        mz_df,
        db = db, index = index, ppm = ppm, adducts = adducts,
        polarity = polarity, verbose = verbose,
        maldiMatrix = maldiMatrix, databaseVersion = databaseVersion,
        databaseSource = match.arg(databaseSource),
        databaseLocalDir = databaseLocalDir, offline = offline, ...
    )

    result_df <- annotations %>%
        dplyr::group_by(.data$observed_mz) %>%
        dplyr::summarise(
            all_IsomerNames = paste(.data$metabolite_names, collapse = "; "),
            all_Isomers = paste(.data$metabolite_ids, collapse = "; "),
            all_Isomers_IDs = paste(.data$isomer_ids, collapse = "; "),
            all_Adducts = paste(unique(.data$adduct), collapse = "; "),
            all_Formulas = paste(unique(.data$formula), collapse = "; "),
            all_Errors = paste(round(.data$ppm_error, 4), collapse = "; "),
            all_Scores = paste(round(.data$score, 4), collapse = "; "),
            all_Ramp_IDs = paste(
                unique(.data$ramp_ids[!is.na(.data$ramp_ids)]),
                collapse = "; "
            )
        )

    result_df <- data.frame(result_df)
    result_df$mz_names <- if (nrow(result_df)) {
        paste0("mz-", result_df$observed_mz)
    } else {
        character()
    }
    result_df$present <- rep(TRUE, nrow(result_df))
    rownames(result_df) <- seq_len(nrow(result_df))
    return(result_df)
}
