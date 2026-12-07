.spamtp_db_cache <- new.env(parent = emptyenv())

.spamtp_db_legacy_names <- c(
    chem_props = "chem_props",
    source_df = "source_df",
    analyte = "analyte",
    analytehaspathway = "analytehaspathway",
    pathway = "pathway",
    ramp_db_metadata = "ramp_db_metadata",
    ramp_hmdb = "RAMP_hmdb",
    ramp_kegg = "RAMP_kegg",
    ramp_reactome = "RAMP_Reactome",
    ramp_wikipathway = "RAMP_wikipathway",
    hmdb_db = "HMDB_db",
    chebi_db = "Chebi_db",
    lipidmaps_db = "Lipidmaps_db",
    gnps_db = "GNPS_db",
    filtered_fmp10 = "filtered_fmp10"
)

# Structure features are intentionally separate from the pruned chemical table.
.spamtp_db_legacy_names <- c(
    .spamtp_db_legacy_names,
    smiles_features = "smiles_features"
)

.spamtp_db_normalise_resources <- function(resources) {
    valid <- names(.spamtp_db_legacy_names)
    if (is.null(resources) || !length(resources)) {
        stop(
            "resources must name at least one valid SpaMTP database resource. ",
            "Valid resources: ", paste(valid, collapse = ", "), ".",
            call. = FALSE
        )
    }
    resources <- tolower(trimws(as.character(resources)))
    resources <- unique(resources[!is.na(resources) & nzchar(resources)])
    if (!length(resources)) {
        stop(
            "resources must name at least one valid SpaMTP database resource. ",
            "Valid resources: ", paste(valid, collapse = ", "), ".",
            call. = FALSE
        )
    }
    unknown <- setdiff(resources, valid)
    if (length(unknown)) {
        stop(
            "Unknown SpaMTP database resource(s): ",
            paste(unknown, collapse = ", "),
            ". Valid resources: ",
            paste(valid, collapse = ", "), ".",
            call. = FALSE
        )
    }
    resources
}

.spamtp_configured_option_dir <- function(option_name) {
    val <- getOption(option_name)
    if (is.null(val)) return(NULL)
    if (!is.character(val) || length(val) != 1L || is.na(val)) {
        stop(
            "Option '", option_name,
            "' must be NULL or one character string.",
            call. = FALSE
        )
    }
    if (!nzchar(val)) return(NULL)
    if (!nzchar(trimws(val))) {
        stop(
            "Option '", option_name,
            "' must not be whitespace-only.",
            call. = FALSE
        )
    }
    val
}

.spamtp_wrap_db_error <- function(err, resource, version, effective_local, offline) {
    msg <- conditionMessage(err)
    opt_c <- getOption("SpaMTPdb.cache_dir")
    env_c <- trimws(Sys.getenv("SPAMTPDB_CACHE_DIR", ""))
    cache_dir_display <- if (is.character(opt_c) && length(opt_c) == 1L &&
        !is.na(opt_c) && nzchar(trimws(opt_c))) {
        opt_c
    } else if (nzchar(env_c)) {
        env_c
    } else {
        tools::R_user_dir("SpaMTPdb", which = "cache")
    }

    if (isTRUE(offline) &&
        grepl(
            "not present in the configured local directory or verified cache",
            msg,
            fixed = TRUE
        )) {
        local_desc <- if (!is.null(effective_local)) {
            paste(c("localDir '", effective_local, "' or "), collapse = "")
        } else {
            ""
        }
        stop(
            "SpaMTPdb resource '", resource, "' (version ", version,
            ") was not found in ", local_desc,
            "cache directory '", cache_dir_display,
            "' with offline = TRUE. ",
            "Prefetch resources on a networked machine with ",
            "SpaMTPdb::prefetchSpaMTPdb() (or loadSpaMTPDatabase()), ",
            "or point localDir / databaseLocalDir to staged .rds files.",
            call. = FALSE
        )
    }

    if (grepl(
        "Failed to download|Could not resolve host|Connection refused|Failed to connect|Timeout was reached|Network is unreachable|SSL connect error|AnnotationHub could not provide|bfcdownload|BiocFileCache",
        msg,
        ignore.case = TRUE
    )) {
        clean_reason <- gsub("[[:space:]]+", " ", trimws(msg))
        if (nchar(clean_reason) > 240L) {
            clean_reason <- paste(
                c(substr(clean_reason, 1L, 237L), "..."),
                collapse = ""
            )
        }
        stop(
            "Could not retrieve SpaMTPdb resource '", resource,
            "' (version ", version, "; cache directory '", cache_dir_display,
            "'): ", clean_reason,
            " For offline or compute-node execution, prefetch resources while online ",
            "(e.g. SpaMTPdb::prefetchSpaMTPdb() or loadSpaMTPDatabase()), ",
            "stage .rds files via localDir / databaseLocalDir, ",
            "set offline = TRUE when already cached, or supply a custom db/index.",
            call. = FALSE
        )
    }

    stop(msg, call. = FALSE)
}

.spamtp_db_cache_key <- function(resource, version, source, localDir, verify) {
    local_key <- if (is.null(localDir)) {
        "<default>"
    } else {
        normalizePath(localDir, mustWork = FALSE)
    }
    paste(
        resource,
        version %||% "latest",
        source,
        local_key,
        verify,
        sep = "\r"
    )
}

.spamtp_db_label <- function(value, fallback = "user-supplied database") {
    metadata <- attr(value, "spamtp_database", exact = TRUE)
    if (!is.list(metadata)) {
        return(fallback)
    }
    version <- metadata$version %||% "unknown"
    paste0(
        metadata$source %||% "SpaMTP",
        " RaMP ",
        version,
        " ",
        metadata$resource
    )
}

.spamtp_db_resource <- function(
    resource,
    version = "latest",
    source = c("auto", "spamtpdb"),
    localDir = NULL,
    hub = NULL,
    offline = FALSE,
    refresh = FALSE,
    verify = TRUE
) {
    resource <- .spamtp_db_normalise_resources(resource)
    if (length(resource) != 1L) {
        stop(
            "resource must identify exactly one database resource.",
            call. = FALSE
        )
    }
    source <- match.arg(source)
    if (!is.logical(verify) || length(verify) != 1L || is.na(verify)) {
        stop("verify must be TRUE or FALSE.", call. = FALSE)
    }
    if (!is.null(version) &&
        (!is.character(version) || length(version) != 1L ||
            is.na(version) || !nzchar(trimws(version)))) {
        stop(
            "version must be a single non-empty character string or 'latest'.",
            call. = FALSE
        )
    }
    if (!is.null(localDir) &&
        (!is.character(localDir) || length(localDir) != 1L ||
            is.na(localDir) || !nzchar(trimws(localDir)))) {
        stop("localDir must be NULL or one non-empty directory path.", call. = FALSE)
    }
    .spamtp_configured_option_dir("SpaMTPdb.cache_dir")
    effective_local <- localDir
    if (is.null(effective_local)) {
        configured <- .spamtp_configured_option_dir("SpaMTPdb.resource_dir")
        if (!is.null(configured)) {
            if (!dir.exists(configured)) {
                stop(
                    "Configured SpaMTPdb.resource_dir does not exist: ",
                    configured,
                    call. = FALSE
                )
            }
            effective_local <- configured
        } else {
            env_dir <- trimws(Sys.getenv("SPAMTPDB_RESOURCE_DIR", ""))
            if (nzchar(env_dir)) {
                if (!dir.exists(env_dir)) {
                    stop(
                        "Configured SPAMTPDB_RESOURCE_DIR does not exist: ",
                        env_dir,
                        call. = FALSE
                    )
                }
                effective_local <- env_dir
            }
        }
    }

    if (!requireNamespace("SpaMTPdb", quietly = TRUE)) {
        stop(
            "Loading versioned annotation resources requires the SpaMTPdb package. ",
            "Install SpaMTPdb or supply a named custom database bundle.",
            call. = FALSE
        )
    }

    resolved_version <- if (is.null(version) || identical(version, "latest")) {
        avail_versions <- tryCatch(
            SpaMTPdb::spaMTPdbVersion(),
            error = function(e) character()
        )
        if (length(avail_versions)) as.character(avail_versions[[1L]]) else "latest"
    } else {
        as.character(version[[1L]])
    }

    key <- .spamtp_db_cache_key(
        resource, resolved_version, source, effective_local, verify
    )
    if (!isTRUE(refresh) && exists(key, envir = .spamtp_db_cache, inherits = FALSE)) {
        return(get(key, envir = .spamtp_db_cache, inherits = FALSE))
    }

    value <- tryCatch(
        SpaMTPdb::spaMTPdbResource(
            resource = resource,
            version = resolved_version,
            localDir = localDir,
            hub = hub,
            offline = offline,
            verify = verify
        ),
        error = function(e) {
            .spamtp_wrap_db_error(
                e,
                resource = resource,
                version = resolved_version,
                effective_local = effective_local,
                offline = offline
            )
        }
    )
    resource_metadata <- SpaMTPdb::spaMTPdbResource(
        resource = resource,
        version = resolved_version,
        metadata = TRUE
    )

    attr(value, "spamtp_database") <- list(
        resource = resource,
        version = as.character(resource_metadata$version[[1L]]),
        source = "spamtpdb",
        expected_md5 = as.character(resource_metadata$md5[[1L]]),
        expected_bytes = as.numeric(resource_metadata$bytes[[1L]]),
        source_url = paste0(
            resource_metadata$location_prefix[[1L]],
            resource_metadata$rdata_path[[1L]]
        ),
        local_dir = effective_local,
        offline = offline,
        verify_local = verify
    )
    assign(key, value, envir = .spamtp_db_cache)
    value
}

.spamtp_db_bundle <- function(
    resources,
    database = NULL,
    version = "latest",
    source = c("auto", "spamtpdb"),
    localDir = NULL,
    hub = NULL,
    offline = FALSE,
    refresh = FALSE,
    verify = TRUE
) {
    resources <- .spamtp_db_normalise_resources(resources)
    source <- match.arg(source)
    if (!is.null(database)) {
        if (!is.list(database) || is.data.frame(database) || is.null(names(database))) {
            stop(
                "database must be a named list of SpaMTP database resources.",
                call. = FALSE
            )
        }
        missing <- setdiff(resources, tolower(names(database)))
        if (length(missing)) {
            stop(
                "database is missing resource(s): ", paste(missing, collapse = ", "),
                ".",
                call. = FALSE
            )
        }
        names(database) <- tolower(names(database))
        values <- lapply(resources, function(resource) {
            database[[resource]]
        })
        return(stats::setNames(values, resources))
    }

    values <- lapply(resources, function(resource) {
        .spamtp_db_resource(
            resource = resource,
            version = version,
            source = source,
            localDir = localDir,
            hub = hub,
            offline = offline,
            refresh = refresh,
            verify = verify
        )
    })
    stats::setNames(values, resources)
}

#' Load versioned SpaMTP annotation resources
#'
#' Loads a coherent group of annotation resources from [SpaMTPdb]. Retrieved
#' resources are cached for the current R session. A named custom bundle can be
#' supplied for offline, testing, or user-curated workflows.
#'
#' @details
#' Exact affected RaMP 3.0.7 topology resources receive a checksum-guarded
#' SpaMTPdb correction for historical interaction-code and direction recycling. Source
#' labels are retained in `source_reaction_type`; the resource attribute
#' `spamtp_interaction_repair` records the correction separately from the
#' original download metadata. Published files are unchanged. See
#' `vignette("Pathway_Database_Integration", package = "SpaMTP")` for provenance
#' and reproducible build instructions.
#'
#' @param resources Character vector of resource names. Use
#'   [spaMTPDatabaseInfo()] to list valid names.
#' @param version SpaMTPdb/RaMP resource version, or `"latest"`.
#' @param source Database source. `"auto"` and `"spamtpdb"` resolve versioned
#'   resources through SpaMTPdb.
#' @param database Optional named list containing the requested resources. When
#'   supplied, no Hub lookup is performed.
#' @param localDir Optional directory containing staged SpaMTPdb `.rds` files.
#' @param hub Optional pre-created `AnnotationHub` object passed to SpaMTPdb.
#' @param offline If `TRUE`, do not query AnnotationHub.
#' @param refresh If `TRUE`, bypass SpaMTP's in-session resource cache.
#' @param verify Verify local resource files against the SpaMTPdb registry.
#'   Defaults to `TRUE`. Set to `FALSE` only for intentional development
#'   fixtures; use `database` for a named custom bundle instead of presenting
#'   modified resources as an official snapshot.
#'
#' @return A named list containing the requested resources.
#' @export
#'
#' @examples
#' data(spamtp_example)
#' db <- spamtp_example$database
#' resources <- loadSpaMTPDatabase("chem_props", database = db, offline = TRUE)
#' resources$chem_props[, c("common_name", "mol_formula", "monoisotop_mass")]
#' example_database <- list(
#'     ramp_db_metadata = list(ramp_version = "example")
#' )
#' database <- loadSpaMTPDatabase(
#'     "ramp_db_metadata",
#'     database = example_database
#' )
#' names(database)
loadSpaMTPDatabase <- function(
    resources = c(
        "chem_props", "source_df", "analyte", "analytehaspathway", "pathway"
    ),
    version = "latest",
    source = c("auto", "spamtpdb"),
    database = NULL,
    localDir = NULL,
    hub = NULL,
    offline = FALSE,
    refresh = FALSE,
    verify = TRUE
) {
    .spamtp_db_bundle(
        resources = resources,
        database = database,
        version = version,
        source = match.arg(source),
        localDir = localDir,
        hub = hub,
        offline = offline,
        refresh = refresh,
        verify = verify
    )
}

#' Inspect SpaMTP database resources
#'
#' @param version Optional SpaMTPdb resource version. `NULL` lists every
#'   available external version.
#'
#' @return A `S4Vectors::DataFrame` describing resources in SpaMTPdb.
#' @export
#'
#' @examples
#' registry <- spaMTPDatabaseInfo(version = "3.0.7")
#' head(registry[, c("resource", "version", "bytes")])
#' spaMTPDatabaseInfo()
spaMTPDatabaseInfo <- function(version = NULL) {
    if (!requireNamespace("SpaMTPdb", quietly = TRUE)) {
        stop(
            "spaMTPDatabaseInfo() requires the SpaMTPdb package.",
            call. = FALSE
        )
    }
    SpaMTPdb::spaMTPdbResources(version = version)
}

.sanitizeExperimentMetadata <- function(object, sampleLabel = NULL) {
    if (!inherits(object, "SummarizedExperiment")) return(object)
    meta <- S4Vectors::metadata(object)
    if (length(meta)) {
        drop_meta <- names(meta) %in% c("seurat_interoperability", "source_assay")
        if (any(drop_meta)) {
            S4Vectors::metadata(object) <- meta[!drop_meta]
        }
    }
    assay_names <- SummarizedExperiment::assayNames(object)
    if ("counts" %in% assay_names) {
        drop_assays <- intersect(c("data", "scale.data"), assay_names)
        for (nm in drop_assays) {
            SummarizedExperiment::assay(object, nm) <- NULL
        }
    }
    for (nm in SummarizedExperiment::assayNames(object)) {
        mat <- SummarizedExperiment::assay(object, nm)
        if (methods::is(mat, "sparseMatrix")) {
            SummarizedExperiment::assay(object, nm) <-
                .compactAssay(mat, maxDensity = 0.5)
        }
    }
    rd <- SummarizedExperiment::rowData(object)
    if (ncol(rd)) {
        if (!"mz" %in% colnames(rd) && "raw_mz" %in% colnames(rd)) {
            rd <- cbind(S4Vectors::DataFrame(mz = rd$raw_mz), rd)
        }
        drop_rd <- grepl(
            "^(vf_vst_|var\\.features(\\.rank)?$|observed_mz\\.[xy]$)",
            colnames(rd)
        )
        if (any(drop_rd)) rd <- rd[, !drop_rd, drop = FALSE]
        SummarizedExperiment::rowData(object) <- rd
    }
    cd <- SummarizedExperiment::colData(object)
    if (ncol(cd)) {
        drop_cd <- grepl(
            "(^|_)orig\\.ident$|(^|_)nCount_|(^|_)nFeature_|^seurat_clusters$",
            colnames(cd)
        )
        if (any(drop_cd)) cd <- cd[, !drop_cd, drop = FALSE]
        if ("sample_id" %in% colnames(cd) && !is.null(sampleLabel)) {
            sid <- as.character(cd$sample_id)
            sid[is.na(sid) | sid == "SeuratProject"] <- sampleLabel
            cd$sample_id <- sid
        }
        SummarizedExperiment::colData(object) <- cd
    }
    if (inherits(object, "SingleCellExperiment")) {
        main_name <- SingleCellExperiment::mainExpName(object)
        if (!is.null(main_name) && main_name %in% c("SPM", "SPT", "Spatial")) {
            SingleCellExperiment::mainExpName(object) <- NULL
        }
        ae_names <- SingleCellExperiment::altExpNames(object)
        for (i in seq_along(ae_names)) {
            child <- SingleCellExperiment::altExp(object, i)
            SingleCellExperiment::altExp(object, i) <-
                .sanitizeExperimentMetadata(child, sampleLabel = NULL)
        }
        if ("SPT" %in% ae_names && !"transcriptome" %in% ae_names) {
            ae_names[ae_names == "SPT"] <- "transcriptome"
            SingleCellExperiment::altExpNames(object) <- ae_names
        }
    }
    object
}

#' Load a versioned SpaMTPData experiment with native Bioconductor naming
#'
#' Retrieves a registered resource through `SpaMTPData::spaMTPData()` and
#' standardises any historical conversion fields on returned Bioconductor
#' containers (for example removing `orig.ident`, `nCount_*` and Seurat `data`
#' duplicates, replacing `"SeuratProject"` `sample_id` placeholders with the
#' resource identifier, and naming the paired RNA alternative experiment
#' `"transcriptome"`). Source files and checksums on disk are unchanged, and
#' `metadata(x)$SpaMTPData` provenance is preserved.
#'
#' @param resource Resource name in `SpaMTPData::spaMTPDataResources()`.
#' @param version Resource release version or `"latest"`.
#' @param localDir Optional staged resource directory.
#' @param hub Optional pre-created `ExperimentHub` object.
#' @param metadata Return only the registry row without loading the resource.
#' @param offline Use local files or verified cache only.
#' @param fallbackUrl Logical; allow fallback download from the published
#'   archive URL when ExperimentHub retrieval is unavailable (default = `TRUE`).
#' @param cacheDir Optional download cache directory path (`NULL` uses the
#'   default `SpaMTPData` user cache directory).
#' @param timeout Download timeout in seconds (default = `1800`).
#' @param retries Maximum download attempts (default = `3L`).
#' @param verify Verify local files against published sizes and MD5 checksums.
#' @param ... Additional arguments passed to `SpaMTPData::spaMTPData()`.
#'
#' @return A `SpatialExperiment` (or other registered resource object), or a
#'   registry row when `metadata = TRUE`.
#' @export
#' @examples
#' if (requireNamespace("SpaMTPData", quietly = TRUE)) {
#'     loadSpaMTPData("mouse_brain_dhb_striatum", metadata = TRUE)
#' }
loadSpaMTPData <- function(
    resource,
    version = "latest",
    localDir = NULL,
    hub = NULL,
    metadata = FALSE,
    offline = FALSE,
    fallbackUrl = TRUE,
    cacheDir = NULL,
    timeout = 1800,
    retries = 3L,
    verify = TRUE,
    ...
) {
    if (missing(resource) || !is.character(resource) || length(resource) != 1L ||
        is.na(resource) || !nzchar(trimws(resource))) {
        stop(
            "resource must be one non-empty resource name; see SpaMTPData::spaMTPDataResources().",
            call. = FALSE
        )
    }
    dots <- list(...)
    if ("local_dir" %in% names(dots)) {
        if (missing(localDir)) {
            localDir <- dots$local_dir
        } else if (!identical(localDir, dots$local_dir)) {
            stop(
                "Conflicting 'localDir' and legacy 'local_dir' arguments supplied to loadSpaMTPData(); use 'localDir' only.",
                call. = FALSE
            )
        }
        dots$local_dir <- NULL
    }
    if ("cache_dir" %in% names(dots)) {
        if (missing(cacheDir)) {
            cacheDir <- dots$cache_dir
        } else if (!identical(cacheDir, dots$cache_dir)) {
            stop(
                "Conflicting 'cacheDir' and legacy 'cache_dir' arguments supplied to loadSpaMTPData(); use 'cacheDir' only.",
                call. = FALSE
            )
        }
        dots$cache_dir <- NULL
    }
    if ("fallback_url" %in% names(dots)) {
        if (missing(fallbackUrl)) {
            fallbackUrl <- dots$fallback_url
        } else if (!identical(fallbackUrl, dots$fallback_url)) {
            stop(
                "Conflicting 'fallbackUrl' and legacy 'fallback_url' arguments supplied to loadSpaMTPData(); use 'fallbackUrl' only.",
                call. = FALSE
            )
        }
        dots$fallback_url <- NULL
    }

    if (!is.logical(verify) || length(verify) != 1L || is.na(verify)) {
        stop("verify must be TRUE or FALSE.", call. = FALSE)
    }
    if (!is.logical(fallbackUrl) || length(fallbackUrl) != 1L || is.na(fallbackUrl)) {
        stop("fallbackUrl must be TRUE or FALSE.", call. = FALSE)
    }
    if (!is.null(localDir) &&
        (!is.character(localDir) || length(localDir) != 1L ||
            is.na(localDir) || !nzchar(trimws(localDir)))) {
        stop("localDir must be NULL or one non-empty directory path.", call. = FALSE)
    }
    if (!is.null(cacheDir) &&
        (!is.character(cacheDir) || length(cacheDir) != 1L ||
            is.na(cacheDir) || !nzchar(trimws(cacheDir)))) {
        stop("cacheDir must be NULL or one non-empty directory path.", call. = FALSE)
    }
    if (!is.numeric(timeout) || length(timeout) != 1L || !is.finite(timeout) || timeout <= 0) {
        stop("timeout must be a single positive finite number.", call. = FALSE)
    }
    if (!is.numeric(retries) || length(retries) != 1L || !is.finite(retries) ||
        retries < 1 || retries != floor(retries)) {
        stop("retries must be a positive integer.", call. = FALSE)
    }
    if (!requireNamespace("SpaMTPData", quietly = TRUE)) {
        stop(
            "Loading experimental resources requires the SpaMTPData package. ",
            "Install it with BiocManager::install(\"SpaMTPData\").",
            call. = FALSE
        )
    }

    target_formals <- names(formals(SpaMTPData::spaMTPData))
    has_dots <- "..." %in% target_formals
    local_arg <- if ("localDir" %in% target_formals) "localDir" else "local_dir"
    cache_arg <- if ("cacheDir" %in% target_formals) "cacheDir" else "cache_dir"
    fallback_arg <- if ("fallbackUrl" %in% target_formals) "fallbackUrl" else "fallback_url"

    args <- list(
        resource = resource,
        version = version
    )
    if (local_arg %in% target_formals || has_dots) {
        args[local_arg] <- list(localDir)
    }
    if ("offline" %in% target_formals || has_dots) {
        args$offline <- offline
    }
    if (!is.null(hub) && ("hub" %in% target_formals || has_dots)) {
        args$hub <- hub
    }
    if (isTRUE(metadata) && ("metadata" %in% target_formals || has_dots)) {
        args$metadata <- TRUE
    }
    if (!is.null(cacheDir) && (cache_arg %in% target_formals || has_dots)) {
        args[[cache_arg]] <- cacheDir
    }
    if ((fallback_arg %in% target_formals) || (!isTRUE(fallbackUrl) && has_dots)) {
        args[[fallback_arg]] <- fallbackUrl
    }
    if (("timeout" %in% target_formals) || (!identical(as.numeric(timeout), 1800) && has_dots)) {
        args$timeout <- timeout
    }
    if (("retries" %in% target_formals) || (!identical(as.integer(retries), 3L) && has_dots)) {
        args$retries <- as.integer(retries)
    }
    if (!isTRUE(verify) && ("verify" %in% target_formals || has_dots)) {
        args$verify <- verify
    }
    value <- tryCatch(
        do.call(SpaMTPData::spaMTPData, c(args, dots)),
        error = function(e) {
            msg <- gsub(
                "(?<!SpaMTPData::)spaMTPDataResources\\(\\)",
                "SpaMTPData::spaMTPDataResources()",
                conditionMessage(e),
                perl = TRUE
            )
            if (grepl("Unknown SpaMTPData resource", msg, fixed = TRUE) &&
                !grepl("Valid resources:", msg, fixed = TRUE)) {
                avail <- tryCatch(
                    unique(as.character(
                        SpaMTPData::spaMTPDataResources(version = version)$resource
                    )),
                    error = function(err) character()
                )
                avail <- avail[!is.na(avail) & nzchar(avail)]
                if (length(avail)) {
                    stop(
                        msg, " Valid resources: ",
                        paste(avail, collapse = ", "), ".",
                        call. = FALSE
                    )
                }
            }
            stop(msg, call. = FALSE)
        }
    )
    if (isTRUE(metadata)) return(value)
    .sanitizeExperimentMetadata(value, sampleLabel = as.character(resource)[[1L]])
}
