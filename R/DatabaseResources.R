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
    resources <- tolower(trimws(as.character(resources)))
    resources <- unique(resources[nzchar(resources)])
    unknown <- setdiff(resources, names(.spamtp_db_legacy_names))
    if (length(unknown)) {
        stop(
            "Unknown SpaMTP database resource(s): ",
            paste(unknown, collapse = ", "), ".",
            call. = FALSE
        )
    }
    resources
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
    if (is.null(localDir)) {
        configured <- getOption("SpaMTPdb.resource_dir", "")
        if (!nzchar(configured)) configured <- Sys.getenv("SPAMTPDB_RESOURCE_DIR", "")
        if (nzchar(configured)) localDir <- configured
    }
    key <- .spamtp_db_cache_key(resource, version, source, localDir, verify)
    if (!isTRUE(refresh) && exists(key, envir = .spamtp_db_cache, inherits = FALSE)) {
        return(get(key, envir = .spamtp_db_cache, inherits = FALSE))
    }

    if (!requireNamespace("SpaMTPdb", quietly = TRUE)) {
        stop(
            "Loading versioned annotation resources requires the SpaMTPdb package. ",
            "Install SpaMTPdb or supply a named custom database bundle.",
            call. = FALSE
        )
    }

    value <- SpaMTPdb::spaMTPdbResource(
        resource = resource,
        version = version,
        local_dir = localDir,
        hub = hub,
        offline = offline,
        verify = verify
    )
    resource_metadata <- SpaMTPdb::spaMTPdbResource(
        resource = resource,
        version = version,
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
        local_dir = localDir,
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
#' @return A data frame describing resources in SpaMTPdb.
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
#' @param localDir Optional staged resource directory passed as `local_dir`.
#' @param hub Optional pre-created `ExperimentHub` object.
#' @param metadata Return only the registry row without loading the resource.
#' @param offline Use local files or verified cache only.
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
    verify = TRUE,
    ...
) {
    if (!requireNamespace("SpaMTPData", quietly = TRUE)) {
        stop(
            "Loading experimental resources requires the SpaMTPData package. ",
            "Install it with BiocManager::install(\"SpaMTPData\").",
            call. = FALSE
        )
    }
    if (!is.logical(verify) || length(verify) != 1L || is.na(verify)) {
        stop("verify must be TRUE or FALSE.", call. = FALSE)
    }
    args <- list(
        resource = resource,
        version = version,
        local_dir = localDir,
        offline = offline
    )
    if (!is.null(hub)) args$hub <- hub
    if (isTRUE(metadata)) args$metadata <- TRUE
    if (!isTRUE(verify)) args$verify <- verify
    value <- do.call(SpaMTPData::spaMTPData, c(args, list(...)))
    if (isTRUE(metadata)) return(value)
    .sanitizeExperimentMetadata(value, sampleLabel = as.character(resource)[[1L]])
}
