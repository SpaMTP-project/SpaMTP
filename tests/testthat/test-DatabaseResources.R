test_that("custom database resources can be used without a Hub lookup", {
    example_database <- list(
        ramp_db_metadata = list(ramp_version = "example")
    )
    database <- loadSpaMTPDatabase(
        "ramp_db_metadata",
        database = example_database,
        refresh = TRUE
    )

    expect_named(database, "ramp_db_metadata")
    expect_type(database$ramp_db_metadata, "list")
    expect_identical(database$ramp_db_metadata$ramp_version, "example")
})

test_that("SpaMTPdb resources load from an offline staging directory", {
    skip_if_not_installed("SpaMTPdb")
    staging <- tempfile("spamtpdb-")
    dir.create(staging)
    on.exit(unlink(staging, recursive = TRUE), add = TRUE)
    fixture <- list(ramp_version = "3.0.7")
    saveRDS(fixture, file.path(staging, "ramp_db_metadata.rds"))

    database <- loadSpaMTPDatabase(
        "ramp_db_metadata",
        source = "spamtpdb",
        localDir = staging,
        offline = TRUE,
        refresh = TRUE,
        verify = FALSE
    )

    expect_identical(database$ramp_db_metadata$ramp_version, "3.0.7")
    expect_identical(
        attr(database$ramp_db_metadata, "spamtp_database")$source,
        "spamtpdb"
    )
})

test_that("custom resource bundles are validated and subset", {
    custom <- list(
        chem_props = data.frame(exactmass = 100),
        pathway = data.frame(pathwayRampId = "RAMP_P_1")
    )

    selected <- SpaMTP:::.spamtp_db_bundle("chem_props", database = custom)
    expect_named(selected, "chem_props")
    expect_equal(selected$chem_props$exactmass, 100)

    expect_error(
        SpaMTP:::.spamtp_db_bundle("source_df", database = custom),
        "missing resource"
    )
})

test_that("database registry reports canonical resource names", {
    skip_if_not_installed("SpaMTPdb")
    registry <- spaMTPDatabaseInfo()
    expect_true(is.data.frame(registry) || methods::is(registry, "DataFrame"))
    expect_true("resource" %in% names(registry))
    expect_true(all(
        c("chem_props", "source_df", "analytehaspathway", "pathway") %in%
            registry$resource
    ))
})

test_that("database resource loader passes camelCase localDir to SpaMTPdb", {
    skip_if_not_installed("SpaMTPdb")
    captured <- NULL
    testthat::local_mocked_bindings(
        spaMTPdbResource = function(resource, version = "latest", localDir = NULL,
                                    hub = NULL, offline = FALSE, metadata = FALSE,
                                    verify = TRUE, ...) {
            if (isTRUE(metadata)) {
                return(S4Vectors::DataFrame(
                    resource = resource, version = "3.0.7",
                    md5 = "abc", bytes = 10,
                    location_prefix = "https://example.invalid/",
                    rdata_path = "ramp_db_metadata.rds"
                ))
            }
            captured <<- list(resource = resource, version = version, localDir = localDir)
            list(ramp_version = "3.0.7")
        },
        .package = "SpaMTPdb"
    )
    out <- loadSpaMTPDatabase(
        "ramp_db_metadata",
        localDir = "/tmp/fake-local-dir",
        offline = TRUE,
        refresh = TRUE,
        verify = FALSE
    )
    expect_identical(captured$localDir, "/tmp/fake-local-dir")
    expect_identical(out$ramp_db_metadata$ramp_version, "3.0.7")
})

test_that("cache keys follow configured directories and verification requirements", {
    paths <- c(tempfile("spamtpdb-a-"), tempfile("spamtpdb-b-"))
    for (path in paths) dir.create(path)
    on.exit(unlink(paths, recursive = TRUE), add = TRUE)
    for (i in seq_along(paths)) {
        saveRDS(
            list(label = paste0("synthetic-", i)),
            file.path(paths[i], "ramp_db_metadata.rds")
        )
    }
    withr::local_options(list(SpaMTPdb.resource_dir = paths[1]))
    first <- loadSpaMTPDatabase("ramp_db_metadata", offline = TRUE, verify = FALSE)
    options(SpaMTPdb.resource_dir = paths[2])
    second <- loadSpaMTPDatabase("ramp_db_metadata", offline = TRUE, verify = FALSE)
    expect_identical(first$ramp_db_metadata$label, "synthetic-1")
    expect_identical(second$ramp_db_metadata$label, "synthetic-2")
    expect_false(attr(second$ramp_db_metadata, "spamtp_database")$verify_local)
    expect_error(loadSpaMTPDatabase("ramp_db_metadata", offline = TRUE), "MD5")
    expect_error(
        loadSpaMTPDatabase("ramp_db_metadata", offline = TRUE, verify = NA),
        "TRUE or FALSE"
    )
})

test_that("the native companion example works with the software annotation engine", {
    skip_if_not_installed("SpaMTPData", "0.99.1")
    object <- SpaMTPData::spaMTPExampleData()
    before <- intersect(c("Seurat", "SeuratObject"), loadedNamespaces())
    object <- normalizeSMData(object, "LogNormalize", verbose = FALSE)
    object <- runMetabolicPCA(object, npcs = 2, assayName = "logcounts")
    expect_true("pca" %in% SingleCellExperiment::reducedDimNames(object))
    database <- data.frame(
        id = "demo-2HG", name = "2HG", formula = "C5H8O5",
        exactmass = 148.037173366
    )
    index <- buildMZAnnotationIndex(database, adducts = "M+H")
    result <- annotateSM(object,
        index = index, adducts = "M+H",
        returnOnlyAnnotated = FALSE, verbose = FALSE
    )
    expect_identical(dim(result), dim(object))
    expect_identical(SummarizedExperiment::rowData(result)$all_IsomerNames[1], "2HG")
    expect_identical(
        SingleCellExperiment::altExp(result, "transcriptome"),
        SingleCellExperiment::altExp(object, "transcriptome")
    )
    expect_identical(spaMTPDatabaseInfo(), SpaMTPdb::spaMTPdbResources())
    expect_identical(intersect(c("Seurat", "SeuratObject"), loadedNamespaces()), before)
})

test_that("loadSpaMTPData sanitises historical Seurat conversion artefacts offline", {
    counts <- matrix(
        1:12, nrow = 3,
        dimnames = list(paste0("mz-", 1:3), paste0("spot", 1:4))
    )
    rna_counts <- matrix(
        1:8, nrow = 2,
        dimnames = list(c("Penk", "Tac1"), paste0("spot", 1:4))
    )
    synthetic <- SpatialExperiment::SpatialExperiment(
        assays = list(
            counts = counts,
            data = log1p(counts),
            scale.data = t(scale(t(counts)))
        ),
        rowData = S4Vectors::DataFrame(
            raw_mz = c(100.1, 200.2, 300.3),
            vf_vst_counts.mean = c(1, 2, 3),
            var.features = c(TRUE, FALSE, TRUE),
            var.features.rank = c(1L, NA_integer_, 2L)
        ),
        colData = S4Vectors::DataFrame(
            sample_id = rep("SeuratProject", 4),
            orig.ident = rep("SeuratProject", 4),
            nCount_Spatial = colSums(counts),
            nFeature_Spatial = colSums(counts > 0),
            seurat_clusters = factor(c(1, 1, 2, 2)),
            RegionLoupe = c("CP", "CP", "ACB", "ACB")
        ),
        spatialCoords = cbind(x = 1:4, y = c(1, 2, 1, 2))
    )
    SingleCellExperiment::mainExpName(synthetic) <- "SPM"
    rna <- SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = rna_counts, data = log1p(rna_counts)),
        rowData = S4Vectors::DataFrame(
            symbol = c("Penk", "Tac1"),
            vf_vst_counts.variance = c(0.5, 0.8)
        ),
        colData = S4Vectors::DataFrame(
            orig.ident = rep("SeuratProject", 4),
            nCount_SPT = colSums(rna_counts),
            nFeature_SPT = colSums(rna_counts > 0)
        )
    )
    SingleCellExperiment::mainExpName(rna) <- "SPT"
    S4Vectors::metadata(rna)$source_assay <- "SPT"
    SingleCellExperiment::altExp(synthetic, "SPT") <- rna
    S4Vectors::metadata(synthetic)$seurat_interoperability <- list(primary_assay = "Spatial")
    S4Vectors::metadata(synthetic)$SpaMTPData <- list(
        resource = "mouse_brain_dhb_striatum", version = "1.1.0"
    )

    cleaned <- SpaMTP:::.sanitizeExperimentMetadata(
        synthetic, sampleLabel = "mouse_brain_dhb_striatum"
    )
    expect_identical(SummarizedExperiment::assayNames(cleaned), "counts")
    expect_null(SingleCellExperiment::mainExpName(cleaned))
    expect_false("seurat_interoperability" %in% names(S4Vectors::metadata(cleaned)))
    expect_identical(SingleCellExperiment::altExpNames(cleaned), "transcriptome")
    cd_cols <- colnames(SummarizedExperiment::colData(cleaned))
    expect_false(any(c(
        "orig.ident", "nCount_Spatial", "nFeature_Spatial", "seurat_clusters"
    ) %in% cd_cols))
    expect_identical(
        cleaned$sample_id,
        rep("mouse_brain_dhb_striatum", 4)
    )
    expect_identical(cleaned$RegionLoupe, c("CP", "CP", "ACB", "ACB"))
    rd_cols <- colnames(SummarizedExperiment::rowData(cleaned))
    expect_equal(SummarizedExperiment::rowData(cleaned)$mz, c(100.1, 200.2, 300.3))
    expect_false(any(grepl("^(vf_vst_|var\\.features)", rd_cols)))
    cleaned_rna <- SingleCellExperiment::altExp(cleaned, "transcriptome")
    expect_null(SingleCellExperiment::mainExpName(cleaned_rna))
    expect_false("source_assay" %in% names(S4Vectors::metadata(cleaned_rna)))
    expect_identical(SummarizedExperiment::assayNames(cleaned_rna), "counts")
    expect_equal(ncol(SummarizedExperiment::colData(cleaned_rna)), 0L)
    expect_identical(
        colnames(SummarizedExperiment::rowData(cleaned_rna)), "symbol"
    )
    expect_identical(
        S4Vectors::metadata(cleaned)$SpaMTPData$resource,
        "mouse_brain_dhb_striatum"
    )

    skip_if_not_installed("SpaMTPData")
    testthat::local_mocked_bindings(
        spaMTPData = function(resource, metadata = FALSE, ...) {
            if (isTRUE(metadata)) {
                return(data.frame(resource = resource, version = "1.1.0"))
            }
            synthetic
        },
        .package = "SpaMTPData"
    )
    meta <- loadSpaMTPData("mouse_brain_dhb_striatum", metadata = TRUE)
    expect_identical(meta$resource, "mouse_brain_dhb_striatum")
    loaded <- loadSpaMTPData("mouse_brain_dhb_striatum", version = "1.1.0")
    expect_identical(loaded, cleaned)

    expect_error(
        loadSpaMTPData("mouse_brain_dhb_striatum", localDir = 3),
        "localDir must be NULL or one non-empty directory path."
    )
    expect_error(
        loadSpaMTPData("mouse_brain_dhb_striatum", localDir = ""),
        "localDir must be NULL or one non-empty directory path."
    )
    expect_error(
        loadSpaMTPData("mouse_brain_dhb_striatum", localDir = "/a", local_dir = "/b"),
        "Conflicting 'localDir' and legacy 'local_dir'"
    )
})

test_that("database resource loader normalises 'latest', validates configured dirs, and gives actionable errors", {
    expect_error(
        loadSpaMTPDatabase("chem_prop"),
        "Unknown SpaMTP database resource\\(s\\): chem_prop\\. Valid resources:.*chem_props"
    )

    withr::with_options(list(SpaMTPdb.cache_dir = "", SpaMTPdb.resource_dir = ""), {
        expect_null(SpaMTP:::.spamtp_configured_option_dir("SpaMTPdb.cache_dir"))
        expect_null(SpaMTP:::.spamtp_configured_option_dir("SpaMTPdb.resource_dir"))
    })
    withr::with_options(list(SpaMTPdb.cache_dir = "   "), {
        expect_error(
            loadSpaMTPDatabase("ramp_db_metadata", offline = TRUE),
            "Option 'SpaMTPdb.cache_dir'"
        )
    })
    withr::with_options(list(SpaMTPdb.resource_dir = NA_character_), {
        expect_error(
            loadSpaMTPDatabase("ramp_db_metadata", offline = TRUE),
            "Option 'SpaMTPdb.resource_dir'"
        )
    })

    missing_dir <- tempfile("spamtpdb-missing-")
    withr::with_options(list(SpaMTPdb.resource_dir = missing_dir), {
        expect_error(
            loadSpaMTPDatabase("ramp_db_metadata", offline = TRUE),
            "Configured SpaMTPdb\\.resource_dir does not exist"
        )
    })
    withr::with_envvar(c(SPAMTPDB_RESOURCE_DIR = missing_dir), {
        withr::with_options(list(SpaMTPdb.resource_dir = NULL), {
            expect_error(
                loadSpaMTPDatabase("ramp_db_metadata", offline = TRUE),
                "Configured SPAMTPDB_RESOURCE_DIR does not exist"
            )
        })
    })

    skip_if_not_installed("SpaMTPdb")
    fetch_count <- 0L
    cache_env <- asNamespace("SpaMTP")$.spamtp_db_cache
    old_entries <- as.list(cache_env, all.names = TRUE)
    rm(list = ls(cache_env, all.names = TRUE), envir = cache_env)
    on.exit({
        rm(list = ls(cache_env, all.names = TRUE), envir = cache_env)
        list2env(old_entries, envir = cache_env)
    }, add = TRUE)

    testthat::local_mocked_bindings(
        spaMTPdbVersion = function() "3.0.7",
        spaMTPdbResource = function(resource, version = "latest", metadata = FALSE, ...) {
            if (isTRUE(metadata)) {
                return(S4Vectors::DataFrame(
                    resource = resource, version = "3.0.7",
                    md5 = "abc", bytes = 10,
                    location_prefix = "https://example.invalid/",
                    rdata_path = "ramp_db_metadata.rds"
                ))
            }
            fetch_count <<- fetch_count + 1L
            list(ramp_version = "3.0.7")
        },
        .package = "SpaMTPdb"
    )
    withr::with_envvar(c(SPAMTPDB_RESOURCE_DIR = ""), {
        withr::with_options(list(SpaMTPdb.resource_dir = NULL), {
            r1 <- loadSpaMTPDatabase("ramp_db_metadata", version = "latest")
            r2 <- loadSpaMTPDatabase("ramp_db_metadata", version = "3.0.7")
            expect_equal(fetch_count, 1L)
            expect_identical(r1$ramp_db_metadata, r2$ramp_db_metadata)
        })
    })

    # Offline cache miss and network download failure wrap into actionable messages
    testthat::local_mocked_bindings(
        spaMTPdbVersion = function() "3.0.7",
        spaMTPdbResource = function(resource, offline = FALSE, ...) {
            if (isTRUE(offline)) {
                stop("Resource 'chem_props' is not present in the configured local directory or verified cache and offline = TRUE.")
            }
            stop("Failed to download verified SpaMTPdb resource 'chem_props' after 3 attempt(s): Could not resolve host: zenodo.org")
        },
        .package = "SpaMTPdb"
    )
    withr::with_envvar(c(SPAMTPDB_RESOURCE_DIR = ""), {
        withr::with_options(list(SpaMTPdb.resource_dir = NULL), {
            expect_error(
                loadSpaMTPDatabase("chem_props", offline = TRUE, refresh = TRUE),
                "prefetchSpaMTPdb.*databaseLocalDir"
            )
            expect_error(
                loadSpaMTPDatabase("chem_props", offline = FALSE, refresh = TRUE),
                "prefetchSpaMTPdb.*offline = TRUE"
            )
        })
    })

    skip_if_not_installed("SpaMTPData")
    expect_error(
        loadSpaMTPData("definitely_unknown_resource_xyz"),
        "SpaMTPData::spaMTPDataResources\\(\\)"
    )
})
