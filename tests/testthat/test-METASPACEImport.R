mock_metaspace_client <- function() {
    client <- metaspaceClient(useCache = FALSE)
    annotation <- list(sumFormula = "C6H12O6", adduct = "+H", mz = 181.070664,
        msmScore = 0.9, fdrLevel = 0.1, rhoSpatial = 0.9, rhoSpectral = 0.9,
        rhoChaos = 0.9, offSample = FALSE, possibleCompounds = list(list(name = "hexose")),
        isotopeImages = list(
            list(mz = 181.070664, url = "https://example.invalid/image.png", minIntensity = 0, maxIntensity = 100),
            list(mz = 182.074019, url = NULL, minIntensity = 0, maxIntensity = 10)))
    second <- annotation
    second$mz <- 181.070665
    second$isotopeImages[[1]]$url <- NULL
    second$rhoSpectral <- NULL
    environment(client$get_results)$query_graphql <- function(query, variables = list()) {
        if (grepl("allMolecularDBs", query, fixed = TRUE)) {
            return(list(allMolecularDBs = list(list(id = "test-db", name = "HMDB", version = "v4"))))
        }
        list(allAnnotations = if (is.null(variables$offset) || variables$offset == 0) list(annotation, second) else list())
    }
    client
}

test_that("METASPACE null URLs remain list entries through pagination and image lookup", {
    client <- mock_metaspace_client()
    ann <- client$get_results("fixture")
    expect_equal(nrow(ann), 2L)
    expect_identical(names(ann), c("formula", "adduct", "chemMod", "neutralLoss", "mz", "msm", "fdr", "rhoSpatial", "rhoSpectral", "moc", "offSample", "intensity", "moleculeNames", "isotopeImages"))
    expect_true(is.list(ann$isotopeImages))
    expect_length(ann$isotopeImages[[1]], 2L)
    expect_null(ann$isotopeImages[[1]][[2]]$url)
    expect_true(is.na(ann$rhoSpectral[2]))
    local_mocked_bindings(.metaspace_image_pixels = function(imgInfo, ...) {
        if (is.null(imgInfo$url)) NULL else matrix(1:6, 2)
    })
    imgs <- client$all_annotation_images("fixture", onlyFirstIsotope = FALSE)
    expect_length(imgs, 2L)
    expect_length(imgs[[1]], 2L)
    expect_equal(imgs[[1]][[1]], matrix(1:6, 2))
    expect_null(imgs[[1]][[2]])
    expect_null(client$get_ion_image_pixels("fixture", "C6H12O6", "+H", isotopeIdx = 2))
})

test_that("METASPACE duplicate display masses and missing images preserve alignment", {
    client <- mock_metaspace_client()
    local_mocked_bindings(metaspaceClient = function(...) client,
        .metaspace_image_pixels = function(imgInfo, ...) {
            if (is.null(imgInfo$url)) NULL else matrix(1:6, 2)
        })
    out <- getMetaspace("fixture", verbose = FALSE, useCache = FALSE)
    expect_false(anyDuplicated(rownames(out$annotations)) > 0)
    expect_identical(names(out$images), rownames(out$annotations))
    expect_warning(mat <- metaspaceToFeatureMatrix(out, verbose = FALSE), "Omitting 1")
    expect_equal(nrow(mat), 1L)
    expect_identical(colnames(mat), c("1_1", "1_2", "2_1", "2_2", "3_1", "3_2"))
    expect_equal(as.numeric(mat), 1:6)
    expect_warning(spe <- loadMetaspace("fixture", verbose = FALSE, useCache = FALSE), "Omitting 1")
    expect_equal(nrow(spe), 1L)
    expect_identical(SummarizedExperiment::rowData(spe)$mz, out$annotations$mz[1])
    expect_error(metaspaceToFeatureMatrix(list(images = list(NULL)), verbose = FALSE), "No downloadable")
})

test_that("METASPACE decoding supports grayscale, alpha NA-masking, off-tissue exclusion and clipping", {
    pixels <- matrix(c(0, 0.2, 0.4, 0.6, 0.8, 1), 2)
    bytes <- png::writePNG(pixels, target = raw())
    make_resp <- function(raw_body, url = "https://example.invalid/image.png", status = 200L) {
        httr2::response(
            status_code = status,
            url = url,
            headers = list(`Content-Type` = "image/png"),
            body = raw_body
        )
    }
    current_bytes <- bytes
    local_mocked_bindings(.metaspace_perform = function(req) {
        make_resp(current_bytes, url = req$url)
    })
    metadata <- list(url = "https://example.invalid/image.png", minIntensity = 0, maxIntensity = 100)
    image <- .metaspace_image_pixels(metadata, relative = FALSE, useCache = FALSE)
    expect_equal(image, pixels * 100, tolerance = 1e-7)
    clipped <- .metaspace_image_pixels(metadata, relative = FALSE, hotspotClipping = TRUE, useCache = FALSE)
    expect_equal(max(clipped), unname(stats::quantile(c(20, 40, 60, 80, 100), 0.99)))

    # Alpha == 0 off-tissue pixels decode to NA_real_ (never fake 0)
    rgba <- array(1, dim = c(1, 2, 4))
    rgba[1, 1, 4] <- 0
    current_bytes <- png::writePNG(rgba, target = raw())
    masked <- .metaspace_image_pixels(metadata, relative = FALSE, useCache = FALSE)
    expect_identical(dim(masked), c(1L, 2L))
    expect_true(is.na(masked[1L, 1L]))
    expect_equal(masked[1L, 2L], 100)

    # Hotspot clipping handles NA-masked images safely
    masked_clipped <- .metaspace_image_pixels(
        metadata, relative = FALSE, hotspotClipping = TRUE, useCache = FALSE
    )
    expect_true(is.na(masked_clipped[1L, 1L]))
    expect_equal(masked_clipped[1L, 2L], 100)

    # Off-tissue all-NA pixels are excluded from metaspaceToFeatureMatrix()
    mat <- metaspaceToFeatureMatrix(
        list(images = list(`181.07066` = masked)),
        verbose = FALSE
    )
    expect_identical(colnames(mat), "2_1")
    expect_equal(as.numeric(mat), 100)
})

test_that("METASPACE enforces HTTPS, validates custom hosts, and attaches httr2 timeout/retry", {
    expect_error(
        metaspaceClient(host = "http://metaspace2020.org"),
        "https://"
    )
    expect_error(
        metaspaceClient(host = "http://localhost:8080", apiKey = "secret", allowInsecure = TRUE),
        "Refusing to send `apiKey` over non-HTTPS"
    )
    expect_error(
        metaspaceClient(host = "https://evil.example.org", apiKey = "secret"),
        "non-METASPACE host"
    )
    expect_no_error(
        metaspaceClient(host = "https://custom.example.org", apiKey = "secret", allowCustomHost = TRUE)
    )
    # R2-35: Case-insensitive HTTPS:// scheme is accepted with an API key
    expect_no_error(
        metaspaceClient(host = "HTTPS://metaspace2020.org", apiKey = "k")
    )
    expect_no_error(
        metaspaceClient(host = "HTTPS://www.metaspace2020.org/", apiKey = "k")
    )
    expect_no_error(
        metaspaceClient(host = "http://localhost:8080", allowInsecure = TRUE)
    )
    expect_error(metaspaceClient(timeout = 0), "timeout")
    expect_error(metaspaceClient(retries = 0), "retries")

    # Verify timeout and retry options are wired into httr2 requests
    captured_req <- NULL
    local_mocked_bindings(.metaspace_perform = function(req) {
        captured_req <<- req
        httr2::response(
            status_code = 401L,
            url = req$url,
            headers = list(`Content-Type` = "application/json"),
            body = charToRaw("{}")
        )
    })
    client <- metaspaceClient(timeout = 12, retries = 4L, useCache = FALSE)
    expect_error(client$query("query { placeholder }"), "Authentication required")
    expect_equal(captured_req$options$timeout_ms, 12000)
    expect_equal(captured_req$policies$retry_max_tries, 4L)
})

test_that("METASPACE caches downloaded ion images via BiocFileCache and survives failed PNGs", {
    skip_if_not_installed("BiocFileCache")
    cache_dir <- withr::local_tempdir()
    pixels <- matrix(c(0.25, 0.5, 0.75, 1), 2)
    bytes <- png::writePNG(pixels, target = raw())
    calls <- 0L
    local_mocked_bindings(.metaspace_perform = function(req) {
        calls <<- calls + 1L
        if (grepl("broken", req$url, fixed = TRUE)) {
            return(httr2::response(status_code = 500L, url = req$url))
        }
        httr2::response(
            status_code = 200L,
            url = req$url,
            headers = list(`Content-Type` = "image/png"),
            body = bytes
        )
    })
    info <- list(url = "https://example.invalid/cached.png", minIntensity = 0, maxIntensity = 100)
    first <- .metaspace_image_pixels(info, relative = FALSE, useCache = TRUE, cacheDir = cache_dir)
    second <- .metaspace_image_pixels(info, relative = FALSE, useCache = TRUE, cacheDir = cache_dir)
    expect_equal(calls, 1L)
    expect_equal(first, second)

    # One broken image warns and returns NULL rather than aborting batch retrieval
    client <- mock_metaspace_client()
    ann <- client$get_results("fixture")
    ann$isotopeImages[[2]][[1]]$url <- "https://example.invalid/broken.png"
    local_mocked_bindings(
        metaspaceClient = function(...) {
            list(get_results = function(...) ann)
        }
    )
    expect_warning(
        out <- getMetaspace("fixture", verbose = FALSE, useCache = FALSE),
        "Failed to download ion image"
    )
    expect_true(is.matrix(out$images[[1]]))
    expect_null(out$images[[2]])

    # R2-27: Batch retrieval caches serially after bplapply() without leaking internal
    # attributes, and subsequent calls read cached files without HTTP requests
    batch_cache <- withr::local_tempdir()
    ann_two <- client$get_results("fixture")
    ann_two$isotopeImages[[1]][[1]]$url <- "https://example.invalid/ion1.png"
    ann_two$isotopeImages[[2]][[1]]$url <- "https://example.invalid/ion2.png"
    net_calls <- 0L
    local_mocked_bindings(
        metaspaceClient = function(...) {
            list(get_results = function(...) ann_two)
        },
        .metaspace_perform = function(req) {
            net_calls <<- net_calls + 1L
            httr2::response(
                status_code = 200L,
                url = req$url,
                headers = list(`Content-Type` = "image/png"),
                body = bytes
            )
        }
    )
    expect_no_warning(
        batch1 <- getMetaspace(
            "fixture", verbose = FALSE, useCache = TRUE, cacheDir = batch_cache,
            BPPARAM = BiocParallel::SerialParam(progressbar = FALSE)
        )
    )
    expect_equal(net_calls, 2L)
    expect_null(attr(batch1$images[[1L]], ".spamtp_raw_png"))
    expect_null(attr(batch1$images[[2L]], ".spamtp_raw_png"))
    bfc_entries <- BiocFileCache::bfcinfo(BiocFileCache::BiocFileCache(batch_cache, ask = FALSE))
    expect_setequal(
        bfc_entries$rname,
        c("https://example.invalid/ion1.png", "https://example.invalid/ion2.png")
    )

    expect_no_warning(
        batch2 <- getMetaspace(
            "fixture", verbose = FALSE, useCache = TRUE, cacheDir = batch_cache,
            BPPARAM = BiocParallel::SerialParam(progressbar = FALSE)
        )
    )
    expect_equal(net_calls, 2L)
    expect_equal(batch1$images, batch2$images)

    if (.Platform$OS.type == "unix") {
        mp_cache <- withr::local_tempdir()
        mp_param <- BiocParallel::MulticoreParam(workers = 2L, progressbar = FALSE)
        expect_no_warning(
            mp_out1 <- getMetaspace(
                "fixture", verbose = FALSE, useCache = TRUE, cacheDir = mp_cache,
                BPPARAM = mp_param
            )
        )
        expect_null(attr(mp_out1$images[[1L]], ".spamtp_raw_png"))
        expect_null(attr(mp_out1$images[[2L]], ".spamtp_raw_png"))
        mp_bfc <- BiocFileCache::bfcinfo(BiocFileCache::BiocFileCache(mp_cache, ask = FALSE))
        expect_setequal(
            mp_bfc$rname,
            c("https://example.invalid/ion1.png", "https://example.invalid/ion2.png")
        )
        expect_no_warning(
            mp_out2 <- getMetaspace(
                "fixture", verbose = FALSE, useCache = TRUE, cacheDir = mp_cache,
                BPPARAM = mp_param
            )
        )
        expect_equal(mp_out1$images, mp_out2$images)
    }
})

test_that("rounded-mass collision suffixes never replace numeric feature masses", {
    client <- mock_metaspace_client()
    local_mocked_bindings(metaspaceClient = function(...) client,
        .metaspace_image_pixels = function(...) matrix(1:6, 2))
    object <- loadMetaspace("fixture", verbose = FALSE, useCache = FALSE)
    expect_identical(SummarizedExperiment::rowData(object)$mz, c(181.070664, 181.070665))
    expect_false(anyDuplicated(rownames(object)) > 0)
})

test_that("METASPACE retains downloaded ion images and warns when BiocFileCache writes fail", {
    skip_if_not_installed("BiocFileCache")
    pixels <- matrix(c(0, 0.2, 0.4, 1), 2)
    bytes <- png::writePNG(pixels, target = raw())
    client <- mock_metaspace_client()
    ann_two <- client$get_results("fixture")
    ann_two$isotopeImages[[1]][[1]]$url <- "https://example.invalid/ion1.png"
    ann_two$isotopeImages[[2]][[1]]$url <- "https://example.invalid/ion2.png"

    local_mocked_bindings(
        metaspaceClient = function(...) {
            list(get_results = function(...) ann_two)
        },
        .metaspace_perform = function(req) {
            httr2::response(
                status_code = 200L,
                url = req$url,
                headers = list(`Content-Type` = "image/png"),
                body = bytes
            )
        }
    )
    local_mocked_bindings(
        bfcadd = function(...) stop("disk full", call. = FALSE),
        .package = "BiocFileCache"
    )

    # Serial path: cache write failure warns but preserves all downloaded matrices
    serial_cache <- withr::local_tempdir()
    serial_warns <- character()
    serial_out <- withCallingHandlers(
        getMetaspace(
            "fixture", verbose = FALSE, useCache = TRUE, cacheDir = serial_cache,
            relative = FALSE,
            BPPARAM = BiocParallel::SerialParam(progressbar = FALSE)
        ),
        warning = function(w) {
            serial_warns <<- c(serial_warns, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    expect_true(any(grepl("disk full", serial_warns, fixed = TRUE)))
    expect_false(any(grepl("Failed to download ion image", serial_warns, fixed = TRUE)))
    expect_true(is.matrix(serial_out$images[[1L]]))
    expect_true(is.matrix(serial_out$images[[2L]]))
    expect_equal(serial_out$images[[1L]], pixels * 100, tolerance = 1e-7)
    expect_equal(serial_out$images[[2L]], pixels * 100, tolerance = 1e-7)

    # Deferred batch store emits a single consolidated warning without aborting
    batch_cache <- withr::local_tempdir()
    expect_warning(
        .metaspace_cache_store(
            list(
                list(url = "https://example.invalid/ion1.png", bytes = bytes),
                list(url = "https://example.invalid/ion2.png", bytes = bytes)
            ),
            useCache = TRUE,
            cacheDir = batch_cache
        ),
        "failed for 2 image.*disk full"
    )

    # Parallel path: worker downloads survive parent cache-store failure with 1 consolidated warning
    if (.Platform$OS.type == "unix") {
        mp_cache <- withr::local_tempdir()
        mp_param <- BiocParallel::MulticoreParam(workers = 2L, progressbar = FALSE)
        mp_warns <- character()
        mp_out <- withCallingHandlers(
            getMetaspace(
                "fixture", verbose = FALSE, useCache = TRUE, cacheDir = mp_cache,
                relative = FALSE, BPPARAM = mp_param
            ),
            warning = function(w) {
                mp_warns <<- c(mp_warns, conditionMessage(w))
                invokeRestart("muffleWarning")
            }
        )
        expect_length(mp_warns, 1L)
        expect_match(mp_warns[[1L]], "disk full", fixed = TRUE)
        expect_true(is.matrix(mp_out$images[[1L]]))
        expect_true(is.matrix(mp_out$images[[2L]]))
        expect_null(attr(mp_out$images[[1L]], ".spamtp_raw_png"))
        expect_null(attr(mp_out$images[[2L]], ".spamtp_raw_png"))
        expect_equal(mp_out$images[[1L]], pixels * 100, tolerance = 1e-7)
        expect_equal(mp_out$images[[2L]], pixels * 100, tolerance = 1e-7)
    }
})
