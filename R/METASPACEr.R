.metaspace_validate_host <- function(
    host,
    apiKey = NULL,
    allowInsecure = FALSE,
    allowCustomHost = FALSE
) {
    if (!is.character(host) || length(host) != 1L || is.na(host) || !nzchar(trimws(host))) {
        stop("`host` must be a single non-empty URL string.", call. = FALSE)
    }
    host <- sub("/+$", "", trimws(host))
    is_https <- grepl("^https://", host, ignore.case = TRUE)
    is_http <- grepl("^http://", host, ignore.case = TRUE)
    if (!is_https && !is_http) {
        stop("`host` must start with 'https://'.", call. = FALSE)
    }
    if (!is_https) {
        if (!is.null(apiKey)) {
            stop(
                "Refusing to send `apiKey` over non-HTTPS host: ", host,
                ". Use an https:// URL.",
                call. = FALSE
            )
        }
        if (!isTRUE(allowInsecure)) {
            stop(
                "METASPACE `host` must use https:// (got: ", host,
                "). Set `allowInsecure = TRUE` only for local testing without an API key.",
                call. = FALSE
            )
        }
    }
    if (is_https) {
        host <- sub("^https://", "https://", host, ignore.case = TRUE)
    } else {
        host <- sub("^http://", "http://", host, ignore.case = TRUE)
    }
    if (!is.null(apiKey)) {
        if (!is.character(apiKey) || length(apiKey) != 1L || is.na(apiKey) || !nzchar(trimws(apiKey))) {
            stop("`apiKey` must be NULL or a single non-empty character string.", call. = FALSE)
        }
        hostname <- tolower(sub("^https?://([^/:?#]+).*$", "\\1", host, ignore.case = TRUE))
        is_official <- identical(hostname, "metaspace2020.org") ||
            endsWith(hostname, ".metaspace2020.org")
        if (!is_official && !isTRUE(allowCustomHost)) {
            stop(
                "Refusing to send `apiKey` to non-METASPACE host `", hostname,
                "`. Set `allowCustomHost = TRUE` to explicitly trust this host.",
                call. = FALSE
            )
        }
    }
    host
}

.metaspace_validate_options <- function(timeout, retries, useCache, cacheDir) {
    if (!is.numeric(timeout) || length(timeout) != 1L || !is.finite(timeout) || timeout <= 0) {
        stop("`timeout` must be a single finite positive number of seconds.", call. = FALSE)
    }
    if (!is.numeric(retries) || length(retries) != 1L || !is.finite(retries) ||
        retries < 1 || retries != floor(retries)) {
        stop("`retries` must be a positive integer.", call. = FALSE)
    }
    if (!is.logical(useCache) || length(useCache) != 1L || is.na(useCache)) {
        stop("`useCache` must be TRUE or FALSE.", call. = FALSE)
    }
    if (!is.null(cacheDir) &&
        (!is.character(cacheDir) || length(cacheDir) != 1L || is.na(cacheDir) || !nzchar(trimws(cacheDir)))) {
        stop("`cacheDir` must be NULL or a single non-empty directory path.", call. = FALSE)
    }
    invisible(TRUE)
}

.metaspace_request <- function(url, timeout = 30, retries = 3L) {
    req <- httr2::request(url)
    req <- httr2::req_timeout(req, seconds = timeout)
    req <- httr2::req_retry(req, max_tries = as.integer(retries))
    req
}

.metaspace_perform <- function(req) {
    httr2::req_perform(req)
}

.metaspace_open_bfc <- function(useCache = TRUE, cacheDir = NULL) {
    if (!isTRUE(useCache) || !requireNamespace("BiocFileCache", quietly = TRUE)) {
        return(NULL)
    }
    dir_path <- cacheDir %||% tools::R_user_dir("SpaMTP", which = "cache")
    tryCatch(
        {
            if (!dir.exists(dir_path)) {
                dir.create(dir_path, recursive = TRUE, showWarnings = FALSE)
            }
            BiocFileCache::BiocFileCache(dir_path, ask = FALSE)
        },
        error = function(e) {
            warning(
                "METASPACE image cache operation failed; proceeding without cache: ",
                conditionMessage(e),
                call. = FALSE
            )
            NULL
        }
    )
}

.metaspace_store_one_png <- function(bfc, url, bytes, info = NULL) {
    tmp <- tempfile(fileext = ".png")
    on.exit(unlink(tmp), add = TRUE)
    writeBin(bytes, tmp)
    if (is.null(info)) {
        info <- BiocFileCache::bfcinfo(bfc)
    }
    stale_rids <- info$rid[info$rname == url]
    if (length(stale_rids) > 0L) {
        BiocFileCache::bfcremove(bfc, rids = stale_rids)
    }
    BiocFileCache::bfcadd(bfc, rname = url, fpath = tmp, action = "copy")
    invisible(TRUE)
}

.metaspace_cache_lookup <- function(urls, useCache = TRUE, cacheDir = NULL) {
    urls <- unique(as.character(urls[!is.na(urls) & nzchar(urls)]))
    if (!length(urls)) {
        return(character())
    }
    bfc <- .metaspace_open_bfc(useCache = useCache, cacheDir = cacheDir)
    if (is.null(bfc)) {
        return(character())
    }
    tryCatch(
        {
            info <- BiocFileCache::bfcinfo(bfc)
            if (!nrow(info)) {
                return(character())
            }
            hits <- character()
            for (u in urls) {
                hit_rids <- info$rid[info$rname == u]
                if (length(hit_rids) > 0L) {
                    cached_path <- unname(BiocFileCache::bfcpath(bfc, rids = hit_rids[[1L]]))
                    if (length(cached_path) == 1L && !is.na(cached_path) && file.exists(cached_path)) {
                        size <- file.info(cached_path)$size
                        if (is.finite(size) && size > 0) {
                            hits[[u]] <- cached_path
                        }
                    }
                }
            }
            hits
        },
        error = function(e) {
            warning(
                "METASPACE image cache operation failed; proceeding without cache: ",
                conditionMessage(e),
                call. = FALSE
            )
            character()
        }
    )
}

.metaspace_cache_store <- function(entries, useCache = TRUE, cacheDir = NULL) {
    if (!length(entries)) {
        return(invisible(NULL))
    }
    bfc <- .metaspace_open_bfc(useCache = useCache, cacheDir = cacheDir)
    if (is.null(bfc)) {
        return(invisible(NULL))
    }
    info <- tryCatch(
        BiocFileCache::bfcinfo(bfc),
        error = function(e) {
            warning(
                "METASPACE image cache operation failed; proceeding without cache: ",
                conditionMessage(e),
                call. = FALSE
            )
            NULL
        }
    )
    if (is.null(info)) {
        return(invisible(NULL))
    }
    seen_urls <- character()
    state <- new.env(parent = emptyenv())
    state$n_failed <- 0L
    state$first_err <- NULL
    for (entry in entries) {
        if (!is.list(entry) || is.null(entry$url) || !nzchar(entry$url) ||
            !is.raw(entry$bytes) || !length(entry$bytes) ||
            entry$url %in% seen_urls) {
            next
        }
        seen_urls <- c(seen_urls, entry$url)
        tryCatch(
            .metaspace_store_one_png(bfc, url = entry$url, bytes = entry$bytes, info = info),
            error = function(e) {
                state$n_failed <- state$n_failed + 1L
                if (is.null(state$first_err)) {
                    state$first_err <- conditionMessage(e)
                }
                NULL
            }
        )
    }
    if (state$n_failed == 1L) {
        warning(
            "METASPACE image cache operation failed; proceeding without cache: ",
            state$first_err,
            call. = FALSE
        )
    } else if (state$n_failed > 1L) {
        warning(
            "METASPACE image cache operation failed for ",
            state$n_failed,
            " image(s); proceeding without cache: ",
            state$first_err,
            call. = FALSE
        )
    }
    invisible(NULL)
}

.metaspace_fetch_png <- function(
    url,
    timeout = 30,
    retries = 3L,
    useCache = TRUE,
    cacheDir = NULL
) {
    cache_state <- new.env(parent = emptyenv())
    cache_state$bfc <- .metaspace_open_bfc(useCache = useCache, cacheDir = cacheDir)
    if (!is.null(cache_state$bfc)) {
        cached_bytes <- tryCatch(
            {
                info <- BiocFileCache::bfcinfo(cache_state$bfc)
                hit_rids <- info$rid[info$rname == url]
                if (length(hit_rids) > 0L) {
                    cached_path <- unname(BiocFileCache::bfcpath(cache_state$bfc, rids = hit_rids[[1L]]))
                    if (length(cached_path) == 1L && !is.na(cached_path) && file.exists(cached_path)) {
                        size <- file.info(cached_path)$size
                        if (is.finite(size) && size > 0) {
                            readBin(cached_path, what = "raw", n = size)
                        } else {
                            NULL
                        }
                    } else {
                        NULL
                    }
                } else {
                    NULL
                }
            },
            error = function(e) {
                warning(
                    "METASPACE image cache operation failed; proceeding without cache: ",
                    conditionMessage(e),
                    call. = FALSE
                )
                cache_state$bfc <- NULL
                NULL
            }
        )
        if (!is.null(cached_bytes)) {
            return(cached_bytes)
        }
    }

    req <- .metaspace_request(url, timeout = timeout, retries = retries)
    req <- httr2::req_error(req, is_error = function(resp) FALSE)
    resp <- .metaspace_perform(req)
    status <- httr2::resp_status(resp)
    if (status != 200L) {
        stop(
            "Failed to download METASPACE ion image (HTTP ", status, "): ", url,
            call. = FALSE
        )
    }
    raw_bytes <- httr2::resp_body_raw(resp)
    if (!is.null(cache_state$bfc)) {
        tryCatch(
            .metaspace_store_one_png(cache_state$bfc, url = url, bytes = raw_bytes),
            error = function(e) {
                warning(
                    "METASPACE image cache operation failed; proceeding without cache: ",
                    conditionMessage(e),
                    call. = FALSE
                )
                NULL
            }
        )
    }
    raw_bytes
}

# Download only images with URLs; missing isotopes remain explicit NULL entries.
.metaspace_image_pixels <- function(
    imgInfo,
    relative = TRUE,
    hotspotClipping = FALSE,
    timeout = 30,
    retries = 3L,
    useCache = TRUE,
    cacheDir = NULL,
    cachedPath = NULL,
    deferCache = FALSE
) {
    if (is.null(imgInfo$url) || !nzchar(imgInfo$url)) return(NULL)
    used_cached_file <- !is.null(cachedPath) &&
        length(cachedPath) == 1L &&
        !is.na(cachedPath) &&
        nzchar(cachedPath) &&
        file.exists(cachedPath)
    if (used_cached_file) {
        size <- file.info(cachedPath)$size
        img_raw <- readBin(cachedPath, what = "raw", n = size)
    } else {
        # When deferCache = TRUE (inside parallel bplapply), skip SQLite access
        # in workers and attach raw PNG bytes so the parent caches serially.
        img_raw <- .metaspace_fetch_png(
            imgInfo$url,
            timeout = timeout,
            retries = retries,
            useCache = isTRUE(useCache) && !isTRUE(deferCache),
            cacheDir = cacheDir
        )
    }
    img <- png::readPNG(img_raw)
    nchan <- if (length(dim(img)) == 2L) 1L else dim(img)[3]

    # ---- intensity channel
    # R PNG reads array as [row, col, channel]
    if (length(dim(img)) == 2L) {
        intensity_data <- img
    } else if (nchan %in% c(1, 2, 3, 4)) {
        intensity_data <- matrix(img[, , 1], nrow = dim(img)[1], ncol = dim(img)[2])
    } else {
        stop("Unsupported PNG: ", nchan, " channels", call. = FALSE)
    }

    # ---- scale to real intensity
    lo <- imgInfo$minIntensity %||% 0
    hi <- imgInfo$maxIntensity %||% 1

    # Perform scaling (0-1 normalized to min/max intensity)
    intensities <- lo + intensity_data * (hi - lo)

    # ---- alpha mask (off-tissue pixels with alpha == 0 become NA, not fake 0)
    if (nchan %in% c(2, 4)) {
        mask <- img[, , nchan]
        intensities[mask == 0] <- NA_real_
    }

    # ---- relative / absolute (Normalization)
    if (relative && hi > 0) intensities <- intensities / hi
    # If relative=FALSE, intensities are absolute (raw counts).

    # ---- hotspot clipping (Always apply to the final intensity values, NA-safe)
    if (hotspotClipping && hi > 0) {
        # Match the Python client's 99th percentile above the visible floor.
        finite_vals <- intensities[is.finite(intensities)]
        if (length(finite_vals) > 0L) {
            max_val <- max(finite_vals)
            positive_intensities <- finite_vals[finite_vals > max_val / 256]
            if (length(positive_intensities) > 0L) {
                limit <- stats::quantile(
                    positive_intensities, 0.99,
                    type = 7, names = FALSE
                )
                intensities[!is.na(intensities) & intensities > limit] <- limit
            }
        }
    }

    if (isTRUE(deferCache) && !used_cached_file) {
        attr(intensities, ".spamtp_raw_png") <- list(
            url = imgInfo$url,
            bytes = img_raw
        )
    }

    # ---- RETURN FULL INTENSITY MATRIX (2D array)
    return(intensities)
}

#### SpaMTP METASPACE R CLIENT #################################################################################################################################################################################


#' @title Metaspace R Client Constructor
#'
#' @description Creates a client object with methods to interact with the
#'   METASPACE GraphQL API over `httr2` with explicit timeouts, retries, HTTPS
#'   enforcement, and `BiocFileCache` caching of downloaded ion images.
#'
#' @param host Character string specifying the METASPACE host URL (default =
#'   `"https://metaspace2020.org"`). Must use `https://` unless
#'   `allowInsecure = TRUE` is set without an `apiKey`.
#' @param apiKey Optional. Your METASPACE API key for accessing private
#'   datasets. If accessing a public dataset this can be left as `NULL` (default
#'   = `NULL`). API keys are never sent over plain HTTP or to non-METASPACE
#'   hosts unless `allowCustomHost = TRUE`.
#' @param BPPARAM BiocParallel parameters for downloading annotation images.
#'   Defaults to serial execution without changing the session's parallel plan.
#' @param timeout Request timeout in seconds passed to `httr2::req_timeout()`
#'   (default = `30`).
#' @param retries Maximum total request attempts passed to `httr2::req_retry()`
#'   (default = `3L`).
#' @param useCache Logical; cache downloaded ion-image PNGs with
#'   `BiocFileCache` (default = `TRUE`).
#' @param cacheDir Optional directory for the `BiocFileCache` store. When
#'   `NULL`, uses `tools::R_user_dir("SpaMTP", which = "cache")`.
#' @param allowInsecure Logical; permit `http://` hosts for local testing when
#'   `apiKey` is `NULL` (default = `FALSE`). Ignored when `apiKey` is supplied.
#' @param allowCustomHost Logical; permit sending `apiKey` to an HTTPS host
#'   outside `metaspace2020.org` (default = `FALSE`).
#'
#' @return A list containing functions for querying METASPACE data. Annotation
#'   results preserve `isotopeImages` as a list column. Missing isotope URLs
#'   yield `NULL` image entries; off-tissue PNG pixels (`alpha == 0`) are
#'   decoded as `NA_real_`. Hotspot clipping follows the Python client:
#'   the 99th percentile of finite pixels brighter than the image maximum / 256.
#'
#' @importFrom jsonlite toJSON
#' @importFrom rlang %||%
#'
#' @export
#'
#' @examples
#' client <- metaspaceClient(BPPARAM = BiocParallel::SerialParam())
#' names(client)
#' # Querying the remote service requires an internet connection.
#' if (interactive()) client$get_info("2020-12-07_03h16m14s")
metaspaceClient <- function(
    host = "https://metaspace2020.org", apiKey = NULL,
    BPPARAM = BiocParallel::SerialParam(),
    timeout = 30, retries = 3L,
    useCache = TRUE, cacheDir = NULL,
    allowInsecure = FALSE, allowCustomHost = FALSE
) {
    host <- .metaspace_validate_host(
        host = host,
        apiKey = apiKey,
        allowInsecure = allowInsecure,
        allowCustomHost = allowCustomHost
    )
    .metaspace_validate_options(
        timeout = timeout,
        retries = retries,
        useCache = useCache,
        cacheDir = cacheDir
    )
    graphql_url <- paste0(host, "/graphql")


    ##  GraphQL executor
    query_graphql <- function(query, variables = list()) {
        req <- .metaspace_request(graphql_url, timeout = timeout, retries = retries)
        req <- httr2::req_headers(
            req,
            `Content-Type` = "application/json",
            Source = "api"
        )
        if (!is.null(apiKey)) {
            req <- httr2::req_headers(req, Authorization = paste0("Api-Key ", apiKey))
        }
        payload <- as.character(toJSON(
            list(query = query, variables = variables),
            auto_unbox = TRUE
        ))
        req <- httr2::req_body_raw(
            req,
            charToRaw(payload),
            type = "application/json"
        )
        req <- httr2::req_error(req, is_error = function(resp) FALSE)
        resp <- .metaspace_perform(req)
        status <- httr2::resp_status(resp)
        if (status == 401L) {
            stop(
                "Authentication required - get your key at https://metaspace2020.org/user/me",
                call. = FALSE
            )
        }
        if (status != 200L) stop("HTTP ", status, call. = FALSE)
        res <- httr2::resp_body_json(resp, simplifyVector = FALSE)
        if (!is.null(res$errors)) {
            msg <- res$errors[[1]]$message
            stop("GraphQL request failed: ", msg, call. = FALSE)
        }
        res$data
    }


    ##  1. annotation table (with pagination)
    get_dataset_results <- function(
        datasetId, fdr = 0.1,
                                            database = c("HMDB", "v4"),
                                            includeChemMods = FALSE,
                                            includeNeutralLosses = FALSE,
                                            pageSize = 100
    ) {
        # ---- get DB ID
        db_res <- query_graphql("query { allMolecularDBs { id name version } }")
        db_id <- NULL
        for (db in db_res$allMolecularDBs) {
            if (db$name == database[1] && db$version == database[2]) {
                db_id <- db$id
                break
            }
        }
        if (is.null(db_id)) stop(
            "Database not found: ",
            paste(database, collapse = " "),
            call. = FALSE
        )

        # ---- construct filter
        filter <- list(fdrLevel = fdr, databaseId = db_id)
        if (!includeChemMods) filter$hasChemMod <- FALSE
        if (!includeNeutralLosses) filter$hasNeutralLoss <- FALSE

        # ---- GraphQL query with pagination
        q <- "
    query($filter: AnnotationFilter, $dFilter: DatasetFilter, $limit: Int, $offset: Int) {
      allAnnotations(filter: $filter, datasetFilter: $dFilter, limit: $limit, offset: $offset) {
        sumFormula
        adduct
        neutralLoss
        chemMod
        mz
        msmScore
        rhoSpatial
        rhoSpectral
        rhoChaos
        fdrLevel
        offSample
        possibleCompounds { name }
        isotopeImages { mz url minIntensity maxIntensity totalIntensity }
      }
    }
  "

        ann_list <- list()
        offset <- 0
        repeat {
            vars <- list(
                filter = filter, dFilter = list(ids = datasetId),
                limit = pageSize, offset = offset
            )
            res <- query_graphql(q, vars)

            anns <- res$allAnnotations
            if (length(anns) == 0) break # no more annotations

            # ---- convert annotations to data.frame
            page_df <- lapply(anns, function(a) {
                names_str <- paste(
                    vapply(a$possibleCompounds, function(compound) compound$name %||% "", character(1)),
                    collapse = "; "
                )
                int <- if (length(a$isotopeImages)) a$isotopeImages[[1]]$maxIntensity else NA_real_
                row <- data.frame(
                    formula = a$sumFormula, adduct = a$adduct,
                    chemMod = ifelse(is.null(a$chemMod), "", a$chemMod),
                    neutralLoss = ifelse(is.null(a$neutralLoss), "", a$neutralLoss),
                    mz = a$mz, msm = a$msmScore %||% NA_real_, fdr = a$fdrLevel,
                    rhoSpatial = a$rhoSpatial %||% NA_real_, rhoSpectral = a$rhoSpectral %||% NA_real_,
                    moc = a$rhoChaos %||% NA_real_, offSample = a$offSample %||% NA,
                    intensity = int %||% NA_real_, moleculeNames = names_str,
                    stringsAsFactors = FALSE
                )
                row$isotopeImages <- list(a$isotopeImages)
                row
            })
            ann_list <- c(ann_list, page_df)

            offset <- offset + length(anns)
        }

        if (length(ann_list) == 0) {
            warning("No annotations found", call. = FALSE)
            return(data.frame())
        }

        do.call(rbind, ann_list)
    }


    ##  2. dataset metadata
    get_dataset_info <- function(datasetId) {
        q <- "
      query($id:String!){dataset(id:$id){
        id name status uploadDT polarity ionisationSource
        analyzer{type resolvingPower(mz:400)}
        organism organismPart condition maldiMatrix isPublic
        adducts submitter{id name} group{id name}
        databases{id name version}
      }}"
        res <- query_graphql(q, list(id = datasetId))
        if (is.null(res$dataset)) stop("Dataset not found", call. = FALSE)
        res$dataset
    }


    ##  3. PNG dimension helper
    .png_dim <- function(url) {
        req <- .metaspace_request(url, timeout = timeout, retries = retries)
        req <- httr2::req_headers(req, Range = "bytes=0-23")
        req <- httr2::req_error(req, is_error = function(resp) FALSE)
        resp <- .metaspace_perform(req)
        if (!httr2::resp_status(resp) %in% c(200L, 206L)) {
            stop("Cannot reach image", call. = FALSE)
        }
        raw <- httr2::resp_body_raw(resp)
        if (length(raw) < 24L) {
            stop("Truncated PNG header.", call. = FALSE)
        }
        w <- readBin(raw[17:20], "integer", size = 4, endian = "big")
        h <- readBin(raw[21:24], "integer", size = 4, endian = "big")
        c(width = w, height = h)
    }


    ##  4. robust pixel extractor (MODIFIED TO RETURN FULL MATRIX)
    get_ion_image_pixels <- function(
        datasetId, sumFormula, adduct,
                                             fdr = 0.1, database = c("HMDB", "v4"),
                                             chemMod = NULL, neutralLoss = NULL,
                                             isotopeIdx = 1, relative = TRUE,
                                             hotspotClipping = FALSE
    ) {
        # ---- DB id
        db_res <- query_graphql("query{allMolecularDBs{id name version}}")
        db_id <- NULL
        for (db in db_res$allMolecularDBs) {
            if (db$name == database[1] && db$version == database[2]) {
                db_id <- db$id
                break
            }
        }
        if (is.null(db_id)) stop("Database not found", call. = FALSE)

        # ---- filter
        filter <- list(
            sumFormula = sumFormula, adduct = adduct,
            databaseId = db_id, fdrLevel = fdr
        )
        if (!is.null(chemMod) && chemMod != "") filter$chemMod <- chemMod
        if (!is.null(neutralLoss) && neutralLoss != "") filter$neutralLoss <- neutralLoss

        q <- "
      query($filter:AnnotationFilter!,$dFilter:DatasetFilter){
        allAnnotations(filter:$filter,datasetFilter:$dFilter){
          isotopeImages{url mz maxIntensity minIntensity totalIntensity}
        }}"
        vars <- list(filter = filter, dFilter = list(ids = datasetId))
        res <- query_graphql(q, vars)
        if (!length(res$allAnnotations)) stop("Annotation not found", call. = FALSE)
        available <- res$allAnnotations[[1]]$isotopeImages
        if (length(isotopeIdx) != 1L || !is.finite(isotopeIdx) ||
            isotopeIdx < 1 || isotopeIdx != floor(isotopeIdx)) {
            stop("isotopeIdx must be a positive integer.", call. = FALSE)
        }
        if (isotopeIdx > length(available) || is.null(available[[isotopeIdx]]$url)) {
            return(NULL)
        }
        img_info <- available[[isotopeIdx]]

        .metaspace_image_pixels(
            img_info,
            relative = relative,
            hotspotClipping = hotspotClipping,
            timeout = timeout,
            retries = retries,
            useCache = useCache,
            cacheDir = cacheDir
        )
    }


    ##  5. Python-style all_annotation_images
    all_annotation_images <- function(
        datasetId,
                                              fdr = 0.1,
                                              database = c("HMDB", "v4"),
                                              onlyFirstIsotope = TRUE,
                                              relative = TRUE,
                                              hotspotClipping = FALSE
    ) {
        ann_df <- get_dataset_results(
            datasetId,
            fdr = fdr,
            database = database
        )
        if (nrow(ann_df) == 0) stop("No annotations found at FDR ", fdr, call. = FALSE)

        is_parallel <- !inherits(BPPARAM, "SerialParam")
        cached_paths <- character()
        if (is_parallel && isTRUE(useCache)) {
            all_urls <- unlist(lapply(seq_len(nrow(ann_df)), function(i) {
                images <- ann_df$isotopeImages[[i]]
                isotope_idx <- if (onlyFirstIsotope) 1L else seq_along(images)
                vapply(isotope_idx, function(idx) {
                    if (idx <= length(images) && !is.null(images[[idx]]$url)) {
                        as.character(images[[idx]]$url)
                    } else {
                        ""
                    }
                }, character(1))
            }), use.names = FALSE)
            cached_paths <- .metaspace_cache_lookup(
                all_urls,
                useCache = useCache,
                cacheDir = cacheDir
            )
        }

        get_single_image <- function(row) {
            isotope_idx <- if (onlyFirstIsotope) 1 else seq_along(row$isotopeImages[[1]])

            lapply(isotope_idx, function(idx) {
                images <- row$isotopeImages[[1]]
                img_info <- if (idx <= length(images)) images[[idx]] else NULL
                if (!is_parallel) {
                    img_df <- tryCatch(
                        .metaspace_image_pixels(
                            img_info,
                            relative = relative,
                            hotspotClipping = hotspotClipping,
                            timeout = timeout,
                            retries = retries,
                            useCache = useCache,
                            cacheDir = cacheDir
                        ),
                        error = function(e) {
                            warning(
                                "Failed to download ion image: ",
                                conditionMessage(e),
                                call. = FALSE
                            )
                            NULL
                        }
                    )
                } else {
                    url_val <- if (!is.null(img_info$url)) as.character(img_info$url) else ""
                    hit_path <- if (nzchar(url_val) && url_val %in% names(cached_paths)) {
                        unname(cached_paths[[url_val]])
                    } else {
                        NULL
                    }
                    img_df <- tryCatch(
                        .metaspace_image_pixels(
                            img_info,
                            relative = relative,
                            hotspotClipping = hotspotClipping,
                            timeout = timeout,
                            retries = retries,
                            useCache = FALSE,
                            cacheDir = cacheDir,
                            cachedPath = hit_path,
                            deferCache = useCache
                        ),
                        error = function(e) {
                            warning(
                                "Failed to download ion image: ",
                                conditionMessage(e),
                                call. = FALSE
                            )
                            NULL
                        }
                    )
                }
                if (is.null(img_df) || !nrow(img_df)) {
                    return(NULL)
                }
                img_df
            })
        }

        all_images <- BiocParallel::bplapply(seq_len(nrow(ann_df)),
            function(i) get_single_image(ann_df[i, , drop = FALSE]),
            BPPARAM = BPPARAM
        )
        pending_cache <- list()
        for (i in seq_along(all_images)) {
            for (j in seq_along(all_images[[i]])) {
                mat <- all_images[[i]][[j]]
                if (!is.null(mat)) {
                    raw_attr <- attr(mat, ".spamtp_raw_png", exact = TRUE)
                    if (!is.null(raw_attr)) {
                        pending_cache[[length(pending_cache) + 1L]] <- raw_attr
                        attr(all_images[[i]][[j]], ".spamtp_raw_png") <- NULL
                    }
                }
            }
        }
        if (length(pending_cache) > 0L) {
            .metaspace_cache_store(
                pending_cache,
                useCache = useCache,
                cacheDir = cacheDir
            )
        }
        names(all_images) <- ann_df$mz
        all_images
    }

    ##  Return public API (unchanged)
    list(
        query                 = query_graphql,
        get_results           = get_dataset_results,
        get_info              = get_dataset_info,
        get_ion_image_pixels  = get_ion_image_pixels,
        all_annotation_images = all_annotation_images,
        .png_dim              = .png_dim
    )
}


#' @title Core METASPACE Data Retrieval
#'
#' @description The main user-facing function to download annotations and ion
#'   images for a METASPACE dataset.
#'
#' @param datasetId Character string of the METASPACE dataset ID.
#' @param fdr Numeric, the FDR level threshold (default = 0.1).
#' @param database Character vector, specifying the database name and version
#'   (default = c("HMDB", "v4")).
#' @param includeImages Logical, if TRUE, downloads all ion image matrices
#'   (default = TRUE).
#' @param apiKey Optional character string, your METASPACE API key (default =
#'   NULL).
#' @param isotopeIdx Integer, index of the isotope image to download for all
#'   annotations (1 for main peak) (default = 1).
#' @param relative Logical, if TRUE, normalizes pixel intensities (0-1 range)
#'   (default = TRUE).
#' @param verbose Logical; show download messages and a progress bar (default =
#'   TRUE).
#'
#' @return A list with `annotations` (data.frame) and `images` (list of 2D
#'   matrices, with `NULL` for unavailable or failed downloads). Feature names
#'   are unique even when annotations have the same rounded m/z; the numeric
#'   `mz` column retains full precision.
#'
#' @inheritParams metaspaceClient
#' @importFrom dplyr select
#' @export
#'
#' @examples
#' client <- metaspaceClient(useCache = FALSE)
#' is.function(client$get_results)
#' # Querying a live METASPACE dataset requires an internet connection.
#' if (interactive()) {
#'     result <- getMetaspace("2020-12-07_03h16m14s",
#'         includeImages = FALSE,
#'         verbose = FALSE
#'     )
#'     head(result$annotations)
#' }
getMetaspace <- function(
    datasetId,
    fdr = 0.1,
    database = c("HMDB", "v4"),
    includeImages = TRUE,
    apiKey = NULL,
    isotopeIdx = 1,
    relative = TRUE,
    verbose = TRUE,
    BPPARAM = BiocParallel::SerialParam(progressbar = verbose),
    host = "https://metaspace2020.org",
    timeout = 30,
    retries = 3L,
    useCache = TRUE,
    cacheDir = NULL,
    allowInsecure = FALSE,
    allowCustomHost = FALSE
) {
    sm <- metaspaceClient(
        host = host,
        apiKey = apiKey,
        BPPARAM = BPPARAM,
        timeout = timeout,
        retries = retries,
        useCache = useCache,
        cacheDir = cacheDir,
        allowInsecure = allowInsecure,
        allowCustomHost = allowCustomHost
    )
    if (!is.numeric(isotopeIdx) || length(isotopeIdx) != 1L ||
        !is.finite(isotopeIdx) || isotopeIdx < 1 || isotopeIdx != floor(isotopeIdx)) {
        stop("isotopeIdx must be a positive integer.", call. = FALSE)
    }

    ann_df <- sm$get_results(datasetId, fdr = fdr, database = database)
    if (nrow(ann_df) == 0) stop("No annotations at FDR ", fdr, call. = FALSE)
    ann_df <- ann_df[order(ann_df$mz), ]
    mz_names <- make.unique(sprintf("%.5f", ann_df$mz))
    rownames(ann_df) <- mz_names

    images <- NULL
    if (includeImages) {
        verbose_message(
            paste0(
                "Downloading ",
                nrow(ann_df),
                " ion images (full matrices) ..."
            ),
            verbose = verbose
        )
        is_parallel <- !inherits(BPPARAM, "SerialParam")
        cached_paths <- character()
        if (is_parallel && isTRUE(useCache)) {
            all_urls <- vapply(seq_len(nrow(ann_df)), function(i) {
                available <- ann_df$isotopeImages[[i]]
                if (isotopeIdx <= length(available) && !is.null(available[[isotopeIdx]]$url)) {
                    as.character(available[[isotopeIdx]]$url)
                } else {
                    ""
                }
            }, character(1))
            cached_paths <- .metaspace_cache_lookup(
                all_urls,
                useCache = useCache,
                cacheDir = cacheDir
            )
        }
        mats <- BiocParallel::bplapply(seq_len(nrow(ann_df)), function(i) {
            row <- ann_df[i, , drop = FALSE]
            available <- row$isotopeImages[[1]]
            img_info <- if (isotopeIdx <= length(available)) available[[isotopeIdx]] else NULL
            if (!is_parallel) {
                return(tryCatch(
                    .metaspace_image_pixels(
                        img_info,
                        relative = relative,
                        timeout = timeout,
                        retries = retries,
                        useCache = useCache,
                        cacheDir = cacheDir
                    ),
                    error = function(e) {
                        warning(
                            "Failed to download ion image for ", mz_names[[i]], ": ",
                            conditionMessage(e),
                            call. = FALSE
                        )
                        NULL
                    }
                ))
            }
            url_val <- if (!is.null(img_info$url)) as.character(img_info$url) else ""
            hit_path <- if (nzchar(url_val) && url_val %in% names(cached_paths)) {
                unname(cached_paths[[url_val]])
            } else {
                NULL
            }
            tryCatch(
                .metaspace_image_pixels(
                    img_info,
                    relative = relative,
                    timeout = timeout,
                    retries = retries,
                    useCache = FALSE,
                    cacheDir = cacheDir,
                    cachedPath = hit_path,
                    deferCache = useCache
                ),
                error = function(e) {
                    warning(
                        "Failed to download ion image for ", mz_names[[i]], ": ",
                        conditionMessage(e),
                        call. = FALSE
                    )
                    NULL
                }
            )
        }, BPPARAM = BPPARAM)
        pending_cache <- list()
        for (i in seq_along(mats)) {
            if (!is.null(mats[[i]])) {
                raw_attr <- attr(mats[[i]], ".spamtp_raw_png", exact = TRUE)
                if (!is.null(raw_attr)) {
                    pending_cache[[length(pending_cache) + 1L]] <- raw_attr
                    attr(mats[[i]], ".spamtp_raw_png") <- NULL
                }
            }
        }
        if (length(pending_cache) > 0L) {
            .metaspace_cache_store(
                pending_cache,
                useCache = useCache,
                cacheDir = cacheDir
            )
        }
        names(mats) <- mz_names
        images <- mats
    }

    list(annotations = ann_df, images = images)
}


#' @title Convert METASPACE Images to Feature Matrix
#'
#' @description Transforms the list of 2D ion image matrices from \code{getMetaspace} into a single matrix suitable for spatial analysis packages.
#'
#' @param metaspaceData A list object returned by \code{getMetaspace}.
#' @param transform Logical. If TRUE, transposes each image matrix before
#'   flattening (e.g., to align coordinate systems) (default = FALSE).
#' @param verbose Boolean indicating whether to show the message. If TRUE the
#'   message will be shown, else the message will be suppressed (default = TRUE).
#' @param dropOffTissue Logical; exclude pixels that are `NA` across every ion
#'   image (for example off-tissue pixels masked by PNG alpha = 0; default =
#'   `TRUE`).
#'
#' @return A numeric matrix where rows are molecular features (m/z) and columns
#'   are spatial pixels (named 'x_y'). Missing images are omitted with a warning;
#'   if none are available, the function stops.
#'
#' @export
#'
#' @examples
#' images <- list(`100.00000` = matrix(1:6, 2), `200.00000` = matrix(6:1, 2))
#' metaspaceToFeatureMatrix(list(images = images), verbose = FALSE)
metaspaceToFeatureMatrix <- function(
    metaspaceData,
    transform = FALSE,
    verbose = TRUE,
    dropOffTissue = TRUE
) {
    if (is.null(metaspaceData$images) || length(metaspaceData$images) == 0) {
        stop(
            "Input 'metaspaceData' does not contain image matrices. Ensure includeImages=TRUE was used.",
            call. = FALSE
        )
    }
    missing_images <- vapply(metaspaceData$images, is.null, logical(1))
    if (all(missing_images)) {
        stop("No downloadable ion images are available for this selection.", call. = FALSE)
    }
    if (any(missing_images)) {
        warning("Omitting ", sum(missing_images), " annotation(s) without an ion image from the feature matrix.",
            call. = FALSE)
        metaspaceData$images <- metaspaceData$images[!missing_images]
    }
    if (transform) {
        metaspaceData$images <- lapply(metaspaceData$images, t)
    }

    # 1. Extract first image to get dimensions and create column names
    first_image <- metaspaceData$images[[1]]


    if (!is.matrix(first_image)) {
        stop(
            "Image data must be a matrix (full pixel grid). Ensure get_ion_image_pixels returns a matrix.",
            call. = FALSE
        )
    }

    # Get dimensions (rows = y, cols = x)
    h <- nrow(first_image)
    w <- ncol(first_image)

    # Create column names (pixel coordinates 'x_y')
    # We iterate x from 1 to w, and y from 1 to h
    x_coords <- rep(seq_len(w), each = h)
    y_coords <- rep(seq_len(h), times = w)
    pixel_names <- paste0(x_coords, "_", y_coords)

    # 2. Flatten all image matrices and combine into the final matrix
    # The final matrix will be (Features x Pixels)

    verbose_message(paste0(
        "Combining ", length(metaspaceData$images),
        " annotations into a feature matrix..."
    ), verbose)

    # Check for consistency
    consistent <- vapply(metaspaceData$images, function(mat) {
        is.matrix(mat) && nrow(mat) == h && ncol(mat) == w
    }, logical(1))
    if (!all(consistent)) {
        stop(
            "Image matrix ",
            which(!consistent)[1],
            " has inconsistent dimensions.",
            call. = FALSE
        )
    }

    flat_images_list <- lapply(metaspaceData$images, as.vector)

    # Combine list of vectors into a matrix (Features x Pixels)
    feature_matrix <- do.call(rbind, flat_images_list)

    # Assign column names (pixel coordinates)
    colnames(feature_matrix) <- pixel_names

    if (isTRUE(dropOffTissue)) {
        off_tissue <- colSums(!is.na(feature_matrix)) == 0L
        if (all(off_tissue)) {
            stop(
                "All pixels are masked off-tissue (NA across all ion images).",
                call. = FALSE
            )
        }
        if (any(off_tissue)) {
            feature_matrix <- feature_matrix[, !off_tissue, drop = FALSE]
        }
    }

    verbose_message(
        messageText = paste0(
            "Conversion complete. Matrix dimensions: ",
            paste(dim(feature_matrix), collapse = " rows x "),
            " columns"
        ),
        verbose = verbose
    )

    return(feature_matrix)
}


#' @title Load METASPACE Data as a SpatialExperiment
#'
#' @description Downloads METASPACE data, converts it to a feature matrix, and
#' packages it in a Bioconductor `SpatialExperiment`. Use explicit conversion
#' for other containers.
#' Coordinates are stored in `spatialCoords()` without redundant copies in
#' `colData()`; dataset and acquisition metadata remain in `colData()`.
#' Off-tissue pixels masked by PNG alpha = 0 are decoded as `NA` and excluded
#' from the returned `SpatialExperiment` by default so they do not become fake
#' zero observations.
#'
#' @param datasetId Character string of the METASPACE dataset ID.
#' @param fdr Numeric, the FDR level threshold (default = 0.1).
#' @param database Character vector, specifying the database name and version
#'   (default = c("HMDB", "v4")).
#' @param apiKey Optional character string, your METASPACE API key (default =
#'   NULL).
#' @param relative Logical, if TRUE, normalizes pixel intensities (0-1 range)
#'   (default = FALSE).
#' @param transform Boolean specifying whether to transform/flip the image
#'   (default = FALSE).
#' @param verbose Boolean indicating whether to show the message. If TRUE the
#'   message will be shown, else the message will be suppressed (default = TRUE).
#' @param returnType Output container; only `"SpatialExperiment"` is supported.
#' @param dropOffTissue Logical; exclude pixels masked off-tissue (`NA` across
#'   all ion images; default = `TRUE`).
#' @inheritParams getMetaspace
#'
#' @return A `SpatialExperiment`.
#'
#' @importFrom tidyr separate
#' @importFrom png readPNG
#' @importFrom dplyr select
#'
#' @export
#'
#' @examples
#' mock_images <- list(`181.07066` = matrix(c(NA, 10, 20, 30), nrow = 2))
#' mat <- metaspaceToFeatureMatrix(list(images = mock_images), verbose = FALSE)
#' dim(mat)
#' # Downloading a live METASPACE dataset requires an internet connection.
#' if (interactive()) {
#'     spe <- loadMetaspace("2020-12-07_03h16m14s", verbose = FALSE)
#'     plotSpatialFeature(spe, rownames(spe)[1])
#' }
loadMetaspace <- function(
    datasetId,
    fdr = 0.1,
    database = c("HMDB", "v4"),
    apiKey = NULL,
    relative = FALSE,
    transform = FALSE,
    verbose = TRUE,
    returnType = "SpatialExperiment",
    BPPARAM = BiocParallel::SerialParam(progressbar = verbose),
    host = "https://metaspace2020.org",
    timeout = 30,
    retries = 3L,
    useCache = TRUE,
    cacheDir = NULL,
    allowInsecure = FALSE,
    allowCustomHost = FALSE,
    dropOffTissue = TRUE
) {
    returnType <- match.arg(returnType)

    verbose_message(
        messageText = paste0(
            "Downloading dataset [",
            datasetId,
            "] from METASPACE... "
        ),
        verbose = verbose
    )

    data <- getMetaspace(
        datasetId = datasetId, fdr = fdr, database = database,
        includeImages = TRUE, apiKey = apiKey, relative = relative,
        verbose = verbose, BPPARAM = BPPARAM,
        host = host, timeout = timeout, retries = retries,
        useCache = useCache, cacheDir = cacheDir,
        allowInsecure = allowInsecure, allowCustomHost = allowCustomHost
    )

    verbose_message(
        messageText = "Gathering metabolite intensity values per pixel ...",
        verbose = verbose
    )

    sparse_matrix <- metaspaceToFeatureMatrix(
        data,
        transform = transform,
        verbose = verbose,
        dropOffTissue = dropOffTissue
    )
    features <- rownames(sparse_matrix)
    pixels <- colnames(sparse_matrix)

    pixel_data <- data.frame(pixel = pixels) %>% separate(
        col = "pixel",
        into = c("x", "y"),
        sep = "_",
        convert = TRUE
    )

    featureNames <- make.unique(paste0("mz-", features))
    rownames(sparse_matrix) <- featureNames
    pixel_metadata <- S4Vectors::DataFrame(
        metaspace_dataset = rep(datasetId, length(pixels)),
        fdr_threshold = rep(fdr, length(pixels)),
        database = rep(paste(database, collapse = "-"), length(pixels)),
        row.names = pixels
    )

    metaspace_metadata_names <- c(
        "formula", "adduct", "chemMod", "neutralLoss", "mz", "msm",
        "fdr", "rhoSpatial", "rhoSpectral", "moc", "offSample", "intensity", "moleculeNames"
    )

    availableMetadata <- intersect(
        metaspace_metadata_names,
        colnames(data$annotations)
    )
    annotation_rows <- match(features, names(data$images))
    if (anyNA(annotation_rows) || any(annotation_rows > nrow(data$annotations))) {
        stop("Ion image names cannot be aligned to annotation rows.", call. = FALSE)
    }
    featureMetadata <- data$annotations[annotation_rows, availableMetadata, drop = FALSE]
    featureMetadata$raw_mz <- featureMetadata$mz
    featureMetadata$mz <- featureMetadata$raw_mz
    featureMetadata$mz_names <- featureNames
    rownames(featureMetadata) <- featureNames
    object <- SpatialExperiment::SpatialExperiment(
        assays = list(counts = Matrix::Matrix(sparse_matrix, sparse = TRUE)),
        rowData = S4Vectors::DataFrame(featureMetadata),
        colData = S4Vectors::DataFrame(pixel_metadata),
        spatialCoords = as.matrix(pixel_data[, c("x", "y"), drop = FALSE]),
        sample_id = datasetId
    )
    S4Vectors::metadata(object)$metaspace <- list(
        dataset_id = datasetId,
        fdr = fdr,
        database = database,
        relative = relative
    )
    object
}
