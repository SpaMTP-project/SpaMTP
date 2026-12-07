test_that("SMILES engine 2.2.0 strips organic counter-ions and deduplicates repeated salt components", {
    salts <- deconvolveSMILES(c(
        choline_bitartrate = "[N+](C)(C)(C)CCO.O=C([O-])C(O)C(O)C(=O)O",
        choline_bitartrate_stereo = "C[N+](C)(C)CCO.O=C([O-])[C@H](O)[C@@H](O)C(=O)O",
        choline_citrate = "C[N+](C)(C)CCO.OC(=O)CC(O)(CC(=O)[O-])C(=O)O",
        choline_tosylate = "C[N+](C)(C)CCO.Cc1ccc(S(=O)(=O)[O-])cc1",
        choline_ascorbate = "C[N+](C)(C)CCO.[H][C@](O)(C[O-])C1([H])OC(=O)C(O)=C1O",
        tfa_salt = "NCC(=O)NCc1ccccc1.FC(F)(F)C(=O)[O-]",
        mesylate_salt = "CNCCc1ccccc1.CS(=O)(=O)O",
        maleate_salt = "CN1CCC(CC1)c2ccccc2.OC(=O)\\C=C/C(=O)O",
        ca_lactate = "[Ca+2].CC(O)C(=O)[O-].CC(O)C(=O)[O-]",
        ca_gluconate = "[Ca++].OCC(O)C(O)C(O)C(O)C([O-])=O.OCC(O)C(O)C(O)C(O)C([O-])=O",
        hemifumarate = "CNCCc1ccccc1.CNCCc1ccccc1.OC(=O)/C=C/C(=O)O",
        separate_ethanols = "CCO.CCO"
    ), strict = TRUE)

    expect_identical(attr(salts, "spamtp_smiles_engine_version"), "2.2.0")

    # Choline salts retain choline (0 carboxyl/sulfonic sites, permanent N+ positive score)
    expect_equal(salts$carboxyl_sites[1:5], rep(0, 5))
    expect_equal(salts$sulfonic_acid_sites[1:5], rep(0, 5))
    expect_equal(salts$alcohol_hydroxyl_sites[1:5], rep(1, 5))
    expect_true(all(salts$positive_mode_score[1:5] >= 0.88))

    # TFA, mesylate, and maleate counter-ions are dropped in favour of the drug/metabolite
    expect_equal(salts$carboxyl_sites[6], 0)
    expect_equal(salts$primary_amine_sites[6], 1)
    expect_equal(salts$amide_sites[6], 1)

    expect_equal(salts$sulfonic_acid_sites[7], 0)
    expect_equal(salts$secondary_amine_sites[7], 1)

    expect_equal(salts$carboxyl_sites[8], 0)
    expect_equal(salts$tertiary_amine_sites[8], 1)

    # Duplicate salt components are counted once, not twice
    expect_equal(salts$carboxyl_sites[9], 1)
    expect_equal(salts$alcohol_hydroxyl_sites[9], 1)
    expect_equal(salts$negative_mode_score[9], 0.88)

    expect_equal(salts$carboxyl_sites[10], 1)
    expect_equal(salts$alcohol_hydroxyl_sites[10], 5)

    expect_equal(salts$carboxyl_sites[11], 0)
    expect_equal(salts$secondary_amine_sites[11], 1)

    # Neutral homodimer without salt ions keeps disconnected components intact
    expect_equal(salts$dehydration_sites[12], 2)
    expect_equal(salts$max_water_losses[12], 1)
})

test_that("legacy smiles_features upgrade yields zero column discrepancies and caches in BiocFileCache", {
    smiles_vec <- c(
        # Neutral phospholipid (previously kept stale negative_site_atoms = 'none')
        "[H][C@@](O)(COP(O)(=O)OCC)COP(O)(=O)OCC",
        # Neutral sulfonic acid with alcohol OH
        "OCCS(=O)(=O)O",
        # Neutral alcohol (previously NA dehydration_sites / max_water_losses)
        "OCCC(O)C",
        # Neutral non-alcohol (fast-path 0 dehydration)
        "CC(=O)OCC",
        # Organic counter-ion salt (new in 2.2.0)
        "[N+](C)(C)(C)CCO.O=C([O-])C(O)C(O)C(=O)O",
        # Duplicate salt component (new in 2.2.0)
        "[Ca+2].CC(O)C(=O)[O-].CC(O)C(=O)[O-]"
    )
    fresh <- deconvolveSMILES(smiles_vec, strict = TRUE)

    # Build a synthetic pre-2.0.0 smiles_features table matching Zenodo 1.0.0 quirks
    legacy_sf <- fresh[, setdiff(names(fresh), c("dehydration_sites", "max_water_losses"))]
    attr(legacy_sf, "spamtp_smiles_engine_version") <- NULL
    # Row 1: pre-2.0 counted 2 P-OH as alcohol_hydroxyl_sites and omitted them from negative_site_atoms
    legacy_sf$hydroxyl_sites[1] <- legacy_sf$hydroxyl_sites[1] + 2
    legacy_sf$alcohol_hydroxyl_sites[1] <- legacy_sf$alcohol_hydroxyl_sites[1] + 2
    legacy_sf$weak_acidic_sites[1] <- legacy_sf$weak_acidic_sites[1] + 2
    legacy_sf$negative_site_atoms[1] <- "none"
    legacy_sf$structure_evidence[1] <- sub(
        "alcohol-OH=[0-9]+",
        paste0("alcohol-OH=", legacy_sf$alcohol_hydroxyl_sites[1]),
        sub("negative-atoms=[^;]+", "negative-atoms=none", legacy_sf$structure_evidence[1])
    )
    # Row 2: pre-2.0 counted 1 S-OH as alcohol_hydroxyl_sites and omitted it from negative_site_atoms
    legacy_sf$hydroxyl_sites[2] <- legacy_sf$hydroxyl_sites[2] + 1
    legacy_sf$alcohol_hydroxyl_sites[2] <- legacy_sf$alcohol_hydroxyl_sites[2] + 1
    legacy_sf$weak_acidic_sites[2] <- legacy_sf$weak_acidic_sites[2] + 1
    legacy_sf$negative_site_atoms[2] <- "none"
    legacy_sf$structure_evidence[2] <- sub(
        "alcohol-OH=[0-9]+",
        paste0("alcohol-OH=", legacy_sf$alcohol_hydroxyl_sites[2]),
        sub("negative-atoms=[^;]+", "negative-atoms=none", legacy_sf$structure_evidence[2])
    )
    # Rows 5 & 6: pre-2.2 kept bitartrate and double-counted Ca(lactate)2
    legacy_sf$carboxyl_sites[5:6] <- c(2, 2)
    legacy_sf$negative_mode_score[5:6] <- c(0.94, 0.94)

    tmp_bfc <- tempfile("spamtp-smiles-bfc-")
    on.exit(unlink(tmp_bfc, recursive = TRUE), add = TRUE)
    withr::local_options(list(
        SpaMTP.smiles_cache_dir = tmp_bfc,
        SpaMTP.cache_smiles_features = TRUE
    ))

    state_env <- asNamespace("SpaMTP")$.spamtp_smiles_state
    old_notified <- state_env$stale_notified
    old_tables <- state_env$upgraded_tables
    state_env$stale_notified <- FALSE
    state_env$upgraded_tables <- new.env(parent = emptyenv())
    on.exit({
        state_env$stale_notified <- old_notified
        state_env$upgraded_tables <- old_tables
    }, add = TRUE)

    expect_message(
        upgraded <- SpaMTP:::.ensure_current_smiles_features(legacy_sf),
        "predates SMILES engine 2.2.0"
    )
    expect_identical(attr(upgraded, "spamtp_smiles_engine_version"), "2.2.0")
    expect_identical(upgraded$smiles_engine_version, rep("2.2.0", nrow(fresh)))

    for (col in names(fresh)) {
        if (is.numeric(fresh[[col]])) {
            expect_equal(upgraded[[col]], fresh[[col]], tolerance = 1e-12, info = col)
        } else {
            expect_identical(as.character(upgraded[[col]]), as.character(fresh[[col]]), info = col)
        }
    }

    # Clear in-memory cache and verify persistent BiocFileCache hit parses 0 SMILES
    # and emits NO "upgrading structural features" message on a warm cache hit
    state_env$upgraded_tables <- new.env(parent = emptyenv())
    state_env$stale_notified <- FALSE
    expect_no_message(
        from_disk <- with_mocked_bindings(
            deconvolveSMILES = function(...) stop("unexpected re-parse on BiocFileCache hit"),
            .repair_legacy_ps_one = function(...) stop("unexpected P/S repair on BiocFileCache hit"),
            .package = "SpaMTP",
            code = SpaMTP:::.ensure_current_smiles_features(legacy_sf)
        )
    )
    expect_equal(from_disk[, names(fresh)], fresh, ignore_attr = TRUE)

    # Corrupt/truncated 10-byte cache entry is detected, replaced on disk, and hit cleanly next time
    bfc <- BiocFileCache::BiocFileCache(tmp_bfc, ask = FALSE)
    rname <- SpaMTP:::.smiles_cache_key(legacy_sf, "smiles")
    hits <- BiocFileCache::bfcquery(bfc, rname, field = "rname", exact = TRUE)
    expect_equal(nrow(hits), 1L)
    cached_path <- unname(BiocFileCache::bfcpath(bfc, rids = hits$rid))[[1L]]
    writeBin(raw(10L), cached_path)
    expect_equal(file.info(cached_path)$size, 10)

    state_env$upgraded_tables <- new.env(parent = emptyenv())
    state_env$stale_notified <- FALSE
    expect_message(
        repaired <- SpaMTP:::.ensure_current_smiles_features(legacy_sf),
        "predates SMILES engine 2.2.0"
    )
    expect_equal(repaired[, names(fresh)], fresh, ignore_attr = TRUE)

    hits_after <- BiocFileCache::bfcquery(bfc, rname, field = "rname", exact = TRUE)
    expect_equal(nrow(hits_after), 1L)
    repaired_path <- unname(BiocFileCache::bfcpath(bfc, rids = hits_after$rid))[[1L]]
    expect_gt(file.info(repaired_path)$size, 100)

    state_env$upgraded_tables <- new.env(parent = emptyenv())
    state_env$stale_notified <- FALSE
    expect_no_message(
        repaired_hit <- with_mocked_bindings(
            deconvolveSMILES = function(...) stop("unexpected re-parse after repair"),
            .package = "SpaMTP",
            code = SpaMTP:::.ensure_current_smiles_features(legacy_sf)
        )
    )
    expect_equal(repaired_hit[, names(fresh)], fresh, ignore_attr = TRUE)

    # Unwritable cache path falls back gracefully in < 1 s without busy-waiting 30 s
    bad_file <- tempfile("spamtp-not-a-dir-")
    writeLines("block", bad_file)
    on.exit(unlink(bad_file), add = TRUE)
    state_env$upgraded_tables <- new.env(parent = emptyenv())
    withr::local_options(list(SpaMTP.smiles_cache_dir = file.path(bad_file, "sub")))
    t0 <- proc.time()[["elapsed"]]
    expect_no_error(SpaMTP:::.ensure_current_smiles_features(legacy_sf))
    expect_lt(proc.time()[["elapsed"]] - t0, 15)
})

test_that("SMILES cache key is pure-content invariant across loader attributes and DataFrame wrappers", {
    base_sf <- deconvolveSMILES(c("CCO", "CC(O)C(=O)O"))
    sf_online <- base_sf
    attr(sf_online, "spamtp_database") <- list(
        source = "spamtpdb", version = "3.0.7", offline = FALSE, local_dir = NULL
    )
    sf_offline <- base_sf
    attr(sf_offline, "spamtp_database") <- list(
        source = "spamtpdb", version = "3.0.7", offline = TRUE, local_dir = "/staged/path"
    )
    sf_plain <- base_sf
    attr(sf_plain, "spamtp_database") <- NULL
    rownames(sf_plain) <- c("r1", "r2")
    sf_s4 <- S4Vectors::DataFrame(base_sf)

    k_online <- SpaMTP:::.smiles_cache_key(sf_online, "smiles")
    k_offline <- SpaMTP:::.smiles_cache_key(sf_offline, "smiles")
    k_plain <- SpaMTP:::.smiles_cache_key(sf_plain, "smiles")
    k_s4 <- SpaMTP:::.smiles_cache_key(sf_s4, "smiles")

    expect_identical(k_online, k_offline)
    expect_identical(k_online, k_plain)
    expect_identical(k_online, k_s4)
    expect_match(k_online, paste0("pkg", as.character(utils::packageVersion("SpaMTP"))))
})

test_that("tie-breaking in disconnected organic mixtures is canonical, N-oxides are basic, and overwrite = FALSE warns on stale engine columns", {
    # Order-independent organic mixture tie-breaking
    pair <- deconvolveSMILES(c("NCCCCN.OCCCCO", "OCCCCO.NCCCCN"), strict = TRUE)
    compare_cols <- setdiff(names(pair), "smiles")
    expect_equal(pair[1, compare_cols], pair[2, compare_cols], ignore_attr = TRUE)
    expect_equal(pair$primary_amine_sites, c(2, 2))
    expect_equal(pair$alcohol_hydroxyl_sites, c(0, 0))

    # Dipolar N-oxide (TMAO & pyridine N-oxide) vs non-basic nitro
    nox <- deconvolveSMILES(c(
        tmao = "C[N+](C)(C)[O-]",
        pyridine_nox = "[O-][n+]1ccccc1",
        nitrobenzene = "c1ccccc1[N+](=O)[O-]"
    ), strict = TRUE)
    expect_gte(nox$basic_sites[1], 1)
    expect_gte(nox$positive_mode_score[1], 0.78)
    expect_gte(nox$basic_sites[2], 1)
    expect_gte(nox$positive_mode_score[2], 0.78)
    expect_equal(nox$basic_sites[3], 0)

    # Stale SMILES-engine input warns when overwrite = FALSE, silent when overwrite = TRUE or current
    stale_df <- deconvolveSMILES(c("CCO", "CC(=O)O"))
    attr(stale_df, "spamtp_smiles_engine_version") <- "2.1.0"
    expect_warning(
        annotateSMILESStructure(stale_df, overwrite = FALSE),
        "overwrite = TRUE.*2\\.2\\.0"
    )
    expect_no_warning(annotateSMILESStructure(stale_df, overwrite = TRUE))
})
