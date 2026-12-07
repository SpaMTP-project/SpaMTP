test_that("charged phosphate, sulfonate, and carboxylate anions neutralise to match neutral forms", {
    pairs <- list(
        g6p = c(
            neutral = "O=P(O)(O)OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@@H]1O",
            charged = "O=P([O-])([O-])OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@@H]1O"
        ),
        atp = c(
            neutral = "Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)(O)OP(=O)(O)OP(=O)(O)O)[C@@H](O)[C@H]1O",
            charged = "Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)([O-])OP(=O)([O-])OP(=O)([O-])[O-])[C@@H](O)[C@H]1O"
        ),
        taurine = c(
            neutral = "NCCS(=O)(=O)O",
            charged = "[NH3+]CCS(=O)(=O)[O-]"
        ),
        taurocholate = c(
            neutral = "C[C@H](CCC(=O)NCCS(=O)(=O)O)[C@H]1CC[C@H]2[C@@H]3[C@H](O)C[C@@H]4C[C@H](O)CC[C@]4(C)[C@H]3C[C@H](O)[C@]12C",
            charged = "C[C@H](CCC(=O)NCCS(=O)(=O)[O-])[C@H]1CC[C@H]2[C@@H]3[C@H](O)C[C@@H]4C[C@H](O)CC[C@]4(C)[C@H]3C[C@H](O)[C@]12C"
        ),
        acetate = c(
            neutral = "CC(=O)O",
            charged = "CC(=O)[O-]"
        ),
        glycine = c(
            neutral = "NCC(=O)O",
            charged = "[NH3+]CC(=O)[O-]"
        )
    )
    cols <- c(
        "carboxyl_sites", "phosphate_acid_sites", "sulfonic_acid_sites",
        "primary_amine_sites", "acidic_sites", "basic_sites",
        "negative_mode_score", "positive_mode_score",
        "alkali_affinity_score", "neutral_mass_score"
    )
    for (name in names(pairs)) {
        res <- deconvolveSMILES(pairs[[name]], strict = TRUE)
        expect_identical(
            attr(res, "spamtp_smiles_engine_version"),
            SpaMTP:::.SPAMTP_SMILES_ENGINE_VERSION
        )
        expect_equal(res[1, cols], res[2, cols], ignore_attr = TRUE, info = name)
        expect_true(res$negative_mode_score[2] >= 0.88 - 1e-12, label = name)
    }

    g6p_res <- deconvolveSMILES(pairs$g6p)
    expect_equal(g6p_res$phosphate_acid_sites, c(2, 2))
    expect_equal(g6p_res$negative_mode_score, c(0.94, 0.94))

    tauro_res <- deconvolveSMILES(pairs$taurocholate)
    expect_equal(tauro_res$sulfonic_acid_sites, c(1, 1))
    expect_equal(tauro_res$negative_mode_score, c(0.88, 0.88))
})

test_that("quaternary zwitterions (PC/SM) and choline preserve permanent positive charge without inflating negative scores", {
    pc <- "CCCCCCCCCCCCCCCC(=O)OCC(COP(=O)([O-])OCC[N+](C)(C)C)OC(=O)CCCCCCCC=CCCCCCCCC"
    sm <- "CCCCCCCCCCCCC/C=C/[C@H](O)[C@H](COP(=O)([O-])OCC[N+](C)(C)C)NC(=O)CCCCCCCCCCCCCCC"
    pe <- "CCCCCCCCCCCCCCCC(=O)OCC(COP(=O)([O-])OCC[NH3+])OC(=O)CCCCCCCC=CCCCCCCCC"
    choline <- "C[N+](C)(C)CCO"
    phosphocholine_anion <- "C[N+](C)(C)CCOP(=O)([O-])[O-]"
    nitro_phosphate <- "[O-][N+](=O)c1ccc(OP([O-])([O-])=O)cc1"

    res <- deconvolveSMILES(c(pc, sm, pe, choline, phosphocholine_anion, nitro_phosphate), strict = TRUE)
    # PC and SM keep phosphodiester [O-] counter-balanced with quaternary N+,
    # while permanent organic cation gives high positive-mode prior (>= 0.88)
    expect_equal(res$phosphate_acid_sites[1:2], c(0, 0))
    expect_equal(res$acidic_sites[1:2], c(0, 0))
    expect_lt(res$negative_mode_score[1], 0.5)
    expect_lt(res$negative_mode_score[2], 0.5)
    expect_gte(res$positive_mode_score[1], 0.88)
    expect_gte(res$positive_mode_score[2], 0.88)

    # PE has protonatable [NH3+], so zwitterion neutralises to amine + phosphoric diester
    expect_equal(res$phosphate_acid_sites[3], 1)
    expect_equal(res$primary_amine_sites[3], 1)
    expect_equal(res$negative_mode_score[3], 0.88)

    # Choline retains permanent quaternary positive charge
    expect_equal(res$positive_mode_score[4], 1)

    # Phosphocholine anion (net -1) leaves 1 [O-] paired with [N+] and protonates 1 [O-]
    expect_equal(res$phosphate_acid_sites[5], 1)
    expect_equal(res$negative_mode_score[5], 0.88)

    # 4-nitrophenyl phosphate keeps nitro dipolar bond intact and protonates both phosphate O-
    expect_equal(res$phosphate_acid_sites[6], 2)
    expect_equal(res$negative_mode_score[6], 0.94)
})

test_that("annotateSMILESStructure stamps version accurately and updates proton_bound_source when overwrite = TRUE", {
    df <- S4Vectors::DataFrame(
        smiles = c("O=P([O-])([O-])OCC", "CC(=O)[O-]"),
        max_exchangeable_protons = c(99, 99),
        proton_bound_source = c("provided", "provided")
    )
    # Retaining pre-existing unversioned columns must NOT falsely stamp 2.1.0
    kept <- annotateSMILESStructure(df, overwrite = FALSE)
    expect_null(attr(kept, "spamtp_smiles_engine_version", exact = TRUE))
    expect_null(S4Vectors::metadata(kept)$spamtp_smiles_engine_version)
    expect_equal(kept$max_exchangeable_protons, c(99, 99))
    expect_identical(kept$proton_bound_source, c("provided", "provided"))

    # Overwriting all columns stamps 2.2.0
    replaced <- annotateSMILESStructure(df, overwrite = TRUE)
    expect_identical(attr(replaced, "spamtp_smiles_engine_version"), "2.2.0")
    expect_identical(S4Vectors::metadata(replaced)$spamtp_smiles_engine_version, "2.2.0")
    expect_equal(replaced$max_exchangeable_protons, c(2, 1))
    expect_identical(replaced$proton_bound_source, c("SMILES-inferred", "SMILES-inferred"))

    # Fresh input without pre-existing structural columns stamps 2.2.0 even when overwrite = FALSE
    fresh_df <- S4Vectors::DataFrame(smiles = c("CCO", "CC(=O)O"))
    fresh_ann <- annotateSMILESStructure(fresh_df, overwrite = FALSE)
    expect_identical(attr(fresh_ann, "spamtp_smiles_engine_version"), "2.2.0")
    expect_identical(S4Vectors::metadata(fresh_ann)$spamtp_smiles_engine_version, "2.2.0")
})

test_that("disconnected inorganic counter-ions are stripped and inner salts retain positive prior", {
    salts <- deconvolveSMILES(c(
        na_acetate = "[Na+].CC(=O)[O-]",
        acetic_acid = "CC(=O)O",
        k_na_g1p = "[K+].[O-]P(=O)([O-])OC.[Na+]",
        choline_cl = "[Cl-].C[N+](C)(C)CCO",
        nh4_acetate = "[NH4+].CC(=O)[O-]",
        choline_oh = "[OH-].C[N+](C)(C)CCO",
        betaine = "C[N+](C)(C)CC(=O)[O-]",
        carnitine = "C[N+](C)(C)CC(O)CC(=O)[O-]",
        inorganic_only = "[Na+].[Cl-]"
    ), strict = TRUE)

    expect_equal(salts$carboxyl_sites[1], 1)
    expect_equal(salts$negative_mode_score[1], 0.88)
    expect_equal(salts[1, c("carboxyl_sites", "negative_mode_score", "positive_mode_score")],
        salts[2, c("carboxyl_sites", "negative_mode_score", "positive_mode_score")],
        ignore_attr = TRUE
    )
    expect_equal(salts$phosphate_acid_sites[3], 2)
    expect_equal(salts$positive_mode_score[4], 1)
    expect_equal(salts$carboxyl_sites[5], 1)
    expect_equal(salts$positive_mode_score[6], 1)
    expect_equal(salts$carboxyl_sites[7:8], c(0, 0))
    expect_gte(salts$positive_mode_score[7], 0.88)
    expect_gte(salts$positive_mode_score[8], 0.88)
    expect_true(salts$structure_valid[9])
})

test_that("buildMZAnnotationIndex records smiles_engine_version, respects custom runtime caps, and upgrades genuine Zenodo rows", {
    # Genuine pre-2.0.0 Zenodo 3.0.7 smiles_features rows
    zenodo_sf <- data.frame(
        smiles = c(
            "CCCCCCCCCCCCCCCC(=O)OCC(COP([O-])(=O)OCC[N+](C)(C)C)OC(=O)CCCCCCCCCCCCCCC",
            "C=1(N=C(C(=CC1Cl)Cl)Cl)O",
            "OC1O[C@H](COP([O-])([O-])=O)[C@@H](O)[C@H]1O",
            "[NH3+]CCC[NH3+]",
            "[Na+].CC([O-])=O",
            "C[N+](C)(C)CC([O-])=O",
            "CCCCCCCCCCCCC\\C=C\\[C@@H](O)[C@@H](N)CO",
            "OCC(=O)[C@@H](O)[C@H](O)[C@H](O)COP(O)(O)=O"
        ),
        structure_backend = rep("SpaMTP-native", 8),
        structure_valid = rep(TRUE, 8),
        structure_message = rep("parsed", 8),
        carboxyl_sites = c(0, 0, 0, 0, 1, 1, 0, 0),
        hydroxyl_sites = c(0, 1, 3, 0, 0, 0, 2, 6),
        alcohol_hydroxyl_sites = c(0, 1, 3, 0, 0, 0, 2, 6),
        phenolic_hydroxyl_sites = rep(0, 8),
        ketone_sites = c(0, 0, 0, 0, 0, 0, 0, 1),
        aldehyde_sites = rep(0, 8),
        carbonyl_sites = c(2, 0, 0, 0, 1, 1, 0, 1),
        primary_amine_sites = c(0, 0, 0, 2, 0, 0, 1, 0),
        secondary_amine_sites = rep(0, 8),
        tertiary_amine_sites = c(1, 0, 0, 0, 0, 1, 0, 0),
        aromatic_nitrogen_sites = rep(0, 8),
        amide_sites = rep(0, 8),
        phosphate_acid_sites = c(0, 0, 0, 0, 0, 0, 0, 2),
        sulfonic_acid_sites = rep(0, 8),
        thiol_sites = rep(0, 8),
        catechol_sites = rep(0, 8),
        acidic_sites = c(0, 0, 0, 0, 1, 1, 0, 2),
        weak_acidic_sites = c(0, 1, 3, 0, 0, 0, 2, 6),
        basic_sites = c(1, 0, 0, 2, 0, 1, 1, 0),
        proton_acceptor_sites = c(8, 1, 5, 0, 2, 2, 1, 3),
        alkali_binding_sites = c(8, 2, 8, 0, 2, 2, 3, 9),
        alkali_chelation_motifs = c(8, 1, 7, 0, 1, 1, 0, 6),
        max_exchangeable_protons = c(0, 0, 0, 0, 1, 1, 0, 2),
        fmp10_reactive_sites = c(0, 0, 0, 2, 0, 0, 1, 0),
        positive_mode_score = c(0.85, 0.47, 0.67, 0.92, 0.52, 0.85, 0.85, 0.57),
        negative_mode_score = c(0.15, 0.33, 0.39, 0.15, 0.88, 0.88, 0.36, 0.94),
        alkali_affinity_score = c(0.99, 0.63, 0.99, 0.15, 0.63, 0.63, 0.59, 0.99),
        neutral_mass_score = c(1, 1, 0.4, 0.4, 1, 1, 1, 1),
        positive_site_atoms = c("O17,O18,O22,O24,O25,O26,O33,O35", "N2", "O3,O6,O8,O9,O10", "none", "O4,O5", "O7,O8", "N19", "O4,O12,O16"),
        negative_site_atoms = c("none", "none", "none", "none", "O4", "O7", "none", "none"),
        alkali_site_atoms = c("O17,O18,O22,O24,O25,O26,O33,O35", "N2,O10", "O1,O3,O6,O8,O9,O10,O12,O14", "none", "O4,O5", "O7,O8", "O17,N19,O21", "O1,O4,O6,O8,O10,O12,O14,O15,O16"),
        structure_evidence = rep("legacy", 8),
        stringsAsFactors = FALSE
    )

    db_zen <- data.frame(
        ramp_id = paste0("RAMP_C_", seq_len(8)),
        mol_formula = c("C40H80NO8P", "C6H3Cl3NO", "C5H11O8P", "C3H12N2", "C2H3NaO2", "C5H11NO2", "C18H37NO2", "C6H13O9P"),
        monoisotop_mass = c(733.5621, 210.9202, 230.0192, 76.1000, 82.0031, 117.0790, 299.2824, 260.0297),
        iso_smiles = zenodo_sf$smiles,
        stringsAsFactors = FALSE
    )
    attr(db_zen, "spamtp_database") <- list(source = "spamtpdb", version = "3.0.7")

    local_mocked_bindings(
        .spamtp_db_resource = function(resource, ...) {
            if (identical(resource, "smiles_features")) return(zenodo_sf)
            stop("unexpected resource: ", resource)
        }
    )
    state_env <- asNamespace("SpaMTP")$.spamtp_smiles_state
    old_flag <- state_env$stale_notified
    old_cache <- state_env$refreshed_smiles
    state_env$stale_notified <- FALSE
    state_env$refreshed_smiles <- NULL
    on.exit({
        state_env$stale_notified <- old_flag
        state_env$refreshed_smiles <- old_cache
    }, add = TRUE)

    expect_message(
        idx_up <- buildMZAnnotationIndex(
            db_zen, polarity = "positive", adducts = "M+H",
            collapseIsomers = FALSE, inferStructure = "auto", minStructureScore = 0
        ),
        "predates SMILES engine 2.2.0"
    )
    expect_identical(idx_up$smiles_engine_version, "2.2.0")
    expect_output(print(idx_up), "SMILES engine version: 2.2.0")

    fresh_zen <- deconvolveSMILES(zenodo_sf$smiles)
    num_cols <- c(
        "carboxyl_sites", "hydroxyl_sites", "alcohol_hydroxyl_sites",
        "phenolic_hydroxyl_sites", "ketone_sites", "aldehyde_sites",
        "carbonyl_sites", "primary_amine_sites", "secondary_amine_sites",
        "tertiary_amine_sites", "aromatic_nitrogen_sites", "amide_sites",
        "phosphate_acid_sites", "sulfonic_acid_sites", "thiol_sites",
        "catechol_sites", "acidic_sites", "weak_acidic_sites", "basic_sites",
        "proton_acceptor_sites", "alkali_binding_sites",
        "alkali_chelation_motifs", "max_exchangeable_protons",
        "fmp10_reactive_sites", "positive_mode_score", "negative_mode_score",
        "alkali_affinity_score", "neutral_mass_score"
    )
    for (col in num_cols) {
        expect_equal(idx_up$compounds[[col]], fresh_zen[[col]], tolerance = 1e-9, info = col)
    }

    # Custom non-SpaMTPdb table > 100 rows strictly obeys SpaMTP.max_runtime_smiles
    custom_big <- data.frame(
        formula = rep("C2H6O", 120),
        exactmass = rep(46.04186, 120),
        smiles = paste0("C", strrep("C", seq_len(120)), "O"),
        stringsAsFactors = FALSE
    )
    withr::local_options(SpaMTP.max_runtime_smiles = 10L)
    expect_warning(
        idx_cap <- buildMZAnnotationIndex(custom_big, adducts = "M+H", collapseIsomers = FALSE),
        "Skipping runtime SMILES decomposition"
    )
    expect_true(is.na(idx_cap$smiles_engine_version))
})

test_that("buildMZAnnotationIndex detects stale precomputed smiles_features and refreshes charged anions", {
    g6p_smiles <- "O=P([O-])([O-])OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@@H]1O"
    neutral_smiles <- "CC(O)C(=O)O"
    db <- data.frame(
        formula = c("C6H13O9P", "C3H6O3"),
        exactmass = c(260.029718, 90.031694),
        isomers_names = c("G6P anion", "lactic acid"),
        iso_smiles = c(g6p_smiles, neutral_smiles),
        stringsAsFactors = FALSE
    )
    attr(db, "spamtp_database") <- list(source = "spamtpdb", version = "3.0.7")

    # Simulate pre-2.0.0 precomputed smiles_features where charged phosphate got 0 sites / 0.36 score
    stale_sf <- deconvolveSMILES(c(g6p_smiles, neutral_smiles))
    attr(stale_sf, "spamtp_smiles_engine_version") <- NULL
    stale_sf$phosphate_acid_sites[1] <- 0
    stale_sf$acidic_sites[1] <- 0
    stale_sf$max_exchangeable_protons[1] <- 0
    stale_sf$negative_mode_score[1] <- 0.36

    local_mocked_bindings(
        .spamtp_db_resource = function(resource, ...) {
            if (identical(resource, "smiles_features")) return(stale_sf)
            stop("unexpected resource: ", resource)
        }
    )
    state_env <- asNamespace("SpaMTP")$.spamtp_smiles_state
    old_flag <- state_env$stale_notified
    old_cache <- state_env$refreshed_smiles
    state_env$stale_notified <- FALSE
    state_env$refreshed_smiles <- NULL
    on.exit({
        state_env$stale_notified <- old_flag
        state_env$refreshed_smiles <- old_cache
    }, add = TRUE)

    expect_message(
        idx <- buildMZAnnotationIndex(
            db, polarity = "negative", adducts = "M-H",
            collapseIsomers = FALSE, inferStructure = "auto"
        ),
        "predates SMILES engine 2.2.0"
    )
    g6p_row <- idx$compounds$isomers_names == "G6P anion"
    expect_equal(idx$compounds$phosphate_acid_sites[g6p_row], 2)
    expect_equal(idx$compounds$negative_mode_score[g6p_row], 0.94)

    # Current-version precomputed table does not emit the stale message or recompute
    current_sf <- deconvolveSMILES(c(g6p_smiles, neutral_smiles))
    current_sf$negative_mode_score[1] <- 0.77 # sentinel to verify not overwritten when current
    local_mocked_bindings(
        .spamtp_db_resource = function(resource, ...) current_sf
    )
    state_env$stale_notified <- FALSE
    expect_silent(
        idx_cur <- buildMZAnnotationIndex(
            db, polarity = "negative", adducts = "M-H",
            collapseIsomers = FALSE, inferStructure = "auto"
        )
    )
    expect_equal(idx_cur$compounds$negative_mode_score[idx_cur$compounds$isomers_names == "G6P anion"], 0.77)
})
