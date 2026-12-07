test_that("validated adduct rules are charge balanced", {
    rules <- adductRules("both")
    charged <- rules$polarity != "neutral"
    expect_true(all(rules$added_charge[charged] - rules$loss_h[charged] ==
        rules$charge[charged]))
    expect_true(all(rules$n_molecules >= 1))
    expect_true(all(rules$charge != 0))
})

test_that("2HG positive adduct masses use explicit ion masses", {
    target <- data.frame(
        formula = "C5H8O5",
        exactmass = 148.037173366,
        isomers = "HMDB0000606",
        isomers_inchikey = "HWXBTNAVRSUOJR-GSVOUGTGSA-N",
        isomers_names = "D-2-Hydroxyglutaric acid",
        max_exchangeable_protons = 2
    )
    index <- buildMZAnnotationIndex(
        target,
        adducts = c("[M+H]+", "M+Na", "M+2Na-H", "2M+H")
    )
    expected <- c(
        "M+H" = 149.044449366,
        "M+Na" = 171.026393366,
        "M+2Na-H" = 193.008337366,
        "2M+H" = 297.081622732
    )
    actual <- setNames(
        index$expected_mz,
        index$rules$name[index$rule_idx]
    )
    expect_equal(actual[names(expected)], expected, tolerance = 1e-10)

    result <- queryMZAnnotationIndex(unname(actual[names(expected)]), index, ppm = 0)
    expect_equal(nrow(result), 4)
    expect_true(all(result$ppm_error == 0))
})

test_that("exchangeable proton bounds prune impossible ion states", {
    target <- data.frame(
        formula = "C5H8O5",
        exactmass = 148.037173366,
        id = "2HG",
        name = "2HG",
        max_exchangeable_protons = 2
    )
    index <- buildMZAnnotationIndex(
        target,
        polarity = "negative",
        adducts = c("M-H", "M-2H", "M-3H")
    )
    indexed_rules <- unique(index$rules$name[index$rule_idx])
    expect_setequal(indexed_rules, c("M-H", "M-2H"))
    expect_false("M-3H" %in% indexed_rules)
})

test_that("unbalanced custom rules fail before candidate generation", {
    target <- data.frame(formula = "C5H8O5", exactmass = 148.037173366)
    bad_rule <- adductRules("positive")[1, ]
    bad_rule$added_charge <- 2L
    expect_error(
        buildMZAnnotationIndex(target, rules = bad_rule),
        "Unbalanced adduct"
    )
})

test_that("binary interval query enforces ppm tolerance", {
    target <- data.frame(formula = "C5H8O5", exactmass = 148.037173366)
    index <- buildMZAnnotationIndex(target, adducts = "M+H")
    expected <- index$expected_mz[[1]]
    inside <- expected * (1 + 4.9e-6)
    outside <- expected * (1 + 5.1e-6)
    expect_equal(nrow(queryMZAnnotationIndex(inside, index, ppm = 5)), 1)
    expect_equal(nrow(queryMZAnnotationIndex(outside, index, ppm = 5)), 0)
})

test_that("mass defect is a score penalty rather than an early rejection", {
    target <- data.frame(
        formula = "C2H2O2",
        exactmass = 99.942723533379,
        id = "synthetic"
    )
    index <- buildMZAnnotationIndex(target, adducts = "M+H")
    result <- queryMZAnnotationIndex(index$expected_mz, index, ppm = 0)
    expect_equal(nrow(result), 1)
    expect_equal(result$chemical_score, 0.2)
    expect_gt(result$score, 0)
})

test_that("isotope and adduct-family evidence changes candidate scores", {
    target <- data.frame(
        formula = "C5H8O5",
        exactmass = 148.037173366,
        id = "2HG",
        max_exchangeable_protons = 2
    )
    monomer_index <- buildMZAnnotationIndex(target, adducts = "M+H")
    monomer_mz <- monomer_index$expected_mz[[1]]
    isotope_mz <- monomer_mz + 1.00335483507
    spectrum <- data.frame(
        mz = c(monomer_mz, isotope_mz),
        intensity = c(1000, 53.5)
    )
    with_isotope <- queryMZAnnotationIndex(
        monomer_mz, monomer_index,
        ppm = 5, ms1Spectrum = spectrum
    )
    without_isotope <- queryMZAnnotationIndex(
        monomer_mz, monomer_index,
        ppm = 5,
        ms1Spectrum = spectrum[1, , drop = FALSE]
    )
    expect_gt(with_isotope$isotope_score, without_isotope$isotope_score)

    complex_index <- buildMZAnnotationIndex(target, adducts = "2M+H")
    complex_mz <- complex_index$expected_mz[[1]]
    isolated <- queryMZAnnotationIndex(
        complex_mz, complex_index,
        ppm = 5,
        ms1Spectrum = data.frame(mz = complex_mz, intensity = 100)
    )
    supported <- queryMZAnnotationIndex(
        complex_mz, complex_index,
        ppm = 5,
        ms1Spectrum = data.frame(
            mz = c(complex_mz, monomer_mz), intensity = c(100, 500)
        )
    )
    expect_equal(isolated$adduct_network_score, 0.1)
    expect_equal(supported$adduct_network_score, 1)
    expect_gt(supported$score, isolated$score)
})

test_that("legacy and RaMP chemical-property schemas are both accepted", {
    legacy <- data.frame(
        formula = "C5H8O5",
        exactmass = 148.037173366,
        isomers = "HMDB0000606",
        isomers_inchikey = "HWXBTNAVRSUOJR-GSVOUGTGSA-N",
        isomers_names = "D-2-Hydroxyglutaric acid"
    )
    ramp <- data.frame(
        ramp_id = "RAMP_C_000219574",
        chem_data_source = "hmdb",
        chem_source_id = "hmdb:HMDB0000606",
        inchi_key = "HWXBTNAVRSUOJR-GSVOUGTGSA-N",
        monoisotop_mass = 148.037173366,
        common_name = "D-2-Hydroxyglutaric acid",
        mol_formula = "C5H8O5"
    )
    legacy_result <- annotateMZ(149.044449366, legacy, adducts = "M+H", ppm = 1e-6)
    ramp_result <- annotateMZ(149.044449366, ramp, adducts = "M+H", ppm = 1e-6)
    expect_equal(legacy_result$metabolite_names, ramp_result$metabolite_names)
    expect_equal(ramp_result$ramp_ids, "RAMP_C_000219574")
})

test_that("legacy wrappers reuse an index and return zero-row misses safely", {
    target <- data.frame(
        formula = "C5H8O5",
        exactmass = 148.037173366,
        isomers = "HMDB0000606",
        isomers_inchikey = "HWXBTNAVRSUOJR-GSVOUGTGSA-N",
        isomers_names = "D-2-Hydroxyglutaric acid"
    )
    index <- buildMZAnnotationIndex(target, adducts = "M+H")

    hit <- annotateBigData(
        index$expected_mz[[1]],
        index = index, ppm = 0, verbose = FALSE
    )
    miss <- annotateBigData(
        999999,
        index = index, ppm = 5, verbose = FALSE
    )

    expect_equal(nrow(hit), 1)
    expect_equal(nrow(miss), 0)
    expect_true(all(c("all_Scores", "all_Ramp_IDs", "mz_names") %in% names(miss)))
})

test_that("MALDI matrix aliases select rules without compulsory adduct input", {
    profiles <- maldiMatrixProfiles()
    expect_true(all(c(
        "dhb", "chca", "9aa", "fmp10", "dpp_tfb", "girard_t", "ampp_hatu"
    ) %in% profiles$matrix))
    expect_equal(maldiMatrixProfiles("2,5-DHB")$matrix, "dhb")
    expect_equal(maldiMatrixProfiles("HCCA")$matrix, "chca")
    expect_equal(maldiMatrixProfiles("9-AA")$default_polarity, "negative")

    target <- data.frame(
        formula = "C8H11NO2", exactmass = 153.078978601,
        name = "dopamine", fmp10_reactive_sites = 3
    )
    index <- buildMZAnnotationIndex(
        target,
        polarity = "positive", maldiMatrix = "FMP-10"
    )
    expect_equal(index$maldi_matrix, "fmp10")
    expect_true(all(c("M+FMP10", "M+2FMP10a", "M+2FMP10b") %in%
        index$rules$name))

    batch_hit <- annotateBigData(
        index$expected_mz[index$rules$name[index$rule_idx] == "M+2FMP10a"][[1]],
        db = target, maldiMatrix = "FMP-10", ppm = 0, verbose = FALSE
    )
    expect_match(batch_hit$all_Adducts, "M\\+2FMP10a")

    aa_index <- buildMZAnnotationIndex(target, maldiMatrix = "9-AA")
    expect_equal(aa_index$polarity, "negative")
    expect_true("M-H" %in% aa_index$rules$name)
    expect_error(
        annotateMZ(100, index = aa_index, polarity = "positive"),
        "polarity does not match"
    )
})

test_that("FMP10 reaction sites prune impossible products and flag unknowns", {
    target <- data.frame(
        formula = c("C8H11NO2", "C8H11NO2"),
        exactmass = c(153.078978601, 153.078978601),
        name = c("eligible", "ineligible"),
        fmp10_reactive_sites = c(3, 1)
    )
    index <- buildMZAnnotationIndex(
        target,
        polarity = "positive", maldiMatrix = "FMP-10",
        adducts = "M+2FMP10a", collapseIsomers = FALSE
    )
    expect_equal(length(index$expected_mz), 1)
    result <- queryMZAnnotationIndex(index$expected_mz, index, ppm = 0)
    expect_equal(result$metabolite_names, "eligible")
    expect_equal(result$reactive_site_status, "verified")
    expect_equal(result$reactive_site_score, 1)

    unknown <- target[1, setdiff(names(target), "fmp10_reactive_sites")]
    expect_warning(
        unknown_index <- buildMZAnnotationIndex(
            unknown,
            polarity = "positive", maldiMatrix = "FMP-10",
            adducts = "M+2FMP10a"
        ),
        "reaction-site counts"
    )
    unknown_result <- queryMZAnnotationIndex(
        unknown_index$expected_mz, unknown_index,
        ppm = 0
    )
    expect_equal(unknown_result$reactive_site_status, "unknown")
    expect_equal(unknown_result$reactive_site_score, 0.25)
})

test_that("DHB and CHCA matrix adducts require parent-family support", {
    target <- data.frame(
        formula = "C10H16O4", exactmass = 200,
        id = "synthetic", name = "synthetic"
    )
    dhb_index <- buildMZAnnotationIndex(
        target,
        polarity = "positive", maldiMatrix = "DHB",
        adducts = "M+(DHB-H2O)+H"
    )
    matrix_mz <- dhb_index$expected_mz[[1]]
    parent_mz <- 200 + .spamtp_mass_constants()$proton
    isolated <- queryMZAnnotationIndex(
        matrix_mz, dhb_index,
        ppm = 1,
        ms1Spectrum = data.frame(mz = matrix_mz, intensity = 100)
    )
    supported <- queryMZAnnotationIndex(
        matrix_mz, dhb_index,
        ppm = 1,
        ms1Spectrum = data.frame(
            mz = c(parent_mz, matrix_mz), intensity = c(500, 100)
        )
    )
    expect_equal(isolated$adduct_network_score, 0.1)
    expect_equal(supported$adduct_network_score, 1)
    expect_gt(supported$score, isolated$score)

    chca_rules <- maldiMatrixRules("CHCA", polarity = "positive")
    expect_true("M+CHCA+Na" %in% chca_rules$name)
    aa_rules <- maldiMatrixRules("9-AA")
    expect_false(any(aa_rules$rule_class == "matrix_adduct"))
    expect_true("M-H" %in% aa_rules$name)
})

test_that("profile-only reactive matrices do not invent product masses", {
    expect_warning(
        rules <- maldiMatrixRules("DPP-TFB", polarity = "positive"),
        "does not yet bundle a universal"
    )
    expect_true(all(rules$rule_class[rules$water_loss == 0L] == "standard_adduct"))
    expect_true(all(rules$rule_class[rules$water_loss > 0L] ==
        "structure_constrained_neutral_loss"))
    expect_false(any(grepl("DPP", rules$name, fixed = TRUE)))
})

test_that("SMILES decomposition recognises explicit metabolite functional groups", {
    structures <- deconvolveSMILES(c(
        lactic_acid = "CC(O)C(=O)O",
        pyruvic_acid = "CC(=O)C(=O)O",
        acetone = "CC(=O)C",
        dopamine = "NCCc1ccc(O)c(O)c1",
        methyl_acetate = "CC(=O)OC",
        two_hg = "O[C@H](CCC(O)=O)C(O)=O"
    ), strict = TRUE)

    expect_true(all(structures$structure_valid))
    expect_equal(structures$carboxyl_sites[c(1, 2, 6)], c(1, 1, 2))
    expect_equal(structures$ketone_sites[c(2, 3)], c(1, 1))
    expect_equal(structures$carboxyl_sites[[5]], 0)
    expect_equal(structures$hydroxyl_sites[[5]], 0)
    expect_equal(structures$primary_amine_sites[[4]], 1)
    expect_equal(structures$phenolic_hydroxyl_sites[[4]], 2)
    expect_equal(structures$catechol_sites[[4]], 1)
    expect_equal(structures$fmp10_reactive_sites[[4]], 3)
    expect_match(structures$structure_evidence[[6]], "carboxyl=2")
})

test_that("Kekule and aromatic dopamine SMILES give equivalent reactive sites", {
    dopamine <- deconvolveSMILES(c(
        aromatic = "NCCc1ccc(O)c(O)c1",
        kekule = "NCCC1=CC(O)=C(O)C=C1"
    ), strict = TRUE)

    expected <- c(
        "phenolic_hydroxyl_sites", "alcohol_hydroxyl_sites",
        "primary_amine_sites", "catechol_sites", "fmp10_reactive_sites"
    )
    expect_equal(
        as.numeric(dopamine[1, expected]),
        as.numeric(dopamine[2, expected])
    )
    expect_equal(dopamine$phenolic_hydroxyl_sites, c(2, 2))
    expect_equal(dopamine$catechol_sites, c(1, 1))
    expect_equal(dopamine$fmp10_reactive_sites, c(3, 3))
})

test_that("ion-mode and alkali priors are inferred before mass matching", {
    target <- data.frame(
        formula = c("C5H8O5", "C3H6O"),
        exactmass = c(148.037173366, 58.041864812),
        name = c("2HG", "acetone"),
        iso_smiles = c("O[C@H](CCC(O)=O)C(O)=O", "CC(=O)C")
    )
    positive <- buildMZAnnotationIndex(
        target,
        polarity = "positive", adducts = c("M+H", "M+Na"),
        collapseIsomers = FALSE
    )
    two_hg <- positive$compounds$isomers_names == "2HG"
    expect_true(positive$compounds$alkali_affinity_score[two_hg] >
        positive$compounds$positive_mode_score[two_hg])

    result <- queryMZAnnotationIndex(positive$expected_mz, positive, ppm = 0)
    result_2hg <- result[result$metabolite_names == "2HG", ]
    expect_gt(
        result_2hg$structure_score[result_2hg$adduct == "M+Na"],
        result_2hg$structure_score[result_2hg$adduct == "M+H"]
    )
    expect_true(all(result$structure_status %in%
        c("structure-supported", "structure-weak")))
    expect_true(all(nzchar(result$structure_rule_evidence)))

    negative <- buildMZAnnotationIndex(
        target,
        polarity = "negative", adducts = c("M-H", "M-2H", "M-3H"),
        collapseIsomers = FALSE
    )
    indexed <- data.frame(
        name = negative$compounds$isomers_names[negative$compound_idx],
        adduct = negative$rules$name[negative$rule_idx]
    )
    expect_setequal(indexed$adduct[indexed$name == "2HG"], c("M-H", "M-2H"))
    expect_false(any(indexed$name == "acetone"))

    neutral <- buildMZAnnotationIndex(
        target,
        polarity = "neutral", collapseIsomers = FALSE
    )
    neutral_result <- queryMZAnnotationIndex(
        neutral$expected_mz, neutral,
        ppm = 0
    )
    expect_true(all(neutral_result$structure_score == 1))
})

test_that("SMILES-derived reactive sites automate FMP10 rule eligibility", {
    dopamine <- data.frame(
        formula = "C8H11NO2", exactmass = 153.078978601,
        name = "dopamine", iso_smiles = "NCCc1ccc(O)c(O)c1"
    )
    index <- buildMZAnnotationIndex(
        dopamine,
        polarity = "positive", maldiMatrix = "FMP-10",
        adducts = "M+2FMP10a"
    )
    expect_equal(index$compounds$fmp10_reactive_sites, 3)
    expect_equal(length(index$expected_mz), 1)
    result <- queryMZAnnotationIndex(index$expected_mz, index, ppm = 0)
    expect_equal(result$reactive_site_status, "verified")
    expect_match(result$structure_evidence, "phenolic-OH=2")
})

test_that("structure-only adduct prediction is mode-specific and auditable", {
    two_hg <- "O[C@H](CCC(O)=O)C(O)=O"
    positive <- predictAdductsFromSMILES(two_hg, polarity = "positive")
    negative <- predictAdductsFromSMILES(two_hg, polarity = "negative")
    neutral <- predictAdductsFromSMILES(two_hg, polarity = "neutral")

    expect_true(positive$retained[positive$adduct == "M+Na"])
    expect_gt(
        positive$structure_score[positive$adduct == "M+Na"],
        positive$structure_score[positive$adduct == "M+H"]
    )
    expect_true(negative$retained[negative$adduct == "M-H"])
    expect_true(negative$retained[negative$adduct == "M-2H"])
    expect_false(negative$retained[negative$adduct == "M-3H"])
    expect_equal(neutral$adduct, "M")
    expect_equal(neutral$structure_score, 1)

    acetone <- predictAdductsFromSMILES("CC(=O)C", polarity = "negative")
    expect_false(acetone$retained[acetone$adduct == "M-H"])
    expect_equal(
        acetone$proton_bound_status[acetone$adduct == "M-H"], "insufficient"
    )

    dopamine <- predictAdductsFromSMILES(
        "NCCc1ccc(O)c(O)c1",
        maldiMatrix = "FMP-10"
    )
    expect_true(dopamine$retained[dopamine$adduct == "M+2FMP10a"])
    expect_equal(
        dopamine$reactive_site_status[dopamine$adduct == "M+2FMP10a"],
        "verified"
    )
})

test_that("weak alcohol deprotonation is scored without overriding curated bounds", {
    glucose <- data.frame(
        formula = "C6H12O6", exactmass = 180.063388,
        smiles = "OCC(O)C(O)C(O)CO"
    )
    inferred <- annotateSMILESStructure(glucose)
    expect_equal(inferred$max_exchangeable_protons, 0)
    expect_equal(inferred$proton_bound_source, "SMILES-inferred")
    expect_length(
        buildMZAnnotationIndex(
            inferred,
            polarity = "negative", adducts = "M-H"
        )$expected_mz,
        1
    )

    curated <- glucose
    curated$max_protons <- 0
    expect_length(
        buildMZAnnotationIndex(
            curated,
            polarity = "negative", adducts = "M-H"
        )$expected_mz,
        0
    )
})

test_that("registered reactive matrices report SMILES target compatibility", {
    dopamine <- "NCCc1ccc(O)c(O)c1"
    acetone <- "CC(=O)C"
    two_hg <- "O[C@H](CCC(O)=O)C(O)=O"

    dpp <- suppressWarnings(predictAdductsFromSMILES(
        dopamine,
        maldiMatrix = "DPP-TFB"
    ))
    dnph <- suppressWarnings(predictAdductsFromSMILES(
        acetone,
        maldiMatrix = "DNPH"
    ))
    picolyl <- suppressWarnings(predictAdductsFromSMILES(
        two_hg,
        maldiMatrix = "2-picolylamine"
    ))
    tahs <- suppressWarnings(predictAdductsFromSMILES(
        dopamine,
        maldiMatrix = "TAHS"
    ))
    conventional <- predictAdductsFromSMILES(
        two_hg,
        maldiMatrix = "9-AA"
    )

    expect_true(all(dpp$matrix_target_status == "compatible-target"))
    expect_true(all(dnph$matrix_target_status == "compatible-target"))
    expect_true(all(picolyl$matrix_target_status == "compatible-target"))
    expect_true(all(tahs$matrix_target_status == "compatible-target"))
    expect_true(all(conventional$matrix_target_status == "not_reactive"))
})

test_that("queryMZAnnotationIndex warns when reusing an index built with a stale SMILES engine", {
    db <- data.frame(
        formula = "C3H6O3",
        exactmass = 90.031694,
        name = "lactic acid",
        iso_smiles = "CC(O)C(=O)O",
        stringsAsFactors = FALSE
    )
    idx <- buildMZAnnotationIndex(db, polarity = "negative", adducts = "M-H")
    expect_identical(idx$smiles_engine_version, "2.2.0")
    expect_no_warning(queryMZAnnotationIndex(idx$expected_mz, idx, ppm = 5))

    stale_idx <- idx
    stale_idx$smiles_engine_version <- "2.1.0"
    expect_warning(
        queryMZAnnotationIndex(stale_idx$expected_mz, stale_idx, ppm = 5),
        "older SMILES engine \\(2\\.1\\.0; current engine is 2\\.2\\.0\\).*buildMZAnnotationIndex"
    )

    unver_idx <- idx
    unver_idx$smiles_engine_version <- NA_character_
    expect_warning(
        annotateMZ(unver_idx$expected_mz, index = unver_idx, ppm = 5),
        "older SMILES engine \\(unversioned; current engine is 2\\.2\\.0\\)"
    )
})

test_that("MALDI matrix presets default to singly charged MALDI-plausible ions and downweight low-mass multicharged rules", {
    dhb_default <- maldiMatrixRules("DHB", polarity = "positive")
    dhb_complex <- maldiMatrixRules("DHB", polarity = "positive", includeComplex = TRUE)
    expect_true(all(dhb_default$charge == 1L))
    expect_false(any(abs(dhb_default$charge) >= 2L))
    expect_false(any(grepl("ACN|CH3OH|IsoProp|DMSO|NH4|^2M", dhb_default$name)))
    expect_true(all(c("M+H", "M+Na", "M+K", "M+H-H2O", "M+(DHB-H2O)+H") %in% dhb_default$name))
    expect_equal(nrow(dhb_complex), 31L)

    aa_default <- maldiMatrixRules("9-AA")
    aa_complex <- maldiMatrixRules("9-AA", includeComplex = TRUE)
    expect_true(all(aa_default$charge == -1L))
    expect_setequal(aa_default$name, c("M-H", "M+Cl", "M-H2O-H"))
    expect_false(any(grepl("FA-H|Hac-H|TFA-H|M-2H|M-3H", aa_default$name)))
    expect_equal(nrow(aa_complex), 15L)

    # Representative MALDI features including mz = 130.05041 (pipecolic acid vs Riddelliine N-oxide 3+)
    # plus PC(34:1), SM(34:1), cholesterol [M+H-H2O]+, and dopamine
    panel <- data.frame(
        formula = c("C6H11NO2", "C18H25NO6", "C42H82NO8P", "C39H79N2O6P", "C27H46O"),
        exactmass = c(129.0789786, 365.1681875, 759.577806, 702.567575, 386.354866),
        name = c("Pipecolic acid", "Riddelliine N-oxide", "PC(34:1)", "SM(d34:1)", "Cholesterol"),
        iso_smiles = c(
            "O=C(O)C1CCCCN1",
            "CC=C1CC2CC(O)(C(=O)OCC3=CCN4([O-])CCC(OC1=O)[C@]34H)C2(C)O",
            "CCCCCCCCCCCCCCCC(=O)OCC(COP(=O)([O-])OCC[N+](C)(C)C)OC(=O)CCCCCCCC=CCCCCCCCC",
            "CCCCCCCCCCCCC/C=C/[C@H](O)[C@H](COP(=O)([O-])OCC[N+](C)(C)C)NC(=O)CCCCCCCCCCCCCCC",
            "CC(C)CCCC(C)C1CCC2C1(CCC3C2CC=C4C3(CCC(C4)O)C)C"
        ),
        stringsAsFactors = FALSE
    )
    # Fix Riddelliine N-oxide neutral exactmass so [M+2H+Na]3+ lands near 130.05041
    m_const <- SpaMTP:::.spamtp_mass_constants()
    panel$exactmass[2] <- 130.05041 * 3 - (2 * m_const$proton + m_const$sodium_ion)

    dhb_idx <- buildMZAnnotationIndex(panel, maldiMatrix = "DHB", collapseIsomers = FALSE)
    expect_true(all(dhb_idx$rules$charge == 1L))

    obs_mzs <- c(
        130.086255, # Pipecolic acid [M+H]+
        130.050410, # Putative [M+2H+Na]3+ mass
        798.541006, # [PC(34:1)+K]+
        741.530775, # [SM(d34:1)+K]+
        369.351579  # [Cholesterol+H-H2O]+
    )
    dhb_hits <- queryMZAnnotationIndex(obs_mzs, dhb_idx, ppm = 5)
    expect_false(any(abs(dhb_hits$charge) >= 2L))
    expect_false(any(grepl("ACN|NH4", dhb_hits$adduct)))
    expect_equal(nrow(dhb_hits[dhb_hits$observed_mz == 130.050410, ]), 0L)
    expect_true("PC(34:1)" %in% dhb_hits$metabolite_names[dhb_hits$adduct == "M+K"])
    expect_true("SM(d34:1)" %in% dhb_hits$metabolite_names[dhb_hits$adduct == "M+K"])
    expect_true("Cholesterol" %in% dhb_hits$metabolite_names[dhb_hits$adduct == "M+H-H2O"])

    # Even with includeComplex = TRUE, low-mass 3+ ions are strongly downweighted (< 0.01)
    dhb_all_idx <- buildMZAnnotationIndex(
        panel, maldiMatrix = "DHB", includeComplex = TRUE,
        collapseIsomers = FALSE, minStructureScore = 0
    )
    all_hits_130 <- queryMZAnnotationIndex(130.050410, dhb_all_idx, ppm = 5)
    expect_true(all(all_hits_130$score[abs(all_hits_130$charge) == 3L] < 0.01))
})

test_that("buildMZAnnotationIndex warns instead of silently swallowing SpaMTPdb smiles_features errors", {
    db <- data.frame(
        ramp_id = "RAMP_C_000001",
        mol_formula = "C3H6O3",
        monoisotop_mass = 90.031694,
        iso_smiles = "CC(O)C(=O)O",
        stringsAsFactors = FALSE
    )
    attr(db, "spamtp_database") <- list(source = "spamtpdb", version = "3.0.7")
    local_mocked_bindings(
        .spamtp_db_resource = function(resource, ...) {
            stop("Timed out acquiring SpaMTPdb cache lock")
        },
        .package = "SpaMTP"
    )
    expect_warning(
        idx <- buildMZAnnotationIndex(db, adducts = "M-H", polarity = "negative"),
        "Could not load precomputed SpaMTPdb smiles_features.*Timed out acquiring SpaMTPdb cache lock"
    )
    expect_s3_class(idx, "spamtp_mz_index")
})
