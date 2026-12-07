fisher_fixture <- function() {
    ids <- paste0("RAMP_G_", seq_len(10))
    list(
        source_df = data.frame(
            rampId = ids, sourceId = paste0("gene_symbol:G", seq_len(10)),
            commonName = paste0("G", seq_len(10))
        ),
        analyte = data.frame(rampId = ids),
        analytehaspathway = data.frame(
            rampId = ids,
            pathwayRampId = rep(c("P1", "P2"), c(4, 6)),
            pathwaySource = "test"
        ),
        pathway = data.frame(
            pathwayRampId = c("P1", "P2"), pathwayName = c("one", "two"),
            sourceId = c("P1", "P2"), type = "test", pathwayCategory = "test"
        )
    )
}

fisher_run <- function(db = fisher_fixture(), fg = c(1, 2, 5), ...) {
    fishersPathwayAnalysis(list(genes = paste0("gene_symbol:G", fg)),
        database = db, minPathSize = 1, verbose = FALSE, ...
    )
}

test_that("Fisher regression tables use foreground minus overlap", {
    out <- fisher_run()
    expect_equal(out$pathway_id, c("P1", "P2"))
    expect_equal(out$p_val, c(1 / 3, 29 / 30), tolerance = 1e-12)
    expect_equal(out$fdr, p.adjust(c(1 / 3, 29 / 30), "BH"))
    expect_equal(out$analytes_in_pathways, c(2L, 1L))
    expect_equal(out$total_in_pathways, c(4L, 6L))
    expect_equal(out$foreground_analytes_number, c(3L, 3L))
    expect_equal(out$background_analytes_number, c(10L, 10L))
})

test_that("size filtering never changes the background or remaining raw p-values", {
    out <- fisher_run(maxPathSize = 4)
    expect_equal(nrow(out), 1L)
    expect_equal(out$p_val, 1 / 3)
    expect_equal(out$background_analytes_number, 10L)
    expect_equal(attr(out, "enrichment")$n_tested, 1L)
})

test_that("measured universe controls all margins and retains non-pathway members", {
    db <- fisher_fixture()
    db$analytehaspathway <- db$analytehaspathway[1:8, ]
    out <- fisher_run(db, universe = list(genes = paste0("RAMP_G_", 1:9)))
    p1 <- out[out$pathway_id == "P1", ]
    expect_equal(p1$background_analytes_number, 9L)
    expect_equal(p1$p_val, fisher.test(matrix(c(2, 2, 1, 4), 2), alternative = "greater")$p.value)
    expect_equal(attr(out, "enrichment")$universe_source, "measured")
    expect_true("RAMP_G_9" %in% attr(out, "enrichment")$universe_ids)
    small <- fisher_run(db, universe = list(genes = paste0("RAMP_G_", 1:5)))
    expect_equal(small$total_in_pathways[match(c("P1", "P2"), small$pathway_id)], c(4L, 1L))
    expect_true(all(small$background_analytes_number == 5L))
    # A measured foreground ID without pathway annotation still contributes to K.
    with_unlinked <- fisher_run(db,
        fg = c(1, 2, 9),
        universe = list(genes = paste0("RAMP_G_", 1:9))
    )
    expect_true(all(with_unlinked$foreground_analytes_number == 3L))
    expect_equal(with_unlinked$p_val[with_unlinked$pathway_id == "P1"], p1$p_val)
    expect_warning(default <- fisher_run(db, fg = c(1, 2, 9)), "without pathway membership")
    expect_equal(attr(default, "enrichment")$excluded_foreground_ids, "RAMP_G_9")
    expect_true(all(default$foreground_analytes_number == 2L))
})

test_that("all eligible zero-overlap pathways belong to the BH family", {
    db <- fisher_fixture()
    db$analytehaspathway <- data.frame(
        rampId = paste0("RAMP_G_", 1:8),
        pathwayRampId = rep(c("P1", "P2", "P3"), c(3, 2, 3))
    )
    # P3 deliberately lacks display metadata. It must still be tested.
    universe <- list(genes = paste0("RAMP_G_", 1:10))
    out <- fisher_run(db, fg = 1:3, universe = universe)
    expect_equal(nrow(out), 3L)
    expect_equal(out$p_val, c(1 / 120, 1, 1))
    expect_equal(out$fdr, c(3 / 120, 1, 1))
    expect_equal(out$analytes_in_pathways, c(3L, 0L, 0L))
    expect_equal(out$pathway_name[out$pathwayRampId == "P3"], "P3")
    expect_true(is.na(out$type[out$pathwayRampId == "P3"]))
    filtered <- fisher_run(db, fg = 1:3, universe = universe, pvalCutoff = 0.01)
    expect_equal(nrow(filtered), 0L)
    expect_equal(attr(filtered, "enrichment")$n_tested, 3L)
    selected <- fisher_run(db, fg = 1:3, universe = universe, pvalCutoff = 0.03)
    expect_equal(selected$fdr, 3 / 120)
    expect_equal(attr(selected, "enrichment")$n_tested, 3L)
    detailed <- fisher_run(db, fg = 1:3, universe = universe, pathwayAllInfo = TRUE)
    expect_equal(detailed[names(out)], out[names(out)])
    expect_equal(attr(detailed, "enrichment"), attr(out, "enrichment"))
    expect_equal(detailed$gene_id_list[2:3], c("", ""))
    expect_true(all(detailed$adduct_info == ""))
})

test_that("duplicate links, pathway metadata, aliases and repeated inputs do not inflate counts", {
    db <- fisher_fixture()
    alias <- db$source_df[1, ]
    alias$sourceId <- "entrez:1"
    db$source_df <- rbind(db$source_df, alias, db$source_df)
    duplicate <- db$analytehaspathway
    duplicate$pathwaySource <- "second provenance"
    db$analytehaspathway <- rbind(db$analytehaspathway, duplicate)
    db$pathway <- rbind(db$pathway, db$pathway)
    out <- fishersPathwayAnalysis(
        list(genes = c("GENE_SYMBOL:G1", "entrez:1", "g2", "ramp_g_5", "g2")),
        universe = list(genes = c(paste0("G", 1:10), "entrez:1")),
        database = db, minPathSize = 1, verbose = FALSE
    )
    expect_equal(out$p_val, c(1 / 3, 29 / 30))
    expect_equal(nrow(out), 2L)
    expect_equal(out$foreground_analytes_number, c(3L, 3L))
    expect_equal(out$background_analytes_number, c(10L, 10L))
})

test_that("empty foregrounds and empty eligible families have well-defined results", {
    for (alternative in c("greater", "less", "two.sided")) {
        out <- fishersPathwayAnalysis(list(genes = character()),
            database = fisher_fixture(), minPathSize = 1,
            verbose = FALSE, alternative = alternative
        )
        expect_equal(out$p_val, c(1, 1))
        expect_equal(out$fdr, c(1, 1))
        expect_equal(out$foreground_analytes_number, c(0L, 0L))
    }
    empty <- fisher_run(maxPathSize = 2, pathwayAllInfo = TRUE)
    expect_equal(nrow(empty), 0L)
    expect_true(all(c("p_val", "fdr", "pathwayRampId", "gene_id_list") %in% names(empty)))
    expect_equal(attr(empty, "enrichment")$n_tested, 0L)
    expect_length(attr(empty, "enrichment")$universe_ids, 10L)
    full <- fisher_run(fg = 1:10)
    expect_equal(full$p_val, c(1, 1))
    db <- fisher_fixture()
    db$analytehaspathway <- db$analytehaspathway[1:4, ]
    unlinked <- fisher_run(db, fg = 9, universe = list(genes = c("G9", "G10")))
    expect_equal(nrow(unlinked), 0L)
    expect_true("pathwayRampId" %in% names(unlinked))
    expect_equal(attr(unlinked, "enrichment")$foreground_ids, "RAMP_G_9")
})

test_that("unmapped values warn and remain auditable", {
    expect_warning(out <- fisher_run(fg = c(1, 2, 5, 999)), "Analyte\\$genes: 1 unmapped")
    expect_equal(out$p_val, c(1 / 3, 29 / 30))
    expect_equal(attr(out, "enrichment")$unmapped$Analyte$genes, "gene_symbol:G999")
    expect_warning(
        out <- fisher_run(universe = list(genes = c(paste0("G", 1:10), "unknown"))),
        "universe\\$genes: 1 unmapped"
    )
    expect_equal(out$background_analytes_number, c(10L, 10L))
    expect_equal(attr(out, "enrichment")$unmapped$universe$genes, "unknown")
    expect_warning(empty_fg <- fisher_run(fg = 999), "unmapped")
    expect_equal(empty_fg$p_val, c(1, 1))
})

test_that("invalid universes and inputs fail before invalid tables can be constructed", {
    expect_error(fisher_run(universe = list(genes = c("G1", "G2"))), "outside universe: RAMP_G_5")
    expect_error(fisher_run(universe = list(genes = character())), "universe is empty")
    expect_error(fisher_run(universe = list(metabolites = "RAMP_C_1")), "same biological modalities")
    expect_error(fisher_run(maxPathSize = 0), "size limits")
    expect_error(fisher_run(maxPathSize = 1.5), "size limits")
    expect_error(fisher_run(pvalCutoff = NA_real_), "pvalCutoff")
    expect_error(fisher_run(pvalCutoff = 1.1), "pvalCutoff")
    expect_error(fisher_run(pathwayAllInfo = NA), "pathwayAllInfo")
    expect_error(fisher_run(alternative = "invalid"), "arg")
    for (invalid in list(
        list(gene = "G1"), list(genes = "G1", genes = "G2"),
        list(genes = NA_character_), list(genes = " "),
        list(mzs = "oops149.1"), list(mzs = -1), list(mzs = Inf)
    )) {
        expect_error(fishersPathwayAnalysis(invalid, database = fisher_fixture()), "analytes")
    }
})

test_that("mixed genes and compounds share one deduplicated measured universe", {
    db <- fisher_fixture()
    for (key in c("source_df", "analyte", "analytehaspathway")) {
        db[[key]]$rampId <- sub("RAMP_G_([6-9]|10)$", "RAMP_C_\\1", db[[key]]$rampId)
    }
    db$source_df$sourceId[6:10] <- paste0("hmdb:HMDB", 6:10)
    out <- fishersPathwayAnalysis(
        list(genes = c("G1", "G2"), metabolites = "hmdb:HMDB6"),
        universe = list(genes = paste0("G", 1:5), metabolites = paste0("hmdb:HMDB", 6:10)),
        database = db, minPathSize = 1, pathwayAllInfo = TRUE, verbose = FALSE
    )
    expect_equal(out$p_val, c(1 / 3, 29 / 30))
    expect_equal(out$gene_name_list[1], "G1;G2")
    expect_equal(out$metabolite_id_list[2], "hmdb:hmdb6")
    expect_true(all(out$background_analytes_number == 10L))
})

test_that("all alternatives agree with independently constructed membership tables", {
    withr::local_seed(90513)
    db <- fisher_fixture()
    # Include all IDs through an anchor pathway, then arbitrary overlapping sets.
    sets <- c(
        list(anchor = paste0("RAMP_G_", 1:10)),
        setNames(replicate(30, sample(paste0("RAMP_G_", 1:10), sample(1:10, 1)),
            simplify = FALSE
        ), paste0("random", 1:30))
    )
    db$analytehaspathway <- data.frame(
        rampId = unlist(sets, use.names = FALSE),
        pathwayRampId = rep(names(sets), lengths(sets))
    )
    for (alternative in c("greater", "less", "two.sided")) {
        out <- fisher_run(db, alternative = alternative)
        expected <- vapply(sets, function(members) {
            ids <- paste0("RAMP_G_", 1:10)
            tab <- table(
                factor(ids %in% members, levels = c(TRUE, FALSE)),
                factor(ids %in% paste0("RAMP_G_", c(1, 2, 5)), levels = c(TRUE, FALSE))
            )
            fisher.test(tab, alternative = alternative)$p.value
        }, numeric(1))
        expected <- expected[out$pathwayRampId]
        expect_equal(out$p_val, unname(expected), tolerance = 1e-12)
        expect_equal(out$fdr, unname(p.adjust(expected, "BH")), tolerance = 1e-12)
        if (alternative == "greater") {
            hyper <- with(out, phyper(analytes_in_pathways - 1, total_in_pathways,
                background_analytes_number - total_in_pathways,
                foreground_analytes_number,
                lower.tail = FALSE
            ))
            expect_equal(out$p_val, hyper, tolerance = 1e-12)
        }
    }
})

test_that("m/z and metabolite universes use consistent current and legacy mappings", {
    db <- fisher_fixture()
    for (key in c("source_df", "analyte", "analytehaspathway")) {
        db[[key]]$rampId <- sub("RAMP_G_", "RAMP_C_", db[[key]]$rampId)
    }
    db$source_df$sourceId <- paste0("hmdb:HMDB", seq_len(10))
    chemical <- data.frame(
        ramp_id = paste0("RAMP_C_", 1:3), chem_source_id = paste0("hmdb:HMDB", 1:3),
        common_name = paste0("compound", 1:3), chem_data_source = "hmdb",
        mol_formula = c("C5H8O5", "C6H12O6", "C3H6O3"),
        monoisotop_mass = c(148.037173366, 180.063388104, 90.031694052)
    )
    index <- buildMZAnnotationIndex(chemical, adducts = "M+H", inferStructure = "never")
    mass <- MetaboCoreUtils::mass2mz(chemical$monoisotop_mass, "[M+H]+")[, 1]
    out <- fishersPathwayAnalysis(
        list(mzs = c(mass[1], mass[1])),
        universe = list(mzs = mass),
        database = db, index = index, ppm = 0.001, minPathSize = 1,
        pathwayAllInfo = TRUE, verbose = FALSE
    )
    expect_equal(out$foreground_analytes_number, 1L)
    expect_equal(out$background_analytes_number, 3L)
    expect_equal(out$total_in_pathways, 3L)
    expect_match(out$adduct_info, "M\\+H")
    expect_identical(attr(out, "enrichment")$ambiguity, "exclude")
    expect_equal(attr(out, "enrichment")$min_score, 0.05)

    legacy <- data.frame(
        formula = chemical$mol_formula,
        exactmass = chemical$monoisotop_mass,
        isomers = paste0("HMDB", 1:3), isomers_names = chemical$common_name
    )
    old <- fishersPathwayAnalysis(
        list(mzs = paste0("mz-", mass[1])),
        universe = list(mzs = mass),
        database = db, db = legacy, adducts = "M+H", ppm = 0.001,
        inferStructure = "never", minPathSize = 1, verbose = FALSE
    )
    expect_equal(old$p_val, out$p_val)
    expect_equal(old$foreground_analytes_number, 1L)
    expect_equal(old$background_analytes_number, 3L)
})

test_that("m/z Fisher analysis requires universe$mzs and handles ambiguity policies and minScore", {
    # Construct 10 compounds: RAMP_C_1..5 share the EXACT same mass (5 isomers in P1),
    # RAMP_C_6..8 have distinct masses in P1, RAMP_C_9..14 have distinct masses in P2.
    ids <- paste0("RAMP_C_", seq_len(14))
    db <- list(
        source_df = data.frame(
            rampId = ids,
            sourceId = paste0("hmdb:HMDB", seq_len(14)),
            commonName = paste0("compound", seq_len(14)),
            stringsAsFactors = FALSE
        ),
        analyte = data.frame(rampId = ids, stringsAsFactors = FALSE),
        analytehaspathway = data.frame(
            rampId = ids,
            pathwayRampId = c(rep("P1", 8), rep("P2", 6)),
            pathwaySource = "test",
            stringsAsFactors = FALSE
        ),
        pathway = data.frame(
            pathwayRampId = c("P1", "P2"),
            pathwayName = c("pathway one", "pathway two"),
            sourceId = c("P1", "P2"),
            type = "test",
            pathwayCategory = "test",
            stringsAsFactors = FALSE
        )
    )
    # 5 isomers at exactmass 180.063388104 (hexoses), plus 9 distinct compounds
    distinct_formulas <- c(
        "C5H8O5", "C3H6O3", "C4H6O4",
        "C4H8O3", "C5H10O5", "C6H10O5", "C7H12O6", "C8H14O7", "C9H16O8"
    )
    distinct_masses <- unname(MetaboCoreUtils::calculateMass(distinct_formulas))
    chemical <- data.frame(
        ramp_id = ids,
        chem_source_id = paste0("hmdb:HMDB", seq_len(14)),
        common_name = paste0("compound", seq_len(14)),
        chem_data_source = "hmdb",
        mol_formula = c(rep("C6H12O6", 5), distinct_formulas),
        monoisotop_mass = c(rep(180.063388104, 5), distinct_masses),
        stringsAsFactors = FALSE
    )
    index <- buildMZAnnotationIndex(chemical, adducts = "M+H", inferStructure = "never")
    panel_masses <- MetaboCoreUtils::mass2mz(
        c(180.063388104, distinct_masses),
        "[M+H]+"
    )[, 1]
    ambig_mz <- panel_masses[1]

    # (a) Missing universe or missing universe$mzs errors clearly
    expect_error(
        fishersPathwayAnalysis(
            list(mzs = ambig_mz),
            database = db, index = index, ppm = 5, minPathSize = 1, verbose = FALSE
        ),
        "universe = list\\(mzs"
    )
    expect_error(
        fishersPathwayAnalysis(
            list(mzs = ambig_mz),
            universe = list(metabolites = ids),
            database = db, index = index, ppm = 5, minPathSize = 1, verbose = FALSE
        ),
        "universe = list\\(mzs"
    )

    # Gene-only calls report NA_integer_ for m/z peak retention columns
    expect_true(all(is.na(fisher_run()$mz_peaks_retained)))
    expect_true(all(is.na(fisher_run()$mz_peaks_excluded)))

    # (b) Ambiguous m/z hitting 5 isomers in P1:
    # - "exclude" (default): drops the 5-isomer ambiguous m/z -> 0 hits in P1 (K=0, U=9, M_P1=3)
    excl <- fishersPathwayAnalysis(
        list(mzs = ambig_mz),
        universe = list(mzs = panel_masses),
        database = db, index = index, ppm = 5, minPathSize = 1, verbose = FALSE
    )
    expect_identical(attr(excl, "enrichment")$ambiguity, "exclude")
    p1_excl <- excl[excl$pathwayRampId == "P1", ]
    expect_equal(p1_excl$analytes_in_pathways, 0L)
    expect_equal(p1_excl$total_in_pathways, 3L)
    expect_equal(p1_excl$foreground_analytes_number, 0L)
    expect_equal(p1_excl$background_analytes_number, 9L)
    expect_equal(p1_excl$mz_peaks_retained, 9L)
    expect_equal(p1_excl$mz_peaks_excluded, 1L)
    expect_equal(p1_excl$p_val, 1)
    expect_equal(attr(excl, "enrichment")$excluded_ambiguous_mzs$Analyte, ambig_mz)
    expect_true(all(excl$coverage_fraction <= 1))
    expect_true(all(excl$measured_size <= excl$database_size))

    # Heavy exclusion (> 50% of mapped peaks dropped) emits an explicit warning
    heavy_panel <- c(ambig_mz, panel_masses[2])
    # Wait: 1 of 2 is 50%; make 2 of 3 (> 50%) ambiguous by adding a second isomer pair
    chem_heavy <- rbind(
        chemical,
        data.frame(
            ramp_id = c("RAMP_C_15", "RAMP_C_16"),
            chem_source_id = c("hmdb:HMDB15", "hmdb:HMDB16"),
            common_name = c("iso15", "iso16"),
            chem_data_source = "hmdb",
            mol_formula = c("C5H8O5", "C5H8O5"),
            monoisotop_mass = rep(distinct_masses[1], 2),
            stringsAsFactors = FALSE
        )
    )
    db_heavy <- db
    db_heavy$source_df <- rbind(
        db$source_df,
        data.frame(
            rampId = c("RAMP_C_15", "RAMP_C_16"),
            sourceId = c("hmdb:HMDB15", "hmdb:HMDB16"),
            commonName = c("iso15", "iso16"),
            stringsAsFactors = FALSE
        )
    )
    db_heavy$analyte <- data.frame(rampId = db_heavy$source_df$rampId, stringsAsFactors = FALSE)
    idx_heavy <- buildMZAnnotationIndex(chem_heavy, adducts = "M+H", inferStructure = "never")
    panel_3 <- panel_masses[1:3] # 2 ambiguous + 1 unambiguous = 66.7% excluded
    expect_warning(
        excl_heavy <- fishersPathwayAnalysis(
            list(mzs = panel_3[1:2]),
            universe = list(mzs = panel_3),
            database = db_heavy, index = idx_heavy, ppm = 5, minPathSize = 1, verbose = FALSE
        ),
        "dropped 2 of 3 mapped m/z peak"
    )
    expect_equal(excl_heavy$mz_peaks_retained[1], 1L)
    expect_equal(excl_heavy$mz_peaks_excluded[1], 2L)

    # - "component" was removed due to transitive isomer chaining
    expect_error(
        fishersPathwayAnalysis(
            list(mzs = ambig_mz),
            universe = list(mzs = panel_masses),
            ambiguity = "component",
            database = db, index = index, ppm = 5, minPathSize = 1, verbose = FALSE
        ),
        "removed"
    )

    # Deprecated "feature" alias warns and maps to "exclude"
    expect_warning(
        dep <- fishersPathwayAnalysis(
            list(mzs = ambig_mz),
            universe = list(mzs = panel_masses),
            ambiguity = "feature",
            database = db, index = index, ppm = 5, minPathSize = 1, verbose = FALSE
        ),
        "deprecated"
    )
    expect_identical(attr(dep, "enrichment")$ambiguity, "exclude")
    expect_equal(dep$p_val, excl$p_val)

    # - "permutation": peak-label permutation counts 5 isomers on 1 peak as 1 peak
    #   (K=1, U=10, M_P1=4 peaks, a_P1=1 peak; expected p ~ 4/10 = 0.4)
    perm <- fishersPathwayAnalysis(
        list(mzs = ambig_mz),
        universe = list(mzs = panel_masses),
        ambiguity = "permutation",
        nPermutations = 999L, seed = 42L,
        database = db, index = index, ppm = 5, minPathSize = 1,
        pathwayAllInfo = TRUE, verbose = FALSE
    )
    p1_perm <- perm[perm$pathwayRampId == "P1", ]
    expect_equal(p1_perm$analytes_in_pathways, 1L)
    expect_equal(p1_perm$total_in_pathways, 4L)
    expect_equal(p1_perm$foreground_analytes_number, 1L)
    expect_equal(p1_perm$background_analytes_number, 10L)
    expect_equal(p1_perm$mz_peaks_retained, 10L)
    expect_equal(p1_perm$mz_peaks_excluded, 0L)
    expect_equal(p1_perm$p_val, 0.4, tolerance = 0.05)
    expect_match(p1_perm$metabolite_name_list, "compound1")
    expect_match(p1_perm$adduct_info, "M\\+H")
    # coverage_fraction stays in canonical compound units (8/8 = 1, 6/6 = 1)
    expect_true(all(perm$coverage_fraction <= 1))
    expect_true(all(perm$measured_size <= perm$database_size))

    # - "expand": legacy expansion counts all 5 isomers -> 5 hits in P1 (K=5, U=14, M_P1=8, a_P1=5)
    expd <- fishersPathwayAnalysis(
        list(mzs = ambig_mz),
        universe = list(mzs = panel_masses),
        ambiguity = "expand",
        database = db, index = index, ppm = 5, minPathSize = 1, verbose = FALSE
    )
    p1_expd <- expd[expd$pathwayRampId == "P1", ]
    expect_equal(p1_expd$analytes_in_pathways, 5L)
    expect_equal(p1_expd$total_in_pathways, 8L)
    expect_equal(p1_expd$foreground_analytes_number, 5L)
    expect_equal(p1_expd$background_analytes_number, 14L)
    expect_lt(p1_expd$p_val, p1_perm$p_val)

    # (c) minScore = 0.05 filters low-score candidates by default
    # Shift one measured mass by 4.9 ppm so mass_score = exp(-0.5 * (4.9 / (5/3))^2) = 0.0132 < 0.05
    shifted_mz <- panel_masses[2] * (1 + 4.9e-6)
    panel_shifted <- c(shifted_mz, panel_masses[3:10])
    warnings_seen <- character()
    filtered <- withCallingHandlers(
        fishersPathwayAnalysis(
            list(mzs = shifted_mz),
            universe = list(mzs = panel_shifted),
            database = db, index = index, ppm = 5, minPathSize = 1, verbose = FALSE
        ),
        warning = function(w) {
            warnings_seen <<- c(warnings_seen, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    expect_true(any(grepl("Analyte\\$mzs: 1 unmapped", warnings_seen)))
    expect_true(any(grepl("universe\\$mzs: 1 unmapped", warnings_seen)))
    expect_equal(filtered$foreground_analytes_number[1], 0L)
    expect_equal(filtered$background_analytes_number[1], 8L)

    # Lowering minScore = 0 retains the low-score match
    unfiltered <- fishersPathwayAnalysis(
        list(mzs = shifted_mz),
        universe = list(mzs = panel_shifted),
        minScore = 0,
        database = db, index = index, ppm = 5, minPathSize = 1, verbose = FALSE
    )
    expect_equal(unfiltered$foreground_analytes_number[1], 1L)
    expect_equal(unfiltered$background_analytes_number[1], 9L)
})

test_that("multiple adducts of one compound, sub-uDa float jitter, and dual mzs+metabolites do not inflate Fisher counts", {
    ids <- paste0("RAMP_C_", seq_len(12))
    db <- list(
        source_df = data.frame(
            rampId = ids,
            sourceId = paste0("hmdb:HMDB", seq_len(12)),
            commonName = paste0("compound", seq_len(12)),
            stringsAsFactors = FALSE
        ),
        analyte = data.frame(rampId = ids, stringsAsFactors = FALSE),
        analytehaspathway = data.frame(
            rampId = ids,
            pathwayRampId = c(rep("P1", 3), rep("P2", 9)),
            pathwaySource = "test",
            stringsAsFactors = FALSE
        ),
        pathway = data.frame(
            pathwayRampId = c("P1", "P2"),
            pathwayName = c("target pathway", "other pathway"),
            sourceId = c("P1", "P2"),
            type = "test",
            pathwayCategory = "test",
            stringsAsFactors = FALSE
        )
    )
    formulas <- c(
        "C6H12O6", "C5H8O5", "C3H6O3", "C4H6O4", "C4H8O3", "C5H10O5",
        "C6H10O5", "C7H12O6", "C8H14O7", "C9H16O8", "C10H18O9", "C11H20O10"
    )
    masses <- unname(MetaboCoreUtils::calculateMass(formulas))
    chemical <- data.frame(
        ramp_id = ids,
        chem_source_id = paste0("hmdb:HMDB", seq_len(12)),
        common_name = paste0("compound", seq_len(12)),
        chem_data_source = "hmdb",
        mol_formula = formulas,
        monoisotop_mass = masses,
        stringsAsFactors = FALSE
    )
    index <- buildMZAnnotationIndex(
        chemical,
        adducts = c("M+H", "M+Na", "M+K"),
        inferStructure = "never"
    )
    c1_adducts <- as.numeric(MetaboCoreUtils::mass2mz(masses[1], c("[M+H]+", "[M+Na]+", "[M+K]+")))
    other_mh <- as.numeric(MetaboCoreUtils::mass2mz(masses[-1], "[M+H]+"))
    panel <- c(c1_adducts, other_mh)

    # (a) 1 compound observed as 3 adducts (M+H, M+Na, M+K) counts as 1 draw under "exclude" (p = 3/12 = 0.25)
    res <- fishersPathwayAnalysis(
        list(mzs = c1_adducts),
        universe = list(mzs = panel),
        ambiguity = "exclude",
        database = db, index = index, ppm = 5, minPathSize = 1, verbose = FALSE
    )
    p1 <- res[res$pathwayRampId == "P1", ]
    expect_equal(p1$analytes_in_pathways, 1L)
    expect_equal(p1$total_in_pathways, 3L)
    expect_equal(p1$foreground_analytes_number, 1L)
    expect_equal(p1$background_analytes_number, 12L)
    expect_equal(p1$p_val, 3 / 12, tolerance = 1e-12)
    expect_true(all(res$coverage_fraction <= 1))
    expect_true(all(res$measured_size <= res$database_size))

    # (b) Floating-point jitter (+1e-9 Da) snaps to universe$mzs instead of failing "outside universe"
    snapped <- fishersPathwayAnalysis(
        list(mzs = c1_adducts[1] + 1e-9),
        universe = list(mzs = panel),
        database = db, index = index, ppm = 0.001, minPathSize = 1, verbose = FALSE
    )
    expect_equal(snapped$p_val[snapped$pathwayRampId == "P1"], 3 / 12, tolerance = 1e-12)

    # Out-of-universe m/z adduct (not in universe$mzs) still errors even if another adduct is in universe
    expect_error(
        fishersPathwayAnalysis(
            list(mzs = c1_adducts[2]),
            universe = list(mzs = c(c1_adducts[1], other_mh)),
            database = db, index = index, ppm = 5, minPathSize = 1, verbose = FALSE
        ),
        "outside universe"
    )

    # (c) Same compound supplied in BOTH mzs and metabolites counts once under "exclude"
    dual <- fishersPathwayAnalysis(
        list(mzs = c1_adducts[1], metabolites = "hmdb:HMDB1"),
        universe = list(mzs = panel, metabolites = paste0("hmdb:HMDB", seq_len(12))),
        ambiguity = "exclude",
        database = db, index = index, ppm = 5, minPathSize = 1, verbose = FALSE
    )
    p1_dual <- dual[dual$pathwayRampId == "P1", ]
    expect_equal(p1_dual$analytes_in_pathways, 1L)
    expect_equal(p1_dual$foreground_analytes_number, 1L)
    expect_equal(p1_dual$background_analytes_number, 12L)
    expect_equal(p1_dual$p_val, 3 / 12, tolerance = 1e-12)

    # (d) E1 + E2: "empirical" and "permutation" collapse M+H, M+Na, M+K (and +1.003355 13C)
    # of compound 1 into ONE empirical neutral-mass group (K=1, U=12, M_P1=3, p = 3/12 = 0.25)
    emp <- fishersPathwayAnalysis(
        list(mzs = c1_adducts),
        universe = list(mzs = panel),
        ambiguity = "empirical",
        database = db, index = index, ppm = 5, minPathSize = 1,
        pathwayAllInfo = TRUE, verbose = FALSE
    )
    p1_emp <- emp[emp$pathwayRampId == "P1", ]
    expect_equal(p1_emp$analytes_in_pathways, 1L)
    expect_equal(p1_emp$total_in_pathways, 3L)
    expect_equal(p1_emp$foreground_analytes_number, 1L)
    expect_equal(p1_emp$background_analytes_number, 12L)
    expect_equal(p1_emp$p_val, 3 / 12, tolerance = 1e-12)
    expect_match(p1_emp$adduct_info, "M\\+Na")

    perm_grp <- fishersPathwayAnalysis(
        list(mzs = c1_adducts),
        universe = list(mzs = panel),
        ambiguity = "permutation",
        nPermutations = 1999L, seed = 7L,
        database = db, index = index, ppm = 5, minPathSize = 1, verbose = FALSE
    )
    p1_pg <- perm_grp[perm_grp$pathwayRampId == "P1", ]
    expect_equal(p1_pg$analytes_in_pathways, 1L)
    expect_equal(p1_pg$total_in_pathways, 3L)
    expect_equal(p1_pg$foreground_analytes_number, 1L)
    expect_equal(p1_pg$background_analytes_number, 12L)
    expect_equal(p1_pg$p_val, 3 / 12, tolerance = 0.03)
})

test_that("fishersPathwayAnalysis reuses annotated SpatialExperiment, filters non-human sources, and never claims calibration", {
    # Verify "calibrated" never appears in warnings or messages
    ids <- paste0("RAMP_C_", seq_len(6))
    db <- list(
        source_df = data.frame(
            rampId = ids,
            sourceId = paste0("hmdb:HMDB", seq_len(6)),
            commonName = paste0("cmpd", seq_len(6)),
            stringsAsFactors = FALSE
        ),
        analyte = data.frame(rampId = ids, stringsAsFactors = FALSE),
        analytehaspathway = data.frame(
            rampId = c(ids[1:3], ids[1:3], ids[4:6]),
            pathwayRampId = c(rep("P_KEGG", 3), rep("P_SMPDB", 3), rep("P_WIKI", 3)),
            pathwaySource = c(rep("kegg", 3), rep("hmdb", 3), rep("wiki", 3)),
            stringsAsFactors = FALSE
        ),
        pathway = data.frame(
            pathwayRampId = c("P_KEGG", "P_SMPDB", "P_WIKI"),
            pathwayName = c("Glycolysis", "Human Disease Deficiency", "TCA cycle"),
            sourceId = c("hsa00010", "SMP00001", "WP78"),
            type = c("kegg", "hmdb", "wiki"),
            pathwayCategory = c("kegg", "smpdb3", NA_character_),
            stringsAsFactors = FALSE
        )
    )
    mzs <- c(181.0707, 149.0445, 91.0390, 133.0495)
    fnames <- paste0("ion_", seq_len(4))
    spe <- SpatialExperiment::SpatialExperiment(
        assays = list(counts = matrix(1:16, nrow = 4, dimnames = list(fnames, paste0("p", 1:4)))),
        rowData = S4Vectors::DataFrame(mz = mzs, .spamtp_feature_id = as.character(1:4), row.names = fnames),
        spatialCoords = cbind(x = 1:4, y = 1)
    )
    S4Vectors::metadata(spe)$SpaMTPData <- list(organism = "Mus musculus")
    cand <- data.frame(
        feature_id = c("1", "2", "3", "4"),
        observed_mz = mzs,
        adduct = "M+H",
        neutral_mass = mzs - 1.007276,
        ramp_ids = c("RAMP_C_1; RAMP_C_2", "RAMP_C_3; RAMP_C_4", "RAMP_C_5; RAMP_C_6", "RAMP_C_1"),
        metabolite_names = c("cmpd1; cmpd2", "cmpd3; cmpd4", "cmpd5; cmpd6", "cmpd1"),
        score = c(0.95, 0.90, 0.88, 0.92),
        mass_score = c(0.98, 0.95, 0.93, 0.96),
        chemical_score = 1,
        isotope_score = NA_real_,
        adduct_network_score = NA_real_,
        ppm_error = 0.2,
        stringsAsFactors = FALSE
    )
    spe <- SpaMTP:::.setStoredData(spe, "mz_annotation", SpaMTP:::.annotation_store(cand, list(ppm = 5)))

    # Heavy exclusion warning has zero mention of "calibrated"
    warns <- character()
    res_excl <- withCallingHandlers(
        fishersPathwayAnalysis(spe, features = c("ion_1", "ion_4"), database = db, minPathSize = 1, verbose = FALSE),
        warning = function(w) {
            warns <<- c(warns, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    expect_true(length(warns) >= 1L)
    expect_false(any(grepl("calibrated", warns, ignore.case = TRUE)))
    expect_true(attr(res_excl, "enrichment")$reused_object_annotations)
    expect_identical(attr(res_excl, "enrichment")$organism, "Mus musculus")
    # Default non-human organism filters out hmdb/smpdb3 while keeping kegg and wiki
    expect_false("P_SMPDB" %in% res_excl$pathwayRampId)
    expect_true("P_KEGG" %in% res_excl$pathwayRampId)

    # Explicit pathwaySources = "all" retains SMPDB even on mouse
    res_all <- fishersPathwayAnalysis(
        list(features = c("ion_1", "ion_4")),
        object = spe, ambiguity = "empirical", pathwaySources = "all",
        database = db, minPathSize = 1, verbose = FALSE
    )
    expect_setequal(res_all$pathwayRampId, c("P_KEGG", "P_SMPDB", "P_WIKI"))

    # Explicit pathwaySources = "wikipathways" keeps only wiki
    res_wiki <- fishersPathwayAnalysis(
        list(mzs = mzs[c(1, 3)]),
        object = spe, ambiguity = "empirical", pathwaySources = "wikipathways",
        database = db, minPathSize = 1, verbose = FALSE
    )
    expect_identical(res_wiki$pathwayRampId, "P_WIKI")
    expect_error(
        fishersPathwayAnalysis(spe, features = "ion_1", pathwaySources = "nonexistent_db", database = db, minPathSize = 1, verbose = FALSE),
        "Unknown `pathwaySources`"
    )
})
