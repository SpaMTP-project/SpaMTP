pathwayClosureFixture <- function() {
    db <- list(
        source_df = data.frame(
            rampId = paste0("RAMP_G_", c(1, 2, 3, 4, 5, 5, 6)),
            sourceId = c(
                "entrez:101", "uniprot:U1", "entrez:102", "entrez:103",
                "entrez:101", "entrez:103", "entrez:104"
            )
        ),
        gene_reference = data.frame(
            hgnc_id = paste0("HGNC:", 1:4),
            symbol = c("GENEA", "GENEB", "GENEC", "GENED"), entrez_id = as.character(101:104),
            uniprot_ids = paste0("U", 1:4), prev_symbol = c("OLDA", "", "", "")
        ),
        analytehaspathway = data.frame(
            rampId = paste0("RAMP_G_", c(1, 2, 3, 6, 2, 4, 5, 6)),
            pathwayRampId = c("P1", "P1", "P1", "P1", "P2", "P2", "conflict", "unmeasured")
        ),
        pathway = data.frame(
            pathwayRampId = c("P1", "P2", "conflict", "unmeasured"),
            pathwayName = c("shared name", "shared name", "conflict", "unmeasured")
        )
    )
    db$analyte <- data.frame(rampId = unique(db$source_df$rampId))
    object <- nativeFixture()
    E <- rbind(
        GENEA = c(1, 2, 4, 8, 16, 32), GENEB = c(1, 3, 2, 6, 5, 8),
        GENEC = c(3, 2, 1, 5, 7, 9)
    )
    colnames(E) <- colnames(object)
    SingleCellExperiment::altExp(object, "transcriptome") <-
        SingleCellExperiment::SingleCellExperiment(assays = list(counts = E, logcounts = log1p(E)))
    SingleCellExperiment::reducedDim(object, "PCA") <- cbind(1:6, c(1, 3, 2, 5, 4, 6))
    list(database = db, object = object, expression = E, index = buildPathwayIndex(db))
}

test_that("shared membership and coverage are identical in Fisher and expression scores", {
    f <- pathwayClosureFixture()
    idx <- f$index
    expect_setequal(idx$members$P1, c("RAMP_G_1", "RAMP_G_3", "RAMP_G_6"))
    expect_length(idx$raw_members$P1, 4L)
    expect_length(idx$members$conflict, 0L)
    expect_equal(idx$conflicting_members$conflict, "RAMP_G_5")
    original <- f$object
    mapped <- createPathwayAssay(original,
        analyteType = "genes", altExp = "transcriptome",
        assayName = "logcounts", outputExperiment = "gene_ids", pathwayIndex = idx
    )
    E <- .assayData(mapped, "gene_ids", "logcounts")
    expect_identical(rownames(E), c("RAMP_G_1", "RAMP_G_3", "RAMP_G_4"))
    expect_equal(as.matrix(E), `rownames<-`(log1p(f$expression), rownames(E)))
    expect_identical(SummarizedExperiment::assayNames(SingleCellExperiment::altExp(mapped, "gene_ids")), "logcounts")
    direct <- createPathwayObject(original, altExp = "transcriptome", assayName = "logcounts", pathwayIndex = idx)
    indirect <- createPathwayObject(mapped, altExp = "gene_ids", pathwayIndex = idx)
    scores <- .assayData(direct, "pathway", "pathwayScores")
    expect_equal(scores, .assayData(indirect, "pathway", "pathwayScores"))
    expected <- as.numeric(scale(colSums(log1p(f$expression[1:2, ])) / sqrt(2)))
    expect_equal(as.numeric(scores["P1", ]), expected)
    fisher <- fishersPathwayAnalysis(list(genes = "GENEA"),
        universe = list(genes = rownames(f$expression)), pathwayIndex = idx, minPathSize = 1,
        verbose = FALSE
    )
    coverage <- S4Vectors::metadata(SingleCellExperiment::altExp(direct, "pathway"))$pathway_mapping$coverage
    fcoverage <- attr(fisher, "pathway_coverage")
    expect_identical(coverage$measured_members, fcoverage$measured_members)
    expect_identical(coverage$database_members, fcoverage$database_members)
    p1 <- coverage[coverage$pathwayRampId == "P1", ]
    expect_equal(p1$database_size, 3L)
    expect_equal(p1$database_raw_size, 4L)
    expect_equal(p1$measured_size, 2L)
    expect_equal(p1$coverage_fraction, 2 / 3)
    expect_equal(p1$used_size, 2L)
    expect_equal(coverage$excluded_conflict_count[coverage$pathwayRampId == "conflict"], 1L)
    expect_true(is.na(coverage$coverage_fraction[coverage$pathwayRampId == "conflict"]))
    expect_equal(coverage$coverage_fraction[coverage$pathwayRampId == "unmeasured"], 0)
    expect_identical(SummarizedExperiment::assays(original), SummarizedExperiment::assays(direct))
    expect_identical(SingleCellExperiment::altExp(original, "transcriptome"), SingleCellExperiment::altExp(direct, "transcriptome"))
    expect_identical(SpatialExperiment::spatialCoords(original), SpatialExperiment::spatialCoords(direct))
})

test_that("symbol, previous symbol, stable ID and equivalent RaMP expression agree", {
    f <- pathwayClosureFixture()
    expected <- createPathwayObject(f$object, altExp = "transcriptome", pathwayIndex = f$index)
    for (ids in list(
        c("OLDA", "GENEB", "GENEC"), c("101", "102", "103"),
        c("RAMP_G_2", "RAMP_G_3", "RAMP_G_4")
    )) {
        x <- f$object
        rna <- SingleCellExperiment::altExp(x, "transcriptome")
        rownames(rna) <- ids
        SingleCellExperiment::altExp(x, "transcriptome") <- rna
        observed <- createPathwayObject(x, altExp = "transcriptome", pathwayIndex = f$index)
        expect_equal(.assayData(observed, "pathway", "pathwayScores"), .assayData(expected, "pathway", "pathwayScores"))
    }
    x <- f$object
    rna <- SingleCellExperiment::altExp(x, "transcriptome")
    rna <- rna[c(1, 1, 2, 3), ]
    rownames(rna) <- c("GENEA", "OLDA", "GENEB", "GENEC")
    SingleCellExperiment::altExp(x, "transcriptome") <- rna
    duplicated <- createPathwayObject(x, altExp = "transcriptome", pathwayIndex = f$index)
    expect_equal(.assayData(duplicated, "pathway", "pathwayScores"), .assayData(expected, "pathway", "pathwayScores"))
    SummarizedExperiment::assay(rna, "logcounts")[2, ] <- 3 * log1p(f$expression[1, ])
    SingleCellExperiment::altExp(x, "transcriptome") <- rna
    expect_error(createPathwayAssay(x, "genes", "transcriptome", pathwayIndex = f$index), "Multiple expression")
    averaged <- createPathwayAssay(x, "genes", "transcriptome", pathwayIndex = f$index, duplicateGenes = "mean")
    expect_equal(
        as.numeric(.assayData(averaged, "pathway_features", "logcounts")["RAMP_G_1", ]),
        2 * as.numeric(log1p(f$expression[1, ]))
    )
})

test_that("named plots use score-object members and reject ambiguous display names", {
    skip_if_not_installed("scater")
    f <- pathwayClosureFixture()
    object <- createPathwayObject(f$object, altExp = "transcriptome", pathwayIndex = f$index)
    expected <- .assayData(object, "pathway", "pathwayScores")
    reduced <- plotPathways(c("P1", "P2"), f$object, altExp = "transcriptome", pathwayIndex = f$index)
    spatial <- plotPathwaysSpatially(c("P1", "P2"), f$object, altExp = "transcriptome", pathwayIndex = f$index)
    for (id in c("P1", "P2")) expect_identical(spatial[[id]]$data$score, unname(expected[id, ]))
    for (plots in list(reduced, spatial)) {
        expect_identical(attr(plots, "pathway_coverage")$used_size, c(2L, 2L))
        for (id in c("P1", "P2")) {
            expect_equal(attr(plots[[id]], "pathway_scores"), expected[id, ])
            expect_s3_class(plots[[id]], "ggplot")
            expect_true(length(ggplot2::ggplot_build(plots[[id]])$data) > 0)
        }
    }
    expect_error(plotPathways("shared name", f$object, altExp = "transcriptome", pathwayIndex = f$index), "ambiguous")
})

test_that("coverage records zero overlap and size exclusions without changing the universe", {
    f <- pathwayClosureFixture()
    result <- fishersPathwayAnalysis(list(genes = "GENEC"),
        universe = list(genes = rownames(f$expression)),
        pathwayIndex = f$index, minPathSize = 1, verbose = FALSE
    )
    expect_equal(result$p_val[result$pathwayRampId == "P1"], 1)
    expect_equal(result$background_analytes_number, c(3L, 3L))
    scored <- createPathwayObject(f$object, altExp = "transcriptome", pathwayIndex = f$index, removeNans = FALSE)
    expect_true(all(is.na(.assayData(scored, "pathway", "pathwayScores")["unmeasured", ])))
    expect_error(createPathwayObject(f$object,
        altExp = "transcriptome", pathwayIndex = f$index,
        minPathSize = 3
    ), "No pathways")
    changed <- f$database
    changed$analytehaspathway$pathwayRampId[1] <- "P2"
    expect_error(createPathwayObject(f$object,
        altExp = "transcriptome", database = changed,
        pathwayIndex = f$index
    ), "does not match")
    x <- f$object
    S4Vectors::metadata(x)$SpaMTPData <- list(organism = "Mus musculus")
    expect_error(createPathwayObject(x, altExp = "transcriptome", pathwayIndex = f$index), "species")
})

test_that("GESECA receives canonical expression and pathway IDs instead of display names", {
    f <- pathwayClosureFixture()
    f$database$analytehaspathway <- rbind(
        f$database$analytehaspathway,
        data.frame(rampId = "RAMP_C_1", pathwayRampId = "P1")
    )
    f$index <- buildPathwayIndex(f$database)
    seen <- NULL
    local_mocked_bindings(geseca = function(pathways, expression, BPPARAM, ...) {
        expect_s4_class(BPPARAM, "SerialParam")
        expect_false(BiocParallel::bpprogressbar(BPPARAM))
        seen <<- list(pathways = pathways, E = expression)
        data.frame(pathway = names(pathways))
    }, .package = "fgsea")
    result <- runRAMPGeseca(f$expression, pathwayIndex = f$index)
    expect_setequal(rownames(seen$E), c("RAMP_G_1", "RAMP_G_3", "RAMP_G_4"))
    expect_setequal(names(seen$pathways), c("P1", "P2"))
    expect_setequal(seen$pathways$P1, c("RAMP_G_1", "RAMP_G_3"))
    expect_true("coverage_fraction" %in% names(attr(result, "pathway_coverage")))
    coverage <- attr(result, "pathway_coverage")
    expect_equal(coverage$database_size[coverage$pathwayRampId == "P1"], 3L)
})

test_that("compound-only indices without crossreferences are reusable in Fisher", {
    db <- list(
        analytehaspathway = data.frame(
            rampId = c("RAMP_C_1", "RAMP_C_2"),
            pathwayRampId = c("P1", "P2")
        ),
        pathway = data.frame(pathwayRampId = c("P1", "P2", "empty"))
    )
    index <- buildPathwayIndex(db)
    result <- fishersPathwayAnalysis(list(metabolites = "RAMP_C_1"),
        universe = list(metabolites = c("RAMP_C_1", "RAMP_C_2")), pathwayIndex = index,
        minPathSize = 1, verbose = FALSE
    )
    expect_equal(result$p_val, c(.5, 1))
    coverage <- attr(result, "pathway_coverage")
    expect_equal(coverage$used_size, c(1L, 1L, 0L))
})

test_that("RaMP-only assays exclude unmapped symbols from the measured universe", {
    f <- pathwayClosureFixture()
    db <- list(
        source_df = data.frame(
            rampId = c("RAMP_G_1", "RAMP_G_2"),
            sourceId = c("entrez:101", "entrez:102"), commonName = c("GENEA", "GENEB")
        ),
        analytehaspathway = data.frame(
            rampId = c("RAMP_G_1", "RAMP_G_2"),
            pathwayRampId = c("P1", "P2")
        ), pathway = data.frame(pathwayRampId = c("P1", "P2"))
    )
    index <- buildPathwayIndex(db)
    expect_warning(mapped <- createPathwayAssay(f$object, "genes", "transcriptome",
        assayName = "logcounts", pathwayIndex = index
    ), "unresolved in RaMP-only")
    target <- SingleCellExperiment::altExp(mapped, "pathway_features")
    expect_identical(rownames(target), c("RAMP_G_1", "RAMP_G_2"))
    expect_equal(
        S4Vectors::metadata(target)$pathway_mapping$inputs$status,
        c("mapped_ramp_only", "mapped_ramp_only", "unmapped")
    )
    fisher <- suppressWarnings(fishersPathwayAnalysis(list(genes = "GENEA"),
        universe = list(genes = rownames(f$expression)), pathwayIndex = index,
        minPathSize = 1, verbose = FALSE
    ))
    expect_identical(
        S4Vectors::metadata(target)$pathway_mapping$coverage$measured_members,
        attr(fisher, "pathway_coverage")$measured_members
    )
})

test_that("createPathwayObject defaults to logcounts and never silently falls back to counts", {
    f <- pathwayClosureFixture()
    counts_only <- f$object
    rna <- SingleCellExperiment::altExp(counts_only, "transcriptome")
    SummarizedExperiment::assay(rna, "logcounts") <- NULL
    SingleCellExperiment::altExp(counts_only, "transcriptome") <- rna
    expect_error(
        createPathwayObject(counts_only, altExp = "transcriptome", pathwayIndex = f$index),
        "logcounts"
    )
    explicit <- createPathwayObject(
        counts_only,
        altExp = "transcriptome", assayName = "counts", pathwayIndex = f$index
    )
    expect_true("pathway" %in% SingleCellExperiment::altExpNames(explicit))
})

test_that("findRegionalPathways deList excludes ambiguous m/z, aggregates adducts deterministically, and omits p_val_adj requirement", {
    spe <- SpatialExperiment::SpatialExperiment(
        assays = list(logcounts = matrix(
            seq_len(24), nrow = 4,
            dimnames = list(c("ion_ambig", "ion_c1_mh", "ion_c1_mna", "ion_c2"), paste0("px", 1:6))
        )),
        rowData = S4Vectors::DataFrame(
            mz = c(181.0707, 149.0445, 171.0264, 91.0390),
            row.names = c("ion_ambig", "ion_c1_mh", "ion_c1_mna", "ion_c2")
        ),
        colData = S4Vectors::DataFrame(region = factor(rep(c("R1", "R2"), each = 3))),
        spatialCoords = cbind(x = 1:6, y = rep(1:2, each = 3))
    )
    cand <- data.frame(
        id = c(1L, 2L, 3L, 4L),
        feature = c("ion_ambig", "ion_c1_mh", "ion_c1_mna", "ion_c2"),
        observed_mz = c(181.0707, 149.0445, 171.0264, 91.0390),
        adduct = c("M+H", "M+H", "M+Na", "M+H"),
        ramp_ids = c("RAMP_C_10; RAMP_C_11", "RAMP_C_1", "RAMP_C_1", "RAMP_C_2"),
        metabolite_names = c("isoA; isoB", "cmpd1", "cmpd1", "cmpd2"),
        score = c(0.9, 0.9, 0.85, 0.9),
        mass_score = 1,
        chemical_score = 1,
        isotope_score = NA_real_,
        adduct_network_score = NA_real_,
        ppm_error = 0.1,
        stringsAsFactors = FALSE
    )
    spe <- SpaMTP:::.setStoredData(spe, "mz_annotation", SpaMTP:::.annotation_store(cand))

    ids <- c("RAMP_C_1", "RAMP_C_2", "RAMP_C_10", "RAMP_C_11")
    db <- list(
        chem_props = data.frame(
            ramp_id = ids,
            chem_source_id = paste0("hmdb:", ids),
            common_name = c("cmpd1", "cmpd2", "isoA", "isoB"),
            stringsAsFactors = FALSE
        ),
        source_df = data.frame(
            rampId = ids,
            sourceId = paste0("hmdb:", ids),
            commonName = c("cmpd1", "cmpd2", "isoA", "isoB"),
            stringsAsFactors = FALSE
        ),
        analytehaspathway = data.frame(
            rampId = c("RAMP_C_1", "RAMP_C_2", "RAMP_C_10", "RAMP_C_11"),
            pathwayRampId = c("P_UNAMBIG", "P_UNAMBIG", "P_AMBIG", "P_AMBIG"),
            stringsAsFactors = FALSE
        ),
        pathway = data.frame(
            pathwayRampId = c("P_UNAMBIG", "P_AMBIG"),
            pathwayName = c("unambiguous pathway", "ambiguous pathway"),
            sourceId = c("P_UNAMBIG", "P_AMBIG"),
            type = "test",
            pathwayCategory = "test",
            stringsAsFactors = FALSE
        )
    )

    # deList WITHOUT p_val_adj or FDR (like descriptive markers$DEMs!)
    de_df <- data.frame(
        group = rep(c("R1", "R2"), each = 4),
        feature = rep(c("ion_ambig", "ion_c1_mh", "ion_c1_mna", "ion_c2"), 2),
        logFC = c(5.0, 1.0, 3.0, -2.0, -5.0, -1.0, -3.0, 2.0),
        stringsAsFactors = FALSE
    )

    res_excl <- findRegionalPathways(
        spe, ident = "region", deList = list(metabolites = de_df),
        analyteTypes = "metabolites", database = db,
        minPathSize = 1, maxPathSize = 10, verbose = FALSE
    )
    # Ambiguous peak excluded -> P_AMBIG has 0 used members and is not tested!
    expect_false("P_AMBIG" %in% res_excl$pathwayRampId)
    expect_equal(attr(res_excl, "annotation_metadata")$excluded_ambiguous_features, "ion_ambig")

    # Row-order invariance of duplicateMetabolites = "max_abs" and "mean"
    res_perm <- findRegionalPathways(
        spe, ident = "region", deList = list(metabolites = de_df[nrow(de_df):1, ]),
        analyteTypes = "metabolites", database = db,
        minPathSize = 1, maxPathSize = 10, verbose = FALSE
    )
    expect_equal(res_excl$NES, res_perm$NES)

    res_mean <- findRegionalPathways(
        spe, ident = "region", deList = list(metabolites = de_df),
        analyteTypes = "metabolites", duplicateMetabolites = "mean",
        database = db, minPathSize = 1, maxPathSize = 10, verbose = FALSE
    )
    res_mean_perm <- findRegionalPathways(
        spe, ident = "region", deList = list(metabolites = de_df[nrow(de_df):1, ]),
        analyteTypes = "metabolites", duplicateMetabolites = "mean",
        database = db, minPathSize = 1, maxPathSize = 10, verbose = FALSE
    )
    expect_equal(res_mean$NES, res_mean_perm$NES)

    # metaboliteAmbiguity = "expand" warns explicitly (and fgsea also warns on ties)
    expand_warns <- character()
    withCallingHandlers(
        findRegionalPathways(
            spe, ident = "region", deList = list(metabolites = de_df),
            analyteTypes = "metabolites", metaboliteAmbiguity = "expand",
            database = db, minPathSize = 1, maxPathSize = 10, verbose = FALSE
        ),
        warning = function(w) {
            expand_warns <<- c(expand_warns, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    expect_true(any(grepl("ambiguous m/z feature", expand_warns)))

    # Incomplete per-cluster deList (< 80% of object's measured features while pvalCutoff == 1) warns
    incomplete_de <- de_df[!(de_df$group == "R2" & de_df$feature != "ion_c2"), ]
    inc_warns <- character()
    withCallingHandlers(
        findRegionalPathways(
            spe, ident = "region", deList = list(metabolites = incomplete_de),
            analyteTypes = "metabolites", database = db,
            minPathSize = 1, maxPathSize = 10, verbose = FALSE
        ),
        warning = function(w) {
            inc_warns <<- c(inc_warns, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    expect_true(any(grepl("< 80% of measured features", inc_warns)))

    # R3-8: Filtering deList uniformly across ALL regions to half (50%) of measured ions also warns
    half_de <- de_df[de_df$feature %in% c("ion_c1_mh", "ion_c2"), ]
    half_warns <- character()
    withCallingHandlers(
        findRegionalPathways(
            spe, ident = "region", deList = list(metabolites = half_de),
            analyteTypes = "metabolites", database = db,
            minPathSize = 1, maxPathSize = 10, verbose = FALSE
        ),
        warning = function(w) {
            half_warns <<- c(half_warns, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    expect_true(any(grepl("< 80% of measured features", half_warns)))
})

test_that("non-human metabolite pathway workflows skip HGNC and createPathwayAssay stores readable names (U3, U10)", {
    f <- pathwayClosureFixture()
    mapped_genes <- createPathwayAssay(
        f$object, analyteType = "genes", altExp = "transcriptome",
        assayName = "logcounts", outputExperiment = "gene_ids", pathwayIndex = f$index
    )
    rd_genes <- SummarizedExperiment::rowData(SingleCellExperiment::altExp(mapped_genes, "gene_ids"))
    expect_identical(as.character(rd_genes$common_name), c("GENEA", "GENEB", "GENEC"))
    expect_identical(as.character(rd_genes$display_label), c("GENEA", "GENEB", "GENEC"))

    # Metabolite-only mouse SpatialExperiment with SpaMTPData organism metadata
    ids <- paste0("RAMP_C_", 1:6)
    mzs <- c(181.0707, 149.0445, 91.0390, 133.0495, 175.1190, 118.0863)
    fnames <- paste0("mz-", mzs)
    spe_mm <- SpatialExperiment::SpatialExperiment(
        assays = list(logcounts = matrix(
            c(5, 4, 3, 2, -1, -2, 6, 5, 3, 2, -1, -3, 1, 1, 2, 2, 4, 5, 1, 2, 2, 1, 5, 4),
            nrow = 6, dimnames = list(fnames, paste0("px", 1:4))
        )),
        rowData = S4Vectors::DataFrame(
            mz = mzs, .spamtp_feature_id = as.character(1:6), row.names = fnames
        ),
        colData = S4Vectors::DataFrame(region = factor(c("A", "A", "B", "B"))),
        spatialCoords = cbind(x = 1:4, y = c(1, 2, 1, 2))
    )
    S4Vectors::metadata(spe_mm)$SpaMTPData <- list(organism = "Mus musculus")
    cmpd_names <- c("D-Glucose", "L-Glutamic acid", "L-Lactic acid", "L-Aspartic acid", "L-Arginine", "L-Valine")
    cand <- data.frame(
        feature_id = as.character(1:6),
        observed_mz = mzs,
        adduct = "M+H",
        ramp_ids = ids,
        metabolite_names = cmpd_names,
        score = 0.95, mass_score = 0.95, chemical_score = 1,
        isotope_score = NA_real_, adduct_network_score = NA_real_, ppm_error = 0.1,
        stringsAsFactors = FALSE
    )
    spe_mm <- SpaMTP:::.setStoredData(spe_mm, "mz_annotation", SpaMTP:::.annotation_store(cand))
    db_mm <- list(
        chem_props = data.frame(
            ramp_id = ids,
            chem_source_id = paste0("hmdb:HMDB", 1:6),
            common_name = cmpd_names,
            stringsAsFactors = FALSE
        ),
        source_df = data.frame(
            rampId = c(ids, "RAMP_G_99"),
            sourceId = c(paste0("hmdb:HMDB", 1:6), "gene_symbol:G99"),
            commonName = c(cmpd_names, "G99"),
            stringsAsFactors = FALSE
        ),
        analytehaspathway = data.frame(
            rampId = ids,
            pathwayRampId = c(rep("P_MET", 4), rep("P_AA", 2)),
            stringsAsFactors = FALSE
        ),
        pathway = data.frame(
            pathwayRampId = c("P_MET", "P_AA"),
            pathwayName = c("Central carbon metabolism", "Amino acid pool"),
            sourceId = c("WP_MET", "WP_AA"),
            type = "wiki",
            stringsAsFactors = FALSE
        )
    )
    # Mark source_df as official-like to ensure skipGenes / auto non-human still avoids HGNC error
    attr(db_mm$source_df, "spamtp_database") <- list(version = "test")

    spe_mm <- createPathwayAssay(
        spe_mm, analyteType = "metabolites", assayName = "logcounts",
        database = db_mm, verbose = FALSE
    )
    pf <- SingleCellExperiment::altExp(spe_mm, "pathway_features")
    expect_setequal(rownames(pf), ids)
    pf_ord <- pf[ids, ]
    expect_identical(as.character(SummarizedExperiment::rowData(pf_ord)$common_name), cmpd_names)
    expect_identical(as.character(SummarizedExperiment::rowData(pf_ord)$display_label), cmpd_names)
    expect_identical(S4Vectors::metadata(pf)$pathway_mapping$provenance$organism, "Mus musculus")

    # U3: findRegionalPathways in ranks mode works on Mus musculus (explicit AND auto-detected) without HGNC error
    cm <- matrix(
        c(3.0, 2.5, 2.0, 1.5, -1.5, -2.5, -3.0, -2.5, -2.0, -1.5, 1.5, 2.5),
        nrow = 6, ncol = 2, dimnames = list(ids, c("A", "B"))
    )
    reg_explicit <- findRegionalPathways(
        spe_mm, ranks = list(metabolites = cm),
        database = db_mm, organism = "Mus musculus",
        minPathSize = 2, maxPathSize = 5, verbose = FALSE
    )
    expect_true("P_MET" %in% reg_explicit$pathwayRampId)

    reg_auto <- findRegionalPathways(
        spe_mm, ranks = list(metabolites = cm),
        database = db_mm,
        minPathSize = 2, maxPathSize = 10, verbose = FALSE
    )
    expect_equal(reg_auto$NES, reg_explicit$NES)

    # Explicit geneMapping = "hgnc" on Mus musculus names geneMapping = "ramp" in its error
    expect_error(
        buildPathwayIndex(db_mm, geneMapping = "hgnc", organism = "Mus musculus"),
        'geneMapping = "ramp"'
    )
})
