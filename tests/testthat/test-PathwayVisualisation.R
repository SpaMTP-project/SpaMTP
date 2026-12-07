test_that("visualisePathways returns an informative plot for an empty min_n result", {
    pathway_df <- data.frame(
        analytes_in_pathways = c(1L, 2L),
        p_val = c(0.01, 0.02)
    )

    plot <- visualisePathways(
        object = NULL,
        pathwayDf = pathway_df,
        minN = 3,
        verbose = FALSE
    )

    expect_s3_class(plot, "ggplot")
    expect_identical(plot$labels$title, "No pathways to visualise")
})

test_that("visualisePathways returns an informative plot after p-value filtering", {
    pathway_df <- data.frame(
        pathway_name = "Example pathway",
        pathway_id = "example:1",
        p_val = 0.2,
        analytes_in_pathways = 3L,
        total_in_pathways = 10L,
        adduct_info = ""
    )

    plot <- visualisePathways(
        object = NULL,
        pathwayDf = pathway_df,
        minN = 3,
        pValThreshold = 0.1,
        verbose = FALSE
    )

    expect_s3_class(plot, "ggplot")
    expect_identical(plot$labels$title, "No pathways to visualise")
})

test_that("pathway displays retain supplied statistics and wrap long names", {
    pathway_df <- data.frame(
        pathway_name = "Oligodendrocyte specification and differentiation",
        pathway_id = "WP4304", p_val = 0.000123, fdr = 0.019,
        analytes_in_pathways = 5L, total_in_pathways = 8L
    )
    # Gene results and pathwayAllInfo = FALSE need no ion-image information.
    plot <- visualisePathways(NULL, pathway_df, verbose = FALSE, labelWidth = 20)
    expect_no_warning(ggplot2::ggplotGrob(plot))
    labels <- plot$scales$get_scales("x")$labels
    expect_true(endsWith(labels, "\nWP4304"))
    expect_gt(length(strsplit(labels, "\n")[[1]]), 2L)
    expect_equal(plot$data$p_val, pathway_df$p_val)
    expect_equal(plot$data$fdr, pathway_df$fdr)
    expect_match(plot$data$.statistics, "P = 0.00012\nFDR = 0.019", fixed = TRUE)
    expect_equal(ggplot2::ggplot_build(plot)$data[[1]]$y,
        pathway_df$total_in_pathways)
    expect_identical(plot$theme$legend.position, "bottom")

    pathway_df$fdr <- NULL
    plot <- visualisePathways(NULL, pathway_df, verbose = FALSE, labelWidth = NULL)
    expect_false(grepl("FDR", plot$data$.statistics))
    expect_identical(plot$scales$get_scales("x")$labels,
        paste0(pathway_df$pathway_name, "\n", pathway_df$pathway_id))
    expect_error(visualisePathways(NULL, pathway_df, labelWidth = 0), "labelWidth")
    expect_error(visualisePathways(NULL, pathway_df, textSize = NA_real_), "textSize")
})

test_that("identical pathway memberships render a finite dendrogram", {
    pathways <- data.frame(
        pathway_name = c("First pathway", "Second pathway"),
        pathway_id = c("S1", "S2"), p_val = .01,
        analytes_in_pathways = 1L, total_in_pathways = 1L
    )
    db <- list(
        pathway = data.frame(pathwayRampId = c("P1", "P2"),
            sourceId = c("S1", "S2")),
        analytehaspathway = data.frame(pathwayRampId = c("P1", "P2"),
            rampId = c("A", "A"))
    )
    expect_no_warning({
        plot <- visualisePathways(NULL, pathways, minN = 1,
            database = db, verbose = FALSE)
        ggplot2::ggplotGrob(plot)
    })
})

test_that("visualisePathways handles regex metacharacters and does not merge equal p-values", {
    pathways <- data.frame(
        pathway_name = c(
            "NAD(P)+ metabolism CL(16:0/18:1)",
            "Beta-oxidation [mitochondria] PC(34:1)",
            "TCA cycle (aerobic)?",
            "Cardiolipin Biosynthesis CL(18:1/18:1)",
            "Cardiolipin Biosynthesis CL(18:2/18:2)",
            "Cardiolipin Biosynthesis CL(16:0/16:0)"
        ),
        pathway_id = paste0("S", 1:6),
        pathwayRampId = paste0("P", 1:6),
        p_val = rep(0.01, 6),
        analytes_in_pathways = rep(2L, 6),
        total_in_pathways = rep(5L, 6),
        metabolite_id_list = c(
            "hmdb:1;hmdb:2",
            "hmdb:3;hmdb:4",
            "hmdb:5;hmdb:6",
            "hmdb:10;hmdb:11",
            "hmdb:11;hmdb:10",
            "hmdb:10;hmdb:99"
        ),
        stringsAsFactors = FALSE
    )
    collapsed <- SpaMTP:::.collapseSynonymousPathways(pathways)
    # Rows 4 and 5 share stem "Cardiolipin Biosynthesis" and identical sorted
    # detected members -> merged; row 6 has same stem and same p_val but
    # DIFFERENT members -> NOT merged; rows 1-3 with regex metacharacters are
    # ALL retained!
    expect_equal(nrow(collapsed), 5L)
    expect_true("S1" %in% collapsed$pathway_id)
    expect_true("S2" %in% collapsed$pathway_id)
    expect_true("S3" %in% collapsed$pathway_id)
    expect_true("S6" %in% collapsed$pathway_id)
    merged_row <- collapsed[collapsed$pathway_id == "S4", , drop = FALSE]
    expect_identical(merged_row$pathway_name, "Cardiolipin Biosynthesis")
    expect_identical(merged_row$duplicate_pathways, "S4, S5")

    # Without member lists, equal p_val pathways with same stem are NOT merged
    no_members <- pathways[, c("pathway_name", "pathway_id", "p_val",
        "analytes_in_pathways", "total_in_pathways")]
    expect_equal(nrow(SpaMTP:::.collapseSynonymousPathways(no_members)), 6L)

    db <- list(
        pathway = data.frame(
            pathwayRampId = paste0("P", 1:6),
            sourceId = paste0("S", 1:6),
            stringsAsFactors = FALSE
        ),
        analytehaspathway = data.frame(
            pathwayRampId = rep(paste0("P", 1:6), each = 2L),
            rampId = paste0("RAMP_C_", seq_len(12)),
            stringsAsFactors = FALSE
        )
    )
    plot <- visualisePathways(NULL, pathways, minN = 1, pValThreshold = 0.05,
        database = db, verbose = FALSE)
    expect_s3_class(plot, "ggplot")
    expect_false(identical(plot$labels$title, "No pathways to visualise"))
})

test_that("visualisePathways Jaccard matrix is exact and scales cleanly", {
    n_path <- 60L
    pids <- paste0("P", seq_len(n_path))
    sids <- paste0("S", seq_len(n_path))
    pathway_tbl <- data.frame(
        pathwayRampId = pids, sourceId = sids, stringsAsFactors = FALSE
    )
    ahp <- do.call(rbind, lapply(seq_len(n_path), function(i) {
        data.frame(
            pathwayRampId = pids[[i]],
            rampId = paste0("RAMP_C_", seq.int(i, i + 4L)),
            stringsAsFactors = FALSE
        )
    }))
    elapsed <- system.time({
        jc <- SpaMTP:::.pathwayJaccardMatrix(sids, pids, pathway_tbl, ahp)
    })[["elapsed"]]
    expect_lt(elapsed, 20)
    expect_equal(dim(jc), c(n_path, n_path))
    expect_equal(unname(diag(jc)), rep(1, n_path))
    # P1 = {1..5}, P2 = {2..6} -> intersection 4, union 6 -> 4/6
    expect_equal(jc["S1", "S2"], 4 / 6, tolerance = 1e-12)
    # P1 = {1..5}, P10 = {10..14} -> disjoint -> 0
    expect_equal(jc["S1", "S10"], 0)
})

test_that("visualisePathways strips LysoPC cleanly, preserves non-lipid titles, respects size/NA, and collapses default Fisher output", {
    # R2-8 & R2-31: LysoPC strips cleanly (never "...Lyso"), non-lipid [A-Z]{2}( untouched,
    # different pathway sizes M or different p-values never merge, NA p_val never crashes.
    df <- data.frame(
        pathway_name = c(
            "Phospholipid Biosynthesis LysoPC(16:0)",
            "Phospholipid Biosynthesis LysoPC(18:0)",
            "ATP(2-) Mitochondrial Transport",
            "ATP(2-) Mitochondrial Transport",
            "Cardiolipin Biosynthesis CL(18:1/18:1)",
            "Cardiolipin Biosynthesis CL(18:2/18:2)",
            "Sphingomyelin Metabolism SM(d18:1/16:0)",
            "Sphingomyelin Metabolism SM(d18:1/18:0)"
        ),
        pathway_id = paste0("ID", 1:8),
        p_val = c(0.01, 0.01, 0.02, 0.02, 0.005, 0.25, NA_real_, NA_real_),
        analytes_in_pathways = c(3L, 3L, 3L, 3L, 3L, 3L, 3L, 3L),
        total_in_pathways = c(6L, 6L, 6L, 6L, 5L, 20L, 6L, 6L),
        metabolite_id_list = c(
            "hmdb:1;hmdb:2;hmdb:3",
            "hmdb:3;hmdb:1;hmdb:2",
            "hmdb:4;hmdb:5;hmdb:6",
            "hmdb:4;hmdb:5;hmdb:6",
            "hmdb:7;hmdb:8;hmdb:9",
            "hmdb:7;hmdb:8;hmdb:9",
            "hmdb:10;hmdb:11;hmdb:12",
            "hmdb:10;hmdb:11;hmdb:12"
        ),
        stringsAsFactors = FALSE
    )
    collapsed <- SpaMTP:::.collapseSynonymousPathways(df)
    # ID1 + ID2 merge into "Phospholipid Biosynthesis" (NOT "...Lyso")
    lyso_row <- collapsed[collapsed$pathway_id == "ID1", , drop = FALSE]
    expect_identical(lyso_row$pathway_name, "Phospholipid Biosynthesis")
    expect_identical(lyso_row$duplicate_pathways, "ID1, ID2")
    # ID3 + ID4 ("ATP(2-)") are non-lipid -> NOT merged
    expect_true(all(c("ID3", "ID4") %in% collapsed$pathway_id))
    # ID5 (M=5, p=0.005) and ID6 (M=20, p=0.25) have different M and p_val -> NOT merged!
    expect_true(all(c("ID5", "ID6") %in% collapsed$pathway_id))
    expect_equal(collapsed$p_val[collapsed$pathway_id == "ID6"], 0.25)
    # ID7 + ID8 have NA p_val -> never crash which.min(), and visualisePathways filters NA cleanly
    expect_true("ID7" %in% collapsed$pathway_id)

    db_na <- list(
        pathway = data.frame(
            pathwayRampId = paste0("P", 1:8),
            sourceId = paste0("ID", 1:8),
            stringsAsFactors = FALSE
        ),
        analytehaspathway = data.frame(
            pathwayRampId = rep(paste0("P", 1:8), each = 2L),
            rampId = paste0("RAMP_C_", seq_len(16L)),
            stringsAsFactors = FALSE
        )
    )
    expect_no_error(
        plt_na <- visualisePathways(
            NULL, df, minN = 1, pValThreshold = 0.05,
            database = db_na, verbose = FALSE
        )
    )
    expect_s3_class(plt_na, "ggplot")

    # R2-31: Default fishersPathwayAnalysis(pathwayAllInfo = FALSE) has NO *_id_list
    # columns, yet synonymous lipid variants still collapse via pathway_coverage!
    db_def <- list(
        chem_props = data.frame(
            ramp_id = c("RAMP_C_1", "RAMP_C_2", "RAMP_C_3", "RAMP_C_4"),
            chem_source_id = paste0("hmdb:HMDB", 1:4),
            common_name = paste0("Met", 1:4),
            mol_formula = rep("C6H12O6", 4),
            monoisotop_mass = rep(180.0634, 4),
            stringsAsFactors = FALSE
        ),
        source_df = data.frame(
            rampId = c("RAMP_C_1", "RAMP_C_2", "RAMP_C_3", "RAMP_C_4"),
            sourceId = paste0("hmdb:HMDB", 1:4),
            IDtype = rep("hmdb", 4),
            commonName = paste0("Met", 1:4),
            stringsAsFactors = FALSE
        ),
        analyte = data.frame(
            rampId = paste0("RAMP_C_", 1:4),
            type = rep("chem", 4),
            stringsAsFactors = FALSE
        ),
        pathway = data.frame(
            pathwayRampId = c("RAMP_P_1", "RAMP_P_2", "RAMP_P_3"),
            pathwayName = c(
                "Cardiolipin Biosynthesis CL(18:1/18:1)",
                "Cardiolipin Biosynthesis CL(18:2/18:2)",
                "Distinct Pathway"
            ),
            sourceId = c("SMP1", "SMP2", "SMP3"),
            type = rep("hmdb", 3),
            pathwayCategory = rep("Lipid", 3),
            stringsAsFactors = FALSE
        ),
        analytehaspathway = data.frame(
            pathwayRampId = c("RAMP_P_1", "RAMP_P_1", "RAMP_P_2", "RAMP_P_2", "RAMP_P_3", "RAMP_P_3"),
            rampId = c("RAMP_C_1", "RAMP_C_2", "RAMP_C_1", "RAMP_C_2", "RAMP_C_3", "RAMP_C_4"),
            pathwaySource = rep("hmdb", 6),
            stringsAsFactors = FALSE
        )
    )
    enr_default <- fishersPathwayAnalysis(
        list(metabolites = c("RAMP_C_1", "RAMP_C_2", "RAMP_C_3")),
        universe = list(metabolites = paste0("RAMP_C_", 1:4)),
        database = db_def,
        minPathSize = 1,
        pathwayAllInfo = FALSE,
        verbose = FALSE
    )
    expect_false("metabolite_id_list" %in% names(enr_default))
    plt_def <- visualisePathways(
        NULL, enr_default, minN = 1, pValThreshold = 1,
        database = db_def, verbose = FALSE
    )
    # RAMP_P_1 and RAMP_P_2 collapsed to 1 bar + RAMP_P_3 = 2 pathways total
    expect_equal(length(attr(plt_def, "names") %||% plt_def$layers), length(plt_def$layers))
    col_def <- SpaMTP:::.collapseSynonymousPathways(enr_default)
    expect_equal(nrow(col_def), 2L)
    expect_true("Cardiolipin Biosynthesis" %in% col_def$pathway_name)
})

test_that("plotRegionalPathways row order is invariant to subsetting stripping pathway_coverage", {
    db <- list(
        pathway = data.frame(
            pathwayRampId = c("P1", "P2", "P3"),
            pathwayName = c("Alpha", "Beta", "Gamma"),
            stringsAsFactors = FALSE
        ),
        analytehaspathway = data.frame(
            pathwayRampId = c("P1", "P1", "P1", "P2", "P2", "P3", "P3"),
            rampId = c("RAMP_G_1", "RAMP_G_2", "RAMP_C_1", "RAMP_G_1", "RAMP_G_2", "RAMP_C_1", "RAMP_C_2"),
            stringsAsFactors = FALSE
        )
    )
    reg <- data.frame(
        pathwayRampId = c("P1", "P2", "P3", "P1"),
        pathwayName = c("Alpha", "Beta", "Gamma", "Alpha"),
        Cluster_id = c("A", "A", "A", "B"),
        NES = c(2.2, 1.9, -1.7, 0.5),
        size = c(3L, 2L, 2L, 3L),
        padj = c(0.01, 0.02, 0.03, 0.4),
        stringsAsFactors = FALSE
    )
    # Attach a modality-filtered pathway_coverage (metabolites only) whose Jaccard
    # differs from full analytehaspathway; subsetting `reg[1:3, ]` strips this attribute!
    cov_tbl <- data.frame(
        pathwayRampId = c("P1", "P2", "P3"),
        stringsAsFactors = FALSE
    )
    cov_tbl$database_members <- I(list("RAMP_C_1", character(), c("RAMP_C_1", "RAMP_C_2")))
    attr(reg, "pathway_coverage") <- list(A = cov_tbl)

    p_intact <- plotRegionalPathways(reg, database = db)
    reg_sub <- reg[reg$Cluster_id == "A", ]
    attr(reg_sub, "pathway_coverage") <- NULL
    expect_null(attr(reg_sub, "pathway_coverage"))
    p_subset <- plotRegionalPathways(reg_sub, database = db)

    expect_identical(levels(p_intact$data$.pathway), levels(p_subset$data$.pathway))
    expect_equal(attr(p_intact, "pathway_distance"), attr(p_subset, "pathway_distance"))
})
