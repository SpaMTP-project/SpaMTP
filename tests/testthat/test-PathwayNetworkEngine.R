test_that("topology catalog resolves names and IDs without rescanning lists", {
    topology <- function(id, title) list(id = id, title = title)
    sources <- list(
        wiki = list("Pathway A" = topology("WP1", "Pathway A")),
        hmdb = list("Pathway B" = topology("SMP2", "Pathway B"))
    )
    catalog <- SpaMTP:::.pn_topology_catalog(sources, useCache = FALSE)
    rows <- data.frame(
        pathwayName = c("pathway a", "unknown title"),
        sourceId = c("wp1", "smp2"),
        type = c("WikiPathways", "HMDB"),
        stringsAsFactors = FALSE
    )
    result <- SpaMTP:::.pn_resolve_topologies(rows, catalog, sources)

    expect_true(all(result$found))
    expect_equal(result$topologies[[1]]$id, "WP1")
    expect_equal(result$topologies[[2]]$id, "SMP2")
})

test_that("edge preparation includes direct protein edges and shared metadata", {
    topology <- list(
        mixedEdges = data.frame(
            src = "RAMP_G_1", dest = "RAMP_C_1", directed = 1L,
            reaction_type = 1L
        ),
        protEdges = data.frame(
            src = "RAMP_G_1", dest = "RAMP_G_2", directed = 1L,
            reaction_type = 2L
        )
    )
    reaction <- data.frame(
        reaction_type = 1:2,
        reaction_name = c("Indirect", "Binding"),
        linetype = c("dashed", "solid"),
        arrowhead = c("arrow", "revarrow"),
        colour = c("black", "blue")
    )
    edges <- SpaMTP:::.pn_prepare_edges(topology, reaction)

    expect_equal(nrow(edges), 2)
    expect_setequal(edges$reaction_name, c("Indirect", "Binding"))
    expect_true(all(edges$weight >= 2L))
})

test_that("node pruning preserves detected analytes and incident neighbours", {
    edges <- data.frame(
        src = paste0("n", 1:20),
        dest = paste0("n", 2:21),
        reaction_type = 1L,
        reaction_name = "Interaction",
        linetype = "solid",
        arrowhead = "arrow",
        colour = "black",
        weight = 2L
    )
    result <- SpaMTP:::.pn_prune_edges(edges, detected = "n20", maxNodes = 6)
    retained <- unique(c(result$src, result$dest))

    expect_true("n20" %in% retained)
    expect_true(any(c("n19", "n21") %in% retained))
    expect_lte(length(retained), 6)
})

test_that("current leading-edge IDs missing from old topology stay visible", {
    edges <- data.frame(
        src = "RAMP_G_1", dest = "RAMP_C_1",
        reaction_type = 1L, reaction_name = "Interaction",
        linetype = "solid", arrowhead = "arrow", colour = "black", weight = 2L,
        stringsAsFactors = FALSE
    )
    metabolite <- data.frame(
        ramp_id = "RAMP_C_NEW", mz_name = "mz-149.04445", adduct = "M+H",
        common_name = "Current metabolite", avg_log2FC = 1.5,
        stringsAsFactors = FALSE
    )
    result <- SpaMTP:::.pn_build_one_network(
        edges = edges,
        detected = "RAMP_C_NEW",
        clusterKey = "region1",
        geneLookup = list(),
        metaboliteLookup = list(region1 = metabolite),
        nameMap = c(RAMP_G_1 = "GENE1", RAMP_C_1 = "Old metabolite"),
        maxNodes = 10
    )

    node <- result$nodes[result$nodes$id == "RAMP_C_NEW", , drop = FALSE]
    expect_equal(nrow(node), 1L)
    expect_true(node$detected)
    expect_equal(node$name, "Current metabolite")
    expect_match(node$display, "mz-149.04445", fixed = TRUE)
    expect_true(node$leading_edge)
    expect_false(node$annotated)
    expect_true(is.na(node$annotation_score))
})

test_that("annotated pathway mode includes non-DE RaMP compounds", {
    annotations <- data.frame(
        ramp_id = c("RAMP_C_LEADING", "RAMP_C_NONDE", "RAMP_C_OTHER"),
        score = c(0.8, 0.7, 0.9),
        stringsAsFactors = FALSE
    )
    pathway_rows <- data.frame(
        pathwayName = "Pathway A", sourceId = "WP1",
        stringsAsFactors = FALSE
    )
    membership <- data.frame(
        rampId = c("RAMP_C_LEADING", "RAMP_C_NONDE", "RAMP_C_OTHER"),
        pathwayRampId = c("RAMP_P_1", "RAMP_P_1", "RAMP_P_2"),
        stringsAsFactors = FALSE
    )
    pathways <- data.frame(
        pathwayRampId = c("RAMP_P_1", "RAMP_P_2"),
        pathwayName = c("Pathway A", "Pathway B"),
        sourceId = c("WP1", "WP2"),
        stringsAsFactors = FALSE
    )

    result <- SpaMTP:::.pn_annotated_metabolites_by_pathway(
        annotations, "Pathway A", pathway_rows, membership, pathways
    )

    expect_setequal(
        result[["Pathway A"]],
        c("RAMP_C_LEADING", "RAMP_C_NONDE")
    )

    scores <- SpaMTP:::.pn_annotation_score_map(rbind(
        annotations,
        data.frame(ramp_id = "RAMP_C_NONDE", score = 0.95)
    ))
    expect_equal(unname(scores["RAMP_C_NONDE"]), 0.95)
})

test_that("identity networks retain compounds and reconcile leading-edge gene records", {
    reference <- data.frame(
        hgnc_id = c("HGNC:1", "HGNC:2"), symbol = c("GENEA", "GENEB"),
        status = "Approved", entrez_id = c("101", "102"),
        uniprot_ids = c("U1", "U2")
    )
    source <- data.frame(
        rampId = c("RAMP_G_A", "RAMP_G_ALIAS", "RAMP_G_OTHER"),
        sourceId = c("entrez:101", "uniprot:U1", "entrez:102"),
        commonName = c("GENEA", "GENEA", "GENEB")
    )
    index <- buildGeneMappingIndex(source, reference)
    edges <- data.frame(
        src = c("RAMP_G_ALIAS", "RAMP_G_OTHER"), dest = "RAMP_C_M",
        reaction_name = "Interaction", linetype = "solid",
        arrowhead = "arrow", colour = "black", weight = 1
    )
    rows <- data.frame(pathwayName = "Pathway A", Cluster_id = "region1",
        leadingEdge = I(list("RAMP_G_A")))
    args <- list(
        pathwayRows = rows, pathwayNames = "Pathway A",
        preparedEdges = list("Pathway A" = edges), clusters = "region1",
        geneLookup = list(region1 = data.frame(
            rampId = c("RAMP_G_ALIAS", "RAMP_G_OTHER"),
            gene = c("RAMP_G_A", "RAMP_G_OTHER"),
            commonName = c("GENEA", "GENEB"), avg_log2FC = c(1.2, -0.7)
        )),
        metaboliteLookup = list(region1 = data.frame(
            ramp_id = "RAMP_C_M", mz_name = "RAMP_C_M", adduct = "",
            common_name = "Compound M", avg_log2FC = 0.5
        )),
        nameMap = c(RAMP_G_ALIAS = "A", RAMP_G_OTHER = "B", RAMP_C_M = "M"),
        maxNodes = 3, metaboliteDetection = "annotated",
        annotatedMetabolites = list("Pathway A" = "RAMP_C_M"),
        fixedCompoundIds = TRUE, geneIndex = index
    )
    built <- do.call(SpaMTP:::.pn_build_network_collection, args)
    nodes <- built$networks$region1[["Pathway A"]]$nodes
    expect_setequal(nodes$id, c("RAMP_G_ALIAS", "RAMP_G_OTHER", "RAMP_C_M"))
    expect_true(nodes$leading_edge[nodes$id == "RAMP_G_ALIAS"])
    expect_false("RAMP_G_A" %in% nodes$id)
    expect_identical(nodes$name[nodes$id == "RAMP_G_ALIAS"], "GENEA")
    expect_true(nodes$detected[nodes$id == "RAMP_C_M"])
    expect_true(is.na(nodes$annotation_score[nodes$id == "RAMP_C_M"]))
    expect_false(nodes$leading_edge[nodes$id == "RAMP_G_OTHER"])
    expect_true("RAMP_G_OTHER" %in% built$matrix_ids)

    # Scores still govern an original mass-feature overlay.
    args$fixedCompoundIds <- FALSE
    args$annotationScores <- c(RAMP_C_M = 0.01)
    scored <- do.call(SpaMTP:::.pn_build_network_collection, args)
    scored_nodes <- scored$networks$region1[["Pathway A"]]$nodes
    expect_false(scored_nodes$detected[scored_nodes$id == "RAMP_C_M"])
    expect_equal(scored_nodes$annotation_score[scored_nodes$id == "RAMP_C_M"], 0.01)

    # Preserve the current identity as an isolated node only when none of its
    # non-conflicting equivalents occurs in the archived topology.
    unrelated <- edges[0, ]
    expect_identical(SpaMTP:::.pn_topology_leading_edge("RAMP_G_A", unrelated,
        index), "RAMP_G_A")
    both <- rbind(edges, transform(edges[1, ], src = "RAMP_G_A"))
    expect_setequal(SpaMTP:::.pn_topology_leading_edge("RAMP_G_A", both, index),
        c("RAMP_G_A", "RAMP_G_ALIAS"))
})

test_that("spatial previews retain the physical coordinate aspect", {
    object <- SpatialExperiment::SpatialExperiment(
        assays = list(counts = matrix(1:4, nrow = 1,
            dimnames = list("ion", paste0("p", 1:4))
        )),
        colData = S4Vectors::DataFrame(region = c("A", "A", "B", "B")),
        spatialCoords = cbind(x = c(0, 100, 200, 0), y = c(0, 0, 0, 50))
    )
    payload <- .pn_spatial_payload(object,
        ident = "region", image = NULL, matrixIds = character(),
        geneDe = NULL, metaboliteDe = NULL
    )
    expect_equal(payload$aspect_ratio, 4)
    expect_equal(payload$coordinates$x, c(0, 0.5, 1, 0))
    expect_equal(payload$coordinates$y, c(0, 0, 0, 1))
    expect_identical(payload$clusters, c("A", "A", "B", "B"))
})

test_that("network JSON template is valid and contains new controls", {
    payload <- list(
        title = "Test network",
        pathways = "Pathway A",
        clusters = "Cluster 1",
        networks = list(list(list(
            nodes = data.frame(
                id = "RAMP_G_1", group = "rna", expr = 1.2,
                name = "GENE1", display = "GENE1", detected = TRUE
            ),
            links = SpaMTP:::.pn_empty_links()
        ))),
        spatial = list(
            coordinates = data.frame(x = 0.5, y = 0.5),
            clusters = "Cluster 1",
            expression = list(rna = list(RAMP_G_1 = 3), mets = list()),
            displayed_points = 1L,
            total_points = 1L
        ),
        palette = c("#000000", "#ffffff"),
        fc_limit = 2,
        label_mode = "detected",
        metadata = list(
            max_nodes = 500L,
            annotation_score_threshold = 0.05,
            annotation_score_floor = 0.01,
            annotation_score_ceiling = 1,
            metabolite_detection = "annotated",
            annotation_controls = TRUE
        )
    )
    html <- SpaMTP:::.pn_render_html(payload)

    expect_false(grepl("__SPAMTP_PAYLOAD__", html, fixed = TRUE))
    expect_match(html, "Focused network", fixed = TRUE)
    expect_match(html, "Highlighted nodes", fixed = TRUE)
    expect_match(html, "Balanced force", fixed = TRUE)
    expect_match(html, "Gene ↔ metabolite", fixed = TRUE)
    expect_match(html, "d3.forceSimulation", fixed = TRUE)
    expect_match(html, "layoutParameters", fixed = TRUE)
    expect_match(html, "fitNetworkView", fixed = TRUE)
    expect_match(html, "Min annotation score", fixed = TRUE)
    expect_match(html, "All annotations", fixed = TRUE)
    expect_match(html, "visibleWorldBounds", fixed = TRUE)
    expect_match(html, "invertX", fixed = TRUE)
    expect_match(html, "Dragged nodes remain pinned", fixed = TRUE)
    expect_match(html, "item.pinned = true", fixed = TRUE)
    expect_match(html, "updateReactionLegend(network.links)", fixed = TRUE)
    expect_match(html, "node-gene, .node-metabolite", fixed = TRUE)
    expect_match(html, "stroke: #64748b", fixed = TRUE)
    expect_match(html, "id=\"spatial-legend\"", fixed = TRUE)
    expect_match(html, "id=\"spatial-gradient\"", fixed = TRUE)
    expect_match(html, "Colours are clipped at the 99th percentile", fixed = TRUE)
    expect_match(html, '"RAMP_G_1"', fixed = TRUE)
    expect_match(html, '"pathways":["Pathway A"]', fixed = TRUE)
    expect_match(html, '"networks":[[', fixed = TRUE)
})

test_that("pathway network API exposes interactive layout selection", {
    layouts <- eval(formals(pathwayNetworkPlots)$layoutMode)

    expect_equal(layouts, c("repulsion", "force", "radial", "bipartite"))
    expect_equal(eval(formals(pathwayNetworkPlots)$annotationScoreFloor), 0.01)
})

test_that("standard and curated FMP10 annotation engines are current", {
    expect_true(SpaMTP:::.pn_is_current_annotation_metadata(
        list(engine = "indexed-chemical-v2")
    ))
    expect_true(SpaMTP:::.pn_is_current_annotation_metadata(
        list(engine = "curated-fmp10-v2")
    ))
    expect_false(SpaMTP:::.pn_is_current_annotation_metadata(
        list(engine = "legacy-mass-match")
    ))
    expect_false(SpaMTP:::.pn_is_current_annotation_metadata(list()))
})

test_that("network nodes retain low-score candidates for frontend filtering", {
    edges <- data.frame(
        src = "RAMP_G_1", dest = "RAMP_C_LOW",
        reaction_type = 1L, reaction_name = "Interaction",
        linetype = "solid", arrowhead = "arrow", colour = "black", weight = 2L,
        stringsAsFactors = FALSE
    )
    result <- SpaMTP:::.pn_build_one_network(
        edges = edges,
        detected = "RAMP_G_1",
        clusterKey = "region1",
        geneLookup = list(),
        metaboliteLookup = list(),
        nameMap = c(RAMP_G_1 = "GENE1", RAMP_C_LOW = "Low score"),
        maxNodes = 10,
        leadingEdge = "RAMP_G_1",
        annotated = "RAMP_C_LOW",
        annotationScores = c(RAMP_C_LOW = 0.02)
    )

    node <- result$nodes[result$nodes$id == "RAMP_C_LOW", , drop = FALSE]
    expect_true(node$annotated)
    expect_false(node$detected)
    expect_equal(node$annotation_score, 0.02)
})

test_that("graph node names fall back to chemical properties", {
    source <- data.frame(
        rampId = c("RAMP_C_1", "RAMP_G_1", "RAMP_C_2"),
        sourceId = c("chebi:1", "gene_symbol:GENE1", "chebi:2"),
        IDtype = c("chebi", "gene_symbol", "chebi"),
        commonName = c(NA_character_, "GENE1", NA_character_)
    )
    chemical <- data.frame(
        ramp_id = "RAMP_C_1", common_name = "Metabolite 1"
    )

    result <- SpaMTP:::.pn_name_map(
        source, c("RAMP_C_1", "RAMP_G_1", "RAMP_C_2"), chemical
    )

    expect_equal(
        unname(result[c("RAMP_C_1", "RAMP_G_1", "RAMP_C_2")]),
        c("Metabolite 1", "GENE1", "chebi:2")
    )
})

test_that("matrix extraction aligns requested cells without transposing", {
    matrix <- Matrix::Matrix(
        matrix(1:12, nrow = 3, dimnames = list(
            c("geneA", "geneB", "geneC"), c("cell1", "cell2", "cell3", "cell4")
        )),
        sparse = TRUE
    )
    result <- SpaMTP:::.pn_matrix_expression(
        matrix, c("GENEB", "missing"), c("cell4", "cell2")
    )

    expect_equal(result[[1]], c(11, 5))
    expect_null(result[[2]])
})

test_that("pathway network resolves KEGG IDs across prefixes and separates colliding names", {
    topology <- function(id, title, src, dest) {
        list(
            id = id,
            title = title,
            protEdges = data.frame(
                src = src, dest = dest, directed = 1L, reaction_type = 1L,
                stringsAsFactors = FALSE
            )
        )
    }
    sources <- list(
        kegg = list(
            "Glycolysis" = topology("map00010", "Glycolysis", "RAMP_G_1", "RAMP_G_2"),
            "Tryptophan metabolism" = topology("map00380", "Tryptophan metabolism", "RAMP_G_1", "RAMP_G_2")
        ),
        wiki = list(
            "Tryptophan metabolism" = topology("WP465", "Tryptophan metabolism", "RAMP_G_2", "RAMP_G_3")
        )
    )
    catalog <- SpaMTP:::.pn_topology_catalog(sources, useCache = FALSE)

    expect_identical(SpaMTP:::.pn_normalise_source_id("hsa:00010", "KEGG"), "kegg:00010")
    expect_identical(SpaMTP:::.pn_normalise_source_id("mmu:00010", "kegg"), "kegg:00010")
    expect_identical(SpaMTP:::.pn_normalise_source_id("hsa00010", "kegg"), "kegg:00010")
    expect_identical(SpaMTP:::.pn_normalise_source_id("map00010", "kegg"), "kegg:00010")
    expect_identical(SpaMTP:::.pn_normalise_source_id("eco00010"), "kegg:00010")
    expect_identical(SpaMTP:::.pn_normalise_source_id("eco:00010", "kegg"), "kegg:00010")
    # R2-7: 5-digit SMPDB IDs must normalise to hmdb, NEVER kegg
    expect_identical(SpaMTP:::.pn_normalise_source_id("SMP00010"), "hmdb:smp00010")
    expect_identical(SpaMTP:::.pn_normalise_source_id("SMP00010", "SMPDB"), "hmdb:smp00010")
    expect_identical(SpaMTP:::.pn_normalise_source_id("smpdb:SMP00010"), "hmdb:smp00010")
    expect_false(identical(SpaMTP:::.pn_normalise_source_id("chebi:00010"), "kegg:00010"))
    expect_false(identical(SpaMTP:::.pn_normalise_source_id("xyz0010"), "kegg:00010"))

    # (a) hsa:00010 resolves map00010 by normalised ID even with a different display name
    kegg_rows <- data.frame(
        pathwayRampId = "RAMP_P_GLY",
        pathwayName = "Glycolysis / Gluconeogenesis (renamed)",
        sourceId = "hsa:00010",
        type = "kegg",
        Cluster_id = "C1",
        NES = 2.0,
        leadingEdge = I(list("RAMP_G_1")),
        stringsAsFactors = FALSE
    )
    res_kegg <- SpaMTP:::.pn_resolve_topologies(kegg_rows, catalog, sources)
    expect_true(res_kegg$found)
    expect_identical(names(res_kegg$topologies), "RAMP_P_GLY")
    expect_identical(res_kegg$topologies[["RAMP_P_GLY"]]$id, "map00010")

    # (b) Same display name across KEGG and WikiPathways must NOT merge
    colliding_rows <- data.frame(
        pathwayRampId = c("RAMP_P_KEGG_TRP", "RAMP_P_WIKI_TRP"),
        pathwayName = c("Tryptophan metabolism", "Tryptophan metabolism"),
        sourceId = c("hsa:00380", "WP465"),
        type = c("kegg", "WikiPathways"),
        Cluster_id = c("C1", "C1"),
        NES = c(1.8, 1.5),
        leadingEdge = I(list("RAMP_G_1", "RAMP_G_3")),
        stringsAsFactors = FALSE
    )
    selected <- SpaMTP:::.pn_select_pathway_rows(colliding_rows, topNPathways = 1L)
    expect_identical(selected$pathwayRampId, "RAMP_P_KEGG_TRP")

    selected_both <- SpaMTP:::.pn_select_pathway_rows(colliding_rows, topNPathways = 2L)
    expect_equal(nrow(selected_both), 2L)

    res_both <- SpaMTP:::.pn_resolve_topologies(selected_both, catalog, sources)
    expect_true(all(res_both$found))
    expect_identical(names(res_both$topologies), c("RAMP_P_KEGG_TRP", "RAMP_P_WIKI_TRP"))
    expect_identical(res_both$topologies[["RAMP_P_KEGG_TRP"]]$id, "map00380")
    expect_identical(res_both$topologies[["RAMP_P_WIKI_TRP"]]$id, "WP465")
    expect_equal(length(unique(unname(res_both$labels))), 2L)

    # Ambiguous name within a source is never guessed when ID doesn't match
    ambig_sources <- list(
        wiki = list(
            topology("WP10", "Shared name", "RAMP_G_1", "RAMP_G_2"),
            topology("WP11", "Shared name", "RAMP_G_2", "RAMP_G_3")
        )
    )
    ambig_catalog <- SpaMTP:::.pn_topology_catalog(ambig_sources, useCache = FALSE)
    ambig_row <- data.frame(
        pathwayRampId = "RAMP_P_X",
        pathwayName = "Shared name",
        sourceId = "WP999",
        type = "wiki",
        stringsAsFactors = FALSE
    )
    res_ambig <- SpaMTP:::.pn_resolve_topologies(ambig_row, ambig_catalog, ambig_sources)
    expect_false(res_ambig$found)

    # R2-7: Sources without a topology collection (e.g. pfocr, lipidmaps) never
    # fall back to matching display names in KEGG/WikiPathways
    pfocr_row <- data.frame(
        pathwayRampId = "RAMP_P_PFOCR_GLY",
        pathwayName = "Glycolysis",
        sourceId = "PMC12345__F1",
        type = "pfocr",
        stringsAsFactors = FALSE
    )
    res_pfocr <- SpaMTP:::.pn_resolve_topologies(pfocr_row, catalog, sources)
    expect_false(res_pfocr$found)
    expect_null(res_pfocr$topologies[[1L]])

    # R2-7: Ambiguous display name in selectedPathways warns and recommends IDs
    expect_warning(
        sel_warn <- SpaMTP:::.pn_select_pathway_rows(
            colliding_rows,
            selectedPathways = "Tryptophan metabolism"
        ),
        "multiple distinct pathways"
    )
    expect_equal(nrow(sel_warn), 2L)
    expect_no_warning(
        sel_exact <- SpaMTP:::.pn_select_pathway_rows(
            colliding_rows,
            selectedPathways = "WP465"
        )
    )
    expect_identical(sel_exact$pathwayRampId, "RAMP_P_WIKI_TRP")
})

test_that("pathwayNetworkPlots generates non-colliding filenames and honors file", {
    data(spamtp_example)
    spe <- spamtp_example$experiment
    db <- spamtp_example$database
    db$ramp_db_metadata <- list(ramp_version = "example")
    db$pathway$sourceId <- paste0("WP", seq_len(nrow(db$pathway)))
    db$pathway$type <- "WikiPathways"
    db$ramp_wikipathway <- list(list(
        id = "WP1", title = db$pathway$pathwayName[[1L]],
        protEdges = data.frame(
            src = "RAMP_G_1", dest = "RAMP_G_2",
            directed = 1L, reaction_type = 1L
        )
    ))
    regional <- data.frame(
        pathwayRampId = db$pathway$pathwayRampId[[1L]],
        pathwayName = db$pathway$pathwayName[[1L]],
        sourceId = "WP1", type = "WikiPathways", Cluster_id = "left",
        NES = 1.5, padj = 0.03,
        leadingEdge = I(list(c("RAMP_G_1", "RAMP_G_2"))),
        stringsAsFactors = FALSE
    )
    de <- data.frame(
        feature = c("GENE1", "GENE2"), group = "left",
        avg_log2FC = c(1, 0.5), p_val_adj = c(0.01, 0.02)
    )
    out_dir <- withr::local_tempdir()
    p1 <- pathwayNetworkPlots(spe, "region", regional, list(genes = de),
        analyteTypes = "genes", database = db, path = out_dir, verbose = FALSE
    )
    p2 <- pathwayNetworkPlots(spe, "region", regional, list(genes = de),
        analyteTypes = "genes", database = db, path = out_dir, verbose = FALSE
    )
    expect_true(file.exists(p1))
    expect_true(file.exists(p2))
    expect_false(identical(as.character(p1), as.character(p2)))

    custom <- pathwayNetworkPlots(spe, "region", regional, list(genes = de),
        analyteTypes = "genes", database = db, path = out_dir,
        file = "custom_view.html", verbose = FALSE
    )
    expect_identical(as.character(custom), file.path(out_dir, "custom_view.html"))
    expect_true(file.exists(custom))

    # R2-28: overwrite = FALSE protects existing files unless overwrite = TRUE
    expect_error(
        pathwayNetworkPlots(spe, "region", regional, list(genes = de),
            analyteTypes = "genes", database = db, path = out_dir,
            file = "custom_view.html", verbose = FALSE
        ),
        "already exists"
    )
    expect_no_error(
        pathwayNetworkPlots(spe, "region", regional, list(genes = de),
            analyteTypes = "genes", database = db, path = out_dir,
            file = "custom_view.html", overwrite = TRUE, verbose = FALSE
        )
    )

    # R2-28: file = "./rel.html" writes relative to working dir, NOT inside `path`
    rel_wd <- withr::local_tempdir()
    other_path <- withr::local_tempdir()
    withr::with_dir(rel_wd, {
        rel_out <- pathwayNetworkPlots(spe, "region", regional, list(genes = de),
            analyteTypes = "genes", database = db, path = other_path,
            file = "./rel_view.html", verbose = FALSE
        )
        expect_identical(as.character(rel_out), "./rel_view.html")
        expect_true(file.exists(file.path(rel_wd, "rel_view.html")))
        expect_false(file.exists(file.path(other_path, "rel_view.html")))
    })
})
