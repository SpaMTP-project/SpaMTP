#' Fisher Exact Tests for Pathway Enrichment
#'
#' Runs one- or two-sided Fisher's exact over-representation tests for RaMP
#' gene and/or metabolite pathways using deduplicated canonical analyte
#' identities.
#'
#' @param analytes Foreground analytes as a named list with elements `genes`,
#'   `metabolites`, `mzs`, and/or `features` (when `object` is supplied), or a
#'   `SummarizedExperiment` / `SpatialExperiment` accompanied by `features`.
#'   Identifiers are matched case-insensitively to source IDs (e.g.
#'   `gene_symbol:TP53`, `hmdb:HMDB0000122`), known RaMP IDs, then common names
#'   for otherwise unmatched queries. Duplicate mappings to the same RaMP ID
#'   count once. m/z values may be numeric or numeric strings, optionally
#'   prefixed with `mz-` or `mz_`.
#' @param maxPathSize Maximum pathway size within the analysis universe
#'   (inclusive; default 500).
#' @param minPathSize Minimum pathway size within the analysis universe
#'   (inclusive; positive integer, default 5).
#' @param alternative Fisher test alternative: `"greater"`, `"less"` or
#'   `"two.sided"`.
#' @param pathwayAllInfo Include names, input IDs and m/z adduct information
#'   for foreground members of each pathway. Does not change the tests.
#' @param pvalCutoff Optional BH-adjusted p-value (FDR) cutoff in `[0, 1]`.
#'   Applied only after correcting over all eligible pathways.
#' @param verbose Whether to print progress messages. Mapping warnings are
#'   always emitted, including when `verbose = FALSE`.
#' @param database Optional named resource list from [loadSpaMTPDatabase()].
#'   Identifier analysis requires `source_df`, `analyte`, `analytehaspathway`
#'   and `pathway`; de novo m/z annotation additionally uses `chem_props` unless
#'   stored annotations are reused from `object` or `db`/`index` is supplied
#'   through `...`.
#' @param databaseVersion SpaMTPdb/RaMP version used for pathway lookup.
#' @param databaseSource Database source; see [loadSpaMTPDatabase()].
#' @param databaseLocalDir Optional staged SpaMTPdb resource directory.
#' @param universe Measured background in the same named-list format as
#'   `analytes`. Supply all analytes eligible for foreground selection, not
#'   just significant hits. When `object` is supplied for an m/z or feature
#'   query and `universe` is `NULL`, all measured m/z features of `object` are
#'   used automatically as the measured background. Otherwise, a non-empty
#'   `universe$mzs` is required whenever `analytes` contains `mzs`, because m/z
#'   over-representation must be tested against the measured m/z panel rather
#'   than the full RaMP database. All mapped foreground IDs/units must belong to
#'   the mapped universe, otherwise an error is raised. Mapped background IDs
#'   without any pathway membership still contribute to the universe size. For
#'   gene or explicit metabolite-ID inputs without `object`, `NULL` uses all
#'   pathway-linked IDs of the specified modalities in the database, before
#'   pathway-size filtering; mapped foreground IDs without pathway membership
#'   are then excluded with a warning.
#' @param ambiguity Policy for m/z peaks matching multiple candidate RaMP
#'   compounds: `"exclude"` (default) drops any m/z peak mapping to more than
#'   one distinct `RAMP_C_*` compound before testing (emitting a warning when
#'   more than half of mapped peaks are excluded) and collapses multiple
#'   adducts (or combined `mzs` + `metabolites` inputs) of the same compound to
#'   one canonical `RAMP_C_*` draw (consistent with [createPathwayAssay()]'s
#'   default); `"empirical"` partitions mapped m/z peaks into disjoint
#'   mummichog-style empirical neutral-mass groups (grouping co-occurring
#'   monomeric adducts and `+1.003355 / |z|` `13C` isotope peaks without
#'   transitive isomer chaining) and runs an exact hypergeometric test across
#'   those empirical groups; `"permutation"` resamples foreground empirical
#'   groups `nPermutations` times across the mapped background groups to compute
#'   Monte Carlo p-values `(exceed + 1) / (nPermutations + 1)`; `"expand"`
#'   retains legacy candidate-compound expansion (counting every distinct
#'   candidate `RAMP_C_*` ID, which inflates pathway counts when peaks have
#'   multiple isomers). All MS1 m/z modes remain approximate under unresolvable
#'   structural-isomer ambiguity. Ignored when `analytes` has no `mzs`.
#' @param minScore Minimum annotation score applied before pathway mapping for
#'   `mzs` inputs (default `0.05`).
#' @param nPermutations Positive integer number of random foreground-group
#'   permutations used when `ambiguity = "permutation"` (default `999L`;
#'   minimum attainable Monte Carlo p-value is `1 / (nPermutations + 1)`). To
#'   allow Benjamini-Hochberg `fdr <= alpha` across `M` tested pathways, choose
#'   `nPermutations >= ceiling(M / alpha) - 1` (or use exact
#'   `ambiguity = "empirical"`).
#' @param seed Random seed for group permutations when
#'   `ambiguity = "permutation"` (default `1L`; caller RNG state is restored).
#' @param geneMapping `"auto"` uses HGNC identity harmonization for human
#'   (`"Homo sapiens"`) official SpaMTPdb resources and custom bundles with
#'   `gene_reference` or `geneIndex`, and falls back to `"ramp"` for non-human
#'   organisms or metabolite-only queries. `"hgnc"` requires human HGNC
#'   harmonization; `"ramp"` explicitly retains RaMP-only mapping.
#' @param geneIndex Optional index built from the same source table by
#'   [buildGeneMappingIndex()]. Multiple RaMP records of a resolved HGNC gene
#'   have their pathway memberships united and count once. Conflicting RaMP
#'   records and ambiguous symbols are excluded and recorded in the audit.
#' @inheritParams buildGeneMappingIndex
#' @param pathwayIndex A reusable index from buildPathwayIndex(). When
#'   supplied,
#'   its gene identities and memberships must match any explicit database or
#'   gene_index. Fingerprints prevent incompatible reuse.
#' @param object Optional `SummarizedExperiment` or `SpatialExperiment` (already
#'   annotated with [annotateSM()]). When supplied without extra `annotateTable`
#'   overrides in `...`, stored [annotationCandidates()] (with their MALDI
#'   matrix rules, ppm tolerance, and MS1 spectrum scoring) are reused directly,
#'   all measured features of `object` provide the default `universe$mzs`, and
#'   `organism` is inferred from `metadata(object)` when not explicitly set.
#' @param features Foreground feature IDs or numeric m/z values in `object`
#'   when `analytes` itself is passed as a `SummarizedExperiment` or
#'   `SpatialExperiment`.
#' @param altExp Optional alternative experiment name in `object` supplying m/z
#'   features and annotations (default `NULL` for the primary experiment).
#' @param pathwaySources Optional character vector restricting tested pathway
#'   databases (case-insensitive: `"kegg"`, `"reactome"`, `"wikipathways"` /
#'   `"wiki"`, `"hmdb"` / `"smpdb"`, `"pfocr"`, or `"all"`). When `NULL`
#'   (default), non-human `organism` values automatically restrict RaMP to
#'   curated multi-species sources (`kegg`, `reactome`, `wikipathways`),
#'   excluding human-centric `hmdb`/SMPDB disease/drug and `pfocr` sets unless
#'   `pathwaySources = "all"` is requested explicitly.
#' @param ... Arguments passed to the indexed `annotateTable()` pipeline for
#'   de novo m/z annotation, such as `ppm`, `adducts`, `db` or `index`.
#'
#' @details
#' **Statistic and null hypothesis:** With universe size `U`, foreground size
#' `K`, pathway size `M`, and overlap `a`, the 2x2 contingency table is
#' `matrix(c(a, M - a, K - a, U - K - M + a), nrow = 2)` under the
#' hypergeometric null hypothesis that foreground membership is independent of
#' pathway membership given fixed margins `U`, `K`, and `M`
#' (`alternative = "greater"` tests over-representation). Under
#' `ambiguity = "empirical"` and `ambiguity = "permutation"`, mapped m/z peaks
#' are first partitioned into disjoint empirical neutral-mass groups (co-eluting
#' monomeric adducts and `13C` isotopes sharing an anchor neutral mass), setting
#' binary pathway-by-group incidence to `1` when at least one retained candidate
#' compound of the group belongs to the pathway; `"empirical"` evaluates exact
#' hypergeometric p-values on those groups, whereas `"permutation"` resamples
#' `K` groups `nPermutations` times without replacement from the `U` mapped
#' background groups to compute `(exceed + 1) / (nPermutations + 1)`. Pathway
#' size limits `minPathSize` and `maxPathSize` apply to tested universe units
#' (and require at least `minPathSize` distinct measured RaMP compounds in
#' empirical/permutation modes). All pathways passing the size limits are
#' tested, including zero-overlap pathways.
#'
#' **Multiple testing:** Benjamini-Hochberg adjustment (`fdr`) is applied across
#' the complete family of size-eligible pathways before any output `pvalCutoff`
#' filtering. Missing display metadata does not remove a test.
#'
#' **Assumptions and caveats:** Over-representation tests assume independent
#' draws from the analysis universe; correlated expression, co-regulated genes,
#' ungrouped in-source fragments, or shared structural isomers can violate
#' independence and remain approximate for MS1 accurate-mass data. Unmapped
#' input values are excluded with warnings and recorded in the `enrichment`
#' attribute. An empty mapped universe is an error. An empty foreground gives
#' p-values of 1 for all eligible pathways. If no pathways pass the size limits,
#' a zero-row data frame is returned.
#'
#' By default (`ambiguity = "exclude"`), multi-compound m/z peaks are dropped
#' (warning if `> 50%` of mapped peaks are excluded) and unambiguous adducts
#' collapse to canonical `RAMP_C_*` compounds; `ambiguity = "empirical"` and
#' `ambiguity = "permutation"` retain ambiguous peaks as empirical adduct/isotope
#' groups (approximate under isomer ambiguity); and `ambiguity = "expand"`
#' retains legacy candidate-compound counting (which inflates counts on
#' isomer-rich panels). Retained and excluded mapped peak counts are reported in
#' `mz_peaks_retained` and `mz_peaks_excluded` (`NA` when `mzs` are not
#' supplied). Ambiguous mass matches are not confirmed compound identifications.
#'
#' @return A data frame sorted by `p_val`, retaining the columns `pathway_name`,
#'   `pathway_id`, `type`, `pathwayCategory`, `p_val`, `fdr`, `ratio`,
#'   `analytes_in_pathways` (overlap) and `total_in_pathways` (size within the
#'   universe). Also includes `pathwayRampId`, `foreground_analytes_number`,
#'   `background_analytes_number`, `mz_peaks_retained`, and `mz_peaks_excluded`.
#'   `pathwayAllInfo = TRUE` adds member
#'   information. The `enrichment` attribute records mapped foreground and
#'   universe IDs, unmapped inputs, excluded foreground IDs, m/z retention
#'   counts, universe source, alternative, size limits and the number of tests
#'   before output filtering.
#'   Its `geneMapping` entry contains per-input mapping status, gene groups,
#'   excluded conflicting RaMP records and versioned reference provenance.
#' @export
#' @examples
#' data(spamtp_example)
#' db <- spamtp_example$database
#' fishersPathwayAnalysis(list(genes = c("GENE1", "GENE2")),
#'     universe = list(genes = paste0("GENE", 1:8)), database = db,
#'     minPathSize = 2, verbose = FALSE
#' )
fishersPathwayAnalysis <- function(
    analytes,
    maxPathSize = 500,
    minPathSize = 5,
    alternative = "greater",
    pathwayAllInfo = FALSE,
    pvalCutoff = NULL,
    verbose = TRUE,
    database = NULL,
    databaseVersion = "latest",
    databaseSource = c("auto", "spamtpdb"),
    databaseLocalDir = NULL,
    universe = NULL,
    ambiguity = c("exclude", "empirical", "permutation", "expand"),
    minScore = 0.05,
    nPermutations = 999L,
    seed = 1L,
    geneMapping = c("auto", "hgnc", "ramp"),
    geneReference = NULL,
    geneIndex = NULL,
    geneReferenceVersion = "latest",
    geneReferenceLocalDir = NULL,
    organism = "Homo sapiens",
    pathwayIndex = NULL,
    object = NULL,
    features = NULL,
    altExp = NULL,
    pathwaySources = NULL,
    ...
) {
    .checkDots(
        ...,
        allowed = setdiff(
            names(formals(annotateTable)),
            c(
                "mzDf", "verbose", "minScore", "databaseVersion",
                "databaseSource", "databaseLocalDir"
            )
        ),
        fn = "fishersPathwayAnalysis",
        formalNames = names(formals(fishersPathwayAnalysis))
    )
    for (flag in c("verbose", "pathwayAllInfo")) {
        value <- get(flag)
        if (!is.logical(value) || length(value) != 1L || is.na(value)) {
            stop(flag, " must be TRUE or FALSE.", call. = FALSE)
        }
    }
    if (is.character(ambiguity) && length(ambiguity) == 1L &&
        identical(ambiguity, "feature")) {
        warning(
            "ambiguity = 'feature' is deprecated and now maps to ",
            "ambiguity = 'exclude'; see ambiguity = 'empirical' or ",
            "ambiguity = 'permutation' for empirical neutral-mass group ",
            "enrichment across ambiguous m/z peaks.",
            call. = FALSE
        )
        ambiguity <- "exclude"
    }
    if (is.character(ambiguity) && length(ambiguity) == 1L &&
        identical(ambiguity, "component")) {
        stop(
            "ambiguity = 'component' has been removed because shared candidate ",
            "isomers chain m/z peaks into one giant connected component; use ",
            "ambiguity = 'exclude', ambiguity = 'empirical', or ",
            "ambiguity = 'permutation'.",
            call. = FALSE
        )
    }
    ambiguity <- match.arg(ambiguity, c("exclude", "empirical", "permutation", "expand"))
    .validateFeatureCount(nPermutations, "nPermutations")
    if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
        abs(seed) > .Machine$integer.max) {
        stop("seed must be one finite number.", call. = FALSE)
    }
    if (!is.numeric(minScore) || length(minScore) != 1L ||
        !is.finite(minScore) || minScore < 0) {
        stop("minScore must be one non-negative finite number.", call. = FALSE)
    }
    exp_for_org <- if (methods::is(analytes, "SummarizedExperiment")) analytes else object
    if ((missing(organism) || is.null(organism)) && !is.null(exp_for_org) &&
        is.null(pathwayIndex)) {
        det_org <- .inferExperimentOrganism(exp_for_org, altExp)
        if (!is.null(det_org)) {
            organism <- det_org
            if (!identical(organism, "Homo sapiens")) {
                verbose_message(
                    paste0("Using organism '", organism, "' from object metadata."),
                    verbose
                )
            }
        }
    }
    if (is.null(organism)) organism <- "Homo sapiens"

    resolved_exp <- .fisher_resolve_experiment_inputs(
        analytes = analytes,
        universe = universe,
        object = object,
        features = features,
        altExp = altExp,
        verbose = verbose
    )
    analytes <- .fisher_validate_input(resolved_exp$analytes, "analytes")
    universe <- resolved_exp$universe
    if ("mzs" %in% names(analytes)) {
        if (is.null(universe) || !is.list(universe) || is.data.frame(universe) ||
            is.null(universe$mzs) || !length(universe$mzs)) {
            stop(
                "m/z over-representation analysis requires the measured m/z panel ",
                "in universe = list(mzs = ...) (or an annotated `object`) rather ",
                "than the full RaMP database.",
                call. = FALSE
            )
        }
    }
    if (!is.null(universe)) {
        universe <- .fisher_validate_input(universe, "universe")
        if (!setequal(
            .fisher_modalities(analytes),
            .fisher_modalities(universe)
        )) {
            stop(
                "analytes and universe must specify the same biological modalities (genes and/or compounds).",
                call. = FALSE
            )
        }
    }
    alternative <- match.arg(alternative, c("greater", "less", "two.sided"))
    valid_size <- function(x) {
        is.numeric(x) && length(x) == 1L && is.finite(x) && x >= 1 && x == floor(x)
    }
    if (!valid_size(minPathSize) || !valid_size(maxPathSize) ||
        minPathSize > maxPathSize) {
        stop(
            "Pathway size limits must be positive finite integers with minPathSize <= maxPathSize.",
            call. = FALSE
        )
    }
    if (!is.null(pvalCutoff) && (!is.numeric(pvalCutoff) ||
        length(pvalCutoff) != 1L || !is.finite(pvalCutoff) ||
        pvalCutoff < 0 || pvalCutoff > 1)) {
        stop(
            "pvalCutoff must be NULL or one finite number in [0, 1].",
            call. = FALSE
        )
    }
    args <- list(...)
    will_reuse_annotations <- isTRUE(resolved_exp$reuse_annotations) && !length(args)
    needed <- c("source_df", "analyte", "analytehaspathway", "pathway")
    if (length(c(analytes$mzs, universe$mzs)) && !will_reuse_annotations &&
        is.null(args$db) && is.null(args$index)) {
        needed <- c(needed, "chem_props")
    }
    database <- .pathway_database(database, pathwayIndex)
    resources <- .spamtp_db_bundle(
        needed,
        database = database, version = databaseVersion,
        source = match.arg(databaseSource), localDir = databaseLocalDir
    )
    required <- list(
        source_df = c("sourceId", "rampId"), analyte = "rampId",
        analytehaspathway = c("rampId", "pathwayRampId"),
        pathway = "pathwayRampId"
    )
    for (resource in names(required)) {
        if (!all(required[[resource]] %in% names(resources[[resource]]))) {
            stop(
                resource, " is missing required column(s): ",
                paste(
                    setdiff(required[[resource]], names(resources[[resource]])),
                    collapse = ", "
                ),
                call. = FALSE
            )
        }
    }
    geneMapping <- match.arg(geneMapping)
    has_gene_inputs <- "genes" %in% c(names(analytes), names(universe))
    effective_gene_mapping <- if (has_gene_inputs || !is.null(pathwayIndex) ||
        identical(geneMapping, "hgnc")) {
        geneMapping
    } else {
        "ramp"
    }
    gene_view <- .pathway_context(
        resources, database,
        effective_gene_mapping,
        geneReference, geneIndex, geneReferenceVersion, geneReferenceLocalDir,
        organism, pathwayIndex
    )
    filtered_src <- .fisher_filter_pathway_sources(
        pathwayIndex = gene_view$pathway_index,
        resources = gene_view$resources,
        pathwaySources = pathwaySources,
        organism = organism,
        verbose = verbose
    )
    gene_view$pathway_index <- filtered_src$pathway_index
    resources <- filtered_src$resources

    mapping <- .fisher_map_inputs(
        analytes,
        universe,
        resources,
        args,
        verbose,
        gene_view$index,
        ambiguity = ambiguity,
        minScore = minScore,
        annExp = resolved_exp$ann_exp,
        expMzs = resolved_exp$exp_mzs,
        reuseAnnotations = resolved_exp$reuse_annotations,
        needNames = pathwayAllInfo
    )
    has_mz_input <- length(c(analytes$mzs, universe$mzs)) > 0L
    if (length(mapping$outside_mz_keys)) {
        stop(
            "Mapped foreground IDs are outside universe: ",
            paste(mapping$outside_mz_keys, collapse = ", "),
            ". Supply the complete measured background.",
            call. = FALSE
        )
    }
    if (has_mz_input && identical(ambiguity, "exclude") &&
        mapping$mz_counts$universe_mapped > 0L &&
        mapping$mz_counts$universe_excluded > 0.5 * mapping$mz_counts$universe_mapped) {
        pct_excl <- round(
            100 * mapping$mz_counts$universe_excluded / mapping$mz_counts$universe_mapped,
            1
        )
        warning(
            "ambiguity = 'exclude' dropped ",
            mapping$mz_counts$universe_excluded, " of ",
            mapping$mz_counts$universe_mapped, " mapped m/z peak(s) (",
            pct_excl, "%; retaining ",
            mapping$mz_counts$universe_retained, " background and ",
            mapping$mz_counts$foreground_retained, " foreground peak(s)) ",
            "due to multi-compound mass ambiguity. To retain coverage by ",
            "grouping co-occurring adduct and 13C isotope peaks into ",
            "empirical neutral-mass units, see ambiguity = 'empirical' or ",
            "ambiguity = 'permutation' (approximate under MS1 isomer ambiguity).",
            call. = FALSE
        )
    }
    use_group_mode <- has_mz_input && ambiguity %in% c("empirical", "permutation")
    use_permutation_mode <- has_mz_input && identical(ambiguity, "permutation")
    if (use_group_mode) {
        grp_res <- .fisher_group_enrichment(
            gene_view$pathway_index,
            mapping$mapped$universe,
            mapping$mapped$Analyte,
            types = .fisher_modalities(analytes),
            minSize = minPathSize,
            maxSize = maxPathSize,
            alternative = alternative,
            mode = ambiguity,
            nPermutations = nPermutations,
            seed = seed
        )
        coverage <- grp_res$coverage
        sets <- grp_res$sets
        M <- grp_res$M
        K <- grp_res$K
        U <- grp_res$U
        a <- grp_res$a
        p <- grp_res$p
        universe_ids <- grp_res$universe_ids
        foreground_ids <- grp_res$foreground_ids
        outside <- grp_res$outside
        if (use_permutation_mode) {
            verbose_message(paste0(
                "Testing ", length(sets),
                " pathways by empirical-group permutation (",
                nPermutations, " permutations); foreground = ", K,
                ", universe = ", U, "."
            ), verbose)
        } else {
            verbose_message(paste0(
                "Testing ", length(sets),
                " pathways on empirical adduct/isotope groups; foreground = ", K,
                ", universe = ", U, "."
            ), verbose)
        }
    } else {
        foreground_ids <- unique(mapping$mapped$Analyte$rampId)
        links <- as.data.frame(resources$analytehaspathway)
        links <- unique(links[, c("rampId", "pathwayRampId"), drop = FALSE])
        pattern <- paste0(
            "^RAMP_(",
            paste(.fisher_modalities(analytes), collapse = "|"),
            ")_"
        )
        links <- links[!is.na(links$rampId) & grepl(pattern, links$rampId) &
            !is.na(links$pathwayRampId) & nzchar(links$pathwayRampId), , drop = FALSE]
        universe_ids <- if (is.null(universe)) {
            unique(links$rampId)
        } else {
            unique(mapping$mapped$universe$rampId)
        }
        if (!length(universe_ids)) stop("The mapped universe is empty.", call. = FALSE)
        outside <- setdiff(foreground_ids, universe_ids)
        if (length(outside)) {
            if (!is.null(universe)) {
                stop(
                    "Mapped foreground IDs are outside universe: ",
                    paste(outside, collapse = ", "),
                    ". Supply the complete measured background.",
                    call. = FALSE
                )
            }
            warning(
                length(outside),
                " mapped foreground ID(s) without pathway membership excluded from the default universe.",
                call. = FALSE
            )
            foreground_ids <- intersect(foreground_ids, universe_ids)
        }
        coverage <- .pathway_coverage(gene_view$pathway_index, universe_ids,
            foregroundIds = foreground_ids, types = .fisher_modalities(analytes),
            minSize = minPathSize, maxSize = maxPathSize
        )
        sets <- .pathway_sets_from_coverage(coverage)
        M <- lengths(sets)
        K <- length(foreground_ids)
        U <- length(universe_ids)
        a <- vapply(sets, function(ids) sum(ids %in% foreground_ids), integer(1))
        verbose_message(paste0(
            "Testing ", length(sets), " pathways; foreground = ", K,
            ", universe = ", U, "."
        ), verbose)
        p <- .fisher_exact_pvalues(a, M, K, U, alternative)
    }
    metadata <- as.data.frame(resources$pathway)
    matched <- match(names(sets), metadata$pathwayRampId)
    field <- function(column, fallback = NA_character_) {
        value <- if (column %in% names(metadata)) {
            as.character(metadata[[column]][matched])
        } else {
            rep(NA_character_, length(sets))
        }
        missing <- is.na(value) | !nzchar(value)
        value[missing] <- rep_len(fallback, length(sets))[missing]
        value
    }
    mz_ret_col <- if (has_mz_input) {
        rep(as.integer(mapping$mz_counts$universe_retained), length(sets))
    } else {
        rep(NA_integer_, length(sets))
    }
    mz_excl_col <- if (has_mz_input) {
        rep(as.integer(mapping$mz_counts$universe_excluded), length(sets))
    } else {
        rep(NA_integer_, length(sets))
    }
    result <- data.frame(
        pathway_name = field("pathwayName", names(sets)),
        pathway_id = field("sourceId", names(sets)),
        type = field("type"), pathwayCategory = field("pathwayCategory"),
        p_val = p, fdr = stats::p.adjust(p, method = "BH"), ratio = unname(a / M),
        analytes_in_pathways = unname(a), total_in_pathways = unname(M),
        pathwayRampId = names(sets), foreground_analytes_number = rep(K, length(sets)),
        background_analytes_number = rep(U, length(sets)),
        mz_peaks_retained = mz_ret_col,
        mz_peaks_excluded = mz_excl_col,
        stringsAsFactors = FALSE
    )
    coverage_fields <- c(
        "database_size", "database_raw_size", "measured_size",
        "coverage_fraction", "used_size", "excluded_conflict_count"
    )
    result <- cbind(
        result,
        coverage[match(result$pathwayRampId, coverage$pathwayRampId), coverage_fields, drop = FALSE]
    )
    if (pathwayAllInfo) {
        pathway_members <- if (use_group_mode) {
            unclass(coverage$database_members[match(names(sets), coverage$pathwayRampId)])
        } else {
            NULL
        }
        result <- cbind(
            result,
            .fisher_pathway_details(
                sets,
                foreground_ids,
                mapping$mapped$Analyte,
                pathwayMembers = pathway_members
            )
        )
    }
    if (!is.null(pvalCutoff)) result <- result[result$fdr <= pvalCutoff, , drop = FALSE]
    result <- result[order(result$p_val, result$pathwayRampId), , drop = FALSE]
    rownames(result) <- NULL
    attr(result, "pathway_coverage") <- coverage
    attr(result, "pathway_index") <- gene_view$pathway_index$provenance
    attr(result, "enrichment") <- list(
        universe_source = if (is.null(universe)) "database_pathway_members" else "measured",
        universe_ids = universe_ids, foreground_ids = foreground_ids,
        unmapped = mapping$unmapped, excluded_foreground_ids = outside,
        ambiguity = ambiguity, min_score = minScore,
        n_permutations = if (use_permutation_mode) as.integer(nPermutations) else NA_integer_,
        seed = if (use_permutation_mode) as.integer(seed) else NA_integer_,
        mz_counts = mapping$mz_counts,
        ambiguous_mzs = mapping$ambiguous_mzs,
        excluded_ambiguous_mzs = mapping$excluded_ambiguous_mzs,
        organism = organism,
        pathway_sources = pathwaySources,
        reused_object_annotations = will_reuse_annotations,
        n_tested = length(sets), alternative = alternative,
        min_path_size = minPathSize, max_path_size = maxPathSize,
        gene_mapping = if (is.null(gene_view$index)) {
            list(mode = "ramp")
        } else {
            list(
                mode = "hgnc", provenance = gene_view$index$provenance, inputs = mapping$gene_audit,
                groups = gene_view$index$nodes[gene_view$index$nodes$canonical_ramp_id %in% universe_ids, ],
                conflicting_records = gene_view$index$nodes[gene_view$index$nodes$status == "conflicting_record", ]
            )
        }
    )
    result
}

.aggregate_regional_de_by_id <- function(
    df, idCol, method = c("max_abs", "mean")
) {
    method <- match.arg(method)
    if (!nrow(df)) return(df)
    keep <- !is.na(df[[idCol]]) & nzchar(as.character(df[[idCol]])) &
        is.finite(df$avg_log2FC)
    df <- df[keep, , drop = FALSE]
    if (!nrow(df)) return(df)
    ids <- sort(unique(as.character(df[[idCol]])))
    feat_col <- intersect(c("mz_name", "gene", "feature"), names(df))
    feat_order <- if (length(feat_col)) {
        as.character(df[[feat_col[1L]]])
    } else {
        as.character(seq_len(nrow(df)))
    }
    df <- df[order(
        as.character(df[[idCol]]),
        -abs(df$avg_log2FC),
        feat_order
    ), , drop = FALSE]
    grp <- split(
        seq_len(nrow(df)),
        factor(as.character(df[[idCol]]), levels = ids)
    )
    rep_idx <- vapply(grp, `[[`, integer(1), 1L)
    agg_fc <- vapply(grp, function(idx) {
        vals <- df$avg_log2FC[idx]
        if (length(vals) == 1L) return(vals)
        if (method == "mean") {
            return(mean(vals, na.rm = TRUE))
        }
        max_mag <- max(abs(vals))
        ties <- abs(abs(vals) - max_mag) <= 1e-12 * max(1, max_mag)
        mean(vals[ties])
    }, numeric(1))
    out <- df[rep_idx, , drop = FALSE]
    out$avg_log2FC <- unname(agg_fc)
    rownames(out) <- NULL
    out
}

.scale_regional_fc <- function(x) {
    if (!length(x)) return(numeric())
    if (length(x) == 1L) {
        return(if (x == 0) 0 else sign(x))
    }
    as.numeric(scale(x, center = 0))
}

.expand_pathway_annotation_ids <- function(db3) {
    if (!"Isomers_IDs" %in% names(db3)) {
        stop("The stored legacy db3 result must contain an Isomers_IDs column.")
    }
    db3 <- tidyr::separate_rows(
        as.data.frame(db3, stringsAsFactors = FALSE),
        dplyr::all_of("Isomers_IDs"),
        sep = "\\s*;\\s*"
    )
    db3$Isomers_IDs <- trimws(as.character(db3$Isomers_IDs))
    db3[
        !is.na(db3$Isomers_IDs) & nzchar(db3$Isomers_IDs), ,
        drop = FALSE
    ]
}


#' Regional Pathway Enrichment
#'
#' Computes regional competitive gene and/or metabolite set enrichment across
#' spatial compartments using `fgsea` on complete ranked feature statistics.
#'
#' @param object A Bioconductor experiment contains spatial
#'   metabolomics(SM)/transcriptomics(ST) data or both, if contains SM data, it
#'   should be annotated via SpaMTP::annotateSM function.
#' @param ident A character scalar specifying the region column in cell
#'   metadata.
#' @param deList A list consisting of differential expression data.frames for
#'   each input modality. Within each data.frame column names must include
#'   `'group'` (or `'cluster'`), `'feature'` (or `'gene'`), and `'avg_log2FC'`
#'   (or `'logFC'`). `'p_val_adj'` (or `'FDR'`) is optional unless
#'   `pvalCutoffMets < 1` or `pvalCutoffGenes < 1`.
#' @param analyteTypes Vector of character strings defining which analyte types
#'   to use. Options can be c("genes"), c("metabolites") or both (default =
#'   c("genes", "metabolites")).
#' @param smAltExp Primary (`NULL` or `"main"`) or alternative experiment
#'   containing metabolomics data (default = `NULL`).
#'   See [experimentAccess] for the experiment/matrix distinction.
#' @param stAltExp Paired transcriptome alternative experiment name (default =
#'   `"transcriptome"`).
#'   See [experimentAccess] for the experiment/matrix distinction.
#' @param smAssayName Expression assay name within the metabolomics experiment
#'   selected by `smAltExp` (default = `"logcounts"`).
#'   See [experimentAccess] for the experiment/matrix distinction.
#' @param stAssayName Expression assay name within the transcriptomics
#'   experiment selected by `stAltExp` (default = `"logcounts"`).
#'   See [experimentAccess] for the experiment/matrix distinction.
#' @param minPathSize The min number of metabolites in a specific pathway
#'   (default = 5).
#' @param maxPathSize The max number of metabolites in a specific pathway
#'   (default = 500).
#' @param pvalCutoffMets Adjusted p-value cutoff used when constructing
#'   metabolite ranks in the `deList` interface. Defaults to `1` so all
#'   annotated features enter the ranked list for GSEA; values below `1` emit
#'   a warning because pre-filtering distorts the fgsea null distribution.
#' @param pvalCutoffGenes Adjusted p-value cutoff used when constructing gene
#'   ranks in the `deList` interface. Defaults to `1` so all measured genes
#'   enter the ranked list for GSEA; values below `1` emit a warning because
#'   pre-filtering distorts the fgsea null distribution.
#' @param annotationScoreThreshold Minimum indexed annotation score used for
#'   pathway mapping. It can be changed without re-running `annotateSM()` when
#'   the object was annotated with `minScore = 0` (default = 0.05).
#' @param annotationSource Metabolite annotation provenance. The default,
#'   `"current"`, requires scored RaMP IDs from the indexed annotation
#'   pipeline. `"auto"` permits a warned fallback to a legacy stored `db_3`,
#'   while `"legacy"` explicitly requests that compatibility path.
#' @param verbose Boolean indicating whether to show informative messages. If
#'   FALSE these messages will be suppressed (default = TRUE).
#' @param database Optional named list of database resources, normally created
#'   by [loadSpaMTPDatabase()].
#' @param databaseVersion SpaMTPdb/RaMP version used for pathway lookup.
#' @param databaseSource Database source; see [loadSpaMTPDatabase()].
#' @param databaseLocalDir Optional staged SpaMTPdb resource directory.
#'
#' @return A data frame of regional pathway enrichment results, not a modified
#'   experiment. The complete-ranks interface adds the number of measured and
#'   leading-edge genes and metabolites per pathway (`measured_genes`,
#'   `measured_metabolites`, `leading_genes`, `leading_metabolites`) and
#'   attaches the ranks, pathway coverage, mapping and multiple-testing
#'   provenance as attributes.
#' @export
#'
#' @importFrom rlang %||%
#'
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' index <- buildPathwayIndex(spamtp_example$database)
#' ranks <- matrix(c(3, 2, 1, -1, -2, -3, 0.5, -0.5),
#'     dimnames = list(paste0("GENE", 1:8), "left")
#' )
#' enrichment <- findRegionalPathways(spe,
#'     ident = "region", ranks = list(genes = ranks),
#'     pathwayIndex = index, minPathSize = 2, maxPathSize = 6, verbose = FALSE
#' )
#' enrichment[, c("pathwayName", "NES", "padj")]
#' @inheritParams fishersPathwayAnalysis
#' @details
#' **Statistic and null hypothesis:** Evaluates signed enrichment scores (`ES`)
#' and normalized enrichment scores (`NES`) per region using
#' `fgsea::fgseaMultilevel()` (preferred `ranks` interface) or `fgsea::fgsea()`
#' (`deList` interface). In `ranks` mode, complete unfiltered feature-by-region
#' statistics are optionally RMS-scaled within each modality
#' (`v / sqrt(mean(v^2))`) before concatenation. In `deList` mode,
#' `avg_log2FC` is scaled around zero (`scale(avg_log2FC, center = 0)`) per
#' modality and region. Both interfaces test the competitive feature-permutation
#' null hypothesis that pathway members are distributed uniformly at random
#' along the supplied feature ranking.
#'
#' **Multiple testing:** Benjamini-Hochberg adjustment (`padj`) is applied over
#' all size-eligible pathways (`minPathSize` to `maxPathSize`) within each
#' region and configured modality combination (`tested_family` in `ranks` mode).
#'
#' **Assumptions and caveats:** Competitive GSEA requires the complete,
#' unfiltered feature ranking; pre-filtering `deList` with
#' `pvalCutoffMets < 1` or `pvalCutoffGenes < 1` distorts the permutation null
#' and triggers a warning. The competitive null assumes approximate independence
#' among pathway members, so strongly co-regulated genes or correlated adducts
#' of one metabolite can inflate `NES`. Because permutations resample features
#' conditional on the supplied regional statistics, P values do not test
#' biological-replicate reproducibility across specimens. In joint
#' gene-metabolite runs, pathways with many measured genes can still dominate
#' even after per-modality RMS scaling.
#'
#' Gene mapping uses the same identity index as [fishersPathwayAnalysis()].
#' Multiple RaMP records of a gene have their memberships united. If multiple
#' input features map to that gene with different differential statistics in
#' one cluster, resolve the duplicate features before differential analysis;
#' the function does not select an arbitrary statistic.
#' @param ranks Alternative to `deList`: a list named `genes` and/or
#'   `metabolites`, each either a feature-by-region matrix of complete,
#'   unfiltered ranks or a [findAllDEMs()] result (converted with
#'   [markerRanks()]). Metabolite rows must be explicit RaMP compound IDs. Map
#' expression with createPathwayAssay before calculating identity-level effects.
#' @param regions Optional subset of regions (rank columns) to test with the
#'   ranks interface; NULL tests all regions.
#' @param seed Random seed for fgsea's permutations. It is applied with
#'   [withr::local_seed()], so the caller's random number stream is unchanged.
#' @param rankScale RMS-scale each modality's rank vector before concatenating,
#' or none. Pathways can still be dominated by the more densely measured
#'   modality.
#' @param nPermSimple Preliminary permutations for the ranks interface.
#' @param metaboliteAmbiguity Policy for m/z features matching multiple
#'   candidate RaMP compounds in `deList`: `"exclude"` (default) drops
#'   multi-compound m/z features before ranking so ambiguous peaks do not copy
#'   identical statistics onto isomers; `"expand"` retains all candidate
#'   mappings with a warning.
#' @param duplicateMetabolites Deterministic rule for aggregating multiple
#'   unambiguous features (for example adducts) mapping to the same `ramp_id`
#'   within a region in `deList`: `"max_abs"` (default, selecting the largest
#'   magnitude `avg_log2FC` and averaging exact magnitude ties) or `"mean"`.
#' @param BPPARAM BiocParallel execution parameters. The default uses one
#'   worker and shows progress only when `verbose = TRUE`. An explicit
#'   parameter object controls its own workers and progress display.
findRegionalPathways <- function(
    object,
    ident,
    deList = NULL,
    analyteTypes = c("genes", "metabolites"),
    smAltExp = NULL,
    stAltExp = "transcriptome",
    smAssayName = "logcounts",
    stAssayName = "logcounts",
    minPathSize = 5,
    maxPathSize = 500,
    pvalCutoffMets = 1,
    pvalCutoffGenes = 1,
    annotationScoreThreshold = 0.05,
    annotationSource = c("current", "auto", "legacy"),
    verbose = TRUE,
    database = NULL,
    databaseVersion = "latest",
    databaseSource = c("auto", "spamtpdb"),
    databaseLocalDir = NULL,
    geneMapping = c("auto", "hgnc", "ramp"),
    geneReference = NULL, geneIndex = NULL,
    geneReferenceVersion = "latest",
    geneReferenceLocalDir = NULL,
    organism = "Homo sapiens", pathwayIndex = NULL,
    ranks = NULL, rankScale = c("rms", "none"), nPermSimple = 1000,
    regions = NULL, seed = 1234,
    metaboliteAmbiguity = c("exclude", "expand"),
    duplicateMetabolites = c("max_abs", "mean"),
    BPPARAM = BiocParallel::SerialParam(progressbar = verbose)
) {
    withr::local_seed(seed)
    metaboliteAmbiguity <- match.arg(metaboliteAmbiguity)
    duplicateMetabolites <- match.arg(duplicateMetabolites)
    geneMapping <- match.arg(geneMapping)
    if (!is.null(ranks)) {
        if (!is.null(deList)) stop("Supply ranks or deList, not both.", call. = FALSE)
        has_gene_ranks <- is.list(ranks) && ("genes" %in% names(ranks))
        if ((missing(organism) || is.null(organism)) && is.null(pathwayIndex) &&
            !missing(object) && !is.null(object)) {
            det_org <- .inferExperimentOrganism(
                object,
                if (has_gene_ranks) stAltExp else smAltExp
            )
            if (!is.null(det_org)) {
                organism <- det_org
                if (!identical(organism, "Homo sapiens")) {
                    verbose_message(
                        paste0("Using organism '", organism, "' from object metadata."),
                        verbose
                    )
                }
            }
        }
        if (is.null(organism)) organism <- "Homo sapiens"
        if (is.null(pathwayIndex)) {
            pathwayIndex <- buildPathwayIndex(
                database,
                geneMapping, geneReference, geneIndex, geneReferenceVersion,
                geneReferenceLocalDir, organism, databaseVersion,
                match.arg(databaseSource), databaseLocalDir,
                skipGenes = !has_gene_ranks
            )
        }
        ranks <- lapply(
            ranks,
            function(r) if (is.list(r) && !is.null(r$DEMs)) markerRanks(r) else r
        )
        return(.regionalPathwaysFromRanks(
            ranks, pathwayIndex, minPathSize,
            maxPathSize, match.arg(rankScale), nPermSimple, regions, BPPARAM
        ))
    }
    if ((missing(organism) || is.null(organism)) && is.null(pathwayIndex)) {
        det_org <- .inferExperimentOrganism(
            object,
            if ("genes" %in% analyteTypes) stAltExp else smAltExp
        )
        if (!is.null(det_org)) {
            organism <- det_org
            if (!identical(organism, "Homo sapiens")) {
                verbose_message(
                    paste0("Using organism '", organism, "' from object metadata."),
                    verbose
                )
            }
        }
    }
    if (is.null(organism)) organism <- "Homo sapiens"
    pvalCutoffMets <- pvalCutoffMets %||% 1
    pvalCutoffGenes <- pvalCutoffGenes %||% 1
    if (!is.numeric(pvalCutoffMets) || length(pvalCutoffMets) != 1L ||
        !is.finite(pvalCutoffMets) || pvalCutoffMets < 0 || pvalCutoffMets > 1) {
        stop("pvalCutoffMets must be a single finite number in [0, 1].", call. = FALSE)
    }
    if (!is.numeric(pvalCutoffGenes) || length(pvalCutoffGenes) != 1L ||
        !is.finite(pvalCutoffGenes) || pvalCutoffGenes < 0 || pvalCutoffGenes > 1) {
        stop("pvalCutoffGenes must be a single finite number in [0, 1].", call. = FALSE)
    }
    if (("metabolites" %in% analyteTypes && pvalCutoffMets < 1) ||
        ("genes" %in% analyteTypes && pvalCutoffGenes < 1)) {
        warning(
            "Pre-filtering features by adjusted p-value before GSEA distorts the ",
            "fgsea null distribution; use pvalCutoffMets = 1 and ",
            "pvalCutoffGenes = 1 (or the complete-ranks interface) for full ranked lists.",
            call. = FALSE
        )
    }
    database <- .pathway_database(database, pathwayIndex)
    annotationSource <- match.arg(annotationSource)
    database_resources <- .spamtp_db_bundle(
        c("chem_props", "source_df", "analytehaspathway", "pathway"),
        database = database,
        version = databaseVersion,
        source = match.arg(databaseSource),
        localDir = databaseLocalDir
    )
    eff_reg_gene_mapping <- if ("genes" %in% analyteTypes || !is.null(pathwayIndex) ||
        identical(geneMapping, "hgnc")) {
        geneMapping
    } else {
        "ramp"
    }
    gene_view <- .pathway_context(
        database_resources, database,
        eff_reg_gene_mapping,
        geneReference, geneIndex, geneReferenceVersion, geneReferenceLocalDir, organism, pathwayIndex
    )
    database_resources <- gene_view$resources
    if (!is.null(gene_view$index)) .gene_check_experiment_species(object, stAltExp, organism)
    chem_props <- database_resources$chem_props
    source_df <- database_resources$source_df
    analytehaspathway <- database_resources$analytehaspathway
    pathway <- database_resources$pathway

    ## Checks for ident in SpaMTP Object
    cellMetadata <- .cellMetadata(object)
    if (!(ident %in% colnames(cellMetadata))) {
        stop(
            "Ident: ",
            ident,
            " not found in the SpaMTP object's cell metadata. Make sure the column exists and is a factor."
        )
    }
    cluster_vector <- as.factor(cellMetadata[[ident]])
    cluster <- levels(cluster_vector)
    # Match each selected assay to the observation labels.
    if ("genes" %in% analyteTypes) {
        st_obj <- .assayData(object, stAltExp, stAssayName)
        if (length(cluster_vector) != ncol(st_obj)) {
            stop(
                "ident must have one label per observation in the gene assay.",
                call. = FALSE
            )
        }
    }
    if ("metabolites" %in% analyteTypes) {
        sm_obj <- .assayData(object, smAltExp, smAssayName)
        if (length(cluster_vector) != ncol(sm_obj)) {
            stop(
                "ident must have one label per observation in the metabolite assay.",
                call. = FALSE
            )
        }
    }
    annotation_metadata <- NULL
    db_3 <- NULL
    if ("metabolites" %in% analyteTypes) {
        # (2) Resolve annotations. Scored ramp_ids from the indexed pipeline are
        # the primary key; source-ID joins are only available in legacy mode.
        verbose_message(
            messageText = "Resolving current RaMP metabolite annotations ... ",
            verbose = verbose
        )
        db_3 <- .resolve_pathway_metabolite_annotations(
            .pathwayAnnotationObject(object, smAltExp),
            annotationSource = annotationSource,
            scoreThreshold = annotationScoreThreshold,
            chemicalProperties = chem_props
        )
        annotation_metadata <- attr(db_3, "annotation_metadata")
        annotation_metadata$pathway_pval_cutoff_mets <- pvalCutoffMets
        annotation_metadata$metabolite_ambiguity <- metaboliteAmbiguity
        annotation_metadata$duplicate_metabolites <- duplicateMetabolites
        if (nrow(db_3)) {
            if ("score" %in% names(db_3)) {
                db_3 <- db_3[order(-db_3$score, db_3$mz_name, db_3$ramp_id), , drop = FALSE]
            }
            db_3 <- db_3[!duplicated(db_3[, c("mz_name", "ramp_id")]), , drop = FALSE]
            mz_ramp <- unique(db_3[
                !is.na(db_3$ramp_id) & grepl("^RAMP_C_", db_3$ramp_id),
                c("mz_name", "ramp_id"),
                drop = FALSE
            ])
            ramp_counts <- table(mz_ramp$mz_name)
            ambiguous_mz_names <- names(ramp_counts)[ramp_counts > 1L]
            if (identical(metaboliteAmbiguity, "exclude")) {
                if (length(ambiguous_mz_names)) {
                    db_3 <- db_3[!db_3$mz_name %in% ambiguous_mz_names, , drop = FALSE]
                }
                annotation_metadata$excluded_ambiguous_features <- ambiguous_mz_names
            } else if (length(ambiguous_mz_names)) {
                warning(
                    "metaboliteAmbiguity = 'expand' retains ",
                    length(ambiguous_mz_names),
                    " ambiguous m/z feature(s) mapping to multiple RaMP compounds, ",
                    "duplicating their statistics across isomers and creating fgsea ties.",
                    call. = FALSE
                )
            }
        }
        if (isTRUE(verbose) && length(annotation_metadata$engine)) {
            ramp_label <- annotation_metadata$ramp_version
            if (is.null(ramp_label) || is.na(ramp_label)) ramp_label <- "unknown"
            message(
                "Annotation engine: ", annotation_metadata$engine,
                "; RaMP: ", ramp_label
            )
        }
    }

    ### Adding DE Results
    if (length(deList) != length(analyteTypes)) {
        stop(
            "Number of DE data.frames provided does not match the number of analyte types specified. Please make sure a DE dataframe is provided for each analyte type"
        )
    }
    verbose_message(
        messageText = "Constructing DE dataframes.... ",
        verbose = verbose
    )
    if (!is.null(names(deList))) {
        if (anyDuplicated(names(deList)) || !setequal(names(deList), analyteTypes)) {
            stop("Named deList entries must match analyteTypes exactly.", call. = FALSE)
        }
        deList <- deList[analyteTypes]
    }
    source_de <- deList
    db_3_measured <- db_3
    deList <- stats::setNames(vector("list", length(analyteTypes)), analyteTypes)
    for (i in seq_along(analyteTypes)) {
        verbose_message(
            messageText = paste0(
                "Assuming deList[",
                i,
                "] contains ",
                analyteTypes[i],
                " results .... "
            ),
            verbose = verbose
        )
        de_raw <- source_de[[i]]
        needs_pval <- (analyteTypes[i] == "metabolites" && pvalCutoffMets < 1) ||
            (analyteTypes[i] == "genes" && pvalCutoffGenes < 1)
        if (.isTabular(de_raw) && !needs_pval) {
            de_df <- .asDataFrameInput(de_raw)
            if (!any(c("p_val_adj", "FDR") %in% colnames(de_df))) {
                de_df$p_val_adj <- rep(NA_real_, nrow(de_df))
                de_raw <- de_df
            }
        }
        DE <- .standardizeRegionalDE(de_raw, i)
        cutoff_here <- if (analyteTypes[i] == "metabolites") pvalCutoffMets else pvalCutoffGenes
        if (cutoff_here == 1 && nrow(DE)) {
            all_de_features <- unique(as.character(DE$gene[!is.na(DE$gene)]))
            ref_features <- if (analyteTypes[i] == "metabolites") {
                sm_rn <- unique(as.character(rownames(sm_obj)))
                sm_ramp <- unique(as.character(
                    db_3_measured$ramp_id[!is.na(db_3_measured$ramp_id) & nzchar(db_3_measured$ramp_id)]
                ))
                if (!length(sm_rn) || (!any(all_de_features %in% sm_rn) &&
                    any(all_de_features %in% sm_ramp))) {
                    sm_ramp
                } else {
                    sm_rn
                }
            } else {
                st_rn <- unique(as.character(rownames(st_obj)))
                st_ramp <- .pathway_gene_ids(st_rn, gene_view$pathway_index)
                if (!length(st_rn) || (!any(tolower(all_de_features) %in% tolower(st_rn)) &&
                    any(all_de_features %in% st_ramp))) {
                    st_ramp
                } else {
                    tolower(st_rn)
                }
            }
            use_lower_ref <- analyteTypes[i] == "genes" &&
                length(ref_features) > 0L &&
                !all(grepl("^RAMP_G_", ref_features))
            if (length(ref_features)) {
                de_clusters <- intersect(as.character(cluster), unique(as.character(DE$cluster)))
                cov_frac <- vapply(de_clusters, function(cl) {
                    cl_feats <- unique(as.character(
                        DE$gene[as.character(DE$cluster) == cl & !is.na(DE$gene)]
                    ))
                    if (use_lower_ref) cl_feats <- tolower(cl_feats)
                    sum(cl_feats %in% ref_features) / length(ref_features)
                }, numeric(1))
                sparse_clusters <- de_clusters[cov_frac < 0.8]
                if (length(sparse_clusters)) {
                    min_pct <- round(100 * min(cov_frac[cov_frac < 0.8]), 1)
                    warning(
                        "deList[", i, "] (", analyteTypes[i],
                        ") covers < 80% of measured features in object (min ",
                        min_pct, "% in region(s): ",
                        paste(sparse_clusters, collapse = ", "),
                        ") while pvalCutoff = 1; pre-filtering differential tables ",
                        "distorts the fgsea null distribution. Pass complete unfiltered regional DE tables.",
                        call. = FALSE
                    )
                }
            }
        }
        if (analyteTypes[i] == "metabolites") {
            DE <- DE %>% dplyr::rename(mz_name = "gene")
            db_3 <- merge(db_3_measured, DE, by = "mz_name")
            deList[[analyteTypes[i]]] <- db_3
        } else {
            if (!is.null(gene_view$index)) {
                source_gene <- .gene_prepare_de(DE, gene_view$index)
            } else {
                DE <- DE %>% dplyr::mutate(commonName = toupper(.data$gene))
                source_gene <- merge(
                    DE,
                    source_df[which(grepl(source_df$rampId, pattern = "RAMP_G")), ],
                    by = "commonName"
                )
            }
            deList[[analyteTypes[i]]] <- source_gene
        }
    }
    # Get pathway db
    verbose_message(
        messageText = "Constructing pathway database ...",
        verbose = verbose
    )
    measured_ids <- character()
    if ("genes" %in% analyteTypes) {
        measured_ids <- .pathway_gene_ids(
            rownames(.assayData(object, stAltExp, stAssayName)),
            gene_view$pathway_index
        )
    }
    if ("metabolites" %in% analyteTypes) {
        measured_met_ids <- db_3_measured$ramp_id[
            !is.na(db_3_measured$ramp_id) & nzchar(db_3_measured$ramp_id)
        ]
        measured_ids <- unique(c(measured_ids, measured_met_ids))
    }
    coverage_by_cluster <- list()

    pb3 <- .progressBar(length(cluster), verbose)
    per_cluster <- lapply(cluster, function(i) {
        i <- as.character(i)
        ranks <- c()
        sub_db3_all <- NULL
        if ("metabolites" %in% analyteTypes) {
            ## metabolites
            DE_met <- deList[["metabolites"]]
            sub_db3 <- DE_met[which(as.character(DE_met$cluster) == i), , drop = FALSE]
            if (pvalCutoffMets < 1) {
                sub_db3 <- sub_db3[
                    !is.na(sub_db3$p_val_adj) & sub_db3$p_val_adj <= pvalCutoffMets,
                    ,
                    drop = FALSE
                ]
            }
            sub_db3_all <- sub_db3
            sub_db3 <- .aggregate_regional_de_by_id(
                sub_db3, "ramp_id", method = duplicateMetabolites
            )
            met_ranks <- .scale_regional_fc(sub_db3$avg_log2FC)
            names(met_ranks) <- sub_db3$ramp_id
            ranks <- c(ranks, met_ranks)
        }
        if ("genes" %in% names(deList)) {
            ## genes
            DE_rna <- deList[["genes"]]
            sub_de_gene <- DE_rna[which(as.character(DE_rna$cluster) == i), , drop = FALSE]
            if (pvalCutoffGenes < 1) {
                sub_de_gene <- sub_de_gene[
                    !is.na(sub_de_gene$p_val_adj) & sub_de_gene$p_val_adj <= pvalCutoffGenes,
                    ,
                    drop = FALSE
                ]
            }
            sub_de_gene <- .aggregate_regional_de_by_id(
                sub_de_gene, "rampId", method = duplicateMetabolites
            )
            ranks_gene_vector <- .scale_regional_fc(sub_de_gene$avg_log2FC)
            names(ranks_gene_vector) <- sub_de_gene$rampId
            # Genes and metabolites
            ranks <- c(ranks, ranks_gene_vector)
        }

        ranks <- ranks[which(!duplicated(names(ranks)))]
        cluster_ranks <- ranks[is.finite(ranks)]

        coverage <- .pathway_coverage(gene_view$pathway_index,
            measured_ids,
            usedIds = names(cluster_ranks),
            types = ifelse(analyteTypes == "genes", "G", "C"),
            minSize = minPathSize, maxSize = maxPathSize
        )
        pathway_db <- .pathway_sets_from_coverage(coverage)
        gsea_result <- c()
        if (length(cluster_ranks) > 0) {
            gsea_result <- fgsea::fgsea(
                pathways = pathway_db,
                stats = cluster_ranks,
                minSize = minPathSize,
                maxSize = maxPathSize,
                BPPARAM = BPPARAM
            ) %>% dplyr::mutate(Cluster_id = i)
        } else {
            gsea_result <- data.table::data.table(
                pathway = character(0),
                pval = numeric(0),
                padj = numeric(0),
                log2err = numeric(0),
                ES = numeric(0),
                NES = numeric(0),
                size = integer(0),
                leadingEdge = list(),
                Cluster_id = i
            )
        }
        gsea_result <- na.omit(gsea_result) %>% dplyr::filter(!duplicated(.data$pathway))
        short_source <- source_df[which((source_df$rampId %in% names(cluster_ranks)) &
            !duplicated(source_df$rampId)), ]

        if (!nrow(gsea_result)) {
            return(list(coverage = coverage, result = NULL))
        }
        additional_entry <- do.call(rbind, lapply(
            gsea_result$leadingEdge, .regionalLeadingEdge,
            analyteTypes = analyteTypes,
            metaboliteDe = if ("metabolites" %in% analyteTypes) sub_db3_all else NULL,
            geneSource = short_source, ranks = ranks,
            geneResults = "genes" %in% names(deList)
        ))
        gsea_result <- cbind(gsea_result, additional_entry)
        .progressTick(pb3, as.numeric(which(cluster == i)))
        list(coverage = coverage, result = gsea_result)
    })
    .progressDone(pb3)
    coverage_by_cluster[cluster] <- lapply(per_cluster, `[[`, "coverage")
    gsea_all_cluster <- do.call(
        rbind,
        c(list(data.frame()), lapply(per_cluster, `[[`, "result"))
    )

    if (!nrow(gsea_all_cluster)) {
        result <- data.frame(
            pathwayName = character(), pval = numeric(), padj = numeric(),
            NES = numeric(), Cluster_id = character()
        )
        attr(result, "pathway_coverage") <- coverage_by_cluster
        attr(result, "pathway_index") <- gene_view$pathway_index$provenance
        attr(result, "annotation_metadata") <- annotation_metadata
        attr(result, "gene_mapping") <- if (!is.null(gene_view$index)) attr(deList[["genes"]], "gene_mapping") else list(mode = "ramp")
        return(result)
    }
    gsea_all_cluster <- gsea_all_cluster[is.finite(gsea_all_cluster$NES), , drop = FALSE]
    gsea_all_cluster <- as.data.frame(
        gsea_all_cluster %>%
            dplyr::group_by(.data$Cluster_id) %>%
            dplyr::mutate(group_importance = sum(abs(.data$NES))) %>%
            dplyr::ungroup()
    )
    colnames(gsea_all_cluster)[1] <- "pathwayRampId"
    gsea_all_cluster <- merge(
        gsea_all_cluster,
        gene_view$pathway_index$metadata,
        by = "pathwayRampId"
    )
    attr(gsea_all_cluster, "pathway_coverage") <- coverage_by_cluster
    attr(gsea_all_cluster, "pathway_index") <- gene_view$pathway_index$provenance
    attr(gsea_all_cluster, "annotation_metadata") <- annotation_metadata
    attr(gsea_all_cluster, "gene_mapping") <- if (!is.null(gene_view$index)) {
        attr(deList[["genes"]], "gene_mapping")
    } else {
        list(mode = "ramp")
    }
    return(gsea_all_cluster)
}


#' Multilevel Monte-Carlo gene and metabolite set co-regulation analysis
#'
#' Wraps [fgsea::geseca()] with canonical RaMP pathway mappings to identify
#' pathways whose members co-vary across spatial locations in an expression or
#' feature embedding matrix.
#'
#' @details
#' **Statistic and null hypothesis:** Maps rows of `expression` to canonical
#' RaMP identities, optionally centres (`center = TRUE`) and/or scales
#' (`scale = TRUE`) each row, and calls `fgsea::geseca()` on eligible pathway
#' sets (`minSize` to `maxSize`). Each row of the result tests **within-pathway**
#' co-variation across locations (not correlation between separate pathways)
#' via `pctVar`, the percentage of expression variance explained by shared
#' co-variation of pathway members. Multilevel conditional sampling tests the
#' competitive feature-permutation null hypothesis that random feature sets of
#' the same size explain at least as much variance as the tested pathway.
#'
#' **Multiple testing:** Benjamini-Hochberg adjusted P values (`padj`) are
#' returned by `fgsea::geseca()` across all tested size-eligible pathways.
#'
#' **Assumptions and scope:** Expects variance-stabilized or log-normalized
#' intensities (for example `logcounts`) so isolated hotspots do not dominate
#' variance. Because permutations sample across features conditional on the
#' observed pixel matrix, P values evaluate within-sample spatial co-variation
#' without explicitly modelling pixel spatial autocorrelation or
#' between-specimen biological replication.
#'
#' @param expression Expression matrix with gene identifiers or RaMP IDs as rows and
#'   observations as columns.
#' @param minSize Minimal size of a gene set to test. All pathways below the
#'   threshold are excluded (default = 1).
#' @param maxSize Maximal size of a gene set to test. All pathways above the
#'   threshold are excluded (default = `nrow(expression) - 1`).
#' @param center a logical value indicating whether the gene expression should
#'   be centered to have zero mean before the analysis takes place (default =
#'   TRUE).
#' @param scale a logical value indicating whether the gene expression should be
#'   scaled to have unit variance before the analysis takes place (default =
#'   FALSE).
#' @param sampleSize sample size for conditional sampling (default = 101).
#' @param eps This parameter sets the boundary for calculating P-values (default
#'   = 1e-50).
#' @param verbose Show progress with the default BPPARAM (default FALSE).
#' @param BPPARAM BiocParallel execution parameters. The default runs serially
#'   with progress controlled by `verbose`; explicit parameters control their
#'   own progress display.
#' @param nPermSimple Number of permutations in the simple geseca implementation
#'   for preliminary estimation of P-values (default = 1000).
#' @param database Optional named list of database resources, normally created
#'   by [loadSpaMTPDatabase()].
#' @param databaseVersion SpaMTPdb/RaMP version used for pathway lookup.
#' @param databaseSource Database source; see [loadSpaMTPDatabase()].
#' @param databaseLocalDir Optional staged SpaMTPdb resource directory.
#'
#' @inheritParams createPathwayAssay
#' @param organism Species of the input. HGNC mapping requires `"Homo sapiens"`.
#'   RaMP-only mapping (`geneMapping = "ramp"`, or a pathway index without an
#'   HGNC index) does not perform orthology conversion. Non-human gene analysis
#'   requires a separately curated species-specific database.
#' @return A table with GESECA results. Each row corresponds to a tested RAMP_DB
#'   pathway.
#' @export
#'
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' index <- buildPathwayIndex(spamtp_example$database)
#' expression <- SummarizedExperiment::assay(
#'     SingleCellExperiment::altExp(spe, "transcriptome"), "logcounts"
#' )
#' result <- withr::with_seed(1, runRAMPGeseca(expression,
#'     pathwayIndex = index,
#'     minSize = 2, maxSize = 6, nPermSimple = 100, eps = 0.01
#' ))
#' head(result)
runRAMPGeseca <- function(
    expression,
    minSize = 1,
    maxSize = nrow(expression) - 1,
    center = TRUE,
    scale = FALSE,
    sampleSize = 101,
    eps = 1e-50,
    BPPARAM = BiocParallel::SerialParam(progressbar = verbose),
    nPermSimple = 1000,
    database = NULL,
    databaseVersion = "latest",
    databaseSource = c("auto", "spamtpdb"),
    databaseLocalDir = NULL, pathwayIndex = NULL,
    geneMapping = c("auto", "hgnc", "ramp"), geneReference = NULL,
    geneIndex = NULL, geneReferenceVersion = "latest",
    geneReferenceLocalDir = NULL, organism = "Homo sapiens",
    duplicateGenes = c("error", "mean", "sum"),
    verbose = FALSE
) {
    database <- .pathway_database(database, pathwayIndex)
    if (is.null(pathwayIndex)) {
        compound_only <- nrow(expression) > 0L && !is.null(rownames(expression)) &&
            all(grepl("^RAMP_C_", rownames(expression), ignore.case = TRUE))
        pathwayIndex <- buildPathwayIndex(
            database,
            match.arg(geneMapping), geneReference, geneIndex, geneReferenceVersion,
            geneReferenceLocalDir, organism, databaseVersion,
            match.arg(databaseSource), databaseLocalDir,
            skipGenes = compound_only
        )
    } else {
        .pathway_context(
            database, database, match.arg(geneMapping), geneReference,
            geneIndex, geneReferenceVersion, geneReferenceLocalDir, organism, pathwayIndex
        )
    }
    mapped <- .pathway_expression(expression, pathwayIndex, match.arg(duplicateGenes))
    expression <- as.matrix(mapped$expression)
    if (missing(maxSize)) maxSize <- nrow(expression) - 1L
    types <- if (all(grepl("^RAMP_[GC]_", rownames(expression)))) {
        unique(sub("^RAMP_([GC])_.*", "\\1", rownames(expression)))
    } else {
        NULL
    }
    coverage <- .pathway_coverage(
        pathwayIndex,
        rownames(expression),
        types = types,
        minSize = minSize,
        maxSize = maxSize
    )
    pathway_db <- .pathway_sets_from_coverage(coverage)
    gesecaRes <- fgsea::geseca(pathway_db, expression,
        minSize = minSize, maxSize = maxSize,
        center = center, scale = scale, sampleSize = sampleSize, eps = eps,
        BPPARAM = BPPARAM, nPermSimple = nPermSimple
    )

    attr(gesecaRes, "pathway_coverage") <- coverage
    attr(gesecaRes, "pathway_index") <- pathwayIndex$provenance
    attr(gesecaRes, "gene_mapping") <- mapped$mapping
    return(gesecaRes)
}


#' Create a RaMP identity alternative experiment
#'
#' Maps genes or mass features to RaMP identities in a new `altExp()`.
#' Rows are gene/compound identities, not pathway scores. Use this identity
#' expression for enrichment or co-regulation analysis, or call
#' [createPathwayObject()] to construct pathway-level scores.
#'
#' @param object A SingleCellExperiment, including SpatialExperiment, containing
#'   metabolomic or transcriptomic expression.
#' @param analyteType Character string specifying the type of analytes to
#'   process.Must be either "genes" or "metabolites" (default = "metabolites").
#' @param altExp Primary (`NULL` or `"main"`) or alternative experiment name
#'   (default = `NULL` for the primary experiment).
#'   See [experimentAccess] for the experiment/matrix distinction.
#' @param assayName Expression assay name within the selected experiment
#'   (default = `"logcounts"`), read with `SummarizedExperiment::assay()`.
#'   See [experimentAccess] for the experiment/matrix distinction.
#' @param outputExperiment Name for the identity-level `altExp()` (default =
#'   `"pathway_features"`, distinct from [createPathwayObject()]'s `"pathway"`
#'   default so chaining the two does not overwrite the input); this is not an
#'   expression assay name.
#' @param annotationScoreThreshold Minimum indexed annotation score used to
#'   map m/z features to RaMP compounds (default = 0.05).
#' @param annotationSource Metabolite annotation provenance. `"current"`
#'   requires the indexed, scored RaMP output; `"auto"` and `"legacy"` enable
#'   compatibility with older serialized SpaMTP objects.
#' @param verbose Boolean logical value indicating whether to print verbose
#'   messages during execution. (default = TRUE).
#' @param database Optional named list of database resources, normally created
#'   by [loadSpaMTPDatabase()].
#' @param databaseVersion SpaMTPdb/RaMP version used for pathway lookup.
#' @param databaseSource Database source; see [loadSpaMTPDatabase()].
#' @param databaseLocalDir Optional staged SpaMTPdb resource directory.
#'
#' @inheritParams fishersPathwayAnalysis
#' @inheritParams buildGeneMappingIndex
#' @param duplicateGenes How to aggregate expression rows of one gene.
#'   The default errors for differing rows and deduplicates identical rows.
#'   Explicit mean or sum requires choosing an appropriate expression scale;
#'   sum is generally inappropriate for log-transformed expression.
#' @inheritParams annotateGeneIdentifiers
#' @details Gene expression uses the shared HGNC identity index. Non-conflicting
#'   RaMP records of one gene count once. Different expression rows for a gene
#'   require an explicit aggregation choice. In custom RaMP-only compatibility
#'   mode the historical default is mean. The selected expression assay name
#'   is preserved for genes, including logcounts. Inputs, member coverage,
#'   duplicate handling and index provenance are stored in
#'   metadata(altExp(x, outputExperiment))$pathway_mapping.
#' @return The input container with a new
#'   `SingleCellExperiment::altExp(object, outputExperiment)`. Its expression assay
#'   retains the name supplied in `assayName`, and its `rowData()` describes the
#'   RaMP identities and original measured features.
#' @export
#'
#' @importFrom dplyr mutate group_by summarise ungroup
#' @importFrom tidyr separate_rows
#' @importFrom data.table as.data.table
#'
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' index <- buildPathwayIndex(spamtp_example$database)
#' mapped <- createPathwayAssay(spe,
#'     analyteType = "genes", altExp = "transcriptome",
#'     outputExperiment = "gene_ids", pathwayIndex = index, verbose = FALSE
#' )
#' rownames(SingleCellExperiment::altExp(mapped, "gene_ids"))
#' @param metaboliteAmbiguity How to handle mass features matching more than
#'   one candidate compound. `"exclude"` (default) drops multi-compound mass
#'   features so ambiguous peaks do not inflate pathway coverage; `"expand"`
#'   copies an ambiguous peak into each matching candidate compound. Candidate
#'   pairs, excluded features and exact aggregation weights are retained in
#'   metadata.
createPathwayAssay <- function(
    object, analyteType = "metabolites", altExp = NULL, assayName = "logcounts", outputExperiment = "pathway_features", annotationScoreThreshold = 0.05, annotationSource = c("current", "auto", "legacy"), verbose = TRUE, database = NULL, databaseVersion = "latest", databaseSource = c("auto", "spamtpdb"), databaseLocalDir = NULL,
    geneMapping = c("auto", "hgnc", "ramp"), geneReference = NULL, geneIndex = NULL,
    geneReferenceVersion = "latest", geneReferenceLocalDir = NULL,
    organism = "Homo sapiens", pathwayIndex = NULL,
    duplicateGenes = c("error", "mean", "sum"), idColumn = NULL,
    metaboliteAmbiguity = c("exclude", "expand")
) {
    .requireExperiment(object, "SingleCellExperiment")
    geneMapping <- match.arg(geneMapping)
    if ((missing(organism) || is.null(organism)) && is.null(pathwayIndex)) {
        det_org <- .inferExperimentOrganism(object, altExp)
        if (!is.null(det_org)) {
            organism <- det_org
            if (!identical(organism, "Homo sapiens")) {
                verbose_message(
                    paste0("Using organism '", organism, "' from object metadata."),
                    verbose
                )
            }
        }
    }
    if (is.null(organism)) organism <- "Homo sapiens"
    database <- .pathway_database(database, pathwayIndex)
    if (identical(analyteType, "genes")) {
        needed <- "source_df"
        if (is.null(database) || "analytehaspathway" %in% names(database)) needed <- c(needed, "analytehaspathway", "pathway")
        resources <- .spamtp_db_bundle(needed, database,
            version = databaseVersion,
            source = match.arg(databaseSource), localDir = databaseLocalDir
        )
        view <- .pathway_context(
            resources, database, geneMapping, geneReference, geneIndex,
            geneReferenceVersion, geneReferenceLocalDir, organism, pathwayIndex
        )
        if (!is.null(view$index)) .gene_check_experiment_species(object, altExp, organism)
        E <- .assayData(object, altExp, assayName)
        ids <- rownames(E)
        if (!is.null(idColumn)) {
            rd <- .featureMetadata(object, altExp)
            if (length(idColumn) != 1L || !idColumn %in% names(rd)) stop("idColumn was not found.", call. = FALSE)
            ids <- as.character(rd[[idColumn]])
        }
        policy <- if (is.null(view$index) && missing(duplicateGenes)) "mean" else match.arg(duplicateGenes)
        mapped <- .pathway_expression(
            E,
            view$pathway_index,
            policy,
            ids,
            verbose
        )
        coverage <- .pathway_coverage(
            view$pathway_index,
            rownames(mapped$expression),
            types = "G"
        )
        ids <- rownames(mapped$expression)
        node <- if (is.null(view$index)) NULL else view$index$nodes[match(ids, view$index$nodes$rampId), ]
        gene_names <- rep(NA_character_, length(ids))
        if (!is.null(node)) {
            gene_names <- as.character(node$symbol)
        }
        if (!is.null(resources$source_df) && "commonName" %in% names(resources$source_df)) {
            need_src <- is.na(gene_names) | !nzchar(trimws(gene_names))
            if (any(need_src)) {
                src_g <- resources$source_df[
                    resources$source_df$rampId %in% ids[need_src] &
                        !is.na(resources$source_df$commonName) &
                        nzchar(trimws(resources$source_df$commonName)), ,
                    drop = FALSE
                ]
                if (nrow(src_g)) {
                    by_id <- split(as.character(src_g$commonName), src_g$rampId)
                    gene_names[need_src] <- vapply(ids[need_src], function(gid) {
                        vals <- by_id[[gid]]
                        if (!length(vals)) NA_character_ else names(sort(table(vals), decreasing = TRUE))[[1L]]
                    }, character(1))
                }
            }
        }
        need_orig <- is.na(gene_names) | !nzchar(trimws(gene_names))
        if (any(need_orig)) {
            orig_first <- vapply(
                mapped$original_features[need_orig],
                function(v) if (length(v)) as.character(v[[1L]]) else NA_character_,
                character(1)
            )
            not_ramp <- !is.na(orig_first) & !grepl("^RAMP_G_", orig_first, ignore.case = TRUE)
            gene_names[need_orig][not_ramp] <- sub("^[a-z_]+:", "", orig_first[not_ramp], ignore.case = TRUE)
        }
        rd <- S4Vectors::DataFrame(rampId = ids, row.names = ids)
        if (!is.null(node)) {
            rd$gene_id <- node$gene_id
        }
        rd$common_name <- gene_names
        rd$commonName <- gene_names
        rd$display_label <- ifelse(
            !is.na(gene_names) & nzchar(trimws(gene_names)),
            gene_names,
            ids
        )
        rd$original_features <- unname(mapped$original_features)
        target <- SingleCellExperiment::SingleCellExperiment(
            assays = stats::setNames(list(mapped$expression), assayName), rowData = rd
        )
        S4Vectors::metadata(target)$pathway_mapping <- list(
            provenance = view$pathway_index$provenance, inputs = mapped$mapping,
            original_features = mapped$original_features, duplicate_genes = policy, coverage = coverage
        )
        SingleCellExperiment::altExp(object, outputExperiment) <- target
        return(object)
    }


    annotationSource <- match.arg(annotationSource)
    database_resources <- .spamtp_db_bundle(
        c("chem_props", "source_df"),
        database = database,
        version = databaseVersion,
        source = match.arg(databaseSource),
        localDir = databaseLocalDir
    )
    chem_props <- database_resources$chem_props
    source_df <- database_resources$source_df

    if (!analyteType %in% c("genes", "metabolites")) {
        stop("Incorrect `analyteType` provided! must be either 'genes' or 'metabolites'. Please provided the correct analyte matching the selected assay data.")
    }

    assayMatrix <- .assayData(object, altExp, assayName)
    annotations <- .resolve_pathway_metabolite_annotations(
        .pathwayAnnotationObject(object, altExp),
        annotationSource = annotationSource,
        scoreThreshold = annotationScoreThreshold, chemicalProperties = chem_props
    )
    annotation_pairs <- unique(annotations[c("mz_name", "ramp_id")])
    annotation_pairs <- annotation_pairs[annotation_pairs$mz_name %in% rownames(assayMatrix) &
        !is.na(annotation_pairs$ramp_id) & grepl("^RAMP_C_", annotation_pairs$ramp_id), , drop = FALSE]
    counts <- table(annotation_pairs$mz_name)
    conflicts <- names(counts)[counts > 1L]
    ambiguity <- match.arg(metaboliteAmbiguity)
    pairs <- annotation_pairs
    if (ambiguity == "exclude") pairs <- pairs[!pairs$mz_name %in% conflicts, , drop = FALSE]
    identifiers <- unique(pairs$ramp_id)
    if (!length(identifiers)) stop(
        "No features map to RaMP IDs after the annotation/ambiguity policy.",
        call. = FALSE
    )
    group <- match(pairs$ramp_id, identifiers)
    weights <- Matrix::sparseMatrix(
        i = group, j = match(pairs$mz_name, rownames(assayMatrix)),
        x = 1 / tabulate(group, length(identifiers))[group],
        dims = c(length(identifiers), nrow(assayMatrix)),
        dimnames = list(identifiers, rownames(assayMatrix))
    )
    pathwayMatrix <- weights %*% assayMatrix
    dimnames(pathwayMatrix) <- list(identifiers, colnames(assayMatrix))
    original_features <- stats::setNames(
        lapply(identifiers, function(id) pairs$mz_name[pairs$ramp_id == id]),
        identifiers
    )
    met_names <- rep(NA_character_, length(identifiers))
    if (!is.null(chem_props) &&
        all(c("ramp_id", "chem_source_id", "common_name") %in% names(chem_props))) {
        pref_chem <- .preferred_chemical_metadata(chem_props, identifiers)
        if (nrow(pref_chem)) {
            met_names <- as.character(pref_chem$common_name[match(identifiers, pref_chem$ramp_id)])
        }
    } else if (!is.null(chem_props) && all(c("ramp_id", "common_name") %in% names(chem_props))) {
        met_names <- as.character(chem_props$common_name[match(identifiers, chem_props$ramp_id)])
    }
    if (!is.null(source_df) && "commonName" %in% names(source_df)) {
        need_src <- is.na(met_names) | !nzchar(trimws(met_names))
        if (any(need_src)) {
            src_c <- source_df[
                source_df$rampId %in% identifiers[need_src] &
                    !is.na(source_df$commonName) &
                    nzchar(trimws(source_df$commonName)), ,
                drop = FALSE
            ]
            if (nrow(src_c)) {
                by_cid <- split(as.character(src_c$commonName), src_c$rampId)
                met_names[need_src] <- vapply(identifiers[need_src], function(cid) {
                    vals <- by_cid[[cid]]
                    if (!length(vals)) NA_character_ else names(sort(table(vals), decreasing = TRUE))[[1L]]
                }, character(1))
            }
        }
    }
    if ("metabolite_names" %in% names(annotations)) {
        need_ann <- is.na(met_names) | !nzchar(trimws(met_names))
        if (any(need_ann)) {
            ann_c <- annotations[
                annotations$ramp_id %in% identifiers[need_ann] &
                    !is.na(annotations$metabolite_names) &
                    nzchar(trimws(annotations$metabolite_names)), ,
                drop = FALSE
            ]
            if (nrow(ann_c)) {
                first_ann <- sub("\\s*;.*$", "", trimws(as.character(ann_c$metabolite_names)))
                met_names[need_ann] <- first_ann[match(identifiers[need_ann], ann_c$ramp_id)]
            }
        }
    }
    pathwayMetadata <- S4Vectors::DataFrame(
        rampId = identifiers,
        common_name = met_names,
        display_label = ifelse(
            !is.na(met_names) & nzchar(trimws(met_names)),
            met_names,
            identifiers
        ),
        mz_name = vapply(
            original_features,
            paste,
            collapse = "; ",
            character(1)
        ),
        row.names = identifiers
    )
    pathwayExperiment <- SingleCellExperiment::SingleCellExperiment(
        assays = stats::setNames(list(pathwayMatrix), assayName), rowData = pathwayMetadata
    )
    S4Vectors::metadata(pathwayExperiment)$pathway_mapping <- list(
        inputs = annotation_pairs, ambiguity = ambiguity,
        excluded_conflicts = if (ambiguity == "exclude") conflicts else character(),
        candidate_conflicts = conflicts, aggregation = "Mean of measured features per explicit RaMP compound",
        original_features = original_features, weights = weights,
        annotation = attr(annotations, "annotation_metadata"),
        provenance = if (is.null(pathwayIndex)) {
            list(database_version = databaseVersion, organism = organism)
        } else {
            pathwayIndex$provenance
        }
    )
    SingleCellExperiment::altExp(object, outputExperiment) <- pathwayExperiment
    object
}


############################# Annotation Estimation using Pathway Results ########################################


#' Store pathway scores in an alternative experiment
#'
#' This function computes pathway-level scores from analyte-level expression
#' data
#' and stores them in altExp for SingleCellExperiment-derived objects.
#' Each score is the sum of matched expression divided by the square root
#' of the matched feature count, then centred and scaled across pixels.
#' Constant scores are zero; unmatched pathways are removed or stored as NA.
#'
#' @param object A SingleCellExperiment (including SpatialExperiment) with
#'   expression
#'   features indexed by gene identifiers or RaMP IDs.
#' @param altExp Primary (`NULL` or `"main"`) or alternative experiment to score
#'   (default = `NULL` for the primary experiment).
#'   See [experimentAccess] for the experiment/matrix distinction.
#' @param assayName Expression assay name within the selected experiment
#'   (default = `"logcounts"`). Raises an error if the requested assay is
#'   absent; see [experimentAccess] for the experiment/matrix distinction.
#' @param outputExperiment Name for the pathway-level `altExp()` (default =
#'   `"pathway"`).
#'   Scores are stored in that experiment's `pathwayScores` expression assay.
#' @param removeNans Remove pathways without matched analytes (default TRUE).
#' @param database Optional named list of database resources, normally created
#'   by [loadSpaMTPDatabase()].
#' @param databaseVersion SpaMTPdb/RaMP version used for pathway lookup.
#' @param databaseSource Database source; see [loadSpaMTPDatabase()].
#' @param databaseLocalDir Optional staged SpaMTPdb resource directory.
#'
#' @inheritParams createPathwayAssay
#' @inheritParams fishersPathwayAnalysis
#' @param minPathSize Minimum measured unique members to score (default 1).
#' @param maxPathSize Maximum measured unique members to score (default Inf).
#' @details Accepts gene identifiers directly or a harmonized RaMP assay.
#'   `minPathSize` and `maxPathSize` are applied to measured unique members.
#'   rowData contains database_size (after identity reconciliation),
#'   database_raw_size, measured_size, coverage_fraction, used_size,
#' database_members, measured_members, used_members and
#'   excluded_conflict_records.
#'   The complete coverage table, including excluded and unmeasured pathways,
#'   is retained in metadata(altExp(x, outputExperiment))$pathway_mapping$coverage.
#'   Scores summarize observed expression; they are not pathway activity tests.
#' @return The input with pathwayScores in a new alternative experiment.
#'   Pathway identifiers are preserved.
#'
#' @export
#'
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' index <- buildPathwayIndex(spamtp_example$database)
#' spe <- createPathwayObject(spe, altExp = "transcriptome", pathwayIndex = index)
#' SummarizedExperiment::assay(SingleCellExperiment::altExp(spe, "pathway"), "pathwayScores")[, 1:4]
createPathwayObject <- function(
    object, altExp = NULL, assayName = "logcounts",
    outputExperiment = "pathway", removeNans = TRUE, database = NULL,
    databaseVersion = "latest", databaseSource = c("auto", "spamtpdb"),
    databaseLocalDir = NULL, geneMapping = c("auto", "hgnc", "ramp"),
    geneReference = NULL, geneIndex = NULL, geneReferenceVersion = "latest",
    geneReferenceLocalDir = NULL, organism = "Homo sapiens", pathwayIndex = NULL,
    duplicateGenes = c("error", "mean", "sum"), minPathSize = 1, maxPathSize = Inf
) {
    .requireExperiment(object, "SingleCellExperiment")
    infer_org <- missing(organism) || is.null(organism)
    if (is.null(organism)) organism <- "Homo sapiens"
    context <- .pathway_score_context(
        object, altExp, assayName, database, pathwayIndex,
        match.arg(geneMapping), geneReference, geneIndex, geneReferenceVersion,
        geneReferenceLocalDir, organism, databaseVersion, match.arg(databaseSource),
        databaseLocalDir, match.arg(duplicateGenes), minPathSize, maxPathSize,
        inferOrganism = infer_org
    )
    coverage <- context$coverage
    keep <- coverage$eligible | (!removeNans & coverage$used_size == 0)
    selected <- coverage[keep, , drop = FALSE]
    if (!nrow(selected)) stop(
        "No pathways contain features from the selected assay within the size limits.",
        call. = FALSE
    )
    sets <- .pathway_sets_from_coverage(selected, eligibleOnly = FALSE)
    scores <- .pathway_score_matrix(context$expression, sets)
    target <- SingleCellExperiment::SingleCellExperiment(
        assays = list(pathwayScores = scores),
        rowData = S4Vectors::DataFrame(
            selected,
            row.names = selected$pathwayRampId
        )
    )
    S4Vectors::metadata(target)$pathway_mapping <- context$audit
    SingleCellExperiment::altExp(object, outputExperiment) <- target
    object
}


############################# PATHWAY HELPER FUNCTIONS ########################################

#' @noRd
get_analytes_db <- function(inputId, analytehaspathway, chemProps, pathway) {
    rampid <- unique(chemProps$ramp_id[which(chemProps$chem_source_id %in% unique(inputId))])
    #
    pathway_ids <- unique(analytehaspathway$pathwayRampId[which(analytehaspathway$rampId %in% rampid)])

    analytes_db <- lapply(pathway_ids, function(x) {
        content <- analytehaspathway$rampId[which(analytehaspathway$pathwayRampId == x)]
        content <- content[which(grepl(content, pattern = "RAMP_C"))]
        return(content)
    })
    analytes_db_name <- unlist(lapply(pathway_ids, function(x) {
        name <- pathway$pathwayName[which(pathway$pathwayRampId == x)]
        return(name)
    }))
    names(analytes_db) <- analytes_db_name
    return(analytes_db)
}
