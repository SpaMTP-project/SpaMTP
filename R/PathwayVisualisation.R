.lipidVariantRegex <- paste0(
    "\\b(LysoPC|LysoPE|LysoPS|LysoPI|LysoPA|LysoPG|HexCer|LacCer|",
    "LPC|LPE|LPS|LPI|LPA|LPG|Cer|DAG|TAG|MAG|PC|PE|PS|PI|PA|PG|CL|SM|CE|FA)",
    "\\(([0-9]|[dDtToOpP]-?[0-9])"
)

.collapseSynonymousPathways <- function(
    pathwayDf,
    coverage = attr(pathwayDf, "pathway_coverage", exact = TRUE),
    enrichment = attr(pathwayDf, "enrichment", exact = TRUE),
    analytehaspathway = NULL,
    pathwayTable = NULL
) {
    n <- nrow(pathwayDf)
    pathwayDf$duplicate_pathways <- rep(NA_character_, n)
    if (n <= 1L) {
        return(pathwayDf)
    }
    names_chr <- as.character(pathwayDf$pathway_name)
    names_chr[is.na(names_chr)] <- ""
    # Match explicit lipid-variant shorthand suffix tags (e.g., "CL(18:1/...)",
    # "LysoPC(16:0)") so non-lipid titles with "[A-Z]{2}(" stay untouched and
    # "LysoPC(...)" strips cleanly without leaving "Lyso".
    suffix_pos <- regexpr(.lipidVariantRegex, names_chr)
    has_suffix <- !is.na(suffix_pos) & suffix_pos > 1L
    stems <- trimws(ifelse(
        has_suffix,
        substr(names_chr, 1L, suffix_pos - 1L),
        names_chr
    ))

    # Build a canonical detected-member signature so distinct pathways are never
    # collapsed together. Fall back to enrichment coverage attributes (default
    # pathwayAllInfo = FALSE path) or database membership when list columns are
    # absent.
    id_cols <- intersect(c("metabolite_id_list", "gene_id_list"), names(pathwayDf))
    name_cols <- intersect(c("metabolite_name_list", "gene_name_list"), names(pathwayDf))
    member_cols <- if (length(id_cols)) id_cols else name_cols

    if (is.null(coverage) && is.list(enrichment) && is.data.frame(enrichment$coverage)) {
        coverage <- enrichment$coverage
    }

    member_sig <- rep("", n)
    cov_used_size <- rep(NA_character_, n)
    ahp_size <- rep(NA_character_, n)

    if (length(member_cols)) {
        norm_col <- function(col_vals) {
            vals <- as.character(col_vals)
            vals[is.na(vals)] <- ""
            vapply(strsplit(vals, ";", fixed = TRUE), function(parts) {
                parts <- trimws(parts)
                parts <- parts[nzchar(parts)]
                if (!length(parts)) "" else paste(sort(unique(parts)), collapse = "\r")
            }, character(1), USE.NAMES = FALSE)
        }
        col_sigs <- lapply(member_cols, function(col) norm_col(pathwayDf[[col]]))
        member_sig <- do.call(paste, c(col_sigs, sep = "\t"))
    } else if (is.data.frame(coverage) && "foreground_members" %in% names(coverage)) {
        cov_idx <- rep(NA_integer_, n)
        if ("pathwayRampId" %in% names(pathwayDf) && "pathwayRampId" %in% names(coverage)) {
            cov_idx <- match(
                as.character(pathwayDf$pathwayRampId),
                as.character(coverage$pathwayRampId)
            )
        }
        unmatched <- is.na(cov_idx)
        if (any(unmatched) && "pathway_id" %in% names(pathwayDf) && "sourceId" %in% names(coverage)) {
            cov_idx[unmatched] <- match(
                as.character(pathwayDf$pathway_id[unmatched]),
                as.character(coverage$sourceId)
            )
        }
        for (i in which(!is.na(cov_idx))) {
            ci <- cov_idx[[i]]
            fg <- sort(unique(as.character(unlist(coverage$foreground_members[[ci]]))))
            fg <- fg[!is.na(fg) & nzchar(fg)]
            if (length(fg)) {
                used <- if ("used_members" %in% names(coverage)) {
                    u <- sort(unique(as.character(unlist(coverage$used_members[[ci]]))))
                    u[!is.na(u) & nzchar(u)]
                } else {
                    character()
                }
                member_sig[[i]] <- paste(
                    paste(fg, collapse = "\r"),
                    paste(used, collapse = "\r"),
                    sep = "\t"
                )
            }
            if ("used_size" %in% names(coverage)) {
                cov_used_size[[i]] <- as.character(coverage$used_size[[ci]])
            }
        }
    } else if (!is.null(analytehaspathway) &&
        all(c("rampId", "pathwayRampId") %in% names(analytehaspathway))) {
        db_map <- split(
            as.character(analytehaspathway$rampId),
            as.character(analytehaspathway$pathwayRampId)
        )
        pids <- if ("pathwayRampId" %in% names(pathwayDf)) {
            as.character(pathwayDf$pathwayRampId)
        } else {
            rep(NA_character_, n)
        }
        miss_pid <- is.na(pids) | !nzchar(pids)
        if (any(miss_pid) && !is.null(pathwayTable) &&
            all(c("pathwayRampId", "sourceId") %in% names(pathwayTable)) &&
            "pathway_id" %in% names(pathwayDf)) {
            pids[miss_pid] <- as.character(pathwayTable$pathwayRampId[match(
                as.character(pathwayDf$pathway_id[miss_pid]),
                as.character(pathwayTable$sourceId)
            )])
        }
        fg_ids <- if (is.list(enrichment) && !is.null(enrichment$foreground_ids)) {
            as.character(enrichment$foreground_ids)
        } else {
            NULL
        }
        univ_ids <- if (is.list(enrichment) && !is.null(enrichment$universe_ids)) {
            as.character(enrichment$universe_ids)
        } else {
            NULL
        }
        for (i in which(!is.na(pids) & nzchar(pids))) {
            raw_set <- sort(unique(db_map[[pids[[i]]]]))
            raw_set <- raw_set[!is.na(raw_set) & nzchar(raw_set)]
            if (!length(raw_set)) next
            ahp_size[[i]] <- as.character(length(raw_set))
            if (!is.null(fg_ids)) {
                tested_set <- if (!is.null(univ_ids)) intersect(raw_set, univ_ids) else raw_set
                fg <- sort(intersect(tested_set, fg_ids))
                if (length(fg)) {
                    member_sig[[i]] <- paste(
                        paste(fg, collapse = "\r"),
                        paste(tested_set, collapse = "\r"),
                        sep = "\t"
                    )
                }
            } else {
                member_sig[[i]] <- paste0("db::", paste(raw_set, collapse = "\r"))
            }
        }
    }

    has_members <- nzchar(gsub("[\t\r]", "", member_sig))

    size_cols <- intersect(
        c("total_in_pathways", "used_size", "pathway_size", "database_size", "measured_size"),
        names(pathwayDf)
    )
    size_sig <- if (length(size_cols)) {
        do.call(paste, c(lapply(size_cols, function(col) as.character(pathwayDf[[col]])), sep = ":"))
    } else if (any(!is.na(cov_used_size))) {
        ifelse(is.na(cov_used_size), "", cov_used_size)
    } else if (any(!is.na(ahp_size))) {
        ifelse(is.na(ahp_size), "", ahp_size)
    } else {
        rep("", n)
    }

    p_num <- .parseNumeric(pathwayDf$p_val)
    p_sig <- ifelse(
        is.finite(p_num),
        formatC(signif(p_num, 12), digits = 12, format = "g"),
        "NA"
    )

    group_key <- paste0("row::", seq_len(n))
    collapsible <- has_suffix & nzchar(stems) & has_members
    if (any(collapsible)) {
        group_key[collapsible] <- paste(
            "stem",
            tolower(stems[collapsible]),
            member_sig[collapsible],
            as.character(pathwayDf$analytes_in_pathways[collapsible]),
            size_sig[collapsible],
            p_sig[collapsible],
            sep = "\x1f"
        )
    }

    groups <- split(seq_len(n), factor(group_key, levels = unique(group_key)))
    rows_out <- lapply(groups, function(idx) {
        if (length(idx) == 1L) {
            return(pathwayDf[idx, , drop = FALSE])
        }
        finite_p <- which(is.finite(p_num[idx]))
        best <- if (length(finite_p)) {
            idx[[finite_p[[which.min(p_num[idx[finite_p]])]]]]
        } else {
            idx[[1L]]
        }
        rep_row <- pathwayDf[best, , drop = FALSE]
        rep_row$pathway_name <- stems[[best]]
        rep_row$duplicate_pathways <- paste(
            as.character(pathwayDf$pathway_id[idx]),
            collapse = ", "
        )
        rep_row
    })
    out <- do.call(rbind, rows_out)
    rownames(out) <- NULL
    out
}

.pathwayJaccardMatrix <- function(pathwayIds, pathwayRampIds, pathwayTable, analytehaspathway) {
    n <- length(pathwayIds)
    membership <- split(
        as.character(analytehaspathway$rampId),
        as.character(analytehaspathway$pathwayRampId)
    )
    resolved_ids <- if (!is.null(pathwayRampIds)) {
        as.character(pathwayRampIds)
    } else {
        rep(NA_character_, n)
    }
    missing <- is.na(resolved_ids) | !nzchar(resolved_ids)
    if (any(missing)) {
        idx <- match(
            as.character(pathwayIds[missing]),
            as.character(pathwayTable$sourceId)
        )
        resolved_ids[missing] <- as.character(pathwayTable$pathwayRampId[idx])
    }
    sets <- lapply(resolved_ids, function(pid) {
        if (is.na(pid) || is.null(membership[[pid]])) {
            character()
        } else {
            unique(membership[[pid]])
        }
    })
    all_members <- unique(unlist(sets, use.names = FALSE))
    if (!length(all_members)) {
        jaccard <- matrix(0, nrow = n, ncol = n, dimnames = list(pathwayIds, pathwayIds))
        diag(jaccard) <- 1
        return(jaccard)
    }
    counts <- lengths(sets)
    inc <- Matrix::sparseMatrix(
        i = rep.int(seq_len(n), counts),
        j = match(unlist(sets, use.names = FALSE), all_members),
        x = 1,
        dims = c(n, length(all_members))
    )
    inter <- as.matrix(Matrix::tcrossprod(inc))
    denom <- outer(counts, counts, "+") - inter
    jaccard <- ifelse(denom > 0, inter / denom, 0)
    diag(jaccard) <- 1
    dimnames(jaccard) <- list(pathwayIds, pathwayIds)
    jaccard
}

#' Display Pathway Enrichment
#'
#' Displays foreground and measured pathway-member counts from
#' [fishersPathwayAnalysis()], with P values, available FDR values and
#' a dendrogram of pathway membership overlap.
#'
#' @param object A SpatialExperiment used for fishersPathwayAnalysis.
#' @param pathwayDf Dataframe containing the pathway enrichment results (output
#'   from SpaMTP::fishersPathwayAnalysis function).
#' @param altExp Primary (`NULL` or `"main"`) or alternative experiment name
#'   (default = `NULL` for the primary experiment).
#'   See [experimentAccess] for the experiment/matrix distinction.
#' @param assayName Expression assay name within the selected experiment
#'   (default = `"logcounts"`), read with `SummarizedExperiment::assay()`.
#'   See [experimentAccess] for the experiment/matrix distinction.
#' @param minN Positive integer specifying the minimum number of analytes required
#'   to be present in a pathway (default = 3).
#' @param pValThreshold The p-val cutoff to keep the pathways generated from
#'   fisher exact test (default = "0.1").
#' @param method Character string defining the statistical method used to
#'   calculate hclust (default = "ward.D2").
#' @param verbose Boolean indicating whether to show informative messages. If
#'   FALSE these messages will be suppressed (default = TRUE).
#' @param database Optional named list of database resources, normally created
#'   by [loadSpaMTPDatabase()].
#' @param databaseVersion SpaMTPdb/RaMP version used for pathway lookup.
#' @param databaseSource Database source; see [loadSpaMTPDatabase()].
#' @param databaseLocalDir Optional staged SpaMTPdb resource directory.
#' @inheritParams plotRegionalPathways
#' @param textSize Base text size in points (default 11).
#' @param ... The arguments pass to stats::hclust
#'
#' @return A combined gg, ggplot object with pathway and dendrogram
#' @export
#'
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' enrichment <- fishersPathwayAnalysis(list(metabolites = c("RAMP_C_1", "RAMP_C_2")),
#'     universe = list(metabolites = paste0("RAMP_C_", 1:3)),
#'     database = spamtp_example$database, minPathSize = 1,
#'     pathwayAllInfo = TRUE, verbose = FALSE
#' )
#' visualisePathways(spe, enrichment,
#'     altExp = NULL, minN = 1,
#'     pValThreshold = 1, database = spamtp_example$database, verbose = FALSE
#' )
visualisePathways <- function(
    object,
    pathwayDf,
    altExp = NULL,
    assayName = "logcounts",
    minN = 3,
    pValThreshold = 0.1,
    method = "ward.D2",
    verbose = TRUE,
    database = NULL,
    databaseVersion = "latest",
    databaseSource = c("auto", "spamtpdb"),
    databaseLocalDir = NULL,
    labelWidth = 32,
    textSize = 11,
    ...
) {
    .checkDots(
        ...,
        allowed = setdiff(names(formals(stats::hclust)), c("d", "method")),
        fn = "visualisePathways",
        formalNames = names(formals(visualisePathways))
    )
    if (!is.null(labelWidth) && (length(labelWidth) != 1L ||
        !is.numeric(labelWidth) || !is.finite(labelWidth) || labelWidth < 1)) {
        stop("labelWidth must be NULL or a positive number.", call. = FALSE)
    }
    if (!is.numeric(textSize) || length(textSize) != 1L ||
        !is.finite(textSize) || textSize <= 0) {
        stop("textSize must be a positive number.", call. = FALSE)
    }
    no_pathways_plot <- function(reason) {
        verbose_message(messageText = reason, verbose = verbose)
        ggplot2::ggplot() +
            ggplot2::annotate(
                "text",
                x = 0,
                y = 0,
                label = reason,
                size = 5
            ) +
            ggplot2::xlim(-1, 1) +
            ggplot2::ylim(-1, 1) +
            ggplot2::labs(title = "No pathways to visualise") +
            ggplot2::theme_void()
    }

    if (!is.numeric(minN) || length(minN) != 1L || !is.finite(minN) ||
        minN < 1 || minN != floor(minN)) {
        stop("minN must be a positive integer.", call. = FALSE)
    }
    cov_attr <- attr(pathwayDf, "pathway_coverage", exact = TRUE)
    enr_attr <- attr(pathwayDf, "enrichment", exact = TRUE)
    pathwayDf <- pathwayDf[which(pathwayDf$analytes_in_pathways >= minN), , drop = FALSE]
    if (nrow(pathwayDf) == 0L) {
        return(no_pathways_plot(
            paste0(
                "No pathways contain at least ",
                minN,
                " detected analytes."
            )
        ))
    }

    databaseSource <- match.arg(databaseSource)
    database_resources <- NULL
    has_member_cols <- any(c(
        "metabolite_id_list", "gene_id_list",
        "metabolite_name_list", "gene_name_list"
    ) %in% names(pathwayDf))
    has_cov_info <- is.data.frame(cov_attr) ||
        (is.list(enr_attr) && is.data.frame(enr_attr$coverage))
    needs_db_for_collapse <- !has_member_cols && !has_cov_info &&
        nrow(pathwayDf) > 1L &&
        sum(regexpr(.lipidVariantRegex, as.character(pathwayDf$pathway_name)) > 1L, na.rm = TRUE) >= 2L
    if (needs_db_for_collapse) {
        database_resources <- tryCatch(
            .spamtp_db_bundle(
                c("analytehaspathway", "pathway"),
                database = database,
                version = databaseVersion,
                source = databaseSource,
                localDir = databaseLocalDir
            ),
            error = function(e) NULL
        )
    }

    verbose_message(
        messageText = "Reducing synonymous pathways",
        verbose = verbose
    )
    merged_pathways <- .collapseSynonymousPathways(
        pathwayDf,
        coverage = cov_attr,
        enrichment = enr_attr,
        analytehaspathway = database_resources$analytehaspathway,
        pathwayTable = database_resources$pathway
    )
    p_vals_num <- .parseNumeric(merged_pathways$p_val)
    merged_pathways <- merged_pathways[
        is.finite(p_vals_num) & p_vals_num <= as.numeric(pValThreshold), ,
        drop = FALSE
    ]

    if (nrow(merged_pathways) == 0L) {
        return(no_pathways_plot(
            paste0(
                "No pathways passed the p-value threshold (",
                pValThreshold,
                ")."
            )
        ))
    }

    if (nrow(merged_pathways) > 1L) {
        if (is.null(database_resources)) {
            database_resources <- .spamtp_db_bundle(
                c("analytehaspathway", "pathway"),
                database = database,
                version = databaseVersion,
                source = databaseSource,
                localDir = databaseLocalDir
            )
        }
        analytehaspathway <- database_resources$analytehaspathway
        pathway <- database_resources$pathway

        # Adding the dendrogram
        jaccard_matrix <- .pathwayJaccardMatrix(
            pathwayIds = merged_pathways$pathway_id,
            pathwayRampIds = if ("pathwayRampId" %in% names(merged_pathways)) {
                merged_pathways$pathwayRampId
            } else {
                NULL
            },
            pathwayTable = pathway,
            analytehaspathway = analytehaspathway
        )

        # Generate a dendrogram
        clustering <- hclust(as.dist(1 - jaccard_matrix), method = method, ...)
        merged_pathways <- merged_pathways[clustering$order, , drop = FALSE]
    }

    ids <- as.character(merged_pathways$pathway_id)
    display_names <- if (is.null(labelWidth)) {
        merged_pathways$pathway_name
    } else {
        stringr::str_wrap(merged_pathways$pathway_name, width = labelWidth)
    }
    display_labels <- paste0(display_names, "\n", ids)
    merged_pathways$.pathway <- factor(ids, levels = ids)
    merged_pathways$.statistics <- paste0(
        "P = ", format.pval(merged_pathways$p_val, digits = 2, eps = 0)
    )
    if ("fdr" %in% names(merged_pathways)) {
        merged_pathways$.statistics <- paste0(
            merged_pathways$.statistics, "\nFDR = ",
            format.pval(merged_pathways$fdr, digits = 2, eps = 0)
        )
    }
    max_count <- max(merged_pathways$total_in_pathways)
    gg_bar1 <- ggplot2::ggplot(
        merged_pathways, ggplot2::aes(x = .data$.pathway)
    ) +
        ggplot2::geom_col(
            ggplot2::aes(y = .data$total_in_pathways,
                fill = "Measured members"),
            colour = "#9daab3", width = 0.6
        ) +
        ggplot2::geom_col(
            ggplot2::aes(y = .data$analytes_in_pathways,
                fill = "Selected members"),
            width = 0.6
        ) +
        ggplot2::geom_text(
            ggplot2::aes(y = max_count * 1.08, label = .data$.statistics),
            hjust = 0, size = textSize * 0.8 / ggplot2::.pt, lineheight = 1.1
        ) +
        ggplot2::scale_fill_manual(
            values = c("Selected members" = "#287ca3",
                "Measured members" = "#edf1f4"),
            breaks = c("Selected members", "Measured members"),
            name = NULL
        ) +
        ggplot2::scale_x_discrete(limits = ids, labels = display_labels,
            expand = ggplot2::expansion(add = 0.6)) +
        ggplot2::coord_flip() +
        ggplot2::labs(y = "Pathway members", x = NULL) +
        ggplot2::theme_minimal(base_size = textSize) +
        ggplot2::theme(
            legend.position = "bottom",
            legend.text = ggplot2::element_text(
                size = textSize * 0.85, margin = ggplot2::margin(r = 8)
            ),
            axis.text.y = ggplot2::element_text(
                size = textSize * 0.85, lineheight = 1.05
            ),
            plot.margin = ggplot2::margin(8, 12, 8, 12),
            panel.grid.major.y = ggplot2::element_blank(),
            panel.grid.minor = ggplot2::element_blank()
        )

    # Get the raster illustration for each pathway
    image_raster <- vector("list", nrow(merged_pathways))
    verbose_message(
        messageText = "Generating spatial pathway images ... ", verbose = verbose
    )
    pb <- .progressBar(nrow(merged_pathways), verbose)
    mass_matrix <- coords <- NULL
    for (z in seq_len(nrow(merged_pathways))) {
        if (!"adduct_info" %in% names(merged_pathways) ||
            is.na(merged_pathways$adduct_info[z]) ||
            !nzchar(merged_pathways$adduct_info[z])) {
            .progressTick(pb, z)
            next
        }
        if (is.null(mass_matrix)) {
            mass_matrix <- Matrix::t(.assayData(object, altExp, assayName))
            coords <- .nativeCoordinates(object, requireNames = FALSE)
        }
        mzs <- paste0("mz-", stringr::str_extract_all(
            merged_pathways$adduct_info[z], "\\d+\\.\\d+"
        )[[1]])
        mat_ind <- which(colnames(mass_matrix) %in% mzs)
        if (length(mat_ind)) {
            image_raster[z] <- list(.pathwayFeatureRaster(
                mass_matrix[, mat_ind, drop = FALSE], coords
            ))
        }
        .progressTick(pb, z)
    }
    .progressDone(pb)
    if (length(image_raster) > 0) {
        for (k in seq_along(image_raster)) {
            if (!is.null(image_raster[[k]])) {
                gg_bar1 <- gg_bar1 + ggplot2::annotation_custom(
                    grid::rasterGrob(
                        image_raster[[k]],
                        width = grid::unit(1, "npc"),
                        height = grid::unit(1, "npc")
                    ),
                    xmin = k - 0.5,
                    xmax = k + 0.5,
                    ymin = -0.25 * max_count,
                    ymax = -0.02 * max_count
                )
            }
        }
    }
    count_breaks <- unique(round(pretty(c(0, max_count), n = 4)))
    gg_bar1 <- gg_bar1 + ggplot2::scale_y_continuous(
        limits = c(if (any(lengths(image_raster))) -0.25 * max_count else 0,
            max_count * 1.65),
        breaks = count_breaks[count_breaks >= 0 & count_breaks <= max_count],
        expand = ggplot2::expansion(mult = c(0.02, 0.02))
    )
    # gg_bar1

    if (nrow(merged_pathways) == 1L) {
        verbose_message(
            messageText = "\nOnly one pathway passed filtering; returning the pathway plot without a dendrogram.",
            verbose = verbose
        )
        return(gg_bar1)
    }

    hc <- as.dendrogram(clustering)
    segment_hc <- with(
        ggdendro::segment(ggdendro::dendro_data(hc)),
        data.frame(
            x = y,
            y = x,
            xend = yend,
            yend = xend
        )
    )
    pos_table <- with(
        ggdendro::dendro_data(hc)$labels,
        data.frame(
            y_center = x,
            gene = as.character(label),
            height = 1
        )
    )
    axis_limits <- with(
        pos_table,
        c(min(y_center - 0.5 * height), max(y_center + 0.5 * height))
    ) + 0.1 * c(-1, 1)

    max_height <- max(segment_hc$x, segment_hc$xend)
    tree_breaks <- if (max_height > 0) c(0, max_height / 2, max_height) else 0
    plt_dendr <- ggplot2::ggplot(segment_hc) +
        ggplot2::geom_segment(ggplot2::aes(
            x = .data$x,
            y = .data$y,
            xend = .data$xend,
            yend = .data$yend
        )) +
        ggplot2::scale_x_continuous(
            expand = ggplot2::expansion(mult = 0.05),
            breaks = tree_breaks,
            labels = function(x) format(round(x, 2), trim = TRUE),
            limits = c(0, if (max_height > 0) max_height else 1)
        ) +
        ggplot2::scale_y_continuous(
            expand = c(0, 0),
            breaks = pos_table$y_center,
            labels = pos_table$gene,
            limits = axis_limits,
            position = "right"
        ) +
        ggplot2::labs(
            x = "Clustering\nheight", y = NULL
        ) +
        ggplot2::theme_minimal(base_size = textSize) +
        ggplot2::theme(
            panel.grid = ggplot2::element_blank(),
            axis.text.y = ggplot2::element_blank(),
            axis.text.x = ggplot2::element_text(size = textSize * 0.8),
            plot.margin = ggplot2::margin(8, 12, 8, 8)
        )

    legend <- cowplot::get_legend(gg_bar1)
    combined_plot <- cowplot::plot_grid(
        gg_bar1 + ggplot2::theme(legend.position = "none"),
        plt_dendr,
        align = "h", axis = "tb", rel_widths = c(5, 1)
    )
    combined_plot <- cowplot::plot_grid(
        combined_plot, legend, ncol = 1,
        rel_heights = c(1, 0.12)
    )
    verbose_message(messageText = "\nDone", verbose = verbose)
    # Show the plot
    return(combined_plot)
}


#' Plot significantly enriched pathways per region
#'
#' Visualisation of Set Enrichment Analysis Results from
#' `SpaMTP::findRegionalPathways()`.
#'
#' @param regpathway A dataframe generated by the
#'   `SpaMTP::findRegionalPathways()` function, containing identified regional
#'   pathways.
#' @param identColumn A character string specifying the column name of the
#'   `regpathway` dataframe containing the idents or clusters to compare
#'   (default = "Cluster_id").
#' @param selectedPathways A character vector specifying the names or IDs of
#'   pathways to be included in the analysis (e.g., `c("Amino acid metabolism",
#'   "WP1902", "Aspartate and asparagine metabolism")`). This argument is not
#'   case-sensitive (default = NULL).
#' @param sigCutoff Within-family BH-adjusted P-value cutoff for the point
#'   outline. NULL uses 0.05. Display selection does not recompute adjustment.
#' @param numDisplay An integer specifying the number of pathways to display in
#'   the plot. If set to null will plot the smaller of either 10 pathways or the
#'   number of unique pathways provided in 'regpathway' (default = NULL).
#' @param textSize Base text size in points. NULL uses 11 points. Pathway
#'   labels and legend entries use a slightly smaller size.
#' @param database Optional named list of database resources, normally created
#'   by [loadSpaMTPDatabase()].
#' @param databaseVersion SpaMTPdb/RaMP version used for pathway lookup.
#' @param databaseSource Database source; see [loadSpaMTPDatabase()].
#' @param databaseLocalDir Optional staged SpaMTPdb resource directory.
#' @param labelWidth Maximum target line width for pathway names, in
#'   characters.
#'   Defaults to 32. NULL keeps names on one line. Stable pathway identifiers
#'   are displayed on a separate line in either case.
#'
#' @return A `ggplot` object representing the set enrichment analysis results.
#' @export
#'
#' @examples
#' data(spamtp_example)
#' db <- spamtp_example$database
#' regional <- data.frame(
#'     pathwayRampId = c("P1", "P2", "P3"),
#'     pathwayName = db$pathway$pathwayName, Cluster_id = "left",
#'     NES = c(1.5, -1.2, 0.6), pval = c(0.01, 0.05, 0.3),
#'     padj = c(0.03, 0.075, 0.3), size = c(4, 4, 3)
#' )
#' plotRegionalPathways(regional, database = db)
plotRegionalPathways <- function(
    regpathway,
    identColumn = "Cluster_id",
    selectedPathways = NULL,
    sigCutoff = NULL,
    numDisplay = NULL,
    textSize = NULL,
    database = NULL,
    databaseVersion = "latest",
    databaseSource = c("auto", "spamtpdb"),
    databaseLocalDir = NULL,
    labelWidth = 32
) {
    if (!is.null(labelWidth) && (length(labelWidth) != 1L ||
        !is.numeric(labelWidth) || !is.finite(labelWidth) || labelWidth < 1)) {
        stop("labelWidth must be NULL or a positive number.", call. = FALSE)
    }

    required <- c(
        "pathwayRampId",
        "pathwayName",
        identColumn,
        "NES",
        "size",
        "padj"
    )
    if (!all(required %in% names(regpathway))) {
        stop(
            "Regional pathway plots require pathwayRampId, pathwayName, NES, size, padj and the region column.",
            call. = FALSE
        )
    }
    if (!nrow(regpathway)) stop("No pathways to plot.", call. = FALSE)
    coverage_attr <- attr(regpathway, "pathway_coverage", exact = TRUE)
    regpathway <- .asDataFrameInput(regpathway)
    regpathway$pathwayRampId <- as.character(regpathway$pathwayRampId)
    if (!is.null(selectedPathways)) {
        keep <- regpathway$pathwayRampId %in% selectedPathways |
            regpathway$pathwayName %in% selectedPathways
        if ("sourceId" %in% names(regpathway)) {
            keep <- keep | regpathway$sourceId %in% selectedPathways
        }
        regpathway <- regpathway[keep, , drop = FALSE]
        if (!nrow(regpathway)) stop("No selected pathways were found.", call. = FALSE)
    }
    importance <- tapply(
        abs(regpathway$NES),
        regpathway$pathwayRampId,
        function(z) max(z, na.rm = TRUE)
    )
    ids <- head(
        names(sort(importance, decreasing = TRUE)),
        numDisplay %||% 10L
    )
    if (!length(ids)) stop(
        "No selected pathways have estimable enrichment scores.",
        call. = FALSE
    )
    databaseSource <- match.arg(databaseSource)
    resources <- tryCatch(
        .spamtp_db_bundle(
            c("analytehaspathway", "pathway"),
            database = database,
            version = databaseVersion,
            source = databaseSource,
            localDir = databaseLocalDir
        ),
        error = function(e) {
            if (is.null(database) && !is.null(coverage_attr)) {
                return(NULL)
            }
            stop(e)
        }
    )
    membership <- if (!is.null(resources)) {
        split(
            as.character(resources$analytehaspathway$rampId),
            as.character(resources$analytehaspathway$pathwayRampId)
        )
    } else {
        list()
    }
    missing_ids <- setdiff(ids, names(membership))
    if (length(missing_ids) && is.null(database) && !is.null(coverage_attr)) {
        cov_tables <- if (is.data.frame(coverage_attr)) {
            list(coverage_attr)
        } else if (is.list(coverage_attr)) {
            Filter(is.data.frame, coverage_attr)
        } else {
            list()
        }
        for (tbl in cov_tables) {
            if (all(c("pathwayRampId", "database_members") %in% names(tbl))) {
                hits <- which(as.character(tbl$pathwayRampId) %in% missing_ids)
                for (h in hits) {
                    pid <- as.character(tbl$pathwayRampId[[h]])
                    membership[[pid]] <- unique(c(
                        membership[[pid]],
                        as.character(unlist(tbl$database_members[[h]]))
                    ))
                }
            }
        }
    }
    sets <- lapply(ids, function(id) unique(membership[[id]]))
    distance <- matrix(0, length(ids), length(ids), dimnames = list(ids, ids))
    if (length(ids) > 1L) {
        for (i in seq_len(length(ids) - 1L)) {
            for (j in (i + 1L):length(ids)) {
                total <- length(union(sets[[i]], sets[[j]]))
                distance[i, j] <- distance[j, i] <- if (total) 1 - length(intersect(sets[[i]], sets[[j]])) / total else 1
            }
        }
    }
    ordering <- if (length(ids) > 1L) ids[stats::hclust(stats::as.dist(distance), method = "average")$order] else ids
    d <- regpathway[regpathway$pathwayRampId %in% ids, , drop = FALSE]
    display_names <- if (is.null(labelWidth)) {
        d$pathwayName
    } else {
        stringr::str_wrap(d$pathwayName, width = labelWidth)
    }
    labels <- stats::setNames(
        paste0(display_names, "\n", d$pathwayRampId),
        d$pathwayRampId
    )
    d$.pathway <- factor(d$pathwayRampId, levels = rev(ordering))
    d$.region <- as.character(d[[identColumn]])
    d$.FDR <- factor(ifelse(
        !is.na(d$padj) & d$padj <= (sigCutoff %||% .05),
        "Within-family BH FDR",
        "Above cutoff / unavailable"
    ))
    limit <- max(abs(d$NES), na.rm = TRUE)
    p <- ggplot2::ggplot(d, ggplot2::aes(.data$.region, .data$.pathway)) +
        ggplot2::geom_point(
            ggplot2::aes(
                fill = .data$NES,
                size = .data$size,
                colour = .data$.FDR
            ),
            shape = 21, stroke = 0.8, show.legend = TRUE
        ) +
        ggplot2::scale_fill_gradient2(
            low = "#3b5b92",
            mid = "#f7f7f3",
            high = "#b73e45",
            limits = c(-limit, limit)
        ) +
        ggplot2::scale_colour_manual(
            values = c(
                "Within-family BH FDR" = "#132f40",
                "Above cutoff / unavailable" = "#d0d7dc"
            ),
            limits = c("Within-family BH FDR", "Above cutoff / unavailable"),
            labels = c(
                paste0("BH-adjusted P <= ", sigCutoff %||% .05),
                "Above cutoff /\nunavailable"
            )
        ) +
        ggplot2::scale_size_area(max_size = 5.5) +
        ggplot2::scale_y_discrete(labels = labels[rev(ordering)]) +
        ggplot2::labs(
            x = identColumn, y = NULL, fill = "NES", size = "Tested members", colour = "Outline",
            subtitle = "Pathways ordered by membership overlap"
        ) +
        ggplot2::guides(
            fill = ggplot2::guide_colourbar(order = 1),
            size = ggplot2::guide_legend(order = 2),
            colour = ggplot2::guide_legend(
                order = 3,
                override.aes = list(size = 3.5, fill = "white")
            )
        ) +
        ggplot2::theme_minimal(base_size = textSize %||% 11) +
        ggplot2::theme(
            axis.text.x = ggplot2::element_text(angle = 35, hjust = 1),
            axis.text.y = ggplot2::element_text(
                size = ggplot2::rel(.85),
                lineheight = 1.05
            ),
            legend.position = "right", legend.box = "vertical",
            legend.text = ggplot2::element_text(size = ggplot2::rel(.85)),
            panel.grid.minor = ggplot2::element_blank(),
            plot.margin = ggplot2::margin(12, 12, 12, 12)
        )
    attr(p, "pathway_distance") <- distance
    attr(p, "selected_pathways") <- ids
    attr(p, "significance_column") <- "padj"
    p
}

# Use up to three principal components; one feature produces a grayscale image.
# Empty grid locations are transparent, so irregular samples retain their shape.
.pathwayFeatureRaster <- function(values, coords) {
    values <- as.matrix(values)
    if (!ncol(values) || !nrow(values)) return(NULL)
    if (!.allFiniteAssay(values)) stop("Pathway intensities must be finite.", call. = FALSE)
    rank <- min(3L, ncol(values), max(1L, nrow(values) - 1L))
    components <- if (nrow(values) > 1L) {
        stats::prcomp(values, rank. = rank)$x[, seq_len(rank), drop = FALSE]
    } else matrix(0, nrow = 1L, ncol = rank)
    scaled <- apply(components, 2, function(x) {
        span <- diff(range(x))
        if (span == 0) rep(0.5, length(x)) else (x - min(x)) / span
    })
    scaled <- matrix(scaled, nrow = nrow(values), ncol = rank)
    channels <- scaled[, rep(seq_len(rank), length.out = 3L), drop = FALSE]
    x <- match(coords$x, sort(unique(coords$x)))
    y <- match(coords$y, sort(unique(coords$y), decreasing = TRUE))
    pixels <- matrix("transparent", nrow = max(y), ncol = max(x))
    pixels[cbind(y, x)] <- grDevices::rgb(channels[, 1], channels[, 2], channels[, 3])
    as.raster(pixels)
}
