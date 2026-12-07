#### SpaMTP Lipid Simplifier Functions #################################################################################################################################################################################

#' Uses common lipid nomenclature to simplify lipid annotations
#'
#' Based on `rgoslin`, this function simplifies lipid annotations into more
#' general terms, groups, and classes. It parses unique non-empty lipid names
#' once, skips missing or `"No Annotation"` entries, and preserves
#' `S4Vectors::DataFrame` inputs.
#'
#' @param data A `data.frame`, `data.table`, or `S4Vectors::DataFrame`
#'   containing a column with lipid annotations.
#' @param annotationColumn Character string matching the column name containing
#'   the lipid annotations in `data` (default = `"all_IsomerNames"`).
#' @param grammar Optional character string restricting parsing to a single
#'   `rgoslin` grammar (see [rgoslin::listAvailableGrammars()]). The default
#'   `NULL` tries all available grammars automatically.
#' @param lipidInfo Character string defining what level of information to
#'   return for each lipid: `"simple"` (default) returns `Lipid.Maps.Category`,
#'   `Lipid.Maps.Main.Class`, `Species.Name`, and `Species.Name.Simple`;
#'   `"all"` returns all columns produced by [rgoslin::parseLipidNames()] plus
#'   `Species.Name.Simple`.
#' @param overwrite Logical; replace existing output columns in `data` if they
#'   are already present (default = `FALSE`).
#' @param verbose Logical; allow parser diagnostic messages (default = `TRUE`).
#' @param ... Unused; included to emit migration hints for deprecated argument
#'   names.
#'
#' @return A `data.frame` (or `S4Vectors::DataFrame` if `data` was one) with
#'   additional columns containing simplified lipid nomenclature.
#' @export
#'
#' @examples
#' lipids <- data.frame(all_IsomerNames = c("PC 16:0/18:1", "PE 18:0/20:4"))
#' if (requireNamespace("rgoslin", quietly = TRUE)) {
#'     refineLipids(lipids, verbose = FALSE)
#' }
refineLipids <- function(
    data,
    annotationColumn = "all_IsomerNames",
    grammar = NULL,
    lipidInfo = c("simple", "all"),
    overwrite = FALSE,
    verbose = TRUE,
    ...
) {
    .checkDots(
        ...,
        fn = "refineLipids",
        formalNames = c(
            "data", "annotationColumn", "grammar",
            "lipidInfo", "overwrite", "verbose"
        )
    )
    .requireSuggested("rgoslin")
    if (!.isTabular(data)) {
        stop(
            "data must be a data.frame, data.table, or S4Vectors::DataFrame.",
            call. = FALSE
        )
    }
    if (!is.character(annotationColumn) || length(annotationColumn) != 1L ||
        is.na(annotationColumn) || !nzchar(annotationColumn)) {
        stop(
            "annotationColumn must be a single non-empty column name.",
            call. = FALSE
        )
    }
    if (!annotationColumn %in% colnames(data)) {
        stop(
            "Column '", annotationColumn, "' was not found in data.",
            call. = FALSE
        )
    }
    if (!is.null(grammar)) {
        if (!is.character(grammar) || length(grammar) != 1L ||
            is.na(grammar) || !nzchar(grammar)) {
            stop(
                "grammar must be NULL or a single non-empty rgoslin grammar name.",
                call. = FALSE
            )
        }
        available <- rgoslin::listAvailableGrammars()
        if (!grammar %in% available) {
            stop(
                "Unknown rgoslin grammar '", grammar, "'. Choose NULL or one of: ",
                paste(available, collapse = ", "), ".",
                call. = FALSE
            )
        }
    }
    lipidInfo <- match.arg(lipidInfo)
    if (!is.logical(overwrite) || length(overwrite) != 1L || is.na(overwrite)) {
        stop("overwrite must be TRUE or FALSE.", call. = FALSE)
    }
    if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose)) {
        stop("verbose must be TRUE or FALSE.", call. = FALSE)
    }

    was_s4_df <- methods::is(data, "DataFrame")
    s4_rownames <- if (was_s4_df) rownames(data) else NULL
    df <- .asDataFrameInput(data)
    simple_columns <- c(
        "Lipid.Maps.Category", "Lipid.Maps.Main.Class",
        "Species.Name", "Species.Name.Simple"
    )
    if (lipidInfo == "simple" && !isTRUE(overwrite)) {
        existing <- intersect(simple_columns, colnames(df))
        if (length(existing)) {
            stop(
                "Output column(s) already exist in data: ",
                paste(existing, collapse = ", "),
                ". Set overwrite = TRUE to replace them.",
                call. = FALSE
            )
        }
    }

    split_pattern <- paste0(
        ";\\s+|;(?=[A-Za-z][A-Za-z0-9_-]*(?:\\s+|\\()[OPrdte-]*[0-9]+:[0-9]+)"
    )
    raw_values <- as.character(df[[annotationColumn]])
    row_tokens <- lapply(raw_values, function(val) {
        if (is.na(val) || !nzchar(trimws(val))) {
            return(character())
        }
        tokens <- trimws(strsplit(val, split_pattern, perl = TRUE)[[1]])
        unique(tokens[nzchar(tokens) & tokens != "No Annotation"])
    })
    unique_names <- unique(unlist(row_tokens, use.names = FALSE))

    parse_once <- function(names_vec) {
        if (isTRUE(verbose)) {
            rgoslin::parseLipidNames(names_vec, grammar = grammar)
        } else {
            out <- NULL
            utils::capture.output(
                out <- withCallingHandlers(
                    rgoslin::parseLipidNames(names_vec, grammar = grammar),
                    message = function(cnd) invokeRestart("muffleMessage")
                ),
                type = "output"
            )
            out
        }
    }

    parsed <- NULL
    if (length(unique_names)) {
        parsed <- parse_once(unique_names)
        not_parseable <- is.na(parsed$Grammar) | parsed$Grammar == "NOT_PARSEABLE"
        if (all(c("Lipid.Maps.Main.Class", "Total.C", "Total.DB") %in% colnames(parsed))) {
            valid_species <- !not_parseable &
                !is.na(parsed$Lipid.Maps.Main.Class) &
                !is.na(parsed$Total.C) & !is.na(parsed$Total.DB)
            parsed$Species.Name.Simple <- ifelse(
                valid_species,
                paste0(
                    parsed$Lipid.Maps.Main.Class, "(",
                    parsed$Total.C, ":", parsed$Total.DB, ")"
                ),
                NA_character_
            )
        } else {
            parsed$Species.Name.Simple <- rep(NA_character_, nrow(parsed))
        }
        if (lipidInfo == "all") {
            if ("Lipid.Maps.Main.Class" %in% colnames(parsed)) {
                add_information <- c(
                    setdiff(colnames(parsed), "Species.Name.Simple"),
                    "Species.Name.Simple"
                )
            } else {
                schema_df <- rgoslin::parseLipidNames("PC 16:0/18:1")
                add_information <- unique(c(
                    colnames(schema_df),
                    setdiff(colnames(parsed), "Species.Name.Simple"),
                    "Species.Name.Simple"
                ))
            }
        } else {
            add_information <- simple_columns
        }
    } else if (lipidInfo == "all") {
        schema_df <- rgoslin::parseLipidNames("PC 16:0/18:1")
        add_information <- c(colnames(schema_df), "Species.Name.Simple")
    } else {
        add_information <- simple_columns
    }

    if (!isTRUE(overwrite)) {
        existing <- intersect(add_information, colnames(df))
        if (length(existing)) {
            stop(
                "Output column(s) already exist in data: ",
                paste(existing, collapse = ", "),
                ". Set overwrite = TRUE to replace them.",
                call. = FALSE
            )
        }
    }

    n_rows <- nrow(df)
    if (!length(unique_names) || !n_rows) {
        for (col in add_information) {
            df[[col]] <- rep(NA_character_, n_rows)
        }
    } else {
        valid_lookup <- stats::setNames(seq_along(unique_names), unique_names)
        parsed_valid <- !is.na(parsed$Grammar) & parsed$Grammar != "NOT_PARSEABLE"
        row_idx <- lapply(row_tokens, function(toks) {
            if (!length(toks)) {
                return(integer())
            }
            idx <- unname(valid_lookup[toks])
            idx[!is.na(idx) & parsed_valid[idx]]
        })
        for (col in add_information) {
            col_vals <- if (col %in% colnames(parsed)) {
                as.character(parsed[[col]])
            } else {
                rep(NA_character_, nrow(parsed))
            }
            df[[col]] <- vapply(row_idx, function(idx) {
                if (!length(idx)) {
                    return(NA_character_)
                }
                vals <- unique(col_vals[idx])
                vals <- vals[!is.na(vals) & nzchar(trimws(vals))]
                if (!length(vals)) NA_character_ else paste(vals, collapse = "; ")
            }, character(1))
        }
    }

    if (was_s4_df) {
        out <- S4Vectors::DataFrame(df, check.names = FALSE)
        rownames(out) <- s4_rownames
        return(out)
    }
    df
}
