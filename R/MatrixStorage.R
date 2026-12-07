# Matrix storage and tabular-input helpers for import and preprocessing.
#
# MSI intensity matrices are often nearly dense, so a dgCMatrix can cost more
# memory than a plain matrix: it stores an 8-byte value plus a 4-byte row index
# for every nonzero entry. Results are therefore kept sparse only while at most
# half of their entries are nonzero. Import can also compact a dense input;
# preprocessing preserves its input representation unless sparse storage is
# wasteful. DelayedArray input stays delayed.

.isDelayed <- function(x) methods::is(x, "DelayedArray")

.isTabular <- function(x) is.data.frame(x) || methods::is(x, "DataFrame")

.asDataFrameInput <- function(x) {
    if (methods::is(x, "DataFrame")) {
        return(as.data.frame(x, optional = TRUE))
    }
    x
}

.compactAssay <- function(x, maxDensity = 0.5, sparsify = FALSE) {
    if (.isDelayed(x) || !length(x)) {
        return(x)
    }
    sparse <- methods::is(x, "sparseMatrix")
    if (!sparse && !sparsify) {
        return(x)
    }
    # Missing entries also occupy space in a sparse matrix.
    density <- Matrix::nnzero(x, na.counted = TRUE) /
        prod(as.numeric(dim(x)))
    if (density > maxDensity) {
        return(if (sparse) as.matrix(x) else x)
    }
    if (sparse) x else methods::as(
        methods::as(x, "CsparseMatrix"), "generalMatrix"
    )
}

# Divide each column by one factor without densifying sparse input.
.divideColumns <- function(x, factors) {
    if (.isDelayed(x)) {
        return(DelayedArray::sweep(x, 2L, factors, "/"))
    }
    if (methods::is(x, "sparseMatrix")) {
        return(x %*% Matrix::Diagonal(x = 1 / factors))
    }
    x / rep(factors, each = nrow(x))
}

.columnTotals <- function(x) {
    if (.isDelayed(x)) DelayedArray::colSums(x) else Matrix::colSums(x)
}

# Check finiteness without materialising sparse zeros or full DelayedArrays.
.allFiniteAssay <- function(x) {
    if (.isDelayed(x)) {
        checks <- DelayedArray::blockApply(
            x,
            function(block) !anyNA(block) && !any(is.infinite(block)),
            grid = DelayedArray::defaultAutoGrid(x)
        )
        return(all(unlist(checks, use.names = FALSE)))
    }
    if (methods::is(x, "sparseMatrix")) {
        return(!anyNA(x) && !any(is.infinite(x)))
    }
    all(is.finite(x))
}

# Check non-negativity without materialising sparse zeros or full DelayedArrays.
.allNonNegativeAssay <- function(x) {
    if (.isDelayed(x)) {
        checks <- DelayedArray::blockApply(
            x,
            function(block) !any(block < 0, na.rm = TRUE),
            grid = DelayedArray::defaultAutoGrid(x)
        )
        return(all(unlist(checks, use.names = FALSE)))
    }
    if (methods::is(x, "sparseMatrix")) {
        return(!any(x < 0, na.rm = TRUE))
    }
    all(x >= 0, na.rm = TRUE)
}

# Classify an assay's measurement scale ("linear", "log", "scaled", or "unknown")
# by combining standardized name patterns with a bounded empirical value check
# that never densifies full sparse or DelayedArray matrices.
.classifyAssayScale <- function(x = NULL, assayName = NULL) {
    name_scale <- "unknown"
    label <- if (is.character(assayName) && length(assayName) == 1L && !is.na(assayName)) {
        trimws(assayName)
    } else {
        ""
    }
    if (nzchar(label)) {
        nm <- tolower(label)
        if (grepl("(^|[._-])(scaled|scale\\.data|zscore|z_score)($|[._-])", nm)) {
            name_scale <- "scaled"
        } else if (grepl("^log", nm) ||
            grepl("(^|[._-])(log|log2|log10|log1p|ln|logcounts|lognorm|vst|rlog|clr)([0-9]*($|[._-]))?", nm)) {
            name_scale <- "log"
        } else if (identical(nm, "data")) {
            name_scale <- "data_slot"
        } else if (grepl("(^|[._-])(counts|normcounts|count|intensity|intensities|area|areas|height|heights|raw|linear|tic|cpm|tpm|fpkm|rpkm)($|[._-])", nm)) {
            name_scale <- "linear"
        }
    }
    if (is.null(x) || !length(x) || !nrow(x) || !ncol(x)) {
        return(if (identical(name_scale, "data_slot")) "log" else name_scale)
    }
    r_idx <- unique(as.integer(round(seq.int(1L, nrow(x), length.out = min(nrow(x), 128L)))))
    c_idx <- unique(as.integer(round(seq.int(1L, ncol(x), length.out = min(ncol(x), 256L)))))
    vals <- as.numeric(base::as.matrix(x[r_idx, c_idx, drop = FALSE]))
    vals <- vals[is.finite(vals)]
    if (!length(vals)) {
        return(if (identical(name_scale, "data_slot")) "log" else name_scale)
    }
    min_v <- min(vals)
    max_v <- max(vals)
    nz <- vals[vals != 0]
    frac_nonint <- if (length(nz)) {
        mean(abs(nz - round(nz)) >= 1e-8)
    } else {
        0
    }
    med_all <- stats::median(vals)
    med_nz <- if (length(nz)) stats::median(nz) else 0

    if (min_v < -1e-8) {
        if (identical(name_scale, "linear")) {
            warning(
                "Assay `", label,
                "` has a linear intensity name but contains negative values (min = ",
                signif(min_v, 4), "); treating scale as 'scaled'.",
                call. = FALSE
            )
            return("scaled")
        }
        return(if (identical(name_scale, "log")) "log" else "scaled")
    }
    if (identical(name_scale, "scaled")) {
        return("scaled")
    }
    if (identical(name_scale, "linear")) {
        if (length(nz) >= 8L && frac_nonint > 0.2 && max_v > 1.5 && max_v <= 30 &&
            med_nz > 0 && (max_v / med_nz) <= 8) {
            warning(
                "Assay `", label,
                "` has a linear intensity name but values appear log-compressed (continuous in [0, ",
                signif(max_v, 4), "]); treating scale as 'log'.",
                call. = FALSE
            )
            return("log")
        }
        return("linear")
    }
    if (identical(name_scale, "log")) {
        if (max_v > 100) {
            warning(
                "Assay `", label,
                "` has a log-scale name but contains values up to ",
                signif(max_v, 4), " (> 100); treating scale as 'linear'.",
                call. = FALSE
            )
            return("linear")
        }
        return("log")
    }

    # Unknown or ambiguous assay names (e.g. "norm", "normalised", "SCT", "exprs", "data")
    if (max_v > 50) {
        return("linear")
    }
    if (length(nz) >= 2L && frac_nonint == 0 && max_v >= 2) {
        return("linear")
    }
    if (frac_nonint > 0 && max_v > 1.5 && max_v <= 35) {
        return("log")
    }
    if (max_v > 0 && max_v <= 1.5 && med_all <= 0.05) {
        return("linear")
    }
    if (identical(name_scale, "data_slot")) {
        return("log")
    }
    "unknown"
}
