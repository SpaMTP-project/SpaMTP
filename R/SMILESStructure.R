#### Lightweight SMILES decomposition and ionisation priors #################

.SPAMTP_SMILES_ENGINE_VERSION <- "2.2.0"

.spamtp_smiles_state <- new.env(parent = emptyenv())

.smiles_features_version <- function(x) {
    ver <- attr(x, "spamtp_smiles_engine_version", exact = TRUE)
    if (is.null(ver) && methods::is(x, "DataFrame")) {
        ver <- S4Vectors::metadata(x)$spamtp_smiles_engine_version
    }
    if (is.null(ver) && (is.data.frame(x) || methods::is(x, "DataFrame")) &&
        "smiles_engine_version" %in% names(x) && nrow(x) > 0L) {
        vals <- unique(as.character(x$smiles_engine_version))
        vals <- vals[!is.na(vals) & nzchar(trimws(vals))]
        if (length(vals) == 1L) ver <- trimws(vals[[1L]])
    }
    ver
}

.is_stale_smiles_version <- function(version) {
    if (is.null(version) || !is.character(version) || length(version) != 1L ||
        is.na(version) || !nzchar(version)) {
        return(TRUE)
    }
    tryCatch(
        base::package_version(version) <
            base::package_version(.SPAMTP_SMILES_ENGINE_VERSION),
        error = function(e) TRUE
    )
}

.empty_smiles_graph <- function(valid = FALSE, message = NA_character_) {
    list(
        atoms = data.frame(
            element = character(), aromatic = logical(), bracket = logical(),
            explicit_h = integer(), charge = integer(), stringsAsFactors = FALSE
        ),
        edges = data.frame(
            from = integer(), to = integer(), order = numeric(),
            stringsAsFactors = FALSE
        ),
        valid = valid,
        message = message
    )
}

.parse_bracket_atom <- function(token) {
    content <- substring(token, 2L, nchar(token) - 1L)
    hit <- regexec("^[0-9]*([A-Z][a-z]?|[bcnops])", content, perl = TRUE)
    value <- regmatches(content, hit)[[1]]
    if (length(value) < 2L) {
        return(NULL)
    }
    raw_element <- value[[2]]
    aromatic <- raw_element %in% c("b", "c", "n", "o", "p", "s")
    element <- if (aromatic) {
        toupper(raw_element)
    } else {
        raw_element
    }

    explicit_h <- 0L
    if (element != "H" && grepl("H", content, fixed = TRUE)) {
        h_hit <- regexec("H([0-9]*)", content, perl = TRUE)
        h_value <- regmatches(content, h_hit)[[1]]
        if (length(h_value)) {
            explicit_h <- if (length(h_value) < 2L || !nzchar(h_value[[2]])) {
                1L
            } else {
                as.integer(h_value[[2]])
            }
        }
    }

    charge <- 0L
    if (grepl("+", content, fixed = TRUE) || grepl("-", content, fixed = TRUE)) {
        charge_hits <- gregexpr("[+-][0-9]+|[+-]+", content, perl = TRUE)
        charge_tokens <- regmatches(content, charge_hits)[[1]]
        if (length(charge_tokens)) {
            for (tok in charge_tokens) {
                sign <- if (substring(tok, 1L, 1L) == "+") 1L else -1L
                digits <- gsub("[^0-9]", "", tok)
                magnitude <- if (nzchar(digits)) as.integer(digits) else nchar(tok)
                charge <- charge + sign * magnitude
            }
        }
    }
    list(
        element = element, aromatic = aromatic, bracket = TRUE,
        explicit_h = explicit_h, charge = charge
    )
}

.parse_smiles_graph <- function(smiles) {
    if (length(smiles) != 1L || is.na(smiles) || !nzchar(trimws(smiles))) {
        return(.empty_smiles_graph(message = "missing SMILES"))
    }
    smiles <- trimws(as.character(smiles))
    bytes <- as.integer(charToRaw(smiles))
    n_chars <- length(bytes)
    elements <- character(n_chars)
    aromatic <- logical(n_chars)
    bracket <- logical(n_chars)
    explicit_h <- integer(n_chars)
    charge <- integer(n_chars)
    edge_cap <- n_chars + 16L
    edge_from <- integer(edge_cap)
    edge_to <- integer(edge_cap)
    edge_order <- numeric(edge_cap)
    n_atoms <- 0L
    n_edges <- 0L
    current <- NA_integer_
    branch_stack <- integer(32L)
    b_top <- 0L
    ring_atom <- integer(100L)
    ring_order <- rep(NA_real_, 100L)
    pending_bond <- NA_real_
    position <- 1L
    error_message <- NULL

    while (position <= n_chars) {
        b <- bytes[[position]]

        # Common aliphatic organic subset first (C=67, O=79, N=78, P=80, S=83, F=70, I=73, B=66)
        if (b == 67L) {
            if (position < n_chars && bytes[[position + 1L]] == 108L) { # Cl
                el <- "Cl"
                position <- position + 2L
            } else {
                el <- "C"
                position <- position + 1L
            }
            n_atoms <- n_atoms + 1L
            elements[[n_atoms]] <- el
            if (!is.na(current)) {
                n_edges <- n_edges + 1L
                edge_from[[n_edges]] <- current
                edge_to[[n_edges]] <- n_atoms
                edge_order[[n_edges]] <- if (is.na(pending_bond)) 1 else pending_bond
            }
            current <- n_atoms
            pending_bond <- NA_real_
            next
        }
        if (b == 79L || b == 78L || b == 80L || b == 83L || b == 70L || b == 73L) {
            el <- if (b == 79L) "O" else if (b == 78L) "N" else if (b == 80L) "P" else if (b == 83L) "S" else if (b == 70L) "F" else "I"
            n_atoms <- n_atoms + 1L
            elements[[n_atoms]] <- el
            if (!is.na(current)) {
                n_edges <- n_edges + 1L
                edge_from[[n_edges]] <- current
                edge_to[[n_edges]] <- n_atoms
                edge_order[[n_edges]] <- if (is.na(pending_bond)) 1 else pending_bond
            }
            current <- n_atoms
            pending_bond <- NA_real_
            position <- position + 1L
            next
        }
        if (b == 40L) { # '('
            if (is.na(current)) {
                error_message <- "branch without a preceding atom"
                break
            }
            b_top <- b_top + 1L
            if (b_top > length(branch_stack)) branch_stack <- c(branch_stack, integer(32L))
            branch_stack[[b_top]] <- current
            position <- position + 1L
            next
        }
        if (b == 41L) { # ')'
            if (!b_top) {
                error_message <- "unmatched closing branch"
                break
            }
            current <- branch_stack[[b_top]]
            b_top <- b_top - 1L
            position <- position + 1L
            next
        }
        if (b == 61L) { # '='
            pending_bond <- 2
            position <- position + 1L
            next
        }
        if (b == 91L) { # '['
            end_pos <- position + 1L
            while (end_pos <= n_chars && bytes[[end_pos]] != 93L) end_pos <- end_pos + 1L
            if (end_pos > n_chars) {
                error_message <- "unclosed bracket atom"
                break
            }
            len_inner <- end_pos - position - 1L
            atom <- NULL
            # Fast-path ubiquitous stereocenter and simple ion bracket tokens
            # ([H], [C@H], [C@@H], [C@], [C@@], [O-], [N+], [nH]) without regex.
            if (len_inner == 1L && bytes[[position + 1L]] == 72L) { # [H]
                atom <- list(element = "H", aromatic = FALSE, explicit_h = 0L, charge = 0L)
            } else if (len_inner == 3L && bytes[[position + 1L]] == 67L &&
                bytes[[position + 2L]] == 64L && bytes[[position + 3L]] == 72L) { # [C@H]
                atom <- list(element = "C", aromatic = FALSE, explicit_h = 1L, charge = 0L)
            } else if (len_inner == 4L && bytes[[position + 1L]] == 67L &&
                bytes[[position + 2L]] == 64L && bytes[[position + 3L]] == 64L &&
                bytes[[position + 4L]] == 72L) { # [C@@H]
                atom <- list(element = "C", aromatic = FALSE, explicit_h = 1L, charge = 0L)
            } else if (len_inner == 2L && bytes[[position + 1L]] == 67L &&
                bytes[[position + 2L]] == 64L) { # [C@]
                atom <- list(element = "C", aromatic = FALSE, explicit_h = 0L, charge = 0L)
            } else if (len_inner == 3L && bytes[[position + 1L]] == 67L &&
                bytes[[position + 2L]] == 64L && bytes[[position + 3L]] == 64L) { # [C@@]
                atom <- list(element = "C", aromatic = FALSE, explicit_h = 0L, charge = 0L)
            } else if (len_inner == 2L && bytes[[position + 1L]] == 79L &&
                bytes[[position + 2L]] == 45L) { # [O-]
                atom <- list(element = "O", aromatic = FALSE, explicit_h = 0L, charge = -1L)
            } else if (len_inner == 2L && bytes[[position + 1L]] == 78L &&
                bytes[[position + 2L]] == 43L) { # [N+]
                atom <- list(element = "N", aromatic = FALSE, explicit_h = 0L, charge = 1L)
            } else if (len_inner == 2L && bytes[[position + 1L]] == 110L &&
                bytes[[position + 2L]] == 72L) { # [nH]
                atom <- list(element = "N", aromatic = TRUE, explicit_h = 1L, charge = 0L)
            } else {
                token <- substring(smiles, position, end_pos)
                atom <- .parse_bracket_atom(token)
                if (is.null(atom)) {
                    error_message <- paste0("unsupported bracket atom ", token)
                    break
                }
            }
            n_atoms <- n_atoms + 1L
            elements[[n_atoms]] <- atom$element
            aromatic[[n_atoms]] <- atom$aromatic
            bracket[[n_atoms]] <- TRUE
            explicit_h[[n_atoms]] <- atom$explicit_h
            charge[[n_atoms]] <- atom$charge
            if (!is.na(current)) {
                order <- pending_bond
                if (is.na(order)) {
                    order <- if (aromatic[[current]] && atom$aromatic) 1.5 else 1
                }
                n_edges <- n_edges + 1L
                edge_from[[n_edges]] <- current
                edge_to[[n_edges]] <- n_atoms
                edge_order[[n_edges]] <- order
            }
            current <- n_atoms
            pending_bond <- NA_real_
            position <- end_pos + 1L
            next
        }
        # Aromatic organic subset (c=99, n=110, o=111, s=115, p=112, b=98)
        if (b == 99L || b == 110L || b == 111L || b == 115L || b == 112L || b == 98L) {
            el <- if (b == 99L) "C" else if (b == 110L) "N" else if (b == 111L) "O" else if (b == 115L) "S" else if (b == 112L) "P" else "B"
            n_atoms <- n_atoms + 1L
            elements[[n_atoms]] <- el
            aromatic[[n_atoms]] <- TRUE
            if (!is.na(current)) {
                order <- pending_bond
                if (is.na(order)) {
                    order <- if (aromatic[[current]]) 1.5 else 1
                }
                n_edges <- n_edges + 1L
                edge_from[[n_edges]] <- current
                edge_to[[n_edges]] <- n_atoms
                edge_order[[n_edges]] <- order
            }
            current <- n_atoms
            pending_bond <- NA_real_
            position <- position + 1L
            next
        }
        # Digits '0'-'9' (48..57) or '%' (37)
        if ((b >= 48L && b <= 57L) || b == 37L) {
            if (is.na(current)) {
                error_message <- "ring closure without a preceding atom"
                break
            }
            if (b == 37L) {
                if (position + 2L > n_chars) {
                    error_message <- "incomplete two-digit ring closure"
                    break
                }
                b1 <- bytes[[position + 1L]]
                b2 <- bytes[[position + 2L]]
                if (!(b1 >= 48L && b1 <= 57L && b2 >= 48L && b2 <= 57L)) {
                    error_message <- "invalid two-digit ring closure"
                    break
                }
                ring_idx <- (b1 - 48L) * 10L + (b2 - 48L) + 1L
                position <- position + 3L
            } else {
                ring_idx <- (b - 48L) + 1L
                position <- position + 1L
            }
            prev_atom <- ring_atom[[ring_idx]]
            if (prev_atom == 0L) {
                ring_atom[[ring_idx]] <- current
                ring_order[[ring_idx]] <- pending_bond
            } else {
                order <- pending_bond
                if (is.na(order)) order <- ring_order[[ring_idx]]
                if (is.na(order)) {
                    order <- if (aromatic[[current]] && aromatic[[prev_atom]]) 1.5 else 1
                }
                n_edges <- n_edges + 1L
                if (n_edges > edge_cap) {
                    edge_cap <- edge_cap + n_chars
                    edge_from <- c(edge_from, integer(n_chars))
                    edge_to <- c(edge_to, integer(n_chars))
                    edge_order <- c(edge_order, numeric(n_chars))
                }
                edge_from[[n_edges]] <- prev_atom
                edge_to[[n_edges]] <- current
                edge_order[[n_edges]] <- order
                ring_atom[[ring_idx]] <- 0L
                ring_order[[ring_idx]] <- NA_real_
            }
            pending_bond <- NA_real_
            next
        }
        if (b == 47L || b == 92L || b == 64L) { # '/', '\', '@'
            position <- position + 1L
            next
        }
        if (b == 45L) { # '-'
            pending_bond <- 1
            position <- position + 1L
            next
        }
        if (b == 35L) { # '#'
            pending_bond <- 3
            position <- position + 1L
            next
        }
        if (b == 58L) { # ':'
            pending_bond <- 1.5
            position <- position + 1L
            next
        }
        if (b == 46L) { # '.'
            current <- NA_integer_
            pending_bond <- NA_real_
            position <- position + 1L
            next
        }
        if (b == 66L) { # 'B' or 'Br'
            if (position < n_chars && bytes[[position + 1L]] == 114L) {
                el <- "Br"
                position <- position + 2L
            } else {
                el <- "B"
                position <- position + 1L
            }
            n_atoms <- n_atoms + 1L
            elements[[n_atoms]] <- el
            if (!is.na(current)) {
                n_edges <- n_edges + 1L
                edge_from[[n_edges]] <- current
                edge_to[[n_edges]] <- n_atoms
                edge_order[[n_edges]] <- if (is.na(pending_bond)) 1 else pending_bond
            }
            current <- n_atoms
            pending_bond <- NA_real_
            next
        }

        error_message <- paste0("unsupported SMILES token '", substring(smiles, position, position), "'")
        break
    }

    if (is.null(error_message) && b_top > 0L) {
        error_message <- "unclosed branch"
    }
    if (is.null(error_message) && any(ring_atom != 0L)) {
        error_message <- "unclosed ring"
    }
    if (!n_atoms && is.null(error_message)) error_message <- "no atoms"
    if (!is.null(error_message)) {
        return(.empty_smiles_graph(message = error_message))
    }

    atom_seq <- seq_len(n_atoms)
    edge_seq <- seq_len(n_edges)
    list(
        atoms = structure(
            list(
                element = elements[atom_seq],
                aromatic = aromatic[atom_seq],
                bracket = bracket[atom_seq],
                explicit_h = explicit_h[atom_seq],
                charge = charge[atom_seq]
            ),
            class = "data.frame",
            row.names = .set_row_names(n_atoms)
        ),
        edges = structure(
            list(
                from = edge_from[edge_seq],
                to = edge_to[edge_seq],
                order = edge_order[edge_seq]
            ),
            class = "data.frame",
            row.names = .set_row_names(n_edges)
        ),
        valid = TRUE,
        message = NA_character_
    )
}

.smiles_neighbours <- function(graph, atom) {
    edges <- graph$edges
    hit_from <- which(edges$from == atom)
    hit_to <- which(edges$to == atom)
    list(
        atom = c(edges$to[hit_from], edges$from[hit_to]),
        order = c(edges$order[hit_from], edges$order[hit_to])
    )
}

.SPAMTP_COUNTERION_ELEMENTS <- c(
    "Na", "K", "Li", "Rb", "Cs", "Ag",
    "Ca", "Mg", "Ba", "Sr", "Zn", "Cu",
    "Fe", "Mn", "Co", "Ni", "Al",
    "Cl", "Br", "I", "F", "H"
)

.SPAMTP_ORGANIC_ACID_COUNTERIONS <- c(
    "CH2O2", "CH2O3", "C2H4O2", "C2HF3O2", "C2HCl3O2", "C2H2Cl2O2",
    "C2H3ClO2", "C3H6O2", "C3H6O3", "C2H2O4", "C3H4O4", "C4H4O4",
    "C4H6O4", "C5H8O4", "C6H10O4", "C4H6O5", "C4H6O6", "C6H8O6",
    "C6H8O7", "C6H10O7", "C6H10O8", "C6H12O7", "C7H6O2", "C7H6O3",
    "C8H6O4", "C23H16O6",
    "CH4O3S", "CHF3O3S", "C2H6O3S", "C2H6O4S", "C2H6O6S2",
    "C6H6O3S", "C7H8O3S", "C10H8O3S", "C10H16O4S", "C12H26O4S"
)

.SPAMTP_ORGANIC_BASE_SOLVATE_COUNTERIONS <- c(
    "CH5N", "C2H7N", "C2H8N2", "C4H11N", "C6H15N", "C2H7NO",
    "C4H11NO2", "C6H15NO3", "C4H11NO3", "C4H10N2", "C7H17NO5",
    "C6H14N2O2", "CH4O", "C2H6O", "C3H8O", "C3H6O", "C2H6OS",
    "C2H3N", "C3H7NO"
)

.smiles_subset_graph <- function(graph, keep_mask) {
    atoms <- graph$atoms
    edges <- graph$edges
    n_atoms <- nrow(atoms)
    n_edges <- nrow(edges)
    keep_atoms <- which(keep_mask)
    if (!length(keep_atoms) || length(keep_atoms) == n_atoms) {
        return(graph)
    }
    remap <- integer(n_atoms)
    remap[keep_atoms] <- seq_along(keep_atoms)
    from <- edges$from
    to <- edges$to
    keep_edges <- if (n_edges) keep_mask[from] & keep_mask[to] else logical()
    new_n <- length(keep_atoms)
    new_m <- sum(keep_edges)
    list(
        atoms = structure(
            list(
                element = atoms$element[keep_atoms],
                aromatic = atoms$aromatic[keep_atoms],
                bracket = atoms$bracket[keep_atoms],
                explicit_h = atoms$explicit_h[keep_atoms],
                charge = atoms$charge[keep_atoms]
            ),
            class = "data.frame",
            row.names = .set_row_names(new_n)
        ),
        edges = structure(
            list(
                from = remap[from[keep_edges]],
                to = remap[to[keep_edges]],
                order = edges$order[keep_edges]
            ),
            class = "data.frame",
            row.names = .set_row_names(new_m)
        ),
        valid = TRUE,
        message = graph$message
    )
}

.smiles_component_hill_formula <- function(el_h, n_h) {
    counts <- table(el_h)
    parts <- character()
    if ("C" %in% names(counts)) {
        n_c <- counts[["C"]]
        parts <- c(parts, if (n_c == 1L) "C" else paste0("C", n_c))
    }
    if (n_h > 0L) {
        parts <- c(parts, if (n_h == 1L) "H" else paste0("H", n_h))
    }
    others <- sort(setdiff(names(counts), c("C", "H")))
    for (sym in others) {
        cnt <- counts[[sym]]
        parts <- c(parts, if (cnt == 1L) sym else paste0(sym, cnt))
    }
    paste(parts, collapse = "")
}

# Remove disconnected inorganic counter-ions/solvates, de-duplicate repeated
# salt components (e.g. Ca(lactate)2 -> 1 lactate), and strip common organic
# salt counter-ions (e.g. bitartrate, TFA, mesylate, tosylate, maleate,
# fumarate, citrate) to retain the primary organic fragment.
.strip_smiles_counterions <- function(graph) {
    atoms <- graph$atoms
    n_atoms <- nrow(atoms)
    if (n_atoms <= 1L) {
        return(graph)
    }
    edges <- graph$edges
    n_edges <- nrow(edges)
    from <- edges$from
    to <- edges$to

    parent <- seq_len(n_atoms)
    if (n_edges) {
        for (e in seq_len(n_edges)) {
            ru <- from[[e]]
            while (parent[[ru]] != ru) {
                parent[[ru]] <- parent[[parent[[ru]]]]
                ru <- parent[[ru]]
            }
            rv <- to[[e]]
            while (parent[[rv]] != rv) {
                parent[[rv]] <- parent[[parent[[rv]]]]
                rv <- parent[[rv]]
            }
            if (ru != rv) {
                if (ru < rv) parent[[rv]] <- ru else parent[[ru]] <- rv
            }
        }
        for (i in seq_len(n_atoms)) {
            r <- i
            while (parent[[r]] != r) r <- parent[[r]]
            parent[[i]] <- r
        }
    }
    roots <- unique(parent)
    if (length(roots) <= 1L) {
        return(graph)
    }

    el <- atoms$element
    if (!any(el == "C")) {
        return(graph)
    }
    chg <- atoms$charge
    arom <- atoms$aromatic

    has_c <- vapply(
        roots,
        function(r) any(el[parent == r] == "C"),
        logical(1)
    )
    n_inorganic <- sum(!has_c)
    org_roots <- roots[has_c]
    if (!length(org_roots)) {
        return(graph)
    }
    if (length(org_roots) == 1L) {
        if (n_inorganic == 0L) return(graph)
        return(.smiles_subset_graph(graph, parent == org_roots[[1L]]))
    }

    adj <- .smiles_adjacency(graph)
    all_bsum <- adj$all_bond_sum
    heavy_deg <- adj$heavy_degree
    heavy_bsum <- adj$heavy_bond_sum
    ord_vec <- edges$order
    def_val <- ifelse(
        el == "C", 4,
        ifelse(el == "N", ifelse(chg > 0L, 4, 3),
            ifelse(el %in% c("O", "S") & chg >= 0L, 2,
                ifelse(el %in% c("F", "Cl", "Br", "I") & chg == 0L, 1, 0)
            )
        )
    )
    h_counts <- ifelse(
        atoms$bracket,
        atoms$explicit_h + adj$attached_h,
        adj$attached_h + ifelse(
            arom & el == "C",
            pmax(0, ifelse(heavy_deg < 3L & adj$attached_h == 0L, 1, 0)),
            ifelse(arom, 0, pmax(0, round(def_val - all_bsum)))
        )
    )

    n_org <- length(org_roots)
    sigs <- character(n_org)
    n_carbons <- integer(n_org)
    n_heavy <- integer(n_org)
    first_idx <- integer(n_org)
    is_counterion <- logical(n_org)

    for (m in seq_len(n_org)) {
        r <- org_roots[[m]]
        idx <- which(parent == r)
        h_idx <- idx[el[idx] != "H"]
        el_h <- el[h_idx]
        n_carbons[[m]] <- sum(el_h == "C")
        n_heavy[[m]] <- length(h_idx)
        first_idx[[m]] <- idx[[1L]]

        a_desc <- paste(
            el_h,
            as.integer(arom[h_idx]),
            chg[h_idx],
            as.integer(round(h_counts[h_idx])),
            heavy_deg[h_idx],
            as.integer(round(heavy_bsum[h_idx] * 2)),
            sep = ":"
        )
        local_map <- integer(n_atoms)
        local_map[h_idx] <- seq_along(h_idx)
        e_keep <- if (n_edges) {
            local_map[from] > 0L & local_map[to] > 0L
        } else {
            logical()
        }
        if (any(e_keep)) {
            lu <- local_map[from[e_keep]]
            lv <- local_map[to[e_keep]]
            du <- a_desc[lu]
            dv <- a_desc[lv]
            ew <- as.integer(round(ord_vec[e_keep] * 2))
            e_desc <- ifelse(
                du <= dv,
                paste(du, dv, ew, sep = "|"),
                paste(dv, du, ew, sep = "|")
            )
            e_sig <- paste(sort(e_desc), collapse = ";")
        } else {
            e_sig <- ""
        }
        sigs[[m]] <- paste(
            paste(sort(a_desc), collapse = ";"), e_sig, sep = "##"
        )

        # Neutralised Hill formula for common pharmaceutical counter-ion check
        perm_pos <- 0L
        for (ii in h_idx[chg[h_idx] > 0L & h_counts[h_idx] == 0]) {
            nb <- adj$heavy_atoms[[ii]]
            if (!length(nb) || !any(chg[nb] < 0L)) {
                perm_pos <- perm_pos + as.integer(chg[[ii]])
            }
        }
        net_chg <- sum(chg[idx])
        if (perm_pos == 0L) {
            n_h_neut <- max(0L, as.integer(round(sum(h_counts[h_idx]) - net_chg)))
            formula <- .smiles_component_hill_formula(el_h, n_h_neut)
            has_o <- any(el_h == "O")
            has_dbl_o <- has_o && any(e_keep) && any(
                ord_vec[e_keep] >= 1.9 &
                    (el[from[e_keep]] == "O" | el[to[e_keep]] == "O")
            )
            has_oxyacid <- has_o && (any(chg[h_idx] < 0L) || has_dbl_o)
            is_counterion[[m]] <- (
                has_oxyacid && formula %in% .SPAMTP_ORGANIC_ACID_COUNTERIONS
            ) || (
                !any(arom[h_idx]) &&
                    formula %in% .SPAMTP_ORGANIC_BASE_SOLVATE_COUNTERIONS
            )
        }
    }

    unique_m <- which(!duplicated(sigs))
    # Preserve disconnected neutral homodimers (e.g. "CCO.CCO") that carry no
    # inorganic ions, no charges, and no distinct counter-ion partner.
    if (n_inorganic == 0L && all(chg == 0L) && length(unique_m) == 1L) {
        return(graph)
    }
    if (length(unique_m) == 1L) {
        chosen <- org_roots[[unique_m[[1L]]]]
        return(.smiles_subset_graph(graph, parent == chosen))
    }

    ord_cand <- order(
        -as.integer(!is_counterion[unique_m]),
        -n_carbons[unique_m],
        -n_heavy[unique_m],
        sigs[unique_m],
        first_idx[unique_m],
        method = "radix"
    )
    chosen <- org_roots[[unique_m[[ord_cand[[1L]]]]]]
    .smiles_subset_graph(graph, parent == chosen)
}

.smiles_adjacency <- function(graph) {
    n_atoms <- nrow(graph$atoms)
    edges <- graph$edges
    n_edges <- nrow(edges)
    empty_i <- integer(0L)
    empty_d <- numeric(0L)
    if (!n_edges) {
        empty_il <- rep(list(empty_i), n_atoms)
        empty_dl <- rep(list(empty_d), n_atoms)
        return(list(
            all_atoms = empty_il, all_orders = empty_dl,
            heavy_atoms = empty_il, heavy_orders = empty_dl,
            attached_h = integer(n_atoms),
            heavy_bond_sum = numeric(n_atoms),
            heavy_degree = integer(n_atoms),
            all_bond_sum = numeric(n_atoms)
        ))
    }
    from <- edges$from
    to <- edges$to
    ord <- edges$order
    el <- graph$atoms$element

    deg <- tabulate(from, nbins = n_atoms) + tabulate(to, nbins = n_atoms)
    all_atoms <- lapply(deg, integer)
    all_orders <- lapply(deg, numeric)
    all_bond_sum <- numeric(n_atoms)
    pos <- integer(n_atoms)

    for (e in seq_len(n_edges)) {
        u <- from[[e]]
        v <- to[[e]]
        w <- ord[[e]]
        pu <- pos[[u]] + 1L
        pos[[u]] <- pu
        all_atoms[[u]][[pu]] <- v
        all_orders[[u]][[pu]] <- w
        all_bond_sum[[u]] <- all_bond_sum[[u]] + w
    }
    for (e in seq_len(n_edges)) {
        u <- to[[e]]
        v <- from[[e]]
        w <- ord[[e]]
        pu <- pos[[u]] + 1L
        pos[[u]] <- pu
        all_atoms[[u]][[pu]] <- v
        all_orders[[u]][[pu]] <- w
        all_bond_sum[[u]] <- all_bond_sum[[u]] + w
    }

    is_h <- el == "H"
    if (!any(is_h)) {
        attached_h <- integer(n_atoms)
        heavy_atoms <- all_atoms
        heavy_orders <- all_orders
        heavy_bond_sum <- all_bond_sum
        heavy_degree <- deg
    } else {
        attached_h <- integer(n_atoms)
        heavy_atoms <- vector("list", n_atoms)
        heavy_orders <- vector("list", n_atoms)
        heavy_bond_sum <- numeric(n_atoms)
        heavy_degree <- integer(n_atoms)
        for (i in seq_len(n_atoms)) {
            nb <- all_atoms[[i]]
            if (!length(nb)) {
                heavy_atoms[[i]] <- empty_i
                heavy_orders[[i]] <- empty_d
            } else {
                nb_h <- is_h[nb]
                if (!any(nb_h)) {
                    heavy_atoms[[i]] <- nb
                    heavy_orders[[i]] <- all_orders[[i]]
                    heavy_bond_sum[[i]] <- all_bond_sum[[i]]
                    heavy_degree[[i]] <- length(nb)
                } else {
                    attached_h[[i]] <- sum(nb_h)
                    keep <- !nb_h
                    ha <- nb[keep]
                    ho <- all_orders[[i]][keep]
                    heavy_atoms[[i]] <- ha
                    heavy_orders[[i]] <- ho
                    heavy_bond_sum[[i]] <- sum(ho)
                    heavy_degree[[i]] <- length(ha)
                }
            }
        }
    }
    list(
        all_atoms = all_atoms,
        all_orders = all_orders,
        heavy_atoms = heavy_atoms,
        heavy_orders = heavy_orders,
        attached_h = attached_h,
        heavy_bond_sum = heavy_bond_sum,
        heavy_degree = heavy_degree,
        all_bond_sum = all_bond_sum
    )
}

.smiles_kekule_aromatic_atoms <- function(
    graph, adjacent_atoms = NULL, adjacent_orders = NULL
) {
    n_atoms <- nrow(graph$atoms)
    perceived <- rep(FALSE, n_atoms)
    if (n_atoms < 6L || sum(graph$edges$order == 2) < 3L) {
        return(perceived)
    }

    allowed <- graph$atoms$element %in% c("C", "N")
    if (is.null(adjacent_atoms) || is.null(adjacent_orders)) {
        edges <- graph$edges
        bond_ends <- order(rep(seq_len(nrow(edges)), 2L))
        end_atom <- factor(
            c(edges$from, edges$to)[bond_ends],
            levels = seq_len(n_atoms)
        )
        adjacent_atoms <- unname(split(c(edges$to, edges$from)[bond_ends], end_atom))
        adjacent_orders <- unname(split(rep(edges$order, 2L)[bond_ends], end_atom))
    }

    in_alternating_six_ring <- function(start) {
        walk <- function(current, path, orders) {
            if (length(path) == 6L) {
                closing_index <- match(start, adjacent_atoms[[current]])
                if (is.na(closing_index)) {
                    return(FALSE)
                }
                complete_orders <- c(
                    orders,
                    adjacent_orders[[current]][[closing_index]]
                )
                shifted_orders <- c(complete_orders[-1L], complete_orders[[1L]])
                return(
                    all(complete_orders %in% c(1, 2)) &&
                        sum(complete_orders == 2) == 3L &&
                        all(complete_orders != shifted_orders)
                )
            }

            candidates <- adjacent_atoms[[current]]
            candidate_orders <- adjacent_orders[[current]]
            keep <- allowed[candidates] & !candidates %in% path &
                candidate_orders %in% c(1, 2)
            if (length(orders)) {
                keep <- keep & candidate_orders != orders[[length(orders)]]
            }
            candidates <- candidates[keep]
            candidate_orders <- candidate_orders[keep]
            if (!length(candidates)) {
                return(FALSE)
            }

            for (i in seq_along(candidates)) {
                if (walk(
                    candidates[[i]],
                    c(path, candidates[[i]]),
                    c(orders, candidate_orders[[i]])
                )) {
                    return(TRUE)
                }
            }
            FALSE
        }

        walk(start, start, numeric())
    }

    # Only C/N atoms incident to both a single bond and a double bond to other
    # C/N double-bonded candidates can belong to a Kekule 6-ring (iterated 2-core
    # pruning skips acyclic polyunsaturated acyl chains in O(V)).
    in_cand <- logical(n_atoms)
    for (i in which(allowed)) {
        ord_i <- adjacent_orders[[i]]
        if (length(ord_i) >= 2L && any(ord_i == 2) && any(ord_i == 1)) {
            in_cand[[i]] <- TRUE
        }
    }
    changed_core <- TRUE
    while (changed_core && sum(in_cand) >= 6L) {
        changed_core <- FALSE
        for (i in which(in_cand)) {
            nb <- adjacent_atoms[[i]]
            ord_i <- adjacent_orders[[i]]
            keep_nb <- in_cand[nb]
            if (!any(keep_nb & ord_i == 2) || !any(keep_nb & ord_i == 1)) {
                in_cand[[i]] <- FALSE
                changed_core <- TRUE
            }
        }
    }
    candidates <- which(in_cand)
    if (length(candidates) < 6L) {
        return(perceived)
    }
    allowed <- in_cand
    perceived[candidates] <- vapply(
        candidates,
        in_alternating_six_ring,
        logical(1)
    )
    perceived
}

.smiles_hydrogen_count <- function(graph, atom) {
    atom_info <- graph$atoms[atom, , drop = FALSE]
    neighbours <- .smiles_neighbours(graph, atom)
    attached_h <- sum(graph$atoms$element[neighbours$atom] == "H")
    explicit <- atom_info$explicit_h[[1]] + attached_h
    if (atom_info$bracket[[1]]) {
        return(explicit)
    }

    heavy <- graph$atoms$element[neighbours$atom] != "H"
    heavy_orders <- neighbours$order[heavy]
    bond_sum <- sum(heavy_orders)
    degree <- sum(heavy)
    element <- atom_info$element[[1]]
    implicit <- 0
    if (element == "C") {
        implicit <- if (atom_info$aromatic[[1]]) {
            if (degree < 3L) 1 else 0
        } else {
            max(0, round(4 - bond_sum))
        }
    } else if (element == "N") {
        implicit <- if (atom_info$aromatic[[1]]) {
            0
        } else {
            target <- if (atom_info$charge[[1]] > 0) 4 else 3
            max(0, round(target - bond_sum))
        }
    } else if (element %in% c("O", "S")) {
        implicit <- if (atom_info$charge[[1]] < 0) {
            0
        } else {
            max(0, round(2 - bond_sum))
        }
    }
    explicit + implicit
}

.smiles_hydrogen_counts <- function(atoms, adj) {
    explicit <- atoms$explicit_h + adj$attached_h
    implicit <- numeric(nrow(atoms))
    unbracketed <- !atoms$bracket
    if (any(unbracketed)) {
        el <- atoms$element
        arom <- atoms$aromatic
        chg <- atoms$charge
        bsum <- adj$heavy_bond_sum
        deg <- adj$heavy_degree

        c_arom <- unbracketed & el == "C" & arom
        implicit[c_arom] <- ifelse(deg[c_arom] < 3L, 1, 0)
        c_aliph <- unbracketed & el == "C" & !arom
        implicit[c_aliph] <- pmax(0, round(4 - bsum[c_aliph]))

        n_aliph <- unbracketed & el == "N" & !arom
        if (any(n_aliph)) {
            target <- ifelse(chg[n_aliph] > 0L, 4, 3)
            implicit[n_aliph] <- pmax(0, round(target - bsum[n_aliph]))
        }

        os_neutral <- unbracketed & (el == "O" | el == "S") & chg >= 0L
        if (any(os_neutral)) {
            implicit[os_neutral] <- pmax(0, round(2 - bsum[os_neutral]))
        }
    }
    explicit + implicit
}

# Neutralise deprotonated acidic anions and protonated non-quaternary cations
# before scoring, while preserving permanent positive centres (quaternary N+,
# heteroaromatic n+/o+, sulfonium S+, phosphonium P+) and their counter-balanced
# zwitterionic anions (such as PC and SM phosphodiesters).
.neutralise_smiles_graph <- function(
    atoms, heavy_atoms, heavy_orders, hydrogen_count, perceived_aromatic
) {
    n_atoms <- nrow(atoms)
    if (!n_atoms || !any(atoms$charge != 0L)) {
        return(list(atoms = atoms, hydrogen_count = hydrogen_count))
    }

    # Neutralise protonated cations carrying at least one hydrogen ([NH+],
    # [NH2+], [NH3+], [nH+], [OH2+], [SH+], etc.).
    prot_cations <- which(
        atoms$charge > 0L &
            hydrogen_count > 0 &
            atoms$element %in% c("N", "O", "S", "P")
    )
    for (i in prot_cations) {
        delta <- min(
            as.integer(atoms$charge[[i]]),
            as.integer(floor(hydrogen_count[[i]]))
        )
        if (delta > 0L) {
            atoms$charge[[i]] <- atoms$charge[[i]] - delta
            hydrogen_count[[i]] <- hydrogen_count[[i]] - delta
            atoms$explicit_h[[i]] <- max(0L, as.integer(atoms$explicit_h[[i]]) - delta)
        }
    }

    # Remaining positive charges with 0 H are permanent positive centres
    # (quaternary ammonium, heteroaromatic N+/O+, sulfonium, phosphonium, nitro).
    # Net charge automatically reserves one anionic charge per permanent +1.
    net_charge <- sum(atoms$charge)
    if (net_charge >= 0L) {
        return(list(atoms = atoms, hydrogen_count = hydrogen_count))
    }

    remaining <- -as.integer(net_charge)
    neg_atoms <- which(atoms$charge < 0L & atoms$element %in% c("O", "S", "N"))
    if (!length(neg_atoms)) {
        return(list(atoms = atoms, hydrogen_count = hydrogen_count))
    }

    cand_idx <- integer()
    cand_prio <- integer()
    for (i in neg_atoms) {
        nb <- heavy_atoms[[i]]
        ord <- heavy_orders[[i]]
        # Never protonate dipolar anions directly bonded to a positive centre
        # (e.g. nitro [N+](=O)[O-], N-oxide [N+][O-]).
        if (length(nb) && any(atoms$charge[nb] > 0L)) {
            next
        }
        el <- atoms$element[[i]]
        if (el == "O") {
            if (length(nb) > 1L || (length(ord) && any(ord >= 1.5))) {
                next
            }
            prio <- 4L
            if (length(nb) == 1L) {
                parent <- nb[[1]]
                parent_el <- atoms$element[[parent]]
                p_nb <- heavy_atoms[[parent]]
                p_ord <- heavy_orders[[parent]]
                has_double_o <- any(atoms$element[p_nb] == "O" & p_ord >= 1.9)
                if (parent_el %in% c("C", "P", "S") && has_double_o) {
                    prio <- 1L
                } else if (parent_el == "C" && perceived_aromatic[[parent]]) {
                    prio <- 2L
                } else {
                    prio <- 3L
                }
            }
            cand_idx <- c(cand_idx, i)
            cand_prio <- c(cand_prio, prio)
        } else if (el == "S") {
            if (length(nb) > 1L || (length(ord) && any(ord >= 1.5))) {
                next
            }
            cand_idx <- c(cand_idx, i)
            cand_prio <- c(cand_prio, 2L)
        } else if (el == "N") {
            if (length(ord) && any(ord >= 2)) {
                next
            }
            cand_idx <- c(cand_idx, i)
            cand_prio <- c(cand_prio, 5L)
        }
    }

    if (!length(cand_idx)) {
        return(list(atoms = atoms, hydrogen_count = hydrogen_count))
    }

    ord_cand <- order(cand_prio, cand_idx)
    for (i in cand_idx[ord_cand]) {
        if (remaining <= 0L) break
        delta <- min(remaining, as.integer(-atoms$charge[[i]]))
        if (delta > 0L) {
            atoms$charge[[i]] <- atoms$charge[[i]] + delta
            hydrogen_count[[i]] <- hydrogen_count[[i]] + delta
            atoms$explicit_h[[i]] <- as.integer(atoms$explicit_h[[i]]) + delta
            remaining <- remaining - delta
        }
    }

    list(atoms = atoms, hydrogen_count = hydrogen_count)
}

# Count local alcohol-elimination motifs, without predicting fragmentation
# abundance or a gas-phase rearrangement mechanism. The supported bound is two
# waters. A pair must use distinct OH groups and available beta hydrogens in
# the same connected component; one hydrogen cannot supply two eliminations.
.smiles_dehydration_capacity <- function(
    smiles = NULL, graph = NULL, adj = NULL, aromatic = NULL
) {
    unknown <- list(dehydration_sites = NA_real_, max_water_losses = NA_real_)
    if (is.null(graph)) {
        graph <- .parse_smiles_graph(smiles)
        if (isTRUE(graph$valid) && !is.null(smiles) &&
            grepl(".", smiles, fixed = TRUE)) {
            graph <- .strip_smiles_counterions(graph)
        }
    }
    if (!isTRUE(graph$valid) || !nrow(graph$atoms)) {
        return(unknown)
    }

    atoms <- graph$atoms
    n_atoms <- nrow(atoms)
    atom_ids <- seq_len(n_atoms)
    if (is.null(adj)) adj <- .smiles_adjacency(graph)
    if (is.null(aromatic)) {
        aromatic <- atoms$aromatic |
            .smiles_kekule_aromatic_atoms(graph, adj$all_atoms, adj$all_orders)
    }

    # Explicit H atoms consume valence too. Count them once, even when the
    # connected C or O is written as an unbracketed organic-subset atom.
    target <- ifelse(atoms$element == "C", 4, ifelse(atoms$element == "O", 2, 0))
    hydrogen <- ifelse(
        atoms$bracket,
        atoms$explicit_h + adj$attached_h,
        adj$attached_h + pmax(0, target - adj$all_bond_sum)
    )
    valence <- adj$heavy_bond_sum + hydrogen
    neutral_carbon <- atoms$element == "C" & atoms$charge == 0L &
        !aromatic & valence == 4
    saturated_carbon <- neutral_carbon &
        (adj$heavy_bond_sum == adj$heavy_degree)
    o_cand <- which(
        atoms$element == "O" & atoms$charge == 0L & !aromatic &
            hydrogen == 1 & adj$heavy_degree == 1L
    )
    hydroxyl <- integer()
    if (length(o_cand)) {
        for (i in o_cand) {
            if (adj$heavy_orders[[i]][[1]] == 1 &&
                saturated_carbon[[adj$heavy_atoms[[i]][[1]]]]) {
                hydroxyl <- c(hydroxyl, i)
            }
        }
    }
    if (!length(hydroxyl)) {
        return(list(dehydration_sites = 0L, max_water_losses = 0L))
    }

    ev_o <- integer()
    ev_a <- integer()
    ev_b <- integer()
    for (oxygen in hydroxyl) {
        alpha <- adj$heavy_atoms[[oxygen]][[1]]
        a_nb <- adj$heavy_atoms[[alpha]]
        a_ord <- adj$heavy_orders[[alpha]]
        beta <- a_nb[a_ord == 1 & neutral_carbon[a_nb] & hydrogen[a_nb] >= 1]
        if (length(beta)) {
            k <- length(beta)
            ev_o <- c(ev_o, rep.int(oxygen, k))
            ev_a <- c(ev_a, rep.int(alpha, k))
            ev_b <- c(ev_b, beta)
        }
    }
    n_events <- length(ev_o)
    if (!n_events) {
        return(list(dehydration_sites = 0L, max_water_losses = 0L))
    }
    sites <- length(unique(ev_o))
    capacity <- list(dehydration_sites = sites, max_water_losses = 1L)
    if (sites < 2L) {
        return(capacity)
    }

    # Disconnected SMILES components cannot lend each other elimination sites.
    component <- integer(n_atoms)
    all_atoms <- adj$all_atoms
    for (start in atom_ids) {
        if (component[[start]] != 0L) next
        pending <- start
        component[[start]] <- start
        while (length(pending)) {
            current <- pending[[length(pending)]]
            pending <- pending[-length(pending)]
            adjacent <- all_atoms[[current]]
            fresh <- adjacent[component[adjacent] == 0L]
            if (length(fresh)) {
                component[fresh] <- start
                pending <- c(pending, fresh)
            }
        }
    }

    for (i in seq_len(n_events - 1L)) {
        o1 <- ev_o[[i]]
        a1 <- ev_a[[i]]
        b1 <- ev_b[[i]]
        c1 <- component[[a1]]
        for (j in seq.int(i + 1L, n_events)) {
            if (o1 == ev_o[[j]] || c1 != component[[ev_a[[j]]]]) next
            a2 <- ev_a[[j]]
            b2 <- ev_b[[j]]
            if (b1 == b2) {
                if (hydrogen[[b1]] < 2) next
            } else {
                if (hydrogen[[b1]] < 1 || hydrogen[[b2]] < 1) next
            }
            # Each event removes one C-O bond and increases an adjacent C-C bond
            # by one. Check the resulting carbon valences explicitly.
            changed <- unique(c(a1, b1, a2, b2))
            fv <- valence[changed]
            fv[match(b1, changed)] <- fv[match(b1, changed)] - 1
            fv[match(b2, changed)] <- fv[match(b2, changed)] - 1
            fv[match(a1, changed)] <- fv[match(a1, changed)] - 1
            fv[match(a2, changed)] <- fv[match(a2, changed)] - 1
            fv[match(a1, changed)] <- fv[match(a1, changed)] + 1
            fv[match(b1, changed)] <- fv[match(b1, changed)] + 1
            fv[match(a2, changed)] <- fv[match(a2, changed)] + 1
            fv[match(b2, changed)] <- fv[match(b2, changed)] + 1
            if (all(fv == 4)) {
                capacity$max_water_losses <- 2L
                return(capacity)
            }
        }
    }
    capacity
}

.deconvolve_smiles_one <- function(smiles) {
    graph <- .parse_smiles_graph(smiles)
    if (!isTRUE(graph$valid)) {
        return(list(
            structure_valid = FALSE,
            structure_message = graph$message,
            carboxyl_sites = NA_real_, hydroxyl_sites = NA_real_,
            alcohol_hydroxyl_sites = NA_real_, phenolic_hydroxyl_sites = NA_real_,
            ketone_sites = NA_real_, aldehyde_sites = NA_real_,
            carbonyl_sites = NA_real_, primary_amine_sites = NA_real_,
            secondary_amine_sites = NA_real_, tertiary_amine_sites = NA_real_,
            aromatic_nitrogen_sites = NA_real_, amide_sites = NA_real_,
            phosphate_acid_sites = NA_real_, sulfonic_acid_sites = NA_real_,
            thiol_sites = NA_real_, catechol_sites = NA_real_,
            acidic_sites = NA_real_, weak_acidic_sites = NA_real_,
            basic_sites = NA_real_, proton_acceptor_sites = NA_real_,
            alkali_binding_sites = NA_real_, alkali_chelation_motifs = NA_real_,
            max_exchangeable_protons = NA_real_, fmp10_reactive_sites = NA_real_,
            positive_mode_score = NA_real_, negative_mode_score = NA_real_,
            alkali_affinity_score = NA_real_, neutral_mass_score = NA_real_,
            positive_site_atoms = NA_character_, negative_site_atoms = NA_character_,
            alkali_site_atoms = NA_character_,
            structure_evidence = NA_character_,
            dehydration_sites = NA_real_, max_water_losses = NA_real_
        ))
    }

    if (grepl(".", smiles, fixed = TRUE)) {
        graph <- .strip_smiles_counterions(graph)
    }
    atoms <- graph$atoms
    n_atoms <- nrow(atoms)
    atom_ids <- seq_len(n_atoms)
    adj <- .smiles_adjacency(graph)
    perceived_aromatic <- atoms$aromatic |
        .smiles_kekule_aromatic_atoms(graph, adj$all_atoms, adj$all_orders)
    hydrogen_count <- .smiles_hydrogen_counts(atoms, adj)
    heavy_atoms <- adj$heavy_atoms
    heavy_orders <- adj$heavy_orders

    neutralised <- .neutralise_smiles_graph(
        atoms, heavy_atoms, heavy_orders, hydrogen_count, perceived_aromatic
    )
    atoms <- neutralised$atoms
    hydrogen_count <- neutralised$hydrogen_count
    graph$atoms <- atoms

    el <- atoms$element
    chg <- atoms$charge

    c_ids <- atom_ids[el == "C"]
    carbonyl_centres <- integer()
    if (length(c_ids)) {
        for (i in c_ids) {
            nb <- heavy_atoms[[i]]
            if (length(nb) && any(el[nb] == "O" & heavy_orders[[i]] >= 1.9)) {
                carbonyl_centres <- c(carbonyl_centres, i)
            }
        }
    }

    carboxyl_centres <- integer()
    amide_centres <- integer()
    ketone_centres <- integer()
    aldehyde_centres <- integer()
    carboxyl_oxygen <- integer()
    amide_nitrogen <- integer()
    carbonyl_oxygen <- integer()
    if (length(carbonyl_centres)) {
        for (i in carbonyl_centres) {
            nb <- heavy_atoms[[i]]
            ord <- heavy_orders[[i]]
            nb_el <- el[nb]
            dbl_o <- nb[nb_el == "O" & ord >= 1.9]
            if (length(dbl_o)) carbonyl_oxygen <- c(carbonyl_oxygen, dbl_o)
            single_o <- nb[nb_el == "O" & ord < 1.5]
            is_carboxyl <- FALSE
            if (length(single_o)) {
                for (o in single_o) {
                    if (adj$heavy_degree[[o]] == 1L && hydrogen_count[[o]] > 0) {
                        is_carboxyl <- TRUE
                        break
                    }
                }
            }
            if (is_carboxyl) {
                carboxyl_centres <- c(carboxyl_centres, i)
                carboxyl_oxygen <- c(carboxyl_oxygen, single_o)
            }
            single_n <- nb[nb_el == "N" & ord < 1.5]
            is_amide <- length(single_n) > 0L
            if (is_amide) {
                amide_centres <- c(amide_centres, i)
                amide_nitrogen <- c(amide_nitrogen, single_n)
            }
            if (!is_carboxyl && !is_amide) {
                subst <- nb[!(nb_el == "O" & ord >= 1.9)]
                n_c_sub <- sum(el[subst] == "C")
                if (n_c_sub == 2L) {
                    ketone_centres <- c(ketone_centres, i)
                } else if (n_c_sub == 1L && hydrogen_count[[i]] > 0) {
                    aldehyde_centres <- c(aldehyde_centres, i)
                }
            }
        }
        carboxyl_oxygen <- unique(carboxyl_oxygen)
        amide_nitrogen <- unique(amide_nitrogen)
        carbonyl_oxygen <- unique(carbonyl_oxygen)
    }

    o_oh_cand <- atom_ids[el == "O" & chg == 0L & hydrogen_count > 0 & adj$heavy_degree == 1L]
    hydroxyl_oxygen <- integer()
    phenolic_oxygen <- integer()
    phenolic_carbon <- integer()
    if (length(o_oh_cand)) {
        for (i in o_oh_cand) {
            if (heavy_orders[[i]][[1]] < 1.5) {
                att <- heavy_atoms[[i]][[1]]
                if (el[[att]] == "C") {
                    hydroxyl_oxygen <- c(hydroxyl_oxygen, i)
                    if (perceived_aromatic[[att]]) {
                        phenolic_oxygen <- c(phenolic_oxygen, i)
                        phenolic_carbon <- c(phenolic_carbon, att)
                    }
                }
            }
        }
        phenolic_carbon <- unique(phenolic_carbon)
    }
    alcohol_oxygen <- setdiff(hydroxyl_oxygen, c(carboxyl_oxygen, phenolic_oxygen))

    # Sulfonamides/phosphoramides and nitro, imine and nitrile nitrogens
    # are not amines. A quaternary ammonium has no proton-accepting lone pair.
    n_ids <- atom_ids[el == "N"]
    heteroamide_nitrogen <- integer()
    if (length(n_ids)) {
        for (i in n_ids) {
            centres <- heavy_atoms[[i]]
            centres <- centres[el[centres] %in% c("S", "P")]
            if (length(centres)) {
                for (j in centres) {
                    if (any(el[heavy_atoms[[j]]] == "O" & heavy_orders[[j]] >= 1.9)) {
                        heteroamide_nitrogen <- c(heteroamide_nitrogen, i)
                        break
                    }
                }
            }
        }
    }
    excluded_nitrogen <- union(amide_nitrogen, heteroamide_nitrogen)
    amine_nitrogen <- integer()
    if (length(n_ids)) {
        for (i in n_ids) {
            if (perceived_aromatic[[i]] || chg[[i]] < 0L || i %in% excluded_nitrogen) next
            nb <- heavy_atoms[[i]]
            ord <- heavy_orders[[i]]
            if (length(nb) <= 3L && all(ord < 1.5) && all(el[nb] == "C") &&
                (chg[[i]] == 0L || hydrogen_count[[i]] > 0)) {
                amine_nitrogen <- c(amine_nitrogen, i)
            }
        }
    }
    amine_degree <- adj$heavy_degree[amine_nitrogen]
    primary_amine <- sum(amine_degree == 1L & hydrogen_count[amine_nitrogen] >= 1)
    secondary_amine <- sum(amine_degree == 2L & hydrogen_count[amine_nitrogen] >= 1)
    tertiary_amine <- sum(amine_degree == 3L)
    aromatic_n <- sum(
        el == "N" & perceived_aromatic & chg <= 0L & hydrogen_count == 0
    )

    acidic_hetero_atoms <- function(centre, minimumDoubleO) {
        centres <- atom_ids[el == centre]
        if (!length(centres)) return(integer())
        out <- integer()
        for (i in centres) {
            nb <- heavy_atoms[[i]]
            ord <- heavy_orders[[i]]
            nb_el <- el[nb]
            double_o <- sum(nb_el == "O" & ord >= 1.9)
            if (double_o < minimumDoubleO) next
            single_o <- nb[nb_el == "O" & ord < 1.5]
            acidic_o <- single_o[hydrogen_count[single_o] > 0]
            if (length(acidic_o)) out <- c(out, acidic_o)
        }
        unique(out)
    }
    phosphate_oxygen <- acidic_hetero_atoms("P", 1L)
    sulfonic_oxygen <- acidic_hetero_atoms("S", 2L)
    phosphate_acid <- length(phosphate_oxygen)
    sulfonic_acid <- length(sulfonic_oxygen)
    thiol <- sum(el == "S" & hydrogen_count > 0)

    catechol <- 0L
    if (length(phenolic_carbon) >= 2L && nrow(graph$edges)) {
        is_pc <- logical(n_atoms)
        is_pc[phenolic_carbon] <- TRUE
        ef <- graph$edges$from
        et <- graph$edges$to
        pc_edges <- is_pc[ef] & is_pc[et] & ef != et
        if (any(pc_edges)) {
            u <- pmin(ef[pc_edges], et[pc_edges])
            v <- pmax(ef[pc_edges], et[pc_edges])
            catechol <- length(unique(u * (n_atoms + 1) + v))
        }
    }

    neutral_n <- atom_ids[el == "N" & chg == 0L &
        !(perceived_aromatic & hydrogen_count > 0) & !atom_ids %in% excluded_nitrogen]
    donor_atoms <- unique(c(
        atom_ids[el == "O" & chg <= 0L],
        setdiff(neutral_n, amide_nitrogen),
        atom_ids[el == "S" & chg <= 0L]
    ))
    donor_pairs <- 0L
    if (length(donor_atoms) >= 2L) {
        is_donor <- logical(n_atoms)
        is_donor[donor_atoms] <- TRUE
        stride <- n_atoms + 1
        pair_keys <- numeric()
        if (nrow(graph$edges)) {
            ef <- graph$edges$from
            et <- graph$edges$to
            d_edges <- is_donor[ef] & is_donor[et] & ef != et
            if (any(d_edges)) {
                pair_keys <- pmin(ef[d_edges], et[d_edges]) * stride +
                    pmax(ef[d_edges], et[d_edges])
            }
        }
        heavy_idx <- which(el != "H" & adj$heavy_degree >= 2L)
        for (w in heavy_idx) {
            nb <- heavy_atoms[[w]]
            d <- nb[is_donor[nb]]
            nd <- length(d)
            if (nd >= 2L) {
                for (a in seq_len(nd - 1L)) {
                    da <- d[[a]]
                    for (b in seq.int(a + 1L, nd)) {
                        db <- d[[b]]
                        if (da < db) {
                            pair_keys <- c(pair_keys, da * stride + db)
                        } else if (db < da) {
                            pair_keys <- c(pair_keys, db * stride + da)
                        }
                    }
                }
            }
        }
        donor_pairs <- length(unique(pair_keys))
    }
    chelation_motifs <- max(
        length(carboxyl_centres) + catechol + phosphate_acid + sulfonic_acid,
        donor_pairs
    )

    n_oxide_oxygen <- integer()
    o_neg_cand <- atom_ids[el == "O" & chg == -1L & adj$heavy_degree == 1L]
    if (length(o_neg_cand)) {
        for (i in o_neg_cand) {
            if (heavy_orders[[i]][[1L]] < 1.5) {
                n_att <- heavy_atoms[[i]][[1L]]
                if (el[[n_att]] == "N" && chg[[n_att]] == 1L &&
                    hydrogen_count[[n_att]] == 0) {
                    other_nb <- setdiff(heavy_atoms[[n_att]], i)
                    if (length(other_nb) >= 2L && all(el[other_nb] == "C")) {
                        n_oxide_oxygen <- c(n_oxide_oxygen, i)
                    }
                }
            }
        }
    }

    strong_acid <- length(carboxyl_centres) + phosphate_acid + sulfonic_acid
    medium_acid <- length(phenolic_oxygen) + thiol
    weak_acid <- length(alcohol_oxygen)
    basic_sites <- primary_amine + secondary_amine + tertiary_amine +
        aromatic_n + length(n_oxide_oxygen)
    proton_acceptors <- length(unique(c(
        carbonyl_oxygen,
        atom_ids[el == "O" & hydrogen_count == 0 & chg <= 0L],
        setdiff(neutral_n, amide_nitrogen)
    )))

    net_charge_final <- sum(chg)
    n_perm_organic_cations <- 0L
    if (any(chg > 0L)) {
        for (i in which(chg > 0L & el %in% c("N", "P", "S", "O", "C"))) {
            nb <- heavy_atoms[[i]]
            if (!length(nb) || !any(chg[nb] < 0L)) {
                n_perm_organic_cations <- n_perm_organic_cations + 1L
            }
        }
    }
    positive_score <- if (net_charge_final > 0L) {
        1
    } else if (n_perm_organic_cations > 0L) {
        min(1, 0.88 + 0.04 * basic_sites)
    } else if (basic_sites > 0L) {
        min(1, 0.78 + 0.07 * basic_sites)
    } else if (proton_acceptors > 0L) {
        min(0.72, 0.42 + 0.05 * proton_acceptors)
    } else if (any(perceived_aromatic)) {
        0.3
    } else {
        0.2
    }
    negative_score <- if (strong_acid > 0L) {
        min(1, 0.82 + 0.06 * strong_acid)
    } else if (medium_acid > 0L) {
        min(0.78, 0.58 + 0.05 * medium_acid)
    } else if (weak_acid > 0L) {
        min(0.5, 0.3 + 0.03 * weak_acid)
    } else {
        0.15
    }
    alkali_score <- if (!length(donor_atoms)) {
        0.15
    } else {
        min(1, 0.35 + 0.08 * min(length(donor_atoms), 5L) +
            0.12 * min(chelation_motifs, 2L))
    }
    neutral_score <- if (net_charge_final == 0L) 1 else 0.4
    fmp10_sites <- primary_amine + secondary_amine + length(phenolic_oxygen)
    dehydration <- if (length(alcohol_oxygen)) {
        .smiles_dehydration_capacity(
            graph = graph, adj = adj, aromatic = perceived_aromatic
        )
    } else {
        list(dehydration_sites = 0L, max_water_losses = 0L)
    }

    atom_labels <- function(ids) {
        ids <- sort(unique(as.integer(ids)))
        if (!length(ids)) {
            return("none")
        }
        paste0(el[ids], ids, collapse = ",")
    }
    positive_atoms <- unique(c(
        setdiff(neutral_n, amide_nitrogen), carbonyl_oxygen,
        atom_ids[el == "O" & hydrogen_count == 0 & chg <= 0L]
    ))
    negative_atoms <- unique(c(
        carboxyl_oxygen, phosphate_oxygen, sulfonic_oxygen, phenolic_oxygen,
        atom_ids[el == "S" & hydrogen_count > 0]
    ))
    positive_site_atoms <- atom_labels(positive_atoms)
    negative_site_atoms <- atom_labels(negative_atoms)
    alkali_site_atoms <- atom_labels(donor_atoms)

    evidence <- paste0(
        "carboxyl=", length(carboxyl_centres),
        "; alcohol-OH=", length(alcohol_oxygen),
        "; phenolic-OH=", length(phenolic_oxygen),
        "; ketone=", length(ketone_centres),
        "; amine=", primary_amine + secondary_amine + tertiary_amine,
        "; acidic-sites=", strong_acid + medium_acid,
        "; proton-acceptors=", proton_acceptors,
        "; alkali-donors=", length(donor_atoms),
        "; chelation-motifs=", chelation_motifs,
        "; positive-atoms=", positive_site_atoms,
        "; negative-atoms=", negative_site_atoms,
        "; alkali-atoms=", alkali_site_atoms
    )

    list(
        structure_valid = TRUE,
        structure_message = "parsed",
        carboxyl_sites = length(carboxyl_centres),
        hydroxyl_sites = length(hydroxyl_oxygen),
        alcohol_hydroxyl_sites = length(alcohol_oxygen),
        phenolic_hydroxyl_sites = length(phenolic_oxygen),
        ketone_sites = length(ketone_centres),
        aldehyde_sites = length(aldehyde_centres),
        carbonyl_sites = length(carbonyl_centres),
        primary_amine_sites = primary_amine,
        secondary_amine_sites = secondary_amine,
        tertiary_amine_sites = tertiary_amine,
        aromatic_nitrogen_sites = aromatic_n,
        amide_sites = length(amide_centres),
        phosphate_acid_sites = phosphate_acid,
        sulfonic_acid_sites = sulfonic_acid,
        thiol_sites = thiol,
        catechol_sites = catechol,
        acidic_sites = strong_acid + medium_acid,
        weak_acidic_sites = weak_acid,
        basic_sites = basic_sites,
        proton_acceptor_sites = proton_acceptors,
        alkali_binding_sites = length(donor_atoms),
        alkali_chelation_motifs = chelation_motifs,
        max_exchangeable_protons = strong_acid + medium_acid,
        fmp10_reactive_sites = fmp10_sites,
        positive_mode_score = positive_score,
        negative_mode_score = negative_score,
        alkali_affinity_score = alkali_score,
        neutral_mass_score = neutral_score,
        positive_site_atoms = positive_site_atoms,
        negative_site_atoms = negative_site_atoms,
        alkali_site_atoms = alkali_site_atoms,
        structure_evidence = evidence,
        dehydration_sites = dehydration$dehydration_sites,
        max_water_losses = dehydration$max_water_losses
    )
}

#' Decompose explicit functional groups in SMILES strings
#'
#' A lightweight, dependency-free SMILES graph parser identifies common
#' metabolite functional groups and derives interpretable positive-ion,
#' negative-ion, alkali-binding, and neutral-mass priors. Disconnected simple
#' inorganic counter-ions (such as `[Na+]`, `[K+]`, `[Ca+2]`, `[Cl-]`, `[OH-]`,
#' and `[NH4+]`) are stripped when an organic carbon-containing component
#' remains, and deprotonated acidic anions and protonated non-quaternary cations
#' are neutralised at the graph level before scoring while preserving permanent
#' organic cations and their counter-balanced zwitterionic anions. The parser is
#' intended for candidate prioritization rather than pKa, proton-affinity, or
#' quantum chemistry calculations. Stereochemistry is accepted but does not
#' change the counts.
#'
#' @details
#' Permanent organic cations (quaternary ammonium `[N+]`, heteroaromatic `[n+]`,
#' sulfonium `[S+]`, phosphonium `[P+]`, excluding dipolar bonds such as nitro
#' `[N+](=O)[O-]` or N-oxide `[N+][O-]`) receive a high positive-mode prior even
#' in net-neutral zwitterions (`positive_mode_score >= 0.88`). Dipolar amine and
#' heteroaromatic N-oxides (`R3[N+][O-]`) retain their `[N+][O-]` bond during
#' neutralisation and contribute a basic `[O-]` protonation site
#' (`positive_mode_score >= 0.78`), whereas non-basic nitro groups do not. In inner salts
#' such as betaine, carnitine, phosphatidylcholine, and sphingomyelin, the
#' permanent quaternary `[N+]` balances one intramolecular carboxylate or
#' phosphodiester `[O-]` (`net_charge == 0`), so that counter-balanced `[O-]` is
#' not protonated into a free carboxylic or phosphoric acid site for
#' `[M-H]-` deprotonation (`carboxyl_sites == 0` / `phosphate_acid_sites == 0`).
#'
#' @param smiles Character vector of SMILES strings.
#' @param backend Currently `"auto"` and `"native"` both use SpaMTP's native
#'   parser. The argument reserves a stable extension point for optional
#'   chemistry toolkits.
#' @param strict Stop when any SMILES cannot be parsed. When `FALSE`, invalid
#'   rows are returned with `structure_valid = FALSE` and missing features.
#' @param BPPARAM BiocParallel execution parameters; serial by default.
#'
#' @return A data frame with functional-group counts, ion-mode scores, and a
#'   human-readable `structure_evidence` field, carrying attribute
#'   `spamtp_smiles_engine_version`. `dehydration_sites` counts alcohol OH
#'   groups on saturated, non-aromatic carbons with an adjacent carbon-bound
#'   hydrogen available for local elimination. `max_water_losses` is the
#'   supported bound, capped at two: paired losses require distinct OH groups
#'   and sufficient donor hydrogens in one connected component while preserving
#'   carbon valence. Carboxylic acids, phenols and ethers do not supply
#'   alcohol-elimination sites. These fields encode structural compatibility;
#'   fragmentation abundance, rearrangements and reaction energetics require
#'   additional evidence. Invalid structures have missing values.
#' @examples
#' deconvolveSMILES(c("CCO", "CC(O)C(O)=O"))
#' @export
deconvolveSMILES <- function(
    smiles, backend = c("auto", "native"),
    strict = FALSE,
    BPPARAM = BiocParallel::SerialParam()
) {
    backend <- match.arg(backend)
    smiles <- as.character(smiles)
    if (!length(smiles)) {
        out <- data.frame(
            smiles = character(), structure_backend = character(),
            structure_valid = logical(), stringsAsFactors = FALSE
        )
        attr(out, "spamtp_smiles_engine_version") <- .SPAMTP_SMILES_ENGINE_VERSION
        return(out)
    }
    unique_smiles <- unique(smiles)
    parsed <- BiocParallel::bplapply(
        unique_smiles, .deconvolve_smiles_one,
        BPPARAM = BPPARAM
    )
    valid <- vapply(parsed, `[[`, logical(1), "structure_valid")
    if (isTRUE(strict) && any(!valid)) {
        bad <- unique_smiles[!valid]
        messages <- vapply(
            parsed[!valid],
            `[[`,
            character(1),
            "structure_message"
        )
        bad_labels <- paste0(bad, " (", messages, ")")
        stop(
            "Could not parse SMILES: ",
            paste(bad_labels, collapse = "; "),
            call. = FALSE
        )
    }
    char_fields <- c(
        "structure_message", "positive_site_atoms", "negative_site_atoms",
        "alkali_site_atoms", "structure_evidence"
    )
    num_fields <- c(
        "carboxyl_sites", "hydroxyl_sites", "alcohol_hydroxyl_sites",
        "phenolic_hydroxyl_sites", "ketone_sites", "aldehyde_sites",
        "carbonyl_sites", "primary_amine_sites", "secondary_amine_sites",
        "tertiary_amine_sites", "aromatic_nitrogen_sites", "amide_sites",
        "phosphate_acid_sites", "sulfonic_acid_sites", "thiol_sites",
        "catechol_sites", "acidic_sites", "weak_acidic_sites", "basic_sites",
        "proton_acceptor_sites", "alkali_binding_sites",
        "alkali_chelation_motifs", "max_exchangeable_protons",
        "fmp10_reactive_sites", "positive_mode_score", "negative_mode_score",
        "alkali_affinity_score", "neutral_mass_score",
        "dehydration_sites", "max_water_losses"
    )
    cols <- list(
        smiles = unique_smiles,
        structure_backend = rep("SpaMTP-native", length(unique_smiles)),
        structure_valid = valid,
        structure_message = vapply(parsed, `[[`, character(1), "structure_message")
    )
    for (field in num_fields) {
        cols[[field]] <- vapply(parsed, function(x) as.numeric(x[[field]]), numeric(1))
    }
    for (field in setdiff(char_fields, "structure_message")) {
        cols[[field]] <- vapply(parsed, `[[`, character(1), field)
    }
    ordered_names <- c(
        "smiles", "structure_backend", "structure_valid", "structure_message",
        num_fields[seq_len(28L)],
        "positive_site_atoms", "negative_site_atoms", "alkali_site_atoms",
        "structure_evidence", "dehydration_sites", "max_water_losses"
    )
    result <- as.data.frame(
        cols[ordered_names],
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
    result <- result[match(smiles, result$smiles), , drop = FALSE]
    rownames(result) <- NULL
    attr(result, "spamtp_smiles_engine_version") <- .SPAMTP_SMILES_ENGINE_VERSION
    result
}

#' Add SMILES-derived structural features to a metabolite database
#'
#' @param db A `data.frame`, `data.table`, or `S4Vectors::DataFrame` containing
#'   a SMILES column.
#' @param smilesColumn Column containing SMILES. When `NULL`, SpaMTP detects
#'   `iso_smiles`, `canonical_smiles`, or `smiles`.
#' @param backend Parser backend passed to [deconvolveSMILES()].
#' @param overwrite Replace existing feature values. By default only absent or
#'   missing values are filled.
#' @param strict Passed to [deconvolveSMILES()].
#' @param BPPARAM BiocParallel parameters passed to [deconvolveSMILES()].
#'
#' @return `db` (preserving `S4Vectors::DataFrame` when supplied) with
#'   structure-derived columns appended or completed and the engine version
#'   recorded in attribute (and `S4Vectors::metadata()` for `DataFrame` output)
#'   `spamtp_smiles_engine_version`.
#' @examples
#' compounds <- S4Vectors::DataFrame(smiles = c("CCO", "CC(O)C(O)=O"))
#' annotated <- annotateSMILESStructure(compounds)
#' annotated[, c("smiles", "alcohol_hydroxyl_sites", "carboxyl_sites")]
#' @export
annotateSMILESStructure <- function(
    db, smilesColumn = NULL,
    backend = c("auto", "native"),
    overwrite = FALSE, strict = FALSE,
    BPPARAM = BiocParallel::SerialParam()
) {
    if (!.isTabular(db)) {
        stop("db must be a data.frame, data.table, or S4Vectors::DataFrame.")
    }
    input_version <- .smiles_features_version(db)
    was_s4_df <- methods::is(db, "DataFrame")
    s4_rownames <- if (was_s4_df) rownames(db) else NULL
    db <- .asDataFrameInput(db)
    existing_bound <- if ("max_exchangeable_protons" %in% names(db)) {
        is.finite(.parseNumeric(db$max_exchangeable_protons))
    } else {
        rep(FALSE, nrow(db))
    }
    existing_bound_source <- if ("proton_bound_source" %in% names(db)) {
        as.character(db$proton_bound_source)
    } else {
        rep(NA_character_, nrow(db))
    }
    backend <- match.arg(backend)
    if (is.null(smilesColumn)) {
        choices <- c("iso_smiles", "canonical_smiles", "smiles", "SMILES")
        detected <- choices[choices %in% names(db)]
        smilesColumn <- if (length(detected)) detected[[1]] else NULL
    }
    if (is.null(smilesColumn) || !smilesColumn %in% names(db)) {
        stop("No SMILES column was found in db.")
    }
    had_engine_columns <- any(c(
        "structure_valid", "structure_backend", "structure_evidence",
        "positive_mode_score", "negative_mode_score"
    ) %in% names(db)) ||
        any(!is.na(existing_bound_source) &
            existing_bound_source == "SMILES-inferred") ||
        !is.null(input_version)
    features <- deconvolveSMILES(db[[smilesColumn]],
        backend = backend,
        strict = strict, BPPARAM = BPPARAM
    )
    feature_names <- setdiff(names(features), "smiles")
    retained_preexisting <- FALSE
    retained_structural <- FALSE
    for (column in feature_names) {
        if (!column %in% names(db) || isTRUE(overwrite)) {
            db[[column]] <- features[[column]]
        } else {
            missing <- is.na(db[[column]])
            if (is.character(db[[column]])) missing <- missing | !nzchar(db[[column]])
            if (any(!missing)) {
                retained_preexisting <- TRUE
                if (!identical(column, "max_exchangeable_protons") ||
                    any(!missing & !is.na(existing_bound_source) &
                        existing_bound_source == "SMILES-inferred")) {
                    retained_structural <- TRUE
                }
            }
            db[[column]][missing] <- features[[column]][missing]
        }
    }
    if (!isTRUE(overwrite) && isTRUE(had_engine_columns) &&
        isTRUE(retained_structural) && .is_stale_smiles_version(input_version)) {
        ver_label <- if (is.null(input_version) || !length(input_version) ||
            is.na(input_version) || !nzchar(input_version)) {
            "unversioned"
        } else {
            as.character(input_version[[1L]])
        }
        warning(
            "Retaining pre-existing SMILES structural columns from ",
            ver_label, " input because overwrite = FALSE; set ",
            "overwrite = TRUE to recompute with SMILES engine ",
            .SPAMTP_SMILES_ENGINE_VERSION, ".",
            call. = FALSE
        )
    }
    db$structure_smiles <- as.character(db[[smilesColumn]])
    keep_provided <- !isTRUE(overwrite) & existing_bound &
        (is.na(existing_bound_source) |
            existing_bound_source != "SMILES-inferred")
    db$proton_bound_source <- ifelse(
        keep_provided,
        "provided",
        ifelse(features$structure_valid, "SMILES-inferred", "unavailable")
    )
    out_version <- if (isTRUE(overwrite) || !retained_preexisting) {
        .SPAMTP_SMILES_ENGINE_VERSION
    } else {
        input_version
    }
    if (was_s4_df) {
        out <- S4Vectors::DataFrame(db, check.names = FALSE)
        rownames(out) <- s4_rownames
        attr(out, "spamtp_smiles_engine_version") <- out_version
        S4Vectors::metadata(out)$spamtp_smiles_engine_version <- out_version
        return(out)
    }
    attr(db, "spamtp_smiles_engine_version") <- out_version
    db
}
