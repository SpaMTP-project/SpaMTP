#### Lightweight SMILES decomposition and ionisation priors #################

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
    element <- paste0(
        toupper(substring(raw_element, 1L, 1L)),
        substring(raw_element, 2L)
    )

    explicit_h <- 0L
    if (element != "H") {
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
    charge_hits <- gregexpr("[+-][0-9]+|[+-]+", content, perl = TRUE)
    charge_tokens <- regmatches(content, charge_hits)[[1]]
    if (length(charge_tokens) && !identical(charge_tokens, character(0))) {
        charge <- sum(vapply(charge_tokens, function(x) {
            sign <- if (substring(x, 1L, 1L) == "+") 1L else -1L
            digits <- gsub("[^0-9]", "", x)
            magnitude <- if (nzchar(digits)) as.integer(digits) else nchar(x)
            sign * magnitude
        }, integer(1)))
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
    state <- new.env(parent = emptyenv())
    state$n_atoms <- state$n_edges <- 0L
    n_chars <- nchar(smiles)
    state$elements <- character(n_chars)
    state$aromatic <- logical(n_chars)
    state$bracket <- logical(n_chars)
    state$explicit_h <- integer(n_chars)
    state$charge <- integer(n_chars)
    state$edge_from <- integer(n_chars)
    state$edge_to <- integer(n_chars)
    state$edge_order <- numeric(n_chars)
    state$current <- NA_integer_
    branch_stack <- integer()
    rings <- list()
    state$pending_bond <- NA_real_
    position <- 1L
    n_chars <- nchar(smiles)
    error_message <- NULL

    add_atom <- function(atom) {
        state$n_atoms <- state$n_atoms + 1L
        new_id <- state$n_atoms
        state$elements[new_id] <- atom$element
        state$aromatic[new_id] <- atom$aromatic
        state$bracket[new_id] <- atom$bracket
        state$explicit_h[new_id] <- atom$explicit_h
        state$charge[new_id] <- atom$charge
        if (!is.na(state$current)) {
            order <- state$pending_bond
            if (is.na(order)) {
                order <- if (state$aromatic[[state$current]] && atom$aromatic) 1.5 else 1
            }
            state$n_edges <- state$n_edges + 1L
            state$edge_from[state$n_edges] <- state$current
            state$edge_to[state$n_edges] <- new_id
            state$edge_order[state$n_edges] <- order
        }
        state$current <- new_id
        state$pending_bond <- NA_real_
    }

    while (position <= n_chars && is.null(error_message)) {
        char <- substring(smiles, position, position)
        two_chars <- if (position < n_chars) {
            substring(smiles, position, position + 1L)
        } else {
            ""
        }

        if (char == "[") {
            remainder <- substring(smiles, position)
            close <- regexpr("]", remainder, fixed = TRUE)[[1]]
            if (close < 0L) {
                error_message <- "unclosed state$bracket atom"
                next
            }
            token <- substring(smiles, position, position + close - 1L)
            atom <- .parse_bracket_atom(token)
            if (is.null(atom)) {
                error_message <- paste0("unsupported state$bracket atom ", token)
                next
            }
            add_atom(atom)
            position <- position + close
            next
        }

        if (two_chars %in% c("Cl", "Br")) {
            add_atom(list(
                element = two_chars, aromatic = FALSE, bracket = FALSE,
                explicit_h = 0L, charge = 0L
            ))
            position <- position + 2L
            next
        }

        if (char %in% c(
            "B", "C", "N", "O", "P", "S", "F", "I",
            "b", "c", "n", "o", "p", "s"
        )) {
            is_aromatic <- char %in% c("b", "c", "n", "o", "p", "s")
            add_atom(list(
                element = toupper(char), aromatic = is_aromatic, bracket = FALSE,
                explicit_h = 0L, charge = 0L
            ))
            position <- position + 1L
            next
        }

        if (char == "(") {
            if (is.na(state$current)) {
                error_message <- "branch without a preceding atom"
            } else {
                branch_stack <- c(branch_stack, state$current)
            }
            position <- position + 1L
            next
        }
        if (char == ")") {
            if (!length(branch_stack)) {
                error_message <- "unmatched closing branch"
            } else {
                state$current <- branch_stack[[length(branch_stack)]]
                branch_stack <- branch_stack[-length(branch_stack)]
            }
            position <- position + 1L
            next
        }
        if (char %in% c("-", "=", "#", ":")) {
            state$pending_bond <- c("-" = 1, "=" = 2, "#" = 3, ":" = 1.5)[[char]]
            position <- position + 1L
            next
        }
        if (char %in% c("/", "\\", "@")) {
            position <- position + 1L
            next
        }
        if (char == ".") {
            state$current <- NA_integer_
            state$pending_bond <- NA_real_
            position <- position + 1L
            next
        }

        if (grepl("[0-9]", char) || char == "%") {
            if (is.na(state$current)) {
                error_message <- "ring closure without a preceding atom"
                next
            }
            if (char == "%") {
                if (position + 2L > n_chars) {
                    error_message <- "incomplete two-digit ring closure"
                    next
                }
                ring_label <- substring(smiles, position + 1L, position + 2L)
                if (!grepl("^[0-9]{2}$", ring_label)) {
                    error_message <- "invalid two-digit ring closure"
                    next
                }
                position <- position + 3L
            } else {
                ring_label <- char
                position <- position + 1L
            }
            previous <- rings[[ring_label]]
            if (is.null(previous)) {
                rings[[ring_label]] <- list(atom = state$current, order = state$pending_bond)
            } else {
                order <- state$pending_bond
                if (is.na(order)) order <- previous$order
                if (is.na(order)) {
                    order <- if (state$aromatic[[state$current]] && state$aromatic[[previous$atom]]) 1.5 else 1
                }
                state$n_edges <- state$n_edges + 1L
                state$edge_from[state$n_edges] <- previous$atom
                state$edge_to[state$n_edges] <- state$current
                state$edge_order[state$n_edges] <- order
                rings[[ring_label]] <- NULL
            }
            state$pending_bond <- NA_real_
            next
        }

        error_message <- paste0("unsupported SMILES token '", char, "'")
    }

    if (is.null(error_message) && length(branch_stack)) {
        error_message <- "unclosed branch"
    }
    if (is.null(error_message) && length(rings)) {
        error_message <- "unclosed ring"
    }
    if (!state$n_atoms && is.null(error_message)) error_message <- "no atoms"
    if (!is.null(error_message)) {
        return(.empty_smiles_graph(message = error_message))
    }

    list(
        atoms = data.frame(
            element = state$elements[seq_len(state$n_atoms)], aromatic = state$aromatic[seq_len(state$n_atoms)], bracket = state$bracket[seq_len(state$n_atoms)],
            explicit_h = state$explicit_h[seq_len(state$n_atoms)], charge = state$charge[seq_len(state$n_atoms)], stringsAsFactors = FALSE
        ),
        edges = data.frame(
            from = state$edge_from[seq_len(state$n_edges)], to = state$edge_to[seq_len(state$n_edges)], order = state$edge_order[seq_len(state$n_edges)],
            stringsAsFactors = FALSE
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

.smiles_kekule_aromatic_atoms <- function(graph) {
    n_atoms <- nrow(graph$atoms)
    perceived <- rep(FALSE, n_atoms)
    if (n_atoms < 6L || sum(graph$edges$order == 2) < 3L) {
        return(perceived)
    }

    allowed <- graph$atoms$element %in% c("C", "N")
    # Adjacency lists in bond order: each bond is listed from both of its ends.
    edges <- graph$edges
    bond_ends <- order(rep(seq_len(nrow(edges)), 2L))
    end_atom <- factor(
        c(edges$from, edges$to)[bond_ends],
        levels = seq_len(n_atoms)
    )
    adjacent_atoms <- unname(split(c(edges$to, edges$from)[bond_ends], end_atom))
    adjacent_orders <- unname(split(rep(edges$order, 2L)[bond_ends], end_atom))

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

            any(vapply(seq_along(candidates), function(i) {
                walk(
                    candidates[[i]],
                    c(path, candidates[[i]]),
                    c(orders, candidate_orders[[i]])
                )
            }, logical(1)))
        }

        walk(start, start, numeric())
    }

    candidates <- which(allowed)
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

# Count local alcohol-elimination motifs, without predicting fragmentation
# abundance or a gas-phase rearrangement mechanism. The supported bound is two
# waters. A pair must use distinct OH groups and available beta hydrogens in
# the same connected component; one hydrogen cannot supply two eliminations.
.smiles_dehydration_capacity <- function(smiles = NULL, graph = NULL) {
    unknown <- list(dehydration_sites = NA_real_, max_water_losses = NA_real_)
    if (is.null(graph)) graph <- .parse_smiles_graph(smiles)
    if (!isTRUE(graph$valid) || !nrow(graph$atoms)) {
        return(unknown)
    }

    atoms <- graph$atoms
    atom_ids <- seq_len(nrow(atoms))
    neighbours <- lapply(atom_ids, function(i) .smiles_neighbours(graph, i))
    heavy <- lapply(neighbours, function(x) {
        keep <- atoms$element[x$atom] != "H"
        list(atom = x$atom[keep], order = x$order[keep])
    })
    aromatic <- atoms$aromatic | .smiles_kekule_aromatic_atoms(graph)
    hydrogen <- vapply(atom_ids, function(i) {
        n <- neighbours[[i]]
        attached <- sum(atoms$element[n$atom] == "H")
        if (atoms$bracket[[i]]) {
            return(atoms$explicit_h[[i]] + attached)
        }
        # Explicit H atoms consume valence too. Count them once, even when the
        # connected C or O is written as an unbracketed organic-subset atom.
        target <- if (atoms$element[[i]] == "C") {
            4
        } else {
            if (atoms$element[[i]] == "O") 2 else 0
        }
        attached + max(0, target - sum(n$order))
    }, numeric(1))
    valence <- vapply(heavy, function(n) sum(n$order), numeric(1)) + hydrogen
    neutral_carbon <- atoms$element == "C" & atoms$charge == 0 &
        !aromatic & valence == 4
    saturated_carbon <- neutral_carbon & vapply(
        heavy, function(n) all(n$order == 1), logical(1)
    )
    hydroxyl <- atom_ids[vapply(atom_ids, function(i) {
        n <- heavy[[i]]
        atoms$element[[i]] == "O" && atoms$charge[[i]] == 0 &&
            !aromatic[[i]] && hydrogen[[i]] == 1 &&
            length(n$atom) == 1L && n$order[[1]] == 1 &&
            saturated_carbon[[n$atom[[1]]]]
    }, logical(1))]

    events <- lapply(hydroxyl, function(oxygen) {
        alpha <- heavy[[oxygen]]$atom[[1]]
        n <- heavy[[alpha]]
        beta <- n$atom[n$order == 1 & neutral_carbon[n$atom] &
            hydrogen[n$atom] >= 1]
        if (!length(beta)) {
            return(NULL)
        }
        data.frame(oxygen = oxygen, alpha = alpha, beta = beta)
    })
    events <- do.call(rbind, events)
    if (is.null(events) || !nrow(events)) {
        return(list(dehydration_sites = 0L, max_water_losses = 0L))
    }
    sites <- length(unique(events$oxygen))
    capacity <- list(dehydration_sites = sites, max_water_losses = 1L)
    if (sites < 2L) {
        return(capacity)
    }

    # Disconnected SMILES components cannot lend each other elimination sites.
    component <- integer(nrow(atoms))
    for (start in atom_ids) {
        if (component[[start]] != 0L) next
        pending <- start
        component[[start]] <- start
        while (length(pending)) {
            current <- pending[[length(pending)]]
            pending <- pending[-length(pending)]
            adjacent <- neighbours[[current]]$atom
            fresh <- adjacent[component[adjacent] == 0L]
            component[fresh] <- start
            pending <- c(pending, fresh)
        }
    }

    compatible <- function(first, second) {
        if (first$oxygen == second$oxygen ||
            component[[first$alpha]] != component[[second$alpha]]) {
            return(FALSE)
        }
        used_h <- tabulate(c(first$beta, second$beta), nbins = nrow(atoms))
        if (any(used_h > hydrogen)) {
            return(FALSE)
        }

        # Each event removes one C-O bond and increases an adjacent C-C bond by
        # one. Check the resulting carbon valences explicitly. Both starting bonds
        # are single, so even two increments on a shared bond stop at a triple bond.
        final_valence <- valence - used_h
        final_valence[first$alpha] <- final_valence[first$alpha] - 1
        final_valence[second$alpha] <- final_valence[second$alpha] - 1
        for (event in list(first, second)) {
            final_valence[c(event$alpha, event$beta)] <-
                final_valence[c(event$alpha, event$beta)] + 1
        }
        changed <- unique(c(first$alpha, first$beta, second$alpha, second$beta))
        all(final_valence[changed] == 4)
    }
    for (i in seq_len(nrow(events) - 1L)) {
        for (j in seq.int(i + 1L, nrow(events))) {
            if (compatible(
                events[i, , drop = FALSE],
                events[j, , drop = FALSE]
            )) {
                capacity$max_water_losses <- 2L
                return(capacity)
            }
        }
    }
    capacity
}

.deconvolve_smiles_one <- function(smiles) {
    graph <- .parse_smiles_graph(smiles)
    empty <- list(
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
    )
    if (!isTRUE(graph$valid)) {
        return(empty)
    }

    atoms <- graph$atoms
    atom_ids <- seq_len(nrow(atoms))
    perceived_aromatic <- atoms$aromatic |
        .smiles_kekule_aromatic_atoms(graph)
    hydrogen_count <- vapply(
        atom_ids, function(i) .smiles_hydrogen_count(graph, i), numeric(1)
    )
    neighbours <- lapply(atom_ids, function(i) .smiles_neighbours(graph, i))
    heavy_neighbours <- lapply(neighbours, function(x) {
        keep <- atoms$element[x$atom] != "H"
        list(atom = x$atom[keep], order = x$order[keep])
    })

    carbonyl_centres <- atom_ids[vapply(atom_ids, function(i) {
        if (atoms$element[[i]] != "C") {
            return(FALSE)
        }
        n <- heavy_neighbours[[i]]
        any(atoms$element[n$atom] == "O" & n$order >= 1.9)
    }, logical(1))]

    carboxyl_centres <- carbonyl_centres[vapply(carbonyl_centres, function(i) {
        n <- heavy_neighbours[[i]]
        oxygen <- n$atom[atoms$element[n$atom] == "O" & n$order < 1.5]
        any(vapply(oxygen, function(o) {
            on <- heavy_neighbours[[o]]
            length(on$atom) == 1L &&
                (hydrogen_count[[o]] > 0 || atoms$charge[[o]] < 0)
        }, logical(1)))
    }, logical(1))]

    amide_centres <- carbonyl_centres[vapply(carbonyl_centres, function(i) {
        n <- heavy_neighbours[[i]]
        any(atoms$element[n$atom] == "N" & n$order < 1.5)
    }, logical(1))]

    ketone_centres <- setdiff(
        carbonyl_centres,
        c(carboxyl_centres, amide_centres)
    )
    ketone_centres <- ketone_centres[vapply(ketone_centres, function(i) {
        n <- heavy_neighbours[[i]]
        substituents <- n$atom[!(atoms$element[n$atom] == "O" & n$order >= 1.9)]
        sum(atoms$element[substituents] == "C") == 2L
    }, logical(1))]
    aldehyde_centres <- setdiff(
        carbonyl_centres,
        c(carboxyl_centres, amide_centres)
    )
    aldehyde_centres <- aldehyde_centres[vapply(aldehyde_centres, function(i) {
        n <- heavy_neighbours[[i]]
        substituents <- n$atom[!(atoms$element[n$atom] == "O" & n$order >= 1.9)]
        sum(atoms$element[substituents] == "C") == 1L && hydrogen_count[[i]] > 0
    }, logical(1))]

    hydroxyl_oxygen <- atom_ids[vapply(atom_ids, function(i) {
        if (atoms$element[[i]] != "O" || atoms$charge[[i]] != 0) {
            return(FALSE)
        }
        n <- heavy_neighbours[[i]]
        length(n$atom) == 1L && n$order[[1]] < 1.5 && hydrogen_count[[i]] > 0 &&
            atoms$element[n$atom] == "C"
    }, logical(1))]
    carboxyl_oxygen <- unique(unlist(lapply(carboxyl_centres, function(i) {
        n <- heavy_neighbours[[i]]
        n$atom[atoms$element[n$atom] == "O" & n$order < 1.5]
    }), use.names = FALSE))
    phenolic_oxygen <- hydroxyl_oxygen[vapply(hydroxyl_oxygen, function(i) {
        attached <- heavy_neighbours[[i]]$atom
        length(attached) == 1L && perceived_aromatic[[attached]] &&
            atoms$element[[attached]] == "C"
    }, logical(1))]
    alcohol_oxygen <- setdiff(
        hydroxyl_oxygen,
        c(carboxyl_oxygen, phenolic_oxygen)
    )

    amide_nitrogen <- unique(unlist(lapply(amide_centres, function(i) {
        n <- heavy_neighbours[[i]]
        n$atom[atoms$element[n$atom] == "N" & n$order < 1.5]
    }), use.names = FALSE))
    # Sulfonamides/phosphoramides and nitro, imine and nitrile nitrogens
    # are not amines. A quaternary ammonium has no proton-accepting lone pair.
    heteroamide_nitrogen <- atom_ids[vapply(atom_ids, function(i) {
        if (atoms$element[i] != "N") return(FALSE)
        centres <- heavy_neighbours[[i]]$atom
        centres <- centres[atoms$element[centres] %in% c("S", "P")]
        any(vapply(centres, function(j) {
            n <- heavy_neighbours[[j]]
            any(atoms$element[n$atom] == "O" & n$order >= 1.9)
        }, logical(1)))
    }, logical(1))]
    excluded_nitrogen <- union(amide_nitrogen, heteroamide_nitrogen)
    amine_nitrogen <- atom_ids[vapply(atom_ids, function(i) {
        if (atoms$element[i] != "N" || perceived_aromatic[i] ||
            atoms$charge[i] < 0 || i %in% excluded_nitrogen) return(FALSE)
        n <- heavy_neighbours[[i]]
        length(n$atom) <= 3L && all(n$order < 1.5) &&
            all(atoms$element[n$atom] == "C") &&
            (atoms$charge[i] == 0 || hydrogen_count[i] > 0)
    }, logical(1))]
    amine_degree <- vapply(amine_nitrogen, function(i) {
        sum(atoms$element[heavy_neighbours[[i]]$atom] != "H")
    }, integer(1))
    primary_amine <- sum(amine_degree == 1L & hydrogen_count[amine_nitrogen] >= 1)
    secondary_amine <- sum(amine_degree == 2L & hydrogen_count[amine_nitrogen] >= 1)
    tertiary_amine <- sum(amine_degree == 3L)
    aromatic_n <- sum(
        atoms$element == "N" & perceived_aromatic & atoms$charge <= 0 &
            hydrogen_count == 0
    )

    acidic_hetero_sites <- function(element, centre, minimumDoubleO) {
        centres <- atom_ids[atoms$element == centre]
        sum(vapply(centres, function(i) {
            n <- heavy_neighbours[[i]]
            double_o <- sum(atoms$element[n$atom] == "O" & n$order >= 1.9)
            single_o <- n$atom[atoms$element[n$atom] == "O" & n$order < 1.5]
            if (double_o < minimumDoubleO) {
                return(0L)
            }
            sum(hydrogen_count[single_o] > 0)
        }, integer(1)))
    }
    phosphate_acid <- acidic_hetero_sites("O", "P", 1L)
    sulfonic_acid <- acidic_hetero_sites("O", "S", 2L)
    thiol <- sum(atoms$element == "S" & hydrogen_count > 0)

    phenolic_carbon <- unique(vapply(phenolic_oxygen, function(i) {
        heavy_neighbours[[i]]$atom[[1]]
    }, integer(1)))
    catechol <- 0L
    if (length(phenolic_carbon) >= 2L) {
        pairs <- utils::combn(phenolic_carbon, 2L)
        catechol <- sum(apply(pairs, 2L, function(pair) {
            any((graph$edges$from == pair[[1]] & graph$edges$to == pair[[2]]) |
                (graph$edges$from == pair[[2]] & graph$edges$to == pair[[1]]))
        }))
    }

    neutral_n <- atom_ids[atoms$element == "N" & atoms$charge == 0 &
        !(perceived_aromatic & hydrogen_count > 0) & !atom_ids %in% excluded_nitrogen]
    donor_atoms <- unique(c(
        atom_ids[atoms$element == "O" & atoms$charge <= 0],
        setdiff(neutral_n, amide_nitrogen),
        atom_ids[atoms$element == "S" & atoms$charge <= 0]
    ))
    donor_pairs <- 0L
    if (length(donor_atoms) >= 2L) {
        pairs <- utils::combn(donor_atoms, 2L)
        donor_pairs <- sum(apply(pairs, 2L, function(pair) {
            n1 <- heavy_neighbours[[pair[[1]]]]$atom
            n2 <- heavy_neighbours[[pair[[2]]]]$atom
            length(intersect(n1, n2)) > 0L || pair[[2]] %in% n1
        }))
    }
    chelation_motifs <- max(
        length(carboxyl_centres) + catechol + phosphate_acid + sulfonic_acid,
        donor_pairs
    )

    strong_acid <- length(carboxyl_centres) + phosphate_acid + sulfonic_acid
    medium_acid <- length(phenolic_oxygen) + thiol
    weak_acid <- length(alcohol_oxygen)
    basic_sites <- primary_amine + secondary_amine + tertiary_amine + aromatic_n
    carbonyl_oxygen <- unique(unlist(lapply(carbonyl_centres, function(i) {
        n <- heavy_neighbours[[i]]
        n$atom[atoms$element[n$atom] == "O" & n$order >= 1.9]
    }), use.names = FALSE))
    proton_acceptors <- length(unique(c(
        carbonyl_oxygen,
        atom_ids[atoms$element == "O" & hydrogen_count == 0 & atoms$charge <= 0],
        setdiff(neutral_n, amide_nitrogen)
    )))

    positive_score <- if (sum(atoms$charge) > 0L) {
        1
    } else if (basic_sites > 0L) {
        min(1, 0.78 + 0.07 * basic_sites)
    } else if (proton_acceptors > 0L) {
        min(0.72, 0.42 + 0.05 * proton_acceptors)
    } else if (any(perceived_aromatic)) 0.3 else 0.2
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
    neutral_score <- if (sum(atoms$charge) == 0L) 1 else 0.4
    fmp10_sites <- primary_amine + secondary_amine + length(phenolic_oxygen)
    dehydration <- .smiles_dehydration_capacity(graph = graph)

    atom_labels <- function(ids) {
        ids <- sort(unique(as.integer(ids)))
        if (!length(ids)) {
            return("none")
        }
        paste0(atoms$element[ids], ids, collapse = ",")
    }
    positive_atoms <- unique(c(
        setdiff(neutral_n, amide_nitrogen), carbonyl_oxygen,
        atom_ids[atoms$element == "O" & hydrogen_count == 0 & atoms$charge <= 0]
    ))
    negative_atoms <- unique(c(
        carboxyl_oxygen, phenolic_oxygen,
        atom_ids[atoms$element == "S" & hydrogen_count > 0]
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
#' negative-ion, alkali-binding, and neutral-mass priors. The parser is intended
#' for candidate prioritization rather than pKa, proton-affinity, or quantum
#' chemistry calculations. Stereochemistry is accepted but does not change the
#' counts.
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
#'   human-readable `structure_evidence` field. `dehydration_sites` counts
#'   alcohol OH groups on saturated, non-aromatic carbons with an adjacent
#'   carbon-bound hydrogen available for local elimination.
#'   `max_water_losses` is the supported bound, capped at two: paired losses
#'   require distinct OH groups and sufficient donor hydrogens in one connected
#'   component while preserving carbon valence. Carboxylic acids, phenols and
#'   ethers do not supply alcohol-elimination sites. These fields encode
#'   structural compatibility; fragmentation abundance, rearrangements and
#'   reaction energetics require additional evidence. Invalid structures have
#'   missing values.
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
        return(data.frame(
            smiles = character(), structure_backend = character(),
            structure_valid = logical(), stringsAsFactors = FALSE
        ))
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
        stop(
            "Could not parse SMILES: ",
            paste(paste0(bad, " (", messages, ")"), collapse = "; ")
        )
    }
    rows <- lapply(seq_along(parsed), function(i) {
        data.frame(
            smiles = unique_smiles[[i]],
            structure_backend = "SpaMTP-native",
            as.data.frame(parsed[[i]], stringsAsFactors = FALSE),
            stringsAsFactors = FALSE,
            check.names = FALSE
        )
    })
    result <- do.call(rbind, rows)
    result <- result[match(smiles, result$smiles), , drop = FALSE]
    rownames(result) <- NULL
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
#'   structure-derived columns appended or completed.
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
    features <- deconvolveSMILES(db[[smilesColumn]],
        backend = backend,
        strict = strict, BPPARAM = BPPARAM
    )
    feature_names <- setdiff(names(features), "smiles")
    for (column in feature_names) {
        if (!column %in% names(db) || isTRUE(overwrite)) {
            db[[column]] <- features[[column]]
        } else {
            missing <- is.na(db[[column]])
            if (is.character(db[[column]])) missing <- missing | !nzchar(db[[column]])
            db[[column]][missing] <- features[[column]][missing]
        }
    }
    db$structure_smiles <- as.character(db[[smilesColumn]])
    db$proton_bound_source <- ifelse(
        existing_bound & (is.na(existing_bound_source) |
            existing_bound_source != "SMILES-inferred"),
        "provided",
        ifelse(features$structure_valid, "SMILES-inferred", "unavailable")
    )
    if (was_s4_df) {
        out <- S4Vectors::DataFrame(db, check.names = FALSE)
        rownames(out) <- s4_rownames
        return(out)
    }
    db
}
