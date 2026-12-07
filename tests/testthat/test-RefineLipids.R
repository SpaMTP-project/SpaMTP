test_that("refineLipids parses standard lipid names and handles empty/NA rows", {
    skip_if_not_installed("rgoslin")
    df <- data.frame(
        all_IsomerNames = c(
            "PC 16:0/18:1",
            "PC 16:0/18:1; PE 18:0/20:4",
            "",
            NA_character_,
            "No Annotation",
            "glucose; PC 16:0/18:1",
            "not a lipid"
        ),
        stringsAsFactors = FALSE
    )
    out <- refineLipids(df, verbose = FALSE)
    expect_s3_class(out, "data.frame")
    expect_equal(nrow(out), nrow(df))
    expect_equal(out$Lipid.Maps.Category[1], "GP")
    expect_equal(out$Lipid.Maps.Main.Class[1], "PC")
    expect_equal(out$Species.Name[1], "PC 34:1")
    expect_equal(out$Species.Name.Simple[1], "PC(34:1)")

    expect_equal(out$Lipid.Maps.Category[2], "GP")
    expect_equal(out$Lipid.Maps.Main.Class[2], "PC; PE")
    expect_equal(out$Species.Name[2], "PC 34:1; PE 38:4")
    expect_equal(out$Species.Name.Simple[2], "PC(34:1); PE(38:4)")

    expect_true(all(is.na(out$Species.Name.Simple[c(3, 4, 5, 7)])))
    expect_true(all(is.na(out$Lipid.Maps.Main.Class[c(3, 4, 5, 7)])))
    expect_equal(out$Species.Name.Simple[6], "PC(34:1)")
})

test_that("refineLipids preserves DataFrame, parses unique names once, and protects overwrite", {
    skip_if_not_installed("rgoslin")
    df <- S4Vectors::DataFrame(
        all_IsomerNames = c("PC 16:0/18:1", "PC 16:0/18:1", "PE 18:0/20:4"),
        row.names = c("ion1", "ion2", "ion3")
    )
    calls <- 0L
    seen_len <- integer()
    orig_parse <- rgoslin::parseLipidNames
    local_mocked_bindings(
        parseLipidNames = function(lipidNames, grammar = NULL) {
            calls <<- calls + 1L
            seen_len <<- c(seen_len, length(lipidNames))
            orig_parse(lipidNames, grammar = grammar)
        },
        .package = "rgoslin"
    )
    out <- refineLipids(df, verbose = FALSE)
    expect_true(methods::is(out, "DataFrame"))
    expect_identical(rownames(out), c("ion1", "ion2", "ion3"))
    expect_equal(calls, 1L)
    expect_equal(seen_len, 2L)
    expect_equal(out$Species.Name.Simple, c("PC(34:1)", "PC(34:1)", "PE(38:4)"))

    expect_error(refineLipids(out, verbose = FALSE), "already exist")
    overwritten <- refineLipids(out, overwrite = TRUE, verbose = FALSE)
    expect_equal(overwritten$Species.Name.Simple, out$Species.Name.Simple)
})

test_that("refineLipids validates inputs and supports zero-row and all-empty tables", {
    skip_if_not_installed("rgoslin")
    expect_error(refineLipids(list(all_IsomerNames = "PC 16:0/18:1")), "data.frame")
    expect_error(refineLipids(data.frame(other = "PC 16:0/18:1")), "was not found")
    expect_error(
        refineLipids(data.frame(all_IsomerNames = "PC 16:0/18:1"), grammar = "BogusGrammar"),
        "Unknown rgoslin grammar"
    )

    empty_df <- data.frame(all_IsomerNames = character(), stringsAsFactors = FALSE)
    out_empty <- refineLipids(empty_df, verbose = FALSE)
    expect_equal(nrow(out_empty), 0L)
    expect_true(all(c(
        "Lipid.Maps.Category", "Lipid.Maps.Main.Class",
        "Species.Name", "Species.Name.Simple"
    ) %in% colnames(out_empty)))

    all_na <- data.frame(
        all_IsomerNames = c(NA_character_, "", "No Annotation"),
        stringsAsFactors = FALSE
    )
    out_na <- refineLipids(all_na, lipidInfo = "all", verbose = FALSE)
    expect_equal(nrow(out_na), 3L)
    expect_true(all(is.na(out_na$Species.Name.Simple)))
    expect_true("Normalized.Name" %in% colnames(out_na))
})

test_that("refineLipids preserves LIPID MAPS ';O' shorthand and handles all-non-lipid inputs silently", {
    skip_if_not_installed("rgoslin")
    cer_df <- data.frame(
        all_IsomerNames = c(
            "Cer 18:1;O2/16:0",
            "Cer 18:1;O2/16:0; PC 16:0/18:1"
        ),
        stringsAsFactors = FALSE
    )
    expect_silent(cer_out <- refineLipids(cer_df, verbose = FALSE))
    expect_equal(cer_out$Lipid.Maps.Category[1], "SP")
    expect_equal(cer_out$Lipid.Maps.Main.Class[1], "Cer")
    expect_equal(cer_out$Species.Name[1], "Cer 34:1;O2")
    expect_equal(cer_out$Species.Name.Simple[1], "Cer(34:1)")
    expect_equal(cer_out$Species.Name[2], "Cer 34:1;O2; PC 34:1")
    expect_equal(cer_out$Species.Name.Simple[2], "Cer(34:1); PC(34:1)")

    non_lipids <- data.frame(
        all_IsomerNames = c("Glucose", "Lactate"),
        stringsAsFactors = FALSE
    )
    expect_silent(non_simple <- refineLipids(non_lipids, verbose = FALSE))
    expect_equal(nrow(non_simple), 2L)
    expect_true(all(is.na(non_simple$Species.Name.Simple)))
    expect_true(all(is.na(non_simple$Lipid.Maps.Main.Class)))

    expect_silent(non_all <- refineLipids(non_lipids, lipidInfo = "all", verbose = FALSE))
    expect_equal(nrow(non_all), 2L)
    expect_true(all(c("Lipid.Maps.Main.Class", "Species.Name", "Species.Name.Simple") %in% colnames(non_all)))
    expect_true(all(is.na(non_all$Species.Name.Simple)))

    data("spamtp_example", package = "SpaMTP", envir = environment())
    rd_df <- as.data.frame(SummarizedExperiment::rowData(spamtp_example$experiment))
    expect_silent(ex_out <- refineLipids(rd_df, annotationColumn = "all_IsomerNames", verbose = FALSE))
    expect_equal(nrow(ex_out), nrow(rd_df))
    expect_true(all(is.na(ex_out$Species.Name.Simple)))
})
