test_that("refineLipids emits migration hints for renamed arguments", {
    df <- data.frame(all_IsomerNames = "PC 16:0/18:1", stringsAsFactors = FALSE)
    expect_error(
        refineLipids(df, database = "LipidMaps"),
        "Use `grammar` instead of `database`"
    )
    expect_error(
        refineLipids(df, annotation.column = "all_IsomerNames"),
        "Use `annotationColumn` instead of `annotation.column`"
    )
    expect_error(
        refineLipids(df, lipid_info = "all"),
        "Use `lipidInfo` instead of `lipid_info`"
    )
})

test_that("refineLipids splits unspaced semicolon lipid pairs while preserving Cer ;O2 shorthand", {
    skip_if_not_installed("rgoslin")
    seen_tokens <- character()
    orig_parse <- rgoslin::parseLipidNames
    df <- data.frame(
        all_IsomerNames = c(
            "PC 34:1;PE 36:2",
            "Cer 18:1;O2/16:0",
            "PC 34:1;Cer d18:1/16:0",
            "Cer d18:1;O2/16:0",
            "Cer 18:1;O2/16:0;PC 34:1"
        ),
        stringsAsFactors = FALSE
    )
    out <- with_mocked_bindings(
        parseLipidNames = function(lipidNames, grammar = NULL) {
            seen_tokens <<- c(seen_tokens, lipidNames)
            orig_parse(lipidNames, grammar = grammar)
        },
        .package = "rgoslin",
        code = refineLipids(df, verbose = FALSE)
    )
    expect_true("Cer d18:1;O2/16:0" %in% seen_tokens)
    expect_true("Cer 18:1;O2/16:0" %in% seen_tokens)
    expect_equal(out$Lipid.Maps.Main.Class[1], "PC; PE")
    expect_equal(out$Species.Name[1], "PC 34:1; PE 36:2")
    expect_equal(out$Species.Name.Simple[1], "PC(34:1); PE(36:2)")

    expect_equal(out$Lipid.Maps.Main.Class[2], "Cer")
    expect_equal(out$Species.Name[2], "Cer 34:1;O2")
    expect_equal(out$Species.Name.Simple[2], "Cer(34:1)")

    expect_equal(out$Lipid.Maps.Main.Class[3], "PC; Cer")
    expect_equal(out$Species.Name.Simple[3], "PC(34:1); Cer(34:1)")

    expect_equal(out$Lipid.Maps.Main.Class[5], "Cer; PC")
    expect_equal(out$Species.Name[5], "Cer 34:1;O2; PC 34:1")
    expect_equal(out$Species.Name.Simple[5], "Cer(34:1); PC(34:1)")
})
