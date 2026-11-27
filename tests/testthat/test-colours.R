# Category colours: the default palette, and the colours given at launch.

test_that("colours given at launch are checked", {
    spe <- .makeTestSPE()
    ok <- .checkColours(list(SingleR_label = c(A = "#123456", B = "red")),
                        spe)
    expect_identical(ok$SingleR_label, c(A = "#123456", B = "red"))
    expect_identical(.checkColours(NULL, spe), list())
    expect_warning(r <- .checkColours(list(nope = c(A = "red")), spe),
                    "no column")
    expect_length(r, 0)
    expect_warning(r <- .checkColours(list(SingleR_label = c(A = "red",
        Z = "blue")), spe), "unknown categories")
    expect_identical(r$SingleR_label, c(A = "red"))
    expect_error(.checkColours(list(SingleR_label = c(A = "notacolour")),
                                spe), "Not a colour")
    expect_error(.checkColours(c(A = "red"), spe), "named list")
    expect_error(.checkColours(list(SingleR_label = "red"), spe),
                    "named by category")
})

test_that("given colours override the default palette, the rest is kept", {
    spe <- .forceCategorical(.makeTestSPE(), "SingleR_label")
    default <- .categoryPalette(spe, "SingleR_label")
    S4Vectors::metadata(spe)$spiSEE_colours <-
        list(SingleR_label = c(B = "#123456"))
    pal <- .categoryPalette(spe, "SingleR_label")
    expect_identical(unname(pal["B"]), "#123456")
    expect_identical(pal[names(pal) != "B"], default[names(default) != "B"])
})

test_that("the spatial plot draws the given colour", {
    spe <- .makeTestSPE()
    S4Vectors::metadata(spe)$spiSEE_colours <-
        list(SingleR_label = c(A = "#123456"))
    p <- .generateOutput(SpatialPlotPanel(ColorBy = "SingleR_label",
                                            UsePolygons = FALSE), spe)
    cols <- unlist(lapply(ggplot2::ggplot_build(p)$data, function(d)
        c(d$colour, d$fill)))
    expect_true("#123456" %in% toupper(cols))
})

test_that("niche bars colour cell types like the spatial plots", {
    pal <- c(A = "#111111", B = "#222222")
    out <- .typeColours(c("B", "C", "A"), pal)
    expect_identical(unname(out[c("A", "B")]), c("#111111", "#222222"))
    expect_true(nzchar(out[["C"]]))
})
