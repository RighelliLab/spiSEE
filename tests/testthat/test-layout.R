# Default layouts: panel widths.
test_that("wide panels get wide defaults", {
    width <- function(p, cl) unlist(lapply(p, function(x)
        if (is(x, cl)) x@PanelWidth))
    a <- .defaultPanels(.makeTestSPE(), "analysis")
    expect_identical(width(a, "SpatialNichePanel"), 8L)
    expect_identical(width(a, "RegionExpressionPanel"), 8L)
    expect_identical(width(a, "RegionComparePanel"), 8L)
    q <- .defaultPanels(.makeTestSPE(), "qc")
    expect_identical(width(q, "FOVZoomPanel"), 12L)
    expect_identical(width(q, "FOVStatsPanel"), 8L)
})

test_that("Organize panels also offers iSEE's own panels", {
    cls <- function(spe) vapply(.extraPanels(spe), function(x) class(x)[1],
                                character(1))
    spe <- .makeTestSPE()
    expect_true(all(c("FeatureAssayPlot", "ColumnDataPlot", "RowDataTable",
        "ColumnDataTable") %in% cls(spe)))
    expect_false("ReducedDimensionPlot" %in% cls(spe))
    SingleCellExperiment::reducedDim(spe, "PCA") <- matrix(stats::rnorm(
        2 * ncol(spe)), ncol = 2)
    expect_true("ReducedDimensionPlot" %in% cls(spe))
    expect_s3_class(spiSEE(spe, cache = FALSE), "shiny.appobj")
})
