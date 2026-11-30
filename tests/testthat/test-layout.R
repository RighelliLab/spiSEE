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
