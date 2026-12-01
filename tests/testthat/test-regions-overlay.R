# Saved regions outlined on a SpatialPlotPanel (ShowRegions).

test_that("a SpatialPlotPanel draws the outlines of the shown regions", {
    spe <- .makeTestXeniumSPE(n_cells = 60)
    spe <- setPlatform(spe, "xenium")
    ids <- c(left = paste(colnames(spe)[1:20], collapse = ","),
            right = paste(colnames(spe)[30:50], collapse = ","))
    x <- SpatialPlotPanel(ColorBy = "total", UsePolygons = FALSE,
        ShowRegions = c("left", "right"), RegionIds = ids)
    expect_true(validObject(x))
    p <- .generateOutput(x, spe)
    expect_s3_class(p, "ggplot")
    expect_silent(ggplot2::ggplot_build(p))
    lay <- Filter(function(l) inherits(l$geom, "GeomPolygon"), p$layers)
    expect_length(lay, 2)    # white halo, coloured outline
    d <- lay[[2]]$data
    expect_setequal(levels(d$region), c("left", "right"))
    # outlines in the plotted coordinates: inside the range of the cells
    xy <- SpatialExperiment::spatialCoords(spe)
    expect_true(all(d$x >= min(xy[, 1]) & d$x <= max(xy[, 1])))
    expect_true(all(d$y >= min(xy[, 2]) & d$y <= max(xy[, 2])))
    # the fill adds a polygon layer
    x@RegionFill <- TRUE
    p2 <- .generateOutput(x, spe)
    expect_length(Filter(function(l) inherits(l$geom, "GeomPolygon"),
                            p2$layers), 3)
    expect_silent(ggplot2::ggplot_build(p2))
})

test_that("shown regions follow the saved regions", {
    x <- SpatialPlotPanel(ShowRegions = c("a", "b"))
    saved <- c(a = "1,2", b = "3", c = "4")
    y <- .syncShownRegions(x, saved)
    expect_identical(y@RegionIds, c(a = "1,2", b = "3"))
    # a deleted region leaves the plot
    z <- .syncShownRegions(y, saved[c("a", "c")])
    expect_identical(z@ShowRegions, "a")
    expect_identical(z@RegionIds, c(a = "1,2"))
    # ids given in code are kept at launch without a saved region
    w <- SpatialPlotPanel(ShowRegions = "q", RegionIds = c(q = "1"))
    expect_identical(.syncShownRegions(w, character(0),
                                        strict = FALSE)@RegionIds, c(q = "1"))
    expect_error(SpatialPlotPanel(ShowRegions = c("a", "a")), "distinct")
})

test_that("ShowRegions is in the panel interface", {
    spe <- .makeTestSPE()
    ui <- as.character(.defineInterface(
        SpatialPlotPanel(PanelId = 1L), spe, list()))
    expect_match(ui, "SpatialPlotPanel1_ShowRegions", fixed = TRUE)
    expect_match(ui, "SpatialPlotPanel1_RegionFill", fixed = TRUE)
})

test_that("a region in two separate parts gets two outlines", {
    xy <- rbind(cbind(runif(50, 0, 10), runif(50, 0, 10)),
                cbind(runif(50, 90, 100), runif(50, 90, 100)))
    p <- .pointPatches(xy)
    expect_length(unique(p), 2)
    expect_length(unique(p[1:50]), 1)
    spe <- SpatialExperiment::SpatialExperiment(
        assays = list(counts = matrix(1, 1, 100,
            dimnames = list("g", paste0("c", 1:100)))),
        spatialCoords = xy)
    d <- .regionOutlines(spe, c(both = paste(colnames(spe), collapse = ",")))
    expect_length(unique(d$group), 2)
    # no outline point between the two parts
    expect_false(any(d$x > 10 & d$x < 90))
})
