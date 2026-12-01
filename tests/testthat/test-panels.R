test_that("panel constructors set their defaults", {
    expect_identical(SpatialMapPanel()@PendingIDs, "")
    p <- SpatialPlotPanel()
    expect_identical(p@ColorBy, "")
    expect_identical(p@Selection, "")
    expect_identical(SpatialQCPanel()@UseFences, TRUE)
    s <- SpatialStatsPanel()
    expect_identical(s@PlotType, "graph_plot")
    expect_identical(s@K, 6L)
    v <- SVGPanel(K = 12)
    expect_identical(v@K, 12L)
    expect_identical(v@TopN, 200L)
    n <- SpatialNichePanel(K = 30)
    expect_identical(n@K, 30L)
})

test_that("every panel reports a name and a valid hex colour", {
    panels <- list(SpatialMapPanel(), SpatialPlotPanel(), FOVZoomPanel(),
                   SpatialQCPanel(),
        FOVStatsPanel(), SpatialStatsPanel(), SVGPanel(), SpatialNichePanel())
    for (p in panels) {
        expect_type(.fullName(p), "character")
        expect_match(.panelColor(p), "^#[0-9A-Fa-f]{6}$")
    }
})

test_that("all selection-following panels share the Selection slot", {
    for (p in list(SpatialPlotPanel(), FOVZoomPanel(), SpatialQCPanel(),
                   FOVStatsPanel(),
        SpatialStatsPanel(), SVGPanel(), SpatialNichePanel()))
        expect_true(is(p, "SpatialPanelBase"))
    expect_false(is(SpatialMapPanel(), "SpatialPanelBase"))
})

test_that("default layouts adapt to the platform", {
    cos_qc <- .defaultPanels(.makeTestSPE(), "qc")
    expect_true(any(vapply(cos_qc, is, logical(1), "FOVZoomPanel")))
    xen_qc <- .defaultPanels(.makeTestXeniumSPE(), "qc")
    expect_false(any(vapply(xen_qc, is, logical(1), "FOVZoomPanel")))
    an <- .defaultPanels(.makeTestVisiumHDSPE(), "analysis")
    expect_true(any(vapply(an, is, logical(1), "SpatialNichePanel")))
    expect_identical(an[[2]]@ColorBy, "Level1")
})

test_that("plot panels render on synthetic data without the app", {
    skip_if_not_installed("SpaceTrooper")
    spe <- .makeTestVisiumHDSPE()
    expect_s3_class(.generateOutput(SpatialPlotPanel(ColorBy = "sum"), spe),
                    "ggplot")
    expect_s3_class(.generateOutput(SpatialPlotPanel(ColorBy = "GENE1"), spe),
                    "ggplot")
    p <- .generateOutput(SpatialPlotPanel(UsePolygons = TRUE), spe)
    expect_s3_class(p, "ggplot")    # graceful message, no polygons loaded
    # not a tile platform: a message, not an error
    expect_s3_class(.generateOutput(FOVZoomPanel(), spe), "ggplot")
})

test_that("stats degrade gracefully on too few cells and honour k", {
    spe <- .makeTestSPE(n_cells = 3)
    expect_s3_class(.computeSpatialStat(spe, "graph_plot", k = 6), "ggplot")
    tbl <- .computeSVGRanking(spe)
    expect_equal(nrow(tbl), 0)
    expect_named(tbl, c("gene", "moran_i"))
    expect_s3_class(.computeSpatialStat(.makeTestSPE(), "joincount_plot",
                                        group_col = NA), "ggplot")
})

# ── Integration on real data, when present locally ──
test_that("stats and SVG ranking run on the real CosMx data", {
    path <- .realCosmxPath()
    skip_if(is.na(path), "real CosMx dataset not present on this machine")
    spe <- setPlatform(readRDS(path), "cosmx")
    sub <- .subsetBySelection(spe, "72,73,74")
    expect_s3_class(.computeSpatialStat(sub, "graph_plot", k = 10), "ggplot")
    tbl <- .computeSVGRanking(sub, top_n = 20, k = 10)
    expect_gt(nrow(tbl), 0)
    expect_true(all(diff(tbl$moran_i) <= 0))
})

test_that("Xenium test bundle: loader, k-NN graph and known top SVG", {
    path <- .xeniumTestDataPath()
    skip_if(is.na(path), "bundled Xenium test data not found")
    skip_if_not_installed("SpatialExperimentIO")
    spe <- loadXenium(path)
    expect_identical(getPlatform(spe), "xenium")
    expect_equal(ncol(spe), 36)
    expect_s3_class(.computeSpatialStat(spe, "graph_plot"), "ggplot")
    tbl <- .computeSVGRanking(spe, top_n = 50)
    # verified on this bundle with k = 6
    expect_identical(tbl$gene[1], "Defa5")
})

test_that("genes with a hyphen in their name can be plotted", {
    skip_if_not_installed("SpaceTrooper")
    spe <- .makeTestVisiumHDSPE()
    rownames(spe)[1] <- "MT-ATP6"
    p <- .generateOutput(SpatialPlotPanel(ColorBy = "MT-ATP6"), spe)
    expect_s3_class(p, "ggplot")
    expect_no_error(ggplot2::ggplot_build(p))
})

test_that("SVG tables are kept per session, not shared", {
    a <- new.env()
    b <- new.env()
    assign("p", data.frame(gene = "A"), envir = .svgTables(a))
    assign("p", data.frame(gene = "B"), envir = .svgTables(b))
    expect_identical(get("p", envir = .svgTables(a))$gene, "A")
    expect_identical(get("p", envir = .svgTables(b))$gene, "B")
})

test_that("the launcher offers the spatial panels in 'Organize panels'", {
    expect_s3_class(spiSEE(.makeTestVisiumHDSPE(), mode = "qc",
                                cache = FALSE), "shiny.appobj")
    expect_false(any(vapply(.extraPanels(.makeTestVisiumHDSPE()), is,
                            logical(1), "FOVZoomPanel")))
    expect_true(any(vapply(.extraPanels(.makeTestSPE()), is, logical(1),
                           "FOVZoomPanel")))
})

test_that("the region panels are offered and build their interface", {
    spe <- .makeTestSPE()
    extra <- .extraPanels(spe)
    for (cl in c("RegionComparePanel", "RegionExpressionPanel")) {
        expect_true(any(vapply(extra, is, logical(1), cl)))
        x <- get(cl)()
        x@PanelId <- 1L
        ui <- iSEE::.defineInterface(x, spe, list())
        expect_true(length(ui) > 0)
    }
})

test_that("join counts use binary symmetric weights", {
    sfe <- .toSFEWithKNNNeighbors(.makeTestSPE(n_cells = 120), k = 6L)
    lw <- .joincountWeights(sfe)
    expect_identical(lw$style, "B")
    m <- spdep::listw2mat(lw)
    expect_true(isSymmetric(unname(m)))
    expect_true(all(m %in% c(0, 1)))
    df <- .joincountDF(sfe, "SingleR_label")
    expect_true(all(df$Variance[!is.na(df$Variance)] >= 0))
})

test_that("local cluster significance level is a panel parameter", {
    expect_identical(SpatialStatsPanel()@Alpha, 0.05)
    expect_identical(SpatialStatsPanel(Alpha = 0.01)@Alpha, 0.01)
    expect_error(SpatialStatsPanel(Alpha = 1.5), "Alpha")
    expect_true("alpha" %in% names(formals(.computeSpatialStat)))
})

test_that("QC histogram: readable names and flagged-cell count", {
    spe <- .makeTestSPE(n_cells = 200)
    colData(spe)$total_outlier_mc <- scuttle::isOutlier(colData(spe)$total,
        nmads = 1)
    n <- sum(colData(spe)$total_outlier_mc)
    p <- .generateOutput(SpatialQCPanel(Metric = "total", UseFences = TRUE),
                         spe)
    expect_s3_class(p, "ggplot")
    expect_identical(p$labels$colour, "Outlier fences (medcouple)")
    expect_match(p$labels$subtitle, sprintf("^%d of 200 cells flagged", n))
    expect_identical(.prettyMetric("transcript_counts"), "Transcript counts")
    mc <- structure(c("NO", "HIGH", "LOW", "NO"),
                    class = c("outlier.filter", "logical"))
    expect_identical(.isFlagged(mc), c(FALSE, TRUE, TRUE, FALSE))
    expect_identical(.isFlagged(c(TRUE, FALSE)), c(TRUE, FALSE))
    expect_identical(.flaggedText(c(TRUE, FALSE, NA, FALSE)),
                     "1 of 4 cells flagged as outliers (25.0%)")
})

test_that("placeholders show their message in the panel", {
    p <- .generateOutput(FOVZoomPanel(), .makeTestSPE())
    expect_identical(p$labels$title,
                     "Select FOVs on the map, then press Validate.")
    expect_true(any(vapply(p$layers, function(l) inherits(l$geom, "GeomText"),
                           logical(1))))
    f <- tempfile(fileext = ".png")
    grDevices::png(f, 500, 400)
    print(p)
    grDevices::dev.off()
    expect_gt(file.size(f), 0)
})

test_that("FOV zoom explains a dataset without cell polygons", {
    spe <- .makeTestSPE()
    spe$polygons <- NULL
    fov <- as.character(spe$fov[1])
    p <- .generateOutput(FOVZoomPanel(Selection = fov), spe)
    expect_match(p$labels$title, "has none")
})

test_that("panel outputs turn on Shiny's busy indicators", {
    for (x in list(SpatialPlotPanel(), SpatialMapPanel(), SVGPanel(),
                   SpatialNichePanel())) {
        x@PanelId <- 1L
        html <- htmltools::renderTags(.defineOutput(x))$html
        expect_match(html, "shinyBusySpinners")
        expect_match(html, .getEncodedName(x), fixed = TRUE)
    }
})

test_that("SpaceTrooper's scale bar is off; spiSEE draws one", {
    f_new <- function(spe, scaleBar = TRUE) NULL      # SpaceTrooper >= 1.3
    f_old <- function(spe) NULL                       # SpaceTrooper 1.0
    expect_identical(.noScaleBar(f_new), list(scaleBar = FALSE))
    expect_identical(.noScaleBar(f_old), list())
})

test_that("spatial axes start at 0, in micrometres when known", {
    spe <- .makeTestSPE()
    xy <- SpatialExperiment::spatialCoords(spe)
    spe$CenterX_global_um <- xy[, 1] * 0.12
    spe$CenterY_global_um <- xy[, 2] * 0.12
    u <- .spatialUnits(spe)
    expect_equal(u$f, 0.12)
    expect_identical(u$unit, "\u00b5m")
    expect_identical(.spatialUnits(.makeTestVisiumHDSPE())$unit, "px")
    expect_identical(.spatialUnits(.makeTestXeniumSPE())$unit, "\u00b5m")
    p <- .generateOutput(SpatialPlotPanel(ColorBy = "SingleR_label",
                                            UsePolygons = FALSE), spe)
    b <- ggplot2::ggplot_build(p)
    xl <- b$layout$panel_params[[1]]$x$get_labels()
    xl <- as.character(stats::na.omit(xl))
    expect_identical(xl[1], "0")
    expect_lte(length(xl), 6L)
    expect_match(p$scales$get_scales("x")$name, "\u00b5m")
    # one scale bar label, with its unit
    txt <- unlist(lapply(p$layers, function(l)
        if (inherits(l$geom, "GeomLabel")) l$aes_params$label))
    expect_length(txt, 1L)
    expect_match(txt, "\u00b5m$")
})

test_that("an empty SVG table says why", {
    spe <- .makeTestSPE()
    expect_match(attr(.generateOutput(SVGPanel(), spe), "reason"),
                 "Press Compute")
    few <- .computeSVGRanking(spe[, 1:4], k = 6L)
    expect_equal(nrow(few), 0L)
    expect_match(attr(few, "reason"), "Too few cells")
})

test_that("an initial selection is shown on the map", {
    spe <- .makeTestSPE()
    panels <- .defaultPanels(spe, "qc", selection = "1,2")
    expect_identical(panels[[1]]@CommittedIDs, "1,2")
    expect_match(.MAP_JS, "knownOnly(data.committed)", fixed = TRUE)
})

test_that("gene menus put the most expressed genes first", {
    spe <- .makeTestSPE()
    S4Vectors::metadata(spe)$gene_ranks <- NULL
    top <- rownames(spe)[which.max(Matrix::rowMeans(logcounts(spe)))]
    S4Vectors::metadata(spe)$spiSEE_gene_order <- .geneOrder(spe)
    expect_identical(.geneChoices(spe)[1], top)
})

test_that("plotSpatialCells draws polygons, points, genes and panels", {
    spe <- .makeTestSPE(n_cells = 60)
    spe$grp <- rep(c("a", "b", "c"), 20)
    p <- plotSpatialCells(spe, "grp")
    expect_s3_class(p, "ggplot")
    expect_true(inherits(p$layers[[1]]$geom, "GeomPoint"))   # no polygons
    g <- rownames(spe)[1]
    p2 <- plotSpatialCells(spe, c(g, rownames(spe)[2]), ncol = 2)
    expect_s3_class(p2$facet, "FacetWrap")
    expect_error(plotSpatialCells(spe, c("grp", g)), "mixes")
    expect_error(plotSpatialCells(spe, "nope"), "neither")
    sq <- function(x, y) sf::st_polygon(list(rbind(c(x, y), c(x + 1, y),
        c(x + 1, y + 1), c(x, y + 1), c(x, y))))
    xy <- SpatialExperiment::spatialCoords(spe)
    spe$polygons <- sf::st_sf(cell_id = seq_len(ncol(spe)),
        global = sf::st_sfc(lapply(seq_len(ncol(spe)),
                                   function(i) sq(xy[i, 1], xy[i, 2]))))
    p3 <- plotSpatialCells(spe, "grp", borders = TRUE)
    expect_true(inherits(p3$layers[[1]]$geom, "GeomSf"))
})

test_that("the selection given at launch is checked", {
    spe <- .makeTestSPE()
    expect_identical(.checkSelection(" 1, 2 ,", spe), "1,2")
    expect_identical(.checkSelection(c("2", "1"), spe), "2,1")
    expect_warning(sel <- .checkSelection("1,99", spe), "99")
    expect_identical(sel, "1")
    expect_identical(.checkSelection("", spe), "")
})

test_that("one sample per app; cell names made unique", {
    a <- .makeTestXeniumSPE()
    b <- .makeTestXeniumSPE(seed = 2)
    b$sample_id <- "s2"
    both <- cbind(a, b)
    expect_error(spiSEE(both, cache = FALSE), "sample =")
    expect_identical(ncol(.oneSample(both, "s2")), ncol(b))
    expect_error(.oneSample(both, "nope"), "one of")
    expect_message(app <- spiSEE(both, sample = "s2", cache = FALSE),
                    NA)
    dup <- a
    colnames(dup)[2] <- colnames(dup)[1]
    expect_message(spiSEE(dup, cache = FALSE), "not unique")
})

test_that("the app starts on CosMx-like data without a FOV table", {
    app <- spiSEE(.makeTestSPE(), mode = "qc", cache = FALSE)
    expect_s3_class(app, "shiny.appobj")
    shiny::testServer(app, {
        session$flushReact()
        expect_true(TRUE)
    })
})

test_that("a panel added while the app runs takes the map selection", {
    spe <- .makeTestSPE()
    shiny::testServer(function(input, output, session) {
        pObjects <- new.env()
        rObjects <- shiny::reactiveValues(modified = list())
        map <- SpatialMapPanel(CommittedIDs = "1,2", PanelId = 1L)
        new_panel <- SpatialQCPanel(PanelId = 1L)
        pObjects$memory <- list(SpatialMapPanel1 = map,
                                SpatialQCPanel1 = new_panel)
        .createObservers(new_panel, spe, input, session, pObjects, rObjects)
    }, {
        expect_identical(pObjects$memory$SpatialQCPanel1@Selection, "1,2")
    })
})

test_that("text and logical label columns are drawn as categories", {
    spe <- .makeTestSPE()
    spe$lab_chr <- as.character(spe$SingleR_label)
    spe$flag <- spe$total > 50
    expect_true(is.factor(.forceCategorical(spe, "lab_chr")$lab_chr))
    expect_true(is.factor(.forceCategorical(spe, "flag")$flag))
    expect_true(is.numeric(.forceCategorical(spe, "total")$total))
    p <- .generateOutput(SpatialPlotPanel(ColorBy = "lab_chr",
                                            UsePolygons = FALSE), spe)
    expect_s3_class(p, "ggplot")
})

test_that("L-function radii scale with the region", {
    r <- .lRadii(cbind(c(0, 400), c(0, 1000)))
    expect_equal(max(r), 100)
    expect_length(r, 100)
})

test_that("gene statistics keep the cells without a label", {
    spe <- .makeTestSPE(n_cells = 60)
    spe$SingleR_label[1:10] <- NA
    seen <- new.env()
    local_mocked_bindings(.toSFEWithKNNNeighbors = function(se, k) {
        seen$n <- ncol(se)
        stop("stop here")
    })
    try(.computeSpatialStat(spe, "graph_plot", group_col = "SingleR_label"),
        silent = TRUE)
    expect_identical(seen$n, 60L)
    try(.computeSpatialStat(spe, "joincount_plot",
                            group_col = "SingleR_label"), silent = TRUE)
    expect_identical(seen$n, 50L)
})

test_that("loaders read the example data of the reader packages", {
    dir <- system.file("extdata", "CosMx_DBKero_Tiny", package = "SpaceTrooper")
    skip_if(!nzchar(dir))
    f <- withr::local_tempfile(fileext = ".rds")
    saveRDS(SpaceTrooper::readCosmxSPE(dir, sampleName = "DBKero"), f)
    spe <- suppressMessages(loadCosmx(f))
    expect_identical(getPlatform(spe), "cosmx")
    skip_if_not_installed("SpatialExperimentIO")
    d <- system.file("extdata", "Xenium_small",
                        package = "SpatialExperimentIO")
    x <- suppressMessages(loadXenium(d))
    expect_identical(getPlatform(x), "xenium")
    expect_true("logcounts" %in% SummarizedExperiment::assayNames(x))
    skip_if_not_installed("VisiumIO")
    skip_if_not_installed("BiocIO")
    v <- suppressMessages(suppressWarnings(loadVisiumHD(
        system.file("extdata", "segmented_outputs", package = "VisiumIO"))))
    expect_identical(getPlatform(v), "visiumhd")
})

test_that("per-FOV summary works from colData, fov_stats or nothing", {
    spe <- .makeTestSPE()
    p <- .generateOutput(FOVStatsPanel(), spe)
    expect_s3_class(p, "ggplot")
    expect_setequal(sub(" \\(.*\\)$", "", unique(p$data$name)),
                    utils::head(.qcMetrics(spe), 6))
    S4Vectors::metadata(spe)$fov_stats <- data.frame(fov = spe$fov,
        name = "log total", value = log(spe$total))
    p2 <- .generateOutput(FOVStatsPanel(Selection = "1,2"), spe)
    expect_identical(unique(p2$data$name), "log total")
    expect_setequal(levels(p2$data$fov), c("1", "2"))
    p3 <- .generateOutput(FOVStatsPanel(Selection = "99"), spe)
    expect_match(p3$labels$title, "No per-FOV values")
    expect_match(.generateOutput(FOVStatsPanel(),
        .makeTestXeniumSPE())$labels$title, "FOV-based")
})

test_that("panel parameters are checked", {
    expect_error(SpatialStatsPanel(K = 1), "'K'")
    expect_error(SVGPanel(TopN = 0), "'TopN'")
    expect_error(SpatialNichePanel(Lambda = 1.5), "'Lambda'")
    expect_error(SpatialNichePanel(NNiches = 1), "'NNiches'")
    expect_s4_class(SpatialNichePanel(), "SpatialNichePanel")
})

test_that("local clusters and L-functions are drawn", {
    skip_on_cran()
    spe <- .makeTestVisiumHDSPE(n_cells = 90)
    for (pt in c("locclust_plot", "lest_plot", "lcross_plot")) {
        p <- suppressWarnings(suppressMessages(.computeSpatialStat(spe, pt,
            genes = rownames(spe)[1], group_col = "Level1", k = 6L)))
        expect_true(inherits(p, "ggplot"), info = pt)
        title <- c(as.character(p$labels$title), "")[1]
        expect_false(grepl("^(No |Not |Too |Choose)", title), info = title)
    }
})

test_that("local clusters need a gene, not a cell-type column", {
    skip_on_cran()
    spe <- .makeTestVisiumHDSPE(n_cells = 90)
    spe$Level1[1:5] <- NA
    for (grp in list(NA_character_, "Level1")) {
        p <- suppressWarnings(suppressMessages(.computeSpatialStat(spe,
            "locclust_plot", genes = rownames(spe)[1], group_col = grp,
            k = 6L)))
        expect_true(inherits(p, "ggplot"))
        title <- c(as.character(p$labels$title), "")[1]
        expect_false(grepl("^(No |Not |Too |Choose)", title), info = title)
    }
})

test_that("FOV tiles come from the FOV table, else from the cells", {
    spe <- .makeTestSPE()
    r <- .fovRects(spe)
    expect_identical(r$id, .allRegionIDs(spe))
    S4Vectors::metadata(spe)$fov_positions <- data.frame(fov = 4:1,
        x_global_px = c(300, 200, 100, 0), y_global_px = 0)
    S4Vectors::metadata(spe)$fov_dim <- c(xdim = 100, ydim = 50)
    r <- .fovRects(spe)
    expect_identical(r$id, c("1", "2", "3", "4"))
    expect_equal(r$xmin, c(0, 100, 200, 300))
    expect_equal(r$ymax, rep(50, 4))
})

# Small squares around the centroids, as a stand-in for segmentation.
.addSquarePolygons <- function(spe, half = 0.4) {
    xy <- SpatialExperiment::spatialCoords(spe)
    sq <- lapply(seq_len(nrow(xy)), function(i) {
        x <- xy[i, 1]; y <- xy[i, 2]
        sf::st_polygon(list(rbind(c(x - half, y - half), c(x + half, y - half),
            c(x + half, y + half), c(x - half, y + half),
            c(x - half, y - half))))
    })
    spe$polygons <- sf::st_sfc(sq)
    spe
}

test_that("cell polygons are drawn by default whenever they exist", {
    spe <- .makeTestVisiumHDSPE(n_cells = 60)
    expect_false(.autoPolygons(spe))
    expect_true(.autoPolygons(.addSquarePolygons(spe)))
})

test_that("local statistics maps draw the cell polygons when present", {
    skip_on_cran()
    spe <- .makeTestVisiumHDSPE(n_cells = 90)
    gene <- rownames(spe)[1]
    geom_type <- function(p) {
        sfl <- Filter(function(l) inherits(l$data, "sf") ||
            (is.data.frame(l$data) && "geometry" %in% names(l$data)),
            p$layers)
        unique(as.character(sf::st_geometry_type(
            sf::st_geometry(sf::st_as_sf(sfl[[1]]$data)))))
    }
    for (pt in c("localmoran_plot", "locclust_plot")) {
        flat <- suppressWarnings(suppressMessages(.computeSpatialStat(spe, pt,
            genes = gene, k = 6L)))
        poly <- suppressWarnings(suppressMessages(.computeSpatialStat(
            .addSquarePolygons(spe), pt, genes = gene, k = 6L)))
        expect_identical(geom_type(flat), "POINT", info = pt)
        expect_identical(geom_type(poly), "POLYGON", info = pt)
    }
})

test_that("polygons are capped by the size of the plotted selection", {
    spe <- .addSquarePolygons(.makeTestVisiumHDSPE(n_cells = 60))
    expect_true(.drawPolygons(spe))
    expect_null(.polygonNote(spe))
    withr::local_options(spiSEE.polygon_max = 50L)
    expect_false(.drawPolygons(spe))
    expect_match(.polygonNote(spe), "Polygons off above 50 cells")
    expect_null(.polygonNote(spe, wanted = FALSE))
    # the spatial plot draws centroids and says why
    p <- .generateOutput(SpatialPlotPanel(ColorBy = "Level1",
                                            UsePolygons = TRUE), spe)
    expect_false(any(vapply(p$layers, function(l)
        inherits(l$geom, "GeomSf"), logical(1))))
    expect_match(p$labels$caption, "Polygons off")
    # a selection under the cap gets its polygons back
    small <- SpatialPlotPanel(ColorBy = "Level1", UsePolygons = TRUE,
                                Selection = paste(colnames(spe)[1:20],
                                                    collapse = ","))
    p2 <- .generateOutput(small, spe)
    expect_null(p2$labels$caption)
    # niche maps follow the same rule
    tp <- .tissuePlot(spe, spe$Level1, "t", use_polygons = TRUE)
    expect_match(tp$labels$caption, "Polygons off")
})

test_that("the map's hover layer is a spread subset above the cap", {
    set.seed(1)
    xy <- cbind(runif(5000, 0, 100), runif(5000, 0, 50))
    expect_identical(.gridSubset(xy, 10000L), seq_len(5000))
    s <- .gridSubset(xy, 500L)
    expect_lte(length(s), 500L)
    expect_gt(length(s), 300L)
    # spread over the tissue: every quarter keeps some cells
    q <- paste(xy[s, 1] > 50, xy[s, 2] > 25)
    expect_length(unique(q), 4L)
    withr::local_options(spiSEE.map_points = 30L)
    spe <- .makeTestVisiumHDSPE(n_cells = 60)
    base <- .buildMapBase(spe, "cell")
    expect_lte(length(base$hit), 30L)
    expect_length(base$ids, 60L)
    w <- .buildMapWidget(base, "SpatialMapPanel1")
    expect_lte(length(w$x$attrs[[1]]$customdata), 30L)
})

test_that("L-functions: chosen types, L(r) - r in micrometres, envelope", {
    skip_on_cran()
    spe <- .makeTestSPE(n_cells = 300)
    xy <- SpatialExperiment::spatialCoords(spe)
    spe$CenterX_global_um <- xy[, 1] * 0.12
    spe$CenterY_global_um <- xy[, 2] * 0.12
    lv <- .levelsOf(spe, "SingleR_label")
    counts <- sort(table(spe$SingleR_label), decreasing = TRUE)
    expect_identical(.lTypes(character(0), counts, 1L), lv[1])
    expect_identical(.lTypes(lv[2], counts, 2L), c(lv[2], lv[1]))
    p <- .lFunctionPlot(spe, "lest_plot", "SingleR_label", types = lv[2])
    expect_match(p$labels$title, lv[2], fixed = TRUE)
    expect_match(p$labels$x, "\u00b5m")
    expect_true(all(is.na(p$data$lo)))
    # r reaches a quarter of the shorter side, in micrometres
    side <- min(diff(range(xy[, 1])), diff(range(xy[, 2]))) * 0.12
    expect_equal(max(p$data$r), side / 4, tolerance = 1e-6)
    e <- .lFunctionPlot(spe, "lcross_plot", "SingleR_label",
                        envelope = TRUE)
    expect_true(all(e$data$lo <= e$data$hi))
    expect_true(any(vapply(e$layers, function(l)
        inherits(l$geom, "GeomRibbon"), logical(1))))
    expect_error(SpatialStatsPanel(LTypes = c("a", "b", "c")), "LTypes")
})

test_that("small samples get a warning caption, not a block", {
    expect_null(.smallSampleNote(500, c(a = 300, b = 200)))
    expect_match(.smallSampleNote(70), "Small sample: 70 cells")
    expect_match(.smallSampleNote(500, c(a = 495, b = 5)),
                    "Fewer than 10 cells: b")
    spe <- .makeTestSPE(n_cells = 70)
    p <- .computeSpatialStat(spe, "joincount_plot",
                                group_col = "SingleR_label", k = 6L)
    expect_match(p$labels$caption, "Small sample: 70 cells")
    h <- .computeSpatialStat(spe, "joincount_heatmap_plot",
                                group_col = "SingleR_label", k = 6L)
    expect_s3_class(h, "pheatmap")
    big <- .makeTestSPE(n_cells = 400)
    p2 <- .computeSpatialStat(big, "joincount_plot",
                                group_col = "SingleR_label", k = 6L)
    expect_null(p2$labels$caption)
})

test_that("per-FOV summary: readable with few and with many FOVs", {
    spe <- .makeTestSPE(n_cells = 400)
    spe$fov <- as.character(rep(seq_len(40), length.out = ncol(spe)))
    many <- .generateOutput(FOVStatsPanel(), spe)
    expect_true(any(vapply(many$layers, function(l)
        inherits(l$geom, "GeomLinerange"), logical(1))))
    expect_match(many$labels$caption, "40 FOVs")
    few <- .generateOutput(FOVStatsPanel(Selection = "1,2,3"), spe)
    expect_true(any(vapply(few$layers, function(l)
        inherits(l$geom, "GeomBoxplot"), logical(1))))
    # stored log10 values are labelled as such
    v <- spe$total
    expect_identical(.withScale(rep("total", 3), log10(v[1:3]) * 0 +
        log10(stats::median(v)), spe), rep("total (log10)", 3))
    expect_identical(.withScale("total", stats::median(v), spe),
                        "total (linear)")
})

test_that("the lower outlier fence is clamped at 0 for counts", {
    flag <- structure(c(FALSE, TRUE), thresholds = c(lower = -347,
                                                        higher = 6157))
    expect_equal(.fenceValues(flag, c(10, 9000)),
                    c(lower = 0, higher = 6157))
    # a metric that can be negative keeps its fence
    expect_equal(.fenceValues(flag, c(-5, 3))[["lower"]], -347)
    expect_null(.fenceValues(c(TRUE, FALSE), c(1, 2)))
    spe <- .makeTestSPE()
    spe$total_outlier_mc <- structure(spe$total > 1e9,
        thresholds = c(lower = -50, higher = 1e9))
    p <- .generateOutput(SpatialQCPanel(Metric = "total"), spe)
    v <- unlist(lapply(p$layers, function(l)
        if (inherits(l$geom, "GeomVline")) l$data$x))
    expect_true(all(v >= 0))
})

test_that("the colour-by menu is grouped and skips colour codes", {
    spe <- .makeTestSPE()
    spe$SingleR_label_colors <- sample(c("#1F77B4", "#FF7F0E"), ncol(spe),
                                        TRUE)
    expect_true(.isColourCodes(spe$SingleR_label_colors))
    expect_false(.isColourCodes(spe$SingleR_label))
    g <- .colorByGroups(spe)
    expect_false("SingleR_label_colors" %in% g$value)
    expect_identical(unique(g$group), c("Annotation", "QC", "Genes"))
    expect_identical(g$group[g$value == "total"], "QC")
    expect_false(anyDuplicated(g$value) > 0)
})
