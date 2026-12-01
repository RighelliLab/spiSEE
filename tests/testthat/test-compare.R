# Saved regions and region comparisons.

test_that("regions are saved under a name, with checks", {
    r <- .addSavedRegion(character(0), " core ", "1,2")
    expect_identical(r$regions, c(core = "1,2"))
    expect_identical(r$name, "core")
    r2 <- .addSavedRegion(r$regions, "", "3")
    expect_identical(names(r2$regions), c("core", "Region 2"))
    # same name: a warning first, replaced on the second save
    w <- .addSavedRegion(r2$regions, "core", "4")
    expect_match(w$error, "press Save region again")
    expect_identical(w$ask, "core")
    r3 <- .addSavedRegion(r2$regions, "core", "4", confirmed = w$ask)
    expect_identical(unname(r3$regions[["core"]]), "4")
    expect_null(r3$ask)
    expect_match(.addSavedRegion(r$regions, "x", "")$error, "Validate")
    expect_match(.addSavedRegion(r$regions, "Whole section", "1")$error,
                    "reserved")
})

test_that("the map panel stores named regions and rejects bad names", {
    m <- SpatialMapPanel(SavedRegions = c(core = "1,2", margin = "3"))
    expect_identical(names(m@SavedRegions), c("core", "margin"))
    expect_identical(SpatialMapPanel()@SavedRegions, character(0))
    expect_error(SpatialMapPanel(SavedRegions = c("1,2")), "names")
    expect_error(SpatialMapPanel(SavedRegions = c(`Whole section` = "1")),
                    "reserved")
})

test_that("regions given at launch are checked like the selection", {
    spe <- .makeTestSPE()
    r <- .checkRegions(list(a = c("1", "2"), b = "3,4"), spe)
    expect_identical(r, c(a = "1,2", b = "3,4"))
    expect_warning(r <- .checkRegions(list(a = "1", b = "99"), spe),
                    "Unknown")
    expect_identical(r, c(a = "1"))
    expect_length(.checkRegions(NULL, spe), 0)
    expect_error(.checkRegions(list("1"), spe), "names")
    panels <- .defaultPanels(spe, "analysis", "", c(a = "1"))
    cmp <- Filter(function(p) is(p, "RegionComparePanel"), panels)
    expect_length(cmp, 1)
    expect_identical(cmp[[1]]@RegionA, "a")
    expect_identical(panels[[1]]@SavedRegions, c(a = "1"))
})

test_that("regions reach the map of a custom initial layout", {
    r <- c(core = "1,2")
    init <- .addRegionsToMap(list(SpatialPlotPanel(), SpatialMapPanel()), r)
    expect_identical(init[[2]]@SavedRegions, r)
    # regions already set on the map are kept
    kept <- c(other = "3")
    init <- .addRegionsToMap(list(SpatialMapPanel(SavedRegions = kept)), r)
    expect_identical(init[[1]]@SavedRegions, kept)
    # no map: warned, layout unchanged
    expect_warning(init <- .addRegionsToMap(list(SpatialPlotPanel()), r),
                    "no SpatialMapPanel")
    expect_length(init, 1)
    expect_identical(.addRegionsToMap(list(SpatialMapPanel()),
                                        character(0))[[1]]@SavedRegions,
                        character(0))
})

test_that("the current selection becomes Selection A or B in one click", {
    mem <- list(SpatialMapPanel1 = SpatialMapPanel(),
        RegionComparePanel1 = RegionComparePanel(Selection = "1,2"))
    res <- .snapshotRegion(mem, "RegionComparePanel1", "RegionA")
    expect_identical(res$name, "Selection A")
    expect_identical(res$memory$SpatialMapPanel1@SavedRegions,
                        c(`Selection A` = "1,2"))
    expect_identical(res$memory$RegionComparePanel1@RegionA, "Selection A")
    # a new selection replaces the old snapshot; B is independent
    mem <- res$memory
    mem$RegionComparePanel1@Selection <- "3"
    res <- .snapshotRegion(mem, "RegionComparePanel1", "RegionB")
    expect_identical(res$memory$SpatialMapPanel1@SavedRegions,
                        c(`Selection A` = "1,2", `Selection B` = "3"))
    expect_identical(res$memory$RegionComparePanel1@RegionB, "Selection B")
    # nothing validated, or no map: a message instead
    mem$RegionComparePanel1@Selection <- ""
    expect_match(.snapshotRegion(mem, "RegionComparePanel1", "RegionA")$error,
                    "Validate")
    expect_match(.snapshotRegion(mem["RegionComparePanel1"],
        "RegionComparePanel1", "RegionA")$error, "overview map")
})

test_that("region names resolve to ids when Compute is pressed", {
    saved <- c(core = "1,2")
    x <- RegionComparePanel(RegionA = "core", RegionB = "Whole section",
                            Selection = "3")
    x <- .resolveRegionIds(x, saved)
    expect_identical(x@IdsA, "1,2")
    expect_identical(x@IdsB, "")
    x@RegionA <- "Current selection"
    expect_identical(.resolveRegionIds(x, saved)@IdsA, "3")
    # unknown name: ids given at construction are kept
    y <- RegionComparePanel(RegionA = "gone", IdsA = "4")
    expect_identical(.resolveRegionIds(y, saved)@IdsA, "4")
    # the key follows the ids, so a redefined region is recomputed
    k1 <- .computeKey(x)
    x@IdsA <- "9"
    expect_false(identical(k1, .computeKey(x)))
})

test_that("RegionComparePanel validates its parameters", {
    expect_s4_class(RegionComparePanel(), "RegionComparePanel")
    expect_s4_class(RegionComparePanel(), "SpatialPanelBase")
    expect_error(RegionComparePanel(Statistic = "nope"), "Statistic")
    expect_error(RegionComparePanel(K = 1), "K")
    expect_identical(RegionComparePanel()@K, 10L)
})

test_that("composition compares the share of each cell type", {
    spe <- .makeTestSPE(n_cells = 60)
    a <- spe[, spe$fov %in% c("1", "2")]
    tb <- .compositionTable(a, spe, "SingleR_label")
    expect_setequal(tb$cell_type, c("A", "B", "C"))
    expect_equal(sum(tb$percent_A), 100)
    expect_equal(sum(tb$cells_B), ncol(spe))
    res <- .compareRegions(a, spe, "composition", "SingleR_label",
                            nmA = "left", nmB = "Whole section")
    expect_s3_class(res$plot, "ggplot")
    expect_identical(res$table$cell_type, tb$cell_type[order(-pmax(
        tb$percent_A, tb$percent_B))])
})

test_that("co-occurrence is compared as observed / expected per pair", {
    spe <- .makeTestSPE(n_cells = 150)
    a <- spe[, spe$fov %in% c("1", "2", "3")]
    t1 <- .cooccurrenceTable(a, "SingleR_label", 6L)
    expect_true(all(t1$a <= t1$b))
    expect_false(any(is.nan(t1$z)))
    expect_equal(t1$log2_oe, log2((t1$observed + 0.5) / (t1$expected + 0.5)))
    focus <- .compareRegions(a, spe, "cooccurrence", "SingleR_label",
                                focus = "A", k = 6L)
    expect_s3_class(focus$plot, "ggplot")
    expect_true(any(focus$table$a == "A"))
    top <- .compareRegions(a, spe, "cooccurrence", "SingleR_label",
                            k = 6L)
    expect_s3_class(top$plot, "ggplot")
    expect_true(all(c("log2_oe_A", "log2_oe_B", "difference") %in%
                    names(top$table)))
    # a region too small for k says so instead of failing
    tiny <- .compareRegions(spe[, 1:4], spe, "cooccurrence",
                            "SingleR_label", k = 6L)
    expect_null(tiny$table)
})

test_that("neighbours of one type: frequent partners, the strongest first", {
    spe <- .makeTestSPE(n_cells = 150)
    a <- spe[, spe$fov %in% c("1", "2", "3")]
    res <- .compareCooccurrence(a, spe, "SingleR_label", "A", 6L, "left",
                                "all", n_top = 2L, min_pairs = 1L)
    expect_s3_class(res$plot, "ggplot")
    expect_lte(nrow(res$plot$data), 2)
    none <- .compareCooccurrence(a, spe, "SingleR_label", "A", 6L, "left",
                                    "all", min_pairs = 1e6)
    expect_null(none$table)
})

test_that("cell types absent from a region give no NaN join counts", {
    spe <- .makeTestSPE(n_cells = 120)
    sub <- spe[, spe$SingleR_label != "C"]
    df <- .joincountDF(.toSFEWithKNNNeighbors(sub, 6L), "SingleR_label")
    expect_false(any(grepl("C", df$pair)))
    expect_false(any(is.nan(df$z_value)))
})

test_that("gene ranks are compared on the same genes", {
    spe <- .makeTestSPE(n_cells = 150, n_genes = 12)
    a <- spe[, spe$fov %in% c("1", "2", "3")]
    m <- .geneRankPair(a, spe, top_n = 12, k = 6L)
    expect_true(is.data.frame(m))
    expect_setequal(m$gene[!is.na(m$rank_A)], m$gene[!is.na(m$rank_B)])
    res <- .compareRegions(a, spe, "genes", NA_character_, k = 6L,
                            top_n = 12)
    expect_s3_class(res$plot, "ggplot")
    expect_identical(.computeSVGRanking(a, k = 6L, genes = "Gene1")$gene,
                        "Gene1")
})

test_that("the region overview lists cells and main cell types", {
    spe <- .makeTestSPE(n_cells = 60)
    s <- .regionSummary(spe, c(left = "1,2", `Whole section` = ""),
                        "SingleR_label")
    expect_identical(s$Region, c("left", "Whole section"))
    expect_identical(s$Cells[2], ncol(spe))
    expect_match(s$`Main cell types`[2], "%")
})

test_that("the comparison output explains what is missing", {
    spe <- .makeTestSPE()
    x <- RegionComparePanel()
    expect_s3_class(.generateOutput(x, spe), "ggplot")
    x@ComputeTrigger <- "k1"
    expect_null(.compareResultOf(x, spe)$table)        # same two regions
})

test_that("highlighted categories keep their colour, the others are grey", {
    v <- factor(c("A", "B", "C", NA), levels = c("A", "B", "C"))
    h <- .applyHighlight(v, c("B", "Z"))
    expect_identical(levels(h), c("B", "Other"))
    expect_identical(as.character(h), c("Other", "B", "Other", NA))
    expect_null(.applyHighlight(v, "Z"))
    spe <- .makeTestSPE()
    expect_setequal(.highlightChoices(spe, "SingleR_label"),
                    c("A", "B", "C"))
    expect_length(.highlightChoices(spe, "total"), 0)
    expect_identical(SpatialPlotPanel(Highlight = "A")@Highlight, "A")
})

test_that("category colours do not depend on the selection", {
    spe <- .makeTestSPE()
    p_all <- .categoryPalette(spe, "SingleR_label")
    sub <- .forceCategorical(spe, "SingleR_label")[, spe$SingleR_label != "A"]
    expect_identical(levels(sub$SingleR_label), c("A", "B", "C"))
    expect_identical(names(p_all), c("A", "B", "C"))
    expect_null(.categoryPalette(spe, "total"))
})

test_that("panels export their plot (PDF) and tables (CSV)", {
    withr::local_dir(withr::local_tempdir())
    spe <- .makeTestSPE()
    f <- .exportOutput(RegionComparePanel(PanelId = 1L), spe, list(), list())
    expect_true(all(file.exists(f)))
    expect_match(f[1], "[.]pdf$")
})

test_that("plot panels draw highlighted categories as points", {
    skip_if_not_installed("SpaceTrooper")
    spe <- .makeTestVisiumHDSPE()
    p <- .generateOutput(SpatialPlotPanel(ColorBy = "Level1",
                                            UsePolygons = FALSE), spe)
    expect_s3_class(p, "ggplot")
    p <- .generateOutput(SpatialPlotPanel(ColorBy = "Level1",
        UsePolygons = FALSE, Highlight = "Tumor"), spe)
    expect_s3_class(p, "ggplot")
})

test_that("marker genes are effect sizes: log2 FC and % expressing", {
    spe <- .makeTestSPE(n_cells = 80, n_genes = 10)
    a <- spe[, spe$fov %in% c("1", "2")]
    b <- spe[, !spe$fov %in% c("1", "2")]
    tb <- .markerTable(a, b, min_pct = 0)
    xa <- as.matrix(SingleCellExperiment::logcounts(a))
    xb <- as.matrix(SingleCellExperiment::logcounts(b))
    for (g in tb$gene[1:3]) {
        row <- tb[tb$gene == g, ]
        expect_equal(row$logFC, mean(xa[g, ]) - mean(xb[g, ]))
        expect_equal(row$diff_percent,
                        100 * (mean(xa[g, ] > 0) - mean(xb[g, ] > 0)))
    }
    expect_false(is.unsorted(-abs(tb$logFC)))
    expect_false(any(c("p_value", "FDR") %in% names(tb)))
})

test_that("markers against the whole section use the rest of the section", {
    spe <- .makeTestSPE(n_cells = 80, n_genes = 10)
    a <- spe[, spe$fov %in% c("1", "2")]
    res <- .compareRegions(a, spe, "markers", NA_character_,
                            nmA = "left", nmB = "Whole section")
    expect_s3_class(res$plot, "ggplot")
    expect_true(all(c("gene", "logFC", "diff_percent") %in%
                    names(res$table)))
    rest <- spe[, !spe$fov %in% c("1", "2")]
    ref <- .markerTable(a, rest)
    expect_equal(res$table$logFC, ref$logFC)
    expect_match(gsub("\n", " ", res$plot$labels$caption), "not independent")
    expect_true(any(grepl("Rest of the section",
                            levels(res$plot$data$higher_in))))
    # too few cells on one side: a message
    tiny <- .compareRegions(a[, 1:2], spe, "markers", NA_character_)
    expect_null(tiny$table)
})

test_that("the marker table is shown with the region names", {
    spe <- .makeTestSPE(n_cells = 80, n_genes = 10)
    tb <- .markerTable(spe[, spe$fov == "1"], spe[, spe$fov != "1"])
    dt <- .markerDisplay(tb, "core", "Whole section")
    expect_s3_class(dt, "datatables")
    expect_true(all(c("Mean core", "Mean rest", "% core",
                        "Difference in %") %in% names(dt$x$data)))
    expect_false("FDR" %in% names(dt$x$data))
})

test_that("QC flags are not used as cell types", {
    spe <- .makeTestVisiumHDSPE(n_cells = 60)
    for (nm in c("Level1", "Level0")) colData(spe)[[nm]] <- NULL
    spe$total_outlier_mc <- sample(c("HIGH", "NO"), ncol(spe), TRUE)
    spe$qc_flag <- sample(c("PASS", "FAIL"), ncol(spe), TRUE)
    expect_true(is.na(.defaultLabelCol(spe)))
    expect_false("composition" %in% .compareStats(spe))
    x <- .refineParameters(RegionComparePanel(Statistic = "composition"), spe)
    expect_identical(x@Statistic, "markers")
    spe$cell_type <- sample(c("A", "B"), ncol(spe), TRUE)
    expect_identical(.defaultLabelCol(spe), "cell_type")
})

test_that("saved regions survive an export and an import", {
    spe <- .makeTestSPE()
    saved <- c(core = "1,2", edge = "3")
    f <- withr::local_tempfile(fileext = ".csv")
    .writeRegionsCSV(saved, f)
    expect_identical(.readRegionsCSV(f), saved)
    # back in a fresh app (nothing saved) ...
    res <- .importRegions(character(0), f, spe)
    expect_identical(res$regions, saved)
    expect_match(res$message, "2 regions imported")
    # ... and at launch
    expect_identical(.checkRegions(f, spe), saved)
    bad <- withr::local_tempfile(fileext = ".csv")
    writeLines("name,cells\na,1", bad)
    expect_match(.importRegions(saved, bad, spe)$error, "'region' and 'ids'")
})
