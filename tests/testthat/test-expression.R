# Expression of chosen genes in several regions (RegionExpressionPanel).

test_that("the table gives cells, mean and % expressing per region", {
    spe <- .makeTestSPE(n_cells = 60)
    genes <- rownames(spe)[1:2]
    subsets <- list(left = .subsetBySelection(spe, "1,2"), all = spe)
    tb <- .expressionTable(subsets, genes)
    expect_identical(nrow(tb), 4L)
    expect_identical(tb$region, rep(c("left", "all"), each = 2))
    m <- as.matrix(SingleCellExperiment::logcounts(spe)[genes, ])
    whole <- tb[tb$region == "all", ]
    expect_equal(whole$mean_logexpr, unname(rowMeans(m)))
    expect_equal(whole$percent_expressing, unname(100 * rowMeans(m > 0)))
    expect_identical(unique(whole$cells), ncol(spe))
})

test_that("several regions and genes give a dot plot or violins", {
    spe <- .makeTestSPE(n_cells = 60)
    genes <- rownames(spe)[1:3]
    ids <- c(a = "1", b = "2", `Whole section` = "")
    res <- .expressionResult(spe, ids, genes, "dotplot")
    expect_s3_class(res$plot, "ggplot")
    expect_identical(nrow(res$table), 9L)
    expect_identical(nlevels(res$plot$data$region), 3L)
    vio <- .expressionResult(spe, ids, genes, "violin")
    expect_s3_class(vio$plot, "ggplot")
    expect_setequal(levels(vio$plot$data$gene), genes)
})

test_that("missing regions, genes or cells give a message", {
    spe <- .makeTestSPE(n_cells = 60)
    g <- rownames(spe)[1]
    expect_null(.expressionResult(spe, character(0), g, "dotplot")$table)
    expect_null(.expressionResult(spe, c(a = "1"), "no_such_gene",
                                    "dotplot")$table)
    expect_null(.expressionResult(spe, c(a = "999"), g, "dotplot")$table)
    # unknown genes are dropped, the others kept
    res <- .expressionResult(spe, c(a = "1"), c(g, "no_such_gene"), "dotplot")
    expect_identical(unique(res$table$gene), g)
})

test_that("region names resolve to ids when Compute is pressed", {
    x <- RegionExpressionPanel(Regions = c("core", "Current selection",
        "Whole section", "gone"), Selection = "3,4")
    x@RegionIds <- c(gone = "9")
    x <- .resolveExpressionIds(x, c(core = "1,2"))
    expect_identical(x@RegionIds, c(core = "1,2", `Current selection` = "3,4",
        `Whole section` = "", gone = "9"))
    # an unknown name without stored ids is dropped
    y <- .resolveExpressionIds(RegionExpressionPanel(Regions = "nowhere"),
                                character(0))
    expect_length(y@RegionIds, 0)
})

test_that("RegionExpressionPanel validates its parameters", {
    expect_identical(RegionExpressionPanel()@PlotType, "dotplot")
    expect_error(RegionExpressionPanel(PlotType = "bar"), "PlotType")
    expect_error(RegionExpressionPanel(Regions = c("a", "a")), "distinct")
    expect_s4_class(RegionExpressionPanel(Genes = c("g1", "g2")),
                    "RegionExpressionPanel")
})

test_that("the panel output and export follow Compute", {
    spe <- .makeTestSPE(n_cells = 60)
    x <- RegionExpressionPanel(Genes = rownames(spe)[1:2])
    x@PanelId <- 1L
    expect_s3_class(.generateOutput(x, spe), "ggplot")   # message plot
    x@RegionIds <- c(a = "1", `Whole section` = "")
    x@ComputeTrigger <- .computeKey(x)
    res <- .expressionResultOf(x, spe)
    expect_identical(nrow(res$table), 4L)
    withr::with_tempdir({
        f <- .exportOutput(x, spe, list(), list())
        expect_true(all(file.exists(f)))
        expect_setequal(tools::file_ext(f), c("pdf", "csv"))
    })
})

test_that("the analysis layout includes the expression panel", {
    spe <- .makeTestSPE()
    p <- .defaultPanels(spe, "analysis", "", c(core = "1,2"))
    is_expr <- vapply(p, methods::is, logical(1), "RegionExpressionPanel")
    expect_identical(sum(is_expr), 1L)
    expect_identical(p[[which(is_expr)]]@Regions, c("core", "Whole section"))
})

test_that("spatially variable genes are ranked in every region", {
    skip_on_cran()
    spe <- .makeTestSPE(n_cells = 160, n_genes = 12)
    ids <- c(a = "1,2", b = "3,4", `Whole section` = "")
    chosen <- rownames(spe)[12]
    res <- suppressWarnings(suppressMessages(.expressionResult(spe, ids,
        chosen, "svg", k = 6L, top_n = 5L)))
    expect_s3_class(res$plot, "ggplot")
    expect_setequal(grep("^rank_", names(res$table), value = TRUE),
                    paste0("rank_", names(ids)))
    # the chosen gene is ranked and shown even outside the top N
    expect_true(chosen %in% res$table$gene)
    expect_true(chosen %in% res$plot$data$gene)
    expect_identical(nlevels(res$plot$data$region), 3L)
    # no genes needed for this plot
    expect_s3_class(suppressWarnings(suppressMessages(.expressionResult(spe,
        ids, character(0), "svg", k = 6L, top_n = 5L)))$table, "data.frame")
    # a region too small for k: a message naming it
    small <- .expressionResult(spe, c(a = "1", b = "2"), chosen, "svg",
                                k = 100L)
    expect_null(small$table)
})

test_that("K and TopN are checked and used by the panel", {
    x <- RegionExpressionPanel(PlotType = "svg", K = 8, TopN = 50)
    expect_identical(c(x@K, x@TopN), c(8L, 50L))
    expect_error(RegionExpressionPanel(K = 1), "K")
    expect_error(RegionExpressionPanel(TopN = 0), "TopN")
})

test_that("gene labels are spread apart, keeping their order", {
    y <- c(-0.30, -0.31, -1, -0.32, 0)
    v <- .spreadLabels(y, gap = 0.1)
    expect_true(all(abs(diff(sort(v))) >= 0.1 - 1e-9))
    expect_identical(order(v), order(y))
    expect_equal(max(v), max(y))                 # the top label stays put
    expect_equal(.spreadLabels(c(0, -1, -2), 0.1), c(0, -1, -2))
})
