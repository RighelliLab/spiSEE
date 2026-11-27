# Expression of chosen genes in several regions (RegionExpressionPanel).
# Every function returns list(plot = <ggplot>, table = <data.frame>); the
# table is what the export writes as CSV.

.EXPRESSION_PLOTS <- c(
    "Dot plot (mean and % expressing)" = "dotplot",
    "Violins (expression per cell)" = "violin")

# Colour-blind-safe region colours (Okabe-Ito), then glasbey beyond eight.
.regionColours <- function(n) {
    oi <- c("#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9",
            "#D55E00", "#F0E442", "#999999")
    if (n <= length(oi)) oi[seq_len(n)]
    else c(oi, pals::glasbey(n - length(oi) + 1)[-1])
}

# Log-expression of `genes` in the cells of `se` (genes x cells, dense).
.logExpr <- function(se, genes) {
    m <- SingleCellExperiment::logcounts(se)[genes, , drop = FALSE]
    as.matrix(m)
}

# One row per region and gene: cells, mean log-expression and the percentage
# of cells in which the gene is detected (log-expression > 0).
.expressionTable <- function(subsets, genes) {
    rows <- lapply(names(subsets), function(nm) {
        se <- subsets[[nm]]
        n <- ncol(se)
        m <- if (n) .logExpr(se, genes) else
            matrix(numeric(0), length(genes), 0, dimnames = list(genes, NULL))
        data.frame(region = nm, gene = genes, cells = n,
            mean_logexpr = if (n) rowMeans(m) else NA_real_,
            percent_expressing = if (n) 100 * rowMeans(m > 0) else NA_real_,
            row.names = NULL)
    })
    do.call(rbind, rows)
}

.expressionDotPlot <- function(tb, labels) {
    tb$region <- factor(labels[tb$region], levels = rev(unname(labels)))
    tb$gene <- factor(tb$gene, levels = unique(tb$gene))
    ggplot2::ggplot(tb, ggplot2::aes(x = .data$gene, y = .data$region)) +
        ggplot2::geom_point(ggplot2::aes(size = .data$percent_expressing,
            colour = .data$mean_logexpr), na.rm = TRUE) +
        ggplot2::scale_size_area(max_size = 9, limits = c(0, 100),
                                    name = "% of cells\nexpressing") +
        ggplot2::scale_colour_viridis_c(name = "Mean\nlog-expression") +
        ggplot2::labs(x = NULL, y = NULL,
            title = "Expression of the chosen genes by region") +
        ggplot2::theme_minimal(base_size = 16) +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45,
                            hjust = 1, face = "italic", size = 15),
                        axis.text.y = ggplot2::element_text(size = 14),
                        panel.grid.minor = ggplot2::element_blank())
}

# Violins of the per-cell log-expression, one panel per gene.
.expressionViolin <- function(subsets, genes, labels) {
    long <- do.call(rbind, lapply(names(subsets), function(nm) {
        se <- subsets[[nm]]
        if (!ncol(se)) return(NULL)
        m <- .logExpr(se, genes)
        data.frame(region = labels[[nm]],
            gene = rep(genes, times = ncol(m)), value = as.vector(m))
    }))
    long$region <- factor(long$region, levels = unname(labels))
    long$gene <- factor(long$gene, levels = genes)
    ggplot2::ggplot(long, ggplot2::aes(x = .data$region, y = .data$value,
            fill = .data$region)) +
        ggplot2::geom_violin(scale = "width", linewidth = 0.3,
                                colour = "grey30") +
        ggplot2::stat_summary(fun = stats::median, geom = "point",
                                size = 1.5, colour = "black") +
        ggplot2::facet_wrap(ggplot2::vars(.data$gene), scales = "free_y") +
        ggplot2::scale_fill_manual(values = stats::setNames(
            .regionColours(length(labels)), unname(labels)), guide = "none") +
        ggplot2::labs(x = NULL, y = "log-expression",
            title = "Expression of the chosen genes by region",
            caption = "Point: median of the cells of the region.") +
        ggplot2::theme_minimal(base_size = 16) +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45,
                            hjust = 1, size = 13),
                        strip.text = ggplot2::element_text(face = "italic",
                                                            size = 15),
                        plot.margin = ggplot2::margin(5, 5, 5, 40),
                        panel.grid.minor = ggplot2::element_blank())
}

# The result of a RegionExpressionPanel: `ids` is a named vector of
# comma-separated ids per region ("" = whole section).
.expressionResult <- function(se, ids, genes, plot_type) {
    if (!length(ids))
        return(.notAvailableResult("Choose one or more regions."))
    genes <- intersect(genes, rownames(se))
    if (!length(genes))
        return(.notAvailableResult("Choose one or more genes."))
    if (!"logcounts" %in% SummarizedExperiment::assayNames(se))
        return(.notAvailableResult("No 'logcounts' assay in the object."))
    subsets <- lapply(ids, function(i) .subsetBySelection(se, i))
    names(subsets) <- names(ids)
    if (all(vapply(subsets, ncol, 0L) == 0))
        return(.notAvailableResult("The chosen regions have no cells."))
    labels <- stats::setNames(vapply(names(subsets), function(nm)
        .regionLabel(nm, ncol(subsets[[nm]])), ""), names(subsets))
    tb <- .expressionTable(subsets, genes)
    p <- switch(plot_type,
        violin = .expressionViolin(subsets, genes, labels),
        .expressionDotPlot(tb, labels))
    list(plot = p, table = tb)
}
