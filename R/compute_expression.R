# Expression of chosen genes in several regions (RegionExpressionPanel).
# Every function returns list(plot = <ggplot>, table = <data.frame>); the
# table is what the export writes as CSV.

.EXPRESSION_PLOTS <- c(
    "Dot plot (mean and % expressing)" = "dotplot",
    "Violins (expression per cell)" = "violin",
    "Spatially variable genes (Moran's I rank)" = "svg")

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
        ggplot2::scale_y_discrete(labels = .wrapLabels) +
        ggplot2::labs(x = NULL, y = NULL, title = "Expression by region") +
        ggplot2::theme_minimal(base_size = 16) +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45,
                            hjust = 1, face = "italic", size = 15),
                        axis.text.y = ggplot2::element_text(size = 14),
                        legend.position = "bottom", legend.box = "vertical",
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
        ggplot2::scale_x_discrete(labels = .wrapLabels) +
        ggplot2::labs(x = NULL, y = "log-expression",
            title = "Expression by region",
            caption = "Point: median of the cells of the region.") +
        ggplot2::theme_minimal(base_size = 16) +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45,
                            hjust = 1, size = 13),
                        strip.text = ggplot2::element_text(face = "italic",
                                                            size = 15),
                        plot.margin = ggplot2::margin(5, 5, 5, 10),
                        panel.grid.minor = ggplot2::element_blank())
}

# Label positions at least `gap` apart, in the order of `y`: from the top,
# each label moves down just enough to clear the one above it.
.spreadLabels <- function(y, gap) {
    o <- order(y, decreasing = TRUE)
    v <- y[o]
    for (i in seq_along(v)[-1]) v[i] <- min(v[i], v[i - 1] - gap)
    out <- numeric(length(y))
    out[o] <- v
    out
}

# Moran's I ranks of the same genes in every region (one k-NN graph per
# region): the top_n most expressed genes of each region plus the chosen
# genes. Shown: the n_show best of each region and the chosen genes,
# coloured by the region where they rank highest.
.expressionSVG <- function(subsets, labels, chosen, top_n, k, n_show = 5L) {
    ok <- vapply(subsets, function(s) ncol(s) >= max(5, k + 1), logical(1))
    if (!all(ok))
        return(.notAvailableResult(sprintf(paste("Too few cells for k = %d",
            "in: %s"), k, paste(names(subsets)[!ok], collapse = ", "))))
    genes <- unique(c(unlist(lapply(subsets, .candidateGenes, top_n = top_n)),
                        intersect(chosen, rownames(subsets[[1]]))))
    ranks <- lapply(names(subsets), function(nm) {
        r <- .computeSVGRanking(subsets[[nm]], k = k, genes = genes)
        if (!nrow(r)) return(NULL)
        data.frame(gene = r$gene, region = nm, moran_i = r$moran_i,
                    rank = seq_len(nrow(r)))
    })
    if (any(vapply(ranks, is.null, logical(1))))
        return(.notAvailableResult("Moran's I could not be computed."))
    long <- do.call(rbind, ranks)
    best <- unlist(lapply(ranks, function(r) utils::head(r$gene, n_show)))
    show <- unique(c(best, intersect(chosen, long$gene)))
    d <- long[long$gene %in% show, , drop = FALSE]
    top_region <- vapply(split(d, d$gene), function(z)
        z$region[which.min(z$rank)], "")
    d$best <- labels[top_region[d$gene]]
    d$region <- factor(labels[d$region], levels = unname(labels))
    last <- d[d$region == utils::tail(levels(d$region), 1), , drop = FALSE]
    last$y <- -log10(last$rank)
    last$label_y <- .spreadLabels(last$y,
        gap = 0.035 * diff(range(c(0, -log10(max(d$rank))))))
    nx <- nlevels(d$region)
    br <- c(1, 2, 5, 10, 20, 50, 100, 200, 500, 1000)
    br <- br[br <= max(d$rank) * 1.2]
    p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$region,
            y = -log10(.data$rank), group = .data$gene,
            colour = .data$best)) +
        ggplot2::geom_line(linewidth = 0.9) +
        ggplot2::geom_point(size = 2.5) +
        ggplot2::geom_segment(data = last, ggplot2::aes(x = nx,
            xend = nx + 0.15, y = .data$y, yend = .data$label_y),
            linewidth = 0.3,
            show.legend = FALSE, inherit.aes = FALSE) +
        ggplot2::geom_text(data = last, ggplot2::aes(x = nx + 0.18,
            y = .data$label_y, label = .data$gene, colour = .data$best),
            hjust = 0, size = 4.5, fontface = ifelse(last$gene %in% chosen,
                "bold.italic", "italic"), show.legend = FALSE,
            inherit.aes = FALSE) +
        ggplot2::scale_colour_manual(values = stats::setNames(
            .regionColours(length(labels)), unname(labels)),
            name = "Ranks highest in") +
        ggplot2::scale_y_continuous(breaks = -log10(br), labels = br) +
        ggplot2::scale_x_discrete(expand = ggplot2::expansion(
            add = c(0.3, 1))) +
        ggplot2::labs(x = NULL, y = "Moran's I rank (log scale)",
            title = sprintf("Spatially variable genes (k = %d)", k),
            caption = sprintf(paste("Top %d genes of each region%s; ranks",
                "among the %d genes scanned (the %d most expressed of each",
                "region)."), n_show, if (length(intersect(chosen, show)))
                    ", and the chosen genes (bold)" else "",
                length(genes), top_n)) +
        ggplot2::theme_minimal(base_size = 16) +
        ggplot2::theme(legend.position = "top",
                        axis.text.x = ggplot2::element_text(size = 13),
                        panel.grid.minor = ggplot2::element_blank(),
                        panel.grid.major.x = ggplot2::element_blank(),
                        plot.caption = ggplot2::element_text(size = 11,
                                                            colour = "grey40"))
    tb <- stats::reshape(long[, c("gene", "region", "rank")],
        idvar = "gene", timevar = "region", direction = "wide")
    names(tb) <- sub("^rank\\.", "rank_", names(tb))
    list(plot = p, table = tb)
}

# The result of a RegionExpressionPanel: `ids` is a named vector of
# comma-separated ids per region ("" = whole section).
.expressionResult <- function(se, ids, genes, plot_type, k = 10L,
                                top_n = 200L) {
    if (!length(ids))
        return(.notAvailableResult("Choose one or more regions."))
    genes <- intersect(genes, rownames(se))
    if (!length(genes) && plot_type != "svg")
        return(.notAvailableResult("Choose one or more genes."))
    if (!"logcounts" %in% SummarizedExperiment::assayNames(se))
        return(.notAvailableResult("No 'logcounts' assay in the object."))
    subsets <- lapply(ids, function(i) .subsetBySelection(se, i))
    names(subsets) <- names(ids)
    if (all(vapply(subsets, ncol, 0L) == 0))
        return(.notAvailableResult("The chosen regions have no cells."))
    labels <- stats::setNames(vapply(names(subsets), function(nm)
        .regionLabel(nm, ncol(subsets[[nm]])), ""), names(subsets))
    if (plot_type == "svg")
        return(.expressionSVG(subsets, labels, genes, top_n, k))
    tb <- .expressionTable(subsets, genes)
    p <- switch(plot_type,
        violin = .expressionViolin(subsets, genes, labels),
        .expressionDotPlot(tb, labels))
    list(plot = p, table = tb)
}
