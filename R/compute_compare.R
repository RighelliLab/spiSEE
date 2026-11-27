# Comparisons between two regions (RegionComparePanel): cell-type
# composition, cell-type co-occurrence and spatially variable genes, each
# computed on both regions with the same functions as the other panels.
# Every comparison returns list(plot = <ggplot>, table = <data.frame>); the
# table is what the export writes as CSV.

.REGION_CURRENT <- "Current selection"
.REGION_WHOLE <- "Whole section"
.COMPARE_COLS <- c("#E4572E", "#3D5A80")

.COMPARE_STATS <- c(
    "Cell-type composition" = "composition",
    "Cell-type co-occurrence" = "cooccurrence",
    "Spatially variable genes (Moran's I rank)" = "genes",
    "Marker genes (higher in one region)" = "markers")

# Pseudocount of the observed / expected ratio, so that a pair never seen
# in a region has a finite value (shown as such in the plot caption).
.OE_PSEUDO <- 0.5

.notAvailableResult <- function(msg)
    list(plot = .notAvailablePlot(msg), table = NULL)

# Region name as shown on plots: "Dentate gyrus (4,853 cells)".
.regionLabel <- function(name, n) {
    sprintf("%s (%s cells)", name, format(n, big.mark = ","))
}

.compareRegions <- function(seA, seB, statistic, lab, focus = "", k = 10L,
                            top_n = 200L, nmA = "Region A",
                            nmB = "Region B") {
    if (ncol(seA) == 0 || ncol(seB) == 0)
        return(.notAvailableResult("One of the two regions has no cells."))
    if (statistic == "markers") {
        # A cell is on one side only: the region against the rest of the
        # section, or against the other region without their shared cells.
        seB <- seB[, !colnames(seB) %in% colnames(seA)]
        if (identical(nmB, .REGION_WHOLE)) nmB <- "Rest of the section"
    }
    labA <- .regionLabel(nmA, ncol(seA))
    labB <- .regionLabel(nmB, ncol(seB))
    if (identical(labA, labB)) labB <- paste(labB, "[B]")
    if (statistic %in% c("composition", "cooccurrence") &&
        (is.na(lab) || !lab %in% colnames(colData(seA))))
        return(.notAvailableResult(
            "No cell-type column chosen / available for this comparison"))
    switch(statistic,
        composition = .compareComposition(seA, seB, lab, labA, labB),
        cooccurrence = .compareCooccurrence(seA, seB, lab, focus, k, labA,
                                            labB),
        genes = .compareGenes(seA, seB, top_n, k, labA, labB),
        markers = .compareMarkers(seA, seB, labA, labB),
        .notAvailableResult(paste("Unknown comparison:", statistic)))
}

# Two values per row (one per region) joined by a segment.
.dumbbellPlot <- function(labels, a, b, labA, labB, xlab, title,
                            caption = NULL, vline = NULL) {
    lv <- rev(unique(labels))
    d <- data.frame(label = factor(labels, levels = lv), a = a, b = b)
    long <- data.frame(label = factor(rep(labels, 2), levels = lv),
        region = factor(rep(c(labA, labB), each = length(labels)),
                        levels = c(labA, labB)),
        value = c(a, b))
    p <- ggplot2::ggplot(d, ggplot2::aes(y = .data$label)) +
        ggplot2::geom_segment(ggplot2::aes(x = .data$a, xend = .data$b,
            yend = .data$label), colour = "grey80", linewidth = 1.2,
            na.rm = TRUE)
    if (!is.null(vline))
        p <- p + ggplot2::geom_vline(xintercept = vline, linewidth = 0.3,
                                    colour = "grey40")
    p + ggplot2::geom_point(data = long, ggplot2::aes(x = .data$value,
            y = .data$label, colour = .data$region), size = 3, na.rm = TRUE) +
        ggplot2::scale_colour_manual(values = stats::setNames(.COMPARE_COLS,
            c(labA, labB)), name = NULL, drop = FALSE) +
        ggplot2::labs(x = xlab, y = NULL, title = title, caption = caption) +
        ggplot2::theme_minimal(base_size = 13) +
        ggplot2::theme(legend.position = "top",
                        panel.grid.minor = ggplot2::element_blank(),
                        plot.caption = ggplot2::element_text(size = 9,
                                                            colour = "grey40"))
}

# Composition ---------------------------------------------------------------

.compositionTable <- function(seA, seB, lab) {
    count <- function(se) table(as.character(colData(se)[[lab]]))
    ta <- count(seA)
    tb <- count(seB)
    types <- union(names(ta), names(tb))
    get <- function(t) {
        v <- as.numeric(t[types])
        v[is.na(v)] <- 0
        v
    }
    nA <- get(ta)
    nB <- get(tb)
    data.frame(cell_type = types, cells_A = nA, cells_B = nB,
        percent_A = 100 * nA / max(sum(nA), 1),
        percent_B = 100 * nB / max(sum(nB), 1))
}

.compareComposition <- function(seA, seB, lab, labA, labB, n_max = 25L) {
    tb <- .compositionTable(seA, seB, lab)
    if (!nrow(tb))
        return(.notAvailableResult("No labelled cells in these regions"))
    tb <- tb[order(-pmax(tb$percent_A, tb$percent_B)), , drop = FALSE]
    shown <- utils::head(tb, n_max)
    p <- .dumbbellPlot(shown$cell_type, shown$percent_A, shown$percent_B,
        labA, labB, xlab = "% of the region's labelled cells",
        title = sprintf("Cell-type composition (%s)", lab),
        caption = if (nrow(tb) > n_max)
            sprintf("The %d most frequent of %d cell types.", n_max, nrow(tb)))
    list(plot = p, table = tb)
}

# Co-occurrence --------------------------------------------------------------

# Join counts of every pair of cell types in one region, with the
# observed / expected ratio. NULL when the region is too small for k.
.cooccurrenceTable <- function(se, lab, k) {
    se <- se[, !is.na(colData(se)[[lab]])]
    if (ncol(se) < max(5, k + 1) ||
        length(unique(as.character(colData(se)[[lab]]))) < 2) return(NULL)
    df <- .joincountDF(.toSFEWithKNNNeighbors(se, k), lab)
    parts <- strsplit(df$pair, ":", fixed = TRUE)
    ok <- lengths(parts) == 2               # drops the "Jtot" total row
    df <- df[ok, , drop = FALSE]
    t1 <- vapply(parts[ok], `[`, "", 1)
    t2 <- vapply(parts[ok], `[`, "", 2)
    data.frame(a = pmin(t1, t2), b = pmax(t1, t2),
        observed = df$Joincount, expected = df$Expected, z = df$z_value,
        log2_oe = log2((df$Joincount + .OE_PSEUDO) /
                        (df$Expected + .OE_PSEUDO)))
}

.cooccurrencePair <- function(seA, seB, lab, k) {
    ta <- .cooccurrenceTable(seA, lab, k)
    tb <- .cooccurrenceTable(seB, lab, k)
    if (is.null(ta) || is.null(tb)) return(NULL)
    m <- merge(ta, tb, by = c("a", "b"), all = TRUE, suffixes = c("_A", "_B"))
    m$difference <- m$log2_oe_A - m$log2_oe_B
    m
}

.compareCooccurrence <- function(seA, seB, lab, focus, k, labA, labB,
                                n_top = 15L, min_pairs = 5L) {
    m <- .cooccurrencePair(seA, seB, lab, k)
    if (is.null(m))
        return(.notAvailableResult(sprintf(paste("Too few labelled cells or",
            "cell types in one of the regions for k = %d"), k)))
    num <- function(v) ifelse(is.na(v), "-", format(v, big.mark = ","))
    if (nzchar(focus)) {
        sub <- m[m$a == focus | m$b == focus, , drop = FALSE]
        if (!nrow(sub))
            return(.notAvailableResult(sprintf(
                "No '%s' cells with neighbours in these regions", focus)))
        # Partners seen at least min_pairs times in one region, the n_top
        # strongest: rare pairs give unstable ratios and crowd the plot.
        seen <- pmax(sub$observed_A, sub$observed_B, na.rm = TRUE)
        sub <- sub[!is.na(seen) & seen >= min_pairs, , drop = FALSE]
        if (!nrow(sub))
            return(.notAvailableResult(sprintf(paste("No neighbour of '%s'",
                "seen %d times in either region"), focus, min_pairs)))
        best <- pmax(sub$log2_oe_A, sub$log2_oe_B, na.rm = TRUE)
        sub <- utils::head(sub[order(-best), , drop = FALSE], n_top)
        partner <- ifelse(sub$a == focus, sub$b, sub$a)
        title <- sprintf("Neighbours of %s (%s, k = %d)", focus, lab, k)
    } else {
        seen <- pmax(m$observed_A, m$observed_B, na.rm = TRUE)
        sub <- m[!is.na(m$difference) & seen >= min_pairs, , drop = FALSE]
        if (!nrow(sub))
            return(.notAvailableResult(
                "No cell-type pair seen in both regions"))
        sub <- utils::head(sub[order(-abs(sub$difference)), , drop = FALSE],
                            n_top)
        partner <- paste(sub$a, sub$b, sep = " - ")
        title <- sprintf("Cell-type pairs that differ most (%s, k = %d)",
                            lab, k)
    }
    labels <- sprintf("%s  (%s / %s)", partner, num(sub$observed_A),
                        num(sub$observed_B))
    p <- .dumbbellPlot(labels, sub$log2_oe_A, sub$log2_oe_B, labA, labB,
        xlab = "log2(observed / expected neighbour pairs)", title = title,
        vline = 0, caption = paste0("In brackets: observed neighbour pairs ",
            "in each region. Ratios use a pseudocount of 0.5, so a pair never ",
            "observed still has a value.",
            sprintf(paste0(" Pairs observed at least %d times in one ",
                "region%s."), min_pairs, if (nzchar(focus))
                sprintf("; the %d strongest", n_top) else "")))
    list(plot = p, table = m)
}

# Genes ----------------------------------------------------------------------

# Moran's I ranks of the same genes (the top_n most expressed of either
# region) in both regions.
.geneRankPair <- function(seA, seB, top_n, k) {
    genes <- union(.candidateGenes(seA, top_n), .candidateGenes(seB, top_n))
    ra <- .computeSVGRanking(seA, k = k, genes = genes)
    rb <- .computeSVGRanking(seB, k = k, genes = genes)
    why <- c(attr(ra, "reason"), attr(rb, "reason"))
    if (!nrow(ra) || !nrow(rb))
        return(structure(list(), reason = if (length(why)) why[1]
            else "Moran's I could not be computed"))
    ra$rank <- seq_len(nrow(ra))
    rb$rank <- seq_len(nrow(rb))
    m <- merge(ra, rb, by = "gene", all = TRUE, suffixes = c("_A", "_B"))
    m[order(m$rank_A), , drop = FALSE]
}

.compareGenes <- function(seA, seB, top_n, k, labA, labB, n_show = 6L) {
    m <- .geneRankPair(seA, seB, top_n, k)
    if (!is.data.frame(m)) return(.notAvailableResult(attr(m, "reason")))
    show <- unique(c(m$gene[order(m$rank_A)][seq_len(min(n_show, nrow(m)))],
                    m$gene[order(m$rank_B)][seq_len(min(n_show, nrow(m)))]))
    d <- m[m$gene %in% show, , drop = FALSE]
    d$higher <- ifelse(is.na(d$rank_A) | is.na(d$rank_B), "same",
        ifelse(d$rank_A < d$rank_B, labA,
            ifelse(d$rank_B < d$rank_A, labB, "same")))
    cols <- stats::setNames(c(.COMPARE_COLS, "grey55"), c(labA, labB, "same"))
    long <- data.frame(gene = rep(d$gene, 2),
        region = factor(rep(c(labA, labB), each = nrow(d)),
                        levels = c(labA, labB)),
        y = -log10(c(d$rank_A, d$rank_B)),
        higher = rep(d$higher, 2))
    br <- c(1, 2, 5, 10, 20, 50, 100, 200, 500, 1000)
    br <- br[br <= max(c(d$rank_A, d$rank_B), na.rm = TRUE) * 1.2]
    p <- ggplot2::ggplot(long, ggplot2::aes(x = .data$region, y = .data$y,
            group = .data$gene, colour = .data$higher)) +
        ggplot2::geom_line(linewidth = 0.9, na.rm = TRUE) +
        ggplot2::geom_point(size = 2.5, na.rm = TRUE) +
        ggplot2::geom_text(data = long[long$region == labB, , drop = FALSE],
            ggplot2::aes(label = .data$gene), hjust = -0.15, size = 4,
            fontface = "italic", na.rm = TRUE, show.legend = FALSE) +
        ggplot2::scale_colour_manual(values = cols, guide = "none") +
        ggplot2::scale_y_continuous(breaks = -log10(br), labels = br) +
        ggplot2::scale_x_discrete(expand = ggplot2::expansion(
            add = c(0.3, 0.9))) +
        ggplot2::labs(x = NULL, y = "Moran's I rank (log scale)",
            title = sprintf("Spatially variable genes (k = %d)", k),
            caption = sprintf(paste("Top %d genes of each region; ranks among",
                "the %d genes scanned (the %d most expressed of either",
                "region). Coloured by the region where the gene ranks",
                "higher."), n_show, nrow(m), top_n)) +
        ggplot2::theme_minimal(base_size = 13) +
        ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                        panel.grid.major.x = ggplot2::element_blank(),
                        plot.caption = ggplot2::element_text(size = 9,
                                                            colour = "grey40"))
    list(plot = p, table = m)
}

# Marker genes ---------------------------------------------------------------

.MARKER_CAVEAT <- paste("Cells of one section are not independent",
    "replicates: p-values are optimistic and best read as a ranking.")

# Welch t-test of the log-expression of every gene detected in at least
# min_pct % of the cells of either side (as scran::findMarkers' default
# pairwise t-test), with Benjamini-Hochberg FDR. logFC: difference of mean
# log-expression (A - B), i.e. log2 fold change for log2-scale logcounts.
.markerTable <- function(seA, seB, min_pct = 5) {
    xa <- SingleCellExperiment::logcounts(seA)
    xb <- SingleCellExperiment::logcounts(seB)
    na <- ncol(xa)
    nb <- ncol(xb)
    ma <- Matrix::rowMeans(xa)
    mb <- Matrix::rowMeans(xb)
    va <- pmax((Matrix::rowMeans(xa^2) - ma^2) * na / (na - 1), 0)
    vb <- pmax((Matrix::rowMeans(xb^2) - mb^2) * nb / (nb - 1), 0)
    pa <- 100 * Matrix::rowMeans(xa > 0)
    pb <- 100 * Matrix::rowMeans(xb > 0)
    se2 <- va / na + vb / nb
    t <- (ma - mb) / sqrt(se2)
    df <- se2^2 / ((va / na)^2 / (na - 1) + (vb / nb)^2 / (nb - 1))
    p <- 2 * stats::pt(-abs(t), df)
    tb <- data.frame(gene = rownames(xa), logFC = ma - mb, mean_A = ma,
        mean_B = mb, percent_A = pa, percent_B = pb, t = t, p_value = p,
        row.names = NULL)
    tb <- tb[pmax(pa, pb) >= min_pct & is.finite(tb$t), , drop = FALSE]
    tb$FDR <- stats::p.adjust(tb$p_value, method = "BH")
    tb[order(tb$FDR, -abs(tb$logFC)), , drop = FALSE]
}

.compareMarkers <- function(seA, seB, labA, labB, n_label = 10L,
                            fdr = 0.05, min_lfc = 0.25) {
    if (ncol(seA) < 3 || ncol(seB) < 3)
        return(.notAvailableResult(
            "Each side needs at least 3 cells to test marker genes."))
    if (!"logcounts" %in% SummarizedExperiment::assayNames(seA))
        return(.notAvailableResult("No 'logcounts' assay in the object."))
    tb <- .markerTable(seA, seB)
    if (!nrow(tb)) return(.notAvailableResult("No gene to test."))
    tb$higher_in <- ifelse(tb$FDR < fdr & tb$logFC >= min_lfc, labA,
        ifelse(tb$FDR < fdr & tb$logFC <= -min_lfc, labB, "not significant"))
    d <- tb
    d$y <- pmin(-log10(pmax(d$FDR, 1e-300)), 300)
    top <- function(side) {
        z <- d[d$higher_in == side, , drop = FALSE]
        utils::head(z[order(z$FDR, -abs(z$logFC)), , drop = FALSE], n_label)
    }
    lab <- rbind(top(labA), top(labB))
    cols <- stats::setNames(c(.COMPARE_COLS, "grey75"),
                            c(labA, labB, "not significant"))
    d$higher_in <- factor(d$higher_in, levels = names(cols))
    p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$logFC, y = .data$y,
            colour = .data$higher_in)) +
        ggplot2::geom_vline(xintercept = c(-min_lfc, min_lfc),
            linetype = "dashed", linewidth = 0.3, colour = "grey50") +
        ggplot2::geom_hline(yintercept = -log10(fdr), linetype = "dashed",
            linewidth = 0.3, colour = "grey50") +
        ggplot2::geom_point(size = 1.6, alpha = 0.8) +
        ggplot2::geom_text(data = lab, ggplot2::aes(label = .data$gene),
            vjust = -0.6, size = 4, fontface = "italic", check_overlap = TRUE,
            show.legend = FALSE) +
        ggplot2::scale_colour_manual(values = cols, name = "Higher in",
                                        drop = FALSE) +
        ggplot2::labs(x = sprintf("log2 fold change (%s vs %s)", labA, labB),
            y = "-log10 FDR", title = "Marker genes",
            caption = paste0(sprintf(paste("Welch t-test on log-expression,",
                "%d genes detected in >= 5%% of the cells of either side;",
                "coloured: FDR < %g and |log2 FC| >= %g.\n"), nrow(tb), fdr,
                min_lfc), .MARKER_CAVEAT)) +
        ggplot2::theme_minimal(base_size = 15) +
        ggplot2::theme(legend.position = "top",
                        panel.grid.minor = ggplot2::element_blank(),
                        plot.caption = ggplot2::element_text(size = 11,
                                                            colour = "grey40"))
    list(plot = p, table = tb)
}

# Region overview ------------------------------------------------------------

# One row per region: cells and the three most frequent cell types.
.regionSummary <- function(se, regions, lab) {
    rows <- lapply(names(regions), function(nm) {
        sub <- .subsetBySelection(se, regions[[nm]])
        top <- ""
        if (!is.na(lab) && lab %in% colnames(colData(sub)) && ncol(sub)) {
            tb <- sort(table(as.character(colData(sub)[[lab]])),
                        decreasing = TRUE)
            tb <- utils::head(tb[tb > 0], 3)
            top <- paste(sprintf("%s (%.0f%%)", names(tb),
                                100 * as.numeric(tb) / ncol(sub)),
                        collapse = ", ")
        }
        data.frame(Region = nm, Cells = ncol(sub), `Main cell types` = top,
                    check.names = FALSE)
    })
    do.call(rbind, rows)
}
