#' @import SpatialFeatureExperiment
NULL

# Spatial statistics on a selected region. The neighbour graph is k-NN on
# cell centroids (available on every platform, unlike polygons), rebuilt on
# the selection so every cell has k neighbours inside the region.
# The @import above registers the coercion to SpatialFeatureExperiment.

.toSFEWithKNNNeighbors <- function(se, k = 6L) {
    sfe <- as(se, "SpatialFeatureExperiment")
    SpatialFeatureExperiment::colGraph(sfe, "knn") <-
        SpatialFeatureExperiment::findSpatialNeighbors(
            sfe, type = "spatialCoords", method = "knearneigh",
            k = as.integer(k),
            style = "W", zero.policy = TRUE)
    sfe
}

# The cell polygons (colData column "polygons") as a colGeometry
# ("cellSeg"), so that maps of local statistics draw the cells' shapes; the
# statistics still use the k-NN graph on the centroids. Only the map
# functions add them: the other statistics do not need them.
.addCellPolygons <- function(sfe) {
    if (!.drawPolygons(sfe)) return(sfe)
    geo <- sf::st_geometry(colData(sfe)[["polygons"]])
    if (length(geo) != ncol(sfe)) return(sfe)
    SpatialFeatureExperiment::colGeometry(sfe, "cellSeg") <-
        sf::st_sf(geometry = geo, row.names = colnames(sfe))
    sfe
}

# Geometry used to draw a map: the polygons if present, else the centroids.
.mapGeometry <- function(sfe) {
    if ("cellSeg" %in% SpatialFeatureExperiment::colGeometryNames(sfe))
        "cellSeg" else 1
}

# Join counts need binary, symmetric weights: the test (Cliff and Ord 1981)
# assumes a symmetric matrix and counts joins, so the row-standardised k-NN
# graph used by the Moran statistics ("W", not symmetric) is not suitable;
# with it the variance can even be negative (?spdep::joincount.multi). Two
# cells are joined if either is among the other's k nearest neighbours.
.joincountWeights <- function(sfe) {
    nb <- spdep::make.sym.nb(SpatialFeatureExperiment::colGraph(sfe,
        "knn")$neighbours)
    spdep::nb2listw(nb, style = "B", zero.policy = TRUE)
}

# droplevels(): a region keeps the factor levels of the whole dataset, and
# a cell type absent from the region gives NaN rows (zero variance).
.joincountDF <- function(sfe, group_col) {
    jc <- spdep::joincount.multi(droplevels(factor(colData(sfe)[[group_col]])),
        .joincountWeights(sfe), zero.policy = TRUE)
    df <- as.data.frame(jc)
    colnames(df)[colnames(df) == "z-value"] <- "z_value"
    df$pair <- rownames(jc)
    df
}

.STATS_PLOTS <- c(
    "Spatial neighbour graph (k-NN)"  = "graph_plot",
    "Local Moran's I"                 = "localmoran_plot",
    "Moran scatter plot"              = "moran_plot",
    "Local cluster significance"      = "locclust_plot",
    "Join-count statistics"           = "joincount_plot",
    "Cell-type co-occurrence heatmap" = "joincount_heatmap_plot",
    "L-function (Lest)"               = "lest_plot",
    "L-cross function (Lcross)"       = "lcross_plot")

.computeSpatialStat <- function(se, plot_type, genes = character(0),
                                group_col = NA_character_, k = 6L,
                                alpha = 0.05, l_types = character(0),
                                l_envelope = FALSE) {
    has_groups <- !is.na(group_col) &&
        group_col %in% colnames(colData(se)) &&
        !all(is.na(colData(se)[[group_col]]))
    need_groups <- c("lest_plot", "lcross_plot", "joincount_plot",
        "joincount_heatmap_plot")
    # Unlabelled cells are left out only where the labels are used.
    if (has_groups && plot_type %in% need_groups)
        se <- se[, !is.na(colData(se)[[group_col]])]
    if (ncol(se) < max(5, k + 1)) {
        return(.notAvailablePlot(sprintf(
            "Too few cells (%d) in this selection for k = %d", ncol(se), k)))
    }
    if (plot_type %in% need_groups && !has_groups) {
        return(.notAvailablePlot(
            "No cell-type column chosen / available for this statistic"))
    }
    # Few cells or rare types: a caption says so.
    small <- if (plot_type %in% c("lest_plot", "lcross_plot"))
        .smallSampleNote(ncol(se))
    else if (plot_type %in% c("joincount_plot", "joincount_heatmap_plot"))
        .smallSampleNote(ncol(se), table(colData(se)[[group_col]]))
    # L-functions work on point patterns; no neighbour graph involved.
    if (plot_type %in% c("lest_plot", "lcross_plot"))
        return(.addCaption(.lFunctionPlot(se, plot_type, group_col, l_types,
                                            l_envelope), small))

    sfe <- .toSFEWithKNNNeighbors(se, k)
    genes <- intersect(genes, rownames(sfe))
    gene_plots <- c("localmoran_plot", "moran_plot", "locclust_plot")
    if (plot_type %in% gene_plots && length(genes) == 0)
        return(.notAvailablePlot(
            "Choose at least one gene present in the data"))

    switch(plot_type,
        graph_plot = Voyager::plotColGraph(sfe, colGraphName = "knn",
            colGeometryName = 1) +
            ggplot2::theme_void(),
        localmoran_plot = .localMoranPlot(sfe, genes),
        moran_plot = .moranScatterPlot(sfe, genes[1]),
        locclust_plot = .localClusterPlot(sfe, genes[1], alpha, k),
        joincount_plot = .addCaption(.joincountBarPlot(sfe, group_col, k),
                                        small),
        joincount_heatmap_plot = .joincountHeatmap(sfe, group_col, k, small),
        .notAvailablePlot(paste("Unknown plot type:", plot_type)))
}

# L(r) - r of one cell type (Lest) or of a pair (Lcross), with spatstat,
# in micrometres when the unit is known. `types`: the chosen types (first =
# Lest; first two = Lcross); missing ones are the most frequent types with
# >= 10 cells. The radius goes up to a quarter of the shorter side of the
# region, the usual limit for edge corrections. `envelope`: a pointwise band
# from 39 simulations of complete spatial randomness (CSR).
.lFunctionPlot <- function(se, plot_type, group_col, types = character(0),
                            envelope = FALSE) {
    labs <- droplevels(factor(colData(se)[[group_col]]))
    counts <- sort(table(labs), decreasing = TRUE)
    n_needed <- if (plot_type == "lcross_plot") 2L else 1L
    chosen <- .lTypes(types, counts, n_needed)
    if (is.null(chosen))
        return(.notAvailablePlot(
            "Not enough cells per cell type in this selection"))
    u <- .spatialUnits(se)
    xy <- SpatialExperiment::spatialCoords(se) * u$f
    keep <- !is.na(labs)
    win <- spatstat.geom::owin(range(xy[keep, 1]), range(xy[keep, 2]))
    X <- spatstat.geom::ppp(xy[keep, 1], xy[keep, 2], window = win,
                            marks = labs[keep], check = FALSE)
    r <- .lRadii(xy[keep, , drop = FALSE])
    fun <- if (n_needed == 1L) spatstat.explore::Lest
        else spatstat.explore::Lcross
    args <- list(r = r, correction = "isotropic")
    if (n_needed == 1L) X <- spatstat.geom::unmark(X[X$marks == chosen[1]])
    else args <- c(args, list(i = chosen[1], j = chosen[2]))
    d <- if (isTRUE(envelope)) {
        e <- do.call(spatstat.explore::envelope, c(list(X, fun, nsim = 39L,
            verbose = FALSE, savefuns = FALSE), args))
        data.frame(r = e$r, obs = e$obs - e$r, lo = e$lo - e$r,
                    hi = e$hi - e$r)
    } else {
        f <- do.call(fun, c(list(X), args))
        data.frame(r = f$r, obs = f$iso - f$r, lo = NA_real_, hi = NA_real_)
    }
    .lPlot(d, chosen, n_needed, u$unit, envelope)
}

# The types to use: the chosen ones present with >= 10 cells, completed by
# the most frequent such types; NULL when there are not enough.
.lTypes <- function(types, counts, n_needed) {
    ok <- names(counts[counts >= 10])
    chosen <- unique(c(intersect(types[nzchar(types)], ok), ok))
    if (length(chosen) < n_needed) return(NULL)
    chosen[seq_len(n_needed)]
}

.lPlot <- function(d, chosen, n_needed, unit, envelope) {
    title <- if (n_needed == 1L) sprintf("L(r) - r: %s", chosen[1])
        else sprintf("Lcross(r) - r: %s to %s", chosen[1], chosen[2])
    p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$r))
    if (isTRUE(envelope))
        # The band is thin next to a strongly clustered curve: its edges
        # are drawn as lines so it stays visible.
        p <- p + ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lo,
                                                    ymax = .data$hi),
                                        fill = "grey75", alpha = 0.7) +
            ggplot2::geom_line(ggplot2::aes(y = .data$lo), colour = "grey30",
                                linewidth = 0.4) +
            ggplot2::geom_line(ggplot2::aes(y = .data$hi), colour = "grey30",
                                linewidth = 0.4)
    p + ggplot2::geom_hline(yintercept = 0, linetype = "dashed",
                            colour = "grey40") +
        ggplot2::geom_line(ggplot2::aes(y = .data$obs), colour = "#B3261E",
                            linewidth = 1) +
        ggplot2::labs(x = sprintf("r (%s)", unit),
            y = sprintf("L(r) - r (%s)", unit),
            title = paste(strwrap(title, 40), collapse = "\n"),
            caption = paste(strwrap(paste(
                "Above 0: more", if (n_needed == 1L) "clustered" else
                    "neighbours of the second type around the first",
                "than at random; below 0: fewer. Dashed: complete spatial",
                "randomness.", if (isTRUE(envelope)) sprintf(paste(
                    "Grey band: range of 39 random simulations (pointwise,",
                    "about 5%%), at most %s %s wide."),
                    format(signif(max(d$hi - d$lo, na.rm = TRUE), 2)), unit)),
                60), collapse = "\n")) +
        ggplot2::theme_minimal(base_size = 13) +
        ggplot2::theme(plot.caption = ggplot2::element_text(size = 9,
            colour = "grey40"), panel.grid.minor = ggplot2::element_blank())
}

.lRadii <- function(xy) {
    side <- min(diff(range(xy[, 1])), diff(range(xy[, 2])))
    seq(0, max(side, 1e-6) / 4, length.out = 100)
}

.runLocalMoran <- function(sfe, genes) {
    Voyager::runUnivariate(sfe, features = genes, type = "localmoran",
        zero.policy = TRUE, colGraphName = "knn",
        colGeometryName = 1)
}

.localMoranPlot <- function(sfe, genes) {
    sfe <- .addCellPolygons(.runLocalMoran(sfe, genes))
    p <- Voyager::plotLocalResult(sfe, name = "localmoran", features = genes,
        ncol = 2, colGeometryName = .mapGeometry(sfe), divergent = TRUE,
        diverge_center = 0)
    # several genes: a patchwork, whose parts each need the theme
    bottom <- ggplot2::theme(legend.position = "bottom")
    p <- if (inherits(p, "patchwork")) p & bottom else p + bottom
    .addCaption(.rasterisePoints(p, ncol(sfe)), .polygonNote(sfe))
}

.moranScatterPlot <- function(sfe, gene) {
    sfe <- Voyager::runUnivariate(sfe, feature = gene, zero.policy = TRUE,
        type = "moran.plot", colGraphName = "knn",
        colGeometryName = 1)
    Voyager::moranPlot(sfe, feature = gene, graphName = "knn")
}

# Cells whose local Moran's I is significant (adjusted p < alpha), coloured
# by their cluster type (High-High, Low-Low, ...); the others are greyed.
.localClusterPlot <- function(sfe, gene, alpha, k) {
    sfe <- .addCellPolygons(.runLocalMoran(sfe, gene))
    # localResults() is exported by SpatialFeatureExperiment, not Voyager.
    lm <- SpatialFeatureExperiment::localResults(sfe)[["localmoran"]][[1]]
    lm$locClust <- ifelse(lm[["-log10p_adj"]] > -log10(alpha),
        as.character(lm$mean), "non-significant")
    SpatialFeatureExperiment::localResults(sfe)[["localmoran"]][[1]] <- lm
    # The usual LISA colours: hot spots red, cold spots blue, the rest grey.
    cols <- c(`High-High` = "#D7191C", `Low-Low` = "#2C7BB6",
                `High-Low` = "#FDAE61", `Low-High` = "#ABD9E9",
                `non-significant` = "grey85")
    p <- Voyager::plotLocalResult(sfe, features = gene, name = "localmoran",
        attribute = "locClust", colGeometryName = .mapGeometry(sfe))
    # Replace Voyager's scale (adding a second one prints a message): colour
    # for points, fill for polygons.
    p$scales$scales <- Filter(function(s)
        !any(c("colour", "fill") %in% s$aesthetics), p$scales$scales)
    p <- p + ggplot2::scale_colour_manual(values = cols,
                                            na.value = "grey85") +
        ggplot2::scale_fill_manual(values = cols, na.value = "grey85") +
        ggplot2::guides(colour = ggplot2::guide_legend(
            override.aes = list(size = 3))) +
        ggplot2::theme(legend.position = "bottom") +
        ggplot2::labs(caption = sprintf(
            "Significant: adjusted p < %g (local Moran's I, k = %d)",
            alpha, k))
    .addCaption(.rasterisePoints(p, ncol(sfe)), .polygonNote(sfe))
}

.joincountBarPlot <- function(sfe, group_col, k) {
    df <- .joincountDF(sfe, group_col)
    df <- df[order(-abs(df$z_value)), ]
    df$pair <- factor(df$pair, levels = rev(df$pair))
    ggplot2::ggplot(df, ggplot2::aes(x = pair, y = z_value,
        fill = z_value > 0)) +
        ggplot2::geom_col() +
        ggplot2::coord_flip() +
        ggplot2::scale_fill_manual(
            values = c(`TRUE` = "#F7A11A", `FALSE` = "#4ECDC4"),
            guide = "none") +
        ggplot2::labs(x = NULL, y = "z-value", title = sprintf(
            "Join-count statistics (%s, k = %d)", group_col, k)) +
        ggplot2::theme_minimal()
}

.joincountHeatmap <- function(sfe, group_col, k, note = NULL) {
    df <- .joincountDF(sfe, group_col)
    lv <- levels(droplevels(factor(colData(sfe)[[group_col]])))
    z <- matrix(NA_real_, length(lv), length(lv), dimnames = list(lv, lv))
    parts <- strsplit(df$pair, ":")
    for (i in seq_along(parts)) {
        if (length(parts[[i]]) != 2) next          # skip the "Jtot" total row
        a <- parts[[i]][1]
        b <- parts[[i]][2]
        z[a, b] <- z[b, a] <- df$z_value[i]
    }
    zl <- max(abs(z), na.rm = TRUE)
    if (!is.finite(zl) || zl == 0) {
        return(.notAvailablePlot(
            "Not enough cell-type pairs in this selection"))
    }
    pal <- grDevices::colorRampPalette(c("#4ECDC4", "white", "#F7A11A"))
    pheatmap::pheatmap(z, cluster_rows = FALSE, cluster_cols = FALSE,
        color = pal(101), breaks = seq(-zl, zl, length.out = 102),
        # Values are unreadable beyond ~15 types; the colours remain.
        display_numbers = nrow(z) <= 15, number_format = "%.1f",
        na_col = "grey90", angle_col = 90,
        fontsize_col = .heatmapFont(ncol(z)),
        fontsize_row = .heatmapFont(nrow(z)),
        main = paste(c(sprintf("Co-occurrence (join-count z, k = %d)", k),
            if (!is.null(note)) strwrap(note, 50)), collapse = "\n"),
        silent = TRUE)
}

# Genes scanned for Moran's I: the first top_n of metadata(se)$gene_ranks,
# else the top_n most expressed genes of `se`.
.candidateGenes <- function(se, top_n = 200L) {
    cand <- S4Vectors::metadata(se)$gene_ranks
    if (is.null(cand)) {
        a <- if ("counts" %in% SummarizedExperiment::assayNames(se))
            "counts" else "logcounts"
        tot <- Matrix::rowSums(SummarizedExperiment::assay(se, a))
        cand <- rownames(se)[order(tot, decreasing = TRUE)]
    }
    intersect(utils::head(cand, top_n), rownames(se))
}

# Moran's I scan over the most expressed genes (or metadata(se)$gene_ranks),
# or over `genes` when given (to rank two regions on the same genes).
.computeSVGRanking <- function(se, top_n = 200L, k = 6L, genes = NULL) {
    # An empty table carries the reason, shown in the panel.
    empty <- function(why) structure(data.frame(gene = character(0),
                                                moran_i = numeric(0)),
                                                reason = why)
    if (ncol(se) < max(5, k + 1))
        return(empty(sprintf(
            "Too few cells in this selection (%d) for k = %d.", ncol(se), k)))
    cand <- if (is.null(genes)) .candidateGenes(se, top_n)
    else intersect(genes, rownames(se))
    if (length(cand) == 0) return(empty("No genes to rank in this dataset."))
    sfe <- .toSFEWithKNNNeighbors(se, k)
    m <- Voyager::calculateMoransI(sfe, features = cand, colGraphName = "knn",
        colGeometryName = 1, zero.policy = TRUE)
    tbl <- data.frame(gene = rownames(m), moran_i = m$moran, row.names = NULL)
    tbl <- tbl[!is.na(tbl$moran_i), , drop = FALSE]
    if (nrow(tbl) == 0)
        return(empty(paste("Moran's I could not be computed for any gene",
            "(no variation in this selection?).")))
    tbl[order(-tbl$moran_i), , drop = FALSE]
}
