# Saved regions drawn as outlines on a SpatialPlotPanel (ShowRegions).
# A saved region is a set of FOV or cell ids; its outline is the concave
# hull of its cells' centres, in the coordinates of the plotted cells, so
# it lines up with them (the axes then label it in micrometres).

# Okabe-Ito colours, black first; recycled beyond eight regions.
.REGION_COLOURS <- c("#000000", "#D55E00", "#0072B2", "#E69F00", "#009E73",
                        "#CC79A7", "#56B4E9", "#F0E442")

.regionColours <- function(n) rep_len(.REGION_COLOURS, n)

# The shown regions' ids, from the saved regions (name -> ids). A shown
# region that is not saved keeps the ids it was given (a panel built in
# code); a deleted one is dropped from the menu by .syncShownRegions().
.shownRegionIds <- function(x, saved) {
    shown <- x@ShowRegions
    ids <- x@RegionIds
    hit <- intersect(shown, names(saved))
    ids[hit] <- unname(saved[hit])
    ids[intersect(shown, names(ids))]
}

# The panel after the saved regions changed: RegionIds follows them. With
# `strict` (a region deleted in the app), regions no longer saved leave
# ShowRegions; otherwise (launch) a region given with its ids stays.
.syncShownRegions <- function(x, saved, strict = TRUE) {
    keep <- names(saved)
    if (!strict) keep <- c(keep, names(x@RegionIds))
    x@ShowRegions <- x@ShowRegions[x@ShowRegions %in% keep]
    x@RegionIds <- .shownRegionIds(x, saved)
    x
}

# One closed outline (data frame x, y) around points `xy`: concave hull
# (sf/GEOS), convex hull if that fails. Large regions are thinned first:
# the outline needs the edge, not every cell.
.hullOutline <- function(xy, ratio = 0.3, n_max = 20000L) {
    xy <- xy[stats::complete.cases(xy), , drop = FALSE]
    xy <- unique(xy)
    if (nrow(xy) < 3) return(NULL)
    if (nrow(xy) > n_max)
        xy <- xy[unique(round(seq(1, nrow(xy), length.out = n_max))), ,
                    drop = FALSE]
    hull <- tryCatch({
        h <- sf::st_concave_hull(sf::st_multipoint(xy), ratio = ratio,
                                    allow_holes = FALSE)
        sf::st_coordinates(h)[, c("X", "Y"), drop = FALSE]
    }, error = function(e) NULL)
    if (is.null(hull) || nrow(hull) < 3) {
        i <- grDevices::chull(xy)
        hull <- xy[c(i, i[1]), , drop = FALSE]
    }
    data.frame(x = hull[, 1], y = hull[, 2])
}

# Separate patches of points: occupied squares of a grid (1/40 of the
# extent, or three times the typical spacing of the points when they are
# sparser) joined to their 8 neighbours. Returns a patch number per
# point, so a region made of distant parts gets one outline per part
# instead of a hull bridging them.
.pointPatches <- function(xy, n_bins = 40L) {
    if (nrow(xy) < 2) return(rep(1L, nrow(xy)))
    ext <- c(diff(range(xy[, 1])), diff(range(xy[, 2])))
    w <- max(max(ext) / n_bins, 3 * sqrt(prod(ext) / nrow(xy)))
    if (!is.finite(w) || w <= 0) return(rep(1L, nrow(xy)))
    gx <- floor((xy[, 1] - min(xy[, 1])) / w)
    gy <- floor((xy[, 2] - min(xy[, 2])) / w)
    key <- paste(gx, gy)
    bins <- unique(data.frame(gx = gx, gy = gy, key = key))
    nb <- expand.grid(dx = -1:1, dy = -1:1)
    edges <- do.call(rbind, lapply(seq_len(nrow(nb)), function(i) {
        k <- paste(bins$gx + nb$dx[i], bins$gy + nb$dy[i])
        hit <- k %in% bins$key
        cbind(bins$key[hit], k[hit])
    }))
    g <- igraph::graph_from_edgelist(edges, directed = FALSE)
    unname(igraph::components(g)$membership[key])
}

# Outlines of the regions `region_ids` (name -> comma-separated ids) over
# the cells of `se` (the plotted cells): one data frame with region, group
# (one per separate part) and x, y. A region is outlined where it overlaps
# the plot.
.regionOutlines <- function(se, region_ids) {
    xy <- SpatialExperiment::spatialCoords(se)
    out <- lapply(names(region_ids), function(nm) {
        cells <- colnames(.subsetBySelection(se, region_ids[[nm]]))
        if (!length(.splitIDs(region_ids[[nm]])) || !length(cells))
            return(NULL)
        pts <- xy[match(cells, colnames(se)), , drop = FALSE]
        patch <- .pointPatches(pts)
        parts <- lapply(unique(patch), function(k) {
            d <- .hullOutline(pts[patch == k, , drop = FALSE])
            if (!is.null(d)) d$group <- paste(nm, k, sep = "#")
            d
        })
        d <- do.call(rbind, parts)
        if (is.null(d)) return(NULL)
        d$region <- nm
        d
    })
    out <- do.call(rbind, out)
    if (is.null(out)) return(NULL)
    out$region <- factor(out$region, levels = names(region_ids))
    out
}

# The plot with the outlines of the shown regions on top (on a white
# halo), a legend "Region", and a light fill when `fill`. New colour/fill scales
# (ggnewscale) keep the cells' own scales.
.addRegionOutlines <- function(p, se, region_ids, fill = FALSE) {
    if (!inherits(p, "ggplot") || !length(region_ids)) return(p)
    d <- .regionOutlines(se, region_ids)
    if (is.null(d)) return(p)
    lv <- levels(droplevels(d$region))
    d$region <- factor(d$region, levels = lv)
    cols <- stats::setNames(.regionColours(length(lv)), lv)
    guide <- ggplot2::guide_legend(title = "Region", order = 99,
        theme = ggplot2::theme(legend.title = ggplot2::element_text(
            size = 9, face = "bold")))
    if (fill) {
        p <- p + ggnewscale::new_scale_fill() +
            ggplot2::geom_polygon(data = d, ggplot2::aes(x = .data$x,
                y = .data$y, fill = .data$region, group = .data$group),
                alpha = 0.15, colour = NA, inherit.aes = FALSE,
                show.legend = FALSE) +
            ggplot2::scale_fill_manual(values = cols, guide = "none")
    }
    # a white halo under each outline keeps it visible on any cell colour
    p + ggplot2::geom_polygon(data = d, ggplot2::aes(x = .data$x,
            y = .data$y, group = .data$group), colour = "white", fill = NA,
            linewidth = 2.2, inherit.aes = FALSE) +
        ggnewscale::new_scale_colour() +
        ggplot2::geom_polygon(data = d, ggplot2::aes(x = .data$x,
            y = .data$y, colour = .data$region, group = .data$group),
            fill = NA, linewidth = 1, inherit.aes = FALSE) +
        ggplot2::scale_colour_manual(values = cols, name = "Region",
            guide = guide)
}

# ShowRegions menu of one spatial plot panel.
.updateShowRegions <- function(session, enc, saved, pn) {
    choices <- unique(c(names(saved), names(pn@RegionIds)))
    shiny::updateSelectizeInput(session, paste0(enc, "_ShowRegions"),
        choices = choices, selected = intersect(pn@ShowRegions, choices))
    invisible(NULL)
}

# The saved regions changed: every spatial plot panel updates its menu and,
# when the ids of a shown region changed, redraws.
.regionsChangedPlots <- function(session, pObjects, rObjects, saved) {
    is_plot <- vapply(pObjects$memory, methods::is, logical(1),
                        "SpatialPlotPanel")
    for (target in names(pObjects$memory)[is_plot]) {
        old <- pObjects$memory[[target]]
        new <- .syncShownRegions(old, saved)
        pObjects$memory[[target]] <- new
        .updateShowRegions(session, target, saved, new)
        if (!identical(old@RegionIds, new@RegionIds))
            .spatialUpdate(target, rObjects)
    }
    invisible(NULL)
}

# ShowRegions input -> slot, with the ids of the chosen regions.
.showRegionsObserver <- function(enc, input, pObjects, rObjects) {
    id <- paste0(enc, "_ShowRegions")
    shiny::observeEvent(input[[id]], {
        v <- as.character(input[[id]])
        pn <- pObjects$memory[[enc]]
        if (identical(v, pn@ShowRegions)) return()
        pn@ShowRegions <- v
        pObjects$memory[[enc]] <- .syncShownRegions(pn,
            .savedRegions(pObjects), strict = FALSE)
        .spatialUpdate(enc, rObjects)
    }, ignoreInit = TRUE, ignoreNULL = FALSE)
}
