# SpatialPlotPanel: cells on the tissue, coloured by an annotation, a QC
# metric or a gene.

# Colours of the categories of a factor column, fixed on the whole dataset
# (NULL for other columns), with the colours given in spiSEE(colours = )
# on top.
.categoryPalette <- function(se, colorby) {
    if (!colorby %in% colnames(colData(se))) return(NULL)
    v <- colData(se)[[colorby]]
    if (!is.factor(v)) return(NULL)
    lv <- levels(v)
    .applyUserColours(stats::setNames(.discretePalette(length(lv)), lv), se,
                        colorby)
}

# The colours given in spiSEE(colours = ) for `column`, over `pal`.
.applyUserColours <- function(pal, se, column) {
    user <- S4Vectors::metadata(se)$spiSEE_colours[[column]]
    if (is.null(pal) || !length(user)) return(pal)
    hit <- intersect(names(user), names(pal))
    pal[hit] <- user[hit]
    pal
}

# SpaceTrooper::plotPolygons() runs data.frame(colData(se)), which splits the
# sf 'polygons' column into polygons.* columns and then fails to find
# 'polygons'. Draw the geometry directly instead.
.polygonPlot <- function(se, colorby, palette = NULL) {
    value <- colData(se)[[colorby]]
    df <- sf::st_sf(value = value,
                    geometry = sf::st_geometry(colData(se)[["polygons"]]))
    p <- ggplot2::ggplot(df, ggplot2::aes(fill = value)) +
        ggplot2::geom_sf(colour = NA) +
        ggplot2::theme_minimal() + ggplot2::labs(fill = colorby)
    if (is.numeric(value))
        return(p + ggplot2::scale_fill_viridis_c(option = "D",
            na.value = "grey85"))
    lv <- levels(factor(value))
    pal <- if (!is.null(palette) && all(lv %in% names(palette))) palette[lv]
    else stats::setNames(.discretePalette(length(lv)), lv)
    p + ggplot2::scale_fill_manual(values = pal, na.value = "grey85")
}

setMethod("initialize", "SpatialPlotPanel", function(.Object, ...) {
    .Object <- callNextMethod(.Object, ...)
    if (length(.Object@ColorBy)     == 0) .Object@ColorBy     <- ""
    # NA: .refineParameters() sets TRUE when the data have polygons.
    if (length(.Object@UsePolygons) == 0) .Object@UsePolygons <- NA
    if (length(.Object@PointSize)   == 0) .Object@PointSize   <- 0.5
    if (length(.Object@RegionFill)  == 0) .Object@RegionFill  <- FALSE
    if (length(.Object@RegionIds)   == 0)
        .Object@RegionIds <- stats::setNames(character(0), character(0))
    .Object
})

setValidity("SpatialPlotPanel", function(object) {
    ids <- object@RegionIds
    msg <- c(
        if (anyNA(object@ShowRegions) || anyDuplicated(object@ShowRegions))
            "'ShowRegions' must be distinct region names",
        if (length(object@RegionFill) != 1 || is.na(object@RegionFill))
            "'RegionFill' must be TRUE or FALSE",
        if (length(ids) && (is.null(names(ids)) || any(!nzchar(names(ids)))))
            "'RegionIds' must be named by region")
    if (length(msg)) msg else TRUE
})

# Categories shown in colour; the others become "Other" (grey). Only values
# present in the column are kept.
.HIGHLIGHT_OTHER <- "Other"

.applyHighlight <- function(value, highlight) {
    lv <- levels(factor(value))
    keep <- intersect(highlight, lv)
    if (!length(keep)) return(NULL)
    v <- as.character(value)
    v[!is.na(v) & !v %in% keep] <- .HIGHLIGHT_OTHER
    factor(v, levels = c(keep, .HIGHLIGHT_OTHER))
}

# Categories of a colData column, for the highlight menu (none for numeric
# columns and genes).
.highlightChoices <- function(se, colorby) {
    if (!length(colorby) || is.na(colorby) ||
        !colorby %in% colnames(colData(se))) return(character(0))
    v <- colData(se)[[colorby]]
    if (is.numeric(v) && !is.factor(v)) return(character(0))
    lv <- levels(factor(v))
    if (length(lv) > 200) character(0) else lv
}

#' @rdname SpatialPlotPanel
#' @export
setMethod(".refineParameters", "SpatialPlotPanel", function(x, se) {
    x <- callNextMethod()
    # Default on only when polygons exist and the dataset is small enough to
    # draw them: thousands of polygons per panel freeze the browser.
    if (!is.null(x) && isTRUE(is.na(x@UsePolygons)))
        x@UsePolygons <- .autoPolygons(se)
    x
})

#' @rdname SpatialPlotPanel
#' @export
setMethod(".fullName",   "SpatialPlotPanel", function(x) "Spatial Plot")
#' @rdname SpatialPlotPanel
#' @export
setMethod(".panelColor", "SpatialPlotPanel", function(x) "#EF476F")
#' @rdname SpatialPlotPanel
#' @export
setMethod(".defineOutput", "SpatialPlotPanel", function(x)
    .withBusy(shiny::plotOutput(.getEncodedName(x), height = "600px")))

# Menu content: annotations, then QC metrics (and PCs), then genes, as a
# table for a server-side selectize with option groups.
.colorByGroups <- function(se) {
    lab <- .labelColumns(se)
    qc <- unique(c(grep("^PC", colnames(colData(se)), value = TRUE),
                    .qcMetrics(se)))
    genes <- setdiff(.geneChoices(se), c(lab, qc))
    v <- c(lab, qc, genes)
    data.frame(value = v, label = v,
        group = rep(c("Annotation", "QC", "Genes"),
                    c(length(lab), length(qc), length(genes))),
        stringsAsFactors = FALSE)
}

.COLOR_BY_OPTIONS <- list(optgroupField = "group",
    optgroupValueField = "value", optgroupLabelField = "label",
    lockOptgroupOrder = TRUE,
    optgroups = list(list(value = "Annotation", label = "Annotation"),
        list(value = "QC", label = "QC"),
        list(value = "Genes", label = "Genes")))

# Fills the Colour-by menu of `enc` (server-side: gene lists are long).
.fillColorBy <- function(session, enc, se, selected) {
    shiny::updateSelectizeInput(session, paste0(enc, "_ColorBy"),
        choices = .colorByGroups(se), selected = selected, server = TRUE,
        options = .COLOR_BY_OPTIONS)
}

# "" means: first label column, else first QC metric, else first gene.
.resolveColorBy <- function(x, se) {
    cb <- x@ColorBy
    if (nzchar(cb) && cb %in% c(colnames(colData(se)), rownames(se)))
        return(cb)
    cand <- c(.defaultLabelCol(se), .qcMetrics(se), .geneChoices(se))
    cand[!is.na(cand)][1]
}

#' @rdname SpatialPlotPanel
#' @export
setMethod(".defineInterface", "SpatialPlotPanel", function(x, se, select_info) {
    enc <- .getEncodedName(x)
    list(iSEE::collapseBox(
        id = paste0(enc, "_DataBoxOpen"), title = "Data parameters",
        open = TRUE,
        # filled server-side in .createObservers (gene lists can be very long)
        shiny::selectizeInput(paste0(enc, "_ColorBy"),
                                "Colour by (annotation, QC metric or gene):",
            choices = .resolveColorBy(x, se),
            selected = .resolveColorBy(x, se)),
        shiny::selectizeInput(paste0(enc, "_Highlight"),
            "Highlight categories (others in grey):",
            choices = .highlightChoices(se, .resolveColorBy(x, se)),
            selected = x@Highlight, multiple = TRUE),
        shiny::checkboxInput(paste0(enc, "_UsePolygons"),
                            "Draw cell polygons (slower on large regions)",
            value = isTRUE(x@UsePolygons)),
        shiny::sliderInput(paste0(enc, "_PointSize"), "Point size:", min = 0.1,
                            max = 3,
            value = x@PointSize, step = 0.1),
        # choices: the saved regions, filled in .createObservers
        shiny::selectizeInput(paste0(enc, "_ShowRegions"),
            "Outline saved regions:",
            choices = unique(c(x@ShowRegions, names(x@RegionIds))),
            selected = x@ShowRegions, multiple = TRUE),
        shiny::checkboxInput(paste0(enc, "_RegionFill"),
            "Light fill inside the outlines", value = isTRUE(x@RegionFill)),
        .selectionHelp(se)
    ))
})

#' @rdname SpatialPlotPanel
#' @export
setMethod(".generateOutput", "SpatialPlotPanel", function(x, se, ...) {
    colorby <- .resolveColorBy(x, se)
    # Categories are made factors on the whole dataset, so a region keeps
    # the levels, and the colours, of the whole section.
    se <- .forceCategorical(se, colorby)
    full_pal <- .categoryPalette(se, colorby)
    full <- se
    se <- .subsetBySelection(se, x@Selection)
    if (ncol(se) == 0) return(.notAvailablePlot("No cells in this selection"))
    if (identical(colorby, "fov") && "fov" %in% colnames(colData(se)))
        return(.plotFOVOverview(se))
    label <- colorby
    if (!colorby %in% colnames(colData(se)) && colorby %in% rownames(se))
        colData(se)[[colorby]] <-
            as.numeric(SingleCellExperiment::logcounts(se)[colorby, ])
    # SpaceTrooper rebuilds a data.frame from colData, which renames "MT-ATP6"
    # to "MT.ATP6" and breaks the lookup: plot a copy under a safe name.
    if (!identical(colorby, make.names(colorby))) {
        colData(se)[[".colour_by"]] <- colData(se)[[colorby]]
        colorby <- ".colour_by"
    }

    pp <- .plotPalette(x, se, colorby, label, full_pal)
    se <- pp$se
    # Without a "polygons" column there is nothing to draw: say so rather
    # than hang the panel silently.
    if (isTRUE(x@UsePolygons) && !"polygons" %in% colnames(colData(se)))
        return(.notAvailablePlot(paste(
            "No cell polygons loaded for this dataset:",
            "untick 'Draw cell polygons'")))
    note <- .polygonNote(se, x@UsePolygons)
    p <- if (.drawPolygons(se, x@UsePolygons))
        .polygonPlot(se, colorby, pp$palette) + ggplot2::labs(fill = label)
    else .centroidPlot(se, colorby, label, pp$palette, x@PointSize)
    p <- .spatialFrame(p, se, full)
    p <- .compactLegend(p, colData(se)[[colorby]])
    shown <- x@RegionIds[intersect(x@ShowRegions, names(x@RegionIds))]
    .addCaption(.addRegionOutlines(p, se, shown, x@RegionFill), note)
})

# The category colours of a spatial plot: stored label colours (CosMx:
# SingleR_label_colors) when present, else the whole dataset's palette;
# with Highlight, the other categories in grey. Returns the (recoded) se
# and the palette.
.plotPalette <- function(x, se, colorby, label, full_pal) {
    pal_col <- paste0(label, "_colors")
    pal <- full_pal
    if (pal_col %in% colnames(colData(se))) {
        map <- unique(data.frame(l = as.character(colData(se)[[colorby]]),
            c = as.character(colData(se)[[pal_col]])))
        pal <- .applyUserColours(stats::setNames(map$c, map$l), se, label)
    }
    if (length(x@Highlight) && is.factor(colData(se)[[colorby]])) {
        hv <- .applyHighlight(colData(se)[[colorby]], x@Highlight)
        if (!is.null(hv)) {
            colData(se)[[colorby]] <- hv
            pal <- c(pal[intersect(levels(hv), names(pal))],
                stats::setNames("grey85", .HIGHLIGHT_OTHER))
        }
    }
    list(se = se, palette = pal)
}

# Cell centroids with SpaceTrooper. plotCentroids() takes the name of a
# colour column as 'palette', not colours: the category colours are applied
# here instead; spiSEE draws its own scale bar (.spatialFrame).
.centroidPlot <- function(se, colorby, label, pal, size) {
    args <- list(se, colourBy = colorby, size = size)
    # as the CosMx panels always did
    if (.selectionUnit(se) == "fov") args["sampleId"] <- list(NULL)
    p <- do.call(SpaceTrooper::plotCentroids,
        c(args, .noScaleBar(SpaceTrooper::plotCentroids)))
    if (!is.null(pal) && is.factor(colData(se)[[colorby]])) {
        p$scales$scales <- Filter(function(s)
            !"colour" %in% s$aesthetics, p$scales$scales)
        p <- p + ggplot2::scale_colour_manual(values = pal,
            na.value = "grey85", drop = TRUE)
    }
    if (!identical(label, colorby)) p <- p + ggplot2::labs(colour = label,
        fill = label)
    .rasterisePoints(p, ncol(se))
}

# A side legend squeezes the tissue to a thumbnail in a 4-column panel:
# the legend goes under the plot, with small keys, in up to 3 columns.
# Text below 8 pt is dropped by the ragg device that Shiny uses at screen
# resolution.
.compactLegend <- function(p, value) {
    if (!inherits(p, "ggplot")) return(p)
    p <- p + ggplot2::theme(legend.position = "bottom",
                            legend.text = ggplot2::element_text(size = 8),
                            legend.key.size = ggplot2::unit(3, "mm"))
    lv <- unique(as.character(stats::na.omit(value)))
    if (is.numeric(value) || !length(lv))
        return(p + ggplot2::theme(legend.key.width = ggplot2::unit(12, "mm")))
    w <- max(nchar(lv))
    ncol <- if (w <= 18) 3 else if (w <= 40) 2 else 1
    p + ggplot2::theme(legend.title = ggplot2::element_blank()) +
        ggplot2::guides(colour = ggplot2::guide_legend(ncol = ncol,
                            override.aes = list(size = 2, shape = 16)),
                        fill = ggplot2::guide_legend(ncol = ncol))
}

# A server-side selectize reports "" while its choices load: ignore it.
.castColorBy <- function(v) {
    v <- as.character(v)
    if (identical(v, "")) NA_character_ else v
}

#' @rdname SpatialPlotPanel
#' @export
setMethod(".renderOutput", "SpatialPlotPanel",
            function(x, se, output, pObjects, rObjects) {
    .renderCachedSpatialPlot(x, se, output, pObjects, rObjects,
        c("ColorBy", "UsePolygons", "PointSize", "Selection", "Highlight",
            "ShowRegions", "RegionIds", "RegionFill"))
})

#' @rdname SpatialPlotPanel
#' @export
setMethod(".createObservers", "SpatialPlotPanel",
            function(x, se, input, session, pObjects, rObjects) {
    callNextMethod()
    enc <- .getEncodedName(x)
    .fillColorBy(session, enc, se, .resolveColorBy(x, se))
    .slotObserver(enc, "ColorBy", input, pObjects, rObjects,
                    cast = .castColorBy)
    .slotObserver(enc, "UsePolygons", input, pObjects, rObjects,
                    cast = as.logical)
    .slotObserver(enc, "PointSize", input, pObjects, rObjects,
                    cast = as.numeric)
    .slotObserver(enc, "Highlight", input, pObjects, rObjects,
                    cast = as.character, multiple = TRUE)
    .slotObserver(enc, "RegionFill", input, pObjects, rObjects,
                    cast = as.logical)
    # Regions saved on the map (or given at launch): their ids now.
    saved <- .savedRegions(pObjects)
    pObjects$memory[[enc]] <- .syncShownRegions(pObjects$memory[[enc]],
                                                saved, strict = FALSE)
    .updateShowRegions(session, enc, saved, pObjects$memory[[enc]])
    .showRegionsObserver(enc, input, pObjects, rObjects)
    # Another colour column: its own categories to highlight.
    shiny::observeEvent(input[[paste0(enc, "_ColorBy")]], {
        cb <- .castColorBy(input[[paste0(enc, "_ColorBy")]])
        if (is.na(cb)) return()
        ch <- .highlightChoices(se, cb)
        shiny::updateSelectizeInput(session, paste0(enc, "_Highlight"),
            choices = ch,
            selected = intersect(pObjects$memory[[enc]]@Highlight, ch))
    }, ignoreInit = TRUE)
})

#' Spatial plot of cells coloured by annotation, QC metric or gene
#'
#' iSEE panel showing the cells of the region selected on the
#' [SpatialMapPanel()], as centroids or as their segmentation polygons,
#' coloured by a cell annotation, a QC metric or the expression of a gene
#' (`logcounts`). It redraws as soon as the selection or a parameter
#' changes.
#'
#' @param ColorBy A `colData` column or a gene name. Empty string = first
#'   cell-type column, else first QC metric.
#' @param UsePolygons Draw segmentation polygons instead of centroids (needs
#'   a `polygons` column, as created by SpaceTrooper). `NA` (the default)
#'   follows the dataset: on if a `polygons` column exists, off otherwise.
#'   Untick it in the app for faster drawing of very large regions.
#' @param PointSize Centroid size.
#' @param Highlight Categories of `ColorBy` to show in colour; the other
#'   cells are drawn in grey ("Other"). Empty = all categories in colour.
#' @param ShowRegions Names of saved regions (see [SpatialMapPanel()]) to
#'   outline on the plot, one colour per region, with a legend "Region".
#'   The outline is the concave hull of the region's cells, drawn where the
#'   region overlaps the plotted cells. Display only: regions are saved and
#'   deleted on the map.
#' @param RegionFill Fill the outlined regions lightly (alpha 0.15).
#' @param ... Other slots, e.g. `Selection`; `RegionIds`: a named
#'   character vector (region name = comma-separated FOV or cell ids) with
#'   the ids of the shown regions. In the app it is copied from the map's
#'   saved regions; give it to draw regions without a map (as in the code
#'   exported by the app).
#' @return A `SpatialPlotPanel` object.
#' @seealso [plotSpatialCells()] for the same plot outside the app.
#' @examples
#' SpatialPlotPanel(ColorBy = "total")
#' # outline two saved regions (their ids as on the map)
#' SpatialPlotPanel(ShowRegions = c("left", "right"),
#'     RegionIds = c(left = "1,2", right = "3,4"))
#' @export
SpatialPlotPanel <- function(ColorBy = "", UsePolygons = NA, PointSize = 0.5,
                            Highlight = character(0),
                            ShowRegions = character(0), RegionFill = FALSE,
                            ...)
    new("SpatialPlotPanel", ColorBy = ColorBy, UsePolygons = UsePolygons,
        PointSize = PointSize, Highlight = as.character(Highlight),
        ShowRegions = as.character(ShowRegions), RegionFill = RegionFill,
        ...)

# FOVZoomPanel - SpaceTrooper zoom on the selected FOVs (tile platforms).

setMethod("initialize", "FOVZoomPanel", function(.Object, ...) {
    .Object <- callNextMethod(.Object, ...)
    if (length(.Object@ColorBy) == 0) .Object@ColorBy <- ""
    .Object
})

#' @rdname FOVZoomPanel
#' @export
setMethod(".fullName",   "FOVZoomPanel", function(x) "FOV Zoom")
#' @rdname FOVZoomPanel
#' @export
setMethod(".panelColor", "FOVZoomPanel", function(x) "#3A86FF")
#' @rdname FOVZoomPanel
#' @export
setMethod(".defineOutput", "FOVZoomPanel", function(x)
    .withBusy(shiny::plotOutput(.getEncodedName(x), height = "550px")))

#' @rdname FOVZoomPanel
#' @export
setMethod(".defineInterface", "FOVZoomPanel", function(x, se, select_info) {
    enc <- .getEncodedName(x)
    m <- .qcMetrics(se)
    list(iSEE::collapseBox(
        id = paste0(enc, "_DataBoxOpen"), title = "Data parameters",
        open = TRUE,
        shiny::selectInput(paste0(enc, "_ColorBy"), "Colour polygons by:",
                            choices = m,
            selected = if (x@ColorBy %in% m) x@ColorBy else m[1]),
        .selectionHelp(se)))
})

#' @rdname FOVZoomPanel
#' @export
setMethod(".generateOutput", "FOVZoomPanel", function(x, se, ...) {
    if (.selectionUnit(se) != "fov")
        return(.notAvailablePlot("FOV zoom needs FOV-based data (CosMx)"))
    ids <- .splitIDs(x@Selection)
    fovs <- as.integer(ids[grepl("^[0-9]+$", ids)])
    if (length(fovs) == 0)
        return(.notAvailablePlot(
            "Select FOVs on the map, then press Validate."))
    if (!"polygons" %in% colnames(colData(se)))
        return(.notAvailablePlot(
            "FOV zoom draws cell polygons; this dataset has none."))
    cb <- if (nzchar(x@ColorBy)) x@ColorBy else .qcMetrics(se)[1]
    .fovZoomPlot(se, fovs, cb)
})

#' @rdname FOVZoomPanel
#' @export
setMethod(".renderOutput", "FOVZoomPanel",
            function(x, se, output, pObjects, rObjects)
    .renderCachedSpatialPlot(x, se, output, pObjects, rObjects,
                            c("ColorBy", "Selection")))

#' @rdname FOVZoomPanel
#' @export
setMethod(".createObservers", "FOVZoomPanel",
            function(x, se, input, session, pObjects, rObjects) {
    callNextMethod()
    enc <- .getEncodedName(x)
    .slotObserver(enc, "ColorBy", input, pObjects, rObjects,
                    cast = as.character)
})

#' Zoom on selected FOVs (CosMx)
#'
#' iSEE panel drawing the cell polygons of the FOVs selected on the
#' [SpatialMapPanel()], coloured by a QC metric, with
#' `SpaceTrooper::plotZoomFovsMap()`. Needs a `polygons` column.
#'
#' @param ColorBy QC metric used to colour cell polygons. Empty = the
#'   first QC metric.
#' @param ... Other slots, e.g. `Selection`.
#' @return A `FOVZoomPanel` object.
#' @seealso [FOVStatsPanel()], [SpatialQCPanel()].
#' @examples
#' FOVZoomPanel(ColorBy = "QScore")
#' @export
FOVZoomPanel <- function(ColorBy = "", ...) new("FOVZoomPanel",
                                                ColorBy = ColorBy, ...)
