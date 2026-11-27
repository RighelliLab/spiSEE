# RegionExpressionPanel: expression of chosen genes in several regions
# (saved on the overview map, the current selection, the whole section).

setMethod("initialize", "RegionExpressionPanel", function(.Object, ...) {
    .Object <- callNextMethod(.Object, ...)
    if (length(.Object@PlotType) == 0) .Object@PlotType <- "dotplot"
    if (length(.Object@K) == 0) .Object@K <- 10L
    if (length(.Object@TopN) == 0) .Object@TopN <- 200L
    if (length(.Object@ComputeTrigger) == 0) .Object@ComputeTrigger <- ""
    .Object
})

setValidity("RegionExpressionPanel", function(object) {
    msg <- c(
        if (length(object@PlotType) != 1 ||
            !object@PlotType %in% .EXPRESSION_PLOTS)
            paste("'PlotType' must be one of:",
                    paste(.EXPRESSION_PLOTS, collapse = ", ")),
        if (anyNA(object@Regions) || anyDuplicated(object@Regions))
            "'Regions' must be distinct region names",
        if (anyNA(object@Genes)) "'Genes' must not contain NA",
        if (.badK(object@K)) "'K' must be a single whole number >= 2",
        if (length(object@TopN) != 1 || is.na(object@TopN) ||
            object@TopN < 1) "'TopN' must be a single whole number >= 1")
    if (length(msg)) msg else TRUE
})

# Ids of each chosen region (names = region names); unknown names keep the
# ids stored in the panel, or are dropped.
.resolveExpressionIds <- function(x, saved) {
    ids <- vapply(x@Regions, .regionIds, "", saved = saved,
                    selection = x@Selection)
    old <- x@RegionIds
    keep <- is.na(ids) & names(ids) %in% names(old)
    ids[keep] <- old[names(ids)[keep]]
    x@RegionIds <- ids[!is.na(ids)]
    x
}

#' @rdname RegionExpressionPanel
#' @export
setMethod(".fullName", "RegionExpressionPanel",
            function(x) "Region Expression")
#' @rdname RegionExpressionPanel
#' @export
setMethod(".panelColor", "RegionExpressionPanel", function(x) "#5B7F3A")

#' @rdname RegionExpressionPanel
#' @export
setMethod(".defineOutput", "RegionExpressionPanel", function(x) {
    .withBusy(shiny::plotOutput(.getEncodedName(x), height = "550px"))
})

#' @rdname RegionExpressionPanel
#' @export
setMethod(".defineInterface", "RegionExpressionPanel",
            function(x, se, select_info) {
    enc <- .getEncodedName(x)
    regions <- .regionChoices(character(0), x@Regions)
    list(iSEE::collapseBox(
        id = paste0(enc, "_DataBoxOpen"), title = "Parameters", open = TRUE,
        shiny::helpText("Regions saved on the overview map, the current",
                        "selection or the whole section; any number."),
        shiny::selectizeInput(paste0(enc, "_Regions"), "Regions:",
            choices = regions, selected = x@Regions, multiple = TRUE),
        shiny::selectizeInput(paste0(enc, "_Genes"), "Genes:",
            choices = x@Genes, selected = x@Genes, multiple = TRUE),
        shiny::selectInput(paste0(enc, "_PlotType"), "Plot:",
            choices = .EXPRESSION_PLOTS, selected = x@PlotType),
        shiny::helpText("Spatially variable genes: Moran's I ranks in each",
                        "region; the chosen genes are added and labelled",
                        "in bold."),
        .kInput(enc, x@K),
        shiny::numericInput(paste0(enc, "_TopN"),
            "Spatially variable genes: scan the top N most expressed:",
            value = x@TopN, min = 10, max = 5000, step = 10),
        .computeButton(enc),
        shiny::helpText("Nothing recomputes until you press Compute.",
            "Expression is the logcounts assay; a cell expresses a gene",
            "when its log-expression is above 0.")))
})

.expressionResultOf <- function(x, se) {
    if (!nzchar(x@ComputeTrigger))
        return(.notAvailableResult(
            "Choose regions and genes, then press Compute."))
    .expressionResult(se, x@RegionIds, x@Genes, x@PlotType, k = x@K,
                        top_n = x@TopN)
}

#' @rdname RegionExpressionPanel
#' @export
setMethod(".generateOutput", "RegionExpressionPanel", function(x, se, ...) {
    .expressionResultOf(x, se)$plot
})

#' @rdname RegionExpressionPanel
#' @export
setMethod(".refineParameters", "RegionExpressionPanel", function(x, se) {
    x <- callNextMethod()
    if (is.null(x)) return(x)
    .keyComputeTrigger(x)
})

#' @rdname RegionExpressionPanel
#' @export
setMethod(".renderOutput", "RegionExpressionPanel",
            function(x, se, output, pObjects, rObjects) {
    .renderCachedSpatialPlot(x, se, output, pObjects, rObjects,
                            "ComputeTrigger")
})

#' @rdname RegionExpressionPanel
#' @export
setMethod(".createObservers", "RegionExpressionPanel",
            function(x, se, input, session, pObjects, rObjects) {
    callNextMethod()
    enc <- .getEncodedName(x)
    saved <- .savedRegions(pObjects)
    .updateExpressionRegions(session, enc, saved, pObjects$memory[[enc]])
    genes <- .geneChoices(se)
    .serverSelectize(session, enc, "Genes", genes, intersect(x@Genes, genes))
    # Computed at launch: region names become ids now that the saved regions
    # are known.
    pn <- pObjects$memory[[enc]]
    if (nzchar(pn@ComputeTrigger)) {
        pn <- .resolveExpressionIds(pn, saved)
        pn@ComputeTrigger <- .computeKey(pn)
        pObjects$memory[[enc]] <- pn
        .spatialUpdate(enc, rObjects)
    }
    for (f in c("Regions", "Genes"))
        .slotObserver(enc, f, input, pObjects, rObjects,
                        cast = as.character, redraw = FALSE, multiple = TRUE)
    .slotObserver(enc, "PlotType", input, pObjects, rObjects,
                    cast = as.character, redraw = FALSE)
    .slotObserver(enc, "K", input, pObjects, rObjects, cast = as.integer,
                    redraw = FALSE)
    .slotObserver(enc, "TopN", input, pObjects, rObjects, cast = as.integer,
                    redraw = FALSE)
    shiny::observeEvent(input[[paste0(enc, "_Compute")]], {
        pn <- .resolveExpressionIds(pObjects$memory[[enc]],
                                    .savedRegions(pObjects))
        pn@ComputeTrigger <- .computeKey(pn)
        pObjects$memory[[enc]] <- pn
        .spatialUpdate(enc, rObjects)
    }, ignoreInit = TRUE)
})

# Region menu of one expression panel, keeping the chosen regions that still
# exist.
.updateExpressionRegions <- function(session, enc, saved, pn) {
    choices <- .regionChoices(saved)
    shiny::updateSelectizeInput(session, paste0(enc, "_Regions"),
        choices = choices, selected = intersect(pn@Regions, choices))
    invisible(NULL)
}

#' Expression of chosen genes in several regions
#'
#' iSEE panel that shows the expression of chosen genes in any number of
#' regions: regions saved on the [SpatialMapPanel()], the current
#' selection, or the whole section. On *Compute*, it draws one of:
#'
#' * `"dotplot"`: colour, mean log-expression; size, percentage of the
#'   region's cells in which the gene is detected.
#' * `"violin"`: log-expression of the cells of each region.
#' * `"svg"`: Moran's I ranks (Voyager) of the same genes in every region,
#'   each region with its own k-nearest-neighbour graph: the `TopN` most
#'   expressed genes of each region plus the chosen `Genes`; shown are the
#'   best genes of each region and the chosen ones.
#'
#' The export writes the plot (PDF) and its table (CSV): cells, mean
#' log-expression and percentage expressing per region and gene, or the
#' Moran's I rank of each gene in each region.
#'
#' Expression is read from the `logcounts` assay; a cell expresses a gene
#' when its log-expression is above 0. Regions may overlap (the whole
#' section contains every region), so the values describe the regions and
#' are not an independent test.
#'
#' @param Regions Region names: saved regions, `"Current selection"`,
#'   `"Whole section"`.
#' @param Genes Genes to show (row names of the object).
#' @param PlotType `"dotplot"`, `"violin"` or `"svg"`.
#' @param K Number of spatial neighbours per cell (`"svg"`).
#' @param TopN Number of most expressed genes of each region to rank
#'   (`"svg"`).
#' @param ... Other slots: `Selection`; `RegionIds` (the comma-separated ids
#'   of each region, named by region, filled when *Compute* is pressed);
#'   and `ComputeTrigger` (see [SpatialStatsPanel()]).
#' @return A `RegionExpressionPanel` object.
#' @seealso [SpatialMapPanel()], where regions are saved;
#'   [RegionComparePanel()] to compare two regions.
#' @examples
#' RegionExpressionPanel(Regions = c("Current selection", "Whole section"),
#'     Genes = c("Adcy1", "Mbp"), PlotType = "dotplot")
#' @export
RegionExpressionPanel <- function(Regions = c(.REGION_CURRENT,
                                                .REGION_WHOLE),
                                    Genes = character(0),
                                    PlotType = "dotplot", K = 10L,
                                    TopN = 200L, ...)
    new("RegionExpressionPanel", Regions = Regions, Genes = Genes,
        PlotType = PlotType, K = as.integer(K), TopN = as.integer(TopN), ...)
