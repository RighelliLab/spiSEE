# RegionComparePanel: lists the regions saved on the overview map and
# compares two of them (or one with the whole section), on Compute.

setMethod("initialize", "RegionComparePanel", function(.Object, ...) {
    .Object <- callNextMethod(.Object, ...)
    if (length(.Object@RegionA) == 0) .Object@RegionA <- .REGION_CURRENT
    if (length(.Object@RegionB) == 0) .Object@RegionB <- .REGION_WHOLE
    if (length(.Object@Statistic) == 0) .Object@Statistic <- "cooccurrence"
    if (length(.Object@FocusType) == 0) .Object@FocusType <- ""
    if (length(.Object@LabelCol) == 0) .Object@LabelCol <- NA_character_
    if (length(.Object@K) == 0) .Object@K <- 10L
    if (length(.Object@TopN) == 0) .Object@TopN <- 200L
    if (length(.Object@IdsA) == 0) .Object@IdsA <- ""
    if (length(.Object@IdsB) == 0) .Object@IdsB <- ""
    if (length(.Object@ComputeTrigger) == 0) .Object@ComputeTrigger <- ""
    .Object
})

setValidity("RegionComparePanel", function(object) {
    n <- object@TopN
    msg <- c(
        if (!object@Statistic %in% .COMPARE_STATS)
            paste("'Statistic' must be one of:",
                    paste(.COMPARE_STATS, collapse = ", ")),
        if (length(n) != 1 || is.na(n) || n < 1)
            "'TopN' must be a single whole number >= 1",
        if (.badK(object@K)) "'K' must be a single whole number >= 2")
    if (length(msg)) msg else TRUE
})

# Regions saved on the (first) overview map of the app.
.savedRegions <- function(pObjects) {
    is_map <- vapply(pObjects$memory, methods::is, logical(1),
                        "SpatialMapPanel")
    if (!any(is_map)) return(character(0))
    pObjects$memory[[which(is_map)[1]]]@SavedRegions
}

.regionChoices <- function(saved, extra = character(0))
    unique(c(.REGION_CURRENT, names(saved), extra, .REGION_WHOLE))

# Ids of a region name: "" (whole section), the current selection, a saved
# region; NA if unknown.
.regionIds <- function(name, saved, selection) {
    if (identical(name, .REGION_WHOLE)) return("")
    if (identical(name, .REGION_CURRENT)) return(selection)
    if (name %in% names(saved)) return(unname(saved[[name]]))
    NA_character_
}

# The ids of RegionA / RegionB are copied into the panel when Compute is
# pressed, so the result (and its cache key) does not change if a region is
# redefined later. Unknown names keep the ids given at construction.
.resolveRegionIds <- function(x, saved) {
    a <- .regionIds(x@RegionA, saved, x@Selection)
    b <- .regionIds(x@RegionB, saved, x@Selection)
    if (!is.na(a)) x@IdsA <- a
    if (!is.na(b)) x@IdsB <- b
    x
}

# "Current selection -> A / B": the selection applied on the map becomes the
# saved region "Selection A" (or B) and the panel's RegionA (or RegionB),
# without typing a name. Returns the new memory, or an error message.
.SNAPSHOT_NAMES <- c(RegionA = "Selection A", RegionB = "Selection B")

.snapshotRegion <- function(memory, enc, slot = c("RegionA", "RegionB")) {
    slot <- match.arg(slot)
    is_map <- vapply(memory, methods::is, logical(1), "SpatialMapPanel")
    if (!any(is_map))
        return(list(error = paste("Add an overview map to the app to",
                                    "select regions.")))
    map <- names(memory)[which(is_map)[1]]
    name <- .SNAPSHOT_NAMES[[slot]]
    res <- .addSavedRegion(memory[[map]]@SavedRegions, name,
                            memory[[enc]]@Selection)
    if (!is.null(res$error)) return(res)
    memory[[map]]@SavedRegions <- res$regions
    methods::slot(memory[[enc]], slot) <- name
    list(memory = memory, map = map, name = name)
}

#' @rdname RegionComparePanel
#' @export
setMethod(".fullName", "RegionComparePanel", function(x) "Region Comparison")
#' @rdname RegionComparePanel
#' @export
setMethod(".panelColor", "RegionComparePanel", function(x) "#3D5A80")

#' @rdname RegionComparePanel
#' @export
setMethod(".defineOutput", "RegionComparePanel", function(x) {
    enc <- .getEncodedName(x)
    .withBusy(htmltools::tagList(
        DT::dataTableOutput(paste0(enc, "_regions")),
        shiny::plotOutput(enc, height = "550px"),
        DT::dataTableOutput(paste0(enc, "_markers"))))
})

.focusChoices <- function(se, lab) {
    types <- if (!is.na(lab) && lab %in% colnames(colData(se)))
        sort(unique(as.character(stats::na.omit(colData(se)[[lab]]))))
    c(`(pairs that differ most)` = "*", stats::setNames(types, types))
}

#' @rdname RegionComparePanel
#' @export
setMethod(".defineInterface", "RegionComparePanel",
            function(x, se, select_info) {
    enc <- .getEncodedName(x)
    labs <- .labelColumns(se)
    lab <- .chosenLabel(x, se, labs)
    regions <- .regionChoices(character(0), c(x@RegionA, x@RegionB))
    list(iSEE::collapseBox(
        id = paste0(enc, "_DataBoxOpen"), title = "Comparison", open = TRUE,
        shiny::helpText("Validate a selection on the overview map, then",
                        "use it as Region or as Compared with; or pick",
                        "regions saved on the map, or the whole section."),
        shiny::selectInput(paste0(enc, "_RegionA"), "Region:",
                            choices = regions, selected = x@RegionA),
        shiny::actionButton(paste0(enc, "_SnapshotA"),
            "Current selection \u2192 Region", class = "btn-sm"),
        shiny::selectInput(paste0(enc, "_RegionB"), "Compared with:",
                            choices = regions, selected = x@RegionB),
        shiny::actionButton(paste0(enc, "_SnapshotB"),
            "Current selection \u2192 Compared with", class = "btn-sm"),
        shiny::selectInput(paste0(enc, "_Statistic"), "Statistic:",
                            choices = .compareStats(se),
                            selected = x@Statistic),
        shiny::selectInput(paste0(enc, "_LabelCol"), "Cell-type column:",
                            choices = labs, selected = lab),
        shiny::selectizeInput(paste0(enc, "_FocusType"),
            "Co-occurrence: neighbours of",
            choices = .focusChoices(se, lab),
            selected = if (nzchar(x@FocusType)) x@FocusType else "*"),
        .kInput(enc, x@K),
        shiny::numericInput(paste0(enc, "_TopN"),
                            "Genes: scan the top N most expressed:",
            value = x@TopN, min = 10, max = 5000, step = 10),
        .computeButton(enc),
        shiny::helpText("Nothing recomputes until you press Compute. The",
            "whole section contains every region: a comparison with it",
            "describes how the region differs, not an independent test.",
            "Marker genes: the region against the rest of the section (or",
            "against the other region, without their shared cells), as",
            "effect sizes.", .MARKER_CAVEAT)))
})

#' @rdname RegionComparePanel
#' @export
setMethod(".generateOutput", "RegionComparePanel", function(x, se, ...) {
    .compareResultOf(x, se)$plot
})

.compareResultOf <- function(x, se) {
    if (!nzchar(x@ComputeTrigger))
        return(.notAvailableResult(
            "Choose two regions and a statistic, then press Compute."))
    if (identical(x@IdsA, x@IdsB))
        return(.notAvailableResult(
            "The two regions are the same: choose two different regions."))
    lab <- if (!is.na(x@LabelCol)) x@LabelCol else .defaultLabelCol(se)
    .compareRegions(.subsetBySelection(se, x@IdsA),
        .subsetBySelection(se, x@IdsB), x@Statistic, lab,
        focus = x@FocusType, k = x@K, top_n = x@TopN,
        nmA = x@RegionA, nmB = x@RegionB)
}

#' @rdname RegionComparePanel
#' @export
setMethod(".refineParameters", "RegionComparePanel", function(x, se) {
    x <- callNextMethod()
    if (is.null(x)) return(x)
    # no cell-type annotation (QC data): a gene-based statistic
    if (!x@Statistic %in% .compareStats(se)) x@Statistic <- "markers"
    .keyComputeTrigger(x)
})

# The statistics offered: the cell-type ones only when the data have a
# cell-type annotation (not only QC flags).
.compareStats <- function(se) {
    if (!is.na(.defaultLabelCol(se))) return(.COMPARE_STATS)
    .COMPARE_STATS[!.COMPARE_STATS %in% c("composition", "cooccurrence")]
}

#' @rdname RegionComparePanel
#' @export
setMethod(".renderOutput", "RegionComparePanel",
            function(x, se, output, pObjects, rObjects) {
    enc <- .getEncodedName(x)
    .renderCachedSpatialPlot(x, se, output, pObjects, rObjects,
                            "ComputeTrigger")
    # The overview table follows the selection and the saved regions (both
    # signalled through the panel's update counter); it is cheap.
    output[[paste0(enc, "_regions")]] <- DT::renderDataTable({
        rObjects[[.updateName(enc)]]
        pn <- pObjects$memory[[enc]]
        if (is.null(pn)) return(NULL)
        sel <- pn@Selection
        regions <- c(if (nzchar(sel))
                        stats::setNames(sel, .REGION_CURRENT),
                    .savedRegions(pObjects),
                    stats::setNames("", .REGION_WHOLE))
        lab <- if (!is.na(pn@LabelCol)) pn@LabelCol else .defaultLabelCol(se)
        tbl <- .safeOutput(.regionSummary(se, regions, lab), enc)
        DT::datatable(tbl, rownames = FALSE, selection = "none",
            options = list(dom = "t", ordering = FALSE,
                            pageLength = nrow(tbl)))
    })
    # Marker genes: the result table under the volcano plot.
    output[[paste0(enc, "_markers")]] <- DT::renderDataTable({
        rObjects[[.updateName(enc)]]
        pn <- pObjects$memory[[enc]]
        if (is.null(pn) || pn@Statistic != "markers" ||
            !nzchar(pn@ComputeTrigger)) return(NULL)
        tb <- .compareResultOf(pn, se)$table
        if (is.null(tb)) return(NULL)
        .markerDisplay(tb, pn@RegionA, pn@RegionB)
    })
})

#' @rdname RegionComparePanel
#' @export
setMethod(".createObservers", "RegionComparePanel",
            function(x, se, input, session, pObjects, rObjects) {
    callNextMethod()
    enc <- .getEncodedName(x)
    saved <- .savedRegions(pObjects)
    .updateRegionInputs(session, enc, saved, pObjects$memory[[enc]])
    # A panel computed at launch: its region names become ids now that the
    # saved regions are known.
    pn <- pObjects$memory[[enc]]
    if (nzchar(pn@ComputeTrigger)) {
        pn <- .resolveRegionIds(pn, saved)
        pn@ComputeTrigger <- .computeKey(pn)
        pObjects$memory[[enc]] <- pn
        .spatialUpdate(enc, rObjects)
    }
    for (f in c("RegionA", "RegionB", "Statistic"))
        .slotObserver(enc, f, input, pObjects, rObjects,
                        cast = as.character, redraw = FALSE)
    .slotObserver(enc, "LabelCol", input, pObjects, rObjects,
                    cast = as.character, redraw = FALSE)
    .slotObserver(enc, "FocusType", input, pObjects, rObjects,
        redraw = FALSE, cast = function(v) {
            v <- as.character(v)
            if (identical(v, "*")) "" else v
        })
    .slotObserver(enc, "K", input, pObjects, rObjects, cast = as.integer,
                    redraw = FALSE)
    .slotObserver(enc, "TopN", input, pObjects, rObjects, cast = as.integer,
                    redraw = FALSE)
    # New cell-type column: new list of cell types to focus on. The input
    # first reports the column the interface was built with: not a change,
    # so the chosen focus type is kept.
    last <- new.env(parent = emptyenv())
    last$lab <- .chosenLabel(x, se, .labelColumns(se))
    shiny::observeEvent(input[[paste0(enc, "_LabelCol")]], {
        lab <- as.character(input[[paste0(enc, "_LabelCol")]])
        if (identical(lab, last$lab)) return()
        last$lab <- lab
        shiny::updateSelectizeInput(session, paste0(enc, "_FocusType"),
            choices = .focusChoices(se, lab), selected = "*")
    }, ignoreInit = TRUE)
    for (slot in c("RegionA", "RegionB")) local({
        sl <- slot
        btn <- paste0(enc, "_Snapshot", substr(sl, 7, 7))
        shiny::observeEvent(input[[btn]], {
            res <- .snapshotRegion(pObjects$memory, enc, sl)
            if (!is.null(res$error)) {
                shiny::showNotification(res$error, type = "warning")
                return()
            }
            pObjects$memory <- res$memory
            .regionsChanged(res$map, session, pObjects, rObjects,
                            selected = res$name)
        }, ignoreInit = TRUE)
    })
    shiny::observeEvent(input[[paste0(enc, "_Compute")]], {
        pn <- .resolveRegionIds(pObjects$memory[[enc]],
                                .savedRegions(pObjects))
        pn@ComputeTrigger <- .computeKey(pn)
        pObjects$memory[[enc]] <- pn
        .spatialUpdate(enc, rObjects)
    }, ignoreInit = TRUE)
})

# Marker table as shown in the app: rounded, columns named by region.
.markerDisplay <- function(tb, nmA, nmB) {
    if (identical(nmB, .REGION_WHOLE)) nmB <- "rest"
    out <- data.frame(Gene = tb$gene, `log2 FC` = round(tb$logFC, 2),
        a = round(tb$mean_A, 2), b = round(tb$mean_B, 2),
        pa = round(tb$percent_A), pb = round(tb$percent_B),
        `Difference in %` = round(tb$diff_percent), check.names = FALSE)
    names(out)[3:6] <- c(paste("Mean", nmA), paste("Mean", nmB),
                            paste("%", nmA), paste("%", nmB))
    DT::datatable(out, rownames = FALSE, selection = "none",
        options = list(pageLength = 10, order = list(list(1, "desc"))))
}

# Region menus of one comparison panel, keeping its choices when still
# available.
.updateRegionInputs <- function(session, enc, saved, pn) {
    choices <- .regionChoices(saved)
    for (f in c("RegionA", "RegionB")) {
        cur <- methods::slot(pn, f)
        shiny::updateSelectInput(session, paste0(enc, "_", f),
            choices = choices,
            selected = if (cur %in% choices) cur else .REGION_WHOLE)
    }
    invisible(NULL)
}

#' Compare two regions of the tissue
#'
#' iSEE panel that lists the regions saved on the [SpatialMapPanel()] (with
#' their number of cells and main cell types) and compares two of them, or
#' one with the whole section, when the user presses *Compute*:
#'
#' * `"composition"`: percentage of each cell type in each region.
#' * `"cooccurrence"`: cell-type co-occurrence (join counts, spdep), as
#'   log2(observed / expected neighbour pairs) in each region. With
#'   `FocusType`, the neighbours of that cell type; without, the pairs whose
#'   ratio differs most between the regions. The number of observed pairs
#'   is shown next to each label.
#' * `"genes"`: Moran's I ranks (Voyager) of the same genes, the `TopN`
#'   most expressed of either region, in both regions.
#' * `"markers"`: genes higher in one region than in the other, as effect
#'   sizes: log2 fold change (difference of mean log-expression) against
#'   the difference in the percentage of cells expressing the gene, for the
#'   genes detected in at least 5% of the cells of either side, with a
#'   table. Against `"Whole section"`, the region is compared with the rest
#'   of the section; against another region, their shared cells are left
#'   out. No p-values: cells of one section are not independent replicates
#'   and any contiguous region differs from the rest, so a test would call
#'   most genes significant; testing needs several sections (pseudobulk).
#'
#' Each region gets its own k-nearest-neighbour graph, so every cell has
#' its k neighbours inside its region. The whole section contains every
#' region, so a comparison with it describes how a region differs; it is
#' not an independent test. Observed / expected ratios of rare cell types
#' are noisy: read them with the counts shown.
#'
#' To save a region, validate a selection on the map, type a name and
#' press *Save region*. Regions can also be given at launch with the
#' `regions` argument of [spiSEE()].
#'
#' @param RegionA,RegionB Region names: a saved region, `"Current
#'   selection"` or `"Whole section"`.
#' @param Statistic `"composition"`, `"cooccurrence"`, `"genes"` or
#'   `"markers"`.
#' @param FocusType Cell type whose neighbours are compared (co-occurrence);
#'   `""` = the pairs that differ most.
#' @param LabelCol Cell-type column (`NA` = auto-detect).
#' @param K Number of spatial neighbours per cell.
#' @param TopN Number of most expressed genes of each region to rank.
#' @param ... Other slots: `Selection`; `IdsA`, `IdsB` (the comma-separated
#'   ids of the two regions, filled when *Compute* is pressed); and
#'   `ComputeTrigger` (see [SpatialStatsPanel()]).
#' @return A `RegionComparePanel` object.
#' @seealso [SpatialMapPanel()], where regions are saved;
#'   [SpatialStatsPanel()] and [SVGPanel()] for one region.
#' @examples
#' RegionComparePanel(RegionA = "Current selection",
#'     RegionB = "Whole section", Statistic = "cooccurrence", K = 10)
#' @export
RegionComparePanel <- function(RegionA = "Current selection",
                                RegionB = "Whole section",
                                Statistic = "cooccurrence", FocusType = "",
                                LabelCol = NA_character_, K = 10L,
                                TopN = 200L, ...)
    new("RegionComparePanel", RegionA = RegionA, RegionB = RegionB,
        Statistic = Statistic, FocusType = FocusType, LabelCol = LabelCol,
        K = as.integer(K), TopN = as.integer(TopN), ...)
