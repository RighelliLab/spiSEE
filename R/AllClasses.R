# Panel classes. Panels that follow the map selection extend
# SpatialPanelBase: a `Selection` slot of comma-separated FOV or cell ids.

#' Base class for spiSEE panels
#'
#' Virtual class extending [iSEE::Panel-class]. It adds a `Selection` slot
#' that the [SpatialMapPanel()] fills when the user presses *Validate*.
#'
#' @section Slots:
#' \describe{
#'   \item{`Selection`}{Comma-separated region identifiers (FOV ids or cell
#'     ids, depending on the platform). Empty string = whole dataset.}
#' }
#' @seealso [SpatialMapPanel()], which sets the selection.
#' @examples
#' # every spiSEE panel except the map follows the map selection
#' is(SpatialPlotPanel(Selection = "1,2"), "SpatialPanelBase")
#' SpatialPlotPanel(Selection = "1,2")[["Selection"]]
#' @name SpatialPanelBase-class
#' @aliases SpatialPanelBase-class
#' @export
setClass("SpatialPanelBase", contains = c("Panel", "VIRTUAL"),
    slots = c(Selection = "character"))

setMethod("initialize", "SpatialPanelBase", function(.Object, ...) {
    .Object <- callNextMethod(.Object, ...)
    if (length(.Object@Selection) == 0) .Object@Selection <- ""
    .Object
})

#' @param x A panel instance (the class this page documents).
#' @param se The `SpatialExperiment` being explored.
#' @param select_info A list of selection information, passed by iSEE.
#' @param output,pObjects,rObjects The app's Shiny output list and the
#'   persistent/reactive state environments iSEE passes to every panel
#'   method.
#' @param input,session The current Shiny `input` and `session` objects.
#' @param all_memory,all_contents iSEE's full panel-state list and the
#'   current selection contents of every panel, passed to
#'   `.generateOutput()` for export/snapshot but unused by this package's
#'   own panels (selection is handled client-side, see `SpatialMapPanel`).
#' @rdname SpatialMapPanel
#' @export
setClass("SpatialMapPanel", contains = "Panel",
    # CommittedIDs mirrors what was last sent to the panels (i.e. the browser's
    # `committed` set) -- without it, Validate only ever knew about this round's
    # PendingIDs/PendingRemoveIDs and silently dropped everything committed in
    # earlier rounds (see panel_map.R's Validate observer).
    # SavedRegions: named regions (name = region name, value = comma-separated
    # ids), saved from the applied selection and compared in
    # RegionComparePanel.
    slots = c(PendingIDs = "character", PendingRemoveIDs = "character",
        CommittedIDs = "character", SavedRegions = "character"))

#' @inheritParams SpatialMapPanel
#' @rdname SpatialPlotPanel
#' @export
setClass("SpatialPlotPanel", contains = "SpatialPanelBase",
    # ShowRegions: saved regions outlined on the plot; RegionIds: their ids
    # (name = region), copied from the map so the panel draws them alone.
    slots = c(ColorBy = "character", UsePolygons = "logical",
                PointSize = "numeric", Highlight = "character",
                ShowRegions = "character", RegionFill = "logical",
                RegionIds = "character"))

#' @inheritParams SpatialMapPanel
#' @rdname FOVZoomPanel
#' @export
setClass("FOVZoomPanel", contains = "SpatialPanelBase",
    slots = c(ColorBy = "character"))

#' @inheritParams SpatialMapPanel
#' @rdname SpatialQCPanel
#' @export
setClass("SpatialQCPanel", contains = "SpatialPanelBase",
    slots = c(Metric = "character", UseFences = "logical"))

#' @inheritParams SpatialMapPanel
#' @rdname FOVStatsPanel
#' @export
setClass("FOVStatsPanel", contains = "SpatialPanelBase")

#' @inheritParams SpatialMapPanel
#' @rdname SpatialStatsPanel
#' @export
setClass("SpatialStatsPanel", contains = "SpatialPanelBase",
    slots = c(PlotType = "character", Genes = "character",
                LabelCol = "character",
        K = "integer", Alpha = "numeric", LTypes = "character",
        LEnvelope = "logical", ComputeTrigger = "character"))

#' @inheritParams SpatialMapPanel
#' @rdname SVGPanel
#' @export
setClass("SVGPanel", contains = "SpatialPanelBase",
    slots = c(TopN = "integer", K = "integer", LinkedPanel = "character",
        ComputeTrigger = "character"))

#' @inheritParams SpatialMapPanel
#' @rdname SpatialNichePanel
#' @export
setClass("SpatialNichePanel", contains = "SpatialPanelBase",
    slots = c(PlotType = "character", LabelCol = "character",
        K = "integer", NNiches = "integer", Lambda = "numeric",
        ComputeTrigger = "character", UsePolygons = "logical"))

#' @inheritParams SpatialMapPanel
#' @rdname RegionComparePanel
#' @export
setClass("RegionComparePanel", contains = "SpatialPanelBase",
    slots = c(RegionA = "character", RegionB = "character",
        Statistic = "character", FocusType = "character",
        LabelCol = "character", K = "integer", TopN = "integer",
        IdsA = "character", IdsB = "character",
        ComputeTrigger = "character"))

#' @inheritParams SpatialMapPanel
#' @rdname RegionExpressionPanel
#' @export
setClass("RegionExpressionPanel", contains = "SpatialPanelBase",
    slots = c(Regions = "character", Genes = "character",
        PlotType = "character", K = "integer", TopN = "integer",
        RegionIds = "character", ComputeTrigger = "character"))
