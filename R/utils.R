# Shared helpers: plot fallbacks, cached rendering, input observers.

# Shiny busy indicators on every panel output (spinner while computing);
# singleton() includes them once per page.
.withBusy <- function(output_tag) {
    htmltools::tagList(
        htmltools::singleton(shiny::useBusyIndicators(spinners = TRUE,
            pulse = TRUE)),
        output_tag)
}

# Turns off SpaceTrooper's scale bar (SpaceTrooper >= 1.3 draws one by
# default; older versions have no such argument): spiSEE draws its own, with
# a single label (.scaleBar).
.noScaleBar <- function(fun, arg = "scaleBar") {
    if (arg %in% names(formals(fun))) stats::setNames(list(FALSE), arg)
    else list()
}

# Placeholder shown instead of a plot: the message centred in the panel, in
# large grey text. The message is also the plot title, for tests and exports.
.notAvailablePlot <- function(msg) {
    wrapped <- paste(strwrap(msg, width = 45), collapse = "\n")
    ggplot2::ggplot() +
        ggplot2::annotate("text", x = 0, y = 0, label = wrapped, size = 5.5,
            colour = "grey45", lineheight = 1.1) +
        ggplot2::xlim(-1, 1) + ggplot2::ylim(-1, 1) +
        ggplot2::labs(title = msg) + ggplot2::theme_void() +
        ggplot2::theme(plot.title = ggplot2::element_blank())
}

.FORCE_CATEGORICAL <- c("fov", "SingleR_label", "low_qcscore", "ex")

# Text and logical columns become factors too: SpaceTrooper puts a
# continuous scale on any column that is not a factor.
.forceCategorical <- function(se, colorby) {
    if (!colorby %in% colnames(colData(se))) return(se)
    v <- colData(se)[[colorby]]
    if (colorby %in% .FORCE_CATEGORICAL || is.character(v) || is.logical(v))
        colData(se)[[colorby]] <- factor(v)
    se
}

.plotFOVOverview <- function(se, point_size = 0) {
    coords <- as.data.frame(SpatialExperiment::spatialCoords(se))
    f <- as.character(colData(se)[["fov"]])
    is_num <- all(grepl("^-?[0-9.]+$", f[!is.na(f)]))
    coords$fov <- if (is_num) as.numeric(f) else as.integer(factor(f))
    xcol <- colnames(coords)[1]
    ycol <- colnames(coords)[2]
    ggplot2::ggplot(coords, ggplot2::aes(x = .data[[xcol]], y = .data[[ycol]],
    color = fov)) +
        ggplot2::geom_point(size = point_size, alpha = 0.6) +
        ggplot2::scale_color_gradientn(colors = pals::jet(), name = "FOV") +
        ggplot2::coord_fixed() + ggplot2::theme_void() +
        ggplot2::ggtitle("FOV overview")
}

# Distinct colours: glasbey, then polychrome (~66 in all); a hue ramp only
# beyond that, where neighbouring colours can no longer be told apart.
.discretePalette <- function(n) {
    cols <- unique(toupper(c(pals::glasbey(32), pals::polychrome(36))))
    if (n <= length(cols)) unname(cols[seq_len(n)])
    else grDevices::hcl.colors(n, "Dynamic")
}

# pheatmap / gtable results must be drawn explicitly inside renderPlot.
.drawPlot <- function(p) {
    if (inherits(p, "pheatmap") || inherits(p, "gtable")) {
        grid::grid.newpage()
        grid::grid.draw(if (inherits(p, "pheatmap")) p$gtable else p)
        invisible(NULL)
    } else p
}

# Update requests for spiSEE panels. iSEE's .requestUpdate() would
# make iSEE compute the panel's output a second time, so each panel has its
# own counter in rObjects instead, read only by its .panelKey().
.updateName <- function(enc) paste0(enc, "_spiSEEUpdate")

.spatialUpdate <- function(enc, rObjects) {
    nm <- .updateName(enc)
    n <- shiny::isolate(rObjects[[nm]])
    rObjects[[nm]] <- if (is.null(n)) 1L else n + 1L
    invisible(NULL)
}

# Reactive render key of one panel: changes only when the panel is asked to
# update and the slots in key_fun() differ (reactiveVal() ignores identical
# values), so an output re-runs only for its own changes. The panel as it
# was when the key last changed is kept (.keyPanel): outputs are drawn from
# it, so a re-render for another reason (a resize) shows what the key says,
# not parameters changed since without Compute. The observer stops when the
# panel is removed (Organize panels), and replaces the one of an earlier
# render of the same panel.
.panelKey <- function(enc, pObjects, rObjects, key_fun) {
    snap <- new.env(parent = emptyenv())
    snap$panel <- pObjects$memory[[enc]]
    rv <- shiny::reactiveVal(key_fun(snap$panel))
    obs <- .keyObservers(pObjects)
    if (!is.null(obs[[enc]])) obs[[enc]]$destroy()
    obs[[enc]] <- shiny::observe({
        rObjects[[.updateName(enc)]]
        rObjects$modified
        pn <- pObjects$memory[[enc]]
        if (is.null(pn)) {
            obs[[enc]]$destroy()
            return()
        }
        k <- key_fun(pn)
        if (!identical(k, shiny::isolate(rv()))) {
            snap$panel <- pn
            rv(k)
        }
    })
    attr(rv, "snapshot") <- snap
    rv
}

.keyPanel <- function(key) attr(key, "snapshot")$panel

.keyObservers <- function(pObjects) {
    if (is.null(pObjects$spiSEE_key_observers))
        pObjects$spiSEE_key_observers <- new.env(parent = emptyenv())
    pObjects$spiSEE_key_observers
}

# Runs a panel's output code; an R error is shown in the panel as its
# message and logged to the console. Errors are not cached.
.safeOutput <- function(expr, panel) {
    tryCatch(expr, error = function(e) {
        if (inherits(e, "shiny.silent.error")) stop(e)
        message("[spiSEE] ", panel, ": ", conditionMessage(e))
        shiny::validate(shiny::need(FALSE,
                                    paste("Error:", conditionMessage(e))))
    })
}

# Cached plot rendering shared by every plot panel; re-renders only when one
# of key_slots changes (see .panelKey).
.renderCachedSpatialPlot <- function(x, se, output, pObjects, rObjects,
                                    key_slots) {
    plot_name <- .getEncodedName(x)
    key <- .panelKey(plot_name, pObjects, rObjects,
        function(pn) lapply(key_slots, function(s) methods::slot(pn, s)))
    fp <- .fingerprintOf(se)
    ver <- as.character(utils::packageVersion("spiSEE"))
    output[[plot_name]] <- shiny::renderCachedPlot(
        {
            key()
            .safeOutput(.drawPlot(.generateOutput(.keyPanel(key), se)),
                        plot_name)
        },
        cacheKeyExpr = list(fp, ver, plot_name, key()),
        cache = .plotCache())
}

# One observer per simple input <-> slot pair.
#   cast:     coerce the input value to the slot type
#   redraw:   request a re-render (FALSE for parameters that only apply on
#             Compute)
#   multiple: NULL input means "nothing selected" (multi-select) instead
#             of "ignore". A server-side selectize sends one empty value
#             while its choices load; that one is skipped, otherwise it
#             would wipe the initial selection before a launch-time Compute.
.slotObserver <- function(enc, field, input, pObjects, rObjects,
                            cast = identity, redraw = TRUE, multiple = FALSE) {
    id <- paste0(enc, "_", field)
    state <- new.env(parent = emptyenv())
    state$loading <- multiple
    shiny::observeEvent(input[[id]],
        {
            v <- input[[id]]
            if (is.null(v)) {
                if (!multiple || state$loading) return()
                v <- character(0)
            }
            state$loading <- FALSE
            v <- cast(v)
            if (!multiple && (length(v) != 1 || is.na(v))) return()
            if (!identical(v, methods::slot(pObjects$memory[[enc]], field))) {
                methods::slot(pObjects$memory[[enc]], field) <- v
                if (redraw) .spatialUpdate(enc, rObjects)
            }
        },
        ignoreInit = TRUE,
        ignoreNULL = !multiple)
}

# Compute button: sets the trigger slot to the key of the analysis asked for
# (.computeKey), which is part of the cache key.
.computeObserver <- function(enc, input, pObjects, rObjects) {
    shiny::observeEvent(input[[paste0(enc, "_Compute")]],
        {
            pObjects$memory[[enc]]@ComputeTrigger <-
                .computeKey(pObjects$memory[[enc]])
            .spatialUpdate(enc, rObjects)
        },
        ignoreInit = TRUE)
}

.computeButton <- function(enc, label = "Compute") {
    shiny::actionButton(paste0(enc, "_Compute"), label,
                        class = "btn btn-primary btn-sm", width = "100%")
}

.selectionHelp <- function(se) {
    what <- if (.selectionUnit(se) == "fov") "FOVs" else "cells"
    shiny::helpText(sprintf(paste("Region: %s selected on the overview map",
        "(press Validate there). Empty = whole dataset."), what))
}

# Gene menus can hold >18,000 entries (Visium HD): fill them server-side.
.serverSelectize <- function(session, enc, field, choices, selected) {
    shiny::updateSelectizeInput(session, paste0(enc, "_", field),
        choices = choices, selected = selected, server = TRUE)
}

# log1p(counts) as logcounts, if missing (or always, with `replace`).
.addLogcounts <- function(spe, replace = FALSE) {
    if (replace ||
        !"logcounts" %in% SummarizedExperiment::assayNames(spe))
        SingleCellExperiment::logcounts(spe) <-
            log1p(SingleCellExperiment::counts(spe))
    spe
}

# Cell polygons are drawn by default whenever the dataset has them.
.autoPolygons <- function(se) {
    "polygons" %in% colnames(colData(se))
}

# Polygons are drawn only up to this many cells in the plotted selection
# (option "spiSEE.polygon_max", default 10,000): above it a redraw takes
# minutes. Centroids are drawn instead, with a caption saying so.
.polygonMax <- function() {
    as.integer(getOption("spiSEE.polygon_max", 10000L))
}

# TRUE when polygons were asked for, exist, and the selection is small.
.drawPolygons <- function(se, wanted = TRUE) {
    isTRUE(wanted) && "polygons" %in% colnames(colData(se)) &&
        ncol(se) <= .polygonMax()
}

# Polygons asked for but switched off by the cap: the caption to show.
.polygonNote <- function(se, wanted = TRUE) {
    if (!isTRUE(wanted) || !"polygons" %in% colnames(colData(se)) ||
        ncol(se) <= .polygonMax()) return(NULL)
    sprintf("Polygons off above %s cells; select a smaller region.",
            format(.polygonMax(), big.mark = ","))
}

# Large point layers are drawn as one raster image (ggrastr, if installed):
# exported PDFs stay small and quick to open.
.RASTER_MIN <- 20000L
.rasterisePoints <- function(p, n) {
    if (n < .RASTER_MIN || !inherits(p, "ggplot") ||
        !requireNamespace("ggrastr", quietly = TRUE) ||
        !requireNamespace("ragg", quietly = TRUE)) return(p)
    # ragg, as Shiny: ggrastr's default device (Cairo) needs X11 on macOS.
    tryCatch(ggrastr::rasterise(p, layers = "Point", dpi = 150,
                                dev = "ragg_png"),
                error = function(e) p)
}

# Adds a caption to a ggplot, after any caption already there.
.addCaption <- function(p, note) {
    if (is.null(note) || !inherits(p, "ggplot")) return(p)
    old <- p$labels$caption
    p + ggplot2::labs(caption = if (is.null(old)) note else
        paste(old, note, sep = "\n"))
}

# The panel's label column if valid, else the default one.
.chosenLabel <- function(x, se, labs) {
    if (!is.na(x@LabelCol) && x@LabelCol %in% labs) x@LabelCol
    else .defaultLabelCol(se)
}

# Axis labels wrapped at 20 characters, for plots in narrow panels.
.wrapLabels <- function(x) {
    vapply(as.character(x), function(v) paste(strwrap(v, width = 20),
        collapse = "\n"), character(1), USE.NAMES = FALSE)
}

# Heatmap label size from the number of rows or columns: 10 pt up to 12,
# then smaller, never below 6 pt.
.heatmapFont <- function(n) {
    max(6, min(10, 120 / max(n, 1)))
}

# Units of the spatial coordinates: `f` converts them to micrometres. CosMx
# stores pixels next to *_global_um columns, from which f is measured;
# Xenium coordinates are micrometres; other data stay in their own unit.
.spatialUnits <- function(se) {
    cd <- colData(se)
    xy <- SpatialExperiment::spatialCoords(se)
    um <- c("CenterX_global_um", "CenterY_global_um")
    if (all(um %in% colnames(cd)) && nrow(xy) > 1) {
        f <- diff(range(cd[[um[1]]], na.rm = TRUE)) /
            diff(range(xy[, 1], na.rm = TRUE))
        if (is.finite(f) && f > 0) return(list(f = f, unit = "\u00b5m"))
    }
    if (identical(getPlatform(se), "xenium"))
        return(list(f = 1, unit = "\u00b5m"))
    list(f = 1, unit = "px")
}

# Axes that start at 0 at the section's lower-left corner (`origin`, the
# minimum coordinates of the whole dataset, so a region keeps its
# coordinates), in micrometres when known, with about 4 breaks.
.spatialAxes <- function(p, origin, units) {
    if (!inherits(p, "ggplot")) return(p)
    axis <- function(o) list(
        breaks = function(lim) pretty((lim - o) * units$f, n = 4) /
            units$f + o,
        labels = function(b) {
            out <- format(round((b - o) * units$f, 6), scientific = FALSE,
                            trim = TRUE)
            out[is.na(b)] <- NA_character_
            out
        })
    p$scales$scales <- Filter(function(s)
        !any(c("x", "y") %in% s$aesthetics), p$scales$scales)
    ax <- axis(origin[1])
    ay <- axis(origin[2])
    p + ggplot2::scale_x_continuous(name = sprintf("x (%s)", units$unit),
                                    breaks = ax$breaks, labels = ax$labels) +
        ggplot2::scale_y_continuous(name = sprintf("y (%s)", units$unit),
                                    breaks = ay$breaks, labels = ay$labels)
}

# One scale bar at the lower right, about a fifth of the width, with one
# label ("100 µm"). Only when the unit is known.
.scaleBar <- function(p, xy, units) {
    if (!inherits(p, "ggplot") || units$unit == "px" || nrow(xy) < 2)
        return(p)
    xr <- range(xy[, 1], na.rm = TRUE)
    yr <- range(xy[, 2], na.rm = TRUE)
    target <- diff(xr) * units$f / 5
    len <- utils::tail(Filter(function(v) v <= target,
        c(1, 2, 5) * rep(10^(0:5), each = 3)), 1)
    if (!length(len)) return(p)
    x1 <- xr[2] - diff(xr) * 0.03
    x0 <- x1 - len / units$f
    y0 <- yr[1] + diff(yr) * 0.03
    lab <- if (len >= 1000) paste(len / 1000, "mm")
        else paste(len, units$unit)
    p + ggplot2::annotate("segment", x = x0, xend = x1, y = y0, yend = y0,
                            linewidth = 1.2, colour = "black") +
        ggplot2::annotate("label", x = (x0 + x1) / 2, y = y0,
                            label = lab, vjust = -0.4, size = 3.5,
                            fill = "white", label.size = 0,
                            label.padding = ggplot2::unit(1, "pt"))
}

# Axes and scale bar of a spatial plot of `se`; `full` is the whole dataset.
.spatialFrame <- function(p, se, full) {
    units <- .spatialUnits(full)
    origin <- apply(SpatialExperiment::spatialCoords(full), 2, min,
                    na.rm = TRUE)
    p <- .spatialAxes(p, origin, units)
    .scaleBar(p, SpatialExperiment::spatialCoords(se), units)
}

# The cells of the chosen FOVs as polygons, coloured by `colorby`, with
# axes in micrometres from the section's corner and a scale bar.
.fovZoomPlot <- function(se, fovs, colorby) {
    full <- se
    sub <- se[, as.character(colData(se)[["fov"]]) %in% as.character(fovs)]
    if (!ncol(sub)) return(.notAvailablePlot("No cells in these FOVs"))
    sub <- .forceCategorical(sub, colorby)
    if (!colorby %in% colnames(colData(sub)) && colorby %in% rownames(sub))
        colData(sub)[[colorby]] <-
            as.numeric(SingleCellExperiment::logcounts(sub)[colorby, ])
    pal <- if (is.factor(colData(sub)[[colorby]]))
        .categoryPalette(.forceCategorical(full, colorby), colorby)
    p <- .polygonPlot(sub, colorby, pal) +
        ggplot2::labs(title = sprintf("FOV%s %s", if (length(fovs) > 1) "s"
            else "", paste(utils::head(sort(fovs), 12), collapse = ", ")))
    .compactLegend(.spatialFrame(p, sub, full), colData(sub)[[colorby]])
}

# The categories of a colData column, most frequent first (character(0) for
# an unknown or empty column).
.levelsOf <- function(se, col) {
    if (is.null(col) || is.na(col) || !nzchar(col) ||
        !col %in% colnames(colData(se))) return(character(0))
    v <- stats::na.omit(as.character(colData(se)[[col]]))
    names(sort(table(v), decreasing = TRUE))
}

# A warning for results on few cells (fewer than `min_cells` cells, or a
# plotted cell type with fewer than `min_type`): NULL when the sample is
# large enough. Shown as a caption; nothing is blocked.
.smallSampleNote <- function(n, counts = NULL, min_cells = 200L,
                                min_type = 10L) {
    few <- names(counts)[counts > 0 & counts < min_type]
    msg <- c(if (n < min_cells) sprintf(
                "Small sample: %d cells (fewer than %d).", n, min_cells),
            if (length(few)) sprintf("Fewer than %d cells: %s.", min_type,
                paste(utils::head(few, 4), collapse = ", ")))
    if (!length(msg)) return(NULL)
    paste(paste(msg, collapse = " "), "Read with care.")
}
