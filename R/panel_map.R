# SpatialMapPanel: overview map where the user builds a selection, of FOV
# tiles (CosMx) or cells (Xenium, Visium HD), drawn over a background image
# cached on disk. Clicks and box selections are handled in the browser
# (htmlwidgets::onRender); only Validate and Clear reach R, and they set the
# `Selection` slot of every selectable panel.

setMethod("initialize", "SpatialMapPanel", function(.Object, ...) {
    .Object <- callNextMethod(.Object, ...)
    if (length(.Object@PendingIDs)       == 0) .Object@PendingIDs       <- ""
    if (length(.Object@PendingRemoveIDs) == 0) .Object@PendingRemoveIDs <- ""
    if (length(.Object@CommittedIDs)     == 0) .Object@CommittedIDs     <- ""
    .Object
})

setValidity("SpatialMapPanel", function(object) {
    r <- object@SavedRegions
    msg <- c(
        if (length(r) && (is.null(names(r)) || any(!nzchar(names(r))) ||
                            anyDuplicated(names(r))))
            "'SavedRegions' must have unique, non-empty names",
        if (any(names(r) %in% c(.REGION_CURRENT, .REGION_WHOLE)))
            sprintf("'%s' and '%s' are reserved region names",
                    .REGION_CURRENT, .REGION_WHOLE))
    if (length(msg)) msg else TRUE
})

#' @rdname SpatialMapPanel
#' @export
setMethod(".fullName",   "SpatialMapPanel", function(x) "Spatial Overview Map")
#' @rdname SpatialMapPanel
#' @export
setMethod(".panelColor", "SpatialMapPanel", function(x) "#118AB2")
#' @rdname SpatialMapPanel
#' @export
setMethod(".defineOutput", "SpatialMapPanel", function(x)
    .withBusy(plotly::plotlyOutput(.getEncodedName(x), height = "600px")))

#' @rdname SpatialMapPanel
#' @export
setMethod(".defineInterface", "SpatialMapPanel", function(x, se, select_info) {
    enc  <- .getEncodedName(x)
    what <- if (.selectionUnit(se) == "fov") "FOVs" else "cells"
    list(iSEE::collapseBox(
        id = paste0(enc, "_DataBoxOpen"), title = "Selection", open = TRUE,
        shiny::tags$p(
            shiny::tags$b(sprintf("Click %s", what)),
            paste(" or draw a box or a lasso (tools at the top right of",
                "the map) to build a selection. "),
            .colourWord("Blue", "#3A86FF"), " = pending, ",
            .colourWord("orange", "#FF6B35"), " = applied, ",
            .colourWord("red", "#E63946"), " = pending removal. ",
            shiny::tags$b("Validate"),
            " applies the pending set to all panels (it replaces the ",
            "previous selection); ",
            shiny::tags$b("Clear"), " goes back to the whole dataset.",
            style = "font-size:12px; color:#555; margin-bottom:8px;"),
        shiny::fluidRow(
            .mapButton(enc, "_Validate", "Validate", "btn-primary"),
            .mapButton(enc, "_ClearPending", "Clear"),
            .mapButton(enc, "_SelectAll", paste("All", what))),
        shiny::tags$hr(),
        shiny::tags$p(shiny::tags$b("Saved regions"),
            " Name the applied selection to compare it later (Region ",
            "Comparison panel); Show applies a saved region again.",
            style = "font-size:12px; color:#555; margin-bottom:6px;"),
        shiny::fluidRow(
            shiny::column(8, shiny::textInput(paste0(enc, "_RegionName"),
                NULL, placeholder = "Name, e.g. dentate gyrus")),
            .mapButton(enc, "_SaveRegion", "Save region")),
        shiny::fluidRow(
            shiny::column(6, shiny::selectInput(paste0(enc, "_RegionChoice"),
                NULL, choices = names(x@SavedRegions))),
            shiny::column(3, shiny::actionButton(paste0(enc, "_ShowRegion"),
                "Show", class = "btn btn-default btn-sm", width = "100%")),
            shiny::column(3, shiny::actionButton(paste0(enc, "_DeleteRegion"),
                "Delete", class = "btn btn-default btn-sm", width = "100%"))),
        # Saved regions as a CSV file (region, ids), to keep them after a
        # restart: spiSEE(regions = "file.csv") loads one at launch.
        shiny::fluidRow(
            shiny::column(4, shiny::downloadButton(
                paste0(enc, "_ExportRegions"), "Export",
                class = "btn btn-default btn-sm", style = "width:100%")),
            shiny::column(8, shiny::fileInput(paste0(enc, "_ImportRegions"),
                NULL, accept = ".csv", buttonLabel = "Import...",
                placeholder = "regions CSV")))
    ))
})

.colourWord <- function(word, colour) {
    shiny::tags$span(
        word, style = sprintf("color:%s; font-weight:bold;", colour))
}

.mapButton <- function(enc, suffix, label, kind = "btn-default") {
    shiny::column(4, shiny::actionButton(
        paste0(enc, suffix), label,
        class = paste("btn", kind, "btn-sm"), width = "100%"))
}

# Background images (built once, cached on disk)

# The background depends on the cells, their coordinates and (tiles) the
# FOVs: the dataset fingerprint covers them all.
.mapCacheKey <- function(se, unit) {
    digest::digest(list(unit, .fingerprintOf(se), .mapPointMax(), "hit"),
                    algo = "xxhash64")
}

.cachedMapBase <- function(se) {
    unit <- .selectionUnit(se)
    key <- sprintf("map_%s_%s", unit, .mapCacheKey(se, unit))
    store <- .mapStore()
    if (is.environment(store)) {
        if (is.null(store[[key]])) store[[key]] <- .buildMapBase(se, unit)
        return(store[[key]])
    }
    dir.create(store, recursive = TRUE, showWarnings = FALSE)
    f <- file.path(store, paste0(key, ".rds"))
    if (file.exists(f)) return(readRDS(f))
    base <- .buildMapBase(se, unit)
    saveRDS(base, f)
    base
}

.buildMapBase <- function(se, unit) {
    base <- if (unit == "cell") .buildPointMapBase(se)
    else .buildTileMapBase(se)
    base$unit <- unit
    base
}

# FOV rectangles: from the FOV layout read by SpaceTrooper::readCosmxSPE()
# (metadata fov_positions and fov_dim) when present, else from the extent
# of the cells of each FOV. Only FOVs with cells are kept.
.fovRects <- function(se) {
    ids <- .allRegionIDs(se)
    md <- S4Vectors::metadata(se)
    pos <- md$fov_positions
    dim <- md$fov_dim
    if (!is.null(pos) && !is.null(dim) &&
        all(c("fov", "x_global_px", "y_global_px") %in% colnames(pos))) {
        pos <- as.data.frame(pos)
        pos <- pos[match(ids, as.character(pos$fov)), , drop = FALSE]
        if (!anyNA(pos$fov))
            return(data.frame(id = ids, xmin = pos$x_global_px,
                xmax = pos$x_global_px + dim[["xdim"]],
                ymin = pos$y_global_px,
                ymax = pos$y_global_px + dim[["ydim"]]))
    }
    xy <- SpatialExperiment::spatialCoords(se)
    fov <- as.character(colData(se)[[.platformInfo(se)$region_col]])
    rng <- function(v) vapply(ids, function(f) range(v[fov == f]),
                                numeric(2))
    rx <- rng(xy[, 1])
    ry <- rng(xy[, 2])
    data.frame(id = ids, xmin = rx[1, ], xmax = rx[2, ], ymin = ry[1, ],
                ymax = ry[2, ])
}

# Tiles: the cells as small points, the FOV outlines and numbers. Only
# plain data frames and PNG bytes are cached -- never a ggplot object,
# whose environments would drag the whole dataset into the cache file.
.buildTileMapBase <- function(se) {
    xy <- SpatialExperiment::spatialCoords(se)
    rects <- .fovRects(se)
    pad <- function(v) range(v) + c(-1, 1) * diff(range(v)) * 0.02
    xr <- pad(c(xy[, 1], rects$xmin, rects$xmax))
    yr <- pad(c(xy[, 2], rects$ymin, rects$ymax))
    px <- (rects$xmin + rects$xmax) / 2
    py <- (rects$ymin + rects$ymax) / 2
    bg <- ggplot2::ggplot() +
        ggplot2::geom_point(data = data.frame(x = xy[, 1], y = xy[, 2]),
            mapping = ggplot2::aes(x = x, y = y), colour = "firebrick",
            size = 0.05, alpha = 0.8) +
        ggplot2::geom_rect(data = rects, mapping = ggplot2::aes(
            xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            colour = "black", fill = NA, linewidth = 0.2) +
        ggplot2::annotate("text", x = px, y = py, label = rects$id,
                            size = 3.5, fontface = "bold", alpha = 0.8) +
        ggplot2::coord_fixed(xlim = xr, ylim = yr, expand = FALSE) +
        ggplot2::theme_void()
    list(png_raw = .savePNG(bg, xr, yr), xr = xr, yr = yr,
        rects = rects[, c("xmin", "xmax", "ymin", "ymax")], ids = rects$id,
        px = px, py = py)
}

.savePNG <- function(p, xr, yr) {
    # image aspect must match the data's,
    asp <- diff(yr) / diff(xr)
    # or overlaid shapes drift (letterboxing)
    tmp <- tempfile(fileext = ".png")
    ggplot2::ggsave(tmp, p, width = 7, height = 7 * asp, dpi = 150,
                    bg = "white")
    on.exit(unlink(tmp))
    readBin(tmp, "raw", file.info(tmp)$size)
}

.buildPointMapBase <- function(se) {
    xy <- SpatialExperiment::spatialCoords(se)
    xr <- range(xy[, 1])
    yr <- range(xy[, 2])
    xr <- xr + c(-1, 1) * diff(xr) * 0.05
    yr <- yr + c(-1, 1) * diff(yr) * 0.05
    df <- data.frame(x = xy[, 1], y = xy[, 2])
    size <- if (nrow(df) > 1e5) 0.3 else if (nrow(df) > 2e4) 0.6 else 1.2
    bg <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = y)) +
        ggplot2::geom_point(size = size, alpha = 0.7, colour = "grey35") +
        ggplot2::coord_fixed(xlim = xr, ylim = yr,
                            expand = FALSE) + ggplot2::theme_void()
    list(png_raw = .savePNG(bg, xr, yr), xr = xr, yr = yr,
        ids = colnames(se), px = unname(xy[, 1]), py = unname(xy[, 2]),
        hit = .gridSubset(xy, .mapPointMax()))
}

# Above this many cells (option "spiSEE.map_points", default 50,000) the
# map's invisible hover/click layer holds a grid-binned subset of cells:
# plotly slows to a halt with hundreds of thousands of markers. The image
# still shows all cells, and a box selection is resolved on all cells from
# its coordinates.
.mapPointMax <- function() {
    as.integer(getOption("spiSEE.map_points", 50000L))
}

# Indices of at most about n_max cells spread evenly over the tissue: one
# cell per square of a grid sized so that the occupied squares number about
# n_max. All indices when there are few cells.
.gridSubset <- function(xy, n_max) {
    n <- nrow(xy)
    if (n <= n_max) return(seq_len(n))
    area <- diff(range(xy[, 1])) * diff(range(xy[, 2]))
    side <- sqrt(max(area, 1e-9) / n_max)
    repeat {
        cell <- paste(floor(xy[, 1] / side), floor(xy[, 2] / side))
        keep <- which(!duplicated(cell))
        if (length(keep) <= n_max) return(keep)
        side <- side * 1.1
    }
}

# Widget

# Client-side selection logic shared by both modes. Only `redraw()` differs:
# tiles restyle rectangle outlines, cells restyle a highlight trace.
.MAP_JS <- "
function(el, x, data) {
    var enc = data.enc, ids = data.ids, unit = data.unit;
    var pending = new Set(), pendingRemove = new Set();
    var known = new Set(ids);
    function knownOnly(a) {
        return new Set((a || []).filter(function(id) {
            return known.has(id);
        }));
    }
    var committed = knownOnly(data.committed);
    var idToXY = {};
    if (unit === 'cell') ids.forEach(function(id, i) {
        idToXY[id] = [data.px[i], data.py[i]];
    });

    function tileStyle(id) {
        if (pending.has(id))
            return {color: '#3A86FF', dash: 'dash', width: 2};
        if (pendingRemove.has(id))
            return {color: '#E63946', dash: 'dash', width: 2};
        if (committed.has(id))
            return {color: '#FF6B35', dash: 'solid', width: 1.5};
        return {color: '#000000', dash: 'solid', width: 1};
    }
    function redraw() {
        if (unit === 'fov') {
            var upd = {};
            ids.forEach(function(id, i) {
                var s = tileStyle(id);
                upd['shapes[' + i + '].line.color'] = s.color;
                upd['shapes[' + i + '].line.dash'] = s.dash;
                upd['shapes[' + i + '].line.width'] = s.width;
            });
            Plotly.relayout(el, upd);
        } else {
            var xs = [], ys = [], cols = [], cd = [];
            function push(id, c) {
                var p = idToXY[id];
                xs.push(p[0]); ys.push(p[1]); cols.push(c); cd.push(id);
            }
            committed.forEach(function(id) {
                if (!pendingRemove.has(id)) push(id, '#FF6B35');
            });
            pendingRemove.forEach(function(id) { push(id, '#E63946'); });
            pending.forEach(function(id) { push(id, '#3A86FF'); });
            Plotly.restyle(el, {x: [xs], y: [ys], 'marker.color': [cols],
                                customdata: [cd]}, [1]);
        }
    }
    function sync() {
        Shiny.setInputValue(enc + '_pendingSync', Array.from(pending),
                            {priority: 'event'});
        Shiny.setInputValue(enc + '_pendingRemoveSync',
                            Array.from(pendingRemove), {priority: 'event'});
    }
    // A click toggles the id in whichever set it belongs to, so a second
    // click undoes the first.
    function toggle(id) {
        var set = committed.has(id) ? pendingRemove : pending;
        if (set.has(id)) set.delete(id); else set.add(id);
        redraw(); sync();
    }
    function selectable(id) {
        return id !== undefined && id !== '__placeholder__';
    }
    // cells: clears the seeded placeholder point; tiles: shows an initial
    // selection
    if (unit === 'cell' || committed.size > 0) redraw();
    el.on('plotly_click', function(evt) {
        var pt = evt.points && evt.points[0];
        if (!pt || !selectable(pt.customdata)) return;
        toggle(pt.customdata);
    });
    // Cells inside a box, tested on all cells (the hover layer may hold
    // only a subset of them).
    function cellsInBox(r) {
        var x0 = Math.min(r.x[0], r.x[1]), x1 = Math.max(r.x[0], r.x[1]),
            y0 = Math.min(r.y[0], r.y[1]), y1 = Math.max(r.y[0], r.y[1]);
        var out = [];
        ids.forEach(function(id, i) {
            var x = data.px[i], y = data.py[i];
            if (x >= x0 && x <= x1 && y >= y0 && y <= y1) out.push(id);
        });
        return out;
    }
    // Cells inside a lasso (ray casting), tested on all cells.
    function cellsInLasso(l) {
        var px = l.x, py = l.y, n = px.length, out = [];
        var x0 = Math.min.apply(null, px), x1 = Math.max.apply(null, px),
            y0 = Math.min.apply(null, py), y1 = Math.max.apply(null, py);
        ids.forEach(function(id, k) {
            var x = data.px[k], y = data.py[k];
            if (x < x0 || x > x1 || y < y0 || y > y1) return;
            var inside = false;
            for (var i = 0, j = n - 1; i < n; j = i++) {
                if (((py[i] > y) !== (py[j] > y)) &&
                    (x < (px[j] - px[i]) * (y - py[i]) / (py[j] - py[i]) +
                        px[i])) inside = !inside;
            }
            if (inside) out.push(id);
        });
        return out;
    }
    // box or lasso: always additive
    el.on('plotly_selected', function(evt) {
        if (!evt) return;
        var hits = [];
        if (unit === 'cell' && evt.range) hits = cellsInBox(evt.range);
        else if (unit === 'cell' && evt.lassoPoints)
            hits = cellsInLasso(evt.lassoPoints);
        else if (evt.points) hits = evt.points.map(function(pt) {
            return pt.customdata;
        });
        if (hits.length === 0) return;
        hits.forEach(function(id) {
            if (selectable(id) && !committed.has(id)) pending.add(id);
        });
        redraw(); sync();
        // drop plotly's own selection outline, then draw the highlight
        // again: the relayout can otherwise hide it until the next event
        Plotly.relayout(el, {selections: []}).then(redraw);
    });
    Shiny.addCustomMessageHandler(enc + '_selectAll', function(msg) {
        pendingRemove.clear();
        ids.forEach(function(id) { if (!committed.has(id)) pending.add(id); });
        redraw(); sync();
    });
    // The server sends back what was applied (empty list on Clear): adopt it.
    Shiny.addCustomMessageHandler(enc + '_markCommitted', function(applied) {
        committed = knownOnly(applied);
        pending.clear(); pendingRemove.clear(); redraw();
    });
    // A widget shown again (Organize panels) may be an old copy: ask the
    // server for the selection in force.
    Shiny.setInputValue(enc + '_mounted', Date.now(), {priority: 'event'});
}"

.buildMapWidget <- function(base, enc, committed = character(0)) {
    img <- list(list(
        source = paste0("data:image/png;base64,",
                        base64enc::base64encode(base$png_raw)),
        xref = "x", yref = "y", x = base$xr[1], y = base$yr[2],
        sizex = diff(base$xr), sizey = diff(base$yr), sizing = "stretch",
        layer = "below"))
    axes <- list(xaxis = list(range = base$xr, visible = FALSE,
                                scaleanchor = "y", constrain = "domain"),
        yaxis = list(range = base$yr, visible = FALSE))
    if (base$unit == "fov") {
        shapes <- lapply(seq_along(base$ids), function(i) list(
            type = "rect", x0 = base$rects$xmin[i], x1 = base$rects$xmax[i],
            y0 = base$rects$ymin[i], y1 = base$rects$ymax[i],
            line = list(color = "black", width = 1, dash = "solid"),
            fillcolor = "rgba(0,0,0,0)"))
        p <- plotly::plot_ly(x = base$px, y = base$py, type = "scatter",
                            mode = "markers",
            marker = list(opacity = 0, size = 40), customdata = base$ids,
            hoverinfo = "text", text = base$ids, source = enc)
        p <- plotly::layout(p, images = img, shapes = shapes,
                            xaxis = axes$xaxis, yaxis = axes$yaxis,
            margin = list(l = 0, r = 0, t = 0, b = 0), dragmode = "select")
    } else {
        # Older cached map bases have no "hit": all cells.
        hit <- if (is.null(base$hit)) seq_along(base$ids) else base$hit
        p <- plotly::plot_ly(x = base$px[hit], y = base$py[hit],
                            type = "scattergl", mode = "markers",
            marker = list(opacity = 0, size = 16),
            customdata = base$ids[hit],
            hoverinfo = "skip", source = enc)
        # Trace 1 holds the highlighted cells; seeded with one point, cleared
        # on mount.
        p <- plotly::add_trace(p, data = NULL, inherit = FALSE, x = base$px[1],
                                y = base$py[1],
            type = "scattergl", mode = "markers",
            marker = list(size = 7, color = "#3A86FF"), hoverinfo = "skip",
            showlegend = FALSE, customdata = "__placeholder__")
        p <- plotly::layout(p, images = img, xaxis = axes$xaxis,
                            yaxis = axes$yaxis,
            margin = list(l = 0, r = 0, t = 0, b = 0), dragmode = "select")
    }
    # Only the box and lasso tools in the mode bar.
    p <- plotly::config(p, displayModeBar = TRUE, displaylogo = FALSE,
        modeBarButtons = list(list("select2d", "lasso2d")),
        scrollZoom = FALSE)
    # Vectors, not lists: jsonlite converts a list one element at a time,
    # which took minutes for 100,000 cells. I() keeps a single value an array.
    data <- list(enc = enc, unit = base$unit, ids = I(base$ids),
                committed = I(as.character(committed)))
    if (base$unit == "cell") {
        data$px <- I(base$px)
        data$py <- I(base$py)
    }
    htmlwidgets::onRender(p, .MAP_JS, data = data)
}

# Static fallback used by iSEE's export/snapshot machinery only.
#' @rdname SpatialMapPanel
#' @export
setMethod(".generateOutput", "SpatialMapPanel", function(x, se, ...) {
    base <- .cachedMapBase(se)
    img <- png::readPNG(base$png_raw)
    ggplot2::ggplot() +
        ggplot2::annotation_raster(img, xmin = base$xr[1], xmax = base$xr[2],
            ymin = base$yr[1], ymax = base$yr[2]) +
        ggplot2::coord_fixed(xlim = base$xr, ylim = base$yr,
                            expand = FALSE) + ggplot2::theme_void()
})

#' @rdname SpatialMapPanel
#' @export
setMethod(".renderOutput", "SpatialMapPanel",
            function(x, se, output, pObjects, rObjects) {
    plot_name <- .getEncodedName(x)
    # Built once; deliberately no dependency on rObjects$modified: all
    # interaction is client-side, so it never needs to re-render. The
    # background is made inside the render, so a failure shows in the panel
    # instead of stopping the app.
    output[[plot_name]] <- plotly::renderPlotly(.safeOutput(
        .buildMapWidget(.cachedMapBase(se), plot_name,
            .splitIDs(pObjects$memory[[plot_name]]@CommittedIDs)),
        plot_name))
    output[[paste0(plot_name, "_ExportRegions")]] <- shiny::downloadHandler(
        filename = function() "spiSEE_regions.csv",
        content = function(file) .writeRegionsCSV(
            pObjects$memory[[plot_name]]@SavedRegions, file))
})

#' @rdname SpatialMapPanel
#' @export
setMethod(".createObservers", "SpatialMapPanel",
            function(x, se, input, session, pObjects, rObjects) {
    callNextMethod()
    enc <- .getEncodedName(x)
    all_ids <- .allRegionIDs(se)
    .mapPendingObservers(enc, input, pObjects)
    apply_sel <- function(ids)
        .applyMapSelection(enc, ids, session, pObjects, rObjects)

    shiny::observeEvent(input[[paste0(enc, "_Validate")]], {
        # The browser sends only the changes; add them to the committed set.
        mem <- pObjects$memory[[enc]]
        committed <- .splitIDs(mem@CommittedIDs)
        pending <- .splitIDs(mem@PendingIDs)
        removed <- .splitIDs(mem@PendingRemoveIDs)
        apply_sel(setdiff(union(committed, pending), removed))
    }, ignoreInit = TRUE)

    shiny::observeEvent(input[[paste0(enc, "_mounted")]], {
        session$sendCustomMessage(paste0(enc, "_markCommitted"),
            I(.splitIDs(pObjects$memory[[enc]]@CommittedIDs)))
    }, ignoreInit = TRUE)

    shiny::observeEvent(input[[paste0(enc, "_ClearPending")]],
                        apply_sel(character(0)), ignoreInit = TRUE)

    shiny::observeEvent(input[[paste0(enc, "_SelectAll")]], {
        pObjects$memory[[enc]]@PendingIDs <- paste(all_ids, collapse = ",")
        session$sendCustomMessage(paste0(enc, "_selectAll"), list())
    }, ignoreInit = TRUE)

    .savedRegionObservers(enc, input, session, pObjects, rObjects, apply_sel)
    .importRegionObserver(enc, se, input, session, pObjects, rObjects)
})

# Save, show and delete named regions. A saved region is the applied
# selection (CommittedIDs) under a name.
.savedRegionObservers <- function(enc, input, session, pObjects, rObjects,
                                    apply_sel) {
    shiny::observeEvent(input[[paste0(enc, "_SaveRegion")]], {
        mem <- pObjects$memory[[enc]]
        # A name already used needs a second press of Save region.
        confirm_key <- paste0(enc, "_confirm")
        res <- .addSavedRegion(mem@SavedRegions,
                                input[[paste0(enc, "_RegionName")]],
                                mem@CommittedIDs,
                                confirmed = pObjects[[confirm_key]])
        pObjects[[confirm_key]] <- res$ask
        if (!is.null(res$error)) {
            shiny::showNotification(res$error, type = "warning")
            return()
        }
        pObjects$memory[[enc]]@SavedRegions <- res$regions
        shiny::updateTextInput(session, paste0(enc, "_RegionName"),
                                value = "")
        .regionsChanged(enc, session, pObjects, rObjects, res$name)
        shiny::showNotification(sprintf("Region '%s' saved.", res$name),
                                type = "message")
    }, ignoreInit = TRUE)

    shiny::observeEvent(input[[paste0(enc, "_ShowRegion")]], {
        saved <- pObjects$memory[[enc]]@SavedRegions
        nm <- input[[paste0(enc, "_RegionChoice")]]
        if (length(nm) == 1 && nm %in% names(saved))
            apply_sel(.splitIDs(saved[[nm]]))
    }, ignoreInit = TRUE)

    shiny::observeEvent(input[[paste0(enc, "_DeleteRegion")]], {
        saved <- pObjects$memory[[enc]]@SavedRegions
        nm <- input[[paste0(enc, "_RegionChoice")]]
        if (length(nm) != 1 || !nm %in% names(saved)) return()
        pObjects$memory[[enc]]@SavedRegions <- saved[names(saved) != nm]
        .regionsChanged(enc, session, pObjects, rObjects)
    }, ignoreInit = TRUE)
    invisible(NULL)
}

# New saved-region vector, or an error message for the user.
# `confirmed`: a name the user was warned about and saves again, which may
# then replace the region of that name.
.addSavedRegion <- function(saved, name, ids, confirmed = NULL) {
    if (!nzchar(ids))
        return(list(error = paste("Validate a selection on the map first,",
                                    "then save it.")))
    name <- trimws(as.character(name))
    if (!length(name) || !nzchar(name[1]))
        name <- paste("Region", length(saved) + 1L)
    name <- name[1]
    if (name %in% c(.REGION_CURRENT, .REGION_WHOLE))
        return(list(error = sprintf("'%s' is a reserved name.", name)))
    if (!length(saved)) saved <- stats::setNames(character(0), character(0))
    if (name %in% names(saved) && !identical(confirmed, name))
        return(list(ask = name, error = sprintf(paste("A region '%s'",
            "exists: press Save region again to replace it."), name)))
    saved[[name]] <- ids
    list(regions = saved, name = name)
}

# The saved regions changed: refresh the map's menu and every comparison
# panel (menus and overview table).
.regionsChanged <- function(enc, session, pObjects, rObjects,
                            selected = NULL) {
    saved <- pObjects$memory[[enc]]@SavedRegions
    shiny::updateSelectInput(session, paste0(enc, "_RegionChoice"),
        choices = names(saved),
        selected = if (is.null(selected)) names(saved)[1] else selected)
    is_cmp <- vapply(pObjects$memory, methods::is, logical(1),
                    "RegionComparePanel")
    for (target in names(pObjects$memory)[is_cmp]) {
        .updateRegionInputs(session, target, saved,
                            pObjects$memory[[target]])
        .spatialUpdate(target, rObjects)
    }
    is_expr <- vapply(pObjects$memory, methods::is, logical(1),
                    "RegionExpressionPanel")
    for (target in names(pObjects$memory)[is_expr])
        .updateExpressionRegions(session, target, saved,
                                    pObjects$memory[[target]])
    .regionsChangedPlots(session, pObjects, rObjects, saved)
    invisible(NULL)
}

# Pending state mirrored from the browser: stored only, nothing re-renders.
.mapPendingObservers <- function(enc, input, pObjects) {
    sync <- function(input_name, slot) {
        id <- paste0(enc, input_name)
        shiny::observeEvent(input[[id]], {
            methods::slot(pObjects$memory[[enc]], slot) <-
                paste(input[[id]], collapse = ",")
        }, ignoreNULL = FALSE, ignoreInit = TRUE)
    }
    sync("_pendingSync", "PendingIDs")
    sync("_pendingRemoveSync", "PendingRemoveIDs")
    invisible(NULL)
}

# `ids` must be the FULL new committed set, not just this round's pending
# clicks -- it becomes both the panels' Selection and the browser's
# `committed` set, so anything left out here is dropped everywhere.
.applyMapSelection <- function(enc, ids, session, pObjects, rObjects) {
    sel <- paste(ids, collapse = ",")
    for (target in .findSelectablePanels(pObjects)) {
        pObjects$memory[[target]]@Selection <- sel
        .spatialUpdate(target, rObjects)
    }
    pObjects$memory[[enc]]@CommittedIDs <- sel
    pObjects$memory[[enc]]@PendingIDs <- ""
    pObjects$memory[[enc]]@PendingRemoveIDs <- ""
    session$sendCustomMessage(paste0(enc, "_markCommitted"),
                                I(as.character(ids)))
}


#' Overview map for building a region selection
#'
#' Shows the whole tissue and lets the user pick FOVs (CosMx) or cells
#' (Xenium, Visium HD) by clicking or dragging a rectangle. Selection happens
#' in the browser; pressing *Validate* applies it to every spiSEE panel
#' in the app (all classes extending [SpatialPanelBase-class]).
#'
#' Selections can be saved under a name (*Save region*), shown again
#' (*Show*) and compared in a [RegionComparePanel()].
#'
#' @param ... Slots passed to `new()`, e.g. `PanelWidth`;
#'   `CommittedIDs`: an initial selection (comma-separated ids), as set by
#'   the `selection` argument of [spiSEE()]; `SavedRegions`: named
#'   regions, a named character vector of comma-separated ids, as set by
#'   the `regions` argument of [spiSEE()].
#' @return A `SpatialMapPanel` object.
#' @seealso [spiSEE()]; [SpatialPanelBase-class] for the panels that
#'   follow the selection.
#' @examples
#' SpatialMapPanel()
#' @export
SpatialMapPanel <- function(...) new("SpatialMapPanel", ...)

# Saved regions <-> CSV file with columns region and ids (comma-separated
# FOV or cell ids).
.writeRegionsCSV <- function(saved, file) {
    utils::write.csv(data.frame(region = names(saved),
                                ids = unname(as.character(saved))),
                        file, row.names = FALSE)
}

.readRegionsCSV <- function(file) {
    d <- utils::read.csv(file, colClasses = "character",
                            check.names = FALSE)
    if (!all(c("region", "ids") %in% names(d)))
        stop("A regions CSV needs the columns 'region' and 'ids'.",
                call. = FALSE)
    stats::setNames(d$ids, d$region)
}

# Regions read from a CSV, checked against the dataset, added to the saved
# ones (a region of the same name is replaced).
.importRegions <- function(saved, file, se) {
    got <- new.env(parent = emptyenv())
    new <- tryCatch(withCallingHandlers(
        .checkRegions(.readRegionsCSV(file), se),
        warning = function(w) {
            got$warn <- conditionMessage(w)
            invokeRestart("muffleWarning")
        }), error = function(e) e)
    warn <- got$warn
    if (inherits(new, "error")) return(list(error = conditionMessage(new)))
    if (!length(new))
        return(list(error = "No region of this dataset in the file."))
    if (!length(saved)) saved <- stats::setNames(character(0), character(0))
    saved[names(new)] <- new
    list(regions = saved, message = paste(c(sprintf("%d region%s imported.",
        length(new), if (length(new) > 1) "s" else ""), warn),
        collapse = " "))
}

# Import of a regions CSV (Saved regions > Import...).
.importRegionObserver <- function(enc, se, input, session, pObjects,
                                    rObjects) {
    shiny::observeEvent(input[[paste0(enc, "_ImportRegions")]], {
        f <- input[[paste0(enc, "_ImportRegions")]]
        res <- .importRegions(pObjects$memory[[enc]]@SavedRegions,
                                f$datapath, se)
        if (!is.null(res$error)) {
            shiny::showNotification(res$error, type = "error")
            return()
        }
        pObjects$memory[[enc]]@SavedRegions <- res$regions
        .regionsChanged(enc, session, pObjects, rObjects)
        shiny::showNotification(res$message, type = "message")
    }, ignoreInit = TRUE)
}
