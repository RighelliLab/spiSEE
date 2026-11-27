# Panel export (iSEE's "Download panel output"): plots as PDF, tables as
# CSV. Files are written in the working directory iSEE sets for the
# export, and their names returned.

.exportPlotFile <- function(p, file, width = 9, height = 7) {
    grDevices::pdf(file, width = width, height = height)
    on.exit(grDevices::dev.off())
    if (inherits(p, "pheatmap") || inherits(p, "gtable")) .drawPlot(p)
    else print(p)
    file
}

#' @param all_memory,all_contents Passed by iSEE; unused.
#' @return `.exportOutput()` writes the panel's plot as a PDF file and
#'   returns its name.
#' @rdname SpatialPanelBase-class
#' @export
setMethod(".exportOutput", "SpatialPanelBase",
            function(x, se, all_memory, all_contents) {
    .exportPlotFile(.generateOutput(x, se),
                    paste0(.getEncodedName(x), ".pdf"))
})

#' @rdname SVGPanel
#' @export
setMethod(".exportOutput", "SVGPanel",
            function(x, se, all_memory, all_contents) {
    tbl <- .generateOutput(x, se)
    f <- paste0(.getEncodedName(x), ".csv")
    utils::write.csv(as.data.frame(tbl), f, row.names = FALSE)
    f
})

#' @rdname RegionExpressionPanel
#' @export
setMethod(".exportOutput", "RegionExpressionPanel",
            function(x, se, all_memory, all_contents) {
    res <- .expressionResultOf(x, se)
    files <- .exportPlotFile(res$plot, paste0(.getEncodedName(x), ".pdf"))
    if (!is.null(res$table)) {
        f <- paste0(.getEncodedName(x), ".csv")
        utils::write.csv(res$table, f, row.names = FALSE)
        files <- c(files, f)
    }
    files
})

#' @rdname RegionComparePanel
#' @export
setMethod(".exportOutput", "RegionComparePanel",
            function(x, se, all_memory, all_contents) {
    res <- .compareResultOf(x, se)
    files <- .exportPlotFile(res$plot, paste0(.getEncodedName(x), ".pdf"))
    if (!is.null(res$table)) {
        f <- paste0(.getEncodedName(x), ".csv")
        utils::write.csv(res$table, f, row.names = FALSE)
        files <- c(files, f)
    }
    files
})
