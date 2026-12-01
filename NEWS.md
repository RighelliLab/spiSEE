# spiSEE 0.99.6

* Saved regions can be outlined on the Spatial Plot panel
    (`ShowRegions`, optional light fill `RegionFill`): one colour per
    region, legend "Region", a concave hull around each region's cells (one
    outline per separate part). The chosen regions and their ids are part
    of the panel settings, so the figure can be rebuilt from iSEE's
    exported code.

# spiSEE 0.99.5

* Saved regions: a selection applied on the overview map can be saved
  under a name, shown again or deleted; regions can also be given at
  launch (`spiSEE(regions = ...)`).
* New `RegionComparePanel`: lists the saved regions (cells, main cell
  types) and compares two of them, or one with the whole section; the
  buttons *Current selection → Region / Compared with* turn the selection
  validated on the map into a region in one click. It compares
  cell-type composition, cell-type co-occurrence (neighbours of one cell
  type, or the pairs that differ most; log2 observed / expected with the
  observed counts) and Moran's I ranks of the same genes.
* Region comparison, new statistic `markers`: genes higher in one region
  than in the other (or than in the rest of the section), as effect sizes
  (log2 fold change against the difference in % of cells expressing) with
  a table. No p-values: cells of one section are not independent
  replicates and any contiguous region differs from the rest; testing
  needs several sections.
* New `RegionExpressionPanel`: expression of chosen genes in any number
  of regions (saved regions, the current selection, the whole section),
  as a dot plot (mean log-expression and % of cells expressing), as
  violins of the per-cell log-expression, or as the Moran's I ranks of the
  spatially variable genes in every region (the chosen genes added and
  labelled in bold); export as PDF and CSV. Part of the analysis layout.
* Cell polygons are drawn by default whenever the dataset has them, in
  the spatial plots, the niche maps and the maps of local Moran's I and
  local clusters, as long as the plotted selection has at most 10,000
  cells (option `spiSEE.polygon_max`); above that the panels draw
  centroids and say so in a caption. Large point layers are rasterised
  (ggrastr, if installed) so exported PDFs stay small. The statistics are
  unchanged (k-NN graph on the centroids).
* `spiSEE(colours = )`: choose the colours of some categories (for
  example cell types); used in every panel, the others keep the default
  colours. Category colours now also apply when cells are drawn as points
  (they were ignored there), and the niche composition bars use the same
  cell-type colours as the spatial plots.
* Default cell-type column: never a TRUE/FALSE flag (such as
  `low_QScore`) or an id column; these stay available in the menus.
* `spiSEE(regions = ...)` also works with a custom `initial` layout.
* `SpatialPlotPanel`: `Highlight` shows chosen categories in colour and
  the others in grey; category colours no longer change with the
  selection.
* Export (iSEE's download button): spiSEE plots as PDF, the gene ranking
  and the comparison tables as CSV.
* Join counts drop cell types absent from the region, which gave NaN
  rows in the co-occurrence heatmap.
* Vignettes: the deprecation messages that `spatialPerCellQC()` prints
  (from scuttle functions called inside SpaceTrooper) are hidden in the
  QC chunk.
* Polygon checkbox label: "slower on large regions".
* Overview map: much faster with large datasets and selections (cell ids
  and coordinates are sent to the browser as vectors; a 12,500-cell
  selection on 90,000 cells had held up every panel for minutes). Above
  50,000 cells (option `spiSEE.map_points`) the hover layer holds an
  even subset of cells; box and lasso selections still take every cell.
* Overview map: lasso selection next to the box; the highlight no longer
  waits for the next interaction.
* Spatial plots and FOV zoom: axes in micrometres from the section's
  corner (CosMx pixels converted, Xenium already in micrometres), about
  four breaks, and one scale bar with a single label. FOV zoom draws the
  chosen FOVs' cells itself.
* L-functions computed with spatstat (replacing spatialFDA): cell types
  can be chosen (`LTypes`), the plot shows L(r) - r with the radius in
  micrometres, and an optional band from 39 simulations of complete
  spatial randomness (`LEnvelope`), with its edges outlined.
* Captions warn when a join-count, L-function or niche result rests on
  fewer than 200 cells or a cell type with fewer than 10.
* Plots readable in narrow panels: legends under the plot, wrapped
  labels, heatmap labels sized to their number. Wider default panels for
  niches, region panels (8 columns) and FOV zoom (12).
* Organize panels offers iSEE's own panels again (reduced dimensions,
  feature assays, column data, tables).
* Per-FOV QC summary readable with 130 FOVs (medians and interquartile
  ranges above 30 FOVs) and each metric names its scale.
* QC histograms: the lower outlier fence is clamped at 0 for metrics that
  are never negative. QC metrics without any value are not offered.
* Niche names use only cell types making up at least 5% of the niche and
  are distinct; the niche panel shows a banner when the result shown is
  not that of the current selection.
* QC flags are never the default cell-type column; without a cell-type
  annotation, Region Comparison offers the gene statistics only.
* Saved regions: export and import as CSV, `spiSEE(regions = "file.csv")`;
  saving under an existing name asks for a second press.
* Colour-by menu grouped into Annotation, QC and Genes; columns of colour
  codes are not offered.

# spiSEE 0.99.3

* Review changes (Bioconductor submission).
* The local cluster plot (local Moran's I clusters) no longer needs a
  cell-type label column, and keeps cells without a label.
* Vignettes normalise with base R code instead of the deprecated
  `scuttle::logNormCounts()`.
* New vignette section on how spiSEE relates to Voyager, SpaceTrooper,
  ggspavis, imcRtools and Banksy.
* `spiSEE.Rproj` is no longer tracked in git.

# spiSEE 0.99.2

* CosMx vignette: the OSF download is retried; if it still fails, the
  vignette builds without the analysis output and says why.

# spiSEE 0.99.1

* Cache folder test works with Windows paths.
* Licence note (CC BY 4.0) in the OSTA workflow scripts.

# spiSEE 0.99.0

* Initial Bioconductor submission.
