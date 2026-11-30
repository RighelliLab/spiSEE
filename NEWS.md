# spiSEE 0.99.4

* Cell polygons are drawn only when the plotted selection has at most
  10,000 cells (option `spiSEE.polygon_max`); above that the panels draw
  centroids and say so in a caption. Large point layers are rasterised
  (ggrastr, if installed) so exported PDFs stay small.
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
* Cell polygons are drawn by default whenever the dataset has them
  (previously only up to 20,000 cells), in the spatial plots and niche
  maps; the maps of local Moran's I and local clusters also draw the
  polygons. The statistics are unchanged (k-NN graph on the centroids).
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
