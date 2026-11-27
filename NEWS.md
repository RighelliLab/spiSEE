# spiSEE 0.99.4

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
