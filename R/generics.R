#' @include MatisseObject-class.R
NULL

# ---------------------------------------------------------------------------
# Accessor generics
# ---------------------------------------------------------------------------

#' Get the embedded Seurat object
#' @param object A \code{MatisseObject}.
#' @param ... Additional arguments (unused).
#' @return A \code{Seurat} object.
#' @export
setGeneric("GetSeurat", function(object, ...) standardGeneric("GetSeurat"))

#' Get the PSI matrix
#'
#' Retrieves the PSI (Percent Spliced In) matrix from the \code{"psi"}
#' \code{Assay5} stored inside the embedded Seurat object.
#'
#' @param object A \code{MatisseObject}.
#' @param ... Additional arguments (unused).
#' @return A sparse matrix (cells x events) of PSI values in \eqn{[0,1]}.
#'   \code{NULL} if no \code{"psi"} assay exists yet.
#' @export
setGeneric("GetPSI", function(object, ...) standardGeneric("GetPSI"))

#' Set the PSI matrix
#'
#' Replaces the \code{"data"} layer of the \code{"psi"} \code{Assay5}
#' inside the embedded Seurat object.
#'
#' @param object A \code{MatisseObject}.
#' @param value A sparse matrix (cells x events) of PSI values.
#' @return The updated \code{MatisseObject}.
#' @export
setGeneric("SetPSI", function(object, value) standardGeneric("SetPSI"))

#' Get or set cell-level metadata
#'
#' Returns the full \code{meta.data} of the embedded Seurat object, which
#' includes all per-cell QC metrics and annotations added by Matisse (e.g.
#' \code{nCount_isoform}, \code{nFeature_isoform}, \code{nPercent_isoform})
#' alongside standard Seurat columns. To add new columns, use Seurat's
#' \code{\link[SeuratObject]{AddMetaData}} (an S3 method dispatches on
#' \code{MatisseObject}).
#'
#' @param object A \code{MatisseObject}.
#' @param value A \code{data.frame} whose columns are added to cell metadata
#'   (for the setter). Rownames must match cell barcodes.
#' @param ... Additional arguments (unused).
#' @return For the getter: a \code{data.frame}. For the setter: the updated
#'   \code{MatisseObject}.
#' @export
setGeneric("MatisseMeta",
           function(object, ...) standardGeneric("MatisseMeta"))

#' @rdname MatisseMeta
#' @export
setGeneric("MatisseMeta<-",
           function(object, value) standardGeneric("MatisseMeta<-"))

# ---------------------------------------------------------------------------
# Analysis generics
# ---------------------------------------------------------------------------

#' Calculate PSI matrix from junction or transcript counts
#'
#' Typically called automatically by \code{\link{CreateMatisseObject}}; call
#' directly only to recompute with different parameters (e.g. a different
#' \code{min_coverage}).
#'
#' @param object A \code{MatisseObject}, or a sparse count matrix
#'   (cells x junctions) for raw-matrix usage.
#' @param events A \code{data.frame} defining splice events with columns
#'   \code{event_id}, \code{inclusion_features}, \code{exclusion_features}
#'   (see the method documentation for the full list of supported columns).
#' @param ... Additional arguments passed to the method.
#' @return A \code{MatisseObject} (when given one) or a PSI matrix.
#' @export
setGeneric("CalculatePSI",
           function(object, events = NULL, min_coverage = 5L,
                    verbose = TRUE, ...)
             standardGeneric("CalculatePSI"))

#' Filter cells by QC thresholds
#'
#' @param object A \code{MatisseObject}.
#' @param min_features_isoform Integer. Minimum \code{nFeature_isoform}.
#'   Default: \code{NULL}.
#' @param max_features_isoform Integer. Maximum \code{nFeature_isoform}.
#'   Default: \code{NULL}.
#' @param min_counts_isoform Integer. Minimum \code{nCount_isoform}.
#'   Default: \code{NULL}.
#' @param max_counts_isoform Integer. Maximum \code{nCount_isoform}.
#'   Default: \code{NULL}.
#' @param min_pct_isoform Numeric (0-100). Minimum \code{nPercent_isoform}.
#'   Default: \code{NULL}.
#' @param custom_filters Named list of \code{c(min, max)} bounds for arbitrary
#'   metadata columns. Use \code{NA} for one-sided bounds.
#' @param verbose Logical. Default: \code{TRUE}.
#' @return The filtered \code{MatisseObject}.
#' @export
setGeneric("FilterCells",
           function(object,
                    min_features_isoform = NULL,
                    max_features_isoform = NULL,
                    min_counts_isoform   = NULL,
                    max_counts_isoform   = NULL,
                    min_pct_isoform      = NULL,
                    custom_filters       = NULL,
                    verbose              = TRUE, ...)
             standardGeneric("FilterCells"))

#' Filter splice events by coverage or variance
#'
#' @param object A \code{MatisseObject}.
#' @param min_cells_covered Integer. Minimum cells with non-NA PSI.
#'   Default: \code{10}.
#' @param min_psi_variance Numeric. Minimum PSI variance across covered cells.
#'   Default: \code{NULL}.
#' @param verbose Logical. Default: \code{TRUE}.
#' @return The filtered \code{MatisseObject}.
#' @export
setGeneric("FilterEvents",
           function(object,
                    min_cells_covered = 10L,
                    min_psi_variance  = NULL,
                    verbose           = TRUE, ...)
             standardGeneric("FilterEvents"))

# ---------------------------------------------------------------------------
# Visualization generics
# ---------------------------------------------------------------------------

#' UMAP plot -- by group (DimPlot-style) or by feature (FeaturePlot-style)
#'
#' Two modes, switched by \code{feature}:
#' \itemize{
#'   \item \strong{Group mode} (default, \code{feature = NULL}): cells coloured
#'     discretely by a metadata column -- like Seurat's \code{DimPlot}.
#'   \item \strong{Feature mode} (\code{feature} supplied): cells coloured on a
#'     continuous scale by a PSI event ID, junction or transcript ID, gene
#'     name, or numeric metadata column -- like Seurat's \code{FeaturePlot}.
#'     The palette adapts to the feature type (diverging RdBu \[0,1\] for
#'     PSI; sequential for counts and expression).
#' }
#'
#' @param object A \code{MatisseObject}.
#' @param feature Character. Optional feature to colour by. \code{NULL}
#'   (the default) selects group mode.
#' @param group_by Character. Metadata column to colour by in group mode.
#'   Default: \code{"seurat_clusters"}. Ignored in feature mode.
#' @param label Logical. Group-mode only -- add group labels at cluster
#'   centroids. Default: \code{FALSE}.
#' @param ... Additional arguments (see \code{\link{PlotUMAP}}).
#' @return A \code{ggplot} object.
#' @export
setGeneric("PlotUMAP",
           function(object, feature = NULL,
                    reduction = "umap",
                    dims      = c(1L, 2L),
                    group_by  = "seurat_clusters",
                    pt_size   = 0.5,
                    na_colour = "grey80",
                    label     = FALSE,
                    title     = NULL, ...)
             standardGeneric("PlotUMAP"))

#' Violin plot of feature values split by cell group
#'
#' When \code{feature} is \code{NULL} (the default), automatically plots the
#' QC metrics \code{nCount_isoform}, \code{nFeature_isoform}, and
#' \code{nPercent_isoform} as a faceted panel.
#'
#' @param object A \code{MatisseObject}.
#' @param feature Character vector of features to plot (PSI event IDs,
#'   junction IDs, gene names, or metadata columns). \code{NULL} defaults to
#'   the standard QC metrics.
#' @param group_by Character. Metadata column to split cells by.
#'   Default: \code{"seurat_clusters"}.
#' @param colours Named character vector mapping group levels to colours.
#'   Default: \code{NULL}.
#' @param add_points Logical. Overlay jittered cell values. Default:
#'   \code{FALSE}.
#' @param title Character. Plot title. Default: feature name (single feature)
#'   or \code{NULL} (multiple features).
#' @param ncol Integer. Number of facet columns when \code{feature} is a
#'   vector. Default: \code{2}.
#' @return A \code{ggplot} object.
#' @export
setGeneric("PlotViolin",
           function(object, feature = NULL,
                    group_by   = "seurat_clusters",
                    colours    = NULL,
                    add_points = FALSE,
                    title      = NULL,
                    ncol       = 2L, ...)
             standardGeneric("PlotViolin"))

#' Heatmap of PSI values (events x cells, DoHeatmap-style)
#'
#' @param object A \code{MatisseObject}.
#' @param events Character vector of event IDs. Default: top-variance events
#'   up to \code{max_events}.
#' @param cells Character vector of cell barcodes. Default: random sample up
#'   to \code{max_cells}.
#' @param group_by Character. Metadata column to order cells by; when set, a
#'   colored bar is drawn at the top of the heatmap indicating each cell's
#'   group (Seurat \code{DoHeatmap}-style). Default: \code{NULL}.
#' @param max_cells Integer. Cell downsample cap. Default: \code{500}.
#' @param max_events Integer. Event cap; top-variance events selected when
#'   exceeded. Default: \code{50}, which keeps event-name labels readable.
#' @param na_colour Character. Colour for \code{NA} entries.
#'   Default: \code{"grey90"}.
#' @param title Character. Plot title. Default: \code{"PSI Heatmap"}.
#' @return A \code{ggplot} object.
#' @export
setGeneric("PlotHeatmap",
           function(object,
                    events     = NULL,
                    cells      = NULL,
                    group_by   = NULL,
                    max_cells  = 500L,
                    max_events = 50L,
                    na_colour  = "grey90",
                    title      = NULL, ...)
             standardGeneric("PlotHeatmap"))

#' Sashimi-style coverage plot for a splice event
#'
#' Draws junction arcs scaled by read count over a schematic gene structure.
#' Arcs are coloured by role: inclusion (blue) vs exclusion (red). Works in
#' both junction mode and transcript mode. Optionally faceted by a cell
#' metadata column.
#'
#' @param object A \code{MatisseObject}.
#' @param event_id Character. A single event ID; run
#'   \code{rownames(GetSeurat(obj)[["psi"]])} to list available IDs.
#' @param ... Additional arguments (see \code{\link{PlotSashimi}}).
#' @return A \code{ggplot} object.
#' @export
setGeneric("PlotSashimi",
           function(object, event_id,
                    cells     = NULL,
                    group_by  = NULL,
                    arc_scale = c("sqrt", "linear", "log"),
                    colours   = c(inclusion = "#4393c3", exclusion = "#d6604d"),
                    title     = NULL, ...)
             standardGeneric("PlotSashimi"))




### new functions added for Isoform Usage analysis 




#' Plot per-cell isoform usage on a dimensionality reduction
#'
#' Cells whose parent gene count is below \code{min_gene_count} are masked as \code{NA}
#' Optionally split by a cell metadata column.
#'
#' @param object A \code{MatisseObject}.
#' @param transcript_id Character. A single transcript ID; run
#'   \code{rownames(GetSeurat(obj)[["isoform_usage"]])} to list available IDs.
#' @param ... Additional arguments (see \code{\link{plotIU}}).
#' @return A \code{ggplot} object.
#' @export
setGeneric("PlotIU",
           function(object, transcript_id,
                    min_gene_count = 5L,
                    reduction      = "umap",
                    pt.size        = 0.5,
                    order          = TRUE,
                    split.by       = NULL,
                    verbose        = TRUE, ...)
           standardGeneric("PlotIU"))

#' Calculate per-cell isoform usage
#'
#' Computes transcript-level isoform usage proportions relative to aggregated
#' parent gene counts for a \code{MatisseObject} created in transcript mode.
#' and stores it in the \code{"isoform_usage"} assay of the \code{MatisseObject}
#'
#' @param object A \code{MatisseObject}.
#' @param min_gene_count Integer. Minimum parent gene count required per cell
#'   to compute isoform usage.
#' @param verbose Logical.
#' @param ... Additional arguments (see \code{\link{CalculateIU}}).
#' @return A \code{MatisseObject} with the \code{"isoform_usage"} assay added.
#' @export
setGeneric("CalculateIU",
           function(object,
                    min_gene_count = 5L,
                    verbose        = TRUE, ...)
           standardGeneric("CalculateIU"))

#' Test differential isoform usage for a single transcript
#'
#' @param object A \code{MatisseObject}.
#' @param transcript_id Character. A single transcript ID; run
#'   \code{rownames(GetSeurat(obj)[["isoform_usage"]])} to list available IDs.
#' @param group1 Character vector. First cell group (cell type, cluster, or
#'   cell barcodes depending on \code{mode}).
#' @param group2 Character vector. Second cell group.
#' @param method Statistical test used to test differential usage. KS: Kolmogorov–Smirnov;
#'    AD: Anderson-Darling; Fisher: Fisher's exact
#' @param ... Additional arguments (see \code{\link{CalculateDiffIU}}).
#' @return A list or data.frame with differential isoform usage test results.
#' @export
setGeneric("CalculateDiffIU",
           function(object, transcript_id,
                    group1,
                    group2,
                    mode           = c("cell_type", "cluster", "ids"),
                    method         = c("KS", "AD", "Fisher"),
                    min_gene_count = 5L,
                    min_cells      = 10L,
                    celltype_col, 
                    cluster_col    = "seurat_clusters",
                    nboots         = 2000L,
                    verbose        = TRUE, ...)
           standardGeneric("CalculateDiffIU"))

#' Test differential isoform usage across all transcripts with optional parallelization
#'
#' @param object A \code{MatisseObject}.
#' @param group1 Character vector. First cell group (cell type, cluster, or
#'   cell barcodes depending on \code{mode}).
#' @param group2 Character vector. Second cell group.
#' @param method Statistical test used to test differential usage. "KS": Kolmogorov–Smirnov;
#'   "AD": Anderson-Darling; "Fisher": Fisher's exact
#' @param ... Additional arguments (see \code{\link{CalculateDiffIUAll}}).
#' @return A data.frame of differential isoform usage test results across all
#'   tested transcripts.
#' @export
setGeneric("CalculateDiffIUAll",
           function(object, group1, group2,
                    mode                = c("cell_type", "cluster", "ids"),
                    method              = c("KS", "AD", "Fisher"),
                    min_gene_count      = 5L,
                    min_cells           = 10L,
                    celltype_col,
                    cluster_col         = "seurat_clusters",
                    nboots              = 5000L,
                    skip_single_isoform = TRUE,
                    ncores              = 1L,
                    verbose             = TRUE, ...)
           standardGeneric("CalculateDiffIUAll"))


#' Plot per-cell isoform usage heatmap
#'
#' Visualizes transcript-level isoform usage across single cells as a heatmap. 
#' Cells whose parent gene count falls
#' below \code{min_gene_count} are masked as \code{NA}. Optionally displays a
#' cell-type annotation bar along the top and hierarchichally clusters rows and/or columns.
#'
#' @param object A \code{MatisseObject} created in transcript mode.
#' @param transcripts Character vector of transcript IDs to plot. If
#'   \code{NULL}, the top \code{max_transcripts} highest-variance transcripts
#'   are selected.
#' @param group_by Character for cell grouping label. Default: "seurat_clusters."
#' @param ... Additional arguments (see \code{\link{PlotIUHeatmap}}).
#' @return A \code{ggplot} object.
#' @export
setGeneric("PlotIUHeatmap",
           function(object,
                    transcripts     = NULL,
                    cells           = NULL,
                    group_by        = "seurat_clusters",
                    min_gene_count  = 5L,
                    cluster_rows    = TRUE,
                    cluster_cols    = FALSE,
                    max_cells       = 500L,
                    max_transcripts = 50L,
                    na_colour       = "grey90",
                    title           = NULL, ...)
           standardGeneric("PlotIUHeatmap"))
