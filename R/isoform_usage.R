#' @include MatisseObject-class.R
#' @include generics.R
NULL

# ========================================================================
# CalculateIsoformUsage() function to calculate isoform usage from a MatisseObject based on the transcript counts.
# Isoform Usage of Isoform A = (Count of Isoform A) / (Count of Parent Gene of Isoform A)
# Will be stored in the Assay5("isoform_usage") assay with: "data" = isoform usage values; don't need to store isoform and total coutns since 
# those are already stored in the Seurat object
# Isoforms where the total gene count is below a certain threshold will have a usage of NA
# In long read/transcript mode: will be called as the default constructor (PSI still default for short read/junction mode)
# ========================================================================

setMethod("CalculateIU", "MatisseObject",
    function(object, min_gene_count = 5L,
            verbose = TRUE, ...) {

        iso_assay <- .get_assay_safe(object@seurat, "isoform")

        # getting transcript counts 

        if (is.null(iso_assay)) {
            rlang::abort(paste0(
                "No 'isoform' assay found. ",
                "Provide transcript_counts via CreateMatisseObject()."))
        }

        tx_counts <- .get_assay_layer(iso_assay, "counts")

        if (verbose) {
            cli::cli_alert_info(paste0(
                "Calculating Isoform Usage (IU) for {nrow(tx_counts)} isoforms across ",
                "{ncol(tx_counts)} cells..."))
        }

        # extract the gene coutns from the "gene" assay
        gene_assay <- .get_assay_safe(object@seurat, "gene")

        if (is.null(gene_assay)) {
            rlang::abort(paste0(
                "No 'gene' assay found. ",
                "Provide gene_counts via CreateMatisseObject()."))
        }

        gene_counts <- .get_assay_layer(gene_assay, "data")

        mart_filtered <- biomart[
            !is.na(biomart$external_gene_name) & biomart$external_gene_name != "",
            c("ensembl_transcript_id", "external_gene_name"),
            drop = FALSE
        ]

        tx_names <- rownames(tx_counts)
        gene_names <- rownames(gene_counts)
        common_cells <- intersect(colnames(tx_counts), colnames(gene_counts))

        if (length(common_cells) == 0L) {
            rlang::abort("No overlapping cells found between 'isoform' and 'gene' assays.")
        }

        # Map each transcript to its gene row index in gene_counts
        tx_gene <- mart_filtered$external_gene_name[
            match(tx_names, mart_filtered$ensembl_transcript_id)
        ]
        keep_tx <- !is.na(tx_gene) & (tx_gene %in% gene_names)

        if (!any(keep_tx)) {
            rlang::abort("No transcripts in 'isoform' assay could be mapped to rows in 'gene' assay.")
        }

        tx_sub <- tx_counts[keep_tx, common_cells, drop = FALSE]
        gene_sub <- gene_counts[, common_cells, drop = FALSE]

        gene_row_idx <- match(tx_gene[keep_tx], gene_names)
        nonzero_row <- tx_sub@i + 1L
        nonzero_col <- rep.int(seq_len(ncol(tx_sub)), diff(tx_sub@p))

        # Look up the matching gene count for each non-zero transcript entry (since tx_sub is sparse)
        denom <- gene_sub[cbind(gene_row_idx[nonzero_row], nonzero_col)] # = gene total counts
        iu_mat <- tx_sub

        # IU calculation
        iu_vals <- iu_mat@x / denom

        # Mask entries where gene coverage is below min_gene_count (or zero)
        low_cov <- is.na(denom) | (denom < min_gene_count)
        iu_vals[low_cov] <- NA_real_
        iu_mat@x <- iu_vals

        # store in "isoform_usage" assay
        iu_assay <- SeuratObject::CreateAssay5Object(data = iu_mat)
        object@seurat[["isoform_usage"]] <- iu_assay

        if (verbose) {
            cli::cli_alert_success(paste0(
                "Added 'isoform_usage' assay: {nrow(iu_mat)} isoforms x ",
                "{ncol(iu_mat)} cells (min_gene_count = {min_gene_count})."))
        }

        object

    }
)


# ========================================================================
# CalculateDiffIU() function to test differential isoform usage between two groups of cells 
# uses either Kolmogorov-Smirnov (KS), Anderson-Darling (AD), or Fisher's exact test (user choice)
# can be run on specific IDs, cell types, or clusters 
# ========================================================================

setMethod("CalculateDiffIU", "MatisseObject",
    function(object,
             transcript_id,
             group1,
             group2,
             mode = c("cell_type", "cluster", "ids"),
             method = c("KS", "AD", "Fisher"),
             min_gene_count = 5L,
             min_cells = 10L,
             celltype_col, 
             cluster_col = "seurat_clusters",
             nboots = 2000L,
             verbose = TRUE,
             ...) {

        if (object@input.mode != "transcript") {
            rlang::abort("CalculateDiffIU() is only applicable for MatisseObjects created in 'transcript' mode.")
        }
        
        mode <- match.arg(mode)
        method <- match.arg(method)

        seu <- object@seurat
        cells <- colnames(seu)

        iu_assay <- .get_assay_safe(seu, "isoform_usage")
        if (is.null(iu_assay)) {
            rlang::abort("No 'isoform_usage' assay found. Run CalculateIU() first.")
        }

        gene_assay <- .get_assay_safe(seu, "gene")
        if (is.null(gene_assay)) {
            rlang::abort("No 'gene' assay found. Provide gene_counts via CreateMatisseObject().")
        }

        iu_mat <- .get_assay_layer(iu_assay, "data")
        gene_mat <- .get_assay_layer(gene_assay, "data")

        if (!transcript_id %in% rownames(iu_mat)) {
            rlang::abort(paste0(transcript_id, " is not in the 'isoform_usage' assay."))
        }

        # tx to gene mapping using the mart
        mart_idx <- match(transcript_id, biomart$ensembl_transcript_id)
        if (is.na(mart_idx) || is.na(biomart$external_gene_name[mart_idx]) ||
            biomart$external_gene_name[mart_idx] == "") {
            rlang::abort(paste0("No gene mapping found in biomart for ", transcript_id, "."))
        }
        gene_id <- biomart$external_gene_name[mart_idx]

        if (!gene_id %in% rownames(gene_mat)) {
            rlang::abort(paste0("Gene '", gene_id, "' not found in the 'gene' assay."))
        }

        # get usage and gene level count (needed for filtering and Fisher's exact test)
        usage <- as.numeric(iu_mat[transcript_id, cells])
        gene_counts <- as.numeric(gene_mat[gene_id, cells])
        usage[gene_counts < min_gene_count] <- NA_real_
        names(usage) <- cells
        names(gene_counts) <- cells

        # Define the two groups of cells based on function call
        get_group <- function(x) {
            if (mode == "ids") {
                missing <- setdiff(x, cells)
                if (length(missing) > 0L) {
                    rlang::warn(paste0(length(missing), " cell ID(s) not found in the object and were ignored."))
                }
                intersect(x, cells)
            } else {
                if (mode == "cell_type") {
                    col <- celltype_col
                } else {
                    col <- cluster_col
                }
                if (!col %in% colnames(seu@meta.data)) {
                    rlang::abort(paste0("Metadata column '", col, "' not found."))
                }
                vals <- as.character(seu@meta.data[[col]])
                if (!all(as.character(x) %in% vals)) {
                    missing_vals <- setdiff(as.character(x), vals)
                    rlang::abort(paste0("Not found in '", col, "': ", paste(missing_vals, collapse = ", ")))
                }
                cells[vals %in% as.character(x)]
            }
        }

        g1 <- get_group(group1)
        g2 <- get_group(group2)
        shared_cells <- intersect(g1, g2)
        if (length(shared_cells) > 0L) {
            rlang::warn(paste0("The two groups share ", length(shared_cells), " cell(s)."))
        }

        valid_g1 <- g1[!is.na(usage[g1])]
        valid_g2 <- g2[!is.na(usage[g2])]

        u1 <- usage[valid_g1]
        u2 <- usage[valid_g2]

        if (length(u1) < min_cells || length(u2) < min_cells) {
            rlang::abort(paste0(
                "Too few cells with gene count >= ", min_gene_count,
                " (group 1: ", length(u1), ", group 2: ", length(u2),
                "; need at least ", min_cells, " in each)."
            ))
        }

        if (verbose) {
            cli::cli_alert_info(paste0(
                "Running {method} DIU test for {transcript_id} ({gene_id}): ",
                "n1 = {length(u1)}, n2 = {length(u2)}."
            ))
        }

        # Run the DIU test based on the chosen method
        if (method == "Fisher") {
            iso_assay <- .get_assay_safe(seu, "isoform") # need raw counts for Fisher's exact
            if (is.null(iso_assay)) {
                rlang::abort("No 'isoform' assay found. Required for Fisher's exact test.")
            }
            tx_counts_mat <- .get_assay_layer(iso_assay, "counts")
            tx_raw <- as.numeric(tx_counts_mat[transcript_id, cells])
            names(tx_raw) <- cells

            # Pseudobulk the tx counts
            k1 <- sum(tx_raw[valid_g1])
            n1_tot <- sum(gene_counts[valid_g1])
            k2 <- sum(tx_raw[valid_g2])
            n2_tot <- sum(gene_counts[valid_g2])

            mat <- matrix(
                c(
                    round(k1), round(max(0, n1_tot - k1)),
                    round(k2), round(max(0, n2_tot - k2))
                ),
                nrow = 2, byrow = TRUE,
                dimnames = list(c("Group1", "Group2"), c("Target_Tx", "Other_Tx"))
            )

            ft <- stats::fisher.test(mat)
            test_stat <- unname(ft$estimate)
            p_val <- unname(ft$p.value)
        } else {
            res <- if (method == "KS") {
                twosamples::ks_test(u1, u2, nboots = nboots)
            } else {
                twosamples::ad_test(u1, u2, nboots = nboots)
            }
            test_stat <- unname(res[1])
            p_val <- unname(res[2])
        }

        result <- data.frame(
            transcript_id = transcript_id,
            gene_id = gene_id,
            method = method,
            statistic = test_stat,
            p_value = p_val,
            n1 = length(u1),
            n2 = length(u2),
            mean_isoform_usage1 = mean(u1),
            mean_isoform_usage2 = mean(u2),
            delta_mean = mean(u1) - mean(u2),
            stringsAsFactors = FALSE
        )

        return(result)

    }
)


# ========================================================================
# CalculateDiffIUAll() function to test differential isoform usage between two groups of cells
# for all isoforms; option to run parallely to speed it up (recommended)
# ========================================================================

setMethod("CalculateDiffIUAll", "MatisseObject",
    function(object,
             group1,
             group2,
             mode = c("cell_type", "cluster", "ids"),
             method = c("KS", "AD", "Fisher"),
             min_gene_count = 5L,
             min_cells = 10L,
             celltype_col, 
             cluster_col = "seurat_clusters",
             nboots = 5000L,
             skip_single_isoform = TRUE,
             ncores = 1L,
             verbose = TRUE,
             ...) {

        if (object@input.mode != "transcript") {
            rlang::abort("CalculateDiffIUAll() is only applicable for MatisseObjects created in 'transcript' mode.")
        }
        
        mode <- match.arg(mode)
        method <- match.arg(method)

        if (method != "Fisher") {
            test_fn <- if (method == "KS") twosamples::ks_test else twosamples::ad_test
        }

        seu <- object@seurat
        cells <- colnames(seu)

        iu_assay <- .get_assay_safe(seu, "isoform_usage")
        if (is.null(iu_assay)) {
            rlang::abort("No 'isoform_usage' assay found. Run CalculateIU() first.")
        }
        gene_assay <- .get_assay_safe(seu, "gene")
        if (is.null(gene_assay)) {
            rlang::abort("No 'gene' assay found. Provide gene_counts via CreateMatisseObject().")
        }

        usage <- .get_assay_layer(iu_assay, "data")
        gc <- .get_assay_layer(gene_assay, "data")

        # function to define the two groups of cells
        get_group <- function(x) {
            if (mode == "ids") {
                missing <- setdiff(x, cells)
                if (length(missing) > 0L) {
                    rlang::warn(paste0(length(missing), " cell ID(s) not found in the object and were ignored."))
                }
                return(intersect(x, cells))
            }
            if (mode == "cell_type") {
                col <- celltype_col
            } else {
                col <- cluster_col
            }
            if (!col %in% colnames(seu@meta.data)) {
                rlang::abort(paste0("Metadata column '", col, "' not found."))
            }
            vals <- as.character(seu@meta.data[[col]])
            if (!all(as.character(x) %in% vals)) {
                missing_vals <- setdiff(as.character(x), vals)
                rlang::abort(paste0("Not found in '", col, "': ", paste(missing_vals, collapse = ", ")))
            }
            cells[vals %in% as.character(x)]
        }

        g1 <- get_group(group1)
        g2 <- get_group(group2)
        shared_cells <- intersect(g1, g2)
        if (length(shared_cells) > 0L) {
            rlang::warn(paste0("The two groups share ", length(shared_cells), " cell(s)."))
        }

        mart_filtered <- biomart[
            !is.na(biomart$external_gene_name) & biomart$external_gene_name != "",
            c("ensembl_transcript_id", "external_gene_name"),
            drop = FALSE
        ]

        tx_all <- intersect(mart_filtered$ensembl_transcript_id, rownames(usage))
        
        parent_gene <- mart_filtered$external_gene_name[match(tx_all, mart_filtered$ensembl_transcript_id)]

        # Fallback to @misc$tx2gene (e.g., for simulated data with synthetic IDs like TX1/G1)
        if (length(tx_all) == 0L && !is.null(seu@misc$tx2gene)) {
            tx_all <- intersect(names(seu@misc$tx2gene), rownames(usage))
            parent_gene <- unname(seu@misc$tx2gene[tx_all])
        }

        # Keep only transcripts whose parent gene is in the gene assay
        tx_all <- tx_all[parent_gene %in% rownames(gc)]
        parent_gene <- parent_gene[parent_gene %in% rownames(gc)]

        if (length(tx_all) == 0L) {
            rlang::abort("No overlapping transcripts found between 'isoform_usage', 'gene', and biomart.")
        }

        # Boolean mask of whether parent gene has at least min_gene_count counts
        P1 <- gc[, g1, drop = FALSE] >= min_gene_count
        P2 <- gc[, g2, drop = FALSE] >= min_gene_count

        # Filter genes based on the min_cells threshold
        # we filter at the gene level because isoform coverage is a subset of gene coverage
        # if we have genes that have good coverage but low isoform coverage, that might be relevant biology
        n1_gene <- Matrix::rowSums(P1)
        n2_gene <- Matrix::rowSums(P2)
        ok <- n1_gene[parent_gene] >= min_cells & n2_gene[parent_gene] >= min_cells

        # not really meaningful to test DIU for genes with only one isoform
        if (skip_single_isoform) {
            ok <- ok & as.vector(table(parent_gene)[parent_gene]) > 1L
        }

        tx_run <- tx_all[ok]
        gene_run <- parent_gene[ok]

        if (verbose) {
            cli::cli_alert_info(paste0(
                "{length(tx_run)} / {length(tx_all)} transcripts pass pre-filtering ",
                "(>= {min_cells} cells with gene count >= {min_gene_count} per group)."
            ))
        }
        if (length(tx_run) == 0L) {
            return(NULL)
        }

        # Transpose so each transcript is a column in the sparse matrix
        U1t <- Matrix::t(usage[tx_run, g1, drop = FALSE]) # usage for group 1
        U2t <- Matrix::t(usage[tx_run, g2, drop = FALSE]) # usage for group 2
        P1t <- Matrix::t(P1[gene_run, , drop = FALSE]) # boolean mask for group 1 based on gene coverage
        P2t <- Matrix::t(P2[gene_run, , drop = FALSE]) # boolean mask for group 2 based on gene coverage

        # For Fisher, extract raw transcript counts from the "isoform" assay
        if (method == "Fisher") {
            iso_assay <- .get_assay_safe(seu, "isoform")
            if (is.null(iso_assay)) {
                rlang::abort("No 'isoform' assay found. Required for Fisher's exact test.")
            }
            raw_counts <- .get_assay_layer(iso_assay, "counts")
            C1t <- Matrix::t(raw_counts[tx_run, g1, drop = FALSE]) # isoform counts for group 1
            C2t <- Matrix::t(raw_counts[tx_run, g2, drop = FALSE]) # isoform counts for group 2
            GC1t <- Matrix::t(gc[gene_run, g1, drop = FALSE]) # gene counts for group 1
            GC2t <- Matrix::t(gc[gene_run, g2, drop = FALSE]) # gene counts for group 2
            
            rm(raw_counts)
        }
        rm(usage, gc, P1, P2)

        # function for running the DIU test for a single transcript (column j) and then we call it in parallel for all transcripts
        run_one <- function(j) {
            mask1 <- as.logical(P1t[, j])
            mask2 <- as.logical(P2t[, j])

            u1 <- as.numeric(U1t[, j])[mask1]
            u2 <- as.numeric(U2t[, j])[mask2]

            if (length(unique(c(u1, u2))) < 2L) {
                return(NULL)
            }

            if (method == "Fisher") {

                # need integer, pseudobulk counts for Fisher's exact
                k1 <- round(sum(as.numeric(C1t[, j])[mask1]))
                n1_tot <- round(sum(as.numeric(GC1t[, j])[mask1]))
                k2 <- round(sum(as.numeric(C2t[, j])[mask2]))
                n2_tot <- round(sum(as.numeric(GC2t[, j])[mask2]))

                # Fisher's exact test contingency matrix
                mat <- matrix(
                    c(k1, max(0, n1_tot - k1),
                      k2, max(0, n2_tot - k2)),
                    nrow = 2, byrow = TRUE
                )

                ft <- tryCatch(stats::fisher.test(mat), error = function(e) NULL)
                if (is.null(ft)) {
                    return(NULL)
                }

                stat_val <- as.numeric(ft$estimate)
                pval_val <- as.numeric(ft$p.value)

            } else {
                test_r <- tryCatch(unname(test_fn(u1, u2, nboots = nboots)), error = function(e) NULL)
                if (is.null(test_r)) {
                    return(NULL)
                }

                stat_val <- as.numeric(test_r[1])
                pval_val <- as.numeric(test_r[2])
            }

            c(
                j = j,
                statistic = stat_val,
                p_value = pval_val,
                n1 = length(u1),
                n2 = length(u2),
                mean_isoform_usage1 = mean(u1),
                mean_isoform_usage2 = mean(u2)
            )

        }

        # if ncores > 1, run in parallel using mclapply, otherwise use lapply and run sequentially
        idx <- seq_along(tx_run)
        out <- if (ncores > 1L) {
            parallel::mclapply(idx, run_one, mc.cores = ncores)
        } else {
            lapply(idx, run_one)
        }

        # combine all results
        out <- do.call(rbind, out[!vapply(out, is.null, logical(1))])
        if (is.null(out) || nrow(out) == 0L) {
            return(NULL)
        }

        res <- data.frame(
            transcript_id = tx_run[out[, "j"]],
            gene_id = gene_run[out[, "j"]],
            method = method,
            statistic = out[, "statistic"],
            p_value = out[, "p_value"],
            n1 = out[, "n1"],
            n2 = out[, "n2"],
            mean_isoform_usage1 = out[, "mean_isoform_usage1"],
            mean_isoform_usage2 = out[, "mean_isoform_usage2"],
            delta_mean = out[, "mean_isoform_usage1"] - out[, "mean_isoform_usage2"],
            stringsAsFactors = FALSE,
            row.names = NULL
        )

        res$p_adj <- stats::p.adjust(res$p_value, method = "BH")
        res <- res[order(res$p_adj, -abs(res$delta_mean)), , drop = FALSE]

        return(res)
    }
)
