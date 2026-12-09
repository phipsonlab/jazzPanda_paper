# R1-M1, step 3 (cluster): rebuild the background (negative-control) vectors
# for the three one-sample datasets. The published scripts built them but did
# not keep them. Steps are copied from:
#   scripts/main/mg_cosmx_human_healthy_liver.R     lines 13-118, 175-189
#   scripts/main/mg_cosmx_human_liver_cancer.R      lines 13-121, 193-207
#   scripts/main/mg_merscope_human_breast_cancer.R  lines 80-90, 109-120
#
# Submit from the repo root:
#   sbatch revision/R1-M1/R1-M1_03_build_background_vectors.sh
#
# Writes revision/R1-M1/results/R1-M1_background_<dataset>.Rds, each a list:
#   background  bins x control families, as passed to lasso_markers()
#   nc_mt       bins x individual control probes (same bins as background)
#   counts      detections per control probe

suppressPackageStartupMessages({
    library(jazzPanda)
    library(Seurat)
    library(data.table)
    library(here)
})

data_root <- Sys.getenv("JAZZPANDA_DATA")
if (data_root == "") stop("Set JAZZPANDA_DATA to the jazzPanda_paper_dataset folder")
pub_dir <- here::here("data", "dataset_computational_complexity")
out_dir <- here::here("revision", "R1-M1", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Bin the control detections twice over the same window: once pooled by family
# (the published background) and once per probe. Checks the bin count against
# the published gene vectors, then saves.
build_and_save <- function(dataset, nc_coords, sample_name, name_lst, grid_length,
                           vector_file) {
    make <- function(sets, d) as.matrix(create_genesets(
        x = setNames(list(d), sample_name), sample_names = sample_name,
        name_lst = sets, bin_type = "square",
        bin_param = c(grid_length, grid_length), cluster_info = NULL))
    # nc_coords and name_lst are passed in the form the published script used.
    # create_genesets() picks columns by position when a name set is a factor,
    # so the per-probe vectors use character names and the pooled background is
    # compared with their sums.
    background <- make(name_lst, nc_coords)
    chr <- nc_coords
    chr$feature_name <- as.character(chr$feature_name)
    probes <- sort(unique(chr$feature_name))
    nc_mt <- make(setNames(as.list(probes), probes), chr)
    n_bins <- nrow(readRDS(file.path(pub_dir, vector_file))$gene_mt)
    stopifnot(nrow(background) == n_bins, nrow(nc_mt) == n_bins)
    pooled_ok <- vapply(names(name_lst), function(f) all(background[, f] ==
        rowSums(nc_mt[, as.character(unique(name_lst[[f]])), drop = FALSE])), TRUE)
    cat(dataset, ": bins", n_bins, "| probes", length(probes),
        "| feature_name class", class(nc_coords$feature_name),
        "| detections per family", colSums(background),
        "| background equals summed per-probe vectors:", pooled_ok, "\n")
    saveRDS(list(background = background, nc_mt = nc_mt,
                 counts = table(nc_coords$feature_name)),
            file.path(out_dir, paste0("R1-M1_background_", dataset, ".Rds")))
    invisible(background)
}

###############################################################################
# CosMx healthy liver (slide 1) and liver cancer (slide 2)

# copied unchanged from the published CosMx scripts (lines 43-66)
px_to_mm <- function(data){
    all_fv = unique(data$fov)
    parm_df = as.data.frame(matrix(0, ncol=5, nrow=length(all_fv)))
    colnames(parm_df) = c("fov","y_slope","y_intcp","x_slope","x_intcp")
    parm_df$fov = all_fv
    for (fv in all_fv){
        curr_fov = data[data$fov == fv, ]
        curr_fov = curr_fov[order(curr_fov$x_FOV_px), ]
        curr_fov = curr_fov[c(1, nrow(curr_fov)), ]
        curr_fov = curr_fov[c(1,2),c("y_slide_mm","x_slide_mm","y_FOV_px","x_FOV_px") ]
        # mm to px for y
        y_slope = (curr_fov[2,"y_slide_mm"] - curr_fov[1,"y_slide_mm"]) / (curr_fov[2,"y_FOV_px"] - curr_fov[1,"y_FOV_px"])
        y_intcp = curr_fov[2,"y_slide_mm"]- (y_slope*curr_fov[2,"y_FOV_px"])
        # mm to px for x
        x_slope = (curr_fov[2,"x_slide_mm"] - curr_fov[1,"x_slide_mm"]) / (curr_fov[2,"x_FOV_px"] - curr_fov[1,"x_FOV_px"])
        x_intcp = curr_fov[2,"x_slide_mm"]- (x_slope*curr_fov[2,"x_FOV_px"])
        parm_df[parm_df$fov==fv,"y_slope"] = y_slope
        parm_df[parm_df$fov==fv,"y_intcp"] = y_intcp
        parm_df[parm_df$fov==fv,"x_slope"] = x_slope
        parm_df[parm_df$fov==fv,"x_intcp"] = x_intcp
    }
    return (parm_df)
}

seu <- readRDS(file.path(data_root, "CosMx_normal_and_diseased_liver_samples",
                         "LiverDataReleaseSeurat_newUMAP.RDS"))
metadata <- as.data.frame(seu@meta.data)
qc_cols <- c("qcFlagsRNACounts", "qcFlagsCellCounts", "qcFlagsCellPropNeg",
             "qcFlagsCellComplex", "qcFlagsCellArea","qcFlagsFOV")
metadata <- metadata[!apply(metadata[, qc_cols], 1, function(x) any(x == "Fail")), ]
# only the control detections are needed; the published code converts every
# transcript and then keeps these rows, which gives the same coordinates
tc <- seu@misc$transcriptCoords
tc <- as.data.frame(tc[grepl("^(NegPrb|FalseCode)", tc$target), ])
rm(seu); invisible(gc())

cosmx <- list(cosmx_hhliver = list(slide = 1, sample = "normal"),
              cosmx_hlc = list(slide = 2, sample = "cancer"))
for (dataset in names(cosmx)) {
    slide <- cosmx[[dataset]]$slide
    cells <- metadata[metadata$slide_ID_numeric == slide, ]
    parm_df <- px_to_mm(cells)
    tx <- tc[tc$slideID == slide & tc$cell_id %in% cells$cell_id, ]
    p <- parm_df[match(tx$fov, parm_df$fov), ]
    nc_coords <- data.frame(x = (tx$x_FOV_px * p$x_slope + p$x_intcp) * 1000,
                            y = (tx$y_FOV_px * p$y_slope + p$y_intcp) * 1000,
                            feature_name = tx$target,
                            sample = cosmx[[dataset]]$sample)
    nm <- unique(nc_coords$feature_name)
    build_and_save(dataset, nc_coords, cosmx[[dataset]]$sample,
                   list(falsecode = nm[grepl("^FalseCode", nm)],
                        negprobe = nm[grepl("^NegPrb", nm)]),
                   grid_length = 40,
                   vector_file = paste0(dataset, "_sq40_vector_lst.Rds"))
}
rm(tc, metadata); invisible(gc())

###############################################################################
# MERSCOPE human breast cancer

tr <- fread(file.path(data_root, "Merscope_human_breast_sample",
                      "merscope_hbc_detected_transcripts.csv"),
            select = c("global_x", "global_y", "gene"))
# published: controls are the detections whose gene is not a row of `se`;
# the published gene vectors have one column per row of `se`
real_genes <- colnames(readRDS(file.path(pub_dir, "merscope_hbreast_sq50_vector_lst.Rds"))$gene_mt)
tr$gene <- make.names(tr$gene)
tr <- tr[!(tr$gene %in% real_genes), ]
nc_coords <- data.frame(x = tr$global_x, y = tr$global_y,
                        feature_name = factor(tr$gene),   # published line 90
                        sample = "sample01")
cat("merscope_hbreast: control names not starting with Blank:",
    setdiff(unique(nc_coords$feature_name),
            grep("^Blank", nc_coords$feature_name, value = TRUE)), "\n")
bg <- build_and_save("merscope_hbreast", nc_coords, "sample01",
                     list(blanks = unique(nc_coords$feature_name)),
                     grid_length = 50,
                     vector_file = "merscope_hbreast_sq50_vector_lst.Rds")
# the published MERSCOPE script did save its background, next to the script
old <- here::here("scripts", "main", "nc_vectors.Rds")
if (file.exists(old))
    cat("merscope_hbreast: max abs difference from the published nc_vectors.Rds:",
        max(abs(bg - as.matrix(readRDS(old)))), "\n")

writeLines(capture.output(sessionInfo()),
           file.path(out_dir, "R1-M1_03_sessionInfo.txt"))
