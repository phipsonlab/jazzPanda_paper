# R1-M1, step 1: spatial vectors for Xenium human breast cancer replicate 1
# (sample1) only. Same steps as scripts/main/mg_xenium_human_breast_cancer.R
# (lines 27-35 data and filter, 159-183 vectors and background), restricted to
# sample1, plus per-probe negative-control vectors and a cell-level reference.
#
# Run from the repo root:
#   JAZZPANDA_DATA=<folder holding Xenium_human_breast_samples/> \
#     Rscript revision/R1-M1/R1-M1_01_build_rep1_vectors.R

suppressPackageStartupMessages({
    library(jazzPanda)
    library(data.table)
    library(Seurat)
    library(here)
})
source(here::here("scripts", "utils.R"))   # get_xenium_data()

data_root <- Sys.getenv("JAZZPANDA_DATA")
if (data_root == "") stop("Set JAZZPANDA_DATA to the folder that holds Xenium_human_breast_samples/")
sp_dir <- file.path(data_root, "Xenium_human_breast_samples")
pub_dir <- here::here("data", "dataset_computational_complexity")
out_dir <- here::here("revision", "R1-M1", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
grid_length <- 40   # published: mg_xenium_human_breast_cancer.R line 162

sp1 <- get_xenium_data(paste0(file.path(sp_dir, "Xenium_hbreast_sample1"), "/"),
                       mtx_name = "cell_feature_matrix",
                       trans_name = "transcripts.csv.gz",
                       cells_name = "cells.csv.gz")
trans <- sp1$trans_info
trans <- trans[trans$qv >= 20 & trans$cell_id != -1 &
                   !(trans$cell_id %in% sp1$zero_cells), ]

# published cell labels and gene list, sample1 only
clusters <- readRDS(file.path(pub_dir, "xenium_hbreast_clusters.Rds"))
clusters <- clusters[clusters$sample == "sample1", ]
stored <- readRDS(file.path(pub_dir, "xenium_hbreast_sq40_vector_lst.Rds"))
genes <- colnames(stored$gene_mt)

# published background sets are the names shared by both samples (lines 176-183)
f2 <- fread(file.path(sp_dir, "Xenium_hbreast_sample2", "cell_feature_matrix",
                      "features.tsv.gz"), header = FALSE)
probe <- intersect(sp1$probe, f2$V2[f2$V3 == "Negative Control Probe"])
codeword <- intersect(sp1$codeword, f2$V2[f2$V3 == "Negative Control Codeword"])

x <- list(sample1 = trans)
bins <- c(grid_length, grid_length)
vec <- get_vectors(x = x, sample_names = "sample1", cluster_info = clusters,
                   bin_type = "square", bin_param = bins, test_genes = genes,
                   n_cores = 4)
background <- create_genesets(x = x, sample_names = "sample1",
                              name_lst = list(probe = probe, codeword = codeword),
                              bin_type = "square", bin_param = bins,
                              cluster_info = NULL)
# one vector per negative-control probe: real-data null "genes" for step 2
nc_mt <- get_vectors(x = x, sample_names = "sample1", cluster_info = clusters,
                     bin_type = "square", bin_param = bins,
                     test_genes = c(probe, codeword), n_cores = 4)$gene_mt

# reproduce the published vectors: rows 1:1600 of the stored two-sample list
cl_names <- paste0("c", 1:9)
stopifnot(setequal(colnames(vec$cluster_mt), cl_names))
repro_check <- c(
    gene_mt_max_abs_diff = max(abs(vec$gene_mt[, genes] - stored$gene_mt[1:1600, genes])),
    cluster_mt_max_abs_diff = max(abs(vec$cluster_mt[, cl_names] -
                                          stored$cluster_mt[1:1600, cl_names])))
print(repro_check)

# cell-level reference: mean count per cell of each gene in each cluster
cm <- sp1$cm[genes, ]
cell_cl <- clusters$cluster[match(colnames(cm), sub("_1$", "", clusters$cells))]
cell_mean <- sapply(split(seq_along(cell_cl), cell_cl),
                    function(i) rowMeans(cm[, i, drop = FALSE]))

saveRDS(list(gene_mt = as.matrix(vec$gene_mt[, genes]),
             cluster_mt = as.matrix(vec$cluster_mt[, cl_names]),
             background = as.matrix(background), nc_mt = as.matrix(nc_mt),
             cell_mean = cell_mean[, cl_names], probe = probe,
             codeword = codeword, repro_check = repro_check),
        file.path(out_dir, "R1-M1_rep1_vectors.Rds"))
writeLines(capture.output(sessionInfo()),
           file.path(out_dir, "R1-M1_01_sessionInfo.txt"))
