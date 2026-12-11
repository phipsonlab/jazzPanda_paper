library(jazzPanda)
library(here)
library(patchwork)
library(ggplot2)
library(dplyr)
source(here("scripts/utils.R"))
data_nm  <- "cosmx_hlc"
# load geenrated data
cluster_info = readRDS(here(data_path,paste0(data_nm, "_clusters.Rds")))
colnames(cluster_info)[colnames(cluster_info) == "anno"] <- "anno_name"

cluster_names = c("tumor_1","tumor_2","Macrophages",
                  "T", "Periportal.LSECs","Stellate.cells",
                  "B","Central.venous.LSECs","Cholangiocytes",
                  "Hep","Portal.endothelial.cells","NK.like.cells",
                  "Erthyroid.cells")

cluster_info$cluster = factor(cluster_info$cluster,
                              levels=cluster_names)

cluster_info$anno_name = factor(cluster_info$anno_name,
                                levels=cluster_names)
cluster_info = cluster_info[order(cluster_info$anno_name), ]
sv_lst = readRDS(here(data_path,paste0(data_nm, "_sq40_vector_lst.Rds")))
nc_vectors = readRDS(here("revision", "R1-M1", "results", "R1-M1_background_cosmx_hlc.Rds"))


sim_dir <- here("revision", "R1-M3", "cosmx_hlc_simulation_TP")
sim_files <- list.files(sim_dir, pattern = "_simulated_coords\\.Rds$", full.names = TRUE)


sim_coords <- bind_rows(lapply(sim_files, function(f) {
    nm <- sub("_simulated_coords\\.Rds$", "", basename(f))
    d <- readRDS(f)
    d$gene <- sub("_.*$", "", nm)
    d$cluster <- sub("_?s[0-9]+$", "", sub("^[^_]+_", "", nm))
    d$seed <- as.integer(sub("^.*s", "", nm))
    d
}))



fig_dir <- here("revision", "R1-M3", "cosmx_hlc_simulation_TP_figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

w_x <- range(cluster_info$x)
w_y <- range(cluster_info$y)
plot_theme <- theme_bw() +
    theme(panel.grid = element_blank(), axis.title = element_blank())

plot_sim_gene <- function(gene_i, bins = 200) {
    sim_i <- sim_coords[sim_coords$gene == gene_i, ]
    cl_i <- sim_i$cluster[1]
    cells_i <- cluster_info[cluster_info$anno_name == cl_i, ]
    
    # left: cells of the target cluster
    p_cells <- ggplot(cells_i, aes(x, y)) +
        geom_point(size = 0.05, alpha = 0.5, colour = "black") +
        coord_fixed(xlim = w_x, ylim = w_y, expand = FALSE) +
        labs(title = paste0(cl_i, " cells (n = ", nrow(cells_i), ")")) +
        plot_theme
    
    # right: simulated transcripts counted in a 40 x 40 grid
    p_sim <- ggplot(sim_i, aes(x, y)) +
        geom_bin2d(bins = bins) +
        scale_fill_viridis_c(option = "magma", trans = "log10",
                             name = "transcripts\nper tile") +
        coord_fixed(xlim = w_x, ylim = w_y, expand = FALSE) +
        labs(title = paste0(gene_i, " simulated (n = ", nrow(sim_i), ")")) +
        plot_theme
    
    p_cells + p_sim
}

for (gene_i in unique(sim_coords$gene)) {
    p <- plot_sim_gene(gene_i)
    print(p)
    ggsave(file.path(fig_dir, paste0(gene_i, "_simulated_density.jpg")), p,
           width = 12, height = 6 * diff(w_y) / diff(w_x) + 0.8, dpi = 300)
}
sim_coords$feature_name = sim_coords$gene
grid_length=40
tested_genes = unique(sim_coords$gene)
sv_simualted = get_vectors(x= list("cancer" = sim_coords),
                                sample_names = "cancer",
                                cluster_info = cluster_info,
                                bin_type="square",
                                bin_param=c(grid_length, grid_length), 
                                test_genes = tested_genes,
                                n_cores =5)
saveRDS(sv_simualted, 
        file.path(sim_dir,"cosmx_hlc_simulation_TP_sv.Rds"))

set.seed(989)
jazzPanda_res_lst = lasso_markers(gene_mt=sv_simualted$gene_mt,
                                  cluster_mt = sv_simualted$cluster_mt,
                                  sample_names=c("cancer"),
                                  keep_positive=TRUE, 
                                  background=nc_vectors$background,
                                  n_fold = 10)
saveRDS(jazzPanda_res_lst, 
        file.path(sim_dir,"cosmx_hlc_simulation_TP_jazzPanda.Rds"))

gene_cluster=sim_coords[!duplicated(sim_coords$gene), c("gene", "cluster")]
colnames(gene_cluster) = c("gene", "source_cluster")
top_df = merge(jazzPanda_res_lst$top_result, gene_cluster, by="gene")
