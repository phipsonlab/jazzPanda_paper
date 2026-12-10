library(ggplot2)
library(ggpubr)
library(ggrepel)
library(gridExtra)
library(matrixStats)
library(patchwork)
library(pheatmap)
library(Seurat)
library(RColorBrewer)
library(reshape2)
library(jazzPanda)
library(tidyr)
library(dplyr)
library(corrplot)
library(ComplexUpset)
library(spatstat)
library(data.table)
library(purrr)
library(here)



# Run from the repo root:
#   sbatch revision/R1-M3/R1-M3_01_TP_simulation.sh
# Output: revision/R1-M3/cosmx_hlc_simulation_TP/ (simulated coordinates)
#         revision/R1-M3/cosmx_hlc_simulation_TP_figures/ (plots)

# load data
data_root = Sys.getenv("JAZZPANDA_DATA")
if (data_root == "") stop("Set JAZZPANDA_DATA to the jazzPanda_paper_dataset folder")
seu=readRDS(file.path(data_root, "CosMx_normal_and_diseased_liver_samples",
                      "LiverDataReleaseSeurat_newUMAP.RDS"))
# local cell metadata
metadata=as.data.frame(seu@meta.data)
cat("Number of cells in cancer and normal samples: ",nrow(metadata))
## remove low quality cells
qc_cols=c("qcFlagsRNACounts", "qcFlagsCellCounts", "qcFlagsCellPropNeg",
             "qcFlagsCellComplex", "qcFlagsCellArea","qcFlagsFOV")
metadata=metadata[!apply(metadata[, qc_cols], 1, function(x) any(x == "Fail")), ]
cat("Total number of cells remaining after removing low quality cells: ", nrow(metadata))

cell_info_cols = c("x_FOV_px", "y_FOV_px", "x_slide_mm", "y_slide_mm",
                   "nCount_negprobes","nFeature_negprobes","nCount_falsecode",
                   "nFeature_falsecode","slide_ID_numeric", "Run_Tissue_name",
                   "fov","cellType","niche", "cell_id")
cellCoords=metadata[, cell_info_cols]
px_to_mm=function(data){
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

# number of cells per fov
# all fovs contain at least 2 cells
fov_summary = as.data.frame(table(cellCoords[cellCoords$slide_ID_numeric==2,"fov"]))

# keep cancer tissue only
liver_cancer = cellCoords[cellCoords$slide_ID_numeric==2 ,]

# caculate the slope and intercept parameters for each fov
parm_df = px_to_mm(liver_cancer)

# convert px to mm for each cell based on the calculated params
liver_cancer=liver_cancer %>%
    left_join(parm_df, by = 'fov') %>%
    mutate(
        x_mm = x_FOV_px * x_slope + x_intcp,
        y_mm = y_FOV_px * y_slope + y_intcp
    ) %>%
    select(-x_slope, -y_slope, -x_intcp, -y_intcp)


## load transcript coordinates
gc(reset = TRUE)
load_tr_imem=sum(gc()[, "(Mb)"])
transcriptCoords <-seu@misc$transcriptCoords

all_transcripts_cancer=transcriptCoords[transcriptCoords$slideID == 2,]
# remove transctipt dfetections for low quality cells
all_transcripts_cancer=all_transcripts_cancer[all_transcripts_cancer$cell_id %in% liver_cancer$cell_id, ]
rm(transcriptCoords)

load_tr_fmem=sum(gc()[, "(Mb)"])
load_tr_dmem=load_tr_fmem - load_tr_imem
ncells_tr = length(unique(all_transcripts_cancer$cell_id))
cat("loading transcript coordinates data for",1000,
    "genes and", ncells_tr,"cells took",
    round(load_tr_dmem / (1024),5), "GB memory")

all_transcripts_cancer=all_transcripts_cancer %>%
    left_join(parm_df, by = 'fov') %>%
    mutate(
        x_mm = x_FOV_px * x_slope + x_intcp,
        y_mm = y_FOV_px * y_slope + y_intcp
    ) %>%
    select(-x_slope, -y_slope, -x_intcp, -y_intcp)

all_transcripts_cancer$x = all_transcripts_cancer$x_mm
all_transcripts_cancer$y = all_transcripts_cancer$y_mm
all_transcripts_cancer$feature_name = all_transcripts_cancer$target
# table(is.na(all_transcripts_cancer$x))

# refine clustering
selected_cols = c("x_FOV_px", "y_FOV_px","x_slide_mm", "y_slide_mm", "slide_ID_numeric", "Run_Tissue_name", "fov","cellType","niche" )
clusters_info = cellCoords[cellCoords$slide_ID_numeric=="2" & (row.names(cellCoords) %in% row.names(metadata)),selected_cols ]

colnames(clusters_info) =c("x_FOV_px","y_FOV_px" , "x", "y", 
                           "slide_ID_numeric", "Run_Tissue_name", "fov",
                           "cellTypes","niche")
clusters_info$cluster = as.character(clusters_info$cellTypes)
clusters_info[clusters_info$cellTypes %in% c("Antibody.secreting.B.cells", "Mature.B.cells"),"cluster"] = "B"
clusters_info[clusters_info$cellTypes %in% c("CD3+.alpha.beta.T.cells", "gamma.delta.T.cells.1"),"cluster"] = "T"
clusters_info[clusters_info$cellTypes %in% c("Non.inflammatory.macrophages", "Inflammatory.macrophages"),"cluster"] = "Macrophages"
ig_clusters = c("NotDet")

clusters_info = clusters_info[clusters_info$cluster != "NotDet",]
colnames(clusters_info)[10] = "anno"
clusters_info$anno = factor(clusters_info$anno,
                            levels=c("tumor_1","tumor_2","Macrophages","T",
                                     "Periportal.LSECs","Stellate.cells","B",
                                     "Central.venous.LSECs","Cholangiocytes","Hep",
                                     "Portal.endothelial.cells",
                                     "NK.like.cells","Erthyroid.cells"))
# same labels as the published result (mg_cosmx_human_liver_cancer.R line 144),
# so that the clusters in mg_df below match clusters_info$cluster
clusters_info$cluster = clusters_info$anno
clusters_info$cell_id = row.names(clusters_info)

clusters_info$sample = "cancer"
# dim = 332873     11
clusters_info = clusters_info[!duplicated(clusters_info[,c("x","y")]),]
clusters_info$x = clusters_info$x * 1000
clusters_info$y = clusters_info$y * 1000
# dim = 460164 12
# duplicated 3169 rows

#counts_cancer_sample = counts_cancer_sample[, clusters_info$cell_id]

hl_cancer = all_transcripts_cancer[,c("x","y","feature_name")]
all_genes = row.names(seu[["RNA"]]@counts)
rm(all_transcripts_cancer, seu)
hl_cancer$x = hl_cancer$x * 1000
hl_cancer$y = hl_cancer$y * 1000

## load negative control coordinates
### negprobes

negprobes_coords=hl_cancer[grepl("^NegPrb", hl_cancer$feature_name), ]

### falsecode
falsecode_coords=hl_cancer[grepl("^FalseCode", hl_cancer$feature_name), ]

# template starts here

grid_length= 20
sim_length = 100

################ negative control background
falsecode_coords$sample = "cancer"
negprobes_coords$sample = "cancer"
kpt_cols = c("x","y","feature_name","sample")
nc_dff = as.data.frame(rbind(falsecode_coords[,kpt_cols],
                             negprobes_coords[,kpt_cols]))
falsecode_names = unique(falsecode_coords$feature_name)
negprobe_names = unique(negprobes_coords$feature_name)


################
args=commandArgs(trailingOnly = TRUE)
task_id=as.integer(args[1])
x_rng=range(hl_cancer$x, na.rm = TRUE)
y_rng=range(hl_cancer$y, na.rm = TRUE)
w_x=c(floor(x_rng[1]), ceiling(x_rng[2]))
w_y=c(floor(y_rng[1]), ceiling(y_rng[2]))
W=owin(w_x, w_y)
# plot size follows the shape of the tissue window
pdf_width = 6
pdf_height = pdf_width * diff(w_y) / diff(w_x)




# load the jazzPanda-glm result (CosMx human liver cancer)
res_lst <- readRDS(here("data", "dataset_computational_complexity",
                        "cosmx_hlc_jazzPanda_res_lst.Rds"))

# up to 10 marker genes per cluster, ranked by coefficient
mg_df <- get_top_mg(res_lst, coef_cutoff = 0.05) %>%
    filter(top_cluster != "NoSig") %>%
    group_by(top_cluster) %>%
    slice_max(glm_coef, n = 10, with_ties = FALSE) %>%
    mutate(rank = row_number()) %>%
    ungroup() %>%
    select(cluster = top_cluster, rank, gene, glm_coef, pearson) %>%
    as.data.frame()
set.seed(989)
global_seed_lst = sample(1:999999, size=nrow(mg_df),replace = FALSE)



sim_one_marker=function(clusters_info, target_cluster, sim_td,
                       p_in = 0.8, size = 1, size_bg=100, sd = 3) {
    
    
    cl=clusters_info[clusters_info$cluster == target_cluster, ]
    
    # simulate cluster cells = 80% negative binomial count per cluster cell
    n_in=rnbinom(nrow(cl), size = size, mu = p_in * sim_td / nrow(cl))
    simulated_counts_in =rep(seq_len(nrow(cl)), n_in)
    # placed randomly near its centroid
    inside=data.frame(x = cl$x[simulated_counts_in] + rnorm(length(simulated_counts_in), sd = sd),
                     y = cl$y[simulated_counts_in] + rnorm(length(simulated_counts_in), sd = sd),
                     where = rep("within_cluster", length(simulated_counts_in)))
    
    # simulate remaining 20% = negative binomial count per cell of the other
    # clusters, placed randomly near the real centroid of that cell
    other=clusters_info[clusters_info$cluster != target_cluster, ]
    n_out=rnbinom(nrow(other), size = size_bg, mu = (1 - p_in) * sim_td / nrow(other))
    simulated_counts_out=rep(seq_len(nrow(other)), n_out)
    outside <- data.frame(x = other$x[simulated_counts_out] + rnorm(length(simulated_counts_out), sd = sd),
                          y = other$y[simulated_counts_out] + rnorm(length(simulated_counts_out), sd = sd),
                          where = rep("outside_cluster", length(simulated_counts_out)))
    
    rbind(inside, outside)
}

## Output folder
out_dir <- here("revision", "R1-M3", "cosmx_hlc_simulation_TP")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
## Figure folder
fig_dir <- here("revision", "R1-M3", "cosmx_hlc_simulation_TP_figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
setwd(out_dir)

for (i in seq_len(nrow(mg_df))){
    gene_i = mg_df$gene[i]
    set.seed(global_seed_lst[i])
    sim_td = nrow(hl_cancer[hl_cancer$feature_name == gene_i,])
    target_cluster=mg_df[mg_df$gene==gene_i, "cluster"]
    simualted_coord=sim_one_marker(clusters_info=clusters_info, 
                                   target_cluster=target_cluster,
                                   sim_td = sim_td)
    saveRDS(simualted_coord, 
            paste0(gene_i,"_",target_cluster,"_s", global_seed_lst[i], "_simulated_coords.Rds"))
    
    p = ggplot(simualted_coord, aes(x = x, y = y, colour = where)) +
        geom_point(size = 0.1, alpha = 0.6) +
        scale_colour_manual(values = c(within_cluster = "red",
                                       outside_cluster = "grey50")) +
        coord_fixed(xlim = w_x, ylim = w_y, expand = FALSE) +
        guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1))) +
        labs(title = paste0(gene_i, " (", target_cluster, "), n = ", nrow(simualted_coord)),
             x = "x (µm)", y = "y (µm)", colour = NULL) +
        theme_bw() +
        theme(panel.grid = element_blank())
    
    ggsave(file.path(fig_dir, paste0(gene_i, "_simulated_coords.jpg")), p,
           width = pdf_width + 1.5, height = pdf_height + 0.8, dpi = 300)
}

