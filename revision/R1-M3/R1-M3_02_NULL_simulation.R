library(jazzPanda)
library(Seurat)
library(data.table)
library(dplyr)
library(glmnet)
library(caret)
library(limma)
library(edgeR)
library(speckle)
library(peakRAM)

library(here)
library(patchwork)
library(ggplot2)
source(here("scripts/utils.R"))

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


hl_cancer = all_transcripts_cancer[,c("x","y","feature_name")]
all_genes = row.names(seu[["RNA"]]@counts)
rm(all_transcripts_cancer, seu)
hl_cancer$x = hl_cancer$x * 1000
hl_cancer$y = hl_cancer$y * 1000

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

seu = readRDS(here(data_path,paste0(data_nm, "_seu.Rds")))

grid_length = 40


N_REPEAT=1000
set.seed(989)
global_seed_lst = sample(1:999999, size=N_REPEAT,replace = FALSE)
all_genes = row.names(seu)

sim_dir <- here("revision", "R1-M3", "cosmx_hlc_simulation_NULL")
dir.create(sim_dir, recursive = TRUE, showWarnings = FALSE)

# Slurm array: each task runs N_PER_TASK of the N_REPEAT shuffles
task_id = as.integer(commandArgs(trailingOnly = TRUE)[1])
if (is.na(task_id)) stop("Give the Slurm array task ID as the first argument")
N_PER_TASK = 10
repeat_idx = ((task_id-1)*N_PER_TASK+1):(task_id*N_PER_TASK)

# limma input: the cell order is the same in every shuffle, so build it once
y <- DGEList(GetAssayData(seu, layer = "counts")[, cluster_info$cell_id])
y$genes <-row.names(seu)
logcounts <- speckle::normCounts(y,log=TRUE,prior.count=0.1)
rm(y)

for (i in repeat_idx){
    # skip a shuffle that is already saved, so a resubmitted task continues
    if (file.exists(file.path(sim_dir, paste0("s", global_seed_lst[i],"cosmx_hlc_perm_lst.Rds")))) next
    set.seed(global_seed_lst[i])
    curr_cluster = cluster_info
    message(format(Sys.time(), "%H:%M:%S"), " seed_idx=",i, " started")
    
    # shuffle the cluster labels 
    curr_cluster$cluster = sample(cluster_info$cluster, size = nrow(cluster_info),replace = FALSE)
    
    # get cluster vector for the shuffled cells for jazzPanda
    cluster_vector_simulated = get_vectors(x= NULL,
                               sample_names = "cancer",
                               cluster_info = curr_cluster,
                               bin_type="square",
                               bin_param=c(grid_length, grid_length), 
                               test_genes = all_genes,
                               n_cores =5)

    message(format(Sys.time(), "%H:%M:%S"), " jazzpanda-corr started")
    # jazzPanda-corr
    perm_p = compute_permp(x= list("cancer" = hl_cancer),
                           cluster_info=curr_cluster, 
                           perm.size=5000,
                           bin_type="square",
                           bin_param=c(grid_length,grid_length),
                           test_genes= all_genes,
                           correlation_method = "spearman", 
                           n_cores = 5,
                           correction_method="BH")
    message(format(Sys.time(), "%H:%M:%S"), " jazzpanda-corr completed")
    

    # jazzPanda-glm
    message(format(Sys.time(), "%H:%M:%S"), " jazzpanda-glm started")
    jazzPanda_res_lst = lasso_markers(gene_mt=sv_lst$gene_mt,
                                      cluster_mt = cluster_vector_simulated$cluster_mt,
                                      sample_names=c("cancer"),
                                      keep_positive=TRUE, 
                                      background=nc_vectors$background,
                                      n_fold = 10)
    message(format(Sys.time(), "%H:%M:%S"), " jazzpanda-glm completed")
    
    # limma
    message(format(Sys.time(), "%H:%M:%S"), " limma started")
    maxclust <- length(unique(curr_cluster$cluster))
    
    grp <- curr_cluster$cluster
    
    design <- model.matrix(~0+grp)
    colnames(design) <- levels(grp)
    
    mycont <- matrix(NA,ncol=length(levels(grp)),nrow=length(levels(grp)))
    rownames(mycont)<-colnames(mycont)<-levels(grp)
    diag(mycont)<-1
    mycont[upper.tri(mycont)]<- -1/(length(levels(factor(grp)))-1)
    mycont[lower.tri(mycont)]<- -1/(length(levels(factor(grp)))-1)
   
    fit <- lmFit(logcounts,design)
    fit.cont <- contrasts.fit(fit,contrasts=mycont)
    fit.cont <- eBayes(fit.cont,trend=TRUE,robust=TRUE)
    
    limma_dt<-decideTests(fit.cont)
    
    summary(limma_dt)
    message(format(Sys.time(), "%H:%M:%S"), " limma completed")
    
    # WRST
    message(format(Sys.time(), "%H:%M:%S"), " WRST started")
    Idents(seu) = curr_cluster[match(colnames(seu), 
                                      curr_cluster$cell_id),"cluster"]
    seu_markers <- FindAllMarkers(seu, only.pos = TRUE, logfc.threshold = 0)
    message(format(Sys.time(), "%H:%M:%S"), " WRST completed")
    
    saveRDS(fit.cont, 
            file.path(sim_dir, paste0("s", global_seed_lst[i],"_cosmx_hlc_fit_cont_obj.Rds")))
    
    saveRDS(seu_markers, 
            file.path(sim_dir, paste0("s", global_seed_lst[i],"_cosmx_hlc_seu_markers.Rds")))
    
    saveRDS(jazzPanda_res_lst,
            file.path(sim_dir, paste0("s", global_seed_lst[i],"cosmx_hlc_jazzPanda_res_lst.Rds")))
    
    saveRDS(perm_p,
            file.path(sim_dir, paste0("s", global_seed_lst[i],"cosmx_hlc_perm_lst.Rds")))
    
    
    }




