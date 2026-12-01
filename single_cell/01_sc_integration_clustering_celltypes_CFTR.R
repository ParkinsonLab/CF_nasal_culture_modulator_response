####################################################################################################
# 01 | scRNA-seq of 26 nasal cultures (11 CF-F508del, 5 CF-W1282X, 10 non-CF): QC, SCTransform,
#      reference-based integration, clustering, cell-type labelling, cell-type proportions,
#      CFTR expression, marker violin plots, cell-type correlation network, CIBERSORTx signature
#      matrix and STREAM input files.
# 
# Software        : Seurat v3.1 (R 4.x). Parts marked 'ON NIAGARA' ran on the HPC cluster, 'ON LOCAL PC' on a local computer.
# Produces:
#   UMAP coloured by cell type and by genotype              (UMAPplot_26NasalCF_..._plotMar24.pdf)
#   stacked violin plots of cell-type marker genes          (VlnPlots_markers_26NasalSamples_labeled_Apr2022_v0923.pdf)
#   Spearman correlations between cell types                (CellType_SpearmanCorrTable_top100...txt -> network drawn in Cytoscape)
#   relative cell-type abundances per sample / genotype     (RelativeAbundances_BarPlot_..., BarPlot_RelAbundances_EachCellType_
#     with Dirichlet regression p-values                     ..._withDirichletRegPvalues_...)
#   CFTR expression on the UMAP, per genotype               (FeaturePlot_CFTR_26Nasal_<genotype>only_..._OrRd_plotMar24.pdf)
#   CFTR expression per cell type and donor                 (CFTR tables, box/bar/dot plots, pairwise Wilcoxon tests)
#   CIBERSORTx single-cell signature matrix                 (used to deconvolute the bulk RNA-seq, see 06)
#   STREAM input: raw counts + cell labels per genotype     (-> STREAM_notebooks/, pseudotime trajectories)
####################################################################################################

## ---- PATHS ----------------------------------------------------------------------
# Set these two folders before running. Each must contain the project sub-folders used below
# (ScRNAseq_CF_data/, RNAseq_analysis/, RNAseq_analysis_v2023/, ...). Relative paths further down
# depend on the setwd() calls, as in the original analysis.
PROJECT_DIR <- "."   # project folder on the local computer
CLUSTER_DIR <- "."   # project folder on the compute cluster (steps marked 'Niagara' / 'ON NIAGARA')
## ---- END PATHS ------------------------------------------------------------------

#### APRIL 2022 ####
###### INTEGRATING 26 NASAL SAMPLES: CFd508, CFW1282X, nonCF #######

library(Seurat)
library(dplyr)
library(reshape2)
library(cowplot)
library(ggplot2)
library("network")
library(sna)
library(ndtv)
library(igraph)
library(RCy3)
### SEURAT 3.1 to run on Niagara ###
setwd(file.path(CLUSTER_DIR, "ScRNAseq_CF_data/Datasets_rawdata/"))

# Load the  data (nasal CF cultures)
CF009_CF_data <- Read10X(data.dir = "Nasal_CF_3_CF009/filtered_feature_bc_matrix/")
CF022_CF_data <- Read10X(data.dir = "Nasal_cultures2020/CF022N1C_CF/filtered_feature_bc_matrix/")
CF065_CF_data <- Read10X(data.dir = "Nasal_cultures2020/CF065N1C_CF/filtered_feature_bc_matrix/")
CF060_CF_data <- Read10X(data.dir = "Nasal_cultures2020/CF060N1C_CF/filtered_feature_bc_matrix/")
CF068_CF_data <- Read10X(data.dir = "Nasal_cultures2021/CF068N1C_CF/filtered_feature_bc_matrix/")
CF082_CF_data <- Read10X(data.dir = "Nasal_cultures2020/CF082N1C_CF/filtered_feature_bc_matrix/")
CF085_CF_data <- Read10X(data.dir = "Nasal_cultures2020/CF085N1C_CF/filtered_feature_bc_matrix/")
CF073_CF_data <- Read10X(data.dir = "Nasal_cultures2021/CF073N1C_CF/filtered_feature_bc_matrix/")
CF075_CF_data <- Read10X(data.dir = "Nasal_cultures2020/CF075N1C_CF/filtered_feature_bc_matrix/")
# CF080_CF_data
CF100_CF_data <- Read10X(data.dir = "Nasal_cultures2021/CF100N1C_CF/filtered_feature_bc_matrix/")
CF057_CF_data <- Read10X(data.dir = "Nasal_cultures2021/CF057N1C_CF/filtered_feature_bc_matrix/")

# Load the  data (nasal CFW1282X cultures)
CF067_CF_data <- Read10X(data.dir = "Nasal_cultures2020/CF067N1C_CF_W1282X/filtered_feature_bc_matrix/")
CF026_CF_data <- Read10X(data.dir = "Nasal_cultures2020/CF026N1C_CF_W1282X/filtered_feature_bc_matrix/")
CF069_CF_data <- Read10X(data.dir = "Nasal_cultures2020/CF069N1C_CF_W1282X/filtered_feature_bc_matrix/")
CF059_CF_data <- Read10X(data.dir = "Nasal_cultures2020/CF059N1C_CF_W1282X/filtered_feature_bc_matrix/")
CF094_CF_data <- Read10X(data.dir = "Nasal_cultures2020/CF094N1C_CF_W1282X/filtered_feature_bc_matrix/")


# Load the  data (nasal nonCF cultures)
AWCTH23_nonCF_data <- Read10X(data.dir = "Nasal_cultures2021/AWCTH23_nonCF/filtered_feature_bc_matrix/")
HNEC370_nonCF_data <- Read10X(data.dir = "Nasal_cultures2021/HNEC370_nonCF/filtered_feature_bc_matrix/")
HNEC371_nonCF_data <- Read10X(data.dir = "Nasal_cultures2020/HNEC371_nonCF/filtered_feature_bc_matrix/")
HNEC351_nonCF_data <- Read10X(data.dir = "Nasal_cultures2021/HNEC351_nonCF/filtered_feature_bc_matrix/")
AWCTH24_nonCF_data <- Read10X(data.dir = "Nasal_cultures2021/AWCTH24_nonCF/filtered_feature_bc_matrix/")
AWCTH22_nonCF_data <- Read10X(data.dir = "Nasal_cultures2020/AWCTH_22_nonCF/filtered_feature_bc_matrix/")
HNEC352_nonCF_data <- Read10X(data.dir = "Nasal_cultures2020/HNEC352_nonCF/filtered_feature_bc_matrix/")
HNEC387_nonCF_data <- Read10X(data.dir = "Nasal_cultures2021/HNEC387_nonCF/filtered_feature_bc_matrix/")
AWCTH6V2_nonCF_data <- Read10X(data.dir = "Nasal_cultures2020/AWCTH_6V2_nonCF/filtered_feature_bc_matrix/")
AWCTH4V3_nonCF_data <- Read10X(data.dir = "Nasal_nonCF_4/filtered_feature_bc_matrix/")

CF009_CF <- CreateSeuratObject(counts = CF009_CF_data, project = "CF009_CF", min.cells = 3, min.features = 200)
CF022_CF <- CreateSeuratObject(counts = CF022_CF_data, project = "CF022_CF", min.cells = 3, min.features = 200)
CF065_CF <- CreateSeuratObject(counts = CF065_CF_data, project = "CF065_CF", min.cells = 3, min.features = 200)
CF060_CF <- CreateSeuratObject(counts = CF060_CF_data, project = "CF060_CF", min.cells = 3, min.features = 200)
CF068_CF <- CreateSeuratObject(counts = CF068_CF_data, project = "CF068_CF", min.cells = 3, min.features = 200)
CF082_CF <- CreateSeuratObject(counts = CF082_CF_data, project = "CF082_CF", min.cells = 3, min.features = 200)
CF085_CF <- CreateSeuratObject(counts = CF085_CF_data, project = "CF085_CF", min.cells = 3, min.features = 200)
CF073_CF <- CreateSeuratObject(counts = CF073_CF_data, project = "CF073_CF", min.cells = 3, min.features = 200)
CF075_CF <- CreateSeuratObject(counts = CF075_CF_data, project = "CF075_CF", min.cells = 3, min.features = 200)
CF100_CF <- CreateSeuratObject(counts = CF100_CF_data, project = "CF100_CF", min.cells = 3, min.features = 200)
CF057_CF <- CreateSeuratObject(counts = CF057_CF_data, project = "CF057_CF", min.cells = 3, min.features = 200)

CF067_CF <- CreateSeuratObject(counts = CF067_CF_data, project = "CF067_CF", min.cells = 3, min.features = 200)
CF026_CF <- CreateSeuratObject(counts = CF026_CF_data, project = "CF026_CF", min.cells = 3, min.features = 200)
CF069_CF <- CreateSeuratObject(counts = CF069_CF_data, project = "CF069_CF", min.cells = 3, min.features = 200)
CF059_CF <- CreateSeuratObject(counts = CF059_CF_data, project = "CF059_CF", min.cells = 3, min.features = 200)
CF094_CF <- CreateSeuratObject(counts = CF094_CF_data, project = "CF094_CF", min.cells = 3, min.features = 200)


AWCTH23_nonCF <- CreateSeuratObject(counts = AWCTH23_nonCF_data, project = "AWCTH23_nonCF", min.cells = 3, min.features = 200)
HNEC370_nonCF <- CreateSeuratObject(counts = HNEC370_nonCF_data, project = "HNEC370_nonCF", min.cells = 3, min.features = 200)
HNEC371_nonCF <- CreateSeuratObject(counts = HNEC371_nonCF_data, project = "HNEC371_nonCF", min.cells = 3, min.features = 200)
HNEC351_nonCF <- CreateSeuratObject(counts = HNEC351_nonCF_data, project = "HNEC351_nonCF", min.cells = 3, min.features = 200)
AWCTH24_nonCF <- CreateSeuratObject(counts = AWCTH24_nonCF_data, project = "AWCTH24_nonCF", min.cells = 3, min.features = 200)
AWCTH22_nonCF <- CreateSeuratObject(counts = AWCTH22_nonCF_data, project = "AWCTH22_nonCF", min.cells = 3, min.features = 200)
HNEC352_nonCF <- CreateSeuratObject(counts = HNEC352_nonCF_data, project = "HNEC352_nonCF", min.cells = 3, min.features = 200)
HNEC387_nonCF <- CreateSeuratObject(counts = HNEC387_nonCF_data, project = "HNEC387_nonCF", min.cells = 3, min.features = 200)
AWCTH6V2_nonCF <- CreateSeuratObject(counts = AWCTH6V2_nonCF_data, project = "AWCTH6V2_nonCF", min.cells = 3, min.features = 200)
AWCTH4V3_nonCF <- CreateSeuratObject(counts = AWCTH4V3_nonCF_data, project = "AWCTH4V3_nonCF", min.cells = 3, min.features = 200)


sample_list_26Nasal <- list(CF009_CF, CF022_CF, CF065_CF,CF060_CF, CF068_CF, CF082_CF, CF085_CF, CF073_CF, CF075_CF,
                            CF100_CF,CF057_CF,CF067_CF,CF026_CF,CF069_CF,CF059_CF,CF094_CF,
                            AWCTH23_nonCF, HNEC370_nonCF, HNEC371_nonCF,HNEC351_nonCF,
                            AWCTH24_nonCF, AWCTH22_nonCF, HNEC352_nonCF, HNEC387_nonCF, AWCTH6V2_nonCF, AWCTH4V3_nonCF)

# get percentage of mitrochondrial genes expressed and check how many cells would be filtered out by the
# cutoffs (mt.perc < 20%, nCount_RNA > 1000)
for (i in 1:length(sample_list_26Nasal)) {
  print(as.character(unique(sample_list_26Nasal[[i]]@meta.data$orig.ident)))
  sample_list_26Nasal[[i]]@meta.data$percent.mt  <- PercentageFeatureSet(sample_list_26Nasal[[i]], pattern = "^MT-")
  print(table(sample_list_26Nasal[[i]]@meta.data$percent.mt < 20 & sample_list_26Nasal[[i]]@meta.data$nCount_RNA > 500 &
                sample_list_26Nasal[[i]]@meta.data$nFeature_RNA > 200))
}

sample_list_26Nasal <- lapply(X = sample_list_26Nasal, FUN = function(x) {
  x <- subset(x, subset = nFeature_RNA > 200 & nCount_RNA > 500 & percent.mt < 20)
})

# perform SCtransform (Normalization and data scaling)
for (i in 1:length(sample_list_26Nasal)) {
  sample_list_26Nasal[[i]] <- SCTransform(sample_list_26Nasal[[i]], verbose = T)
}

Nasal26Sample.features <- SelectIntegrationFeatures(object.list = sample_list_26Nasal,
                                                    nfeatures = 3000)

sample_list_26Nasal <- PrepSCTIntegration(object.list = sample_list_26Nasal,
                                          anchor.features = Nasal26Sample.features,
                                          verbose = T)

# saveRDS(Nasal26Sample.features, "Nasal26Samples_integrationFeatures.rds")
# saveRDS(sample_list_26Nasal, "Nasal26samples_list_afterSCT.rds")

Nasal26Sample.features <- readRDS("Nasal26Samples_integrationFeatures.rds")
sample_list_26Nasal <- readRDS( "Nasal26samples_list_afterSCT.rds")
names(sample_list_26Nasal) <- c("CF009_CF","CF022_CF", "CF065_CF","CF060_CF", "CF068_CF", "CF082_CF",
                                "CF085_CF", "CF073_CF", "CF075_CF", "CF100_CF","CF057_CF",
                                "CF067_CF","CF026_CF","CF069_CF","CF059_CF","CF094_CF",
                                "AWCTH23_nonCF", "HNEC370_nonCF", "HNEC371_nonCF","HNEC351_nonCF",
                                "AWCTH24_nonCF", "AWCTH22_nonCF", "HNEC352_nonCF", "HNEC387_nonCF", "AWCTH6V2_nonCF", "AWCTH4V3_nonCF")

## STARTED DROPPING REFERENCE DATASETS ONE BY ONE BECAUSE OF MEMORY ISSUES (RAM: BUS ERROR SLURM)
# reference datasets - CF: CF009N1C(M, 17, NS), CF026N1C-w1282x (F, 22, NS) # replaced CF022d508,
# CF075N1C(M,42,S), CF057N1C (F,57,S)
# nonCF:  AWCTH23(F, 22, S), HNEC352 (M, 31, S) - older batch of samples,
# /AWCTH6V2(M,44,S) - older batch of samples/dropped/, AWCTH4V3 (F,54,S) - first non CF sample
reference_datasets <- which(names(sample_list_26Nasal) %in%
                              c("CF009_CF", "CF026_CF", "CF075_CF", "CF057_CF",
                                "AWCTH23_nonCF", "HNEC352_nonCF", "AWCTH4V3_nonCF"))

Nasal26Sample.anchors <- FindIntegrationAnchors(object.list = sample_list_26Nasal,
                                                normalization.method = "SCT",
                                                anchor.features = Nasal26Sample.features,
                                                reference = reference_datasets,
                                                verbose = T)

Nasal26Sample_all_features <- lapply(sample_list_26Nasal, row.names) %>% Reduce(intersect, .)
length(Nasal26Sample_all_features) #

Nasal26Sample.integrated <- IntegrateData(anchorset = Nasal26Sample.anchors,
                                          normalization.method = "SCT",
                                          features.to.integrate = Nasal26Sample_all_features,
                                          verbose = T)

saveRDS(Nasal26Sample.integrated, "Nasal26Samples_integrated_SCT_ref09_26_57_75_23_352_4V3.rds")

DefaultAssay(Nasal26Sample.integrated) <- "integrated"

Nasal26Sample.integrated <- RunPCA(Nasal26Sample.integrated, npcs = 40, verbose = T)
Nasal26Sample.integrated <- RunUMAP(Nasal26Sample.integrated, dims = 1:40)


Nasal26Sample.integrated <- FindNeighbors(Nasal26Sample.integrated, reduction = "pca", dims = 1:40)
Nasal26Sample.integrated <- FindClusters(Nasal26Sample.integrated, resolution = 1.2)
pdf("UMAPplot_26Nasal_refbased09_26_57_75_23_352_4V3_seurat3_SCT_40PC_res1.2.pdf", width = 20, height = 10)
p1 <- DimPlot(Nasal26Sample.integrated, group.by = c("orig.ident"))
p2 <- DimPlot(Nasal26Sample.integrated, reduction = "umap", label = TRUE)
plot_grid(p1, p2)
# plots & theme(legend.position = "top") & guides(color = guide_legend(nrow = 2, byrow = TRUE,
#                                                                      override.aes = list(size = 2)))
dev.off()

cf.ident <- Nasal26Sample.integrated@meta.data$orig.ident
cf.ident <- as.character(cf.ident)
cf.ident[grep("_nonCF",cf.ident)] <- "nonCF"
cf.ident[grep("_CF",cf.ident)] <- "CF"
# Nasal26Sample.integrated <- AddMetaData(object = NasalCFnonCF.combined, metadata = as.character(cf.ident), col.name = "cf.ident")
Nasal26Sample.integrated@meta.data$cf.ident  <- cf.ident

genotype.ident <- as.character(Nasal26Sample.integrated@meta.data$orig.ident)
genotype.ident[grep("_nonCF",genotype.ident)] <- "nonCF"
genotype.ident[grep("CF067|CF026|CF069|CF059|CF094"),genotype.ident] <- "CF_W1282X"
genotype.ident[grep("_CF",genotype.ident)] <- "CF_d508"
Nasal26Sample.integrated@meta.data$genotype.ident  <- genotype.ident

saveRDS(Nasal26Sample.integrated, "Nasal26Samples.integrated_PCA_UMAP_clustered_40PCs_res1.2_Apr2022.rds")
# Nasal26Sample.integrated <- readRDS("Nasal26Samples.integrated_PCA_UMAP_clustered_40PCs_res1.2_Apr2022.rds")


pdf("UMAPplot_26Nasal_refbased09_26_57_75_23_352_4V3_seurat3_SCT_40PC_res1.2.pdf", width = 20, height = 10)
p1 <- DimPlot(Nasal26Sample.integrated, group.by = c("orig.ident"))
p2 <- DimPlot(Nasal26Sample.integrated, reduction = "umap", label = TRUE)
plot_grid(p1, p2)
# plots & theme(legend.position = "top") & guides(color = guide_legend(nrow = 2, byrow = TRUE,
#                                                                      override.aes = list(size = 2)))
dev.off()

pdf("UMAPplot_26Nasal_refbased09_26_57_75_23_352_4V3_seurat3_SCT_byGenotype_40PC_res1.2.pdf", width = 20, height = 10)
p1 <- DimPlot(Nasal26Sample.integrated, group.by = c("genotype.ident"), cols = c("orange",  "#53968d", "darkblue"))
p2 <- DimPlot(Nasal26Sample.integrated, reduction = "umap", label = TRUE)
plot_grid(p1, p2)
# plots & theme(legend.position = "top") & guides(color = guide_legend(nrow = 2, byrow = TRUE,
#                                                                      override.aes = list(size = 2)))
dev.off()


#### TRY RESOLUTION 1.1
DefaultAssay(Nasal26Sample.integrated) <- "integrated"

Nasal26Sample.integrated <- FindNeighbors(Nasal26Sample.integrated, reduction = "pca", dims = 1:40)
Nasal26Sample.integrated <- FindClusters(Nasal26Sample.integrated, resolution = 1.1)

DefaultAssay(Nasal26Sample.integrated) <- "SCT"
MarkersNasal26Sample.integrated <- FindAllMarkers(Nasal26Sample.integrated, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.35)
MarkersNasal26Sample.integrated_sign <- subset(MarkersNasal26Sample.integrated, MarkersNasal26Sample.integrated$p_val_adj < 0.05)
write.table(MarkersNasal26Sample.integrated_sign , "MarkersNasal_26Samples_ref09_26_57_75_23_352_4V3_SCTintegrated_sign_40PCs_res1.1.txt", sep ='\t', quote=F)


pdf("UMAPplot_26Nasal_refbased09_26_57_75_23_352_4V3_seurat3_SCT_40PC_byGenotype_res1.1.pdf", width = 20, height = 10)
p1 <- DimPlot(Nasal26Sample.integrated, group.by = c("genotype.ident"), cols = c("orange",  "#53968d", "darkblue"))
p2 <- DimPlot(Nasal26Sample.integrated, reduction = "umap", label = TRUE)
plot_grid(p1, p2)
dev.off()

MarkersNasal26Sample.integrated <- read.table("MarkersNasal_26Samples_ref09_26_57_75_23_352_4V3_SCTintegrated_sign_40PCs_res1.1.txt", sep = '\t')
# subset most cluster-specific markers:
MarkersNasal26Sample.integrated$pct.diff <- MarkersNasal26Sample.integrated$pct.1 - MarkersNasal26Sample.integrated$pct.2
MarkersNasal26Sample.integrated_subset <- MarkersNasal26Sample.integrated %>% group_by(cluster) %>% top_n(avg_logFC,n = 30) %>% top_n(p_val_adj,n = 20) %>% top_n(pct.diff, n=10)
MarkersNasal26Sample.integrated_subset_unique <- as.character(unique(MarkersNasal26Sample.integrated_subset$gene))


#############################################
####  cluster 24 contains ionocytes & brush cells, need to separate them:
Ionocytes <- subset(x = Nasal26Sample.integrated, subset =  rna_CLNK > 0 | rna_NEURL1 > 0 | rna_IGF1 > 0  , idents = 24)
Idents(object = Nasal26Sample.integrated, cells = Cells(Ionocytes)) <- "Ionocytes"

#### FOR 40 PC, res 1.2:
new.cluster.ids <- c("Ionocytes", "Club1", "Ciliated1","Ciliated1","Club2","Basal2","Suprabasal2","Ciliated1", "Club3",
                     "Suprabasal2","KRT14+ Basal","Ciliated3", "Ciliated2","Club2", "Suprabasal1","Club4","Ciliated4",
                     "Basal1","Ciliated3", "Early Basal", "MKI67+ basal progenitors", "Goblet>ciliated",
                     "FOXN4+ cells","Ciliated5","Club5", "Brush")
names(new.cluster.ids) <- levels(Nasal26Sample.integrated)
Nasal26Sample.integrated <- RenameIdents(Nasal26Sample.integrated, new.cluster.ids)
Nasal26Sample.integrated@meta.data$celltype_labelsApr22 <- Idents(Nasal26Sample.integrated)


## TO REVERSE BACK TO CLUSTER NUMBERS:
# Nasal26Sample.integrated@active.ident <- Nasal26Sample.integrated@meta.data$seurat_clusters
# names(Nasal26Sample.integrated@active.ident) <- Cells(Nasal26Sample.integrated)

saveRDS(Nasal26Sample.integrated, "Nasal26Sample.SCTintegrated_refbased09_26_57_75_23_352_4V3_40PC_res1.1_labeled_Apr22.rds")

DefaultAssay(Nasal26Sample.integrated) <- "SCT"
MarkersNasal26Sample.integrated <- FindAllMarkers(Nasal26Sample.integrated, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.35)
MarkersNasal26Sample.integrated_sign <- subset(MarkersNasal26Sample.integrated, MarkersNasal26Sample.integrated$p_val_adj < 0.05)
write.table(MarkersNasal26Sample.integrated_sign , "MarkersNasal_26Samples_ref09_26_57_75_23_352_4V3_SCTintegrated_sign_40PCs_res1.1_labeled.txt", sep ='\t', quote=F)


Idents(Nasal26Sample.integrated) <-  factor(Idents(Nasal26Sample.integrated), levels = c("MKI67+ basal progenitors","Early Basal",
                                                                                         "Basal1","Basal2","KRT14+ Basal",
                                                                                         "Suprabasal1" , "Suprabasal2",
                                                                                         "Club1", "Club2", "Club3", "Club4", "Club5",
                                                                                         "Goblet>ciliated", "FOXN4+ cells",
                                                                                         "Ciliated1", "Ciliated2", "Ciliated3", "Ciliated4", "Ciliated5",
                                                                                         "Ionocytes","Brush"))


Colors21celltypes <- c("#286ee1",  # basal progenitors - blue
                       "#cfa3b8",   # Early Basal - dusty pink
                       "#7c5246",  # Basal1 - brown-red
                       "#52413c",  # Basal2 - dark brown
                       "#9c3822",  # KRT14+ Basal - medium dark shade of red-orange
                       "#d97211" , # Suprabasal1 - orange
                       "#ab5605",  # Suprabasal2 - orange-brown
                       "#D84F40",  # Club1 - light red
                       "#c20000", # "Club2" - red
                       "#ab7c76", # "Club3"      - grey-ish red
                       "#807e71", # Club4 - warm gray
                       "#edce05",  # Club5 - yolk yellow
                       "#9e8c16",    # Goblet>ciliated - olive yellow
                       "#a17bb8",  # FOXN4+ cells - light purple
                       "#53968d",  # Ciliated1  - soft dark ocean green
                       "#67bfb3", # Ciliated2  - cyan
                       "#67bf83",     # Ciliated3  - light green
                       "#62a346",  # Ciliated4  - another green
                       "#03abad" , #, Ciliated5  - ocean wave blue
                       "#a60d9e",   # ionocytes - intense purple
                       "#2b6952" # Brush cells - dark green
)


pdf("UMAPplot_26NasalCF_refbased09_26_57_75_23_352_4V3_SCTintegration_40PC_res1.1_labeled_colored_Apr22_plotMar24.pdf", width = 6, height = 8.5)
p1 <- DimPlot(Nasal26Sample.integrated,reduction = "umap")  +
  scale_color_manual(values = Colors21celltypes) +
  theme(legend.position = "none",
        axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank()) #+ guides(color = guide_legend(nrow = 3, byrow = TRUE, override.aes = list(size = 2)))                                                                                                                #                                                                      override.aes = list(size = 2)))
plot(p1)
dev.off()

## plot UMAP colored by CF status
pdf("UMAPplot_26NasalCF_refbased09_26_57_75_23_352_4V3_SplitByGenotype_40PC_res1.1_labeled_Apr22_plotMar24.pdf", width = 6, height = 8.5)
p2 <- DimPlot(Nasal26Sample.integrated , group.by = "genotype.ident",cols = c("orange",  "#53968d", "darkblue") ) +
  theme(legend.position = "none",
        axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank())
plot(p2)
dev.off()


## plot labeled UMAP next to the UMAPplot colored by CF status
pdf("UMAPplot_26NasalCF_refbased09_26_57_75_23_352_4V3_SplitByGenotype_40PC_res1.1_labeled_Apr22.pdf", width = 20, height = 12)
p2 <- DimPlot(Nasal26Sample.integrated , group.by = "genotype.ident",cols = c("orange",  "#53968d", "darkblue") ) +
theme(legend.position = "none")
plot_grid(p1, p2)
dev.off()


## ================================================================
## ================================================================
## ==========      RELATIVE ABUNDANCE PLOTS       =================
## ================================================================
## ================================================================


########## ON NIAGARA:
Nasal26Sample.integrated <- readRDS("Outputs_26NasalCFd508_W1282X_wt/Nasal26Sample.SCTintegrated_refbased09_26_57_75_23_352_4V3_40PC_res1.1_labeled_Apr22.rds")
  CellTypeAbundance_26nasalCF <- data.frame()
for (sample in unique(Nasal26Sample.integrated@meta.data$orig.ident)) {
  CellTypeAbund <- as.data.frame(as.matrix(table(Idents(subset(Nasal26Sample.integrated,
                                                               subset = orig.ident == sample)))))
  CellTypeAbund$Celltype <- rownames(CellTypeAbund)
  CellTypeAbund$Sample <- sample
  CellTypeAbund$RelAbundance <- CellTypeAbund$V1/sum(CellTypeAbund$V1)

  CellTypeAbundance_26nasalCF <- rbind(CellTypeAbundance_26nasalCF, CellTypeAbund)
}


CellTypeAbundance_26nasalCF$Celltype <- factor(CellTypeAbundance_26nasalCF$Celltype, levels = c("MKI67+ basal progenitors","Early Basal",
                                                                                        "Basal1","Basal2","KRT14+ Basal",
                                                                                        "Suprabasal1" , "Suprabasal2",
                                                                                        "Club1", "Club2", "Club3", "Club4", "Club5",
                                                                                        "Goblet>ciliated", "FOXN4+ cells",
                                                                                        "Ciliated1", "Ciliated2", "Ciliated3", "Ciliated4", "Ciliated5",
                                                                                        "Ionocytes","Brush"))


write.table(CellTypeAbundance_26nasalCF, "Outputs_26NasalCFd508_W1282X_wt/CellTypesAbundance_NasalCF_26samples_21celltype_labeledApr2022.txt", sep = '\t', quote = F)


######## ON LOCAL PC:

CellTypeAbundance_26nasalCF <- read.table(file.path(PROJECT_DIR, "ScRNAseq_CF_data/Outputs_26NasalCFd508_W1282X_wt_Seurat3niagara/CellTypesAbundance_NasalCF_26samples_21celltype_labeledApr2022.txt"), sep = '\t')

CellTypeAbundance_26nasalCF$Celltype <- factor(CellTypeAbundance_26nasalCF$Celltype,  levels = c("MKI67+ basal progenitors","Early Basal",
                                                                                         "Basal1","Basal2","KRT14+ Basal",
                                                                                         "Suprabasal1" , "Suprabasal2",
                                                                                         "Club1", "Club2", "Club3", "Club4", "Club5",
                                                                                         "Goblet>ciliated", "FOXN4+ cells",
                                                                                         "Ciliated1", "Ciliated2", "Ciliated3", "Ciliated4", "Ciliated5",
                                                                                         "Ionocytes","Brush"))
colnames(CellTypeAbundance_26nasalCF)[2] <- "Celltype"

CellTypeAbundance_26nasalCF$Sample <-  factor(CellTypeAbundance_26nasalCF$Sample, levels = c("AWCTH24_nonCF"  ,"HNEC371_nonCF" ,"AWCTH22_nonCF" ,
                                                                                             "AWCTH23_nonCF" , "AWCTH4V3_nonCF", "AWCTH6V2_nonCF",
                                                                                             "HNEC351_nonCF" , "HNEC352_nonCF", "HNEC370_nonCF" ,
                                                                                             "HNEC387_nonCF" ,"CF073_CF","CF075_CF","CF085_CF",
                                                                                             "CF009_CF", "CF060_CF", "CF022_CF"   ,
                                                                                             "CF057_CF" , "CF065_CF" ,"CF068_CF" ,"CF082_CF",
                                                                                             "CF100_CF", "CF026_CF","CF067_CF", "CF069_CF",
                                                                                             "CF059_CF",  "CF094_CF"))
CellTypeAbundance_26nasalCF$CF_status <- "CF_d508"
CellTypeAbundance_26nasalCF$CF_status[grep("nonCF", CellTypeAbundance_26nasalCF$Sample)] <- "nonCF"
CellTypeAbundance_26nasalCF$CF_status[grep("CF026|CF067|CF069|CF059|CF094", CellTypeAbundance_26nasalCF$Sample)] <- "CF_W1282X"
CellTypeAbundance_26nasalCF$CF_status <- factor(CellTypeAbundance_26nasalCF$CF_status,
                                                levels = c("nonCF","CF_d508","CF_W1282X"))

# absolute abundance
ggplot(CellTypeAbundance_26nasalCF, aes(x = Sample, y = V1, fill = Celltype)) +
  geom_bar(position = "stack", stat = "identity") +
  labs(y = "Number of cells", x = "") +
  scale_fill_manual(values = Colors21celltypes) +
  theme_bw() +
  theme(legend.text = element_text(size = 11)  ,
        axis.text.x = element_text(size = 9, angle = 90, vjust = 1, hjust = 1))


# relative abundance bar plot
RelAbundance_26nasalSamples_barplot <- ggplot(CellTypeAbundance_26nasalCF, aes(x = Sample, y = RelAbundance, fill = Celltype)) +
  geom_bar(position = "stack", stat = "identity") +
  labs(y = "Relative proportion of cells", x = "") +
  facet_grid(~ CF_status, scales = "free",space ="free" ) +
  scale_fill_manual(values = Colors21celltypes) +
  theme_bw()+
  guides(fill = guide_legend(ncol = 1)) +
  theme(legend.text = element_text(size = 22) ,
        legend.title = element_text(size = 24),
        axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 20),
        axis.text.y = element_text(size = 13),
        panel.grid = element_blank(),
        panel.border = element_blank(),
        panel.spacing.x=unit(0.1, "lines"),
        strip.background = element_rect(fill = c("darkblue","orange", "#53968d")),
        axis.ticks.x = element_blank())
        #axis.text.x = element_text(size = 9, angle = 90, vjust = 1, hjust = 1))


pdf(file.path(PROJECT_DIR, "ScRNAseq_CF_data/Outputs_26NasalCFd508_W1282X_wt_Seurat3niagara/Plots/RelativeAbundances_BarPlot_26NasalSamples_21CellType.pdf"),
    width = 10, height=8)
plot(RelAbundance_26nasalSamples_barplot)
dev.off()


# CELL TYPE ON X AXIS AND ITS ABUNDANCE IN SAMPLES
ggplot(CellTypeAbundance_26nasalCF, aes(x = reorder(Celltype, -RelAbundance), y = RelAbundance, fill = Sample)) +
  geom_bar(position = "stack", stat = "identity") +
  labs(y = "Relative abundance of a cell type ", x = "Cell Type") +
  scale_fill_manual(values = c(BacArena::colpal4, BacArena::colpal3)) +
  theme_bw()+
  theme(legend.text = element_text(size = 11) ,
        axis.text.x = element_text(size = 12, angle = 90, vjust = 1, hjust =1))

ggplot(CellTypeAbundance_26nasalCF, aes(x = reorder(Celltype, -RelAbundance),
                                        y = RelAbundance, fill = Sample)) +
  geom_bar(position = "dodge", stat = "identity") +
  labs(y = "Relative abundance of a cell type ", x = "Cell Type") +
  facet_wrap(.~Type,scales = "free") +
  scale_fill_manual(values = c(colorRampPalette(brewer.pal(9, "Oranges")[3:9])(10),  #nonCF
                               colorRampPalette(brewer.pal(9, "Purples")[3:9])(11), RColorBrewer::brewer.pal(11, "BrBG")[7:11])) + # CF
  theme_bw()+
  theme(legend.text = element_text(size = 11) ,
        axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        axis.ticks.x = element_blank())

########### consolidate clusters into major cell types and do one more:
CellTypeAbundance_26nasalCF$Celltype <- as.character(CellTypeAbundance_26nasalCF$Celltype)
CellTypeAbundance_26nasalCF$Celltype[CellTypeAbundance_26nasalCF$Celltype %in% c("Basal1", "Basal2","KRT14+ Basal")] <- "Basal"
CellTypeAbundance_26nasalCF$Celltype[CellTypeAbundance_26nasalCF$Celltype %in% c("Suprabasal1", "Suprabasal2")] <- "Suprabasal"
CellTypeAbundance_26nasalCF$Celltype[CellTypeAbundance_26nasalCF$Celltype %in% c("Club1", "Club2","Club3", "Club4","Club5")] <- "Club/Goblet"
CellTypeAbundance_26nasalCF$Celltype[CellTypeAbundance_26nasalCF$Celltype %in% c("Ciliated1", "Ciliated2","Ciliated3", "Ciliated4","Ciliated5")] <- "Multiciliated"


############# as barplots with std. error bars
CellTypeAbundance_26nasalCF$CF_status <- "CF_d508"
CellTypeAbundance_26nasalCF$CF_status[grep("nonCF", CellTypeAbundance_26nasalCF$Sample)] <- "nonCF"
CellTypeAbundance_26nasalCF$CF_status[grep("CF026|CF067|CF069|CF059|CF094", CellTypeAbundance_26nasalCF$Sample)] <- "CF_W1282X"
CellTypeAbundance_26nasalCF_toplot = aggregate(. ~  Celltype + CF_status,
                                               CellTypeAbundance_26nasalCF, function(x) c(mean = mean(x), se = sd(x)/sqrt(length(x)))) # MATRIX COLUMNS
CellTypeAbundance_26nasalCF_toplot <- do.call("data.frame", CellTypeAbundance_26nasalCF_toplot)
CellTypeAbundance_26nasalCF_toplot_relab <- CellTypeAbundance_26nasalCF_toplot[, c("Type", "CF_status", "RelAbundance.mean",
                                                                                   "RelAbundance.se")]

CellTypeAbundance_26nasalCF_toplot_relab$Celltype = factor(CellTypeAbundance_26nasalCF_toplot_relab$Celltype,
                                                       levels = c("MKI67+ basal progenitors","Early Basal",
                                                                  "Basal1","Basal2","KRT14+ Basal",
                                                                  "Suprabasal1" , "Suprabasal2",
                                                                  "Club1", "Club2", "Club3", "Club4", "Club5",
                                                                  "Goblet>ciliated", "FOXN4+ cells",
                                                                  "Ciliated1", "Ciliated2", "Ciliated3", "Ciliated4", "Ciliated5",
                                                                  "Ionocytes","Brush"))

ggplot(CellTypeAbundance_26nasalCF_toplot_relab, aes(x = Celltype,
                                                     y = RelAbundance.mean, fill = CF_status)) +
  geom_bar(position = "dodge", stat = "identity") +
  geom_linerange(aes(x=Type,
                     ymin=RelAbundance.mean-RelAbundance.se,
                     ymax=RelAbundance.mean+RelAbundance.se),
                 colour="black", alpha=0.9, size=0.3, stat = "identity",
                 position=position_dodge(0.9),width=0.15) +
  labs(y = "Relative abundance of a cell type ", x = "Cell Type") +
  scale_fill_manual(values = c("orange", "#53968d", "darkblue")) +
  theme_bw()+
  theme(legend.text = element_text(size = 11) ,
        axis.title.x = element_blank(),
        axis.text.x = element_text(size = 11, angle = 90, hjust = 1))

CellTypeAbundance_26nasalCF_major <- aggregate(. ~  Celltype + CF_status,
                                               CellTypeAbundance_26nasalCF, function(x) c(mean = mean(x), se = sd(x)/sqrt(length(x)))) # MATRIX COLUMNS
CellTypeAbundance_26nasalCF_major <- do.call("data.frame", CellTypeAbundance_26nasalCF_major)
CellTypeAbundance_26nasalCF_major_relab <- CellTypeAbundance_26nasalCF_major[, c("Type", "CF_status", "RelAbundance.mean",
                                                                                 "RelAbundance.se")]


CellTypeAbundance_26nasalCF_major_relab$Celltype <-
  factor(CellTypeAbundance_26nasalCF_major_relab$Celltype,
         levels = c("MKI67+ basal progenitors","Early Basal",
                    "Basal",
                    "Suprabasal",
                    "Club/Goblet",
                    "Goblet>ciliated", "FOXN4+ cells",
                    "Multiciliated",
                    "Ionocytes","Brush"))


ggplot(CellTypeAbundance_26nasalCF_major_relab, aes(x = Celltype,
                                                    y = RelAbundance.mean, fill = CF_status)) +
  geom_bar(position = "dodge", stat = "identity") +
  geom_linerange(aes(x=Type,
                     ymin=RelAbundance.mean-RelAbundance.se,
                     ymax=RelAbundance.mean+RelAbundance.se),
                 colour="black", alpha=0.9, size=0.3, stat = "identity",
                 position=position_dodge(0.9),width=0.15) +
  labs(y = "Relative abundance of a cell type ", x = "Cell Type") +
  scale_fill_manual(values = c("orange", "#53968d", "darkblue")) +
  theme_bw()+
  theme(legend.text = element_text(size = 11) ,
        axis.title.x = element_blank(),
        axis.text.x = element_text(size = 11, angle = 90, hjust = 1))


#### FROM THE ULCERATIVE COLITIS PAPER (by Aviv Regev, 2019):
# To identify changes in cell proportions between healthy, non-inflamed, and inflamed tissue, we used multiple statistical tests that
# each capture distinct but complementary types of information: (1) a Dirichlet-multinomial regression, (2) a Fisher’s exact test, and
# (3) a Mann-Whitney test. We describe each of these below. A major concern with the comparison of cell proportions in scRNASeq data
# is that they are not independent of each other. Because all proportions sum to 1, an increase in the proportion of one
# cell subset will necessarily lead to a decrease in the proportions of other cell subsets. To account for these dependencies, we
# used a Dirichlet-multinomial regression model, which tests for differences in cell composition between disease states (e.g., inflamed                                                                                                                   versus healthy), while accounting for the proportions of all of the other cell subsets. This regression model and its associated p values
# were calculated using the ‘‘DirichReg’’ function in the DirichletReg R package. Because this is a multivariate test, its results may at
# times appear counter-intuitive and may not be congruent with univariate tests, such as a t test, which examine each cell subset independently.
# We therefore also performed a Fisher’s exact test on the numbers of cells from each subset that were isolated from noninflamed or inflamed specimens
# versus healthy specimens. This test reflects how enriched each cell subset is in each disease state,
# but does not account for the sample from which each cell was isolated.
# Therefore, we also performed a non-parametric Mann-Whitney test on the proportions of each cell subset in non-inflamed or inflamed specimens versus healthy specimens
library(DirichletReg)
dirichlet_regression = function(counts, covariates, formula){

  # Dirichlet multinomial regression to detect changes in cell frequencies
  # formula is not quoted, example: counts ~ condition
  # counts is a [samples x cell types] matrix
  # covariates holds additional data to use in the regression
  #
  # Example:
  # counts = do.call(cbind, tapply(seur@data.info$orig.ident, seur@ident, table))
  # covariates = data.frame(condition=gsub('[12].*', '', rownames(counts)))
  # res = dirichlet_regression(counts, covariates, counts ~ condition)

  # Calculate regression
  counts = as.data.frame(counts)
  counts$counts = DR_data(counts)
  data = cbind(counts, covariates)
  fit = DirichReg(counts ~ condition, data)

  # Get p-values
  u = summary(fit)
  pvals = u$coef.mat[grep('Intercept', rownames(u$coef.mat), invert=T), 4]
  v = names(pvals)
  pvals = matrix(pvals, ncol=length(u$varnames))
  rownames(pvals) = gsub('condition', '', v[1:nrow(pvals)])
  colnames(pvals) = u$varnames
  fit$pvals = pvals

  fit
}


CellTypeAbundance_26nasalCF$CF_status <- factor(CellTypeAbundance_26nasalCF$CF_status,
                                                levels = c("nonCF", "CF_d508", "CF_W1282X"))
CellTypeAbundance_26nasalCF$Celltype <- factor(CellTypeAbundance_26nasalCF$Celltype,  levels = c("MKI67+ basal progenitors","Early Basal",
                                                                                         "Basal1","Basal2","KRT14+ Basal",
                                                                                         "Suprabasal1" , "Suprabasal2",
                                                                                         "Club1", "Club2", "Club3", "Club4", "Club5",
                                                                                         "Goblet>ciliated", "FOXN4+ cells",
                                                                                         "Ciliated1", "Ciliated2", "Ciliated3", "Ciliated4", "Ciliated5",
                                                                                         "Ionocytes","Brush"))


CellTypeAbundance_26nasalCF_matrix <- CellTypeAbundance_26nasalCF[, c("Type", "Sample","RelAbundance","CF_status")]
CellTypeAbundance_26nasalCF_matrix <- reshape2::dcast(CellTypeAbundance_26nasalCF_matrix,
                                                      formula = Sample + CF_status ~ Celltype,
                                                      value.var  = "RelAbundance")

############# NOTE #####################################
#### KEEP IN MIND THAT WHEN 'NA' (aka absence of a certain cell type) PRESENT - IT TURNS THE WHOLE SAMPLE TO NA
###### CHANGE NA TO 1e-10 (better not to change to 0 as it will give out either error or force data transformation)
CellTypeAbundance_26nasalCF_matrix[is.na(CellTypeAbundance_26nasalCF_matrix)] <- 1e-10


CellTypeAbundance_26nasalCF_matrix_covariates <- CellTypeAbundance_26nasalCF_matrix[, c("Sample", "CF_status")]
CellTypeAbundance_26nasalCF_matrix_counts <- CellTypeAbundance_26nasalCF_matrix[,-c(1:2)]
rownames(CellTypeAbundance_26nasalCF_matrix_counts) <- CellTypeAbundance_26nasalCF_matrix_covariates$Sample


counts = as.data.frame(CellTypeAbundance_26nasalCF_matrix_counts)
counts$counts = DR_data(counts, trafo = 1e-20)
data = cbind(counts, CellTypeAbundance_26nasalCF_matrix_covariates)
fit = DirichReg(counts ~ CF_status, data)

# Get p-values
u = summary(fit)
pvals = u$coef.mat[grep('Intercept', rownames(u$coef.mat), invert=T), 4]
v = names(pvals)
pvals = matrix(pvals, ncol=length(u$varnames))
rownames(pvals) = gsub('condition', '', v[1:nrow(pvals)])
colnames(pvals) = u$varnames
fit$pvals = pvals
fit$parametrization

DirichletPvals <- as.data.frame(pvals)

write.table(fit$pvals, "../ScRNAseq_CF_data/Outputs_26NasalCFd508_W1282X_wt_Seurat3niagara/DirichletReg_RelAbundances_CFvsnonCF_26NasalSamples_pvaluesTable_UPD_NAs.txt",
            sep = '\t',quote = F)

########### Plot barplot with asteriks:


DirichletPvals <- read.table(file.path(PROJECT_DIR, "ScRNAseq_CF_data/Outputs_26NasalCFd508_W1282X_wt_Seurat3niagara/DirichletReg_RelAbundances_CFvsnonCF_26NasalSamples_pvaluesTable_UPD_NAs.txt"),
            sep = '\t',header =T)
colnames(DirichletPvals)[c(1,2,5,13,14)] <- c("MKI67+ basal progenitors","Early Basal",
                                             "KRT14+ Basal",  "Goblet>ciliated", "FOXN4+ cells")

CellTypeAbundance_26nasalCF_toplot = aggregate(. ~  Celltype + CF_status,
                                               CellTypeAbundance_26nasalCF, function(x) c(mean = mean(x), se = sd(x)/sqrt(length(x)))) # MATRIX COLUMNS
CellTypeAbundance_26nasalCF_toplot <- do.call("data.frame", CellTypeAbundance_26nasalCF_toplot)
CellTypeAbundance_26nasalCF_toplot_relab <- CellTypeAbundance_26nasalCF_toplot[, c("Celltype", "CF_status", "RelAbundance.mean",
                                                                                   "RelAbundance.se")]
CellTypeAbundance_26nasalCF_toplot_relab$DirichletPvals <- NA
CellTypeAbundance_26nasalCF_toplot_relab$DirichletPvals[CellTypeAbundance_26nasalCF_toplot_relab$CF_status == "CF_d508"] <-
  DirichletPvals["CF_statusCF_d508", ]
CellTypeAbundance_26nasalCF_toplot_relab$DirichletPvals[CellTypeAbundance_26nasalCF_toplot_relab$CF_status == "CF_W1282X"] <-
  DirichletPvals["CF_statusCF_W1282X", ]
CellTypeAbundance_26nasalCF_toplot_relab$DirichletPvals <- unlist(CellTypeAbundance_26nasalCF_toplot_relab$DirichletPvals)

CellTypeAbundance_26nasalCF_toplot_relab$Celltype = factor(CellTypeAbundance_26nasalCF_toplot_relab$Celltype,
                                                       levels = c("MKI67+ basal progenitors","Early Basal",
                                                                  "Basal1","Basal2","KRT14+ Basal",
                                                                  "Suprabasal1" , "Suprabasal2",
                                                                  "Club1", "Club2", "Club3", "Club4", "Club5",
                                                                  "Goblet>ciliated", "FOXN4+ cells",
                                                                  "Ciliated1", "Ciliated2", "Ciliated3", "Ciliated4", "Ciliated5",
                                                                  "Ionocytes","Brush"))

CellTypeAbundance_26nasalCF_toplot_relab$DirichletPval_sig <-
  c("***", "**", "*", "")[findInterval(CellTypeAbundance_26nasalCF_toplot_relab$DirichletPvals, c(0.001, 0.01, 0.05)) + 1]
CellTypeAbundance_26nasalCF_toplot_relab$DirichletPval_sig[is.na(CellTypeAbundance_26nasalCF_toplot_relab$DirichletPval_sig)] <- ""

BarPlot_RelAB_dirichletPvals <- ggplot(CellTypeAbundance_26nasalCF_toplot_relab, aes(x = Celltype,
                                                     y = RelAbundance.mean,
                                                     fill = factor(CF_status,
                                                                   levels = c("CF_d508","CF_W1282X","nonCF")))) +
  geom_bar(position = "dodge", stat = "identity") +
  geom_linerange(aes(x=Celltype,
                     ymin=RelAbundance.mean-RelAbundance.se,
                     ymax=RelAbundance.mean+RelAbundance.se),
                 colour="black", alpha=0.9, size=0.4, stat = "identity",
                 position=position_dodge(0.9),width=0.3) +
  labs(y = "Relative abundance of a cell type ", x = "Cell Type") +
  scale_fill_manual(values = c("orange", "#53968d", "darkblue")) +
  geom_text(aes(label = DirichletPval_sig, group = factor(CF_status,
                                                          levels = c("CF_d508","CF_W1282X","nonCF"))),
            position = position_dodge(width = .9), vjust = -1.6, size = 8) +
  theme_bw()+
  theme(legend.text = element_text(size = 20) ,
        legend.title = element_blank(),
        panel.spacing.y = element_blank(),
        panel.grid.major = element_blank(),
        axis.title.y = element_text(size = 20),
        axis.title.x = element_blank(),
        axis.text.x = element_text(size = 23, angle = 90, hjust = 1))


pdf(file.path(PROJECT_DIR, "ScRNAseq_CF_data/Outputs_26NasalCFd508_W1282X_wt_Seurat3niagara/Plots/BarPlot_RelAbundances_EachCellType_SplitByGenotype_withDirichletRegPvalues_upd_NAs_corrected_Mar24.pdf"),
    width=9, height=9)
plot(BarPlot_RelAB_dirichletPvals)
dev.off()


## ============== BOXPLOTS FOR CFTR EXPRESSION PER CLUSTER  =================================
## ============================================  ============================================
## ============================================  ============================================
#--------------------- run piece below on niagara and visualize on local pc
# library(Seurat)
# Nasal26Sample.integrated <- readRDS("Nasal26Sample.SCTintegrated_refbased09_26_57_75_23_352_4V3_40PC_res1.1_labeled_Apr22.rds")
# get scaled counts matrix
raw_data <- GetAssayData(Nasal26Sample.integrated,assay="RNA", slot = "counts")["CFTR",]
sct_data <- GetAssayData(Nasal26Sample.integrated,assay="SCT")["CFTR", ]
# transform to dataframe
raw_data_CFTR <- as.data.frame(as.matrix(raw_data))
sct_data_CFTR <- as.data.frame(as.matrix(sct_data))
# change cell identificators to celltype + CF status label
colNames <- paste0(Nasal26Sample.integrated@meta.data$celltype_labelsApr22,'_', Nasal26Sample.integrated@meta.data$genotype.ident)
write.table(colNames, "colNames_26NasalSample_bygenotype.txt", sep = '\t', quote = F)
# colnames(sct_data) <- paste0(Nasal26Sample.integrated@meta.data$celltype_labelsApr22,'_', Nasal26Sample.integrated@meta.data$genotype.ident)
# leave only 'CFTR'
# sct_data_CFTR <- sct_data["CFTR",]
# sct_data_CFTR$gene <- rownames(sct_data_CFTR)

write.table(sct_data_CFTR, "SCTdata_CFTR_26NasalSample.txt", sep = '\t', quote=F)
write.table(raw_data_CFTR, "RNAcounts_CFTR_26NasalSample.txt", sep = '\t', quote=F)
#-------------------------------

##### open on local computer
setwd(file.path(PROJECT_DIR, "ScRNAseq_CF_data/Outputs_26NasalCFd508_W1282X_wt_Seurat3niagara"))
sct_data_CFTR <- read.table("SCTdata_CFTR_26NasalSample.txt", sep = '\t')
raw_data_CFTR <- read.table("RNAcounts_CFTR_26NasalSample.txt", sep = '\t')
colNames <- read.table("colNames_26NasalSample_bygenotype.txt", sep = '\t')
colNames <- as.data.frame(colNames)
colNames$x <- as.character(colNames$x)
raw_data_CFTR$variable <- colNames$x
colnames(raw_data_CFTR)[1] <- "CFTR_raw_expression"
raw_data_CFTR$CFTR_sct_expression <- sct_data_CFTR$V1


# sct_data_CFTR_melted <- readRDS("../ScRNAseq_CF_data/Outputs_26NasalCFd508_nonCF_Seurat3niagara/Nasal26Samples_CFTR_SCTdatamatrix_melted_labeledFeb22.rds")

raw_data_CFTR$genotype <- raw_data_CFTR$variable
raw_data_CFTR$genotype <- gsub("CF_", "CF", raw_data_CFTR$genotype)
raw_data_CFTR$genotype <- unlist(lapply(raw_data_CFTR$genotype, function(x) { strsplit(x, "_")[[1]][2] } ))


raw_data_CFTR$variable <- factor(raw_data_CFTR$variable,levels = c("MKI67+ basal progenitors_nonCF","MKI67+ basal progenitors_CF_W1282X","MKI67+ basal progenitors_CF_d508",
                                                                   "Early Basal_nonCF", "Early Basal_CF_W1282X",  "Early Basal_CF_d508",
                                                                   "Basal1_nonCF","Basal1_CF_W1282X", "Basal1_CF_d508",
                                                                   "Basal2_nonCF","Basal2_CF_W1282X", "Basal2_CF_d508",
                                                                   "KRT14+ Basal_nonCF","KRT14+ Basal_CF_W1282X",  "KRT14+ Basal_CF_d508",
                                                                   "Suprabasal1_nonCF" , "Suprabasal1_CF_W1282X" ,"Suprabasal1_CF_d508" ,
                                                                   "Suprabasal2_nonCF" , "Suprabasal2_CF_W1282X" ,"Suprabasal2_CF_d508" ,
                                                                   "Club1_nonCF","Club1_CF_W1282X","Club1_CF_d508", "Club2_nonCF","Club2_CF_W1282X","Club2_CF_d508",
                                                                   "Club3_nonCF","Club3_CF_W1282X","Club3_CF_d508", "Club4_nonCF","Club4_CF_W1282X","Club4_CF_d508",
                                                                   "Club5_nonCF","Club5_CF_W1282X","Club5_CF_d508",
                                                                   "Goblet>ciliated_nonCF","Goblet>ciliated_CF_W1282X",  "Goblet>ciliated_CF_d508",
                                                                   "FOXN4+ cells_nonCF","FOXN4+ cells_CF_W1282X", "FOXN4+ cells_CF_d508",
                                                                   "Ciliated1_nonCF","Ciliated1_CF_W1282X", "Ciliated1_CF_d508",
                                                                   "Ciliated2_nonCF","Ciliated2_CF_W1282X", "Ciliated2_CF_d508",
                                                                   "Ciliated3_nonCF","Ciliated3_CF_W1282X", "Ciliated3_CF_d508",
                                                                   "Ciliated4_nonCF","Ciliated4_CF_W1282X", "Ciliated4_CF_d508",
                                                                   "Ciliated5_nonCF","Ciliated5_CF_W1282X", "Ciliated5_CF_d508",
                                                                   "Ionocytes_nonCF","Ionocytes_CF_W1282X",  "Ionocytes_CF_d508",
                                                                   "Brush_nonCF","Brush_CF_W1282X"  ,"Brush_CF_d508"
                                                                      ) )


raw_data_CFTR$cellType <- as.character(raw_data_CFTR$variable)
raw_data_CFTR$cellType <- unlist(lapply(raw_data_CFTR$cellType, function(x) { strsplit(x, "_")[[1]][1] } ))
raw_data_CFTR$cellType <-  factor(raw_data_CFTR$cellType,
                                         levels = c("MKI67+ basal progenitors","Early Basal",
                                                    "Basal1","Basal2","KRT14+ Basal",
                                                    "Suprabasal1" , "Suprabasal2",
                                                    "Club1", "Club2", "Club3", "Club4", "Club5",
                                                    "Goblet>ciliated", "FOXN4+ cells",
                                                    "Ciliated1", "Ciliated2", "Ciliated3", "Ciliated4", "Ciliated5",
                                                    "Ionocytes","Brush"))

# get sample (patient) name:
orig.ident <- read.table("OrigIdent_26NasalSamples_integrated.txt", sep ='\t')
raw_data_CFTR <- cbind(raw_data_CFTR, orig.ident)
colnames(raw_data_CFTR)[6] <- "Patient"

raw_data_CFTR_mean_sd <- aggregate(CFTR_sct_expression ~ variable + genotype + cellType,
                                   raw_data_CFTR, function(x) (c(mean = mean(x), sd = sd(x))))
raw_data_CFTR_mean_sd <- do.call("data.frame",raw_data_CFTR_mean_sd)


Colors21celltypes <- c("#286ee1",  # basal progenitors - blue
                       "#cfa3b8",   # Early Basal - dusty pink
                       "#7c5246",  # Basal1 - brown-red
                       "#52413c",  # Basal2 - dark brown
                       "#9c3822",  # KRT14+ Basal - medium dark shade of red-orange
                       "#d97211" , # Suprabasal1 - orange
                       "#ab5605",  # Suprabasal2 - orange-brown
                       "#D84F40",  # Club1 - light red
                       "#c20000", # "Club2" - red
                       "#ab7c76", # "Club3"      - grey-ish red
                       "#807e71", # Club4 - warm gray
                       "#edce05",  # Club5 - yolk yellow
                       "#9e8c16",    # Goblet>ciliated - olive yellow
                       "#a17bb8",  # FOXN4+ cells - light purple
                       "#53968d",  # Ciliated1  - soft dark ocean green
                       "#67bfb3", # Ciliated2  - cyan
                       "#67bf83",     # Ciliated3  - light green
                       "#62a346",  # Ciliated4  - another green
                       "#03abad" , #, Ciliated5  - ocean wave blue
                       "#a60d9e",   # ionocytes - intense purple
                       "#2b6952" # Brush cells - dark green
)


# colnames(raw_data_CFTR)[1] <- "CFTR_expression"

# make boxplots:
pdf("CFTRboxplots_26Nasal_rawcounts_byCelltypesCF.pdf", width = 12, height = 14)
CFTR_box <- ggplot(raw_data_CFTR, aes(x = factor(variable), y = CFTR_raw_expression, colour = cellType)) +
  # stat_boxplot(geom = "errorbar", # Boxplot with error bars
  geom_boxplot(size = 1, outlier.size = 0.5)  +
  labs(title = "CFTR expression by celltype", y = "raw counts") +
  coord_flip() +
  theme_bw() +
  theme(text = element_text(size = 18),
        axis.title.y = element_blank(),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        legend.title = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.x = element_blank()) +
  scale_color_manual(values = Colors21celltypes)
CFTR_box
dev.off()

pdf("CFTRboxplots_26Nasal_SCTcounts_byCelltypesCF.pdf", width = 12, height = 14)
CFTR_box <- ggplot(raw_data_CFTR, aes(x = factor(variable), y = CFTR_sct_expression, colour = cellType)) +
  # stat_boxplot(geom = "errorbar", # Boxplot with error bars
  geom_boxplot(size = 1, outlier.size = 0.5)  +
  labs(title = "CFTR expression by celltype", y = "sct counts") +
  coord_flip() +
  theme_bw() +
  theme(text = element_text(size = 18),
        axis.title.y = element_blank(),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        legend.title = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.x = element_blank()) +
  scale_color_manual(values = Colors21celltypes)
CFTR_box
dev.off()


##### BAR PLOTS
pdf("CFTRbarplots_mean_sd_26Nasal_SCTcounts_byCelltypesCF_dec2023.pdf", width = 8, height = 14)
CFTR_bars <- ggplot(raw_data_CFTR_mean_sd, aes(x = forcats::fct_rev(variable), y = CFTR_sct_expression.mean,
                                               fill = cellType)) +
  geom_bar(stat = "identity", position = position_dodge())  +
  geom_errorbar(aes(ymin=CFTR_sct_expression.mean, ymax=CFTR_sct_expression.mean+CFTR_sct_expression.sd),
                width=0.1,
                size=0.2,position = position_dodge()) +
  labs(title = "CFTR expression by celltype", y = "SCTransformed counts") +
  coord_flip() +
  theme_bw() +
  theme(text = element_text(size = 18),
        panel.grid = element_blank(),
        axis.title.y = element_blank(),
        axis.text.x = element_text(size = 20),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        legend.title = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.x = element_blank()) +
  scale_fill_manual(values = Colors21celltypes) # +
CFTR_bars
dev.off()

# total CFTR counts for all cells
pdf("CFTRdotplots_26Nasal_SCTcounts_allcells_SplitByGenotype.pdf", width = 6, height = 10)
CFTR_dots_all_sct <- ggplot(raw_data_CFTR, aes(x = factor(genotype, levels=c("nonCF","W1282X", "d508")), y = CFTR_sct_expression, colour = genotype)) +
  # stat_boxplot(geom = "errorbar", # Boxplot with error bars
  geom_jitter(width = 0.1) +
  labs(title = "CFTR expression by genotype", y = "sct counts") +
  coord_flip() +
  theme_bw() +
  theme(text = element_text(size = 18),
        axis.title.y = element_blank(),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        legend.title = element_blank(),
        legend.key = element_blank(),
        legend.position = "none",
        panel.grid.minor.x = element_blank(),
        panel.grid.major.x = element_blank()) +
  scale_color_manual(values = c("orange",   "#53968d", "darkblue"))
CFTR_dots_all_sct
dev.off()

CFTR_dots_all_raw <- ggplot(raw_data_CFTR, aes(x = factor(genotype), y = CFTR_raw_expression, colour = genotype)) +
  # stat_boxplot(geom = "errorbar", # Boxplot with error bars
  geom_jitter(width = 0.1) +
  labs(title = "CFTR expression by genotype", y = "raw counts") +
  coord_flip() +
  theme_bw() +
  theme(text = element_text(size = 18),
        axis.title.y = element_blank(),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        legend.title = element_blank(),
        legend.key = element_blank(),
        legend.position = "none",
        panel.grid.minor.x = element_blank(),
        panel.grid.major.x = element_blank()) +
  scale_color_manual(values = c("orange",  "darkblue", "#53968d"))
plot_grid(CFTR_dots_all_raw, CFTR_dots_all_sct)
dev.off()


##### boxplots with SCT CFTR counts and raw counts split by patient:
raw_data_CFTR <- raw_data_CFTR %>% group_by(genotype)
unique(raw_data_CFTR$Patient)
raw_data_CFTR$Patient <- factor(raw_data_CFTR$Patient, levels = unique(raw_data_CFTR$Patient))

pdf("CFTRdotplots_26Nasal_SCTcounts_byPatient.pdf", width = 12, height = 14)
CFTR_box <- ggplot(raw_data_CFTR, aes(x = Patient,
                                      y = CFTR_sct_expression, colour = genotype)) +
  geom_jitter(width = 0.1) +
  labs(title = "CFTR expression by patient", y = "sct counts") +
  coord_flip() +
  theme_bw() +
  theme(text = element_text(size = 18),
        axis.title.y = element_blank(),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        legend.title = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.x = element_blank()) +
  scale_color_manual(values = c("orange",   "#53968d", "darkblue"))
CFTR_box
dev.off()

pdf("CFTRhist_26Nasal_SCTcounts_byPatient.pdf", width = 12, height = 14)
# proportion of cells in each celltype in each patient expressing CFTR
raw_data_CFTR$CFTRexpressing_fraction <-  NA
for (celltype in unique(raw_data_CFTR$cellType)) {
  for (patient in unique(raw_data_CFTR$Patient)) {
    raw_data_CFTR$CFTRexpressing_fraction[raw_data_CFTR$cellType == celltype &
                                            raw_data_CFTR$Patient == patient] <-
      length(which(raw_data_CFTR$CFTR_sct_expression[raw_data_CFTR$cellType == celltype &
                                                      raw_data_CFTR$Patient == patient] > 0)) /
      length(raw_data_CFTR$CFTR_sct_expression[raw_data_CFTR$cellType == celltype &
                                                 raw_data_CFTR$Patient == patient])
}
}


raw_data_CFTR_toPlotCFTRExpressingFraction <- raw_data_CFTR[, c(4:7)]
# remove duplicated rows now:
raw_data_CFTR_toPlotCFTRExpressingFraction <-
  raw_data_CFTR_toPlotCFTRExpressingFraction[!duplicated(raw_data_CFTR_toPlotCFTRExpressingFraction),]

CFTR_bar <- ggplot(raw_data_CFTR_toPlotCFTRExpressingFraction, aes(x = Patient, y = CFTRexpressing_fraction*100, fill = cellType)) +
  geom_bar(stat = "identity", position = "stack") +
  labs(title = "CFTR expression in celltypes by patient", x = "",
       y = "percentage of cells in each celltype expressing CFTR") +
  coord_flip() +
  theme_bw() +
  facet_grid(genotype ~ ., scales = "free", space = "free") +
  theme(text = element_text(size = 18),
        axis.title.y = element_blank(),
        axis.title.x = element_text(size = 12),
        axis.text.x = element_text(size = 12),
        axis.text.y = element_text(size = 10),
        strip.text.y = element_text(size = 13),
        legend.title = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.x = element_blank()) +
  scale_fill_manual(values = Colors21celltypes)

raw_data_CFTR_toPlotCFTRExpressingFraction_sum <- aggregate(. ~ cellType + genotype,raw_data_CFTR_toPlotCFTRExpressingFraction, sum)
for (genotype in c("nonCF", "W1282X", "d508")) {
  raw_data_CFTR_toPlotCFTRExpressingFraction_sum$CFTRexpressing_fraction[raw_data_CFTR_toPlotCFTRExpressingFraction_sum$genotype == genotype] <-
  raw_data_CFTR_toPlotCFTRExpressingFraction_sum$CFTRexpressing_fraction[raw_data_CFTR_toPlotCFTRExpressingFraction_sum$genotype == genotype]/length(which(raw_data_CFTR_toPlotCFTRExpressingFraction_sum$genotype == genotype))
}

CFTR_bar_bygenotype <- ggplot(raw_data_CFTR_toPlotCFTRExpressingFraction_sum, aes(x = genotype, y = CFTRexpressing_fraction*100, fill = cellType)) +
  geom_bar(stat = "identity", position = "stack") +
  labs(title = "CFTR expression in celltypes by genotype", x = "",
       y = "percentage of cells in each celltype expressing CFTR") +
  coord_flip() +
  theme_bw() +
  facet_grid(genotype ~ ., scales = "free", space = "free") +
  theme(text = element_text(size = 18),
        axis.title.y = element_blank(),
        axis.title.x = element_text(size = 12),
        axis.text.x = element_text(size = 12),
        axis.text.y = element_blank(),
        strip.text.y = element_text(size = 13),
        legend.title = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.x = element_blank()) +
  scale_fill_manual(values = Colors21celltypes)

###################### ===========     KRUSKAL TEST     ===========
kruskalTest_results <- c()
raw_data_CFTR$genotype <- unlist(lapply(raw_data_CFTR$variable, function(x) {strsplit(as.character(x), "_")[[1]][length(strsplit(as.character(x), "_")[[1]])]} ))
for (celltype in unique(raw_data_CFTR$cellType)) {
  res_raw <- kruskal.test(CFTR_raw_expression ~ genotype, data = subset(raw_data_CFTR, raw_data_CFTR$cellType == celltype))
  res_sct <- kruskal.test(CFTR_sct_expression ~ genotype, data = subset(raw_data_CFTR, raw_data_CFTR$cellType == celltype))
  kruskalTest_results <- rbind(kruskalTest_results, cbind(celltype, res_raw$p.value, res_sct$p.value))
}
colnames(kruskalTest_results) <- c("celltype", "kruskal_raw_pval", "kruskal_sct_pval")
kruskalTest_results <- as.data.frame(kruskalTest_results)
kruskalTest_results$kruskal_raw_pval <- as.numeric(as.character(kruskalTest_results$kruskal_raw_pval))
kruskalTest_results$kruskal_sct_pval <- as.numeric(as.character(kruskalTest_results$kruskal_sct_pval))

### for all celltypes (CFd508 vs nonCF vs CFW1282X)
res_raw <- kruskal.test(CFTR_raw_expression ~ genotype, data = raw_data_CFTR)  # sign
res_sct <- kruskal.test(CFTR_sct_expression ~ genotype, data = raw_data_CFTR)  # sign

## ========================================================================================
#### for each celltype calculate pairwise wilcox.tests
wilcox.test_sct_CFTR <- c()
for (celltype in unique(raw_data_CFTR$cellType)) {
  wilcox_CFd508_CFW1282X <-
    wilcox.test(CFTR_sct_expression ~ genotype, data = subset(raw_data_CFTR,
                                                               raw_data_CFTR$cellType == celltype &
                                                                  raw_data_CFTR$genotype %in% c("d508", "W1282X")))
  wilcox_CFd508_nonCF <-
    wilcox.test(CFTR_sct_expression ~ genotype, data = subset(raw_data_CFTR,
                                                              raw_data_CFTR$cellType == celltype &
                                                                raw_data_CFTR$genotype %in% c("d508", "nonCF")))
  wilcox_nonCF_CFW1282X <-
    wilcox.test(CFTR_sct_expression ~ genotype, data = subset(raw_data_CFTR,
                                                              raw_data_CFTR$cellType == celltype &
                                                                raw_data_CFTR$genotype %in% c("nonCF", "W1282X")))

  wilcox.test_sct_CFTR <- rbind(wilcox.test_sct_CFTR,
                                cbind(celltype,
                                      wilcox_CFd508_CFW1282X$p.value,
                                      wilcox_CFd508_nonCF$p.value,
                                      wilcox_nonCF_CFW1282X$p.value))
  }
wilcox.test_sct_CFTR <- as.data.frame(wilcox.test_sct_CFTR)
colnames(wilcox.test_sct_CFTR) <- c("cellType", "pval_d508_vs_W1282X", "pval_d508_vs_nonCF", "pval_W1282X_vs_nonCF")
wilcox.test_sct_CFTR[,2:4] <- lapply(wilcox.test_sct_CFTR[,2:4], function(x) {as.numeric(as.character(x))})
write.table(wilcox.test_sct_CFTR, "WilcoxTest_CFTRsctExpression_pairwise_26samples.txt", quote=F, sep = '\t', row.names =F)

wilcox.test_sct_CFTR_alld508_allnonCF <-
  wilcox.test(CFTR_sct_expression ~ genotype, data = subset(raw_data_CFTR, raw_data_CFTR$genotype %in% c("nonCF", "d508"))) # p-value = 1.573e-06

wilcox.test_sct_CFTR_alld508_allW1282X <-
  wilcox.test(CFTR_sct_expression ~ genotype, data = subset(raw_data_CFTR, raw_data_CFTR$genotype %in% c("W1282X", "d508"))) # p-value < 2.2e-16

wilcox.test_sct_CFTR_allW1282X_allnonCF <-
  wilcox.test(CFTR_sct_expression ~ genotype, data = subset(raw_data_CFTR, raw_data_CFTR$genotype %in% c("nonCF", "W1282X"))) # p-value < 2.2e-16


## ============================================  ============================================
## ============================================  ============================================
## ============================== CFTR Feature plots  ========================================
## ============================================  ============================================
## ============================================  ============================================

library(Seurat)
library(ggplot2)
library(RColorBrewer)
Nasal26Sample.integrated <- readRDS("Nasal26Sample.SCTintegrated_refbased09_26_57_75_23_352_4V3_40PC_res1.1_labeled_Apr22.rds")
DefaultAssay(Nasal26Sample.integrated) <- "SCT"


# darj1_cols <- c("#FF0000" ,"#C9211D", "#93433A", "#5D6557" ,"#288674" ,"#0CA082" ,"#3FA365", "#72A648", "#A5A82B", "#D8AB0E",
#  "#F2A800", "#F4A000", "#F59700", "#F78E00", "#F88600", "#E08C21", "#BE984E" ,"#9DA47B", "#7CB0A8", "#5BBCD6")

pdf("FeaturePlot_CFTR_26Nasal_nonCFonly_SCT_40PC_res1.1_labeledApr22_OrRd_plotMar24.pdf", width = 11, height = 11)
fp <- FeaturePlot(subset(Nasal26Sample.integrated, subset = genotype.ident == "nonCF" ) , features = c("CFTR"),
                  pt.size = 0.6 , max.cutoff = 2.7
) + scale_colour_gradientn(colours=brewer.pal(9,"OrRd")[2:9],  values = c(0,0.25,1)) + theme_bw() +
  theme(panel.grid.major = element_blank(), legend.position = "right",title = element_blank(),
        legend.key.size = unit(1.2, 'cm'), legend.text = element_text(size=22), legend.title = element_text(size=19),
        axis.text = element_blank(),
        axis.ticks= element_blank())
fp
dev.off()

pdf("FeaturePlot_CFTR_26Nasal_CFd508only_SCT_40PC_res1.1_labeledApr22_OrRd_plotMar24.pdf", width = 11, height = 11)
fp <- FeaturePlot(subset(Nasal26Sample.integrated, subset = genotype.ident == "CF_d508" ) , features = c("CFTR"),
                  pt.size = 0.6 , max.cutoff = 2.7
) + scale_colour_gradientn(colours=brewer.pal(9,"OrRd")[2:9],  values = c(0,0.25,1)) + theme_bw() +
  theme(panel.grid.major = element_blank(), legend.position = "right", title = element_blank(),
        legend.key.size = unit(1.2, 'cm'), legend.text = element_text(size=22), legend.title = element_text(size=19))
fp
dev.off()

pdf("FeaturePlot_CFTR_26Nasal_CFW1282Xonly_SCT_40PC_res1.1_labeledApr22_OrRd_plotMar24.pdf", width = 11, height = 11)
fp <- FeaturePlot(subset(Nasal26Sample.integrated, subset = genotype.ident == "CF_W1282X" ) , features = c("CFTR"),
                  pt.size = 0.6 , max.cutoff = 2.7
) + scale_colour_gradientn(colours=brewer.pal(9,"OrRd")[2:9],  values = c(0,0.25,1)) + theme_bw() +
  theme(panel.grid.major = element_blank(), legend.position = "right", title = element_blank(),
        legend.key.size = unit(1.2, 'cm'), legend.text = element_text(size=22), legend.title = element_text(size=19))
fp
dev.off()


## ========================================================================================
## ========================================================================================
############################################################################################
#########                  STACKED VLN PLOTS WITH MARKERS                  #################
############################################################################################
## ========================================================================================
## ========================================================================================

Nasal26Sample.integrated@meta.data$celltype_labelsApr22 <- factor(Nasal26Sample.integrated@meta.data$celltype_labelsApr22,
                                                                  levels = c("MKI67+ basal progenitors","Early Basal",
                                                                             "Basal1","Basal2","KRT14+ Basal",
                                                                             "Suprabasal1" , "Suprabasal2",
                                                                             "Club1", "Club2", "Club3", "Club4", "Club5",
                                                                             "Goblet>ciliated", "FOXN4+ cells",
                                                                             "Ciliated1", "Ciliated2", "Ciliated3", "Ciliated4", "Ciliated5",
                                                                             "Ionocytes","Brush"))


features<- c("MKI67", "TOP2A",
             "PCLAF",  "MCM6",
             "TP63",  "KRT14","GJA1","KRT5",
             "SERPINB4", "LYPD3",
              "MSMB", "FAM3D",
             "SPRR3",
             "C15orf48",
             "KRT6", "KRT8", "NOTCH3", "SCGB1A1","SCGB3A1", "BPIFA1","DNAH5","TMPRSS11E",
             "MUC5AC","PTHLH", "TMEM45A",
             "CDC20B", "FOXN4",
              "NEAT1", "MALAT1",
             "FOXJ1",  "DNAH12",  "MUC12",
             "CFAP70",
             "SAA1", "SAA2",
             "CFTR", "HEPACAM2", "ASCL3", "FOXI1",
             "POU2F3", "TUBB2B", "AZGP1")

plot_list <- list()
i = 0
for (feature in features) {
  i = i+1
  plot_list[[i]] = VlnPlot(Nasal26Sample.integrated, features = feature, group.by = "celltype_labelsApr22",
                           pt.size = 0,
                           cols = c("#286ee1",  # basal progenitors - blue
                                    "#cfa3b8",   # Early Basal - dusty pink
                                    "#7c5246",  # Basal1 - brown-red
                                    "#52413c",  # Basal2 - dark brown
                                    "#9c3822",  # KRT14+ Basal - medium dark shade of red-orange
                                    "#d97211" , # Suprabasal1 - orange
                                    "#ab5605",  # Suprabasal2 - orange-brown
                                    "#D84F40",  # Club1 - light red
                                    "#c20000", # "Club2" - red
                                    "#ab7c76", # "Club3"      - grey-ish red
                                    "#807e71", # Club4 - warm gray
                                    "#edce05",  # Club5 - yolk yellow
                                    "#9e8c16",    # Goblet>ciliated - olive yellow
                                    "#a17bb8",  # FOXN4+ cells - light purple
                                    "#53968d",  # Ciliated1  - soft dark ocean green
                                    "#67bfb3", # Ciliated2  - cyan
                                    "#67bf83",     # Ciliated3  - light green
                                    "#62a346",  # Ciliated4  - another green
                                    "#03abad" , #, Ciliated5  - ocean wave blue
                                    "#a60d9e",   # ionocytes - intense purple
                                    "#2b6952" # Brush cells - dark green
                           )) +
    xlab("") + ylab(feature) + ggtitle("") +
    theme(legend.position = "none",
          panel.background = element_rect(fill = "white"),
          panel.border = element_rect(fill = F, colour = "black"),
          axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          axis.title.y = element_text(size = rel(1), angle = 0))
  # axis.text.y = element_blank() )
}

# save each violin plot to a separate pdf page (panels were stacked afterwards in Adobe Illustrator)
pdf(file = "VlnPlots_markers_26NasalSamples_labeled_Apr2022_v0923.pdf",   # The directory you want to save the file in
    width = 13, # The width of the plot in inches
    height = 2)
for (i in 1:length(features)) {
  plot(plot_list[[i]])
}
dev.off()


###########################################################
################### CORRELATION PLOT ######################
###########################################################
#### calculate cluster-cluster Spearman correlations by averaging the expression of the gene within the cluster
ClusterCluster_Corr_Heatmap <- function(seurat_object, genes_use, corr_method, lowcolor = 0.3, midcolor = 0.65, print_corr_pval = F) {
  AveragedExpression_matrix <- c()
  for (celltype in levels(Idents(seurat_object))) {

    celltype_markers_data <- seurat_object@assays$SCT[as.character(genes_use), WhichCells(object = seurat_object,
                                                                                          idents = celltype)]
    AveragedExpression <- apply(celltype_markers_data,1,mean)
    AveragedExpression <- c(celltype, AveragedExpression)
    AveragedExpression_matrix <- cbind(AveragedExpression_matrix, AveragedExpression )
  }
  colnames(AveragedExpression_matrix ) <- AveragedExpression_matrix[1,]
  AveragedExpression_matrix <- AveragedExpression_matrix[-1,]
  AveragedExpression_matrix_num <- apply(AveragedExpression_matrix, 2, as.numeric)
  AveragedExpression_matrix_num <- as.data.frame(as.matrix(AveragedExpression_matrix_num ))
  # rownames(AveragedExpression_matrix_num) <- rownames(seurat_object@assays$RNA)[which(rownames(seurat_object@assays$SCT) %in% as.character(genes_use))]
  rownames(AveragedExpression_matrix_num) <- rownames(AveragedExpression_matrix)

  Celltype_Corr <- data.frame(matrix(ncol = length(levels(Idents(seurat_object))), nrow = length(levels(Idents(seurat_object)))))
  rownames(Celltype_Corr) <- levels(Idents(seurat_object))
  colnames(Celltype_Corr) <- levels(Idents(seurat_object))

  Celltype_Corr_pval <- data.frame(matrix(ncol = length(levels(Idents(seurat_object))), nrow = length(levels(Idents(seurat_object)))))
  rownames(Celltype_Corr_pval) <- levels(Idents(seurat_object))
  colnames(Celltype_Corr_pval) <-levels(Idents(seurat_object))

  for (celltype1 in levels(Idents(seurat_object))) {
    for (celltype2 in levels(Idents(seurat_object))) {
      Celltype_Corr[celltype1,celltype2] <- cor.test(AveragedExpression_matrix_num[,celltype1],
                                                     AveragedExpression_matrix_num[,celltype2],
                                                     method = corr_method)$estimate
      Celltype_Corr_pval[celltype1,celltype2] <- cor.test(AveragedExpression_matrix_num[,celltype1],
                                                          AveragedExpression_matrix_num[,celltype2],
                                                          method = corr_method)$p.value

    }
  }

  if ( print_corr_pval == T) {
    print(Celltype_Corr_pval)
  }

  # HeatMap <- ComplexHeatmap::Heatmap(Celltype_Corr, show_row_names = T, show_column_names = T,
  #                                    col = colorRamp2(c(lowcolor,midcolor, 1), c("darkblue", "white", "red")),
  #                                    cell_fun = function(j, i, x, y, width, height, fill) {
  #                                      grid.text(round(Celltype_Corr[i, j], digits = 2), x, y, gp = gpar(fontsize = 10))
  #                                    })
  return(list(Celltype_Corr, Celltype_Corr_pval))  # , HeatMap))
}

markers.26NasalCF_40PC_res1.1_labeled_sign <- read.table("MarkersNasal_26Samples_ref09_26_57_75_23_352_4V3_SCTintegrated_sign_40PCs_res1.1_labeled.txt", sep = '\t', header = T)

Celltype_Corr_26NasalCF_spearman <- ClusterCluster_Corr_Heatmap(Nasal26Sample.integrated,
                                                                    unique(as.character(markers.26NasalCF_40PC_res1.1_labeled_sign$gene)),
                                                                    "spearman")

markers.26NasalCF_40PC_res1.1_labeled_sign_top100 <- do.call(rbind,
                                                             lapply(split(markers.26NasalCF_40PC_res1.1_labeled_sign,
                                                                          markers.26NasalCF_40PC_res1.1_labeled_sign$cluster),
                                                                    function(df1) df1[order(df1$p_val_adj, decreasing=F), ][1:100, ]))

markers.26NasalCF_40PC_res1.1_labeled_sign_top100 <- markers.26NasalCF_40PC_res1.1_labeled_sign_top100[-which(is.na(markers.26NasalCF_40PC_res1.1_labeled_sign_top100$p_val_adj) == T), ]
genes_use <- unique(as.character(markers.26NasalCF_40PC_res1.1_labeled_sign_top100$gene)) # 1195

Celltype_Corr_26NasalCF_spearman_top100perCluster <-
  ClusterCluster_Corr_Heatmap(Nasal26Sample.integrated,
                              genes_use,"spearman")

write.table(Celltype_Corr_26NasalCF_spearman_top100perCluster[[1]], "CellType_SpearmanCorrTable_top100signmarkerGenesPerCluster_26NasalSamples.txt",
            sep = '\t', quote = F)

write.table(Celltype_Corr_26NasalCF_spearman[[1]], "CellType_SpearmanCorrTable_allsignmarkers_26NasalSamples.txt",
            sep = '\t', quote = F)

#### load it on local pc to make heatmap:
Celltype_Corr_26NasalCFd508_spearman_top100 <- read.table(file.path(PROJECT_DIR, "ScRNAseq_CF_data/Outputs_26NasalCFd508_W1282X_wt_Seurat3niagara/CellType_SpearmanCorrTable_top100signmarkerGenesPerCluster_26NasalSamples.txt"),
                                                          sep = '\t', header = T)
# Celltype_Corr_26NasalCFd508_spearman_top100 <- as.matrix(Celltype_Corr_26NasalCFd508_spearman_top100)

HeatMap <- ComplexHeatmap::Heatmap(as.matrix(Celltype_Corr_26NasalCFd508_spearman_top100),
                                   show_row_names = T,
                                   show_column_names = T,
                                   col = circlize::colorRamp2(c(0.3,0.6, 1), c("darkblue", "white", "red")),
                                   cell_fun = function(j, i, x, y, width, height, fill) {
                                     grid::grid.text(round(Celltype_Corr_26NasalCFd508_spearman_top100[i, j], digits = 2), x, y, gp = grid::gpar(fontsize = 10))
                                   })


colnames(Celltype_Corr_26NasalCFd508_spearman_top100) <- rownames(Celltype_Corr_26NasalCFd508_spearman_top100)
Celltype_Corr_26NasalCFd508_spearman_top100[lower.tri(Celltype_Corr_26NasalCFd508_spearman_top100)] <- 0
Celltype_Corr_26NasalCFd508_spearman_top100$CellType <- rownames(Celltype_Corr_26NasalCFd508_spearman_top100)


CorrTable <- reshape2::melt(Celltype_Corr_26NasalCFd508_spearman_top100 )
CorrTable <-  subset(CorrTable, CellType!=variable & value!=0)
#CorrTable <- cbind(CorrTable[,1], "pp", CorrTable[,2:3])
#colnames(CorrTable) <- c("CellType1", "pp", "CellType2", "spearman")
#write.table(CorrTable, "SpearmanCorrelationTable_celltype-celltype_from26NasalCF.txt", sep = '\t', quote = F, row.names = F)

CorrTable <- subset(CorrTable, CellType!=variable & value > 0.72)
CorrTable$CellType <- factor(CorrTable$CellType,
                             levels = c("MKI67+ basal progenitors","Early Basal",
                                        "Basal1","Basal2","KRT14+ Basal",
                                        "Suprabasal1" , "Suprabasal2",
                                        "Club1", "Club2", "Club3", "Club4", "Club5",
                                        "Goblet>ciliated", "FOXN4+ cells",
                                        "Ciliated1", "Ciliated2", "Ciliated3", "Ciliated4", "Ciliated5",
                                        "Ionocytes","Brush"))
CorrTable <- CorrTable[order(CorrTable$CellType),]

CellTypeAbundance_26nasalCF <- read.table(file.path(PROJECT_DIR, "ScRNAseq_CF_data/Outputs_26NasalCFd508_W1282X_wt_Seurat3niagara/CellTypesAbundance_NasalCF_26samples_21celltype_labeledApr2022.txt"), sep = '\t')
CellTypeAbundance_26nasalCF_forcorr = aggregate(RelAbundance ~  Celltype,
                                               CellTypeAbundance_26nasalCF, function(x) c(mean = mean(x), se = sd(x)/sqrt(length(x)))) # MATRIX COLUMNS
CellTypeAbundance_26nasalCF_forcorr$RelAbundance <- CellTypeAbundance_26nasalCF_forcorr$RelAbundance[,1]
CellTypeAbundance_26nasalCF_forcorr$Celltype <- factor(CellTypeAbundance_26nasalCF_forcorr$Celltype,
                                                   levels = c("MKI67+ basal progenitors","Early Basal",
                                                              "Basal1","Basal2","KRT14+ Basal",
                                                              "Suprabasal1" , "Suprabasal2",
                                                              "Club1", "Club2", "Club3", "Club4", "Club5",
                                                              "Goblet>ciliated", "FOXN4+ cells",
                                                              "Ciliated1", "Ciliated2", "Ciliated3", "Ciliated4", "Ciliated5",
                                                              "Ionocytes","Brush"))

##-----------------------------------------------------------------------------
##-----------------------------------------------------------------------------
##---------------     NETWORK FOR CYTOSCAPE GENERATION      -------------------
##-----------------------------------------------------------------------------
##-----------------------------------------------------------------------------


CellTypeAbundance_26nasalCF_forcorr <- CellTypeAbundance_26nasalCF_forcorr[order(CellTypeAbundance_26nasalCF_forcorr$Celltype),]
g <- graph.edgelist(as.matrix(CorrTable[,-3]))

E(g)$width <-  scales::rescale(CorrTable$value, to = c(1,20))/2
E(g)$arrow.width <- NA
E(g)$curved <- 0.1

V(g)$size <- scales::rescale(CellTypeAbundance_26nasalCF_forcorr$RelAbundance[,'mean'], to = c(1,10))*5
V(g)$color <- Colors21celltypes
V(g)$label <- NA
l = layout_with_dh # layout_components# layout_with_fr #layout_with_drl # layout_in_circle # layout_as_star
plot(g,layout=l)

##########################################################################
## TRANSFER iGraph NETWORK TO CYTOSCAPE SAVING LAYOUT, COLOURS, EVERYTHING
cytoscapePing()
RCy3::createNetworkFromIgraph(g,"myIgraph")

# layouts <- grep("^layout_", ls("package:igraph"), value=TRUE)[-1]
# leave layouts that do apply to our graph.
# layouts <- layouts[grepl("star|circle|nicely|gem", layouts)]
# for (layout in layouts) {
#   print(layout)
#   l <- do.call(layout, list(g))
#   plot(g, edge.arrow.mode=0, layout=l, main=layout) }


# =================================================================================
# ================ CREATE SIGNATURE MATRIX FOR CIBERSORT ==========================
# ================================= ON NIAGARA CLUSTER ============================
# =================================================================================
library(Seurat)
Nasal26Sample.integrated <- readRDS("Outputs_26NasalCFd508_W1282X_wt/Nasal26Sample.SCTintegrated_refbased09_26_57_75_23_352_4V3_40PC_res1.1_labeled_Apr22.rds")

signatureMat_26NasalCF <- GetAssayData(Nasal26Sample.integrated, assay = "RNA")
signatureMat_26NasalCF <- as.data.frame(as.matrix(signatureMat_26NasalCF))

# now replace barcodes in colnames with their identity label
# NasalCF, major cell types +foxn4, ionocytes
colnames(signatureMat_26NasalCF) <- Nasal26Sample.integrated@meta.data$celltype_labelsApr22


# check that the assignment worked
table(colnames(signatureMat_26NasalCF))
table(Idents(Nasal26Sample.integrated))

# iteratively  remove ~50% of cells by random sampling
# within each cluster except rare cells (FOXN4+,Brush,ionocytes)
signatureMat_26NasalCF_downsampled <- signatureMat_26NasalCF
dim(signatureMat_26NasalCF_downsampled) # check dimensions
signatureMat_26NasalCF_downsampled <- as.matrix( signatureMat_26NasalCF_downsampled)
for (ident in c("MKI67+ basal progenitors","Early Basal",
                "Basal1","Basal2","KRT14+ Basal",
                "Suprabasal1" , "Suprabasal2",
                "Club1", "Club2", "Club3", "Club4", "Club5",
                "Goblet>ciliated",
                "Ciliated1", "Ciliated2", "Ciliated3", "Ciliated4", "Ciliated5")) {
  signatureMat_26NasalCF_downsampled <- signatureMat_26NasalCF_downsampled[ , -sample( which(colnames(signatureMat_26NasalCF_downsampled) == ident),
                                                                                       round(0.5*length(which(colnames(signatureMat_26NasalCF_downsampled) == ident))))]
  # colnames(signatureMat_26NasalCF_downsampled) <- strsplit(colnames(signatureMat_26NasalCF_downsampled), "\.")
  print(dim(signatureMat_26NasalCF_downsampled)) # print dimensions to see if everything seems correct
}


# now combine some subclusters into bigger major cell type cluster --> rename colnames in the signature matrix:
# "Suprabasal1", "Suprabasal2" -> "Suprabasal"
# "Basal1", "Basal2", "KRT14+ Basal" -> "Basal"
# "Ciliated1", "Ciliated2", "Ciliated3", "Ciliated4", "Ciliated5" -> "Multiciliated"
colnames(signatureMat_26NasalCF_downsampled)[colnames(signatureMat_26NasalCF_downsampled) %in%
                                               c("Suprabasal1", "Suprabasal2")] <- "Suprabasal"
colnames(signatureMat_26NasalCF_downsampled)[colnames(signatureMat_26NasalCF_downsampled) %in%
                                               c("Basal1", "Basal2", "KRT14+ Basal")] <- "Basal"
colnames(signatureMat_26NasalCF_downsampled)[colnames(signatureMat_26NasalCF_downsampled) %in%
                                               c("Ciliated1", "Ciliated2", "Ciliated3", "Ciliated4", "Ciliated5")] <-  "Multiciliated"

# double-check sums are ok:
table(colnames(signatureMat_26NasalCF_downsampled))

# check if any missing values
signatureMat_26NasalCF_downsampled[which(is.na(signatureMat_26NasalCF_downsampled))]

# save in a correct format
signatureMat <- cbind(rownames(signatureMat_26NasalCF_downsampled), signatureMat_26NasalCF_downsampled)
colnames(signatureMat)[1] <- "GeneSymbol"
write.table(signatureMat, "Outputs_26NasalCFd508_W1282X_wt/Signature_scRNAseq_matrix_26NasalCF_14cellTypes_labeledApr2022_downsampledTo50perc.txt",
            sep = '\t', quote = F, row.names = F)


# =================================================================================
# ================   CREATE MATRICES AND IDENTS FILES FOR STREAM  =================
# ======================  TO BE RUN ON NIAGARA CLUSTER ============================
# =================================================================================
library(Seurat)
Nasal26Sample.integrated <- readRDS("Outputs_26NasalCFd508_W1282X_wt/Nasal26Sample.SCTintegrated_refbased09_26_57_75_23_352_4V3_40PC_res1.1_labeled_Apr22.rds")

NasalCFd508  <- subset(Nasal26Sample.integrated, subset = genotype.ident == "CF_d508")
NasalCFW1282X <- subset(Nasal26Sample.integrated, subset = genotype.ident == "CF_W1282X")
NasalNonCF <- subset(Nasal26Sample.integrated, subset = genotype.ident == "nonCF")

rawcounts_NasalCFd508 <- as.data.frame(as.matrix(GetAssayData(NasalCFd508,assay="RNA", slot = "counts")))
rawcounts_NasalCFW1282X <- as.data.frame(as.matrix(GetAssayData(NasalCFW1282X,assay="RNA", slot = "counts")))
rawcounts_NasalNonCF <- as.data.frame(as.matrix(GetAssayData(NasalNonCF,assay="RNA", slot = "counts")))

write.table(rawcounts_NasalCFd508, "Outputs_26NasalCFd508_W1282X_wt/RawCounts_NasalCFd508_11Samples_labeledApr22_forSTREAM.tsv", sep = '\t', quote = F)
write.table(rawcounts_NasalCFW1282X, "Outputs_26NasalCFd508_W1282X_wt/RawCounts_NasalCFW1282X_5Samples_labeledApr22_forSTREAM.tsv", sep = '\t', quote = F)
write.table(rawcounts_NasalNonCF, "Outputs_26NasalCFd508_W1282X_wt/RawCounts_NasalNonCF_10Samples_labeledApr22_forSTREAM.tsv", sep = '\t', quote = F)

write.table(as.data.frame(NasalCFd508@meta.data$celltype_labelsApr22),
            "Outputs_26NasalCFd508_W1282X_wt/CellIdentities_NasalCFd508_11Samples_labeledApr22_forSTREAM.tsv",
            row.names = F, col.names = F,quote = F )
write.table(as.data.frame(NasalCFW1282X@meta.data$celltype_labelsApr22),
            "Outputs_26NasalCFd508_W1282X_wt/CellIdentities_NasalCFW1282X_5Samples_labeledApr22_forSTREAM.tsv",
            row.names = F, col.names = F,quote = F )
write.table(as.data.frame(NasalNonCF@meta.data$celltype_labelsApr22),
            "Outputs_26NasalCFd508_W1282X_wt/CellIdentities_NasalNonCF_10Samples_labeledApr22_forSTREAM.tsv",
            row.names = F, col.names = F,quote = F )


