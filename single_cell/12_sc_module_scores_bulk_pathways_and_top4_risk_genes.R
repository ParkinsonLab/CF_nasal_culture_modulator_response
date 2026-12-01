####################################################################################################
# 12 | Per-cell module scores (Seurat AddModuleScore, SCT assay) in the 11 CF-F508del scRNA-seq samples for
#      (a) leading-edge genes of selected Reactome pathways enriched in bulk RNA-seq responders vs non-responders
#          (from 08), and (b) the 4 top bulk DEGs of poor responders (FN1, LCN2, C3, OLFM4).
# 
# Runs on         : HPC cluster (Niagara)
# Produces        : Per-cell score tables plotted as ridge plots in 13; Methods 'Module score calculation'.
# Inputs          : Nasal11CFdel508_subset_from26integratedSamples.rds (26-sample object from 01 subset to CF-F508del)
#                   fgseaResMultilevelCollapsedMain_REACTOME_sign_bulkRNAseq_<CFTRInh|Fsk>_10topresp_vs_10nonresp_*.tsv (08)
# Outputs         : ModuleScoresTable_11NasalCFd508_SCTassay_subsetOfBulkPathways_<CFTRInh|Fsk770>_dec2023.tsv
#                   ModuleScoresTable_11NasalCFd508_SCTassay_top4genes_bulk_nonresponders_LCN2_C3_FN1_OLFM4.tsv
####################################################################################################

## ---- PATHS ----------------------------------------------------------------------
# Set these two folders before running. Each must contain the project sub-folders used below
# (ScRNAseq_CF_data/, RNAseq_analysis/, RNAseq_analysis_v2023/, ...). Relative paths further down
# depend on the setwd() calls, as in the original analysis.
PROJECT_DIR <- "."   # project folder on the local computer
CLUSTER_DIR <- "."   # project folder on the compute cluster (steps marked 'Niagara' / 'ON NIAGARA')
## ---- END PATHS ------------------------------------------------------------------

library(Seurat)
library(dplyr)
library(reshape2)
library(cowplot)
library(RColorBrewer)
library(wesanderson)
library(ggplot2)

## ==============================================================================================
#################################################################################################
############ pathways derived from fgsea for bulkRNAseq 10 responders vs 10 non-responders ######
############          OPTIMIZED - GOING THROUGH ALL PATHWAYS IN A LOOP                ###########
#################################################################################################
## ==============================================================================================
## UPD: DECEMBER 2023
## ==============================================================================================
## ==============================================================================================
setwd(file.path(CLUSTER_DIR, "ScRNAseq_CF_data/Datasets_rawdata/Outputs_26NasalCFd508_W1282X_wt"))
fgseaRes_multilevel_resp_vs_nonresp_CFTRInh <- read.table(file.path(CLUSTER_DIR, "RNAseq_analysis/fgseaResMultilevelCollapsedMain_REACTOME_sign_bulkRNAseq_CFTRInh_10topresp_vs_10nonresp_rankedBySignLogFCxlogPval_allDEgenes_SUBSET.tsv"),
                                                          sep='\t',header=T)
fgseaRes_multilevel_resp_vs_nonresp_Fsk <- read.table(file.path(CLUSTER_DIR, "RNAseq_analysis/fgseaResMultilevelCollapsedMain_REACTOME_sign_bulkRNAseq_Fsk_10topresp_vs_10nonresp_rankedBysignLogFCxlogPval_allDEgenes_SUBSET.tsv"),
                                                      sep='\t',header=T)
Nasal11CFdel508 <- readRDS("Nasal11CFdel508_subset_from26integratedSamples.rds")

# create responders identity class in metadata and replace idents with it
Nasal11CFdel508@meta.data$fsk770_response <- "Responder"

Nasal11CFdel508@meta.data$fsk770_response[Nasal11CFdel508@meta.data$orig.ident %in%
                                            c("CF060_CF", "CF085_CF",  "CF075_CF", "CF100_CF")] <- "Non-responder"

Nasal11CFdel508@meta.data$Inh_response <- "Responder"

Nasal11CFdel508@meta.data$Inh_response[Nasal11CFdel508@meta.data$orig.ident %in%
                                         c( "CF085_CF",  "CF075_CF","CF009_CF","CF057_CF")] <- "Non-responder"


# DefaultAssay(Nasal11CFdel508) <- "integrated"
DefaultAssay(Nasal11CFdel508) <- "SCT"
#### for CFTR Inh
ModuleScoresTable_CFTRInh_subsetOfBulkPathways <- cbind(as.character(Nasal11CFdel508@meta.data$celltype_labelsApr22),
                                                       Nasal11CFdel508@meta.data$orig.ident)
colnames(ModuleScoresTable_CFTRInh_subsetOfBulkPathways) <- c("CellType", "Patient")

pdf("FeaturePlot_ModuleScore_top10resp_vs_top10nonresp_bulkfgsea_CFTRInh_pathways_SUBSETdec2023_Nasal11CFd508_SCTassay_min0.5_max4.5.pdf", width = 10, height = 10)

# pdf("FeaturePlot_ModuleScore_top10resp_vs_top10nonresp_bulkfgsea_CFTRInh_pathways_SUBSETdec2023_Nasal11CFd508_integratedassay_min0.5_max4.5.pdf", width = 10, height = 10)
for (pathway in unique(fgseaRes_multilevel_resp_vs_nonresp_CFTRInh$pathway)) {
  pathway_geneset <- dput(strsplit(as.character(fgseaRes_multilevel_resp_vs_nonresp_CFTRInh$leadingEdge[
    as.character(fgseaRes_multilevel_resp_vs_nonresp_CFTRInh$pathway) == pathway]), ', ')[[1]])

  pathway_geneset_list <- list(pathway_geneset)
  enrich.name <- pathway
  Nasal11CFdel508 <- AddModuleScore(Nasal11CFdel508,
                                               features = pathway_geneset_list,
                                               pool = NULL,
                                               k = FALSE,
                                               name = enrich.name,
                                               seed = 1)


  fp <- FeaturePlot(object = Nasal11CFdel508,
                    features = paste0(gsub(" |-|\\(|\\)|\\/", "\\.",pathway), "1"),
                    cols = wes_palette("Zissou1"),
                    pt.size = 1
  ) & theme(legend.position = "right") & scale_color_gradientn(colours = wes_palette("Zissou1"), limits = c(0.5,4.5))
  plot(fp)

  ModuleScoresTable_CFTRInh_subsetOfBulkPathways <- cbind(ModuleScoresTable_CFTRInh_subsetOfBulkPathways,
                                                         Nasal11CFdel508@meta.data[[paste0(gsub(" |-|\\(|\\)|\\/", "\\.",pathway), "1")]])
  colnames(ModuleScoresTable_CFTRInh_subsetOfBulkPathways)[length(colnames(ModuleScoresTable_CFTRInh_subsetOfBulkPathways))] <-
    pathway

}
dev.off()

# write.table(ModuleScoresTable_CFTRInh_subsetOfBulkPathways,
#             "ModuleScoresTable_11NasalCFd508_integratedassay_subsetOfBulkPathways_CFTRInh_dec2023.tsv", sep = '\t', quote = F)

write.table(ModuleScoresTable_CFTRInh_subsetOfBulkPathways,
            "ModuleScoresTable_11NasalCFd508_SCTassay_subsetOfBulkPathways_CFTRInh_dec2023.tsv", sep = '\t', quote = F)


### repeat for Fsk770:
ModuleScoresTable_Fsk770_subsetOfBulkPathways <- cbind(as.character(Nasal11CFdel508@meta.data$celltype_labelsApr22),
                                                       Nasal11CFdel508@meta.data$orig.ident)
colnames(ModuleScoresTable_Fsk770_subsetOfBulkPathways) <- c("CellType", "Patient")

pdf("FeaturePlot_ModuleScore_top10resp_vs_top10nonresp_bulkfgsea_Fsk770_pathways_SUBSETdec2023_Nasal11CFd508_SCTassay_min0.5_max4.5.pdf", width = 10, height = 10)

# pdf("FeaturePlot_ModuleScore_top10resp_vs_top10nonresp_bulkfgsea_Fsk770_pathways_SUBSETdec2023_Nasal11CFd508_integratedassay_min0.5_max4.5.pdf", width = 10, height = 10)
for (pathway in unique(fgseaRes_multilevel_resp_vs_nonresp_Fsk$pathway)) {
  pathway_geneset <- dput(strsplit(as.character(fgseaRes_multilevel_resp_vs_nonresp_Fsk$leadingEdge[
    as.character(fgseaRes_multilevel_resp_vs_nonresp_Fsk$pathway) == pathway]), ', ')[[1]])

  pathway_geneset_list <- list(pathway_geneset)
  enrich.name <- pathway
  Nasal11CFdel508 <- AddModuleScore(Nasal11CFdel508,
                                               features = pathway_geneset_list,
                                               pool = NULL,
                                               k = FALSE,
                                               name = enrich.name,
                                               seed = 1)


  fp <- FeaturePlot(object = Nasal11CFdel508,
                    features = paste0(gsub(" |-|\\(|\\)|\\/", "\\.",pathway), "1"),
                    cols = wes_palette("Zissou1"),
                    pt.size = 1
  ) & theme(legend.position = "right") & scale_color_gradientn(colours = wes_palette("Zissou1"), limits = c(0.5,4.5))
  plot(fp)

  ModuleScoresTable_Fsk770_subsetOfBulkPathways <- cbind(ModuleScoresTable_Fsk770_subsetOfBulkPathways,
                                                         Nasal11CFdel508@meta.data[[paste0(gsub(" |-|\\(|\\)|\\/", "\\.",pathway), "1")]])
  colnames(ModuleScoresTable_Fsk770_subsetOfBulkPathways)[length(colnames(ModuleScoresTable_Fsk770_subsetOfBulkPathways))] <-
    pathway

}
dev.off()

# write.table(ModuleScoresTable_Fsk770_subsetOfBulkPathways,
#             "ModuleScoresTable_11NasalCFd508_integratedassay_subsetOfBulkPathways_Fsk770_dec2023.tsv", sep = '\t', quote = F)

write.table(ModuleScoresTable_Fsk770_subsetOfBulkPathways,
            "ModuleScoresTable_11NasalCFd508_SCTassay_subsetOfBulkPathways_Fsk770_dec2023.tsv", sep = '\t', quote = F)


########################################################################################################
########################## GET MODULE SCORES OF 4 GENES: FN1, LCN2, C3 and OLFM4
########################################################################################################
geneset_top4genes_bulk <- c("FN1", "LCN2", "C3" , "OLFM4")
geneset_top4genes_bulk_list <- list(geneset_top4genes_bulk)

# DefaultAssay(Nasal11CFdel508) <- "integrated"
DefaultAssay(Nasal11CFdel508) <- "SCT"

enrich.name <- "Top4genes_nonresponders_bulkRNAseq"
Nasal11CFdel508 <- AddModuleScore(Nasal11CFdel508,
                                           features = geneset_top4genes_bulk_list,
                                           pool = NULL,
                                           k = FALSE,
                                           name = enrich.name,
                                           seed = 1)

ModuleScoresTable_top4genes_bulk_nonresp <- cbind(as.character(Nasal11CFdel508@meta.data$celltype_labelsApr22),
                                                       Nasal11CFdel508@meta.data$orig.ident,
                                                  Nasal11CFdel508@meta.data$Top4genes_nonresponders_bulkRNAseq1)
colnames(ModuleScoresTable_top4genes_bulk_nonresp) <- c("CellType", "Patient", "ModuleScore_top4genes_bulk")
write.table(ModuleScoresTable_top4genes_bulk_nonresp,
            "ModuleScoresTable_11NasalCFd508_integratedassay_top3genes_bulk_nonresponders_LCN2_C3_FN1.tsv", sep = '\t', quote=F)

write.table(ModuleScoresTable_top4genes_bulk_nonresp,
            "ModuleScoresTable_11NasalCFd508_SCTassay_top4genes_bulk_nonresponders_LCN2_C3_FN1_OLFM4.tsv", sep = '\t', quote=F)


