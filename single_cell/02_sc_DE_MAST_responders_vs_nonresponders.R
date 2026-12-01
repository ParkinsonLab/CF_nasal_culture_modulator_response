####################################################################################################
# 02 | Differential expression (MAST) between ETI responders (n=7) and non-responders (n=4) among the
#      11 CF-F508del scRNA-seq samples, for two read-outs of the functional response
#      (Fsk+VX-770 stimulation and CFTRinh-172 sensitive current); all cells together and per cell type.
# 
# Runs on         : PART A and B on the HPC cluster (Niagara), PART C on a local computer
# Structure       : PART A - all CF-F508del cells; PART B - within each cell type; PART C - combine the per-cell-type
#                   tables and keep significant genes. Responder groups (donor IDs) are defined in PART A and B.
# Inputs          : Nasal26Sample.SCTintegrated_..._labeled_Apr22.rds (from 01), Human_GOBP_AllPathways_..._2019_symbol.gmt.txt
# Outputs         : MAST_out/DEgenes_MAST_labeledApr22_Nasal11CFd508_all_<Fsk770|Inh>_respondersVSnonresponders_.tsv
#                     -> used by 04 (common DEG signatures scored on the UMAP in 05)
#                   MAST_out/DEgenes_MAST_labeledApr22_Nasal11CFd508_<celltype>_<Fsk770|Inh>_respondersVSnonresponders_.tsv
#                   DEgenes_sign_11NasalCFd508_byCelltype_2treatments_Fsk770_Inh_resp_vs_nonresp.txt
#                     -> used by 11 (single-cell modifier-gene dot plot)
#                   fgsea_out/*.tsv (GO:BP fgsea of the single-cell DEGs; not shown in the manuscript)
####################################################################################################

## ---- PATHS ----------------------------------------------------------------------
# Set these two folders before running. Each must contain the project sub-folders used below
# (ScRNAseq_CF_data/, RNAseq_analysis/, RNAseq_analysis_v2023/, ...). Relative paths further down
# depend on the setwd() calls, as in the original analysis.
PROJECT_DIR <- "."   # project folder on the local computer
CLUSTER_DIR <- "."   # project folder on the compute cluster (steps marked 'Niagara' / 'ON NIAGARA')
## ---- END PATHS ------------------------------------------------------------------

## =======================================================================================
## PART A (Niagara): MAST responders vs non-responders, all CF-F508del cells together
## =======================================================================================
library(fgsea)
library(Seurat)
library(MAST)
setwd(file.path(CLUSTER_DIR, "ScRNAseq_CF_data/Datasets_rawdata/Outputs_26NasalCFd508_W1282X_wt/"))
Nasal26Sample.integrated <- readRDS(file.path(CLUSTER_DIR, "ScRNAseq_CF_data/Datasets_rawdata/Outputs_26NasalCFd508_W1282X_wt/Nasal26Sample.SCTintegrated_refbased09_26_57_75_23_352_4V3_40PC_res1.1_labeled_Apr22.rds"))


###########################################################################
####################### RUN MAST WITHIN SEURAT ############################
####################### AND FGSEA ON DE GENES  ############################
################ FOR CFdel508 RESPONDERS VS NON-RESPONDERS ################

Nasal11CFdel508sample <- subset(Nasal26Sample.integrated, subset = genotype.ident == "CF_d508" )
print(Nasal11CFdel508sample@meta.data$orig.ident)

# create responders identity class in metadata and replace idents with it
Nasal11CFdel508sample@meta.data$fsk770_response <- "Responder"
Nasal11CFdel508sample@meta.data$fsk770_response[Nasal11CFdel508sample@meta.data$orig.ident %in%
                                                  c("CF060_CF", "CF085_CF",  "CF075_CF", "CF100_CF")] <- "Non-responder"

Nasal11CFdel508sample@meta.data$Inh_response  <- "Responder"
Nasal11CFdel508sample@meta.data$Inh_response[Nasal11CFdel508sample@meta.data$orig.ident %in%
                                      c( "CF085_CF",  "CF075_CF","CF009_CF","CF057_CF")] <- "Non-responder"


print(unique(Nasal11CFdel508sample@meta.data$Inh_response))

# Set new identity classes to an existing column in meta data.
# first, to fsk
Idents(object = Nasal11CFdel508sample) <- "fsk770_response"
levels(Nasal11CFdel508sample)

# Set default assay to RNA and logNormalize data
DefaultAssay(Nasal11CFdel508sample) <- "RNA"
Nasal11CFdel508sample <- NormalizeData(Nasal11CFdel508sample,
                                          normalization.method = "LogNormalize",
                                          scale.factor = 10000)

pathways.hallmark <- gmtPathways("../Human_GOBP_AllPathways_no_GO_iea_July_05_2019_symbol.gmt.txt")

# Run MAST for all vs all responders vs non-responders
de_mast_fsk_response <- FindMarkers(Nasal11CFdel508sample,
                                            ident.1 = "Responder",
                                            ident.2 = "Non-responder",
                                            test.use = "MAST",
                                            logfc.threshold = 0,
                                            min.pct = 0)
write.table(de_mast_fsk_response,
              file=paste0("MAST_out/DEgenes_MAST_labeledApr22_Nasal11CFd508_all_Fsk770_respondersVSnonresponders_",
                          ".tsv"),
              sep="\t", quote = F)

de_mast_fsk_response <- subset(de_mast_fsk_response, is.na(de_mast_fsk_response$p_val) == F)
  # de_mast_fsk_response.rnk <- data.table::data.table(cbind(rownames(de_mast_fsk_response),
  #                                                    (-log10(de_mast_fsk_response$p_val))*sign(de_mast_fsk_response$avg_logFC)))
de_mast_fsk_response.rnk <- data.table::data.table(cbind(rownames(de_mast_fsk_response),
                                                                 de_mast_fsk_response$avg_logFC))
de_mast_fsk_responseVector <- as.vector(as.numeric(as.character(de_mast_fsk_response.rnk$V2)))
names(de_mast_fsk_responseVector) <- de_mast_fsk_response.rnk$V1
fgseaRes_mast <- fgsea(pathways=pathways.hallmark, stats=de_mast_fsk_responseVector,
                         minSize=10,
                         maxSize=500,
                         nperm=10000)
fgseaRes_sign <- subset(fgseaRes_mast, (fgseaRes_mast$padj <= 0.1))
fgseaRes_sign$leadingEdge <- vapply(fgseaRes_sign$leadingEdge, paste, collapse = ", ", character(1L))
fgseaRes_sign <- fgseaRes_sign[order(-NES),]
write.table(fgseaRes_sign, sep = '\t', quote = F,
            paste0("fgsea_out/fgseaRes_sign_Nasal11CFd508_all_Fsk770_respondersVSnonresponders_perm10000.tsv"))


### repeat for Inh:
# Set new identity classes to an existing column in meta data.
# first, to fsk
Idents(object = Nasal11CFdel508sample) <- "Inh_response"
levels(Nasal11CFdel508sample)

# Run MAST for all vs all responders vs non-responders
de_mast_Inh_response <- FindMarkers(Nasal11CFdel508sample,
                                    ident.1 = "Responder",
                                    ident.2 = "Non-responder",
                                    test.use = "MAST",
                                    logfc.threshold = 0,
                                    min.pct = 0)
write.table(de_mast_Inh_response,
            file=paste0("MAST_out/DEgenes_MAST_labeledApr22_Nasal11CFd508_all_Inh_respondersVSnonresponders_",
                        ".tsv"),
            sep="\t", quote = F)

de_mast_Inh_response <- subset(de_mast_Inh_response, is.na(de_mast_Inh_response$p_val) == F)
# de_mast_Inh_response.rnk <- data.table::data.table(cbind(rownames(de_mast_Inh_response),
#                                                    (-log10(de_mast_Inh_response$p_val))*sign(de_mast_Inh_response$avg_logFC)))
de_mast_Inh_response.rnk <- data.table::data.table(cbind(rownames(de_mast_Inh_response),
                                                         de_mast_Inh_response$avg_logFC))
de_mast_Inh_responseVector <- as.vector(as.numeric(as.character(de_mast_Inh_response.rnk$V2)))
names(de_mast_Inh_responseVector) <- de_mast_Inh_response.rnk$V1
fgseaRes_mast <- fgsea(pathways=pathways.hallmark, stats=de_mast_Inh_responseVector,
                       minSize=10,
                       maxSize=500,
                       nperm=10000)
fgseaRes_sign <- subset(fgseaRes_mast, (fgseaRes_mast$padj <= 0.1))
fgseaRes_sign$leadingEdge <- vapply(fgseaRes_sign$leadingEdge, paste, collapse = ", ", character(1L))
fgseaRes_sign <- fgseaRes_sign[order(-NES),]
write.table(fgseaRes_sign, sep = '\t', quote = F,
            paste0("fgsea_out/fgseaRes_sign_Nasal11CFd508_all_Inh_respondersVSnonresponders_perm10000.tsv"))



## =======================================================================================
## PART B (Niagara): MAST responders vs non-responders within each cell type
## =======================================================================================
###########################################################################
####################### RUN MAST WITHIN SEURAT ############################
####################### AND FGSEA ON DE GENES  ############################
################ FOR CFdel508 RESPONDERS VS NON-RESPONDERS ################

Nasal11CFdel508sample <- subset(Nasal26Sample.integrated, subset = genotype.ident == "CF_d508" )
print(Nasal11CFdel508sample@meta.data$orig.ident)

# create responders identity class in metadata and replace idents with it
Nasal11CFdel508sample@meta.data$fsk770_response <- "Responder"
Nasal11CFdel508sample@meta.data$fsk770_response[Nasal11CFdel508sample@meta.data$orig.ident %in%
                                                  c("CF060_CF", "CF085_CF",  "CF075_CF", "CF100_CF")] <- "Non-responder"

Nasal11CFdel508sample@meta.data$Inh_response  <- "Responder"
Nasal11CFdel508sample@meta.data$Inh_response[Nasal11CFdel508sample@meta.data$orig.ident %in%
                                               c( "CF085_CF",  "CF075_CF","CF009_CF","CF057_CF")] <- "Non-responder"


# create response.ident + cell type identity class in metadata and replace idents with it
Nasal11CFdel508sample@meta.data$fsk770response.celltype_labelsApr22 <-
  paste0(Nasal11CFdel508sample@meta.data$celltype_labelsApr22, "_", Nasal11CFdel508sample@meta.data$fsk770_response)
Nasal11CFdel508sample@meta.data$fsk770response.celltype_labelsApr22  <-
  as.factor(Nasal11CFdel508sample@meta.data$fsk770response.celltype_labelsApr22)

Nasal11CFdel508sample@meta.data$Inhresponse.celltype_labelsApr22 <-
  paste0(Nasal11CFdel508sample@meta.data$celltype_labelsApr22, "_", Nasal11CFdel508sample@meta.data$Inh_response)
Nasal11CFdel508sample@meta.data$Inhresponse.celltype_labelsApr22  <-
  as.factor(Nasal11CFdel508sample@meta.data$Inhresponse.celltype_labelsApr22)


# Set new identity classes to an existing column in meta data
#fsk770 response first
Idents(object = Nasal11CFdel508sample) <- "fsk770response.celltype_labelsApr22"
levels(Nasal11CFdel508sample)

# Set default assay to RNA and logNormalize data
DefaultAssay(Nasal11CFdel508sample) <- "RNA"
Nasal11CFdel508sample <- NormalizeData(Nasal11CFdel508sample,
                                       normalization.method = "LogNormalize",
                                       scale.factor = 10000)

pathways.hallmark <- gmtPathways("../Human_GOBP_AllPathways_no_GO_iea_July_05_2019_symbol.gmt.txt")

# Run MAST for each celltype responders vs non-responders
for (celltype in as.character(unique(Nasal11CFdel508sample@meta.data$celltype_labelsApr22))) {
  print(celltype)

  de_mast_fsk_response <- FindMarkers(Nasal11CFdel508sample,
                                      ident.1 = paste0(celltype, "_Responder"),
                                      ident.2 = paste0(celltype, "_Non-responder"),
                                      test.use = "MAST",
                                      logfc.threshold = 0,
                                      min.pct = 0)
  write.table(de_mast_fsk_response,
              file=paste0("MAST_out/DEgenes_MAST_labeledApr22_Nasal11CFd508_",
                          gsub(' ','',celltype),
                          "_Fsk770_respondersVSnonresponders_",
                          ".tsv"),
              sep="\t", quote = F)

  de_mast_fsk_response <- subset(de_mast_fsk_response, is.na(de_mast_fsk_response$p_val) == F)
  # de_mast_fsk_response.rnk <- data.table::data.table(cbind(rownames(de_mast_fsk_response),
  #                                                    (-log10(de_mast_fsk_response$p_val))*sign(de_mast_fsk_response$avg_logFC)))
  de_mast_fsk_response.rnk <- data.table::data.table(cbind(rownames(de_mast_fsk_response),
                                                           de_mast_fsk_response$avg_logFC))
  de_mast_fsk_responseVector <- as.vector(as.numeric(as.character(de_mast_fsk_response.rnk$V2)))
  names(de_mast_fsk_responseVector) <- de_mast_fsk_response.rnk$V1
  fgseaRes_mast <- fgsea(pathways=pathways.hallmark, stats=de_mast_fsk_responseVector,
                         minSize=10,
                         maxSize=500,
                         nperm=10000)
  fgseaRes_sign <- subset(fgseaRes_mast, (fgseaRes_mast$padj <= 0.1))
  fgseaRes_sign$leadingEdge <- vapply(fgseaRes_sign$leadingEdge, paste, collapse = ", ", character(1L))
  fgseaRes_sign <- fgseaRes_sign[order(-NES),]
  write.table(fgseaRes_sign, sep = '\t', quote = F,
              paste0("fgsea_out/fgseaRes_sign_Nasal11CFd508_",
                     gsub(' ','',celltype),
                     "_Fsk770_respondersVSnonresponders_perm10000.tsv"))
}

### repeat for Inh:
# Set new identity classes to an existing column in meta data.
# first, to fsk
Idents(object = Nasal11CFdel508sample) <- "Inhresponse.celltype_labelsApr22"
levels(Nasal11CFdel508sample)

# Run MAST for all vs all responders vs non-responders
for (celltype in as.character(unique(Nasal11CFdel508sample@meta.data$celltype_labelsApr22))) {
  print(celltype)
  de_mast_Inh_response <- FindMarkers(Nasal11CFdel508sample,
                                      ident.1 = paste0(celltype, "_Responder"),
                                      ident.2 = paste0(celltype, "_Non-responder"),
                                      test.use = "MAST",
                                      logfc.threshold = 0,
                                      min.pct = 0)
  write.table(de_mast_Inh_response,
              file=paste0("MAST_out/DEgenes_MAST_labeledApr22_Nasal11CFd508",
                          gsub(' ','',celltype),
                          "_Inh_respondersVSnonresponders_",
                          ".tsv"),
              sep="\t", quote = F)

  de_mast_Inh_response <- subset(de_mast_Inh_response, is.na(de_mast_Inh_response$p_val) == F)
  # de_mast_Inh_response.rnk <- data.table::data.table(cbind(rownames(de_mast_Inh_response),
  #                                                    (-log10(de_mast_Inh_response$p_val))*sign(de_mast_Inh_response$avg_logFC)))
  de_mast_Inh_response.rnk <- data.table::data.table(cbind(rownames(de_mast_Inh_response),
                                                           de_mast_Inh_response$avg_logFC))
  de_mast_Inh_responseVector <- as.vector(as.numeric(as.character(de_mast_Inh_response.rnk$V2)))
  names(de_mast_Inh_responseVector) <- de_mast_Inh_response.rnk$V1
  fgseaRes_mast <- fgsea(pathways=pathways.hallmark, stats=de_mast_Inh_responseVector,
                         minSize=10,
                         maxSize=500,
                         nperm=10000)
  fgseaRes_sign <- subset(fgseaRes_mast, (fgseaRes_mast$padj <= 0.1))
  fgseaRes_sign$leadingEdge <- vapply(fgseaRes_sign$leadingEdge, paste, collapse = ", ", character(1L))
  fgseaRes_sign <- fgseaRes_sign[order(-NES),]
  write.table(fgseaRes_sign, sep = '\t', quote = F,
              paste0("fgsea_out/fgseaRes_sign_Nasal11CFd508_",
                     gsub(' ','',celltype),
                     "_Inh_respondersVSnonresponders_perm10000.tsv"))
}


## =======================================================================================
## PART C (local): combine per-cell-type DEG tables and keep significant genes
## =======================================================================================
library(pheatmap)
library(ggplot2)
library(dplyr)
library(cowplot)
library(reshape2)
library(circlize)
library(ComplexHeatmap)

setwd(file.path(PROJECT_DIR, "ScRNAseq_CF_data/Outputs_26NasalCFd508_W1282X_wt_Seurat3niagara"))
#############################################################################
##############     CELLTYPE CATEGORIES    ###################################
#############################################################################
path_to_DEgenes = file.path(PROJECT_DIR, "ScRNAseq_CF_data/Outputs_26NasalCFd508_W1282X_wt_Seurat3niagara/MAST_out/")

Do_DEgenes_table <- function(file, pattern) {
  celltype <- strsplit(stringr::str_remove(file, paste0("_", pattern,"_respondersVSnonresponders_.tsv")),
                       "Nasal11CFd508_")[[1]][2]
  DE_table_CFresp_vs_nonresp <- read.table(paste0(path_to_DEgenes, file))
  DE_table_CFresp_vs_nonresp$cellType <- celltype
  DE_table_CFresp_vs_nonresp$gene <- rownames(DE_table_CFresp_vs_nonresp)
  DE_table_CFresp_vs_nonresp$treatment <- pattern
  return(DE_table_CFresp_vs_nonresp)
}

patterns <- c("Inh","Fsk770")
MAST_DEgenes_2treatments_resp_vs_nonresp_celltype <- data.frame()
for (pattern in patterns) {
  files_pattern <- list.files(path=path_to_DEgenes,pattern = pattern)
  for (file in files_pattern) {
    if ( length(grep("all", file)) > 0 ) { next }
    MAST_DEgenes <- Do_DEgenes_table(file,pattern)
    MAST_DEgenes_2treatments_resp_vs_nonresp_celltype <-
      rbind(MAST_DEgenes_2treatments_resp_vs_nonresp_celltype, MAST_DEgenes)
  }
}

# keep only significant DE genes:
MAST_DEgenes_2treatments_resp_vs_nonresp_celltype <- subset(MAST_DEgenes_2treatments_resp_vs_nonresp_celltype,
                                                            MAST_DEgenes_2treatments_resp_vs_nonresp_celltype$p_val_adj < 0.05)

write.table(MAST_DEgenes_2treatments_resp_vs_nonresp_celltype,
            "DEgenes_sign_11NasalCFd508_byCelltype_2treatments_Fsk770_Inh_resp_vs_nonresp.txt",
            sep = '\t', row.names = F, quote=F)

MAST_DEgenes_2treatments_resp_vs_nonresp_celltype_logFC0.5 <-
  subset(MAST_DEgenes_2treatments_resp_vs_nonresp_celltype, abs(MAST_DEgenes_2treatments_resp_vs_nonresp_celltype$avg_logFC) > 0.5)

write.table(MAST_DEgenes_2treatments_resp_vs_nonresp_celltype_logFC0.5,
            "DEgenes_sign_11NasalCFd508_byCelltype_2treatments_Fsk770_Inh_resp_vs_nonresp_logFC0.5.txt",
            sep = '\t', row.names = F, quote=F)

