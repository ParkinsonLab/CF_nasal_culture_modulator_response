####################################################################################################
# 11 | (a) CF modifier genes among DEGs of poor vs strong responders (bulk) and per cell type (single-cell);
#      (b) predicted cell-type composition (CIBERSORTx) ordered by the 30-gene risk module score; (c) composition
#      and risk score by chronic Pseudomonas aeruginosa (PAO) infection: PERMANOVA, betadisper, Dirichlet regression.
# 
# Runs on         : local computer
# Produces        : Dot plot of CF modifier genes differentially expressed in poor vs strong responders, bulk
#                   (DotPlot_ModifierGenes_SCsignDEG_byTreatment.pdf) and per cell type in single-cell data
#                   (DotPlot_ModifierGenes_signDEG_scRNAseq_byCellType_byTreatment.pdf); bar plot ranking donors by the
#                   30-gene risk module score; stacked bars of predicted cell-type fractions ordered by that score
#                   (RelativeAbundance_CibersortxEstimated_37CFSamples_late_orderedByModuleScore30DEGs_Feb2024.pdf);
#                   predicted fractions in PAO-infected vs non-infected donors with Dirichlet p-values
#                   (RelAbundanceBarPlot_..._CFlate_wDirichletPvals_byInfectionPAO.pdf); distance to centroid (betadisper).
# Inputs          : ModifierGeneList_0224.xlsx, DEgenes_*_top10resp_vs_top10nonresp_baseMean50.csv (07),
#                   DEgenes_sign_11NasalCFd508_byCelltype_2treatments_Fsk770_Inh_resp_vs_nonresp.txt (02),
#                   SampleIDs_chronicInfection_PAO.xlsx, CIBERSORTx_Job42_*.txt, ModuleScoreTable_top30DEGs_*.csv (see 10)
####################################################################################################

## ---- PATHS ----------------------------------------------------------------------
# Set these two folders before running. Each must contain the project sub-folders used below
# (ScRNAseq_CF_data/, RNAseq_analysis/, RNAseq_analysis_v2023/, ...). Relative paths further down
# depend on the setwd() calls, as in the original analysis.
PROJECT_DIR <- "."   # project folder on the local computer
CLUSTER_DIR <- "."   # project folder on the compute cluster (steps marked 'Niagara' / 'ON NIAGARA')
## ---- END PATHS ------------------------------------------------------------------

library(tidyverse)
library(Seurat)
library(dplyr)
library(ggtext)
library(reshape2)
library(cowplot)
library(ggplot2)
library(network)
library(sna)
library(ndtv)
library(igraph)
library(RCy3)
library(DirichletReg)
library(vegan)
library(DESeq2)

######################################################################################
############################## MODIFIER GENES  FEB 2024 ##############################
######################################################################################

DEgenes_20samples_FSKresponse <- read.csv(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DEgenes_FSK770response_top10resp_vs_top10nonresp_baseMean50.csv"))
DEgenes_20samples_CFTRInhresponse <- read.csv(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DEgenes_CFTRInhresponse_top10resp_vs_top10nonresp_baseMean50.csv"))

DEgenes_11CFd508_scRNAseq_resp_vs_nonresp_2treatments <-
  read.table(file.path(PROJECT_DIR, "ScRNAseq_CF_data/Outputs_26NasalCFd508_W1282X_wt_Seurat3niagara/DEgenes_sign_11NasalCFd508_byCelltype_2treatments_Fsk770_Inh_resp_vs_nonresp.txt"),
             sep ='\t', header=T)

ModifierGenes_list <- readxl::read_xlsx(file.path(PROJECT_DIR, "ScRNAseq_CF_data/ModifierGeneList_0224.xlsx"))

ModifierGenes_signDEG_scRNAseq_byCellType_2treatments <-
  DEgenes_11CFd508_scRNAseq_resp_vs_nonresp_2treatments[which(DEgenes_11CFd508_scRNAseq_resp_vs_nonresp_2treatments$gene %in% ModifierGenes_list$gene &
                                                                DEgenes_11CFd508_scRNAseq_resp_vs_nonresp_2treatments$p_val_adj < 0.05),]


# ModifierGenes_signDEG_bulkFSKresponse <- DEgenes_20samples_FSKresponse[which(DEgenes_20samples_FSKresponse$gene %in% ModifierGenes_list$gene &
#                                                                                DEgenes_20samples_FSKresponse$padj < 0.05),]
# ModifierGenes_signDEG_bulkCFTRInhresponse <- DEgenes_20samples_CFTRInhresponse[which(DEgenes_20samples_CFTRInhresponse$gene %in% ModifierGenes_list$gene &
#                                                                                        DEgenes_20samples_CFTRInhresponse$padj < 0.05),]
#
# ModifierGenes_signDEG_bulkFSKresponse$treatment <- "Fsk770"
# ModifierGenes_signDEG_bulkCFTRInhresponse$treatment <- "Inh"
# ModifierGenes_signDEG_bulk_2treatments <- rbind(ModifierGenes_signDEG_bulkFSKresponse,ModifierGenes_signDEG_bulkCFTRInhresponse)

ModifierGenes_SCsignDEG_bulkFSKresponse <- DEgenes_20samples_FSKresponse[which(DEgenes_20samples_FSKresponse$gene %in% ModifierGenes_signDEG_scRNAseq_byCellType_2treatments$gene),]
ModifierGenes_SCsignDEG_bulkCFTRInhresponse <- DEgenes_20samples_CFTRInhresponse[which(DEgenes_20samples_CFTRInhresponse$gene %in% ModifierGenes_signDEG_scRNAseq_byCellType_2treatments$gene),]

ModifierGenes_SCsignDEG_bulkFSKresponse$treatment <- "Fsk770"
ModifierGenes_SCsignDEG_bulkCFTRInhresponse$treatment <- "Inh"
ModifierGenes_SCsignDEG_bulk_2treatments <- rbind(ModifierGenes_SCsignDEG_bulkFSKresponse,ModifierGenes_SCsignDEG_bulkCFTRInhresponse)


ModifierGenes_signDEG_scRNAseq_byCellType_2treatments$cellType <- factor(ModifierGenes_signDEG_scRNAseq_byCellType_2treatments$cellType,
                                                                levels = c("MKI67+basalprogenitors","EarlyBasal",
                                                                           "Basal1","Basal2","KRT14+Basal",
                                                                           "Suprabasal1" , "Suprabasal2",
                                                                           "Club1", "Club2", "Club3", "Club4", "Club5",
                                                                           "Goblet>ciliated", "FOXN4+cells",
                                                                           "Ciliated1", "Ciliated2", "Ciliated3", "Ciliated4", "Ciliated5",
                                                                           "Ionocytes","Brush"))
ModifierGenes_signDEG_scRNAseq_byCellType_2treatments$data_type <- "scRNAseq"
ModifierGenes_SCsignDEG_bulk_2treatments$data_type <- "bulkRNAseq"

# convert logFC in single-cell data to log2FC before joining two tables
ModifierGenes_signDEG_scRNAseq_byCellType_2treatments$FC <- exp(1)^ModifierGenes_signDEG_scRNAseq_byCellType_2treatments$avg_logFC
ModifierGenes_signDEG_scRNAseq_byCellType_2treatments$log2FoldChange <- log2(ModifierGenes_signDEG_scRNAseq_byCellType_2treatments$FC)

ModifierGenes_SCsignDEG_bulk_2treatments$cellType <- ModifierGenes_SCsignDEG_bulk_2treatments$treatment
colnames(ModifierGenes_SCsignDEG_bulk_2treatments)[6] <- "p_val_adj"

# merge two tables for plotting:
ModifierGenes_bulk_scRNAseq_2treatments_toPlot <- rbind(ModifierGenes_SCsignDEG_bulk_2treatments[,c("log2FoldChange", "p_val_adj","gene", "treatment", "data_type", "cellType")],
                                                        ModifierGenes_signDEG_scRNAseq_byCellType_2treatments[,c("log2FoldChange", "p_val_adj","gene", "treatment", "data_type", "cellType")])


ModifierGenes_bulk_scRNAseq_2treatments_toPlot$cellType <- factor(ModifierGenes_bulk_scRNAseq_2treatments_toPlot$cellType,
                    levels = c("MKI67+basalprogenitors","EarlyBasal",
                               "Basal1","Basal2","KRT14+Basal",
                               "Suprabasal1" , "Suprabasal2",
                               "Club1", "Club2", "Club3", "Club4", "Club5",
                               "Goblet>ciliated", "FOXN4+cells",
                               "Ciliated1", "Ciliated2", "Ciliated3", "Ciliated4", "Ciliated5",
                               "Ionocytes","Brush"))

#### plot the genes logFC and pvalues as a dotplot:
dotplot_modifiersDEG_scRNAseq <- ggplot(ModifierGenes_signDEG_scRNAseq_byCellType_2treatments,
                                   aes(x=cellType,
                                       y = factor(gene),
                                       color = avg_logFC, size = -log10(p_val_adj))) +
  geom_point() +
  cowplot::theme_cowplot() +
  facet_grid( . ~ treatment) +
  theme(axis.line  = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1),
        axis.ticks = element_blank(),
        axis.text.y = element_text(size = 10)) +
  scale_color_gradient2(low = "midnightblue",mid = "gray94", high = "#ad0303",midpoint = 0)

dotplot_modifiersDEG_bulkRNAseq <- ggplot(ModifierGenes_signDEG_bulk_2treatments,
                                        aes(x=treatment,
                                            y = factor(gene),
                                            color = log2FoldChange, size = -log10(padj))) +
  geom_point() +
  cowplot::theme_cowplot() +
  theme(axis.line  = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1, size =12),
        axis.ticks = element_blank(),
        axis.text.y = element_text(size = 12)) +
  scale_color_gradient2(low = "midnightblue",mid = "gray94", high = "#ad0303",midpoint = 0)

#### combine them for one plot:
dotplot_modifiersDEG_allGenes_SC <- ggplot(ModifierGenes_bulk_scRNAseq_2treatments_toPlot[which(ModifierGenes_bulk_scRNAseq_2treatments_toPlot$data_type == "scRNAseq"),],
                                        aes(x=cellType,
                                            y = factor(gene),
                                            color = log2FoldChange, size = -log10(p_val_adj))) +
  geom_point() +
  theme_bw() +
  # cowplot::theme_cowplot() +
  facet_grid( . ~ treatment) +
  theme(axis.line  = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        legend.text = element_text(size =14),
        legend.title = element_text(size =15),
        panel.grid = element_blank(),
        panel.border = element_rect(linewidth = 1),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1,size=19),
        axis.ticks = element_blank(),
        axis.text.y = element_text(size = 19)) +
  scale_color_gradient2(low = "midnightblue",mid = "gray94", high = "#ad0303",midpoint = 0)

dotplot_modifiersDEG_allGenes_bulk <- ggplot(ModifierGenes_bulk_scRNAseq_2treatments_toPlot[which(ModifierGenes_bulk_scRNAseq_2treatments_toPlot$data_type == "bulkRNAseq"),],
                                             aes(x=cellType,
                                                 y = factor(gene),
                                                 color = log2FoldChange, size = -log10(p_val_adj))) +
  geom_point() +
  theme_bw() +
  # cowplot::theme_cowplot() +
  facet_grid( . ~ treatment, space = "free", scales = "free") +
  theme(axis.line  = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        legend.text = element_text(size =14),
        legend.title = element_text(size =15),
        panel.grid = element_blank(),
        panel.border = element_rect(linewidth = 1),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1,size=17),
        axis.ticks = element_blank(),
        axis.text.y = element_text(size = 15)) +
  scale_color_gradient2(low = "#33154a",mid = "gray94", high = "#d64704",midpoint = 0)


pdf(file.path(PROJECT_DIR, "ScRNAseq_CF_data/Outputs_26NasalCFd508_W1282X_wt_Seurat3niagara/Plots/DotPlot_ModifierGenes_signDEG_scRNAseq_byCellType_byTreatment.pdf"),
    width = 9, height =8 )
dotplot_modifiersDEG_allGenes_SC
dev.off()

pdf(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DotPlot_ModifierGenes_SCsignDEG_byTreatment.pdf"),
    width = 5, height = 6 )
dotplot_modifiersDEG_allGenes_bulk
dev.off()


###########################################################################################
################       MODULE SCORES OF MODIFIER GENE SETS    #############################
#######################       INFECTED VS NON-INFECTED       ##############################
###########################################################################################
# load deseq_out objects for top10 resp vs top10 nonresp:
deseq_out_Fsk770 <- readRDS(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DeseqOut_responders_vs_nonresponders_thresh5_fsk770_Feb2023.rds"))
deseq_out_CFTRInh <- readRDS(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DeseqOut_responders_vs_nonresponders_thresh5_CFTRInh_Feb2023.rds"))

#### load CHRONIC INFECTION DATA
InfectionStatus <- readxl::read_xlsx(file.path(PROJECT_DIR, "ScRNAseq_CF_data/SampleIDs_chronicInfection_PAO.xlsx"))
InfectionStatus <- apply(InfectionStatus,2, function(x) gsub('\\*','',x))
InfectionStatus <- apply(InfectionStatus, 2,  function(x)  as.numeric(x))
InfectionStatus <- InfectionStatus[-1,]
InfectionStatus <- as.data.frame(InfectionStatus)
InfectionStatus$ShortSampleName <- NA
for (sample in as.numeric(InfectionStatus$Sample)) {
  if (sample < 10) {
    InfectionStatus$ShortSampleName[InfectionStatus$Sample == sample] <- paste0("CF00",sample,"N1C")
  }
  if (sample >= 10 & sample < 100) {
    InfectionStatus$ShortSampleName[InfectionStatus$Sample == sample] <- paste0("CF0",sample,"N1C")
  }
  if (sample >=100) {
    InfectionStatus$ShortSampleName[InfectionStatus$Sample == sample] <- paste0("CF",sample,"N1C")
  }
}

colnames(InfectionStatus)[2:3] <- c("Infection_any","Infection_PAO")
InfectionStatus$sample <- InfectionStatus$ShortSampleName


AddGeneSetScore <- function(
  dds,  features,  pool = NULL,  nbin = 24,  ctrl = 100,  name = 'Set',  seed = 123) {
  if (!is.null(x = seed)) {
    set.seed(seed = seed)
  }

  `%||%` <- function(a, b) if (!is.null(a)) a else b

  object <- counts(dds)
  object.old <- object
  object <- object %||% object.old

  features <- list(features)
  features.old <- features

  if (is.null(x = features)) {
    stop("Missing input feature list")
  }
  features <- lapply(
    X = features,
    FUN = function(x) {
      missing.features <- setdiff(x = x, y = rownames(x = object))
      if (length(x = missing.features) > 0) {
        warning(
          "The following features are not present in the object: ",
          paste(missing.features, collapse = ", ")
        )
        warning(
          paste0("\n ",
                 paste(missing.features, collapse = ", "),
                 " dropped for calculating the geneset score."
          )
        )
      }
      return(intersect(x = x, y = rownames(x = object)))
    }
  )

  geneset.length <- length(x = features)

  pool <- pool %||% rownames(x = object)
  data.avg <- Matrix::rowMeans(x = object[pool, ])
  data.avg <- data.avg[order(data.avg)]
  data.cut <- cut_number(x = data.avg + rnorm(n = length(data.avg))/1e30, n = nbin, labels = FALSE, right = FALSE)
  names(x = data.cut) <- names(x = data.avg)
  ctrl.use <- vector(mode = "list", length = geneset.length)
  for (i in 1:geneset.length) {
    features.use <- features[[i]]
    for (j in 1:length(x = features.use)) {
      ctrl.use[[i]] <- c(
        ctrl.use[[i]],
        names(x = sample(
          x = data.cut[which(x = data.cut == data.cut[features.use[j]])],
          size = ctrl,
          replace = FALSE
        ))
      )
    }
  }
  ctrl.use <- lapply(X = ctrl.use, FUN = unique)
  ctrl.scores <- matrix(
    data = numeric(length = 1L),
    nrow = length(x = ctrl.use),
    ncol = ncol(x = object)
  )
  for (i in 1:length(ctrl.use)) {
    features.use <- ctrl.use[[i]]
    ctrl.scores[i, ] <- Matrix::colMeans(x = object[features.use, ])
  }
  features.scores <- matrix(
    data = numeric(length = 1L),
    nrow = geneset.length,
    ncol = ncol(x = object)
  )
  for (i in 1:geneset.length) {
    features.use <- features[[i]]
    data.use <- object[features.use, , drop = FALSE]
    features.scores[i, ] <- Matrix::colMeans(x = data.use)
  }
  features.scores.use <- features.scores - ctrl.scores
  rownames(x = features.scores.use) <- paste0(name, 1:geneset.length)
  features.scores.use <- as.data.frame(x = t(x = features.scores.use))

  range01 <- lapply(
    X = features.scores.use,
    FUN = function(x) {
      range01 <- (x-min(x))/(max(x)-min(x))
    }
  )

  range01 <- as.data.frame(x = range01)
  rownames(x = range01) <- colnames(object)

  return(range01)
  # colData(dds) <- cbind(colData(dds), range01)
  # return(dds)
}


ModifierGeneSet_signDEG_bulkFSKresponse <- DEgenes_20samples_FSKresponse$gene[which(DEgenes_20samples_FSKresponse$gene %in% ModifierGenes_list$gene &
                                                                               DEgenes_20samples_FSKresponse$padj < 0.05)]
ModifierGeneSet_signDEG_bulkCFTRInhresponse <- DEgenes_20samples_CFTRInhresponse$gene[which(DEgenes_20samples_CFTRInhresponse$gene %in% ModifierGenes_list$gene &
                                                                                       DEgenes_20samples_CFTRInhresponse$padj < 0.05)]
ModifierGeneSet_SCsignDEG <- unique(ModifierGenes_SCsignDEG_bulk_2treatments$gene)

ModuleScores_bulkDEG_Fsk <- AddGeneSetScore(dds = deseq_out_Fsk770,
                                            nbin=24,
                                            features = ModifierGeneSet_signDEG_bulkFSKresponse,
                                            name = "signDEG_ModifierGenes_bulk_Fsk")
ModuleScores_bulkDEG_Fsk$sample <- rownames(ModuleScores_bulkDEG_Fsk)

ModuleScores_bulkDEG_CFTRInh <- AddGeneSetScore(dds = deseq_out_CFTRInh,
                                                nbin=24,
                                            features = ModifierGeneSet_signDEG_bulkCFTRInhresponse,
                                            name = "signDEG_ModifierGenes_bulk_CFTRInh")
ModuleScores_bulkDEG_CFTRInh$sample <- rownames(ModuleScores_bulkDEG_CFTRInh)

ModuleScores_SCsignDEG <- AddGeneSetScore(dds = deseq_out_Fsk770,
                                          nbin=24,
                                            features = ModifierGeneSet_SCsignDEG,
                                            name = "signScDEG_ModifierGenes_Fsk770")
ModuleScores_SCsignDEG$sample <- rownames(ModuleScores_SCsignDEG)

ModuleScores_allModifiers <- AddGeneSetScore(dds = deseq_out_Fsk770,
                                          nbin=24,
                                          features = ModifierGenes_list$gene,
                                          name = "all_modifier_genes")
ModuleScores_allModifiers$sample <- rownames(ModuleScores_allModifiers)


ModuleScoresTable_modifierGeneSets <- merge(ModuleScores_bulkDEG_CFTRInh, merge(ModuleScores_bulkDEG_Fsk,
                                            merge(ModuleScores_SCsignDEG,ModuleScores_allModifiers)))

ModuleScoresTable_modifierGeneSets_Infection <- merge(ModuleScoresTable_modifierGeneSets,
                                                      InfectionStatus[,c("Infection_PAO",
                                                                         "sample")])


######################################################################################
####### CIBERSORTX CELL COMPOSITION UNFECTED VS NON-INFECTED  ########################
######################################################################################

setwd(file.path(PROJECT_DIR, ""))
TreatResponse_early_jun22 <- as.data.frame(readxl::read_xlsx("ScRNAseq_CF_data/Ussing_responders_data_allSamples.xlsx", sheet = "F508_D14_combination"))
TreatResponse_late_jun22 <- as.data.frame(readxl::read_xlsx("ScRNAseq_CF_data/Ussing_responders_data_allSamples.xlsx", sheet = "F508_D28_combination"))
TreatResponse_late_jun22$day <- "late"
TreatResponse_early_jun22$day <- "early"
TreatResponse_jun22 <- rbind(TreatResponse_early_jun22, TreatResponse_late_jun22)

EstimatedCellFractions_Cibersort <- read.table("RNAseq_analysis_v2023/CIBERSORTx/CIBERSORTx_Job42_Adjusted_predictedFractions_106bulkSamples_ref26scNasal_14Celltypes_downsamples_0.35_batchcorrected.txt", sep = '\t', header = T)
EstimatedCellFractions_Cibersort_melt <- reshape2::melt(EstimatedCellFractions_Cibersort[,1:15])
colnames(EstimatedCellFractions_Cibersort_melt) <- c("Sample", "Celltype", "Fraction")

EstimatedCellFractions_Cibersort_melt$Celltype <- as.character(EstimatedCellFractions_Cibersort_melt$Celltype)
EstimatedCellFractions_Cibersort_melt$Celltype <- unlist(lapply(EstimatedCellFractions_Cibersort_melt$Celltype,
                                                                function(x) { gsub('\\.\\.', '+ ',x) }))
EstimatedCellFractions_Cibersort_melt$Celltype <- gsub('basal.progenitors', 'basal progenitors', EstimatedCellFractions_Cibersort_melt$Celltype)
EstimatedCellFractions_Cibersort_melt$Celltype <- gsub('Goblet.ciliated', 'Goblet>ciliated', EstimatedCellFractions_Cibersort_melt$Celltype)
EstimatedCellFractions_Cibersort_melt$Celltype <- gsub('Early.Basal', 'Early Basal', EstimatedCellFractions_Cibersort_melt$Celltype)


EstimatedCellFractions_Cibersort_melt$Celltype <- factor(EstimatedCellFractions_Cibersort_melt$Celltype,
                                                         levels = c("MKI67+ basal progenitors","Early Basal",
                                                                    "Basal",
                                                                    "Suprabasal",
                                                                    "Club1", "Club2", "Club3", "Club4", "Club5",
                                                                    "Goblet>ciliated", "FOXN4+ cells",
                                                                    "Multiciliated",
                                                                    "Ionocytes","Brush"))

EstimatedCellFractions_Cibersort_melt$Status <- "nonCF"
EstimatedCellFractions_Cibersort_melt$Status[grep("CF",EstimatedCellFractions_Cibersort_melt$Sample)] <- "CF_d508"
EstimatedCellFractions_Cibersort_melt$Status[grep("G",EstimatedCellFractions_Cibersort_melt$Sample)] <- "CF_Gmut"
EstimatedCellFractions_Cibersort_melt$Status[grep("CF094|CF026|CF059|CF067|CF069",EstimatedCellFractions_Cibersort_melt$Sample)] <- "CF_W1282X"
EstimatedCellFractions_Cibersort_melt$ShortSampleName <- unlist(lapply(EstimatedCellFractions_Cibersort_melt$Sample,
                                                                       function(x) {strsplit(as.character(x), "_day|_DAY")[[1]][1]}))
# EstimatedCellFractions_Cibersort_rankedByTreatment <- merge(EstimatedCellFractions_Cibersort, TreatResponse_jun22_melted,
#                                                             by = c("ShortSampleName", "Day"))

EstimatedCellFractions_Cibersort_melt <- subset(EstimatedCellFractions_Cibersort_melt,
                                                EstimatedCellFractions_Cibersort_melt$ShortSampleName != "CF101N1R_not_cultured_S12_merged")

EstimatedCellFractions_Cibersort_melt$day <- "late"
EstimatedCellFractions_Cibersort_melt$day[grep('_13_|_14_|_15_|_16_', EstimatedCellFractions_Cibersort_melt$Sample)] <- "early"


## merge CIBERSORTx predicted composition with Infection status:
EstimatedCellFractions_Cibersort_melt_InfectionStatus <-
  merge(EstimatedCellFractions_Cibersort_melt,InfectionStatus[,c("ShortSampleName","Infection_any","Infection_PAO")],
        by=c("ShortSampleName"))


EstimatedCellTypeFractions_Cibesort_anyInfectionStatus_matrix <- reshape2::dcast(EstimatedCellFractions_Cibersort_melt_InfectionStatus,
                                                                        formula = ShortSampleName + day + Infection_any ~ Celltype,
                                                                        value.var  = "Fraction")
EstimatedCellTypeFractions_Cibesort_PAOInfectionStatus_matrix <- reshape2::dcast(EstimatedCellFractions_Cibersort_melt_InfectionStatus,
                                                                    formula = ShortSampleName + day + Infection_PAO ~ Celltype,
                                                                    value.var  = "Fraction")

### remove rows with NA value for infection status of samples
EstimatedCellTypeFractions_Cibesort_anyInfectionStatus_matrix <-
  EstimatedCellTypeFractions_Cibesort_anyInfectionStatus_matrix[which(!is.na(EstimatedCellTypeFractions_Cibesort_anyInfectionStatus_matrix$Infection_any)),]

EstimatedCellTypeFractions_Cibesort_PAOInfectionStatus_matrix <-
  EstimatedCellTypeFractions_Cibesort_PAOInfectionStatus_matrix[which(!is.na(EstimatedCellTypeFractions_Cibesort_PAOInfectionStatus_matrix$Infection_PAO)),]


Colors21celltypes_forCibersort <- c("#286ee1",  # MKI67+ basal progenitors - blue
                                    "#cfa3b8",   # Early Basal - dusty pink
                                    "#7c5246",  # Basal - brown-red
                                    "#d97211" , # Suprabasal - orange
                                    "#D84F40",  # Club1 - light red
                                    "#c20000", # "Club2" - red
                                    "#ab7c76", # "Club3"      - grey-ish red
                                    "#807e71", # Club4 - warm gray
                                    "#edce05",  # Club5 - yolk yellow
                                    "#9e8c16",    # Goblet>ciliated - olive yellow
                                    "#a17bb8",  # FOXN4+ cells - light purple
                                    "#53968d",  # Multiciliated  - soft dark ocean green
                                    "#a60d9e",   # ionocytes - intense purple
                                    "#2b6952" # Brush cells - dark green
)

#### Order by module score

ModuleScores_samples <- read.csv("RNAseq_analysis_v2023/ModuleScoreTable_top30DEGs_responders_vs_nonresponders_bothTreatments.csv")
colnames(ModuleScores_samples)[1] <- "ShortSampleName"
EstimatedCellFractions_Cibersort_melt_ModuleScore <- merge(EstimatedCellFractions_Cibersort_melt_InfectionStatus,
                                                           ModuleScores_samples, by = "ShortSampleName")


RelabundancePlot_orderedByModuleScore <- function(data, day) {
  p <- ggplot(data[which(data$day == day),] ,
              aes(x = reorder(ShortSampleName, -top30DEGs_Fsk770_allsamples1),
                  y = Fraction, fill = Celltype)) +
    geom_bar(position = "stack", stat = "identity") +
    labs(y = "Predicted relative abundance of cell type", x = "Sample Name"  ,
         title = paste0("Predicted cell type proportions in deconvoluted (CIBERSORTx) RNAseq samples
ordered by module score of top 30 DEGs"," day: ", day)) +
    scale_fill_manual(values = Colors21celltypes_forCibersort) +
    theme_bw() +
    theme(legend.text = element_text(size = 11)  ,
          legend.title = element_blank(),
          axis.title.x = element_blank(),
          title = element_text(size = 20),
          axis.text.x = element_text(size = 18, angle = 90, vjust = 1, hjust = 1))
  return(p)
}

pdf("RNAseq_analysis_v2023/CIBERSORTx/RelativeAbundance_CibersortxEstimated_37CFSamples_late_orderedByModuleScore30DEGs_Feb2024.pdf",
    height = 8, width = 15)
RelabundancePlot_orderedByModuleScore(EstimatedCellFractions_Cibersort_melt_ModuleScore, day = "late")
dev.off()


pdf("RNAseq_analysis_v2023/CIBERSORTx/RelativeAbundance_CibersortxEstimated_37CFSamples_early_orderedByModuleScore30DEGs_Feb2024.pdf",
    height = 8, width = 15)
RelabundancePlot_orderedByModuleScore(EstimatedCellFractions_Cibersort_melt_ModuleScore, day = "early")
dev.off()


### add modulescore barplots with asteriks where infection is:
EstimatedCellFractions_Cibersort_melt_ModuleScore$PAO_plot <-
  ifelse(EstimatedCellFractions_Cibersort_melt_ModuleScore$Infection_PAO == 1, "*","")

ModuleScore_toPlot <- EstimatedCellFractions_Cibersort_melt_ModuleScore[, c("ShortSampleName","Infection_PAO","PAO_plot","top30DEGs_Fsk770_allsamples1")]
ModuleScore_toPlot <- ModuleScore_toPlot[!duplicated(ModuleScore_toPlot$ShortSampleName),]

ggplot(ModuleScore_toPlot, aes(x = reorder(ShortSampleName, -top30DEGs_Fsk770_allsamples1),
                                                                y = top30DEGs_Fsk770_allsamples1)) +
  geom_bar(position = "stack", stat="identity") +
  labs(y = "Module score of top30 DEGs", x = "Sample") +
  scale_fill_manual(values = c("gray84")) +
  geom_text(aes(label = PAO_plot,colour = "red"), #, group = factor(Infection, levels = c("yes","no"))),
            position = position_dodge(width = .9),
            vjust = -0.05, size = 13) +
  theme_classic() +
  ylim(0,1.1) +
  theme(legend.position = "none",
        axis.ticks = element_blank(),
        axis.title.y = element_text(size =16),
        axis.text.y = element_text(size =13),
        legend.title = element_blank(),
        axis.title.x = element_blank(),
        axis.text.x = element_blank())


############## PERMANOVA TO COMPARE PREDICTED CELL TYPE RELATIVE ABUNDANCES VS INFECTION STATUS #############
# BRAY-CURTIS
# create matrix object first (celltype - rows, samples - columns, relabundance - value)
Metadata <- EstimatedCellFractions_Cibersort_melt_InfectionStatus[,c("ShortSampleName","day","Infection_PAO","Infection_any")]
Metadata <- Metadata[!(duplicated(Metadata)),]
Metadata <- Metadata[which(!is.na(Metadata$Infection_any)),]
Metadata_late <- Metadata[which(Metadata$day == "late"),]
Metadata_early <- Metadata[which(Metadata$day == "early"),]

# remove rows with NA values infection status:
EstimatedCellFractions_Cibersort_melt_InfectionStatus <-
  EstimatedCellFractions_Cibersort_melt_InfectionStatus[which(!is.na(EstimatedCellFractions_Cibersort_melt_InfectionStatus$Infection_any)),]

EstimatedCellFractions_Cibersort_melt_InfectionStatus_late <-
  EstimatedCellFractions_Cibersort_melt_InfectionStatus[which(EstimatedCellFractions_Cibersort_melt_InfectionStatus$day == "late"),]

EstimatedCellFractions_Cibersort_melt_InfectionStatus_early <-
  EstimatedCellFractions_Cibersort_melt_InfectionStatus[which(EstimatedCellFractions_Cibersort_melt_InfectionStatus$day == "early"),]

get_bray_dist_matrix <- function(matrix) {
  RelAbundance_mat <- matrix[, c("Celltype","Fraction", "ShortSampleName")]
  RelAbundance_mat <- RelAbundance_mat %>%
    group_by(ShortSampleName) %>%
    tidyr::pivot_wider(names_from = "ShortSampleName", values_from = "Fraction")
  RelAbundance_matrix <- as.matrix(RelAbundance_mat)
  RelAbundance_matrix[is.na(RelAbundance_matrix)] <- 0
  rownames(RelAbundance_matrix) <- RelAbundance_matrix[,1]
  RelAbundance_matrix <- RelAbundance_matrix[,-1]
  class(RelAbundance_matrix) <- "numeric"
  ## make bray distance object
  RelAbundance_mat_dist <- vegan::vegdist(t(RelAbundance_matrix), "bray")
  return(RelAbundance_mat_dist)
}

RelAbundance_mat_dist_late <- get_bray_dist_matrix(EstimatedCellFractions_Cibersort_melt_InfectionStatus_late)
RelAbundance_mat_dist_early <- get_bray_dist_matrix(EstimatedCellFractions_Cibersort_melt_InfectionStatus_early)

# permanova <- vegan::adonis(t(RelAbundance_matrix) ~ CF_status,
#                     data = subset(ScMetadata, ScMetadata$CF_status %in% c("CF_d508", "nonCF")) ,
#                     permutations=99, method = "bray")

# permanova adonis: any infection + infection PAO
RelAbundance_CIBERSORT_late_infection.div <- vegan::adonis2(RelAbundance_mat_dist_late ~ Infection_PAO + Infection_any ,
               data=Metadata_late, permutations = 999, method="bray")
RelAbundance_CIBERSORT_late_infection.div
#Df SumOfSqs      R2      F Pr(>F)
#              Df SumOfSqs      R2      F Pr(>F)
# Infection_PAO  1   0.3294 0.09827 2.9514  0.022 *
# Infection_any  1   0.0091 0.00270 0.0812  0.982
# Residual      27   3.0132 0.89902
# Total         29   3.3516 1.00000

RelAbundance_CIBERSORT_early_infection.div <- vegan::adonis2(RelAbundance_mat_dist_early ~ Infection_any + Infection_PAO,
                                                            data=Metadata_early, permutations = 999, method="bray")
RelAbundance_CIBERSORT_early_infection.div
#               Df SumOfSqs      R2      F Pr(>F)
# Infection_any  1  0.20016 0.06498 1.9456  0.122
# Infection_PAO  1  0.20555 0.06673 1.9980  0.106
# Residual      26  2.67475 0.86830
# Total         28  3.08045 1.00000

# PAO Infection status does play a role in the overall composition of late samples
# betadisper is a multivariate analogue of Levene's test for homogeneity of variances.
# Non-euclidean distances between objects and group centres (centroids or medians) are handled by reducing the original distances to PCs.
# This procedure has latterly been used as a means of assessing beta diversity.
# Permutation test for homogeneity of multivariate dispersions (Check that variance homogeneity assumptions hold (to ensure the reliability of the results)) :
dispersion_Infection_PAO <- vegan::betadisper(RelAbundance_mat_dist_late, group=Metadata_late$Infection_PAO)
dispersion_Infection_any <- vegan::betadisper(RelAbundance_mat_dist_late, group=Metadata_late$Infection_any)

# Anova on distances (betadisper)
anova(dispersion_Infection_PAO) # 0.001845 **
anova(dispersion_Infection_any) # 0.007046 **
# Permutation test for homogeneity of multivariate dispersions
test_statusPAO <- vegan::permutest(dispersion_Infection_PAO) # 0.005 **
test_statusAny <- vegan::permutest(dispersion_Infection_any) # 0.009 **

# Let's explore distances; When applied to an object of class ‘betadisper’,
# the boxplot() function creates a box-and-whisker plot showing the distance to the group centroid in each group
# Distances were calculated from a PCoA of the Bray-Curtis dissimilarities between stands
# on the basis of the relativized compositional data of 14 cell types
boxplot(dispersion_Infection_PAO)
boxplot(dispersion_Infection_any)

### plot this nicely?
dispersion_Infection_PAO_dist_df <- as.data.frame(dispersion_Infection_PAO$distances)
dispersion_Infection_PAO_dist_df$ShortSampleName <- rownames(dispersion_Infection_PAO_dist_df)
dispersion_Infection_PAO_dist_df$Infection_PAO <- Metadata_late$Infection_PAO
dispersion_Infection_PAO_dist_df$Infection_PAO <- ifelse(dispersion_Infection_PAO_dist_df$Infection_PAO == 1, "PAO infection","no infection")

ggplot(dispersion_Infection_PAO_dist_df, aes(x=Infection_PAO, y=dispersion_Infection_PAO$distances)) +
  geom_boxplot(aes(fill = factor(Infection_PAO))) +
  labs(y = "Distance to centroid", x = "") +
  scale_fill_manual(values = c("gray","salmon")) +
  theme_classic() +
  #ylim(0,1.1) +
  theme(#legend.position = "none",
    legend.text = element_text(size = 15),
    axis.ticks.x = element_blank(),
    axis.title.y = element_text(size =16),
    axis.text.y = element_text(size =15),
    legend.title = element_blank(),
    axis.title.x = element_blank(),
    axis.text.x = element_blank())

# PCoA:
plot(dispersion_Infection_PAO)
plot(dispersion_Infection_any)
# The procedure for calculating these axes means that each axis explains as much of the variation as possible
# that has not been explained by other axes.  In other words, there is no other two-dimensional representation of this dataset
# that reflects more of its variation than is possible with these two axes.

## run dirichlet regression
run_dirichlet_regression_Infection <- function(CellTypeFractions_matrix) {
  CellTypeFractions_matrix_covariates <- CellTypeFractions_matrix[, c("ShortSampleName", "Infection_PAO")]
  CellTypeFractions_matrix_counts <- CellTypeFractions_matrix[,-c(1:3)]
  rownames(CellTypeFractions_matrix_counts) <- CellTypeFractions_matrix$ShortSampleName

  counts = as.data.frame(CellTypeFractions_matrix_counts)
  counts$counts = DR_data(counts, trafo = 1e-20)
  data = cbind(counts, CellTypeFractions_matrix_covariates)
  fit = DirichReg(counts ~ Infection_PAO, data)

  # Get p-values
  u = summary(fit)
  pvals = u$coef.mat[grep('Intercept', rownames(u$coef.mat), invert=T), 4]
  v = names(pvals)
  pvals = matrix(pvals, ncol=length(u$varnames))
  rownames(pvals) = gsub('Infection_PAO', '', v[1:nrow(pvals)])
  colnames(pvals) = u$varnames
  fit$pvals = pvals
  fit$parametrization

  DirichletPvals <- as.data.frame(pvals)
  return(DirichletPvals)
}

run_dirichlet_regression_anyInfection <- function(CellTypeFractions_matrix) {
  CellTypeFractions_matrix_covariates <- CellTypeFractions_matrix[, c("ShortSampleName", "Infection_any")]
  CellTypeFractions_matrix_counts <- CellTypeFractions_matrix[,-c(1:3)]
  rownames(CellTypeFractions_matrix_counts) <- CellTypeFractions_matrix$ShortSampleName

  counts = as.data.frame(CellTypeFractions_matrix_counts)
  counts$counts = DR_data(counts, trafo = 1e-20)
  data = cbind(counts, CellTypeFractions_matrix_covariates)
  fit = DirichReg(counts ~ Infection_any, data)

  # Get p-values
  u = summary(fit)
  pvals = u$coef.mat[grep('Intercept', rownames(u$coef.mat), invert=T), 4]
  v = names(pvals)
  pvals = matrix(pvals, ncol=length(u$varnames))
  rownames(pvals) = gsub('Infection_any', '', v[1:nrow(pvals)])
  colnames(pvals) = u$varnames
  fit$pvals = pvals
  fit$parametrization

  DirichletPvals <- as.data.frame(pvals)
  return(DirichletPvals)
}

DirichletPvals_PAOinfection_status_late <-
  run_dirichlet_regression_Infection(EstimatedCellTypeFractions_Cibesort_PAOInfectionStatus_matrix[which(
    EstimatedCellTypeFractions_Cibesort_PAOInfectionStatus_matrix$day == "late"
  ),])

DirichletPvals_PAOinfection_status_early <-
  run_dirichlet_regression_Infection(EstimatedCellTypeFractions_Cibesort_PAOInfectionStatus_matrix[which(
    EstimatedCellTypeFractions_Cibesort_PAOInfectionStatus_matrix$day == "early"
  ),])


DirichletPvals_anyinfection_status_late <-
  run_dirichlet_regression_anyInfection(EstimatedCellTypeFractions_Cibesort_anyInfectionStatus_matrix[which(
    EstimatedCellTypeFractions_Cibesort_anyInfectionStatus_matrix$day == "late"
  ),])

DirichletPvals_anyinfection_status_early <-
  run_dirichlet_regression_anyInfection(EstimatedCellTypeFractions_Cibesort_anyInfectionStatus_matrix[which(
    EstimatedCellTypeFractions_Cibesort_anyInfectionStatus_matrix$day == "early"
  ),])


write.table(DirichletPvals_PAOinfection_status_late, "RNAseq_analysis_v2023/CIBERSORTx/DirichletReg_EstimatedRelAbundances_PAOInfectionStatus_bulkRNAseq_lateSamples_pvaluesTable.txt",
            sep = '\t',quote = F)
write.table(DirichletPvals_anyinfection_status_late, "RNAseq_analysis_v2023/CIBERSORTx/DirichletReg_EstimatedRelAbundances_anyInfectionStatus_bulkRNAseq_lateSamples_pvaluesTable.txt",
            sep = '\t',quote = F)
write.table(DirichletPvals_PAOinfection_status_early, "RNAseq_analysis_v2023/CIBERSORTx/DirichletReg_EstimatedRelAbundances_PAOInfectionStatus_bulkRNAseq_earlySamples_pvaluesTable.txt",
            sep = '\t',quote = F)
write.table(DirichletPvals_anyinfection_status_early, "RNAseq_analysis_v2023/CIBERSORTx/DirichletReg_EstimatedRelAbundances_anyInfectionStatus_bulkRNAseq_earlySamples_pvaluesTable.txt",
            sep = '\t',quote = F)


########### Plot barplot with asteriks:
plot_estimated_relab_dirichletReg_Infection <- function(EstimatedCellTypeFractions, DirichletPvals, contrasts="Infection_PAO") {
  if (contrasts == "Infection_PAO") {
    EstimatedCellTypeFractions <-
      EstimatedCellTypeFractions[, c("ShortSampleName","Celltype","Fraction","Infection_PAO")]
    EstimatedCellTypeFractions$Infection_PAO <- ifelse(EstimatedCellTypeFractions$Infection_PAO == 1, "yes", "no")
    color_values <- c("purple","lightblue")
  }

  if (contrasts  == "Infection_any") {
    EstimatedCellTypeFractions <-
      EstimatedCellTypeFractions[, c("ShortSampleName","Celltype","Fraction","Infection_any")]
    EstimatedCellTypeFractions$Infection_any <- ifelse(EstimatedCellTypeFractions$Infection_any == 1, "yes", "no")
    color_values <- c("darkred", "lightblue" )
  }

  colnames(EstimatedCellTypeFractions)[4] <- "Infection"
  EstimatedCellTypeFractions_toplot = aggregate(Fraction ~  Celltype + Infection,
                                                EstimatedCellTypeFractions, function(x) c(mean = mean(x), se = sd(x)/sqrt(length(x)))) # MATRIX COLUMNS
  EstimatedCellTypeFractions_toplot <- do.call("data.frame", EstimatedCellTypeFractions_toplot)

  # DirichletPvals$Infection <- rownames(DirichletPvals)
  DirichletPvals_melt <- melt(DirichletPvals)
  colnames(DirichletPvals_melt) <- c("Celltype","pvalue")

  EstimatedCellTypeFractions_toplot <-
    merge(EstimatedCellTypeFractions_toplot, DirichletPvals_melt, by = c("Celltype"), all=TRUE)

  # EstimatedCellTypeFractions_toplot$Celltype = factor(EstimatedCellTypeFractions_toplot$Celltype,
  #                                                                "Basal",
  #                                                                "Suprabasal",
  #                                                                "Club1", "Club2", "Club3", "Club4",
  #                                                                "Goblet>ciliated", "FOXN4+ cells",
  #                                                                "Multiciliated",
  #                                                                "Ionocytes","Brush"))

  EstimatedCellTypeFractions_toplot$DirichletPval_sig <-
    c("***", "**", "*", "")[findInterval(EstimatedCellTypeFractions_toplot$pvalue, c(0.001, 0.01, 0.05)) + 1]
  EstimatedCellTypeFractions_toplot$DirichletPval_sig[is.na(EstimatedCellTypeFractions_toplot$DirichletPval_sig)] <- ""

  # plot asteriks only above the "yes" (infection+) sample:
  EstimatedCellTypeFractions_toplot$DirichletPval_sig[EstimatedCellTypeFractions_toplot$Infection == "no"] <- ""

  plot_dirichlet <- ggplot(EstimatedCellTypeFractions_toplot, aes(x = Celltype,
                                                                  y = Fraction.mean,
                                                                  fill = factor(Infection, levels = c("yes","no")))) +
    geom_bar(position = "dodge", stat = "identity") +
    geom_linerange(aes(x=Celltype,
                       ymin=Fraction.mean-Fraction.se,
                       ymax=Fraction.mean+Fraction.se),
                   colour="black", alpha=0.9, size=0.3, stat = "identity",
                   position=position_dodge(0.9),width=0.15) +
    labs(y = "Relative abundance of a cell type ", x = "Cell Type") +
    scale_fill_manual(values = color_values) +
    geom_text(aes(label = DirichletPval_sig), #, group = factor(Infection, levels = c("yes","no"))),
              position = position_dodge(width = .9),
              vjust = -1.5, size = 4) +
    theme_bw()+
    theme(legend.text = element_text(size = 11) ,
          legend.title = element_blank(),
          axis.title.x = element_blank(),
          axis.text.x = element_text(size = 11, angle = 90, hjust = 1))
  return(plot_dirichlet)
}

pdf("RNAseq_analysis_v2023/CIBERSORTx/RelAbundanceBarPlot_EstimatedCellTypeCIBERSORT_CFlate_wDirichletPvals_byInfectionPAO.pdf",
    width = 5, height = 6)
plot_cellFractions_InfectionPAO_late <- plot_estimated_relab_dirichletReg_Infection(EstimatedCellTypeFractions = EstimatedCellFractions_Cibersort_melt_InfectionStatus_late,
                                                                 DirichletPvals = DirichletPvals_PAOinfection_status_late,
                                                                 contrasts = "Infection_PAO")
plot(plot_cellFractions_InfectionPAO_late)
dev.off()

pdf("RNAseq_analysis_v2023/CIBERSORTx/RelAbundanceBarPlot_EstimatedCellTypeCIBERSORT_CFearly_wDirichletPvals_byInfectionPAO.pdf",
    width = 5, height = 6)
plot_cellFractions_InfectionPAO_early <- plot_estimated_relab_dirichletReg_Infection(EstimatedCellTypeFractions = EstimatedCellFractions_Cibersort_melt_InfectionStatus_early,
                                                                                    DirichletPvals = DirichletPvals_PAOinfection_status_early,
                                                                                    contrasts = "Infection_PAO")
plot(plot_cellFractions_InfectionPAO_early)
dev.off()

pdf("RNAseq_analysis_v2023/CIBERSORTx/RelAbundanceBarPlot_EstimatedCellTypeCIBERSORT_CFlate_wDirichletPvals_byInfectionAny.pdf",
    width = 5, height = 6)
plot_cellFractions_InfectionAny_late <- plot_estimated_relab_dirichletReg_Infection(EstimatedCellTypeFractions = EstimatedCellFractions_Cibersort_melt_InfectionStatus_late,
                                                                                    DirichletPvals = DirichletPvals_anyinfection_status_late,
                                                                                    contrasts = "Infection_any")
plot(plot_cellFractions_InfectionAny_late)
dev.off()


pdf("RNAseq_analysis_v2023/CIBERSORTx/RelAbundanceBarPlot_EstimatedCellTypeCIBERSORT_CFearly_wDirichletPvals_byInfectionAny.pdf",
    width = 5, height = 6)
plot_cellFractions_InfectionAny_early <- plot_estimated_relab_dirichletReg_Infection(EstimatedCellTypeFractions = EstimatedCellFractions_Cibersort_melt_InfectionStatus_early,
                                                                                     DirichletPvals = DirichletPvals_anyinfection_status_early,
                                                                                     contrasts = "Infection_any")
plot(plot_cellFractions_InfectionAny_early)
dev.off()


