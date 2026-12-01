####################################################################################################
# 10 | Bulk 'risk module' scores per donor: module scores (Seurat AddModuleScore adapted to DESeq2-normalised
#      counts) of the 30-gene and 4-gene risk modules (07) for all CF-F508del cultures and for non-CF cultures,
#      and their correlation with the functional response.
# 
# Runs on         : HPC cluster (Niagara) and local computer
# Produces        : Per-donor 30-gene and 4-gene risk module scores (tables used for the risk-score bar plot in 11 and
#                   for the infected-vs-non-infected risk-score panels drawn in GraphPad Prism; see also 14) and
#                   correlation scatter plots with functional rescue. Methods 'Geneset module score calculation in
#                   bulk RNA-seq data'.
# Inputs          : DeseqOut_responders_vs_nonresponders_thresh5_*.rds, DeseqOut_top10*.rds, Top30sign_highlyexpressed_*.csv (07),
#                   Countdata_106NasalSamples_CFd508_Gmut_wt_Aug21.txt (06), Ussing_responders_data_allSamples.xlsx
# Outputs         : ModuleScoreTable_top4DEGs_responders_vs_nonresponders_bothTreatments.csv,
#                   ModuleScoreTable_top4_top30_DEGs_<CFd508|nonCF>samples_wTreatmentResponse.csv, correlation scatter plots
####################################################################################################

## ---- PATHS ----------------------------------------------------------------------
# Set these two folders before running. Each must contain the project sub-folders used below
# (ScRNAseq_CF_data/, RNAseq_analysis/, RNAseq_analysis_v2023/, ...). Relative paths further down
# depend on the setwd() calls, as in the original analysis.
PROJECT_DIR <- "."   # project folder on the local computer
CLUSTER_DIR <- "."   # project folder on the compute cluster (steps marked 'Niagara' / 'ON NIAGARA')
## ---- END PATHS ------------------------------------------------------------------

library(DESeq2)
library(ggplot2)
library(ggtext)
# ----------------------------------------------------------------------------
##############################################################################
#######   repurposing of the AddModuleScore() function from Seurat     #######
#######   adapted for bulk RNA sequencing data processed with DESeq2   #######
##############################################################################
# ----------------------------------------------------------------------------
# https://github.com/HerpelinckT/geneset-modulescoring/blob/main/modulescoring/geneset_modulescoring.R

# The AddGeneSetScore function scores samples scored based on the average normalized expression of the genes within a gene set of interest.
# From this, the enrichment score of randomly selected control genes with similar expression levels are subtracted.
# These control gene sets are defined by first binning all genes into bins of aggregate expression level and then,
# for each gene in the gene set of interest, 100 genes from the same expression bin as that gene are randomly selected.
# In this way, the control gene sets have a comparable distribution to the gene set of interest and the control gene set is 100 times larger
# such that the score for the gene set of interest is analogous to averaging over 100 randomly-selected gene sets as the gene set of interest.
# The score is then set to range from zero, meaning no enrichment compared to random sets of genes with similar expression, to one,
# reflecting the highest average expression of all genes within the gene set of interest.
#
# Input arguments are:
#
#   (required)
#
# dds: a DESeqDataSet
# features: a character vector of gene names
# (optional)
#
# pool: list of features to check expression levels against, defaults to rownames(x = counts(dds)).
# nbin: number of bins of aggregate expression levels for all analyzed features
# ctrl: number of control features selected from the same bin per analyzed feature
# name: name for the expression program
# seed: set a random seed. If NULL, no seed is set.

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


# load deseq_out objects all resp vs all nonresp:
deseq_out_Fsk770 <- readRDS(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DeseqOut_responders_vs_nonresponders_thresh5_fsk770_Feb2023.rds"))
deseq_out_CFTRInh <- readRDS(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DeseqOut_responders_vs_nonresponders_thresh5_CFTRInh_Feb2023.rds"))

# load deseq_out objects for top10 resp vs top10 nonresp:
deseq_out_Fsk770_top10 <- readRDS(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DeseqOut_top10responders_vs_top10nonresponders_fsk770_Feb2023.rds"))
deseq_out_CFTRInh_top10 <- readRDS(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DeseqOut_top10responders_vs_top10nonresponders_CFTRInh_Feb2023.rds"))


# load treatment responses
TreatResponses_rankings_D28 <- readxl::read_xlsx(file.path(PROJECT_DIR, "ScRNAseq_CF_data/Ussing_responders_data_allSamples.xlsx"),
                                                 sheet = "F508_D28_combination")
TreatResponses_rankings_D28_fsk_CFTRInh <- subset(TreatResponses_rankings_D28,
                                                  TreatResponses_rankings_D28$Treatment %in% c("661+445+Fsk+770","661+445+Inh" ))

TreatResponses_rankings_D28_fsk_CFTRInh <- as.data.frame(TreatResponses_rankings_D28_fsk_CFTRInh)


##################################################################################################################################
###########################       MODULE SCORES FOR top30 and top4 GENES IN EACH PATIENT         #################################
######################################                BOTH TREATMENTS             ################################################
##################################################################################################################################
library(dplyr)
DEgenes_20samples_FSKresponse <- read.csv(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DEgenes_FSK770response_top10resp_vs_top10nonresp_baseMean50.csv"))
DEgenes_20samples_CFTRInhresponse <- read.csv(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DEgenes_CFTRInhresponse_top10resp_vs_top10nonresp_baseMean50.csv"))

# load top30 DEG genes (based on pval and logFC) for each treatment:
DEgenes_20samples_FSKresponse_top <- read.csv(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/Top30sign_highlyexpressed_DEGs_Fsk770_top10resp_vs_top10nonresp.csv"))

DEgenes_20samples_CFTRInhresponse_top <- read.csv(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/Top30sign_highlyexpressed_DEGs_CFTRInh_top10resp_vs_top10nonresp.csv"))

### top50 DEGs after filtering oout based on baseMean first:
deseq_out_20samples_FSKresponse  <-  as.data.frame(results(deseq_out_Fsk770_top10, name="response_top_responders_vs_top_nonresponders"))
deseq_out_20samples_CFTRInhresponse  <-  as.data.frame(results(deseq_out_CFTRInh_top10, name="response_top_responders_vs_top_nonresponders"))
deseq_out_20samples_FSKresponse$gene <- rownames(deseq_out_20samples_FSKresponse)
deseq_out_20samples_CFTRInhresponse$gene <- rownames(deseq_out_20samples_CFTRInhresponse)

DEgenes_20samples_CFTRInhresponse <- deseq_out_20samples_CFTRInhresponse[order(deseq_out_20samples_CFTRInhresponse$baseMean, decreasing = T),]
DEgenes_20samples_FSKresponse <- deseq_out_20samples_FSKresponse[order(deseq_out_20samples_FSKresponse$baseMean, decreasing = T),]

# DEgenes_20samples_FSKresponse_highexpr <- DEgenes_20samples_FSKresponse[which(DEgenes_20samples_FSKresponse$baseMean > 1000),]
# DEgenes_20samples_CFTRInhresponse_highexpr <- DEgenes_20samples_CFTRInhresponse[which(DEgenes_20samples_CFTRInhresponse$baseMean > 1000),]
#
# DEgenes_20samples_FSKresponse_top30_highexpr <- DEgenes_20samples_FSKresponse_highexpr  %>% top_n(-100, padj) %>% top_n(30, abs(log2FoldChange))
# DEgenes_20samples_CFTRInhresponse_top30_highexpr <- DEgenes_20samples_CFTRInhresponse_highexpr  %>% top_n(-100, padj) %>% top_n(30, abs(log2FoldChange))
#
# write.table(DEgenes_20samples_FSKresponse_top30_highexpr,
#             file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DEgenes_20samples_FSKresponse_top30_highexpression.txt"), sep = '\t',quote=F)
# write.table(DEgenes_20samples_CFTRInhresponse_top30_highexpr,
#             file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DEgenes_20samples_CFTRInhresponse_top30_highexpression.txt"), sep = '\t',quote=F)
#
# intersect(DEgenes_20samples_FSKresponse_top30_highexpr$gene,
#           DEgenes_20samples_CFTRInhresponse_top30_highexpr$gene)
# intersect(DEgenes_20samples_CFTRInhresponse_top30_highexpr$gene,
#           DEgenes_20samples_CFTRInhresponse_top$gene)

ModuleScoreTable_Fsk770 <- AddGeneSetScore(dds = deseq_out_Fsk770,
                                   features = DEgenes_20samples_FSKresponse_top30_highexpr$gene,
                                   name = "top30DEGs_Fsk770_allsamples")

ModuleScoreTable_CFTRInh <- AddGeneSetScore(dds = deseq_out_CFTRInh,
                                 features = DEgenes_20samples_CFTRInhresponse_top30_highexpr$gene,
                                 name = "top30DEGs_CFTRInh_allsamples")

ModuleScoreTable_Fsk770_top4 <- AddGeneSetScore(dds = deseq_out_Fsk770,
                                           features = c("FN1", "LCN2", "C3", "OLFM4"),
                                           name = "top4DEGs_Fsk770_allsamples")

ModuleScoreTable_CFTRInh_top4 <- AddGeneSetScore(dds = deseq_out_CFTRInh,
                                            features = c("FN1", "LCN2", "C3", "OLFM4"),
                                            name = "top4DEGs_CFTRInh_allsamples")


# table_list <- list(ModuleScoreTable_Fsk770,ModuleScoreTable_CFTRInh)
table_list <- list(ModuleScoreTable_Fsk770_top4,ModuleScoreTable_CFTRInh_top4)
# add column with Sample name
table_list <- lapply(X = table_list, FUN = function(x) { x <- cbind(x, "Sample" = rownames(x)) } )
# melt the data table for plotting
table_list <- lapply(X = table_list, FUN = function(x) { reshape2::melt(x)} )

# add Treatment column:
ModuleScoreTable_Fsk770 <- table_list[[1]]; ModuleScoreTable_CFTRInh <-  table_list[[2]]

ModuleScoreTable_Fsk770$Treatment <- "661+445+Fsk+770"
ModuleScoreTable_CFTRInh$Treatment <- "661+445+Inh"

ModuleScoreTable_all_patients <- rbind(ModuleScoreTable_Fsk770,ModuleScoreTable_CFTRInh)
colnames(ModuleScoreTable_all_patients) <- c("ShortSampleName", "topDEGs","ModuleScore", "Treatment")

write.csv(ModuleScoreTable_all_patients, file.path(PROJECT_DIR, "RNAseq_analysis_v2023/ModuleScoreTable_top4DEGs_responders_vs_nonresponders_bothTreatments.csv"))

# merge with treatment responses
ModuleScoreTable_all_patients_withResponse <- merge(ModuleScoreTable_all_patients, TreatResponses_rankings_D28_fsk_CFTRInh)


## Generate a scatter plot with a regression line and the correlation coefficient
pdf(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/CorrScatterPlots_Pearson_top30highexprDEGs_Fsk770_CFTRInh_all_resp_nonresp_modulescore_patient.pdf"), width = 12)
corplot <- ggpubr::ggscatter(ModuleScoreTable_all_patients_withResponse,
                               x = "Response", y = "ModuleScore",
                               add = "reg.line", add.params = list(color = "blue", fill = "lightgray"),
                               conf.int = TRUE, title = "Module score for top30 highly expressed DEGs",
                               cor.coef = TRUE, cor.method = "pearson") +
    facet_wrap(Treatment ~ . , scales = "free") +
    #                                       unique(ModuleScoreTable_all_patients_withResponse$leadingEdge[ModuleScoreTable_all_patients_withResponse$pathway == pathway]))),
    theme(axis.title = element_text(size=17),
          axis.text = element_text(size=16))

print(corplot)
dev.off()

pdf(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/CorrScatterPlots_Pearson_top4DEGs_Fsk770_CFTRInh_all_resp_nonresp_modulescore_patient.pdf"), width = 12)
corplot <- ggpubr::ggscatter(ModuleScoreTable_all_patients_withResponse,
                             x = "Response", y = "ModuleScore",
                             add = "reg.line", add.params = list(color = "blue", fill = "lightgray"),
                             conf.int = TRUE, title = "Module score for LCN2, C3, FN1, OLFM4",
                             cor.coef = TRUE, cor.method = "pearson") +
  facet_wrap(Treatment ~ . , scales = "free") +
  #                                       unique(ModuleScoreTable_all_patients_withResponse$leadingEdge[ModuleScoreTable_all_patients_withResponse$pathway == pathway]))),
  theme(axis.title = element_text(size=17),
        axis.text = element_text(size=16))

print(corplot)
dev.off()

pdf(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/CorrScatterPlots_SpearmanRank_top30highexprDEGs_Fsk770_CFTRInh_all_resp_nonresp_modulescore_patient.pdf"), width = 12)
corplot <- ggpubr::ggscatter(ModuleScoreTable_all_patients_withResponse,
                               x = "Rank", y = "ModuleScore",
                               add = "reg.line", add.params = list(color = "blue", fill = "lightgray"),
                               conf.int = TRUE, title = "Module score for top30 highly expressed DEGs",
                               cor.coef = TRUE, cor.method = "spearman") +
    facet_wrap(Treatment ~ . , scales = "free") +
    #                                       unique(ModuleScoreTable_all_patients_withResponse$leadingEdge[ModuleScoreTable_all_patients_withResponse$pathway == pathway]))),
    theme(axis.title = element_text(size=17),
          axis.text = element_text(size=16))

print(corplot)
dev.off()


pdf(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/CorrScatterPlots_SpearmanRank_top4DEGs_Fsk770_CFTRInh_all_resp_nonresp_modulescore_patient.pdf"), width = 12)
corplot <- ggpubr::ggscatter(ModuleScoreTable_all_patients_withResponse,
                             x = "Response", y = "ModuleScore",
                             add = "reg.line", add.params = list(color = "blue", fill = "lightgray"),
                             conf.int = TRUE, title = "Module score for LCN2, C3, FN1, OLFM4",
                             cor.coef = TRUE, cor.method = "spearman") +
  facet_wrap(Treatment ~ . , scales = "free") +
  #                                       unique(ModuleScoreTable_all_patients_withResponse$leadingEdge[ModuleScoreTable_all_patients_withResponse$pathway == pathway]))),
  theme(axis.title = element_text(size=17),
        axis.text = element_text(size=16))

print(corplot)
dev.off()


##################################################################################################################################
###########################       MODULE SCORES FOR top30 and top4 GENES nonCF cultures          #################################
#####################################       COMPARISON WITH NON-RESPONDERS        ################################################
##################################################################################################################################

countdata_106samples_nasal <- read.table(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/Countdata_106NasalSamples_CFd508_Gmut_wt_Aug21.txt"), sep = '\t', header = T)
# fix CF057C1!!
colnames(countdata_106samples_nasal) <- gsub("CF0571C", "CF057N1C",colnames(countdata_106samples_nasal))

Ussing_TreatResponse <- readxl::read_xlsx(file.path(PROJECT_DIR, "ScRNAseq_CF_data/Ussing_responders_data_allSamples.xlsx"),
                                          sheet = "F508_D28_combination")
Ussing_TreatResponse_early <- readxl::read_xlsx(file.path(PROJECT_DIR, "ScRNAseq_CF_data/Ussing_responders_data_allSamples.xlsx"),
                                                sheet = "F508_D14_combination")
Ussing_TreatResponse_nonCF_d28 <- readxl::read_xlsx(file.path(PROJECT_DIR, "ScRNAseq_CF_data/Ussing_responders_data_allSamples.xlsx"),
                                          sheet = "nonCF_D28_combination")

resp_nonresp_names <- colnames(countdata_106samples_nasal)[unlist(lapply(unique(Ussing_TreatResponse$SampleName), function(x) {grep(x, colnames(countdata_106samples_nasal))}))]
resp_nonresp_names_d28 <- resp_nonresp_names[grep("_26_|_27_|_28_|_29_|_30_",resp_nonresp_names)]
resp_nonresp_names_d14 <- resp_nonresp_names[grep("_13_|_14_|_15_|_16_",resp_nonresp_names)]

countdata_resp_nonresp_d28 <- countdata_106samples_nasal[,which(colnames(countdata_106samples_nasal) %in% resp_nonresp_names_d28 )]
countdata_resp_nonresp_d14 <- countdata_106samples_nasal[,which(colnames(countdata_106samples_nasal) %in% resp_nonresp_names_d14 )]


countdata_nonCF_d28 <- countdata_106samples_nasal[,grep('(AWCTH|HNEC).*DAY_28',colnames(countdata_106samples_nasal))]
colnames(countdata_nonCF_d28) <- unlist(lapply(colnames(countdata_nonCF_d28), function(x) {
  strsplit(x, "_DAY")[[1]][1]}))

##########################################################################################
##########      DESEQ  for nonCF samples - to run ModuleScores      ####################
##########################################################################################

metadata_nonCF <- as.data.frame(rbind(cbind(colnames(countdata_nonCF_d28)[grep('HNEC',colnames(countdata_nonCF_d28))], rep("HNEC",5)),
                                    cbind(colnames(countdata_nonCF_d28)[grep('AWCTH',colnames(countdata_nonCF_d28))], rep("AWCTH",5))))
colnames(metadata_nonCF) <- c("SampleName", "category")

countdata_nonCF_d28 <- countdata_nonCF_d28[, unlist(lapply(metadata_nonCF$SampleName, function(x) {grep(x, colnames(countdata_nonCF_d28))}))]

# Reorder SampleNames to match Counts column order (in case it's already not in necessary order)
metadata_nonCF  <- metadata_nonCF[match(colnames(countdata_nonCF_d28), metadata_nonCF$SampleName), ]

# remove non-expressed genes (rowSum = 0):
countdata_nonCF_d28_nonzerogenes <- countdata_nonCF_d28[which(rowSums(countdata_nonCF_d28) >0),]

### run Deseq2 (on NIAGARA)
deseq_data <- DESeqDataSetFromMatrix(countData =  countdata_nonCF_d28_nonzerogenes,
                                     colData = metadata_nonCF,
                                     design = ~ category)
deseq_data$category <- factor(metadata_nonCF$category, levels = c("HNEC", "AWCTH"))
design(deseq_data) <-  ~ category
deseq_data <- estimateSizeFactors(deseq_data, type = "poscounts")
deseq_out <- DESeq(deseq_data, parallel = TRUE)

saveRDS(deseq_out, file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DeseqOut_10lateNonCFSamples_May2024.rds"))

###################
# load top30 DEG genes (based on pval and logFC) for each treatment:
DEgenes_20samples_FSKresponse_top <- read.csv(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/Top30sign_highlyexpressed_DEGs_Fsk770_top10resp_vs_top10nonresp.csv"))

DEgenes_20samples_CFTRInhresponse_top <- read.csv(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/Top30sign_highlyexpressed_DEGs_CFTRInh_top10resp_vs_top10nonresp.csv"))

ModuleScoreTable_top4DEG_all_patients_late <- read.csv(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/ModuleScoreTable_top4DEGs_responders_vs_nonresponders_bothTreatments.csv"),row.names = 1 )
ModuleScoreTable_top30DEG_all_patients_late <- read.csv(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/ModuleScoreTable_top30DEGs_responders_vs_nonresponders_bothTreatments.csv"))

ModuleScoreTable_top4DEG_all_patients_late_wide <- reshape2::dcast(ModuleScoreTable_top4DEG_all_patients_late, value.var = "ModuleScore",
                                                                   formula = ShortSampleName ~  Treatment)
ModuleScoreTable_top4DEG_all_patients_late_wide <- ModuleScoreTable_top4DEG_all_patients_late_wide[,-3]
colnames(ModuleScoreTable_top4DEG_all_patients_late_wide) <- c("SampleName","top4DEGs")
colnames(ModuleScoreTable_top30DEG_all_patients_late) <- c("SampleName", "top30DEGs_CFTRInh","top30DEGs_Fsk770" )

ModuleScoreTable_top4_top30DEG_CF_late <- merge(ModuleScoreTable_top30DEG_all_patients_late,ModuleScoreTable_top4DEG_all_patients_late_wide)

# merge with treatment responses
ModuleScoreTable_RiskGenes_CF_late_withResponse <- merge(ModuleScoreTable_top4_top30DEG_CF_late, TreatResponses_rankings_D28_fsk_CFTRInh)


deseq_out_nonCF <- readRDS(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DeseqOut_10lateNonCFSamples_May2024.rds"))

ModuleScoreTable_nonCF_top4 <- AddGeneSetScore(dds = deseq_out_nonCF,
                                               nbin = 18,
                                                features = c("FN1", "LCN2", "C3", "OLFM4"),
                                                name = "top4DEGs_nonCF_late")
ModuleScoreTable_nonCF_top4$SampleName <- rownames(ModuleScoreTable_nonCF_top4)


ModuleScoreTable_nonCF_top30 <- AddGeneSetScore(dds = deseq_out_nonCF,
                                               nbin = 18,
                                               features = DEgenes_20samples_FSKresponse_top$gene,
                                               name = "top30DEGsFsk_nonCF_late")
ModuleScoreTable_nonCF_top30$SampleName <- rownames(ModuleScoreTable_nonCF_top30)

ModuleScoreTable_nonCF_riskGenes <- merge(ModuleScoreTable_nonCF_top30, ModuleScoreTable_nonCF_top4)
colnames(ModuleScoreTable_nonCF_riskGenes)[2:3] <- c("top30DEGs_Fsk770","top4DEG")

ModuleScoreTable_nonCF_riskGenes_withResponse <- merge(ModuleScoreTable_nonCF_riskGenes, Ussing_TreatResponse_nonCF_d28)

write.csv(ModuleScoreTable_nonCF_riskGenes_withResponse, file.path(PROJECT_DIR, "RNAseq_analysis_v2023/ModuleScoreTable_top4_top30_DEGs_nonCFsamples_wTreatmentResponse.csv"),quote=F,row.names = F)
write.csv(ModuleScoreTable_RiskGenes_CF_late_withResponse,file.path(PROJECT_DIR, "RNAseq_analysis_v2023/ModuleScoreTable_top4_top30_DEGs_CFd508samples_wTreatmentResponse.csv"),quote=F,row.names = F)


# plot scatter plot with fitted line and correlation
ModuleScore_corr_top30DEGs_nonCF <- ggpubr::ggscatter(ModuleScoreTable_nonCF_riskGenes_withResponse,
                  x = "Rank", y = "top30DEGs_Fsk770",
                  add = "reg.line", # add.params = list(color = "darkred", fill = "gray84"),
                  conf.int = TRUE,
                  color = "Treatment", palette = "jco",
                  shape = "Treatment" ) +
  ggpubr::stat_cor(aes(color = Treatment), method = "spearman") +
  theme_bw()+
  labs(title = "Spearman rank correlation of module score for nonCF samples with response") +
  facet_wrap(Treatment ~ . , scales = "free") +
  theme(axis.title = element_text(size=17),
        axis.text = element_text(size=16))

ModuleScore_corr_top4DEGs_nonCF <- ggpubr::ggscatter(ModuleScoreTable_nonCF_riskGenes_withResponse,
                  x = "Rank", y = "top4DEG",
                  add = "reg.line", # add.params = list(color = "darkred", fill = "gray84"),
                  conf.int = TRUE,
                  color = "Treatment", palette = "jco",
                  shape = "Treatment" ) +
  ggpubr::stat_cor(aes(color = Treatment), method = "spearman") +
  theme_bw()+
  labs(title = "Spearman rank correlation of module score for nonCF samples with response") +
  facet_wrap(Treatment ~ . , scales = "free") +
  theme(axis.title = element_text(size=17),
        axis.text = element_text(size=16))

cowplot::plot_grid(ModuleScore_corr_top4DEGs_nonCF, ModuleScore_corr_top30DEGs_nonCF, nrow=2)


# plot scatter plot with fitted line and correlation
ModuleScore_corr_top30DEGs_CF <- ggpubr::ggscatter(ModuleScoreTable_RiskGenes_CF_late_withResponse,
                                                      x = "Rank", y = "top30DEGs_Fsk770",
                                                      add = "reg.line", # add.params = list(color = "darkred", fill = "gray84"),
                                                      conf.int = TRUE,
                                                      color = "Treatment", palette = "jco",
                                                      shape = "Treatment" ) +
  ggpubr::stat_cor(aes(color = Treatment), method = "spearman") +
  theme_bw()+
  labs(title = "Spearman rank correlation of module score for nonCF samples with response") +
  facet_wrap(Treatment ~ . , scales = "free") +
  theme(axis.title = element_text(size=17),
        axis.text = element_text(size=16))

ModuleScore_corr_top30DEGs_CF_Inh <- ggpubr::ggscatter(ModuleScoreTable_RiskGenes_CF_late_withResponse,
                                                   x = "Rank", y = "top30DEGs_CFTRInh",
                                                   add = "reg.line", # add.params = list(color = "darkred", fill = "gray84"),
                                                   conf.int = TRUE,
                                                   color = "Treatment", palette = "jco",
                                                   shape = "Treatment" ) +
  ggpubr::stat_cor(aes(color = Treatment), method = "spearman") +
  theme_bw()+
  labs(title = "Spearman rank correlation of module score for nonCF samples with response") +
  facet_wrap(Treatment ~ . , scales = "free") +
  theme(axis.title = element_text(size=17),
        axis.text = element_text(size=16))

ModuleScore_corr_top4DEGs_CF <- ggpubr::ggscatter(ModuleScoreTable_RiskGenes_CF_late_withResponse,
                                                     x = "Rank", y = "top4DEGs",
                                                     add = "reg.line", # add.params = list(color = "darkred", fill = "gray84"),
                                                     conf.int = TRUE,
                                                     color = "Treatment", palette = "jco",
                                                     shape = "Treatment" ) +
  ggpubr::stat_cor(aes(color = Treatment), method = "spearman") +
  theme_bw()+
  labs(title = "Spearman rank correlation of module score for nonCF samples with response") +
  facet_wrap(Treatment ~ . , scales = "free") +
  theme(axis.title = element_text(size=17),
        axis.text = element_text(size=16))

cowplot::plot_grid(ModuleScore_corr_top4DEGs_CF, ModuleScore_corr_top30DEGs_CF_Inh, ModuleScore_corr_top30DEGs_CF, nrow=3)


## wilcox test for module scores poor responders vs nonCF:
# Fsk770 top4DEGs:
wilcox.test(ModuleScoreTable_RiskGenes_CF_late_withResponse$top4DEGs[which(
  ModuleScoreTable_RiskGenes_CF_late_withResponse$Treatment == "661+445+Fsk+770" &
    ModuleScoreTable_RiskGenes_CF_late_withResponse$Rank %in% c(25:36))],
  ModuleScoreTable_nonCF_riskGenes_withResponse$top4DEG[which(
    ModuleScoreTable_nonCF_riskGenes_withResponse$Treatment == "661+445+Fsk+770")]) # p-value = 0.9397

# Fsk770 top30DEGs:
wilcox.test(ModuleScoreTable_RiskGenes_CF_late_withResponse$top30DEGs_Fsk770[which(
  ModuleScoreTable_RiskGenes_CF_late_withResponse$Treatment == "661+445+Fsk+770" &
    ModuleScoreTable_RiskGenes_CF_late_withResponse$Rank %in% c(25:36))],
  ModuleScoreTable_nonCF_riskGenes_withResponse$top30DEGs_Fsk770[which(
    ModuleScoreTable_nonCF_riskGenes_withResponse$Treatment == "661+445+Fsk+770") # p-value = 0.9397
  ])

