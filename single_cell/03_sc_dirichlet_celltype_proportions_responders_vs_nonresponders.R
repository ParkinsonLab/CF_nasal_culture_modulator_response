####################################################################################################
# 03 | Cell-type proportions in scRNA-seq: ETI responders vs non-responders among the 11 CF-F508del donors,
#      tested with Dirichlet regression (DirichletReg::DirichReg), for both functional read-outs (Fsk+VX-770, CFTRinh-172).
# 
# Runs on         : local computer
# Produces        : Bar plots of single-cell cell-type proportions, responders vs non-responders, with Dirichlet
#                   p-values; Methods 'Identification of significant differences in cell proportions'.
# Inputs          : CellTypesAbundance_NasalCF_26samples_21celltype_labeledApr2022.txt (from 01)
#                   Ussing_responders_data_allSamples.xlsx (functional responses, sheet F508_D28_combination)
# Outputs         : DirichletReg_RelAbundances_<Fsk|CFTRInh>_RespvsNonResponders_11NasalCFSamples_*.txt
#                   Plots/BarPlot_RelAbundances_SplitBy<Fsk|CFTRInh>Resp_withDirichletRegPvalues_*.pdf
####################################################################################################

## ---- PATHS ----------------------------------------------------------------------
# Set these two folders before running. Each must contain the project sub-folders used below
# (ScRNAseq_CF_data/, RNAseq_analysis/, RNAseq_analysis_v2023/, ...). Relative paths further down
# depend on the setwd() calls, as in the original analysis.
PROJECT_DIR <- "."   # project folder on the local computer
CLUSTER_DIR <- "."   # project folder on the compute cluster (steps marked 'Niagara' / 'ON NIAGARA')
## ---- END PATHS ------------------------------------------------------------------

library(pheatmap)
library(ggplot2)
library(dplyr)
library(cowplot)
library(reshape2)


CellTypeAbundance_26nasalCF <- read.table(file.path(PROJECT_DIR, "ScRNAseq_CF_data/Outputs_26NasalCFd508_W1282X_wt_Seurat3niagara/CellTypesAbundance_NasalCF_26samples_21celltype_labeledApr2022.txt"), sep = '\t')

CellTypeAbundance_26nasalCF$Type <- factor(CellTypeAbundance_26nasalCF$Type,  levels = c("MKI67+ basal progenitors","Early Basal",
                                                                                         "Basal1","Basal2","KRT14+ Basal",
                                                                                         "Suprabasal1" , "Suprabasal2",
                                                                                         "Club1", "Club2", "Club3", "Club4", "Club5",
                                                                                         "Goblet>ciliated", "FOXN4+ cells",
                                                                                         "Ciliated1", "Ciliated2", "Ciliated3", "Ciliated4", "Ciliated5",
                                                                                         "Ionocytes","Brush"))

CellTypeAbundance_26nasalCF$Sample <-  factor(CellTypeAbundance_26nasalCF$Sample, levels = c("AWCTH24_nonCF"  ,"HNEC371_nonCF" ,"AWCTH22_nonCF" , "AWCTH23_nonCF" , "AWCTH4V3_nonCF", "AWCTH6V2_nonCF",
                                                                                             "HNEC351_nonCF" , "HNEC352_nonCF", "HNEC370_nonCF" ,  "HNEC387_nonCF" ,
                                                                                             "CF073_CF",  "CF075_CF","CF085_CF", "CF009_CF", "CF060_CF", "CF022_CF"   ,
                                                                                             "CF057_CF"  ,
                                                                                             "CF065_CF"  ,"CF068_CF"  ,  "CF082_CF",
                                                                                             "CF100_CF",
                                                                                             "CF026_CF","CF067_CF", "CF069_CF", "CF059_CF",  "CF094_CF"))


######## For responders vs non-responders
CellTypeAbundance_11nasalCF <- CellTypeAbundance_26nasalCF[-grep("CF026|CF067|CF069|CF059|CF094|nonCF",CellTypeAbundance_26nasalCF$Sample), ]

Fsk770_nonresponders <- c("CF060_CF", "CF085_CF",  "CF075_CF", "CF100_CF")
CFTRInh_nonresponders <-  c( "CF085_CF",  "CF075_CF","CF009_CF","CF057_CF")

CellTypeAbundance_11nasalCF$TreatResponse_Fsk770 <- "Responder"
CellTypeAbundance_11nasalCF$TreatResponse_CFTRInh <- "Responder"

CellTypeAbundance_11nasalCF$TreatResponse_Fsk770[
  CellTypeAbundance_11nasalCF$Sample %in% Fsk770_nonresponders] <- "Non-responder"

CellTypeAbundance_11nasalCF$TreatResponse_CFTRInh[
  CellTypeAbundance_11nasalCF$Sample %in% CFTRInh_nonresponders] <- "Non-responder"

# TreatResponse_early_jun22 <- as.data.frame(readxl::read_xlsx("../Ussing_responders_data_allSamples.xlsx", sheet = "F508_D14_combination"))
TreatResponse_late_jun22 <- as.data.frame(readxl::read_xlsx(file.path(PROJECT_DIR, "ScRNAseq_CF_data/Ussing_responders_data_allSamples.xlsx"), sheet = "F508_D28_combination"))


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
dirichlet_regression = function(counts, covariates, condition){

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
  counts$counts = DR_data(counts, trafo = 1e-20)
  data = cbind(counts, covariates)

  if (condition == "Fsk770") {
    fit = DirichReg(counts ~ TreatResponse_Fsk770, data)
  }
  if (condition == "CFTRInh") {
    fit = DirichReg(counts ~ TreatResponse_CFTRInh, data)
  }

  # Get p-values
  u = summary(fit)
  pvals = u$coef.mat[grep('Intercept', rownames(u$coef.mat), invert=T), 4]
  v = names(pvals)
  pvals = matrix(pvals, ncol=length(u$varnames))
  rownames(pvals) = gsub('condition', '', v[1:nrow(pvals)])
  colnames(pvals) = u$varnames
  fit$pvals = pvals

  return(fit)
}


CellTypeAbundance_11nasalCF_matrix <- CellTypeAbundance_11nasalCF[, c("Type", "Sample","RelAbundance","TreatResponse_Fsk770","TreatResponse_CFTRInh")]
CellTypeAbundance_11nasalCF_matrix <- reshape2::dcast(CellTypeAbundance_11nasalCF_matrix, formula = Sample + TreatResponse_Fsk770 + TreatResponse_CFTRInh ~ Type,
                                                      value.var  = "RelAbundance")

############# NOTE #####################################
#### KEEP IN MIND THAT WHEN 'NA' (aka absence of a certain cell type) PRESENT - IT TURNS THE WHOLE SAMPLE TO NA
###### CHANGE NA TO 1e-10 (better not to change to 0 as it will give out either error or force data transformation)
CellTypeAbundance_11nasalCF_matrix[is.na(CellTypeAbundance_11nasalCF_matrix)] <- 1e-10

CellTypeAbundance_11nasalCF_matrix_covariates_Fsk <- CellTypeAbundance_11nasalCF_matrix[, c("Sample", "TreatResponse_Fsk770")]
CellTypeAbundance_11nasalCF_matrix_covariates_CFTRInh <- CellTypeAbundance_11nasalCF_matrix[, c("Sample", "TreatResponse_CFTRInh")]

CellTypeAbundance_11nasalCF_matrix_counts <- CellTypeAbundance_11nasalCF_matrix[,-c(1:3)]
rownames(CellTypeAbundance_11nasalCF_matrix_counts) <- CellTypeAbundance_11nasalCF_matrix$Sample

fit_Fsk <- dirichlet_regression(counts = CellTypeAbundance_11nasalCF_matrix_counts,
                                covariates = CellTypeAbundance_11nasalCF_matrix_covariates_Fsk,
                                condition = "Fsk770")

fit_CFTRInh <- dirichlet_regression(counts = CellTypeAbundance_11nasalCF_matrix_counts,
                                covariates = CellTypeAbundance_11nasalCF_matrix_covariates_CFTRInh,
                                condition = "CFTRInh")

# Get p-values
DirichletPvals <- function(fit) {
  u = summary(fit)
  pvals = u$coef.mat[grep('Intercept', rownames(u$coef.mat), invert=T), 4]
  v = names(pvals)
  pvals = matrix(pvals, ncol=length(u$varnames))
  rownames(pvals) = gsub('condition', '', v[1:nrow(pvals)])
  colnames(pvals) = u$varnames
  DirichletPvals <- as.data.frame(pvals)
  DirichletPvals
}

DirichletPvals_Fsk <- DirichletPvals(fit_Fsk)
DirichletPvals_CFTRInh <- DirichletPvals(fit_CFTRInh)

write.table(DirichletPvals_Fsk, "../ScRNAseq_CF_data/Outputs_26NasalCFd508_W1282X_wt_Seurat3niagara/DirichletReg_RelAbundances_Fsk_RespvsNonResponders_11NasalCFSamples_pvaluesTable.txt",
            sep = '\t',quote = F)

write.table(DirichletPvals_CFTRInh, "../ScRNAseq_CF_data/Outputs_26NasalCFd508_W1282X_wt_Seurat3niagara/DirichletReg_RelAbundances_CFTRInh_RespvsNonResponders_11NasalCFSamples_pvaluesTable.txt",
            sep = '\t',quote = F)

########### Plot barplot with asteriks:
CellTypeAbundance_11nasalCF_toplot_Fsk = aggregate(. ~  Type + TreatResponse_Fsk770,
                                               CellTypeAbundance_11nasalCF[, -which(colnames(CellTypeAbundance_11nasalCF) == "TreatResponse_CFTRInh")], function(x) c(mean = mean(x), se = sd(x)/sqrt(length(x)))) # MATRIX COLUMNS
CellTypeAbundance_11nasalCF_toplot_CFTRInh = aggregate(. ~ Type + TreatResponse_CFTRInh,
                                                   CellTypeAbundance_11nasalCF[, -which(colnames(CellTypeAbundance_11nasalCF) == "TreatResponse_Fsk770")], function(x) c(mean = mean(x), se = sd(x)/sqrt(length(x)))) # MATRIX COLUMNS

CellTypeAbundance_11nasalCF_toplot_Fsk <- do.call("data.frame", CellTypeAbundance_11nasalCF_toplot_Fsk)
CellTypeAbundance_11nasalCF_toplot_Fsk_relab <- CellTypeAbundance_11nasalCF_toplot_Fsk[, c("Type", "TreatResponse_Fsk770", "RelAbundance.mean",
                                                                                   "RelAbundance.se")]
CellTypeAbundance_11nasalCF_toplot_Fsk_relab$DirichletPvals <- NA
CellTypeAbundance_11nasalCF_toplot_Fsk_relab$DirichletPvals[
  CellTypeAbundance_11nasalCF_toplot_Fsk_relab$TreatResponse_Fsk770 == "Responder"] <- DirichletPvals_Fsk[1,]

CellTypeAbundance_11nasalCF_toplot_Fsk_relab$Type = factor(CellTypeAbundance_11nasalCF_toplot_Fsk_relab$Type,
                                                       levels = c("MKI67+ basal progenitors","Early Basal",
                                                                  "Basal1","Basal2","KRT14+ Basal",
                                                                  "Suprabasal1" , "Suprabasal2",
                                                                  "Club1", "Club2", "Club3", "Club4", "Club5",
                                                                  "Goblet>ciliated", "FOXN4+ cells",
                                                                  "Ciliated1", "Ciliated2", "Ciliated3", "Ciliated4", "Ciliated5",
                                                                  "Ionocytes","Brush"))

CellTypeAbundance_11nasalCF_toplot_Fsk_relab$DirichletPval_sig <-
  c("***", "**", "*", "")[findInterval(CellTypeAbundance_11nasalCF_toplot_Fsk_relab$DirichletPvals, c(0.001, 0.01, 0.05)) + 1]
CellTypeAbundance_11nasalCF_toplot_Fsk_relab$DirichletPval_sig[is.na(CellTypeAbundance_11nasalCF_toplot_Fsk_relab$DirichletPval_sig)] <- ""

BarPlot_Fsk_dirichletPvals_all <- ggplot(CellTypeAbundance_11nasalCF_toplot_Fsk_relab, aes(x = Type,
                                                     y = RelAbundance.mean, fill = TreatResponse_Fsk770)) +
  geom_bar(position = "dodge", stat = "identity") +
  geom_linerange(aes(x=Type,
                     ymin=RelAbundance.mean-RelAbundance.se,
                     ymax=RelAbundance.mean+RelAbundance.se),
                 colour="black", alpha=0.9, size=0.3, stat = "identity",
                 position=position_dodge(0.9),width=0.15) +
  labs(y = "Relative abundance of a cell type ", x = "Cell Type") +
  scale_fill_manual(values = c("orangered3", "seagreen3" )) +
  geom_text(aes(label = DirichletPval_sig, group = TreatResponse_Fsk770),
            position = position_dodge(width = .9), vjust = -1.9, size = 8) +
  theme_bw()+
  theme(legend.text = element_text(size = 20) ,
        legend.title = element_blank(),
        panel.spacing.y = element_blank(),
        panel.grid.major = element_blank(),
        axis.title.y = element_text(size = 20),
        axis.title.x = element_blank(),
        axis.text.x = element_text(size = 23, angle = 90, hjust = 1))

pdf(file.path(PROJECT_DIR, "ScRNAseq_CF_data/Outputs_26NasalCFd508_W1282X_wt_Seurat3niagara/Plots/BarPlot_RelAbundances_SplitByFskResp_withDirichletRegPvalues_upd_NAs_corrected_Mar24.pdf"),
    width=9, height=9)
plot(BarPlot_Fsk_dirichletPvals_all)
dev.off()


CellTypeAbundance_11nasalCF_toplot_CFTRInh <- do.call("data.frame", CellTypeAbundance_11nasalCF_toplot_CFTRInh)
CellTypeAbundance_11nasalCF_toplot_CFTRInh_relab <- CellTypeAbundance_11nasalCF_toplot_CFTRInh[, c("Type", "TreatResponse_CFTRInh", "RelAbundance.mean",
                                                                                           "RelAbundance.se")]
CellTypeAbundance_11nasalCF_toplot_CFTRInh_relab$DirichletPvals <- NA
CellTypeAbundance_11nasalCF_toplot_CFTRInh_relab$DirichletPvals[
  CellTypeAbundance_11nasalCF_toplot_CFTRInh_relab$TreatResponse_CFTRInh == "Responder"] <- DirichletPvals_CFTRInh[1,]

CellTypeAbundance_11nasalCF_toplot_CFTRInh_relab$Type = factor(CellTypeAbundance_11nasalCF_toplot_CFTRInh_relab$Type,
                                                           levels = c("MKI67+ basal progenitors","Early Basal",
                                                                      "Basal1","Basal2","KRT14+ Basal",
                                                                      "Suprabasal1" , "Suprabasal2",
                                                                      "Club1", "Club2", "Club3", "Club4", "Club5",
                                                                      "Goblet>ciliated", "FOXN4+ cells",
                                                                      "Ciliated1", "Ciliated2", "Ciliated3", "Ciliated4", "Ciliated5",
                                                                      "Ionocytes","Brush"))

CellTypeAbundance_11nasalCF_toplot_CFTRInh_relab$DirichletPval_sig <-
  c("***", "**", "*", "")[findInterval(CellTypeAbundance_11nasalCF_toplot_CFTRInh_relab$DirichletPvals, c(0.001, 0.01, 0.05)) + 1]
CellTypeAbundance_11nasalCF_toplot_CFTRInh_relab$DirichletPval_sig[is.na(CellTypeAbundance_11nasalCF_toplot_CFTRInh_relab$DirichletPval_sig)] <- ""

BarPlot_CFTRInh_dirichletPvals_all <- ggplot(CellTypeAbundance_11nasalCF_toplot_CFTRInh_relab, aes(x = Type,
                                                         y = RelAbundance.mean, fill = TreatResponse_CFTRInh)) +
  geom_bar(position = "dodge", stat = "identity") +
  geom_linerange(aes(x=Type,
                     ymin=RelAbundance.mean-RelAbundance.se,
                     ymax=RelAbundance.mean+RelAbundance.se),
                 colour="black", alpha=0.9, size=0.3, stat = "identity",
                 position=position_dodge(0.9),width=0.15) +
  labs(y = "Relative abundance of a cell type ", x = "Cell Type") +
  scale_fill_manual(values = c("orangered3", "seagreen3" )) +
          geom_text(aes(label = DirichletPval_sig, group = TreatResponse_CFTRInh),
                    position = position_dodge(width = .9), vjust = -1.9, size = 8) +
            theme_bw()+
            theme(legend.text = element_text(size = 20) ,
                  legend.title = element_blank(),
                  panel.spacing.y = element_blank(),
                  panel.grid.major = element_blank(),
                  axis.title.y = element_text(size = 20),
                  axis.title.x = element_blank(),
                  axis.text.x = element_text(size = 23, angle = 90, hjust = 1))

pdf(file.path(PROJECT_DIR, "ScRNAseq_CF_data/Outputs_26NasalCFd508_W1282X_wt_Seurat3niagara/Plots/BarPlot_RelAbundances_SplitByCFTRInhResp_withDirichletRegPvalues_upd_NAs_corrected_Mar24.pdf"),
    width=9, height=9)
plot(BarPlot_CFTRInh_dirichletPvals_all)
dev.off()


#####################################################################################################################################
