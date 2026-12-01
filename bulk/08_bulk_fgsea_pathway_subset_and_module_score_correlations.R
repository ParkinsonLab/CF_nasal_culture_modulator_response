####################################################################################################
# 08 | Reactome fgsea (genes ranked by sign(log2FC) * -log10(p)) for top-10 responders vs top-10 non-responders,
#      selection of the pathway subset shown in the manuscript, bulk module scores of each pathway's leading-edge genes
#      (Seurat AddModuleScore adapted to DESeq2 data) and their correlation with the functional response.
# 
# Runs on         : local computer
# Produces        : Dot plots of the selected Reactome pathways (NES, -log10 padj) next to the Pearson correlation of
#                   each pathway's bulk module score with functional rescue, for day 28 and day 14 cultures
#                   (DotPlot_*.pdf).
# Inputs          : DEgenes_*_top10resp_vs_top10nonresp_baseMean50.csv and DeseqOut_top10*.rds (07),
#                   Countdata_106NasalSamples_CFd508_Gmut_wt_Aug21.txt (06), Ussing_responders_data_allSamples.xlsx,
#                   ReactomePathways.gmt
# Outputs         : fgseaResMultilevel[CollapsedMain]_REACTOME_sign_bulkRNAseq_*_rankedBySignLogFCxlogPval_*.tsv
#                   (+ _SUBSET versions)  -> 09 (volcano colouring), 12 (single-cell module scores)
#                   PearsonCorrelationTable_bulkRNAseq_[day14_]subsetPathways_*.txt
####################################################################################################

## ---- PATHS ----------------------------------------------------------------------
# Set these two folders before running. Each must contain the project sub-folders used below
# (ScRNAseq_CF_data/, RNAseq_analysis/, RNAseq_analysis_v2023/, ...). Relative paths further down
# depend on the setwd() calls, as in the original analysis.
PROJECT_DIR <- "."   # project folder on the local computer
CLUSTER_DIR <- "."   # project folder on the compute cluster (steps marked 'Niagara' / 'ON NIAGARA')
## ---- END PATHS ------------------------------------------------------------------

library(fgsea)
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


run_fgsea_MultilevelCollapsed <- function(DESEQ_DEgenes, only_sign_DEgenes = FALSE,
                                          ranked_by=c("log2FC","stat","sign(logFC)*-log10pvalue")) {

  de_deseq_resp_vs_nonresp  <- DESEQ_DEgenes
  if (only_sign_DEgenes == TRUE) {
    de_deseq_resp_vs_nonresp  <- DESEQ_DEgenes[which(DESEQ_DEgenes$padj <= 0.05),]
  }
  if (ranked_by == "log2FC") {
    de_deseq_resp_vs_nonresp.rnk <- data.table::data.table(cbind(de_deseq_resp_vs_nonresp$gene,
                                                                 de_deseq_resp_vs_nonresp$log2FoldChange))
  }
  if (ranked_by == "stat") {
    de_deseq_resp_vs_nonresp.rnk <- data.table::data.table(cbind(de_deseq_resp_vs_nonresp$gene,
                                                                 de_deseq_resp_vs_nonresp$stat))
  }
  if (ranked_by == "sign(logFC)*-log10pvalue") {
    de_deseq_resp_vs_nonresp$signLogFCxlogPval <- sign(de_deseq_resp_vs_nonresp$log2FoldChange)*(-1)*log10(de_deseq_resp_vs_nonresp$pvalue)
    de_deseq_resp_vs_nonresp.rnk <- data.table::data.table(cbind(de_deseq_resp_vs_nonresp$gene,
                                                                 de_deseq_resp_vs_nonresp$signLogFCxlogPval))
  }
  de_deseq_resp_vs_nonresp_Vector <- as.vector(as.numeric(as.character(de_deseq_resp_vs_nonresp.rnk$V2)))
  names(de_deseq_resp_vs_nonresp_Vector) <- de_deseq_resp_vs_nonresp.rnk$V1

  fgseaRes_multilevel_resp_vs_nonresp <- fgseaMultilevel(pathways=pathways_reactome,
                                                         stats=de_deseq_resp_vs_nonresp_Vector,
                                                         minSize=15,
                                                         maxSize=500)

  fgseaRes_multilevel_resp_vs_nonresp_sign <- subset(fgseaRes_multilevel_resp_vs_nonresp, (fgseaRes_multilevel_resp_vs_nonresp$padj <= 0.05))


  fgseaRes_collapsed_resp_vs_nonresp <- collapsePathways(fgseaRes=fgseaRes_multilevel_resp_vs_nonresp_sign,
                                                         pathways=pathways_reactome,
                                                         stats=de_deseq_resp_vs_nonresp_Vector,
                                                         pval.threshold = 0.05,
                                                         nperm = 1000,
                                                         gseaParam = 1)

  length(fgseaRes_collapsed_resp_vs_nonresp$mainPathways) <- length(fgseaRes_collapsed_resp_vs_nonresp$parentPathways)
  fgseaRes_collapsed_resp_vs_nonresp_df <- as.data.frame(cbind(fgseaRes_collapsed_resp_vs_nonresp$mainPathways,
                                                               fgseaRes_collapsed_resp_vs_nonresp$parentPathways))
  colnames(fgseaRes_collapsed_resp_vs_nonresp_df) <- c("mainPathways", "parentPathways")


  fgseaRes_multilevel_resp_vs_nonresp_sign$leadingEdge <- vapply(fgseaRes_multilevel_resp_vs_nonresp_sign$leadingEdge, paste, collapse = ", ", character(1L))
  fgseaRes_multilevel_resp_vs_nonresp_sign <- fgseaRes_multilevel_resp_vs_nonresp_sign[order(-NES),]

  mainPathways <- fgseaRes_multilevel_resp_vs_nonresp_sign[which(fgseaRes_multilevel_resp_vs_nonresp_sign$pathway %in% fgseaRes_collapsed_resp_vs_nonresp$mainPathways[!is.na(fgseaRes_collapsed_resp_vs_nonresp$mainPathways)]),]

  fgseaRes_collapsed_resp_vs_nonresp_main <- fgseaRes_multilevel_resp_vs_nonresp_sign[which(fgseaRes_multilevel_resp_vs_nonresp_sign$pathway %in% fgseaRes_collapsed_resp_vs_nonresp$mainPathways),]
  return(list("multilevel" = fgseaRes_multilevel_resp_vs_nonresp_sign,
              "collapsedToMain" = fgseaRes_collapsed_resp_vs_nonresp_main))
}

addNumbersOfSignDEGs <- function(fgsea_out_table_bulkRNAseq, DEGs_deseq) {
  for (row in 1:nrow(fgsea_out_table_bulkRNAseq)) {
    # get the list of gene names from the fgsea geneset
    geneset  <- unique(unlist(strsplit(as.character(fgsea_out_table_bulkRNAseq$leadingEdge[row]), ",| ,|, ")))

    # find how many genes from the geneset are significantly DE
    signDEgenes <- intersect(geneset, DEGs_deseq$gene[DEGs_deseq$padj < 0.05])
    signDEgenes_up <-
      intersect(geneset, DEGs_deseq$gene[DEGs_deseq$padj < 0.05 &  DEGs_deseq$log2FoldChange > 0 ])
    signDEgenes_down <-
      intersect(geneset,DEGs_deseq$gene[DEGs_deseq$padj < 0.05 & DEGs_deseq$log2FoldChange < 0 ])

    fgsea_out_table_bulkRNAseq$n_sign_genes[row] <- length(signDEgenes)
    fgsea_out_table_bulkRNAseq$n_sign_genes_up[row] <- length(signDEgenes_up)
    fgsea_out_table_bulkRNAseq$n_sign_genes_down[row] <- length(signDEgenes_down)
    fgsea_out_table_bulkRNAseq$sign_genes_up[row] <- ifelse(length(signDEgenes_up)>0, list(signDEgenes_up), 0)
    fgsea_out_table_bulkRNAseq$sign_genes_down[row] <-  ifelse(length(signDEgenes_down)>0, list(signDEgenes_down), 0)
  }
  fgsea_out_table_bulkRNAseq$sign_genes_up <- vapply(fgsea_out_table_bulkRNAseq$sign_genes_up, paste, collapse = ", ", character(1L))
  fgsea_out_table_bulkRNAseq$sign_genes_down <- vapply(fgsea_out_table_bulkRNAseq$sign_genes_down, paste, collapse = ", ", character(1L))
  return(fgsea_out_table_bulkRNAseq)
}


pathways_reactome <- gmtPathways(file.path(PROJECT_DIR, "ScRNAseq_CF_data/ReactomePathways.gmt"))

countdata_106samples_nasal <- read.table(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/Countdata_106NasalSamples_CFd508_Gmut_wt_Aug21.txt"), sep = '\t', header = T)

Ussing_TreatResponse <- readxl::read_xlsx(file.path(PROJECT_DIR, "ScRNAseq_CF_data/Ussing_responders_data_allSamples.xlsx"),
                                          sheet = "F508_D28_combination")
Ussing_TreatResponse_early <- readxl::read_xlsx(file.path(PROJECT_DIR, "ScRNAseq_CF_data/Ussing_responders_data_allSamples.xlsx"),
                                                sheet = "F508_D14_combination")

resp_nonresp_names <- colnames(countdata_106samples_nasal)[unlist(lapply(unique(Ussing_TreatResponse$SampleName), function(x) {grep(x, colnames(countdata_106samples_nasal))}))]
resp_nonresp_names_d28 <- resp_nonresp_names[grep("_26_|_27_|_28_|_29_|_30_",resp_nonresp_names)]
resp_nonresp_names_d14 <- resp_nonresp_names[grep("_13_|_14_|_15_|_16_",resp_nonresp_names)]

countdata_resp_nonresp_d28 <- countdata_106samples_nasal[,which(colnames(countdata_106samples_nasal) %in% resp_nonresp_names_d28 )]
countdata_resp_nonresp_d14 <- countdata_106samples_nasal[,which(colnames(countdata_106samples_nasal) %in% resp_nonresp_names_d14 )]


####### ===================================================================================================
####### ======================             LATE CULTURES      ============================================
####### ===================================================================================================

DEgenes_20samples_FSKresponse <- read.csv(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DEgenes_FSK770response_top10resp_vs_top10nonresp_baseMean50.csv"))
DEgenes_20samples_CFTRInhresponse <- read.csv(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DEgenes_CFTRInhresponse_top10resp_vs_top10nonresp_baseMean50.csv"))


######################################################
######################################################
### run fgsea for sign DE genes only (with padj < 0.05) or for all genes and with baseMean > 50
# using either logFC, sign(logFC)*log(pvalue) or Wald stat to rank the genes
# for Fsk:
fgseaRes_multilevel_resp_vs_nonresp_Fsk <- run_fgsea_MultilevelCollapsed(DEgenes_20samples_FSKresponse,
                                                                         only_sign_DEgenes = FALSE,
                                                                         ranked_by = "sign(logFC)*-log10pvalue")

fgseaRes_multilevelcollapsed_resp_vs_nonresp_Fsk <- as.data.frame(fgseaRes_multilevel_resp_vs_nonresp_Fsk[[2]])
fgseaRes_multilevelcollapsed_resp_vs_nonresp_Fsk <- addNumbersOfSignDEGs(fgseaRes_multilevelcollapsed_resp_vs_nonresp_Fsk,
                                                                         DEGs_deseq = DEgenes_20samples_FSKresponse)

write.table(fgseaRes_multilevel_resp_vs_nonresp_Fsk[[1]], sep = '\t', quote = F, row.names = F,
            paste0(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/fgseaResMultilevel_REACTOME_sign_bulkRNAseq_Fsk_10topresp_vs_10nonresp_rankedBysignLogFCxlogPval_allDEgenes.tsv")))

write.table(fgseaRes_multilevelcollapsed_resp_vs_nonresp_Fsk , sep = '\t', quote = F, row.names = F,
            file.path(PROJECT_DIR, "RNAseq_analysis_v2023/fgseaResMultilevelCollapsedMain_REACTOME_sign_bulkRNAseq_Fsk_10topresp_vs_10nonresp_rankedBysignLogFCxlogPval_allDEgenes.tsv"))

# for CFTRInh:
fgseaRes_multilevel_resp_vs_nonresp_CFTRInh <- run_fgsea_MultilevelCollapsed(DEgenes_20samples_CFTRInhresponse,
                                                                             only_sign_DEgenes = TRUE,
                                                                             ranked_by = "stat")
fgseaRes_multilevelcollapsed_resp_vs_nonresp_CFTRInh <- as.data.frame(fgseaRes_multilevel_resp_vs_nonresp_CFTRInh[[2]])
fgseaRes_multilevelcollapsed_resp_vs_nonresp_CFTRInh <- addNumbersOfSignDEGs(fgseaRes_multilevelcollapsed_resp_vs_nonresp_CFTRInh,
                                                                             DEGs_deseq = DEgenes_20samples_CFTRInhresponse)

write.table(fgseaRes_multilevel_resp_vs_nonresp_CFTRInh[[1]], sep = '\t', quote = F, row.names = F,
            paste0(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/fgseaResMultilevel_REACTOME_sign_bulkRNAseq_CFTRInh_10topresp_vs_10nonresp_rankedByStat_signDEgenes.tsv")))

write.table(fgseaRes_multilevelcollapsed_resp_vs_nonresp_CFTRInh , sep = '\t', quote = F, row.names = F,
            file.path(PROJECT_DIR, "RNAseq_analysis_v2023/fgseaResMultilevelCollapsedMain_REACTOME_sign_bulkRNAseq_CFTRInh_10topresp_vs_10nonresp_rankedByStat_signDEgenes.tsv"))


################### LOAD FGSEA USING GENES RANKED BY logPval*sign(logFC) ###############

fgseaRes_multilevelcollapsed_resp_vs_nonresp_CFTRInh <- read.table(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/fgseaResMultilevelCollapsedMain_REACTOME_sign_bulkRNAseq_CFTRInh_10topresp_vs_10nonresp_rankedBySignLogFCxlogPval_allDEgenes.tsv"),
                                                          sep ='\t',header=T)
fgseaRes_multilevelcollapsed_resp_vs_nonresp_Fsk <- read.table(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/fgseaResMultilevelCollapsedMain_REACTOME_sign_bulkRNAseq_Fsk_10topresp_vs_10nonresp_rankedBysignLogFCxlogPval_allDEgenes.tsv"),
                                                            sep ='\t',header=T)

### FILTER:
# abs(NES)>1.5  & padj < 1e-04
fgseaRes_multilevelcollapsed_resp_vs_nonresp_CFTRInh_filtered <-
  fgseaRes_multilevelcollapsed_resp_vs_nonresp_CFTRInh[which(fgseaRes_multilevelcollapsed_resp_vs_nonresp_CFTRInh$padj < 1e-04 &
                                                      abs(fgseaRes_multilevelcollapsed_resp_vs_nonresp_CFTRInh$NES) > 1.5),]
# & n_sign_genes > 25 (for negative NES only!)
fgseaRes_multilevelcollapsed_resp_vs_nonresp_CFTRInh_filtered <-
  fgseaRes_multilevelcollapsed_resp_vs_nonresp_CFTRInh_filtered[-which(fgseaRes_multilevelcollapsed_resp_vs_nonresp_CFTRInh_filtered$n_sign_genes < 25 &
                                                                fgseaRes_multilevelcollapsed_resp_vs_nonresp_CFTRInh_filtered$NES < 0),]

# abs(NES)>1.5  & padj < 1e-04
fgseaRes_multilevelcollapsed_resp_vs_nonresp_Fsk_filtered <-
  fgseaRes_multilevelcollapsed_resp_vs_nonresp_Fsk[which(fgseaRes_multilevelcollapsed_resp_vs_nonresp_Fsk$padj < 1e-04 &
                                                      abs(fgseaRes_multilevelcollapsed_resp_vs_nonresp_Fsk$NES) > 1.5),]
# & n_sign_genes > 25 (for negative NES only!)
fgseaRes_multilevelcollapsed_resp_vs_nonresp_Fsk_filtered <-
  fgseaRes_multilevelcollapsed_resp_vs_nonresp_Fsk_filtered[-which(fgseaRes_multilevelcollapsed_resp_vs_nonresp_Fsk_filtered$n_sign_genes < 25 &
                                                                fgseaRes_multilevelcollapsed_resp_vs_nonresp_Fsk_filtered$NES < 0),]

## manually remove irrelevant pathways:
fgseaRes_multilevelcollapsed_resp_vs_nonresp_CFTRInh_filtered <-
  fgseaRes_multilevelcollapsed_resp_vs_nonresp_CFTRInh_filtered[-which(fgseaRes_multilevelcollapsed_resp_vs_nonresp_CFTRInh_filtered$pathway %in%
                                                                         c("SARS-CoV-1 modulates host translation machinery",
                                                                           "SARS-CoV-2 modulates host translation machinery",
                                                                           "RHO GTPase cycle",
                                                                           "Asparagine N-linked glycosylation",
                                                                           "Hemostasis",
                                                                           "Cell-Cell communication",
                                                                           "Clathrin-mediated endocytosis",
                                                                           "Leishmania infection",
                                                                           "Signaling by MET",
                                                                           "Cell surface interactions at the vascular wall")),]


fgseaRes_multilevelcollapsed_resp_vs_nonresp_Fsk_filtered <-
  fgseaRes_multilevelcollapsed_resp_vs_nonresp_Fsk_filtered[which(fgseaRes_multilevelcollapsed_resp_vs_nonresp_Fsk_filtered$pathway %in%
                                                                    fgseaRes_multilevelcollapsed_resp_vs_nonresp_CFTRInh_filtered$pathway),]

write.table(fgseaRes_multilevelcollapsed_resp_vs_nonresp_Fsk_filtered,
            file.path(PROJECT_DIR, "RNAseq_analysis_v2023/fgseaResMultilevelCollapsedMain_REACTOME_sign_bulkRNAseq_Fsk_10topresp_vs_10nonresp_rankedBySignLogFCxlogPval_allDEgenes_SUBSET.tsv"),
            sep = '\t', quote = F, row.names = F)

write.table(fgseaRes_multilevelcollapsed_resp_vs_nonresp_CFTRInh_filtered,
            file.path(PROJECT_DIR, "RNAseq_analysis_v2023/fgseaResMultilevelCollapsedMain_REACTOME_sign_bulkRNAseq_CFTRInh_10topresp_vs_10nonresp_rankedBySignLogFCxlogPval_allDEgenes_SUBSET.tsv"),
            sep = '\t', quote = F, row.names = F)


# subset keeping only columns for plotting:
fgsea_Fsk_res <- fgseaRes_multilevelcollapsed_resp_vs_nonresp_Fsk_filtered[, c("NES","padj", "pathway")]
fgsea_Fsk_res$Treatment <- "Fsk770"
fgsea_CFTRInh_res <- fgseaRes_multilevelcollapsed_resp_vs_nonresp_CFTRInh_filtered[, c("NES","padj", "pathway")]
fgsea_CFTRInh_res$Treatment <- "CFTRInh"

fgsea_bothTreat_res_toplot <- rbind(fgsea_Fsk_res, fgsea_CFTRInh_res)


## plot fgsea
dotplot_fgsea_top10 <- ggplot(fgsea_bothTreat_res_toplot,
                              aes(x=Treatment,
                                  y = reorder(pathway, -NES), color = NES, size = -log10(padj))) +
  geom_point() +
  cowplot::theme_cowplot() +
  theme(axis.line  = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text.x = element_text(size = 10, vjust = 1,angle=90),
        axis.ticks = element_blank(),
        axis.text.y = element_text(size = 13)) +
  scale_color_gradient(low = "midnightblue", high = "red")


####### ===================================================================================================
####### ======================             EARLY CULTURES      ============================================
####### ===================================================================================================

DEgenes_20samples_FSKresponse_early <- read.csv(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DEgenes_FSK770response_earlyCultures_top10resp_vs_top10nonresp_baseMean50.csv"))
DEgenes_20samples_CFTRInhresponse_early <- read.csv(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DEgenes_CFTRInhresponse_earlyCultures_top10resp_vs_top10nonresp_baseMean50.csv"))


######################################################
######################################################
### run fgsea for sign DE genes only (with padj < 0.05) or for all genes and with baseMean > 50
# using either logFC, sign(logFC)*log(pvalue) or Wald stat to rank the genes
# for Fsk:
fgseaRes_multilevel_resp_vs_nonresp_Fsk_early <- run_fgsea_MultilevelCollapsed(DEgenes_20samples_FSKresponse_early,
                                                                         only_sign_DEgenes = FALSE,
                                                                         ranked_by = "sign(logFC)*-log10pvalue")

fgseaRes_multilevelcollapsed_resp_vs_nonresp_Fsk_early <- as.data.frame(fgseaRes_multilevel_resp_vs_nonresp_Fsk_early[[2]])
fgseaRes_multilevelcollapsed_resp_vs_nonresp_Fsk_early <- addNumbersOfSignDEGs(fgseaRes_multilevelcollapsed_resp_vs_nonresp_Fsk_early,
                                                                         DEGs_deseq = DEgenes_20samples_FSKresponse_early)

write.table(fgseaRes_multilevel_resp_vs_nonresp_Fsk_early[[1]], sep = '\t', quote = F, row.names = F,
            paste0(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/fgseaResMultilevel_REACTOME_sign_bulkRNAseq_Fsk_earlyCultures_10topresp_vs_10nonresp_rankedBysignLogFCxlogPval_allDEgenes.tsv")))

write.table(fgseaRes_multilevelcollapsed_resp_vs_nonresp_Fsk_early , sep = '\t', quote = F, row.names = F,
            file.path(PROJECT_DIR, "RNAseq_analysis_v2023/fgseaResMultilevelCollapsedMain_REACTOME_sign_bulkRNAseq_Fsk_earlyCultures_10topresp_vs_10nonresp_rankedBysignLogFCxlogPval_allDEgenes.tsv"))


## load fgsea table:
fgseaRes_multilevelcollapsed_resp_vs_nonresp_Fsk_early <-
  read.table( file.path(PROJECT_DIR, "RNAseq_analysis_v2023/fgseaResMultilevelCollapsedMain_REACTOME_sign_bulkRNAseq_Fsk_earlyCultures_10topresp_vs_10nonresp_rankedBysignLogFCxlogPval_allDEgenes.tsv"),
              sep='\t',header=T)


# plot pathways with at least 2 sign genes  and abs(NES) > 1.5
fgseaRes_Fsk_early_toPlot <- fgseaRes_multilevelcollapsed_resp_vs_nonresp_Fsk_early[which(
  fgseaRes_multilevelcollapsed_resp_vs_nonresp_Fsk_early$n_sign_genes > 1 &
    abs(fgseaRes_multilevelcollapsed_resp_vs_nonresp_Fsk_early$NES) > 1.5), c("NES","padj", "pathway")]
fgseaRes_Fsk_early_toPlot$Treatment <- "Fsk770"

# remove irrelevant pathways:
fgseaRes_Fsk_early_toPlot <- fgseaRes_Fsk_early_toPlot[-which(fgseaRes_Fsk_early_toPlot$pathway %in%
                                                                c("Metabolism of carbohydrates","RHO GTPase Effectors",
                                                                  "Leishmania infection","Immunoregulatory interactions between a Lymphoid and a non-Lymphoid cell",
                                                                  "Extra-nuclear estrogen signaling","Clathrin-mediated endocytosis",
                                                                  "EPH-Ephrin signaling", "ESR-mediated signaling")),]
write.table(fgseaRes_multilevelcollapsed_resp_vs_nonresp_Fsk_early[which(fgseaRes_multilevelcollapsed_resp_vs_nonresp_Fsk_early$pathway %in% fgseaRes_Fsk_early_toPlot$pathway),] ,
            sep = '\t', quote = F, row.names = F,
            file.path(PROJECT_DIR, "RNAseq_analysis_v2023/fgseaResMultilevelCollapsedMain_REACTOME_sign_bulkRNAseq_Fsk_earlyCultures_10topresp_vs_10nonresp_rankedBysignLogFCxlogPval_allDEgenes_SUBSET.tsv"))


dotplot_fgsea_top10_fsk <- ggplot(fgseaRes_Fsk_early_toPlot,
                              aes(x=Treatment,
                                  y = reorder(pathway, -NES), color = NES, size = -log10(padj))) +
  geom_point() +
  cowplot::theme_cowplot() +
  theme(axis.line  = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text.x = element_text(size = 10, vjust = 1),
        axis.ticks = element_blank(),
        axis.text.y = element_text(size = 13)) +
  scale_color_gradient2(low = "midnightblue", midpoint = 0, mid = "white", high = "red")

pdf(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DotPlot_fgseaCollapsed_top10_fsk770_earlyCultures_signLogFCxlogPval_min2signDEG_NES1.5_SUBSET.pdf"),
    width = 12, height = 4)
print(dotplot_fgsea_top10_fsk)
dev.off()


# for CFTRInh:
fgseaRes_multilevel_resp_vs_nonresp_CFTRInh_early <- run_fgsea_MultilevelCollapsed(DEgenes_20samples_CFTRInhresponse_early,
                                                                             only_sign_DEgenes = FALSE,
                                                                             ranked_by = "sign(logFC)*-log10pvalue")
fgseaRes_multilevelcollapsed_resp_vs_nonresp_CFTRInh_early <- as.data.frame(fgseaRes_multilevel_resp_vs_nonresp_CFTRInh_early[[2]])
fgseaRes_multilevelcollapsed_resp_vs_nonresp_CFTRInh_early <- addNumbersOfSignDEGs(fgseaRes_multilevelcollapsed_resp_vs_nonresp_CFTRInh_early,
                                                                             DEGs_deseq = DEgenes_20samples_CFTRInhresponse_early)

write.table(fgseaRes_multilevel_resp_vs_nonresp_CFTRInh_early[[1]], sep = '\t', quote = F, row.names = F,
            paste0(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/fgseaResMultilevel_REACTOME_sign_bulkRNAseq_CFTRInh_earlyCultures_10topresp_vs_10nonresp_rankedBysignLogFCxlogPval_signDEgenes.tsv")))

write.table(fgseaRes_multilevelcollapsed_resp_vs_nonresp_CFTRInh_early , sep = '\t', quote = F, row.names = F,
            file.path(PROJECT_DIR, "RNAseq_analysis_v2023/fgseaResMultilevelCollapsedMain_REACTOME_sign_bulkRNAseq_CFTRInh_earlyCultures_10topresp_vs_10nonresp_rankedBysignLogFCxlogPval_signDEgenes.tsv"))


# subset keeping only columns for plotting:
fgsea_Fsk_res <- fgseaRes_multilevel_resp_vs_nonresp_Fsk_early[[2]][, c("NES","padj", "pathway")]
fgsea_Fsk_res$Treatment <- "Fsk770"
fgsea_CFTRInh_res <- fgseaRes_multilevel_resp_vs_nonresp_CFTRInh_early[[2]][, c("NES","padj", "pathway")]
fgsea_CFTRInh_res$Treatment <- "CFTRInh"

fgsea_bothTreat_res_toplot <- rbind(fgsea_Fsk_res, fgsea_CFTRInh_res)

## plot fgsea
dotplot_fgsea_top10 <- ggplot(fgsea_bothTreat_res_toplot,
                              aes(x=Treatment,
                                  y = reorder(pathway, -NES), color = NES, size = -log10(padj))) +
  geom_point() +
  cowplot::theme_cowplot() +
  theme(axis.line  = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text.x = element_text(size = 10, vjust = 1),
        axis.ticks = element_blank(),
        axis.text.y = element_text(size = 13)) +
  scale_color_gradient(low = "midnightblue", high = "red")


#########################################################################################################################
###########    MODULE SCORES FOR SUBSET OF PATHWAYS (FGSEA RANKED BY -log10pval x sign(logFC))           ################
############                                 BOTH TREATMENTS             ################################################
#########################################################################################################################

###################################   LATE CULTURES   #####################################

deseq_out_Fsk770_top10 <- readRDS(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DeseqOut_top10responders_vs_top10nonresponders_fsk770_Feb2023.rds"))
deseq_out_CFTRInh_top10 <- readRDS(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DeseqOut_top10responders_vs_top10nonresponders_CFTRInh_Feb2023.rds"))

Fsk_pathways_fgsea <- fgseaRes_multilevelcollapsed_resp_vs_nonresp_Fsk_filtered
CFTRInh_pathways_fgsea <- fgseaRes_multilevelcollapsed_resp_vs_nonresp_CFTRInh_filtered

# plot correlation between module scores for each geneset tested in fgsea for each treatment vs patient response (same treatment):
for (i in 1:nrow(Fsk_pathways_fgsea)) {
  # module_scores <- AddGeneSetScore(dds = deseq_out_Fsk770,
  #                                  features = as.character(strsplit(Fsk_pathways_fgsea$leadingEdge[i], ", ")[[1]]),
  #                                  name = Fsk_pathways_fgsea$pathway[i])
  module_scores_top10 <- AddGeneSetScore(dds = deseq_out_Fsk770_top10,
                                         features = as.character(strsplit(Fsk_pathways_fgsea$leadingEdge[i], ", ")[[1]]),
                                         name = Fsk_pathways_fgsea$pathway[i])
  if (i == 1) {
    # ModuleScoreTable_Fsk770 <- module_scores
    ModuleScoreTable_Fsk770_top10 <- module_scores_top10
  }
  else {
    # ModuleScoreTable_Fsk770  <- cbind(ModuleScoreTable_Fsk770, module_scores)
    ModuleScoreTable_Fsk770_top10  <- cbind(ModuleScoreTable_Fsk770_top10, module_scores_top10)
  }
}

for (i in 1:nrow(CFTRInh_pathways_fgsea)) {
  # module_scores <- AddGeneSetScore(dds = deseq_out_CFTRInh,
  #                                  features = as.character(strsplit(CFTRInh_pathways_fgsea$leadingEdge[i], ", ")[[1]]),
  #                                  name = CFTRInh_pathways_fgsea$pathway[i])
  module_scores_top10 <- AddGeneSetScore(dds = deseq_out_CFTRInh_top10,
                                         features = as.character(strsplit(CFTRInh_pathways_fgsea$leadingEdge[i], ", ")[[1]]),
                                         name = CFTRInh_pathways_fgsea$pathway[i], nbin = 22)
  if (i == 1) {
    # ModuleScoreTable_CFTRInh <- module_scores
    ModuleScoreTable_CFTRInh_top10 <- module_scores_top10
  }
  else {
    # ModuleScoreTable_CFTRInh  <- cbind(ModuleScoreTable_CFTRInh, module_scores)
    ModuleScoreTable_CFTRInh_top10  <- cbind(ModuleScoreTable_CFTRInh_top10, module_scores_top10)
  }
}

table_list <- list(ModuleScoreTable_Fsk770_top10,ModuleScoreTable_CFTRInh_top10)
# add column with Sample name
table_list <- lapply(X = table_list, FUN = function(x) { x <- cbind(x, "Sample" = rownames(x)) } )
# melt the data table for plotting
table_list <- lapply(X = table_list, FUN = function(x) { reshape2::melt(x)} )

# add Treatment column:
ModuleScoreTable_Fsk770_top10 <- table_list[[1]]; ModuleScoreTable_CFTRInh_top10 <-  table_list[[2]]

ModuleScoreTable_Fsk770_top10$Treatment <- "661+445+Fsk+770"
ModuleScoreTable_CFTRInh_top10$Treatment <- "661+445+Inh"

ModuleScoreTable_top10_patients <- rbind(ModuleScoreTable_Fsk770_top10,ModuleScoreTable_CFTRInh_top10)

colnames(ModuleScoreTable_top10_patients) <- c("SampleName", "pathway","ModuleScore", "Treatment")

# add leading Edge genes:
ModuleScoreTable_top10_patients$leadingEdge <- NA
for (pathway in unique(ModuleScoreTable_top10_patients$pathway[which(ModuleScoreTable_top10_patients$Treatment == "661+445+Fsk+770")])) {

  ModuleScoreTable_top10_patients$leadingEdge[which(ModuleScoreTable_top10_patients$Treatment =="661+445+Fsk+770" &
                                                      ModuleScoreTable_top10_patients$pathway == pathway)] <-
    Fsk_pathways_fgsea$leadingEdge[which(gsub(" |-|\\(|\\)|\\/", "\\.", Fsk_pathways_fgsea$pathway) ==  gsub("1$", "", pathway))]
}

for (pathway in unique(ModuleScoreTable_top10_patients$pathway[which(ModuleScoreTable_top10_patients$Treatment == "661+445+Inh")])) {

  ModuleScoreTable_top10_patients$leadingEdge[which(ModuleScoreTable_top10_patients$Treatment == "661+445+Inh" &
                                                      ModuleScoreTable_top10_patients$pathway == pathway)] <-
    CFTRInh_pathways_fgsea$leadingEdge[which(gsub(" |-|\\(|\\)|\\/", "\\.", CFTRInh_pathways_fgsea$pathway) ==  gsub("1$", "", pathway))]
}


# merge with treatment responses
ModuleScoreTable_top10_patients_withResponse <- merge(ModuleScoreTable_top10_patients, TreatResponses_rankings_D28_fsk_CFTRInh)


pearson_corrtable_10vs10 <- c()

for (pathway in unique(ModuleScoreTable_top10_patients_withResponse$pathway)) {
  # get pearson correlation & p-value
  if (pathway %in% unique(ModuleScoreTable_top10_patients_withResponse$pathway[ModuleScoreTable_top10_patients_withResponse$Treatment == "661+445+Inh"])) {
    corr_CFTRInh <- cor.test(ModuleScoreTable_top10_patients_withResponse$ModuleScore[ModuleScoreTable_top10_patients_withResponse$pathway == pathway &
                                                                                        ModuleScoreTable_top10_patients_withResponse$Treatment == "661+445+Inh"],
                             ModuleScoreTable_top10_patients_withResponse$Response[ModuleScoreTable_top10_patients_withResponse$pathway == pathway &
                                                                                     ModuleScoreTable_top10_patients_withResponse$Treatment == "661+445+Inh"])

    pearson_corrtable_10vs10 <- rbind(pearson_corrtable_10vs10,
                                      cbind(pathway, corr_CFTRInh$estimate, corr_CFTRInh$p.value, "661+445+Inh"))
  }

  if (pathway %in% unique(ModuleScoreTable_top10_patients_withResponse$pathway[ModuleScoreTable_top10_patients_withResponse$Treatment == "661+445+Fsk+770"])) {
    corr_Fsk770 <- cor.test(ModuleScoreTable_top10_patients_withResponse$ModuleScore[ModuleScoreTable_top10_patients_withResponse$pathway == pathway &
                                                                                       ModuleScoreTable_top10_patients_withResponse$Treatment == "661+445+Fsk+770"],
                            ModuleScoreTable_top10_patients_withResponse$Response[ModuleScoreTable_top10_patients_withResponse$pathway == pathway &
                                                                                    ModuleScoreTable_top10_patients_withResponse$Treatment == "661+445+Fsk+770"])
    # minus before corr_Fsk770$estimate because the lowest (negative) value = best responder
    # (i.e. the "positive" correlation with response value means actually negative correlation with response (from best responders --> worst responders))
    pearson_corrtable_10vs10 <- rbind(pearson_corrtable_10vs10,
                                      cbind(pathway,-corr_Fsk770$estimate, corr_Fsk770$p.value, "661+445+Fsk+770"))
  }
}

pearson_corrtable_10vs10 <- as.data.frame(pearson_corrtable_10vs10)
colnames(pearson_corrtable_10vs10)[2:4] <- c("Pearson_correlation", "p.value", "Treatment")
write.table(pearson_corrtable_10vs10,file.path(PROJECT_DIR, "RNAseq_analysis_v2023/PearsonCorrelationTable_bulkRNAseq_subsetPathways_fgseaRankedlogPvalxsignFC_moduleScore_vs_Response_10resp_10nonresp.txt"), sep='\t', quote=F,row.names=F)

################### NOW ADD TO FGSEA TABLE ALSO MODULE SCORE CORRELATION VALUES:
# load the table with pearson correlation scores/pvalues
pearson_corrtable_10vs10 <- read.table(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/PearsonCorrelationTable_bulkRNAseq_subsetPathways_fgseaRankedlogPvalxsignFC_moduleScore_vs_Response_10resp_10nonresp.txt"), sep='\t',header=T)
pearson_corrtable_10vs10$Treatment <- ifelse(pearson_corrtable_10vs10$Treatment == "661+445+Fsk+770","Fsk770","CFTRInh")
# rename pathways according to the original:
for (pathway in unique(fgsea_bothTreat_res_toplot$pathway) ) {
  pearson_corrtable_10vs10$pathway[pearson_corrtable_10vs10$pathway == paste0(gsub(" |-|\\(|\\)|\\/", "\\.",pathway), "1")] <- pathway
}

# now just remove the pathways that won't be plotted:
# pearson_corrtable_10vs10_plot <- pearson_corrtable_10vs10[which(pearson_corrtable_10vs10$pathway %in% unique(fgsea_reduced_bothTreatments_2dataTypes_plot$pathway)),]

pathways_names <- c("Extracellular matrix organization","Regulation of Insulin-like Growth Factor (IGF) transport and uptake by Insulin-like Growth Factor Binding Proteins (IGFBPs)",
                    "Interleukin-4 and Interleukin-13 signaling","Platelet degranulation" , "Neutrophil degranulation",
                    "Signaling by TGFB family members","Signaling by Receptor Tyrosine Kinases" ,"Interferon Signaling" ,"Signaling by Interleukins",
                    "MAPK family signaling cascades","GPCR ligand binding","Programmed Cell Death","Intra-Golgi and retrograde Golgi-to-ER traffic",
                    "Diseases of signal transduction by growth factor receptors and second messengers","Toll-like Receptor Cascades" ,
                    "DNA strand elongation","Eukaryotic Translation Elongation")

pearson_corrtable_10vs10_plot <- pearson_corrtable_10vs10
pearson_corrtable_10vs10_plot$p.value <- as.numeric(pearson_corrtable_10vs10_plot$p.value)
pearson_corrtable_10vs10_plot$Pearson_correlation <- as.numeric(pearson_corrtable_10vs10_plot$Pearson_correlation)

dotplot_pearson_corr_pathways_bulk <- ggplot(pearson_corrtable_10vs10_plot,
                                             aes(x=Treatment,
                                                 y = factor(pathway,
                                                            levels = rev(pathways_names)),
                                                 color = Pearson_correlation,
                                                 size = -log10(p.value))) +
  geom_point() +
  cowplot::theme_cowplot() +
  theme(axis.line  = element_blank(),
        strip.text.y = element_text(size = 10),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text.x = element_text(angle = 90, size=10, vjust = 0.5, hjust=1),
        axis.ticks = element_blank(),
        axis.text.y = element_text(size = 12) #,
        # strip.background = element_rect(
        #   #color="black",
        #   fill=factor(fgsea_reduced_bothTreatments_2dataTypes_plot$contrast) #, size=1, linetype="solid"
        # )) +
  ) +
  scale_color_gradientn(colours = RColorBrewer::brewer.pal(9,"PiYG"),limits = c(-0.75,0.75) )


####################################       EARLY CULTURES    ##############################################

Fsk_pathways_fgsea_early_filtered <-
  read.table(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/fgseaResMultilevelCollapsedMain_REACTOME_sign_bulkRNAseq_Fsk_earlyCultures_10topresp_vs_10nonresp_rankedBysignLogFCxlogPval_allDEgenes_SUBSET.tsv"),
             sep = '\t', header=T)
deseq_out_Fsk770_early_top10 <- readRDS(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DeseqOut_top10responders_vs_top10nonresponders_earlyCultures_fsk770_Apr2024.rds"))


# plot correlation between module scores for each geneset tested in fgsea for each treatment vs patient response (same treatment):
for (i in 1:nrow(Fsk_pathways_fgsea_early_filtered)) {
    module_scores_top10 <- AddGeneSetScore(dds = deseq_out_Fsk770_early_top10, nbin = 21,
                                         features = as.character(strsplit(Fsk_pathways_fgsea_early_filtered$leadingEdge[i], ", ")[[1]]),
                                         name = Fsk_pathways_fgsea_early_filtered$pathway[i])
  if (i == 1) {
    ModuleScoreTable_Fsk770_top10 <- module_scores_top10
  }
  else {
    ModuleScoreTable_Fsk770_top10  <- cbind(ModuleScoreTable_Fsk770_top10, module_scores_top10)
  }
}

# add column with Sample name
ModuleScoreTable_Fsk770_top10$Sample = rownames(ModuleScoreTable_Fsk770_top10)
# melt the data table for plotting
ModuleScoreTable_Fsk770_top10 <-  reshape2::melt(ModuleScoreTable_Fsk770_top10)

# add treatment colmn
ModuleScoreTable_Fsk770_top10$Treatment <- "661+445+Fsk+770"

colnames(ModuleScoreTable_Fsk770_top10) <- c("SampleName", "pathway","ModuleScore", "Treatment")

# add leading Edge genes:
ModuleScoreTable_Fsk770_top10$leadingEdge <- NA
for (pathway in unique(ModuleScoreTable_Fsk770_top10$pathway)) {

  ModuleScoreTable_Fsk770_top10$leadingEdge[which(ModuleScoreTable_Fsk770_top10$pathway == pathway)] <-
    Fsk_pathways_fgsea_early_filtered$leadingEdge[which(gsub(" |-|\\(|\\)|\\/", "\\.", Fsk_pathways_fgsea_early_filtered$pathway) ==
                                                          gsub("1$", "", pathway))]
}

# merge with treatment responses
ModuleScoreTable_top10_Fsk_early_withResponse <- merge(ModuleScoreTable_Fsk770_top10, Ussing_TreatResponse_early)

# calculate pearson correlation
pearson_corrtable_10vs10 <- c()
spearman_corrtable_10vs10 <- c()
for (pathway in unique(ModuleScoreTable_top10_Fsk_early_withResponse$pathway)) {
  # get pearson correlation & p-value
       corr_Fsk770 <- cor.test(ModuleScoreTable_top10_Fsk_early_withResponse$ModuleScore[ModuleScoreTable_top10_Fsk_early_withResponse$pathway == pathway ],
                               ModuleScoreTable_top10_Fsk_early_withResponse$Response[ModuleScoreTable_top10_Fsk_early_withResponse$pathway == pathway ])
       corr_Fsk770_sp <- cor.test(ModuleScoreTable_top10_Fsk_early_withResponse$ModuleScore[ModuleScoreTable_top10_Fsk_early_withResponse$pathway == pathway ],
                               ModuleScoreTable_top10_Fsk_early_withResponse$Rank[ModuleScoreTable_top10_Fsk_early_withResponse$pathway == pathway],
                               method = "spearman")

       # minus before corr_Fsk770$estimate because the lowest (negative) value = best responder
    # (i.e. the "positive" correlation with response value means actually negative correlation with response (from best responders --> worst responders))
    pearson_corrtable_10vs10 <- rbind(pearson_corrtable_10vs10,
                                      cbind(pathway,-corr_Fsk770$estimate, corr_Fsk770$p.value, "661+445+Fsk+770"))

    spearman_corrtable_10vs10 <- rbind(spearman_corrtable_10vs10,
                                      cbind(pathway, -corr_Fsk770_sp$estimate, corr_Fsk770_sp$p.value, "661+445+Fsk+770"))
}


pearson_corrtable_10vs10 <- as.data.frame(pearson_corrtable_10vs10)
colnames(pearson_corrtable_10vs10)[2:4] <- c("Pearson_correlation", "p.value", "Treatment")
write.table(pearson_corrtable_10vs10,
            file.path(PROJECT_DIR, "RNAseq_analysis_v2023/PearsonCorrelationTable_bulkRNAseq_day14_subsetPathways_fgseaRankedlogPvalxsignFC_moduleScore_vs_Response_10resp_10nonresp.txt"),
            sep='\t', quote=F,row.names=F)

spearman_corrtable_10vs10 <- as.data.frame(spearman_corrtable_10vs10)
colnames(spearman_corrtable_10vs10)[2:4] <- c("Spearman_correlation", "p.value", "Treatment")
write.table(spearman_corrtable_10vs10,
            file.path(PROJECT_DIR, "RNAseq_analysis_v2023/SpearmanCorrelationTable_bulkRNAseq_day14_subsetPathways_fgseaRankedlogPvalxsignFC_moduleScore_vs_Response_10resp_10nonresp.txt"),
            sep='\t', quote=F,row.names=F)


################### NOW ADD TO FGSEA TABLE ALSO MODULE SCORE CORRELATION VALUES:
# load the table with pearson correlation scores/pvalues
pearson_corrtable_10vs10 <- read.table(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/PearsonCorrelationTable_bulkRNAseq_day14_subsetPathways_fgseaRankedlogPvalxsignFC_moduleScore_vs_Response_10resp_10nonresp.txt"), sep='\t',header=T)
pearson_corrtable_10vs10$Treatment <- "Fsk770"
# rename pathways according to the original:
for (pathway in unique(Fsk_pathways_fgsea_early_filtered$pathway) ) {
  pearson_corrtable_10vs10$pathway[pearson_corrtable_10vs10$pathway == paste0(gsub(" |-|\\(|\\)|\\/", "\\.",pathway), "1")] <- pathway
}

spearman_corrtable_10vs10$Treatment <- "Fsk770"
# rename pathways according to the original:
for (pathway in unique(Fsk_pathways_fgsea_early_filtered$pathway) ) {
  spearman_corrtable_10vs10$pathway[spearman_corrtable_10vs10$pathway == paste0(gsub(" |-|\\(|\\)|\\/", "\\.",pathway), "1")] <- pathway
}


pearson_corrtable_10vs10_plot <- pearson_corrtable_10vs10 %>%
  mutate(p.value = as.numeric(p.value),
         Pearson_correlation = as.numeric(Pearson_correlation))

spearman_corrtable_10vs10_plot <- spearman_corrtable_10vs10 %>%
  mutate(p.value = as.numeric(p.value),
         Spearman_correlation = as.numeric(Spearman_correlation))

dotplot_pearson_corr_pathways_bulk_early <- ggplot(pearson_corrtable_10vs10_plot,
                                             aes(x=Treatment,
                                                 y = factor(pathway,
                                                            levels = Fsk_pathways_fgsea_early_filtered$pathway[order(-Fsk_pathways_fgsea_early_filtered$NES)]),
                                                 color = Pearson_correlation,
                                                 size = -log10(p.value))) +
  geom_point() +
  cowplot::theme_cowplot() +
  theme(axis.line  = element_blank(),
        strip.text.y = element_text(size = 10),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text.x = element_text(angle = 90, size=10, vjust = 0.5, hjust=1),
        axis.ticks = element_blank(),
        axis.text.y = element_text(size = 12)) +
  scale_color_gradientn(colours = RColorBrewer::brewer.pal(9,"PRGn"),limits = c(-0.8,0.8) )

dotplot_spearman_corr_pathways_bulk_early <- ggplot(spearman_corrtable_10vs10_plot,
                                                   aes(x=Treatment,
                                                       y = factor(pathway,
                                                                  levels = Fsk_pathways_fgsea_early_filtered$pathway[order(-Fsk_pathways_fgsea_early_filtered$NES)]),
                                                       color = Spearman_correlation,
                                                       size = -log10(p.value))) +
  geom_point() +
  cowplot::theme_cowplot() +
  theme(axis.line  = element_blank(),
        strip.text.y = element_text(size = 10),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text.x = element_text(angle = 90, size=10, vjust = 0.5, hjust=1),
        axis.ticks = element_blank(),
        axis.text.y = element_text(size = 12)) +
  scale_color_gradientn(colours = RColorBrewer::brewer.pal(9,"PRGn"),limits = c(-0.8,0.8) )


pdf(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DotPlot_moduleScoresPearsonSpearmanRank_earlyCultures_fgsea_rankedBylogPvalxsignFC_subset.pdf"),
    width=12,height=8)
cowplot::plot_grid(dotplot_pearson_corr_pathways_bulk_early,
                   dotplot_spearman_corr_pathways_bulk_early, nrow = 2)
dev.off()


