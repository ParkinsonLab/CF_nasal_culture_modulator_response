####################################################################################################
# 09 | Bulk RNA-seq volcano plots: DESeq2 of late (day 28) CF-F508del / CF-W1282X vs non-CF cultures, and
#      top-10 responders vs top-10 non-responders (DEGs from 07) with the 30-gene risk module labelled and genes
#      from the selected fgsea pathways (08) coloured.
# 
# Runs on         : HPC cluster (Niagara) and local computer
# Produces        : Volcano plot CF-F508del vs non-CF, day 28 (VolcanoPlot_DEGs_lateSamples_CFdel508_vs_nonCF_logFC1.0_padj5e-02.pdf)
#                   Volcano plots poor vs strong responders, both read-outs, risk-module genes labelled
#                   (VolcanoPlot_DEGs_<CFTRInh|Fsk770>_10resp_vs_10nonresp_logFC2.5_top30DEGs_..._Feb2024.pdf)
#                   Volcano plot poor vs strong responders in day-14 cultures
#                   (VolcanoPlot_DEGs_Fsk770_earlyCultures_10resp_vs_10nonresp_..._Apr2024.pdf)
# Inputs          : Countdata_88NasalSamples_Jun21.txt and Metadata_88NasalSamples_2021.txt (88 samples; see 06),
#                   outputs of 07 and 08
# Outputs         : DEgenes_lateNasal_<CFdel508|CFW1282X>_vs_nonCF_baseMean50.csv, volcano plot PDFs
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
library(clusterProfiler)
library(biomaRt)
library(ReactomePA)
library(DOSE)
library(KEGG.db)
library(org.Mm.eg.db)
library(org.Hs.eg.db)
library(pheatmap)
library(genefilter)
library(RColorBrewer)
library(GO.db)
library(topGO)
library(dplyr)
library(gage)
library(ggsci)
library(fgsea)

Do_DEtable_for_Volcano <- function(DEgenes, log2FCthreshold) {
  DE_table_CF_vs_nonCF_for_volcplot  <- DEgenes
  DE_table_CF_vs_nonCF_for_volcplot$padj[DE_table_CF_vs_nonCF_for_volcplot$padj == 0] <- 10e-300
  DE_table_CF_vs_nonCF_for_volcplot$Significance <- "NS"
  DE_table_CF_vs_nonCF_for_volcplot$Significance[(DE_table_CF_vs_nonCF_for_volcplot$log2FoldChange > log2FCthreshold) &
                                                   (DE_table_CF_vs_nonCF_for_volcplot$padj < 0.05)] <- "SR"
  DE_table_CF_vs_nonCF_for_volcplot$Significance[(DE_table_CF_vs_nonCF_for_volcplot$log2FoldChange < -log2FCthreshold) &
                                                   (DE_table_CF_vs_nonCF_for_volcplot$padj < 0.05)] <- "SL"
  return(DE_table_CF_vs_nonCF_for_volcplot)
}

## add flag to DEGs that are present in gene lists to be able to color them on VlcPlot:
add_DEGinPathways_flag <- function(DE_table_for_volcplot, treatment, reduced_fgsea_genes) {
  DE_table_for_volcplot$present_in_pathways <- "no"
  if (treatment == "CFTRInh") {
    reduced_genesets_bulkRNAseq_Inh <- reduced_fgsea_genes
    DE_table_for_volcplot$present_in_pathways[
      DE_table_for_volcplot$gene %in% reduced_genesets_bulkRNAseq_Inh] <- "yes"
  } else {
    reduced_genesets_bulkRNAseq_Fsk770 <- reduced_fgsea_genes
    DE_table_for_volcplot$present_in_pathways[
      DE_table_for_volcplot$gene %in% reduced_genesets_bulkRNAseq_Fsk770] <- "yes"
  }

  ## add color value for genes present in pathways (and black for "no" in $present_in_pathways):
  DE_table_for_volcplot$color_DEG <- "black"
  DE_table_for_volcplot$color_DEG[DE_table_for_volcplot$present_in_pathways == "yes"] <- "blue"
  return(DE_table_for_volcplot)
}

MakeVolcanoPlot <- function(DE_table_CF_vs_nonCF_for_volcplot, show_genes_below_pval,
                            label_genes_above_baseMean = 50,
                            label_genes_above_logFC, color_genes_above_logFC = label_genes_above_logFC) {
  VlcValues <- c("NS" = "black",
                 "SL" ="#238725",
                 "SR" = "#238725")
  # pos <- position_jitter(width = 0.3, seed = 2)

  ggplot(DE_table_CF_vs_nonCF_for_volcplot, aes(x=log2FoldChange, y=-log10(padj)), label = gene) +
    geom_point(# position = pos,
      aes(color=factor(Significance)), alpha=0.9, size=1.2) +
    theme_bw() +
    geom_vline(xintercept= label_genes_above_logFC, linetype="dashed", color = "red", size = 0.4) +
    geom_vline(xintercept= -label_genes_above_logFC, linetype="dashed", color = "red", size = 0.4) +
    #xlim(-2.5,2.5) +
    theme(legend.background=element_rect(),
          panel.grid.major=element_blank(),   #Remove gridlines
          panel.grid.minor=element_blank(),   #Remove gridlines
          axis.text.x=element_text(angle=0, size=24, vjust=1),
          axis.text.y=element_text(angle=0, size=24, vjust=1),
          axis.title=element_text(size=12),
          axis.title.x = element_text(size = 28),
          axis.title.y = element_text(size = 28),

          #Legend
          legend.position="none",
          legend.key=element_blank(),     #removes the border
          title=element_text(size=6),     #Title text size
          legend.title=element_blank(),       #Remove the title
          legend.text = element_blank()) +     #Remove the text of the legend
    scale_color_manual(values = VlcValues) +
    #Change the size of the icons/symbols in the legend
    guides(colour = guide_legend(override.aes=list(size=2.5))) +
    #Set x- and y-axes labels
    xlab(bquote(~Log[2]~"(Fold Change)")) +
    ylab(bquote(~-Log[10]~"(P.adjusted)")) +
    #Tidy the text labels for a subset of genes
    # ggrepel::geom_text_repel(data=DE_table_CF_vs_nonCF_for_volcplot[which((abs(DE_table_CF_vs_nonCF_for_volcplot$log2FoldChange) > label_genes_above_logFC) &
    #                                                                         (DE_table_CF_vs_nonCF_for_volcplot$padj < show_genes_below_pval) &
    #                                                                         DE_table_CF_vs_nonCF_for_volcplot$baseMean >label_genes_above_baseMean),],
    #                          aes(label= DE_table_CF_vs_nonCF_for_volcplot$gene[which(abs(DE_table_CF_vs_nonCF_for_volcplot$log2FoldChange) > label_genes_above_logFC &
    #                                                                                    (DE_table_CF_vs_nonCF_for_volcplot$padj < show_genes_below_pval) &
    #                                                                                    DE_table_CF_vs_nonCF_for_volcplot$baseMean >label_genes_above_baseMean)],
    ggrepel::geom_text_repel(data = DE_table_CF_vs_nonCF_for_volcplot[which(abs(DE_table_CF_vs_nonCF_for_volcplot$log2FoldChange) > label_genes_above_logFC &
                                                                              (DE_table_CF_vs_nonCF_for_volcplot$present_in_pathways == "yes") &
                                                                              (DE_table_CF_vs_nonCF_for_volcplot$padj < show_genes_below_pval) &
                                                                              DE_table_CF_vs_nonCF_for_volcplot$baseMean >label_genes_above_baseMean),],
                             aes(label=DE_table_CF_vs_nonCF_for_volcplot$gene[which(abs(DE_table_CF_vs_nonCF_for_volcplot$log2FoldChange) > label_genes_above_logFC &
                                                                    (DE_table_CF_vs_nonCF_for_volcplot$present_in_pathways == "yes") &
                                                                    (DE_table_CF_vs_nonCF_for_volcplot$padj < show_genes_below_pval) &
                                                                      DE_table_CF_vs_nonCF_for_volcplot$baseMean > label_genes_above_baseMean)],
                                 vjust=1.8),
                             max.overlaps = 17,
                             segment.color="#b3b5b3",
                             seed=7,
                             force=20,
                             xlim = c(NA, -color_genes_above_logFC),
                             position = ggpp::position_nudge_center(x = 0.2,
                                                              y = 0.3 ,
                                                              direction = "split"
                                                              ),
                             color = as.factor(DE_table_CF_vs_nonCF_for_volcplot$color_DEG[which(abs(DE_table_CF_vs_nonCF_for_volcplot$log2FoldChange) > color_genes_above_logFC &
                                                                                                   (DE_table_CF_vs_nonCF_for_volcplot$present_in_pathways == "yes") &
                                                                                                    (DE_table_CF_vs_nonCF_for_volcplot$padj < show_genes_below_pval) &
                                                                                                   DE_table_CF_vs_nonCF_for_volcplot$baseMean >label_genes_above_baseMean)]),
                             size = 9.5)
}


############################### ############################### ############################### ############################### ###############################
############################### ############################### ############################### ############################### ###############################
###############################           ANALYSE DESEQ OUTPUTS FOR CFdel508/CFW1282X vs nonCF samples AND DO VLC PLOTS              ##########################
############################### ############################### ############################### ############################### ###############################
############################### ############################### ############################### ############################### ###############################

# Import metadata file
metadata <- read.table(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/Metadata_88NasalSamples_2021.txt"),
                       sep = '\t', header = T)

# Import countdata file for 88 nasal samples:
countdata_88samples_nasal <- read.table(file.path(PROJECT_DIR, "RNAseq_analysis/Countdata_88NasalSamples_Jun21.txt"), sep = '\t', header = T)

# Reorder sampleID's to match featureCounts column order.
metadata <- metadata[match(colnames(countdata_88samples_nasal), metadata$SampleName), ]

# Make sure ID's are correct
head(metadata)

# leave only d28 (late) samples:
metadata_d28 <- metadata[which(metadata$day_earlylate == "late"),]
countdata_lateNasalSamples <- countdata_88samples_nasal[, metadata_d28$SampleName]

### Deseq for all samples (RUN ON CLUSTER)
deseq_data <- DESeqDataSetFromMatrix(countData =  countdata_lateNasalSamples ,
                                     colData = metadata_d28,
                                     design = ~ condition)
deseq_data$condition <- factor(metadata_d28$condition, levels = c("nonCF", "CF_F508del", "CF_W1282X"))
design(deseq_data) <- ~ condition
deseq_data <- estimateSizeFactors(deseq_data, type = "poscounts")
deseq_out <- DESeq(deseq_data, parallel = TRUE )

saveRDS(deseq_out, "DeseqOut_46lateNasalSamples_June2021_nonCF_vsCfdel508_vsCFW1282X.rds")

############################################ OPEN ON LOCAL PC #####################################################

deseq_out_lateNasal_nonCF_vs_CF <- readRDS(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DeseqOut_46lateNasalSamples_June2021_nonCF_vsCfdel508_vsCFW1282X.rds"))
resultsNames(deseq_out_lateNasal_nonCF_vs_CF)
#[1] "Intercept"                     "condition_CF_F508del_vs_nonCF" "condition_CF_W1282X_vs_nonCF"

deseq_out_late_CF508del_vs_nonCF  <-  as.data.frame(results(deseq_out_lateNasal_nonCF_vs_CF, name="condition_CF_F508del_vs_nonCF"))
deseq_out_late_CFW1282X_vs_nonCF  <-  as.data.frame(results(deseq_out_lateNasal_nonCF_vs_CF, name="condition_CF_W1282X_vs_nonCF"))

deseq_out_late_CF508del_vs_nonCF$gene <- rownames(deseq_out_late_CF508del_vs_nonCF)
deseq_out_late_CFW1282X_vs_nonCF$gene <- rownames(deseq_out_late_CFW1282X_vs_nonCF)

# first order DEGs by baseMean and see whether any of them have really low expression, throw them out to reduce noise
DEgenes_late_CF508del_vs_nonCF <- deseq_out_late_CF508del_vs_nonCF[order(deseq_out_late_CF508del_vs_nonCF$baseMean, decreasing = T),]
DEgenes_late_CFW1282X_vs_nonCF <- deseq_out_late_CFW1282X_vs_nonCF[order(deseq_out_late_CFW1282X_vs_nonCF$baseMean, decreasing = T),]

# let's keep ~15k only (basemean > 50)
DEgenes_late_CF508del_vs_nonCF <- DEgenes_late_CF508del_vs_nonCF[which(DEgenes_late_CF508del_vs_nonCF$baseMean > 50),]
DEgenes_late_CFW1282X_vs_nonCF <- DEgenes_late_CFW1282X_vs_nonCF[which(DEgenes_late_CFW1282X_vs_nonCF$baseMean > 50),]

write.csv(DEgenes_late_CF508del_vs_nonCF, file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DEgenes_lateNasal_CFdel508_vs_nonCF_baseMean50.csv"), quote=F, row.names=F)
write.csv(DEgenes_late_CFW1282X_vs_nonCF, file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DEgenes_lateNasal_CFW1282X_vs_nonCF_baseMean50.csv"), quote=F, row.names=F)


#### transform tables to plot Volcano Plot:
DEgenes_late_CF508del_vs_nonCF_forVlc_logFC1 <- Do_DEtable_for_Volcano(DEgenes_late_CF508del_vs_nonCF, log2FCthreshold = 1)
DEgenes_late_CFW1282X_vs_nonCF_forVlc_logFC1 <- Do_DEtable_for_Volcano(DEgenes_late_CFW1282X_vs_nonCF, log2FCthreshold = 1)

Volcanoplot_CFdel508_vs_nonCF_logFC1 <-
  MakeVolcanoPlot(DEgenes_late_CF508del_vs_nonCF_forVlc_logFC1,show_genes_below_pval = 5e-02, label_genes_above_logFC = 1)

Volcanoplot_CFW1282X_vs_nonCF_logFC1 <-
  MakeVolcanoPlot(DEgenes_late_CFW1282X_vs_nonCF_forVlc_logFC1,show_genes_below_pval = 5e-02, label_genes_above_logFC = 1)

pdf(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/VolcanoPlot_DEGs_lateSamples_CFdel508_vs_nonCF_logFC1.0_padj5e-02.pdf"),
    height = 17, width = 14)
plot(Volcanoplot_CFdel508_vs_nonCF_logFC1)
dev.off()
pdf(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/VolcanoPlot_DEGs_lateSamples_CFW1282X_vs_nonCF_logFC1.0_padj5e-02.pdf"),
    height = 17, width = 14)
plot(Volcanoplot_CFW1282X_vs_nonCF_logFC1)
dev.off()


####################################################################################################
################### DEC 2023: SUBSET OF FGSEA FROM BULK RNASEQ top10 resp vs top10 nonresp #########
####################################################################################################

# ===========================================================
# ==================== RE-DO VLC PLOTS ======================
# ===========================================================

# first create combined vectors of DEG genes from all the pathways/genesets for each treatment+data:
fgsea_subset_CFTRInh_bulkRNASeq <-
  read.table(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/fgseaResMultilevelCollapsedMain_REACTOME_sign_bulkRNAseq_CFTRInh_10topresp_vs_10nonresp_rankedBySignLogFCxlogPval_allDEgenes_SUBSET.tsv"),
             sep = '\t', header =T)
fgsea_subset_Fsk770_bulkRNASeq <-
  read.table(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/fgseaResMultilevelCollapsedMain_REACTOME_sign_bulkRNAseq_Fsk_10topresp_vs_10nonresp_rankedBySignLogFCxlogPval_allDEgenes_SUBSET.tsv"),
             sep = '\t', header =T)


reduced_genesets_bulkRNAseq_Fsk770 <- c(); reduced_genesets_bulkRNAseq_Inh <- c();
for (i in 1:nrow(fgsea_subset_CFTRInh_bulkRNASeq)) {

  reduced_genesets_bulkRNAseq_Inh <- unique(c(reduced_genesets_bulkRNAseq_Inh,
                                              unlist(strsplit(as.character(fgsea_subset_CFTRInh_bulkRNASeq$sign_genes_down[i]), ", ")[[1]]),
                                              unlist(strsplit(as.character(fgsea_subset_CFTRInh_bulkRNASeq$sign_genes_up[i]), ", ")[[1]])))
}

for (i in 1:nrow(fgsea_subset_Fsk770_bulkRNASeq)) {

  reduced_genesets_bulkRNAseq_Fsk770 <- unique(c(reduced_genesets_bulkRNAseq_Fsk770,
                                              unlist(strsplit(as.character(fgsea_subset_Fsk770_bulkRNASeq$sign_genes_down[i]), ", ")[[1]]),
                                              unlist(strsplit(as.character(fgsea_subset_Fsk770_bulkRNASeq$sign_genes_up[i]), ", ")[[1]])))
}

### load DEgenes:
DEgenes_20samples_CFTRInhresponse <- read.csv(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DEgenes_CFTRInhresponse_top10resp_vs_top10nonresp_baseMean50.csv"))
DEgenes_20samples_FSKresponse <- read.csv(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DEgenes_FSK770response_top10resp_vs_top10nonresp_baseMean50.csv"))

## VOLCANO PLOTS WITH GENES WITH BASEMEAN > 500 & logFC=2.5:
DEtable_for_VlcPlot_Fsk_logFC2.5 <- Do_DEtable_for_Volcano(DEgenes_20samples_FSKresponse,log2FCthreshold = 2.5)
DEtable_for_VlcPlot_CFTRInh_logFC2.5 <- Do_DEtable_for_Volcano(DEgenes_20samples_CFTRInhresponse,log2FCthreshold = 2.5)

DEtable_for_VlcPlot_Fsk_logFC2.5 <- add_DEGinPathways_flag(DEtable_for_VlcPlot_Fsk_logFC2.5,
                                                         treatment = "Fsk+770",
                                                         reduced_fgsea_genes = reduced_genesets_bulkRNAseq_Fsk770)
DEtable_for_VlcPlot_CFTRInh_logFC2.5 <- add_DEGinPathways_flag(DEtable_for_VlcPlot_CFTRInh_logFC2.5,
                                                             treatment = "CFTRInh",
                                                             reduced_fgsea_genes = reduced_genesets_bulkRNAseq_Inh)
### show only top30 DEGs on Vlc PLots
Top30DEGs_Fsk <- read.csv(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/Top30sign_highlyexpressed_DEGs_Fsk770_top10resp_vs_top10nonresp.csv"))
Top30DEGs_CFTRInh <- read.csv(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/Top30sign_highlyexpressed_DEGs_CFTRInh_top10resp_vs_top10nonresp.csv"))

MakeVolcanoPlot_showTop30Genes <- function(DE_table_CF_vs_nonCF_for_volcplot, show_genes_below_pval,
                            label_genes_above_baseMean = 50,gene_names_to_label = NULL,
                            label_genes_above_logFC, color_genes_above_logFC = label_genes_above_logFC) {
  VlcValues <- c("NS" = "black",
                 "SL" ="#238725",
                 "SR" = "#238725")
  # pos <- position_jitter(width = 0.3, seed = 2)

  ggplot(DE_table_CF_vs_nonCF_for_volcplot, aes(x=log2FoldChange, y=-log10(padj)), label = gene) +
    geom_point(# position = pos,
      aes(color=factor(Significance)), alpha=0.9, size=1.2) +
    theme_bw() +
    geom_vline(xintercept= label_genes_above_logFC, linetype="dashed", color = "red", size = 0.4) +
    geom_vline(xintercept= -label_genes_above_logFC, linetype="dashed", color = "red", size = 0.4) +
    #xlim(-2.5,2.5) +
    theme(legend.background=element_rect(),
          panel.grid.major=element_blank(),   #Remove gridlines
          panel.grid.minor=element_blank(),   #Remove gridlines
          axis.text.x=element_text(angle=0, size=24, vjust=1),
          axis.text.y=element_text(angle=0, size=24, vjust=1),
          axis.title=element_text(size=12),
          axis.title.x = element_text(size = 28),
          axis.title.y = element_text(size = 28),

          #Legend
          legend.position="none",
          legend.key=element_blank(),     #removes the border
          title=element_text(size=6),     #Title text size
          legend.title=element_blank(),       #Remove the title
          legend.text = element_blank()) +     #Remove the text of the legend
    scale_color_manual(values = VlcValues) +
    #Change the size of the icons/symbols in the legend
    guides(colour = guide_legend(override.aes=list(size=2.5))) +
    #Set x- and y-axes labels
    xlab(bquote(~Log[2]~"(Fold Change)")) +
    ylab(bquote(~-Log[10]~"(P.adjusted)")) +
    #Tidy the text labels for a subset of genes
    # ggrepel::geom_text_repel(data=DE_table_CF_vs_nonCF_for_volcplot[which((abs(DE_table_CF_vs_nonCF_for_volcplot$log2FoldChange) > label_genes_above_logFC) &
    #                                                                         (DE_table_CF_vs_nonCF_for_volcplot$padj < show_genes_below_pval) &
    #                                                                         DE_table_CF_vs_nonCF_for_volcplot$baseMean >label_genes_above_baseMean),],
    #                          aes(label= DE_table_CF_vs_nonCF_for_volcplot$gene[which(abs(DE_table_CF_vs_nonCF_for_volcplot$log2FoldChange) > label_genes_above_logFC &
    #                                                                                    (DE_table_CF_vs_nonCF_for_volcplot$padj < show_genes_below_pval) &
    #                                                                                    DE_table_CF_vs_nonCF_for_volcplot$baseMean >label_genes_above_baseMean)],
    ggrepel::geom_text_repel(data = DE_table_CF_vs_nonCF_for_volcplot[which(abs(DE_table_CF_vs_nonCF_for_volcplot$log2FoldChange) > label_genes_above_logFC &
                                                                              #(DE_table_CF_vs_nonCF_for_volcplot$present_in_pathways == "yes") &
                                                                              # (DE_table_CF_vs_nonCF_for_volcplot$padj < show_genes_below_pval) &
                                                                              DE_table_CF_vs_nonCF_for_volcplot$gene %in% gene_names_to_label),],
                             aes(label=DE_table_CF_vs_nonCF_for_volcplot$gene[which(abs(DE_table_CF_vs_nonCF_for_volcplot$log2FoldChange) > label_genes_above_logFC &
                                                                                      #(DE_table_CF_vs_nonCF_for_volcplot$present_in_pathways == "yes") &
                                                                                      # (DE_table_CF_vs_nonCF_for_volcplot$padj < show_genes_below_pval) &
                                                                                      DE_table_CF_vs_nonCF_for_volcplot$gene %in% gene_names_to_label)],
                                 vjust=1.8),
                             max.overlaps = 17,
                             segment.color="#b3b5b3",
                             seed=7,
                             force=15,
                             xlim = c(c(NA, -color_genes_above_logFC), c(color_genes_above_logFC, NA)),
                             position = ggpp::position_nudge_center(x = 0.2,
                                                                    y = 0.3 ,
                                                                    direction = "radial"
                             ),
                             color = as.factor(DE_table_CF_vs_nonCF_for_volcplot$color_DEG[which(abs(DE_table_CF_vs_nonCF_for_volcplot$log2FoldChange) > color_genes_above_logFC &
                                                                                                   # (DE_table_CF_vs_nonCF_for_volcplot$present_in_pathways == "yes") &
                                                                                                   #(DE_table_CF_vs_nonCF_for_volcplot$padj < show_genes_below_pval) &
                                                                                                   DE_table_CF_vs_nonCF_for_volcplot$gene %in% gene_names_to_label)]),
                             size = 9.5)
}


Volcanoplot_20samples_CFTRInh_top30DEGs <-  MakeVolcanoPlot_showTop30Genes(DEtable_for_VlcPlot_CFTRInh_logFC2.5,
                                                  label_genes_above_baseMean = 500,
                                                  gene_names_to_label = Top30DEGs_CFTRInh$gene,
                                                  show_genes_below_pval = 1e-05,
                                                  label_genes_above_logFC = 2.5)
pdf(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/VolcanoPlot_DEGs_CFTRInh_10resp_vs_10nonresp_logFC2.5_top30DEGs_dotSize9.5_coloredByfgseaSubsetFeb2024.pdf"),
    height = 13, width = 15)
plot(Volcanoplot_20samples_CFTRInh_top30DEGs)
dev.off()

Volcanoplot_20samples_Fsk_top30DEGs <-  MakeVolcanoPlot_showTop30Genes(DEtable_for_VlcPlot_Fsk_logFC2.5,
                                              label_genes_above_baseMean = 500,
                                              gene_names_to_label = Top30DEGs_Fsk$gene,
                                              show_genes_below_pval = 1.02e-05,
                                              label_genes_above_logFC = 2.5)
pdf(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/VolcanoPlot_DEGs_Fsk770_10resp_vs_10nonresp_logFC2.5_top30DEGs_dotSize9.5_coloredByfgseaSubsetFeb2024.pdf"),
    height = 13, width = 15)
plot(Volcanoplot_20samples_Fsk_top30DEGs)
dev.off()


### ===============================================================================================
####################################################################################################
################### APR 2024: EARLY DAY14 CULTURES (top10 responders vs non-responders)    #########
####################################################################################################
### ===============================================================================================
DEgenes_20samples_FSKresponse_early <- read.csv(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DEgenes_FSK770response_earlyCultures_top10resp_vs_top10nonresp_baseMean50.csv"))
Top30DEGs_Fsk_early <- read.csv(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/Top30sign_highlyexpressed_DEGs_Fsk770_earlyCultures_top10resp_vs_top10nonresp.csv"))
DEtable_for_VlcPlot_Fsk_early_logFC1 <- Do_DEtable_for_Volcano(DEgenes_20samples_FSKresponse_early,log2FCthreshold = 1)

DEtable_for_VlcPlot_Fsk_early_logFC1$color_DEG <- "blue"

Volcanoplot_20samples_Fsk_early_top30DEGs <-  MakeVolcanoPlot_showTop30Genes(DEtable_for_VlcPlot_Fsk_early_logFC1,
                                                                        label_genes_above_baseMean = 500,
                                                                        gene_names_to_label = Top30DEGs_Fsk_early$gene,
                                                                       show_genes_below_pval = 1e-02,
                                                                       label_genes_above_logFC = 1)
pdf(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/VolcanoPlot_DEGs_Fsk770_earlyCultures_10resp_vs_10nonresp_logFC1_padjl1e-02_top30DEGs_dotSize9.5_Apr2024.pdf"),
    height = 13, width = 15)
plot(Volcanoplot_20samples_Fsk_early_top30DEGs)
dev.off()


