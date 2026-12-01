####################################################################################################
# 07 | Bulk RNA-seq, CF-F508del cultures: DESeq2 of the 10 strongest vs 10 poorest ETI responders (day 28 and
#      day 14; Fsk+VX-770 and CFTRinh-172 read-outs), the 30-gene 'risk module' (top DEGs), and Reactome fgsea
#      (fgseaMultilevel + collapsePathways).
# 
# Runs on         : HPC cluster (Niagara) and local computer
# Produces        : The responder DEG tables, the 30-gene risk module and the Reactome enrichment used by 08-12;
#                   Methods 'Differential gene expression analysis for responders vs non-responders' and
#                   'Pathway Enrichment Analysis'.
# Inputs          : Countdata_106NasalSamples_CFd508_Gmut_wt_Aug21.txt (06), Ussing_responders_data_allSamples.xlsx,
#                   ReactomePathways.gmt
# Outputs         : DeseqOut_top10responders_vs_top10nonresponders_<fsk770|CFTRInh>_Feb2023.rds (+ earlyCultures_*_Apr2024.rds)
#                   DEgenes_<FSK770|CFTRInh>response_[earlyCultures_]top10resp_vs_top10nonresp_baseMean50.csv
#                   Top30sign_highlyexpressed_DEGs_<Fsk770|CFTRInh>_top10resp_vs_top10nonresp.csv  (30-gene risk module)
#                   fgseaResMultilevel[CollapsedMain]_REACTOME_sign_bulkRNAseq_*_10topresp_vs_10nonresp.tsv
#                   DeseqOut_responders_vs_nonresponders_thresh5_<fsk770|CFTRInh>_Feb2023.rds (all CF-F508del samples in
#                   one DESeq2 object; used in 10 and 11 to get normalised counts for module scores)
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

MakeVolcanoPlot <- function(DE_table_CF_vs_nonCF_for_volcplot, show_genes_below_pval,
                            color_genes_above_logFC) {
  VlcValues <- c("NS" = "black",
                 "SL" ="#238725",
                 "SR" = "#238725")
  # pos <- position_jitter(width = 0.3, seed = 2)

  ggplot(DE_table_CF_vs_nonCF_for_volcplot, aes(x=log2FoldChange, y=-log10(padj)), label = gene) +
    geom_point(# position = pos,
      aes(color=factor(Significance)), alpha=1, size=2) +
    theme_bw() +
    geom_vline(xintercept= color_genes_above_logFC, linetype="dashed", color = "red", size = 0.3) +
    geom_vline(xintercept= -color_genes_above_logFC, linetype="dashed", color = "red", size = 0.3) +
    #xlim(-2.5,2.5) +
    theme(legend.background=element_rect(),
          panel.grid.major=element_blank(),   #Remove gridlines
          panel.grid.minor=element_blank(),   #Remove gridlines
          axis.text.x=element_text(angle=0, size=20, vjust=1),
          axis.text.y=element_text(angle=0, size=20, vjust=1),
          axis.title=element_text(size=12),
          axis.title.x = element_text(size = 22),
          axis.title.y = element_text(size = 22),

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
    ggrepel::geom_text_repel(data=DE_table_CF_vs_nonCF_for_volcplot[which((abs(DE_table_CF_vs_nonCF_for_volcplot$log2FoldChange) > color_genes_above_logFC) &
                                                                            (DE_table_CF_vs_nonCF_for_volcplot$padj < show_genes_below_pval)),],
                             aes(label= DE_table_CF_vs_nonCF_for_volcplot$gene[which(abs(DE_table_CF_vs_nonCF_for_volcplot$log2FoldChange) > color_genes_above_logFC &
                                                                                       (DE_table_CF_vs_nonCF_for_volcplot$padj < show_genes_below_pval))],
                                 vjust=1.5),
                             max.overlaps = 17,
                             segment.color="#b3b5b3",
                             seed=7,
                             force=20,
                             position = ggpp::position_nudge_center(x = 0.2,
                                                                    y = 0.3 ,
                                                                    direction = "split"
                             ),
                             color = as.factor(DE_table_CF_vs_nonCF_for_volcplot$color_DEG[which(abs(DE_table_CF_vs_nonCF_for_volcplot$log2FoldChange) > color_genes_above_logFC &
                                                                                                   (DE_table_CF_vs_nonCF_for_volcplot$padj < show_genes_below_pval))]),
                             size = 6)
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


countdata_106samples_nasal <- read.table(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/Countdata_106NasalSamples_CFd508_Gmut_wt_Aug21.txt"), sep = '\t', header = T)
# fix CF057C1!!
colnames(countdata_106samples_nasal) <- gsub("CF0571C", "CF057N1C",colnames(countdata_106samples_nasal))

Ussing_TreatResponse <- readxl::read_xlsx(file.path(PROJECT_DIR, "ScRNAseq_CF_data/Ussing_responders_data_allSamples.xlsx"),
                                          sheet = "F508_D28_combination")
Ussing_TreatResponse_early <- readxl::read_xlsx(file.path(PROJECT_DIR, "ScRNAseq_CF_data/Ussing_responders_data_allSamples.xlsx"),
                                          sheet = "F508_D14_combination")

resp_nonresp_names <- colnames(countdata_106samples_nasal)[unlist(lapply(unique(Ussing_TreatResponse$SampleName), function(x) {grep(x, colnames(countdata_106samples_nasal))}))]
resp_nonresp_names_d28 <- resp_nonresp_names[grep("_26_|_27_|_28_|_29_|_30_",resp_nonresp_names)]
resp_nonresp_names_d14 <- resp_nonresp_names[grep("_13_|_14_|_15_|_16_",resp_nonresp_names)]

countdata_resp_nonresp_d28 <- countdata_106samples_nasal[,which(colnames(countdata_106samples_nasal) %in% resp_nonresp_names_d28 )]
countdata_resp_nonresp_d14 <- countdata_106samples_nasal[,which(colnames(countdata_106samples_nasal) %in% resp_nonresp_names_d14 )]

##########################################################################################
### =============== =============== =============== =============== =============== ======
##########################################################################################
##########      DESEQ and fgseaMultilevel for top10 responders vs worst 10     ###########
##########################################################################################
### =============== =============== =============== =============== =============== ======
######################## DAY 28 ########################
#### FSK RESPONSE:
# select top10 (below -8.5) and worst 10 (above -5, keep in mind that CF032, CF010 and CF025 aren't sequenced):
top_fsk_resp <- Ussing_TreatResponse$SampleName[Ussing_TreatResponse$Treatment == "661+445+Fsk+770" &
                                                  Ussing_TreatResponse$Response < -8.5]
top_fsk_nonresp <- Ussing_TreatResponse$SampleName[Ussing_TreatResponse$Treatment == "661+445+Fsk+770" & Ussing_TreatResponse$Response > -5]
top_fsk_nonresp <- top_fsk_nonresp[!(top_fsk_nonresp %in% c("CF032N1C","CF025N3C", "CF010N2C"))]

metadata_fsk <- as.data.frame(rbind(cbind(top_fsk_resp, rep("top_responders",10)),
                                    cbind(top_fsk_nonresp, rep("top_nonresponders",10))))
colnames(metadata_fsk) <- c("SampleName", "response")

countdata_top_resp_nonresp_fsk <- countdata_resp_nonresp_d28[, unlist(lapply(metadata_fsk$SampleName, function(x) {grep(x, colnames(countdata_resp_nonresp_d28))}))]
colnames(countdata_top_resp_nonresp_fsk) <- unlist(lapply(colnames(countdata_top_resp_nonresp_fsk), function(x) {
  strsplit(x, "_")[[1]][1]}))

# Reorder SampleNames to match Counts column order (in case it's already not in necessary order)
metadata_fsk  <- metadata_fsk[match(colnames(countdata_top_resp_nonresp_fsk), metadata_fsk$SampleName), ]

# remove non-expressed genes (rowSum = 0):
countdata_top_resp_nonresp_fsk_nonzerogenes <- countdata_top_resp_nonresp_fsk[which(rowSums(countdata_top_resp_nonresp_fsk) >0),]

### run Deseq2 (on NIAGARA)
deseq_data <- DESeqDataSetFromMatrix(countData =  countdata_top_resp_nonresp_fsk_nonzerogenes,
                                     colData = metadata_fsk,
                                     design = ~ response)
deseq_data$response <- factor(metadata_fsk$response, levels = c("top_nonresponders", "top_responders"))
design(deseq_data) <-  ~ response
deseq_data <- estimateSizeFactors(deseq_data, type = "poscounts")
deseq_out <- DESeq(deseq_data, parallel = TRUE)

saveRDS(deseq_out, "DeseqOut_top10responders_vs_top10nonresponders_fsk770_Feb2023.rds")


########################################################################
########################       DAY 14           ########################
########################################################################
#### FSK RESPONSE:
# remove CF032, CF010 and CF025 that aren't sequenced:
Ussing_TreatResponse_early <- Ussing_TreatResponse_early[-which(Ussing_TreatResponse_early$SampleName %in% c("CF032N1C","CF025N3C", "CF010N2C")),]

top_fsk_resp <- Ussing_TreatResponse_early$SampleName[Ussing_TreatResponse_early$Treatment == "661+445+Fsk+770"][1:10]
top_fsk_nonresp <- Ussing_TreatResponse_early$SampleName[Ussing_TreatResponse_early$Treatment == "661+445+Fsk+770"][25:34]

metadata_fsk <- as.data.frame(rbind(cbind(top_fsk_resp, rep("top_responders",10)),
                                    cbind(top_fsk_nonresp, rep("top_nonresponders",10))))
colnames(metadata_fsk) <- c("SampleName", "response")

countdata_top_resp_nonresp_fsk_early <- countdata_resp_nonresp_d14[, unlist(lapply(metadata_fsk$SampleName, function(x) {grep(x, colnames(countdata_resp_nonresp_d14))}))]
colnames(countdata_top_resp_nonresp_fsk_early) <- unlist(lapply(colnames(countdata_top_resp_nonresp_fsk_early), function(x) {
  strsplit(x, "_")[[1]][1]}))

# Reorder SampleNames to match Counts column order (in case it's already not in necessary order)
metadata_fsk  <- metadata_fsk[match(colnames(countdata_top_resp_nonresp_fsk_early), metadata_fsk$SampleName), ]

# remove non-expressed genes (rowSum = 0):
countdata_top_resp_nonresp_fsk_early_nonzerogenes <- countdata_top_resp_nonresp_fsk_early[which(rowSums(countdata_top_resp_nonresp_fsk_early) >0),]

### run Deseq2 (on NIAGARA)
deseq_data <- DESeqDataSetFromMatrix(countData =  countdata_top_resp_nonresp_fsk_early_nonzerogenes,
                                     colData = metadata_fsk,
                                     design = ~ response)
deseq_data$response <- factor(metadata_fsk$response, levels = c("top_nonresponders", "top_responders"))
design(deseq_data) <-  ~ response
deseq_data <- estimateSizeFactors(deseq_data, type = "poscounts")
deseq_out <- DESeq(deseq_data, parallel = TRUE)

saveRDS(deseq_out, file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DeseqOut_top10responders_vs_top10nonresponders_earlyCultures_fsk770_Apr2024.rds"))


################################################
############ REPEAT FOR CFTRInh treatment:
######### DAY 28 ################
# select worst10 (below 4 ) and top10 (above 9 incl),CF025, CF032 and CF010 aren't in the countdata:
top_CFTRInh_resp <- Ussing_TreatResponse$SampleName[Ussing_TreatResponse$Treatment == "661+445+Inh" &
                                                      Ussing_TreatResponse$Response >= 9]
top_CFTRInh_nonresp <- Ussing_TreatResponse$SampleName[Ussing_TreatResponse$Treatment == "661+445+Inh" &
                                                         Ussing_TreatResponse$Response < 4]
top_CFTRInh_nonresp <- top_CFTRInh_nonresp[!(top_CFTRInh_nonresp %in% c("CF032N1C","CF025N3C", "CF010N2C"))]


metadata_CFTRInh <- as.data.frame(rbind(cbind(top_CFTRInh_resp, rep("top_responders",10)),
                                        cbind(top_CFTRInh_nonresp, rep("top_nonresponders",10))))
colnames(metadata_CFTRInh) <- c("SampleName", "response")

countdata_top_resp_nonresp_CFTRInh <- countdata_resp_nonresp_d28[, unlist(lapply(metadata_CFTRInh$SampleName, function(x) {grep(x, colnames(countdata_resp_nonresp_d28))}))]
colnames(countdata_top_resp_nonresp_CFTRInh) <- unlist(lapply(colnames(countdata_top_resp_nonresp_CFTRInh), function(x) {
  strsplit(x, "_")[[1]][1]}))

# Reorder SampleNames to match Counts column order (in case it's already not in necessary order)
metadata_CFTRInh  <- metadata_CFTRInh[match(colnames(countdata_top_resp_nonresp_CFTRInh), metadata_CFTRInh$SampleName), ]

# remove non-expressed genes (rowSum = 0):
countdata_top_resp_nonresp_CFTRInh_nonzerogenes <- countdata_top_resp_nonresp_CFTRInh[which(rowSums(countdata_top_resp_nonresp_CFTRInh) >0),]

### run Deseq2 (on NIAGARA)
deseq_data <- DESeqDataSetFromMatrix(countData =  countdata_top_resp_nonresp_CFTRInh_nonzerogenes,
                                     colData = metadata_CFTRInh,
                                     design = ~ response)
deseq_data$response <- factor(metadata_CFTRInh$response, levels = c("top_nonresponders", "top_responders"))
design(deseq_data) <-  ~ response
deseq_data <- estimateSizeFactors(deseq_data, type = "poscounts")
deseq_out <- DESeq(deseq_data, parallel = TRUE)

saveRDS(deseq_out, "DeseqOut_top10responders_vs_top10nonresponders_CFTRInh_Feb2023.rds")

########################################################
######################## DAY 14 ########################
#### CFTRINh RESPONSE:
# remove CF032, CF010 and CF025 that aren't sequenced:
Ussing_TreatResponse_early <- Ussing_TreatResponse_early[which(!(Ussing_TreatResponse_early$SampleName %in% c("CF032N1C","CF025N3C", "CF010N2C"))),]

top_CFTRInh_resp <- Ussing_TreatResponse_early$SampleName[Ussing_TreatResponse_early$Treatment == "661+445+Inh"][25:34]
top_CFTRInh_nonresp <- Ussing_TreatResponse_early$SampleName[Ussing_TreatResponse_early$Treatment == "661+445+Inh"][1:10]

metadata_CFTRInh <- as.data.frame(rbind(cbind(top_CFTRInh_resp, rep("top_responders",10)),
                                    cbind(top_CFTRInh_nonresp, rep("top_nonresponders",10))))
colnames(metadata_CFTRInh) <- c("SampleName", "response")

countdata_top_resp_nonresp_CFTRInh_early <- countdata_resp_nonresp_d14[, unlist(lapply(metadata_CFTRInh$SampleName, function(x) {grep(x, colnames(countdata_resp_nonresp_d14))}))]
colnames(countdata_top_resp_nonresp_CFTRInh_early) <- unlist(lapply(colnames(countdata_top_resp_nonresp_CFTRInh_early), function(x) {
  strsplit(x, "_")[[1]][1]}))

# Reorder SampleNames to match Counts column order (in case it's already not in necessary order)
metadata_CFTRInh  <- metadata_CFTRInh[match(colnames(countdata_top_resp_nonresp_CFTRInh_early), metadata_CFTRInh$SampleName), ]

# remove non-expressed genes (rowSum = 0):
countdata_top_resp_nonresp_CFTRInh_early_nonzerogenes <- countdata_top_resp_nonresp_CFTRInh_early[which(rowSums(countdata_top_resp_nonresp_CFTRInh_early) >0),]

### run Deseq2 (on NIAGARA)
deseq_data <- DESeqDataSetFromMatrix(countData =  countdata_top_resp_nonresp_CFTRInh_early_nonzerogenes,
                                     colData = metadata_CFTRInh,
                                     design = ~ response)
deseq_data$response <- factor(metadata_CFTRInh$response, levels = c("top_nonresponders", "top_responders"))
design(deseq_data) <-  ~ response
deseq_data <- estimateSizeFactors(deseq_data, type = "poscounts")
deseq_out <- DESeq(deseq_data, parallel = TRUE)

saveRDS(deseq_out, file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DeseqOut_top10responders_vs_top10nonresponders_earlyCultures_CFTRInh_Apr2024.rds"))

deseq_out_CFTRInh_early <- as.data.frame(results(deseq_out,name = "response_top_responders_vs_top_nonresponders"))


############################################################################################################################
###############################       ANALYSE DESEQ OUTPUTS AND DO VLC PLOTS                     ##########################
##### LATE CULTURES
### load output (from NIAGARA)
deseq_out_CFTRInh <- readRDS(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DeseqOut_top10responders_vs_top10nonresponders_CFTRInh_Feb2023.rds"))
### load output (from NIAGARA)
deseq_out_fsk <- readRDS(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DeseqOut_top10responders_vs_top10nonresponders_fsk770_Feb2023.rds"))
resultsNames(deseq_out_fsk)
# [1] "Intercept"
# [2] "response_top_responders_vs_top_nonresponders"

deseq_out_20samples_FSKresponse  <-  as.data.frame(results(deseq_out_fsk, name="response_top_responders_vs_top_nonresponders"))
deseq_out_20samples_CFTRInhresponse  <-  as.data.frame(results(deseq_out_CFTRInh, name="response_top_responders_vs_top_nonresponders"))

deseq_out_20samples_FSKresponse$gene <- rownames(deseq_out_20samples_FSKresponse)
deseq_out_20samples_CFTRInhresponse$gene <- rownames(deseq_out_20samples_CFTRInhresponse)

# first order DEGs by baseMean and see whether any of them have really low expression, throw them out to reduce noise
DEgenes_20samples_FSKresponse <- deseq_out_20samples_FSKresponse[order(deseq_out_20samples_FSKresponse$baseMean, decreasing = T),]
DEgenes_20samples_CFTRInhresponse <- deseq_out_20samples_CFTRInhresponse[order(deseq_out_20samples_CFTRInhresponse$baseMean, decreasing = T),]

# let's keep ~15k only (basemean > 50)
DEgenes_20samples_FSKresponse <- DEgenes_20samples_FSKresponse[which(DEgenes_20samples_FSKresponse$baseMean > 50),]
DEgenes_20samples_CFTRInhresponse <- DEgenes_20samples_CFTRInhresponse[which(DEgenes_20samples_CFTRInhresponse$baseMean > 50),]

write.csv(DEgenes_20samples_FSKresponse, file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DEgenes_FSK770response_top10resp_vs_top10nonresp_baseMean50.csv"), quote=F, row.names=F)
write.csv(DEgenes_20samples_CFTRInhresponse, file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DEgenes_CFTRInhresponse_top10resp_vs_top10nonresp_baseMean50.csv"), quote=F, row.names=F)

DEgenes_20samples_FSKresponse <- read.csv(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DEgenes_FSK770response_top10resp_vs_top10nonresp_baseMean50.csv"))
DEgenes_20samples_CFTRInhresponse <- read.csv(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DEgenes_CFTRInhresponse_top10resp_vs_top10nonresp_baseMean50.csv"))


######### EARLY CULTURES
### load output
deseq_out_CFTRInh_early <- readRDS(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DeseqOut_top10responders_vs_top10nonresponders_earlyCultures_CFTRInh_Apr2024.rds"))
### load output
deseq_out_fsk_early  <- readRDS(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DeseqOut_top10responders_vs_top10nonresponders_earlyCultures_fsk770_Apr2024.rds"))
resultsNames(deseq_out_fsk_early)
# [1] "Intercept"
# [2] "response_top_responders_vs_top_nonresponders"

deseq_out_20samples_FSKresponse_early  <-  as.data.frame(results(deseq_out_fsk_early, name="response_top_responders_vs_top_nonresponders"))
deseq_out_20samples_CFTRInhresponse_early  <-  as.data.frame(results(deseq_out_CFTRInh_early, name="response_top_responders_vs_top_nonresponders"))

deseq_out_20samples_FSKresponse_early$gene <- rownames(deseq_out_20samples_FSKresponse_early)
deseq_out_20samples_CFTRInhresponse_early$gene <- rownames(deseq_out_20samples_CFTRInhresponse_early)

# first order DEGs by baseMean and see whether any of them have really low expression, throw them out to reduce noise
DEgenes_20samples_FSKresponse_early <- deseq_out_20samples_FSKresponse_early[order(deseq_out_20samples_FSKresponse_early$baseMean, decreasing = T),]
DEgenes_20samples_CFTRInhresponse_early <- deseq_out_20samples_CFTRInhresponse_early[order(deseq_out_20samples_CFTRInhresponse_early$baseMean, decreasing = T),]

# let's keep ~15k only (basemean > 50)
DEgenes_20samples_FSKresponse_early <- DEgenes_20samples_FSKresponse_early[which(DEgenes_20samples_FSKresponse_early$baseMean > 50),]
DEgenes_20samples_CFTRInhresponse_early <- DEgenes_20samples_CFTRInhresponse_early[which(DEgenes_20samples_CFTRInhresponse_early$baseMean > 50),]

write.csv(DEgenes_20samples_FSKresponse_early, file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DEgenes_FSK770response_earlyCultures_top10resp_vs_top10nonresp_baseMean50.csv"), quote=F, row.names=F)
write.csv(DEgenes_20samples_CFTRInhresponse_early, file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DEgenes_CFTRInhresponse_earlyCultures_top10resp_vs_top10nonresp_baseMean50.csv"), quote=F, row.names=F)

DEgenes_20samples_FSKresponse_early <- read.csv(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DEgenes_FSK770response_earlyCultures_top10resp_vs_top10nonresp_baseMean50.csv"))
DEgenes_20samples_CFTRInhresponse_early <- read.csv(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/DEgenes_CFTRInhresponse_earlyCultures_top10resp_vs_top10nonresp_baseMean50.csv"))


## LATE CULTURES
### top ~30 up/downregulated DEG with high expression and high significance (for each treatment):
DEgenes_20samples_FSKresponse_top <- DEgenes_20samples_FSKresponse  %>% top_n(-200, padj) %>% top_n(100, abs(log2FoldChange)) %>% top_n(30,baseMean)
DEgenes_20samples_CFTRInhresponse_top <- DEgenes_20samples_CFTRInhresponse  %>% top_n(-200,padj) %>% top_n(100, abs(log2FoldChange))  %>% top_n(30,baseMean)
as.factor(intersect(DEgenes_20samples_FSKresponse_top$gene, DEgenes_20samples_CFTRInhresponse_top$gene))
write.csv(DEgenes_20samples_FSKresponse_top, file.path(PROJECT_DIR, "RNAseq_analysis_v2023/Top30sign_highlyexpressed_DEGs_Fsk770_top10resp_vs_top10nonresp.csv"),
          quote = F, row.names =F)
write.csv(DEgenes_20samples_CFTRInhresponse_top, file.path(PROJECT_DIR, "RNAseq_analysis_v2023/Top30sign_highlyexpressed_DEGs_CFTRInh_top10resp_vs_top10nonresp.csv"),
          quote = F, row.names =F)

# absolute counts
countdata_resp_nonresp_top30DEG_Fsk <- t(counts(deseq_out_CFTRInh)[DEgenes_20samples_FSKresponse_top$gene, ])
countdata_resp_nonresp_top30DEG_CFTRInh <- t(counts(deseq_out_CFTRInh)[DEgenes_20samples_CFTRInhresponse_top$gene, ])
write.csv(countdata_resp_nonresp_top30DEG_Fsk, file.path(PROJECT_DIR, "RNAseq_analysis_v2023/Counts_top30sign_highlyexpressed_DEGs_Fsk770_top10resp_vs_top10nonresp.csv"),
          quote = F, row.names =T)
write.csv(DEgenes_20samples_CFTRInhresponse_top, file.path(PROJECT_DIR, "RNAseq_analysis_v2023/Counts_top30sign_highlyexpressed_DEGs_CFTRInh_top10resp_vs_top10nonresp.csv"),
          quote = F, row.names =T)

# normalized counts
counts_norm_CFTRInh <- counts(deseq_out_CFTRInh,normalized=TRUE)
counts_norm_Fsk <- counts(deseq_out_fsk,normalized=TRUE)
countdata_norm_resp_nonresp_top30DEG_CFTRInh <- t(counts_norm_CFTRInh[DEgenes_20samples_CFTRInhresponse_top$gene,])
countdata_norm_resp_nonresp_top30DEG_Fsk <- t(counts_norm_Fsk[DEgenes_20samples_FSKresponse_top$gene,])
write.csv(countdata_norm_resp_nonresp_top30DEG_Fsk, file.path(PROJECT_DIR, "RNAseq_analysis_v2023/CountsNormalized_top30sign_highlyexpressed_DEGs_Fsk770_top10resp_vs_top10nonresp.csv"),
          quote = F, row.names =T)
write.csv(countdata_norm_resp_nonresp_top30DEG_CFTRInh, file.path(PROJECT_DIR, "RNAseq_analysis_v2023/CountsNormalized_top30sign_highlyexpressed_DEGs_CFTRInh_top10resp_vs_top10nonresp.csv"),
          quote = F, row.names =T)


## EARLY CULTURES
### top ~30 up/downregulated DEG with high expression and high significance (for each treatment):
# there are only 125 sign genes, so filtering by top125 instead of top200 for padj
DEgenes_20samples_FSKresponse_early_top <- DEgenes_20samples_FSKresponse_early  %>% top_n(-125, padj) %>% top_n(100, abs(log2FoldChange)) %>% top_n(30,baseMean)
# no sign genes among DEgenes_20samples_CFTRInhresponse_early at all
# DEgenes_20samples_CFTRInhresponse_early_top <- DEgenes_20samples_CFTRInhresponse_early  %>% top_n(-200,padj) %>% top_n(100, abs(log2FoldChange))  %>% top_n(30,baseMean)
# as.factor(intersect(DEgenes_20samples_FSKresponse_early_top$gene, DEgenes_20samples_CFTRInhresponse_early_top$gene))
write.csv(DEgenes_20samples_FSKresponse_early_top, file.path(PROJECT_DIR, "RNAseq_analysis_v2023/Top30sign_highlyexpressed_DEGs_Fsk770_earlyCultures_top10resp_vs_top10nonresp.csv"),
          quote = F, row.names =F)
#write.csv(DEgenes_20samples_CFTRInhresponse_top, file.path(PROJECT_DIR, "RNAseq_analysis_v2023/Top30sign_highlyexpressed_DEGs_CFTRInh_top10resp_vs_top10nonresp.csv"),
#           quote = F, row.names =F)
# add number of significant up- and downregulated genes within a pathway/geneset tested:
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


###############    LATE CULTURES        ###############
### run fgsea for sign DE genes only (with padj < 0.05) or for all genes and with baseMean > 50
# using either logFC, sign(logFC)*log(pvalue) or Wald stat to rank the genes
# for Fsk:
fgseaRes_multilevel_resp_vs_nonresp_Fsk <- run_fgsea_MultilevelCollapsed(DEgenes_20samples_FSKresponse,
                                                                         only_sign_DEgenes = FALSE,
                                                                         ranked_by = "stat")

fgseaRes_multilevelcollapsed_resp_vs_nonresp_Fsk <- as.data.frame(fgseaRes_multilevel_resp_vs_nonresp_Fsk[[2]])
fgseaRes_multilevelcollapsed_resp_vs_nonresp_Fsk <- addNumbersOfSignDEGs(fgseaRes_multilevelcollapsed_resp_vs_nonresp_Fsk,
                                                                         DEGs_deseq = DEgenes_20samples_FSKresponse)

write.table(fgseaRes_multilevel_resp_vs_nonresp_Fsk[[1]], sep = '\t', quote = F, row.names = F,
            paste0(file.path(PROJECT_DIR, "RNAseq_analysis_v2023/fgseaResMultilevel_REACTOME_sign_bulkRNAseq_Fsk_10topresp_vs_10nonresp_rankedByStat_allDEgenes.tsv")))

write.table(fgseaRes_multilevelcollapsed_resp_vs_nonresp_Fsk , sep = '\t', quote = F, row.names = F,
            file.path(PROJECT_DIR, "RNAseq_analysis_v2023/fgseaResMultilevelCollapsedMain_REACTOME_sign_bulkRNAseq_Fsk_10topresp_vs_10nonresp_rankedByStat_allDEgenes.tsv"))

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


######## this analysis didn't yield a lot of significant genes:
### =============== =============== =============== =============== =============== ======
##########################################################################################
##########      DESEQ and fgseaMultilevel for threshold 5 responders vs nonresp     ######
##########################################################################################
### =============== =============== =============== =============== =============== ======
##### FSK RESPONSE:
# split by -5 into responders vs nonresp, keep in mind that CF032, CF010 and CF025 aren't sequenced):
top_fsk_resp <- Ussing_TreatResponse$SampleName[Ussing_TreatResponse$Treatment == "661+445+Fsk+770" &
                                                  Ussing_TreatResponse$Response < -5]
top_fsk_nonresp <- Ussing_TreatResponse$SampleName[Ussing_TreatResponse$Treatment == "661+445+Fsk+770" &
                                                     Ussing_TreatResponse$Response >= -5]
top_fsk_nonresp <- top_fsk_nonresp[!(top_fsk_nonresp %in% c("CF032N1C","CF025N3C", "CF010N2C"))]

metadata_fsk <- as.data.frame(rbind(cbind(top_fsk_resp, rep("top_responders",length(top_fsk_resp))),
                                    cbind(top_fsk_nonresp, rep("top_nonresponders",length(top_fsk_nonresp)))))
colnames(metadata_fsk) <- c("SampleName", "response")

countdata_top_resp_nonresp_fsk <- countdata_resp_nonresp_d28[, unlist(lapply(metadata_fsk$SampleName, function(x) {grep(x, colnames(countdata_resp_nonresp_d28))}))]
colnames(countdata_top_resp_nonresp_fsk) <- unlist(lapply(colnames(countdata_top_resp_nonresp_fsk), function(x) {
  strsplit(x, "_")[[1]][1]}))

# Reorder SampleNames to match Counts column order (in case it's already not in necessary order)
metadata_fsk  <- metadata_fsk[match(colnames(countdata_top_resp_nonresp_fsk), metadata_fsk$SampleName), ]

# remove non-expressed genes (rowSum = 0):
countdata_top_resp_nonresp_fsk_nonzerogenes <- countdata_top_resp_nonresp_fsk[which(rowSums(countdata_top_resp_nonresp_fsk) >0),]

### run Deseq2 (on NIAGARA)
deseq_data <- DESeqDataSetFromMatrix(countData =  countdata_top_resp_nonresp_fsk_nonzerogenes,
                                     colData = metadata_fsk,
                                     design = ~ response)
deseq_data$response <- factor(metadata_fsk$response, levels = c("top_nonresponders", "top_responders"))
design(deseq_data) <-  ~ response
deseq_data <- estimateSizeFactors(deseq_data, type = "poscounts")
deseq_out <- DESeq(deseq_data, parallel = TRUE)

saveRDS(deseq_out, "DeseqOut_responders_vs_nonresponders_thresh5_fsk770_Feb2023.rds")


### REPEAT FOR CFTRInh treatment:
# select worst10 (below 4 ) and top10 (above 9 incl),CF025, CF032 and CF010 aren't in the countdata:
top_CFTRInh_resp <- Ussing_TreatResponse$SampleName[Ussing_TreatResponse$Treatment == "661+445+Inh" &
                                                      Ussing_TreatResponse$Response >= 5]
top_CFTRInh_nonresp <- Ussing_TreatResponse$SampleName[Ussing_TreatResponse$Treatment == "661+445+Inh" &
                                                         Ussing_TreatResponse$Response < 5]
top_CFTRInh_nonresp <- top_CFTRInh_nonresp[!(top_CFTRInh_nonresp %in% c("CF032N1C","CF025N3C", "CF010N2C"))]


metadata_CFTRInh <- as.data.frame(rbind(cbind(top_CFTRInh_resp, rep("top_responders",length(top_CFTRInh_resp))),
                                        cbind(top_CFTRInh_nonresp, rep("top_nonresponders",length(top_CFTRInh_nonresp)))))
colnames(metadata_CFTRInh) <- c("SampleName", "response")

countdata_top_resp_nonresp_CFTRInh <- countdata_resp_nonresp_d28[, unlist(lapply(metadata_CFTRInh$SampleName, function(x) {grep(x, colnames(countdata_resp_nonresp_d28))}))]
colnames(countdata_top_resp_nonresp_CFTRInh) <- unlist(lapply(colnames(countdata_top_resp_nonresp_CFTRInh), function(x) {
  strsplit(x, "_")[[1]][1]}))

# Reorder SampleNames to match Counts column order (in case it's already not in necessary order)
metadata_CFTRInh  <- metadata_CFTRInh[match(colnames(countdata_top_resp_nonresp_CFTRInh), metadata_CFTRInh$SampleName), ]

# remove non-expressed genes (rowSum = 0):
countdata_top_resp_nonresp_CFTRInh_nonzerogenes <- countdata_top_resp_nonresp_CFTRInh[which(rowSums(countdata_top_resp_nonresp_CFTRInh) >0),]

### run Deseq2 (on NIAGARA)
deseq_data <- DESeqDataSetFromMatrix(countData =  countdata_top_resp_nonresp_CFTRInh_nonzerogenes,
                                     colData = metadata_CFTRInh,
                                     design = ~ response)
deseq_data$response <- factor(metadata_CFTRInh$response, levels = c("top_nonresponders", "top_responders"))
design(deseq_data) <-  ~ response
deseq_data <- estimateSizeFactors(deseq_data, type = "poscounts")
deseq_out <- DESeq(deseq_data, parallel = TRUE)

saveRDS(deseq_out, "DeseqOut_responders_vs_nonresponders_thresh5_CFTRInh_Feb2023.rds")


