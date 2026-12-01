####################################################################################################
# 06 | Bulk RNA-seq of nasal cultures (day 14 'early' and day 28 'late'): merge featureCounts tables into one count
#      matrix (106 samples), sample metadata, CIBERSORTx-predicted cell-type fractions ordered by functional
#      response, and Dirichlet regression of predicted fractions (top-10 responders vs top-10 non-responders vs non-CF).
# 
# Runs on         : local computer
# Upstream        : FastQC -> Trim Galore -> STAR (hg38) -> samtools -> featureCounts (cluster; scripts not in this
#                   folder, see README). final_counts*.txt are the featureCounts outputs.
# Produces        : Stacked bar strips of CIBERSORTx-predicted cell-type fractions per CF-F508del culture, day 14 and
#                   day 28, donors ordered by functional response (PredictedCellTypeFractions_CFd508_34samples_
#                   orderedBy<Fsk770|CFTRInh>Response.pdf); bar plots of mean predicted fractions with Dirichlet
#                   regression p-values, stronger vs poorer responders (and vs non-CF).
# Inputs          : featureCounts tables (RNAseq_Nasal_workflow, RNAseq_70NasalSamples_May2021_workflow,
#                   RNAseq_18NasalSamples_inclGmut_Aug2021_workflow), Ussing_responders_data_allSamples.xlsx,
#                   CIBERSORTx_Job42_Adjusted_predictedFractions_106bulkSamples_ref26scNasal_14Celltypes_*.txt (CIBERSORTx
#                   web output; signature matrix from 01, mixture = the 106-sample count matrix written here)
# Outputs         : Countdata_106NasalSamples_CFd508_Gmut_wt_Aug21.txt (-> 07, 08, 10), Metadata_88NasalSamples_2021.txt (-> 09)
#                   PredictedCellTypeFractions_106bulkSamples_..._rankedByTreatment.txt, Dirichlet p-value tables
####################################################################################################

## ---- PATHS ----------------------------------------------------------------------
# Set these two folders before running. Each must contain the project sub-folders used below
# (ScRNAseq_CF_data/, RNAseq_analysis/, RNAseq_analysis_v2023/, ...). Relative paths further down
# depend on the setwd() calls, as in the original analysis.
PROJECT_DIR <- "."   # project folder on the local computer
CLUSTER_DIR <- "."   # project folder on the compute cluster (steps marked 'Niagara' / 'ON NIAGARA')
## ---- END PATHS ------------------------------------------------------------------

library(DirichletReg)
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
library(ggfortify)
library(FactoMineR)
library(vegan)

Do_DEtable_for_Volcano <- function(DEgenes, log2FCthreshold=0.5) {
  DE_table_CF_vs_nonCF_for_volcplot  <- DEgenes
  DE_table_CF_vs_nonCF_for_volcplot$padj[DE_table_CF_vs_nonCF_for_volcplot$padj == 0] <- 10e-300
  DE_table_CF_vs_nonCF_for_volcplot$Significance <- "NS"
  DE_table_CF_vs_nonCF_for_volcplot$Significance[(DE_table_CF_vs_nonCF_for_volcplot$log2FoldChange > log2FCthreshold) &
                                                   (DE_table_CF_vs_nonCF_for_volcplot$padj < 0.05)] <- "SR"
  DE_table_CF_vs_nonCF_for_volcplot$Significance[(DE_table_CF_vs_nonCF_for_volcplot$log2FoldChange < -log2FCthreshold) &
                                                   (DE_table_CF_vs_nonCF_for_volcplot$padj < 0.05)] <- "SL"
  return(DE_table_CF_vs_nonCF_for_volcplot)
}

MakeVolcanoPlot <- function(DE_table_CF_vs_nonCF_for_volcplot, show_genes_below_pval, show_genes_above_log2FC) {
  ggplot(DE_table_CF_vs_nonCF_for_volcplot, aes(x=log2FoldChange, y=-log10(padj))) +
    geom_point(aes(color=factor(Significance)), alpha=1, size=1.5) +
    theme_bw() +
    #xlim(-2.5,2.5) +
    theme(legend.background=element_rect(),
          panel.grid.major=element_blank(),   #Remove gridlines
          panel.grid.minor=element_blank(),   #Remove gridlines
          axis.text.x=element_text(angle=0, size=12, vjust=1),
          axis.text.y=element_text(angle=0, size=12, vjust=1),
          axis.title=element_text(size=12),

          #Legend
          legend.position="top",          #Moves the legend to the top of the plot
          legend.key=element_blank(),     #removes the border
          title=element_text(size=6),     #Title text size
          legend.title=element_blank(),       #Remove the title
          legend.text = element_blank()) +     #Remove the text of the legend
    scale_color_manual(values = c( "black", "blue", "#eb6f09")) +
    #Change the size of the icons/symbols in the legend
    guides(colour = guide_legend(override.aes=list(size=2.5))) +
    #Set x- and y-axes labels
    xlab(bquote(~Log[2]~"(Fold Change)")) +
    ylab(bquote(~-Log[10]~"(P.adjusted)")) +
    #Tidy the text labels for a subset of genes
    geom_text(data=subset(DE_table_CF_vs_nonCF_for_volcplot, (abs(DE_table_CF_vs_nonCF_for_volcplot$log2FoldChange) > show_genes_above_log2FC) &
                            (DE_table_CF_vs_nonCF_for_volcplot$padj < show_genes_below_pval)),
              aes(label=rownames(subset(DE_table_CF_vs_nonCF_for_volcplot, (abs(DE_table_CF_vs_nonCF_for_volcplot$log2FoldChange) > show_genes_above_log2FC) &
                                          (DE_table_CF_vs_nonCF_for_volcplot$padj < show_genes_below_pval))),
                  vjust=1.5),
              size = 3)
}


# RLOG OR VST ?
# For genes with high counts, both the VST and the rlog will give similar result to the ordinary log2
# transformation of normalized counts. For genes with lower counts, however, the values are shrunken
# towards a middle value. The VST or rlog-transformed data then become approximately homoskedastic
# (more flat trend in the meanSdPlot), and can be used directly for computing distances between samples,
# making PCA plots, or as input to downstream methods which perform best with homoskedastic data.

# Which transformation to choose? The VST is much faster to compute and is less sensitive to high count
# outliers than the rlog. The rlog tends to work well on small datasets (n < 30), potentially outperforming
# the VST when there is a wide range of sequencing depth across samples (an order of magnitude difference)
# We therefore recommend the VST for medium-to-large datasets (n > 30). You can perform both transformations
# and compare the meanSdPlot or PCA plots generated, as described below.


# Import gene counts table
# - skip first row (general command info)
# - make row names the gene identifiers
countdata_nasal_june <- read.table(file.path(PROJECT_DIR, "RNAseq_analysis/RNAseq_Nasal_workflow/countdata_RNAseq_JuneNasal_andPrimary_samples_forDeseq.txt"),
                                   header = TRUE,  row.names = 1)
# remove primary nasal W1282X:
countdata_18nasal_june20_noW1282X <- countdata_nasal_june[, c(-19:-21)]

# countdata_25nasal2020 <- read.table(file.path(PROJECT_DIR, "RNAseq_analysis/RNAseq_Nasal_workflow/final_counts_25NasalSamples_Dec2020.txt"),
#                               header = TRUE, skip = 1, row.names = 1)
countdata_70nasal_2020_2021 <- read.table(file.path(PROJECT_DIR, "RNAseq_analysis/RNAseq_70NasalSamples_May2021_workflow/5_final_counts/final_counts.txt"),
                                   header = TRUE, skip = 1, row.names = 1)

# Remove length/char columns
# countdata_25nasal2020 <- countdata_25nasal2020[ ,c(-1:-5)]
countdata_70nasal_2020_2021 <- countdata_70nasal_2020_2021[ ,c(-1:-5)]

countdata_18nasal_aug21_withGmutation <- read.table(file.path(PROJECT_DIR, "RNAseq_analysis/RNAseq_18NasalSamples_inclGmut_Aug2021_workflow/final_counts/final_counts.txt"),
                                                    header = TRUE,  row.names = 1)
# Remove length/char columns
countdata_18nasal_aug21_withGmutation <- countdata_18nasal_aug21_withGmutation[, c(-1:-5)]

# fix few of them for easier future day number retrieval (w strsplit)
colnames(countdata_70nasal_2020_2021)[which(colnames(countdata_70nasal_2020_2021) %in% c("..CF001N1C_DAY28_Culture_21_3605_A_02_00_S21_merged_Aligned.sortedByCoord.out.bam",
                                                                             "..AWCTH_24_14_DAY_Culture_21_3573_A_02_00_S18_merged_Aligned.sortedByCoord.out.bam",
                                                                             "..AWCTH_23_DAY28_Culture_21_3572_A_02_00_S17_merged_Aligned.sortedByCoord.out.bam"))] <-
  c("CF001N1C_DAY_28_Culture_21_3605_A_02_00_S21_merged",
    "AWCTH_24_DAY_14_Culture_21_3573_A_02_00_S18_merged",
    "AWCTH_23_DAY_28_Culture_21_3572_A_02_00_S17_merged")


countdata_88samples_nasal <- cbind(countdata_18nasal_june20_noW1282X,  countdata_70nasal_2020_2021)
countdata_106samples_nasal <- cbind(countdata_88samples_nasal , countdata_18nasal_aug21_withGmutation)

# Remove _Aligned.sortedByCoord.out.bam.bam & '..' from column identifiers
colnames(countdata_106samples_nasal) <- gsub("_Aligned.sortedByCoord.out.bam", "", colnames(countdata_106samples_nasal), fixed = T)
colnames(countdata_106samples_nasal) <- gsub("..", "", colnames(countdata_106samples_nasal), fixed = T)


# save countdata_88sanples:
# write.table(countdata_88samples_nasal, file.path(PROJECT_DIR, "RNAseq_analysis/Countdata_88NasalSamples_Jun21.txt"), sep = '\t',
#             quote = F)
write.table(countdata_106samples_nasal, file.path(PROJECT_DIR, "RNAseq_analysis/Countdata_106NasalSamples_CFd508_Gmut_wt_Aug21.txt"), sep = '\t',
            quote = F)

# Make sure ID's are correct
head(countdata_106samples_nasal)

metadata <- data.frame(matrix(NA, nrow = length(colnames(countdata_88samples_nasal)), ncol =1))
metadata$SampleName <- colnames(countdata_88samples_nasal)
metadata[,1] <- NULL
metadata$ShortSampleName <- unlist(lapply(metadata$SampleName, function(x) strsplit(x, split = '_cultured')[[1]][1]))
metadata$day <- unlist(lapply(metadata$SampleName, function(x) strsplit(strsplit(x,split = 'day|DAY')[[1]][2], '_')[[1]][2]))
metadata$day[is.na(metadata$day)] <- "not cultured"
metadata$condition <- "CF_F508del"
metadata$condition[grep("AW|HN|not", metadata$ShortSampleName)] <- "nonCF"
metadata$condition[grep("CF026|CF059|CF067|CF069|CF094", metadata$ShortSampleName)] <- "CF_W1282X"
metadata$day <- as.numeric(as.character(metadata$day))
metadata$day_earlylate <- "early"
metadata$day_earlylate[metadata$day %in% c(26:30)] <- "late"
metadata$day_earlylate[metadata$day %in% "not cultured"] <- "not cultured"

# save metadata file
write.table(metadata, file.path(PROJECT_DIR, "RNAseq_analysis/Metadata_88NasalSamples_2021.txt"),
            sep = '\t', quote = F, row.names = F)

#################### CIBERSORTx results FEB 2023 USING 26 NASAL scRNAseq SAMPLES ###################
###########################   FOR 106 bulk Samples (incl G mutation) ###############################
### PLOTS UPD: USING USSING DATA FOR  FUNCTIONAL RESPONSE FOR ALL RNA-SEQ SAMPLES FROM JULY 2022 ####
####################################################################################################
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

RelAbPlot_early_all <- ggplot(EstimatedCellFractions_Cibersort_melt[which(EstimatedCellFractions_Cibersort_melt$day == "early"),],
                              aes(x = ShortSampleName, y = Fraction, fill = Celltype)) +
  geom_bar(position = "stack", stat = "identity") +
  labs(y = "Predicted relative abundance of cell type", x = "Sample Name"  ,
       title = paste0("Predicted cell type proportions in deconvoluted (CIBERSORTx) RNAseq samples (Day 14)")) +
  scale_fill_manual(values = Colors21celltypes_forCibersort) +
  theme_bw() +
  facet_grid(. ~ Status, scales = 'free', space = 'free_x') +
  theme(legend.text = element_text(size = 11)  ,
        legend.title = element_blank(),
        axis.text.x = element_text(size = 9, angle = 90, vjust = 1, hjust = 1))

RelAbPlot_early_late <- ggplot(EstimatedCellFractions_Cibersort_melt[which(EstimatedCellFractions_Cibersort_melt$day == "late"),],
                              aes(x = ShortSampleName, y = Fraction, fill = Celltype)) +
  geom_bar(position = "stack", stat = "identity") +
  labs(y = "Predicted relative abundance of cell type", x = "Sample Name"  ,
       title = paste0("Predicted cell type proportions in deconvoluted (CIBERSORTx) RNAseq samples (Day 28)")) +
  scale_fill_manual(values = Colors21celltypes_forCibersort) +
  theme_bw() +
  facet_grid(. ~ Status, scales = 'free', space = 'free_x') +
  theme(legend.text = element_text(size = 11)  ,
        legend.title = element_blank(),
        axis.text.x = element_text(size = 9, angle = 90, vjust = 1, hjust = 1))


colnames(TreatResponse_jun22)[1] <- "ShortSampleName"
EstimatedCellFractions_Cibersort_CFd508_rankedByTreatment <- merge(EstimatedCellFractions_Cibersort_melt[which(EstimatedCellFractions_Cibersort_melt$Status == "CF_d508"),],
                                                                   TreatResponse_jun22,
                                                            by = c("ShortSampleName", "day"))
write.table(EstimatedCellFractions_Cibersort_CFd508_rankedByTreatment,
            file.path(PROJECT_DIR, "RNAseq_analysis_v2023/CIBERSORTx/PredictedCellTypeFractions_106bulkSamples_ref26scNasal_14Celltypes_downsamples_0.35_batchcorrected_rankedByTreatment.txt"),
            sep='\t',quote=F,row.names = F)


RelabundancePlot_orderedByTreatment <- function(data, treatment, day) {
  p <- ggplot(data[which(data$Treatment == treatment & data$day == day),] ,
              aes(x = reorder(ShortSampleName, Rank),
                  y = Fraction, fill = Celltype)) +
    geom_bar(position = "stack", stat = "identity") +
    labs(y = "Predicted relative abundance of cell type", x = "Sample Name"  ,
         title = paste0("Predicted cell type proportions in deconvoluted (CIBERSORTx) RNAseq samples
sorted by response to ", treatment, ", day: ", day)) +
    scale_fill_manual(values = Colors21celltypes_forCibersort) +
    theme_bw() +
    theme(legend.text = element_text(size = 11)  ,
          legend.title = element_blank(),
          axis.title.x = element_blank(),
          title = element_text(size = 20),
          axis.text.x = element_text(size = 18, angle = 90, vjust = 1, hjust = 1))
  return(p)
}

forskolin_early <- RelabundancePlot_orderedByTreatment(EstimatedCellFractions_Cibersort_CFd508_rankedByTreatment,
                                                       "661+445+Fsk+770", "early")

forskolin_late <- RelabundancePlot_orderedByTreatment(EstimatedCellFractions_Cibersort_CFd508_rankedByTreatment,
                                                      "661+445+Fsk+770", "late")

CFTRInh_early <- RelabundancePlot_orderedByTreatment(EstimatedCellFractions_Cibersort_CFd508_rankedByTreatment,
                                                     "661+445+Inh", "early")

CFTRInh_late <- RelabundancePlot_orderedByTreatment(EstimatedCellFractions_Cibersort_CFd508_rankedByTreatment,
                                                    "661+445+Inh", "late")


pdf("RNAseq_analysis/CIBERSORTx/PredictedCellTypeFractions_CFd508_34samples_orderedByFsk770Response.pdf", width = 15, height = 15)
plot(cowplot::plot_grid(forskolin_early, forskolin_late,nrow = 2))
dev.off()

pdf("RNAseq_analysis/CIBERSORTx/PredictedCellTypeFractions_CFd508_34samples_orderedByCFTRInhResponse.pdf", width = 15, height = 15)
plot(cowplot::plot_grid(CFTRInh_early,CFTRInh_late,nrow = 2))
dev.off()


#########################################################################
#############  DIRICHLET REGRESSION #####################################
#########################################################################
EstimatedCellFractions_Cibersort_CFd508_rankedByTreatment <- read.table(
            file.path(PROJECT_DIR, "RNAseq_analysis_v2023/CIBERSORTx/PredictedCellTypeFractions_106bulkSamples_ref26scNasal_14Celltypes_downsamples_0.35_batchcorrected_rankedByTreatment.txt"),
            sep='\t', header=T)

EstimatedCellTypeFractions_melt_late <- EstimatedCellFractions_Cibersort_CFd508_rankedByTreatment[which(EstimatedCellFractions_Cibersort_CFd508_rankedByTreatment$day == "late"),]
EstimatedCellTypeFractions_melt_late <- EstimatedCellTypeFractions_melt_late[which(EstimatedCellTypeFractions_melt_late$Status != "CF_Gmut"),]

# add labels for top10 responders and non-responders for each treatment:
EstimatedCellTypeFractions_melt_late$CFTRInh_responder_status <- NA
EstimatedCellTypeFractions_melt_late$CFTRInh_responder_status[EstimatedCellTypeFractions_melt_late$Status == "nonCF"] <- "nonCF"
EstimatedCellTypeFractions_melt_late$CFTRInh_responder_status[EstimatedCellTypeFractions_melt_late$Treatment == "661+445+Inh" &
                                                                EstimatedCellTypeFractions_melt_late$Rank < 11] <- "CFd508_top10responders"
EstimatedCellTypeFractions_melt_late$CFTRInh_responder_status[EstimatedCellTypeFractions_melt_late$Treatment == "661+445+Inh" &
                                                                EstimatedCellTypeFractions_melt_late$Rank > 26] <- "CFd508_top10nonresponders"


EstimatedCellTypeFractions_melt_late$Fsk770_responder_status <- NA
EstimatedCellTypeFractions_melt_late$Fsk770_responder_status[EstimatedCellTypeFractions_melt_late$Status == "nonCF"] <- "nonCF"
EstimatedCellTypeFractions_melt_late$Fsk770_responder_status[EstimatedCellTypeFractions_melt_late$Treatment == "661+445+Fsk+770" &
                                                               EstimatedCellTypeFractions_melt_late$Rank < 11] <- "CFd508_top10responders"
EstimatedCellTypeFractions_melt_late$Fsk770_responder_status[EstimatedCellTypeFractions_melt_late$Treatment == "661+445+Fsk+770" &
                                                               EstimatedCellTypeFractions_melt_late$Rank > 26] <- "CFd508_top10nonresponders"


EstimatedCellTypeFractions_melt_late_CFstatus <- EstimatedCellTypeFractions_melt_late[, c("Celltype", "ShortSampleName","Fraction","Status")]
EstimatedCellTypeFractions_melt_late_CFstatus$Status  <- factor(EstimatedCellTypeFractions_melt_late_CFstatus$Status,
                                                                   levels = c("nonCF","CF_d508", "CF_W1282X"))

EstimatedCellTypeFractions_melt_late_CFTRInhResponse <- EstimatedCellTypeFractions_melt_late[, c("Celltype", "ShortSampleName","Fraction","CFTRInh_responder_status")]
EstimatedCellTypeFractions_melt_late_CFTRInhResponse <- EstimatedCellTypeFractions_melt_late_CFTRInhResponse[-which(is.na(EstimatedCellTypeFractions_melt_late_CFTRInhResponse$CFTRInh_responder_status)),]
EstimatedCellTypeFractions_melt_late_CFTRInhResponse$CFTRInh_responder_status <-
  factor(EstimatedCellTypeFractions_melt_late_CFTRInhResponse$CFTRInh_responder_status,
         levels = c("nonCF", "CFd508_top10responders", "CFd508_top10nonresponders"))

EstimatedCellTypeFractions_melt_late_FskResponse <- EstimatedCellTypeFractions_melt_late[, c("Celltype", "ShortSampleName","Fraction","Fsk770_responder_status")]
EstimatedCellTypeFractions_melt_late_FskResponse <- EstimatedCellTypeFractions_melt_late_FskResponse[-which(is.na(EstimatedCellTypeFractions_melt_late_FskResponse$Fsk770_responder_status)),]
EstimatedCellTypeFractions_melt_late_FskResponse$Fsk770_responder_status <-
  factor(EstimatedCellTypeFractions_melt_late_FskResponse$Fsk770_responder_status,
         levels = c("nonCF", "CFd508_top10responders", "CFd508_top10nonresponders"))


EstimatedCellTypeFractions_CFstatus_matrix <- reshape2::dcast(EstimatedCellTypeFractions_melt_late_CFstatus,
                                                                 formula = ShortSampleName + Status ~ Celltype,
                                                                 value.var  = "Fraction")
EstimatedCellTypeFractions_CFTRInhResponse_matrix <- reshape2::dcast(EstimatedCellTypeFractions_melt_late_CFTRInhResponse,
                                                                        formula = ShortSampleName + CFTRInh_responder_status ~ Celltype,
                                                                        value.var  = "Fraction")
EstimatedCellTypeFractions_FskResponse_matrix <- reshape2::dcast(EstimatedCellTypeFractions_melt_late_FskResponse,
                                                                    formula = ShortSampleName + Fsk770_responder_status ~ Celltype,
                                                                    value.var  = "Fraction")


#### KEEP IN MIND THAT WHEN 'NA' (aka absence of a certain cell type) PRESENT - IT TURNS THE WHOLE SAMPLE TO NA
# ###### CHANGE NA TO 1e-10 (better not to change to 0 as it will give out either error or force data transformation)
# CellTypeAbundance_26nasalCF_matrix[is.na(CellTypeAbundance_26nasalCF_matrix)] <- 1e-10
colnames(EstimatedCellTypeFractions_FskResponse_matrix)[2] <- "Status"
colnames(EstimatedCellTypeFractions_CFTRInhResponse_matrix)[2] <- "Status"

run_dirichlet_regression <- function(CellTypeFractions_matrix) {
  CellTypeFractions_matrix_covariates <- CellTypeFractions_matrix[, c("ShortSampleName", "Status")]
  CellTypeFractions_matrix_counts <- CellTypeFractions_matrix[,-c(1:2)]
  rownames(CellTypeFractions_matrix) <- CellTypeFractions_matrix$ShortSampleName

  counts = as.data.frame(CellTypeFractions_matrix_counts)
  counts$counts = DR_data(counts, trafo = 1e-20)
  data = cbind(counts, CellTypeFractions_matrix_covariates)
  fit = DirichReg(counts ~ Status, data)

  # Get p-values
  u = summary(fit)
  pvals = u$coef.mat[grep('Intercept', rownames(u$coef.mat), invert=T), 4]
  v = names(pvals)
  pvals = matrix(pvals, ncol=length(u$varnames))
  rownames(pvals) = gsub('Status', '', v[1:nrow(pvals)])
  colnames(pvals) = u$varnames
  fit$pvals = pvals
  fit$parametrization

  DirichletPvals <- as.data.frame(pvals)
  return(DirichletPvals)
}

# DirichletPvals_CFstatus <- run_dirichlet_regression(EstimatedCellTypeFractions_CFstatus_matrix)
DirichletPvals_FskResponders_status <- run_dirichlet_regression(EstimatedCellTypeFractions_FskResponse_matrix)
DirichletPvals_CFTRInhResponders_status <- run_dirichlet_regression(EstimatedCellTypeFractions_CFTRInhResponse_matrix)

# DirichletPvals_FskResponders_status_d508only <-
#   run_dirichlet_regression(EstimatedCellTypeFractions_FskResponse_matrix[-which(EstimatedCellTypeFractions_FskResponse_matrix$Status == "nonCF"),])
# DirichletPvals_CFTRInhResponders_status_d508only <-
#   run_dirichlet_regression(EstimatedCellTypeFractions_CFTRInhResponse_matrix[-which(EstimatedCellTypeFractions_CFTRInhResponse_matrix$Status == "nonCF"),])

write.table(DirichletPvals_CFstatus, "DirichletReg_EstimatedRelAbundances_CFvsnonCF_bulkRNAseq_lateSamples_pvaluesTable.txt",
            sep = '\t',quote = F)
write.table(DirichletPvals_FskResponders_status, "DirichletReg_EstimatedRelAbundances_Fsktop10Responders_vs_nonCF_bulkRNAseq_lateSamples_pvaluesTable.txt",
            sep = '\t',quote = F)
write.table(DirichletPvals_CFTRInhResponders_status, "DirichletReg_EstimatedRelAbundances_CFTRInhtop10Responders_vs_nonCF_bulkRNAseq_lateSamples_pvaluesTable.txt",
            sep = '\t',quote = F)
write.table(DirichletPvals_FskResponders_status_d508only, "DirichletReg_EstimatedRelAbundances_Fsktop10Responders_vs_nonResp_bulkRNAseq_lateSamples_pvaluesTable.txt",
            sep = '\t',quote = F)
write.table(DirichletPvals_CFTRInhResponders_status_d508only, "DirichletReg_EstimatedRelAbundances_CFTRInhtop10Responders_vs_nonResp_bulkRNAseq_lateSamples_pvaluesTable.txt",
            sep = '\t',quote = F)

########### Plot barplot with asteriks:
plot_estimated_relab_dirichletReg <- function(EstimatedCellTypeFractions, DirichletPvals, contrasts="CF_vs_nonCF") {
  if (contrasts == "CF_vs_nonCF") {
    color_values <- c("darkblue","orange", "#53968d")
  }
  if (contrasts  == "resp_nonresp_vs_nonCF") {
    color_values <- c("darkblue", "forestgreen", "red" )
  }

  if (contrasts  == "resp_vs_nonresp") {
    color_values <- c("forestgreen", "red" )
  }


  colnames(EstimatedCellTypeFractions)[4] <- "Status"
  EstimatedCellTypeFractions_toplot = aggregate(Fraction ~  Celltype + Status,
                                                EstimatedCellTypeFractions, function(x) c(mean = mean(x), se = sd(x)/sqrt(length(x)))) # MATRIX COLUMNS
  EstimatedCellTypeFractions_toplot <- do.call("data.frame", EstimatedCellTypeFractions_toplot)

  DirichletPvals$Status <- rownames(DirichletPvals)
  DirichletPvals_melt <- melt(DirichletPvals)
  colnames(DirichletPvals_melt)[2:3] <- c("Celltype","pvalue")

  EstimatedCellTypeFractions_toplot <- merge(EstimatedCellTypeFractions_toplot, DirichletPvals_melt, by = c("Celltype", "Status"), all=TRUE)

  EstimatedCellTypeFractions_toplot$Celltype = factor(EstimatedCellTypeFractions_toplot$Celltype,
                                                      levels = c("MKI67+ basal progenitors", "Early Basal",
                                                                 "Basal",
                                                                 "Suprabasal",
                                                                 "Club1", "Club2", "Club3", "Club4", "Club5",
                                                                 "Goblet>ciliated", "FOXN4+ cells",
                                                                 "Multiciliated",
                                                                 "Ionocytes","Brush"))

  EstimatedCellTypeFractions_toplot$DirichletPval_sig <-
    c("***", "**", "*", "")[findInterval(EstimatedCellTypeFractions_toplot$pvalue, c(0.001, 0.01, 0.05)) + 1]
  EstimatedCellTypeFractions_toplot$DirichletPval_sig[is.na(EstimatedCellTypeFractions_toplot$DirichletPval_sig)] <- ""

  plot_dirichlet <- ggplot(EstimatedCellTypeFractions_toplot, aes(x = Celltype,
                                                                  y = Fraction.mean,
                                                                  fill = factor(Status))) +
    geom_bar(position = "dodge", stat = "identity") +
    geom_linerange(aes(x=Celltype,
                       ymin=Fraction.mean-Fraction.se,
                       ymax=Fraction.mean+Fraction.se),
                   colour="black", alpha=0.9, size=0.3, stat = "identity",
                   position=position_dodge(0.9),width=0.15) +
    labs(y = "Relative abundance of a cell type ", x = "Cell Type") +
    scale_fill_manual(values = color_values) +
    geom_text(aes(label = DirichletPval_sig, group = factor(Status)),
              position = position_dodge(width = .9), vjust = -4, size = 3.5) +
    theme_bw()+
    theme(legend.text = element_text(size = 11) ,
          legend.title = element_blank(),
          axis.title.x = element_blank(),
          axis.text.x = element_text(size = 11, angle = 90, hjust = 1))
  return(plot_dirichlet)
}

plot_cellFractions_CFstatus <- plot_estimated_relab_dirichletReg(EstimatedCellTypeFractions = EstimatedCellTypeFractions_melt_late_CFstatus,
                                                                 DirichletPvals = DirichletPvals_CFstatus,
                                                                 contrasts = "CF_vs_nonCF")

plot_cellFractions_CFTRInhresponse <- plot_estimated_relab_dirichletReg(EstimatedCellTypeFractions = EstimatedCellTypeFractions_melt_late_CFTRInhResponse,
                                                                        DirichletPvals = DirichletPvals_CFTRInhResponders_status,
                                                                        contrasts = "resp_nonresp_vs_nonCF")

plot_cellFractions_CFTRInhresponse_d508only <- plot_estimated_relab_dirichletReg(EstimatedCellTypeFractions =
                                                                                   EstimatedCellTypeFractions_melt_late_CFTRInhResponse,
                                                                                 DirichletPvals = DirichletPvals_CFTRInhResponders_status,
                                                                                 contrasts = "resp_vs_nonresp")

plot_cellFractions_Fskresponse <- plot_estimated_relab_dirichletReg(EstimatedCellTypeFractions = EstimatedCellTypeFractions_melt_late_FskResponse,
                                                                    DirichletPvals = DirichletPvals_FskResponders_status,
                                                                    contrasts = "resp_nonresp_vs_nonCF")

plot_cellFractions_Fskresponse_d508only <- plot_estimated_relab_dirichletReg(EstimatedCellTypeFractions =
                                                                               EstimatedCellTypeFractions_melt_late_FskResponse,
                                                                             DirichletPvals = DirichletPvals_FskResponders_status,
                                                                             contrasts = "resp_vs_nonresp")


