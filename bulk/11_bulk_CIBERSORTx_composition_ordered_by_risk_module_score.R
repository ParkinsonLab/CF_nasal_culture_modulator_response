####################################################################################################
# 11 | Predicted cell-type composition (CIBERSORTx) of the CF-F508del cultures, with donors ordered by the
#      30-gene risk module score (10).
# 
# Runs on         : local computer
# Produces        : Stacked bars of predicted cell-type fractions per donor, ordered by the 30-gene risk module
#                   score, at day 28 and day 14
#                   (RelativeAbundance_CibersortxEstimated_37CFSamples_<late|early>_orderedByModuleScore30DEGs_Feb2024.pdf).
# Inputs          : CIBERSORTx_Job42_*.txt (06), ModuleScoreTable_top30DEGs_responders_vs_nonresponders_bothTreatments.csv (10)
####################################################################################################

## ---- PATHS ----------------------------------------------------------------------
# Set these two folders before running. Each must contain the project sub-folders used below
# (ScRNAseq_CF_data/, RNAseq_analysis/, RNAseq_analysis_v2023/, ...). Relative paths further down
# depend on the setwd() calls, as in the original analysis.
PROJECT_DIR <- "."   # project folder on the local computer
CLUSTER_DIR <- "."   # project folder on the compute cluster (steps marked 'Niagara' / 'ON NIAGARA')
## ---- END PATHS ------------------------------------------------------------------

library(ggplot2)


######################################################################################
############## CIBERSORTX CELL COMPOSITION ORDERED BY RISK MODULE SCORE ##############
######################################################################################

setwd(file.path(PROJECT_DIR, ""))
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

#### Order by module score

ModuleScores_samples <- read.csv("RNAseq_analysis_v2023/ModuleScoreTable_top30DEGs_responders_vs_nonresponders_bothTreatments.csv")
colnames(ModuleScores_samples)[1] <- "ShortSampleName"
EstimatedCellFractions_Cibersort_melt_ModuleScore <- merge(EstimatedCellFractions_Cibersort_melt,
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
