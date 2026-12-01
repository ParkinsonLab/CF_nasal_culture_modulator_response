####################################################################################################
# 13 | Ridge (density) plots of per-cell module scores by cell type in responders vs non-responders, and the
#      overlap between responder and non-responder score distributions (R package 'overlapping').
# 
# Runs on         : local computer
# Produces        : Ridge plots per cell type, responders vs non-responders, of the 'Neutrophil degranulation'
#                   module score (enlarged version, Aug 2024: Plots/RidgePlot_ModuleScores_11NasalCFd508_<pathway>_..._larger.pdf)
#                   and of the 4-gene risk module FN1/LCN2/C3/OLFM4
#                   (RidgePlot_ModuleScores_11NasalCFd508_FN1_LCN2_C3_OLFM4_SCTassay_bothTreatments_allCelltypes.pdf);
#                   bar plots of the overlap between responder and non-responder score distributions.
# Inputs          : ModuleScoresTable_*.tsv from 12
####################################################################################################

## ---- PATHS ----------------------------------------------------------------------
# Set these two folders before running. Each must contain the project sub-folders used below
# (ScRNAseq_CF_data/, RNAseq_analysis/, RNAseq_analysis_v2023/, ...). Relative paths further down
# depend on the setwd() calls, as in the original analysis.
PROJECT_DIR <- "."   # project folder on the local computer
CLUSTER_DIR <- "."   # project folder on the compute cluster (steps marked 'Niagara' / 'ON NIAGARA')
## ---- END PATHS ------------------------------------------------------------------

library(ggridges)
library(ggplot2)
library(dplyr)
library(tidyr)
library(forcats)
library(reshape2)


ModuleScores_top4genes_SCTassay <-
  read.table(file.path(PROJECT_DIR, "ScRNAseq_CF_data/Outputs_26NasalCFd508_W1282X_wt_Seurat3niagara/ModuleScoresTable_11NasalCFd508_SCTassay_top4genes_bulk_nonresponders_LCN2_C3_FN1_OLFM4.tsv"),
             sep = '\t', header=T)

ModuleScores_top4genes_SCTassay$Fsk770_response <- "Responder"

ModuleScores_top4genes_SCTassay$Fsk770_response[ModuleScores_top4genes_SCTassay$Patient %in%
                                            c("CF060_CF", "CF085_CF",  "CF075_CF", "CF100_CF")] <- "Non-responder"

ModuleScores_top4genes_SCTassay$CFTRInh_response <- "Responder"

ModuleScores_top4genes_SCTassay$CFTRInh_response[ModuleScores_top4genes_SCTassay$Patient %in%
                                         c( "CF085_CF",  "CF075_CF","CF009_CF","CF057_CF")] <- "Non-responder"

ModuleScores_top4genes_SCTassay$CellType <- factor(ModuleScores_top4genes_SCTassay$CellType,
                                                   levels = c("MKI67+ basal progenitors","Early Basal",
                                                              "Basal1","Basal2","KRT14+ Basal",
                                                              "Suprabasal1" , "Suprabasal2",
                                                              "Club1", "Club2", "Club3", "Club4", "Club5",
                                                              "Goblet>ciliated", "FOXN4+ cells",
                                                              "Ciliated1", "Ciliated2", "Ciliated3", "Ciliated4", "Ciliated5",
                                                              "Ionocytes","Brush"))


Colors21celltypes <- c("MKI67+ basal progenitors" = "#286ee1",  # basal progenitors - blue
                       "Early Basal" = "#cfa3b8",   # Early Basal - dusty pink
                       "Basal1" = "#7c5246",  # Basal1 - brown-red
                       "Basal2" = "#52413c",  # Basal2 - dark brown
                       "KRT14+ Basal" = "#9c3822",  # KRT14+ Basal - medium dark shade of red-orange
                      "Suprabasal1"= "#d97211" , # Suprabasal1 - orange
                      "Suprabasal2"= "#ab5605",  # Suprabasal1 - orange-brown
                       "Club1" ="#D84F40",  # Club1 - light red
                      "Club2" = "#c20000", # "Club2" - red
                      "Club3" = "#ab7c76", # "Club3"      - grey-ish red
                      "Club4" = "#807e71", # Club4 - warm gray
                      "Club5" = "#edce05",  # Club5 - yolk yellow
                       "Goblet>ciliated" = "#9e8c16",    # Goblet>ciliated - olive yellow
                      "FOXN4+ cells"= "#a17bb8",  # FOXN4+ cells - light purple
                     "Ciliated1" =  "#53968d",  # Ciliated1  - soft dark ocean green
                      "Ciliated2" = "#67bfb3", # Ciliated2  - cyan
                      "Ciliated3" = "#67bf83",     # Ciliated3  - light green
                      "Ciliated4" = "#62a346",  # Ciliated4  - another green
                      "Ciliated5" = "#03abad" , #, Ciliated5  - ocean wave blue
                      "Ionocytes" = "#a60d9e",   # ionocytes - intense purple
                      "Brush"= "#2b6952" # Brush cells - dark green
)


## PLOT RIDGE PLOTS FOR TOP 4 GENES AND AFFECTED CELL TYPES
Ridge_Fsk770_all_celltypes <- ggplot(ModuleScores_top4genes_SCTassay, aes(x = ModuleScore_top4genes_bulk, y = CellType, fill = CellType)) +
  geom_density_ridges(scale = 4, rel_min_height = 0.01) +
  scale_fill_manual(values = Colors21celltypes) +
  facet_grid(Fsk770_response ~ . ) +
  labs(title = "Fsk770 responders vs non-responders (11 scRNAseq samples)") +
  theme_bw() +
  theme(
    legend.position="none",
    panel.spacing = unit(0.1, "lines"),
    strip.text = element_text(size = 21),
    axis.title = element_blank(),
    axis.text = element_text(size = 19)

  )

Ridge_CFTRInh_all_celltypes <- ggplot(ModuleScores_top4genes_SCTassay, aes(x = ModuleScore_top4genes_bulk, y = CellType, fill = CellType)) +
  geom_density_ridges(scale = 4, rel_min_height = 0.01) +
  scale_fill_manual(values = Colors21celltypes) +
  facet_grid(CFTRInh_response ~ . ) +
  labs(title = "CFTRInh responders vs non-responders (11 scRNAseq samples)") +
  theme_bw() +
  theme(
    legend.position="none",
    panel.spacing = unit(0.1, "lines"),
    strip.text = element_text(size = 21),
    axis.title = element_blank(),
    axis.text = element_text(size = 19)

  )

pdf(file.path(PROJECT_DIR, "ScRNAseq_CF_data/Outputs_26NasalCFd508_W1282X_wt_Seurat3niagara/Plots/RidgePlot_ModuleScores_11NasalCFd508_FN1_LCN2_C3_OLFM4_SCTassay_bothTreatments_allCelltypes.pdf"), width = 17, height = 10)
cowplot::plot_grid(Ridge_Fsk770_all_celltypes, Ridge_CFTRInh_all_celltypes,nrow = 1)
dev.off()

celltype_subset <- c( "Suprabasal1" , "Suprabasal2",
                     "Club1", "Club2", "Club3", "Club4", "Club5",
                     "Goblet>ciliated", "FOXN4+ cells")

Ridge_Fsk770_selected_celltypes <- ggplot(ModuleScores_top4genes_SCTassay[which(ModuleScores_top4genes_SCTassay$CellType %in% celltype_subset),],
                                          aes(x = ModuleScore_top4genes_bulk, y = CellType, fill = CellType)) +
  geom_density_ridges(scale = 4, rel_min_height = 0.01) +
  scale_fill_manual(values = Colors21celltypes) +
  facet_grid(Fsk770_response ~ . ) +
  labs(title = "Fsk770 responders vs non-responders (11 scRNAseq samples)") +
  theme_bw() +
  theme(
    legend.position="none",
    panel.spacing = unit(0.1, "lines"),
    strip.text = element_text(size = 14),
    axis.title = element_blank(),
    axis.text = element_text(size = 14)

  )

Ridge_CFTRInh_selected_celltypes <- ggplot(ModuleScores_top4genes_SCTassay[which(ModuleScores_top4genes_SCTassay$CellType %in% celltype_subset),],
                                           aes(x = ModuleScore_top4genes_bulk, y = CellType, fill = CellType)) +
  geom_density_ridges(scale = 4, rel_min_height = 0.01) +
  scale_fill_manual(values = Colors21celltypes) +
  facet_grid(CFTRInh_response ~ . ) +
  labs(title = "CFTRInh responders vs non-responders (11 scRNAseq samples)") +
  theme_bw() +
  theme(
    legend.position="none",
    panel.spacing = unit(0.1, "lines"),
    strip.text = element_text(size = 14),
    axis.title = element_blank(),
    axis.text = element_text(size = 14)

  )


pdf(file.path(PROJECT_DIR, "ScRNAseq_CF_data/Outputs_26NasalCFd508_W1282X_wt_Seurat3niagara/Plots/RidgePlot_ModuleScores_11NasalCFd508_FN1_LCN2_C3_OLFM4_SCTassay_bothTreatments_selectedCelltypes.pdf"), width = 14, height = 6)
cowplot::plot_grid(Ridge_Fsk770_selected_celltypes, Ridge_CFTRInh_selected_celltypes,nrow = 1)
dev.off()


########################################################
#### FOR FEW PATHWAYS:
ModuleScoresTable_Fsk770_subsetOfBulkPathways <- read.table(
      file.path(PROJECT_DIR, "ScRNAseq_CF_data/Outputs_26NasalCFd508_W1282X_wt_Seurat3niagara/ModuleScoresTable_11NasalCFd508_SCTassay_subsetOfBulkPathways_Fsk770_dec2023.tsv"), sep = '\t', header=T)

ModuleScoresTable_Fsk770_subsetOfBulkPathways$Fsk770_response <- "Responder"

ModuleScoresTable_Fsk770_subsetOfBulkPathways$Fsk770_response[ModuleScoresTable_Fsk770_subsetOfBulkPathways$Patient %in%
                                                  c("CF060_CF", "CF085_CF",  "CF075_CF", "CF100_CF")] <- "Non-responder"

ModuleScoresTable_Fsk770_subsetOfBulkPathways$CFTRInh_response <- "Responder"

ModuleScoresTable_Fsk770_subsetOfBulkPathways$CFTRInh_response[ModuleScoresTable_Fsk770_subsetOfBulkPathways$Patient %in%
                                                   c( "CF085_CF",  "CF075_CF","CF009_CF","CF057_CF")] <- "Non-responder"

ModuleScoresTable_Fsk770_subsetOfBulkPathways$CellType <- factor(ModuleScoresTable_Fsk770_subsetOfBulkPathways$CellType,
                                                   levels = c("MKI67+ basal progenitors","Early Basal",
                                                              "Basal1","Basal2","KRT14+ Basal",
                                                              "Suprabasal1" , "Suprabasal2",
                                                              "Club1", "Club2", "Club3", "Club4", "Club5",
                                                              "Goblet>ciliated", "FOXN4+ cells",
                                                              "Ciliated1", "Ciliated2", "Ciliated3", "Ciliated4", "Ciliated5",
                                                              "Ionocytes","Brush"))


ModuleScoresTable_CFTRInh_subsetOfBulkPathways <- read.table(
  file.path(PROJECT_DIR, "ScRNAseq_CF_data/Outputs_26NasalCFd508_W1282X_wt_Seurat3niagara/ModuleScoresTable_11NasalCFd508_SCTassay_subsetOfBulkPathways_CFTRInh_dec2023.tsv"), sep = '\t', header=T)

ModuleScoresTable_CFTRInh_subsetOfBulkPathways$Fsk770_response <- "Responder"

ModuleScoresTable_CFTRInh_subsetOfBulkPathways$Fsk770_response[ModuleScoresTable_CFTRInh_subsetOfBulkPathways$Patient %in%
                                                                c("CF060_CF", "CF085_CF",  "CF075_CF", "CF100_CF")] <- "Non-responder"

ModuleScoresTable_CFTRInh_subsetOfBulkPathways$CFTRInh_response <- "Responder"

ModuleScoresTable_CFTRInh_subsetOfBulkPathways$CFTRInh_response[ModuleScoresTable_CFTRInh_subsetOfBulkPathways$Patient %in%
                                                                 c( "CF085_CF",  "CF075_CF","CF009_CF","CF057_CF")] <- "Non-responder"

ModuleScoresTable_CFTRInh_subsetOfBulkPathways$CellType <- factor(ModuleScoresTable_CFTRInh_subsetOfBulkPathways$CellType,
                                                                 levels = c("MKI67+ basal progenitors","Early Basal",
                                                                            "Basal1","Basal2","KRT14+ Basal",
                                                                            "Suprabasal1" , "Suprabasal2",
                                                                            "Club1", "Club2", "Club3", "Club4", "Club5",
                                                                            "Goblet>ciliated", "FOXN4+ cells",
                                                                            "Ciliated1", "Ciliated2", "Ciliated3", "Ciliated4", "Ciliated5",
                                                                            "Ionocytes","Brush"))


ModuleScoresTable_Fsk770_subsetOfBulkPathways_melt <- melt(ModuleScoresTable_Fsk770_subsetOfBulkPathways, id.vars = c("CellType", "Patient", "Fsk770_response", "CFTRInh_response"))
ModuleScoresTable_CFTRInh_subsetOfBulkPathways_melt <- melt(ModuleScoresTable_CFTRInh_subsetOfBulkPathways, id.vars = c("CellType", "Patient", "Fsk770_response", "CFTRInh_response"))

ModuleScoresTable_Fsk770_subsetOfBulkPathways_melt$variable <- gsub("\\.", " ",ModuleScoresTable_Fsk770_subsetOfBulkPathways_melt$variable)
ModuleScoresTable_CFTRInh_subsetOfBulkPathways_melt$variable <- gsub("\\.", " ",ModuleScoresTable_CFTRInh_subsetOfBulkPathways_melt$variable)

Ridge_Fsk770_pathways_all_celltypes <- ggplot(ModuleScoresTable_Fsk770_subsetOfBulkPathways_melt,
                                              aes(x = value, y = CellType, fill = CellType)) +
  geom_density_ridges(scale = 4, rel_min_height = 0.01) +
  scale_fill_manual(values = Colors21celltypes) +
  facet_grid(Fsk770_response ~ variable ) +
  labs(title = "Fsk770 responders vs non-responders (11 scRNAseq samples)") +
  theme_bw() +
  theme(
    legend.position="none",
    panel.spacing = unit(0.1, "lines"),
    strip.text = element_text(size = 21),
    axis.title = element_blank(),
    axis.text = element_text(size = 19)

  )

Ridge_CFTRInh_pathways_all_celltypes <- ggplot(ModuleScoresTable_CFTRInh_subsetOfBulkPathways_melt,
                                              aes(x = value, y = CellType, fill = CellType)) +
  geom_density_ridges(scale = 4, rel_min_height = 0.01) +
  scale_fill_manual(values = Colors21celltypes) +
  facet_grid(CFTRInh_response ~ variable ) +
  labs(title = "CFTRInh responders vs non-responders (11 scRNAseq samples)") +
  theme_bw() +
  theme(
    legend.position="none",
    panel.spacing = unit(0.1, "lines"),
    strip.text = element_text(size = 21),
    axis.title = element_blank(),
    axis.text = element_text(size = 19)

  )


# pdf(file.path(PROJECT_DIR, "ScRNAseq_CF_data/Outputs_26NasalCFd508_W1282X_wt_Seurat3niagara/Plots/RidgePlot_ModuleScores_11NasalCFd508_bulkSelectedPathways_SCTassay_bothTreatments_allCelltypes.pdf"), width = 70, height = 20)
# cowplot::plot_grid(Ridge_Fsk770_pathways_all_celltypes, Ridge_CFTRInh_pathways_all_celltypes,nrow = 2)
# dev.off()

# make responders on top, non-responders - bottom
ModuleScoresTable_Fsk770_subsetOfBulkPathways_melt$Fsk770_response <-
  factor(ModuleScoresTable_Fsk770_subsetOfBulkPathways_melt$Fsk770_response, levels = c("Responder","Non-responder"))

for (pathway in c("Extracellular matrix organization", "Signaling by Interleukins", "Neutrophil degranulation" ,"Platelet degranulation",
                  #"MAPK family signaling cascades","Signaling by TGFB family members" ,
                  # "Interferon Signaling","Interleukin 4 and Interleukin 13 signaling",
                  "Programmed Cell Death" , "Signaling by Receptor Tyrosine Kinases")) {
  pdf(paste0(file.path(PROJECT_DIR, "ScRNAseq_CF_data/Outputs_26NasalCFd508_W1282X_wt_Seurat3niagara/Plots/RidgePlot_ModuleScores_11NasalCFd508_"),
      pathway,
      "_SCTassay_Fsk770_allCelltypes_Jun2024.pdf"), width = 12, height = 12)
  Ridge_allCelltypes_Fsk770 <- ggplot(ModuleScoresTable_Fsk770_subsetOfBulkPathways_melt[which(ModuleScoresTable_Fsk770_subsetOfBulkPathways_melt$variable == pathway),],
                                      aes(x = value, y = CellType, fill = CellType)) +
    geom_density_ridges(scale = 4, rel_min_height = 0.01) +
    scale_fill_manual(values = Colors21celltypes) +
    facet_grid(Fsk770_response ~ variable ) +
    theme_bw() +
    theme(
      legend.position="none",
      panel.spacing = unit(0.1, "lines"),
      strip.text = element_text(size = 26),
      axis.title = element_blank(),
      axis.text = element_text(size = 23)
    )

  plot(Ridge_allCelltypes_Fsk770)
  dev.off()
}


#### AUGUST 2024 - make larger (vertically) Neutrophil degran pathway:
for (pathway in c("Neutrophil degranulation")) {
  pdf(paste0(file.path(PROJECT_DIR, "ScRNAseq_CF_data/Outputs_26NasalCFd508_W1282X_wt_Seurat3niagara/Plots/RidgePlot_ModuleScores_11NasalCFd508_"),
             pathway,
             "_SCTassay_Fsk770_allCelltypes_Aug2024.pdf"), width = 5, height = 15)
  Ridge_allCelltypes_Fsk770 <- ggplot(ModuleScoresTable_Fsk770_subsetOfBulkPathways_melt[which(ModuleScoresTable_Fsk770_subsetOfBulkPathways_melt$variable == pathway),],
                                      aes(x = value, y = CellType, fill = CellType)) +
    geom_density_ridges(scale = 3.6, rel_min_height = 0.03) +
    scale_fill_manual(values = Colors21celltypes) +
    facet_grid(factor(Fsk770_response, levels = c("Responder","Non-responder")) ~ variable ) +
    theme_bw() +
    xlim(-0.07,0.73) +
    theme(
      legend.position="none",
      panel.spacing = unit(0.1, "lines"),
      strip.text = element_text(size = 28),
      axis.title = element_blank(),
      axis.text.x = element_text(size = 27),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank()
    )

  plot(Ridge_allCelltypes_Fsk770)
  dev.off()
}


###################################################################################################################
##################### Calculate the overlapping area between distributions for responders vs non-responders  ######
#########################                         March 2024                                    ###################
###################################################################################################################
library(dplyr)
library(ggpubr)
library(overlapping)
library(lattice)

ModuleScoresTable_CFTRInh_subsetOfBulkPathways_melt$CFTRInh_response <- as.factor(ModuleScoresTable_CFTRInh_subsetOfBulkPathways_melt$CFTRInh_response)
ModuleScoresTable_Fsk770_subsetOfBulkPathways_melt$Fsk770_response <- as.factor(ModuleScoresTable_Fsk770_subsetOfBulkPathways_melt$Fsk770_response)

# Calculate the overlap between distributions for each CellType and variable (pathway)
# Function to calculate overlap
calculate_overlap <- function(x, treatment, pathway, celltype) {
  if (treatment == "CFTRInh")  {
    resp_celltype_pathway <- x$value[x$CFTRInh_response == "Responder" &
                                       x$CellType == celltype &
                                       x$variable == pathway]
    nonresp_celltype_pathway <- x$value[x$CFTRInh_response == "Non-responder" &
                                          x$CellType == celltype &
                                          x$variable == pathway]
  }
  if (treatment == "Fsk770") {
    resp_celltype_pathway <- x$value[x$Fsk770_response == "Responder" &
                                       x$CellType == celltype &
                                       x$variable == pathway]
    nonresp_celltype_pathway <- x$value[x$Fsk770_response == "Non-responder" &
                                          x$CellType == celltype &
                                          x$variable == pathway]
  }
  # Calculate overlap
  data_to_overlap <- list(resp_celltype_pathway, nonresp_celltype_pathway)
  overlap_value <- overlap(data_to_overlap, plot=F)
  return(as.numeric(overlap_value[[1]]))
}


overlap_CFTRInh <- ModuleScoresTable_CFTRInh_subsetOfBulkPathways_melt %>%
  group_by(CellType, variable) %>%
  summarize(overlap = calculate_overlap(ModuleScoresTable_CFTRInh_subsetOfBulkPathways_melt, "CFTRInh", variable, CellType))

overlap_Fsk770 <- ModuleScoresTable_Fsk770_subsetOfBulkPathways_melt %>%
  group_by(CellType, variable) %>%
  summarize(overlap = calculate_overlap(ModuleScoresTable_Fsk770_subsetOfBulkPathways_melt, "Fsk770", variable, CellType))

for (pathway in unique(overlap_Fsk770$variable)) {
  overlap_barplot_Fsk770_pathway <- ggplot(overlap_Fsk770[which(overlap_Fsk770$variable == pathway),],
                                           aes(x = CellType, y = overlap, fill = CellType)) +
    geom_bar(stat = "identity", position = "dodge") +
    theme_bw() +
    coord_flip(ylim=c(0.4, 1)) +
    scale_fill_manual(values = Colors21celltypes) +
    theme(
      legend.position="none",
      panel.grid.major = element_blank(),
      panel.spacing = unit(0.2, "lines"),
      axis.title = element_blank(),
      axis.text = element_text(size = 18)
    )
  pdf(paste0(file.path(PROJECT_DIR, "ScRNAseq_CF_data/Outputs_26NasalCFd508_W1282X_wt_Seurat3niagara/Plots/BarPlot_OverlapInModuleScoresDistrib_"),
  gsub(' ', '',pathway), "_11NasalCFd508_Fsk770_allCelltypes.pdf"), width = 6, height = 5)
  plot(overlap_barplot_Fsk770_pathway)
  dev.off()

}

for (pathway in unique(overlap_CFTRInh$variable)) {
  overlap_barplot_CFTRInh_pathway <- ggplot(overlap_CFTRInh[which(overlap_CFTRInh$variable == pathway),],
                                           aes(x = CellType, y = overlap, fill = CellType)) +
    geom_bar(stat = "identity", position = "dodge") +
    theme_bw() +
    coord_flip(ylim=c(0.4, 1)) +
    scale_fill_manual(values = Colors21celltypes) +
    theme(
      legend.position="none",
      panel.grid.major = element_blank(),
      panel.spacing = unit(0.2, "lines"),
      axis.title = element_blank(),
      axis.text = element_text(size = 18)
    )
  pdf(paste0(file.path(PROJECT_DIR, "ScRNAseq_CF_data/Outputs_26NasalCFd508_W1282X_wt_Seurat3niagara/Plots/BarPlot_OverlapInModuleScoresDistrib_"),
             gsub(' ', '',pathway), "_11NasalCFd508_CFTRInh_allCelltypes.pdf"), width = 6, height = 5)
  plot(overlap_barplot_CFTRInh_pathway)
  dev.off()

}


#### for top4 genes:
ModuleScores_top4genes_SCTassay$CFTRInh_response <- as.factor(ModuleScores_top4genes_SCTassay$CFTRInh_response)
ModuleScores_top4genes_SCTassay$Fsk770_response <- as.factor(ModuleScores_top4genes_SCTassay$Fsk770_response)

calculate_overlap_top4genes <- function(x, treatment, celltype) {
  if (treatment == "CFTRInh")  {
    resp_celltype <- x$ModuleScore_top4genes_bulk[x$CFTRInh_response == "Responder" &
                                       x$CellType == celltype ]
    nonresp_celltype<- x$ModuleScore_top4genes_bulk[x$CFTRInh_response == "Non-responder" &
                                          x$CellType == celltype ]
  }
  if (treatment == "Fsk770") {
    resp_celltype <- x$ModuleScore_top4genes_bulk[x$Fsk770_response == "Responder" &
                                       x$CellType == celltype ]
    nonresp_celltype <- x$ModuleScore_top4genes_bulk[x$Fsk770_response == "Non-responder" &
                                          x$CellType == celltype ]
  }
  # Calculate overlap
  data_to_overlap <- list(resp_celltype, nonresp_celltype)
  overlap_value <- overlap(data_to_overlap, plot=F)
  return(as.numeric(overlap_value[[1]]))
}


overlap_CFTRInh_top4genes <- ModuleScores_top4genes_SCTassay %>%
  group_by(CellType) %>%
  summarize(overlap = calculate_overlap_top4genes(ModuleScores_top4genes_SCTassay, "CFTRInh",  CellType))

overlap_Fsk770_top4genes <- ModuleScores_top4genes_SCTassay %>%
  group_by(CellType) %>%
  summarize(overlap = calculate_overlap_top4genes(ModuleScores_top4genes_SCTassay, "Fsk770",  CellType))

overlap_barplot_CFTRInh_top4genes <- ggplot(overlap_CFTRInh_top4genes,
                                          aes(x = CellType, y = overlap, fill = CellType)) +
  geom_bar(stat = "identity", position = "dodge") +
  theme_bw() +
  coord_flip(ylim=c(0.35, 1)) +
  scale_fill_manual(values = Colors21celltypes) +
  theme(
    legend.position="none",
    panel.grid.major = element_blank(),
    panel.spacing = unit(0.2, "lines"),
    axis.title = element_blank(),
    axis.text = element_text(size = 18)
  )
pdf(paste0(file.path(PROJECT_DIR, "ScRNAseq_CF_data/Outputs_26NasalCFd508_W1282X_wt_Seurat3niagara/Plots/BarPlot_OverlapInModuleScoresDistrib_"),
            "top4DEGs_11NasalCFd508_CFTRInh_allCelltypes.pdf"), width = 6, height = 5)
plot(overlap_barplot_CFTRInh_top4genes)
dev.off()

overlap_barplot_Fsk770_top4genes <- ggplot(overlap_Fsk770_top4genes,
                                            aes(x = CellType, y = overlap, fill = CellType)) +
  geom_bar(stat = "identity", position = "dodge") +
  theme_bw() +
  coord_flip(ylim=c(0.35, 1)) +
  scale_fill_manual(values = Colors21celltypes) +
  theme(
    legend.position="none",
    panel.grid.major = element_blank(),
    panel.spacing = unit(0.2, "lines"),
    axis.title = element_blank(),
    axis.text = element_text(size = 18)
  )
pdf(paste0(file.path(PROJECT_DIR, "ScRNAseq_CF_data/Outputs_26NasalCFd508_W1282X_wt_Seurat3niagara/Plots/BarPlot_OverlapInModuleScoresDistrib_"),
           "top4DEGs_11NasalCFd508_Fsk770_allCelltypes.pdf"), width = 6, height = 5)
plot(overlap_barplot_Fsk770_top4genes)
dev.off()


