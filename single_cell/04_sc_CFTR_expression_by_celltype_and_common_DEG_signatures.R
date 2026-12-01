####################################################################################################
# 04 | (a) CFTR expression per cell type and genotype: % of cells expressing CFTR and each cell type's share of
#          total CFTR expression (bar plots / dot plots) and tables for the cell-type network.
#      (b) 'Common' DEGs: genes significantly up/down in responders vs non-responders (all cells, MAST) for BOTH
#          read-outs (Fsk+VX-770 and CFTRinh-172), |avg_logFC| > 0.25 -> gene signatures scored in 05.
# 
# Runs on         : local computer
# Produces        : Fraction of cells expressing CFTR and each cell type's share of total CFTR expression, per
#                   genotype (bar / dot plots); the common responder DEG lists scored in 05.
# Inputs          : SCTdata_CFTR_26NasalSample.txt, RNAcounts_CFTR_26NasalSample.txt, colNames_26NasalSample_bygenotype.txt (01)
#                   NodeTable_CytoscapeCorrNetwork_220722.csv (node table exported from the Cytoscape cell-type network)
#                   MAST_out/DEgenes_MAST_labeledApr22_Nasal11CFd508_all_<Fsk770|Inh>_respondersVSnonresponders_.tsv (02)
#                   DEgenes_11NasalCFd508_byCelltype_2treatments_Fsk770_Inh_resp_vs_nonresp.txt (all per-cell-type
#                   MAST DEGs, unfiltered; see 02)
# Outputs         : CFTR_expressionPerc_byCelltype_byGenotype_table.txt, NodeTable_*.csv,
#                   CommonDEG_twoTreatments_Fsk770_CFTRInh_logFC0.25.txt  (-> 05)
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
library(reshape2)
library(cowplot)
library(ggplot2)
library("network")
library(sna)
library(ndtv)
library(igraph)
library(RCy3)


Colors21celltypes <- c("#286ee1",  # basal progenitors - blue
                       "#cfa3b8",   # Early Basal - dusty pink
                       "#7c5246",  # Basal1 - brown-red
                       "#52413c",  # Basal2 - dark brown
                       "#9c3822",  # KRT14+ Basal - medium dark shade of red-orange
                       "#d97211" , # Suprabasal1 - orange
                       "#ab5605",  # Suprabasal2 - orange-brown
                       "#D84F40",  # Club1 - light red
                       "#c20000", # "Club2" - red
                       "#ab7c76", # "Club3"      - grey-ish red
                       "#807e71", # Club4 - warm gray
                       "#edce05",  # Club5 - yolk yellow
                       "#9e8c16",    # Goblet>ciliated - olive yellow
                       "#a17bb8",  # FOXN4+ cells - light purple
                       "#53968d",  # Ciliated1  - soft dark ocean green
                       "#67bfb3", # Ciliated2  - cyan
                       "#67bf83",     # Ciliated3  - light green
                       "#62a346",  # Ciliated4  - another green
                       "#03abad" , #, Ciliated5  - ocean wave blue
                       "#a60d9e",   # ionocytes - intense purple
                       "#2b6952" # Brush cells - dark green
)


## prepare input tables for cytoscape network to generate pie-charts/circles around the scaffold network
# node table from cytoscape:
NodeTable_cytoscape <- read.csv("NodeTable_CytoscapeCorrNetwork_220722.csv")

## ============================================  ============================================
## ============================================  ============================================
## ==============  CFTR EXPRESSION PER CLUSTER / PER GENOTYPE ===============================
## ============================================  ============================================
## ============================================  ============================================

setwd(file.path(PROJECT_DIR, "ScRNAseq_CF_data/Outputs_26NasalCFd508_W1282X_wt_Seurat3niagara"))
sct_data_CFTR <- read.table("SCTdata_CFTR_26NasalSample.txt", sep = '\t')
raw_data_CFTR <- read.table("RNAcounts_CFTR_26NasalSample.txt", sep = '\t')
colNames <- read.table("colNames_26NasalSample_bygenotype.txt", sep = '\t')
colNames <- as.data.frame(colNames)
colNames$x <- as.character(colNames$x)
raw_data_CFTR$variable <- colNames$x
colnames(raw_data_CFTR)[1] <- "CFTR_raw_expression"
raw_data_CFTR$CFTR_sct_expression <- sct_data_CFTR$V1


# sct_data_CFTR_melted <- readRDS("../ScRNAseq_CF_data/Outputs_26NasalCFd508_nonCF_Seurat3niagara/Nasal26Samples_CFTR_SCTdatamatrix_melted_labeledFeb22.rds")


raw_data_CFTR$variable <- factor(raw_data_CFTR$variable,levels = c("MKI67+ basal progenitors_CF_d508","MKI67+ basal progenitors_CF_W1282X","MKI67+ basal progenitors_nonCF",
                                                                   "Early Basal_CF_d508","Early Basal_CF_W1282X", "Early Basal_nonCF",
                                                                   "Basal1_CF_d508","Basal1_CF_W1282X","Basal1_nonCF","Basal2_CF_d508","Basal2_CF_W1282X","Basal2_nonCF",
                                                                   "KRT14+ Basal_CF_d508","KRT14+ Basal_CF_W1282X", "KRT14+ Basal_nonCF",
                                                                   "Suprabasal1_CF_d508" ,"Suprabasal1_CF_W1282X" ,"Suprabasal1_nonCF" ,
                                                                   "Suprabasal2_CF_d508", "Suprabasal2_CF_W1282X", "Suprabasal2_nonCF",
                                                                   "Club1_CF_d508","Club1_CF_W1282X","Club1_nonCF", "Club2_CF_d508","Club2_CF_W1282X", "Club2_nonCF",
                                                                   "Club3_CF_d508","Club3_CF_W1282X", "Club3_nonCF", "Club4_CF_d508","Club4_CF_W1282X", "Club4_nonCF",
                                                                   "Club5_CF_d508","Club5_CF_W1282X", "Club5_nonCF",
                                                                   "Goblet>ciliated_CF_d508","Goblet>ciliated_CF_W1282X","Goblet>ciliated_nonCF",
                                                                   "FOXN4+ cells_CF_d508","FOXN4+ cells_CF_W1282X", "FOXN4+ cells_nonCF",
                                                                   "Ciliated1_CF_d508", "Ciliated1_CF_W1282X","Ciliated1_nonCF",
                                                                   "Ciliated2_CF_d508","Ciliated2_CF_W1282X","Ciliated2_nonCF",
                                                                   "Ciliated3_CF_d508","Ciliated3_CF_W1282X","Ciliated3_nonCF",
                                                                   "Ciliated4_CF_d508", "Ciliated4_CF_W1282X","Ciliated4_nonCF",
                                                                   "Ciliated5_CF_d508","Ciliated5_CF_W1282X","Ciliated5_nonCF",
                                                                   "Ionocytes_CF_d508","Ionocytes_CF_W1282X", "Ionocytes_nonCF",
                                                                   "Brush_CF_d508","Brush_CF_W1282X","Brush_nonCF") )

raw_data_CFTR$cellType <- as.character(raw_data_CFTR$variable)
raw_data_CFTR$cellType <- unlist(lapply(raw_data_CFTR$cellType, function(x) { strsplit(x, "_")[[1]][1] } ))
raw_data_CFTR$cellType <-  factor(raw_data_CFTR$cellType,
                                  levels = c("MKI67+ basal progenitors","Early Basal",
                                             "Basal1","Basal2","KRT14+ Basal",
                                             "Suprabasal1" , "Suprabasal2",
                                             "Club1", "Club2", "Club3", "Club4", "Club5",
                                             "Goblet>ciliated", "FOXN4+ cells",
                                             "Ciliated1", "Ciliated2", "Ciliated3", "Ciliated4", "Ciliated5",
                                             "Ionocytes","Brush"))
raw_data_CFTR$genotype <- unlist(sapply(raw_data_CFTR$variable,function(x) {strsplit(as.character(x), "_")[[1]][length(strsplit(as.character(x), "_")[[1]])]}))
# raw_data_CFTR <- raw_data_CFTR %>% group_by(genotype)
raw_data_CFTR <- as.data.frame(raw_data_CFTR)

CFTR_expression_perc <- c()
for (genotype in unique(raw_data_CFTR$genotype)) {
  for (cellType in unique(raw_data_CFTR$cellType)) {
    raw_data_CFTR_subset <- raw_data_CFTR[which(raw_data_CFTR$genotype == genotype &
                                     raw_data_CFTR$cellType == cellType), ]
    CFTRcelltype_perc_expression <- sum(raw_data_CFTR_subset$CFTR_sct_expression)/sum(raw_data_CFTR$CFTR_sct_expression[raw_data_CFTR$genotype == genotype])

    CFTRcelltype_percOfCells_expressing <- nrow(raw_data_CFTR_subset[which(raw_data_CFTR_subset$CFTR_sct_expression > 0),])/nrow(raw_data_CFTR_subset)

    CFTR_expression_perc <- rbind(CFTR_expression_perc,
                                  cbind(CFTRcelltype_perc_expression, CFTRcelltype_percOfCells_expressing, cellType, genotype))
  }
}

write.table(CFTR_expression_perc, "CFTR_expressionPerc_byCelltype_byGenotype_table.txt", sep = '\t', quote=F, row.names =F)

CFTR_expression_perc  <- as.data.frame(CFTR_expression_perc )
CFTR_expression_perc$CFTRcelltype_perc_expression_Others <- 1 - as.numeric(as.character(CFTR_expression_perc$CFTRcelltype_perc_expression))
CFTR_expression_perc$CFTRcelltype_percOfCells_expressing_Others <- 1 - as.numeric(as.character(CFTR_expression_perc$CFTRcelltype_percOfCells_expressing))
CFTR_expression_perc_melted <- reshape2::melt(CFTR_expression_perc, id = c("cellType", "genotype"))

CFTR_expression_perc_forNodeTable <- reshape2::dcast(CFTR_expression_perc_melted, cellType ~ genotype + variable, value.var = "value")
colnames(CFTR_expression_perc_forNodeTable)[1] <- "name"

NodeTable_cytoscape_withCFTRexpression <- merge(NodeTable_cytoscape, CFTR_expression_perc_forNodeTable)

write.csv(NodeTable_cytoscape_withCFTRexpression, "NodeTable_cytoscape_withCFTRexpression.csv",  quote = F, row.names = F)


## ============================================  ============================================
## ============================================  ============================================
##############################################################################################################
##### Percentage of cells expressing CFTR per cluster and CFTR expression % contribution by each cluster as barplots:
#####################################################################################
## ============================================  ============================================
## ============================================  ============================================

CFTR_expression_perc$genotype <- as.character(CFTR_expression_perc$genotype)
CFTR_expression_perc$genotype[CFTR_expression_perc$genotype == "d508"] <- "CF_d508"
CFTR_expression_perc$genotype[CFTR_expression_perc$genotype == "W1282X"] <- "CF_W1282X"

CFTR_expression_perc$celltype_genotype <- paste0(CFTR_expression_perc$cellType, "_", CFTR_expression_perc$genotype)
CFTR_expression_perc$celltype_genotype <- factor(CFTR_expression_perc$celltype_genotype,levels = c("MKI67+ basal progenitors_CF_d508","MKI67+ basal progenitors_CF_W1282X","MKI67+ basal progenitors_nonCF",
                                         "Early Basal_CF_d508","Early Basal_CF_W1282X", "Early Basal_nonCF",
                                         "Basal1_CF_d508","Basal1_CF_W1282X","Basal1_nonCF","Basal2_CF_d508","Basal2_CF_W1282X","Basal2_nonCF",
                                         "KRT14+ Basal_CF_d508","KRT14+ Basal_CF_W1282X", "KRT14+ Basal_nonCF",
                                         "Suprabasal1_CF_d508" ,"Suprabasal1_CF_W1282X" ,"Suprabasal1_nonCF" ,
                                         "Suprabasal2_CF_d508", "Suprabasal2_CF_W1282X", "Suprabasal2_nonCF",
                                         "Club1_CF_d508","Club1_CF_W1282X","Club1_nonCF", "Club2_CF_d508","Club2_CF_W1282X", "Club2_nonCF",
                                         "Club3_CF_d508","Club3_CF_W1282X", "Club3_nonCF", "Club4_CF_d508","Club4_CF_W1282X", "Club4_nonCF",
                                         "Club5_CF_d508","Club5_CF_W1282X", "Club5_nonCF",
                                         "Goblet>ciliated_CF_d508","Goblet>ciliated_CF_W1282X","Goblet>ciliated_nonCF",
                                         "FOXN4+ cells_CF_d508","FOXN4+ cells_CF_W1282X", "FOXN4+ cells_nonCF",
                                         "Ciliated1_CF_d508", "Ciliated1_CF_W1282X","Ciliated1_nonCF",
                                         "Ciliated2_CF_d508","Ciliated2_CF_W1282X","Ciliated2_nonCF",
                                         "Ciliated3_CF_d508","Ciliated3_CF_W1282X","Ciliated3_nonCF",
                                         "Ciliated4_CF_d508", "Ciliated4_CF_W1282X","Ciliated4_nonCF",
                                         "Ciliated5_CF_d508","Ciliated5_CF_W1282X","Ciliated5_nonCF",
                                         "Ionocytes_CF_d508","Ionocytes_CF_W1282X", "Ionocytes_nonCF",
                                         "Brush_CF_d508","Brush_CF_W1282X","Brush_nonCF") )


CFTR_expression_perc$cellType <- factor(CFTR_expression_perc$cellType,
  levels = c("MKI67+ basal progenitors","Early Basal",
             "Basal1","Basal2","KRT14+ Basal",
             "Suprabasal1" , "Suprabasal2",
             "Club1", "Club2", "Club3", "Club4", "Club5",
             "Goblet>ciliated", "FOXN4+ cells",
             "Ciliated1", "Ciliated2", "Ciliated3", "Ciliated4", "Ciliated5",
             "Ionocytes","Brush"))


ggplot(CFTR_expression_perc, aes(x = celltype_genotype,  y = as.numeric(as.character(CFTRcelltype_perc_expression)),
                                 fill = genotype)) +
  geom_bar(position = "dodge", stat = "identity") +
  scale_fill_manual(values = c("orange", "#53968d", "darkblue")) +
  theme_bw()+
  coord_flip() +
  labs(title = "% of total CFTR expression contributed by each cell type") +
  theme(legend.text = element_text(size = 11) ,
        legend.position = "none",
        axis.title.y = element_blank(),
        axis.title.x = element_blank(),
        axis.text.x = element_text(size = 11,  hjust = 1))


BarPlot_percOfCells_expressingCFTR_byCellType_byGenotype_coloredCellType

ggplot(CFTR_expression_perc, aes(x = celltype_genotype,  y = as.numeric(as.character(CFTRcelltype_percOfCells_expressing)),
                                  fill = cellType)) +
  geom_bar(position = "dodge", stat = "identity") +
  scale_fill_manual(values = Colors21celltypes) +
  theme_bw()+
  coord_flip() +
  labs(title = "% of cells expressing CFTR") +
  theme(legend.text = element_text(size = 11) ,
        legend.position = "none",
        axis.title.y = element_blank(),
        axis.title.x = element_blank(),
        axis.text.x = element_text(size = 11,  hjust = 1))


## ============================================  ============================================
## ============================================  ============================================
##############################################################################################################
##### % of cells expressing CFTR per cluster and CFTR expression % contribution by each cluster as DOTplots:
#####################################################################################
## ============================================  ============================================
## ============================================  ============================================

CFTR_expression_perc <- read.table("CFTR_expressionPerc_byCelltype_byGenotype_table.txt", sep = '\t', header =T)
CFTR_expression_perc$genotype <- factor(CFTR_expression_perc$genotype, levels = c("nonCF","W1282X","d508"))
CFTR_expression_perc$cellType <- factor(CFTR_expression_perc$cellType,
                                        levels = c("MKI67+ basal progenitors","Early Basal",
                                                   "Basal1","Basal2","KRT14+ Basal",
                                                   "Suprabasal1" , "Suprabasal2",
                                                   "Club1", "Club2", "Club3", "Club4", "Club5",
                                                   "Goblet>ciliated", "FOXN4+ cells",
                                                   "Ciliated1", "Ciliated2", "Ciliated3", "Ciliated4", "Ciliated5",
                                                   "Ionocytes","Brush"))

CFTR_expression_perc$celltype_genotype <- paste0(CFTR_expression_perc$cellType, "_", CFTR_expression_perc$genotype)
CFTR_expression_perc$celltype_genotype <- factor(CFTR_expression_perc$celltype_genotype,levels = c("MKI67+ basal progenitors_d508","MKI67+ basal progenitors_W1282X","MKI67+ basal progenitors_nonCF",
                                                                                                   "Early Basal_d508","Early Basal_W1282X", "Early Basal_nonCF",
                                                                                                   "Basal1_d508","Basal1_W1282X","Basal1_nonCF","Basal2_d508","Basal2_W1282X","Basal2_nonCF",
                                                                                                   "KRT14+ Basal_d508","KRT14+ Basal_W1282X", "KRT14+ Basal_nonCF",
                                                                                                   "Suprabasal1_d508" ,"Suprabasal1_W1282X" ,"Suprabasal1_nonCF" ,
                                                                                                   "Suprabasal2_d508", "Suprabasal2_W1282X", "Suprabasal2_nonCF",
                                                                                                   "Club1_d508","Club1_W1282X","Club1_nonCF", "Club2_d508","Club2_W1282X", "Club2_nonCF",
                                                                                                   "Club3_d508","Club3_W1282X", "Club3_nonCF", "Club4_d508","Club4_W1282X", "Club4_nonCF",
                                                                                                   "Club5_d508","Club5_W1282X", "Club5_nonCF",
                                                                                                   "Goblet>ciliated_d508","Goblet>ciliated_W1282X","Goblet>ciliated_nonCF",
                                                                                                   "FOXN4+ cells_d508","FOXN4+ cells_W1282X", "FOXN4+ cells_nonCF",
                                                                                                   "Ciliated1_d508", "Ciliated1_W1282X","Ciliated1_nonCF",
                                                                                                   "Ciliated2_d508","Ciliated2_W1282X","Ciliated2_nonCF",
                                                                                                   "Ciliated3_d508","Ciliated3_W1282X","Ciliated3_nonCF",
                                                                                                   "Ciliated4_d508", "Ciliated4_W1282X","Ciliated4_nonCF",
                                                                                                   "Ciliated5_d508","Ciliated5_W1282X","Ciliated5_nonCF",
                                                                                                   "Ionocytes_d508","Ionocytes_W1282X", "Ionocytes_nonCF",
                                                                                                   "Brush_d508","Brush_W1282X","Brush_nonCF") )


df <- CFTR_expression_perc
# create three different gradient color scales
color_gradient1 <- colorRampPalette(c("#cce7f0", "midnightblue"))(100)
color_gradient2 <- colorRampPalette(c("#B2FFFF", "#007A7A"))(100)
color_gradient3 <- colorRampPalette(c("#FFF68F", "#FFD700"))(100)

# create a dot plot with different gradient fill colors for each annotation (aka genotype)
# size of the dot defined by percentage of cells expressing, color - by perc of total CFTR expression
plot <- ggplot(df, aes(x = celltype_genotype, y = 1)) +
  geom_point(aes(fill = CFTRcelltype_perc_expression, size = CFTRcelltype_percOfCells_expressing), shape = 21) +
  scale_size_continuous(range = c(0.5, 4.5)) +
  coord_flip() +
  scale_fill_gradientn(colours = color_gradient1) +
  labs(x = "", y = "", fill = "Fraction of total 
CFTR expression", size = "Fraction of cells
expressing CFTR") +
  theme_void() +
  theme(legend.key.height = unit(5, "mm"),
        legend.text = element_text(size = 10),
        legend.title = element_text(size = 9, face = "bold"),
        legend.position = "left",
        panel.spacing = unit(0.3, "lines"),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.text.x = element_blank())

annotation <- ggplot(df) +
  geom_bar(mapping = aes(x = celltype_genotype, y = 1, fill = genotype),
                       stat = "identity",
                       width = 1) +
  coord_flip()+
  scale_fill_manual(values = c("orange", "#53968d", "darkblue")) +
  theme_void()+
  theme(panel.spacing.x = unit(1, "mm"),
        legend.position = "none")

CFTR_box <- ggplot(raw_data_CFTR, aes(x = factor(variable), y = CFTR_sct_expression, colour = cellType)) +
  # stat_boxplot(geom = "errorbar", # Boxplot with error bars
  geom_boxplot(size = 1, outlier.size = 0.5)  +
  coord_flip() +
  theme_classic() +
  theme(# text = element_text(size = 18),
        axis.title.y = element_blank(),
        axis.title.x = element_blank(),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        legend.title = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.x = element_blank()) +
  scale_color_manual(values = Colors21celltypes)

# now put them together:
cowplot::plot_grid( plot,annotation,CFTR_box, nrow = 1, rel_widths = c(10, 0.2, 10))


##################################################################################################
############### GET SCT CFTR EXPRESSION VALUES FOR EACH CELLTYPE TO OVERLAY ON NODES #############
##################################################################################################
sct_CFTR_expression_meanCelltypeGenotype <- aggregate(raw_data_CFTR, by = list(raw_data_CFTR$variable), mean)

sct_CFTR_expression_meanCelltypeGenotype$genotype <- unlist(lapply(sct_CFTR_expression_meanCelltypeGenotype$Group.1,
                                                                    function(x) {strsplit(as.character(x), "_")[[1]][length(strsplit(as.character(x), "_")[[1]])]}))
sct_CFTR_expression_meanCelltypeGenotype$cellType <- unlist(lapply(sct_CFTR_expression_meanCelltypeGenotype$Group.1,
                                                                   function(x) {strsplit(as.character(x), "_")[[1]][1]}))


sct_CFTR_expression_meanCelltypeGenotype_forNodes <- sct_CFTR_expression_meanCelltypeGenotype[, c("CFTR_sct_expression",
                                                                                                  "cellType", "genotype")]
sct_CFTR_expression_meanCelltypeGenotype_forNodes <- reshape2::dcast(sct_CFTR_expression_meanCelltypeGenotype_forNodes,
                                                           cellType~genotype, value.var = "CFTR_sct_expression")

colnames(sct_CFTR_expression_meanCelltypeGenotype_forNodes)[1] <- "shared.name"

NodeTable_cytoscape <- read.csv("NodeTable_cytoscape_withCFTRexpression.csv")
NodeTable_meanCFTRexpression <- merge(NodeTable_cytoscape,sct_CFTR_expression_meanCelltypeGenotype_forNodes, by = "shared.name")

write.csv(NodeTable_meanCFTRexpression, "NodeTable_meanCFTRexpression_byCelltypeGenotype.csv",
          row.names = F, quote = F)


## ============================================  ============================================
## ============================================  ============================================
## ==============         DEG RESPONDERS VS NON-RESPONDERS    ===============================
## ============================================  ============================================
## ============================================  ============================================
setwd(file.path(PROJECT_DIR, "ScRNAseq_CF_data/Outputs_26NasalCFd508_W1282X_wt_Seurat3niagara"))
############## PLOT DEG up or downregulated in fsk770 or CFTRInh treatment
DEgenes_byCelltype_respVSnonresp_Fsk_CFTRInh <- read.table("DEgenes_11NasalCFd508_byCelltype_2treatments_Fsk770_Inh_resp_vs_nonresp.txt", sep = '\t', header = T)
DEgenes_byCelltype_respVSnonresp_Fsk_CFTRInh_sign <- subset(DEgenes_byCelltype_respVSnonresp_Fsk_CFTRInh, DEgenes_byCelltype_respVSnonresp_Fsk_CFTRInh$p_val_adj < 0.05)

DEgenes_all_respVSnonresp_Fsk <- read.table("MAST_out/DEgenes_MAST_labeledApr22_Nasal11CFd508_all_Fsk770_respondersVSnonresponders_.tsv")
DEgenes_all_respVSnonresp_CFTRInh <- read.table("MAST_out/DEgenes_MAST_labeledApr22_Nasal11CFd508_all_Inh_respondersVSnonresponders_.tsv")

DEgenes_all_respVSnonresp_Fsk_sign <- subset(DEgenes_all_respVSnonresp_Fsk,
                                             DEgenes_all_respVSnonresp_Fsk$p_val_adj < 0.05)
DEgenes_all_respVSnonresp_CFTRInh_sign <- subset(DEgenes_all_respVSnonresp_CFTRInh,
                                             DEgenes_all_respVSnonresp_CFTRInh$p_val_adj < 0.05)

DEgenes_all_respVSnonresp_Fsk_sign$gene <- rownames(DEgenes_all_respVSnonresp_Fsk_sign)
DEgenes_all_respVSnonresp_CFTRInh_sign$gene <- rownames(DEgenes_all_respVSnonresp_CFTRInh_sign)

##############################################################################################################################################
############ ######### ANOTHER NODE TABLE WHERE WITHIN EACH NODE (FOR EACH CELL TYPE)
############ ######### THERE ARE 2 LAYERS OF RINGCHART ANNOTATION: COMMON SIGN DEG UPREGULATED / ALL SIGN UPREG DEG
############ ######### AND COMMON SIGN DEG DOWNREGULATED / ALL SIGN DOWNREG DEG
##############################################################################################################################################

## intersection between significantly upregulated DEG with avg_logFC>0.25 between treatments:
Common_DEG_UP0.25 <- intersect(DEgenes_all_respVSnonresp_Fsk_sign$gene[DEgenes_all_respVSnonresp_Fsk_sign$avg_logFC > 0.25],
                           DEgenes_all_respVSnonresp_CFTRInh_sign$gene[DEgenes_all_respVSnonresp_CFTRInh_sign$avg_logFC > 0.25])
## intersection between significantly upregulated DEG with avg_logFC<-0.25 between treatments:
Common_DEG_DOWN0.25 <- intersect(DEgenes_all_respVSnonresp_Fsk_sign$gene[DEgenes_all_respVSnonresp_Fsk_sign$avg_logFC < -0.25],
                             DEgenes_all_respVSnonresp_CFTRInh_sign$gene[DEgenes_all_respVSnonresp_CFTRInh_sign$avg_logFC < -0.25])

n <- max(length(Common_DEG_DOWN0.25), length(Common_DEG_UP0.25))
length(Common_DEG_DOWN0.25) <- n
length(Common_DEG_UP0.25) <- n
write.table(cbind(Common_DEG_UP0.25, Common_DEG_DOWN0.25),file.path(PROJECT_DIR, "ScRNAseq_CF_data/Outputs_26NasalCFd508_W1282X_wt_Seurat3niagara/CommonDEG_twoTreatments_Fsk770_CFTRInh_logFC0.25.txt"),
            sep = '\t', quote=F, na = '')
