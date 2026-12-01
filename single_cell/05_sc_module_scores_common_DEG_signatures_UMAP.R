####################################################################################################
# 05 | Module scores (Seurat AddModuleScore) of the 'common' responder-vs-non-responder DEG signatures (UP / DOWN,
#      from 04) in the 11 CF-F508del samples, plotted on the UMAP.
# 
# Runs on         : HPC cluster (Niagara)
# Produces        : UMAPs of module scores for genes commonly up / down in responders vs non-responders
#                   (FeaturePlot_CommonDEG_<UP|DOWN>0.25signature_11NasalCFd508_subsetfrom26_labeledApr22.pdf)
# Inputs          : Nasal11CFdel508_subset_from26integratedSamples.rds = the 26-sample object from 01 subset to
#                   genotype.ident == 'CF_d508' (see the commented subset() line below; saved with saveRDS on Niagara)
#                   CommonDEG_twoTreatments_Fsk770_CFTRInh_logFC0.25.txt (from 04)
####################################################################################################

## ---- PATHS ----------------------------------------------------------------------
# Set these two folders before running. Each must contain the project sub-folders used below
# (ScRNAseq_CF_data/, RNAseq_analysis/, RNAseq_analysis_v2023/, ...). Relative paths further down
# depend on the setwd() calls, as in the original analysis.
PROJECT_DIR <- "."   # project folder on the local computer
CLUSTER_DIR <- "."   # project folder on the compute cluster (steps marked 'Niagara' / 'ON NIAGARA')
## ---- END PATHS ------------------------------------------------------------------

library(Seurat)
library(dplyr)
library(reshape2)
library(cowplot)
library(RColorBrewer)
library(wesanderson)
library(ggplot2)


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


# Nasal11CFdel508 <- subset(Nasal26Sample.integrated, subset = genotype.ident == "CF_d508" )
# print(Nasal11CFdel508@meta.data$orig.ident)

# create responders identity class in metadata and replace idents with it
# -------------------------------------------------------
#########################################################
#######  AddModuleScore- enrichment of gene sets ########
#########################################################
# -------------------------------------------------------
setwd(file.path(CLUSTER_DIR, "ScRNAseq_CF_data/Datasets_rawdata/Outputs_26NasalCFd508_W1282X_wt"))
Nasal11CFdel508 <- readRDS("Nasal11CFdel508_subset_from26integratedSamples.rds")
CommonDEG <- read.table("CommonDEG_twoTreatments_Fsk770_CFTRInh_logFC0.25.txt", sep = '\t', header = T)

up_genes <- as.character(CommonDEG$Common_DEG_UP0.25[CommonDEG$Common_DEG_UP0.25!=""])
genes.list_up <- list(up_genes)
enrich.name <- "CommonDEG_UP_logFC0.25_signature"
Nasal11CFdel508 <- AddModuleScore(Nasal11CFdel508,
                                  features = genes.list_up,
                                  pool = NULL,
                                  k = FALSE,
                                  name = enrich.name,
                                  seed = 1)

down_genes <- as.character(CommonDEG$Common_DEG_DOWN0.25[CommonDEG$Common_DEG_DOWN0.25!=""])
genes.list_down <- list(down_genes)
enrich.name <- "CommonDEG_DOWN_logFC0.25_signature"
Nasal11CFdel508 <- AddModuleScore(Nasal11CFdel508,
                                  features = genes.list_down,
                                  pool = NULL,
                                  k = FALSE,
                                  name = enrich.name,
                                  seed = 1)

####### Plot cell scores onto the UMAP embedding ########
####### (for the whole signature gene set) ##############
#########################################################
# -------------------------------------------------------

### Plot cell scores for each patient on UMAP #########
pdf("FeaturePlot_CommonDEG_UP0.25signature_11NasalCFd508_subsetfrom26_labeledApr22.pdf", width = 10, height = 10)
FeaturePlot(object = Nasal11CFdel508,
            features = "CommonDEG_UP_logFC0.25_signature1",
            cols = wes_palette("Zissou1"),
            pt.size = 0.8
)
dev.off()

pdf("FeaturePlot_CommonDEG_DOWN0.25signature_11NasalCFd508_subsetfrom26_labeledApr22.pdf",width = 10, height = 10)
FeaturePlot(object = Nasal11CFdel508,
            features = "CommonDEG_DOWN_logFC0.25_signature1",
            cols = wes_palette("Zissou1"),
            pt.size = 0.8
)
dev.off()

