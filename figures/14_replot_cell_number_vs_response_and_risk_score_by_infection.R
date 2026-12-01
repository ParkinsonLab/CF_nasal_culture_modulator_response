####################################################################################################
# 14 | Re-plots from summary data tables (Nov 2024): (a) AI-generated mean cell number (ZO-1 images)
#      vs CFTR function after ETI, with Spearman correlation; (b) 30-gene risk module score in PAO-infected vs
#      non-infected donors after ROUT outlier removal.
# 
# Runs on         : local computer
# Inputs          : 'Figure 5 Cell count data.xlsx', 'chronic PAO-_+risk module outliers excluded.prism Data 1.xlsx'
####################################################################################################

## ---- PATHS ----------------------------------------------------------------------
# Set these two folders before running. Each must contain the project sub-folders used below
# (ScRNAseq_CF_data/, RNAseq_analysis/, RNAseq_analysis_v2023/, ...). Relative paths further down
# depend on the setwd() calls, as in the original analysis.
PROJECT_DIR <- "."   # project folder on the local computer
CLUSTER_DIR <- "."   # project folder on the compute cluster (steps marked 'Niagara' / 'ON NIAGARA')
## ---- END PATHS ------------------------------------------------------------------

library(ggplot2)
library(dplyr)


setwd(file.path(PROJECT_DIR, "ScRNAseq_CF_data/Outputs_26NasalCFd508_W1282X_wt_Seurat3niagara/Plots/Figures_paper/FinalSet_figures_Irina_Aug2024/Tarini_images_blank_panels/"))

figure5F_data <-
  readxl::read_xlsx(file.path(PROJECT_DIR, "ScRNAseq_CF_data/Outputs_26NasalCFd508_W1282X_wt_Seurat3niagara/Plots/Figures_paper/FinalSet_figures_Irina_Aug2024/Tarini_images_blank_panels/Figure 5 Cell count data.xlsx"))

colnames(figure5F_data)[2:3] <- c("AIgenerated_mean_cell_number", "Fsk")

# reverse values from negative to positive - the lower the value, the better is response:
figure5F_data$Fsk_rev <- -figure5F_data$Fsk

Fig_5F <- ggpubr::ggscatter(figure5F_data,
                  x="AIgenerated_mean_cell_number", y="Fsk_rev",
                  add = "reg.line", # add.params = list(color = "darkred", fill = "gray84"),
                  conf.int = F,
                  color = "black", palette = "lancet") +
  ggpubr::stat_cor( method = "spearman") +
  ggpubr::theme_classic2() +
  scale_y_continuous(breaks = c(0,2,4,6,8,10,12)) +
  labs(y = "CFTR-mediated chloride
       transport in response
       to TRIKAFTA", x = "AI-generated mean cell number") +
  theme(axis.title = element_text(size=17),
        axis.text = element_text(size=13),
        strip.text = element_text(size=15),
        legend.position = "none")

pdf("Figure5F_AIgenCellNumber_vs_response_reversed.pdf",width=6,height = 5)
Fig_5F
dev.off()

Figure6_preRout <-
  readxl::read_xlsx(file.path(PROJECT_DIR, "ScRNAseq_CF_data/Outputs_26NasalCFd508_W1282X_wt_Seurat3niagara/Plots/Figures_paper/FinalSet_figures_Irina_Aug2024/Tarini_images_blank_panels/chronic PAO-_+risk module outliers excluded.prism Data 1.xlsx"))

Figure6_preRout_subset <- Figure6_preRout[,c("Sample", "PreRout_4geneRisk_noPAO",
                                             "PreRout_4geneRisk_PAO", "PreRout_30riskGene_noPAO", "PreRout_30riskGene_PAO")]
Figure6_preRout_subset_melt <- Figure6_preRout_subset %>%
  reshape2::melt(id="Sample") %>%
  mutate(ModuleScore = value,
         PAO = unlist(lapply(variable, function(x)strsplit(as.character(x), "_")[[1]][3])),
         RiskGenes = unlist(lapply(variable, function(x) strsplit(as.character(x), "_")[[1]][2])))


Figure6_preRout_plots <-  ggplot(Figure6_preRout_subset_melt,
                                 aes(x = factor(PAO),
                                    y = ModuleScore)) +
  geom_boxplot(aes(fill = factor(PAO)), na.rm = T, outlier.size = 0.8, outlier.colour = "black") +
  facet_grid(~ RiskGenes) +
  labs(y = "Module score of risk genes", x = "Sample") +
  scale_fill_manual(values = c("white","salmon")) +
  theme_classic() +
  # ylim(0,1.1) +
  theme(#legend.position = "none",
    axis.ticks = element_blank(),
    axis.title.y = element_text(size =16),
    axis.text.y = element_text(size =16),
    legend.title = element_blank(),
    axis.title.x = element_blank(),
    axis.text.x = element_blank())

pdf("Figure6E_RiskModule_preRout_woOutliers_vs_PAOstatus.pdf",width=5,height = 4)
Figure6_preRout_plots
dev.off()

