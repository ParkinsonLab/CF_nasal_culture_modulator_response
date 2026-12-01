####################################################################################################
# 06b | CIBERSORTx-predicted cell-type composition of CF-F508del cultures at day 14 (early) vs day 28 (late):
#       paired Wilcoxon tests on CLR-transformed fractions, PERMANOVA (vegan::adonis2, Bray-Curtis) and
#       dispersion check (vegan::betadisper).
# 
# Runs on         : local computer
# Produces        : Statistics for the early (day 14) vs late (day 28) difference in predicted cell-type composition;
#                   Methods 'Statistical tests to identify differences in cell compositions'.
# Inputs          : CIBERSORTx_Job42_Adjusted_predictedFractions_106bulkSamples_ref26scNasal_14Celltypes_*.txt
# Note            : the script installs the R package Tjazi from GitHub (remotes::install_github(...));
#                   skip that line if Tjazi is already installed.
####################################################################################################

## ---- PATHS ----------------------------------------------------------------------
# Set these two folders before running. Each must contain the project sub-folders used below
# (ScRNAseq_CF_data/, RNAseq_analysis/, RNAseq_analysis_v2023/, ...). Relative paths further down
# depend on the setwd() calls, as in the original analysis.
PROJECT_DIR <- "."   # project folder on the local computer
CLUSTER_DIR <- "."   # project folder on the compute cluster (steps marked 'Niagara' / 'ON NIAGARA')
## ---- END PATHS ------------------------------------------------------------------

library(compositions)

##############################################################################
###### CIBERSORT-derived cell type compositions compared day14 vs day28 ######
##############################################################################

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
# EstimatedCellFractions_Cibersort_rankedByTreatment <- merge(EstimatedCellFractions_Cibersort, TreatResponse_jun22_melted,
#                                                             by = c("ShortSampleName", "Day"))

### fix name for CF0571C:
EstimatedCellFractions_Cibersort_melt$ShortSampleName[
  EstimatedCellFractions_Cibersort_melt$ShortSampleName == "CF0571C"
] <- "CF057N1C"

EstimatedCellFractions_Cibersort_melt <- subset(EstimatedCellFractions_Cibersort_melt,
                                                EstimatedCellFractions_Cibersort_melt$ShortSampleName != "CF101N1R_not_cultured_S12_merged")

EstimatedCellFractions_Cibersort_melt$day <- "late"
EstimatedCellFractions_Cibersort_melt$day[grep('_13_|_14_|_15_|_16_', EstimatedCellFractions_Cibersort_melt$Sample)] <- "early"


CellFractions_d508_early <- EstimatedCellFractions_Cibersort_melt[which(EstimatedCellFractions_Cibersort_melt$day == "early" &
                                                                          EstimatedCellFractions_Cibersort_melt$Status == "CF_d508"),
                                                                  c("Celltype", "Fraction","ShortSampleName")]
CellFractions_d508_early_mat <- acast(CellFractions_d508_early,
                                      ShortSampleName ~ Celltype,
                                      value.var = "Fraction")

CellFractions_d508_late <- EstimatedCellFractions_Cibersort_melt[which(EstimatedCellFractions_Cibersort_melt$day == "late" &
                                                                          EstimatedCellFractions_Cibersort_melt$Status == "CF_d508"),
                                                                  c("Celltype", "Fraction","ShortSampleName")]

CellFractions_d508_late_mat <- acast(CellFractions_d508_late,
                                      ShortSampleName ~ Celltype,
                                      value.var = "Fraction")

# Apply the CLR Transformation
# Impute zeroes and perform a centered log-ratio (CLR) transformation
# Description of crl_lite function:
# Microbiome data is compositional.
# When compositional data is examined using non-compositional methods, many problems arise.
# Performing a centered log-ratio transformation is a reasonable way to address these problems reasonably well.
# A major problem with this approach is that microbiome data typically contains lots of zeroes and the
# logarithm of zero is undefined. Here, we implemented a few methods discussed by Lubbe et al. 2021 to replace zeroes
# with non-zero values in such a way that the structure of the data remains reasonably well preserved.
# Some of these methods (namely 'logunif' and 'runif') involve imputing small values between 0 and the lowest non-zero value in the dataset. For these methods, we have implemented a resampling approach in order to stabilize the inter-run variability. See method for more information.

remotes::install_github("thomazbastiaanssen/Tjazi")
library(Tjazi)


clr_lite_day14 <- clr_lite(CellFractions_d508_early_mat, samples_are = "rows", method = "unif", replicates = 1000)
clr_lite_day28 <- clr_lite(CellFractions_d508_late_mat, samples_are = "rows", method = "unif", replicates = 1000)

#  add pseuodcount to adjust for many zeroes in the data
pseudocount <- 1e-05
clr_transformed_day14 <- clr(as.matrix(CellFractions_d508_early_mat) + pseudocount)
clr_transformed_day28 <- clr(as.matrix(CellFractions_d508_late_mat) + pseudocount)

clr_day14 <- clr(as.matrix(CellFractions_d508_early_mat))
clr_day28 <- clr(as.matrix(CellFractions_d508_late_mat))


# Since samples are paired, using a paired test such as the Wilcoxon signed-rank test on the clr-transformed data
wilcox_results_crl <- vector("list", ncol(CellFractions_d508_early_mat))
names(wilcox_results_crl) <- colnames(CellFractions_d508_early_mat)
for (i in 1:ncol(CellFractions_d508_early_mat)) {
  wilcox_results_crl[[i]] <- wilcox.test(clr_day14[,i], clr_day28[,i], paired = TRUE)
}

# Adjust for Multiple Comparisons
p_values <- sapply(wilcox_results_crl, function(x) x$p.value)
p_adjusted_crl <- p.adjust(p_values, method = "BH")
names(p_adjusted_crl) <- colnames(CellFractions_d508_early_mat)


### visualize
data_combined <- data.frame(
  Day14 = clr_day14,
  Day28 = clr_day28
)

data_long <- pivot_longer(data_combined,
                          cols = everything(),
                          names_to = "Time",
                          values_to = "Proportion",
                          names_prefix = "Day")

data_long$Time <- unlist(lapply(data_long$Time, function(x) strsplit(x, "\\.")[[1]][1]))
data_long$Time <- paste0("Day",data_long$Time)
data_long$Cell_Type <- rep(colnames(clr_day14),  70)  # Adjust depending on your dataset size
data_long$P.adjusted <- rep(p_adjusted_crl, 70)  # Repeat each p-value for corresponding samples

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


p_labels <- sapply(p_adjusted_crl, function(p) {
  ifelse(p < 0.05, paste("p =",signif(p,1)), "ns")
})


data_long$p_labels <- rep(p_labels,70)

ggplot(data_long, aes(x = Cell_Type, y = Proportion, fill = Cell_Type, color = Time)) +
  geom_boxplot(position = position_dodge(width = 0.9), outlier.size = 0.8, outlier.alpha = 0.8) +
  stat_summary(aes(label = ..p_labels..), geom = "text", fun = mean, color="black", size = 4,
               vjust = -9,  position = position_dodge(width = .9)) +
  theme_bw() +
  scale_fill_manual(values = rep(Colors21celltypes_forCibersort, 2)) +
  scale_color_manual(values = c("Day14" = "black", "Day28" = "#a8035b")) +
  labs(title = "Comparison of Cell Type Proportions",
       y = "Centered Log-Ratio Transformed proportion 
with zeroes imputed") +
  theme(axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        legend.text = element_text(size=12),
        legend.title = element_blank(),
        axis.text.y = element_text(size=13),
        axis.title.y = element_text(size=15),
        axis.ticks.x =  element_blank())


CellFractions_d508_early_mat_df <- as.data.frame(CellFractions_d508_early_mat)
CellFractions_d508_early_mat_df$Group = "Day14"
CellFractions_d508_late_mat_df <- as.data.frame(CellFractions_d508_late_mat)
CellFractions_d508_late_mat_df$Group = "Day28"
CellFractions_2timepoints <- rbind(CellFractions_d508_early_mat_df,CellFractions_d508_late_mat_df)
CellFractions_2timepoints$Group <- factor(CellFractions_2timepoints$Group)  # Ensure group is a factor

# Run PERMANOVA using the adonis function
# get distance (dissimilarity) matrix
CellFractions_2timepoints_dist <- vegan::vegdist(as.matrix(CellFractions_2timepoints[, -which(colnames(CellFractions_2timepoints) == "Group")]))
CellFractions_2timepoints_dist_permanova <- adonis2(CellFractions_2timepoints_dist ~ Group,
                    data=CellFractions_2timepoints,permutations = 999, method = "bray")
CellFractions_2timepoints_dist_permanova
#           Df SumOfSqs      R2      F Pr(>F)
# Group     1   0.8775 0.10638 8.0946  0.001 ***
# Residual 68   7.3718 0.89362
# Total    69   8.2493 1.00000

# Culture stage doees play a role in the overall cell type distribution

dispersion_day <- vegan::betadisper(CellFractions_2timepoints_dist,
                                    group=CellFractions_2timepoints$Group)

# betadisper is a multivariate analogue of Levene's test for homogeneity of variances.
# Non-euclidean distances between objects and group centres (centroids or medians) are handled by reducing the original distances to PCs.
# This procedure has latterly been used as a means of assessing beta diversity.
# Permutation test for homogeneity of multivariate dispersions (Check that variance homogeneity assumptions hold (to ensure the reliability of the results)) :

# TukeyHSD on distances (betadisper)
TukeyHSD(dispersion_day) # p=0.6309219
boxplot(dispersion_day)
# Permutation test for homogeneity of multivariate dispersions
test_cultureStage <- vegan::permutest(dispersion_day) # p=0.625

## plot:
dispersion_day_dist_df <- as.data.frame(dispersion_day$distances)
dispersion_day_dist_df$ShortSampleName <- rownames(dispersion_day_dist_df)
dispersion_day_dist_df$Stage <- CellFractions_2timepoints$Group


ggplot(dispersion_day_dist_df, aes(x=Stage, y=dispersion_day$distances)) +
  geom_boxplot(aes(fill = factor(Stage))) +
  labs(y = "Distance to centroid", x = "") +
  scale_fill_manual(values = c("darkred","black")) +
  theme_classic() +
  #ylim(0,1.1) +
  theme(#legend.position = "none",
    legend.text = element_text(size = 15),
    axis.ticks.x = element_blank(),
    axis.title.y = element_text(size =16),
    axis.text.y = element_text(size =15),
    legend.title = element_blank(),
    axis.title.x = element_blank(),
    axis.text.x = element_blank())


