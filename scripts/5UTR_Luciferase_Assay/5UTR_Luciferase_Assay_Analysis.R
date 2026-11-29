library(ggplot2)
library(ggpubr)
library(tidyr)
library(dplyr)
library(here)

#Paths for input files and results directory
data_dir    <- here("data", "5UTR_Luc_Assay_Counts")
results_dir <- here("results", "5UTR_Luc_Assay_Results")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

#read in raw Renilla luciferase counts
Renilla_raw_counts <- read.csv(file.path(data_dir, "Renilla_Raw_Luciferase_Signals.txt"),
                               sep="\t",
                               row.names = "Construct",
                               header = TRUE)

#read in raw Firefly luciferase counts
Firefly_raw_counts <- read.csv(file.path(data_dir, "Firefly_Raw_Luciferase_Signals.txt"),
                               sep="\t",
                               row.names = "Construct",
                               header = TRUE)

#divide Renilla to Firefly counts
RN_FL_counts <- Renilla_raw_counts / Firefly_raw_counts

#average technical replicates
#Technical_replicates are columns 1-3, 4-6, and 7-9
RN_FL_avg_1_3 <- rowMeans(RN_FL_counts[, 1:3])
RN_FL_avg_4_6 <- rowMeans(RN_FL_counts[, 4:6])
RN_FL_avg_7_9 <- rowMeans(RN_FL_counts[, 7:9])

# Combine into a new dataframe
RN_FL_avg <- data.frame(
  Rep_1 = RN_FL_avg_1_3,
  Rep_2 = RN_FL_avg_4_6,
  Rep_3 = RN_FL_avg_7_9
)

#Pairwise t-test with bonferroni adjusted p values
RN_FL_avg$group <- rownames(RN_FL_avg)
RN_FL_avg_long <- RN_FL_avg %>%
  pivot_longer(cols = -group, names_to = "replicate", values_to = "value")

Pairwise_comparisons <- pairwise.t.test(RN_FL_avg_long$value, RN_FL_avg_long$group, p.adjust.method = "bonferroni")


#Plot Luciferase assay results as a barplot
#re-order the condition
RN_FL_avg_long$group <- factor(RN_FL_avg_long$group, levels=c("Wreck_Both_ATG", "Wreck_2nd_ATG", "Wreck_1st_ATG",
                                                              "Var_5UTR", "Missense_ATG",  "WT_5UTR"))

#re-order the condition
RN_FL_avg_long$group <- factor(RN_FL_avg_long$group, levels=c( "WT_5UTR","Missense_ATG", "Var_5UTR", "Wreck_1st_ATG","Wreck_2nd_ATG", "Wreck_Both_ATG"))

RN_FL_barplot <- ggbarplot(RN_FL_avg_long, x = "group", y = "value", 
                           add = c("mean_se", "jitter"),
                           fill = "group", palette = c("#CECECE", "#CC99CC", "#59A89C", "#F0C571", "#C1272D", "#003399"),
                           position = position_dodge(0.8))

ggsave(file.path(results_dir, "RN_FL_Barplot.pdf"), plot = RN_FL_barplot, width = 6, height = 4)