library(Matrix)
library(colocboost)
library(dplyr)
library(tidyr)
library(scales)
library(stringr)
library(ggplot2)
library(here)

#Paths for input files and results directory
data_dir    <- here("data", "GTEx_RPSA_eQTL")
results_dir <- here("results", "colocBoost_Outputs")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

#Remove covariate effects from gene expression and genotype matrix
#Described in https://stephenslab.github.io/susieR/articles/finemapping.html#a-note-on-covariate-adjustment
remove.covariate.effects <- function (X, Z, y) {
  if (any(Z[,1]!=1)) Z = cbind(1, Z)
  A   <- forceSymmetric(crossprod(Z))
  SZy <- as.vector(solve(A,c(y %*% Z)))
  SZX <- as.matrix(solve(A,t(Z) %*% X))
  y <- y - c(Z %*% SZy)
  X <- X - Z %*% SZX
  return(list(X = X,y = y,SZy = SZy,SZX = SZX))
}


#Read in Table that contains filenames of eQTL sum_stats from all tissues to be mapped
Tissue_Metadata_path <- file.path(data_dir, "Tissue_COV_PLINK.txt")
Tissue_Metadata <- read.csv(Tissue_Metadata_path,
                            sep="\t",
                            header=TRUE)

#load in paths for expression, covariates, and genotype matrix
# Directory with expression vectors
expr_dir  <- file.path(data_dir, "RPSA_Expression")
cov_dir   <- file.path(data_dir, "GTEx_Analysis_v8_eQTL_covariates")
PLINK_dir <- file.path(data_dir, "GTEx_PLINK_files_for_RPSA")

#Loop through each tissue and perform covariate correction on the expression vectors and genotype matrices
#Create an empty list for the corrected genotype matrices and the corrected expression vectors
X <- list()
Y <- list()

for(i in 1:nrow(Tissue_Metadata)) {
  
  #load in normalized Expression Data
  expr_file <- file.path(expr_dir, Tissue_Metadata$Exp_Data[i])
  Exp_Y <- read.csv(expr_file,
                    sep="\t",
                    header = FALSE)
  
  #remove extraneous columns
  Exp_Y <- subset(Exp_Y, select = -c(V1,V2, V3, V4))
  Exp_Y_list <- as.double(Exp_Y[1,])
  
  #load in Covariates
  cov_file <- file.path(cov_dir, Tissue_Metadata$Cov_Data[i])
  Cov <- read.csv(cov_file,
                  sep="\t",
                  header = TRUE)
  
  #remove extraneous columns and turn Cov into matrix, and transpose
  Cov <- subset(Cov, select = -c(ID))
  Cov <- as.matrix(Cov)
  Cov <- t(Cov)
  
  #read in genotype matrix for tissue
  genotype_file <- file.path(PLINK_dir, Tissue_Metadata$PLINK_File[i])
  GENOMAT <- read.csv(genotype_file,
                      sep="\t",
                      header=TRUE)
  
  #remove duplicated pos from the genotype matrix
  GENOMAT_dedup <- GENOMAT[!duplicated(GENOMAT$POS), ]
  
  #set rownames equal to positions
  rownames(GENOMAT_dedup) <- GENOMAT_dedup$POS
  
  #remove extraneous columns
  GENOMAT_dedup_cut <- subset(GENOMAT_dedup, select = -c(CHR,SNP, X.C.M, POS, COUNTED, ALT))
  
  #transpose to an N (individual) by P (position) matrix
  GENOMAT_transposed <- t(GENOMAT_dedup_cut)
  
  #scale NxP genotype matrix
  GENOMAT_transposed_scaled <- scale(GENOMAT_transposed , center = TRUE, scale = TRUE)
  
  #remove columns with NA as these harbor no variants in the given population
  GENOMAT_transposed_scaled_cut <- GENOMAT_transposed_scaled[ , colSums(is.na(GENOMAT_transposed_scaled))==0]
  
  #remove covariates from y and genotype matrix
  out = remove.covariate.effects(GENOMAT_transposed_scaled_cut, Cov, Exp_Y_list)
  
  #place corrected expression vector and genotype matrix in the appropriate list
  X[[i]] <- out$X
  Y[[i]] <- out$y
  
}

res <- colocboost(X = X, Y = Y)

#Export CoS summary, replacing Y labels with tissue names
#Export coeff for each position in CoS in tissues in which CoS was identified
res_summary <- res$cos_summary

split_semicolon <- function(x) {
  if (is.na(x) || x == "") {
    return(character(0))
  }
  str_split(x, ";")[[1]] |>
    str_trim() |>
    (\(v) v[nzchar(v)])()
}

split_numeric_semicolon <- function(x) {
  vals <- split_semicolon(x)
  if (length(vals) == 0) {
    return(numeric(0))
  }
  as.numeric(vals)
}

tissue_labels <- str_remove(Tissue_Metadata$Exp_Data, "\\.txt$")

y_to_tissue <- function(y_label) {
  y_num <- suppressWarnings(as.integer(str_remove(y_label, "^Y")))
  if (is.na(y_num) || y_num < 1 || y_num > length(tissue_labels)) {
    return(y_label)
  }
  tissue_labels[y_num]
}

res_summary_export <- res_summary
res_summary_export$colocalized_outcomes <- vapply(
  res_summary$colocalized_outcomes,
  function(x) {
    y_vals <- split_semicolon(x)
    mapped <- vapply(y_vals, y_to_tissue, character(1))
    paste(mapped, collapse = "; ")
  },
  character(1)
)

write.csv(res_summary_export, file.path(results_dir, "res.csv"), row.names = FALSE)

coef_export_dir <- file.path(results_dir, "colocboost_coef_exports")
dir.create(coef_export_dir, showWarnings = FALSE)

build_rank_mapping <- function(index_str, variable_str) {
  idx <- sort(unique(split_numeric_semicolon(index_str)))
  vars <- sort(unique(split_numeric_semicolon(variable_str)))
  n <- min(length(idx), length(vars))
  if (n == 0) {
    return(data.frame(index = numeric(0), variable = numeric(0)))
  }
  data.frame(index = idx[seq_len(n)], variable = vars[seq_len(n)])
}

coef_names <- names(res$data_info$coef)
if (is.null(coef_names) || any(coef_names == "")) {
  coef_names <- paste0("Y", seq_along(res$data_info$coef))
}

for (y_name in coef_names) {
  has_y <- vapply(
    res_summary$colocalized_outcomes,
    function(x) y_name %in% split_semicolon(x),
    logical(1)
  )
  
  y_rows <- res_summary[has_y, , drop = FALSE]
  y_map <- do.call(
    rbind,
    lapply(seq_len(nrow(y_rows)), function(i) {
      build_rank_mapping(y_rows$colocalized_index[i], y_rows$colocalized_variables[i])
    })
  )
  
  if (is.null(y_map) || nrow(y_map) == 0) {
    empty_df <- data.frame(matrix(numeric(0), ncol = 1))
    colnames(empty_df) <- y_name
    write.csv(
      empty_df,
      file.path(coef_export_dir, paste0(y_name, "_colocalized.csv")),
      row.names = TRUE
    )
    next
  }
  
  y_map <- y_map |>
    arrange(index, variable) |>
    distinct(index, .keep_all = TRUE)
  
  coef_vec <- res$data_info$coef[[y_name]]
  if (is.null(coef_vec)) {
    next
  }
  
  valid_idx <- y_map$index[y_map$index >= 1 & y_map$index <= length(coef_vec)]
  y_map <- y_map[y_map$index %in% valid_idx, , drop = FALSE]
  
  if (nrow(y_map) == 0) {
    empty_df <- data.frame(matrix(numeric(0), ncol = 1))
    colnames(empty_df) <- y_name
    write.csv(
      empty_df,
      file.path(coef_export_dir, paste0(y_name, "_colocalized.csv")),
      row.names = TRUE
    )
    next
  }
  
  y_vals <- coef_vec[y_map$index]
  export_df <- data.frame(y_vals)
  colnames(export_df) <- y_name
  rownames(export_df) <- make.unique(as.character(y_map$variable))
  
  write.csv(
    export_df,
    file.path(coef_export_dir, paste0(y_name, "_colocalized.csv")),
    row.names = TRUE
  )
}



#plot logP vs pos for each tissue
pdf(file.path(results_dir, "ColocBoost_Default_param_tissue_by_tissue_logP_vs_pos.pdf"), width = 8.5, height = 11)
colocboost_plot(res, plot_cols = 2,
                cos_color = c("#94005D","#29A1D8","#008845"))
dev.off()

#plot coefficient vs pos for each tissue
pdf(file.path(results_dir, "ColocBoost_Default_param_tissue_by_tissue_coeff_vs_pos.pdf"), width = 8.5, height = 11)
colocboost_plot(res, plot_cols = 2, y = "coef",
                cos_color = c("#94005D","#29A1D8","#008845"))
dev.off()


#plot zoomed in window VCP vs Pos focusing on window chr3:39360000-39450000

#isolate CS1, CS2 and CS3
res_summary <- res$cos_summary

#extract position vectors for CoS1, 2, 3
pos_row1 <- str_split(res_summary$colocalized_variables[1], ";")[[1]] |>
  str_trim() |>
  as.numeric()

pos_row2 <- str_split(res_summary$colocalized_variables[2], ";")[[1]] |>
  str_trim() |>
  as.numeric()

pos_row3 <- str_split(res_summary$colocalized_variables[3], ";")[[1]] |>
  str_trim() |>
  as.numeric()

#extract VCP vs POS from data
vcp_to_plot <- as.data.frame(res$vcp)
vcp_to_plot$POS <- as.numeric(rownames(vcp_to_plot))
colnames(vcp_to_plot) <- c("VCP", "POS")

#define plotting window
xmin <- 39360000
xmax <- 39450000
ticks <- seq(xmin, xmax, length.out = 4)

#prepare data for plotting (color assignment + layering order)
plot_data <- vcp_to_plot %>%
  filter(POS >= xmin, POS <= xmax) %>%
  mutate(
    color_group = case_when(
      POS %in% pos_row1 ~ "row1",
      POS %in% pos_row2 ~ "row2",
      POS %in% pos_row3 ~ "row3",
      TRUE ~ "other"
    ),
    color_group = factor(
      color_group,
      levels = c("other", "row3", "row2", "row1")
    )
  ) %>%
  arrange(color_group)

#plot
VCP_vs_pos <- ggplot(plot_data, aes(x = POS, y = VCP, color = color_group)) +
  geom_point(size = 2.0) +
  geom_vline(
    xintercept = c(39406709, 39426255),
    color = "red",
    linetype = "dashed",
    linewidth = 0.8
  ) +
  coord_cartesian(xlim = c(xmin, xmax)) +
  scale_x_continuous(
    breaks = ticks,
    labels = scales::comma
  ) +
  scale_color_manual(
    values = c(
      row1  = "#94005D",
      row2  = "#29A1D8",
      row3  = "#008845",
      other = "grey70"
    )
  ) +
  theme_classic() +
  theme(legend.position = "none")

ggsave(
  file.path(results_dir, "ColocBoost_Default_param_VCP_vs_pos.pdf"),
  plot = VCP_vs_pos,
  width = 7,
  height = 3,
  units = "in"
)


