# ==============================================================================
# Title: Multi-Omics Bladder Cancer Immunotherapy Stratification Pipeline
# Description: Clean, reproducible R pipeline generating Figures 1-5 and tables.
# Environment: R (>= 4.2), Windows (project_dir <- Sys.getenv("UC_APM_DIR", unset = getwd()) setwd(project_dir)bladder cancer)
# Tip: Press Ctrl + Shift + O in RStudio to view the navigable section outline.
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. Global Setup & Package Loading
# ------------------------------------------------------------------------------
project_dir <- Sys.getenv("UC_APM_DIR", unset = getwd())
setwd(project_dir)

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(maftools)
  library(ggpubr)
  library(survival)
  library(survminer)
  library(ggrepel)
  library(xgboost)
  library(SHAPforxgboost)
  library(cowplot)
  library(magick)
})


# ==============================================================================
# MODULE 1: TCGA-BLCA Discovery Cohort (Fig 1A, Fig 1B, Fig 2A, Fig 1 Combined)
# ==============================================================================
cat("\n>>> Running Module 1: TCGA-BLCA Discovery Cohort...\n")

# 1.1 Load UCSC Xena & Pan-Cancer Immune Landscape datasets
surv <- read_tsv("TCGA-BLCA.survival.tsv.gz", show_col_types = FALSE)
mut  <- read_tsv("TCGA-BLCA.somaticmutation_wxs.tsv.gz", show_col_types = FALSE)
expr <- read_tsv("TCGA-BLCA.star_tpm.tsv.gz", show_col_types = FALSE)
neo  <- read_tsv("TCGA_pMHC_SNV_sampleSummary_MC3_v0.2.8.CONTROLLED_170404.tsv", show_col_types = FALSE)
cib  <- read_tsv("TCGA.Kallisto.fullIDs.cibersort.relative.tsv", show_col_types = FALSE)

# 1.2 Compute 7-gene MHC Class I APM Score
# Ensembl IDs: HLA-A, HLA-B, HLA-C, B2M, TAP1, TAP2, TAPBP
apm_ids <- c(
  "ENSG00000206503", "ENSG00000234745", "ENSG00000204525",
  "ENSG00000166710", "ENSG00000168394", "ENSG00000204267", "ENSG00000231925"
)

apm_df <- expr %>%
  mutate(ensg_clean = str_remove(Ensembl_ID, "\\..*")) %>%
  filter(ensg_clean %in% apm_ids) %>%
  select(-Ensembl_ID, -ensg_clean) %>%
  summarise(across(everything(), mean, na.rm = TRUE)) %>%
  pivot_longer(everything(), names_to = "sample_expr", values_to = "APM_score") %>%
  filter(str_sub(sample_expr, 14, 15) == "01") %>%  # Retain primary tumors ("01")
  mutate(patient_id = str_sub(sample_expr, 1, 12)) %>%
  distinct(patient_id, .keep_all = TRUE)

# 1.3 Process Neoantigen Load, CIBERSORT CD8+ T Cells, and Overall Survival
neo_df <- neo %>%
  mutate(patient_id = str_sub(barcode, 1, 12)) %>%
  select(patient_id, Neoantigen = numberOfBindingExpressedPMHC) %>%
  distinct(patient_id, .keep_all = TRUE)

cib_df <- cib %>%
  filter(CancerType == "BLCA") %>%
  mutate(
    sample_clean = str_replace_all(SampleID, "\\.", "-"),
    patient_id   = str_sub(sample_clean, 1, 12)
  ) %>%
  filter(str_sub(sample_clean, 14, 15) == "01") %>%
  select(patient_id, CD8_T = T.cells.CD8) %>%
  distinct(patient_id, .keep_all = TRUE)

surv_df <- surv %>%
  mutate(patient_id = `_PATIENT`) %>%
  select(patient_id, OS, OS.time) %>%
  filter(!is.na(OS), !is.na(OS.time), OS.time > 0) %>%
  distinct(patient_id, .keep_all = TRUE)

# 1.4 Merge & Stratify into 4 Neoantigen x APM Subgroups (n = 398)
merged_df <- apm_df %>%
  inner_join(neo_df, by = "patient_id") %>%
  inner_join(cib_df, by = "patient_id") %>%
  inner_join(surv_df, by = "patient_id") %>%
  mutate(
    Neo_group = ifelse(Neoantigen >= median(Neoantigen, na.rm = TRUE), "High Neo", "Low Neo"),
    APM_group = ifelse(APM_score  >= median(APM_score,  na.rm = TRUE), "High APM", "Low APM"),
    Group = factor(
      paste(Neo_group, APM_group, sep = " + "),
      levels = c("High Neo + High APM", "High Neo + Low APM", "Low Neo + High APM", "Low Neo + Low APM")
    ),
    OS_years = OS.time / 365.25
  )

cat("Merged TCGA-BLCA patients:", nrow(merged_df), "\n")
print(table(merged_df$Group))

# 1.5 Generate Fig 1A: Somatic Mutation Oncoplot (Top 15 Genes)
maf_df <- mut %>%
  mutate(
    eff_main = str_remove(effect, ";.*"),
    Variant_Classification = case_when(
      str_detect(eff_main, "missense") ~ "Missense_Mutation",
      str_detect(eff_main, "stop_gained|nonsense") ~ "Nonsense_Mutation",
      str_detect(eff_main, "frameshift") & nchar(ref) > nchar(alt) ~ "Frame_Shift_Del",
      str_detect(eff_main, "frameshift") ~ "Frame_Shift_Ins",
      str_detect(eff_main, "splice") ~ "Splice_Site",
      str_detect(eff_main, "inframe_deletion") ~ "In_Frame_Del",
      str_detect(eff_main, "inframe_insertion") ~ "In_Frame_Ins",
      str_detect(eff_main, "synonymous|silent") ~ "Silent",
      TRUE ~ "Missense_Mutation"
    ),
    Variant_Type = case_when(
      nchar(ref) == 1 & nchar(alt) == 1 ~ "SNP",
      nchar(ref) > nchar(alt) ~ "DEL",
      TRUE ~ "INS"
    )
  ) %>%
  transmute(
    Hugo_Symbol = gene,
    Chromosome = chrom,
    Start_Position = start,
    End_Position = end,
    Reference_Allele = ref,
    Tumor_Seq_Allele2 = alt,
    Variant_Classification = Variant_Classification,
    Variant_Type = Variant_Type,
    Tumor_Sample_Barcode = sample
  )

blca_maf <- read.maf(maf = maf_df, verbose = FALSE)

png("Fig1A_Oncoplot.png", width = 2600, height = 2000, res = 300)
oncoplot(
  maf = blca_maf,
  top = 15,
  fontSize = 0.85,
  titleText = "Top 15 Mutated Genes in TCGA-BLCA (Neoantigen Source Landscape)"
)
dev.off()

# 1.6 Generate Fig 1B: CD8+ T-Cell Infiltration Boxplot
p1b_final <- ggboxplot(
  merged_df, x = "Group", y = "CD8_T",
  color = "Group", palette = "jco", add = "jitter",
  xlab = "", ylab = "CD8+ T Cell Infiltration (CIBERSORT)",
  title = "Neoantigen Load × APM Presentation vs. CD8+ T Infiltration\n(TCGA-BLCA)"
) +
  stat_compare_means(method = "kruskal.test", label.y = 0.56) +
  stat_compare_means(
    comparisons = list(
      c("High Neo + High APM", "High Neo + Low APM"),
      c("High Neo + High APM", "Low Neo + Low APM")
    ),
    method = "wilcox.test"
  ) +
  ylim(0, 0.60) +
  theme(
    plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
    axis.text.x = element_text(angle = 20, hjust = 1),
    legend.position = "none",
    plot.margin = margin(t = 15, r = 15, b = 15, l = 30)
  )

ggsave("Fig1B_Neo_APM_CD8.png", p1b_final, width = 8, height = 6, dpi = 300)

# 1.7 Combine Fig 1 (A + B)
p1a <- ggdraw() + draw_image("Fig1A_Oncoplot.png")
p1b <- ggdraw() + draw_image("Fig1B_Neo_APM_CD8.png")

fig1_combined <- plot_grid(
  p1a, p1b,
  ncol = 2,
  labels = c("A", "B"),
  label_size = 18,
  label_fontface = "bold",
  rel_widths = c(1.35, 1)
)
ggsave("Fig1_Combined.png", fig1_combined, width = 14, height = 6, dpi = 300, bg = "white")

# 1.8 Generate Fig 2A: Kaplan-Meier Overall Survival in TCGA-BLCA
fit_tcga <- survfit(Surv(OS_years, OS) ~ Group, data = merged_df)
p2a_final <- ggsurvplot(
  fit_tcga, data = merged_df,
  pval = TRUE, pval.coord = c(0.5, 0.15),
  risk.table = TRUE, risk.table.height = 0.28,
  palette = "jco",
  legend.title = "",
  legend.labs = c("High Neo + High APM", "High Neo + Low APM", "Low Neo + High APM", "Low Neo + Low APM"),
  xlab = "Overall Survival (Years)",
  title = "Overall Survival by Neoantigen & APM Status (TCGA-BLCA)",
  ggtheme = theme_classic(base_size = 12) +
    theme(plot.title = element_text(size = 13, face = "bold", hjust = 0.5))
)
p2a_final$plot <- p2a_final$plot + guides(color = guide_legend(nrow = 2))

png("Fig2A_KM_Survival.png", width = 2600, height = 2200, res = 300)
print(p2a_final)
dev.off()


# ==============================================================================
# MODULE 2: Cross-Cohort Single-Cell Tumor-Specific Weighting (Fig 3A & Fig 3B)
# ==============================================================================
cat("\n>>> Running Module 2: 5-Patient Single-Cell Weighting (CancerSCEM)...\n")

sc_dir <- "project_dir <- Sys.getenv("UC_APM_DIR", unset = getwd()) setwd(project_dir)bladder cancer/scRNA_BLCA"
mat_files <- list.files(sc_dir, pattern = "counts\\.matrix\\.tsv\\.gz$", full.names = TRUE)
cat("Detected scRNA-seq matrices:", length(mat_files), "\n")

res_list <- list()

for (mf in mat_files) {
  sid <- str_remove(basename(mf), "\\.counts\\.matrix\\.tsv\\.gz$")
  anno_file <- list.files(sc_dir, pattern = paste0("^", sid, ".*cell\\.type"), full.names = TRUE)
  if (length(anno_file) == 0) next

  mat_dt  <- fread(mf, data.table = FALSE)
  anno_df <- fread(anno_file[1], data.table = FALSE)

  genes <- mat_dt[[1]]
  cell_names <- colnames(mat_dt)[-1]

  # Auto-detect barcode and cell-type columns
  bc_col <- which.max(sapply(anno_df, function(x) sum(as.character(x) %in% cell_names)))
  ct_col <- which(sapply(anno_df, function(x) any(str_detect(tolower(as.character(x)), "malignant"), na.rm = TRUE)))[1]
  if (is.na(ct_col)) next

  barcodes  <- as.character(anno_df[[bc_col]])
  celltypes <- as.character(anno_df[[ct_col]])

  malig_cells <- intersect(cell_names, barcodes[str_detect(tolower(celltypes), "malignant")])
  tme_cells   <- intersect(cell_names, barcodes[!str_detect(tolower(celltypes), "malignant")])
  if (length(malig_cells) < 10 || length(tme_cells) < 10) next

  cat(sprintf("  %s -> Malignant: %d | TME: %d\n", sid, length(malig_cells), length(tme_cells)))

  # Compute pseudo-bulk CPM and sample-specific weight W_sc
  malig_sum <- rowSums(as.matrix(mat_dt[, malig_cells, drop = FALSE]), na.rm = TRUE)
  tme_sum   <- rowSums(as.matrix(mat_dt[, tme_cells,   drop = FALSE]), na.rm = TRUE)

  cpm_malig <- malig_sum / sum(malig_sum) * 1e6
  cpm_tme   <- tme_sum   / sum(tme_sum)   * 1e6
  w_sc      <- cpm_malig / (cpm_malig + cpm_tme + 1e-6)

  res_list[[sid]] <- tibble(
    Sample = sid,
    Gene = genes,
    CPM_Tumor = cpm_malig,
    CPM_TME = cpm_tme,
    W_sc = w_sc
  )

  rm(mat_dt, anno_df, malig_sum, tme_sum)
  gc(verbose = FALSE)
}

all_sc <- bind_rows(res_list)
n_valid <- n_distinct(all_sc$Sample)

sc_summary <- all_sc %>%
  group_by(Gene) %>%
  summarise(
    n_samples = n(),
    Mean_CPM_Tumor = mean(CPM_Tumor, na.rm = TRUE),
    Mean_CPM_TME   = mean(CPM_TME, na.rm = TRUE),
    Mean_W_sc      = mean(W_sc, na.rm = TRUE),
    SD_W_sc        = sd(W_sc, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  filter(Mean_CPM_Tumor > 10 | Mean_CPM_TME > 10) %>%
  mutate(
    log2_Tumor = log2(Mean_CPM_Tumor + 1),
    log2_TME   = log2(Mean_CPM_TME + 1),
    Category = case_when(
      Mean_W_sc >= 0.7 & log2_Tumor >= 4 ~ "Tumor-Specific (Retained)",
      Mean_W_sc <= 0.3 & log2_TME   >= 4 ~ "TME/Immune-Biased (Filtered False Positive)",
      TRUE ~ "Shared / Low Expression"
    )
  )

write_csv(sc_summary, "BLCA_5samples_Wsc_weights.csv")

# 2.1 Generate Fig 3A: Multi-Sample Scatter Plot (Clean Boxed Labels)
markers <- c("UPK1B", "UPK2", "KRT19", "FGFR3", "EPCAM", "PTPRC", "CD3D", "C1QA", "TYROBP", "CD68")
label_df <- sc_summary %>% filter(Gene %in% markers)

p3a_clean <- ggplot(sc_summary, aes(x = log2_TME, y = log2_Tumor, color = Category)) +
  geom_point(alpha = 0.45, size = 1.3) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey40") +
  geom_label_repel(
    data = label_df,
    aes(label = sprintf("%s (%.2f)", Gene, Mean_W_sc)),
    size = 3.3, fontface = "bold",
    fill = alpha("white", 0.85), label.size = 0.2,
    box.padding = 0.6, point.padding = 0.3, force = 5,
    max.overlaps = 30, show.legend = FALSE
  ) +
  scale_color_manual(values = c(
    "Tumor-Specific (Retained)" = "#D62728",
    "TME/Immune-Biased (Filtered False Positive)" = "#1F77B4",
    "Shared / Low Expression" = "grey75"
  )) +
  labs(
    title = sprintf("Multi-Sample Tumor-Specific Weighting (n = %d BLCA Patients)", n_valid),
    subtitle = "Cross-cohort pooled expression (BLCA-031 & BLCA-115, CancerSCEM)",
    x = "Mean TME Expression: log2(CPM + 1)",
    y = "Mean Malignant Cell Expression: log2(CPM + 1)",
    color = ""
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 10, hjust = 0.5, color = "grey30"),
    legend.position = "bottom"
  ) +
  guides(color = guide_legend(nrow = 2))

ggsave("Fig3A_MultiSample_Scatter.png", p3a_clean, width = 7.5, height = 6.5, dpi = 300)

# 2.2 Generate Fig 3B: Cross-Patient Consistency Heatmap
hm_df <- all_sc %>%
  filter(Gene %in% markers) %>%
  mutate(
    Gene = factor(Gene, levels = rev(markers)),
    Group = ifelse(Gene %in% c("UPK1B", "UPK2", "KRT19", "FGFR3", "EPCAM"), "Tumor Markers", "TME Markers")
  )

p3b <- ggplot(hm_df, aes(x = Sample, y = Gene, fill = W_sc)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.2f", W_sc)), size = 3.8, fontface = "bold", color = "black") +
  scale_fill_gradient2(
    low = "#1F77B4", mid = "#F7F7F7", high = "#D62728",
    midpoint = 0.5, limits = c(0, 1), name = expression(W[sc])
  ) +
  facet_grid(Group ~ ., scales = "free_y", space = "free_y") +
  labs(
    title = "Cross-Patient Consistency of Tumor-Specific Weights",
    subtitle = "Stability of W_sc across independent BLCA cohorts",
    x = "", y = ""
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 10, hjust = 0.5, color = "grey30"),
    axis.text.x = element_text(angle = 25, hjust = 1, face = "bold", size = 10),
    axis.text.y = element_text(face = "bold", size = 10.5),
    strip.text.y = element_text(face = "bold", size = 10.5),
    panel.grid = element_blank()
  )

ggsave("Fig3B_CrossSample_Consistency.png", p3b, width = 6.8, height = 6.5, dpi = 300)

# 2.3 Combine Fig 3 (A + B)
fig3_combined <- plot_grid(
  p3a_clean, p3b,
  ncol = 2,
  labels = c("A", "B"),
  label_size = 18,
  label_fontface = "bold",
  rel_widths = c(1.15, 1)
)
ggsave("Fig3_Combined_Upgraded.png", fig3_combined, width = 14.5, height = 6.5, dpi = 300, bg = "white")


# ==============================================================================
# MODULE 3: TESLA Pan-Cancer XGBoost & SHAP Modeling (Fig 4B & Fig 4 Combined)
# ==============================================================================
# NOTE: Ensure TESLA feature matrix `X` and binary label vector `y` (as well as
# `Fig4A_ROC_Comparison.png`) are loaded in your environment before running.
if (exists("X") && exists("y")) {
  cat("\n>>> Running Module 3: TESLA XGBoost & SHAP Analysis...\n")

  dfull <- xgb.DMatrix(data = X, label = y)
  full_model <- xgb.train(
    params = list(
      objective = "binary:logistic",
      max_depth = 3,
      eta = 0.05
    ),
    data = dfull,
    nrounds = 80,
    verbose = 0
  )

  shap_long <- shap.prep(xgb_model = full_model, X_train = X)

  p4b <- shap.plot.summary(shap_long) +
    ggtitle("SHAP Feature Importance for Neoantigen Immunogenicity") +
    theme(plot.title = element_text(size = 13, face = "bold", hjust = 0.5))

  ggsave("Fig4B_SHAP_Summary.png", p4b, width = 8, height = 5.5, dpi = 300)

  if (file.exists("Fig4A_ROC_Comparison.png")) {
    p4a <- ggdraw() + draw_image("Fig4A_ROC_Comparison.png")
    p4b_img <- ggdraw() + draw_image("Fig4B_SHAP_Summary.png")

    fig4_combined <- plot_grid(
      p4a, p4b_img,
      ncol = 2,
      labels = c("A", "B"),
      label_size = 18,
      label_fontface = "bold",
      rel_widths = c(1, 1.25)
    )
    ggsave("Fig4_Combined.png", fig4_combined, width = 14, height = 5.8, dpi = 300, bg = "white")
  }
} else {
  cat("\n>>> Skipping Module 3 execution: `X` and `y` not found in workspace.\n")
}


# ==============================================================================
# MODULE 4: IMvigor210 Anti-PD-L1 Clinical Validation (Fig 5A, Fig 5B, Fig 5 Combined)
# ==============================================================================
cat("\n>>> Running Module 4: IMvigor210 Clinical Validation...\n")

# Uncomment the line below if IMvigor210CoreBiologies-master.zip has not been extracted yet:
# unzip("IMvigor210CoreBiologies-master.zip", exdir = "IMvigor210_raw")

load("IMvigor210_raw/IMvigor210CoreBiologies-master/data/cds.RData")

# Extract counts, gene annotations, and clinical phenotype data directly from S4 slots
imv_counts <- cds@assayData$counts
imv_genes  <- cds@featureData@data
imv_pheno  <- cds@phenoData@data

# Normalize counts to log2(CPM + 1)
lib_size   <- colSums(imv_counts)
imv_logcpm <- log2(sweep(imv_counts, 2, lib_size, "/") * 1e6 + 1)

# Calculate 7-gene APM score
apm_symbols <- c("HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "TAP2", "TAPBP")
apm_idx     <- which(imv_genes$symbol %in% apm_symbols)
apm_score_imv <- colMeans(imv_logcpm[apm_idx, , drop = FALSE], na.rm = TRUE)

# Stratify patients by cohort medians (n = 245)
imv_df <- imv_pheno %>%
  as_tibble(rownames = "SampleID") %>%
  mutate(
    APM_score  = apm_score_imv[SampleID],
    Neoantigen = `Neoantigen burden per MB`
  ) %>%
  filter(!is.na(Neoantigen), !is.na(APM_score)) %>%
  mutate(
    Neo_group = ifelse(Neoantigen >= median(Neoantigen, na.rm = TRUE), "High Neo", "Low Neo"),
    APM_group = ifelse(APM_score  >= median(APM_score,  na.rm = TRUE), "High APM", "Low APM"),
    Group = factor(
      paste(Neo_group, APM_group, sep = " + "),
      levels = c("High Neo + High APM", "High Neo + Low APM", "Low Neo + High APM", "Low Neo + Low APM")
    )
  )

# 4.1 Generate Fig 5A: Objective Response Rate (CR/PR %) Barplot (n = 216)
orr_df <- imv_df %>% filter(!is.na(binaryResponse))

p_all <- fisher.test(table(orr_df$Group, orr_df$binaryResponse), simulate.p.value = TRUE)$p.value
sub_pair <- orr_df %>% filter(Group %in% c("High Neo + High APM", "High Neo + Low APM"))
p_pair <- fisher.test(table(droplevels(sub_pair$Group), sub_pair$binaryResponse))$p.value
cat(sprintf("IMvigor210 Fisher P (all) = %.4g | High Neo (High vs Low APM) P = %.4g\n", p_all, p_pair))

orr_summary <- orr_df %>%
  group_by(Group) %>%
  summarise(
    n_total = n(),
    n_resp  = sum(binaryResponse == "CR/PR"),
    ORR     = n_resp / n_total * 100,
    label   = sprintf("%.1f%%\n(%d/%d)", ORR, n_resp, n_total),
    .groups = "drop"
  )

p5a <- ggplot(orr_summary, aes(x = Group, y = ORR, fill = Group)) +
  geom_col(width = 0.62, color = "black", linewidth = 0.4) +
  geom_text(aes(label = label), vjust = -0.35, size = 3.8, fontface = "bold") +
  scale_fill_manual(values = c("#0073C2FF", "#EFC000FF", "#868686FF", "#CD534CFF")) +
  ylim(0, max(orr_summary$ORR) * 1.25) +
  labs(
    title = "Anti-PD-L1 Response Rate by Neoantigen & APM Status\n(IMvigor210 BLCA Cohort)",
    subtitle = sprintf("Overall Fisher's exact test: P = %.3g", p_all),
    x = "",
    y = "Objective Response Rate (CR/PR, %)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 10.5, hjust = 0.5, color = "grey25"),
    axis.text.x = element_text(angle = 20, hjust = 1, size = 10.5),
    legend.position = "none"
  )

ggsave("Fig5A_IMvigor210_ORR.png", p5a, width = 7.5, height = 6, dpi = 300)

# 4.2 Generate Fig 5B: Kaplan-Meier Overall Survival after Anti-PD-L1 (n = 245)
os_df <- imv_df %>% filter(!is.na(os), !is.na(censOS))
fit_imv <- survfit(Surv(os, censOS) ~ Group, data = os_df)

p5b <- ggsurvplot(
  fit_imv, data = os_df,
  pval = TRUE, pval.coord = c(0.5, 0.15),
  risk.table = TRUE, risk.table.height = 0.28,
  palette = "jco",
  legend.title = "",
  legend.labs = c("High Neo + High APM", "High Neo + Low APM", "Low Neo + High APM", "Low Neo + Low APM"),
  xlab = "Overall Survival (Months)",
  title = "Overall Survival after Anti-PD-L1 Therapy (IMvigor210)",
  ggtheme = theme_classic(base_size = 12) +
    theme(plot.title = element_text(size = 13, face = "bold", hjust = 0.5))
)
p5b$plot <- p5b$plot + guides(color = guide_legend(nrow = 2))

png("Fig5B_IMvigor210_OS.png", width = 2500, height = 2100, res = 300)
print(p5b)
dev.off()

# 4.3 Combine Fig 5 (A + B)
p5a_img <- ggdraw() + draw_image("Fig5A_IMvigor210_ORR.png")
p5b_img <- ggdraw() + draw_image("Fig5B_IMvigor210_OS.png")

fig5_combined <- plot_grid(
  p5a_img, p5b_img,
  ncol = 2,
  labels = c("A", "B"),
  label_size = 18,
  label_fontface = "bold",
  rel_widths = c(1, 1)
)
ggsave("Fig5_Combined.png", fig5_combined, width = 14, height = 6, dpi = 300, bg = "white")

cat("\n=== Pipeline Complete! All final figures and tables exported. ===\n")
