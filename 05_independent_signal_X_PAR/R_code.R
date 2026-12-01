# Independent X-chromosome cis-eQTL signals, non-PAR and PAR in one script:
# combine clumped significant eQTLs across settings (wide), sex-heterogeneity test,
# second LD clumping across settings, ONE BH-FDR for sex heterogeneity across all
# independent lead variants (non-PAR + PAR pooled), Fig 2A-C.
# Outputs: non_PAR/ and PAR/
# Sections 1-5 need plink (ieugwasr / plinkbinr); sections 6-10 only read
# non_PAR/df_eqtl_wide_after_second_clump.rds and can be run on their own.
rm(list = ls())
library(data.table)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpattern)
library(ieugwasr)
library(purrr)
# CONFIG
rsid_annotation_rds <- "../00.3_rsid_annotation/rsid_gene_annotation.rds"
# non-PAR inputs (4 settings)
x_cis_all_rds  <- "../03_merge_eQTL_res_X/df_eqtl_cis_all.rds"
x_bfile_prefix <- "../00.1_X_chr_bfile_QC/chrX_QC_EU.0.G"   # LD reference + .afreq files
x_clump_dir    <- "../04_significant_eQTL_X/"
x_settings     <- c("both_model_1", "both_model_2", "female_xchr_model_2", "male_xchr_model_1")
x_clump_rds    <- paste0(x_clump_dir, "eqtl_sig_clumped_all_X_chr_2stepFDR_after_prune_", x_settings, ".rds")
x_sig_all_rds  <- setNames(paste0(x_clump_dir, "eqtl_sig_all_X_chr_2stepFDR_before_prune_", x_settings, ".rds"),
                           x_settings)
# PAR inputs (3 settings)
par_cis_all_rds  <- "../03_merge_eQTL_res_PAR/df_eqtl_cis_all.rds"
par_bfile_prefix <- "../00.2_PAR_chr_bfile_QC/chrX_QC_EU.0.G"   # LD reference + .afreq files
par_clump_dir    <- "../04_significant_eQTL_PAR/"
par_settings     <- c("both_par", "female_par", "male_par")
par_clump_rds    <- paste0(par_clump_dir, "eqtl_sig_clumped_all_PAR_chr_2stepFDR_after_prune_", par_settings, ".rds")
par_sig_all_rds  <- setNames(paste0(par_clump_dir, "eqtl_sig_all_PAR_chr_2stepFDR_before_prune_", par_settings, ".rds"),
                             par_settings)
stopifnot(all(file.exists(c(x_clump_rds, x_sig_all_rds, par_clump_rds, par_sig_all_rds))))
# output folders
out_x   <- "non_PAR"
out_par <- "PAR"
dir.create(out_x,   showWarnings = FALSE)
dir.create(out_par, showWarnings = FALSE)
ox <- function(f) file.path(out_x, f)
op <- function(f) file.path(out_par, f)
# Sex-heterogeneity categories:
#   Female-only / Male-only     : passes two-step FDR in one sex-stratified analysis but not the other
#   Female-biased / Male-biased : other leads with P_het < alpha, by the sex with the larger |beta|
#   No sex heterogeneity        : everything else
# only_requires_het = TRUE: the "-only" categories also require P_het < alpha
only_requires_het <- TRUE
# Fig 2B: eQTLs marked with * (and labeled) at this sex-het FDR threshold
fig2b_label_fdr <- 0.1
cell_levels <- c("Exc", "Inh", "Ast", "Oli", "OPC", "Mic", "End")

# ---- helper functions ----
label_sex_het <- function(p, female_pass, male_pass, delta_abs, alpha = 0.05,
                          requires_het = only_requires_het) {
  female_pass <- female_pass %in% TRUE
  male_pass   <- male_pass   %in% TRUE
  het <- !is.na(p) & p < alpha
  only_ok <- if (requires_het) het else TRUE
  case_when(
    is.na(p) ~ NA_character_,
    female_pass & !male_pass & only_ok ~ "Female-only",
    male_pass & !female_pass & only_ok ~ "Male-only",
    het & delta_abs > 0 ~ "Male-biased",
    het & delta_abs < 0 ~ "Female-biased",
    het ~ "Unclassified",
    TRUE ~ "No sex heterogeneity"
  )
}

# cis-eQTL results annotated with rsID, gene and allele frequency (both / female / male)
annotate_cis <- function(cis_all_rds, afreq_prefix) {
  df <- readRDS(cis_all_rds)
  df$fdr <- NULL
  df <- left_join(df, readRDS(rsid_annotation_rds), by = "ID")
  for (s in c("both", "female", "male")) {
    f <- if (s == "both") ".afreq" else paste0(".", s, ".afreq")
    afreq <- fread(paste0(afreq_prefix, f))
    afreq$OBS_CT <- NULL
    colnames(afreq)[5] <- paste0("EAF_", s)
    df <- left_join(df, afreq, by = c("#CHROM", "ID", "REF", "ALT"))
  }
  df
}

# Keep cell-type-gene-variant pairs that are a clumped lead in >= 1 setting; flag per setting
# whether the pair passes two-step FDR (from the full pre-clumping significant list); pivot wide
build_wide <- function(df_cis, clump_rds, sig_all_rds) {
  df_clump <- do.call(rbind, lapply(clump_rds, readRDS))
  df_sig_all <- bind_rows(lapply(names(sig_all_rds), function(s) {
    d <- as.data.frame(readRDS(sig_all_rds[[s]]))
    if (nrow(d) == 0) {
      return(data.frame(ID = character(), cell_type = character(),
                        gene = character(), setting = character()))
    }
    if (!"setting" %in% colnames(d)) d$setting <- s
    if ("significant_by_2step_FDR" %in% colnames(d)) d <- d[d$significant_by_2step_FDR %in% "Yes", ]
    d[, c("ID", "cell_type", "gene", "setting")]
  })) %>%
    distinct() %>%
    mutate(significant_by_2step_FDR = "Yes")
  # every clumped lead must be in the significant list of its own setting
  n_missing <- nrow(anti_join(df_clump, df_sig_all, by = c("ID", "cell_type", "gene", "setting")))
  if (n_missing > 0) stop(n_missing, " clumped lead(s) not found in the pre-clumping significant tables")

  df <- semi_join(df_cis, df_clump, by = c("ID", "cell_type", "gene")) %>%
    left_join(df_sig_all, by = c("ID", "cell_type", "gene", "setting"))
  df$TEST <- NULL
  df$ERRCODE <- NULL
  # A1 should equal ALT
  stopifnot(identical(df$A1, df$ALT))
  df$A1 <- NULL

  id_cols <- c("#CHROM", "POS", "ID", "rsid", "REF", "ALT",
               "cell_type", "gene", "par_type",
               "EAF_both", "EAF_female", "EAF_male")
  value_cols <- c("OBS_CT", "BETA", "SE", "T_STAT", "LOG10_P", "pvalue",
                  "significant_by_2step_FDR")
  df_wide <- df %>%
    pivot_wider(id_cols     = all_of(id_cols),
                names_from  = setting,
                values_from = all_of(value_cols),
                names_glue  = "{.value}_{setting}")
  # min p-value across settings and the setting it comes from
  p_cols <- grep("^pvalue_", colnames(df_wide), value = TRUE)
  df_wide$min_pvalue       <- apply(df_wide[, p_cols], 1, function(x) min(x, na.rm = TRUE))
  df_wide$min_pvalue_model <- sub("pvalue_", "", apply(df_wide[, p_cols], 1, function(x) p_cols[which.min(x)]))
  df_wide
}

# Second LD clumping across settings (per gene x cell type), on the min p-value
clump_across_settings <- function(df, bfile) {
  column_order <- colnames(df)
  df$snp  <- df$rsid
  df$rsid <- df$ID
  df$pval <- df$min_pvalue
  df$id   <- paste0(df$gene, "_", df$cell_type)
  df <- ld_clump(df,
                 clump_kb  = 1000,
                 clump_r2  = 0.1,
                 clump_p   = 1,
                 bfile     = bfile,
                 plink_bin = plinkbinr::get_plink_exe())
  df$rsid <- df$snp
  select(df, all_of(column_order))
}

# ieugwasr::ld_clump_local patched with --allow-extra-chr (needed for PAR)
patch_ld_clump_local <- function() {
  ld_clump_local_new <- function(dat, clump_kb, clump_r2, clump_p, bfile, plink_bin) {
    shell <- ifelse(Sys.info()["sysname"] == "Windows", "cmd", "sh")
    fn <- tempfile()
    write.table(data.frame(SNP = dat$rsid, P = dat$pval),
                file = fn, row.names = FALSE, col.names = TRUE, quote = FALSE)
    cmd <- paste0(
      shQuote(plink_bin, type = shell),
      " --bfile ", shQuote(bfile, type = shell),
      " --allow-extra-chr",
      " --clump ", shQuote(fn, type = shell),
      " --clump-p1 ", clump_p,
      " --clump-r2 ", clump_r2,
      " --clump-kb ", clump_kb,
      " --out ", shQuote(fn, type = shell)
    )
    system(cmd)
    res <- read.table(paste0(fn, ".clumped"), header = TRUE)
    unlink(paste0(fn, "*"))
    dat[dat$rsid %in% res$SNP, ]
  }
  ns <- asNamespace("ieugwasr")
  unlockBinding("ld_clump_local", ns)
  assign("ld_clump_local", ld_clump_local_new, envir = ns)
  lockBinding("ld_clump_local", ns)
}

eps <- 1e-6
# 1. non-PAR: annotate, pivot wide across 4 settings, sex-heterogeneity test
df_x <- build_wide(annotate_cis(x_cis_all_rds, x_bfile_prefix), x_clump_rds, x_sig_all_rds)
df_x$male_female_ratio     <- df_x$BETA_male_xchr_model_1 / df_x$BETA_female_xchr_model_2
df_x$abs_male_female_ratio <- abs(df_x$male_female_ratio)
df_x <- df_x %>%
  mutate(
    # male beta/SE (0/2 coding) rescaled to the female 0/1/2 scale
    male_beta_for_het = BETA_male_xchr_model_1 / 2,
    male_se_for_het   = SE_male_xchr_model_1 / 2,

    Z_het = (male_beta_for_het - BETA_female_xchr_model_2) /
      sqrt(male_se_for_het^2 + SE_female_xchr_model_2^2),
    P_het = 2 * pnorm(-abs(Z_het)),
    # BH-FDR is computed in step 5 on the final independent lead variants (non-PAR + PAR)
    P_het_FDR = NA_real_,

    male_sign   = sign(ifelse(abs(male_beta_for_het) < eps, 0, male_beta_for_het)),
    female_sign = sign(ifelse(abs(BETA_female_xchr_model_2) < eps, 0, BETA_female_xchr_model_2)),
    opposite_dir = (male_sign * female_sign) == -1,

    delta_abs = abs(male_beta_for_het) - abs(BETA_female_xchr_model_2)
  ) %>%
  mutate(
    sex_het_label_nominal = label_sex_het(P_het,
                                          significant_by_2step_FDR_female_xchr_model_2 == "Yes",
                                          significant_by_2step_FDR_male_xchr_model_1   == "Yes",
                                          delta_abs),
    sex_het_label_fdr = NA_character_
  )
saveRDS(df_x, ox("df_eqtl_wide_before_second_clump.rds"))
# 2. non-PAR: second LD clumping across settings
df_x <- clump_across_settings(df_x, x_bfile_prefix)

# 3. PAR: annotate, pivot wide across 3 settings, sex-heterogeneity test
df_par <- build_wide(annotate_cis(par_cis_all_rds, par_bfile_prefix), par_clump_rds, par_sig_all_rds)
df_par$male_female_ratio     <- df_par$BETA_male_par / df_par$BETA_female_par
df_par$abs_male_female_ratio <- abs(df_par$male_female_ratio)
df_par <- df_par %>%
  mutate(
    Z_het = (BETA_male_par - BETA_female_par) /
      sqrt(SE_male_par^2 + SE_female_par^2),
    P_het = 2 * pnorm(-abs(Z_het)),
    # BH-FDR is computed in step 5 on the final independent lead variants (non-PAR + PAR)
    P_het_FDR = NA_real_,

    male_sign   = sign(ifelse(abs(BETA_male_par) < eps, 0, BETA_male_par)),
    female_sign = sign(ifelse(abs(BETA_female_par) < eps, 0, BETA_female_par)),
    opposite_dir = (male_sign * female_sign) == -1,

    delta_abs = abs(BETA_male_par) - abs(BETA_female_par)
  ) %>%
  mutate(
    sex_het_label_nominal = label_sex_het(P_het,
                                          significant_by_2step_FDR_female_par == "Yes",
                                          significant_by_2step_FDR_male_par   == "Yes",
                                          delta_abs),
    sex_het_label_fdr = NA_character_
  )
saveRDS(df_par, op("df_eqtl_wide_before_second_clump.rds"))
# 4. PAR: second LD clumping across settings (ld_clump_local patched for PAR)
patch_ld_clump_local()
df_par <- clump_across_settings(df_par, par_bfile_prefix)

# 5. Sex-heterogeneity BH-FDR: ONE correction across all independent lead variants
#    with a valid P_het (non-PAR + PAR pooled, all cell types)
p_pooled   <- c(df_x$P_het, df_par$P_het)
fdr_pooled <- rep(NA_real_, length(p_pooled))
het_idx    <- !is.na(p_pooled)
fdr_pooled[het_idx] <- p.adjust(p_pooled[het_idx], method = "BH")
df_x$P_het_FDR   <- fdr_pooled[seq_len(nrow(df_x))]
df_par$P_het_FDR <- fdr_pooled[nrow(df_x) + seq_len(nrow(df_par))]

df_x$sex_het_label_fdr <- label_sex_het(df_x$P_het_FDR,
                                        df_x$significant_by_2step_FDR_female_xchr_model_2 == "Yes",
                                        df_x$significant_by_2step_FDR_male_xchr_model_1   == "Yes",
                                        df_x$delta_abs)
df_par$sex_het_label_fdr <- label_sex_het(df_par$P_het_FDR,
                                          df_par$significant_by_2step_FDR_female_par == "Yes",
                                          df_par$significant_by_2step_FDR_male_par   == "Yes",
                                          df_par$delta_abs)
saveRDS(df_x,   ox("df_eqtl_wide_after_second_clump.rds"))
saveRDS(df_par, op("df_eqtl_wide_after_second_clump.rds"))

# Figures (non-PAR): from here on only non_PAR/df_eqtl_wide_after_second_clump.rds is needed
# Shared layers for Fig 2A/2B: reference lines for the expected log2(|beta_male| / |beta_female|)
# (male coded 0/1, female 0/1/2): 1 = rXCI expectation, 0 = eXCI expectation
xci_ref <- data.frame(y = c(1, 0), model = c("rXCI", "eXCI"))
xci_ref_layers <- list(
  geom_hline(data = xci_ref, aes(yintercept = y),
             linetype = "dashed", linewidth = 0.3, color = "grey20"),
  scale_y_continuous(
    breaks   = seq(-5, 10, by = 1),
    sec.axis = sec_axis(~ ., breaks = xci_ref$y, labels = xci_ref$model)
  ),
  theme(axis.text.y.right  = element_text(size = 11, face = "bold", color = "grey20"),
        axis.ticks.y.right = element_blank(),
        axis.line.y.right  = element_blank())
)
# dark = significant in one sex only, light = biased
sex_het_colors_5 <- c(
  "Male-only"            = "#08306b",
  "Male-biased"          = "#1f78b4",
  "Female-only"          = "#67000d",
  "Female-biased"        = "#e31a1c",
  "No sex heterogeneity" = "grey70"
)
# 6. Fig 2A: per-cell-type bar plot of log2(|male/female beta ratio|), colored by best model
# variants without a male result are not shown
df_eqtl_wide_plot <- readRDS(ox("df_eqtl_wide_after_second_clump.rds")) %>%
  filter(!is.na(sex_het_label_nominal)) %>%
  arrange(desc(abs_male_female_ratio)) %>%
  mutate(log_ratio = log2(abs_male_female_ratio),
         cell_type = factor(cell_type, levels = cell_levels)) %>%
  arrange(cell_type) %>%
  mutate(idx = row_number())

cell_breaks <- df_eqtl_wide_plot %>%
  group_by(cell_type) %>%
  summarise(max_idx = max(idx)) %>%
  pull(max_idx)
cell_breaks <- c(0.5, cell_breaks + 0.5)

ggplot(df_eqtl_wide_plot, aes(x = idx, y = log_ratio, fill = min_pvalue_model)) +
  geom_col(width = 1, color = "black", linewidth = 0.2) +
  xci_ref_layers +
  scale_fill_manual(
    values = c(
      "male_xchr_model_1"   = "#1f78b4",
      "female_xchr_model_2" = "#e31a1c",
      "both_model_2"        = "#33a02c",
      "both_model_1"        = "#ff7f00"
    ),
    breaks = c("male_xchr_model_1", "female_xchr_model_2", "both_model_1", "both_model_2"),
    labels = c("Male", "Female", "eXCI", "rXCI"),
    name = "Most significant model"
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.text.x  = element_blank(),
    axis.ticks.x = element_blank(),
    axis.line.x  = element_blank(),
    legend.position = c(0.02, 0),
    legend.justification = c(0, 0),
    legend.background = element_rect(fill = "white", color = "black", linewidth = 0.2)
  ) +
  labs(title = " ", x = NULL, y = "log2 absolute value of\nMale / Female beta ratio") +
  geom_vline(xintercept = cell_breaks, linetype = "dashed", linewidth = 0.15, color = "grey50")

ggsave(ox("Barplot_best_model_7_cell_type_panel_WIDE.pdf"), width = 11, height = 3.9, dpi = 300)
# 7. Fig 2B inset: variants per sex-het category, striped overlay = MAF >= 0.05 in all strata
# NA EAF_male counts as not common
df_eqtl_wide_plot <- df_eqtl_wide_plot %>%
  mutate(
    maf_both    = pmin(EAF_both,   1 - EAF_both),
    maf_female  = pmin(EAF_female, 1 - EAF_female),
    maf_male    = pmin(EAF_male,   1 - EAF_male),
    common_all3 = (maf_both >= 0.05 & maf_female >= 0.05 & maf_male >= 0.05) %in% TRUE
  )

striped_hbar <- function(bar_df, y_var, fill_values) {
  ggplot(bar_df, aes(y = .data[[y_var]])) +
    geom_col(aes(x = n_total, fill = .data[[y_var]]),
             width = 0.7, color = "black", linewidth = 0.2) +
    geom_col_pattern(
      aes(x = n_common),
      fill            = NA,
      color           = "black",
      linewidth       = 0.2,
      width           = 0.7,
      pattern         = "stripe",
      pattern_fill    = "black",
      pattern_color   = "black",
      pattern_angle   = 45,
      pattern_density = 0.1,
      pattern_spacing = 0.02
    ) +
    geom_text(aes(x = n_total, label = n_total), hjust = -0.3, size = 4, fontface = "bold") +
    scale_fill_manual(values = fill_values) +
    scale_y_discrete(drop = FALSE) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.12))) +
    theme_classic(base_size = 14) +
    labs(x = "Number of independent lead variants", y = NULL) +
    theme(legend.position = "none",
          axis.text.y  = element_blank(),
          axis.ticks.y = element_blank())
}

# levels reversed: y axis runs bottom-up
bar_df2 <- df_eqtl_wide_plot %>%
  group_by(sex_het_label_nominal) %>%
  summarise(n_total = n(), n_common = sum(common_all3), .groups = "drop") %>%
  mutate(sex_het_label_nominal = factor(sex_het_label_nominal, levels = rev(names(sex_het_colors_5))))

p_bar2 <- striped_hbar(bar_df2, "sex_het_label_nominal", sex_het_colors_5)
ggsave(ox("barplot_sex_het_horizontal_MAF.pdf"), p_bar2, width = 5, height = 2.7, dpi = 300)
# 8. Fig 2A inset: variants per best model, striped overlay = MAF >= 0.05 in all strata
bar_df <- df_eqtl_wide_plot %>%
  group_by(min_pvalue_model) %>%
  summarise(n_total = n(), n_common = sum(common_all3), .groups = "drop") %>%
  mutate(
    model_label = recode(min_pvalue_model,
                         "both_model_1"        = "eXCI",
                         "both_model_2"        = "rXCI",
                         "female_xchr_model_2" = "Female",
                         "male_xchr_model_1"   = "Male"),
    model_label = factor(model_label, levels = c("rXCI", "eXCI", "Female", "Male"))
  )

p_bar <- striped_hbar(bar_df, "model_label",
                      c("Male" = "#1f78b4", "Female" = "#e31a1c",
                        "rXCI" = "#33a02c", "eXCI" = "#ff7f00"))
ggsave(ox("barplot_best_model_variant_horizontal_MAF.pdf"), p_bar, width = 5, height = 2.7, dpi = 300)
# 9. Fig 2B: same bars as Fig 2A colored by sex-het category (P_het < 0.05);
#    * = joint P_het FDR < fig2b_label_fdr (these eQTLs are labeled with their eGene)
ggplot(df_eqtl_wide_plot, aes(x = idx, y = log_ratio, fill = sex_het_label_nominal)) +
  geom_col(width = 1, color = "black", linewidth = 0.2) +
  xci_ref_layers +
  scale_fill_manual(
    values = sex_het_colors_5,
    breaks = names(sex_het_colors_5),
    name   = expression(paste("Sex-effect pattern (", P["Sex-Het"], " < 0.05)"))
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.text.x  = element_blank(),
    axis.ticks.x = element_blank(),
    axis.line.x  = element_blank(),
    legend.position = c(0.02, 0),
    legend.justification = c(0, 0),
    legend.background = element_rect(fill = "white", color = "black", linewidth = 0.2)
  ) +
  labs(title = " ", x = NULL, y = "log2 absolute value of\nMale / Female beta ratio") +
  geom_vline(xintercept = cell_breaks, linetype = "dashed", linewidth = 0.15, color = "grey50") +
  geom_text(
    data = df_eqtl_wide_plot %>%
      filter(P_het_FDR < fig2b_label_fdr) %>%
      mutate(y_star = ifelse(log_ratio >= 0, log_ratio + 0.05, log_ratio - 0.15)),
    aes(x = idx, y = y_star, label = "*"),
    size = 2
  )

ggsave(ox("Barplot_sex_het_7_cell_type_panel_WIDE.pdf"), width = 11, height = 3.9, dpi = 300)

# eGenes labeled in Fig 2B
fig2b_label_genes <- df_eqtl_wide_plot %>%
  filter(P_het_FDR < fig2b_label_fdr) %>%
  group_by(cell_type, gene) %>%
  summarise(min_P_het_FDR = min(P_het_FDR), .groups = "drop") %>%
  arrange(cell_type, min_P_het_FDR)
print(fig2b_label_genes, n = Inf)
# 10. Fig 2C: unique sex-het eGenes per cell type (total, and male/female) at 3 thresholds
df_sexhet <- df_eqtl_wide_plot %>%
  mutate(direction = case_when(
    sex_het_label_nominal == "Male-only"   ~ "Male",
    sex_het_label_nominal == "Female-only" ~ "Female",
    delta_abs > 0 ~ "Male",
    TRUE ~ "Female"
  ))

thresholds <- list(
  "P_het<0.05"   = df_sexhet$P_het     < 0.05,
  "FDR_het<0.1"  = df_sexhet$P_het_FDR < 0.1,
  "FDR_het<0.05" = df_sexhet$P_het_FDR < 0.05
)

sexhet_rows <- imap_dfr(thresholds, function(sel, nm) {
  df_sexhet[sel %in% TRUE, ] %>%
    transmute(threshold = nm, cell_type, gene, direction, rsid, P_het, P_het_FDR)
}) %>%
  mutate(threshold = factor(threshold, levels = names(thresholds)),
         direction = factor(direction, levels = c("Male", "Female")))

fig2c_total <- sexhet_rows %>%
  distinct(threshold, cell_type, gene) %>%
  count(threshold, cell_type, .drop = FALSE) %>%
  pivot_wider(names_from = cell_type, values_from = n) %>%
  left_join(
    sexhet_rows %>%
      group_by(threshold, .drop = FALSE) %>%
      summarise(`All (unique genes)` = n_distinct(gene), .groups = "drop"),
    by = "threshold"
  )
fig2c_by_sex <- sexhet_rows %>%
  distinct(threshold, cell_type, direction, gene) %>%
  count(threshold, cell_type, direction, .drop = FALSE) %>%
  pivot_wider(names_from = c(cell_type, direction), values_from = n, names_sep = "_")
print(fig2c_total)
print(fig2c_by_sex)
writexl::write_xlsx(list(Fig2B_labels = fig2b_label_genes,
                         Fig2C_total  = fig2c_total,
                         Fig2C_by_sex = fig2c_by_sex),
                    ox("Fig2_sex_het_eGenes.xlsx"))
