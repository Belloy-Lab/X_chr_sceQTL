# FUSION .pos file per sex x cell type from the .wgt.RDat files; P0/P1 = gene start/end
# Only genes passing the cis-h2 filter are written (rule A: a gene is kept in all
# strata of a cell type if GCTA h2 P < hsq_p_thr in at least one stratum).
library(data.table)
# CONFIG
base_dir   <- "weights"   # weights/<sex>/<cell_type>/*.wgt.RDat and *.hsq
sex_groups <- c("both", "female", "male")
ref_rds    <- "../../03_merge_eQTL_res_X/TSS_all_chr.rds"
hsq_p_thr  <- 0.05        # consistent with Fujita et al. 2024
# 1. Gene coordinates
ref <- as.data.table(readRDS(ref_rds))
gene_pos <- unique(ref[, .(
  gene   = gene_symbol,
  P0     = pmin(gene_start, gene_end),
  P1     = pmax(gene_start, gene_end)
)])
gene_pos <- gene_pos[!duplicated(gene)]
# 2. cis-h2 keep list (rule A), from FUSION --save_hsq output
# one-line .hsq: <prefix> <hsq> <se> <pv>
read_hsq_pv <- function(f) {
  v <- suppressWarnings(as.numeric(strsplit(trimws(readLines(f, n = 1, warn = FALSE)), "\\s+")[[1]][-1]))
  if (length(v) < 3) NA_real_ else v[3]
}
hsq_files <- list.files(base_dir, pattern = "\\.hsq$", recursive = TRUE, full.names = TRUE)
hsq_dt <- data.table(
  sex       = basename(dirname(dirname(hsq_files))),
  cell_type = basename(dirname(hsq_files)),
  gene      = sub("\\.hsq$", "", basename(hsq_files)),
  hsq_pv    = vapply(hsq_files, read_hsq_pv, numeric(1), USE.NAMES = FALSE)
)
keep_A <- hsq_dt[, .(keep = any(hsq_pv < hsq_p_thr, na.rm = TRUE)), by = .(cell_type, gene)][keep == TRUE]
# 3. h2-filtered .pos table per sex x cell type
n_total <- 0
for (sex_i in sex_groups) {
  
  sex_dir <- file.path(base_dir, sex_i)
  
  cell_types <- dir(sex_dir)
  
  for (cell_i in cell_types) {
    
    cat("Processing:", sex_i, cell_i, "\n")
    
    cell_dir <- file.path(sex_dir, cell_i)
    
    rdat_files <- list.files(cell_dir, pattern = "\\.wgt\\.RDat$")
    
    if (length(rdat_files) == 0) {
      cat("  No weight files found\n")
      next
    }
    
    gene_ids <- sub("\\.wgt\\.RDat$", "", rdat_files)
    
    pos_table <- data.table(
      WGT   = rdat_files,
      ID    = gene_ids,
      CHR   = 23,   # FUSION: 23 = X
      PANEL = cell_i
    )
    pos_table <- gene_pos[pos_table, on = c(gene = "ID")]
    setnames(pos_table, "gene", "ID")
    pos_table <- pos_table[, .(WGT, ID, CHR, P0, P1, PANEL)]
    
    # drop genes without coordinates
    missing <- pos_table[is.na(P0) | is.na(P1)]
    if (nrow(missing) > 0) {
      cat("  WARNING: no coordinates for", nrow(missing), "gene(s), dropped: ",
          paste(missing$ID, collapse = ", "), "\n")
      pos_table <- pos_table[!(is.na(P0) | is.na(P1))]
    }
    
    # keep rule-A genes only
    n_all     <- nrow(pos_table)
    pos_table <- pos_table[ID %in% keep_A[cell_type == cell_i, gene]]
    
    out_file <- file.path(cell_dir, paste0(cell_i, ".pos"))
    fwrite(pos_table, file = out_file, sep = "\t", quote = FALSE)
    
    n_total <- n_total + nrow(pos_table)
    cat("  Saved:", out_file, "\n")
    cat("  Genes with weights:", n_all, "| written after h2 filter:", nrow(pos_table), "\n\n")
  }
}
cat("Total genes written across all .pos files:", n_total, "\n")
