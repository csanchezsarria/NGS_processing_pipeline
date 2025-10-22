#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(stringr)
})

# -------------------------------------------------------------
# Snakemake I/O
# -------------------------------------------------------------
log_file    <- snakemake@log[[1]]
sink(log_file, append = TRUE, split = TRUE)

stats_dir   <- snakemake@input[["stats_dir"]]
outfile_csv <- snakemake@output[["csv"]]
prefix      <- snakemake@wildcards[["prefix"]]
vcf_type    <- snakemake@wildcards[["vcf_type"]]

message("Stats dir: ", stats_dir)
base <- file.path(stats_dir, prefix)

# Helpers -----------------------------------------------------
safe_read_tsv <- function(path, ...) {
  if (!file.exists(path)) return(NULL)
  readr::read_tsv(path, show_col_types = FALSE, progress = FALSE, ...)
}

num <- function(x) suppressWarnings(as.numeric(gsub(",", "", x)))

# -------------------------------------------------------------
# 1) bcftools stats: resumen SN + TSTV
# -------------------------------------------------------------
stats_path <- file.path(stats_dir, paste0(prefix, ".stats.txt"))
n_samples <- n_records <- n_snps <- n_indels <- n_multiallelic_sites <- NA_real_
ts_sum <- tv_sum <- tstv_ratio <- NA_real_

if (file.exists(stats_path)) {
  lines <- readLines(stats_path)

  # SN lines: "SN\t0\tlabel:\tvalue"
  sn_lines <- grep("^SN\\t", lines, value = TRUE)
  if (length(sn_lines) > 0) {
    sn_split <- strsplit(sn_lines, "\t", fixed = TRUE)
    sn_df <- do.call(rbind, lapply(sn_split, function(x) {
      # Expect: x[1]="SN", x[2]=id, x[3]=label, x[4]=value
      data.frame(label = x[3], value = x[4], stringsAsFactors = FALSE)
    }))

    get_sn <- function(lbl) {
      row <- sn_df$label == lbl
      if (any(row)) num(sn_df$value[row][1]) else NA_real_
    }

    n_samples            <- get_sn("number of samples")
    n_records            <- get_sn("number of records")
    n_snps               <- get_sn("number of SNPs")
    n_indels             <- get_sn("number of indels")
    n_multiallelic_sites <- get_sn("number of multiallelic sites")
  }

  # TSTV lines: "TSTV\tbin\tTS\tTV\tTS/TV ..."
  tstv_lines <- grep("^TSTV\\t", lines, value = TRUE)
  if (length(tstv_lines) > 0) {
    tstv_split <- strsplit(tstv_lines, "\t", fixed = TRUE)
    ts_vals <- num(sapply(tstv_split, function(x) if (length(x) >= 3) x[3] else NA))
    tv_vals <- num(sapply(tstv_split, function(x) if (length(x) >= 4) x[4] else NA))
    ts_sum  <- sum(ts_vals, na.rm = TRUE)
    tv_sum  <- sum(tv_vals, na.rm = TRUE)
    tstv_ratio <- if (is.finite(ts_sum) && is.finite(tv_sum) && tv_sum > 0) ts_sum / tv_sum else NA_real_
  }
} else {
  message("WARNING: bcftools stats file not found: ", stats_path)
}

# -------------------------------------------------------------
# 2) vcftools outputs (opcionales; todos con fallback a NA)
# -------------------------------------------------------------
# Missingness por sitio
lmiss_path <- paste0(base, ".lmiss")
mean_site_missing <- NA_real_
if (file.exists(lmiss_path)) {
  lmiss <- safe_read_tsv(lmiss_path)
  # Columna esperada: F_MISS
  if (!is.null(lmiss) && "F_MISS" %in% names(lmiss)) {
    mean_site_missing <- mean(lmiss$F_MISS, na.rm = TRUE)
  }
}

# Missingness por individuo
imiss_path <- paste0(base, ".imiss")
mean_indv_missing <- max_indv_missing <- NA_real_
if (file.exists(imiss_path)) {
  imiss <- safe_read_tsv(imiss_path)
  if (!is.null(imiss) && "F_MISS" %in% names(imiss)) {
    mean_indv_missing <- mean(imiss$F_MISS, na.rm = TRUE)
    max_indv_missing  <- max(imiss$F_MISS, na.rm = TRUE)
  }
}

# Profundidad por sitio
ldepth_mean_path <- paste0(base, ".ldepth.mean")
mean_site_depth <- NA_real_
if (file.exists(ldepth_mean_path)) {
  # Columns: CHROM POS MEAN_DEPTH
  ldepth <- safe_read_tsv(ldepth_mean_path, col_names = TRUE)
  # Si no trae encabezado, fuerza nombres
  if (!"MEAN_DEPTH" %in% names(ldepth) && ncol(ldepth) >= 3) {
    names(ldepth)[1:3] <- c("CHROM","POS","MEAN_DEPTH")
  }
  if ("MEAN_DEPTH" %in% names(ldepth)) {
    mean_site_depth <- mean(ldepth$MEAN_DEPTH, na.rm = TRUE)
  }
}

# Profundidad por individuo
idepth_path <- paste0(base, ".idepth")
mean_indv_depth <- min_indv_depth <- max_indv_depth <- NA_real_
if (file.exists(idepth_path)) {
  idepth <- safe_read_tsv(idepth_path)
  # Columns esperadas: INDV, N_SITES, MEAN_DEPTH
  if ("MEAN_DEPTH" %in% names(idepth)) {
    mean_indv_depth <- mean(idepth$MEAN_DEPTH, na.rm = TRUE)
    min_indv_depth  <- min(idepth$MEAN_DEPTH, na.rm = TRUE)
    max_indv_depth  <- max(idepth$MEAN_DEPTH, na.rm = TRUE)
  }
}

# Calidad por sitio
lqual_path <- paste0(base, ".lqual")
mean_site_qual <- median_site_qual <- NA_real_
if (file.exists(lqual_path)) {
  lqual <- safe_read_tsv(lqual_path, col_names = TRUE)
  if (!"QUAL" %in% names(lqual) && ncol(lqual) >= 3) {
    names(lqual)[1:3] <- c("CHROM","POS","QUAL")
  }
  if ("QUAL" %in% names(lqual)) {
    mean_site_qual   <- mean(lqual$QUAL, na.rm = TRUE)
    median_site_qual <- median(lqual$QUAL, na.rm = TRUE)
  }
}

# Frecuencias alelicas (freq2) -> MAF
frq_path <- paste0(base, ".frq")
mean_maf <- median_maf <- NA_real_
if (file.exists(frq_path)) {
  frq <- safe_read_tsv(frq_path, col_names = FALSE)
  # Estructura típica: CHROM POS N_ALLELES N_CHR (ALLELE1 FREQ1) (ALLELE2 FREQ2) ...
  if (!is.null(frq) && ncol(frq) > 6) {
    freq_cols <- seq(6, ncol(frq), by = 2)  # 6,8,10,... son frecuencias
    freqs_mat <- as.matrix(frq[, freq_cols, drop = FALSE])
    # MAF = 1 - max(freqs) (soporta multialélicos)
    row_max <- apply(freqs_mat, 1, function(z) suppressWarnings(max(as.numeric(z), na.rm = TRUE)))
    maf     <- 1 - as.numeric(row_max)
    mean_maf   <- mean(maf, na.rm = TRUE)
    median_maf <- median(maf, na.rm = TRUE)
  }
}

# -------------------------------------------------------------
# Output
# -------------------------------------------------------------
summary_tbl <- tibble::tibble(
  prefix                 = prefix,
  vcf_type               = vcf_type,
  n_samples              = n_samples,
  n_records              = n_records,
  n_snps                 = n_snps,
  n_indels               = n_indels,
  n_multiallelic_sites   = n_multiallelic_sites,
  ts_sum                 = ts_sum,
  tv_sum                 = tv_sum,
  tstv_ratio             = tstv_ratio,
  mean_site_missing      = mean_site_missing,
  mean_indv_missing      = mean_indv_missing,
  max_indv_missing       = max_indv_missing,
  mean_site_depth        = mean_site_depth,
  mean_indv_depth        = mean_indv_depth,
  min_indv_depth         = min_indv_depth,
  max_indv_depth         = max_indv_depth,
  mean_site_qual         = mean_site_qual,
  median_site_qual       = median_site_qual,
  mean_maf               = mean_maf,
  median_maf             = median_maf
)

dir.create(dirname(outfile_csv), showWarnings = FALSE, recursive = TRUE)
readr::write_csv(summary_tbl, outfile_csv)

message("VCF summary written: ", outfile_csv)
sink()