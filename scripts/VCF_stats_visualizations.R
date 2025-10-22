#!/usr/bin/env Rscript

# 0. Load packages and opt parsers -----------------------------------------
suppressPackageStartupMessages({
  library(optparse)
  library(tidyverse)   # matches your original style
  library(grid)        # for annotate at Inf/Inf if needed
})

# List to parse
option_list <- list(
  make_option("--stats_dir",   type = "character"),
  make_option("--summary_csv", type = "character"),
  make_option("--prefix",      type = "character"),
  make_option("--output",      type = "character"),
  make_option("--maf",         type = "double"),
  make_option("--qual",        type = "double"),
  make_option("--min_depth",   type = "double"),
  make_option("--max_depth",   type = "double"),
  make_option("--missingness", type = "double")
)

# Parse opt
opt <- parse_args(OptionParser(option_list = option_list))

# Informative messages
message("stats_dir: ", opt$stats_dir)
message("summary_csv: ", opt$summary_csv)
message("output: ", opt$output)



# 1. Helpers ---------------------------------------------------------------
fmt_num <- function(x, digits = 2) format(round(x, digits), big.mark = ",", scientific = FALSE)

annot_text <- function(x, header = NULL) {
  x <- x[is.finite(x)]
  if (!length(x)) return("No data")
  parts <- c(
    if (!is.null(header)) paste0("Note: ", header) else NULL,
    paste0("Mean = ", fmt_num(mean(x))),
    paste0("Median = ", fmt_num(median(x))),
    paste0("Min = ", fmt_num(min(x))),
    paste0("Max = ", fmt_num(max(x)))
  )
  paste(parts, collapse = "\n")
}

open_pdf <- function(path, width, height, onefile = TRUE) {
  if (capabilities("cairo")) {
    grDevices::cairo_pdf(filename = path, width = width, height = height, onefile = onefile)
  } else {
    grDevices::pdf(file = path, width = width, height = height, onefile = onefile, useDingbats = FALSE)
  }
}

read_safe <- function(path, ...) if (file.exists(path)) readr::read_delim(path, delim = "\t", ...) else NULL



# 2. Setting up ---------------------------------------------------------
prefix <- opt$prefix
dir    <- opt$stats_dir
base   <- file.path(dir, prefix)

# Minor allele frequency (MAF) ------------------------------------------
maf_df <- read_delim(paste0(base, ".frq"),
  delim = "\t",
  col_names = c("chr","pos","nalleles","nchr","a1","sep"),
  skip = 1,
  show_col_types = FALSE
)

if (!is.null(maf_df)) {
  maf_df <- maf_df %>% separate(sep, into = c("a2"), sep = "\t")
  maf_df <- maf_df %>% mutate(a1 = as.numeric(a1), a2 = as.numeric(a2))
  maf_df <- maf_df %>% mutate(maf = pmin(a1, a2, na.rm = TRUE))
  message("MAF summary:")
  print(summary(maf_df$maf))
}

# Quality (Q) -------------------------------------------------------
quality <- read_delim(paste0(base, ".lqual"),
  delim = "\t",
  col_names = c("chr","pos","qual"),
  skip = 1,
  show_col_types = FALSE
)

# Depth per site (DP) -----------------------------------------------
depth_site <- read_delim(paste0(base, ".ldepth.mean"),
  delim = "\t",
  col_names = c("chr","pos","mean_depth","var_depth"),
  skip = 1,
  show_col_types = FALSE
)

# Depth per individual (DP) -----------------------------------------
ind_depth <- read_delim(paste0(base, ".idepth"),
  delim = "\t",
  col_names = c("ind","nsites","depth"),
  skip = 1,
  show_col_types = FALSE
)

# Missing data per site (missingness) -------------------------------
var_miss <- read_delim(paste0(base, ".lmiss"),
  delim = "\t",
  col_names = c("chr","pos","nchr","nfiltered","nmiss","fmiss"),
  skip = 1,
  show_col_types = FALSE
)

# Missing data per individual (missingness) -------------------------
ind_miss <- read_delim(paste0(base, ".imiss"),
  delim = "\t",
  col_names = c("ind","ndata","nfiltered","nmiss","fmiss"),
  skip = 1,
  show_col_types = FALSE
)

# Hardy-Weinberg Equilibrium (HWE) ----------------------------------
var_hwe <- read_delim(paste0(base, ".hwe"),
  delim = "\t",
  col_names = c("chr","pos","obs","exp","chi","phwe","phet","phetEx"),
  skip = 1,
  show_col_types = FALSE
)

# Heterozygosity and inbreeding coefficient -------------------------
ind_het <- read_delim(paste0(base, ".het"),
  delim = "\t",
  col_names = c("ind","ho","he","nsites","f"),
  skip = 1,
  show_col_types = FALSE
)



# 3. Plots ---------------------------------------------------------
open_pdf(opt$output, width = 10, height = 8, onefile = TRUE)
on.exit(dev.off(), add = TRUE)

# MAF plot --------------------------------------------------------------
if (!is.null(maf_df) && nrow(maf_df)) {
  MAF <- ggplot(maf_df, aes(maf)) +
    geom_density(fill = "dodgerblue1", colour = "dodgerblue3", alpha = 0.3, na.rm = TRUE) +
    geom_vline(xintercept = opt$maf, colour = "sienna3", linetype = "longdash") +
    labs(x = paste0("Minor allele frequency (MAF) - threshold = ", opt$maf), y = "Density") +
    xlim(0, 0.5) +
    theme_classic() +
    theme(axis.text = element_text(size = 12, color = "black"),
          axis.title = element_text(size = 12, color = "black")) +
    annotate("text", x = Inf, y = Inf, label = annot_text(maf_df$maf),
             hjust = 1.05, vjust = 1.1, size = 3.5)
  print(MAF)
}

# Quality plot ----------------------------------------------------------
if (!is.null(quality) && nrow(quality)) {
  quality <- quality %>% mutate(qual10 = log10(qual))
  qual_plot <- ggplot(quality, aes(qual10)) +
    geom_density(fill = "dodgerblue1", colour = "dodgerblue3", alpha = 0.3, na.rm = TRUE) +
    geom_vline(xintercept = log10(opt$qual), colour = "sienna3", linetype = "longdash") +
    labs(x = paste0("Quality log10 (Q) - threshold = ", opt$qual), y = "Density") +
    theme_classic() +
    theme(axis.text = element_text(size = 12, color = "black"),
          axis.title = element_text(size = 12, color = "black")) +
    annotate("text", x = Inf, y = Inf, label = annot_text(quality$qual),
             hjust = 1.05, vjust = 1.1, size = 3.5)
  print(qual_plot)
}

# Depth per site (mean) -------------------------------------------------
if (!is.null(depth_site) && nrow(depth_site)) {
  mean_dept <- ggplot(depth_site, aes(mean_depth)) +
    geom_density(fill = "dodgerblue1", colour = "dodgerblue3", alpha = 0.3, na.rm = TRUE) +
    geom_vline(xintercept = opt$min_depth, colour = "sienna3", linetype = "longdash") +
    geom_vline(xintercept = opt$max_depth, colour = "sienna3", linetype = "longdash") +
    labs(x = paste0("Depth per site (DP) - thresholds: ", opt$min_depth, " to ", opt$max_depth),
         y = "Density") +
    xlim(0, max(depth_site$mean_depth, na.rm = TRUE)) +
    theme_classic() +
    theme(axis.text = element_text(size = 12, color = "black"),
          axis.title = element_text(size = 12, color = "black")) +
    annotate("text", x = Inf, y = Inf, label = annot_text(depth_site$mean_depth),
             hjust = 1.05, vjust = 1.1, size = 3.5)
  print(mean_dept)

  var_dept <- ggplot(depth_site, aes(var_depth)) +
    geom_density(fill = "dodgerblue1", colour = "dodgerblue3", alpha = 0.3, na.rm = TRUE) +
    labs(x = "Variance of depth per site (DP)", y = "Density") +
    theme_classic() +
    theme(axis.text = element_text(size = 12, color = "black"),
          axis.title = element_text(size = 12, color = "black")) +
    annotate("text", x = Inf, y = Inf, label = annot_text(depth_site$var_depth),
             hjust = 1.05, vjust = 1.1, size = 3.5)
  print(var_dept)
}

# Depth per individual --------------------------------------------------
if (!is.null(ind_depth) && nrow(ind_depth)) {
  depth_ind <- ggplot(ind_depth, aes(depth)) +
    geom_density(fill = "dodgerblue1", colour = "dodgerblue3", alpha = 0.3, na.rm = TRUE) +
    labs(x = "Depth per individual", y = "Density") +
    theme_classic() +
    theme(axis.text = element_text(size = 12, color = "black"),
          axis.title = element_text(size = 12, color = "black")) +
    annotate("text", x = Inf, y = Inf, label = annot_text(ind_depth$depth),
             hjust = 1.05, vjust = 1.1, size = 3.5)
  print(depth_ind)
}

# Missingness per site --------------------------------------------------
if (!is.null(var_miss) && nrow(var_miss)) {
  v_miss <- ggplot(var_miss, aes(fmiss)) +
    geom_density(fill = "dodgerblue1", colour = "dodgerblue3", alpha = 0.3, na.rm = TRUE) +
    geom_vline(xintercept = opt$missingness, colour = "sienna3", linetype = "longdash") +
    labs(x = paste0("Missing data per site (missingness) - threshold <= ", opt$missingness),
         y = "Density") +
    theme_classic() +
    theme(axis.text = element_text(size = 12, color = "black"),
          axis.title = element_text(size = 12, color = "black")) +
    annotate("text", x = Inf, y = Inf, label = annot_text(var_miss$fmiss),
             hjust = 1.05, vjust = 1.1, size = 3.5)
  print(v_miss)
}

# Missingness per individual -------------------------------------------
if (!is.null(ind_miss) && nrow(ind_miss)) {
  miss_ind <- ggplot(ind_miss, aes(fmiss)) +
    geom_density(fill = "dodgerblue1", colour = "dodgerblue3", alpha = 0.3, na.rm = TRUE) +
    labs(x = "Missing data per individual", y = "Density") +
    theme_classic() +
    theme(axis.text = element_text(size = 12, color = "black"),
          axis.title = element_text(size = 12, color = "black")) +
    annotate("text", x = Inf, y = Inf, label = annot_text(ind_miss$fmiss),
             hjust = 1.05, vjust = 1.1, size = 3.5)
  print(miss_ind)
}

# HWE (p-values) -------------------------------------------------------
if (!is.null(var_hwe) && nrow(var_hwe)) {
  hwe_dt <- var_hwe %>%
    tidyr::gather(key = "hwe", value = "Pval", phwe, phet, phetEx)

  HWE <- ggplot(hwe_dt, aes(x = Pval, fill = hwe)) +
    geom_density(alpha = 0.4, na.rm = TRUE) +
    labs(x = "p-value", y = "Density") +
    scale_fill_manual(values = c("#FFD93D", "#CE5959", "#19376D"),
                      labels = c("HWE", "het", "hetEx")) +
    xlim(0, 1) +
    theme_classic() +
    theme(axis.text = element_text(size = 12, color = "black"),
          axis.title = element_text(size = 12, color = "black"),
          legend.position = "bottom", legend.title = element_blank())
  print(HWE)
}

# Heterozygosity / Inbreeding F ----------------------------------------
if (!is.null(ind_het) && nrow(ind_het)) {
  het_ind <- ggplot(ind_het, aes(f)) +
    geom_density(fill = "dodgerblue1", colour = "dodgerblue3", alpha = 0.3, na.rm = TRUE) +
    labs(x = "Inbreeding coefficient", y = "Density") +
    theme_classic() +
    theme(axis.text = element_text(size = 12, color = "black"),
          axis.title = element_text(size = 12, color = "black")) +
    annotate("text", x = Inf, y = Inf, label = annot_text(ind_het$f),
             hjust = 1.05, vjust = 1.1, size = 3.5)
  print(het_ind)
}

# Close
dev.off()
message("Plots written: ", opt$output)