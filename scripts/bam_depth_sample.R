#!/usr/bin/env Rscript

# -------------------------------------------------------------
# Per-sample depth histograms (linear and log10)
# -------------------------------------------------------------
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
})

# Snakemake I/O
log_file    <- snakemake@log[[1]]
sink(log_file, append = TRUE, split = TRUE)

infile      <- snakemake@input[[1]]
outfile_csv <- snakemake@output[["csv"]]
outfile_pdf <- snakemake@output[["pdf"]]

# Extract sample name
sample_name  <- basename(infile)
sample_name  <- gsub("_depth\\.txt$|\\.depth\\.txt$", "", sample_name)
sample_label <- gsub("\\.bam$", "", sample_name)

message("Reading depth file: ", infile)

# Read file
depth <- read_tsv(
  infile,
  col_names = c("chrom", "pos", "depth"),
  show_col_types = FALSE
)

# Stats
stats <- depth %>%
  summarise(
    mean_depth   = mean(depth),
    median_depth = median(depth),
    sd_depth     = sd(depth),
    max_depth    = max(depth),
    min_depth    = min(depth),
    n_sites      = n()
  )

# Save output
write_csv(stats, outfile_csv)

# Annotation text
stats_text <- paste0(
  "Mean depth = ", round(stats$mean_depth, 2),
  "\nMedian depth = ", round(stats$median_depth, 2),
  "\nSD = ", round(stats$sd_depth, 2),
  "\nMax = ", stats$max_depth,
  "\nMin = ", stats$min_depth
)

# Keep only positive depths for log10 (avoid -Inf)
depth_pos <- dplyr::filter(depth, depth > 0)

# Helper: open a PDF device with Cairo if available (better UTF-8 support)
open_pdf <- function(path, width, height, onefile = TRUE) {
  if (capabilities("cairo")) {
    grDevices::cairo_pdf(filename = path, width = width, height = height, onefile = onefile)
  } else {
    grDevices::pdf(file = path, width = width, height = height, onefile = onefile, useDingbats = FALSE)
  }
}

# Write both plots to a single PDF
open_pdf(outfile_pdf, width = 10, height = 6, onefile = TRUE)
on.exit(dev.off(), add = TRUE)

# Linear-scale histogram
p <- ggplot(depth, aes(x = depth)) +
  geom_histogram(binwidth = 1, fill = "steelblue", color = "black") +
  theme_classic() +
  labs(x = paste0("Depth per site for sample: ", sample_label),
       y = "Count") +
  annotate("text", x = Inf, y = Inf, label = stats_text,
           hjust = 1.05, vjust = 1.1, size = 4, color = "black") +
  theme(axis.title = element_text(size = 12, color = "black"),
        axis.text  = element_text(size = 12, color = "black"),
        axis.title.y = element_text(margin = margin(r = 5)),
        axis.title.x = element_text(margin = margin(t = 5)))

print(p)

# Log10-scale histogram
plog10 <- ggplot(depth_pos, aes(x = depth)) +
  geom_histogram(bins = 60, fill = "steelblue", color = "black") +
  scale_x_continuous(trans = "log10") +
  theme_classic() +
  labs(x = bquote("Depth per site ("*log[10]*") for sample: "*.(sample_label)),
       y = "Count") +
  annotate("text", x = Inf, y = Inf, label = stats_text,
           hjust = 1.05, vjust = 1.1, size = 4, color = "black") +
  theme(axis.title = element_text(size = 12, color = "black"),
        axis.text  = element_text(size = 12, color = "black"),
        axis.title.y = element_text(margin = margin(r = 5)),
        axis.title.x = element_text(margin = margin(t = 5)))

print(plog10)

# Informative message
message("BAM depth plotting completed for: ", sample_label)
sink()