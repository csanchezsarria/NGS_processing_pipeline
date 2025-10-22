#!/usr/bin/env Rscript

# -------------------------------------------------------------
# Global depth analysis across samples (multipage, batched)
# -------------------------------------------------------------
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(rlang)
})



# -------------------------
# Snakemake I/O
# -------------------------
log_file    <- snakemake@log[[1]]
sink(log_file, append = TRUE, split = TRUE)

# Snakemake inputs
infiles     <- snakemake@input
outfile_csv <- snakemake@output[["csv"]]
outfile_pdf <- snakemake@output[["pdf"]]

# Check batch size
batch_size  <- if (!is.null(snakemake@params[["batch_size"]])) {
  as.integer(snakemake@params[["batch_size"]])
} else 50

# Check order_by
order_by    <- snakemake@params[["order_by"]]
if (is.null(order_by) || !nzchar(order_by)) order_by <- "mean_depth"

# Parse booleans like "True"/"false"/"1"/"yes" to logical
parse_bool <- function(x, default = TRUE) {
  if (is.null(x)) return(default)
  tolower(as.character(x)) %in% c("true","t","1","yes")
}

# Input of decreasing
decreasing  <- parse_bool(snakemake@params[["decreasing"]], default = TRUE)

# Informative message
message("Merging per-sample CSVs (n = ", length(infiles), ")")



# -------------------------
# Read and merge per-sample CSV summaries
# -------------------------
# Reads
all_stats <- lapply(infiles, function(f) {
  sample_name <- gsub("\\.bam_depth\\.csv$", "", basename(f))
  d <- read_csv(f, show_col_types = FALSE)
  d$sample <- sample_name
  d
})

# Merges
df <- bind_rows(all_stats)

# Persist combined CSV
write_csv(df, outfile_csv)

# Informative message
message("Combined CSV written: ", outfile_csv)



# -------------------------
# Validate/prepare ordering column
# -------------------------
if (!order_by %in% names(df)) {
  stop("Column '", order_by, "' not found in data.")
}
# Ensure numeric column for plotting
if (!is.numeric(df[[order_by]])) {
  suppressWarnings(df[[order_by]] <- as.numeric(df[[order_by]]))
}



# -------------------------
# Global ordering across ALL batches
# -------------------------
df_ord <- df %>% arrange(desc(.data[[order_by]]))
df_ord <- df_ord %>% mutate(sample = factor(sample, levels = sample))

# Count the number of rows
n <- nrow(df_ord)

# Check
if (n == 0) stop("No rows to plot in global summary.")



# -------------------------
# Compute a global axis limit shared by all batches
# For depth-like metrics, clip at [0, max]. Adjust if you ever plot signed metrics.
# -------------------------
global_y_min <- 0
global_y_max <- max(df_ord[[order_by]], na.rm = TRUE)
if (!is.finite(global_y_max)) {
  stop("Global max for '", order_by, "' is not finite.")
}

# Informative message
message("Multipage PDF: ", outfile_pdf)
message("Samples: ", n, " | Batch size: ", batch_size, " | Number of batches: ", ceiling(n / batch_size))



# -------------------------
# Batch indices (respect the already sorted global order)
# -------------------------
idx_list <- split(seq_len(n), ceiling(seq_len(n) / batch_size))
nbatch   <- length(idx_list)



# -------------------------
# Plots
# -------------------------
pdf(outfile_pdf, width = 10, height = 6, onefile = TRUE)
on.exit(dev.off(), add = TRUE)

for (i in seq_along(idx_list)) {

  sub <- df_ord[idx_list[[i]], ]

  p <- ggplot(sub, aes(x = sample, y = !!sym(order_by))) +
    geom_bar(stat = "identity", fill = "steelblue") +
    scale_y_continuous(limits = c(global_y_min, global_y_max), expand = expansion(mult = c(0, 0.02))) +
    coord_flip() +
    theme_classic() +
    labs(title = paste0("Mean depth per sample - batch ", i, "/", nbatch),
      x = "Sample", y = order_by) +
    theme(axis.text.y = element_text(color = "black", size = 5))

  print(p)
}

# Informative message
message("Global BAM depth plotting completed!")
sink()