#!/usr/bin/env Rscript
# Per-base sequencing depth across the reference, for one sample.
#
# Arguments
#   1: per-base coverage TSV from artic minion (chrom, pos, depth)
#   2: coverage mask (BED-like: chrom, start, end) -- regions masked to N
#   3: sample name, used as the title
#   4: min depth for a base to be called (the artic --min-depth threshold)
#   5: output PNG
#
# The depth shown is PRE-normalisation, i.e. what was actually sequenced.
# Variant calling sees depth capped at --normalise, so this answers "did this
# sample sequence well", not "what did clair3 see".

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(ggplot2)
  library(scales)
})

args      <- commandArgs(trailingOnly = TRUE)
cov_file  <- args[1]
mask_file <- args[2]
sample    <- args[3]
min_depth <- as.numeric(args[4])
out_png   <- args[5]

SERIES  <- "#257de0"  # categorical slot 1, validated on the light surface
TEXT_1  <- "#191919"
TEXT_2  <- "#666666"
GRID    <- "#e9e9e9"
SURFACE <- "#ffffff"
MASKED      <- "#e3e3e3"  # neutral: "not called", not "bad"
MASKED_EDGE <- "#b5b5b5"  # same band, solid, where the fill would hide it

# A sample with no alignment still has to produce a file, or the run dies here.
cov <- read_tsv(cov_file, col_types = cols(
  chrom = col_character(), pos = col_double(), depth = col_double()
))

if (nrow(cov) == 0) {
  png(out_png, width = 1600, height = 900, res = 150, bg = SURFACE)
  par(mar = c(0, 0, 0, 0)); plot.new()
  text(0.5, 0.55, sample, cex = 1.6, col = TEXT_1)
  text(0.5, 0.45, "no coverage data", cex = 1.1, col = TEXT_2)
  invisible(dev.off())
  quit(save = "no")
}

genome_len <- max(cov$pos)

# ~2,000 windows across the genome. Amplicons are ~2.5 kb, so a dropout spans
# ~25 windows and stays obvious; plotting 197k points would only make a heavier
# file. The window MINIMUM is used, not the mean: a mean would paper over a
# narrow hole inside an otherwise deep window, which is the thing worth seeing.
n_windows <- 2000
win       <- max(1, ceiling(genome_len / n_windows))

binned <- cov %>%
  mutate(window = floor((pos - 1) / win)) %>%
  group_by(window) %>%
  summarise(
    pos_mid   = mean(pos),
    depth_min = min(depth),
    .groups   = "drop"
  )

# log10 cannot show 0, and 0 is exactly what a dropout looks like. Clamp to a
# floor below the y-axis minimum so zero-depth regions sit flat on the floor
# and read as absent rather than vanishing.
floor_val <- 0.5
binned <- binned %>% mutate(depth_plot = pmax(depth_min, floor_val))

mask <- tryCatch(
  read_tsv(mask_file, col_names = c("chrom", "start", "end"),
           col_types = cols(chrom = col_character(),
                            start = col_double(), end = col_double())),
  error = function(e) NULL
)
if (is.null(mask) || nrow(mask) == 0) {
  mask <- data.frame(start = numeric(0), end = numeric(0))
}
masked_bases <- sum(mask$end - mask$start)

top <- max(binned$depth_plot, min_depth * 2)

subtitle <- sprintf(
  "%s bp reference  \u00b7  median depth %s\u00d7  \u00b7  %.1f%% of bases masked to N",
  comma(genome_len),
  comma(round(median(cov$depth))),
  100 * masked_bases / genome_len
)

p <- ggplot() +
  # Masked regions behind the data, so the line always reads on top of them.
  geom_rect(data = mask,
            aes(xmin = start, xmax = end, ymin = floor_val, ymax = top),
            fill = MASKED, alpha = 0.7) +
  geom_rect(data = mask,
            aes(xmin = start, xmax = end, ymin = top * 0.72, ymax = top),
            fill = MASKED_EDGE) +
  geom_area(data = binned, aes(x = pos_mid, y = depth_plot),
            fill = SERIES, alpha = 0.11) +
  geom_line(data = binned, aes(x = pos_mid, y = depth_plot),
            colour = SERIES, linewidth = 0.6) +
  geom_hline(yintercept = min_depth, colour = TEXT_2,
             linewidth = 0.45, linetype = "64") +
  annotate("label", x = genome_len, y = min_depth, label = sprintf("min_depth %g", min_depth),
           hjust = 1.02, vjust = -0.3, colour = TEXT_2, size = 3.1,
           fill = SURFACE, label.size = 0, label.padding = unit(0.12, "lines")) +
  scale_x_continuous(labels = comma, expand = expansion(mult = c(0.005, 0.005))) +
  scale_y_log10(labels = comma, expand = expansion(mult = c(0, 0.06))) +
  coord_cartesian(ylim = c(floor_val, top)) +
  labs(title = sample, subtitle = subtitle,
       x = "Position on reference (bp)", y = "Depth (log scale)",
       caption = "Grey bands are regions masked to N. Depth is per base before --normalise; the window minimum is plotted.") +
  theme_minimal(base_size = 12) +
  theme(
    plot.background    = element_rect(fill = SURFACE, colour = NA),
    panel.background   = element_rect(fill = SURFACE, colour = NA),
    panel.grid.major   = element_line(colour = GRID, linewidth = 0.3),
    panel.grid.minor   = element_blank(),
    axis.text          = element_text(colour = TEXT_2),
    axis.title         = element_text(colour = TEXT_2),
    plot.title         = element_text(colour = TEXT_1, face = "bold", size = 15),
    plot.subtitle      = element_text(colour = TEXT_2, size = 10.5,
                                      margin = margin(b = 12)),
    plot.caption       = element_text(colour = TEXT_2, size = 8.5, hjust = 0,
                                      margin = margin(t = 10)),
    plot.margin        = margin(16, 20, 12, 16)
  )

ggsave(out_png, p, width = 10.7, height = 6, dpi = 150, bg = SURFACE)
