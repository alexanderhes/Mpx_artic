#!/usr/bin/env Rscript
# =============================================================================
# Raw read-length distribution for one sample.
#
# Arguments
#   1: binned length histogram TSV (bin_start, bin_width, count)
#   2: read stats TSV (one row, from read_length_stats.py)
#   3: sample label, {barcode}_{sample_id}
#   4: guppyplex --min-length used for this run
#   5: output PNG path
#
# Design notes: one series, so no legend. The fill is low-opacity with a 2px
# line on top rather than a large saturated block. Grid is a solid hairline one
# step off the surface; reference lines are 1.5px dashed in the secondary text
# ink and carry their name and number. Text never wears the series colour.
# =============================================================================
suppressPackageStartupMessages(library(tidyverse))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5) {
  stop("Usage: read_length_plot.R <lengths.tsv> <stats.tsv> <sample> <min_length> <out.png>")
}
hist_file   <- args[1]
stats_file  <- args[2]
sample_name <- args[3]
min_length  <- suppressWarnings(as.numeric(args[4]))
out_png     <- args[5]

SERIES    <- "#257de0"  # categorical slot 1, validated on the light surface
TEXT_1    <- "#191919"
TEXT_2    <- "#666666"
GRID      <- "#e9e9e9"
SURFACE   <- "#ffffff"

# Types are pinned: an empty barcode leaves a header-only file, and type
# inference would then read `count` as character and break sum().
lengths <- read_tsv(hist_file, col_types = cols(
  bin_start = col_double(), bin_width = col_double(), count = col_double()
))
stats <- read_tsv(stats_file, col_types = cols(.default = col_double(),
                                               Sample = col_character()))

total_reads <- sum(lengths$count)

# An empty barcode still gets a plot, so the run has one per sample either way
if (nrow(lengths) == 0 || total_reads == 0) {
  png(out_png, width = 1600, height = 900, res = 150, bg = SURFACE)
  plot.new()
  text(0.5, 0.55, sample_name, cex = 1.6, col = TEXT_1)
  text(0.5, 0.45, "no reads", cex = 1.1, col = TEXT_2)
  invisible(dev.off())
  quit(status = 0)
}

# Plot to the 99.5th percentile so a few chimeric outliers don't flatten the
# distribution; say so in the caption rather than dropping them silently.
ordered <- lengths %>% arrange(bin_start) %>% mutate(cum = cumsum(count))
x_max <- ordered %>% filter(cum >= 0.995 * total_reads) %>% slice(1) %>% pull(bin_start)
x_max <- max(x_max, min_length * 2, 3000)
beyond <- lengths %>% filter(bin_start > x_max) %>% summarise(n = sum(count)) %>% pull(n)

med <- stats$RawLen_Median[1]
n50 <- stats$RawLen_N50[1]
mx  <- stats$RawLen_Max[1]

plot_data <- lengths %>%
  filter(bin_start <= x_max) %>%
  mutate(bin_mid = bin_start + bin_width / 2)

y_max <- max(plot_data$count)

subtitle <- sprintf(
  "%s raw reads  \u00b7  median %s bp  \u00b7  N50 %s bp  \u00b7  longest %s bp",
  format(total_reads, big.mark = ","), format(med, big.mark = ","),
  format(n50, big.mark = ","), format(mx, big.mark = ",")
)
caption <- if (beyond > 0) {
  sprintf("x-axis truncated at %s bp; %s reads (%.2f%%) are longer",
          format(x_max, big.mark = ","), format(beyond, big.mark = ","),
          100 * beyond / total_reads)
} else { NULL }

# Reference lines: the filter threshold and the median. Labels are placed at the
# top of the panel, nudged apart when the two lines sit close together.
refs <- tibble(
  x     = c(min_length, med),
  label = c(sprintf("min_length %s", format(min_length, big.mark = ",")),
            sprintf("median %s bp", format(med, big.mark = ",")))
) %>% filter(x <= x_max, !is.na(x))

# Labels sit in the headroom above the data, not over the curve. If the two
# lines are close together, stagger them vertically so the text cannot collide.
if (nrow(refs) == 2 && abs(diff(refs$x)) < 0.18 * x_max) {
  refs$vjust <- c(2.5, 0.9)
} else {
  refs$vjust <- rep(0.9, nrow(refs))
}

p <- ggplot(plot_data, aes(x = bin_mid, y = count)) +
  geom_area(fill = SERIES, alpha = 0.14) +
  geom_line(colour = SERIES, linewidth = 0.7) +
  geom_vline(data = refs, aes(xintercept = x),
             colour = TEXT_2, linewidth = 0.45, linetype = "64") +
  # geom_label, not geom_text: the surface fill keeps a neighbouring reference
  # line from cutting through the text. label.size = 0 means no border drawn.
  geom_label(data = refs, aes(x = x, y = Inf, label = label, vjust = vjust),
             hjust = -0.03, colour = TEXT_2, size = 3.1, fill = SURFACE,
             label.size = 0, label.padding = unit(0.12, "lines"),
             inherit.aes = FALSE) +
  scale_x_continuous(
    expand = expansion(mult = c(0.01, 0.04)),
    labels = scales::label_comma(), breaks = scales::breaks_pretty(n = 8)
  ) +
  # Clip the view rather than filtering rows, so no data is silently dropped
  coord_cartesian(xlim = c(0, x_max)) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.12)),
    labels = scales::label_comma(), breaks = scales::breaks_pretty(n = 5)
  ) +
  labs(
    title = sample_name, subtitle = subtitle, caption = caption,
    x = "Read length (bp)", y = "Reads"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.background    = element_rect(fill = SURFACE, colour = NA),
    panel.background   = element_rect(fill = SURFACE, colour = NA),
    panel.grid.major   = element_line(colour = GRID, linewidth = 0.35),
    panel.grid.minor   = element_blank(),
    axis.text          = element_text(colour = TEXT_2),
    axis.title         = element_text(colour = TEXT_2, size = 10),
    plot.title         = element_text(colour = TEXT_1, face = "bold", size = 15),
    plot.subtitle      = element_text(colour = TEXT_2, size = 10, margin = margin(b = 12)),
    plot.caption       = element_text(colour = TEXT_2, size = 8, hjust = 0),
    plot.margin        = margin(18, 24, 14, 18)
  )

ggsave(out_png, p, width = 10, height = 5.6, dpi = 150, bg = SURFACE)
cat("Wrote", out_png, "\n")
