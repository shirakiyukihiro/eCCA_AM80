# ============================================================
# Figure 8N — orthotopic IoTB model, triple combination
#
# Study      : Identification of Meflin+ fibroblast subsets in the biliary
#              stroma reveals a therapeutic strategy for extrahepatic
#              cholangiocarcinoma.
# Repository : eCCA_AM80  (https://github.com/shirakiyukihiro/eCCA_AM80)
#
# Purpose    : Waterfall plot of the change in tumour burden, and the
#              pathological complete response (pCR) rate compared by
#              Fisher's exact test, for Am80 + Chemo + aPD-L1 versus
#              DMSO + Chemo + aPD-L1 in the orthotopic IoTB model.
# Figure(s)  : Figure 8N.  (8M is the treatment schedule; 8O is
#              representative H&E and needs no analysis.)
# Input      : data/IoTB_triple_combination.csv.
# Output     : output/Fig8N.pdf, output/Fig8N_stats.txt.
#
# Paths have been made relative for public release: place input files
# in ./data and write outputs to ./output (create these folders, or edit
# the paths below).
# ============================================================
#
# Data file: IoTB_triple_combination.csv  (one row per mouse, n = 20)
#   mouse          mouse identifier as recorded. Batch-1 ids are written
#                  1-4, 2-2, ... ; the source workbook writes the cage
#                  number as a circled numeral. Kept ASCII so the file
#                  reads in any locale.
#   batch          1 or 2; the experiment was run as two batches and the
#                  two are pooled, 5 + 5 per group
#   source_label   the label used in the source workbook
#                  (A+GCD / A = Am80 arm;  D+GCD / B = DMSO arm)
#   group          treatment arm as named in the manuscript
#   volume_pre     tumour volume before treatment
#   volume_post    tumour volume at the endpoint
#                  (units as recorded in the source workbook; only the
#                   ratio of the two is used here)
#   percent_change 100 * volume_post / volume_pre - 100
#   pCR            1 when volume_post == 0 (no viable tumour), else 0
#
# Note on the y axis: one mouse in the DMSO arm reached +273.9%. The
# published panel truncates the axis. Y_MAX below sets where it is cut;
# bars beyond it are drawn to the cut and labelled with their true value,
# so nothing is hidden without being stated.
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(grid)   # unit()
})
if (file.exists("00_plot_style.R")) source("00_plot_style.R")

IN     <- "data/IoTB_triple_combination.csv"
OUTDIR <- "output"
Y_MAX  <- 150   # y-axis cut, in percent
dir.create(OUTDIR, showWarnings = FALSE)

d <- read.csv(IN, stringsAsFactors = FALSE)
stopifnot(nrow(d) == 20, all(table(d$group) == 10))

# recompute from the volumes rather than trusting the stored column
d$percent_change_chk <- 100 * d$volume_post / d$volume_pre - 100
stopifnot(max(abs(d$percent_change_chk - d$percent_change)) < 1e-6)
stopifnot(all(d$pCR == as.integer(d$volume_post == 0)))

# ---- pCR rate, Fisher's exact test ---------------------------------
tab <- table(factor(d$group), factor(d$pCR, levels = c(1, 0),
                                     labels = c("pCR", "no pCR")))
ft <- fisher.test(tab)

# ---- waterfall ------------------------------------------------------
# All 20 mice on one axis, ordered by percent change, coloured by arm.
d <- d[order(-d$percent_change), ]
d$x <- seq_len(nrow(d))
d$y_draw <- pmin(d$percent_change, Y_MAX)
d$clipped <- d$percent_change > Y_MAX

cols <- c("Am80 + Chemo + aPD-L1" = "#D55E00",
          "DMSO + Chemo + aPD-L1" = "#999999")

p <- ggplot(d, aes(x = x, y = y_draw, fill = group)) +
  geom_col(width = 0.75, colour = "grey35", linewidth = 0.25) +
  geom_hline(yintercept = 0, colour = "black", linewidth = 0.3) +
  geom_hline(yintercept = -100, linetype = "dotted",
             colour = "grey40", linewidth = 0.3) +
  geom_text(data = d[d$clipped, ],
            aes(y = Y_MAX, label = sprintf("%.0f%%", percent_change)),
            angle = 90, hjust = -0.12, size = 2.5, colour = "black") +
  scale_fill_manual(values = cols) +
  scale_y_continuous(
    name   = "Change in tumor burden (%)",
    breaks = seq(-100, Y_MAX, by = 50),
    expand = expansion(mult = c(0.02, 0.22))
  ) +
  coord_cartesian(ylim = c(-100, Y_MAX), clip = "off") +
  theme_classic(base_size = 10) +
  theme(
    axis.title.x    = element_blank(),
    axis.text.x     = element_blank(),
    axis.ticks.x    = element_blank(),
    axis.title.y    = element_text(size = 9, colour = "black"),
    axis.text.y     = element_text(size = 9, colour = "black"),
    axis.line       = element_line(colour = "black"),
    legend.position = "top",
    legend.title    = element_blank(),
    legend.text     = element_text(size = 8, colour = "black"),
    legend.key.size = unit(3.2, "mm"),
    legend.margin   = margin(0, 0, 0, 0),
    plot.margin     = margin(10, 6, 6, 6)
  )

ggsave(file.path(OUTDIR, "Fig8N.pdf"), p, width = 4.4, height = 2.8)

# ---- report ---------------------------------------------------------
con <- file(file.path(OUTDIR, "Fig8N_stats.txt"), open = "wt")
sink(con)
cat("Figure 8N - orthotopic IoTB model, triple combination\n")
cat("n = ", nrow(d), " (", paste(sprintf("%s: %d", names(table(d$group)),
    as.integer(table(d$group))), collapse = "; "), ")\n\n", sep = "")
cat("pCR (no viable tumour at endpoint)\n"); print(tab); cat("\n")
for (g in rownames(tab))
  cat(sprintf("  %-26s %d/%d  (%.0f%%)\n", g, tab[g, "pCR"], sum(tab[g, ]),
              100 * tab[g, "pCR"] / sum(tab[g, ])))
cat("\nFisher's exact test (two-sided)\n")
cat(sprintf("  p = %.4f\n", ft$p.value))
cat(sprintf("  odds ratio (conditional MLE) = %.3f  [95%% CI %.3f, %.3f]\n",
            ft$estimate, ft$conf.int[1], ft$conf.int[2]))
cat("\nChange in tumour burden (%), per mouse, ordered\n")
print(d[, c("mouse", "batch", "group", "volume_pre", "volume_post",
            "percent_change", "pCR")], row.names = FALSE, digits = 6)
cat(sprintf("\nY axis cut at %+.0f%%; %d bar(s) exceed it and are labelled.\n",
            Y_MAX, sum(d$clipped)))
sink(); close(con)
cat(readLines(file.path(OUTDIR, "Fig8N_stats.txt")), sep = "\n")
