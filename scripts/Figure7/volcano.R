source("scripts/annotations.R", local=TRUE)

library(ggplot2); library(dplyr); library(readxl); library(ggrepel)
if (!requireNamespace("ragg", quietly = TRUE)) stop("Missing R package(s): ", paste("ragg", collapse = ", "), call. = FALSE)

QVAL_CUT <- cfg$figure7_volcano_qval_cut
LFC_CUT <- cfg$figure7_volcano_lfc_cut
TOP_VOL <- cfg$figure7_volcano_top_vol
Y_CAP <- cfg$figure7_volcano_y_cap
FONT     <- "Arial"
COL_DOWN <- "#5B8FA8"
COL_UP   <- "#C26B51"
COL_NS   <- "#D2D6DA"

in_fp   <- "data/F7/RNA.xlsx"
out_dir <- "results/F7"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

df <- as.data.frame(read_excel(in_fp))
stopifnot(all(c("gene_id", "gene_name", "log2(fc)", "qval") %in% names(df)),
          !anyNA(df$gene_id), !anyDuplicated(df$gene_id))
dat <- df %>%
  transmute(id = gene_id, gene = gene_name, log2FC = as.numeric(.data[["log2(fc)"]]), qval = as.numeric(qval))
stopifnot(all(is.finite(dat$log2FC)), all(is.finite(dat$qval)), all(between(dat$qval, 0, 1)))
dat <- dat %>%
  mutate(neglogq_raw = -log10(pmax(qval, .Machine$double.xmin)),
         capped  = neglogq_raw > Y_CAP,
         neglogq = pmin(neglogq_raw, Y_CAP),
         sig = case_when(qval < QVAL_CUT & log2FC >  LFC_CUT ~ "Up",
                         qval < QVAL_CUT & log2FC < -LFC_CUT ~ "Down",
                         TRUE ~ "NS"),
         rankscore = neglogq_raw * abs(log2FC))

if ("significant" %in% names(df) && !all((dat$sig != "NS") == (tolower(df$significant) == "yes")))
  warning("The thresholds give different calls from the source workbook.")
write.csv(as.data.frame(table(dat$sig)), file.path(out_dir, "7H_counts.csv"), row.names = FALSE)

pick_lab <- function(d) {
  d %>% slice_max(rankscore, n = TOP_VOL * 3) %>%
    arrange(desc(abs(log2FC))) %>% slice_head(n = TOP_VOL)
}
lab <- bind_rows(pick_lab(filter(dat, sig == "Up")),
                 pick_lab(filter(dat, sig == "Down")))

p <- ggplot(dat, aes(log2FC, neglogq)) +
  geom_point(data = filter(dat, !capped), aes(color = sig), size = 0.8, alpha = 0.5) +
  geom_point(data = filter(dat, capped), aes(color = sig), shape = 17, size = 1.6, alpha = 0.8) +
  geom_vline(xintercept = c(-LFC_CUT, LFC_CUT), linetype = "dashed", color = "grey60", linewidth = 0.3) +
  geom_hline(yintercept = -log10(QVAL_CUT), linetype = "dashed", color = "grey60", linewidth = 0.3) +
  geom_text_repel(data = lab, aes(label = gene, color = sig),
                  size = 3.5, fontface = "bold.italic", family = FONT,
                  box.padding = 0.7, point.padding = 0.4, max.overlaps = Inf,
                  segment.color = "grey60", segment.size = 0.3, min.segment.length = 0,
                  force = 3, show.legend = FALSE) +
  scale_color_manual(values = c(Up = COL_UP, Down = COL_DOWN, NS = COL_NS),
                     breaks = c("Up","Down"), labels = c("Up in siBRD2","Down in siBRD2"), name = NULL) +
  scale_y_continuous(limits = c(0, Y_CAP * 1.05),
                     breaks = seq(0, Y_CAP, length.out = 4),
                     labels = c(seq(0, Y_CAP, length.out = 4)[-4], paste0("\u2265", Y_CAP))) +
  labs(x = expression(bold("log"[2]*"FC  (siBRD2 / NC)")),
       y = expression(bold(-log[10]*"(qval)"))) +
  theme_classic(base_size = 13, base_family = FONT) +
  theme(text = element_text(family = FONT, face = "bold"),
        axis.text = element_text(color = "black", face = "bold"),
        axis.line = element_line(linewidth = 0.5, color = "black"),
        axis.ticks = element_line(linewidth = 0.4, color = "black"),
        legend.position = "top", legend.text = element_text(face = "bold", size = 11)) +
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1, shape = 16)))

cairo_pdf(file.path(out_dir, "7H.pdf"), width = 7, height = 6.2, family = FONT, bg = "white"); print(p); dev.off()
ragg::agg_png(file.path(out_dir, "7H.png"), width = 7, height = 6.2, units = "in", res=cfg$render_dpi, background = "white"); print(p); dev.off()
