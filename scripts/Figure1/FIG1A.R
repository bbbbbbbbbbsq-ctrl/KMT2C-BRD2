source("scripts/annotations.R", local=TRUE)
library(tidyverse)
library(scales)
out_dir <- "results/F1"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

freq_df <- read.csv("data/F1/1A.csv") %>%
  transmute(cancer=Cancer_type,n_total=Total_samples,n_mutated=Mutated_samples) %>%
  mutate(
    freq = n_mutated / n_total,
    pct_label = scales::percent(freq, accuracy = 0.01),
    frac_label = paste0(n_mutated, "/", n_total, " (", pct_label, ")"),
    freq_percent = round(100 * freq, 2)
  ) %>%
  arrange(desc(freq)) %>%
  mutate(cancer = factor(cancer, levels = rev(unique(cancer))))
median_freq <- median(freq_df$freq)
n_cancers   <- nrow(freq_df)
n_patients  <- sum(freq_df$n_total)
p <- ggplot(freq_df, aes(x = cancer, y = freq)) +
  geom_segment(aes(xend = cancer, y = 0, yend = freq, color = freq), linewidth = 1.1) +
  geom_point(aes(color = freq), size = 2.6) +
  coord_flip() +
  geom_text(aes(label = frac_label), hjust = -0.18, size = 2.5,
            fontface = "bold", family = "sans", color = "black") +
  scale_color_gradient(low = "#9fc9ff", high = "#072b60", guide = "none") +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     expand = expansion(mult = c(0, 0.30))) +
  annotate("label", x = ceiling(sqrt(n_cancers)), y = mean(range(freq_df$freq)),
           label = paste0(n_cancers, " cancer types (TCGA)\n",
                          "Median: ", scales::percent(median_freq, accuracy = 0.1), "\n",
                          format(n_patients, big.mark = ","), " patients total"),
           hjust = 0, vjust = 0.5, size = 2.8, fontface = "bold",
           family = "sans", color = "grey25",
           fill = "grey96", label.size = 0.4, lineheight = 1.4) +
  theme_classic(base_size = 8, base_family = "sans") +
  labs(x = NULL, y = "% Samples with KMT2C Mutation") +
  theme(
    text = element_text(color = "black", face = "bold"),
    legend.position = "none",
    axis.text.y = element_text(color = "black", size = 8, face = "bold"),
    axis.text.x = element_text(color = "black", size = 8, face = "bold"),
    axis.title.x = element_text(size = 9, face = "bold", margin = margin(t = 6)),
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    plot.margin = margin(2, 2, 2, 2, "mm")
  )
width_mm  <- 120
height_mm <- 135
ggsave(file.path(out_dir, "1A.pdf"),
       p, width = width_mm, height = height_mm, units = "mm", device = cairo_pdf, bg = "white")
ggsave(file.path(out_dir, "1A.png"),
       p, width = width_mm, height = height_mm, units = "mm", dpi=cfg$render_dpi, bg = "white")
ggsave(file.path(out_dir, "1A.tiff"),
       p, width = width_mm, height = height_mm, units = "mm",
       dpi = cfg$render_dpi, device = "tiff", compression = "lzw", bg = "white")
cat(">>> Figure 1A v5 完成!\n")
