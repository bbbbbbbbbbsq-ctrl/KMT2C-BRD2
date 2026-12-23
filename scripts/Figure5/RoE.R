dir.create("results/F5",recursive=TRUE,showWarnings=FALSE)
suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

sc <- readRDS("data/F5/CRC.rds")
stopifnot(all(na.omit(sc$patient_group) %in% c("WT-like dominant","LOF-like dominant")))

stopifnot(all(c("cell_type", "patient_group") %in% colnames(sc@meta.data)))

meta <- sc@meta.data
meta$patient_group <- factor(meta$patient_group,
                             levels = c("WT-like dominant", "LOF-like dominant"))

source("scripts/annotations.R", local=TRUE)
new.ids <- study_values("Figure5/RoE.R", "new.ids")
names(new.ids) <- levels(sc)
sc <- RenameIdents(sc, new.ids)
sc$cell_type <- Idents(sc)

ct_order <- study_values("Figure5/RoE.R", "ct_order")
sc$cell_type <- factor(sc$cell_type, levels = ct_order)
Idents(sc) <- "cell_type"

suppressPackageStartupMessages({
  library(Seurat);  library(dplyr);  library(tidyr)
  library(ggplot2); library(scales); library(patchwork)
  library(ggrepel)
})

pub_theme <- theme_classic(base_size = 7, base_family = "sans") +
  theme(
    text              = element_text(color = "black"),
    axis.text         = element_text(color = "black", size = 7),
    axis.title        = element_text(color = "black", size = 8),
    axis.line         = element_line(linewidth = 0.3, color = "black"),
    axis.ticks        = element_line(linewidth = 0.3, color = "black"),
    axis.ticks.length = unit(1, "mm"),
    legend.title      = element_text(size = 7, color = "black"),
    legend.text       = element_text(size = 6, color = "black"),
    legend.key.size   = unit(3, "mm"),
    legend.background = element_blank(),
    plot.margin       = margin(2, 4, 2, 2, "mm")
  )

sc$patient_group <- factor(sc$patient_group,
                           levels = c("WT-like dominant", "LOF-like dominant"))

tab <- table(sc$cell_type, sc$patient_group)
chi <- suppressWarnings(chisq.test(tab))
roe <- tab / chi$expected

roe_df <- as.data.frame.table(roe, responseName = "RoE")
colnames(roe_df)[1:2] <- c("cell_type", "patient_group")
roe_df$n_obs  <- as.vector(tab)
roe_df$stdres <- as.vector(chi$stdres)
roe_df$p_chi  <- 2 * pnorm(abs(roe_df$stdres), lower.tail = FALSE)

ct_p <- roe_df %>%
  dplyr::filter(patient_group == "LOF-like dominant") %>%
  dplyr::mutate(p_adj = p.adjust(p_chi, method = "BH")) %>%
  dplyr::select(cell_type, p_adj)
roe_df <- dplyr::left_join(roe_df, ct_p, by = "cell_type")

roe_df$sig <- dplyr::case_when(
  roe_df$p_adj < 0.001 ~ "***",
  roe_df$p_adj < 0.01  ~ "**",
  roe_df$p_adj < 0.05  ~ "*",
  TRUE ~ "ns"
)
roe_df$sig <- factor(roe_df$sig, levels = c("ns", "*", "**", "***"))

library(ggplot2)

if (!"class" %in% colnames(roe_df)) {
  roe_df$class <- cut(roe_df$RoE,
                      breaks = c(-Inf, 0.2, 0.8, 1, Inf),
                      labels = c("+/-", "+", "++", "+++"),
                      right = FALSE)
}

class_cols <- c("+/-" = "#E8E8E8",
                "+"   = "#FFE0B2",
                "++"  = "#F4A582",
                "+++" = "#B2182B")

p_class <- ggplot(roe_df, aes(x = patient_group, y = cell_type)) +
  geom_tile(aes(fill = class), color = "white", linewidth = 0.5) +
  geom_text(aes(label = as.character(class)),
            size = 2.8, fontface = "bold", family = "sans",
            color = ifelse(roe_df$class == "+++", "white", "black")) +
  scale_fill_manual(values = class_cols, name = "Ro/e level",
                    labels = c("+/-  (< 0.2)", "+   (0.2 - 0.8)",
                               "++  (0.8 - 1.0)", "+++ (\u2265 1.0)"),
                    drop = FALSE) +
  scale_x_discrete(position = "top", expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 7, base_family = "sans") +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.4),
    axis.text.x = element_text(face = "bold", size = 7, color = "black", margin = margin(b = 2)),
    axis.text.y = element_text(face = "bold", size = 7, color = "black"),
    axis.ticks = element_blank(),
    legend.title = element_text(face = "bold", size = 7, color = "black"),
    legend.text = element_text(size = 6, color = "black"),
    legend.key.size = unit(3, "mm"),
    plot.margin = margin(2, 4, 2, 2, "mm")
  )

print(p_class)

ggsave("results/F5/RoE_heatmap_classSymbol_Pub_NoTitle.pdf",
       p_class, width = 85, height = 80, units = "mm", device = cairo_pdf)

ggsave("results/F5/RoE_heatmap_classSymbol_Pub_NoTitle.png",
       p_class, width = 85, height = 80, units = "mm", dpi=cfg$render_dpi)
