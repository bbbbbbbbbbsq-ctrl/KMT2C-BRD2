source("scripts/annotations.R", local=TRUE)

library(Seurat)
library(dplyr)
library(ggplot2)
library(harmony)
library(ggpubr)
library(ggsci)

sc <- readRDS("data/F5/CRC.rds")
stopifnot(all(na.omit(sc$patient_group) %in% c("WT-like dominant","LOF-like dominant")))

cd8_cells <- subset(sc, cell_type %in% c("CD8+ T cells", "CD8_T_cells"))

DefaultAssay(cd8_cells) <- "RNA"
cd8_cells@reductions <- list()
rm(sc); gc()

cd8_cells <- NormalizeData(cd8_cells) %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = cfg$variable_features) %>%
  ScaleData(vars.to.regress = "percent.mt") %>%
  RunPCA(npcs = cfg$principal_components, verbose = FALSE)

cd8_cells <- RunHarmony(cd8_cells, group.by.vars = "PatientTypeID", reduction.use = "pca")

cd8_cells <- RunUMAP(cd8_cells, reduction = "harmony", dims = seq_len(cfg$cd8_dimensions)) %>%
  FindNeighbors(reduction = "harmony", dims = seq_len(cfg$cd8_dimensions)) %>%
  FindClusters(resolution = cfg$cluster_resolution)

table(Idents(cd8_cells))

markers <- read.csv("data/annotations/CD8_markers.csv",stringsAsFactors=FALSE)
cell_markers <- split(markers$gene, factor(markers$subtype, levels=unique(markers$subtype)))

DimPlot(cd8_cells, reduction = "umap", label = TRUE, label.size = 5, pt.size = 0.3) +
  ggtitle("CD8+ T cell subclusters (res=0.2)")

all_markers <- unique(unlist(cell_markers))
all_markers <- all_markers[all_markers %in% rownames(cd8_cells)]

DotPlot(cd8_cells, features = all_markers) +
  RotatedAxis() +
  theme(axis.text.x = element_text(size = 8)) +
  ggtitle("CD8 markers - resolution 0.2")

extra_markers <- study_values("Figure5/CD8_clusters.R", "extra_markers")
extra_markers <- extra_markers[extra_markers %in% rownames(cd8_cells)]

DotPlot(cd8_cells, features = c(all_markers, extra_markers)) +
  RotatedAxis() +
  theme(axis.text.x = element_text(size = 7)) +
  ggtitle("All markers including γδ T - resolution 0.2")

plot_list <- list()
for (ct in names(cell_markers)) {
  genes <- cell_markers[[ct]]
  genes <- genes[genes %in% rownames(cd8_cells)]
  if (length(genes) > 0) {
    plot_list[[ct]] <- DotPlot(cd8_cells, features = genes) +
      RotatedAxis() +
      ggtitle(ct) +
      theme(axis.text.x = element_text(size = 9),
            plot.title = element_text(size = 10, face = "bold"))
  }
}
ggarrange(plotlist = plot_list, ncol = 2, nrow = 3)

key_markers <- study_values("Figure5/CD8_clusters.R", "key_markers")
key_markers <- key_markers[key_markers %in% rownames(cd8_cells)]

FeaturePlot(cd8_cells, features = key_markers, ncol = 4, pt.size = 0.1,
            order = TRUE) &
  scale_colour_gradientn(colours = c("lightgrey", "blue", "darkblue"))

clusters <- read.csv("data/annotations/CD8_clusters.csv",colClasses="character",fileEncoding="UTF-8")
new_cluster_ids <- setNames(clusters$subtype,clusters$cluster)

Idents(cd8_cells) <- "RNA_snn_res.0.2"

cd8_cells@meta.data$cd8_subtype <- new_cluster_ids[as.character(cd8_cells$RNA_snn_res.0.2)]

table(cd8_cells$cd8_subtype)

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
  library(ggsci)
  library(dplyr)
  library(ggrepel)
})

pub_theme_umap <- theme_classic(base_size = 8, base_family = "sans") +
  theme(
    text              = element_text(color = "black", face = "bold"),
    axis.text         = element_blank(),
    axis.ticks        = element_blank(),
    axis.line         = element_blank(),
    panel.border      = element_rect(color = "black", fill = NA, linewidth = 0.6),
    axis.title        = element_text(size = 8, face = "bold"),
    plot.title        = element_text(size = 9, face = "bold", hjust = 0.5, margin = margin(b = 6)),
    legend.title      = element_blank(),
    legend.text       = element_text(size = 7, face = "bold"),
    legend.key.size   = unit(4, "mm"),
    plot.margin       = margin(2, 2, 2, 2, "mm")
  )

cd8_umap <- as.data.frame(Embeddings(cd8_cells, "umap"))
colnames(cd8_umap)[1:2] <- c("UMAP_1", "UMAP_2")
cd8_umap$cd8_subtype <- cd8_cells$cd8_subtype
cd8_umap$patient_group <- cd8_cells$patient_group

label_pos <- cd8_umap %>%
  group_by(cd8_subtype) %>%
  summarise(
    UMAP_1 = median(UMAP_1),
    UMAP_2 = median(UMAP_2)
  ) %>%
  mutate(
    label_text = dplyr::case_when(
      cd8_subtype == "Tissue-resident memory T cells" ~ "Tissue-resident\nmemory T cells",
      cd8_subtype == "Central memory T cells" ~ "Central\nmemory T cells",
      cd8_subtype == "Effector memory T cells" ~ "Effector\nmemory T cells",
      cd8_subtype == "Pre-exhausted T cells" ~ "Pre-exhausted\nT cells",
      TRUE ~ as.character(cd8_subtype)
    )
  )

my_cols <- pal_npg("nrc")(length(unique(cd8_umap$cd8_subtype)))
names(my_cols) <- levels(cd8_umap$cd8_subtype)

p_all <- ggplot(cd8_umap, aes(x = UMAP_1, y = UMAP_2, color = cd8_subtype)) +
  geom_point(size = 0.15, alpha = 0.9) +
  scale_color_manual(values = my_cols) +
  geom_label_repel(
    data = label_pos,
    mapping = aes(x = UMAP_1, y = UMAP_2, label = label_text),
    inherit.aes = FALSE,
    size = 2.5,
    fontface = "bold",
    fill = "white",
    color = "black",
    label.size = 0.4,
    box.padding = 0.8,
    point.padding = 0.5,
    force = 3,
    max.overlaps = Inf,
    min.segment.length = 0,
    segment.color = "grey60",
    segment.size = 0.5
  ) +
  coord_fixed(ratio = 1) +
  pub_theme_umap +
  labs(x = "UMAP 1", y = "UMAP 2", title = "All Samples")

p_wt <- ggplot(subset(cd8_umap, patient_group == "WT-like dominant"),
               aes(x = UMAP_1, y = UMAP_2, color = cd8_subtype)) +
  geom_point(size = 0.15, alpha = 0.9) +
  scale_color_manual(values = my_cols) +
  coord_fixed(ratio = 1) +
  pub_theme_umap +
  labs(x = "UMAP 1", y = "UMAP 2", title = "WT-like dominant")

p_lof <- ggplot(subset(cd8_umap, patient_group == "LOF-like dominant"),
                aes(x = UMAP_1, y = UMAP_2, color = cd8_subtype)) +
  geom_point(size = 0.15, alpha = 0.9) +
  scale_color_manual(values = my_cols) +
  coord_fixed(ratio = 1) +
  pub_theme_umap +
  labs(x = "UMAP 1", y = "UMAP 2", title = "LOF-like dominant")

p_combined <- (p_all / (p_wt | p_lof)) +
  plot_layout(heights = c(1.3, 1), guides = 'collect') &
  theme(
    legend.position = "right",
    text = element_text(face = "bold", color = "black"),
    legend.text = element_text(size = 7, face = "bold")
  )
print(p_combined)
out_dir <- "results/F5"
if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
out_file_base <- file.path(out_dir, "Fig_CD8_UMAP_Combined_Ultimate")

ggsave(paste0(out_file_base, ".png"), plot = p_combined,
       width = 140, height = 150, units = "mm", dpi=cfg$render_dpi, bg = "white")

ggsave(paste0(out_file_base, ".pdf"), plot = p_combined,
       width = 140, height = 150, units = "mm",
       device = cairo_pdf, bg = "white")

message("=== 顶级出版版 CD8 UMAP 组合图 (纯白框+完美排版+全文本加粗) 保存成功！ ===")
