source("scripts/annotations.R", local=TRUE)
library(Seurat)
library(harmony)
library(hdf5r)
library(Matrix)
library(patchwork)
library(ggplot2)
library(dplyr)
library(ggsci)
library(ggrepel)
library(scales)

out_dir <- "results/F5"
base_dir  <- "data/F5"
h5_path   <- file.path(base_dir, "CRC.h5")
meta_path <- file.path(base_dir, "meta.csv")

if(!file.exists(h5_path)) stop("找不到 h5 文件，请先运行'步骤1'的代码复制数据！")

message("正在读取数据...")
scRNA <- Read10X_h5(h5_path)
meta_tables <- read.csv(meta_path, row.names = 1)

sc <- CreateSeuratObject(
  counts    = scRNA,
  meta.data = meta_tables,
  project   = "CRC10X"
)

sc[["percent.mt"]] <- PercentageFeatureSet(sc, pattern = "^MT-")

hb.genes <- study_values("Figure5/annotation_UMAP.R", "hb.genes")
hb.present <- intersect(hb.genes, rownames(sc))
sc[["percent.HB"]] <- PercentageFeatureSet(sc, features = hb.present)

sc <- subset(
  sc,
  subset = nFeature_RNA > cfg$qc_min_features     &
    nFeature_RNA < cfg$qc_max_features   &
    nCount_RNA > cfg$qc_min_counts  &
    nCount_RNA    < quantile(nCount_RNA, cfg$qc_max_quantile) &
    percent.mt < cfg$qc_max_mt      &
    percent.HB < cfg$qc_max_hb
)

sc <- NormalizeData(sc)
sc <- FindVariableFeatures(sc, selection.method = "vst", nfeatures = cfg$variable_features)
sc <- ScaleData(sc, vars.to.regress = "percent.mt", verbose = FALSE)
sc <- RunPCA(sc, npcs = cfg$principal_components, verbose = FALSE)

sc$group <- ifelse(sc$SPECIMEN_TYPE == "N", "normal", "tumor")

sc <- RunHarmony(
  object        = sc,
  group.by.vars = "group",
  reduction.use = "pca",
  dims.use      = seq_len(cfg$principal_components),
  verbose       = FALSE
)

dims.use <- seq_len(cfg$crc_dimensions)
sc <- RunUMAP(sc, reduction = "harmony", dims = dims.use, verbose = FALSE)
sc <- FindNeighbors(sc, reduction = "harmony", dims = dims.use)
sc <- FindClusters(sc, resolution = cfg$cluster_resolution, verbose = FALSE)

p_cluster <- DimPlot(
  sc,
  reduction = "umap",
  group.by = "seurat_clusters",
  pt.size = 0.15,
  label = TRUE,
  label.size = 4,
  repel = TRUE
) +

  theme_classic(base_size = 8) +

  theme(
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),

    axis.text = element_text(size = 7),
    axis.title = element_text(size = 9, face = "bold"),

    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.8
    ),

    legend.title = element_blank(),
    legend.text = element_text(size = 7),

    plot.title = element_blank()
  ) +

  labs(x = "UMAP 1", y = "UMAP 2")

ggsave(
  filename = file.path(out_dir, "Fig1B_UMAP_by_Cluster.png"),
  plot = p_cluster,
  width = 6.5,
  height = 5.5,
  dpi = 300,
  bg = "white"
)

ggsave(
  filename = file.path(out_dir, "Fig1B_UMAP_by_Cluster.pdf"),
  plot = p_cluster,
  width = 6.5,
  height = 5.5,
  bg = "white",
  useDingbats = FALSE
)

message("Fig1B (UMAP by Cluster) saved successfully (PNG + PDF)")
new.ids <- study_values("Figure5/annotation_UMAP.R", "new.ids")
names(new.ids) <- levels(sc)
sc <- RenameIdents(sc, new.ids)
sc$cell_type <- Idents(sc)

library(ggplot2)
library(dplyr)
library(ggrepel)
library(ggsci)
library(Seurat)

umap_df <- as.data.frame(Embeddings(sc, "umap"))
colnames(umap_df)[1:2] <- c("UMAP_1", "UMAP_2")

umap_df$cell_type <- sc$cell_type
umap_df$group <- sc$group

levels_order <- study_values("Figure5/annotation_UMAP.R", "levels_order")

umap_df$cell_type <- factor(umap_df$cell_type, levels = levels_order)

my_cols <- pal_npg("nrc")(10)
names(my_cols) <- levels_order

label_pos <- umap_df %>%
  group_by(cell_type) %>%
  summarise(
    UMAP_1 = median(UMAP_1),
    UMAP_2 = median(UMAP_2)
  )

p1 <- ggplot(umap_df, aes(UMAP_1, UMAP_2, color = cell_type)) +

  geom_point(size = 0.15, alpha = 0.9) +

  scale_color_manual(values = my_cols) +

  geom_label_repel(
    data = label_pos,
    aes(label = cell_type),
    size = 4,
    fontface = "bold",
    fill = "white",
    color = "black",
    label.size = 0.2,
    box.padding = 0.4,
    segment.color = "grey60"
  ) +

  theme_classic(base_size = 8) +

  theme(
    axis.title = element_text(size = 9, face = "bold"),
    axis.text = element_text(size = 7),

    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),

    legend.position = "none",
    plot.title = element_blank(),

    plot.background = element_rect(fill = "white"),
    panel.background = element_rect(fill = "white")
  ) +

  labs(x = "UMAP 1", y = "UMAP 2")

markers.use <- study_values("Figure5/annotation_UMAP.R", "markers.use")

p3 <- DotPlot(sc, features = markers.use, group.by = "cell_type") +

  coord_flip() +

  scale_color_gradientn(colors = c("#2c7bb6", "white", "#d7191c")) +

  theme_classic(base_size = 8) +

  theme(
    axis.title = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    axis.text.y = element_text(size = 8),

    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),

    plot.title = element_blank()
  )

out_dir <- "results/F5"
if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

ggsave(file.path(out_dir, "Fig1_UMAP_FINAL.png"),
       p1, width = 6.5, height = 5.5, dpi = 300, bg = "white")

ggsave(file.path(out_dir, "Fig1_UMAP_FINAL.pdf"),
       p1, width = 6.5, height = 5.5, bg = "white")

ggsave(file.path(out_dir, "Fig3_DotPlot_FINAL.png"),
       p3, width = 6.5, height = 9, dpi = 300, bg = "white")

ggsave(file.path(out_dir, "Fig3_DotPlot_FINAL.pdf"),
       p3, width = 6.5, height = 9, bg = "white")

p_id <- DimPlot(
  sc,
  reduction = "umap",
  group.by = "orig.ident",
  pt.size = 0.15
) +

  theme_classic(base_size = 8) +

  theme(
    plot.background = element_rect(fill = "white"),
    panel.background = element_rect(fill = "white"),

    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.line = element_blank(),

    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.8
    ),

    legend.title = element_blank(),
    legend.text = element_text(size = 7),

    plot.title = element_blank(),

    axis.title = element_text(size = 9, face = "bold")
  ) +

  labs(x = "UMAP 1", y = "UMAP 2")

if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

ggsave(
  filename = file.path(out_dir, "Fig1A_UMAP_by_ID.png"),
  plot = p_id,
  width = 6.5,
  height = 5.5,
  dpi = 300,
  bg = "white"
)

ggsave(
  filename = file.path(out_dir, "Fig1A_UMAP_by_ID.pdf"),
  plot = p_id,
  width = 6.5,
  height = 5.5,
  bg = "white",
  useDingbats = FALSE
)

message("Fig1A saved successfully (PNG + PDF)")
