library(dplyr)
library(ggplot2)
library(rstatix)
source("scripts/annotations.R",local=TRUE)

df <- read.csv("data/F1/1E.csv",colClasses=c(ID="character"))
stopifnot(all(c("ID","Cancer","MUT","KMT2C") %in% names(df)),
          !anyNA(df[c("ID","Cancer","MUT","KMT2C")]), !anyDuplicated(df$ID),
          all(nzchar(df$ID)),all(nzchar(df$Cancer)),!("PanCancer" %in% df$Cancer),
          all(df$MUT %in% c(0,1)), all(is.finite(df$KMT2C)))
df <- df %>% transmute(ID,label=Cancer,KMT2C,
                       Group=factor(if_else(MUT==1,"MUT","WT"),levels=c("WT","MUT")))
df_all <- bind_rows(df,mutate(df,label="PanCancer"))
keep_types <- c("PanCancer", "CRC", "UCEC", "STAD")
FS_AXIS    <- 13.5
FS_TITLE   <- 14.5
FS_SIGNIF  <- 5.5
FS_LEGEND  <- 10
group_colors <- c("WT" = "#A8B5C4", "MUT" = "#D4A04C")
plot_font_family <- "Arial"
output_dir <- "results/F1"
dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
df_e <- df_all %>% filter(label %in% keep_types)
df_e$label <- factor(df_e$label, levels = keep_types)
stopifnot(all(table(df_e$label,df_e$Group)>0))
stats_e <- df_e %>%
  group_by(label) %>%
  wilcox_test(KMT2C ~ Group,alternative="two.sided",paired=FALSE) %>%
  add_significance("p") %>%
  mutate(annotation=p.signif) %>%
  ungroup()
write.csv(stats_e,file.path(output_dir,"1E.csv"),row.names=FALSE)
df_e_box <- df_e
df_e_box$label <- factor(df_e_box$label, levels = rev(keep_types))
sig_box <- stats_e %>%
  mutate(label = factor(label, levels = rev(keep_types)),
         x_sig = max(df_e$KMT2C, na.rm = TRUE) + 0.1 * diff(range(df_e$KMT2C, na.rm = TRUE)))
p_box <- ggplot(df_e_box, aes(x = KMT2C, y = label, fill = Group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.85, width = 0.6,
               position = position_dodge(0.7), color = "black", linewidth = 0.4) +
  geom_point(aes(color = Group),
             position = position_dodge(width = 0.7),
             size = 1.4, alpha = 0.6, stroke = 0, shape = 16) +
  geom_text(data = sig_box, aes(x = x_sig, y = label, label = annotation),
            inherit.aes = FALSE, fontface = "bold", size = FS_SIGNIF,
            family = plot_font_family, color = "black") +
  scale_fill_manual(values = group_colors, name = "KMT2C Status") +
  scale_color_manual(values = group_colors, guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  labs(x = "Normalised KMT2C protein expression", y = NULL) +
  theme_classic(base_size = 14, base_family = plot_font_family) +
  theme(
    text = element_text(family = plot_font_family, face = "bold"),
    axis.text = element_text(face = "bold", size = FS_AXIS, color = "black"),
    axis.title.x = element_text(face = "bold", size = FS_TITLE, margin = margin(t = 8)),
    axis.line = element_line(linewidth = 0.5, color = "black"),
    axis.ticks = element_line(linewidth = 0.4, color = "black"),
    legend.position = "top",
    legend.title = element_text(face = "bold", size = FS_LEGEND),
    legend.text  = element_text(face = "bold", size = FS_LEGEND)
  ) +
  guides(fill = guide_legend(override.aes = list(alpha = 1)))
print(p_box)
ggsave(file.path(output_dir, "1E.png"),
       p_box, width = 7.5, height = 5, dpi = cfg$render_dpi, bg = "white")
ggsave(file.path(output_dir, "1E.pdf"),
       p_box, width = 7.5, height = 5, device = cairo_pdf, bg = "white")
ggsave(file.path(output_dir, "1E.tiff"),
       p_box, width = 7.5, height = 5, dpi = cfg$render_dpi, device = "tiff",
       compression = "lzw", bg = "white")
