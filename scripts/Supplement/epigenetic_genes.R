source("scripts/annotations.R", local=TRUE)
suppressPackageStartupMessages({ library(data.table); library(dplyr); library(ggplot2) })
if (!requireNamespace("ragg", quietly = TRUE)) stop("Missing R package(s): ", paste("ragg", collapse = ", "), call. = FALSE)

mut_file <- "data/F1/maf/CRC.txt"
msi_file <- "data/F1/MSI.csv"
out_dir  <- "results/chromatin"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

HIGHLIGHT    <- "KMT2C"
Q_CUT <- cfg$supplement_epigenetic_genes_q_cut
MIN_FREQ_MSI <- cfg$supplement_epigenetic_genes_min_freq_msi
RANK_BY      <- "freqMSI"
TOP_N <- cfg$supplement_epigenetic_genes_top_n
hl_color <- "#D4A04C"; other_color <- "#A8B5C4"; plot_font_family <- "Arial"

NONSILENT <- c("Missense_Mutation","Nonsense_Mutation","Frame_Shift_Del","Frame_Shift_Ins",
               "Splice_Site","Translation_Start_Site","Nonstop_Mutation","In_Frame_Del","In_Frame_Ins")

EPI_GENES <- study_values("Supplement/epigenetic_genes.R", "EPI_GENES")
EPI_GENES <- unique(toupper(EPI_GENES))

msi <- fread(msi_file,select=c("ID","MSI"))
msi[, patient := toupper(substr(ID, 1, 12))]
msi <- msi[MSI %in% c("MSI","MSS")][!duplicated(patient)]

mut_all <- fread(mut_file, skip = "Hugo_Symbol", sep = "\t", quote = "")
sbcol <- grep("Tumor_Sample_Barcode", colnames(mut_all), value = TRUE)[1]
vccol <- grep("Variant_Classification", colnames(mut_all), value = TRUE)[1]
mut_all[, patient := toupper(substr(get(sbcol), 1, 12))]
mut_all[, Hugo_Symbol := toupper(Hugo_Symbol)]
mut_all <- merge(mut_all, msi[, .(patient, MSI)], by = "patient")

prof <- unique(mut_all[, .(patient, MSI)])
n_msi_tot <- prof[MSI == "MSI", .N]; n_mss_tot <- prof[MSI == "MSS", .N]
cat(sprintf(">>> 测序患者: MSI %d / MSS %d\n", n_msi_tot, n_mss_tot))

mut <- mut_all[get(vccol) %in% NONSILENT]
gp  <- unique(mut[, .(Hugo_Symbol, patient, MSI)])

tab <- gp[, .(n_MSI = sum(MSI == "MSI"), n_MSS = sum(MSI == "MSS")), by = Hugo_Symbol]
tab[, `:=`(freq_MSI = n_MSI/n_msi_tot, freq_MSS = n_MSS/n_mss_tot)]
tab[, diff := freq_MSI - freq_MSS]
tab[, OR := ((n_MSI + 0.5)*(n_mss_tot - n_MSS + 0.5)) / ((n_msi_tot - n_MSI + 0.5)*(n_MSS + 0.5))]
tab[, p := apply(.SD, 1, function(r)
  fisher.test(matrix(c(r[1], n_msi_tot - r[1], r[2], n_mss_tot - r[2]), 2))$p.value),
  .SDcols = c("n_MSI","n_MSS")]

epi <- tab[Hugo_Symbol %in% EPI_GENES]
epi[, q := p.adjust(p, method = "BH")]
epi[, composite := freq_MSI * log2(OR)]

rank_col <- switch(RANK_BY,
                   freqMSI   = "freq_MSI",
                   composite = "composite",
                   OR        = "OR",
                   diff      = "diff",
                   "freq_MSI")

keep <- epi[q < Q_CUT & freq_MSI >= MIN_FREQ_MSI & freq_MSI > freq_MSS]
keep <- keep[order(-get(rank_col))]
keep[, rank := .I]

cat(sprintf(">>> 过滤: BH-q<%.2f & MSI频率>=%.0f%% & 富集于MSI | 通过基因数: %d\n",
            Q_CUT, 100*MIN_FREQ_MSI, nrow(keep)))
kr <- keep[Hugo_Symbol == HIGHLIGHT, rank]
if (!length(kr)) cat(sprintf(">>> 注意: %s 未通过门槛(检查它的 q 和 freq_MSI)\n", HIGHLIGHT)) else
  cat(sprintf(">>> %s 真实排名: 第 %d / %d | MSI=%.0f%% MSS=%.0f%% OR=%.1f q=%.2g\n",
              HIGHLIGHT, kr, nrow(keep),
              100*keep[Hugo_Symbol==HIGHLIGHT, freq_MSI], 100*keep[Hugo_Symbol==HIGHLIGHT, freq_MSS],
              keep[Hugo_Symbol==HIGHLIGHT, OR], keep[Hugo_Symbol==HIGHLIGHT, q]))
fwrite(keep, file.path(out_dir, "CRC_MSI_chromatin_rank.csv"))
cat(">>> 前 15:\n"); print(keep[1:min(15,nrow(keep)), .(rank, Hugo_Symbol,
                                                       MSI=round(100*freq_MSI), MSS=round(100*freq_MSS), OR=round(OR,1), q=signif(q,2))])

xvar <- rank_col
plot_set <- unique(rbind(keep[1:min(TOP_N, nrow(keep))], keep[Hugo_Symbol == HIGHLIGHT]), by = "Hugo_Symbol")
plot_set <- plot_set[order(get(xvar))]
plot_set[, Hugo_Symbol := factor(Hugo_Symbol, levels = Hugo_Symbol)]
plot_set[, hl := ifelse(as.character(Hugo_Symbol) == HIGHLIGHT, "KMT2C", "Other")]
plot_set[, xval := if (xvar == "freq_MSI") freq_MSI*100 else get(xvar)]

xlab <- switch(xvar, freq_MSI = "Mutation frequency in MSI (%)",
               OR = "MSI-vs-MSS enrichment (odds ratio)",
               composite = "Composite score (freq_MSI × log2 OR)",
               diff = "MSI − MSS frequency (%)")

p_bar <- ggplot(plot_set, aes(x = xval, y = Hugo_Symbol, fill = hl)) +
  geom_col(width = 0.72, color = "black", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.0f%% vs %.0f%%", freq_MSI*100, freq_MSS*100)),
            hjust = -0.08, size = 2.9, fontface = "bold", family = plot_font_family) +
  scale_fill_manual(values = c(KMT2C = hl_color, Other = other_color), guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.22))) +
  labs(x = xlab, y = NULL,
       title = sprintf("Most frequently mutated chromatin modifiers in MSI CRC\n(BH-q<%.2f, MSI freq≥%.0f%%;  %s rank: #%s of %d)",
                       Q_CUT, 100*MIN_FREQ_MSI, HIGHLIGHT, ifelse(length(kr), kr, "NA"), nrow(keep))) +
  theme_classic(base_size = 13, base_family = plot_font_family) +
  theme(text = element_text(family = plot_font_family, face = "bold"),
        plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
        axis.text.y = element_text(face = "bold", size = 11,
                                   color = ifelse(levels(plot_set$Hugo_Symbol) == HIGHLIGHT, hl_color, "black")),
        axis.text.x = element_text(face = "bold", size = 11, color = "black"),
        axis.title.x = element_text(face = "bold", size = 12),
        axis.line = element_line(linewidth = 0.5, color = "black"))

out_base <- file.path(out_dir, "CRC_MSI_chromatin_rankbar")
cairo_pdf(paste0(out_base, ".pdf"), width = 7.8, height = 8, family = plot_font_family, bg = "white"); print(p_bar); dev.off()
ragg::agg_tiff(paste0(out_base, ".tiff"), width = 7.8, height = 8, units = "in", res=cfg$render_dpi, compression = "lzw", background = "white"); print(p_bar); dev.off()
ragg::agg_png(paste0(out_base, ".png"), width = 7.8, height = 8, units = "in", res=cfg$render_dpi, background = "white"); print(p_bar); dev.off()

cat("\n>>> 完成。门槛统一(显著+高频),已清掉 MSS=0 的低频噪声;排名为真实结果。\n")
cat(">>> 想再聚焦:RANK_BY<-'composite'(兼顾频率与富集)。\n")
