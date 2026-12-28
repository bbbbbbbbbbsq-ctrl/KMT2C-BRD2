source("scripts/annotations.R", local=TRUE)
required_packages <- c("dplyr")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0) {
  stop("Missing R package(s): ", paste(missing_packages, collapse = ", "), call. = FALSE)
}

library(dplyr)

brd2_csv <- "data/F7/BRD2.csv"
gene_csv <- "data/F7/genes.csv"
ref_gene <- "GAPDH"
invalid_ct <- cfg$figure7_qpcr_invalid_ct

cell_line_order <- study_values("Figure7/qPCR.R", "cell_line_order")
downstream_gene_order <- study_values("Figure7/qPCR.R", "downstream_gene_order")

check_required_columns <- function(data, required, file_label) {
  missing <- setdiff(required, names(data))
  if (length(missing) > 0) {
    stop(
      file_label, " is missing columns: ", paste(missing, collapse = ", "),
      call. = FALSE
    )
  }
}

read_three_well_csv <- function(path, id_columns, file_label) {
  if (!file.exists(path)) {
    stop("File not found: ", path, call. = FALSE)
  }

  data <- read.csv(
    path,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    fileEncoding = "UTF-8-BOM"
  )

  ct_columns <- c("Ct1", "Ct2", "Ct3")
  required <- c(id_columns, "Group", "Gene", ct_columns)
  check_required_columns(data, required, file_label)
  keys <- data[, c(id_columns, "Group", "Gene"), drop = FALSE]
  stopifnot(!anyNA(keys), !anyDuplicated(keys), all(nzchar(trimws(as.character(keys$Rep)))))

  data <- data %>%
    mutate(
      Group = as.character(Group),
      Gene = as.character(Gene),
      across(all_of(ct_columns), as.numeric)
    )

  ct_matrix <- as.matrix(data[, ct_columns, drop = FALSE])
  invalid <- !is.finite(ct_matrix) | ct_matrix < invalid_ct
  if (any(invalid)) {
    bad_rows <- unique(which(invalid, arr.ind = TRUE)[, "row"])
    stop(
      file_label, " contains invalid Ct values in row(s): ",
      paste(bad_rows + 1, collapse = ", "),
      call. = FALSE
    )
  }

  data$Ct_mean <- rowMeans(ct_matrix)
  data$Ct_tech_SD <- apply(ct_matrix, 1, sd)

  bad_groups <- setdiff(unique(data$Group), c("si-NC", "si-BRD2"))
  if (length(bad_groups) > 0) {
    stop(
      file_label, " contains unexpected Group value(s): ",
      paste(bad_groups, collapse = ", "),
      call. = FALSE
    )
  }

  data
}

stars <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 0.0001) return("****")
  if (p < 0.001) return("***")
  if (p < 0.01) return("**")
  if (p < 0.05) return("*")
  "ns"
}

get_pvalue <- function(d) {
  nc <- d[d$cond == "si-NC", c("Rep", "dCt")]
  si <- d[d$cond == "si-BRD2", c("Rep", "dCt")]
  stopifnot(nrow(nc) >= 2, !anyDuplicated(nc$Rep), !anyDuplicated(si$Rep),
            setequal(nc$Rep, si$Rep), all(is.finite(nc$dCt)), all(is.finite(si$dCt)))
  t.test(nc$dCt, si$dCt[match(nc$Rep, si$Rep)], paired = TRUE, alternative = "two.sided")$p.value
}

summarise_groups <- function(d) {
  d <- d %>%
    mutate(cond = factor(cond, levels = c("si-NC", "si-BRD2")))

  d %>%
    group_by(cond) %>%
    summarise(
      mean = mean(rel),
      sd = sd(rel),
      n = dplyr::n(),
      .groups = "drop"
    ) %>%
    mutate(
      sd = if_else(is.na(sd), 0, sd),
      sem = sd / sqrt(n)
    )
}

report_one <- function(d, label) {
  pv <- get_pvalue(d)
  fold <- mean(d$rel[d$cond == "si-BRD2"])
  message(
    sprintf(
      "%-20s Fold(si)=%.3f  p=%s  %s",
      label,
      fold,
      ifelse(is.na(pv), "NA", format(pv, digits = 3)),
      stars(pv)
    )
  )
}

brd2_raw <- read_three_well_csv(
  brd2_csv,
  id_columns = c("Cell", "Rep"),
  file_label = "BRD2/GAPDH CSV"
)

brd2_ref <- brd2_raw %>%
  filter(Gene == ref_gene) %>%
  select(Cell, Rep, Group, Ct_ref = Ct_mean)

brd2_dat <- brd2_raw %>%
  filter(Gene == "BRD2") %>%
  left_join(brd2_ref, by = c("Cell", "Rep", "Group"))

if (any(is.na(brd2_dat$Ct_ref))) {
  stop("Some BRD2 rows do not have a matching GAPDH row.", call. = FALSE)
}

brd2_dat <- brd2_dat %>%
  mutate(dCt = Ct_mean - Ct_ref)

brd2_baseline <- brd2_dat %>%
  filter(Group == "si-NC") %>%
  group_by(Cell) %>%
  summarise(dCt_NC = mean(dCt), .groups = "drop")

brd2_dat <- brd2_dat %>%
  left_join(brd2_baseline, by = "Cell") %>%
  mutate(
    ddCt = dCt - dCt_NC,
    rel = 2^(-ddCt),
    cond = Group
  )

gene_raw <- read_three_well_csv(
  gene_csv,
  id_columns = c("Cell", "Rep"),
  file_label = "AXL/LAMB3/ITGA3/NRP/GAPDH CSV"
)

if (any(gene_raw$Gene == "NRP3", na.rm = TRUE)) {
  warning("NRP3 is outside the specified targets. These rows are excluded and are not assigned to NRP1.")
}

gene_ref <- gene_raw %>%
  filter(Gene == ref_gene) %>%
  select(Cell, Rep, Group, Ct_ref = Ct_mean)

gene_dat <- gene_raw %>%
  filter(Gene != ref_gene, Gene %in% downstream_gene_order) %>%
  left_join(gene_ref, by = c("Cell", "Rep", "Group"))

if (any(is.na(gene_dat$Ct_ref))) {
  stop("Some target-gene rows do not have a matching GAPDH row.", call. = FALSE)
}

gene_dat <- gene_dat %>%
  mutate(dCt = Ct_mean - Ct_ref)

gene_baseline <- gene_dat %>%
  filter(Group == "si-NC") %>%
  group_by(Cell, Gene) %>%
  summarise(dCt_NC = mean(dCt), .groups = "drop")

gene_dat <- gene_dat %>%
  left_join(gene_baseline, by = c("Cell", "Gene")) %>%
  mutate(
    ddCt = dCt - dCt_NC,
    rel = 2^(-ddCt),
    cond = Group
  )

brd2_stats <- list()
for (cell_line in cell_line_order) {
  d <- brd2_dat %>% filter(Cell == cell_line)
  if (nrow(d) == 0) {
    message("Skip (no data): BRD2 / ", cell_line)
    next
  }

  brd2_stats[[cell_line]] <- summarise_groups(d)
  report_one(d, paste0("BRD2 / ", cell_line))
}

downstream_stats <- list()
for (g in downstream_gene_order) {
  d <- gene_dat %>% filter(Cell == "HCT116", Gene == g)
  if (nrow(d) == 0) {
    message("Skip (no data): ", g)
    next
  }

  downstream_stats[[g]] <- summarise_groups(d)
  report_one(d, paste0(g, " / HCT116"))
}
