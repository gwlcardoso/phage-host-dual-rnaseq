#!/usr/bin/env Rscript
# ==============================================================================
# Temporal modules of phage gene expression and genome maps (ZC01 and ZC03)
# Author: Guilherme Wenceslau
# Year: 2026
#
# Usage:
#   Rscript 5.phage_temporal_modules.R COUNTS_DIR PHOLD_DIR OUTPUT_DIR
#
# COUNTS_DIR  ZC01_counts.tsv and ZC03_counts.tsv: phage gene counts with a Length
#             column and infected samples only (4.counts_processing.R --phage)
# PHOLD_DIR   Phold GenBank annotations:
#             NC_052965.1_phold/NC_052965.1.gbk (ZC01), NC_048638.1_phold/NC_048638.1.gbk (ZC03)
# OUTPUT_DIR  results (created if needed)
#
# Manuscript outputs:
#   figures_integrated/Figure2_MAIN_temporal_programs_genome_maps.*   Fig. 2
#   genome_maps_compact/ZC01|ZC03_genome_temporal_modules.csv          Tables S5/S6
#   ZC01|ZC03/tables/*_temporal_assignments.csv                        module of every gene
#
# Method: TPM within each phage transcriptome; genes with >= 10 counts in >= 2
# samples; TPM averaged across replicates and scaled to each gene's maximum;
# k-means (k = 3, 100 random starts, fixed seed). Modules are labelled from
# their centroid shapes: ZC01 Variable | Early-like | Late-like;
# ZC03 Early-like | Middle-like | Late-like.
# A complementary "Class Max" table (time of maximum expression) is also written.
# Genome maps: CDS coordinates and Phold /function categories from the GenBank files.
# ==============================================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) {
  stop("Usage: Rscript 5.phage_temporal_modules.R COUNTS_DIR PHOLD_DIR OUTPUT_DIR", call. = FALSE)
}
CONFIG <- list(
 counts_dir = args[1],
 phold_dir = args[2],
 output_root = args[3],
 cds_only_profiles = TRUE,     # Fig. 2A/B shows only genes matched to Phold CDSs (no tRNAs)
 review_only = FALSE,          # TRUE: write the editable annotation review files only
 use_manual_overrides = FALSE  # TRUE: use reviewed functional categories instead of Phold
)
CONFIG$count_files <- c(
 ZC01 = file.path(CONFIG$counts_dir, "ZC01_counts.tsv"),
 ZC03 = file.path(CONFIG$counts_dir, "ZC03_counts.tsv"))
CONFIG$gbk_files <- c(
 ZC01 = file.path(CONFIG$phold_dir, "NC_052965.1_phold", "NC_052965.1.gbk"),
 ZC03 = file.path(CONFIG$phold_dir, "NC_048638.1_phold", "NC_048638.1.gbk"))
# Editable colours of the functional categories (created with defaults if absent)
CONFIG$palette_file <- file.path(CONFIG$output_root, "genome_maps_compact", "functional_category_colors.csv")
required_packages <- c("dplyr","ggplot2","patchwork","scales","svglite","ggrepel","ggnewscale")
missing_packages <- required_packages[!vapply(required_packages,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing_packages)) stop("Install missing packages: ",paste(missing_packages,collapse=", "))
inputs <- c(CONFIG$count_files,CONFIG$gbk_files)
if(any(!file.exists(inputs))) stop("Missing inputs; edit CONFIG:\n",paste(inputs[!file.exists(inputs)],collapse="\n"))

run_temporal_workflow <- function() {
# =============================================================================
# PART 1. Temporal expression modules
#   Primary: k-means (k = 3) on maximum-scaled mean TPM profiles. Clusters are
#   temporal expression modules, not mechanistic phases; numeric cluster IDs are
#   arbitrary and labels come from centroid shapes (or MANUAL_CLUSTER_LABELS).
#   Complementary: Class Max assigns each gene to the time point of its maximum
#   mean TPM, grouped into the time bins of CLASSMAX_TIME_MAP.
#   Heatmap: gene-wise Z-scores of log2(mean TPM + 1), for display only.
# =============================================================================

# -----------------------------------------------------------------------------
# 0. USER SETTINGS
# -----------------------------------------------------------------------------

INPUT_FILES <- CONFIG$count_files
OUTPUT_ROOT <- CONFIG$output_root

K <- 3
NSTART <- 100
SEED <- 42
MIN_COUNT <- 10
MIN_SAMPLES <- 2
PNG_DPI <- 600
ZSCORE_LIMIT <- 2

# Class Max time bins. These are explicit within-dataset operational categories.
# Edit here only if the biological sampling boundaries in the manuscript change.
CLASSMAX_TIME_MAP <- list(
  ZC01 = c(
    "5m"  = "Early-like",
    "15m" = "Early-like",
    "30m" = "Middle-like",
    "50m" = "Middle-like",
    "80m" = "Late-like"
  ),
  ZC03 = c(
    "5m"  = "Early-like",
    "15m" = "Middle-like",
    "30m" = "Middle-like",
    "50m" = "Late-like"
  )
)

# Preferred display order for the primary data-driven modules.
PRIMARY_MODULE_ORDER <- list(
  ZC01 = c("Variable", "Early-like", "Late-like"),
  ZC03 = c("Early-like", "Middle-like", "Late-like")
)

# Optional fixed mappings for a frozen final analysis.
# Leave as NULL to label clusters automatically from centroid shape.
# To freeze a mapping after inspecting the exported centroid table, use e.g.:
# MANUAL_CLUSTER_LABELS$ZC01 <- c("1"="Variable", "2"="Early-like", "3"="Late-like")
MANUAL_CLUSTER_LABELS <- list(
  ZC01 = NULL,
  ZC03 = NULL
)

# Phage-specific shades preserve the manuscript's entity colors.
# Early-like -> light; Middle-like -> medium; Late-like -> base color.
# Variable is a very light tint; it is not an ordered temporal stage.
PHAGE_COLORS <- c(ZC01 = "#D55E00", ZC03 = "#2F6DAA")

mix_with_white <- function(color, white_fraction) {
  if (white_fraction < 0 || white_fraction > 1) {
    stop("white_fraction must be between 0 and 1.")
  }
  channels <- grDevices::col2rgb(color)[, 1]
  mixed <- round(channels * (1 - white_fraction) + 255 * white_fraction)
  grDevices::rgb(mixed[1], mixed[2], mixed[3], maxColorValue = 255)
}

MODULE_COLORS <- lapply(PHAGE_COLORS, function(base_color) {
  c(
    "Variable"          = mix_with_white(base_color, 0.80),
    "Early-like"        = mix_with_white(base_color, 0.55),
    "Middle-like" = mix_with_white(base_color, 0.25),
    "Late-like"         = base_color
  )
})

module_colors <- function(phage, groups) {
  palette <- MODULE_COLORS[[phage]]
  if (is.null(palette)) stop("No color palette defined for phage: ", phage)
  missing <- setdiff(groups, names(palette))
  if (length(missing)) {
    stop("No colors defined for modules: ", paste(missing, collapse = ", "))
  }
  palette[groups]
}


# -----------------------------------------------------------------------------
# 1. PACKAGES
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
})


# -----------------------------------------------------------------------------
# 2. GENERAL HELPERS
# -----------------------------------------------------------------------------

dir.create(OUTPUT_ROOT, recursive = TRUE, showWarnings = FALSE)
set.seed(SEED)

numeric_time <- function(x) {
  as.numeric(sub("m$", "", as.character(x)))
}

# Time point from a sample name: ZC01_T15_rep2 -> "15m" (older names: ZC01_2_15m -> "15m")
extract_timepoint <- function(x) {
  x <- basename(x)
  new_style <- grepl("_T[0-9]+(_|\\.|$)", x)
  x[new_style] <- sub("^.*?_T([0-9]+)(_|\\.|$).*$", "\\1m", x[new_style], perl = TRUE)
  hit <- regexec(".*?([0-9]+)m(?:_|\\.|$).*", x, perl = TRUE)
  values <- regmatches(x, hit)
  vapply(
    values,
    function(z) if (length(z) >= 2) paste0(z[2], "m") else NA_character_,
    character(1)
  )
}

matrix_to_long <- function(mat, value_name) {
  out <- as.data.frame(as.table(mat), stringsAsFactors = FALSE)
  colnames(out) <- c("Gene", "Time", value_name)
  out
}

safe_zscore <- function(mat) {
  z <- t(scale(t(mat)))
  z[!is.finite(z)] <- 0
  z
}

write_matrix_csv <- function(mat, file) {
  out <- data.frame(Gene = rownames(mat), mat, check.names = FALSE)
  write.csv(out, file, row.names = FALSE)
}

save_plot_formats <- function(plot_obj, stem, out_dir, width, height) {
  ggsave(
    file.path(out_dir, paste0(stem, ".pdf")),
    plot_obj, width = width, height = height, units = "in"
  )
  ggsave(
    file.path(out_dir, paste0(stem, ".png")),
    plot_obj, width = width, height = height, units = "in", dpi = PNG_DPI
  )

  if (requireNamespace("svglite", quietly = TRUE)) {
    ggsave(
      file.path(out_dir, paste0(stem, ".svg")),
      plot_obj, width = width, height = height, units = "in",
      device = svglite::svglite
    )
  }
}

publication_theme <- function(base_size = 12) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = rel(1.15)),
      plot.subtitle = element_text(color = "#444444", margin = margin(b = 8)),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = rel(1.02)),
      axis.title = element_text(color = "black"),
      axis.text = element_text(color = "black"),
      panel.spacing.x = grid::unit(0.35, "lines"),
      plot.margin = margin(8, 10, 8, 8)
    )
}


# -----------------------------------------------------------------------------
# 3. INPUT AND NORMALIZATION
# -----------------------------------------------------------------------------

read_featurecounts <- function(input_file) {
  if (!file.exists(input_file)) stop("Input file not found: ", input_file)

  x <- read.table(
    input_file,
    header = TRUE,
    sep = "\t",
    check.names = FALSE,
    comment.char = "#",
    quote = "",
    stringsAsFactors = FALSE
  )

  required <- c("Geneid", "Length")
  if (!all(required %in% colnames(x))) {
    stop("Input must contain Geneid and Length columns: ", input_file)
  }
  if (anyDuplicated(x$Geneid)) stop("Duplicated Geneid values: ", input_file)

  length_idx <- match("Length", colnames(x))
  if (length_idx >= ncol(x)) stop("No sample columns occur after Length: ", input_file)

  counts <- as.matrix(x[, seq.int(length_idx + 1, ncol(x)), drop = FALSE])
  suppressWarnings(storage.mode(counts) <- "numeric")
  if (anyNA(counts)) stop("Non-numeric values in count columns: ", input_file)
  if (any(counts < 0)) stop("Negative counts found: ", input_file)

  rownames(counts) <- x$Geneid
  lengths <- setNames(as.numeric(x$Length), x$Geneid)
  if (any(!is.finite(lengths)) || any(lengths <= 0)) {
    stop("All gene lengths must be finite and > 0: ", input_file)
  }

  list(counts = counts, lengths = lengths)
}

calculate_tpm <- function(counts, lengths) {
  counts_per_kb <- sweep(counts, 1, lengths / 1000, "/")
  scaling <- colSums(counts_per_kb) / 1e6
  if (any(!is.finite(scaling)) || any(scaling <= 0)) {
    stop("At least one sample has invalid length-normalized library size.")
  }
  tpm <- sweep(counts_per_kb, 2, scaling, "/")
  tpm[!is.finite(tpm)] <- 0
  tpm
}


# -----------------------------------------------------------------------------
# 4. PRIMARY MODULE LABELING FROM CENTROID SHAPE
# -----------------------------------------------------------------------------

# Numeric k-means cluster IDs are arbitrary. This function labels clusters from
# their centroid shapes, not their numeric IDs.
#
# ZC01:
#   Late-like  = latest centroid peak (ties: strongest first-to-last increase)
#   Early-like = strongest first-to-last decline among the remaining clusters
#   Variable   = the remaining non-late cluster
#
# ZC03:
#   Late-like         = latest centroid peak (ties: strongest increase)
#   Early-like        = earliest peak among the remaining clusters
#   Middle-like = the remaining non-late cluster
label_primary_modules <- function(phage, centers, manual_map = NULL) {
  
  cluster_ids <- rownames(centers)
  
  if (is.null(cluster_ids)) {
    cluster_ids <- as.character(seq_len(nrow(centers)))
    rownames(centers) <- cluster_ids
  }
  
  if (length(cluster_ids) != 3L) {
    stop(
      phage,
      ": expected exactly 3 k-means clusters, but found ",
      length(cluster_ids), "."
    )
  }
  
  expected_labels <- PRIMARY_MODULE_ORDER[[phage]]
  
  if (is.null(expected_labels)) {
    stop("No module-label definition available for ", phage)
  }
  
  # ------------------------------------------------------------
  # Optional fixed mapping
  # ------------------------------------------------------------
  if (!is.null(manual_map)) {
    
    if (is.null(names(manual_map))) {
      stop(phage, ": MANUAL_CLUSTER_LABELS must be a named vector.")
    }
    
    if (!setequal(names(manual_map), cluster_ids)) {
      stop(
        phage,
        ": manual cluster IDs do not match k-means cluster IDs.\n",
        "Expected: ", paste(cluster_ids, collapse = ", "), "\n",
        "Provided: ", paste(names(manual_map), collapse = ", ")
      )
    }
    
    if (!setequal(unname(manual_map), expected_labels)) {
      stop(
        phage,
        ": manual labels must contain exactly: ",
        paste(expected_labels, collapse = ", ")
      )
    }
    
    return(manual_map[cluster_ids])
  }
  
  # ------------------------------------------------------------
  # Centroid characteristics
  # ------------------------------------------------------------
  
  peak_index <- apply(
    centers,
    1,
    function(x) which.max(x)
  )
  
  names(peak_index) <- cluster_ids
  
  first_value <- centers[, 1]
  last_value  <- centers[, ncol(centers)]
  
  net_change <- last_value - first_value
  decline    <- first_value - last_value
  
  names(net_change) <- cluster_ids
  names(decline) <- cluster_ids
  
  # ------------------------------------------------------------
  # Identify Late-like cluster
  # Latest centroid peak.
  # If tied, select the cluster with strongest first-to-last rise.
  # ------------------------------------------------------------
  
  latest_peak <- max(peak_index)
  
  late_candidates <- cluster_ids[
    peak_index == latest_peak
  ]
  
  if (length(late_candidates) > 1L) {
    late_id <- late_candidates[
      which.max(net_change[late_candidates])
    ]
  } else {
    late_id <- late_candidates[[1]]
  }
  
  remaining <- setdiff(cluster_ids, late_id)
  
  if (length(remaining) != 2L) {
    stop(
      phage,
      ": expected exactly two clusters after identifying Late-like; found ",
      length(remaining), "."
    )
  }
  
  # ------------------------------------------------------------
  # ZC01
  # Variable | Early-like | Late-like
  # ------------------------------------------------------------
  
  if (phage == "ZC01") {
    
    # Among the two non-late clusters,
    # the strongest overall decline is Early-like.
    early_id <- remaining[
      which.max(decline[remaining])
    ]
    
    variable_id <- setdiff(remaining, early_id)
    
    if (
      length(early_id) != 1L ||
      length(variable_id) != 1L ||
      length(late_id) != 1L
    ) {
      stop(
        "ZC01 cluster labeling failed.\n",
        "Late = ", paste(late_id, collapse = ","), "\n",
        "Early = ", paste(early_id, collapse = ","), "\n",
        "Variable = ", paste(variable_id, collapse = ",")
      )
    }
    
    mapping <- c(
      Variable = variable_id,
      `Early-like` = early_id,
      `Late-like` = late_id
    )
    
    # mapping above is label -> cluster;
    # invert to cluster -> label.
    mapping <- setNames(names(mapping), unname(mapping))
  }
  
  # ------------------------------------------------------------
  # ZC03
  # Early-like | Middle-like | Late-like
  # ------------------------------------------------------------
  
  else if (phage == "ZC03") {
    
    remaining_peaks <- peak_index[remaining]
    earliest_peak <- min(remaining_peaks)
    
    early_candidates <- remaining[
      remaining_peaks == earliest_peak
    ]
    
    # Tie-breaker: strongest first-to-last decline.
    if (length(early_candidates) > 1L) {
      early_id <- early_candidates[
        which.max(decline[early_candidates])
      ]
    } else {
      early_id <- early_candidates[[1]]
    }
    
    middle_id <- setdiff(
      remaining,
      early_id
    )
    
    if (
      length(early_id) != 1L ||
      length(middle_id) != 1L ||
      length(late_id) != 1L
    ) {
      stop(
        "ZC03 cluster labeling failed.\n",
        "Late = ", paste(late_id, collapse = ","), "\n",
        "Early = ", paste(early_id, collapse = ","), "\n",
        "Middle = ", paste(middle_id, collapse = ",")
      )
    }
    
    mapping <- c(
      `Early-like` = early_id,
      `Middle-like` = middle_id,
      `Late-like` = late_id
    )
    
    # Convert label -> cluster into cluster -> label.
    mapping <- setNames(
      names(mapping),
      unname(mapping)
    )
  }
  
  else {
    stop(
      "Automatic module labeling is not defined for phage: ",
      phage
    )
  }
  
  # ------------------------------------------------------------
  # Final validation
  # ------------------------------------------------------------
  
  if (!setequal(names(mapping), cluster_ids)) {
    stop(
      phage,
      ": final cluster mapping does not contain exactly the k-means IDs.\n",
      "Clusters: ", paste(cluster_ids, collapse = ", "), "\n",
      "Mapping IDs: ", paste(names(mapping), collapse = ", ")
    )
  }
  
  if (!setequal(unname(mapping), expected_labels)) {
    stop(
      phage,
      ": final labels are inconsistent with PRIMARY_MODULE_ORDER.\n",
      "Expected: ", paste(expected_labels, collapse = ", "), "\n",
      "Obtained: ", paste(unname(mapping), collapse = ", ")
    )
  }
  
  mapping[cluster_ids]
}

centroid_audit_table <- function(centers, time_levels, mapping) {
  peak_idx <- max.col(centers, ties.method = "first")
  interior_min <- apply(centers, 1, min)
  data.frame(
    Cluster = rownames(centers),
    Module = unname(mapping[rownames(centers)]),
    Peak_time = time_levels[peak_idx],
    Peak_minute = numeric_time(time_levels[peak_idx]),
    First_value = centers[, 1],
    Last_value = centers[, ncol(centers)],
    Net_change = centers[, ncol(centers)] - centers[, 1],
    Late_rebound_from_minimum = centers[, ncol(centers)] - interior_min,
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}


# -----------------------------------------------------------------------------
# 5. PLOTTING FUNCTIONS
# -----------------------------------------------------------------------------

trajectory_plot <- function(
    long_df,
    group_col,
    group_order,
    title,
    subtitle,
    y_label,
    phage
) {
  long_df$Display_group <- factor(long_df[[group_col]], levels = group_order)
  observed_colors <- module_colors(phage, group_order)

  ggplot(long_df, aes(x = Time, y = Relative_expression)) +
    geom_line(
      aes(group = Gene, color = Display_group),
      alpha = 0.55,
      linewidth = 0.35,
      show.legend = FALSE
    ) +
    stat_summary(
      aes(group = Display_group, color = Display_group),
      fun = mean,
      geom = "line",
      linewidth = 1.45,
      show.legend = FALSE
    ) +
    stat_summary(
      aes(group = Display_group, color = Display_group),
      fun = mean,
      geom = "point",
      size = 2.3,
      show.legend = FALSE
    ) +
    facet_wrap(~Display_group, nrow = 1, drop = FALSE) +
    scale_color_manual(values = observed_colors, drop = FALSE) +
    scale_y_continuous(
      limits = c(0, 1.04),
      breaks = seq(0, 1, 0.25),
      expand = expansion(mult = c(0.01, 0.03))
    ) +
    labs(
      title = title,
      subtitle = subtitle,
      x = "Time post-infection",
      y = y_label
    ) +
    publication_theme(12) +
    theme(legend.position = "none")
}

module_size_plot <- function(size_df, order, phage, title = NULL) {
  size_df$Group <- factor(size_df$Group, levels = order)
  ggplot(size_df, aes(Group, Genes, fill = Group)) +
    geom_col(width = 0.68) +
    geom_text(aes(label = Genes), vjust = -0.35, size = 3.4) +
    scale_fill_manual(values = module_colors(phage, order), drop = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    labs(title = title, x = NULL, y = "Genes") +
    publication_theme(11) +
    theme(
      legend.position = "none",
      axis.text.x = element_text(angle = 30, hjust = 1)
    )
}

heatmap_plot <- function(zscore, assignments, module_order, phage) {
  assignment_order <- assignments |>
    mutate(
      Module_rank = match(Primary_module, module_order),
      Peak_rank = match(ClassMax_peak_time, colnames(zscore))
    ) |>
    arrange(Module_rank, Primary_cluster, Peak_rank, Gene)

  gene_order <- assignment_order$Gene
  z_ord <- zscore[gene_order, , drop = FALSE]
  heat <- matrix_to_long(z_ord, "Z")
  heat$Time <- factor(heat$Time, levels = colnames(zscore))
  heat$Gene <- factor(heat$Gene, levels = rev(gene_order))

  ggplot(heat, aes(Time, Gene, fill = Z)) +
    geom_tile() +
    scale_fill_gradient2(
      limits = c(-ZSCORE_LIMIT, ZSCORE_LIMIT),
      midpoint = 0,
      low = "#2166AC",
      mid = "#F7F7F7",
      high = "#D6604D",
      oob = scales::squish,
      name = "Gene-wise\nZ-score"
    ) +
    labs(
      title = paste0(phage, ": expression heatmap ordered by primary module"),
      subtitle = "log2(mean TPM + 1), standardized within each gene; visualization only",
      x = "Time post-infection",
      y = "Phage genes"
    ) +
    publication_theme(10) +
    theme(
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      panel.grid = element_blank()
    )
}


# -----------------------------------------------------------------------------
# 6. ANALYZE ONE PHAGE
# -----------------------------------------------------------------------------

run_phage <- function(phage, input_file) {
  message("\n", strrep("=", 72))
  message(phage, " — temporal module analysis")
  message(strrep("=", 72))

  out_dir <- file.path(OUTPUT_ROOT, phage)
  table_dir <- file.path(out_dir, "tables")
  main_dir <- file.path(out_dir, "figures_main")
  si_dir <- file.path(out_dir, "figures_SI")
  dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(main_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)

  fc <- read_featurecounts(input_file)
  counts <- fc$counts
  lengths <- fc$lengths[rownames(counts)]

  sample_time <- extract_timepoint(colnames(counts))
  if (anyNA(sample_time)) {
    stop(
      phage, ": could not parse time from: ",
      paste(colnames(counts)[is.na(sample_time)], collapse = ", ")
    )
  }

  sample_order <- order(numeric_time(sample_time), colnames(counts))
  counts <- counts[, sample_order, drop = FALSE]
  sample_time <- sample_time[sample_order]
  time_levels <- unique(sample_time[order(numeric_time(sample_time))])

  expected_times <- names(CLASSMAX_TIME_MAP[[phage]])
  if (!identical(time_levels, expected_times)) {
    stop(
      phage, ": observed time points [", paste(time_levels, collapse = ", "),
      "] do not exactly match CLASSMAX_TIME_MAP [",
      paste(expected_times, collapse = ", "), "]."
    )
  }

  tpm_all <- calculate_tpm(counts, lengths)
  detected <- rowSums(counts >= MIN_COUNT) >= MIN_SAMPLES
  if (!any(detected)) stop(phage, ": no genes passed the detection filter.")

  counts_filtered <- counts[detected, , drop = FALSE]
  tpm_filtered <- tpm_all[detected, , drop = FALSE]

  tpm_mean <- vapply(
    time_levels,
    function(tp) rowMeans(tpm_filtered[, sample_time == tp, drop = FALSE]),
    numeric(nrow(tpm_filtered))
  )
  tpm_mean <- as.matrix(tpm_mean)
  rownames(tpm_mean) <- rownames(tpm_filtered)
  colnames(tpm_mean) <- time_levels

  log_tpm <- log2(tpm_mean + 1)
  temporal_sd <- apply(log_tpm, 1, sd)
  variable <- is.finite(temporal_sd) & temporal_sd > 0
  tpm_mean <- tpm_mean[variable, , drop = FALSE]
  log_tpm <- log_tpm[variable, , drop = FALSE]

  if (nrow(tpm_mean) < K + 1) {
    stop(phage, ": too few temporally variable genes for k = ", K, ".")
  }

  gene_max <- apply(tpm_mean, 1, max)
  max_scaled <- sweep(tpm_mean, 1, gene_max, "/")
  max_scaled[!is.finite(max_scaled)] <- 0

  if (nrow(unique(as.data.frame(max_scaled))) < K) {
    stop(phage, ": fewer than ", K, " distinct temporal profiles remain.")
  }

  zscore <- safe_zscore(log_tpm)

  # ---------------------------
  # 6.1 Primary: k-means
  # ---------------------------
  set.seed(SEED)
  km <- kmeans(max_scaled, centers = K, nstart = NSTART, iter.max = 200)
  centers <- km$centers
  cluster_ids <- setNames(as.character(km$cluster), rownames(max_scaled))

  module_map <- label_primary_modules(
    phage,
    centers,
    manual_map = MANUAL_CLUSTER_LABELS[[phage]]
  )
  primary_module <- setNames(
    unname(module_map[cluster_ids]),
    names(cluster_ids)
  )
  module_order <- PRIMARY_MODULE_ORDER[[phage]]

  centroid_audit <- centroid_audit_table(centers, time_levels, module_map)
  centroid_audit$Label_source <- if (
    is.null(MANUAL_CLUSTER_LABELS[[phage]])
  ) "Automatic centroid-shape rule" else "Manual fixed mapping"

  # ---------------------------
  # 6.2 Complementary: Class Max
  # ---------------------------
  peak_index <- max.col(tpm_mean, ties.method = "first")
  peak_time <- time_levels[peak_index]
  peak_class <- unname(CLASSMAX_TIME_MAP[[phage]][peak_time])
  tied_maxima <- rowSums(
    abs(tpm_mean - apply(tpm_mean, 1, max)) < sqrt(.Machine$double.eps)
  ) > 1

  assignments <- data.frame(
    Gene = rownames(max_scaled),
    Primary_cluster = unname(cluster_ids[rownames(max_scaled)]),
    Primary_module = unname(primary_module[rownames(max_scaled)]),
    ClassMax_peak_time = peak_time,
    ClassMax_peak_minute = numeric_time(peak_time),
    ClassMax_category = peak_class,
    ClassMax_tied_maximum = tied_maxima,
    stringsAsFactors = FALSE
  ) |>
    arrange(
      match(Primary_module, module_order),
      Primary_cluster,
      ClassMax_peak_minute,
      Gene
    )

  # ---------------------------
  # 6.3 Tables
  # ---------------------------
  write_matrix_csv(tpm_all, file.path(table_dir, paste0(phage, "_TPM_all_samples.csv")))
  write_matrix_csv(tpm_mean, file.path(table_dir, paste0(phage, "_mean_TPM_timepoints.csv")))
  write_matrix_csv(max_scaled, file.path(table_dir, paste0(phage, "_maximum_scaled_TPM.csv")))
  write_matrix_csv(zscore, file.path(table_dir, paste0(phage, "_gene_wise_Zscore.csv")))
  write.csv(assignments, file.path(table_dir, paste0(phage, "_temporal_assignments.csv")), row.names = FALSE)
  write.csv(centroid_audit, file.path(table_dir, paste0(phage, "_primary_centroid_label_audit.csv")), row.names = FALSE)

  centroid_out <- data.frame(
    Cluster = rownames(centers),
    Module = unname(module_map[rownames(centers)]),
    centers,
    check.names = FALSE
  ) |>
    arrange(match(Module, module_order))
  write.csv(centroid_out, file.path(table_dir, paste0(phage, "_primary_centroids.csv")), row.names = FALSE)

  primary_sizes <- assignments |>
    count(Primary_module, name = "Genes") |>
    transmute(Group = Primary_module, Genes)
  classmax_order <- unique(unname(CLASSMAX_TIME_MAP[[phage]]))
  classmax_sizes <- assignments |>
    count(ClassMax_category, name = "Genes") |>
    transmute(Group = ClassMax_category, Genes)

  write.csv(primary_sizes, file.path(table_dir, paste0(phage, "_primary_module_sizes.csv")), row.names = FALSE)
  write.csv(classmax_sizes, file.path(table_dir, paste0(phage, "_ClassMax_category_sizes.csv")), row.names = FALSE)

  contingency <- as.data.frame.matrix(table(
    Primary_module = assignments$Primary_module,
    ClassMax_category = assignments$ClassMax_category
  ))
  contingency <- data.frame(Primary_module = rownames(contingency), contingency, row.names = NULL)
  write.csv(contingency, file.path(table_dir, paste0(phage, "_primary_vs_ClassMax_contingency.csv")), row.names = FALSE)

  filter_summary <- data.frame(
    Phage = phage,
    Genes_input = nrow(counts),
    Genes_passing_detection = nrow(counts_filtered),
    Genes_temporally_variable = nrow(max_scaled),
    ClassMax_tied_peaks = sum(tied_maxima),
    stringsAsFactors = FALSE
  )
  write.csv(filter_summary, file.path(table_dir, paste0(phage, "_filter_summary.csv")), row.names = FALSE)

  # ---------------------------
  # 6.4 Primary trajectory figure
  # ---------------------------
  trajectory_long <- matrix_to_long(max_scaled, "Relative_expression")
  trajectory_long$Time <- factor(trajectory_long$Time, levels = time_levels)
  trajectory_long$Primary_module <- unname(primary_module[trajectory_long$Gene])
  trajectory_long$ClassMax_category <- assignments$ClassMax_category[
    match(trajectory_long$Gene, assignments$Gene)
  ]

  p_primary <- trajectory_plot(
    trajectory_long,
    group_col = "Primary_module",
    group_order = module_order,
    title = paste0(phage, ": temporal expression modules"),
    subtitle = "Primary classification: unsupervised k-means (k = 3) on maximum-scaled mean TPM",
    y_label = "Relative expression (fraction of maximum TPM)",
    phage = phage
  )
  save_plot_formats(
    p_primary,
    paste0(phage, "_MAIN_primary_kmeans_temporal_profiles"),
    main_dir, 10.5, 4.4
  )

  # ---------------------------
  # 6.5 Complementary Class Max figure
  # ---------------------------
  p_classmax <- trajectory_plot(
    trajectory_long,
    group_col = "ClassMax_category",
    group_order = classmax_order,
    title = paste0(phage, ": Class Max peak-time categories"),
    subtitle = "Complementary analysis: category defined by the time of maximum mean TPM",
    y_label = "Relative expression (fraction of maximum TPM)",
    phage = phage
  )
  save_plot_formats(
    p_classmax,
    paste0(phage, "_SI_complementary_ClassMax_temporal_profiles"),
    si_dir, 10.5, 4.4
  )

  # ---------------------------
  # 6.6 Heatmap and size figures
  # ---------------------------
  p_heat <- heatmap_plot(zscore, assignments, module_order, phage)
  heat_height <- max(6, min(16, nrow(zscore) * 0.045))
  save_plot_formats(
    p_heat,
    paste0(phage, "_MAIN_primary_module_heatmap"),
    main_dir, 7.2, heat_height
  )

  p_primary_size <- module_size_plot(
    primary_sizes, module_order, phage = phage,
    title = paste0(phage, ": primary module sizes")
  )
  p_classmax_size <- module_size_plot(
    classmax_sizes, classmax_order, phage = phage,
    title = paste0(phage, ": Class Max category sizes")
  )
  save_plot_formats(
    p_primary_size,
    paste0(phage, "_MAIN_primary_module_sizes"),
    main_dir, 5.2, 4.2
  )
  save_plot_formats(
    p_classmax_size,
    paste0(phage, "_SI_ClassMax_category_sizes"),
    si_dir, 5.2, 4.2
  )

  primary_summary <- p_primary + p_primary_size +
    plot_layout(widths = c(3.4, 1))
  save_plot_formats(
    primary_summary,
    paste0(phage, "_MAIN_primary_temporal_summary"),
    main_dir, 13.2, 4.5
  )

  # ---------------------------
  # 6.7 Per-phage methods audit
  # ---------------------------
  methods_text <- c(
    paste0("Phage: ", phage),
    paste0("Input: ", input_file),
    paste0("Time points: ", paste(time_levels, collapse = ", ")),
    paste0("Detection filter: >= ", MIN_COUNT, " counts in >= ", MIN_SAMPLES, " biological samples."),
    "TPM was calculated by dividing counts by gene length and scaling length-normalized abundances to one million per sample.",
    "Biological replicates were averaged within each time point.",
    "Primary input: maximum-scaled mean TPM = TPM(t) / maximum TPM across the gene time course.",
    paste0("Primary classification: unsupervised k-means, k = ", K, ", nstart = ", NSTART, ", seed = ", SEED, "."),
    paste0("Primary module labels: ", paste(module_order, collapse = " | "), "."),
    paste0("Cluster-label source: ", unique(centroid_audit$Label_source), "."),
    "Numeric cluster IDs were not interpreted biologically; labels were assigned from centroid shape.",
    "Complementary Class Max analysis used the time point of maximum mean TPM; earliest time was retained for exact ties and ties were flagged.",
    "Class Max was treated as complementary peak-time information, not as ground truth or validation of k-means.",
    "Gene-wise Z-scores of log2(mean TPM + 1) were used only for heatmap visualization and ordering.",
    "Temporal module labels are descriptive within-phage categories, not universal mechanistic regulatory classes."
  )
  writeLines(methods_text, file.path(out_dir, paste0(phage, "_methods_audit.txt")))

  list(
    phage = phage,
    time_levels = time_levels,
    max_scaled = max_scaled,
    assignments = assignments,
    centers = centers,
    centroid_audit = centroid_audit,
    primary_sizes = primary_sizes,
    classmax_sizes = classmax_sizes,
    p_primary = p_primary,
    p_classmax = p_classmax
  )
}


# -----------------------------------------------------------------------------
# 7. RUN BOTH PHAGES
# -----------------------------------------------------------------------------

results <- lapply(names(INPUT_FILES), function(phage) {
  run_phage(phage, INPUT_FILES[[phage]])
})
names(results) <- names(INPUT_FILES)


# -----------------------------------------------------------------------------
# 8. CROSS-PHAGE FIGURES AND TABLES
# -----------------------------------------------------------------------------

cross_dir <- file.path(OUTPUT_ROOT, "cross_phage")
dir.create(cross_dir, recursive = TRUE, showWarnings = FALSE)

p_primary_combined <- results$ZC01$p_primary / results$ZC03$p_primary +
  plot_annotation(tag_levels = "A")
save_plot_formats(
  p_primary_combined,
  "ZC01_ZC03_MAIN_primary_temporal_modules",
  cross_dir, 11.2, 9.0
)

p_classmax_combined <- results$ZC01$p_classmax / results$ZC03$p_classmax +
  plot_annotation(tag_levels = "A")
save_plot_formats(
  p_classmax_combined,
  "ZC01_ZC03_SI_complementary_ClassMax",
  cross_dir, 11.2, 9.0
)

cross_primary_sizes <- bind_rows(lapply(results, function(x) {
  x$primary_sizes |> mutate(Phage = x$phage)
})) |>
  mutate(Fraction = Genes / ave(Genes, Phage, FUN = sum))
write.csv(
  cross_primary_sizes,
  file.path(cross_dir, "ZC01_ZC03_primary_module_sizes.csv"),
  row.names = FALSE
)

cross_assignments <- bind_rows(lapply(results, function(x) {
  x$assignments |> mutate(Phage = x$phage, .before = 1)
}))
write.csv(
  cross_assignments,
  file.path(cross_dir, "ZC01_ZC03_all_temporal_assignments.csv"),
  row.names = FALSE
)


# -----------------------------------------------------------------------------
# 9. GLOBAL AUDIT AND SESSION INFO
# -----------------------------------------------------------------------------

writeLines(
  c(
    "ZC01/ZC03 temporal phage-gene expression workflow",
    paste0("Run date: ", Sys.time()),
    "Primary classification: unsupervised k-means on maximum-scaled mean TPM.",
    paste0("K-means: k = ", K, "; nstart = ", NSTART, "; seed = ", SEED, "."),
    "ZC01 primary modules: Variable | Early-like | Late-like.",
    "ZC03 primary modules: Early-like | Middle-like | Late-like.",
    "Complementary classification: Class Max peak-time categories.",
    "Visualization: gene-wise Z-scores of log2(mean TPM + 1).",
    "Module colors: phage-specific light-to-dark shades; ZC01 #D55E00, ZC03 #2F6DAA.",
    "Variable is a very light tint and does not represent an ordered temporal stage.",
    "Class Max is complementary and is not treated as ground truth.",
    "Mfuzz and gene-subsampling stability analyses are not part of this streamlined workflow."
  ),
  file.path(OUTPUT_ROOT, "WORKFLOW_METHODS.txt")
)

capture.output(sessionInfo(), file = file.path(OUTPUT_ROOT, "sessionInfo.txt"))

message("\nAnalysis complete.")
message("Output root: ", OUTPUT_ROOT)
message("Primary: k-means temporal modules.")
message("Complementary: Class Max peak-time categories.")


return(list(results=results,output_root=OUTPUT_ROOT))

}

run_genome_and_main_figure <- function(temporal) {
# =============================================================================
# PART 2. Genome maps and the integrated Fig. 2
# Compact temporal-module genome maps | ZC01 and ZC03
# Colours match PART 1 (same white-mixing fractions).
# Does not reclassify genes. Maps Primary_module from the existing assignments.
# Main map: compact 2-row ggplot, no long functional labels, no large empty y space.
# CDS polygons follow GenBank genomic positions and strand direction.
# Separate optional annotated map uses numbered callouts and an exported key.
# =============================================================================

# 0. INPUTS: explicit paths supplied for the manuscript workflow.
TEMPORAL_ROOT <- temporal$output_root
ASSIGNMENT_FILES <- setNames(vapply(c("ZC01","ZC03"),function(p)
 file.path(TEMPORAL_ROOT,p,"tables",paste0(p,"_temporal_assignments.csv")),character(1)),c("ZC01","ZC03"))
GBK_FILES <- CONFIG$gbk_files
OUTPUT_DIR <- file.path(TEMPORAL_ROOT,"genome_maps_compact")
# Validate all explicit inputs before attempting analysis or creating outputs.
input_paths <- c(setNames(GBK_FILES, paste0(names(GBK_FILES), " GenBank")),
                 setNames(ASSIGNMENT_FILES, paste0(names(ASSIGNMENT_FILES), " assignments")))
missing_paths <- input_paths[!file.exists(input_paths)]
if (length(missing_paths)) {
  stop("Input files not found:\n", paste(names(missing_paths), missing_paths,
       sep = ": ", collapse = "\n"), "\nCheck the path settings above.")
}
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

PHAGE_COLORS <- c(ZC01="#D55E00",ZC03="#2F6DAA")
mix_with_white <- function(color,white_fraction) {
 stopifnot(white_fraction>=0,white_fraction<=1)
 c <- grDevices::col2rgb(color)[,1]
 m <- round(c*(1-white_fraction)+255*white_fraction)
 grDevices::rgb(m[1],m[2],m[3],maxColorValue=255)
}
MODULE_COLORS <- lapply(PHAGE_COLORS,function(base) c(
 "Variable"=mix_with_white(base,.80),"Early-like"=mix_with_white(base,.55),
 "Middle-like"=mix_with_white(base,.25),"Late-like"=base,
 "Not classified"="#BDBDBD"))
MODULE_ORDER <- list(ZC01=c("Variable","Early-like","Late-like","Not classified"),
                     ZC03=c("Early-like","Middle-like","Late-like","Not classified"))
# Variable is NOT a temporal phase; its light tint only matches the other figures.
PNG_DPI <- 600
FIGURE_WIDTH <- 7.2       # inches; full-width manuscript figure
MAIN_HEIGHT <- 3.6      # compact combined map including a two-row legend
SINGLE_HEIGHT <- 2.35
ANNOTATED_HEIGHT <- 4.3
MAKE_ANNOTATED_MAP <- TRUE
MAX_LABELS_PER_PHAGE <- 8L
# independent: each genome fills its own track; x axes are separately labeled.
# common: same bp-to-physical-length scale in both tracks; retain true length gaps.
X_SCALE <- "common"
SHOW_UNCLASSIFIED_LEGEND <- TRUE
# GenBank LOCUS supplies the complete reference length for each phage.
# Optional overrides must be justified by the actual reference sequence.
GENOME_LENGTH_OVERRIDE <- c(ZC01=NA_real_,ZC03=NA_real_) # Default: actual LOCUS lengths
SHOW_FUNCTION_TRACK <- TRUE
# Functional colors are categorical and identical across both phages.
# Read existing Phold /function and /phrog annotations; no annotation search is run.
FUNCTION_CATEGORIES <- c(
 "DNA, RNA and nucleotide metabolism", "head and packaging", "lysis", "tail",
 "transcription regulation", "connector", "other", "unknown function")
DEFAULT_FUNCTION_COLORS <- c(
 "DNA, RNA and nucleotide metabolism"="#729FCB",
 "head and packaging"="#AA94BC", "lysis"="#CD8E8E", "tail"="#75AD9D",
 "transcription regulation"="#D6AB79", "connector"="#B99B83",
 "other"="#A9A9A9", "unknown function"="#E5E5E5")
FUNCTION_LEGEND_LABELS <- c(
 "DNA, RNA and nucleotide metabolism"="DNA, RNA and nucleotide\nmetabolism",
 "head and packaging"="Head and packaging", "lysis"="Lysis", "tail"="Tail",
 "transcription regulation"="Transcription regulation", "connector"="Connector",
 "other"="Other", "unknown function"="Unknown function")
FUNCTION_COLOR_FILE <- CONFIG$palette_file
FUNCTION_ANNOTATION_FILE <- file.path(OUTPUT_DIR,"functional_annotations_manual.csv")
# Default: plot directly from Phold. Set REVIEW_ONLY=TRUE to export review files only.
# Existing spreadsheets are ignored unless USE_MANUAL_OVERRIDES=TRUE.
REVIEW_ONLY <- CONFIG$review_only
REQUIRE_ALL_GENES_REVIEWED <- TRUE
USE_MANUAL_OVERRIDES <- CONFIG$use_manual_overrides # TRUE only to apply a reviewed CSV instead of Phold categories
# Existing editable input files are NEVER overwritten by this script.
FUNCTION_COLORS <- DEFAULT_FUNCTION_COLORS

# Canonicalize category labels in memory only; never rewrite manual inputs.
# Hypothetical proteins remain present and are displayed as Unknown function.
normalize_function_category <- function(x) {
 x <- trimws(as.character(x))
 key <- tolower(gsub("[[:space:]]+", " ", x))
 aliases <- c("hypothetical protein", "hypothetical proteins", "unknown function")
 key[!is.na(key) & key %in% aliases] <- "unknown function"
 i <- match(key, tolower(FUNCTION_CATEGORIES))
 matched <- !is.na(i)
 x[matched] <- FUNCTION_CATEGORIES[i[matched]]
 x
}

suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(scales)})

save_plot_formats <- function(plot_obj,stem,width,height) {
 dev <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
 ggsave(file.path(OUTPUT_DIR,paste0(stem,".pdf")),plot_obj,width=width,height=height,device=dev,bg="white")
 ggsave(file.path(OUTPUT_DIR,paste0(stem,".svg")),plot_obj,width=width,height=height,device=svglite::svglite,bg="white")
 ggsave(file.path(OUTPUT_DIR,paste0(stem,".png")),plot_obj,width=width,height=height,dpi=PNG_DPI,bg="white")
}
# Parse standard GenBank feature tables without an additional package.
# Multiline qualifier values are joined; translations are not used for mapping.
read_phage_gbk <- function(file,phage) {
 lines <- readLines(file,warn=FALSE)
 loci <- lines[grepl("^LOCUS\\s",lines)]
 if (length(loci)!=1L) stop("Expected one GenBank record per phage: ",file)
 fields <- strsplit(trimws(loci),"\\s+")[[1]]
 genome_length <- suppressWarnings(as.numeric(fields[3]))
 if (!is.finite(genome_length)) stop("Invalid LOCUS length: ",file)
 seqid <- fields[2]
 start <- which(grepl("^FEATURES",lines)); end <- which(grepl("^(ORIGIN|CONTIG|//)",lines))
 if (length(start)!=1L || !length(end)) stop("Missing FEATURES / record end: ",file)
 end <- end[end>start][1]
 block <- lines[seq.int(start+1L,end-1L)]
 heads <- which(grepl("^     [A-Za-z][A-Za-z0-9_]* +",block))
 if (!length(heads)) stop("No GenBank features: ",file)
 stops <- c(heads[-1]-1L,length(block))
 rows <- list()
 for (j in seq_along(heads)) {
  z <- block[heads[j]:stops[j]]
  type <- trimws(substr(z[1],6,20))
  if (type!="CDS") next
  bodies <- trimws(substring(z,22))
  qstart <- which(startsWith(bodies,"/"))
  first <- if(length(qstart)) qstart[1] else length(bodies)+1L
  location <- gsub("\\s+","",paste(bodies[seq_len(first-1L)],collapse=""))
  # Do not silently span joins/origin-wrapping CDSs with a single arrow.
  if (!grepl("^(complement\\()?<?[0-9]+\\.\\.>?[0-9]+\\)?$",location))
   stop("Unsupported multipart or complex CDS location: ",location," in ",file,
        ". A segment-aware map is required for this feature.")
  numbers <- regmatches(location,gregexpr("[0-9]+",location))[[1]]
  coords <- as.numeric(numbers)
  qualifiers <- list()
  if(length(qstart)) for(k in seq_along(qstart)) {
   qend <- if(k<length(qstart)) qstart[k+1]-1L else length(bodies)
   q <- paste(bodies[qstart[k]:qend],collapse=" ")
   key <- sub("^/([^= ]+).*","\\1",q)
   value <- if(grepl("=",q,fixed=TRUE)) sub("^/[^=]+=","",q) else "TRUE"
   value <- sub('^"','',value);value <- sub('"$','',value)
   qualifiers[[key]] <- value
  }
  getq <- function(k) if(is.null(qualifiers[[k]])) NA_character_ else qualifiers[[k]]
  ids <- c(getq("ID"),getq("locus_tag"),getq("protein_id"))
  ids <- ids[!is.na(ids)&nzchar(ids)]
  if(!length(ids)) stop("CDS lacks ID/locus_tag/protein_id: ",location)
  id <- ids[1];strand <- if(startsWith(location,"complement")) "-" else "+"
  product <- getq("product")
  if(is.na(product)||!nzchar(product)) product <- "hypothetical protein"
  rows[[length(rows)+1L]] <- data.frame(Seqid=seqid,Source="Phold GenBank",Type="CDS",
   Start=coords[1],End=coords[2],Strand=strand,ID=id,Gene=id,
   locus_tag=getq("locus_tag"),gene_attr=getq("gene"),Name=getq("protein_id"),
   Parent=NA_character_,Product=product,Phold_function=getq("function"),
   PHROG=getq("phrog"),Phage=phage,Forward=strand=="+",
   Midpoint=mean(coords),Genome_length=genome_length,stringsAsFactors=FALSE)
 }
 cds <- bind_rows(rows)
 if(!nrow(cds)) stop("No CDSs in ",file)
 if(anyDuplicated(cds$ID)) stop("Duplicate CDS IDs in ",file)
 message(phage,": ",nrow(cds)," CDSs; LOCUS length ",genome_length," bp")
 cds
}

# -----------------------------------------------------------------------------
# 4. TEMPORAL ASSIGNMENTS
# -----------------------------------------------------------------------------

read_temporal_assignments <- function(
    file,
    phage
) {
  
  if (!file.exists(file)) {
    stop(
      "\n",
      phage,
      ": temporal assignment file not found:\n  ",
      file,
      "\n\nRun the revised temporal-classification workflow first."
    )
  }
  
  message(
    "\nReading temporal assignments for ",
    phage,
    ":\n  ",
    file
  )
  
  x <- read.csv(
    file,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  
  required <- c(
    "Gene",
    "Primary_cluster",
    "Primary_module"
  )
  
  missing_cols <- setdiff(
    required,
    colnames(x)
  )
  
  if (length(missing_cols) > 0L) {
    stop(
      phage,
      ": assignment table is missing required column(s):\n  ",
      paste(
        missing_cols,
        collapse = ", "
      )
    )
  }
  
  if (!"ClassMax_peak_time" %in% colnames(x)) x$ClassMax_peak_time <- NA_real_
  x$Gene <- trimws(as.character(x$Gene))
  x$Primary_module <- trimws(as.character(x$Primary_module))
  if (any(is.na(x$Gene) | !nzchar(x$Gene))) stop("Empty assignment Gene IDs: ",phage)
  unknown <- setdiff(unique(na.omit(x$Primary_module)), MODULE_ORDER[[phage]])
  if (length(unknown)) stop("Unknown temporal module for ",phage,": ",paste(unknown,collapse=", "))
  if (!"ClassMax_category" %in% colnames(x)) {
    x$ClassMax_category <- NA_character_
  }
  
  if (anyDuplicated(x$Gene)) {
    stop(
      phage,
      ": duplicated Gene IDs in temporal assignment table."
    )
  }
  
  message(
    "Temporally classified genes: ",
    nrow(x)
  )
  
  x
}


# -----------------------------------------------------------------------------
# 5. ROBUST GENE-ID MATCHING
# -----------------------------------------------------------------------------

choose_gff_gene_key <- function(
    gff,
    assignments,
    phage
) {
  
  candidates <- c(
    "Gene",
    "ID",
    "locus_tag",
    "gene_attr",
    "Name",
    "Parent"
  )
  
  candidates <- candidates[
    candidates %in% colnames(gff)
  ]
  
  scores <- lapply(
    candidates,
    function(candidate) {
      
      values <- as.character(
        gff[[candidate]]
      )
      
      values <- values[
        !is.na(values) &
          values != ""
      ]
      
      n_match <- length(
        intersect(
          unique(values),
          unique(assignments$Gene)
        )
      )
      
      data.frame(
        Candidate = candidate,
        Matches = n_match,
        Assignment_fraction = n_match / nrow(assignments),
        stringsAsFactors = FALSE
      )
    }
  )
  
  scores <- bind_rows(scores) |>
    arrange(
      desc(Matches),
      Candidate
    )
  
  message(
    "\n",
    phage,
    " — gene-ID matching candidates:"
  )
  
  print(scores)
  
  best <- scores$Candidate[[1]]
  best_matches <- scores$Matches[[1]]
  
  if (best_matches == 0L) {
    
    message(
      "\nFirst GFF IDs:"
    )
    print(
      head(
        gff$Gene,
        12
      )
    )
    
    message(
      "\nFirst temporal-assignment IDs:"
    )
    print(
      head(
        assignments$Gene,
        12
      )
    )
    
    stop(
      "\n",
      phage,
      ": no compatible identifier was found between GFF and ",
      "temporal assignments."
    )
  }
  
  message(
    "Using GFF identifier column: ",
    best
  )
  
  gff$Join_gene <- as.character(gff[[best]])
  matched_ids <- gff$Join_gene[gff$Join_gene %in% assignments$Gene]
  if (anyDuplicated(matched_ids)) stop("Selected GFF key maps one assignment to multiple CDSs; curate ",phage)
  
  list(
    gff = gff,
    key = best,
    scores = scores
  )
}


merge_annotation_and_modules <- function(
    gff,
    assignments,
    phage
) {
  
  key_result <- choose_gff_gene_key(
    gff,
    assignments,
    phage
  )
  
  gff <- key_result$gff
  
  common <- intersect(
    gff$Join_gene,
    assignments$Gene
  )
  
  message(
    "\n",
    strrep("=", 72)
  )
  message(
    phage,
    " — GFF / temporal-module merge audit"
  )
  message(
    strrep("=", 72)
  )
  
  message(
    "CDS in GFF: ",
    nrow(gff)
  )
  
  message(
    "Genes in temporal classification: ",
    nrow(assignments)
  )
  
  message(
    "Matched classified genes: ",
    length(common)
  )
  
  match_fraction <- length(common) /
    nrow(assignments)
  
  message(
    "Classified genes matched to GFF: ",
    sprintf(
      "%.1f%%",
      100 * match_fraction
    )
  )
  
  if (match_fraction < 0.95) {
    
    missing_ids <- setdiff(
      assignments$Gene,
      gff$Join_gene
    )
    
    warning(
      "\n",
      phage,
      ": fewer than 95% of temporally classified genes matched.\n",
      "Unmatched assignment IDs (first 20):\n  ",
      paste(
        head(
          missing_ids,
          20
        ),
        collapse = ", "
      )
    )
  }
  
  merged <- gff |>
    left_join(
      assignments |>
        select(
          Gene,
          Primary_cluster,
          Primary_module,
          ClassMax_peak_time,
          ClassMax_category
        ),
      by = c(
        "Join_gene" = "Gene"
      )
    ) |>
    mutate(
      Temporal_module = ifelse(
        is.na(Primary_module),
        "Not classified",
        Primary_module
      ),
      
      Temporal_module = factor(
        Temporal_module,
        levels = MODULE_ORDER[[phage]]
      ),
      
      Join_gene = as.character(
        Join_gene
      )
    )
  
  # Attach matching audit as attribute for output.
  attr(
    merged,
    "id_key"
  ) <- key_result$key
  
  attr(
    merged,
    "id_scores"
  ) <- key_result$scores
  
  merged
}


# -----------------------------------------------------------------------------


# LENGTHS, POLYGONS AND COMPACT LAYOUT ---------------------------------------
read_genome_extent <- function(file,df,phage) {
 if(n_distinct(df$Seqid)!=1L) stop("Expected one reference per phage")
 n <- unique(df$Genome_length)
 if(length(n)!=1L || !is.finite(n)) stop("Invalid GenBank genome length")
 source <- "GenBank LOCUS"
 override <- GENOME_LENGTH_OVERRIDE[[phage]]
 if(is.finite(override)) {n <- override;source <- "explicit override"}
 if(any(!is.finite(df$Start)|!is.finite(df$End)|df$Start<1|df$End<df$Start|df$End>n))
  stop("CDS coordinates outside genome: ",phage)
 data.frame(Phage=phage,Genome_extent=n,Length_source=source)
}
# Polygons use base-pair coordinates. Tip width is capped by each gene's length,
# so small CDSs remain visible and no coordinate is expanded to exaggerate size.
make_polygons <- function(df,head_bp) {
 bind_rows(lapply(seq_len(nrow(df)),function(i) {
  r <- df[i,]; a <- r$Start; b <- r$End; h <- min(head_bp,(b-a)/2)
  y <- .16
  if (r$Strand=="+") {x <- c(a,b-h,b-h,b,b-h,b-h,a);v <- c(-y,-y,-y,y*0,y,y,y)}
  else if (r$Strand=="-") {x <- c(b,a+h,a+h,a,a+h,a+h,b);v <- c(-y,-y,-y,0,y,y,y)}
  else {x <- c(a,b,b,a);v <- c(-y,-y,y,y)}
  data.frame(Phage=r$Phage,ID=r$ID,Color_key=r$Color_key,x=x,y=v,
             Polygon_id=paste(r$Phage,r$ID,sep="::"))
 }))
}
color_spec <- function(df) {
 keys <- labels <- character(); vals <- character()
 for (p in unique(as.character(df$Phage))) {
  modules <- MODULE_ORDER[[p]]
  if (!SHOW_UNCLASSIFIED_LEGEND) modules <- setdiff(modules,"Not classified")
  else if (!any(as.character(df$Temporal_module[df$Phage==p])=="Not classified"))
   modules <- setdiff(modules,"Not classified")
  for (m in MODULE_ORDER[[p]]) vals[paste(p,m,sep="::")] <- MODULE_COLORS[[p]][[m]]
  keys <- c(keys,paste(p,modules,sep="::"))
  labels <- c(labels,paste(p,modules,sep=" · "))
 }
 list(values=vals,breaks=keys,labels=labels)
}
short_function <- function(products) {
 rules <- c("RNA polymerase"="RNAP","ribonucleotide reductase"="RNR",
 "DNA polymerase"="DNA pol","primase"="Primase","helicase"="Helicase",
 "terminase"="Terminase","portal"="Portal","capsid|major head"="Capsid",
 "tape measure"="Tape measure","tail fiber"="Tail fiber",
 "holin"="Holin","endolysin|lysin"="Endolysin","spanin"="Spanin")
 vapply(products,function(z) {
  hit <- which(vapply(names(rules),function(p) grepl(p,z,ignore.case=TRUE),logical(1)))
  if (length(hit)) unname(rules[hit[1]]) else NA_character_
 },character(1))
}
make_labels <- function(df) {
 df |> mutate(Function=short_function(Product)) |> filter(!is.na(Function)) |>
  arrange(Phage,Start) |> group_by(Phage,Function) |> slice_head(n=1) |>
  ungroup() |> arrange(Phage,Start) |> group_by(Phage) |>
  slice_head(n=MAX_LABELS_PER_PHAGE) |> mutate(Callout=row_number()) |> ungroup()
}

# Functional categories use product annotation, not temporal module or genome
# position. They are broad descriptive assignments, not validated operons.
classify_product_function <- function(products) {
 vapply(products,function(z) {
  if (is.na(z) || !nzchar(trimws(z)) ||
      grepl("hypothetical|uncharacteri[sz]ed|unknown function|unannotated|domain of unknown function",z,ignore.case=TRUE))
    return("unknown function")
  # More specific functions precede generic DNA / head / tail words.
  if (grepl("integrase|excisionase|site.specific recombinase",z,ignore.case=TRUE)) return("other")
  if (grepl("holin|endolysin|spanin|lysozyme|lysis protein|lysin",z,ignore.case=TRUE)) return("lysis")
  if (grepl("head.tail.*(join|connect)|connector|neck protein|head completion|tail completion|adaptor",z,ignore.case=TRUE))
    return("connector")
  if (grepl("capsid|major head|head protein|portal|terminase|scaffold|DNA packaging",z,ignore.case=TRUE))
    return("head and packaging")
  if (grepl("\\btail\\b|baseplate|tape measure",z,ignore.case=TRUE,perl=TRUE)) return("tail")
  if (grepl("transcription.*(regulat|repressor|activator)|sigma factor|antiterminat|Cro repressor|CI repressor",z,ignore.case=TRUE))
    return("transcription regulation")
  if (grepl("RNA polymerase|DNA polymerase|primase|helicase|DNA ligase|ribonucleotide reductase|thymidylate|dUTPase|nuclease|DNA.*(replic|repair|methyl)|nucleotide.*(synth|metab)|recombinase",z,ignore.case=TRUE))
    return("DNA, RNA and nucleotide metabolism")
  # Functions outside the eight display categories remain annotated as other.
  "other"
 },character(1))
}
kbp_labels <- function(z) vapply(z,function(v) {
 k <- v/1000
 if (abs(k-round(k))<1e-8) sprintf("%.0f",k) else sub("0+$","",sprintf("%.3f",k))
},character(1))
make_map <- function(df,extents,annotated=FALSE,labels=NULL) {
 df <- df |> mutate(Phage=factor(Phage,levels=c("ZC01","ZC03")),
  Color_key=paste(Phage,as.character(Temporal_module),sep="::"))
 if (!"Function" %in% names(df)) df$Function <- classify_product_function(df$Product)
 extent <- extents |> filter(Phage %in% as.character(df$Phage)) |>
  mutate(Phage=factor(Phage,levels=c("ZC01","ZC03")))
 colors <- color_spec(df)
 polys <- make_polygons(df,head_bp=max(extent$Genome_extent)*.004)
 p <- ggplot() +
  geom_blank(data=extent,aes(x=0,y=0)) +
  geom_blank(data=extent,aes(x=Genome_extent,y=0)) +
  geom_segment(data=extent,aes(x=0,xend=Genome_extent,y=0,yend=0),linewidth=.25,colour="#999999") +
  geom_polygon(data=polys,aes(x=x,y=y,group=Polygon_id,fill=Color_key),
   colour="#555555",linewidth=.10) +
  facet_wrap(vars(Phage),ncol=1,scales=if (X_SCALE=="independent") "free_x" else "fixed",strip.position="left") +
  scale_fill_manual(values=colors$values,breaks=colors$breaks,labels=colors$labels,
   name="Temporal module",drop=FALSE,na.value="#BDBDBD") +
  scale_x_continuous(labels=kbp_labels,
   breaks=function(limits) {
    n <- max(extent$Genome_extent)
    b <- seq(0,floor(n/10000)*10000,by=10000)
    # Avoid nearly overlapping last regular tick and exact endpoint.
    b <- b[n-b>=3000 | b==0]
    # Exact length is already printed above each endpoint. Regular ticks avoid
    # a long terminal axis label extending beyond the exported canvas.
    b
   },expand=expansion(mult=c(.001,.008))) +
  scale_y_continuous(limits=if (annotated) c(-.50,.65) else c(-.50,.32),expand=expansion(mult=0)) +
  labs(x="Genome position (kbp)",y=NULL) +
  guides(fill=guide_legend(nrow=if (n_distinct(df$Phage)>1) 2 else 1,byrow=TRUE,order=1,
   override.aes=list(linewidth=.15))) +
  theme_classic(base_size=9) + theme(
   axis.text.x=element_text(size=8,colour="black",margin=margin(t=1)),
   axis.title.x=element_text(size=9,margin=margin(t=2)),
   axis.text.y=element_blank(),axis.ticks.y=element_blank(),axis.line.y=element_blank(),
   axis.line.x=element_line(linewidth=.25),axis.ticks.x=element_line(linewidth=.25),
   axis.ticks.length=grid::unit(1,"mm"),strip.background=element_blank(),
   strip.placement="outside",strip.text.y.left=element_text(angle=0,face="bold",size=10,margin=margin(r=4)),
   panel.spacing.y=grid::unit(2,"mm"),legend.position="bottom",legend.text=element_text(size=8),
   legend.key.width=grid::unit(3,"mm"),legend.key.height=grid::unit(2.5,"mm"),
   legend.spacing.x=grid::unit(1,"mm"),legend.margin=margin(1,0,0,0),
   legend.box.margin=margin(0,0,0,0),plot.margin=margin(2,6,2,2))
 # Exact endpoints belong to each genome backbone; shared axes can extend
 # beyond the shorter genome without implying additional sequence.
 p <- p + geom_segment(data=extent,aes(x=Genome_extent,xend=Genome_extent,y=-.18,yend=.18),
   linewidth=.35,colour="#333333") +
  geom_text(data=extent,aes(x=Genome_extent,y=.24,
    label=paste0(format(Genome_extent,big.mark=",",scientific=FALSE,trim=TRUE)," bp")),
    hjust=1,size=2.5,colour="#333333")
 if (SHOW_FUNCTION_TRACK) {
  present_functions <- names(FUNCTION_COLORS)[names(FUNCTION_COLORS) %in% df$Function]
  # A second fill scale keeps temporal and functional encodings independent.
  # Remove repetitive region labels: individual CDS colors now carry function.
  p <- p + ggnewscale::new_scale_fill() +
   geom_rect(data=df,aes(xmin=Start,xmax=End,ymin=-.35,ymax=-.23,fill=Function),
    colour="white",linewidth=.10) +
   scale_fill_manual(values=FUNCTION_COLORS,breaks=present_functions,
    labels=unname(FUNCTION_LEGEND_LABELS[present_functions]),drop=FALSE,
    name="Putative function",na.value=FUNCTION_COLORS[["unknown function"]]) +
   guides(fill=guide_legend(ncol=4,byrow=TRUE,order=2)) +
   theme(legend.box="vertical",legend.title=element_text(size=8,face="bold"),
         legend.text=element_text(size=7.5),legend.box.spacing=grid::unit(1,"mm"))
 }
 if (annotated && !is.null(labels) && nrow(labels)) {
  p <- p + ggrepel::geom_text_repel(data=labels,
   aes(x=Midpoint,y=.43,label=Callout),size=2.5,direction="x",seed=42,
   ylim=c(.35,.57),min.segment.length=0,segment.size=.2,
   box.padding=.10,point.padding=.04,max.overlaps=Inf) +
   geom_segment(data=labels,aes(x=Midpoint,xend=Midpoint,y=.16,yend=.35),linewidth=.2)
 }
 p
}

# 7. RUN / EXPORT -------------------------------------------------------------
if (!X_SCALE %in% c("common","independent")) stop("X_SCALE must be common or independent")
all_tables <- list(); lengths <- list()
for (phage in names(ASSIGNMENT_FILES)) {
 gff <- read_phage_gbk(GBK_FILES[[phage]],phage)
 assignments <- read_temporal_assignments(ASSIGNMENT_FILES[[phage]],phage)
 merged <- merge_annotation_and_modules(gff,assignments,phage)
 lengths[[phage]] <- read_genome_extent(GBK_FILES[[phage]],gff,phage)
 write.csv(attr(merged,"id_scores"),file.path(OUTPUT_DIR,paste0(phage,"_ID_matching_audit.csv")),row.names=FALSE)
 write.csv(merged,file.path(OUTPUT_DIR,paste0(phage,"_genome_temporal_modules.csv")),row.names=FALSE)
 unmatched <- assignments[!assignments$Gene %in% merged$Join_gene,]
 write.csv(unmatched,file.path(OUTPUT_DIR,paste0(phage,"_assignments_without_CDS_match.csv")),row.names=FALSE)
 # Assignment tables may contain tRNAs; the CDS map does not silently draw them.
 all_tables[[phage]] <- merged
}
combined <- bind_rows(all_tables)
extents <- bind_rows(lengths)
# Editable colors: bootstrap only if absent, then READ the actual file.
if (!file.exists(FUNCTION_COLOR_FILE)) write.csv(
 data.frame(Function=FUNCTION_CATEGORIES,Hex=unname(DEFAULT_FUNCTION_COLORS[FUNCTION_CATEGORIES])),
 FUNCTION_COLOR_FILE,row.names=FALSE)
colors <- read.csv(FUNCTION_COLOR_FILE,stringsAsFactors=FALSE,check.names=FALSE)
if (!all(c("Function","Hex") %in% names(colors))) stop("Color CSV requires Function and Hex columns")
colors$Function <- normalize_function_category(colors$Function); colors$Hex <- trimws(colors$Hex)
if (anyDuplicated(colors$Function)) stop("Duplicate categories in color CSV")
missing_colors <- setdiff(FUNCTION_CATEGORIES,colors$Function)
if (length(missing_colors)) stop("Color CSV missing categories: ",paste(missing_colors,collapse=", "))
# Earlier 10-category color files are accepted; unused categories are reported.
extra_colors <- setdiff(colors$Function,FUNCTION_CATEGORIES)
if (length(extra_colors)) message("Ignoring unused color categories: ",paste(extra_colors,collapse=", "))
colors <- colors[match(FUNCTION_CATEGORIES,colors$Function),]
if (any(is.na(colors$Hex) | !grepl("^#[0-9A-Fa-f]{6}$",colors$Hex)))
 stop("Use #RRGGBB hexadecimal colors in the Hex column")
FUNCTION_COLORS <- setNames(colors$Hex,colors$Function)

# Bootstrap a FULL gene-level review table. It is separate from the color CSV:
# changing Hex changes appearance; changing Function changes CDS annotations.
# The /function qualifier is authoritative; missing qualifiers remain unknown.
combined$Function_initial <- normalize_function_category(combined$Phold_function)
missing_function <- is.na(combined$Function_initial) | !nzchar(combined$Function_initial)
combined$Function_initial[missing_function] <- "unknown function"
outside <- !combined$Function_initial %in% FUNCTION_CATEGORIES
if(any(outside)) message("Phold categories collapsed to other for display: ",
 paste(unique(combined$Phold_function[outside]),collapse=", "))
combined$Function_initial[outside] <- "other"
if (!file.exists(FUNCTION_ANNOTATION_FILE)) {
 review <- combined |> transmute(Phage,ID,Join_gene,Start,End,Strand,Product,
  Function=Function_initial,Source="Phold GenBank /function",
  Evidence=paste0("PHROG=",PHROG,"; function=",Phold_function),Reviewed=FALSE,Notes="")
 write.csv(review,FUNCTION_ANNOTATION_FILE,row.names=FALSE,na="")
}
if (USE_MANUAL_OVERRIDES) {
review <- read.csv(FUNCTION_ANNOTATION_FILE,stringsAsFactors=FALSE,check.names=FALSE)
must <- c("Phage","ID","Function")
if (!all(must %in% names(review))) stop("Manual annotation CSV requires Phage, ID, Function")
for (column in must) review[[column]] <- trimws(as.character(review[[column]]))
if (any(is.na(review$Phage) | is.na(review$ID) | !nzchar(review$ID))) stop("Empty gene keys in manual annotation CSV")
if (anyDuplicated(review[c("Phage","ID")])) stop("Duplicate Phage/ID pairs in manual annotation CSV")
review$Function_submitted <- review$Function
review$Function <- normalize_function_category(review$Function)
normalized <- !is.na(review$Function_submitted) & !is.na(review$Function) &
 review$Function_submitted != review$Function
if (any(normalized)) message("Normalized functional labels for ",sum(normalized),
 " CDSs in memory; original manual annotation file preserved.")
invalid <- is.na(review$Function) | !review$Function %in% FUNCTION_CATEGORIES
if (any(invalid)) stop("Invalid Function in manual annotation CSV: ",
 paste(unique(review$Function[invalid]),collapse=", "),
 ". Use the eight FUNCTION_CATEGORIES labels; hypothetical protein(s) is accepted as unknown function.")
for (column in c("Source","Evidence","Notes")) if (!column %in% names(review)) review[[column]] <- ""
if (!"Reviewed" %in% names(review)) review$Reviewed <- FALSE
reviewed_raw <- tolower(trimws(as.character(review$Reviewed)))
if (any(!is.na(reviewed_raw) & !reviewed_raw %in% c("true","false","yes","no","1","0","")))
 stop("Reviewed must be TRUE/FALSE, yes/no, or 1/0")
review$Reviewed <- !is.na(reviewed_raw) & reviewed_raw %in% c("true","yes","1")
key <- paste(combined$Phage,combined$ID,sep="::")
review_key <- paste(review$Phage,review$ID,sep="::")
if (any(!review_key %in% key)) stop("Manual annotation CSV includes IDs absent from current GFF; check Phage/ID")
missing_review <- setdiff(key,review_key)
if (length(missing_review)) stop("Manual review table is incomplete. Missing keys: ",paste(missing_review,collapse=", "))
i <- match(key,review_key)
combined$Function_submitted <- review$Function_submitted[i]
combined$Function <- review$Function[i]
combined$Function_reviewed <- review$Reviewed[i]
combined$Function_basis <- ifelse(combined$Function_reviewed,"Manually reviewed",
                                 "Editable annotation, not yet reviewed")
combined$Function_source <- review$Source[i]
combined$Function_evidence <- review$Evidence[i]
combined$Function_notes <- review$Notes[i]
} else {
 combined$Function_submitted <- combined$Phold_function
 combined$Function <- combined$Function_initial
 combined$Function_reviewed <- FALSE
 combined$Function_basis <- "Phold GenBank /function; computational annotation"
 combined$Function_source <- "Phold GenBank"
 combined$Function_evidence <- paste0("PHROG=",combined$PHROG)
 combined$Function_notes <- ""
}
write.csv(combined |> select(Phage,ID,Join_gene,Start,End,Product,Phold_function,PHROG,Function_initial,Function_submitted,Function,
 Function_reviewed,Function_basis,Function_source,Function_evidence,Function_notes,Temporal_module),
 file.path(OUTPUT_DIR,"functional_category_audit.csv"),row.names=FALSE)
write.csv(colors,file.path(OUTPUT_DIR,"functional_category_colors_USED.csv"),row.names=FALSE)
write.csv(combined |> filter(!Function_reviewed) |> select(Phage,ID,Product,Function),
 file.path(OUTPUT_DIR,"functional_annotations_NOT_REVIEWED.csv"),row.names=FALSE)
if (USE_MANUAL_OVERRIDES && !REVIEW_ONLY && REQUIRE_ALL_GENES_REVIEWED && any(!combined$Function_reviewed))
 stop("Some CDSs have not been reviewed. Edit functional_annotations_manual.csv and set Reviewed=TRUE after checking each annotation. ",
      "See functional_annotations_NOT_REVIEWED.csv.")
write.csv(combined |> count(Phage,Function,name="CDS"),
 file.path(OUTPUT_DIR,"functional_category_counts.csv"),row.names=FALSE)
for (phage in names(all_tables)) all_tables[[phage]] <- combined |> filter(Phage==phage)
write.csv(extents,file.path(OUTPUT_DIR,"genome_extents.csv"),row.names=FALSE)
write.csv(combined,file.path(OUTPUT_DIR,"ZC01_ZC03_genome_temporal_modules.csv"),row.names=FALSE)
write.csv(combined |> count(Phage,Temporal_module,name="CDS"),
 file.path(OUTPUT_DIR,"module_counts.csv"),row.names=FALSE)
palette_table <- bind_rows(lapply(names(MODULE_COLORS),function(p)
 data.frame(Phage=p,Module=names(MODULE_COLORS[[p]]),Hex=unname(MODULE_COLORS[[p]]))))
write.csv(palette_table,file.path(OUTPUT_DIR,"exact_module_colors.csv"),row.names=FALSE)
if (!REVIEW_ONLY) {
for (phage in names(all_tables)) {
 p <- make_map(all_tables[[phage]],extents)
 save_plot_formats(p,paste0(phage,"_MAIN_temporal_module_genome_map"),FIGURE_WIDTH,SINGLE_HEIGHT)
}
p_main <- make_map(combined,extents)
save_plot_formats(p_main,"ZC01_ZC03_MAIN_temporal_module_genome_maps",FIGURE_WIDTH,MAIN_HEIGHT)
if (MAKE_ANNOTATED_MAP) {
 label_key <- make_labels(combined)
 write.csv(label_key |> select(Phage,Callout,Join_gene,ID,Start,End,Strand,Function,Product,Temporal_module),
  file.path(OUTPUT_DIR,"annotated_map_callout_key.csv"),row.names=FALSE)
 save_plot_formats(make_map(combined,extents,TRUE,label_key),
  "ZC01_ZC03_SUPPLEMENT_numbered_function_maps",FIGURE_WIDTH,ANNOTATED_HEIGHT)
}
} else {
 message("Review files are ready; figure generation skipped (REVIEW_ONLY=TRUE).")
 message("Edit colors: ",FUNCTION_COLOR_FILE)
 message("Edit gene functions: ",FUNCTION_ANNOTATION_FILE)
 message("Then set REVIEW_ONLY <- CONFIG$review_only and rerun the full script.")
}
writeLines(c(
 "Genome maps use precomputed Primary_module assignments; classifications were not refitted.",
 "Colors match the temporal-module figures: Variable=80% white; Early-like=55%; Middle-like=25%; Late-like=base.",
 "Base colors: ZC01 #D55E00; ZC03 #2F6DAA. Unclassified CDSs are gray.",
 "Temporal labels are descriptive within-phage categories and do not imply equivalent mechanistic stages.",
 "Variable is not an ordered temporal stage.",
 "Arrows represent annotated CDS coordinates and strand; unknown-strand features are rectangles.",
 "True genomic distances, overlaps and gaps are retained; genomes are not rearranged or gap-compressed.",
 "The main figure uses a shared physical base-pair scale. Genome endpoints are marked with exact bp labels.",
 "Full genome lengths are read from GenBank LOCUS unless explicitly overridden.",
 "Lower CDS tracks use Phold /function assignments; temporal and functional legends are separate.",
 "Unknown function denotes an uninformative product annotation; Other denotes an annotated product outside the recognized categories.",
 "Eight display categories are used; functions outside the display categories are recorded as other.",
 "Palette is read from functional_category_colors.csv; Phold GenBank annotations are the default functional source.",
 "Editable files are created only when absent and are never overwritten by subsequent runs.",
 "Source, Evidence, Notes and Reviewed document manual annotation review.",
 "Categories resemble standard phage functional groupings but this script does not perform PHROG homology annotation.",
 "Manual CSV overrides apply only when USE_MANUAL_OVERRIDES=TRUE; existing CSV files cannot silently override Phold.",
 paste0("Review-only run: ",REVIEW_ONLY),
 paste0("Main map horizontal scaling: ",X_SCALE,". Independent axes fill both tracks but do not share a physical bp scale."),
 "The full extent follows GenBank LOCUS or an explicit override.",
 "Only CDSs are drawn. Unmatched assignments (including any tRNAs) are reported separately.",
 "Numbered functional callouts are a deterministic illustrative subset; full products are in exported tables.",
 paste0("Figure dimensions (inches): ",FIGURE_WIDTH," x ",MAIN_HEIGHT),
 paste0("Generated: ",Sys.time())
),file.path(OUTPUT_DIR,"GENOME_MAP_METHODS_AUDIT.txt"))
writeLines(capture.output(sessionInfo()),file.path(OUTPUT_DIR,"sessionInfo_genome_maps.txt"))
message("Completed: ",OUTPUT_DIR)

# ============================================================================
# Integrated MAIN figure: A/B trajectories, C maps, one shared legend block.
# Classification is unchanged; by default the main profiles show only genes
# matched to CDSs in the Phold map. Full classifications remain in original tables.
# ============================================================================
if (!REVIEW_ONLY) {
 figure_dir <- file.path(TEMPORAL_ROOT,"figures_integrated")
 dir.create(figure_dir,recursive=TRUE,showWarnings=FALSE)
 plots <- list(); population_audit <- list(); counts_audit <- list()
 for(phage in c("ZC01","ZC03")) {
  result <- temporal$results[[phage]]
  assignments <- result$assignments
  map_ids <- unique(all_tables[[phage]]$Join_gene)
  matched <- assignments$Gene %in% map_ids
  population_audit[[phage]] <- data.frame(Phage=phage,Gene=assignments$Gene,
   Module=assignments$Primary_module,Matched_to_Phold_CDS=matched,
   Included_in_main_profile=if(CONFIG$cds_only_profiles) matched else TRUE)
  if(any(!matched)) warning(phage,": ",sum(!matched),
   " classified genes have no Phold CDS match. See MAIN_gene_population_audit.csv; ",
   "these can be non-CDS features or incompatible identifiers.")
  if(CONFIG$cds_only_profiles) assignments <- assignments[matched,,drop=FALSE]
  if(!nrow(assignments)) stop("No CDS-matched profiles for ",phage)
  mat <- result$max_scaled[assignments$Gene,,drop=FALSE]
  long <- as.data.frame(as.table(mat),stringsAsFactors=FALSE)
  names(long) <- c("Gene","Time","Relative_expression")
  long$Module <- assignments$Primary_module[match(long$Gene,assignments$Gene)]
  long$Time_min <- as.numeric(sub("m$","",long$Time))
  order <- MODULE_ORDER[[phage]];order <- order[order!="Not classified"]
  counts <- table(factor(assignments$Primary_module,levels=order))
  labels <- setNames(paste0(order," (n = ",as.integer(counts),")"),order)
  counts_audit[[phage]] <- data.frame(Phage=phage,Module=order,Displayed_genes=as.integer(counts))
  long$Module <- factor(long$Module,levels=order)
  times <- sort(unique(long$Time_min))
  plots[[phage]] <- ggplot(long,aes(Time_min,Relative_expression)) +
   geom_line(aes(group=Gene,colour=Module),alpha=.60,linewidth=.25,show.legend=FALSE) +
   stat_summary(aes(group=Module),fun=mean,geom="line",linewidth=.85,
    colour=PHAGE_COLORS[[phage]],show.legend=FALSE) +
   facet_wrap(vars(Module),nrow=1,drop=FALSE,labeller=labeller(Module=labels)) +
   scale_colour_manual(values=MODULE_COLORS[[phage]],drop=FALSE) +
   scale_x_continuous(breaks=times,expand=expansion(mult=c(.035,.035))) +
   scale_y_continuous(limits=c(0,1.04),breaks=c(0,.5,1),expand=expansion(mult=0)) +
   labs(title=phage,x="Time post-infection (min)",y="Relative expression") +
   theme_classic(base_size=9,base_family="sans") +
   theme(strip.background=element_blank(),strip.text=element_text(size=8,face="bold"),
    plot.title=element_text(size=10,face="bold"),axis.text=element_text(size=8),
    axis.title=element_text(size=9),panel.spacing.x=grid::unit(3,"mm"),
    plot.margin=margin(3,6,2,2),legend.position="none")
 }
 write.csv(bind_rows(population_audit),file.path(figure_dir,"MAIN_gene_population_audit.csv"),row.names=FALSE)
 write.csv(bind_rows(counts_audit),file.path(figure_dir,"MAIN_displayed_module_counts.csv"),row.names=FALSE)
 X_SCALE <- "common"
 p_map <- make_map(combined,extents) + theme(
  legend.text=element_text(size=8),strip.text.y.left=element_text(size=9),
  plot.margin=margin(3,6,2,2))
 # Keep legends only on the map panel; do not collect incompatible fill scales.
 main <- patchwork::wrap_plots(plots$ZC01,plots$ZC03,p_map,ncol=1,
  heights=c(1,1,1.65)) + patchwork::plot_annotation(tag_levels="A") &
  theme(plot.tag=element_text(size=12,face="bold"),plot.tag.position="topleft")
 stem <- file.path(figure_dir,"Figure2_MAIN_temporal_programs_genome_maps")
 ggsave(paste0(stem,".pdf"),main,width=7,height=7.4,device=grDevices::cairo_pdf,bg="white")
 ggsave(paste0(stem,".svg"),main,width=7,height=7.4,device=svglite::svglite,bg="white")
 ggsave(paste0(stem,".png"),main,width=7,height=7.4,dpi=600,bg="white")
 ggsave(paste0(stem,".tiff"),main,width=7,height=7.4,dpi=600,compression="lzw",bg="white")
 writeLines(c(
  "Figure 2. Temporal expression modules and genomic organization of ZC01 and ZC03.",
  "(A, B) Maximum-scaled mean TPM trajectories for ZC01 (A) and ZC03 (B). Thin lines show individual genes; thick lines show arithmetic module means. Titles report displayed gene counts. Replicate TPM values were averaged before maximum scaling.",
  "Modules were determined independently by k-means (k=3); labels are descriptive within-phage categories and do not imply equivalent mechanistic phases. Variable is not an ordered temporal stage.",
  if(CONFIG$cds_only_profiles) "Main profiles show classified genes matched to Phold CDSs; full classification tables and the population audit document omitted features. Classification was not refitted to this display subset." else "Main profiles show all classified features; the population audit identifies which are represented in the CDS maps.",
  "(C) Genomic maps use a common physical base-pair scale. Arrows indicate CDS positions and orientation and are colored by temporal module. Lower tracks indicate putative functions from Phold GenBank qualifiers. Exact lengths are read from LOCUS. Gray temporal arrows indicate unclassified CDSs.",
  "The functional palette is editable; original Phold categories and PHROG identifiers are retained in audit tables.",
  "Thick profile lines use the phage base color for visibility; thin lines use temporal-module shades."),
  file.path(figure_dir,"Figure2_legend_and_display_notes.txt"))
 message("Integrated main figure: ",stem)
}

}

temporal <- run_temporal_workflow()
invisible(run_genome_and_main_figure(temporal))
