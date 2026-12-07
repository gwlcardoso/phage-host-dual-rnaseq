#!/usr/bin/env Rscript
# ==============================================================================
# Fig. 4: GSEA normalized enrichment scores of (A) KEGG pathways and
# (B) GO biological processes, grouped into ZC01-specific, ZC03-specific and
# shared terms.
# Author: Guilherme Wenceslau
# Year: 2026
#
# Usage:
#   Rscript 9.GSEA_heatmaps.R GSEA_DIR [OUTPUT_DIR]
#
# GSEA_DIR    output folder of 8.host_GSEA.R
#             (KEGG_GSEA_all_results.tsv, GO_BP_GSEA_all_results.tsv)
# OUTPUT_DIR  default: GSEA_DIR/Fig4
#   Fig4AB_GSEA.pdf/.png                       Fig. 4A/B
#   FigS_KEGG|GO_BP_GSEA_all_significant.*     all significant terms
#   KEGG_term_blocks.tsv, GO_BP_term_blocks.tsv  block of every significant term
#
# A term is significant in a contrast when its BH FDR (within that contrast) is
# < 0.05. Blocks: significant only in ZC01, only in ZC03, or in at least one
# contrast of each phage. Fig. 4A shows the KEGG terms listed in KEGG_TERMS;
# Fig. 4B shows all significant GO terms except the generic ones in GO_EXCLUDE.
# Requires: ggplot2, patchwork.
# ==============================================================================

suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop('Usage: Rscript 9.GSEA_heatmaps.R GSEA_DIR [OUTPUT_DIR]', call. = FALSE)
KEGG_FILE <- file.path(args[1], 'KEGG_GSEA_all_results.tsv')
GO_FILE   <- file.path(args[1], 'GO_BP_GSEA_all_results.tsv')
OUT       <- if (length(args) >= 2) args[2] else file.path(args[1], 'Fig4')
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# 1. SETTINGS -----------------------------------------------------------------
ALPHA <- 0.05
TIMES <- list(ZC01 = c(5, 15, 30, 50, 80), ZC03 = c(5, 15, 30, 50))
BLOCKS <- c('ZC01 only', 'ZC03 only', 'Shared')
COLORS <- c(low = '#2166AC', mid = '#F7F7F7', high = '#B2182B'); MISSING <- '#D9D9D9'
WRAP <- 34             # characters per line in term labels

# Terms shown in the main figure, by exact name. NULL = show every significant term.
# Use TOP_N instead to show the N terms with the lowest FDR in each block.
KEGG_TERMS <- c(
  'Fatty acid degradation', 'Degradation of aromatic compounds',
  'Synthesis and degradation of ketone bodies', 'Citrate cycle (TCA cycle)',
  'Fatty acid biosynthesis', 'Purine metabolism', 'Pyrimidine metabolism', 'RNA degradation',
  'Cationic antimicrobial peptide (CAMP) resistance', 'Two-component system',
  'Bacterial secretion system', 'Tyrosine metabolism',
  'Oxidative phosphorylation', 'Ribosome', 'Aminoacyl-tRNA biosynthesis',
  'Biosynthesis of amino acids', 'Cysteine and methionine metabolism',
  'Valine, leucine and isoleucine degradation', 'ABC transporters')
# Generic GO BP terms moved to the supplement; set to character() to keep all.
GO_EXCLUDE <- c('transmembrane transport', 'regulation of DNA-templated transcription',
  'positive regulation of DNA-templated transcription', 'DNA-templated transcription initiation',
  'signal transduction', 'phosphorylation')
TOP_N <- NULL          # e.g. 8 to override the explicit lists with the top 8 per block

# 2. FUNCTIONS ----------------------------------------------------------------
read_gsea <- function(file) {
  g <- read.delim(file, check.names = FALSE, stringsAsFactors = FALSE)
  need <- c('pathway', 'padj', 'NES', 'name', 'phage', 'time')
  if (!all(need %in% names(g))) stop(file, ' lacks columns: ', paste(setdiff(need, names(g)), collapse = ', '))
  g$sig <- is.finite(g$NES) & !is.na(g$padj) & g$padj < ALPHA
  g
}

classify <- function(g) {
  s <- g[g$sig, ]
  if (!nrow(s)) stop('No significant terms (FDR < ', ALPHA, ') in a GSEA table.', call. = FALSE)
  z <- do.call(rbind, lapply(split(s, s$name), function(x) data.frame(
    name = x$name[1], min_fdr = min(x$padj),
    zc01 = any(x$phage == 'ZC01'), zc03 = any(x$phage == 'ZC03'))))
  z$block <- ifelse(z$zc01 & z$zc03, 'Shared', ifelse(z$zc01, 'ZC01 only', 'ZC03 only'))
  z[order(match(z$block, BLOCKS), z$min_fdr), ]
}

select_terms <- function(cls, keep = NULL, exclude = character(), top_n = NULL) {
  if (!is.null(top_n)) return(do.call(rbind, lapply(split(cls, cls$block), head, top_n)))
  if (!is.null(keep)) {
    miss <- setdiff(keep, cls$name)
    if (length(miss)) warning('Not significant in any contrast, dropped: ', paste(miss, collapse = '; '))
    cls <- cls[cls$name %in% keep, ]
    return(cls[order(match(cls$block, BLOCKS), match(cls$name, keep)), ])
  }
  cls[!cls$name %in% exclude, ]
}

nes_heatmap <- function(g, terms, lim) {
  grid <- do.call(rbind, lapply(names(TIMES), function(ph)
    expand.grid(name = terms$name, phage = ph, time = TIMES[[ph]], stringsAsFactors = FALSE)))
  ix <- match(paste(grid$name, grid$phage, grid$time), paste(g$name, g$phage, g$time))
  grid$NES <- g$NES[ix]; grid$padj <- g$padj[ix]
  grid$star <- ifelse(!is.na(grid$padj) & grid$padj < ALPHA, '*', '')
  grid$block <- factor(terms$block[match(grid$name, terms$name)], levels = BLOCKS)
  labs_wrapped <- vapply(terms$name, function(t) paste(strwrap(t, WRAP), collapse = '\n'), '')
  grid$label <- factor(labs_wrapped[match(grid$name, terms$name)], levels = rev(unique(labs_wrapped)))
  grid$time <- factor(grid$time, levels = sort(unique(unlist(TIMES))))
  ggplot(grid, aes(time, label, fill = NES)) +
    geom_tile(colour = 'white', linewidth = 0.4) +
    geom_text(aes(label = star), size = 2.6, vjust = 0.75) +
    scale_fill_gradient2(low = COLORS['low'], mid = COLORS['mid'], high = COLORS['high'],
                         midpoint = 0, limits = c(-lim, lim), na.value = MISSING, name = 'NES') +
    facet_grid(block ~ phage, scales = 'free', space = 'free', switch = 'y') +
    scale_x_discrete(position = 'top') +
    labs(x = 'Time after infection (min)', y = NULL) +
    theme_minimal(base_size = 7) +
    theme(panel.grid = element_blank(), axis.ticks = element_blank(),
          axis.text.y = element_text(size = 6.2, lineheight = 0.85, colour = 'black'),
          axis.text.x = element_text(colour = 'black'),
          strip.text.x = element_text(face = 'bold', size = 7),
          strip.text.y.left = element_text(face = 'bold', size = 6.5, angle = 90),
          strip.placement = 'outside', panel.spacing = unit(3, 'pt'),
          legend.position = 'bottom', legend.key.height = unit(5, 'pt'),
          legend.key.width = unit(14, 'pt'), legend.title = element_text(size = 6.5, vjust = 0.9),
          plot.tag = element_text(face = 'bold', size = 10))
}

save_both <- function(p, stem, w, h) {
  ggsave(file.path(OUT, paste0(stem, '.pdf')), p, width = w, height = h, device = cairo_pdf)
  ggsave(file.path(OUT, paste0(stem, '.png')), p, width = w, height = h, dpi = 600, bg = 'white')
}

# 3. RUN ----------------------------------------------------------------------
kegg <- read_gsea(KEGG_FILE); go <- read_gsea(GO_FILE)
kegg_cls <- classify(kegg); go_cls <- classify(go)
write.table(kegg_cls, file.path(OUT, 'KEGG_term_blocks.tsv'), sep = '\t', quote = FALSE, row.names = FALSE)
write.table(go_cls, file.path(OUT, 'GO_BP_term_blocks.tsv'), sep = '\t', quote = FALSE, row.names = FALSE)

kegg_show <- select_terms(kegg_cls, keep = KEGG_TERMS, top_n = TOP_N)
go_show   <- select_terms(go_cls, exclude = GO_EXCLUDE, top_n = TOP_N)
# One colour scale for both panels
lim <- ceiling(max(abs(c(kegg$NES[kegg$name %in% kegg_show$name], go$NES[go$name %in% go_show$name])), na.rm = TRUE))

pA <- nes_heatmap(kegg, kegg_show, lim) + labs(tag = 'A', title = 'KEGG pathways')
pB <- nes_heatmap(go, go_show, lim) + labs(tag = 'B', title = 'GO biological processes')
fig <- (pA | pB) + plot_layout(guides = 'collect') &
  theme(legend.position = 'bottom', plot.title = element_text(size = 7.5, face = 'bold', hjust = 0.5))
save_both(fig, 'Fig4AB_GSEA', 7.2, 0.17 * max(nrow(kegg_show), nrow(go_show)) + 1.6)

# Supplement: every significant term of each database
for (db in c('KEGG', 'GO_BP')) {
  g <- if (db == 'KEGG') kegg else go; cls <- if (db == 'KEGG') kegg_cls else go_cls
  l <- ceiling(max(abs(g$NES[g$name %in% cls$name]), na.rm = TRUE))
  save_both(nes_heatmap(g, cls, l), paste0('FigS_', db, '_GSEA_all_significant'), 4.2, 0.17 * nrow(cls) + 1.4)
}
message('Main figure: ', nrow(kegg_show), ' KEGG and ', nrow(go_show), ' GO BP terms; colour limit +/-', lim)
