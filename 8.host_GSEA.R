#!/usr/bin/env Rscript
# ==============================================================================
# Host (PA14) gene set enrichment analysis (GSEA) of KEGG pathways and GO
# biological processes, per phage and time point.
# Author: Guilherme Wenceslau
# Year: 2026
#
# Usage:
#   Rscript 8.host_GSEA.R DESEQ2_DIR ANNOTATION_DIR OUTPUT_DIR
#
# DESEQ2_DIR      output folder of 6.host_DESeq2.R
#                 (uses ZC01/ and ZC03/T*_vs_T0_all_genes.tsv)
# ANNOTATION_DIR  PA14_annotation_crosswalk.tsv  locus_tag, old_locus_tag, gene_name, product
#                 PA14_KEGG.csv                  KEGG pathway annotation (Pseudomonas Genome DB)
#                 PA14_GO.csv                    GO annotation (Pseudomonas Genome DB), optional
# OUTPUT_DIR      KEGG_GSEA_all_results.tsv and GO_BP_GSEA_all_results.tsv
#                 (input of 9.GSEA_heatmaps.R, Fig. 4), leading-edge genes,
#                 gene ranks per contrast (ranks/) and annotation audits (audit/)
#
# Genes are ranked by the signed DESeq2 Wald statistic of each time point vs T0,
# without DEG filtering, restricted to genes annotated in each database.
# fgseaMultilevel: gene sets of 10-500 ranked genes, scoreType = "std", eps = 0,
# nPermSimple = 1,000,000, fixed seed. Significance: BH FDR < 0.05 per contrast.
# ==============================================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop('Usage: Rscript 8.host_GSEA.R DESEQ2_DIR ANNOTATION_DIR OUTPUT_DIR', call. = FALSE)
DESEQ2_DIR <- args[1]
ANNOTATION_DIR <- args[2]
OUT <- args[3]

# ---- Settings -------------------------------------------------------------------
TIMES <- list(ZC01 = c(5, 15, 30, 50, 80), ZC03 = c(5, 15, 30, 50))
CROSSWALK_FILE <- file.path(ANNOTATION_DIR, 'PA14_annotation_crosswalk.tsv')
KEGG_FILE <- file.path(ANNOTATION_DIR, 'PA14_KEGG.csv')
GO_FILE <- file.path(ANNOTATION_DIR, 'PA14_GO.csv')
GSEA_NPERM_SIMPLE <- 1000000L
SEED <- 20261007L

for (pkg in c('fgsea', 'readr')) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop('Install the R package: ', pkg, call. = FALSE)
}
for (d in c('ranks', 'audit')) dir.create(file.path(OUT, d), recursive = TRUE, showWarnings = FALSE)
set.seed(SEED)

# ---- Helpers ----------------------------------------------------------------------
write_tsv <- function(x, file) readr::write_tsv(x, file, na = 'NA')
read_any <- function(file) {
  if (!file.exists(file)) stop('Missing input: ', file, call. = FALSE)
  if (grepl('\\.csv$', file, ignore.case = TRUE)) {
    as.data.frame(readr::read_csv(file, show_col_types = FALSE))
  } else {
    as.data.frame(readr::read_tsv(file, show_col_types = FALSE))
  }
}
# First column name found among the accepted alternatives
pick <- function(x, choices) {
  hit <- intersect(choices, names(x))
  if (!length(hit)) stop('Missing column: ', paste(choices, collapse = ' / '),
                         '; available: ', paste(names(x), collapse = ', '), call. = FALSE)
  hit[1]
}
clean <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% c('', 'NA', '-')] <- NA_character_
  x
}

# ---- Identifiers: current and old PA14 locus tags map to the current tag ------------
ann <- read_any(CROSSWALK_FILE)
ann$locus_tag <- clean(ann[[pick(ann, c('locus_tag', 'Locus Tag', 'Locus.Tag'))]])
ann$old_locus_tag <- clean(ann[[pick(ann, c('old_locus_tag', 'Old Locus Tag', 'old.locus.tag'))]])
ann$gene_name <- clean(ann[[pick(ann, c('gene_name', 'gene', 'Gene Name', 'Gene.Name'))]])
if (anyNA(ann$locus_tag) || anyDuplicated(ann$locus_tag)) {
  stop('Crosswalk locus tags must be unique and nonmissing.', call. = FALSE)
}
alias <- unique(rbind(data.frame(alias = ann$locus_tag, locus_tag = ann$locus_tag),
                      data.frame(alias = ann$old_locus_tag, locus_tag = ann$locus_tag)))
alias <- alias[!is.na(alias$alias), ]
ambiguous <- unique(alias$alias[duplicated(alias$alias) | duplicated(alias$alias, fromLast = TRUE)])
alias <- alias[!alias$alias %in% ambiguous, ]
write_tsv(data.frame(alias = ambiguous), file.path(OUT, 'audit', 'ambiguous_aliases.tsv'))
resolve <- function(ids) alias$locus_tag[match(clean(ids), alias$alias)]

# ---- DESeq2 Wald statistics for every contrast ------------------------------------
blocks <- list()
for (ph in names(TIMES)) for (tm in TIMES[[ph]]) {
  f <- file.path(DESEQ2_DIR, ph, paste0('T', tm, '_vs_T0_all_genes.tsv'))
  x <- read_any(f)
  ids <- clean(x[[pick(x, c('locus_tag', 'gene', 'Geneid'))]])
  mapped <- resolve(ids)
  write_tsv(data.frame(input_id = ids[is.na(mapped)]),
            file.path(OUT, 'audit', paste0(ph, '_T', tm, '_unmapped.tsv')))
  z <- data.frame(locus_tag = mapped, phage = ph, time = tm,
                  stat = x[[pick(x, c('Wald_stat', 'stat'))]], pvalue = x[[pick(x, 'pvalue')]])
  z <- z[!is.na(z$locus_tag), ]
  if (anyDuplicated(z$locus_tag)) stop('Duplicate mapped loci in ', f, call. = FALSE)
  if (!is.numeric(z$stat) || !is.numeric(z$pvalue)) stop('Nonnumeric statistics in ', f, call. = FALSE)
  blocks[[paste(ph, tm, sep = '_')]] <- z
}

# ---- Gene set annotation: one term and one gene per row ---------------------------
load_annotation <- function(file, db) {
  x <- read_any(file)
  if (db == 'KEGG') {
    tc <- pick(x, c('Pathway Xref', 'Pathway.Xref', 'pathway', 'term'))
    nc <- pick(x, c('Pathway Name', 'Pathway.Name', 'name', 'Description'))
  } else {
    ns <- pick(x, c('Namespace', 'namespace'))
    x <- x[x[[ns]] == 'biological_process' & !is.na(x[[ns]]), ]
    tc <- pick(x, c('Accession', 'GO ID', 'term'))
    nc <- pick(x, c('GO Term', 'GO.Term', 'name'))
  }
  gc <- pick(x, c('Locus Tag', 'Locus.Tag', 'locus_tag', 'gene'))
  terms <- clean(x[[tc]])
  pattern <- if (db == 'KEGG') '(?:map|ko|[A-Za-z]{2,4})?[0-9]{5}' else 'GO:[0-9]{7}'
  hits <- regmatches(terms, gregexpr(pattern, terms, perl = TRUE))
  multi <- lengths(hits) > 1
  write_tsv(x[multi, , drop = FALSE], file.path(OUT, 'audit', paste0(db, '_multi_term_rows.tsv')))
  if (any(multi)) stop(db, ': rows with several term IDs; split them into one term per row (see audit).',
                       call. = FALSE)
  term <- vapply(hits, function(v) if (length(v)) v[1] else NA_character_, character(1))
  if (db == 'KEGG') term <- sub('^[^0-9]*', '', term)
  z <- unique(data.frame(term = term, locus_tag = resolve(x[[gc]]), name = clean(x[[nc]])))
  write_tsv(x[is.na(resolve(x[[gc]])), , drop = FALSE],
            file.path(OUT, 'audit', paste0(db, '_unmapped_annotation_rows.tsv')))
  z <- z[!is.na(z$term) & !is.na(z$locus_tag), ]
  # One name per term: the most frequent one (alphabetical on ties); conflicts are audited
  groups <- split(z$name, z$term)
  canonical <- vapply(groups, function(v) {
    v <- v[!is.na(v)]
    if (!length(v)) return(NA_character_)
    freq <- table(v)
    sort(names(freq)[freq == max(freq)])[1]
  }, character(1))
  conflicting <- names(groups)[vapply(groups, function(v) length(unique(v[!is.na(v)])) > 1, logical(1))]
  write_tsv(z[z$term %in% conflicting, ], file.path(OUT, 'audit', paste0(db, '_name_conflicts.tsv')))
  z$name <- canonical[z$term]
  z$name[is.na(z$name)] <- z$term[is.na(z$name)]
  unique(z)
}

# ---- GSEA per contrast -------------------------------------------------------------
run_gsea <- function(mapping, db) {
  pathways <- lapply(split(mapping$locus_tag, mapping$term), unique)
  out <- list()
  for (nm in names(blocks)) {
    z <- blocks[[nm]]
    z <- z[is.finite(z$stat) & !is.na(z$pvalue), ]
    z <- z[z$locus_tag %in% unique(mapping$locus_tag), ]   # genes annotated in this database
    ranks <- setNames(z$stat, z$locus_tag)
    ranks <- ranks[order(-ranks, names(ranks))]
    write_tsv(data.frame(locus_tag = names(ranks), Wald_stat = unname(ranks)),
              file.path(OUT, 'ranks', paste0(db, '_', nm, '_ranks.tsv')))
    if (length(ranks) < 10) stop('Too few mapped ranks for ', db, ' ', nm, call. = FALSE)
    set.seed(SEED)
    warns <- character()
    g <- withCallingHandlers(
      as.data.frame(fgsea::fgseaMultilevel(pathways = pathways, stats = ranks, minSize = 10,
                                           maxSize = 500, eps = 0, nPermSimple = GSEA_NPERM_SIMPLE,
                                           scoreType = 'std', nproc = 1)),
      warning = function(w) {warns <<- c(warns, conditionMessage(w)); invokeRestart('muffleWarning')})
    writeLines(warns, file.path(OUT, 'audit', paste0(db, '_', nm, '_fgsea_warnings.txt')))
    if (length(warns)) warning(db, ' ', nm, ': fgsea warnings recorded in audit/.')
    if (!nrow(g)) next
    g$name <- mapping$name[match(g$pathway, mapping$term)]
    g$phage <- z$phage[1]
    g$time <- z$time[1]
    g$leadingEdge <- vapply(g$leadingEdge, paste, character(1), collapse = ';')
    out[[nm]] <- g
  }
  if (!length(out)) stop('No gene sets tested for ', db, call. = FALSE)
  ans <- do.call(rbind, out)
  rownames(ans) <- NULL
  write_tsv(ans, file.path(OUT, paste0(db, '_GSEA_all_results.tsv')))

  # Leading-edge genes, one row per gene
  edge <- do.call(rbind, lapply(seq_len(nrow(ans)), function(i) {
    ids <- strsplit(ans$leadingEdge[i], ';', fixed = TRUE)[[1]]
    ids <- ids[nzchar(ids)]
    data.frame(pathway = rep(ans$pathway[i], length(ids)), phage = rep(ans$phage[i], length(ids)),
               time = rep(ans$time[i], length(ids)), locus_tag = ids,
               gene_name = ann$gene_name[match(ids, ann$locus_tag)],
               old_locus_tag = ann$old_locus_tag[match(ids, ann$locus_tag)])
  }))
  write_tsv(edge, file.path(OUT, paste0(db, '_leading_edge_genes.tsv')))
  n_sig <- sum(is.finite(ans$NES) & !is.na(ans$padj) & ans$padj < 0.05)
  message(db, ': ', nrow(ans), ' gene set tests, ', n_sig, ' with FDR < 0.05')
  ans
}

kegg <- load_annotation(KEGG_FILE, 'KEGG')
invisible(run_gsea(kegg, 'KEGG'))
if (file.exists(GO_FILE)) {
  invisible(run_gsea(load_annotation(GO_FILE, 'GO_BP'), 'GO_BP'))
} else {
  message('No PA14_GO.csv found; GO biological process GSEA skipped.')
}

# ---- Provenance --------------------------------------------------------------------
inputs <- c(unlist(lapply(names(TIMES), function(ph)
  file.path(DESEQ2_DIR, ph, paste0('T', TIMES[[ph]], '_vs_T0_all_genes.tsv')))),
  CROSSWALK_FILE, KEGG_FILE, GO_FILE)
inputs <- inputs[file.exists(inputs)]
write_tsv(data.frame(file = inputs, md5 = unname(tools::md5sum(inputs))),
          file.path(OUT, 'input_checksums.tsv'))
capture.output(sessionInfo(), file = file.path(OUT, 'sessionInfo.txt'))
message('Completed: ', OUT)
