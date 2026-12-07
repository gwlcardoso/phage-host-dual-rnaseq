#!/usr/bin/env Rscript
# ==============================================================================
# Host (PA14) differential expression with DESeq2, per phage time course,
# and a shared PCA of both time courses.
# Author: Guilherme Wenceslau
# Year: 2026
#
# Usage:
#   Rscript 6.host_DESeq2.R INPUT_DIR [OUTPUT_DIR]
#
# INPUT_DIR must contain:
#   PA14_ZC01_counts.tsv, PA14_ZC03_counts.tsv   host counts (4.counts_processing.R)
#   PA14_ZC01_info.csv,   PA14_ZC03_info.csv     sample sheets: first column = sample
#                                                name, plus 'group' (T0, T5, ...) and
#                                                'replicate' columns
#   PA14_annotation_crosswalk.tsv                locus_tag, old_locus_tag, gene_name, product
# OUTPUT_DIR (default: INPUT_DIR/PA14_response_<date_time>) must not exist yet.
#
# Manuscript outputs:
#   QC_shared_all_times/PCA_shared_all_times.*      Fig. 3A
#   ZC01|ZC03/T*_vs_T0_all_genes.tsv                Tables S7/S8; input of 8.host_GSEA.R
#   ZC01|ZC03/DEG_summary.tsv                       input of 7.host_DEG_summary_plot.py (Fig. 3B/C)
#   ZC01|ZC03/Volcano_timecourse.*                  Fig. S2
#
# Per-phage design: ~ replicate + group; Wald tests of each time point vs T0;
# ashr-shrunken log2 fold changes. DEGs: padj <= 0.05 and |shrunken log2FC| >= 1.5.
# Shared PCA: both time courses normalized together, ~ experiment + state; VST.
# ==============================================================================

args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop('Usage: Rscript 6.host_DESeq2.R INPUT_DIR [OUTPUT_DIR]', call. = FALSE)
BASE_DIR <- args[1]
RUN_ID <- format(Sys.time(), '%Y%m%d_%H%M%S')
OUT_DIR <- if (length(args) >= 2) args[2] else file.path(BASE_DIR, paste0('PA14_response_', RUN_ID))
ALPHA <- 0.05
LFC_CUTOFF <- 1.5
MIN_COUNT <- 10L
MIN_SAMPLES <- 3L
SF_TYPE <- 'ratio' # Standard median-ratio; change to 'poscounts' deliberately.
PCA_NTOP <- 500L # Most variable genes after VST; use Inf for all variable genes.
LABELS_PER_DIRECTION <- 3L
SEED <- 20260929L
TIME_COLORS <- c(T0='#A6A6A6', T5='#3B5BA9', T15='#4E9FAD',
                 T30='#7A5195', T50='#BC5090', T80='#EF5675')
PHAGE_COLORS <- c(ZC01='#D55E00', ZC03='#2F6DAA')
DEG_COLORS <- c(Up='#C44E52', Down='#4C72B0', NS='#CCCCCC')
needed <- c('DESeq2','ashr','ggplot2','ggrepel','pheatmap','svglite')
missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly=TRUE)]
if (length(missing)) stop('Install required packages: ', paste(missing, collapse=', '))
suppressPackageStartupMessages({library(DESeq2); library(ggplot2)})
if (!all(c('axes','axis.labels') %in% names(formals(ggplot2::facet_wrap))))
  stop('Update ggplot2 to version >= 3.5.0 to repeat x axes in every volcano panel.')
set.seed(SEED)
if (!dir.exists(BASE_DIR)) stop('Input directory does not exist: ', BASE_DIR)
if (dir.exists(OUT_DIR)) stop('Output directory already exists: ',OUT_DIR)
dir.create(OUT_DIR, recursive=TRUE, showWarnings=FALSE)
writeLines('INCOMPLETE: pipeline started; check for COMPLETE at end.',
           file.path(OUT_DIR,'RUN_STATUS.txt'))
options(stringsAsFactors=FALSE)
# Retain diagnostics if run via Rscript; traceback is also printed interactively.
options(error=function() {
  traceback(30)
  try(utils::capture.output(traceback(30),
                            file=file.path(OUT_DIR,'ERROR_traceback.txt')),silent=TRUE)
  try(utils::capture.output(utils::sessionInfo(),
                            file=file.path(OUT_DIR,'ERROR_sessionInfo.txt')),silent=TRUE)
  if (!interactive()) quit(save='no',status=1,runLast=FALSE)
})
write_tsv <- function(x, path) write.table(x, path, sep='\t', quote=FALSE,
                                           row.names=FALSE, na='NA')
write_matrix <- function(x, path) write_tsv(data.frame(locus_tag=rownames(x), x,
                                                       check.names=FALSE), path)
base_theme <- theme_classic(base_size=9, base_family='sans') +
  theme(legend.title=element_text(size=8), legend.text=element_text(size=8),
        strip.background=element_blank(), strip.text=element_text(face='bold'),
        plot.title=element_text(size=10, face='bold'))
# PNG for raster figures; SVG for editable vector figures.
save_plot <- function(p, stem, width=7, height=5) {
  ggsave(paste0(stem,'.svg'),p,width=width,height=height,device=svglite::svglite)
  ggsave(paste0(stem,'.png'),p,width=width,height=height,dpi=300)
}
save_base_plot <- function(draw, stem, width=5, height=4) {
  grDevices::png(paste0(stem,'.png'),width=width,height=height,units='in',res=300)
  tryCatch(draw(),finally=grDevices::dev.off())
  svglite::svglite(paste0(stem,'.svg'),width=width,height=height)
  tryCatch(draw(),finally=grDevices::dev.off())
}

cross_path <- file.path(BASE_DIR, 'PA14_annotation_crosswalk.tsv')
if (!file.exists(cross_path)) stop('Missing crosswalk: ', cross_path)
ann <- read.delim(cross_path, check.names=FALSE, na.strings=c('', 'NA'))
required <- c('locus_tag','old_locus_tag','gene_name','product')
if (!all(required %in% names(ann))) stop('Crosswalk needs: ', paste(required,collapse=', '))
if (anyNA(ann$locus_tag) || anyDuplicated(ann$locus_tag)) stop('Crosswalk IDs must be unique/nonmissing.')
ann <- ann[,required]
annotate <- function(df) {
  idx <- match(df$locus_tag, ann$locus_tag)
  data.frame(df, ann[idx,c('old_locus_tag','gene_name','product')],
             row.names=NULL, check.names=FALSE)
}
label_for <- function(ids) {
  g <- ann$gene_name[match(ids, ann$locus_tag)]
  ifelse(is.na(g) | !nzchar(g), ids, paste0(g, ' [', ids, ']'))
}
read_inputs <- function(phage, times) {
  folder <- file.path(OUT_DIR,phage)
  dir.create(folder,showWarnings=FALSE)
  cp <- file.path(BASE_DIR,paste0('PA14_',phage,'_counts.tsv'))
  mp <- file.path(BASE_DIR,paste0('PA14_',phage,'_info.csv'))
  if (!all(file.exists(c(cp,mp)))) stop('Missing inputs for ',phage)
  x <- read.delim(cp, comment.char='#', check.names=FALSE)
  if (ncol(x)<2L) stop('Count matrix has no sample columns.')
  ids <- as.character(x[[1]])
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) stop('Invalid count gene IDs.')
  # Remove only standard featureCounts annotation columns if present.
  x <- x[,-1,drop=FALSE]
  x <- x[,!names(x) %in% c('Chr','Start','End','Strand','Length'),drop=FALSE]
  cn <- sub('\\.bam$', '', basename(names(x)))
  cn <- sub('\\.sorted$', '', cn)
  cn <- sub('_+$','',cn)
  if (anyDuplicated(cn)) stop('Duplicate sample IDs after name cleanup.')
  write_tsv(data.frame(original=names(x),cleaned=cn),
            file.path(folder,'sample_name_mapping.tsv'))
  names(x) <- cn
  if (!all(vapply(x,is.numeric,logical(1)))) stop('Non-numeric count columns: ',cp)
  cts <- as.matrix(x); rownames(cts) <- ids
  if (anyNA(cts) || any(!is.finite(cts)) || any(cts<0) ||
      any(cts!=floor(cts)) || any(cts>.Machine$integer.max)) stop('Counts must be finite nonnegative integers.')
  storage.mode(cts) <- 'integer'
  if (any(colSums(cts)==0)) stop('Empty count library.')
  if (any(!grepl('^PA14_',ids))) stop('Input contains non-PA14 IDs; split host/phage counts first.')
  m <- read.csv(mp, row.names=1, check.names=FALSE)
  rownames(m) <- sub('_+$','',rownames(m))
  if (anyDuplicated(rownames(m)) || !setequal(colnames(cts),rownames(m)))
    stop('Count sample names and metadata must match exactly after cleanup: ',phage)
  if (!'group' %in% names(m)) stop('Metadata requires group column.')
  cts <- cts[,rownames(m),drop=FALSE]
  if (anyNA(m$group) || any(!m$group %in% times)) stop('Unexpected group values for ',phage)
  m$group <- factor(m$group, levels=times)
  # Sample names ZC01_T15_rep2 (or the older ZC01_2_15m) also give time and replicate
  new_style <- paste0('^',phage,'_T([0-9]+)_rep([0-9]+)$')
  old_style <- paste0('^',phage,'_([0-9]+)_([0-9]+)m$')
  name_time <- name_rep <- rep(NA_character_, nrow(m))
  if (all(grepl(new_style,rownames(m)))) {
    name_time <- sub(new_style,'T\\1',rownames(m)); name_rep <- sub(new_style,'\\2',rownames(m))
  } else if (all(grepl(old_style,rownames(m)))) {
    name_time <- sub(old_style,'T\\2',rownames(m)); name_rep <- sub(old_style,'\\1',rownames(m))
  }
  if (!'replicate' %in% names(m)) {
    if (anyNA(name_rep)) stop('Supply a replicate metadata column.')
    m$replicate <- name_rep
  }
  if (anyNA(m$replicate) || any(!nzchar(as.character(m$replicate)))) stop('Missing replicate.')
  m$replicate <- factor(m$replicate)
  if (nlevels(m$replicate)!=3) stop('Expected three independent experiments.')
  if (!anyNA(name_time) && any(name_time!=as.character(m$group)))
    stop('Sample-name time conflicts with group.')
  tab <- table(m$replicate,m$group)
  if (any(tab!=1)) stop('Expected one sample for each replicate/time combination: ',phage)
  mm <- model.matrix(~replicate+group,m)
  if (qr(mm)$rank<ncol(mm)) stop('Design is not full rank.')
  m$phage <- phage
  m$time <- as.numeric(sub('^T','',as.character(m$group)))
  m$sample <- rownames(m)
  unmatched <- setdiff(ids,ann$locus_tag)
  write_tsv(data.frame(locus_tag=unmatched),file.path(folder,'unmatched_annotation.tsv'))
  if (length(unmatched)) warning(length(unmatched),' IDs lack crosswalk annotation for ',phage)
  list(counts=cts, meta=m)
}

fit_dds <- function(cts,meta,design) {
  keep <- rowSums(cts>=MIN_COUNT)>=MIN_SAMPLES
  if (sum(keep)<2L) stop('Too few genes after filtering.')
  d <- DESeqDataSetFromMatrix(cts[keep,,drop=FALSE],meta,design)
  if (SF_TYPE=='ratio' && !any(rowSums(counts(d)==0)==0))
    stop('No gene is positive in every sample; deliberately select SF_TYPE="poscounts".')
  d <- DESeq(d, sfType=SF_TYPE, quiet=TRUE)
  d
}
make_vst <- function(d) {
  # Full varianceStabilizingTransformation avoids fast vst's nsub restriction.
  varianceStabilizingTransformation(d,blind=FALSE)
}

pca_output <- function(v,meta,stem,shared=FALSE) {
  variances <- base::apply(v, 1L, stats::var)
  valid <- which(is.finite(variances) & variances>0)
  if (length(valid)<2L) stop('PCA needs at least two variable genes.')
  take <- valid[order(variances[valid],decreasing=TRUE)]
  take <- head(take,if (is.infinite(PCA_NTOP)) length(take) else PCA_NTOP)
  pc <- prcomp(t(v[take,,drop=FALSE]),center=TRUE,scale.=FALSE)
  pct <- 100*pc$sdev^2/sum(pc$sdev^2)
  df <- data.frame(sample=colnames(v),PC1=pc$x[,1],PC2=pc$x[,2],
                   meta[colnames(v),c('phage','group','replicate','time')],row.names=NULL)
  centers <- aggregate(cbind(PC1,PC2)~phage+time,df,mean)
  centers <- centers[order(centers$phage,centers$time),]
  centers$label <- paste0(centers$time,' min')
  p <- ggplot(df,aes(PC1,PC2)) +
    geom_path(data=centers,aes(group=phage,color=phage),linewidth=.45,
              linetype='dashed',inherit.aes=TRUE) +
    scale_color_manual(values=PHAGE_COLORS,name='Phage')
  # Circular symbols for all biological replicates; time is encoded by
  # light-to-dark shades of the phage color. T0 is a shared neutral gray.
  pca_colors <- c(T0 = '#A6A6A6')
  for (ph in unique(as.character(df$phage))) {
    # Fixed schedules keep each time's shade consistent across individual,
    # common-time, all-time and faceted PCA figures.
    times <- switch(ph, ZC01=c(5,15,30,50,80), ZC03=c(5,15,30,50),
      sort(unique(df$time[as.character(df$phage)==ph & df$time>0])))
    if (!length(times)) next
    base_color <- PHAGE_COLORS[[ph]]
    if (is.null(base_color)) stop('Missing PCA color for phage: ', ph)
    white_fraction <- if (length(times)==1L) 0 else seq(.70,0,length.out=length(times))
    shades <- vapply(white_fraction,function(w) {
      channels <- round(grDevices::col2rgb(base_color)[,1]*(1-w)+255*w)
      grDevices::rgb(channels[1],channels[2],channels[3],maxColorValue=255)
    },character(1))
    names(shades) <- paste0(ph,'_',times,'m')
    pca_colors <- c(pca_colors,shades)
  }
  df$PCA_color_key <- ifelse(df$time==0,'T0',paste0(df$phage,'_',df$time,'m'))
  df$PCA_color_key <- factor(df$PCA_color_key,levels=names(pca_colors))
  p$data <- df
  p <- p + geom_point(aes(fill=PCA_color_key),shape=21,color='black',size=2.7,stroke=.4) +
    scale_fill_manual(values=pca_colors,drop=TRUE,name='Phage / time',
      labels=function(x) sub('_',' / ',x,fixed=TRUE)) +
    guides(fill=guide_legend(ncol=2,override.aes=list(shape=21,colour='black',size=3)),
           color=guide_legend(override.aes=list(linewidth=.6))) +
    ggrepel::geom_text_repel(data=centers,aes(label=label),size=2.5,seed=SEED,
                             min.segment.length=0,max.overlaps=Inf) +
    labs(x=sprintf('PC1 (%.1f%%)',pct[1]),y=sprintf('PC2 (%.1f%%)',pct[2])) +
    coord_equal() + base_theme
  # Companion faceted views use the SAME coordinates/axes, not refitted PCAs.
  save_plot(p,stem,7,5)
  if (shared) save_plot(p+facet_wrap(~phage),paste0(stem,'_faceted'),7,4)
  write_tsv(df,paste0(stem,'_coordinates.tsv'))
  write_tsv(data.frame(locus_tag=rownames(v)[take]),paste0(stem,'_genes.tsv'))
  write_tsv(data.frame(locus_tag=rownames(pc$rotation),pc$rotation,check.names=FALSE),
            paste0(stem,'_loadings.tsv'))
  write_tsv(data.frame(PC=seq_along(pct),variance_percent=pct),paste0(stem,'_variance.tsv'))
}

analyze <- function(input,phage) {
  folder <- file.path(OUT_DIR,phage)
  dir.create(folder,showWarnings=FALSE)
  message('Analyzing ',phage)
  message('  [1/4] DESeq2 model: ', phage)
  d <- fit_dds(input$counts,input$meta,~replicate+group)
  filter_table <- data.frame(locus_tag=rownames(input$counts),
                             retained=rownames(input$counts) %in% rownames(d))
  write_tsv(filter_table,file.path(folder,'prefilter_status.tsv'))
  write_tsv(data.frame(input$meta,size_factor=sizeFactors(d),
                       raw_library_size=colSums(input$counts)),file.path(folder,'sample_QC.tsv'))
  write_matrix(counts(d,normalized=TRUE),file.path(folder,'normalized_counts.tsv'))
  save_base_plot(function() plotDispEsts(d),file.path(folder,'QC_dispersion'))
  write_matrix(model.matrix(~replicate+group,input$meta),
               file.path(folder,'design_matrix.tsv'))
  message('  [2/4] Variance-stabilizing transformation: ', phage)
  v <- assay(make_vst(d))
  write_matrix(v,file.path(folder,'VST_values.tsv'))
  message('  [3/4] PCA and sample QC: ', phage)
  pca_output(v,input$meta,file.path(folder,'PCA'))
  distmat <- as.matrix(dist(t(v)))
  dh <- pheatmap::pheatmap(distmat,annotation_col=input$meta[,c('group','replicate'),drop=FALSE],
                           annotation_colors=list(group=TIME_COLORS),fontsize=7,border_color=NA,silent=TRUE)
  save_plot(dh$gtable,file.path(folder,'QC_sample_distances'),7,6)
  write_tsv(data.frame(sample=rownames(distmat),distmat,check.names=FALSE),
            file.path(folder,'QC_sample_distances.tsv'))
  message('  [4/4] Wald contrasts and volcano plots: ', phage)
  contrasts <- list(); summary_rows <- list()
  for (tp in levels(input$meta$group)[-1]) {
    raw <- results(d,contrast=c('group',tp,'T0'),alpha=ALPHA)
    shr <- lfcShrink(d,res=raw,type='ashr')
    df <- data.frame(locus_tag=rownames(raw),baseMean=raw$baseMean,
                     log2FC_MLE=raw$log2FoldChange,SE_MLE=raw$lfcSE,Wald_stat=raw$stat,
                     pvalue=raw$pvalue,padj=raw$padj,log2FC_ashr=shr$log2FoldChange,
                     posterior_SD_ashr=shr$lfcSE)
    df$status <- ifelse(is.na(df$padj),'Not_testable_or_filtered',
                        ifelse(df$padj<=ALPHA & df$log2FC_ashr>=LFC_CUTOFF,'Up',
                               ifelse(df$padj<=ALPHA & df$log2FC_ashr<=-LFC_CUTOFF,'Down','NS')))
    df <- annotate(df)
    df$phage <- phage; df$timepoint <- tp
    # Preserve padj exactly in tables; only plotting uses a finite floor.
    write_tsv(df,file.path(folder,paste0(tp,'_vs_T0_all_genes.tsv')))
    deg <- df[df$status %in% c('Up','Down'),,drop=FALSE]
    deg <- deg[order(deg$padj,-abs(deg$log2FC_ashr)),]
    write_tsv(deg,file.path(folder,paste0(tp,'_vs_T0_DEGs.tsv')))
    summary_rows[[tp]] <- data.frame(phage=phage,timepoint=tp,
                                     retained_genes=nrow(df),genes_with_pvalue=sum(!is.na(df$pvalue)),
                                     genes_with_padj=sum(!is.na(df$padj)),Up=sum(df$status=='Up'),
                                     Down=sum(df$status=='Down'),Total_DEGs=nrow(deg))
    contrasts[[tp]] <- df
  }
  volc <- do.call(rbind,contrasts)
  volc <- volc[!is.na(volc$padj)&is.finite(volc$log2FC_ashr),]
  volc$timepoint <- factor(volc$timepoint,levels=levels(input$meta$group)[-1])
  volc$neglog10 <- -log10(pmax(volc$padj,.Machine$double.xmin))
  labels <- lapply(split(volc,interaction(volc$timepoint,volc$status,drop=TRUE)),function(z) {
    if (!z$status[1] %in% c('Up','Down')) return(z[FALSE,])
    head(z[order(z$padj,-abs(z$log2FC_ashr)),],LABELS_PER_DIRECTION)
  })
  labels <- do.call(rbind,labels)
  labels$label <- ifelse(is.na(labels$gene_name),labels$locus_tag,labels$gene_name)
  totals <- do.call(rbind,summary_rows)
  totals$label <- paste0('Up: ',totals$Up,'   Down: ',totals$Down)
  totals$timepoint <- factor(totals$timepoint,levels=levels(input$meta$group)[-1])
  p <- ggplot(volc,aes(log2FC_ashr,neglog10)) +
    geom_point(aes(color=status),size=.65,alpha=.65) +
    scale_color_manual(values=DEG_COLORS,name=NULL) +
    geom_vline(xintercept=c(-LFC_CUTOFF,LFC_CUTOFF),linetype='dashed',linewidth=.25) +
    geom_hline(yintercept=-log10(ALPHA),linetype='dashed',linewidth=.25) +
    ggrepel::geom_text_repel(data=labels,aes(label=label),size=2,seed=SEED,max.overlaps=Inf) +
    geom_text(data=totals,aes(x=-Inf,y=Inf,label=label),inherit.aes=FALSE,
              hjust=-.05,vjust=1.3,size=2.4) +
    facet_wrap(~timepoint,ncol=2,axes='all_x',axis.labels='all_x') +
    labs(x=expression('Shrunken log'[2]*' fold change'),
         y=expression(-log[10]*' adjusted P value')) +
    base_theme + theme(legend.position='top',panel.spacing.y=grid::unit(.9,'lines'))
  save_plot(p,file.path(folder,'Volcano_timecourse'),7,if(phage=='ZC01') 8 else 6)
  write_tsv(totals[,setdiff(names(totals),'label'),drop=FALSE],
            file.path(folder,'DEG_summary.tsv'))
  saveRDS(d,file.path(folder,'dds_Wald.rds'))
  list(dds=d,meta=input$meta,contrasts=contrasts,
       summary=totals[,setdiff(names(totals),'label')])
}

inputs <- list(ZC01=read_inputs('ZC01',c('T0','T5','T15','T30','T50','T80')),
               ZC03=read_inputs('ZC03',c('T0','T5','T15','T30','T50')))
analyses <- lapply(names(inputs),function(p) analyze(inputs[[p]],p))
names(analyses) <- names(inputs)
# Shared all-time PCA: all samples are normalized and transformed together.
common <- Reduce(intersect,lapply(inputs,function(i) rownames(i$counts)))
if (!all(vapply(inputs,function(i) setequal(common,rownames(i$counts)),logical(1))))
  stop('Host gene universes differ. Reconcile annotations before joint analyses; do not fill missing genes with zeros.')
joint_cts <- do.call(cbind,lapply(inputs,function(i) i$counts[common,,drop=FALSE]))
joint_meta <- do.call(rbind,lapply(inputs,function(i) i$meta))
if (anyDuplicated(joint_meta$sample)) stop('Sample IDs must be globally unique.')
rownames(joint_meta) <- joint_meta$sample
joint_meta <- joint_meta[colnames(joint_cts),,drop=FALSE]
joint_meta$experiment <- factor(paste(joint_meta$phage,joint_meta$replicate,sep='_'))
joint_meta$group <- factor(as.character(joint_meta$group),levels=names(TIME_COLORS))

joint_fit <- function(meta, tag) {
  folder <- file.path(OUT_DIR,tag); dir.create(folder,showWarnings=FALSE)
  meta <- droplevels(meta)
  meta$state <- relevel(factor(ifelse(meta$time==0,'T0',
                                      paste(meta$phage,meta$group,sep='_'))),ref='T0')
  meta$time_factor <- factor(meta$time,levels=sort(unique(meta$time)))
  mm <- model.matrix(~experiment+state,meta)
  if (qr(mm)$rank!=ncol(mm) || nrow(mm)<=ncol(mm)) stop('Invalid joint model: ',tag)
  cts <- joint_cts[,rownames(meta),drop=FALSE]
  d <- fit_dds(cts,meta,~experiment+state)
  write_tsv(data.frame(sample=rownames(mm),mm,check.names=FALSE),
            file.path(folder,'design_matrix.tsv'))
  write_tsv(data.frame(meta,size_factor=sizeFactors(d),
                       raw_library_size=colSums(cts)),file.path(folder,'metadata_QC.tsv'))
  write_tsv(data.frame(locus_tag=rownames(cts),retained=rownames(cts) %in% rownames(d)),
            file.path(folder,'prefilter_status.tsv'))
  write_matrix(counts(d,normalized=TRUE),file.path(folder,'normalized_counts.tsv'))
  saveRDS(d,file.path(folder,'dds_Wald.rds'))
  list(dds=d,meta=meta,folder=folder)
}

# Only the shared ALL-TIMES model is fitted; no comparative or late analyses.
all_model <- joint_fit(joint_meta,'QC_shared_all_times')
v_all <- assay(make_vst(all_model$dds))
write_matrix(v_all,file.path(all_model$folder,'VST_values.tsv'))
pca_output(v_all,all_model$meta,
           file.path(all_model$folder,'PCA_shared_all_times'),TRUE)

# Reproducibility records (no functional/enrichment inputs).
input_paths <- file.path(BASE_DIR,c('PA14_ZC01_counts.tsv','PA14_ZC01_info.csv',
 'PA14_ZC03_counts.tsv','PA14_ZC03_info.csv','PA14_annotation_crosswalk.tsv'))
write_tsv(data.frame(file=input_paths,md5=unname(tools::md5sum(input_paths))),
          file.path(OUT_DIR,'input_checksums.tsv'))
script_arg <- grep('^--file=',commandArgs(),value=TRUE)
if(length(script_arg)) {
  source_path <- sub('^--file=','',script_arg[1])
  if(file.exists(source_path)) file.copy(source_path,file.path(OUT_DIR,basename(source_path)))
}
writeLines(c(paste('Input:',BASE_DIR),paste('Alpha:',ALPHA),
 paste('Within-phage DEG cutoff |ashr LFC|:',LFC_CUTOFF),
 paste('Prefilter:',MIN_COUNT,'counts in',MIN_SAMPLES,'samples'),
 paste('Size factor method:',SF_TYPE),paste('PCA variable genes:',PCA_NTOP),
 'Per-phage design: ~ replicate + group; Wald tests of each time point vs T0.',
 'Shared all-time PCA model: ~ experiment + state; VST blind=FALSE.',
 'Experiment intercepts are fixed effects. No batch correction was applied to PCA.',
 'Figures are exported only as PNG and SVG.',
 'Volcano panels repeat x-axis lines, ticks and tick labels; the title is shared.',
 'No later mock controls: ordinary growth and infection effects are not separated.'),
 file.path(OUT_DIR,'analysis_settings.txt'))
capture.output(sessionInfo(),file=file.path(OUT_DIR,'sessionInfo.txt'))
writeLines('COMPLETE',file.path(OUT_DIR,'RUN_STATUS.txt'))
message('Completed. Outputs: ',OUT_DIR)
