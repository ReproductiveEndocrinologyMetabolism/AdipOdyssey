# Fresh_Mature_Adipocytes_AdipoOdyssey_DESeq2.R
# Mature adipocytes, PCOS vs Control: QC, Wald DEGs and GO.

# Packages
library("tximport")
library("readr")
library("tximportData")
library("pasilla")
library("DESeq2")
library("vsn")
library("ashr")
library("pheatmap")
library("RColorBrewer")
library("ggplot2")
library("cowplot")
# library("apeglm") NOT WORKING
library("EnhancedVolcano")
library("org.Hs.eg.db")
library("openxlsx")
library("ggvenn")
library("ggsci")
library("scales")
library("clusterProfiler")
library("DEGreport")
library("dplyr")
library("tibble")
library("ggbeeswarm")
show_col(pal_npg("nrc")(6))

# Source AdipoOdyssey tools
source("../../bin/AdipoOdyssey_tools.R")

######### Input paths ##########
count.matrix.path = "" # Novogene gene count table of the mature adipocyte samples (.tsv)
barcode.table.path = NULL
zUMI.genename.table.path = NULL
experimental.design.path = "" # Mature adipocyte experimental design (.xlsx)
clinical.table.path = NULL # Clinical variables per Patient (.xlsx), NULL skips the correlation

######### Variable section ##########

# Conditions
Control.name = "Control"
Case.name = "PCOS"
condition.order = c(Control.name, Case.name)

# Sample counts per group (before sample removal)
T1.Control = 5
T1.Case = 7

# Custom sample ordering (NULL = Condition x Timepoint x Patient)
timepoint.order.group = NULL

# Statistical thresholds
p.value.cutoff = 0.05
p.adj.cutoff = 0.05
p.value.LRT.cutoff = 0.05
p.adj.LRT.cutoff = 0.05
padj.value.GO = 0.05
q.value.GO = 0.2
gene_count.GO = 2
log2FC.cutoff = 0.5

# Clinical correlation (needs clinical.table.path); "FDR" = Q.value, "raw" = P.value
Run.Clinical_Correlation = FALSE
Correlation.p.cutoff.type = "FDR"
Correlation.p.cutoff = 0.05
Correlation.corr.cutoff = 0.7
Run.LeaveOneOut = TRUE # Perform leave one out check of outliers
Correlation.loo.cutoff = 0.1

# Gene ID conversion
Ensembl_to_GeneSymbol = TRUE # Set TRUE for Ensembl input; FALSE uses zUMI gene table
Ensembl.human = TRUE
Ensembl.mouse = FALSE
Ensembl.species = "Human" # "Human" or "Mouse"

# Filtering flags
Remove.ncRNA = TRUE # Keep protein-coding genes only
keep.introns = FALSE # Default is FALSE
Remove.rRNA.mtRNA = TRUE # Remove MT and ribosomal genes
Remove.low.counts = TRUE # Default is TRUE
low.count.limit = 5 # 1, 5 or 10. Default is 5
keep.highest.duplicate = TRUE
make.unique.duplicates = FALSE

# Transformation & shrinkage
do.lfc.shrink = TRUE
do.vst.trans = TRUE
do.log2.trans = FALSE

# Input format
countsTabMatrix.input = TRUE
countsSalmonTxi.input = FALSE
zUMI.input = FALSE

# Additional metadata
RIN.data = FALSE

# Model formulas
Walds.design = ~ mito.percentage.scaled + Group
LRT.design_reduced = NULL
LRT.design_full = NULL

# Endometrial epithelium contamination check (TEMPORARY)
Check.endometrium = TRUE

# Contrast factor
contrast.factor = "Group"

# Colours
group.color.vec = c("#eddbe4", "#870052") # Control, PCOS
# Unused alternatives: "#4F0433", "#FFDDD6", "#FF876F", "#B84145"

group.custom.shapes = c(16, 1) # Control filled, PCOS open

# One colour per patient (needs at least as many colours as patients)
sample.color.vec = c("#7FC97F", "#BEAED4", "#FDC086", "#FFFF99",
                     "#386CB0", "#F0027F", "#BF5B17", "#666666",
                     "#1B9E77", "#D95F02", "#7570B3", "#E7298A")

volcano.DEG.color = "#870052"

GO.col.scale = c("#870052", "#eddbe4") # Low to high adjusted p-value
GO.gradient.scale = c("#386CB0", "white", "#870052") # Down, zero, up

# Adipogenic module score panel
Adipo.score.genes = c("PPARG", "FABP4", "PLIN1", "ADIPOQ", "LPL")

# Genes of interest
remove.genes = NA
GOI.vec = c("RPL10", "RPL34", "RPS2", # Ribosomal
    "BMP4", # BMP signalling
    "AURKA", "PLK1", "BUB1", # Cell cycle / mitosis
    "CDK1", "CDK2", "BRCA2", "AURKB",
    "PPARG", "ADIPOQ", # Adipogenesis
    "VEGFA", "HIF1A", # Hypoxia / angiogenesis
    "INSR", "IRS1", "IRS2", # Insulin receptor signalling
    "LEP", "APOE", "INSIG1", "ANGPTL8", # Lipid metabolism / adipokines
    "LXN", "IL1R1", "EPSTI1", "UBE2L6", # Inflammation / interferon
    "ITGA6", "FABP4", "ACADM") # Other

### DANGER ZONE - samples to exclude ###
remove.samples = NULL # Sample_IDs to exclude
remove.patients = c(40, 44) # Patient IDs to exclude, all samples of the patient
# remove.patients = 40
# remove.patients = NULL
#########################################

# Contrast list
contrast.list = list(Case_T1_vs_Ctrl_T1 = c(contrast.factor, Case.name, Control.name)) # PCOS vs Control
contrast.list

# Canonical result names (same order as contrast.list)
comparison_names = c(paste0(Case.name, "_", Control.name))
stopifnot(length(comparison_names) == length(contrast.list))

# Run identifier
run.metrics = paste0(format(Sys.Date(), "%y%m%d"),
                     "_Removed_PCOS13_75",
                     "_AdjP_", p.adj.cutoff,
                     "_Pval_", p.value.cutoff,
                     "_Log2FC_", log2FC.cutoff,
                     "_Remove_ncRNA_", Remove.ncRNA,
                     "_Remove_lowCount_", Remove.low.counts, "_", low.count.limit,
                     "_LFCshrink_", do.lfc.shrink)
run.metrics
########## END OF VARIABLE SETTING ##########


# Output folders
base.dir = paste0("Output_", run.metrics, "/")
QC.dir = Make.dir(paste0(base.dir, "1_QC"))
DEG.dir = Make.dir(paste0(base.dir, "2_DEG"))
GO.dir = Make.dir(paste0(base.dir, "3_GO"))

print(paste("Output root:", base.dir))


## DATA LOADING

### Read count matrix ###
if (length(count.matrix.path) == 1) {
  print("Generating count matrix")
  cts.output = Generate.CTS(input.count.matrix = count.matrix.path,
                            input.barcode.table = barcode.table.path,
                            countsTabMatrix = countsTabMatrix.input,
                            countsSalmonTxi = countsSalmonTxi.input,
                            zUMI = zUMI.input,
                            zUMI.exon_intron = keep.introns,
                            convert.barcodes = FALSE) # Count table already has sample names
} else if (length(count.matrix.path) > 1) {
  print("Merging multiple count matrices")
  cts.output = Merge.CTS(input.count.matrix.list = count.matrix.path,
                         input.barcode.table.list = barcode.table.path,
                         countsTabMatrix = countsTabMatrix.input,
                         countsSalmonTxi = countsSalmonTxi.input,
                         zUMI = zUMI.input)
}
cts = cts.output$cts
head(cts)

### Mitochondrial QC ###
mtDNA.QC = Calculate.mtDNA(cts.x = cts, species.ref = Ensembl.species)
ggsave2(plot = mtDNA.QC$mtDNA.plot, filename = paste0(QC.dir, "mtDNA_percentage.pdf"),
        width = 9, height = 5, dpi = 700)
mtDNA.QC$mtDNA.plot

### Experimental design ###
coldata = read.xlsx(xlsxFile = experimental.design.path, rowNames = TRUE)
coldata$Sample_ID = rownames(coldata)

if (all(rownames(coldata) %in% colnames(cts))) {
  message("Coldata and cts match")
  cts = cts[, rownames(coldata), drop = FALSE]

  # Every patient to exclude must be in the experimental design
  if (!all(remove.patients %in% coldata$Patient)) {
    stop(paste0("remove.patients not found in the Patient column: ",
        paste(setdiff(remove.patients, coldata$Patient), collapse = ", ")))
  }
  # Add the samples of the patients to exclude (Patient column of the experimental design)
  remove.samples = c(remove.samples, coldata$Sample_ID[coldata$Patient %in% remove.patients])
  if (length(remove.samples) > 0 && all(!is.na(remove.samples))) {
    message("REMOVING SELECTED SAMPLES FROM COLDATA AND CTS")
    cts = cts[, !colnames(cts) %in% remove.samples, drop = FALSE]
    coldata = coldata[!coldata$Sample_ID %in% remove.samples, ]
  }
} else {
  stop("Coldata and cts are NOT matching")
}

# Add mtDNA stats to coldata, back in cts order after merge()
coldata = merge(coldata, mtDNA.QC$Stats[, c("sample", "mito.percentage")],
                by.x = "Sample_ID", by.y = "sample", all.x = TRUE)
rownames(coldata) = coldata$Sample_ID
coldata = coldata[colnames(cts), ]

# Center and scale mito.percentage (z-score), after sample removal
coldata$mito.percentage.scaled = scale(coldata$mito.percentage)[, 1]


## SAMPLE ORDERING & FACTORS

# Order samples by Condition x Timepoint x Patient unless a custom order is given
if (is.null(timepoint.order.group)) {
  timepoint.order.group = coldata %>%
    mutate(Condition = factor(Condition, levels = condition.order)) %>%
    arrange(Condition, Timepoint, Patient) %>%
    pull(Sample_ID) %>%
    as.character()
}
stopifnot(setequal(timepoint.order.group, coldata$Sample_ID))
print(timepoint.order.group)

# Reorder the count matrix and experimental design
coldata = coldata[timepoint.order.group, ]
cts = cts[, timepoint.order.group]

# Gap between Control and PCOS columns in heatmaps (Control first)
gap.condition = sum(coldata$Condition == Control.name)

# Set factors
coldata$Patient = factor(coldata$Patient)
coldata$Group = factor(coldata$Group)
coldata$Condition = factor(coldata$Condition, levels = condition.order)
coldata$Timepoint = factor(coldata$Timepoint,
                           levels = sort(unique(as.numeric(as.character(coldata$Timepoint)))))

# Group colour names
stopifnot(length(group.color.vec) >= nlevels(coldata$Group))
group.color.vec = setNames(group.color.vec[seq_len(nlevels(coldata$Group))], levels(coldata$Group))

# Patient colours, one per patient
if (length(sample.color.vec) < nlevels(coldata$Patient)) {
  stop(paste0("sample.color.vec has ", length(sample.color.vec), " colours but there are ",
              nlevels(coldata$Patient), " patients."))
}
patient.color.vec = sample.color.vec[seq_len(nlevels(coldata$Patient))]

message("Sample counts per group:")
print(table(coldata$Condition, coldata$Timepoint))


## DESEQ2 DDS OBJECT - WALD'S TEST

dds = Generate.DDS(cts.x = cts, coldata.x = coldata,
                   dds.design = Walds.design, countsSalmonTxi = countsSalmonTxi.input)
dds

### QC before filtering ###
LibSize.prefiltering = Plot.Total_counts(dds.x = dds)
ggsave2(plot = LibSize.prefiltering[[2]],
        filename = paste0(QC.dir, "Prefiltering_LibSize.pdf"), width = 9, height = 5, dpi = 700)

coldata = merge(coldata,
                LibSize.prefiltering[[1]][, c("Sample", "LibrarySize")],
                by.x = "Sample_ID", by.y = "Sample", all.x = TRUE)
colnames(coldata)[colnames(coldata) == "LibrarySize"] = "Library.Size.prefiltering"
rownames(coldata) = coldata$Sample_ID
coldata = coldata[colnames(dds), ]

Pre_filtering.Gene_counts = Plot.Mean_Gene_Count(dds.x = dds, dashed.line = low.count.limit)
ggsave2(plot = Pre_filtering.Gene_counts[["Log2.plot"]],
        filename = paste0(QC.dir, "Prefiltering_Gene_Count_Log2.pdf"), width = 6, height = 5, dpi = 700)

### Gene ID conversion ###
print(paste("Pre conversion:", nrow(dds), "Ensembl IDs"))
dds = DDS.Ensembl.converter(dds.x = dds,
                            convert.Ensembl.GeneSymbol = Ensembl_to_GeneSymbol,
                            zUMI.genename.table = zUMI.genename.table.path,
                            countsTabMatrix = countsTabMatrix.input,
                            countsSalmonTxi = countsSalmonTxi.input,
                            zUMI = zUMI.input,
                            Ensembl.Ref = Ensembl.species,
                            remove.non.protein.coding = Remove.ncRNA,
                            do.local = TRUE)
print(paste("Post conversion:", nrow(dds), "gene symbols"))

### Remove MT and rRNA ###
if (Remove.rRNA.mtRNA) {
  print("Removing rRNA and mtDNA")
  dds = Remove.mtDNA_rRNA(dds.x = dds)
}

### Handle duplicate gene symbols ###
if (keep.highest.duplicate && !make.unique.duplicates) {
  print("Keeping highest-expressed duplicate gene")
  dds = Keep.highest.duplicate.gene(dds.x = dds)
  print(paste("Post deduplication:", nrow(dds), "gene symbols"))
} else if (make.unique.duplicates && !keep.highest.duplicate) {
  print("Making duplicate genes unique")
  rownames(dds) = make.unique(rownames(dds))
}

## CONTAMINATION CHECK - ENDOMETRIAL EPITHELIUM (TEMPORARY)
# Before low-count filtering; contamination = core epithelial markers rising together
if (Check.endometrium) {

  Endo.epi.genes = c("PAX8", "SOX17", "WFDC2", "MUC16", "MSX1", "MSX2", # Mullerian / endometrial epithelial identity
      "EPCAM", "CDH1", "KRT8", "KRT18", "KRT19", "KRT7", "CLDN3", "CLDN4", "ELF3", "MUC1", # General epithelium
      "FOXA2", "SPDEF", "PAEP", "MMP26", "SCGB2A1", "SCGB1D2", # Glandular epithelium
      "FOXJ1", "PIFO", "TPPP3", "CDHR3", "DYDC2", # Ciliated epithelium
      "SOX9", "LGR5", "AXIN2") # SOX9+ LGR5+ progenitors
  Adipo.ref.genes = c("ADIPOQ", "PLIN1", "LEP", "FABP4", "LPL") # Positive reference

  dds.contam = estimateSizeFactors(dds)
  contam.genes = intersect(c(Endo.epi.genes, Adipo.ref.genes), rownames(dds.contam))
  print(paste("Endometrial markers not found:",
              paste(setdiff(Endo.epi.genes, rownames(dds.contam)), collapse = ", ")))

  contam.counts = counts(dds.contam, normalized = TRUE)[contam.genes, timepoint.order.group, drop = FALSE]

  # Normalised counts per sample, Control then PCOS
  Contamination.df = data.frame(GeneName = contam.genes,
                                Marker_type = ifelse(contam.genes %in% Adipo.ref.genes,
                                                     "Adipocyte", "Endometrial_epithelium"),
                                round(contam.counts, 1),
                                check.names = FALSE)

  # Per-sample summary: summed normalised counts of the core epithelial markers
  core.epi.genes = intersect(c("EPCAM", "PAX8", "KRT19", "CDH1", "WFDC2"), contam.genes)
  Contamination.summary.df = data.frame(Sample_ID = colnames(contam.counts),
      Condition = as.character(coldata[colnames(contam.counts), "Condition"]),
      Core_epithelial_sum = round(colSums(contam.counts[core.epi.genes, , drop = FALSE]), 1),
      Adipocyte_ref_sum = round(colSums(contam.counts[intersect(Adipo.ref.genes, contam.genes), , drop = FALSE]), 1))
  Contamination.summary.df$Epi_to_Adipo_ratio = round(Contamination.summary.df$Core_epithelial_sum /
                                                      Contamination.summary.df$Adipocyte_ref_sum, 5)
  print(Contamination.summary.df)

  wb.contam = openxlsx::createWorkbook()
  Add.Styled.Sheet(wb.contam, "Normalised_counts", Contamination.df)
  Add.Styled.Sheet(wb.contam, "Per_sample_summary", Contamination.summary.df)
  openxlsx::saveWorkbook(wb.contam,
                         file = paste0(QC.dir, "Endometrial_epithelium_contamination_check.xlsx"),
                         overwrite = TRUE)

  # Heatmap of log2 normalised counts, not row-scaled, so absolute levels stay comparable
  pheatmap(log2(contam.counts + 1),
           cluster_rows = FALSE, cluster_cols = FALSE,
           gaps_row = sum(contam.genes %in% Endo.epi.genes),
           gaps_col = gap.condition,
           color = colorRampPalette(c("white", "#870052"))(100),
           main = "Endometrial epithelium markers vs adipocyte reference (log2 norm. counts + 1)",
           filename = paste0(QC.dir, "Endometrial_epithelium_contamination_heatmap.pdf"),
           width = 7, height = 8)

  rm(dds.contam)
}

### Low-count filtering ###
if (Remove.low.counts) {
  print(paste("Pre low-count filter:", nrow(dds), "genes"))
  dds = dds.remove_low_count(dds.x = dds, counts.limit = low.count.limit)
  print(paste("Post low-count filter:", nrow(dds), "genes"))
}

### QC post filtering ###
LibSize.postfiltering = Plot.Total_counts(dds.x = dds)
ggsave2(plot = LibSize.postfiltering[[2]],
        filename = paste0(QC.dir, "Postfiltering_LibSize.pdf"), width = 9, height = 5, dpi = 700)

coldata = merge(coldata,
                LibSize.postfiltering[[1]][, c("Sample", "LibrarySize")],
                by.x = "Sample_ID", by.y = "Sample", all.x = TRUE)
colnames(coldata)[colnames(coldata) == "LibrarySize"] = "Library.Size.postfiltering"
rownames(coldata) = coldata$Sample_ID
coldata = coldata[colnames(dds), ]

LibSize_diff.df = LibSize.prefiltering[[1]] %>%
  full_join(LibSize.postfiltering[[1]], by = "Sample") %>%
  rename(Prefiltering = LibrarySize.x, Postfiltering = LibrarySize.y) %>%
  as.data.frame()
LibSize_diff.df$Difference = LibSize_diff.df$Postfiltering - LibSize_diff.df$Prefiltering
write.xlsx(LibSize_diff.df, file = paste0(QC.dir, "Postfiltering_LibSize.xlsx"))

Post_filtering.Gene_counts = Plot.Mean_Gene_Count(dds.x = dds, dashed.line = NULL)
ggsave2(plot = Post_filtering.Gene_counts[["Log2.plot"]],
        filename = paste0(QC.dir, "Postfiltering_Gene_Count_Log2.pdf"), width = 6, height = 5, dpi = 700)

### Data transformation ###
if (do.vst.trans && !do.log2.trans) {
  dds.trans = vst(dds, blind = FALSE)
  trans.method = "vst"
} else if (do.log2.trans && !do.vst.trans) {
  dds.trans = normTransform(dds)
  trans.method = "log2"
} else {
  stop("Set exactly one of do.vst.trans and do.log2.trans to TRUE")
}

pdf(paste0(QC.dir, "MeanSdPlot_VST_transformation.pdf"))
sd.plot.vst = meanSdPlot(assay(vst(dds, blind = FALSE)))
dev.off()
pdf(paste0(QC.dir, "MeanSdPlot_log2_transformation.pdf"))
sd.plot.log2 = meanSdPlot(assay(normTransform(dds)))
dev.off()

### Gene module / signature scores ###
Adipo.Score = Compute.Module_Score(dds.trans.x = dds.trans,
    gene.vec = Adipo.score.genes,
    score.name = "Adipogenic_Score",
    method = "zscore",
    coldata.x = coldata,
    group.col = "Group",
    group.color.vec = group.color.vec,
    group.level.order = condition.order,
    group.y = "Patient",
    sample.color.vec = patient.color.vec,
    out.dir = QC.dir)

## QC PLOTS - PCA, EUCLIDEAN DISTANCE, SPEARMAN, VARIANCE PARTITION

### PCA - all genes, top 1000 and top 500 ###
PCA.ntop.vec = c(nrow(dds.trans), 1000, 500)

for (ntop.x in PCA.ntop.vec) {
  PCA.data = plotPCA(dds.trans, intgroup = "Group", returnData = TRUE, ntop = ntop.x)
  percentVar = round(100 * attr(PCA.data, "percentVar"))

  PCA.plots = Plot.PCA(PCA.x = PCA.data,
                       percent.x = percentVar,
                       PCn = ntop.x,
                       trans.x = trans.method,
                       custom.group.col.vec = group.color.vec,
                       custom.sample.col.vec = sample.color.vec,
                       custom.shapes = group.custom.shapes,
                       draw.ellipse = FALSE,
                       ellipse.groups = NULL,
                       ellipse.type = "norm")
  for (plot.name in names(PCA.plots)) {
    ggsave2(plot = PCA.plots[[plot.name]],
            filename = paste0(QC.dir, plot.name), width = 7, height = 6, dpi = 700)
  }
}

### Euclidean distance ###
Euclidean.Distance.Group = plot.Euclidean.distances(dds.x = dds.trans, var.x = "Group")
Euclidean.Distance.Sample = plot.Euclidean.distances(dds.x = dds.trans, var.x = "Sample_ID")
ggsave2(plot = Euclidean.Distance.Group,
        filename = paste0(QC.dir, "Euclidean_distance_Groups_", trans.method, ".pdf"),
        width = 8, height = 7, dpi = 700)
ggsave2(plot = Euclidean.Distance.Sample,
        filename = paste0(QC.dir, "Euclidean_distance_Samples_", trans.method, ".pdf"),
        width = 8, height = 7, dpi = 700)

### Spearman sample-sample correlation ###
# Only a Condition annotation here: there is no Treatment column in this design
corr.all = Plot.Spearman.Correlation(dds.trans.x = dds.trans,
    coldata.x = coldata,
    gene.set = "all",
    group.color.vec.x = group.color.vec,
    condition.color = setNames(group.color.vec[condition.order], condition.order),
    treatment.color = NULL,
    order.samples.x = timepoint.order.group,
    out.dir = QC.dir,
    file.suffix = trans.method)

message("Spearman r range (all genes): ",
        round(min(corr.all$corr.matrix[lower.tri(corr.all$corr.matrix)]), 4),
        " - ",
        round(max(corr.all$corr.matrix[lower.tri(corr.all$corr.matrix)]), 4))

corr.hvg = Plot.Spearman.Correlation(dds.trans.x = dds.trans,
    coldata.x = coldata,
    gene.set = "hvg",
    n.hvg = 1000,
    group.color.vec.x = group.color.vec,
    condition.color = setNames(group.color.vec[condition.order], condition.order),
    treatment.color = NULL,
    order.samples.x = timepoint.order.group,
    out.dir = QC.dir,
    file.suffix = trans.method)

message("Spearman r range (HVG): ",
        round(min(corr.hvg$corr.matrix[lower.tri(corr.hvg$corr.matrix)]), 4),
        " - ",
        round(max(corr.hvg$corr.matrix[lower.tri(corr.hvg$corr.matrix)]), 4))

### Variance partitioning ###
# Pre- and post-filtering library sizes are correlated, read their fractions together
variance.res = Do.Variance_Partition(dds.x = dds,
                                     coldata.x = coldata,
                                     formula.x = ~ Condition + mito.percentage +
                                     Library.Size.prefiltering + Library.Size.postfiltering)
variance.res[[3]]
ggsave2(plot = variance.res[[3]],
        filename = paste0(QC.dir, "Variance_Partition.pdf"), width = 8, height = 6, dpi = 700)


## WALD'S DIFFERENTIAL EXPRESSION

### Run DESeq2 ###
dds = DESeq(dds)
resultsNames(dds)

### Gene-of-interest counts - Lineplots ###
plots.GOI = plotCounts.gene(dds.x = dds,
    gene.vec = GOI.vec,
    group.x = "Group",
    group.y = "Patient",
    group.color.vec = group.color.vec[condition.order],
    sample.color.vec = patient.color.vec,
    show.boxplot = TRUE,
    group.level.order = condition.order)
lapply(names(plots.GOI), function(gene.x) {
  ggsave2(plot = plots.GOI[[gene.x]],
          filename = paste0(DEG.dir, gene.x),
          dpi = 700, width = 6, height = 5)
})

### Gene-of-interest counts - Boxplots ###
plots.GOI.box = boxplotCounts.gene(dds.x = dds,
    gene.vec = GOI.vec,
    group.x = "Group",
    group.y = "Patient",
    group.color.vec = group.color.vec[condition.order],
    sample.color.vec = patient.color.vec,
    group.level.order = condition.order)
lapply(names(plots.GOI.box), function(gene.x) {
  ggsave2(plot = plots.GOI.box[[gene.x]],
          filename = paste0(DEG.dir, gene.x),
          dpi = 700, width = 4, height = 5)
})

### Extract results with and without LFC shrinkage ###
res.list.raw_shrunk = DESeq2.results.extractor(dds.x = dds,
                                               contrast.list.x = contrast.list,
                                               shrink.x = "normal", # normal or ashr
                                               out.dir = QC.dir)
names(res.list.raw_shrunk$raw) = comparison_names
names(res.list.raw_shrunk$shrunk) = comparison_names

### Compare raw vs shrunk DEG counts ###
deg_comparison = compare_DEG_counts(res.list.raw_shrunk,
                                    padj.threshold = p.adj.cutoff,
                                    lfc.threshold = log2FC.cutoff)
print(deg_comparison)

### Select results for downstream analysis ###
if (do.lfc.shrink) {
  res.list = res.list.raw_shrunk$shrunk
  cat("\nUsing LFC SHRUNK results\n")
} else {
  res.list = res.list.raw_shrunk$raw
  cat("\nUsing RAW LFC results\n")
}

for (res.i in seq_along(res.list)) {
  print(names(res.list[res.i]))
  summary(res.list[[res.i]])
}

### Output DEG tables, volcano plots, and heatmaps ###
res.FDR.list = list()
res.Pval.list = list()

for (i in seq_along(res.list)) {

  Output.DE = Output.DEG.tables(x = res.list[[i]],
      x.name = names(res.list[i]),
      p.value.cutoff.x = p.value.cutoff,
      p.adj.cutoff.x = p.adj.cutoff,
      log2FC.cutoff.x = log2FC.cutoff)

  res.FDR.list[[names(res.list[i])]] = Output.DE$AdjP_Significant
  res.Pval.list[[names(res.list[i])]] = Output.DE$Pval_Significant

  print(paste0("Pval < ", p.value.cutoff, ": ", nrow(Output.DE$Pval_Significant), " DEGs"))
  print(paste0("FDR  < ", p.adj.cutoff, ": ", nrow(Output.DE$AdjP_Significant), " DEGs"))

  # Pval significant: volcano + heatmap
  top.DEG.pval = head(Output.DE$Pval_Significant$GeneName[order(abs(Output.DE$Pval_Significant$log2FoldChange), decreasing = TRUE)], 10)

  Do.VolcanoPlot(x.df = res.list[[i]], x.name = names(res.list[i]),
                 p_value.type = "pvalue", label.genes = top.DEG.pval,
                 p.cutoff.x = p.value.cutoff,
                 legend.color = c("#B1B4C7", "#787B89", "#363841", volcano.DEG.color))

  if (nrow(Output.DE$Pval_Significant) != 0) {
    Do.Heatmap.fun(trans.df = dds.trans,
                   x.name = paste0(names(res.list[i]), "_Pval"),
                   DEG.df = Output.DE$Pval_Significant,
                   reorder.col = TRUE,
                   set_gaps_cols = gap.condition,
                   hierarchical.clustering = TRUE,
                   order.samples = timepoint.order.group)
  }

  # FDR significant: volcano + heatmap
  top.DEG.fdr = head(Output.DE$AdjP_Significant$GeneName[order(abs(Output.DE$AdjP_Significant$log2FoldChange), decreasing = TRUE)], 10)

  Do.VolcanoPlot(x.df = res.list[[i]], x.name = names(res.list[i]),
                 p_value.type = "padj", label.genes = top.DEG.fdr,
                 p.cutoff.x = p.adj.cutoff,
                 legend.color = c("#B1B4C7", "#787B89", "#363841", volcano.DEG.color))

  if (nrow(Output.DE$AdjP_Significant) != 0) {
    Do.Heatmap.fun(trans.df = dds.trans,
                   x.name = paste0(names(res.list[i]), "_FDR"),
                   DEG.df = Output.DE$AdjP_Significant,
                   reorder.col = TRUE,
                   set_gaps_cols = gap.condition,
                   hierarchical.clustering = TRUE,
                   order.samples = timepoint.order.group)
  }

  ### Gene-of-interest DEGs ###
  #DEG.vec = Output.DE$Pval_Significant$GeneName
  #plots.DEG = plotCounts.gene(dds.x             = dds,
  #                            gene.vec          = DEG.vec,
  #                            group.x           = "Group",
  #                            group.y           = "Patient",
  #                            group.color.vec   = group.color.vec[condition.order],
  #                            sample.color.vec  = patient.color.vec,
  #                            show.boxplot      = TRUE,
  #                            group.level.order = condition.order)
  #lapply(names(plots.DEG), function(gene.x) {
  #  ggsave2(plot     = plots.DEG[[gene.x]],
  #          filename = paste0(DEG.dir, "DEG_pval_", gene.x),
  #          dpi = 700, width = 6, height = 5)
  #})
}


## ENRICHMENT UNIVERSE

universe.symbols = rownames(dds)
universe.entrez = AnnotationDbi::mapIds(org.Hs.eg.db,
    keys = rownames(dds),
    column = "ENTREZID",
    keytype = "SYMBOL",
    multiVals = "first")
universe.entrez = as.character(universe.entrez[!is.na(universe.entrez)])

print(paste(length(universe.symbols), "genes in symbol universe"))
print(paste(length(universe.entrez), "genes in Entrez universe"))


## GO ENRICHMENT - WALD'S TEST DEGS

GO.enrichment.Pval.list = lapply(seq_along(res.Pval.list), function(i) {
  Do.GO_enrichment(DEG.df = res.Pval.list[[i]],
                   x.name = paste0("Pval_", names(res.Pval.list)[i]),
                   universe.x = universe.symbols,
                   count.cutoff = gene_count.GO,
                   custom.col.scale = GO.col.scale,
                   custom.gradient.scale = GO.gradient.scale)
})
names(GO.enrichment.Pval.list) = names(res.Pval.list)

GO.enrichment.FDR.list = lapply(seq_along(res.FDR.list), function(i) {
  Do.GO_enrichment(DEG.df = res.FDR.list[[i]],
                   x.name = paste0("FDR_", names(res.FDR.list)[i]),
                   universe.x = universe.symbols,
                   count.cutoff = gene_count.GO,
                   custom.col.scale = GO.col.scale,
                   custom.gradient.scale = GO.gradient.scale)
})
names(GO.enrichment.FDR.list) = names(res.FDR.list)

###### THE END #####
