# 2D_Adipogenesis_AdipoOdyssey_DESeq2.R
# 2D adipogenesis (Day 0, 6, 12), PCOS vs Control: QC, Wald DEGs, GO and LRT clusters.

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
# library("apeglm")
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

# Source the AdipoOdyssey tools and publication summary helpers
source("../../bin/AdipoOdyssey_tools.R")
# source("../../bin/Publication_Summary_Tools.R")

######### Input paths ##########
count.matrix.path = "" # zUMIs count matrix of the 2D adipogenesis samples (.dgecounts.rds)
barcode.table.path = "" # zUMIs barcode table, barcode -> Sample_ID (.tsv)
# zUMI.genename.table.path = "" # zUMIs gene name table (.gene_names.txt)
experimental.design.path = "" # 2D adipogenesis experimental design (.xlsx)

######### Variable section ##########

# Timepoints
timepoint.order = c(0, 6, 12)
T1 = "D0"
T2 = "D6"
T3 = "D12"

# Conditions
Control.name = "Control"
Case.name = "PCOS"
condition.order = c(Control.name, Case.name)

# Sample counts per group
T1.Control = 6
T2.Control = 6
T3.Control = 6
T1.Case = 6
T2.Case = 6
T3.Case = 6

# Custom sample ordering (NULL = from the experimental design table)
timepoint.order.group = NULL

# Statistical thresholds
p.value.cutoff = 0.05
p.adj.cutoff = 0.05 # 0.05 or 0.1
p.value.LRT.cutoff = 0.05
p.adj.LRT.cutoff = 0.05
padj.value.GO = 0.05 # Default enrichGO cut-off
q.value.GO = 0.2 # Default enrichGO q-value cut-off
gene_count.GO = 2
log2FC.cutoff = 0.5 # 0, 0.5, or 1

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
low.count.limit = 5 # 1, 5 or 10, Default is 5
keep.highest.duplicate = TRUE
make.unique.duplicates = FALSE

# Transformation & shrinkage
do.lfc.shrink = TRUE
do.vst.trans = TRUE
do.log2.trans = FALSE

# Input format
countsTabMatrix.input = FALSE
countsSalmonTxi.input = FALSE
zUMI.input = TRUE

# Additional metadata
RIN.data = FALSE

# Model formulas
Walds.design = ~ mito.percentage.scaled + Group
LRT.design_reduced = ~ mito.percentage.scaled + Timepoint + Condition
LRT.design_full = ~ mito.percentage.scaled + Timepoint + Condition + Timepoint:Condition

# DEG overlap / time correction
Do.overlap = TRUE

# Contrast factor
contrast.factor = "Group"

# Colours
group.color.vec = c("#B280B2", "#9270A5", "#755A91", "#B280B2", "#9270A5", "#755A91")

group.custom.shapes = c(16, 15, 17, # Control: LI, HIFFA, HIHG — filled circle, square, triangle
                        1, 0, 2) # PCOS: LI, HIFFA, HIHG — open circle, square, triangle

sample.color.vec = c("#755A91", # 6
    "#9270A5", # 7
    "#B280B2", # 8
    "#CC85B1", # 9
    "#ED7374", # 10
    "#E26953", # 11
    "#EDA840", # 1
    "#F2C59F", # 2
    "#F2DEC4", # 3
    "#F7F0E2", # 4
    "#F7E0D2") # 5

paired.color.vec = c("#F7F0E2", "#F2C5A7", "#F2DEC4", # Control
                     "#B280B2", "#9270A5", "#755A91") # PCOS


# Genes of interest
remove.genes = NA
GOI.vec = c("SERPINH1", "PLOD1", "PCOLCE", "FKBP10", "BMP1", # Collagen maturation & processing
    "COL1A1", "COL1A2", "COL3A1", "COL14A1", "COL16A1", # Fibrillar collagens
    "COL6A1", "COL6A2", "COL6A3", "SPARC", # ECM structural
    "MMP2", "MMP14", "TIMP3", "CD36", # ECM remodelling
    "INSR", "IRS1", "IRS2", "PIK3R1", "PIK3CA", "AKT1", "AKT2", # Insulin receptor signalling
    "SLC2A4", "SLC2A1", "HK2", "PFKM", "PKM", "G6PC", # Glucose transport & metabolism
    "MTOR", "RPTOR", "RPS6KB1", "FOXO1", # mTOR / negative regulators
    "PLIN2", "DGAT1", "DGAT2", "ATGL", # Lipid-mediated IR
    "ADIPOQ", "LEP", "RETN", "TNF", "IL6", "IL1B", "ADIPOR1", "ADIPOR2", # Adipokines & inflammatory mediators
    "PLIN1", "FASN", "ACACA", # Lipid storage / ectopic fat
    "HSPA5", "XBP1", "DDIT3", # ER stress
    "STAR", "TSPO", "LDLR", "SCARB1", "NPC1", "NPC2", # Cholesterol transport / uptake
    "CYP11A1", # Cholesterol side-chain cleavage
    "CYP11B1", "CYP11B2", "HSD11B1", "HSD11B2", # Glucocorticoid pathway
    "CYP17A1", "HSD3B1", "HSD3B2", "AKR1C3", "HSD17B1", "HSD17B2", "HSD17B3", # Androgen pathway
    "CYP19A1", # Aromatase (oestrogen synthesis)
    "CYP1B1", "COMT", "SULT1E1", # Oestrogen metabolism
    "NR5A1", "NR5A2", "GATA4", "GATA6", # Transcriptional regulators
    "LHCGR", "FSHR", # LH/FSH receptor
    "LIPE", "PNPLA2", "ADRB1", "ADRB2", "ADRB3", "G0S2") # Lipolysis genes

### DANGER ZONE - samples to exclude ###
remove.samples = NULL # Sample_IDs to exclude
remove.patients = NULL # Patient IDs to exclude, all samples of the patient
# remove.patients = 19
#########################################

# Comparison groups
Ctrl_T1 = paste0(Control.name, "_", T1)
Ctrl_T2 = paste0(Control.name, "_", T2)
Ctrl_T3 = paste0(Control.name, "_", T3)
Case_T1 = paste0(Case.name, "_", T1)
Case_T2 = paste0(Case.name, "_", T2)
Case_T3 = paste0(Case.name, "_", T3)
group.levels = c(Ctrl_T1, Ctrl_T2, Ctrl_T3, Case_T1, Case_T2, Case_T3)
print(c(Ctrl_T1, Ctrl_T2, Ctrl_T3, Case_T1, Case_T2, Case_T3))

# Contrast list
contrast.list = list(Case_T1_vs_Ctrl_T1 = c(contrast.factor, Case_T1, Ctrl_T1),
    Case_T2_vs_Ctrl_T2 = c(contrast.factor, Case_T2, Ctrl_T2),
    Case_T3_vs_Ctrl_T3 = c(contrast.factor, Case_T3, Ctrl_T3),
    Case_T2_vs_T1 = c(contrast.factor, Case_T2, Case_T1),
    Case_T3_vs_T2 = c(contrast.factor, Case_T3, Case_T2),
    Case_T3_vs_T1 = c(contrast.factor, Case_T3, Case_T1),
    Ctrl_T2_vs_T1 = c(contrast.factor, Ctrl_T2, Ctrl_T1),
    Ctrl_T3_vs_T2 = c(contrast.factor, Ctrl_T3, Ctrl_T2),
    Ctrl_T3_vs_T1 = c(contrast.factor, Ctrl_T3, Ctrl_T1))
contrast.list

# Run identifier
run.metrics = paste0(format(Sys.Date(), "%y%m%d"),
                     "_212", # Default Removed_212
                     "_AdjP_", p.adj.cutoff,
                     "_Pval_", p.value.cutoff,
                     "_Log2FC_", log2FC.cutoff,
                     "_Remove_ncRNA_", Remove.ncRNA,
                     "_Remove_lowCount_", Remove.low.counts, "_", low.count.limit,
                     "_LFCshrink_", do.lfc.shrink,
                     "_EXON")
run.metrics
########## END OF VARIABLE SETTING ##########


## OUTPUT FOLDERS

base.dir = paste0("Output_", run.metrics, "/")
QC.dir = Make.dir(paste0(base.dir, "1_QC"))
DEG.dir = Make.dir(paste0(base.dir, "2_DEG"))
GO.dir = Make.dir(paste0(base.dir, "3_GO"))
LRT.dir = Make.dir(paste0(base.dir, "6_LRT"))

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
                            zUMI.exon_intron = keep.introns)

} else if (length(count.matrix.path) > 1) {
  print("Merging multiple count matrices")
  cts.output = Merge.CTS(input.count.matrix.list = count.matrix.path,
                         input.barcode.table.list = barcode.table.path,
                         countsTabMatrix = countsTabMatrix.input,
                         countsSalmonTxi = countsSalmonTxi.input,
                         zUMI = zUMI.input)
}
cts = cts.output$cts
LibSize.prefiltering = cts.output$LibSize.prefiltering
head(cts)

### Mitochondrial QC ###
mtDNA.QC = Calculate.mtDNA(cts.x = cts, species.ref = Ensembl.species)
ggsave2(plot = mtDNA.QC[[2]], filename = paste0(QC.dir, "mtDNA_percentage.pdf"),
        width = 9, height = 5, dpi = 700)
mtDNA.QC[[2]]

### Experimental design ###
coldata = read.xlsx(xlsxFile = experimental.design.path, rowNames = TRUE)
coldata$Sample_ID = rownames(coldata)

# Add mtDNA stats to coldata
coldata$mito.percentage = mtDNA.QC[[1]]$mito.percentage[match(coldata$Sample_ID, mtDNA.QC[[1]]$sample)]

# Center and scale mito.percentage (z-score)
coldata$mito.percentage.scaled = scale(coldata$mito.percentage)[, 1]

if (all(rownames(coldata) %in% colnames(cts))) {
  message("Coldata and cts match")
  cts = cts[, rownames(coldata), drop = FALSE]

  # Remove flagged samples
  # Every patient to exclude must be in the experimental design
  if (!all(remove.patients %in% coldata$Patient)) {
    stop(paste0("remove.patients not found in the Patient column: ",
        paste(setdiff(remove.patients, coldata$Patient), collapse = ", ")))
  }
  # Add the samples of the patients to exclude (Patient column of the experimental design)
  remove.samples = c(remove.samples, coldata$Sample_ID[coldata$Patient %in% remove.patients])
  if (length(remove.samples) > 0 && all(!is.na(remove.samples))) {
    message("REMOVING SELECTED SAMPLES FROM COLDATA AND CTS")
    cts = cts[, !colnames(cts) %in% remove.samples]
    coldata = coldata[!coldata$Sample_ID %in% remove.samples, ]
  }
} else {
  stop("Coldata and cts are NOT matching")
}

## SAMPLE ORDERING & FACTORS

if (is.null(timepoint.order.group)) {

  # Order by Condition × Timepoint × Patient
  timepoint.order.condition = coldata %>%
    mutate(Condition = factor(Condition, levels = condition.order),
        Timepoint = factor(Timepoint, levels = timepoint.order)) %>%
    arrange(Condition, Timepoint, Patient) %>%
    pull(Sample_ID) %>%
    as.character()
  print(timepoint.order.condition)

  n.PCOS = sum(coldata$Condition == Case.name)
  gap.condition = n.PCOS

  # Order by Timepoint × Patient (conditions interleaved)
  timepoint.order.group = coldata %>%
    mutate(Timepoint = factor(Timepoint, levels = timepoint.order)) %>%
    arrange(Timepoint, Patient) %>%
    pull(Sample_ID) %>%
    as.character()
  print(timepoint.order.group)

  n.per.timepoint = nrow(coldata) / length(timepoint.order)
  gap.group = cumsum(rep(n.per.timepoint, length(timepoint.order) - 1))
}

# Set factors
coldata$Patient = factor(coldata$Patient)
coldata$Group = factor(coldata$Group, levels = group.levels)
coldata$Condition = factor(coldata$Condition, levels = condition.order)
coldata$Timepoint = factor(coldata$Timepoint,
                           levels = sort(unique(as.numeric(as.character(coldata$Timepoint)))))

# Colour vector names
names(group.color.vec) = levels(factor(coldata$Group))

## DESEQ2 DDS OBJECT - WALD'S TEST

dds = Generate.DDS(cts.x = cts, coldata.x = coldata,
                   dds.design = Walds.design, countsSalmonTxi = countsSalmonTxi.input)
dds

### QC before filtering ###
LibSize.prefiltering = Plot.Total_counts(dds.x = dds)
ggsave2(plot = LibSize.prefiltering[[2]],
        filename = paste0(QC.dir, "Prefiltering_LibSize.pdf"), width = 9, height = 5, dpi = 700)

# Add pre-filtering library size to coldata
coldata$Library.Size.prefiltering = LibSize.prefiltering[[1]]$LibrarySize[match(coldata$Sample_ID, LibSize.prefiltering[[1]]$Sample)]

Pre_filtering.Gene_counts = Plot.Mean_Gene_Count(dds.x = dds, dashed.line = low.count.limit)
ggsave2(plot = Pre_filtering.Gene_counts[["Log2.plot"]],
        filename = paste0(QC.dir, "Prefiltering_Gene_Count_Log2.pdf"), width = 6, height = 5, dpi = 700)

### Gene ID conversion ###
print(paste("Pre conversion:", nrow(dds), "Ensembl"))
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
if (Remove.rRNA.mtRNA == TRUE) {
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

### Low-count filtering ###
if (Remove.low.counts == TRUE) {
  print(paste("Pre low-count filter:", nrow(dds), "genes"))
  dds = dds.remove_low_count(dds.x = dds, counts.limit = low.count.limit)
  print(paste("Post low-count filter:", nrow(dds), "genes"))
}

### QC post filtering ###
LibSize.postfiltering = Plot.Total_counts(dds.x = dds)
ggsave2(plot = LibSize.postfiltering[[2]],
        filename = paste0(QC.dir, "Postfiltering_LibSize.pdf"), width = 9, height = 5, dpi = 700)

# Add pre-filtering library size to coldata
coldata$Library.Size.postfiltering = LibSize.postfiltering[[1]]$LibrarySize[match(coldata$Sample_ID, LibSize.postfiltering[[1]]$Sample)]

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
}

## QC PLOTS - PCA, EUCLIDEAN DISTANCE, VARIANCE PARTITION

### PCA - all genes ###
PCA.data = plotPCA(dds.trans, intgroup = "Group", returnData = TRUE,
                   ntop = dim(dds.trans)[1])
percentVar = round(100 * attr(PCA.data, "percentVar"))

PCA.All = Plot.PCA(PCA.x = PCA.data,
                   percent.x = percentVar,
                   PCn = dim(dds.trans)[1],
                   trans.x = trans.method,
                   custom.group.col.vec = group.color.vec,
                   custom.sample.col.vec = sample.color.vec,
                   custom.shapes = group.custom.shapes)

for (plot.name in names(PCA.All)) {
  ggsave2(plot = PCA.All[[plot.name]],
          filename = paste0(QC.dir, plot.name),
          width = 7, height = 6, dpi = 700)
}

### PCA - top 1000 ###
PCA.data = plotPCA(dds.trans, intgroup = "Group", returnData = TRUE,
                   ntop = 1000)
percentVar = round(100 * attr(PCA.data, "percentVar"))

PCA.1000 = Plot.PCA(PCA.x = PCA.data,
                    percent.x = percentVar,
                    PCn = 1000,
                    trans.x = trans.method,
                    custom.group.col.vec = group.color.vec,
                    custom.sample.col.vec = sample.color.vec,
                    custom.shapes = group.custom.shapes)

for (plot.name in names(PCA.1000)) {
  ggsave2(plot = PCA.1000[[plot.name]],
          filename = paste0(QC.dir, plot.name),
          width = 7, height = 6, dpi = 700)
}

### PCA - top 500 ###
PCA.data = plotPCA(dds.trans, intgroup = "Group", returnData = TRUE,
                   ntop = 500)
percentVar = round(100 * attr(PCA.data, "percentVar"))

PCA.500 = Plot.PCA(PCA.x = PCA.data,
                   percent.x = percentVar,
                   PCn = 500,
                   trans.x = trans.method,
                   custom.group.col.vec = group.color.vec,
                   custom.sample.col.vec = sample.color.vec,
                   custom.shapes = group.custom.shapes)

for (plot.name in names(PCA.500)) {
  ggsave2(plot = PCA.500[[plot.name]],
          filename = paste0(QC.dir, plot.name),
          width = 7, height = 6, dpi = 700)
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
message("═══ Spearman correlation — all genes ═══")
corr.all = Plot.Spearman.Correlation(dds.trans.x = dds.trans,
    coldata.x = coldata,
    gene.set = "all",
    group.color.vec.x = group.color.vec,
    condition.color = c(Control = "#E8956D", PCOS = "#4e7b97"),
    treatment.color = group.color.vec,
    order.samples.x = timepoint.order.group,
    out.dir = QC.dir,
    file.suffix = trans.method)

message("Spearman r range (all genes): ",
        round(min(corr.all$corr.matrix[lower.tri(corr.all$corr.matrix)]), 4),
        " – ",
        round(max(corr.all$corr.matrix[lower.tri(corr.all$corr.matrix)]), 4))

message("═══ Spearman correlation — top 1000 HVGs ═══")
corr.hvg = Plot.Spearman.Correlation(dds.trans.x = dds.trans,
    coldata.x = coldata,
    gene.set = "hvg",
    n.hvg = 1000,
    group.color.vec.x = group.color.vec,
    condition.color = c(Control = "#E8956D", PCOS = "#4e7b97"),
    treatment.color = group.color.vec,
    order.samples.x = timepoint.order.group,
    out.dir = QC.dir,
    file.suffix = trans.method)

message("Spearman r range (HVG): ",
        round(min(corr.hvg$corr.matrix[lower.tri(corr.hvg$corr.matrix)]), 4),
        " – ",
        round(max(corr.hvg$corr.matrix[lower.tri(corr.hvg$corr.matrix)]), 4))

### Variance partitioning ###
variance.res = Do.Variance_Partition(dds.x = dds,
                                     coldata.x = coldata,
                                     formula.x = ~ Condition + Timepoint + mito.percentage + Library.Size.prefiltering)

## ADIPOGENIC MODULE SCORE
group.color.vec.module = c(Control_D0 = "#F7F0E2",
    Control_D6 = "#F2C5A7",
    Control_D12 = "#F2DEC4",
    PCOS_D0 = "#B280B2",
    PCOS_D6 = "#9270A5",
    PCOS_D12 = "#755A91")

group.level.order.module = c("Control_D0", "Control_D6", "Control_D12",
                             "PCOS_D0", "PCOS_D6", "PCOS_D12")

Adipo.Score = Compute.Module_Score(dds.trans.x = dds.trans,
    gene.vec = c("PPARG", "CEBPA", "FABP4", "ADIPOQ", "PLIN1", "LPL",
                 "FASN", "ACACA", "DGAT1", "DGAT2", "SLC2A4"),
    score.name = "Adipogenic_Score",
    method = "zscore",
    group.col = "Group",
    group.color.vec = group.color.vec.module,
    group.level.order = group.level.order.module,
    group.y = "Patient",
    sample.color.vec = sample.color.vec,
    out.dir = QC.dir)

## WALD'S DIFFERENTIAL EXPRESSION

### Run DESeq2 ###
dds = DESeq(dds)
resultsNames(dds)

### Gene-of-interest counts ###
plots.GOI = plotCounts.gene(dds.x = dds,
                            gene.vec = GOI.vec,
                            group.x = "Group",
                            group.y = "Patient",
                            sample.color.vec = sample.color.vec,
                            group.color.vec = paired.color.vec,
                            show.boxplot = TRUE)
lapply(names(plots.GOI), function(gene.x) {
  ggsave2(plot = plots.GOI[[gene.x]],
          filename = paste0(DEG.dir, gene.x),
          dpi = 700, width = 6, height = 5)
})

plots.GOI.box = boxplotCounts.gene(dds.x = dds,
    gene.vec = GOI.vec,
    group.x = "Group",
    group.y = "Patient",
    group.color.vec = paired.color.vec,
    sample.color.vec = sample.color.vec,
    group.level.order = NULL)
lapply(names(plots.GOI.box), function(gene.x) {
  ggsave2(plot = plots.GOI.box[[gene.x]],
          filename = paste0(DEG.dir, gene.x),
          dpi = 700, width = 6, height = 5)
})

####### EDIT SECTION TO FIT EXPERIMENTAL DESIGN ########
# Extract transformed groups for downstream DEG heatmaps
res_T1.trans = dds.trans[, colData(dds.trans)$Group %in% c(Case_T1, Ctrl_T1)]
res_T2.trans = dds.trans[, colData(dds.trans)$Group %in% c(Case_T2, Ctrl_T2)]
res_T3.trans = dds.trans[, colData(dds.trans)$Group %in% c(Case_T3, Ctrl_T3)]
res_Case.trans = dds.trans[, colData(dds.trans)$Condition == Case.name]
res_Control.trans = dds.trans[, colData(dds.trans)$Condition == Control.name]

res.trans.list = list(res_T1.trans, res_T2.trans, res_T3.trans,
                      res_Case.trans, res_Control.trans)
names(res.trans.list) = c(paste0(Case.name, "_", Control.name, "_", T1),
    paste0(Case.name, "_", Control.name, "_", T2),
    paste0(Case.name, "_", Control.name, "_", T3),
    paste0(Case.name, "_", T1, "_", T2, "_", T3),
    paste0(Control.name, "_", T1, "_", T2, "_", T3))
print(names(res.trans.list))
#########################################################

### Extract results with and without LFC shrinkage ###
comparison_names = c(paste0(Case.name, "_", Control.name, "_", T1),
    paste0(Case.name, "_", Control.name, "_", T2),
    paste0(Case.name, "_", Control.name, "_", T3),
    paste0(Case.name, "_", T1, "_", T2),
    paste0(Case.name, "_", T2, "_", T3),
    paste0(Case.name, "_", T1, "_", T3),
    paste0(Control.name, "_", T1, "_", T2),
    paste0(Control.name, "_", T2, "_", T3),
    paste0(Control.name, "_", T1, "_", T3))

res.list.raw_shrunk = DESeq2.results.extractor(dds.x = dds,
                                               contrast.list.x = contrast.list,
                                               shrink.x = "normal", # Normal or ashr
                                               out.dir = QC.dir)
names(res.list.raw_shrunk$raw) = comparison_names
names(res.list.raw_shrunk$shrunk) = comparison_names

### Compare raw vs shrunk DEG counts ###
deg_comparison = compare_DEG_counts(res.list.raw_shrunk,
                                    padj.threshold = p.adj.cutoff,
                                    lfc.threshold = log2FC.cutoff)
print(deg_comparison)

### Select results for downstream analysis ###
if (do.lfc.shrink == TRUE) {
  res.list = res.list.raw_shrunk$shrunk
  cat("\nUsing LFC SHRUNK results for downstream analysis\n")
} else {
  res.list = res.list.raw_shrunk$raw
  cat("\nUsing RAW LFC results for downstream analysis\n")
}

for (res.i in seq_along(res.list)) {
  print(names(res.list[res.i]))
  summary(res.list[[res.i]])
}

### Output DEG tables, volcano plots, and heatmaps ###
res.FDR.list = list()
res.Pval.list = list()

for (i in seq_along(res.list)) {

  # Output DEG workbook (All / Pval / AdjP sheets)
  Output.DE = Output.DEG.tables(x = res.list[[i]],
      x.name = names(res.list[i]),
      p.value.cutoff.x = p.value.cutoff,
      p.adj.cutoff.x = p.adj.cutoff,
      log2FC.cutoff.x = log2FC.cutoff)

  res.FDR.list[[names(res.list[i])]] = Output.DE$AdjP_Significant
  res.Pval.list[[names(res.list[i])]] = Output.DE$Pval_Significant

  # Pval significant: volcano + heatmap
  top.DEG.pval = head(Output.DE$Pval_Significant$GeneName[order(abs(Output.DE$Pval_Significant$log2FoldChange), decreasing = TRUE)], 10)

  Do.VolcanoPlot(x.df = res.list[[i]], x.name = names(res.list[i]),
                 p_value.type = "pvalue", label.genes = top.DEG.pval,
                 p.cutoff.x = p.value.cutoff,
                 legend.color = c("#B1B4C7", "#787B89", "#363841", "#755A91"))

  if (nrow(Output.DE$Pval_Significant) != 0) {

    # Heatmap - match comparison to appropriate transformed object
    if (names(res.list[i]) %in% names(res.trans.list)) {
      Do.Heatmap.fun(trans.df = res.trans.list[[names(res.list[i])]],
                     x.name = paste0(names(res.list[i]), "_Pval"),
                     DEG.df = Output.DE$Pval_Significant,
                     reorder.col = TRUE,
                     set_gaps_cols = ncol(res.trans.list[[names(res.list[i])]]) / 2,
                     hierarchical.clustering = TRUE,
                     order.samples = timepoint.order.group)
    } else {
      name.split = unlist(strsplit(names(res.list[i]), "_"))[1]
      pattern.grep = paste0("^", name.split, "_D\\d+_D\\d+.*")
      matched.name = names(res.trans.list)[grepl(pattern.grep, names(res.trans.list))]
      if (length(matched.name) > 0) {
        Do.Heatmap.fun(trans.df = res.trans.list[[matched.name]],
                       x.name = paste0(names(res.list[i]), "_Pval"),
                       DEG.df = Output.DE$Pval_Significant,
                       reorder.col = TRUE,
                       set_gaps_cols = ncol(res.trans.list[[matched.name]]) / 2,
                       hierarchical.clustering = TRUE,
                       order.samples = timepoint.order.group)
      } else {
        message(paste("No matching trans object for", name.split))
      }
    }
  }

  # FDR significant: volcano + heatmap
  top.DEG.fdr = head(Output.DE$AdjP_Significant$GeneName[order(abs(Output.DE$AdjP_Significant$log2FoldChange), decreasing = TRUE)], 10)

  Do.VolcanoPlot(x.df = res.list[[i]], x.name = names(res.list[i]),
                 p_value.type = "padj", label.genes = top.DEG.fdr,
                 p.cutoff.x = p.adj.cutoff,
                 legend.color = c("#B1B4C7", "#787B89", "#363841", "#755A91"))

  if (nrow(Output.DE$AdjP_Significant) != 0) {

    if (names(res.list[i]) %in% names(res.trans.list)) {
      Do.Heatmap.fun(trans.df = res.trans.list[[names(res.list[i])]],
                     x.name = paste0(names(res.list[i]), "_FDR"),
                     DEG.df = Output.DE$AdjP_Significant,
                     reorder.col = TRUE,
                     set_gaps_cols = ncol(res.trans.list[[names(res.list[i])]]) / 2,
                     hierarchical.clustering = TRUE,
                     order.samples = timepoint.order.group)
    } else {
      name.split = unlist(strsplit(names(res.list[i]), "_"))[1]
      pattern.grep = paste0("^", name.split, "_D\\d+_D\\d+.*")
      matched.name = names(res.trans.list)[grepl(pattern.grep, names(res.trans.list))]
      if (length(matched.name) > 0) {
        Do.Heatmap.fun(trans.df = res.trans.list[[matched.name]],
                       x.name = paste0(names(res.list[i]), "_FDR"),
                       DEG.df = Output.DE$AdjP_Significant,
                       reorder.col = TRUE,
                       set_gaps_cols = ncol(res.trans.list[[matched.name]]) / 2,
                       hierarchical.clustering = TRUE,
                       order.samples = timepoint.order.group)
      } else {
        message(paste("No matching trans object for", name.split))
      }
    }
  }
}


## TIME CORRECTION / OVERLAP (OPTIONAL)
if (Do.overlap) {
  ####### EDIT SECTION TO FIT EXPERIMENTAL DESIGN ########
  # Case-specific DEGs (corrected for time: remove Case DEGs found in Controls)
  Case_T1_T2_corr = res.FDR.list[[4]][!(res.FDR.list[[4]]$GeneName %in% res.FDR.list[[7]]$GeneName), ]
  Case_T2_T3_corr = res.FDR.list[[5]][!(res.FDR.list[[5]]$GeneName %in% res.FDR.list[[8]]$GeneName), ]
  Case_T1_T3_corr = res.FDR.list[[6]][!(res.FDR.list[[6]]$GeneName %in% res.FDR.list[[9]]$GeneName), ]

  # Control-specific DEGs (Control DEGs not found in Case)
  Control_T1_T2_corr = res.FDR.list[[7]][!(res.FDR.list[[7]]$GeneName %in% res.FDR.list[[4]]$GeneName), ]
  Control_T2_T3_corr = res.FDR.list[[8]][!(res.FDR.list[[8]]$GeneName %in% res.FDR.list[[5]]$GeneName), ]
  Control_T1_T3_corr = res.FDR.list[[9]][!(res.FDR.list[[9]]$GeneName %in% res.FDR.list[[6]]$GeneName), ]

  # Shared DEGs (overlap = present in both Case and Control)
  Case_T1_T2_overlap = res.FDR.list[[4]][(res.FDR.list[[4]]$GeneName %in% res.FDR.list[[7]]$GeneName), ]
  Case_T2_T3_overlap = res.FDR.list[[5]][(res.FDR.list[[5]]$GeneName %in% res.FDR.list[[8]]$GeneName), ]
  Case_T1_T3_overlap = res.FDR.list[[6]][(res.FDR.list[[6]]$GeneName %in% res.FDR.list[[9]]$GeneName), ]

  corr.names = c(paste0(Case.name, "_", T1, "_", T2, "_corrected_FDR"),
                 paste0(Case.name, "_", T2, "_", T3, "_corrected_FDR"),
                 paste0(Case.name, "_", T1, "_", T3, "_corrected_FDR"),
                 paste0(Control.name, "_", T1, "_", T2, "_corrected_FDR"),
                 paste0(Control.name, "_", T2, "_", T3, "_corrected_FDR"),
                 paste0(Control.name, "_", T1, "_", T3, "_corrected_FDR"),
                 paste0(Case.name, "_", T1, "_", T2, "_overlap_FDR"),
                 paste0(Case.name, "_", T2, "_", T3, "_overlap_FDR"),
                 paste0(Case.name, "_", T1, "_", T3, "_overlap_FDR"))

  res.FDR.list[corr.names[1]] = list(Case_T1_T2_corr)
  res.FDR.list[corr.names[2]] = list(Case_T2_T3_corr)
  res.FDR.list[corr.names[3]] = list(Case_T1_T3_corr)
  res.FDR.list[corr.names[4]] = list(Control_T1_T2_corr)
  res.FDR.list[corr.names[5]] = list(Control_T2_T3_corr)
  res.FDR.list[corr.names[6]] = list(Control_T1_T3_corr)
  res.FDR.list[corr.names[7]] = list(Case_T1_T2_overlap)
  res.FDR.list[corr.names[8]] = list(Case_T2_T3_overlap)
  res.FDR.list[corr.names[9]] = list(Case_T1_T3_overlap)

  # Save corrected DEG tables to merged workbook
  wb.corr = openxlsx::createWorkbook()
  for (cname in corr.names) {
    Add.Styled.Sheet(wb.corr, substr(cname, 1, 31), res.FDR.list[[cname]])
  }
  openxlsx::saveWorkbook(wb.corr,
                         file = paste0(DEG.dir, "Corrected_Overlap_DEG_FDR_tables.xlsx"),
                         overwrite = TRUE)

  # Corrected heatmaps
  ####### EDIT SECTION TO FIT EXPERIMENTAL DESIGN ########
  # Case-specific (all Case samples)
  Do.Heatmap.fun(trans.df = res.trans.list[[4]], x.name = corr.names[1],
                 DEG.df = res.FDR.list[[corr.names[1]]],
                 reorder.col = TRUE, set_gaps_cols = gap.timepoint,
                 set.rownames = FALSE, hierarchical.clustering = TRUE)
  Do.Heatmap.fun(trans.df = res.trans.list[[4]], x.name = corr.names[2],
                 DEG.df = res.FDR.list[[corr.names[2]]],
                 reorder.col = TRUE, set_gaps_cols = gap.timepoint,
                 set.rownames = FALSE, hierarchical.clustering = TRUE)
  Do.Heatmap.fun(trans.df = res.trans.list[[4]], x.name = corr.names[3],
                 DEG.df = res.FDR.list[[corr.names[3]]],
                 reorder.col = TRUE, set_gaps_cols = gap.timepoint,
                 set.rownames = FALSE, hierarchical.clustering = TRUE)
  Do.Heatmap.fun(trans.df = dds.trans, x.name = "Corrected_Case_All_Samples",
                 DEG.df = res.FDR.list[[corr.names[3]]],
                 reorder.col = TRUE, set_gaps_cols = gap.all,
                 set.rownames = FALSE, hierarchical.clustering = TRUE)

  # Control-specific (all Control samples)
  Do.Heatmap.fun(trans.df = res.trans.list[[5]], x.name = corr.names[4],
                 DEG.df = res.FDR.list[[corr.names[4]]],
                 reorder.col = TRUE, set_gaps_cols = gap.timepoint,
                 set.rownames = FALSE, hierarchical.clustering = TRUE)
  Do.Heatmap.fun(trans.df = res.trans.list[[5]], x.name = corr.names[5],
                 DEG.df = res.FDR.list[[corr.names[5]]],
                 reorder.col = TRUE, set_gaps_cols = gap.timepoint,
                 set.rownames = FALSE, hierarchical.clustering = TRUE)
  Do.Heatmap.fun(trans.df = res.trans.list[[5]], x.name = corr.names[6],
                 DEG.df = res.FDR.list[[corr.names[6]]],
                 reorder.col = TRUE, set_gaps_cols = gap.timepoint,
                 set.rownames = FALSE, hierarchical.clustering = TRUE)
  Do.Heatmap.fun(trans.df = dds.trans, x.name = "Corrected_Control_All_Samples",
                 DEG.df = res.FDR.list[[corr.names[6]]],
                 reorder.col = TRUE, set_gaps_cols = gap.all,
                 set.rownames = FALSE, hierarchical.clustering = TRUE)
  ###########################################################

  # Generate a VennDiagram
  Venn_T1_T2 = Create.DEG.Venn(res.list = res.list,
                               comparison.names = c(names(res.list)[4], names(res.list)[7]),
                               output.name = paste0("Venn_Comparison_", T1, "_", T2),
                               use.padj = TRUE,
                               p.threshold = p.adj.LRT.cutoff)
  Venn_T2_T3 = Create.DEG.Venn(res.list = res.list,
                               comparison.names = c(names(res.list)[5], names(res.list)[8]),
                               output.name = paste0("Venn_Comparison_", T2, "_", T3),
                               use.padj = TRUE,
                               p.threshold = p.adj.LRT.cutoff)
  Venn_T1_T3 = Create.DEG.Venn(res.list = res.list,
                               comparison.names = c(names(res.list)[6], names(res.list)[9]),
                               output.name = paste0("Venn_Comparison_", T1, "_", T3),
                               use.padj = TRUE,
                               p.threshold = p.adj.LRT.cutoff)
  # Jaccard index matrices
  jac.out.case_time = Compute_Jaccard.DEG(res.FDR.list[4:6],
      label.map = setNames(c(paste0(Case.name, "\n", T2, " vs ", T1),
                             paste0(Case.name, "\n", T3, " vs ", T2),
                             paste0(Case.name, "\n", T3, " vs ", T1)),
          names(res.FDR.list[4:6])))
  Plot.Jaccard.DEG(jac.out.case_time,
                   x.name = paste0(Case.name, "_time_transition"),
                   out.dir = DEG.dir)

  # 2. Time-transition DEGs within Control
  jac.out.ctrl_time = Compute_Jaccard.DEG(res.FDR.list[7:9],
      label.map = setNames(c(paste0(Control.name, "\n", T2, " vs ", T1),
                             paste0(Control.name, "\n", T3, " vs ", T2),
                             paste0(Control.name, "\n", T3, " vs ", T1)),
          names(res.FDR.list[7:9])))
  Plot.Jaccard.DEG(jac.out.ctrl_time,
                   x.name = paste0(Control.name, "_time_transition"),
                   out.dir = DEG.dir)

  # 3. All six time-transition comparisons (Case + Control)
  jac.out.combined = Compute_Jaccard.DEG(res.FDR.list[c(4, 5, 6, 7, 8, 9)],
      label.map = setNames(c(paste0(Case.name, "\n", T2, " vs ", T1),
                             paste0(Case.name, "\n", T3, " vs ", T2),
                             paste0(Case.name, "\n", T3, " vs ", T1),
                             paste0(Control.name, "\n", T2, " vs ", T1),
                             paste0(Control.name, "\n", T3, " vs ", T2),
                             paste0(Control.name, "\n", T3, " vs ", T1)),
          names(res.FDR.list[c(4, 5, 6, 7, 8, 9)])))
  Plot.Jaccard.DEG(jac.out.combined,
                   x.name = "All_time_transition",
                   out.dir = DEG.dir,
                   lower.tri.only = FALSE,
                   width.x = 9,
                   height.x = 8)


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

# Split in two for different colors

# PCOS vs. Control
GO.enrichment.Pval.list = lapply(1:3, function(i) {
  Do.GO_enrichment(DEG.df = res.Pval.list[[i]],
                   x.name = paste0("Pval_", names(res.Pval.list)[i]),
                   universe.x = universe.symbols,
                   count.cutoff = gene_count.GO,
                   custom.col.scale = c("#8AA9D6", "#F7F0E2"),
                   custom.gradient.scale = c("#8AA9D6", "#F7F0E2", "#ED7374"))
})
# names(GO.enrichment.Pval.list) = names(res.Pval.list)

GO.enrichment.FDR.list = lapply(1:3, function(i) {
  Do.GO_enrichment(DEG.df = res.FDR.list[[i]],
                   x.name = paste0("FDR_", names(res.FDR.list)[i]),
                   universe.x = universe.symbols,
                   count.cutoff = gene_count.GO,
                   custom.col.scale = c("#8AA9D6", "#F7F0E2"),
                   custom.gradient.scale = c("#8AA9D6", "#F7F0E2", "#ED7374"))
})
# names(GO.enrichment.FDR.list) = names(res.FDR.list)

# PCOS samples, over time
GO.enrichment.Pval.list = lapply(4:6, function(i) {
  Do.GO_enrichment(DEG.df = res.Pval.list[[i]],
                   x.name = paste0("Pval_", names(res.Pval.list)[i]),
                   universe.x = universe.symbols,
                   count.cutoff = gene_count.GO,
                   custom.col.scale = c("#755A91", "#F7F0E2"),
                   custom.gradient.scale = c("#B280B2", "#F7F0E2", "#755A91"))
})
# names(GO.enrichment.Pval.list) = names(res.Pval.list)

GO.enrichment.FDR.list = lapply(4:6, function(i) {
  Do.GO_enrichment(DEG.df = res.FDR.list[[i]],
                   x.name = paste0("FDR_", names(res.FDR.list)[i]),
                   universe.x = universe.symbols,
                   count.cutoff = gene_count.GO,
                   custom.col.scale = c("#755A91", "#F7F0E2"),
                   custom.gradient.scale = c("#B280B2", "#F7F0E2", "#755A91"))
})
# names(GO.enrichment.FDR.list) = names(res.FDR.list)

# Control samples, over time
GO.enrichment.Pval.list = lapply(7:9, function(i) {
  Do.GO_enrichment(DEG.df = res.Pval.list[[i]],
                   x.name = paste0("Pval_", names(res.Pval.list)[i]),
                   universe.x = universe.symbols,
                   count.cutoff = gene_count.GO,
                   custom.col.scale = c("#8AA9D6", "#F7F0E2"),
                   custom.gradient.scale = c("#F7F0E2", "#F2C5A7", "#F2DEC4"))
})
# names(GO.enrichment.Pval.list) = names(res.Pval.list)

GO.enrichment.FDR.list = lapply(7:9, function(i) {
  Do.GO_enrichment(DEG.df = res.FDR.list[[i]],
                   x.name = paste0("FDR_", names(res.FDR.list)[i]),
                   universe.x = universe.symbols,
                   count.cutoff = gene_count.GO,
                   custom.col.scale = c("#8AA9D6", "#F7F0E2"),
                   custom.gradient.scale = c("#F7F0E2", "#F2C5A7", "#F2DEC4"))
})
# names(GO.enrichment.FDR.list) = names(res.FDR.list)

## LIKELIHOOD RATIO TEST (LRT)

# LRT-specific coldata with numeric timepoints
coldata.LRT = coldata
coldata.LRT$Timepoint = as.numeric(as.character(coldata.LRT$Timepoint))

# Rebuild DDS for LRT
dds.LRT = Generate.DDS(cts.x = cts, coldata.x = coldata.LRT,
                       dds.design = LRT.design_full)

print(paste("Pre conversion:", nrow(dds.LRT), "Ensembl"))
dds.LRT = DDS.Ensembl.converter(dds.x = dds.LRT,
                                convert.Ensembl.GeneSymbol = Ensembl_to_GeneSymbol,
                                zUMI.genename.table = zUMI.genename.table.path,
                                countsTabMatrix = countsTabMatrix.input,
                                countsSalmonTxi = countsSalmonTxi.input,
                                zUMI = zUMI.input,
                                Ensembl.Ref = Ensembl.species,
                                remove.non.protein.coding = Remove.ncRNA,
                                do.local = TRUE)
print(paste("Post conversion:", nrow(dds.LRT), "gene symbols"))

if (Remove.rRNA.mtRNA) dds.LRT = Remove.mtDNA_rRNA(dds.x = dds.LRT)

if (keep.highest.duplicate && !make.unique.duplicates) {
  dds.LRT = Keep.highest.duplicate.gene(dds.x = dds.LRT)
} else if (make.unique.duplicates && !keep.highest.duplicate) {
  rownames(dds.LRT) = make.unique(rownames(dds.LRT))
}

if (Remove.low.counts) dds.LRT = dds.remove_low_count(dds.x = dds.LRT, counts.limit = low.count.limit)

### Run LRT ###
dds.LRT = DESeq(dds.LRT, test = "LRT", reduced = LRT.design_reduced)
res.LRT = results(dds.LRT)
res.LRT.df = data.frame(res.LRT)

### Quality control of LRT results ###
pdf(paste0(LRT.dir, "LRT_dispersion_estimates.pdf"), width = 10, height = 7)
plotDispEsts(dds.LRT, main = "LRT Dispersion Estimates")
dev.off()

pdf(paste0(LRT.dir, "LRT_MA_plot.pdf"), width = 10, height = 7)
DESeq2::plotMA(res.LRT, ylim = c(-5, 5),
               main = "LRT MA Plot (log2FC vs Mean Expression)")
abline(h = c(-1, 1), col = "red", lty = 2)
dev.off()

# P-value distribution
pdf(paste0(LRT.dir, "LRT_histogram_pvalue.pdf"), width = 10, height = 6)
hist(res.LRT$pvalue, breaks = 50, col = "grey85", border = "white",
     main = paste("LRT — p-value distribution, limit =", p.value.LRT.cutoff),
     xlab = "p-value", ylab = "Frequency")
abline(v = p.value.LRT.cutoff, col = "red", lty = 2, lwd = 2)
dev.off()

# Adjusted p-value distribution
pdf(paste0(LRT.dir, "LRT_histogram_adjusted_pvalue.pdf"), width = 10, height = 6)
hist(res.LRT$padj, breaks = 50, col = "grey85", border = "white",
     main = paste("LRT — adjusted p-value distribution, limit =", p.adj.LRT.cutoff),
     xlab = "Adjusted p-value", ylab = "Frequency")
abline(v = p.adj.LRT.cutoff, col = "red", lty = 2, lwd = 2)
dev.off()

# Independent filtering diagnostic
pdf(paste0(LRT.dir, "LRT_independent_filtering.pdf"), width = 10, height = 6)
plot(metadata(res.LRT)$filterNumRej,
     type = "b", ylab = "Number of rejections",
     xlab = "Quantiles of filter")
lines(metadata(res.LRT)$lo.fit, col = "red")
abline(v = metadata(res.LRT)$filterTheta)
text(metadata(res.LRT)$filterTheta, 0,
     paste("Optimal\nthreshold"), pos = 4)
dev.off()

### Output LRT DEG table - saved to LRT.dir via Output.dir alias ###
Output.dir = LRT.dir # Redirect output for LRT section
Output.DE.LRT = Output.DEG.tables(x = res.LRT.df,
                                  x.name = "LRT_DEG",
                                  p.value.cutoff.x = p.value.LRT.cutoff,
                                  p.adj.cutoff.x = p.adj.LRT.cutoff,
                                  log2FC.cutoff.x = 0)

### LRT significance check ###
if (nrow(Output.DE.LRT$AdjP_Significant) >= 3) {
  print("Significant DEGs found with adjusted p-value")
} else {
  print("No significant DEGs with adjusted p-value")
}

### Gene cluster identification ###
clusters = LRT.cluster(LRT.x = Output.DE.LRT, dds.x = dds.LRT,
                       degPatterns.col = "Condition",
                       cluster.colors = c("Control" = "#F2DEC4", "PCOS" = "#755A91"))
cluster.df = clusters$LRT.cluster.df
colnames(cluster.df)[colnames(cluster.df) == "genes"] = "GeneName"
colnames(cluster.df)[colnames(cluster.df) == "cluster"] = "Cluster"

# Merge with full DEG stats
cluster.df = merge(x = cluster.df, y = Output.DE.LRT$All, by = "GeneName")

# Save cluster table
wb.lrt = openxlsx::createWorkbook()
Add.Styled.Sheet(wb.lrt, "All_clusters", cluster.df)
cluster.groups = split(cluster.df, cluster.df$Cluster)
for (grp in names(cluster.groups)) {
  sheet.name = substr(paste0("Cluster_", grp), 1, 31)
  Add.Styled.Sheet(wb.lrt, sheet.name, cluster.groups[[grp]])
}
openxlsx::saveWorkbook(wb.lrt,
                       file = paste0(LRT.dir, "LRT_cluster_results_",
                                     Control.name, "_", Case.name, ".xlsx"),
                       overwrite = TRUE)

for (grp in names(cluster.groups)) {
  cat("\n--- Cluster", grp, "---\n")
  print(cluster.groups[[grp]][, c("GeneName", "log2FoldChange", "pvalue", "padj")])
}

### Transformation for LRT heatmaps ###
if (do.vst.trans && !do.log2.trans) {
  dds.LRT.trans = vst(dds.LRT, blind = FALSE)
  trans.method = "vst"
} else if (do.log2.trans && !do.vst.trans) {
  dds.LRT.trans = normTransform(dds.LRT)
  trans.method = "log2"
}

### LRT heatmaps ###
# All LRT genes
DEG.dir = LRT.dir
Do.Heatmap.fun(trans.df = dds.LRT.trans,
               x.name = "All_samples_LRT_genes",
               selected.genes = cluster.df$GeneName,
               reorder.col = FALSE,
               set_gaps_cols = 15,
               order.samples = timepoint.order.condition)

# Per-cluster heatmaps
n.cluster = unique(cluster.df$Cluster)
if (length(n.cluster) > 0) {
  for (cluster.x in n.cluster) {
    cluster.genes = cluster.df[cluster.df$Cluster == cluster.x, ]
    Do.Heatmap.fun(trans.df = dds.LRT.trans,
                   x.name = paste0("LRT_cluster_", cluster.x),
                   selected.genes = cluster.genes$GeneName,
                   reorder.col = FALSE,
                   set_gaps_cols = 15,
                   order.samples = timepoint.order.condition,
                   hierarchical.clustering.rows = TRUE)
  }
}
DEG.dir = base.dir # Reset alias


## GO / KEGG / REACTOME ENRICHMENT - LRT CLUSTERS

# All LRT cluster genes
GO.LRT = Do.GO_enrichment(DEG.df = cluster.df,
                          x.name = "All_LRT_clusters",
                          LRT.input = TRUE,
                          universe.x = universe.symbols,
                          count.cutoff = gene_count.GO)

# Per-cluster enrichment
if (length(n.cluster) > 0) {

  LRT_GO.list = list()

  for (cluster.x in n.cluster) {
    print(cluster.x)
    cluster.genes = cluster.df[cluster.df$Cluster == cluster.x, ]

    GO.LRT.cl = Do.GO_enrichment(DEG.df = cluster.genes,
                                 x.name = paste0("LRT_cluster_", cluster.x),
                                 LRT.input = TRUE,
                                 universe.x = universe.symbols,
                                 count.cutoff = gene_count.GO,
                                 custom.col.scale = c("#755A91", "#F7F0E2"),
                                 custom.gradient.scale = c("#B280B2", "#F7F0E2", "#755A91"))

    LRT_GO.list[[cluster.x]] = GO.LRT.cl
  }

  # Merge the LRT enrichment tables
  merge_excel_by_pattern(directory = GO.dir,
      pattern = "GO_BP_LRT_cluster.*\\.xlsx",
      output_filename = "GO_BP_LRT_ALL_CLUSTERS_MERGED.xlsx")

}
