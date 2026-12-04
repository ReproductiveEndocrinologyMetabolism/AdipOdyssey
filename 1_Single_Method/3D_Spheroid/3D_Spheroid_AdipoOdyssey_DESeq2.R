# 3D_Spheroid_AdipoOdyssey_DESeq2.R
# 3D spheroids (LI, HIFFA, HIHG), PCOS vs Control: QC, Wald DEGs, GO and clinical correlation.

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
count.matrix.path = "" # zUMIs count matrix of the 3D spheroid samples (.dgecounts.rds)
barcode.table.path = "" # zUMIs barcode table, barcode -> Sample_ID (.tsv)
# zUMI.genename.table.path = "" # zUMIs gene name table (.gene_names.txt)
experimental.design.path = "" # 3D spheroid experimental design (.xlsx)
clinical.table.path = "" # Clinical variables per Patient for the correlation (.xlsx)

######### Variable section ##########

# Treatments (used in place of "timepoints")
Treatment_1 = "LI"
Treatment_2 = "HIFFA"
Treatment_3 = "HIHG"

# Conditions
Control.name = "Control"
Case.name = "PCOS"
condition.order = c(Control.name, Case.name)

# Sample counts per group
Treatment_1.Control = 3
Treatment_2.Control = 3
Treatment_3.Control = 5
Treatment_1.Case = 3
Treatment_2.Case = 3
Treatment_3.Case = 5

# Custom sample ordering (NULL = from the experimental design table)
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

# Clinical correlation significance: "FDR" (Q.value) or "raw" (P.value)
Correlation.p.cutoff.type = "FDR"
Correlation.p.cutoff = 0.05
Correlation.corr.cutoff = 0.7
Run.LeaveOneOut = TRUE # Perform leave one out check of outliers
Correlation.loo.cutoff = 0.1

# Group rho filter: significant only if the PCOS-only and Control-only rho both reach the cutoff
Correlation.require.group.rho = TRUE # Default is TRUE
Correlation.group.rho.cutoff = 0.5 # Default is 0.5
# Pairs where a group has < 3 donors: "drop" or "keep" (flagged "Untestable")
Correlation.group.na.action = "drop" # Default is "drop"

# Gene ID conversion
Ensembl_to_GeneSymbol = TRUE
Ensembl.human = TRUE
Ensembl.mouse = FALSE
Ensembl.species = "Human"

# Filtering flags
Remove.ncRNA = TRUE
keep.introns = FALSE # Default is FALSE
Remove.rRNA.mtRNA = TRUE
Remove.low.counts = TRUE # Default is TRUE
low.count.limit = 5 # Default is 5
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

LRT.design_full = ~ Treatment + Condition + Treatment:Condition
LRT.design_reduced = ~ Treatment + Condition

# DEG overlap / treatment correction
Do.overlap = TRUE

# Contrast factor
contrast.factor = "Group"

# Colours
group.color.vec = c("#606C9E", "#7883BA", "#8AA9D6",
    "#606C9E", "#7883BA", "#8AA9D6")

paired.color.vec = c("#F7F0E2", "#606C9E",
                     "#F2C5A7", "#7883BA",
                     "#F2DEC4", "#8AA9D6")


group.custom.shapes = c(16, 15, 17,
                        1, 0, 2)

sample.color.vec = c("#EDA840",
    "#F2C59F",
    "#F2DEC4",
    "#F7F0E2",
    "#F7E0D2",
    "#CADAE8",
    "#AAC4E2",
    "#8AA9D6",
    "#7883BA",
    "#60599E")

volcano.DEG.color.vec = c("#606C9E", "#7883BA", "#8AA9D6",
                          "#8AA9D6", "#606C9E", "#8AA9D6",
                          "#F2DEC4", "#F7F0E2", "#F2DEC4")

# Genes of interest
remove.genes = NA
GOI.vec = c("SERPINH1", "PLOD1", "PCOLCE", "FKBP10", "BMP1", # Collagen maturation & processing
    "COL1A1", "COL1A2", "COL3A1", "COL14A1", "COL16A1", # Fibrillar collagens
    "COL6A1", "COL6A2", "COL6A3", "SPARC", # ECM structural
    "MMP2", "MMP14", "TIMP3", "CD36", # ECM remodelling
    "INSR", "IRS1", "IRS2", "PIK3R1", "PIK3CA", "AKT1", "AKT2", # Insulin receptor signalling
    "SLC2A4", # Glucose transport & metabolism
    "SLC2A1",
    "HK2", "PFKM", "PKM", "G6PC",
    "MTOR", "RPTOR", "RPS6KB1", "FOXO1", # mTOR / negative regulators
    "PLIN2", "DGAT1", "DGAT2", "ATGL", # Lipid-mediated IR
    "ADIPOQ", "LEP", "RETN", "TNF", "IL6", "IL1B", # Adipokines & inflammatory mediators
    "ADIPOR1", "ADIPOR2",
    "PLIN1", "FASN", "ACACA", # Lipid storage / ectopic fat
    "HSPA5", "XBP1", "DDIT3", # ER stress
    "STAR", "TSPO", "LDLR", "SCARB1", "NPC1", "NPC2", # Cholesterol transport / uptake
    "CYP11A1", # Cholesterol side-chain cleavage
    "CYP11B1", "CYP11B2", "HSD11B1", "HSD11B2", # Glucocorticoid pathway
    "CYP17A1", "HSD3B1", "HSD3B2", "AKR1C3", # Androgen pathway
    "HSD17B1", "HSD17B2", "HSD17B3",
    "CYP19A1", # Aromatase (oestrogen synthesis)
    "CYP1B1", "COMT", "SULT1E1", # Oestrogen metabolism
    "NR5A1", # Transcriptional regulators
    "NR5A2",
    "GATA4", "GATA6",
    "LHCGR", "FSHR", # LH/FSH receptor
    "PPARG", "FABP4", "APOE", "LPL", "SREBF1") # Other

### DANGER ZONE - samples to exclude ###
remove.samples = c("PCOS_HIFFA1", "Control_HIHG9") # Sample_IDs to exclude
#remove.samples = NULL
#remove.samples = "PCOS_HIFFA1"
remove.patients = NULL # Patient IDs to exclude, all samples of the patient
#########################################

# Comparison group labels
Ctrl_Treatment_1 = paste0(Control.name, "_", Treatment_1)
Ctrl_Treatment_2 = paste0(Control.name, "_", Treatment_2)
Ctrl_Treatment_3 = paste0(Control.name, "_", Treatment_3)
Case_Treatment_1 = paste0(Case.name, "_", Treatment_1)
Case_Treatment_2 = paste0(Case.name, "_", Treatment_2)
Case_Treatment_3 = paste0(Case.name, "_", Treatment_3)

print(c(Ctrl_Treatment_1, Ctrl_Treatment_2, Ctrl_Treatment_3,
        Case_Treatment_1, Case_Treatment_2, Case_Treatment_3))

# Contrast list
contrast.list = list(PCOS_vs_Control_LI = c(contrast.factor, Case_Treatment_1, Ctrl_Treatment_1), # PCOS vs Control
    PCOS_vs_Control_HIFFA = c(contrast.factor, Case_Treatment_2, Ctrl_Treatment_2),
    PCOS_vs_Control_HIHG = c(contrast.factor, Case_Treatment_3, Ctrl_Treatment_3),
    PCOS_HIFFA_vs_LI = c(contrast.factor, Case_Treatment_2, Case_Treatment_1), # Within PCOS - treatment effect
    PCOS_HIHG_vs_LI = c(contrast.factor, Case_Treatment_3, Case_Treatment_1),
    PCOS_HIHG_vs_HIFFA = c(contrast.factor, Case_Treatment_3, Case_Treatment_2),
    Ctrl_HIFFA_vs_LI = c(contrast.factor, Ctrl_Treatment_2, Ctrl_Treatment_1), # Within Control - treatment effect
    Ctrl_HIHG_vs_LI = c(contrast.factor, Ctrl_Treatment_3, Ctrl_Treatment_1),
    Ctrl_HIHG_vs_HIFFA = c(contrast.factor, Ctrl_Treatment_3, Ctrl_Treatment_2))
contrast.list

# Canonical result names
comparison_names = c(paste0(Case.name, "_", Control.name, "_", Treatment_1),
    paste0(Case.name, "_", Control.name, "_", Treatment_2),
    paste0(Case.name, "_", Control.name, "_", Treatment_3),
    paste0(Case.name, "_", Treatment_2, "_vs_", Treatment_1),
    paste0(Case.name, "_", Treatment_3, "_vs_", Treatment_1),
    paste0(Case.name, "_", Treatment_3, "_vs_", Treatment_2),
    paste0(Control.name, "_", Treatment_2, "_vs_", Treatment_1),
    paste0(Control.name, "_", Treatment_3, "_vs_", Treatment_1),
    paste0(Control.name, "_", Treatment_3, "_vs_", Treatment_2))

# Run identifier
run.metrics = paste0(format(Sys.Date(), "%y%m%d"),
                     "_HIFFA1_HIHG9",
                     "_AdjP_", p.adj.cutoff,
                     "_Pval_", p.value.cutoff,
                     "_Log2FC_", log2FC.cutoff,
                     "_Remove_ncRNA_", Remove.ncRNA,
                     "_Remove_lowCount_", Remove.low.counts, "_", low.count.limit,
                     "_LFCshrink_", do.lfc.shrink,
                     "_GroupRho_", if (Correlation.require.group.rho) Correlation.group.rho.cutoff else "off",
                     "_EXON")

run.metrics
########## END OF VARIABLE SETTING ##########


base.dir = paste0("Output_", run.metrics, "/")
QC.dir = Make.dir(paste0(base.dir, "1_QC"))
DEG.dir = Make.dir(paste0(base.dir, "2_DEG"))
GO.dir = Make.dir(paste0(base.dir, "3_GO"))
LRT.dir = Make.dir(paste0(base.dir, "6_LRT"))
Correlation.dir = Make.dir(paste0(base.dir, "7_Correlation"))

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
coldata = merge(coldata, mtDNA.QC[[1]][, c("sample", "mito.percentage")],
                by.x = "Sample_ID", by.y = "sample", all.x = TRUE)
rownames(coldata) = coldata$Sample_ID
# Center and scale mito.percentage (z-score)
coldata$mito.percentage.scaled = scale(coldata$mito.percentage)[, 1]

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
    cts = cts[, !colnames(cts) %in% remove.samples]
    coldata = coldata[!coldata$Sample_ID %in% remove.samples, ]
  }
} else {
  stop("Coldata and cts are NOT matching")
}

## SAMPLE ORDERING & FACTORS

# Treatment order for plots: LI → HIFFA → HIHG (baseline → stress escalation)
treatment.order = c(Treatment_1, Treatment_2, Treatment_3)

if (is.null(timepoint.order.group)) {

  timepoint.order.group = coldata$Sample_ID

  n.PCOS = sum(coldata$Condition == Case.name)
  gap.condition = n.PCOS

  # For treatment-structured heatmaps
  n.per.treatment = nrow(coldata) / 3
  gap.group = cumsum(rep(n.per.treatment, 2))
}

# Assign group colour names
names(group.color.vec) = levels(factor(coldata$Group))

# Set factors
coldata$Patient = factor(coldata$Patient)
coldata$Group = factor(coldata$Group)
coldata$Condition = factor(coldata$Condition, levels = condition.order)
coldata$Treatment = factor(coldata$Treatment, levels = treatment.order)

message("Sample counts per group:")
print(table(coldata$Condition, coldata$Treatment))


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
}

pdf(paste0(QC.dir, "MeanSdPlot_VST_transformation.pdf"))
sd.plot.vst = meanSdPlot(assay(vst(dds, blind = FALSE)))
dev.off()
pdf(paste0(QC.dir, "MeanSdPlot_log2_transformation.pdf"))
sd.plot.log2 = meanSdPlot(assay(normTransform(dds)))
dev.off()

### Gene module / signature scores ###
group.color.vec.module = c(Control_LI = "#F7F0E2",
    PCOS_LI = "#606C9E",
    Control_HIFFA = "#F2C5A7",
    PCOS_HIFFA = "#7883BA",
    Control_HIHG = "#F2DEC4",
    PCOS_HIHG = "#8AA9D6")

group.level.order.module = c("Control_HIHG", "Control_HIFFA", "Control_LI",
                             "PCOS_HIHG", "PCOS_HIFFA", "PCOS_LI")

Adipo.Score = Compute.Module_Score(dds.trans.x = dds.trans,
    gene.vec = c("PPARG","FABP4","PLIN1","ADIPOQ","LPL"),
    score.name = "Adipogenic_Score",
    method = "zscore",
    group.col = "Group",
    group.color.vec = group.color.vec.module,
    group.level.order = group.level.order.module,
    group.y = "Patient",
    sample.color.vec = sample.color.vec,
    out.dir = QC.dir)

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
                   custom.shapes = group.custom.shapes,
                   draw.ellipse = FALSE,
                   ellipse.groups = NULL)
for (plot.name in names(PCA.All)) {
  ggsave2(plot = PCA.All[[plot.name]],
          filename = paste0(QC.dir, plot.name), width = 7, height = 6, dpi = 700)
}

### PCA - top 500 ###
PCA.data = plotPCA(dds.trans, intgroup = "Group", returnData = TRUE, ntop = 500)
percentVar = round(100 * attr(PCA.data, "percentVar"))

PCA.500 = Plot.PCA(PCA.x = PCA.data,
                   percent.x = percentVar,
                   PCn = 500,
                   trans.x = trans.method,
                   custom.group.col.vec = group.color.vec,
                   custom.sample.col.vec = sample.color.vec,
                   custom.shapes = group.custom.shapes,
                   draw.ellipse = FALSE,
                   ellipse.groups = NULL,
                   ellipse.type = "norm")
for (plot.name in names(PCA.500)) {
  ggsave2(plot = PCA.500[[plot.name]],
          filename = paste0(QC.dir, plot.name), width = 7, height = 6, dpi = 700)
}

### PCA - top 1000 ###
PCA.data = plotPCA(dds.trans, intgroup = "Group", returnData = TRUE, ntop = 1000)
percentVar = round(100 * attr(PCA.data, "percentVar"))

PCA.1000 = Plot.PCA(PCA.x = PCA.data,
                    percent.x = percentVar,
                    PCn = 1000,
                    trans.x = trans.method,
                    custom.group.col.vec = group.color.vec,
                    custom.sample.col.vec = sample.color.vec,
                    custom.shapes = group.custom.shapes,
                    draw.ellipse = FALSE,
                    ellipse.groups = NULL,
                    ellipse.type = "norm")
for (plot.name in names(PCA.1000)) {
  ggsave2(plot = PCA.1000[[plot.name]],
          filename = paste0(QC.dir, plot.name), width = 7, height = 6, dpi = 700)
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
corr.all = Plot.Spearman.Correlation(dds.trans.x = dds.trans,
    coldata.x = coldata,
    gene.set = "all",
    group.color.vec.x = group.color.vec,
    condition.color = c(Control = "#E8956D", PCOS = "#4e7b97"),
    treatment.color = setNames(c("#b0dfd9", "#79abd2", "#4e7b97"),
                               c(Treatment_1, Treatment_2, Treatment_3)),
    order.samples.x = timepoint.order.group,
    out.dir = QC.dir,
    file.suffix = trans.method)

message("Spearman r range (all genes): ",
        round(min(corr.all$corr.matrix[lower.tri(corr.all$corr.matrix)]), 4),
        " – ",
        round(max(corr.all$corr.matrix[lower.tri(corr.all$corr.matrix)]), 4))

corr.hvg = Plot.Spearman.Correlation(dds.trans.x = dds.trans,
    coldata.x = coldata,
    gene.set = "hvg",
    n.hvg = 1000,
    group.color.vec.x = group.color.vec,
    condition.color = c(Control = "#E8956D", PCOS = "#4e7b97"),
    treatment.color = setNames(c("#b0dfd9", "#79abd2", "#4e7b97"),
                               c(Treatment_1, Treatment_2, Treatment_3)),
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
                                     formula.x = ~ Condition + Treatment + mito.percentage +
                                     Library.Size.postfiltering)
variance.res[[3]]
ggsave2(plot = variance.res[[3]],
        filename = paste0(QC.dir, "Variance_Partition.pdf"), width = 8, height = 6, dpi = 700)

## WALD'S DIFFERENTIAL EXPRESSION

### Run DESeq2 ###
dds = DESeq(dds)
resultsNames(dds)

group.level.order = c("Control_HIHG", "Control_HIFFA", "Control_LI",
                      "PCOS_HIHG", "PCOS_HIFFA", "PCOS_LI")

paired.color.vec = c("#F7F0E2", "#606C9E",
                     "#F2C5A7", "#7883BA",
                     "#F2DEC4", "#8AA9D6")

### Gene-of-interest counts - Lineplots ###
plots.GOI = plotCounts.gene(dds.x = dds,
    gene.vec = GOI.vec,
    group.x = "Group",
    group.y = "Patient",
    sample.color.vec = sample.color.vec,
    group.color.vec = c("#F2DEC4", "#F2C5A7", "#F7F0E2", "#8AA9D6", "#7883BA", "#606C9E"),
    show.boxplot = TRUE,
    group.level.order = c("Control_HIHG", "Control_HIFFA", "Control_LI",
                          "PCOS_HIHG", "PCOS_HIFFA", "PCOS_LI"))
lapply(names(plots.GOI), function(gene.x) {
  ggsave2(plot = plots.GOI[[gene.x]],
          filename = paste0(DEG.dir, gene.x),
          dpi = 700, width = 6, height = 5)
})

### Gene-of-interest counts - Boxplots - ONLY HIHG ###
plots.GOI.box = boxplotCounts.gene(dds.x = dds,
    gene.vec = GOI.vec,
    group.x = "Group",
    group.y = "Patient",
    group.color.vec = paired.color.vec[5:6],
    sample.color.vec = sample.color.vec,
    group.level.order = c("Control_HIHG", "PCOS_HIHG"))
lapply(names(plots.GOI.box), function(gene.x) {
  ggsave2(plot = plots.GOI.box[[gene.x]],
          filename = paste0(DEG.dir, "Only_HIHG_", gene.x),
          dpi = 700, width = 4, height = 5)
})

### Gene-of-interest counts - Boxplots - HIHG + FFA ###
plots.GOI.box = boxplotCounts.gene(dds.x = dds,
    gene.vec = GOI.vec,
    group.x = "Group",
    group.y = "Patient",
    group.color.vec = paired.color.vec[c(5, 6, 3, 4)],
    sample.color.vec = sample.color.vec,
    group.level.order = c("Control_HIHG", "PCOS_HIHG",
                          "Control_HIFFA", "PCOS_HIFFA"))
lapply(names(plots.GOI.box), function(gene.x) {
  ggsave2(plot = plots.GOI.box[[gene.x]],
          filename = paste0(DEG.dir, "HIHG_FFA_", gene.x),
          dpi = 700, width = 4, height = 5)
})

# Transformed subsets for the DEG heatmaps
res_Treatment_1.trans = dds.trans[, colData(dds.trans)$Group %in% c(Case_Treatment_1, Ctrl_Treatment_1)]
res_Treatment_2.trans = dds.trans[, colData(dds.trans)$Group %in% c(Case_Treatment_2, Ctrl_Treatment_2)]
res_Treatment_3.trans = dds.trans[, colData(dds.trans)$Group %in% c(Case_Treatment_3, Ctrl_Treatment_3)]

# All-sample subsets: used for treatment-trajectory heatmaps
res_Case.trans = dds.trans[, colData(dds.trans)$Condition == Case.name]
res_Control.trans = dds.trans[, colData(dds.trans)$Condition == Control.name]

res.trans.list = list(res_Treatment_1.trans,
    res_Treatment_2.trans,
    res_Treatment_3.trans,
    res_Case.trans,
    res_Control.trans)
names(res.trans.list) = c(paste0(Case.name, "_", Control.name, "_", Treatment_1),
    paste0(Case.name, "_", Control.name, "_", Treatment_2),
    paste0(Case.name, "_", Control.name, "_", Treatment_3),
    paste0(Case.name, "_", Treatment_1, "_", Treatment_2, "_", Treatment_3),
    paste0(Control.name, "_", Treatment_1, "_", Treatment_2, "_", Treatment_3))
print(names(res.trans.list))

### Extract results with and without LFC shrinkage ###
res.list.raw_shrunk = DESeq2.results.extractor(dds.x = dds,
                                               contrast.list.x = contrast.list,
                                               shrink.x = "normal",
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

  volcano.sig = volcano.DEG.color.vec[i]

  res.FDR.list[[names(res.list[i])]] = Output.DE$AdjP_Significant
  res.Pval.list[[names(res.list[i])]] = Output.DE$Pval_Significant

  print(paste0("Pval < ", p.value.cutoff, ": ", nrow(Output.DE$Pval_Significant), " DEGs"))
  print(paste0("FDR  < ", p.adj.cutoff, ": ", nrow(Output.DE$AdjP_Significant), " DEGs"))

  # Pval significant: volcano + heatmap
  top.DEG.pval = head(Output.DE$Pval_Significant$GeneName[order(abs(Output.DE$Pval_Significant$log2FoldChange), decreasing = TRUE)], 10)

  Do.VolcanoPlot(x.df = res.list[[i]], x.name = names(res.list[i]),
                 p_value.type = "pvalue", label.genes = top.DEG.pval,
                 p.cutoff.x = p.value.cutoff,
                 legend.color = c("#B1B4C7", "#787B89", "#363841", volcano.sig))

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
                 legend.color = c("#B1B4C7", "#787B89", "#363841", volcano.sig))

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

## TREATMENT CORRECTION / OVERLAP
if (Do.overlap == TRUE) {

  # PCOS-specific, shared, and Control-specific DEGs

  comparisons = list(list(pcos.idx = 4, ctrl.idx = 7, t2 = Treatment_2, t1 = Treatment_1),
      list(pcos.idx = 5, ctrl.idx = 8, t2 = Treatment_3, t1 = Treatment_1),
      list(pcos.idx = 6, ctrl.idx = 9, t2 = Treatment_3, t1 = Treatment_2))

  for (comp in comparisons) {

    pcos.genes = res.FDR.list[[comp$pcos.idx]]$GeneName
    ctrl.genes = res.FDR.list[[comp$ctrl.idx]]$GeneName

    comp.label = paste0(comp$t2, "_vs_", comp$t1)

    # PCOS-specific (not in Control)
    assign(paste0("PCOS_", comp.label, "_specific"),
           res.FDR.list[[comp$pcos.idx]][!(pcos.genes %in% ctrl.genes), ])

    # Shared (in both PCOS and Control)
    assign(paste0("shared_", comp.label),
           res.FDR.list[[comp$pcos.idx]][(pcos.genes %in% ctrl.genes), ])

    # Control-specific (not in PCOS)
    assign(paste0("Control_", comp.label, "_specific"),
           res.FDR.list[[comp$ctrl.idx]][!(ctrl.genes %in% pcos.genes), ])
  }

  corr.names = c(paste0(Case.name, "_", Treatment_2, "_vs_", Treatment_1, "_specific_FDR"), # PCOS-specific
      paste0(Case.name, "_", Treatment_3, "_vs_", Treatment_1, "_specific_FDR"),
      paste0(Case.name, "_", Treatment_3, "_vs_", Treatment_2, "_specific_FDR"),
      paste0("Shared_", Treatment_2, "_vs_", Treatment_1, "_FDR"), # Shared
      paste0("Shared_", Treatment_3, "_vs_", Treatment_1, "_FDR"),
      paste0("Shared_", Treatment_3, "_vs_", Treatment_2, "_FDR"),
      paste0(Control.name, "_", Treatment_2, "_vs_", Treatment_1, "_specific_FDR"), # Control-specific
      paste0(Control.name, "_", Treatment_3, "_vs_", Treatment_1, "_specific_FDR"),
      paste0(Control.name, "_", Treatment_3, "_vs_", Treatment_2, "_specific_FDR"))

  res.FDR.list[corr.names[1]] = list(get(paste0("PCOS_", Treatment_2, "_vs_", Treatment_1, "_specific")))
  res.FDR.list[corr.names[2]] = list(get(paste0("PCOS_", Treatment_3, "_vs_", Treatment_1, "_specific")))
  res.FDR.list[corr.names[3]] = list(get(paste0("PCOS_", Treatment_3, "_vs_", Treatment_2, "_specific")))
  res.FDR.list[corr.names[4]] = list(get(paste0("shared_", Treatment_2, "_vs_", Treatment_1)))
  res.FDR.list[corr.names[5]] = list(get(paste0("shared_", Treatment_3, "_vs_", Treatment_1)))
  res.FDR.list[corr.names[6]] = list(get(paste0("shared_", Treatment_3, "_vs_", Treatment_2)))
  res.FDR.list[corr.names[7]] = list(get(paste0("Control_", Treatment_2, "_vs_", Treatment_1, "_specific")))
  res.FDR.list[corr.names[8]] = list(get(paste0("Control_", Treatment_3, "_vs_", Treatment_1, "_specific")))
  res.FDR.list[corr.names[9]] = list(get(paste0("Control_", Treatment_3, "_vs_", Treatment_2, "_specific")))

  # Save all tables to workbook
  wb.corr = openxlsx::createWorkbook()
  for (cname in corr.names) {
    Add.Styled.Sheet(wb.corr, substr(cname, 1, 31), res.FDR.list[[cname]])
  }
  openxlsx::saveWorkbook(wb.corr,
                         file = paste0(DEG.dir, "Corrected_Overlap_DEG_FDR_tables.xlsx"),
                         overwrite = TRUE)

  # Heatmaps: PCOS-specific
  for (j in 1:3) {
    Do.Heatmap.fun(trans.df = res.trans.list[[4]], x.name = corr.names[j],
                   DEG.df = res.FDR.list[[corr.names[j]]],
                   reorder.col = TRUE, set_gaps_cols = NULL,
                   set.rownames = TRUE, hierarchical.clustering = TRUE,
                   order.samples = timepoint.order.group)
  }

  # Heatmaps: shared
  for (j in 4:6) {
    Do.Heatmap.fun(trans.df = dds.trans, x.name = corr.names[j],
                   DEG.df = res.FDR.list[[corr.names[j]]],
                   reorder.col = TRUE, set_gaps_cols = gap.condition,
                   set.rownames = TRUE, hierarchical.clustering = TRUE)
  }

  # Heatmaps: Control-specific
  for (j in 7:9) {
    Do.Heatmap.fun(trans.df = res.trans.list[[5]], x.name = corr.names[j],
                   DEG.df = res.FDR.list[[corr.names[j]]],
                   reorder.col = TRUE, set_gaps_cols = NULL,
                   set.rownames = TRUE, hierarchical.clustering = TRUE,
                   order.samples = timepoint.order.group)
  }

  # PCOS vs Control log2FC compared between media (contrasts found by name)
  cond.idx = setNames(match(paste0(Case.name, "_", Control.name, "_",
                                   c(Treatment_1, Treatment_2, Treatment_3)),
                            names(res.list)),
                      c(Treatment_1, Treatment_2, Treatment_3))
  stopifnot(!anyNA(cond.idx))

  media.pairs = list(c(Treatment_1, Treatment_3), # LI (x) vs HIHG (y)
      c(Treatment_1, Treatment_2), # LI (x) vs HIFFA (y)
      c(Treatment_2, Treatment_3)) # HIFFA (x) vs HIHG (y)

  scatter.dir = Make.dir(paste0(DEG.dir, "Shared_DEG_scatter"))

  shared.scatter.list = list()
  shared.scatter.stats = list()

  for (pair in media.pairs) {
    for (p.type in c("padj", "pvalue")) {

      sc = Plot.Shared.DEG.Scatter(df.A = res.list[[cond.idx[pair[1]]]],
          df.B = res.list[[cond.idx[pair[2]]]],
          name.A = pair[1],
          name.B = pair[2],
          p.col = p.type,
          lfc.label.x = paste0("log2FC (", Case.name, "/", Control.name, ")"),
          label.top.n = 30,
          out.dir.x = scatter.dir)

      key = paste0(ifelse(p.type == "padj", "FDR", "Pval"), "_", pair[1], "_vs_", pair[2])
      shared.scatter.list[[key]] = sc
      shared.scatter.stats[[key]] = sc$stats
    }
  }

  # Save merged tables + summary stats
  wb.sc = openxlsx::createWorkbook()
  Add.Styled.Sheet(wb.sc, "Summary_stats", do.call(rbind, shared.scatter.stats))
  for (nm in names(shared.scatter.list)) {
    Add.Styled.Sheet(wb.sc, nm, shared.scatter.list[[nm]]$merged)
  }
  openxlsx::saveWorkbook(wb.sc,
                         file = paste0(scatter.dir, "Shared_DEG_scatter_tables.xlsx"),
                         overwrite = TRUE)

  # Venn diagrams
  Venn.list = list()
  for (comp in comparisons) {
    comp.label = paste0(comp$t2, "_vs_", comp$t1)

    for (use.adj in c(TRUE, FALSE)) {
      p.tag = ifelse(use.adj, "FDR", "Pval")

      Venn.list[[paste0("Venn_", comp.label, "_", p.tag)]] = Create.DEG.Venn(res.list = res.list,
          comparison.names = c(names(res.list)[comp$ctrl.idx], names(res.list)[comp$pcos.idx]),
          output.name = paste0("Venn_", comp.label),
          use.padj = use.adj,
          p.threshold = if (use.adj) p.adj.cutoff else p.value.cutoff,
          log2FC.threshold = log2FC.cutoff,
          Venn.color = c("#F2DEC4", "#8AA9D6"))
    }
  }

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
                   custom.col.scale = c("#8AA9D6", "#F7F0E2"),
                   custom.gradient.scale = c("#8AA9D6", "#F7F0E2", "#ED7374"))
})
names(GO.enrichment.Pval.list) = names(res.Pval.list)

GO.enrichment.FDR.list = lapply(seq_along(res.FDR.list), function(i) {
  Do.GO_enrichment(DEG.df = res.FDR.list[[i]],
                   x.name = paste0("FDR_", names(res.FDR.list)[i]),
                   universe.x = universe.symbols,
                   count.cutoff = gene_count.GO,
                   custom.col.scale = c("#8AA9D6", "#F7F0E2"),
                   custom.gradient.scale = c("#8AA9D6", "#F7F0E2", "#ED7374"))
})
names(GO.enrichment.FDR.list) = names(res.FDR.list)

## CLINICAL CORRELATION
clin.table = read.xlsx(xlsxFile = clinical.table.path, rowNames = FALSE)

clin.value.cols = setdiff(colnames(clin.table), c("Patient", "Group"))

coldata$Patient = as.character(coldata$Patient)
clin.table$Patient = as.character(clin.table$Patient)

Correlation.results = list()
Correlation.summary = list()

for (treatment.x in c(Treatment_1, Treatment_2, Treatment_3)) {

  print(paste0("=== Building Clin.df for treatment: ", treatment.x, " ==="))

  # Clinical table for the samples of this treatment
  coldata.trt = coldata[coldata$Treatment == treatment.x, c("Sample_ID", "Patient", "Condition")]

  Clin.df.trt = merge(coldata.trt, clin.table[, c("Patient", clin.value.cols)],
                      by = "Patient", all.x = TRUE)
  Clin.df.trt$Group = as.character(Clin.df.trt$Condition)
  Clin.df.trt = Clin.df.trt[, c("Sample_ID", "Group", clin.value.cols)]

  missing.clin = sum(is.na(Clin.df.trt[[clin.value.cols[1]]]))
  if (missing.clin > 0) {
    warning(paste0(treatment.x, ": ", missing.clin,
                   " sample(s) had no matching Patient in clin.table — check the Patient key."))
  }

  print(table(Clin.df.trt$Group))

  x.name.x = paste0(Case.name, "_", Control.name, "_", treatment.x) # e.g. "PCOS_Control_LI"

  DEG.df.x = res.Pval.list[[x.name.x]]

  if (is.null(DEG.df.x) || nrow(DEG.df.x) == 0) {
    message(paste0(treatment.x, ": no DEGs — skipping correlation."))
    next
  }

  corr.out = Do.Clinical_Correlation(dds.x = dds,
      gene.universe = "DEG",
      DEG.df = DEG.df.x,
      x.name = x.name.x,
      Clin.df = Clin.df.trt,
      Sample_ID.col = "Sample_ID",
      Group.col = "Group",
      gene.col = "GeneName",
      Case.name = Case.name,
      Control.name = Control.name,
      corr.method = "spearman",
      corr.cutoff = Correlation.corr.cutoff,
      p.cutoff.x = Correlation.p.cutoff,
      p.cutoff.type = Correlation.p.cutoff.type,
      check.outliers = Run.LeaveOneOut,
      loo.fragile.threshold = Correlation.loo.cutoff,
      require.group.rho = Correlation.require.group.rho,
      group.rho.cutoff = Correlation.group.rho.cutoff,
      group.na.action = Correlation.group.na.action,
      Group.colors = c("#F2DEC4", "#8AA9D6"))

  Correlation.results[[x.name.x]] = corr.out

  Correlation.summary[[x.name.x]] = data.frame(Treatment = treatment.x,
      DEG_level = "Pval",
      N_DEGs_tested = length(unique(DEG.df.x$GeneName)),
      N_donors = nrow(Clin.df.trt),
      N_tests = nrow(corr.out$Significance_Tests),
      N_sig_pooled = nrow(corr.out$Significant_Before_Group_Filter),
      N_sig = nrow(corr.out$Significant),
      N_plotted = nrow(corr.out$Plot_Candidates),
      N_LOO_Fragile = if (!is.null(corr.out$Outlier_Diagnostics)) sum(corr.out$Outlier_Diagnostics$LOO_Fragile, na.rm = TRUE) else NA_integer_)
}

# Combined overview across all treatments
Correlation.summary.df = bind_rows(Correlation.summary)
print(Correlation.summary.df)
write.xlsx(Correlation.summary.df,
           file = paste0(Correlation.dir, "Correlation_summary_all_treatments.xlsx"))

# Combined table of every FDR-significant hit across all treatments
Correlation.significant.all = bind_rows(lapply(names(Correlation.results), function(nm) {
  df = Correlation.results[[nm]]$Significant
  if (is.null(df) || nrow(df) == 0) return(NULL)
  df$Run = nm
  df
}))
write.xlsx(Correlation.significant.all,
           file = paste0(Correlation.dir, "Correlation_significant_all_treatments.xlsx"))

# All tests run, significant or not (for the all-values heatmaps)
Correlation.full.all = bind_rows(lapply(names(Correlation.results), function(nm) {
  df = Correlation.results[[nm]]$Significance_Tests
  if (is.null(df) || nrow(df) == 0) return(NULL)
  df$Run = nm
  df
}))

Supplementary.df = Export.Supplementary_Table(Sig.df = Correlation.significant.all,
    run.col = "Run",
    strip.prefix = paste0("^", Case.name, "_", Control.name, "_"), # "PCOS_Control_HIHG" -> "HIHG"
    x.name = "All_Treatments",
    out.dir = Correlation.dir)

# All clinical variables
Correlation.heatmap = Plot.Correlation.Heatmap(Sig.df = Correlation.significant.all,
    row.col = "Run",
    col.col = "Measurement",
    all.rows = names(Correlation.results),
    all.cols = clin.value.cols,
    row.order = names(Correlation.results),
    x.name = "All_Treatments",
    out.dir = Correlation.dir)

# Only clinical variables with a significant hit
Correlation.heatmap.active = Plot.Correlation.Heatmap(Sig.df = Correlation.significant.all,
    row.col = "Run",
    col.col = "Measurement",
    all.rows = names(Correlation.results),
    row.order = names(Correlation.results),
    x.name = "All_Treatments_ActiveOnly",
    out.dir = Correlation.dir)

# Gene x clinical-variable heatmap of rho per medium
GeneClinical.heatmaps = list()
for (treatment.x in c(Treatment_1, Treatment_2, Treatment_3)) {
  GeneClinical.heatmaps[[treatment.x]] = Plot.Gene_Clinical.Heatmap(Sig.df = Correlation.significant.all,
      Full.df = Correlation.full.all,
      media.x = treatment.x,
      x.name = treatment.x,
      out.dir = Correlation.dir)
}
