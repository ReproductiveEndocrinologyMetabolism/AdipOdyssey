# 2D_3D_Method_Comparison_DESeq2.R
# 2D vs 3D culture: QC by Method, gene plots, adipogenic score and comparison of the PCOS vs Control
# DEG tables. Note: 2D and 3D come from different donors, so Method is confounded with donor.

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
library("dendextend") # coloured dendrogram tips (Method)
library("vegan") # adonis2() PERMANOVA on the distance matrix
library("ggrepel") # non-overlapping gene labels on the DEG-comparison scatters
library("corrplot") # circle-style correlation matrix (DEG-comparison section)
show_col(pal_npg("nrc")(6))

# Source AdipoOdyssey tools
source("../../bin/AdipoOdyssey_tools.R")

######### Input paths ##########
# 3D and 2D count matrices and barcode tables, merged with Merge.CTS()
count.matrix.path = c("", # 3D spheroid zUMIs count matrix (.dgecounts.rds)
    "") # 2D adipogenesis zUMIs count matrix (.dgecounts.rds)
barcode.table.path = c("", # 3D zUMIs barcode table, barcode -> Sample_ID (.tsv)
    "") # 2D zUMIs barcode table, barcode -> Sample_ID (.tsv)
experimental.design.path = "" # Merged 2D and 3D experimental design (.xlsx)

# PCOS vs Control DEG workbooks (2_DEG/<contrast>_DE_results.xlsx) written by the single-Method pipelines
DEG.table.paths = c("", # 2D PCOS_Control_D12_DE_results.xlsx
    "", # 3D PCOS_Control_HIHG_DE_results.xlsx
    "", # 3D PCOS_Control_HIFFA_DE_results.xlsx
    "") # 3D PCOS_Control_LI_DE_results.xlsx

######### Variable section ##########
# Culture Method
Method.3D = "3D"
Method.2D = "2D"
method.order = c(Method.3D, Method.2D)
# Conditions
Control.name = "Control"
Case.name = "PCOS"
condition.order = c(Control.name, Case.name)
# 3D treatment and 2D day (different variables, kept apart)
Treatment_1 = "LI" # 3D only
Treatment_2 = "HIFFA" # 3D only
Treatment_3 = "HIHG" # 3D only; also the ONLY treatment condition run in 2D
treatment.order = c(Treatment_1, Treatment_2, Treatment_3)
Day_1 = "D0" # 2D only
Day_2 = "D6" # 2D only
Day_3 = "D12" # 2D only
day.order = c(Day_1, Day_2, Day_3)
# Statistical thresholds
p.value.cutoff = 0.05
p.adj.cutoff = 0.05
padj.value.GO = 0.05
q.value.GO = 0.2
gene_count.GO = 2
log2FC.cutoff = 0.5
# Gene ID conversion
Ensembl_to_GeneSymbol = TRUE
Ensembl.species = "Human"
# Filtering flags
Remove.ncRNA = TRUE
keep.introns = FALSE
Remove.rRNA.mtRNA = TRUE
Remove.low.counts = TRUE
low.count.limit = 5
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
# Model formulas
Walds.design = ~ mito.percentage.scaled + Group
# Pooled Wald model: Method_Day, PCOS and Control together
Walds.design.pooled = ~ mito.percentage.scaled + Method_Day
# Contrast factor
contrast.factor = "Group"
# Colours
group.color.vec.3D = setNames(c("#606C9E", "#7883BA", "#8AA9D6", # Control: LI, HIFFA, HIHG
                                "#606C9E", "#7883BA", "#8AA9D6"), # PCOS: LI, HIFFA, HIHG
    c(paste0(Method.3D, "_", Control.name, "_", treatment.order),
      paste0(Method.3D, "_", Case.name, "_", treatment.order)))
group.color.vec.2D = setNames(c("#B280B2", "#9270A5", "#755A91", # Control: D0, D6, D12
                                "#B280B2", "#9270A5", "#755A91"), # PCOS: D0, D6, D12
    c(paste0(Method.2D, "_", Control.name, "_", day.order),
      paste0(Method.2D, "_", Case.name, "_", day.order)))
paired.color.vec.3D = c("#F7F0E2", "#606C9E", # LI
                        "#F2C5A7", "#7883BA", # HIFFA
                        "#F2DEC4", "#8AA9D6") # HIHG
paired.color.vec.2D = c("#F7F0E2", "#F2C5A7", "#F2DEC4", # Control D0/D6/D12
                        "#B280B2", "#9270A5", "#755A91") # PCOS D0/D6/D12
method.color.vec = c("3D" = "#606C9E", "2D" = "#9270A5")
sample.color.vec = c("#EDA840", "#F2C59F", "#F2DEC4", "#F7F0E2", "#F7E0D2",
    "#CADAE8", "#AAC4E2", "#8AA9D6", "#7883BA", "#60599E",
    "#755A91", "#B280B2", "#ED7374", "#E26953", "#9270A5",
    "#E7A3C4", "#CC85B1", "#D96C6C", "#F5B78E", "#F0DAB1",
    "#8FBFA6", "#5E9E82")
# Genes of interest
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
    "LHCGR", "FSHR") # LH/FSH receptor

### DANGER ZONE - samples to exclude ###
# Exclusions from the single-Method pipelines
remove.samples = c("PCOS_HIFFA1", "Control_HIHG9") # 3D exclusions (Sample_IDs)
remove.patients = 19 # 2D exclusions (Patient IDs, all samples of the patient)
#########################################
# Run identifier
run.metrics = paste0(format(Sys.Date(), "%y%m%d"),
                     "_2D_3D_MethodComparison",
                     "_AdjP_", p.adj.cutoff,
                     "_Pval_", p.value.cutoff,
                     "_Log2FC_", log2FC.cutoff)
run.metrics

########## END OF VARIABLE SETTING ##########

## OUTPUT FOLDERS
base.dir = paste0("Output_", run.metrics, "/")
QC.dir = Make.dir(paste0(base.dir, "1_QC"))
DEG.dir = Make.dir(paste0(base.dir, "2_DEG"))
GO.dir = Make.dir(paste0(base.dir, "3_GO"))
KEGG.dir = Make.dir(paste0(base.dir, "4_KEGG"))
Reactome.dir = Make.dir(paste0(base.dir, "5_Reactome"))
Overlap.dir = Make.dir(paste0(base.dir, "6_Overlap"))
Publication_main.dir = Make.dir(paste0(base.dir, "Publication_main.dir"))
print(paste("Output root:", base.dir))

## DATA LOADING
### Read + merge both count matrices ###
print("Merging 3D and 2D count matrices")
cts.output = Merge.CTS(input.count.matrix.list = count.matrix.path,
                       input.barcode.table.list = barcode.table.path,
                       countsTabMatrix = countsTabMatrix.input,
                       countsSalmonTxi = countsSalmonTxi.input,
                       zUMI = zUMI.input)
cts = cts.output$cts
LibSize.prefiltering = cts.output$LibSize.prefiltering
head(cts)
print(paste("Merged count matrix:", ncol(cts), "samples x", nrow(cts), "genes"))
### Mitochondrial QC ###
mtDNA.QC = Calculate.mtDNA(cts.x = cts, species.ref = Ensembl.species)
ggsave2(plot = mtDNA.QC[[2]], filename = paste0(QC.dir, "mtDNA_percentage.pdf"),
        width = 11, height = 5, dpi = 700)
mtDNA.QC[[2]]

### Experimental design ###
coldata = read.xlsx(xlsxFile = experimental.design.path, rowNames = TRUE)
coldata$Sample_ID = rownames(coldata)
# Clean Method, Condition and TreatmentOrDay from Group
coldata$Condition = ifelse(grepl("PCOS", coldata$Group), Case.name, Control.name)
coldata$TreatmentOrDay = sub(paste0("^(", Method.2D, "|", Method.3D, ")_(",
                                    Case.name, "|", Control.name, ")_"),
                             "", coldata$Group)
# Plot.Spearman.Correlation() needs columns named Condition and Treatment
coldata$Treatment = as.character(coldata$Method)
# Check the TreatmentOrDay values per Method
message("TreatmentOrDay values by Method:")
print(table(coldata$Method, coldata$TreatmentOrDay))
# Add mtDNA stats to coldata (matched by key, row order kept)
coldata$mito.percentage = mtDNA.QC[[1]]$mito.percentage[match(coldata$Sample_ID, mtDNA.QC[[1]]$sample)]
coldata$mito.percentage.scaled = scale(coldata$mito.percentage)[, 1]
# Confirm zero donor overlap between Methods
overlap.patients = intersect(coldata$Patient[coldata$Method == Method.3D],
                             coldata$Patient[coldata$Method == Method.2D])
message(length(overlap.patients),
        " patient(s) shared between 2D and 3D (expect 0 — donors are disjoint)")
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
# Group order on the x-axis
treatment.order.plot = rev(treatment.order) # HIHG, HIFFA, LI
group.levels.full = c(paste0(Method.2D, "_", Control.name, "_", day.order),
    paste0(Method.2D, "_", Case.name, "_", day.order),
    paste0(Method.3D, "_", Control.name, "_", treatment.order.plot),
    paste0(Method.3D, "_", Case.name, "_", treatment.order.plot))
group.levels = group.levels.full[group.levels.full %in% unique(coldata$Group)]
print(group.levels)
# Method_Day: PCOS and Control pooled, for the Method contrasts
coldata$Method_Day = ifelse(coldata$Method == Method.3D,
                            paste0(Method.3D, "_", Treatment_3),
                            paste0(Method.2D, "_", coldata$TreatmentOrDay))
method_day.levels = c(paste0(Method.3D, "_", Treatment_3),
                      paste0(Method.2D, "_", day.order))
# Sample order for heatmaps: Method, Condition, treatment or day, Patient
timepoint.order.group = coldata %>%
  mutate(Method = factor(Method, levels = method.order),
         Condition = factor(Condition, levels = condition.order)) %>%
  arrange(Method, Condition,
          factor(TreatmentOrDay, levels = c(treatment.order, day.order)),
          Patient) %>%
  pull(Sample_ID) %>%
  as.character()
n.3D = sum(coldata$Method == Method.3D)
gap.method = n.3D # column gap for heatmaps ordered by timepoint.order.group
# Set factors
coldata$Patient = factor(coldata$Patient)
coldata$Method = factor(coldata$Method, levels = method.order)
coldata$Group = factor(coldata$Group, levels = group.levels)
coldata$Condition = factor(coldata$Condition, levels = condition.order)
coldata$Method_Day = factor(coldata$Method_Day, levels = method_day.levels)
message("Sample counts per Method x Condition x TreatmentOrDay:")
print(table(coldata$Method, coldata$Condition, coldata$TreatmentOrDay))
# Patient colour vector of exact length for boxplotCounts.gene()
get.patient.color.vec = function(groups.x, coldata.x = coldata, base.colors = sample.color.vec) {
  patients.present = sort(unique(as.character(coldata.x$Patient[coldata.x$Group %in% groups.x])))
  rep_len(base.colors, length(patients.present))
}

## DESEQ2 DDS OBJECT - WALD'S TEST
dds = Generate.DDS(cts.x = cts, coldata.x = coldata,
                   dds.design = Walds.design, countsSalmonTxi = countsSalmonTxi.input)
dds
### QC before filtering ###
LibSize.prefiltering = Plot.Total_counts(dds.x = dds)
ggsave2(plot = LibSize.prefiltering[[2]],
        filename = paste0(QC.dir, "Prefiltering_LibSize.pdf"), width = 11, height = 5, dpi = 700)
coldata$Library.Size.prefiltering = LibSize.prefiltering[[1]]$LibrarySize[match(coldata$Sample_ID, LibSize.prefiltering[[1]]$Sample)]
Pre_filtering.Gene_counts = Plot.Mean_Gene_Count(dds.x = dds, dashed.line = low.count.limit)
ggsave2(plot = Pre_filtering.Gene_counts[["Log2.plot"]],
        filename = paste0(QC.dir, "Prefiltering_Gene_Count_Log2.pdf"), width = 6, height = 5, dpi = 700)
### Gene ID conversion ###
print(paste("Pre conversion:", nrow(dds), "Ensembl IDs"))
dds = DDS.Ensembl.converter(dds.x = dds,
                            convert.Ensembl.GeneSymbol = Ensembl_to_GeneSymbol,
                            zUMI.genename.table = NULL,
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
  dds = Keep.highest.duplicate.gene(dds.x = dds)
  print(paste("Post deduplication:", nrow(dds), "gene symbols"))
} else if (make.unique.duplicates && !keep.highest.duplicate) {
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
        filename = paste0(QC.dir, "Postfiltering_LibSize.pdf"), width = 11, height = 5, dpi = 700)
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

## QC - 2D VS 3D
### PCA - coloured by Method, shaped by Condition ###
PCA.data.method = plotPCA(dds.trans, intgroup = c("Method", "Condition"),
                          returnData = TRUE, ntop = 500)
percentVar.method = round(100 * attr(PCA.data.method, "percentVar"))
p.PCA.Method = ggplot(PCA.data.method, aes(x = PC1, y = PC2,
                                           colour = Method, shape = Condition)) +
  geom_point(size = 3.5, stroke = 1.2, alpha = 0.9) +
  scale_colour_manual(values = method.color.vec) +
  xlab(paste0("PC1: ", percentVar.method[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar.method[2], "% variance")) +
  coord_fixed() +
  labs(title = "PCA — 2D vs 3D culture (top 500 variable genes)") +
  theme_cowplot()
ggsave2(plot = p.PCA.Method,
        filename = paste0(QC.dir, "PCA_Method_top500.pdf"), width = 7.5, height = 6, dpi = 700)
### PCA - all 12 Groups (existing Plot.PCA helper, Method-blocked colour vec) ###
# Group colours in plot order
group.color.vec.all = c(group.color.vec.2D, group.color.vec.3D)[group.levels]
PCA.data = plotPCA(dds.trans, intgroup = "Group", returnData = TRUE, ntop = 500)
percentVar = round(100 * attr(PCA.data, "percentVar"))
PCA.Group = Plot.PCA(PCA.x = PCA.data,
                     percent.x = percentVar,
                     PCn = 500,
                     trans.x = trans.method,
                     custom.group.col.vec = group.color.vec.all,
                     custom.sample.col.vec = sample.color.vec,
                     draw.ellipse = FALSE)
for (plot.name in names(PCA.Group)) {
  ggsave2(plot = PCA.Group[[plot.name]],
          filename = paste0(QC.dir, plot.name), width = 7, height = 6, dpi = 700)
}
### Euclidean distance heatmap - annotated by Method + Condition ###
Euclidean.Distance.Group = plot.Euclidean.distances(dds.x = dds.trans, var.x = "Group")
Euclidean.Distance.Method = plot.Euclidean.distances(dds.x = dds.trans, var.x = "Method")
ggsave2(plot = Euclidean.Distance.Group,
        filename = paste0(QC.dir, "Euclidean_distance_Groups_", trans.method, ".pdf"),
        width = 9, height = 8, dpi = 700)
ggsave2(plot = Euclidean.Distance.Method,
        filename = paste0(QC.dir, "Euclidean_distance_Method_", trans.method, ".pdf"),
        width = 9, height = 8, dpi = 700)
### Hierarchical clustering dendrogram - tips coloured by Method ###
# This is the explicit "does 2D cluster apart from 3D" check.
sample.dist = dist(t(assay(dds.trans)))
sample.labels = coldata$Merged_Sample_ID[match(labels(sample.dist), coldata$Sample_ID)]
if (is.null(sample.labels) || any(is.na(sample.labels))) sample.labels = labels(sample.dist)
attr(sample.dist, "Labels") = sample.labels
hc = hclust(sample.dist, method = "average")
dend = as.dendrogram(hc)
method.by.label = setNames(as.character(coldata$Method), coldata$Merged_Sample_ID)
if (any(is.na(method.by.label[labels(dend)]))) {
  # fall back to Sample_ID keyed lookup if Merged_Sample_ID wasn't usable
  method.by.label = setNames(as.character(coldata$Method), coldata$Sample_ID)
}
labels_colors(dend) = method.color.vec[method.by.label[labels(dend)]]
dend = set(dend, "labels_cex", 0.55)
pdf(paste0(QC.dir, "Hierarchical_clustering_dendrogram_Method_", trans.method, ".pdf"),
    width = 14, height = 7)
par(mar = c(10, 4, 3, 1))
plot(dend, main = paste0("Hierarchical clustering (", trans.method,
                         ") — tip colour = culture Method"))
legend("topright", legend = names(method.color.vec), fill = method.color.vec, border = NA, bty = "n")
dev.off()
### Spearman sample-sample correlation - annotated with Method + Condition ###
corr.all = Plot.Spearman.Correlation(dds.trans.x = dds.trans,
    coldata.x = coldata,
    gene.set = "all",
    group.color.vec.x = group.color.vec.all,
    condition.color = c(Control = "#E8956D", PCOS = "#4e7b97"),
    treatment.color = method.color.vec,
    order.samples.x = timepoint.order.group,
    out.dir = QC.dir,
    file.suffix = paste0("Method_", trans.method))
message("Spearman r range (all genes): ",
        round(min(corr.all$corr.matrix[lower.tri(corr.all$corr.matrix)]), 4), " – ",
        round(max(corr.all$corr.matrix[lower.tri(corr.all$corr.matrix)]), 4))
corr.hvg = Plot.Spearman.Correlation(dds.trans.x = dds.trans,
    coldata.x = coldata,
    gene.set = "hvg",
    n.hvg = 1000,
    group.color.vec.x = group.color.vec.all,
    condition.color = c(Control = "#E8956D", PCOS = "#4e7b97"),
    treatment.color = method.color.vec,
    order.samples.x = timepoint.order.group,
    out.dir = QC.dir,
    file.suffix = paste0("Method_", trans.method))
### Variance partitioning - how much variance is Method vs Condition? ###
variance.res = Do.Variance_Partition(dds.x = dds,
                                     coldata.x = coldata,
                                     formula.x = ~ Method + Condition + mito.percentage +
                                     Library.Size.postfiltering)
variance.res[[3]]
ggsave2(plot = variance.res[[3]],
        filename = paste0(QC.dir, "Variance_Partition_Method_Condition.pdf"),
        width = 8, height = 6, dpi = 700)

## WALD'S DIFFERENTIAL EXPRESSION
dds = DESeq(dds)
resultsNames(dds)
### Gene-of-interest counts - ACROSS ALL 12 GROUPS, BOTH METHODS ###
# One panel per gene across all 12 groups
group.level.order.all = group.levels
plots.GOI = plotCounts.gene(dds.x = dds,
    gene.vec = GOI.vec,
    group.x = "Group",
    group.y = "Patient",
    sample.color.vec = sample.color.vec,
    group.color.vec = group.color.vec.all[group.level.order.all],
    show.boxplot = TRUE,
    group.level.order = group.level.order.all)
lapply(names(plots.GOI), function(gene.x) {
  ggsave2(plot = plots.GOI[[gene.x]],
          filename = paste0(DEG.dir, "AllGroups_", gene.x),
          dpi = 700, width = 10, height = 5)
})
plots.GOI.box = boxplotCounts.gene(dds.x = dds,
    gene.vec = GOI.vec,
    group.x = "Group",
    group.y = "Patient",
    group.color.vec = group.color.vec.all[group.level.order.all],
    sample.color.vec = get.patient.color.vec(group.level.order.all),
    group.level.order = group.level.order.all)
lapply(names(plots.GOI.box), function(gene.x) {
  ggsave2(plot = plots.GOI.box[[gene.x]],
          filename = paste0(DEG.dir, "AllGroups_Box_", gene.x),
          dpi = 700, width = 10, height = 5)
})
# Method-matched panel: 2D days and 3D HIHG
method.matched.groups = c(paste0(Method.2D, "_", Control.name, "_", day.order),
    paste0(Method.2D, "_", Case.name, "_", day.order),
    paste0(Method.3D, "_", Control.name, "_", Treatment_3),
    paste0(Method.3D, "_", Case.name, "_", Treatment_3))
plots.GOI.box.matched = boxplotCounts.gene(dds.x = dds,
    gene.vec = GOI.vec,
    group.x = "Group",
    group.y = "Patient",
    group.color.vec = group.color.vec.all[method.matched.groups],
    sample.color.vec = get.patient.color.vec(method.matched.groups),
    group.level.order = method.matched.groups)
lapply(names(plots.GOI.box.matched), function(gene.x) {
  ggsave2(plot = plots.GOI.box.matched[[gene.x]],
          filename = paste0(DEG.dir, "MethodMatched_HIHG_", gene.x),
          dpi = 700, width = 8, height = 5)
})

## ADIPOGENIC MODULE SCORE
# Adipogenic score (Compute.Module_Score) across all 12 groups
Adipo.Score = Compute.Module_Score(dds.trans.x = dds.trans,
    gene.vec = c("PPARG", "CEBPA", "FABP4", "ADIPOQ", "PLIN1", "LPL",
                 "FASN", "ACACA", "DGAT1", "DGAT2", "SLC2A4"),
    score.name = "Adipogenic_Score",
    method = "zscore",
    group.col = "Group",
    group.color.vec = group.color.vec.all[group.level.order.all],
    group.level.order = group.level.order.all,
    group.y = "Patient",
    sample.color.vec = sample.color.vec,
    out.dir = QC.dir)
# Adipo.Score$plot: boxplot per group; $plot.lines: patients joined

### Statistical check - does the adipogenic score differ across groups? ###
# Non-parametric tests (small, unbalanced groups)
Adipo.Score.df = Adipo.Score$score.df

KW.Adipo.Group = kruskal.test(Adipogenic_Score ~ Group, data = Adipo.Score.df)
KW.Adipo.Method = wilcox.test(Adipogenic_Score ~ Method, data = Adipo.Score.df)
KW.Adipo.Condition = wilcox.test(Adipogenic_Score ~ Condition, data = Adipo.Score.df)

message("Adipogenic_Score — Kruskal-Wallis across all Groups: p = ",
        signif(KW.Adipo.Group$p.value, 3))
message("Adipogenic_Score — Wilcoxon, Method (2D vs 3D): p = ",
        signif(KW.Adipo.Method$p.value, 3))
message("Adipogenic_Score — Wilcoxon, Condition (PCOS vs Control): p = ",
        signif(KW.Adipo.Condition$p.value, 3))

Adipo.Pairwise = pairwise.wilcox.test(Adipo.Score.df$Adipogenic_Score,
                                      Adipo.Score.df$Group,
                                      p.adjust.method = "BH")
Adipo.Pairwise.df = as.data.frame(as.table(Adipo.Pairwise$p.value))
colnames(Adipo.Pairwise.df) = c("Group_A", "Group_B", "P_adj")
Adipo.Pairwise.df = Adipo.Pairwise.df[!is.na(Adipo.Pairwise.df$P_adj), ]
Adipo.Pairwise.df = Adipo.Pairwise.df[order(Adipo.Pairwise.df$P_adj), ]

Adipo.Group.summary = Adipo.Score.df %>%
  dplyr::group_by(Group) %>%
  dplyr::summarise(N = dplyr::n(),
                   Mean_Score = mean(Adipogenic_Score),
                   Median_Score = median(Adipogenic_Score),
                   SD_Score = sd(Adipogenic_Score),
                   .groups = "drop")

wb.adipo = openxlsx::createWorkbook()
Add.Styled.Sheet(wb.adipo, "Per_Sample_Score", Adipo.Score.df)
Add.Styled.Sheet(wb.adipo, "Group_Summary", as.data.frame(Adipo.Group.summary))
Add.Styled.Sheet(wb.adipo, "Pairwise_Wilcoxon", Adipo.Pairwise.df)
Add.Styled.Sheet(wb.adipo, "Omnibus_Tests",
                 data.frame(Test = c("Kruskal-Wallis (Group)", "Wilcoxon (Method)", "Wilcoxon (Condition)"),
                            P_value = c(KW.Adipo.Group$p.value, KW.Adipo.Method$p.value, KW.Adipo.Condition$p.value)))
openxlsx::saveWorkbook(wb.adipo,
                       file = paste0(QC.dir, "Adipogenic_Score_Group_Comparison.xlsx"),
                       overwrite = TRUE)


## DEG TABLE COMPARISON - 2D D12 VS EACH 3D MEDIUM
# PCOS vs Control DEG tables of the single-Method pipelines: 2D D12 vs each 3D medium

DEG_Comparison.dir = Make.dir(paste0(base.dir, "7_DEG_Table_Comparison"))

DEG.table.names = c("2D_D12", "3D_HIHG", "3D_HIFFA", "3D_LI")
names(DEG.table.paths) = DEG.table.names

# Colours per DEG table
DEG.compare.color.vec = c("2D_D12" = "#9270A5",
                          "3D_LI" = "#606C9E",
                          "3D_HIFFA" = "#7883BA",
                          "3D_HIHG" = "#8AA9D6")

DEG.tables.raw = setNames(lapply(DEG.table.paths, Read.DEG.table), DEG.table.names)
invisible(lapply(names(DEG.tables.raw), function(nm) {
  message(nm, ": ", nrow(DEG.tables.raw[[nm]]), " genes tested (All_genes sheet)")
}))


## MAIN LOOP - 2D_D12 VS EACH 3D MEDIUM
media.pairs = c("3D_HIHG", "3D_HIFFA", "3D_LI")
p.types = c("pvalue", "padj")
directions = c("all", "up", "down")

Overlap.summary.list = list()
AllGenes.Correlation.list = list()
DEGsOnly.Correlation.list = list()
DEGStatus.Correlation.list = list() # one entry per pair x p-type (DEG-specificity scatter)
DEGsOnly.Table.list = list() # one entry per pair x p-type, for its own sheet
DEGsOnly.Table.combined.list = list() # same, stacked with Medium/P_type columns

for (media.x in media.pairs) {

  df.2D = DEG.tables.raw[["2D_D12"]]
  df.3D = DEG.tables.raw[[media.x]]

  # Background for the hypergeometric test = genes tested in BOTH tables
  background.genes = intersect(df.2D$GeneName, df.3D$GeneName)
  background.n = length(background.genes)

  for (p.col.x in p.types) {

    for (dir.x in directions) {

      p.cutoff.loop.x = if (p.col.x == "padj") p.adj.cutoff else p.value.cutoff
      genes.2D = Get.Sig.Genes(df.2D, p.col = p.col.x, p.cutoff.x = p.cutoff.loop.x, direction = dir.x)
      genes.3D = Get.Sig.Genes(df.3D, p.col = p.col.x, p.cutoff.x = p.cutoff.loop.x, direction = dir.x)

      dir.label = c(all = "All DEGs", up = "Up in PCOS", down = "Down in PCOS")[[dir.x]]
      p.label = ifelse(p.col.x == "padj", paste0("FDR<", p.adj.cutoff), paste0("p<", p.value.cutoff))
      out.name.x = paste0("Venn_2D_D12_vs_", media.x, "_", dir.x, "_", p.col.x)

      if (length(genes.2D) > 0 || length(genes.3D) > 0) {
        Plot.DEG.Venn2(gene.list.x = setNames(list(genes.2D, genes.3D), c("2D_D12", media.x)),
            out.name.x = out.name.x,
            out.dir.x = DEG_Comparison.dir,
            subtitle.x = paste0(dir.label, ", ", p.label, ", |log2FC|>=", log2FC.cutoff),
            fill.colors.x = c(DEG.compare.color.vec[["2D_D12"]], DEG.compare.color.vec[[media.x]]))
      } else {
        message("Skipping empty Venn: ", out.name.x)
      }

      enrich.p = Test.Overlap.Enrichment(genes.2D, genes.3D, background.genes)

      Overlap.summary.list[[length(Overlap.summary.list) + 1]] = data.frame(Comparison_A = "2D_D12", Comparison_B = media.x,
          Direction = dir.x, P_type = p.col.x,
          N_A = length(genes.2D), N_B = length(genes.3D),
          N_overlap = length(intersect(genes.2D, genes.3D)),
          Jaccard = ifelse(length(union(genes.2D, genes.3D)) == 0, NA_real_,
                           length(intersect(genes.2D, genes.3D)) / length(union(genes.2D, genes.3D))),
          Background_n = background.n,
          Hypergeom_p = enrich.p)
    }
  }

  # ONE all-genes scatter per pair (both thresholds shown together)
  allgenes.res = Plot.AllGenes.Scatter(df.A = df.2D, df.B = df.3D, name.A = "2D_D12", name.B = media.x,
                                       lfc.label.x = "log2FC (PCOS/Ctrl)", out.dir.x = DEG_Comparison.dir)
  AllGenes.Correlation.list[[length(AllGenes.Correlation.list) + 1]] = allgenes.res$stats

  # DEGs-only scatters and side-by-side tables, p-value then FDR
  for (p.col.x in p.types) {
    degs.res = Plot.DEGsOnly.Scatter(df.A = df.2D, df.B = df.3D, name.A = "2D_D12", name.B = media.x,
                                     p.col = p.col.x,
                                     lfc.label.x = "log2FC (PCOS/Ctrl)", out.dir.x = DEG_Comparison.dir)
    DEGsOnly.Correlation.list[[length(DEGsOnly.Correlation.list) + 1]] = degs.res$stats

    degs.tab = Build.DEGsOnly.Table(df.A = df.2D, df.B = df.3D, name.A = "2D_D12", name.B = media.x,
                                    p.col = p.col.x)
    sheet.tag = ifelse(p.col.x == "padj", "FDR", "Pval")
    sheet.name.x = paste0("D12_vs_", sub("^3D_", "", media.x), "_", sheet.tag)
    DEGsOnly.Table.list[[sheet.name.x]] = degs.tab
    if (nrow(degs.tab) > 0) {
      # Generic "_3D" column suffix so all media stack in one sheet
      degs.tab.generic = degs.tab
      colnames(degs.tab.generic) = sub(paste0("_", media.x, "$"), "_3D", colnames(degs.tab.generic))
      DEGsOnly.Table.combined.list[[sheet.name.x]] = cbind(Medium = media.x, P_type = p.col.x, degs.tab.generic)
    }
  }

  # DEG specificity scatters, p-value then FDR; shared DEGs labelled
  for (p.col.x in p.types) {
    p.cutoff.status.x = if (p.col.x == "padj") p.adj.cutoff else p.value.cutoff
    genes.2D.status.x = Get.Sig.Genes(df.2D, p.col = p.col.x, p.cutoff.x = p.cutoff.status.x, direction = "all")
    genes.3D.status.x = Get.Sig.Genes(df.3D, p.col = p.col.x, p.cutoff.x = p.cutoff.status.x, direction = "all")
    overlapping.genes.x = intersect(genes.2D.status.x, genes.3D.status.x)

    degstatus.res = Plot.DEGStatus.Scatter(df.A = df.2D, df.B = df.3D, name.A = "2D_D12", name.B = media.x,
                                           p.col = p.col.x,
                                           color.A = method.color.vec[["2D"]],
                                           color.B = method.color.vec[["3D"]],
                                           color.shared = "#D96C6C",
                                           genes.to.label = overlapping.genes.x,
                                           lfc.label.x = "log2FC (PCOS/Ctrl)", out.dir.x = DEG_Comparison.dir)
    DEGStatus.Correlation.list[[length(DEGStatus.Correlation.list) + 1]] = degstatus.res$stats
  }
}

Overlap.summary.df = do.call(rbind, Overlap.summary.list)
Overlap.summary.df$Hypergeom_Padj = p.adjust(Overlap.summary.df$Hypergeom_p, method = "BH")
AllGenes.Correlation.df = do.call(rbind, AllGenes.Correlation.list)
DEGsOnly.Correlation.df = do.call(rbind, DEGsOnly.Correlation.list)
DEGStatus.Correlation.df = do.call(rbind, DEGStatus.Correlation.list)

print(Overlap.summary.df)
print(AllGenes.Correlation.df)
print(DEGsOnly.Correlation.df)
print(DEGStatus.Correlation.df)

# Save all four summary tables to one workbook
wb.deg.compare = openxlsx::createWorkbook()
Add.Styled.Sheet(wb.deg.compare, "Overlap_summary", Overlap.summary.df)
Add.Styled.Sheet(wb.deg.compare, "Correlation_AllGenes", AllGenes.Correlation.df)
Add.Styled.Sheet(wb.deg.compare, "Correlation_DEGsOnly", DEGsOnly.Correlation.df)
Add.Styled.Sheet(wb.deg.compare, "Correlation_DEGStatus", DEGStatus.Correlation.df)
openxlsx::saveWorkbook(wb.deg.compare,
                       file = paste0(DEG_Comparison.dir, "2D_D12_vs_3D_media_DEG_comparison_summary.xlsx"),
                       overwrite = TRUE)

# Side-by-side DEG tables: one sheet per pair x p-type, plus all pairs
wb.degs.tables = openxlsx::createWorkbook()
for (sheet.name.x in names(DEGsOnly.Table.list)) {
  Add.Styled.Sheet(wb.degs.tables, sheet.name.x, DEGsOnly.Table.list[[sheet.name.x]])
  message(sheet.name.x, ": ", nrow(DEGsOnly.Table.list[[sheet.name.x]]), " overlapping DEG(s)")
}

if (length(DEGsOnly.Table.combined.list) > 0) {
  # Align columns before rbind
  all.cols.combined = Reduce(union, lapply(DEGsOnly.Table.combined.list, colnames))
  DEGsOnly.Table.combined.list = lapply(DEGsOnly.Table.combined.list, function(df.x) {
    missing.cols = setdiff(all.cols.combined, colnames(df.x))
    for (col.x in missing.cols) df.x[[col.x]] = NA
    df.x[, all.cols.combined, drop = FALSE]
  })
  DEGsOnly.Combined.df = do.call(rbind, DEGsOnly.Table.combined.list)
  rownames(DEGsOnly.Combined.df) = NULL
  Add.Styled.Sheet(wb.degs.tables, "All_pairs_combined", DEGsOnly.Combined.df)
}

openxlsx::saveWorkbook(wb.degs.tables,
                       file = paste0(DEG_Comparison.dir, "DEGsOnly_Overlap_Tables.xlsx"),
                       overwrite = TRUE)
message("Saved: DEGsOnly_Overlap_Tables.xlsx (", length(DEGsOnly.Table.list),
        " pair×threshold sheet(s) + All_pairs_combined)")

## OVERVIEW - ALL FOUR DEG TABLES
### 4-way Venn (All DEGs, FDR-significant) ###
gene.list.4way = setNames(lapply(DEG.table.names, function(nm) Get.Sig.Genes(DEG.tables.raw[[nm]], p.col = "padj",
                                                                             p.cutoff.x = p.adj.cutoff, direction = "all")),
    DEG.table.names)
Plot.DEG.Venn2(gene.list.x = gene.list.4way,
    out.name.x = "Venn_4way_All_DEGs_padj",
    out.dir.x = DEG_Comparison.dir,
    subtitle.x = paste0("All DEGs, FDR<", p.adj.cutoff, ", |log2FC|>=", log2FC.cutoff),
    fill.colors.x = DEG.compare.color.vec[DEG.table.names])

### 4x4 log2FC Spearman correlation heatmap ###
# log2FC correlation on the genes tested in all four tables
log2FC.wide = Build.LFC.Matrix(DEG.tables.raw)
message(nrow(log2FC.wide), " genes tested in ALL FOUR DEG tables (used for the 4x4 log2FC correlation matrix)")

cor.mat.spearman = Plot.LFC.Correlation.Heatmap(lfc.matrix.x = log2FC.wide, method = "spearman", out.dir.x = DEG_Comparison.dir,
    file.name.x = "Heatmap_log2FC_correlation")

# Corrplot version
Plot.LFC.Correlation.Corrplot(lfc.matrix.x = log2FC.wide, method = "spearman", out.dir.x = DEG_Comparison.dir,
    file.name.x = "Corrplot_log2FC_correlation",
    title.x = paste0("Effect Size Correlations — All genes\n",
                     "PCOS vs Control | spearman | n = ", sum(stats::complete.cases(log2FC.wide)), " genes"))

wb.corrmat = openxlsx::createWorkbook()
Add.Styled.Sheet(wb.corrmat, "Spearman", tibble::rownames_to_column(as.data.frame(cor.mat.spearman), "Comparison"))
openxlsx::saveWorkbook(wb.corrmat,
                       file = paste0(DEG_Comparison.dir, "log2FC_correlation_matrix_4x4.xlsx"),
                       overwrite = TRUE)

message("Done. See ", base.dir, " for all outputs, including ", DEG_Comparison.dir,
        " for the 2D Day 12 vs 3D medium DEG-table comparison.")
message("Remember: interpret the Method (2D vs 3D) sections above alongside the ",
        "donor-confound caveat at the top of this script; the DEG-table comparison ",
        "section is NOT subject to that confound (each table comes from its own ",
        "within-method model), but does assume a shared log2FC sign convention ",
        "across the four source pipelines (see THIRD CAVEAT at the top).")
