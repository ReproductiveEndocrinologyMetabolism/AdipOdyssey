# Mature_Adipocytes_2D_3D_Method_Comparison_DESeq2.R
# 2D, 3D and mature adipocytes (MA): QC by Method, Method DEGs, adipogenic and endothelial scores
# and comparison of the PCOS vs Control DEG tables. Note: the Methods come from different donors.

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
# Prime-seq (zUMIs) count matrices for 3D and 2D, merged with Merge.CTS() as in the 2D_3D pipeline
count.matrix.path = c("", # 3D spheroid zUMIs count matrix (.dgecounts.rds)
    "") # 2D adipogenesis zUMIs count matrix (.dgecounts.rds)
barcode.table.path = c("", # 3D zUMIs barcode table, barcode -> Sample_ID (.tsv)
    "") # 2D zUMIs barcode table, barcode -> Sample_ID (.tsv)

# Novogene count table for MA (tab-separated, also when saved as .xls)
MA.count.matrix.path = "" # Mature adipocyte Novogene gene count table

experimental.design.path = "" # Merged 2D, 3D and MA experimental design (.xlsx)

# PCOS vs Control DEG workbooks (2_DEG/<contrast>_DE_results.xlsx) written by the single-Method pipelines (All_genes sheet)
DEG.table.paths = c("2D_D12" = "", # 2D PCOS_Control_D12_DE_results.xlsx
    "3D_HIHG" = "", # 3D PCOS_Control_HIHG_DE_results.xlsx
    "3D_HIFFA" = "", # 3D PCOS_Control_HIFFA_DE_results.xlsx
    "3D_LI" = "", # 3D PCOS_Control_LI_DE_results.xlsx
    "MA" = "") # MA PCOS_Control_DE_results.xlsx

######### Variable section ##########

# Culture Method
Method.3D = "3D"
Method.2D = "2D"
Method.MA = "MA"
method.order = c(Method.3D, Method.2D, Method.MA)

# Sequencing platform per Method (stored in coldata$Platform)
platform.vec = setNames(c("Primeseq", "Primeseq", "Novogene"), c(Method.3D, Method.2D, Method.MA))

# Conditions
Control.name = "Control"
Case.name = "PCOS"
Case.alias = "PMOS" # Case label used for MA in the design table, renamed to Case.name
condition.order = c(Control.name, Case.name)

# 3D treatment, 2D day and MA
Treatment_1 = "LI" # 3D only
Treatment_2 = "HIFFA" # 3D only
Treatment_3 = "HIHG" # 3D only; also the ONLY treatment condition run in 2D
treatment.order = c(Treatment_1, Treatment_2, Treatment_3)
Day_1 = "D0" # 2D only
Day_2 = "D6" # 2D only
Day_3 = "D12" # 2D only
day.order = c(Day_1, Day_2, Day_3)
MA.label = "Mature" # TreatmentOrDay value for MA rows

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
group.color.vec.MA = setNames(c("#eddbe4", "#870052"), # Control, PCOS
    paste0(Method.MA, "_", condition.order))
paired.color.vec.3D = c("#F7F0E2", "#606C9E", # LI
                        "#F2C5A7", "#7883BA", # HIFFA
                        "#F2DEC4", "#8AA9D6") # HIHG
paired.color.vec.2D = c("#F7F0E2", "#F2C5A7", "#F2DEC4", # Control D0/D6/D12
                        "#B280B2", "#9270A5", "#755A91") # PCOS D0/D6/D12
method.color.vec = c("3D" = "#606C9E", "2D" = "#9270A5", "MA" = "#870052")
stopifnot(all(method.order %in% names(method.color.vec)))
sample.color.vec = c("#EDA840", "#F2C59F", "#F2DEC4", "#F7F0E2", "#F7E0D2", # 3D and 2D donors
    "#CADAE8", "#AAC4E2", "#8AA9D6", "#7883BA", "#60599E",
    "#755A91", "#B280B2", "#ED7374", "#E26953", "#9270A5",
    "#E7A3C4", "#CC85B1", "#D96C6C", "#F5B78E", "#F0DAB1",
    "#8FBFA6", "#5E9E82",
    "#7FC97F", "#BEAED4", "#FDC086", "#FFFF99", # MA donors (same colours as the mature adipocyte script)
    "#386CB0", "#F0027F", "#BF5B17", "#666666",
    "#1B9E77", "#D95F02", "#7570B3", "#E7298A")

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

# Pan-endothelial markers (heatmap and Endothelial_Score)
Endothelial.genes = c("PECAM1", "CDH5", "VWF", "KDR", "TEK", "TIE1", "CLDN5", "ESAM", "EMCN", "ERG",
    "ROBO4", "EGFL7", "SOX18", "FLT1")
Endothelial.reference = "Kalucka 2020 Cell; Schupp 2021 Circulation; Tabula Sapiens 2022 Science; Emont 2022 Nature; Vijay 2020 Nat Metab; Hildreth 2021 Nat Immunol"
stopifnot(!anyDuplicated(Endothelial.genes))

# Adipocyte markers, shown below the endothelial markers in an extra heatmap
Adipocyte.genes = c("ADIPOQ", "PLIN1", "LEP", "FABP4", "LPL")
stopifnot(!any(Adipocyte.genes %in% Endothelial.genes))

### DANGER ZONE - samples to exclude ###
# Exclusions from the single-Method pipelines
remove.samples = c("PCOS_HIFFA1", "Control_HIHG9") # 3D exclusions (Sample_IDs)
# remove.samples = NULL
remove.patients = c(19, 40, 44) # 2D (19) and MA (40, 44) exclusions (Patient IDs, all samples of the patient)
# remove.patients = NULL
#########################################

# Run identifier
run.metrics = paste0(format(Sys.Date(), "%y%m%d"),
                     "_2D_3D_MA_MethodComparison",
                     "_AdjP_", p.adj.cutoff,
                     "_Pval_", p.value.cutoff,
                     "_Log2FC_", log2FC.cutoff)
run.metrics

########## END OF VARIABLE SETTING ##########

# Output folders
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

### Read + merge the two Prime-seq count matrices ###
print("Merging 3D and 2D Prime-seq count matrices")
cts.primeseq = Merge.CTS(input.count.matrix.list = count.matrix.path,
                         input.barcode.table.list = barcode.table.path,
                         countsTabMatrix = countsTabMatrix.input,
                         countsSalmonTxi = countsSalmonTxi.input,
                         zUMI = zUMI.input)$cts
print(paste("Prime-seq count matrix:", ncol(cts.primeseq), "samples x", nrow(cts.primeseq), "genes"))

### Read the Novogene mature adipocyte count table ###
cts.MA = Read.Count_Table(path.x = MA.count.matrix.path, gene.id.col = "gene_id")

### Merge Prime-seq and Novogene on shared Ensembl IDs ###
# Prime-seq and Novogene read separately, merged on shared Ensembl IDs
cts.output = Merge.CTS.Mixed(cts.list = list(Primeseq = cts.primeseq, Novogene = cts.MA))
cts = cts.output$cts
LibSize.prefiltering = cts.output$LibSize.prefiltering
head(cts)
print(paste("Merged count matrix:", ncol(cts), "samples x", nrow(cts), "genes"))

### Mitochondrial QC ###
mtDNA.QC = Calculate.mtDNA(cts.x = cts, species.ref = Ensembl.species)
ggsave2(plot = mtDNA.QC[[2]], filename = paste0(QC.dir, "mtDNA_percentage.pdf"),
        width = 14, height = 5, dpi = 700)
mtDNA.QC[[2]]

### Experimental design ###
coldata = read.xlsx(xlsxFile = experimental.design.path, rowNames = TRUE)
coldata$Sample_ID = rownames(coldata)

# Rename the MA case label (PMOS) to Case.name
alias.pattern = paste0("_", Case.alias, "(_|$)")
coldata$Group = gsub(alias.pattern, paste0("_", Case.name, "\\1"), coldata$Group)
if ("Merged_Sample_ID" %in% colnames(coldata)) {
  coldata$Merged_Sample_ID = gsub(alias.pattern, paste0("_", Case.name, "\\1"), coldata$Merged_Sample_ID)
}

# Derive CLEAN Condition / TreatmentOrDay from Group and Method
stopifnot(all(coldata$Method %in% method.order))
is.case = grepl(paste0("_", Case.name, "(_|$)"), coldata$Group)
is.control = grepl(paste0("_", Control.name, "(_|$)"), coldata$Group)
if (any(is.case == is.control)) {
  stop(paste0("Group label(s) without exactly one of ", Case.name, "/", Control.name, ": ",
              paste(unique(coldata$Group[is.case == is.control]), collapse = ", ")))
}
coldata$Condition = ifelse(is.case, Case.name, Control.name)
coldata$TreatmentOrDay = sub(paste0("^(", paste(method.order, collapse = "|"), ")_(",
                                    Case.name, "|", Control.name, ")_?"),
                             "", coldata$Group)
coldata$TreatmentOrDay[coldata$Method == Method.MA] = MA.label

# Sequencing platform per sample
coldata$Platform = unname(platform.vec[as.character(coldata$Method)])

# Plot.Spearman.Correlation() needs columns named Condition and Treatment
coldata$Treatment = as.character(coldata$Method)

# Check the TreatmentOrDay values per Method
message("TreatmentOrDay values by Method:")
print(table(coldata$Method, coldata$TreatmentOrDay))
stopifnot(all(coldata$TreatmentOrDay %in% c(treatment.order, day.order, MA.label)))

# Add mtDNA stats to coldata (matched by key, row order kept)
coldata$mito.percentage = mtDNA.QC[[1]]$mito.percentage[match(coldata$Sample_ID, mtDNA.QC[[1]]$sample)]

# Confirm zero donor overlap between Methods
for (pair.x in combn(method.order, 2, simplify = FALSE)) {
  overlap.patients = intersect(coldata$Patient[coldata$Method == pair.x[1]],
                               coldata$Patient[coldata$Method == pair.x[2]])
  message(length(overlap.patients), " patient(s) shared between ", pair.x[1], " and ",
          pair.x[2], " (expect 0 - donors are disjoint)")
}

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
  stop(paste0("Coldata and cts are NOT matching. Missing from cts: ",
              paste(setdiff(rownames(coldata), colnames(cts)), collapse = ", ")))
}

# Center and scale mito.percentage (z-score), after sample removal
coldata$mito.percentage.scaled = scale(coldata$mito.percentage)[, 1]

## SAMPLE ORDERING & FACTORS

# Group order on the x-axis
treatment.order.plot = rev(treatment.order) # HIHG, HIFFA, LI
group.levels.full = c(paste0(Method.2D, "_", Control.name, "_", day.order),
    paste0(Method.2D, "_", Case.name, "_", day.order),
    paste0(Method.3D, "_", Control.name, "_", treatment.order.plot),
    paste0(Method.3D, "_", Case.name, "_", treatment.order.plot),
    paste0(Method.MA, "_", condition.order))
unknown.groups = setdiff(unique(coldata$Group), group.levels.full)
if (length(unknown.groups) > 0) stop(paste0("Group(s) not in group.levels.full: ", paste(unknown.groups, collapse = ", ")))
group.levels = group.levels.full[group.levels.full %in% unique(coldata$Group)]
print(group.levels)

# Method_Day: PCOS and Control pooled, for the Method contrasts
coldata$Method_Day = ifelse(coldata$Method == Method.3D, paste0(Method.3D, "_", Treatment_3),
                            ifelse(coldata$Method == Method.2D,
                                   paste0(Method.2D, "_", coldata$TreatmentOrDay),
                                   Method.MA))
method_day.levels = c(paste0(Method.3D, "_", Treatment_3),
                      paste0(Method.2D, "_", day.order),
                      Method.MA)

# Sample order for heatmaps: Method, Condition, treatment or day, Patient
timepoint.order.group = coldata %>%
  mutate(Method = factor(Method, levels = method.order),
         Condition = factor(Condition, levels = condition.order)) %>%
  arrange(Method, Condition,
          factor(TreatmentOrDay, levels = c(treatment.order, day.order, MA.label)),
          Patient) %>%
  pull(Sample_ID) %>%
  as.character()

# Column gaps between the Method blocks for heatmaps ordered by timepoint.order.group
gap.method = cumsum(table(factor(coldata$Method, levels = method.order)))
gap.method = unname(gap.method[-length(gap.method)])

# Set factors
coldata$Patient = factor(coldata$Patient)
coldata$Method = factor(coldata$Method, levels = method.order)
coldata$Group = factor(coldata$Group, levels = group.levels)
coldata$Condition = factor(coldata$Condition, levels = condition.order)
coldata$Method_Day = factor(coldata$Method_Day, levels = method_day.levels)
coldata$Platform = factor(coldata$Platform, levels = unique(platform.vec[method.order]))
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


## QC - 2D, 3D AND MA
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
  labs(title = "PCA - 2D vs 3D vs MA (top 500 variable genes)") +
  theme_cowplot()
ggsave2(plot = p.PCA.Method,
        filename = paste0(QC.dir, "PCA_Method_top500.pdf"), width = 7.5, height = 6, dpi = 700)

### PCA - all Groups (existing Plot.PCA helper, Method-blocked colour vec) ###
# Group colours in plot order
group.color.vec.all = c(group.color.vec.2D, group.color.vec.3D, group.color.vec.MA)[group.levels]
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
# Do 2D, 3D and MA cluster apart?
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
    width = 16, height = 7)
par(mar = c(10, 4, 3, 1))
plot(dend, main = paste0("Hierarchical clustering (", trans.method,
                         ") - tip colour = culture Method"))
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
# Platform is not a term: it is nested in Method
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

### Gene-of-interest counts - across all groups, all three Methods ###
# One panel per gene across all groups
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
          dpi = 700, width = 12, height = 5)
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
          dpi = 700, width = 12, height = 5)
})

### Method-matched view (2D days, 3D_HIHG and MA, both Conditions together) ###
# Method-matched panel: 2D days, 3D HIHG and MA
method.matched.groups = c(paste0(Method.2D, "_", Control.name, "_", day.order),
    paste0(Method.2D, "_", Case.name, "_", day.order),
    paste0(Method.3D, "_", Control.name, "_", Treatment_3),
    paste0(Method.3D, "_", Case.name, "_", Treatment_3),
    paste0(Method.MA, "_", condition.order))
method.matched.groups = method.matched.groups[method.matched.groups %in% group.levels]
plots.GOI.box.matched = boxplotCounts.gene(dds.x = dds,
    gene.vec = GOI.vec,
    group.x = "Group",
    group.y = "Patient",
    group.color.vec = group.color.vec.all[method.matched.groups],
    sample.color.vec = get.patient.color.vec(method.matched.groups),
    group.level.order = method.matched.groups)
lapply(names(plots.GOI.box.matched), function(gene.x) {
  ggsave2(plot = plots.GOI.box.matched[[gene.x]],
          filename = paste0(DEG.dir, "MethodMatched_HIHG_MA_", gene.x),
          dpi = 700, width = 9, height = 5)
})

## ADIPOGENIC MODULE SCORE

# Adipogenic score (Compute.Module_Score) across all groups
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
KW.Adipo.Method = kruskal.test(Adipogenic_Score ~ Method, data = Adipo.Score.df)
KW.Adipo.Condition = wilcox.test(Adipogenic_Score ~ Condition, data = Adipo.Score.df)

message("Adipogenic_Score - Kruskal-Wallis across all Groups: p = ",
        signif(KW.Adipo.Group$p.value, 3))
message("Adipogenic_Score - Kruskal-Wallis, Method (2D vs 3D vs MA): p = ",
        signif(KW.Adipo.Method$p.value, 3))
message("Adipogenic_Score - Wilcoxon, Condition (PCOS vs Control): p = ",
        signif(KW.Adipo.Condition$p.value, 3))

Adipo.Pairwise = pairwise.wilcox.test(Adipo.Score.df$Adipogenic_Score,
                                      Adipo.Score.df$Group,
                                      p.adjust.method = "BH")
Adipo.Pairwise.df = as.data.frame(as.table(Adipo.Pairwise$p.value))
colnames(Adipo.Pairwise.df) = c("Group_A", "Group_B", "P_adj")
Adipo.Pairwise.df = Adipo.Pairwise.df[!is.na(Adipo.Pairwise.df$P_adj), ]
Adipo.Pairwise.df = Adipo.Pairwise.df[order(Adipo.Pairwise.df$P_adj), ]

Adipo.Pairwise.Method = pairwise.wilcox.test(Adipo.Score.df$Adipogenic_Score,
                                             Adipo.Score.df$Method,
                                             p.adjust.method = "BH")
Adipo.Pairwise.Method.df = as.data.frame(as.table(Adipo.Pairwise.Method$p.value))
colnames(Adipo.Pairwise.Method.df) = c("Method_A", "Method_B", "P_adj")
Adipo.Pairwise.Method.df = Adipo.Pairwise.Method.df[!is.na(Adipo.Pairwise.Method.df$P_adj), ]
print(Adipo.Pairwise.Method.df)

Adipo.Group.summary = Adipo.Score.df %>%
  dplyr::group_by(Method, Group) %>%
  dplyr::summarise(N = dplyr::n(),
                   Mean_Score = mean(Adipogenic_Score),
                   Median_Score = median(Adipogenic_Score),
                   SD_Score = sd(Adipogenic_Score),
                   .groups = "drop")

wb.adipo = openxlsx::createWorkbook()
Add.Styled.Sheet(wb.adipo, "Per_Sample_Score", Adipo.Score.df)
Add.Styled.Sheet(wb.adipo, "Group_Summary", as.data.frame(Adipo.Group.summary))
Add.Styled.Sheet(wb.adipo, "Pairwise_Wilcoxon", Adipo.Pairwise.df)
Add.Styled.Sheet(wb.adipo, "Pairwise_Wilcoxon_Method", Adipo.Pairwise.Method.df)
Add.Styled.Sheet(wb.adipo, "Omnibus_Tests",
                 data.frame(Test = c("Kruskal-Wallis (Group)", "Kruskal-Wallis (Method)", "Wilcoxon (Condition)"),
                            P_value = c(KW.Adipo.Group$p.value, KW.Adipo.Method$p.value, KW.Adipo.Condition$p.value)))
openxlsx::saveWorkbook(wb.adipo,
                       file = paste0(QC.dir, "Adipogenic_Score_Group_Comparison.xlsx"),
                       overwrite = TRUE)


## ENDOTHELIAL MARKERS - HEATMAP AND ENDOTHELIAL SCORE

# Endothelial signal in each system

### Markers present in the data ###
# Markers removed by the low-count filter are left out
endo.marker.df = data.frame(GeneName = Endothelial.genes, Reference = Endothelial.reference,
    In_dds = Endothelial.genes %in% rownames(dds.trans), stringsAsFactors = FALSE)
if (any(!endo.marker.df$In_dds)) {
  print(paste("Endothelial markers not in dds (removed or not detected):",
      paste(endo.marker.df$GeneName[!endo.marker.df$In_dds], collapse = ", ")))
}
endo.genes = endo.marker.df$GeneName[endo.marker.df$In_dds]

### Endothelial marker heatmaps ###
# Do.Heatmap.fun() with selected.genes (vst, row-scaled)
Do.Heatmap.fun(trans.df = dds.trans, x.name = "Endothelial_markers_AllGroups",
    selected.genes = endo.genes, reorder.col = TRUE, set_gaps_cols = gap.method,
    order.samples = timepoint.order.group, hierarchical.clustering = FALSE, height.x = 6, width.x = 16)
Do.Heatmap.fun(trans.df = dds.trans, x.name = "Endothelial_markers_AllGroups",
    selected.genes = endo.genes, reorder.col = TRUE, order.samples = timepoint.order.group,
    hierarchical.clustering = TRUE, height.x = 6, width.x = 16)

# Endothelial markers on top, adipocyte markers below
adipo.genes = intersect(Adipocyte.genes, rownames(dds.trans))
if (length(adipo.genes) < length(Adipocyte.genes)) {
  print(paste("Adipocyte markers not in dds:", paste(setdiff(Adipocyte.genes, adipo.genes), collapse = ", ")))
}
Do.Heatmap.fun(trans.df = dds.trans, x.name = "Endothelial_Adipocyte_markers_AllGroups",
    selected.genes = c(endo.genes, adipo.genes), reorder.col = TRUE, set_gaps_rows = length(endo.genes),
    set_gaps_cols = gap.method, order.samples = timepoint.order.group, hierarchical.clustering = FALSE,
    height.x = 7, width.x = 16)
Do.Heatmap.fun(trans.df = dds.trans, x.name = "Endothelial_Adipocyte_markers_AllGroups",
               selected.genes = c(endo.genes, adipo.genes), reorder.col = TRUE, set_gaps_rows = length(endo.genes),
               set_gaps_cols = gap.method, order.samples = timepoint.order.group, hierarchical.clustering = TRUE,
               height.x = 7, width.x = 16)

### Endothelial score ###
# Endothelial_Score, same approach as the adipogenic score
Endo.Score = Compute.Module_Score(dds.trans.x = dds.trans, gene.vec = Endothelial.genes,
    score.name = "Endothelial_Score", method = "zscore", group.col = "Group",
    group.color.vec = group.color.vec.all[group.level.order.all], group.level.order = group.level.order.all,
    group.y = "Patient", sample.color.vec = sample.color.vec, out.dir = QC.dir)
# Endo.Score$plot: boxplot per group; $plot.lines: patients joined

### Statistical check - does the endothelial score differ? ###
# Omnibus and pairwise tests as for the adipogenic score
Endo.Score.df = Endo.Score$score.df

KW.Endo.Group = kruskal.test(Endothelial_Score ~ Group, data = Endo.Score.df)
KW.Endo.Method = kruskal.test(Endothelial_Score ~ Method, data = Endo.Score.df)
WX.Endo.Condition = wilcox.test(Endothelial_Score ~ Condition, data = Endo.Score.df, exact = FALSE)

message("Endothelial_Score - Kruskal-Wallis across all Groups: p = ", signif(KW.Endo.Group$p.value, 3))
message("Endothelial_Score - Kruskal-Wallis, Method (2D vs 3D vs MA): p = ", signif(KW.Endo.Method$p.value, 3))
message("Endothelial_Score - Wilcoxon, Condition (PCOS vs Control, pooled): p = ", signif(WX.Endo.Condition$p.value, 3))

Endo.Pairwise.Method = pairwise.wilcox.test(Endo.Score.df$Endothelial_Score, Endo.Score.df$Method,
    p.adjust.method = "BH", exact = FALSE)
Endo.Pairwise.Method.df = as.data.frame(as.table(Endo.Pairwise.Method$p.value))
colnames(Endo.Pairwise.Method.df) = c("Method_A", "Method_B", "P_adj")
Endo.Pairwise.Method.df = Endo.Pairwise.Method.df[!is.na(Endo.Pairwise.Method.df$P_adj), ]
print(Endo.Pairwise.Method.df)

# PCOS vs Control within each Method x TreatmentOrDay
Endo.Condition.list = list()
for (method.x in method.order) {
  tod.vec = unique(as.character(Endo.Score.df$TreatmentOrDay[Endo.Score.df$Method == method.x]))
  for (tod.x in tod.vec) {
    sub.df = Endo.Score.df[Endo.Score.df$Method == method.x & Endo.Score.df$TreatmentOrDay == tod.x, ]
    n.control = sum(sub.df$Condition == Control.name)
    n.case = sum(sub.df$Condition == Case.name)
    if (min(n.control, n.case) < 2) {
      message("Endothelial_Score: skipping ", method.x, " ", tod.x, " - fewer than 2 donors in a Condition")
      next
    }
    test.x = wilcox.test(sub.df$Endothelial_Score[sub.df$Condition == Case.name],
        sub.df$Endothelial_Score[sub.df$Condition == Control.name], exact = FALSE)
    Endo.Condition.list[[paste0(method.x, "_", tod.x)]] = data.frame(Method = method.x,
        TreatmentOrDay = tod.x, N_Control = n.control, N_PCOS = n.case,
        Median_Control = median(sub.df$Endothelial_Score[sub.df$Condition == Control.name]),
        Median_PCOS = median(sub.df$Endothelial_Score[sub.df$Condition == Case.name]),
        P_value = test.x$p.value)
  }
}
Endo.Condition.df = bind_rows(Endo.Condition.list)
if (nrow(Endo.Condition.df) > 0) {
  Endo.Condition.df$Median_Difference = Endo.Condition.df$Median_PCOS - Endo.Condition.df$Median_Control
  Endo.Condition.df$P_adj = p.adjust(Endo.Condition.df$P_value, method = "BH")
}
print(Endo.Condition.df)

Endo.Group.summary = Endo.Score.df %>%
  dplyr::group_by(Method, Group) %>%
  dplyr::summarise(N = dplyr::n(), Mean_Score = mean(Endothelial_Score),
      Median_Score = median(Endothelial_Score), SD_Score = sd(Endothelial_Score), .groups = "drop")

wb.endo.score = openxlsx::createWorkbook()
Add.Styled.Sheet(wb.endo.score, "Per_Sample_Score", Endo.Score.df)
Add.Styled.Sheet(wb.endo.score, "Group_Summary", as.data.frame(Endo.Group.summary))
Add.Styled.Sheet(wb.endo.score, "PCOS_vs_Control_per_Group", Endo.Condition.df)
Add.Styled.Sheet(wb.endo.score, "Pairwise_Wilcoxon_Method", Endo.Pairwise.Method.df)
Add.Styled.Sheet(wb.endo.score, "Omnibus_Tests",
    data.frame(Test = c("Kruskal-Wallis (Group)", "Kruskal-Wallis (Method)", "Wilcoxon (Condition, pooled)"),
        P_value = c(KW.Endo.Group$p.value, KW.Endo.Method$p.value, WX.Endo.Condition$p.value)))
Add.Styled.Sheet(wb.endo.score, "Score_genes",
    data.frame(GeneName = Endothelial.genes, Used_in_score = Endothelial.genes %in% Endo.Score$genes.used,
        Reference = Endothelial.reference))
openxlsx::saveWorkbook(wb.endo.score, file = paste0(QC.dir, "Endothelial_Score_Group_Comparison.xlsx"),
    overwrite = TRUE)


## DEG TABLE COMPARISON - 2D, 3D AND MA

# PCOS vs Control DEG tables of the single-Method pipelines (own models, no donor confound)

DEG_Comparison.dir = Make.dir(paste0(base.dir, "7_DEG_Table_Comparison"))

DEG.table.names = names(DEG.table.paths)

# Method of each DEG table, used for the DEG specificity scatter colours
DEG.table.method = c("2D_D12" = Method.2D,
                     "3D_HIHG" = Method.3D,
                     "3D_HIFFA" = Method.3D,
                     "3D_LI" = Method.3D,
                     "MA" = Method.MA)

# Short labels for workbook sheet names (Excel limit of 31 characters)
DEG.table.short = c("2D_D12" = "D12", "3D_HIHG" = "HIHG", "3D_HIFFA" = "HIFFA",
                    "3D_LI" = "LI", "MA" = "MA")

# Colours per DEG table
DEG.compare.color.vec = c("2D_D12" = "#9270A5",
                          "3D_LI" = "#606C9E",
                          "3D_HIFFA" = "#7883BA",
                          "3D_HIHG" = "#8AA9D6",
                          "MA" = method.color.vec[["MA"]])

stopifnot(all(DEG.table.names %in% names(DEG.table.method)),
          all(DEG.table.names %in% names(DEG.table.short)),
          all(DEG.table.names %in% names(DEG.compare.color.vec)))

# Pairs to compare (A on x, B on y)
comparison.pairs = data.frame(name.A = c("2D_D12", "2D_D12", "2D_D12", "MA", "MA", "MA", "MA"),
    name.B = c("3D_HIHG", "3D_HIFFA", "3D_LI", "2D_D12", "3D_HIHG", "3D_HIFFA", "3D_LI"),
    stringsAsFactors = FALSE)
stopifnot(all(unlist(comparison.pairs) %in% DEG.table.names))

DEG.tables.raw = lapply(DEG.table.paths, Read.DEG.table)
invisible(lapply(names(DEG.tables.raw), function(nm) {
  message(nm, ": ", nrow(DEG.tables.raw[[nm]]), " genes tested (All_genes sheet)")
}))


## PAIRWISE DEG TABLE COMPARISON

# Venn, overlap test and scatters per pair
p.types = c("pvalue", "padj")
directions = c("all", "up", "down")

Overlap.summary.list = list()
AllGenes.Correlation.list = list()
DEGsOnly.Correlation.list = list()
DEGStatus.Correlation.list = list() # one entry per pair x p-type (DEG specificity scatter)
DEGsOnly.Table.list = list() # one entry per pair x p-type, for its own sheet
DEGsOnly.Table.combined.list = list() # same, stacked with Comparison/P_type columns

for (pair.i in seq_len(nrow(comparison.pairs))) {

  name.A = comparison.pairs$name.A[pair.i]
  name.B = comparison.pairs$name.B[pair.i]
  df.A = DEG.tables.raw[[name.A]]
  df.B = DEG.tables.raw[[name.B]]
  pair.tag = paste0(DEG.table.short[[name.A]], "_vs_", DEG.table.short[[name.B]])
  print(paste0("Comparing ", name.A, " vs ", name.B))

  # Background for the hypergeometric test = genes tested in BOTH tables
  background.genes = intersect(df.A$GeneName, df.B$GeneName)
  background.n = length(background.genes)

  for (p.col.x in p.types) {

    for (dir.x in directions) {

      p.cutoff.loop.x = if (p.col.x == "padj") p.adj.cutoff else p.value.cutoff
      genes.A = Get.Sig.Genes(df.A, p.col = p.col.x, p.cutoff.x = p.cutoff.loop.x, direction = dir.x)
      genes.B = Get.Sig.Genes(df.B, p.col = p.col.x, p.cutoff.x = p.cutoff.loop.x, direction = dir.x)

      dir.label = c(all = "All DEGs", up = "Up in PCOS", down = "Down in PCOS")[[dir.x]]
      p.label = ifelse(p.col.x == "padj", paste0("FDR<", p.adj.cutoff), paste0("p<", p.value.cutoff))
      out.name.x = paste0("Venn_", name.A, "_vs_", name.B, "_", dir.x, "_", p.col.x)

      if (length(genes.A) > 0 || length(genes.B) > 0) {
        Plot.DEG.Venn2(gene.list.x = setNames(list(genes.A, genes.B), c(name.A, name.B)),
            out.name.x = out.name.x,
            out.dir.x = DEG_Comparison.dir,
            subtitle.x = paste0(dir.label, ", ", p.label, ", |log2FC|>=", log2FC.cutoff),
            fill.colors.x = c(DEG.compare.color.vec[[name.A]], DEG.compare.color.vec[[name.B]]))
      } else {
        message("Skipping empty Venn: ", out.name.x)
      }

      enrich.p = Test.Overlap.Enrichment(genes.A, genes.B, background.genes)

      Overlap.summary.list[[length(Overlap.summary.list) + 1]] = data.frame(Comparison_A = name.A, Comparison_B = name.B,
          Direction = dir.x, P_type = p.col.x,
          N_A = length(genes.A), N_B = length(genes.B),
          N_overlap = length(intersect(genes.A, genes.B)),
          Jaccard = ifelse(length(union(genes.A, genes.B)) == 0, NA_real_,
                           length(intersect(genes.A, genes.B)) / length(union(genes.A, genes.B))),
          Background_n = background.n,
          Hypergeom_p = enrich.p)
    }
  }

  # ONE all-genes scatter per pair (both thresholds shown together)
  allgenes.res = Plot.AllGenes.Scatter(df.A = df.A, df.B = df.B, name.A = name.A, name.B = name.B,
                                       lfc.label.x = "log2FC (PCOS/Ctrl)", out.dir.x = DEG_Comparison.dir)
  AllGenes.Correlation.list[[length(AllGenes.Correlation.list) + 1]] = allgenes.res$stats

  # TWO DEGs-only scatters + side-by-side tables per pair
  for (p.col.x in p.types) {
    degs.res = Plot.DEGsOnly.Scatter(df.A = df.A, df.B = df.B, name.A = name.A, name.B = name.B,
                                     p.col = p.col.x,
                                     lfc.label.x = "log2FC (PCOS/Ctrl)", out.dir.x = DEG_Comparison.dir)
    DEGsOnly.Correlation.list[[length(DEGsOnly.Correlation.list) + 1]] = degs.res$stats

    degs.tab = Build.DEGsOnly.Table(df.A = df.A, df.B = df.B, name.A = name.A, name.B = name.B,
                                    p.col = p.col.x)
    sheet.tag = ifelse(p.col.x == "padj", "FDR", "Pval")
    sheet.name.x = paste0(pair.tag, "_", sheet.tag)
    DEGsOnly.Table.list[[sheet.name.x]] = degs.tab
    if (nrow(degs.tab) > 0) {
      # Generic column suffixes so all pairs stack in one sheet
      degs.tab.generic = degs.tab
      colnames(degs.tab.generic) = sub(paste0("_", name.A, "$"), "_A", colnames(degs.tab.generic))
      colnames(degs.tab.generic) = sub(paste0("_", name.B, "$"), "_B", colnames(degs.tab.generic))
      DEGsOnly.Table.combined.list[[sheet.name.x]] = cbind(Comparison_A = name.A, Comparison_B = name.B,
                                                           P_type = p.col.x, degs.tab.generic)
    }
  }

  # DEG specificity scatters, p-value then FDR; shared DEGs labelled
  for (p.col.x in p.types) {
    p.cutoff.status.x = if (p.col.x == "padj") p.adj.cutoff else p.value.cutoff
    genes.A.status.x = Get.Sig.Genes(df.A, p.col = p.col.x, p.cutoff.x = p.cutoff.status.x, direction = "all")
    genes.B.status.x = Get.Sig.Genes(df.B, p.col = p.col.x, p.cutoff.x = p.cutoff.status.x, direction = "all")
    overlapping.genes.x = intersect(genes.A.status.x, genes.B.status.x)

    degstatus.res = Plot.DEGStatus.Scatter(df.A = df.A, df.B = df.B, name.A = name.A, name.B = name.B,
                                           p.col = p.col.x,
                                           color.A = method.color.vec[[DEG.table.method[[name.A]]]],
                                           color.B = method.color.vec[[DEG.table.method[[name.B]]]],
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

### Save all four summary tables to one workbook ###
wb.deg.compare = openxlsx::createWorkbook()
Add.Styled.Sheet(wb.deg.compare, "Overlap_summary", Overlap.summary.df)
Add.Styled.Sheet(wb.deg.compare, "Correlation_AllGenes", AllGenes.Correlation.df)
Add.Styled.Sheet(wb.deg.compare, "Correlation_DEGsOnly", DEGsOnly.Correlation.df)
Add.Styled.Sheet(wb.deg.compare, "Correlation_DEGStatus", DEGStatus.Correlation.df)
openxlsx::saveWorkbook(wb.deg.compare,
                       file = paste0(DEG_Comparison.dir, "DEG_table_comparison_summary.xlsx"),
                       overwrite = TRUE)

### Side-by-side DEG overlap tables ###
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
        " pair x threshold sheet(s) + All_pairs_combined)")


## MULTI-TABLE OVERVIEW - ALL FIVE DEG TABLES

### 4-way Venn of the 2D and 3D tables (All DEGs, FDR) ###
# p.cutoff.x = p.adj.cutoff passed explicitly - see the note in the pairwise loop
tables.2D.3D = DEG.table.names[DEG.table.method[DEG.table.names] != Method.MA]
gene.list.4way = setNames(lapply(tables.2D.3D, function(nm) Get.Sig.Genes(DEG.tables.raw[[nm]], p.col = "padj",
                                                                          p.cutoff.x = p.adj.cutoff, direction = "all")),
    tables.2D.3D)
Plot.DEG.Venn2(gene.list.x = gene.list.4way,
    out.name.x = "Venn_4way_2D_3D_All_DEGs_padj",
    out.dir.x = DEG_Comparison.dir,
    subtitle.x = paste0("All DEGs, FDR<", p.adj.cutoff, ", |log2FC|>=", log2FC.cutoff),
    fill.colors.x = DEG.compare.color.vec[tables.2D.3D])

### 3-way Venns of the Method-matched tables (2D_D12, 3D_HIHG, MA) ###
# One table per Method
method.matched.tables = c("2D_D12", "3D_HIHG", "MA")
for (p.col.x in p.types) {
  for (dir.x in directions) {
    p.cutoff.loop.x = if (p.col.x == "padj") p.adj.cutoff else p.value.cutoff
    gene.list.3way = setNames(lapply(method.matched.tables, function(nm) Get.Sig.Genes(DEG.tables.raw[[nm]], p.col = p.col.x,
                                                                                       p.cutoff.x = p.cutoff.loop.x, direction = dir.x)),
        method.matched.tables)
    out.name.x = paste0("Venn_3way_2D_D12_3D_HIHG_MA_", dir.x, "_", p.col.x)
    if (sum(lengths(gene.list.3way)) == 0) {
      message("Skipping empty Venn: ", out.name.x)
      next
    }
    dir.label = c(all = "All DEGs", up = "Up in PCOS", down = "Down in PCOS")[[dir.x]]
    p.label = ifelse(p.col.x == "padj", paste0("FDR<", p.adj.cutoff), paste0("p<", p.value.cutoff))
    Plot.DEG.Venn2(gene.list.x = gene.list.3way,
        out.name.x = out.name.x,
        out.dir.x = DEG_Comparison.dir,
        subtitle.x = paste0(dir.label, ", ", p.label, ", |log2FC|>=", log2FC.cutoff),
        fill.colors.x = DEG.compare.color.vec[method.matched.tables])
  }
}

### DEG membership tables ###
# DEG membership across all tables
membership.sets = list(All_tables = DEG.table.names,
                       D12_HIHG_MA = method.matched.tables)
Membership.list = list()
for (set.name in names(membership.sets)) {
  for (p.col.x in p.types) {
    sheet.tag = ifelse(p.col.x == "padj", "FDR", "Pval")
    sheet.name.x = paste0(set.name, "_", sheet.tag)
    Membership.list[[sheet.name.x]] = Build.DEG.Membership.Table(deg.tables.list = DEG.tables.raw[membership.sets[[set.name]]],
        p.col = p.col.x)
  }
}
wb.membership = openxlsx::createWorkbook()
for (sheet.name.x in names(Membership.list)) {
  Add.Styled.Sheet(wb.membership, sheet.name.x, Membership.list[[sheet.name.x]])
}
openxlsx::saveWorkbook(wb.membership,
                       file = paste0(DEG_Comparison.dir, "DEG_Membership_Tables.xlsx"),
                       overwrite = TRUE)

### Jaccard index of all five DEG sets ###
# Jaccard index of the DEG sets
for (p.col.x in p.types) {
  p.cutoff.loop.x = if (p.col.x == "padj") p.adj.cutoff else p.value.cutoff
  Jaccard.input = setNames(lapply(DEG.table.names, function(nm) {
        data.frame(GeneName = Get.Sig.Genes(DEG.tables.raw[[nm]], p.col = p.col.x,
                                            p.cutoff.x = p.cutoff.loop.x, direction = "all"))
      }),
      DEG.table.names)
  Jaccard.res = Compute_Jaccard.DEG(deg.list.x = Jaccard.input)
  Plot.Jaccard.DEG(jac.out = Jaccard.res,
                   x.name = paste0("PCOS_vs_Control_DEG_tables_", p.col.x),
                   out.dir = Overlap.dir,
                   width.x = 8,
                   height.x = 7)
}

### log2FC Spearman correlation matrix (all five tables) ###
# log2FC correlation on the genes tested in all tables
log2FC.wide = Build.LFC.Matrix(DEG.tables.raw)
n.tables = length(DEG.table.names)
message(nrow(log2FC.wide), " genes tested in ALL ", n.tables,
        " DEG tables (used for the log2FC correlation matrix)")

cor.mat.spearman = Plot.LFC.Correlation.Heatmap(lfc.matrix.x = log2FC.wide, method = "spearman", out.dir.x = DEG_Comparison.dir,
    file.name.x = "Heatmap_log2FC_correlation")

# Corrplot version
Plot.LFC.Correlation.Corrplot(lfc.matrix.x = log2FC.wide, method = "spearman", out.dir.x = DEG_Comparison.dir,
    file.name.x = "Corrplot_log2FC_correlation",
    title.x = paste0("Effect Size Correlations - All genes\n",
                     "PCOS vs Control | spearman | n = ", sum(stats::complete.cases(log2FC.wide)), " genes"))

wb.corrmat = openxlsx::createWorkbook()
Add.Styled.Sheet(wb.corrmat, "Spearman", tibble::rownames_to_column(as.data.frame(cor.mat.spearman), "Comparison"))
openxlsx::saveWorkbook(wb.corrmat,
                       file = paste0(DEG_Comparison.dir, "log2FC_correlation_matrix_", n.tables, "x", n.tables, ".xlsx"),
                       overwrite = TRUE)

message("Done. See ", base.dir, " for all outputs, including ", DEG_Comparison.dir,
        " for the 2D / 3D / MA DEG table comparison.")
message("Remember: interpret the merged-dds sections (QC, GOI plots, adipogenic score) with ",
        "caveats 1-2 at the top of this script (donor and, for MA, platform confounding). ",
        "The DEG table comparison is NOT subject to those confounds (each table comes from ",
        "its own within-method model), but assumes a shared log2FC sign convention across ",
        "the five source pipelines (caveat 3).")
