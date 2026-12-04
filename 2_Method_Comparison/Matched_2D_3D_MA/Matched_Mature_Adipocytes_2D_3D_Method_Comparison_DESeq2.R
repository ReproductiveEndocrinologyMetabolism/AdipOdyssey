# Matched_Mature_Adipocytes_2D_3D_Method_Comparison_DESeq2.R
# The same donors (4, 5, 7) in 2D D0, 3D HIHG and MA: QC, donor plots by Method, adipogenic and
# endothelial scores. No differential expression.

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
library("ggrepel") # non-overlapping labels on the donor PCA
show_col(pal_npg("nrc")(6))

# Source AdipoOdyssey tools
source("../../bin/AdipoOdyssey_tools.R")

######### Input paths ##########
# zUMIs count matrices + barcode tables (barcode -> Sample_ID), one per Method
zUMI.count.matrix.path = c("3D" = "", # 3D spheroid zUMIs count matrix (.dgecounts.rds)
    "MA" = "") # MA Prime-seq zUMIs count matrix (.dgecounts.rds)
zUMI.barcode.table.path = c("3D" = "", # 3D zUMIs barcode table, barcode -> Sample_ID (.tsv)
    "MA" = "") # MA zUMIs barcode table, barcode -> Sample_ID (.tsv)

# 2D MegaBulk count matrix (already merged and filtered)
cts.2D.path = "" # 2D MegaBulk count matrix, exon counts (.rds)

# Individual-matched design (Sheet1 = all samples; Sheet4 is the 3D subset only)
experimental.design.path = "" # Matched 2D, 3D and MA experimental design (.xlsx)
experimental.design.sheet = 1

######### Variable section ##########

# Culture Method
Method.3D = "3D"
Method.2D = "2D"
Method.MA = "MA"
method.order = c(Method.3D, Method.2D, Method.MA)

# Conditions
Control.name = "Control"
Case.name = "PCOS"
Case.alias = "PMOS" # Case label used in the design table, renamed to Case.name
condition.order = c(Control.name, Case.name)

# Donor column (Patient = 4, 5, 7)
donor.col = "Patient"

# 3D treatment, 2D day and MA
Treatment_1 = "LI" # 3D only
Treatment_2 = "HIFFA" # 3D only
Treatment_3 = "HIHG" # 3D only; also the ONLY treatment condition run in 2D
treatment.order = c(Treatment_1, Treatment_2, Treatment_3)
Day_1 = "D0" # 2D only
Day_2 = "D6" # 2D only (not in the reduced design table)
Day_3 = "D12" # 2D only (not in the reduced design table)
day.order = c(Day_1, Day_2, Day_3)
MA.label = "Mature" # TreatmentOrDay value for MA rows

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

# Transformation
do.vst.trans = TRUE
do.log2.trans = FALSE

# Input format
countsTabMatrix.input = FALSE
countsSalmonTxi.input = FALSE
zUMI.input = TRUE


# Model formula (size factors and vst only, no test is run)
Walds.design = ~ mito.percentage.scaled + Patient + Method_Day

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
method.color.vec = c("3D" = "#606C9E", "2D" = "#9270A5", "MA" = "#870052")
stopifnot(all(method.order %in% names(method.color.vec)))

# One colour per donor (sorted donor IDs: 4, 5, 7)
sample.color.vec = c("#EDA840", "#5E9E82", "#ED7374")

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

# Adipogenic module score panel
Adipo.score.genes = c("PPARG", "CEBPA", "FABP4", "ADIPOQ", "PLIN1", "LPL",
                      "FASN", "ACACA", "DGAT1", "DGAT2", "SLC2A4")

# Donor-level analysis
Donor.overview.n.genes = 20 # genes per overview page

# Pan-endothelial markers (heatmaps and Endothelial_Score)
Endothelial.genes = c("PECAM1", "CDH5", "VWF", "KDR", "TEK", "TIE1", "CLDN5", "ESAM", "EMCN", "ERG",
    "ROBO4", "EGFL7", "SOX18", "FLT1")
Endothelial.reference = "Kalucka 2020 Cell; Schupp 2021 Circulation; Tabula Sapiens 2022 Science; Emont 2022 Nature; Vijay 2020 Nat Metab; Hildreth 2021 Nat Immunol"
stopifnot(!anyDuplicated(Endothelial.genes))

# Adipocyte markers, shown below the endothelial markers in an extra heatmap
Adipocyte.genes = c("ADIPOQ", "PLIN1", "LEP", "FABP4", "LPL")
stopifnot(!any(Adipocyte.genes %in% Endothelial.genes))

### DANGER ZONE - samples to exclude ###
remove.samples = NULL # Sample_IDs to exclude
remove.patients = NULL # Patient IDs to exclude, all samples of the patient
# remove.patients = 4
#########################################

# Run identifier
run.metrics = paste0(format(Sys.Date(), "%y%m%d"),
                     "_Individual_Matched_2D_3D_MA_MethodComparison",
                     "_LowCount_", low.count.limit)
run.metrics

########## END OF VARIABLE SETTING ##########

# Output folders
base.dir = paste0("Output_", run.metrics, "/")
QC.dir = Make.dir(paste0(base.dir, "1_QC"))
DEG.dir = Make.dir(paste0(base.dir, "2_DEG"))
Donor.dir = Make.dir(paste0(base.dir, "3_Donor_per_Method"))
Donor.gene.normcount.dir = Make.dir(paste0(Donor.dir, "Genes_NormCounts"))
Donor.overview.dir = Make.dir(paste0(Donor.dir, "Overview"))
print(paste("Output root:", base.dir))

## DATA LOADING

### Experimental design ###
# Read first: the count matrices are subset to these samples before merging
coldata = read.xlsx(xlsxFile = experimental.design.path, sheet = experimental.design.sheet,
                    rowNames = TRUE)
coldata$Sample_ID = rownames(coldata)
stopifnot(all(coldata$Method %in% method.order),
          all(c(donor.col, "Group", "Merged_Sample_ID") %in% colnames(coldata)))

# Keep the design table's own columns under clear names before deriving clean ones
coldata$Condition.raw = coldata$Group
coldata$Patient = as.character(coldata[[donor.col]])
if ("Original_Patient" %in% colnames(coldata)) {
  coldata$Original_Patient = as.character(coldata$Original_Patient)
}

# 3D medium from Merged_Sample_ID (3D_<medium>_<Condition>_<Patient>, e.g. 3D_HIHG_PMOS_7)
coldata$Medium = ifelse(coldata$Method == Method.3D,
                        sub(paste0("^", Method.3D, "_([^_]+)_.*$"), "\\1", coldata$Merged_Sample_ID),
                        NA)
if (any(!coldata$Medium[coldata$Method == Method.3D] %in% treatment.order)) {
  stop(paste0("Unknown 3D medium in Merged_Sample_ID: ",
              paste(unique(coldata$Medium[coldata$Method == Method.3D & !coldata$Medium %in% treatment.order]),
                    collapse = ", ")))
}

# Clean Condition (PMOS renamed to Case.name)
coldata$Condition = ifelse(coldata$Condition.raw %in% c(Case.name, Case.alias), Case.name,
                           ifelse(coldata$Condition.raw == Control.name, Control.name, NA))
if (any(is.na(coldata$Condition))) {
  stop(paste0("Unknown Control/PMOS label(s) in the design Group column: ",
              paste(unique(coldata$Condition.raw[is.na(coldata$Condition)]), collapse = ", ")))
}

# Each donor must carry ONE Condition across all its rows
condition.per.donor = tapply(coldata$Condition, coldata$Patient, function(x) length(unique(x)))
if (any(condition.per.donor > 1)) {
  bad.donors = names(condition.per.donor)[condition.per.donor > 1]
  print(coldata[coldata$Patient %in% bad.donors, c("Sample_ID", "Method", "Condition.raw", "Patient")])
  stop(paste0("Donor(s) ", paste(bad.donors, collapse = ", "),
              " have both Control and PMOS rows in the design table. Fix the Group column ",
              "(see the rows printed above) before running."))
}

# TreatmentOrDay: 3D = medium, 2D = day from the Sample_ID
coldata$TreatmentOrDay = ifelse(coldata$Method == Method.3D, coldata$Medium,
                                ifelse(coldata$Method == Method.2D,
                                       sub("^.*_(D[0-9]+)_.*$", "\\1", coldata$Sample_ID),
                                       MA.label))
message("TreatmentOrDay values by Method:")
print(table(coldata$Method, coldata$TreatmentOrDay))
stopifnot(all(coldata$TreatmentOrDay %in% c(treatment.order, day.order, MA.label)))

# Group (same labels as the 2D_3D_MA pipeline) and a unique per-sample plot label
coldata$Group = ifelse(coldata$Method == Method.MA,
                       paste0(coldata$Method, "_", coldata$Condition),
                       paste0(coldata$Method, "_", coldata$Condition, "_", coldata$TreatmentOrDay))
coldata$Plot_Label = paste0(coldata$Group, "_", coldata$Patient)
if (anyDuplicated(coldata$Plot_Label)) {
  stop(paste0("Duplicated Group x donor combination(s): ",
              paste(unique(coldata$Plot_Label[duplicated(coldata$Plot_Label)]), collapse = ", ")))
}

# Plot.Spearman.Correlation() needs columns named Condition and Treatment
coldata$Treatment = as.character(coldata$Method)

# Every patient to exclude must be in the experimental design
if (!all(remove.patients %in% coldata$Patient)) {
  stop(paste0("remove.patients not found in the Patient column: ",
      paste(setdiff(remove.patients, coldata$Patient), collapse = ", ")))
}
# Add the samples of the patients to exclude (Patient column of the experimental design)
remove.samples = c(remove.samples, coldata$Sample_ID[coldata$Patient %in% remove.patients])
if (length(remove.samples) > 0 && all(!is.na(remove.samples))) {
  message("REMOVING SELECTED SAMPLES FROM COLDATA")
  coldata = coldata[!coldata$Sample_ID %in% remove.samples, ]
}

message("Samples per donor x Method:")
print(table(coldata$Patient, coldata$Method))

### Read the zUMIs count matrices (3D and MA) ###
cts.list = list()
for (method.x in names(zUMI.count.matrix.path)) {
  print(paste0("Reading ", method.x, " zUMIs count matrix"))
  cts.list[[method.x]] = Generate.CTS(input.count.matrix = zUMI.count.matrix.path[[method.x]],
                                      input.barcode.table = zUMI.barcode.table.path[[method.x]],
                                      countsTabMatrix = countsTabMatrix.input,
                                      countsSalmonTxi = countsSalmonTxi.input,
                                      zUMI = zUMI.input,
                                      zUMI.exon_intron = keep.introns)$cts
}

### Read the pre-filtered 2D MegaBulk count matrix ###
cts.list[[Method.2D]] = as.matrix(readRDS(cts.2D.path))

### Keep only the design-table samples of each Method ###
# Keep only the matched samples
for (method.x in names(cts.list)) {
  samples.x = coldata$Sample_ID[coldata$Method == method.x]
  missing.x = setdiff(samples.x, colnames(cts.list[[method.x]]))
  if (length(missing.x) > 0) {
    stop(paste0(method.x, " sample(s) in the design table but not in the count matrix: ",
                paste(missing.x, collapse = ", ")))
  }
  print(paste0(method.x, ": keeping ", length(samples.x), " of ", ncol(cts.list[[method.x]]), " samples"))
  cts.list[[method.x]] = cts.list[[method.x]][, samples.x, drop = FALSE]
}

### Merge the three matrices on shared Ensembl IDs ###
cts.output = Merge.CTS.Mixed(cts.list = cts.list)
stopifnot(all(cts.output$Platform[coldata$Sample_ID] == coldata$Method))
cts = cts.output$cts[, coldata$Sample_ID, drop = FALSE]
print(paste("Merged count matrix:", ncol(cts), "samples x", nrow(cts), "genes"))

### Mitochondrial QC ###
mtDNA.QC = Calculate.mtDNA(cts.x = cts, species.ref = Ensembl.species)
ggsave2(plot = mtDNA.QC[[2]], filename = paste0(QC.dir, "mtDNA_percentage.pdf"),
        width = 9, height = 5, dpi = 700)
mtDNA.QC[[2]]

# Add mtDNA stats to coldata (matched by key, row order kept)
coldata$mito.percentage = mtDNA.QC[[1]]$mito.percentage[match(coldata$Sample_ID, mtDNA.QC[[1]]$sample)]
coldata$mito.percentage.scaled = scale(coldata$mito.percentage)[, 1]
stopifnot(identical(colnames(cts), rownames(coldata)))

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
coldata$Method_Day = ifelse(coldata$Method == Method.MA, Method.MA,
                            paste0(coldata$Method, "_", coldata$TreatmentOrDay))
method_day.levels = c(paste0(Method.2D, "_", day.order),
                      paste0(Method.3D, "_", treatment.order.plot),
                      Method.MA)
method_day.levels = method_day.levels[method_day.levels %in% unique(coldata$Method_Day)]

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
message("Sample counts per Method_Day x donor:")
print(table(coldata$Method_Day, coldata$Patient))

# Donor colours, named so every plot uses the same colour per donor
stopifnot(length(sample.color.vec) >= nlevels(coldata$Patient))
patient.color.vec = setNames(sample.color.vec[seq_len(nlevels(coldata$Patient))], levels(coldata$Patient))

# Plot order for the donor section: 2D, 3D, MA
donor.method.order = c(Method.2D, Method.3D, Method.MA)
donor.state.order = method_day.levels

# Donor colour vector of exact length for boxplotCounts.gene()
get.patient.color.vec = function(groups.x, coldata.x = coldata, color.vec = patient.color.vec) {
  patients.present = sort(unique(as.character(coldata.x$Patient[coldata.x$Group %in% groups.x])))
  unname(color.vec[patients.present])
}

## DESEQ2 DDS OBJECT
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


## QC - 2D, 3D AND MA IN THE SAME DONORS

### PCA - coloured by Method, shaped by Condition ###
PCA.data.method = plotPCA(dds.trans, intgroup = c("Method", "Condition", "Patient", "TreatmentOrDay"),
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

### PCA - coloured by Method, shaped by donor, labelled by Treatment/Day ###
# Donor-matched PCA: do samples cluster by Method or by donor?
p.PCA.Donor = ggplot(PCA.data.method, aes(x = PC1, y = PC2,
                                          colour = Method, shape = Patient)) +
  geom_point(size = 3.5, stroke = 1.2, alpha = 0.9) +
  ggrepel::geom_text_repel(aes(label = TreatmentOrDay), size = 3, max.overlaps = Inf, show.legend = FALSE) +
  scale_colour_manual(values = method.color.vec) +
  xlab(paste0("PC1: ", percentVar.method[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar.method[2], "% variance")) +
  coord_fixed() +
  labs(title = "PCA - Method x donor (top 500 variable genes)", shape = "Donor") +
  theme_cowplot()
ggsave2(plot = p.PCA.Donor,
        filename = paste0(QC.dir, "PCA_Method_Donor_top500.pdf"), width = 7.5, height = 6, dpi = 700)

### PCA - all Groups (existing Plot.PCA helper, Method-blocked colour vec) ###
# Group colours in plot order
group.color.vec.all = c(group.color.vec.2D, group.color.vec.3D, group.color.vec.MA)[group.levels]
stopifnot(!any(is.na(group.color.vec.all)))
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

### Euclidean distance heatmap - per Group and per sample ###
Euclidean.Distance.Group = plot.Euclidean.distances(dds.x = dds.trans, var.x = "Group")
Euclidean.Distance.Sample = plot.Euclidean.distances(dds.x = dds.trans, var.x = "Plot_Label")
ggsave2(plot = Euclidean.Distance.Group,
        filename = paste0(QC.dir, "Euclidean_distance_Groups_", trans.method, ".pdf"),
        width = 9, height = 8, dpi = 700)
ggsave2(plot = Euclidean.Distance.Sample,
        filename = paste0(QC.dir, "Euclidean_distance_Samples_", trans.method, ".pdf"),
        width = 9, height = 8, dpi = 700)

### Hierarchical clustering dendrogram - tips coloured by Method ###
# Tips labelled with Plot_Label (Group_donor)
sample.dist = dist(t(assay(dds.trans)))
attr(sample.dist, "Labels") = coldata$Plot_Label[match(labels(sample.dist), coldata$Sample_ID)]
hc = hclust(sample.dist, method = "average")
dend = as.dendrogram(hc)
method.by.label = setNames(as.character(coldata$Method), coldata$Plot_Label)
labels_colors(dend) = method.color.vec[method.by.label[labels(dend)]]
dend = set(dend, "labels_cex", 0.8)
pdf(paste0(QC.dir, "Hierarchical_clustering_dendrogram_Method_", trans.method, ".pdf"),
    width = 10, height = 7)
par(mar = c(12, 4, 3, 1))
plot(dend, main = paste0("Hierarchical clustering (", trans.method, ") - tip colour = culture Method"))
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
        round(min(corr.all$corr.matrix[lower.tri(corr.all$corr.matrix)]), 4), " - ",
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

## NORMALISED COUNTS AND VST MATRIX

# Size factors for the normalised counts used in the donor plots (no DESeq() fit)
dds = estimateSizeFactors(dds)

norm.counts = counts(dds, normalized = TRUE)
vst.mat = assay(dds.trans)


## DONOR-LEVEL EXPRESSION PER METHOD

# Expression of each donor across the Methods

### Genes of interest - each donor by Method ###
# One PDF per gene: boxplot per Method, one line per donor
Plot.Donor_by_Method(expr.mat = norm.counts, coldata.x = coldata, feature.vec = GOI.vec,
    method.col = "Method", donor.col = "Patient", shape.col = "Condition",
    method.order = donor.method.order, donor.color.vec = patient.color.vec,
    method.color.vec = method.color.vec, y.label = "Normalised counts", log.y = FALSE,
    file.prefix = "Donor_by_Method_NormCounts_", out.dir = Donor.gene.normcount.dir)

### Overview pages - every donor across all states ###
# GOI.vec in pages of Donor.overview.n.genes genes, one panel per gene
GOI.pages = split(GOI.vec, ceiling(seq_along(GOI.vec) / Donor.overview.n.genes))
for (page.i in seq_along(GOI.pages)) {
  page.start = (page.i - 1) * Donor.overview.n.genes + 1
  page.end = page.start + length(GOI.pages[[page.i]]) - 1
  Plot.Donor_Method.Overview(expr.mat = norm.counts, coldata.x = coldata,
      feature.vec = GOI.pages[[page.i]], x.col = "Method_Day", x.order = donor.state.order,
      donor.col = "Patient", donor.color.vec = patient.color.vec, y.label = "Normalised counts",
      log.y = FALSE, title.x = paste0("Genes of interest ", page.start, "-", page.end),
      out.dir = Donor.overview.dir)
}

## ADIPOGENIC MODULE SCORE

# Adipogenic score (Compute.Module_Score) across the Methods
Adipo.Score = Compute.Module_Score(dds.trans.x = dds.trans,
    gene.vec = Adipo.score.genes,
    score.name = "Adipogenic_Score",
    method = "zscore",
    group.col = "Method",
    group.color.vec = method.color.vec,
    group.level.order = donor.method.order,
    group.y = "Patient",
    sample.color.vec = patient.color.vec,
    out.dir = QC.dir)
# Adipo.Score$plot: boxplot per Method; $plot.lines: donors joined
Adipo.Score.df = Adipo.Score$score.df
Adipo.Score.mat = matrix(Adipo.Score$score[colnames(vst.mat)], nrow = 1,
                         dimnames = list("Adipogenic_Score", colnames(vst.mat)))
Plot.Donor_by_Method(expr.mat = Adipo.Score.mat,
                     coldata.x = coldata,
                     method.col = "Method",
                     donor.col = "Patient",
                     shape.col = "Condition",
                     method.order = donor.method.order,
                     donor.color.vec = patient.color.vec,
                     method.color.vec = method.color.vec,
                     y.label = "Adipogenic score (mean z-score)",
                     log.y = FALSE,
                     file.prefix = "Donor_by_Method_",
                     out.dir = Donor.dir)

### Statistical check - does the adipogenic score differ between Methods? ###
# Kruskal-Wallis across the Methods and BH-adjusted pairwise Wilcoxon
KW.Adipo.Method = kruskal.test(Adipogenic_Score ~ Method, data = Adipo.Score.df)
message("Adipogenic_Score - Kruskal-Wallis, Method (2D vs 3D vs MA): p = ",
        signif(KW.Adipo.Method$p.value, 3))

Adipo.Pairwise.Method = pairwise.wilcox.test(Adipo.Score.df$Adipogenic_Score,
                                             Adipo.Score.df$Method,
                                             p.adjust.method = "BH")
Adipo.Pairwise.Method.df = as.data.frame(as.table(Adipo.Pairwise.Method$p.value))
colnames(Adipo.Pairwise.Method.df) = c("Method_A", "Method_B", "P_adj")
Adipo.Pairwise.Method.df = Adipo.Pairwise.Method.df[!is.na(Adipo.Pairwise.Method.df$P_adj), ]
print(Adipo.Pairwise.Method.df)

# Donor x Method_Day score table (NA = no sample for that donor)
Adipo.Donor.mat = tapply(Adipo.Score.df$Adipogenic_Score,
                         list(Adipo.Score.df$Patient, Adipo.Score.df$Method_Day), mean)
Adipo.Donor.df = data.frame(Patient = rownames(Adipo.Donor.mat),
                            Condition = as.character(coldata$Condition[match(rownames(Adipo.Donor.mat), coldata$Patient)]),
                            round(Adipo.Donor.mat, 3),
                            check.names = FALSE, row.names = NULL)
print(Adipo.Donor.df)

# Friedman test over the states every donor has (donor = block)
complete.states = colnames(Adipo.Donor.mat)[colSums(is.na(Adipo.Donor.mat)) == 0]
if (length(complete.states) >= 2 && nrow(Adipo.Donor.mat) >= 2) {
  Friedman.Adipo = friedman.test(Adipo.Donor.mat[, complete.states, drop = FALSE])
  message("Adipogenic_Score - Friedman (donor-blocked) over ", paste(complete.states, collapse = ", "),
          ": p = ", signif(Friedman.Adipo$p.value, 3))
  Friedman.p = Friedman.Adipo$p.value
} else {
  Friedman.p = NA_real_
}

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
Add.Styled.Sheet(wb.adipo, "Donor_x_Method_Day", Adipo.Donor.df)
Add.Styled.Sheet(wb.adipo, "Pairwise_Wilcoxon_Method", Adipo.Pairwise.Method.df)
Add.Styled.Sheet(wb.adipo, "Omnibus_Tests",
                 data.frame(Test = c("Kruskal-Wallis (Method)",
                                     paste0("Friedman, donor-blocked (", paste(complete.states, collapse = ", "), ")")),
                            P_value = c(KW.Adipo.Method$p.value, Friedman.p)))
openxlsx::saveWorkbook(wb.adipo,
                       file = paste0(QC.dir, "Adipogenic_Score_Group_Comparison.xlsx"),
                       overwrite = TRUE)


## ENDOTHELIAL MARKERS - HEATMAP AND ENDOTHELIAL SCORE

# Endothelial signal in each system (MA from biopsies may carry endothelial cells)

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
    order.samples = timepoint.order.group, hierarchical.clustering = FALSE, height.x = 6, width.x = 8)
Do.Heatmap.fun(trans.df = dds.trans, x.name = "Endothelial_markers_AllGroups",
    selected.genes = endo.genes, reorder.col = TRUE, order.samples = timepoint.order.group,
    hierarchical.clustering = TRUE, height.x = 6, width.x = 8)

# Endothelial markers on top, adipocyte markers below
adipo.genes = intersect(Adipocyte.genes, rownames(dds.trans))
if (length(adipo.genes) < length(Adipocyte.genes)) {
  print(paste("Adipocyte markers not in dds:", paste(setdiff(Adipocyte.genes, adipo.genes), collapse = ", ")))
}
Do.Heatmap.fun(trans.df = dds.trans, x.name = "Endothelial_Adipocyte_markers_AllGroups",
    selected.genes = c(endo.genes, adipo.genes), reorder.col = TRUE, set_gaps_rows = length(endo.genes),
    set_gaps_cols = gap.method, order.samples = timepoint.order.group, hierarchical.clustering = FALSE,
    height.x = 7, width.x = 8)
Do.Heatmap.fun(trans.df = dds.trans, x.name = "Endothelial_Adipocyte_markers_AllGroups",
               selected.genes = c(endo.genes, adipo.genes), reorder.col = TRUE, set_gaps_rows = length(endo.genes),
               set_gaps_cols = gap.method, order.samples = timepoint.order.group, hierarchical.clustering = TRUE,
               height.x = 7, width.x = 8)

### Endothelial score ###
# Endothelial_Score, same approach as the adipogenic score
Endo.Score = Compute.Module_Score(dds.trans.x = dds.trans, gene.vec = Endothelial.genes,
    score.name = "Endothelial_Score", method = "zscore", group.col = "Method",
    group.color.vec = method.color.vec, group.level.order = donor.method.order,
    group.y = "Patient", sample.color.vec = patient.color.vec, out.dir = QC.dir)
# Endo.Score$plot: boxplot per Method; $plot.lines: donors joined
Endo.Score.df = Endo.Score$score.df
Endo.Score.mat = matrix(Endo.Score$score[colnames(vst.mat)], nrow = 1,
    dimnames = list("Endothelial_Score", colnames(vst.mat)))
Plot.Donor_by_Method(expr.mat = Endo.Score.mat, coldata.x = coldata, method.col = "Method",
    donor.col = "Patient", shape.col = "Condition", method.order = donor.method.order,
    donor.color.vec = patient.color.vec, method.color.vec = method.color.vec,
    y.label = "Endothelial score (mean z-score)", log.y = FALSE, file.prefix = "Donor_by_Method_",
    out.dir = Donor.dir)

### Statistical check - does the endothelial score differ between Methods? ###
# Same tests as the adipogenic score
KW.Endo.Method = kruskal.test(Endothelial_Score ~ Method, data = Endo.Score.df)
message("Endothelial_Score - Kruskal-Wallis, Method (2D vs 3D vs MA): p = ", signif(KW.Endo.Method$p.value, 3))

Endo.Pairwise.Method = pairwise.wilcox.test(Endo.Score.df$Endothelial_Score, Endo.Score.df$Method,
    p.adjust.method = "BH")
Endo.Pairwise.Method.df = as.data.frame(as.table(Endo.Pairwise.Method$p.value))
colnames(Endo.Pairwise.Method.df) = c("Method_A", "Method_B", "P_adj")
Endo.Pairwise.Method.df = Endo.Pairwise.Method.df[!is.na(Endo.Pairwise.Method.df$P_adj), ]
print(Endo.Pairwise.Method.df)

# Donor x Method_Day score table (NA = no sample for that donor)
Endo.Donor.mat = tapply(Endo.Score.df$Endothelial_Score,
    list(Endo.Score.df$Patient, Endo.Score.df$Method_Day), mean)
Endo.Donor.df = data.frame(Patient = rownames(Endo.Donor.mat),
    Condition = as.character(coldata$Condition[match(rownames(Endo.Donor.mat), coldata$Patient)]),
    round(Endo.Donor.mat, 3), check.names = FALSE, row.names = NULL)
print(Endo.Donor.df)

# Friedman test over the states every donor has (donor = block)
complete.states.endo = colnames(Endo.Donor.mat)[colSums(is.na(Endo.Donor.mat)) == 0]
if (length(complete.states.endo) >= 2 && nrow(Endo.Donor.mat) >= 2) {
  Friedman.Endo = friedman.test(Endo.Donor.mat[, complete.states.endo, drop = FALSE])
  message("Endothelial_Score - Friedman (donor-blocked) over ", paste(complete.states.endo, collapse = ", "),
      ": p = ", signif(Friedman.Endo$p.value, 3))
  Friedman.Endo.p = Friedman.Endo$p.value
} else {
  Friedman.Endo.p = NA_real_
}

Endo.Group.summary = Endo.Score.df %>%
  dplyr::group_by(Method, Group) %>%
  dplyr::summarise(N = dplyr::n(), Mean_Score = mean(Endothelial_Score),
      Median_Score = median(Endothelial_Score), SD_Score = sd(Endothelial_Score), .groups = "drop")

wb.endo.score = openxlsx::createWorkbook()
Add.Styled.Sheet(wb.endo.score, "Per_Sample_Score", Endo.Score.df)
Add.Styled.Sheet(wb.endo.score, "Group_Summary", as.data.frame(Endo.Group.summary))
Add.Styled.Sheet(wb.endo.score, "Donor_x_Method_Day", Endo.Donor.df)
Add.Styled.Sheet(wb.endo.score, "Pairwise_Wilcoxon_Method", Endo.Pairwise.Method.df)
Add.Styled.Sheet(wb.endo.score, "Omnibus_Tests",
    data.frame(Test = c("Kruskal-Wallis (Method)",
                        paste0("Friedman, donor-blocked (", paste(complete.states.endo, collapse = ", "), ")")),
        P_value = c(KW.Endo.Method$p.value, Friedman.Endo.p)))
Add.Styled.Sheet(wb.endo.score, "Score_genes",
    data.frame(GeneName = Endothelial.genes, Used_in_score = Endothelial.genes %in% Endo.Score$genes.used,
        Reference = Endothelial.reference))
openxlsx::saveWorkbook(wb.endo.score, file = paste0(QC.dir, "Endothelial_Score_Group_Comparison.xlsx"),
    overwrite = TRUE)


message("Done. See ", base.dir, " for all outputs; the donor plots are in ", Donor.dir)
message("Remember: donor 7 is the only PCOS donor, and Method is confounded with ",
        "sequencing run (caveats 1-2).")
