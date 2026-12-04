## AdipoOdyssey_tools.R
# Functions for the AdipoOdyssey bulk RNA-seq (DESeq2) pipelines. Every driver script sources this file.
# SECTION 0-13 one experiment, SECTION 14-23 comparison of experiments or Methods,
# SECTION 24 donor plots.
# Globals from the driver: p.value.cutoff, p.adj.cutoff, log2FC.cutoff and the output folders.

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
library("reformulas")
library("variancePartition")
library("ggrepel")
library("corrplot")


## SECTION 0: SHARED UTILITIES

# Directory creation helper
Make.dir = function(path.x) {
  if (!dir.exists(path.x)) {
    dir.create(path.x, recursive = TRUE)
    print(paste0("Created directory: ", path.x))
  }
  return(paste0(path.x, "/"))
}

# Styled Excel workbook helper
Add.Styled.Sheet = function(wb.x, sheet.name, data.x) {

  if (is.null(data.x) || nrow(data.x) == 0) {
    print(paste("No data for sheet", sheet.name, "— skipping"))
    return(invisible(wb.x))
  }

  # Truncate sheet name to Excel 31-character limit
  sheet.name = substr(sheet.name, 1, 31)

  addWorksheet(wb.x, sheet.name)
  writeData(wb.x, sheet.name, data.x)

  header.style = createStyle(fontColour = "white",
      fgFill = "#2c5f8a",
      halign = "CENTER",
      fontName = "Arial",
      fontSize = 10,
      textDecoration = "bold",
      border = "Bottom",
      borderColour = "white")

  addStyle(wb.x, sheet.name, header.style,
           rows = 1, cols = 1:ncol(data.x), gridExpand = TRUE)
  setColWidths(wb.x, sheet.name,
               cols = 1:ncol(data.x), widths = "auto")

  return(invisible(wb.x))
}


## SECTION 1: COUNT MATRIX INPUT / PROCESSING

# Build a count matrix from zUMI, Salmon, or a table input
Generate.CTS = function(input.count.matrix = NULL, input.barcode.table = NULL,
                        countsTabMatrix = FALSE, countsSalmonTxi = FALSE, zUMI = FALSE,
                        zUMI.exon_intron = FALSE, tab.seperator = "\t",
                        convert.barcodes = TRUE) {

  n.true = sum(c(countsTabMatrix, countsSalmonTxi, zUMI))
  if (n.true != 1) {
    stop("Exactly one of countsTabMatrix, countsSalmonTxi, or zUMI must be TRUE")
  }

  if (countsTabMatrix && !countsSalmonTxi && !zUMI) {
    print("Input from countsTabMatrix")
    cts = read.table(file = input.count.matrix, sep = tab.seperator, header = TRUE)
    rownames(cts) = cts[, 1]
    cts = cts[, -1]

  } else if (countsSalmonTxi && !zUMI && !countsTabMatrix) {
    print("Input from countsSalmonTxi")
    cts = readRDS(input.count.matrix)

  } else if (zUMI && !countsTabMatrix && !countsSalmonTxi) {
    print("Input from zUMI")
    cts = readRDS(input.count.matrix)
    if (!zUMI.exon_intron) {
      cts = as.matrix(cts$umicount$exon$all)
    } else {
      cts = as.matrix(cts$umicount$inex$all)
    }
  }

  if (convert.barcodes) {
    bc.table = read_tsv(input.barcode.table)
    bc.sample = setNames(bc.table$sample, bc.table$barcode)
    colnames(cts) = bc.sample[colnames(cts)]
    cts = cts[, !is.na(colnames(cts))]
  }

  LibSize.prefiltering = colSums(cts)
  output.list = list("cts" = cts, "LibSize.prefiltering" = LibSize.prefiltering)
  return(output.list)
}

# Merge multiple count matrices into one
Merge.CTS = function(input.count.matrix.list = NULL, input.barcode.table.list = NULL,
                     countsTabMatrix = FALSE, countsSalmonTxi = FALSE, zUMI = FALSE,
                     zUMI.exon_intron = FALSE,
                     keep.Only_Common_Genes = FALSE) {

  if (length(input.count.matrix.list) != length(input.barcode.table.list)) {
    print("The length of input count matrix and barcode tables are not the same")
    return()
  }

  n.true = sum(c(countsTabMatrix, countsSalmonTxi, zUMI))
  if (n.true != 1) {
    stop("Exactly one of countsTabMatrix, countsSalmonTxi, or zUMI must be TRUE")
  }

  Output.cts = list()

  for (run.i in seq_along(input.count.matrix.list)) {

    if (countsTabMatrix && !countsSalmonTxi && !zUMI) {
      print("Input from countsTabMatrix")
      cts = read.table(file = input.count.matrix.list[run.i], sep = "\t", header = TRUE)
      rownames(cts) = cts[, 1]
      cts = cts[, -1]

    } else if (countsSalmonTxi && !zUMI && !countsTabMatrix) {
      print("Input from countsSalmonTxi")
      cts = readRDS(input.count.matrix.list[run.i])

    } else if (zUMI && !countsTabMatrix && !countsSalmonTxi) {
      print("Input from zUMI")
      cts = readRDS(input.count.matrix.list[run.i])
      if (!zUMI.exon_intron) {
        cts = as.matrix(cts$umicount$exon$all)
      } else {
        cts = as.matrix(cts$umicount$inex$all)
      }
      bc.table = read_tsv(input.barcode.table.list[run.i])
      bc.sample = setNames(bc.table$sample, bc.table$barcode)
      colnames(cts) = bc.sample[colnames(cts)]
      cts = cts[, !is.na(colnames(cts))]
    }

    Output.cts[[paste0("CTS_#", run.i)]] = cts
  }

  common.genes = Reduce(intersect, lapply(Output.cts, rownames))
  Output.cts = lapply(Output.cts, function(x) x[common.genes, ])
  cts = do.call(cbind, Output.cts)

  if (countsTabMatrix && !countsSalmonTxi && !zUMI) {
    LibSize.prefiltering = colSums(cts)
  } else if (countsSalmonTxi && !zUMI && !countsTabMatrix) {
    LibSize.prefiltering = colSums(cts$counts)
  } else if (zUMI && !countsTabMatrix && !countsSalmonTxi) {
    LibSize.prefiltering = colSums(cts)
  }

  output.list = list("cts" = cts, "LibSize.prefiltering" = LibSize.prefiltering)
  return(output.list)
}


# Calculate mitochondrial read percentage per sample
Calculate.mtDNA = function(cts.x, species.ref = "Human", mtDNA.threshold = 10) {

  require(AnnotationDbi)
  require(ggplot2)
  require(cowplot)

  if (species.ref == "Human") {
    if (!requireNamespace("org.Hs.eg.db", quietly = TRUE))
      stop("Install org.Hs.eg.db: BiocManager::install('org.Hs.eg.db')")
    require(org.Hs.eg.db)
    orgDb = org.Hs.eg.db
    symbol_col = "SYMBOL"
    print("Using Human annotation database (org.Hs.eg.db)")
  } else if (species.ref == "Mouse") {
    if (!requireNamespace("org.Mm.eg.db", quietly = TRUE))
      stop("Install org.Mm.eg.db: BiocManager::install('org.Mm.eg.db')")
    require(org.Mm.eg.db)
    orgDb = org.Mm.eg.db
    symbol_col = "SYMBOL"
    print("Using Mouse annotation database (org.Mm.eg.db)")
  } else {
    stop("species.ref must be 'Human' or 'Mouse'")
  }

  gene.ensembl = rownames(cts.x)
  gene.ensembl_clean = sub("\\..*", "", gene.ensembl)
  cat("   Total genes in count matrix:", length(gene.ensembl_clean), "\n\n")

  annot.success = FALSE
  tryCatch({
    annot = AnnotationDbi::select(orgDb,
                                  keys = gene.ensembl_clean,
                                  columns = c("ENSEMBL", symbol_col, "CHR"),
                                  keytype = "ENSEMBL")
    colnames(annot) = c("ENSEMBL", "SYMBOL", "CHROMOSOME")
    annot = annot[!is.na(annot$ENSEMBL) & annot$ENSEMBL != "", ]
    annot = annot[!duplicated(annot$ENSEMBL), ]
    match.idx = match(gene.ensembl_clean, annot$ENSEMBL)
    gene.anno = data.frame(ensembl_id_versioned = gene.ensembl,
        ensembl_id = gene.ensembl_clean,
        gene_symbol = annot$SYMBOL[match.idx],
        chromosome = annot$CHROMOSOME[match.idx],
        stringsAsFactors = FALSE)
    gene.anno$is_mito = gene.anno$chromosome %in% c("MT", "M") & !is.na(gene.anno$chromosome)
    annot.success = TRUE
    cat("   Annotation method: AnnotationDbi\n")
  }, error = function(e) cat("   Falling back to Ensembl ID pattern matching\n"))

  if (!annot.success) {
    gene.anno = data.frame(ensembl_id_versioned = gene.ensembl,
        ensembl_id = gene.ensembl_clean,
        gene_symbol = NA_character_,
        chromosome = NA_character_,
        stringsAsFactors = FALSE)
    if (species.ref == "Human") {
      gene.anno$is_mito = grepl("^ENSG00000(198[0-9]{3}|209[0-9]{3}|210[0-9]{3}|211[0-9]{3}|212[0-9]{3}|228253)$",
          gene.ensembl_clean)
    } else {
      gene.anno$is_mito = grepl("^ENSMUSG0000006[45][0-9]{3}$", gene.ensembl_clean)
    }
  }

  is.mito = gene.anno$is_mito
  n.mito = sum(is.mito, na.rm = TRUE)
  cat("   Mitochondrial genes detected:", n.mito, "\n")

  if (n.mito > 0) {
    mito.genes = gene.anno$gene_symbol[is.mito]
    mito.genes = mito.genes[!is.na(mito.genes)]
    if (length(mito.genes) > 0) {
      cat("   MT gene symbols:", paste(head(mito.genes, 20), collapse = ", "))
      if (length(mito.genes) > 20) cat(", ...")
      cat("\n\n")
    }
  } else {
    cat("   WARNING: No mitochondrial genes found!\n\n")
  }

  total.counts = colSums(cts.x)
  mito.counts = colSums(cts.x[is.mito, , drop = FALSE])
  mito.percentage = (mito.counts / total.counts) * 100

  mito.stats = data.frame(sample = names(total.counts),
      total.counts = as.integer(total.counts),
      mito.counts = as.integer(mito.counts),
      mito.percentage = round(mito.percentage, 2),
      stringsAsFactors = FALSE)
  rownames(mito.stats) = NULL

  cat("\n===== RESULTS =====\n\n")
  cat("Mitochondrial Percentage Summary:\n")
  cat("  Mean:   ", sprintf("%.2f%%", mean(mito.percentage)), "\n")
  cat("  Median: ", sprintf("%.2f%%", median(mito.percentage)), "\n")
  cat("  Min:    ", sprintf("%.2f%%", min(mito.percentage)), "\n")
  cat("  Max:    ", sprintf("%.2f%%", max(mito.percentage)), "\n\n")

  high.mito_samples = mito.stats$sample[mito.stats$mito.percentage > mtDNA.threshold]
  if (length(high.mito_samples) > 0) {
    cat("WARNING: Samples with >", mtDNA.threshold, "% mitochondrial reads:\n")
    for (s in high.mito_samples)
      cat("  -", s, sprintf("(%.2f%%)", mito.stats$mito.percentage[mito.stats$sample == s]), "\n")
  } else {
    cat("All samples have <", mtDNA.threshold, "% mitochondrial reads\n\n")
  }

  plot.x = ggplot(mito.stats, aes(x = sample, y = mito.percentage)) +
    geom_col(fill = "#2c5f8a", alpha = 0.85, width = 0.7) +
    geom_hline(yintercept = mtDNA.threshold, linetype = "dashed",
               colour = "#CC0000", linewidth = 0.8) +
    geom_text(aes(label = sprintf("%.1f%%", mito.percentage)),
              vjust = -0.4, size = 2.8, fontface = "bold") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    labs(title = "Mitochondrial gene expression per sample",
        x = NULL, y = "% Mitochondrial reads") +
    theme_cowplot() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

  n_mapped = sum(!is.na(gene.anno$gene_symbol))
  pct_mapped = round(n_mapped / length(gene.ensembl_clean) * 100, 1)
  cat("Mapping Statistics:\n")
  cat(paste0("   Mapped ", n_mapped, " genes (", pct_mapped, "%)\n"))
  cat(paste0("   Unmapped: ", sum(is.na(gene.anno$gene_symbol)), " genes\n\n"))

  output.list = list(Stats = mito.stats, mtDNA.plot = plot.x, gene.anno = gene.anno)
  return(output.list)
}


## SECTION 2: DESeq2 OBJECT GENERATION & QC

# Build a DESeq2 dds object from counts and coldata
Generate.DDS = function(cts.x = cts, coldata.x = coldata,
                        dds.design = ~ Group, countsSalmonTxi = FALSE) {

  if (!countsSalmonTxi) {
    print("DDS from count matrix")
    dds = DESeqDataSetFromMatrix(countData = cts.x,
                                 colData = coldata.x,
                                 design = dds.design)
  } else {
    print("DDS from Salmon using tximport")
    dds = DESeqDataSetFromTximport(txi = cts.x,
                                   colData = coldata.x,
                                   design = dds.design)
  }

  print("DDS object generated")
  return(dds)
}

# Partition expression variance across model terms
Do.Variance_Partition = function(dds.x = dds, coldata.x = coldata,
                                 formula.x = ~ Timepoint + Condition, n = 1000) {

  dds.x = estimateSizeFactors(dds.x)
  isexpr = rowSums(fpm(dds.x) > 1) >= 0.5 * ncol(dds.x)
  quantLog = log2(fpm(dds.x)[isexpr, ] + 1)

  print(paste0("Do.Variance_Partition: ", sum(isexpr), " of ", nrow(dds.x),
               " genes pass the expression filter"))

  has.random.effect = grepl("\\|", paste(deparse(formula.x), collapse = " "))
  print(paste0("Model type: ", if (has.random.effect) "mixed model (lmer)" else "fixed-effects (lm)",
               " | formula: ", paste(deparse(formula.x), collapse = " ")))

  lmer.warnings = character(0)
  varPart = withCallingHandlers(fitExtractVarPartModel(quantLog, formula.x, coldata.x),
      warning = function(w) {
        lmer.warnings <<- c(lmer.warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      })

  if (length(lmer.warnings) > 0) {
    warn.tab = table(lmer.warnings)
    message("Do.Variance_Partition: ", length(lmer.warnings),
            " fitting warning(s) across ", nrow(quantLog), " genes (",
            length(warn.tab), " distinct message(s)) — most likely near-singular",
            " fits from few levels of a random-effect grouping variable:")
    for (msg.x in names(warn.tab)) {
      message("  [", warn.tab[[msg.x]], "x] ", msg.x)
    }
  }

  sort.varPart = sortCols(varPart)

  barplot.x = plotPercentBars(sort.varPart[1:10, ])
  vlnplot.x = plotVarPart(sort.varPart)

  ggsave2(plot = barplot.x, filename = paste0(QC.dir, "Variance_Partitioning_genes_barplot.pdf"))
  ggsave2(plot = vlnplot.x, filename = paste0(QC.dir, "Variance_Partitioning_Variable_violinplot.pdf"))

  output.list = list("Variance_matrix" = sort.varPart,
                     "Gene_variance_barplot" = barplot.x,
                     "Variable_variance_violinplot" = vlnplot.x,
                     "Fit_warnings" = lmer.warnings)
  return(output.list)
}


# Plot total library sizes per sample
Plot.Total_counts = function(dds.x) {

  LibSize.count = enframe(colSums(dds.x@assays@data$counts),
                          name = "Sample", value = "LibrarySize")

  plot.x = ggplot(LibSize.count, aes(x = Sample, y = LibrarySize)) +
    geom_col(fill = "#2c5f8a", width = 0.75) +
    scale_y_continuous(labels = scales::label_comma(),
                       expand = expansion(mult = c(0, 0.08))) +
    labs(title = "Library sizes per sample", x = NULL, y = "Library size (counts)") +
    theme_cowplot() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

  out.list = list("Library_size.table" = LibSize.count, "Library_size.plot" = plot.x)
  return(out.list)
}

# Plot mean gene count distribution before/after filtering
Plot.Mean_Gene_Count = function(dds.x, dashed.line = NULL) {

  count.matrix = rowMeans(dds.x@assays@data$counts)
  count.matrix = count.matrix[!is.na(count.matrix)]
  summarized.count = summary(count.matrix)
  log_count.matrix = log2(count.matrix + 1)

  df.raw = data.frame(mean = count.matrix)
  df.log2 = data.frame(log2_mean = log_count.matrix)

  if (!is.null(dashed.line)) {
    dashed.line.log2 = log2(dashed.line + 1)

    plot.count = ggplot(df.raw, aes(x = mean)) +
      geom_density(fill = "#4DBBD5", alpha = 0.55) +
      geom_vline(xintercept = dashed.line,
                 colour = "#CC0000", linetype = "dashed", linewidth = 0.8) +
      labs(title = "Density of mean counts", x = "Mean count", y = "Density") +
      theme_cowplot()

    plot.log2 = ggplot(df.log2, aes(x = log2_mean)) +
      geom_density(fill = "#4DBBD5", alpha = 0.55) +
      geom_vline(xintercept = dashed.line.log2,
                 colour = "#CC0000", linetype = "dashed", linewidth = 0.8) +
      labs(title = "Density of log2(mean counts + 1)",
           x = "log2(mean count + 1)", y = "Density") +
      theme_cowplot()
  } else {

    plot.count = ggplot(df.raw, aes(x = mean)) +
      geom_density(fill = "#4DBBD5", alpha = 0.55) +
      labs(title = "Density of mean counts", x = "Mean count", y = "Density") +
      theme_cowplot()

    plot.log2 = ggplot(df.log2, aes(x = log2_mean)) +
      geom_density(fill = "#4DBBD5", alpha = 0.55) +
      labs(title = "Density of log2(mean counts + 1)",
           x = "log2(mean count + 1)", y = "Density") +
      theme_cowplot()
  }


  out.list = list("Count.plot" = plot.count, "Log2.plot" = plot.log2,
                  "Summary.count" = summarized.count)
  return(out.list)
}

# Remove low-count genes from a dds object
dds.remove_low_count = function(dds.x, counts.limit = 10, group.size.limit = 3) {
  keep.rows = rowSums(counts(dds.x) >= counts.limit) >= group.size.limit
  dds.x = dds.x[keep.rows, ]
  return(dds.x)
}


## SECTION 3: GENE ID CONVERSION


# Convert Ensembl IDs to gene symbols in a dds object
DDS.Ensembl.converter = function(dds.x,
                                 convert.Ensembl.GeneSymbol = FALSE,
                                 zUMI.genename.table = NULL,
                                 countsTabMatrix = FALSE,
                                 countsSalmonTxi = FALSE,
                                 zUMI = FALSE,
                                 Ensembl.Ref = NULL,
                                 remove.non.protein.coding = FALSE,
                                 remove.pseudogenes = TRUE,
                                 do.local = FALSE) {

  if (!convert.Ensembl.GeneSymbol) {

    if (zUMI && !countsTabMatrix) {
      print("Using zUMI genename table")
      genename.zUMI = read.table(file = zUMI.genename.table, header = TRUE)
      match_index = match(rownames(dds.x), genename.zUMI$gene_id)
      rownames(dds.x) = genename.zUMI$gene_name[match_index]
    }

  } else {

    rownames(dds.x) = sub("\\..*", "", rownames(dds.x))
    dds.ensembl = rownames(dds.x)

    if (do.local) {
      print("Using local annotation database (org.db)")
      if (Ensembl.Ref == "Human") {
        library(org.Hs.eg.db)
        orgdb = org.Hs.eg.db
      } else if (Ensembl.Ref == "Mouse") {
        library(org.Mm.eg.db)
        orgdb = org.Mm.eg.db
      } else {
        stop("Ensembl.Ref must be 'Human' or 'Mouse'")
      }

      annot = tryCatch(AnnotationDbi::select(orgdb, keys = dds.ensembl,
                                             columns = c("SYMBOL", "GENETYPE"), keytype = "ENSEMBL"),
          error = function(e) { message("org.db error: ", e$message); NULL })
      if (is.null(annot) || nrow(annot) == 0) stop("No annotations retrieved from local database.")
      colnames(annot) = c("ENSEMBL", "SYMBOL", "BIOTYPE")
      annot = annot[!is.na(annot$SYMBOL) & annot$SYMBOL != "", ]
      annot = annot[!duplicated(annot$ENSEMBL), ]
      print(paste0("Retrieved annotations for ", nrow(annot), " genes"))

    } else {
      if (Ensembl.Ref == "Human") {
        dataset = "hsapiens_gene_ensembl"
        attr_symbol = "hgnc_symbol"
      } else if (Ensembl.Ref == "Mouse") {
        dataset = "mmusculus_gene_ensembl"
        attr_symbol = "mgi_symbol"
      } else {
        stop("Ensembl.Ref must be 'Human' or 'Mouse'")
      }

      library(biomaRt)
      mart = useEnsembl(biomart = "genes", dataset = dataset)
      annot = getBM(attributes = c("ensembl_gene_id", attr_symbol, "gene_biotype"),
                    filters = "ensembl_gene_id", values = dds.ensembl, mart = mart)
      if (nrow(annot) == 0) {
        message("No annotations found — retrying with Ensembl archive v105...")
        mart = useMart("ENSEMBL_MART_ENSEMBL", dataset = dataset,
                       host = "https://nov2021.archive.ensembl.org")
        annot = getBM(attributes = c("ensembl_gene_id", attr_symbol, "gene_biotype"),
                      filters = "ensembl_gene_id", values = dds.ensembl, mart = mart)
      }
      colnames(annot) = c("ENSEMBL", "SYMBOL", "BIOTYPE")
      annot = annot[annot$ENSEMBL != "" & annot$SYMBOL != "", ]
      annot = annot[!duplicated(annot$ENSEMBL), ]
    }

    if (remove.non.protein.coding) {
      print("Filtering out non-protein-coding genes...")
      before = nrow(annot)
      biotype.label = if (do.local) "protein-coding" else "protein_coding"
      annot = annot[annot$BIOTYPE == biotype.label, ]
      print(paste0("Removed ", before - nrow(annot), " non-protein-coding genes"))
    }

    # Remove pseudogenes but keep ncRNA (only when remove.non.protein.coding = FALSE)
    if (remove.pseudogenes && !remove.non.protein.coding) {
      print("Removing pseudogenes while preserving ncRNA...")
      before = nrow(annot)

      # Correct Ensembl/Bioconductor pseudogene biotype labels
      pseudogene_types = c("pseudogene",
          "processed_pseudogene",
          "unprocessed_pseudogene",
          "transcribed_processed_pseudogene",
          "transcribed_unprocessed_pseudogene",
          "transcribed_unitary_pseudogene",
          "polymorphic_pseudogene",
          "unitary_pseudogene",
          "IG_pseudogene",
          "TR_pseudogene",
          "rRNA_pseudogene",
          "pseudo") # org.db local biotype label

      annot = annot[!annot$BIOTYPE %in% pseudogene_types, ]

      n_removed_biotype = before - nrow(annot)
      if (n_removed_biotype > 0) {
        print(paste0("Removed ", n_removed_biotype, " pseudogene entries"))
      }
    }

    # Map symbols back to DDS object
    dds.symbols = annot$SYMBOL[match(dds.ensembl, annot$ENSEMBL)]
    valid = !is.na(dds.symbols)
    dds.x = dds.x[valid, ]
    rownames(dds.x) = dds.symbols[valid]
    print(paste0("Mapped ", sum(valid), " genes (",
                 round(sum(valid) / length(dds.ensembl) * 100, 1), "%)"))

  }

  return(dds.x)
}

# Remove mitochondrial and ribosomal RNA genes
Remove.mtDNA_rRNA = function(dds.x) {

  gene_names = rownames(dds.x)
  mt_genes = grep("^MT-|^mt-", gene_names, value = TRUE)
  rrna_patterns = paste(c("^RNA5S", "^RNA18S", "^RNA28S", "^RN7S", "^RNA7SL",
                          "^RMRP", "rRNA", "^Rn5s", "^Rn18s", "^Rn28s"), collapse = "|")
  rrna_genes = grep(rrna_patterns, gene_names, value = TRUE, ignore.case = TRUE)
  genes_to_remove = unique(c(mt_genes, rrna_genes))

  if (length(genes_to_remove) > 0) {
    message(paste("Removing", length(mt_genes), "mitochondrial genes"))
    message(paste("Removing", length(rrna_genes), "ribosomal RNA genes"))
    dds.filtered = dds.x[!rownames(dds.x) %in% genes_to_remove, ]
    return(dds.filtered)
  } else {
    message("No MT/rRNA genes found")
    return(dds.x)
  }
}


# Keep only the highest-expressed duplicate gene symbol
Keep.highest.duplicate.gene = function(dds.x) {

  gene_means = rowMeans(counts(dds.x, normalized = FALSE))

  df.x = data.frame(gene = rownames(dds.x),
      mean_expr = gene_means,
      row_index = seq_len(nrow(dds.x)),
      stringsAsFactors = FALSE)

  keep_indices = df.x %>%
    group_by(gene) %>%
    arrange(desc(mean_expr), row_index) %>%
    slice(1) %>%
    ungroup() %>%
    pull(row_index)

  # Report any ties that were broken
  tie_genes = df.x %>%
    group_by(gene) %>%
    filter(n() > 1) %>%
    summarise(n_dups = n(),
              max_expr = max(mean_expr),
              n_at_max = sum(mean_expr == max(mean_expr)),
              .groups = "drop") %>%
    filter(n_at_max > 1)

  if (nrow(tie_genes) > 0) {
    message("Tiebreaker applied for ", nrow(tie_genes), " gene(s) with equal mean expression:")
    print(tie_genes)
  }

  dds.x = dds.x[keep_indices, ]
  return(dds.x)
}


## SECTION 4: PCA & DIMENSIONALITY REDUCTION


# PCA plot (default, custom colours, and labelled variants)
Plot.PCA = function(PCA.x = PCA.data,
                    set.group = "group",
                    percent.x = percentVar,
                    PCn,
                    trans.x = "NA",
                    default.colors = NULL,
                    custom.group.col.vec = NULL,
                    custom.sample.col.vec = NULL,
                    custom.shapes = NULL,
                    draw.ellipse = FALSE, # Ellipse parameters
                    ellipse.groups = NULL,
                    ellipse.type = "norm",
                    ellipse.level = 0.95,
                    ellipse.alpha = 0.12,
                    ellipse.linewidth = 0.8,
                    ellipse.linetype = "dashed"
) {

  if (!set.group %in% colnames(PCA.x)) {
    warning(paste0("Column '", set.group, "' not found. Falling back to 'group'."))
    set.group = "group"
  }
  group.var = PCA.x[[set.group]]
  n.groups = length(unique(group.var))

  # Colour palette
  if (is.null(default.colors)) {
    if (n.groups <= 6)
      default.colors = c("#00A087FF", "#E64B35FF", "#4DBBD5FF", "#3C5488FF", "#F39B7FFF", "#8491B4FF")[1:n.groups]
    else if (n.groups <= 12)
      default.colors = RColorBrewer::brewer.pal(n.groups, "Set3")
    else
      default.colors = colorRampPalette(RColorBrewer::brewer.pal(12, "Set3"))(n.groups)
  } else if (length(default.colors) < n.groups) {
    default.colors = colorRampPalette(default.colors)(n.groups)
  }

  if (is.null(custom.group.col.vec)) {
    custom.group.col.vec = default.colors
  } else if (length(custom.group.col.vec) < n.groups) {
    custom.group.col.vec = colorRampPalette(custom.group.col.vec)(n.groups)
  }

  # Shapes
  if (is.null(custom.shapes)) {
    if (n.groups <= 6) custom.shapes = c(16, 17, 15, 18, 3, 4)[1:n.groups]
    else custom.shapes = rep(c(16, 17, 15, 18, 3, 4, 8, 0, 1, 2, 5, 6), length.out = n.groups)
  } else if (length(custom.shapes) < n.groups) {
    custom.shapes = rep(custom.shapes, length.out = n.groups)
  }

  PCA.plot.data = PCA.x
  PCA.plot.data$plot_group = group.var

  # Ellipse helper
  make_ellipse_layer = function(col.vec) {

    ellipse.data = PCA.plot.data

    if (!is.null(ellipse.groups)) {
      ellipse.data$plot_group = ifelse(as.character(ellipse.data$plot_group) %in% ellipse.groups,
          as.character(ellipse.data$plot_group),
          NA_character_)
    }

    stat_ellipse(data = ellipse.data,
        aes(PC1, PC2, colour = plot_group, fill = plot_group),
        type = ellipse.type,
        level = ellipse.level,
        geom = "polygon",
        alpha = ellipse.alpha,
        linewidth = ellipse.linewidth,
        linetype = ellipse.linetype,
        show.legend = FALSE)
  }

  # Base plot
  pca_base = ggplot(PCA.plot.data, aes(PC1, PC2,
                                       colour = plot_group,
                                       shape = plot_group)) +
    geom_point(size = 3.5, stroke = 1.2) +
    xlab(paste0("PC1: ", percent.x[1], "% variance")) +
    ylab(paste0("PC2: ", percent.x[2], "% variance")) +
    coord_fixed() +
    labs(colour = set.group, shape = set.group) +
    theme_cowplot()

  # Three plot variants
  PCA.plot.alt1 = pca_base +
    scale_colour_manual(values = default.colors) +
    scale_fill_manual(values = default.colors) +
    scale_shape_manual(values = custom.shapes)

  PCA.plot.alt2 = pca_base +
    scale_colour_manual(values = custom.group.col.vec) +
    scale_fill_manual(values = custom.group.col.vec) +
    scale_shape_manual(values = custom.shapes)

  PCA.plot.alt3 = pca_base +
    scale_colour_manual(values = custom.group.col.vec) +
    scale_fill_manual(values = custom.group.col.vec) +
    scale_shape_manual(values = custom.shapes) +
    geom_text_repel(aes(label = name), size = 3.2, max.overlaps = 15)

  # Optionally inject ellipse layers
  if (draw.ellipse || !is.null(ellipse.groups)) {
    ellipse_layer1 = make_ellipse_layer(default.colors)
    ellipse_layer2 = make_ellipse_layer(custom.group.col.vec)

    PCA.plot.alt1 = PCA.plot.alt1 + ellipse_layer1
    PCA.plot.alt2 = PCA.plot.alt2 + ellipse_layer2
    PCA.plot.alt3 = PCA.plot.alt3 + ellipse_layer2
  }

  output.PCA = list(PCA.plot.alt1, PCA.plot.alt2, PCA.plot.alt3)
  names(output.PCA) = c(paste0("PCA_plot_Alt_1_", trans.x, "_", PCn, "_features.pdf"),
      paste0("PCA_plot_Alt_2_", trans.x, "_", PCn, "_features.pdf"),
      paste0("PCA_plot_Alt_3_", trans.x, "_", PCn, "_features.pdf"))
  return(output.PCA)
}

# Euclidean distance heatmap
plot.Euclidean.distances = function(dds.x, var.x, color.pal = "Blues") {

  sampleDists = dist(t(assay(dds.x)))
  sampleDistMatrix = as.matrix(sampleDists)
  rownames(sampleDistMatrix) = paste(dds.x[[var.x]])
  colnames(sampleDistMatrix) = NULL
  colors = colorRampPalette(rev(brewer.pal(9, color.pal)))(255)

  euclidean.plot = pheatmap(sampleDistMatrix,
                            clustering_distance_rows = sampleDists,
                            clustering_distance_cols = sampleDists,
                            col = colors)
  return(euclidean.plot)
}


# Spearman sample-sample correlation heatmap
Plot.Spearman.Correlation = function(dds.trans.x,
                                     coldata.x,
                                     gene.set = c("all", "hvg", "deg"),
                                     n.hvg = 1000,
                                     deg.df = NULL,
                                     group.color.vec.x = NULL,
                                     condition.color = NULL,
                                     treatment.color = NULL,
                                     order.samples.x = NULL,
                                     out.dir = QC.dir,
                                     file.suffix = "",
                                     width.x = 9,
                                     height.x = 8) {

  gene.set = match.arg(gene.set)

  # Extract expression matrix
  expr.mat = assay(dds.trans.x)

  # Gene selection
  if (gene.set == "hvg") {
    gene.vars = rowVars(expr.mat)
    top.genes = order(gene.vars, decreasing = TRUE)[seq_len(min(n.hvg, nrow(expr.mat)))]
    expr.mat = expr.mat[top.genes, ]
    set.label = paste0("Top", n.hvg, "HVG")
    message("Spearman correlation: using top ", n.hvg, " most variable genes")

  } else if (gene.set == "deg") {
    if (is.null(deg.df) || !"GeneName" %in% colnames(deg.df))
      stop("deg.df must be a data.frame with a 'GeneName' column when gene.set = 'deg'")
    keep = intersect(deg.df$GeneName, rownames(expr.mat))
    if (length(keep) < 2)
      stop("Fewer than 2 DEGs found in dds.trans.x — cannot compute correlation.")
    expr.mat = expr.mat[keep, ]
    set.label = paste0(nrow(expr.mat), "DEGs")
    message("Spearman correlation: using ", nrow(expr.mat), " DEGs")

  } else {
    set.label = "AllGenes"
    message("Spearman correlation: using all ", nrow(expr.mat), " expressed genes")
  }

  # Optional sample reordering
  if (!is.null(order.samples.x)) {
    valid.order = order.samples.x[order.samples.x %in% colnames(expr.mat)]
    if (length(valid.order) > 1) expr.mat = expr.mat[, valid.order, drop = FALSE]
  }

  # Spearman correlation
  corr.mat = cor(expr.mat, method = "spearman")

  # Annotation data frame
  anno.df = coldata.x[colnames(corr.mat), , drop = FALSE]

  anno.cols = c("Condition", "Treatment")
  anno.cols = anno.cols[anno.cols %in% colnames(anno.df)]
  anno.df = anno.df[, anno.cols, drop = FALSE]

  # Annotation colours (pipeline defaults if not given)
  if (is.null(condition.color)) {
    condition.color = c(Control = "#E8956D", PCOS = "#4e7b97")
  }
  # Trim to levels actually present
  cond.levels = unique(as.character(anno.df$Condition))
  condition.color = condition.color[names(condition.color) %in% cond.levels]

  # Treatment colours
  if (is.null(treatment.color)) {
    treatment.color = c(LI = "#b0dfd9", HIFFA = "#79abd2", HIHG = "#4e7b97")
  }
  treat.levels = unique(as.character(anno.df$Treatment))
  treatment.color = treatment.color[names(treatment.color) %in% treat.levels]

  anno.colors = list(Condition = condition.color,
      Treatment = treatment.color)
  anno.colors = anno.colors[names(anno.colors) %in% colnames(anno.df)]

  # Colour scale for correlation values, centred at ~0.95
  corr.colors = colorRampPalette(rev(RColorBrewer::brewer.pal(9, "RdYlBu"))
      )(100)

  # Set breaks to focus on the biologically relevant range
  min.corr = floor(min(corr.mat) * 100) / 100
  corr.breaks = seq(min.corr, 1, length.out = 101)

  # Plot
  suffix.clean = if (nchar(file.suffix) > 0) paste0("_", file.suffix) else ""
  out.file = paste0(out.dir, "Spearman_Correlation_", set.label, suffix.clean, ".pdf")

  heatmap.obj = pheatmap(corr.mat,
      color = corr.colors,
      breaks = corr.breaks,
      annotation_col = anno.df,
      annotation_colors = anno.colors,
      cluster_rows = TRUE,
      cluster_cols = TRUE,
      show_rownames = TRUE,
      show_colnames = TRUE,
      fontsize_row = 7,
      fontsize_col = 7,
      border_color = NA,
      main = paste0("Spearman correlation — ", set.label),
      filename = out.file,
      width = width.x,
      height = height.x)

  message("Saved: ", out.file)

  return(invisible(list(corr.matrix = corr.mat,
                        heatmap = heatmap.obj)))
}


## SECTION 5: GENE EXPRESSION PLOTTING


# Plot normalised counts for genes of interest
plotCounts.gene = function(dds.x, gene.vec, group.x, group.y,
                           plot.type = "Normalized",
                           gene.lengths = NULL,
                           y_axis.log2 = FALSE,
                           group.color.vec = NULL,
                           sample.color.vec = NULL,
                           show.boxplot = FALSE,
                           group.level.order = NULL) {

  output.plot = list()
  counts.dds = counts(dds.x, normalized = FALSE)

  if (plot.type == "TPM") {
    if (is.null(gene.lengths)) stop("gene.lengths required for TPM.")
    rpk = counts.dds / (gene.lengths[rownames(counts.dds)] / 1000)
    expression.data = t(t(rpk) / colSums(rpk) * 1e6)
    y_label = "TPM"
  } else if (plot.type == "FPKM") {
    if (is.null(gene.lengths)) stop("gene.lengths required for FPKM.")
    lib_sizes = colSums(counts.dds)
    expression.data = t(t(counts.dds * 1e9) / lib_sizes) / gene.lengths[rownames(counts.dds)]
    y_label = "FPKM"
  } else {
    expression.data = counts(dds.x, normalized = TRUE)
    y_label = "Normalised counts"
  }

  for (gene.x in gene.vec) {
    if (!gene.x %in% rownames(expression.data)) {
      warning(paste("Gene", gene.x, "not found — skipping."))
      next
    }

    gene.expression = expression.data[gene.x, ]
    gene.count = data.frame(count = gene.expression, colData(dds.x)[, c(group.x, group.y)])

    # Group level ordering & filtering
    existing.groups = unique(as.character(gene.count[[group.x]]))
    if (!is.null(group.level.order)) {
      missing = setdiff(group.level.order, existing.groups)
      if (length(missing)) warning(paste("Groups not found in data:", paste(missing, collapse = ", ")))
      ordered.levels = intersect(group.level.order, existing.groups)
      gene.count = gene.count[gene.count[[group.x]] %in% ordered.levels, , drop = FALSE]
    } else {
      ordered.levels = existing.groups[order(sub("_D.*", "", existing.groups),
          as.numeric(sub(".*_D", "", existing.groups)))]
    }
    gene.count[[group.x]] = factor(gene.count[[group.x]], levels = ordered.levels)
    gene.count[[group.y]] = factor(gene.count[[group.y]])

    if (y_axis.log2) {
      gene.count$count = log10(gene.count$count)
      y_label = paste(y_label, "(log10)")
    }

    # Group-level colour palette (boxplot fill + fallback point colour)
    n.groups = nlevels(gene.count[[group.x]])
    if (!is.null(group.color.vec)) {
      fill.vec = setNames(rep_len(group.color.vec, n.groups), levels(gene.count[[group.x]]))
    } else {
      fill.vec = setNames(colorRampPalette(c("#2C7BB6", "#ABD9E9", "#FDAE61", "#D7191C",
                                             "#1A9641", "#A6D96A", "#762A83", "#C2A5CF"))(n.groups),
          levels(gene.count[[group.x]]))
    }

    # Sample-level colour palette (beeswarm points + lines)
    n.patients = nlevels(gene.count[[group.y]])
    if (!is.null(sample.color.vec)) {
      patient.cols = setNames(rep_len(sample.color.vec, n.patients),
                              levels(gene.count[[group.y]]))
    } else {
      patient.cols = setNames(colorRampPalette(c("#2C7BB6", "#ABD9E9", "#FDAE61", "#D7191C",
                                                 "#1A9641", "#A6D96A", "#762A83", "#C2A5CF"))(n.patients),
          levels(gene.count[[group.y]]))
    }

    plot.x = ggplot(gene.count, aes(x = .data[[group.x]], y = count))

    # Boxplot layer (optional, drawn first so it sits behind)
    if (show.boxplot) {
      plot.x = plot.x +
        geom_boxplot(aes(fill = .data[[group.x]]),
                     outlier.shape = NA, width = 0.55, alpha = 0.45,
                     linewidth = 0.55, colour = "grey30") +
        scale_fill_manual(values = fill.vec)
    }

    # Lines + beeswarm on top
    plot.x = plot.x +
      geom_line(aes(colour = .data[[group.y]], group = .data[[group.y]]),
                linewidth = 0.75, alpha = 0.7) +
      geom_beeswarm(aes(colour = .data[[group.y]]),
                    cex = 3, size = 2.8, alpha = 0.85) +
      scale_colour_manual(values = patient.cols) +
      labs(x = NULL,
           y = y_label,
           title = paste0("*", gene.x, "*  (", plot.type, ")")) +
      theme_cowplot() +
      theme(legend.title = element_blank(),
            axis.text.x = element_text(angle = 45, hjust = 1))

    output.plot[[paste0("Plot_", plot.type, "_Gene_", gene.x, ".pdf")]] = plot.x
  }

  return(output.plot)
}

# Boxplot of normalised counts for genes of interest
boxplotCounts.gene = function(dds.x, gene.vec, group.x, group.y = NULL,
                              plot.type = "Normalized",
                              gene.lengths = NULL,
                              y_axis.log2 = FALSE,
                              group.color.vec = NULL,
                              sample.color.vec = NULL,
                              jitter.points = TRUE,
                              show.signif = FALSE,
                              signif.comparisons = NULL,
                              group.level.order = NULL) {

  output.plot = list()
  counts.dds = counts(dds.x, normalized = FALSE)

  if (plot.type == "TPM") {
    if (is.null(gene.lengths)) stop("gene.lengths required for TPM.")
    rpk = counts.dds / (gene.lengths[rownames(counts.dds)] / 1000)
    expression.data = t(t(rpk) / colSums(rpk) * 1e6)
    y_label = "TPM"
  } else if (plot.type == "FPKM") {
    if (is.null(gene.lengths)) stop("gene.lengths required for FPKM.")
    lib_sizes = colSums(counts.dds)
    expression.data = t(t(counts.dds * 1e9) / lib_sizes) / gene.lengths[rownames(counts.dds)]
    y_label = "FPKM"
  } else {
    expression.data = counts(dds.x, normalized = TRUE)
    y_label = "Normalised counts"
  }

  for (gene.x in gene.vec) {
    if (!gene.x %in% rownames(expression.data)) {
      warning(paste("Gene", gene.x, "not found — skipping."))
      next
    }

    gene.expression = expression.data[gene.x, ]
    meta.cols = if (!is.null(group.y)) c(group.x, group.y) else group.x
    gene.count = data.frame(count = gene.expression, colData(dds.x)[, meta.cols, drop = FALSE])

    # Group level ordering & filtering
    existing.groups = unique(as.character(gene.count[[group.x]]))
    if (!is.null(group.level.order)) {
      missing = setdiff(group.level.order, existing.groups)
      if (length(missing)) warning(paste("Groups not found in data:", paste(missing, collapse = ", ")))
      ordered.levels = intersect(group.level.order, existing.groups)
      # Filter data to selected groups only
      gene.count = gene.count[gene.count[[group.x]] %in% ordered.levels, , drop = FALSE]
    } else {
      ordered.levels = existing.groups[order(sub("_D.*", "", existing.groups),
          as.numeric(sub(".*_D", "", existing.groups)))]
    }
    gene.count[[group.x]] = factor(gene.count[[group.x]], levels = ordered.levels)
    if (!is.null(group.y)) gene.count[[group.y]] = factor(gene.count[[group.y]])

    if (y_axis.log2) {
      gene.count$count = log10(gene.count$count)
      y_label = paste(y_label, "(log10)")
    }

    n.groups = nlevels(gene.count[[group.x]])
    if (!is.null(group.color.vec)) {
      col.vec = setNames(rep_len(group.color.vec, n.groups), levels(gene.count[[group.x]]))
    } else {
      col.vec = setNames(colorRampPalette(c("#2C7BB6", "#ABD9E9", "#FDAE61", "#D7191C",
                                            "#1A9641", "#A6D96A", "#762A83", "#C2A5CF"))(n.groups),
          levels(gene.count[[group.x]]))
    }

    plot.x = ggplot(gene.count, aes(x = .data[[group.x]], y = count)) +
      geom_boxplot(aes(fill = .data[[group.x]]),
                   outlier.shape = NA, width = 0.55, alpha = 0.45,
                   linewidth = 0.55, colour = "grey30") +
      scale_fill_manual(values = col.vec) +
      labs(x = NULL, y = y_label,
           title = paste0("*", gene.x, "*  (", plot.type, ")")) +
      theme_cowplot() +
      theme(legend.title = element_blank(),
            axis.text.x = element_text(angle = 45, hjust = 1))

    if (jitter.points) {
      if (!is.null(group.y)) {
        n.patients = nlevels(gene.count[[group.y]])

        if (!is.null(sample.color.vec)) {
          patient.cols = setNames(sample.color.vec,
                                  levels(gene.count[[group.y]]))
        } else if (is.null(sample.color.vec)) {
          patient.cols = setNames(colorRampPalette(c("#2C7BB6", "#ABD9E9", "#FDAE61", "#D7191C",
                                                     "#1A9641", "#A6D96A", "#762A83", "#C2A5CF"))(n.patients),
              levels(gene.count[[group.y]]))
        }

        plot.x = plot.x +
          geom_beeswarm(aes(colour = .data[[group.y]]), cex = 3, size = 2.5, alpha = 0.9) +
          scale_colour_manual(values = patient.cols)
      } else {
        plot.x = plot.x +
          geom_beeswarm(aes(colour = .data[[group.x]]),
                        cex = 3, size = 2.5, alpha = 0.9) +
          scale_colour_manual(values = col.vec) +
          guides(colour = "none")
      }
    }

    if (show.signif) {
      comparisons.x = if (!is.null(signif.comparisons)) {
        signif.comparisons
      } else {
        combn(levels(gene.count[[group.x]]), 2, simplify = FALSE)
      }
      plot.x = plot.x +
        stat_compare_means(comparisons = comparisons.x,
                           method = "wilcox.test", label = "p.signif",
                           tip.length = 0.01, step.increase = 0.08)
    }

    output.plot[[paste0("BoxPlot_", plot.type, "_Gene_", gene.x, ".pdf")]] = plot.x
  }

  return(output.plot)
}


## SECTION 6: DESeq2 RESULTS EXTRACTION & DEG OUTPUT

# Extract DESeq2 contrasts, raw and LFC-shrunk
DESeq2.results.extractor = function(dds.x, contrast.list.x, shrink.x = "ashr",
                                    out.dir = QC.dir) {

  output.raw = list()
  output.shrunk = list()

  for (contrast.name in names(contrast.list.x)) {
    print(contrast.name)
    contrast = contrast.list.x[[contrast.name]]
    message("Processing contrast: ", contrast.name)

    # Extract raw results
    res.raw = results(dds.x, contrast = contrast)

    res.shrunk = tryCatch({
      if (shrink.x == "ashr") {
        lfcShrink(dds.x, res = res.raw, type = "ashr")
      } else if (shrink.x == "normal") {
        lfcShrink(dds.x, contrast = contrast, type = "normal")
      } else if (shrink.x == "apeglm") {
        warning("apeglm requires coef, falling back to ashr for: ", contrast.name)
        lfcShrink(dds.x, res = res.raw, type = "ashr")
      } else {
        warning("Unknown shrinkage type, using ashr for: ", contrast.name)
        lfcShrink(dds.x, res = res.raw, type = "ashr")
      }
    }, error = function(e) {
      warning("lfcShrink failed for ", contrast.name, ": ", e$message)
      res.raw
    })

    # Diagnostic output: verify shrinkage worked
    max_raw_lfc = max(abs(res.raw$log2FoldChange), na.rm = TRUE)
    max_shrunk_lfc = max(abs(res.shrunk$log2FoldChange), na.rm = TRUE)
    reduction_pct = 100 * (max_raw_lfc - max_shrunk_lfc) / max_raw_lfc

    cat(sprintf("  Max |LFC| - Raw: %.2f  Shrunk: %.2f  (%.1f%% reduction)\n",
                max_raw_lfc, max_shrunk_lfc, reduction_pct))

    if (reduction_pct < 5) {
      warning("Shrinkage had minimal effect (<5% reduction) for ", contrast.name,
              " - check that shrinkage is working correctly")
    }

    # MA plots to QC directory
    pdf(file.path(out.dir, paste0("Plot_MA_", contrast.name, "_RAW.pdf")))
    DESeq2::plotMA(res.raw, ylim = c(-5, 5), main = paste(contrast.name, "- Raw"))
    dev.off()

    if (!is.null(res.shrunk)) {
      pdf(file.path(out.dir, paste0("Plot_MA_", contrast.name, "_SHRUNK.pdf")))
      DESeq2::plotMA(res.shrunk, ylim = c(-5, 5), main = paste(contrast.name, "- Shrunk"))
      dev.off()
    } else {
      warning("Shrunk results are NULL for ", contrast.name,
              " - raw results will be used")
    }

    output.raw[[contrast.name]] = res.raw
    output.shrunk[[contrast.name]] = res.shrunk
  }

  output.list = list(raw = output.raw, shrunk = output.shrunk)
  return(output.list)
}

# Compare DEG counts between raw and LFC-shrunk results
compare_DEG_counts = function(res.list.raw_shrunk,
                              padj.threshold = 0.1,
                              lfc.threshold = 1) {

  comparison_df = data.frame(Comparison = character(), Raw_DEGs = integer(), Shrunk_DEGs = integer(),
      Raw_Up = integer(), Shrunk_Up = integer(), Raw_Down = integer(), Shrunk_Down = integer(),
      stringsAsFactors = FALSE)

  for (i in seq_along(res.list.raw_shrunk$raw)) {
    raw_res = res.list.raw_shrunk$raw[[i]]
    shrunk_res = res.list.raw_shrunk$shrunk[[i]]

    raw_sig = sum(!is.na(raw_res$padj) & raw_res$padj < padj.threshold & abs(raw_res$log2FoldChange) > lfc.threshold, na.rm = TRUE)
    raw_up = sum(!is.na(raw_res$padj) & raw_res$padj < padj.threshold & raw_res$log2FoldChange > lfc.threshold, na.rm = TRUE)
    raw_down = sum(!is.na(raw_res$padj) & raw_res$padj < padj.threshold & raw_res$log2FoldChange < -lfc.threshold, na.rm = TRUE)
    shr_sig = sum(!is.na(shrunk_res$padj) & shrunk_res$padj < padj.threshold & abs(shrunk_res$log2FoldChange) > lfc.threshold, na.rm = TRUE)
    shr_up = sum(!is.na(shrunk_res$padj) & shrunk_res$padj < padj.threshold & shrunk_res$log2FoldChange > lfc.threshold, na.rm = TRUE)
    shr_down = sum(!is.na(shrunk_res$padj) & shrunk_res$padj < padj.threshold & shrunk_res$log2FoldChange < -lfc.threshold, na.rm = TRUE)

    comparison_df = rbind(comparison_df, data.frame(Comparison = names(res.list.raw_shrunk$raw)[i],
        Raw_DEGs = raw_sig, Shrunk_DEGs = shr_sig,
        Raw_Up = raw_up, Shrunk_Up = shr_up,
        Raw_Down = raw_down, Shrunk_Down = shr_down))
  }

  comparison_df$Difference = comparison_df$Raw_DEGs - comparison_df$Shrunk_DEGs
  comparison_df$More_with = ifelse(comparison_df$Difference > 0, "Raw",
                                   ifelse(comparison_df$Difference < 0, "Shrunk", "Equal"))
  return(comparison_df)
}

# Output DEG tables (All/Pval/AdjP) to Excel
Output.DEG.tables = function(x, x.name, comparison.label = TRUE,
                             p.value.cutoff.x = p.value.cutoff,
                             p.adj.cutoff.x = p.adj.cutoff,
                             log2FC.cutoff.x = log2FC.cutoff) {

  x.df = data.frame(x)
  orig.cols = colnames(x.df)
  x.df$GeneName = rownames(x.df)
  x.df$regulation = ifelse(x.df$log2FoldChange >= 0, "Upregulated", "Downregulated")
  x.df = x.df[c("GeneName", orig.cols, "regulation")]

  if (comparison.label) x.df$comparison = x.name

  # Filtered tables
  x.df.Pval = subset(x.df, pvalue < p.value.cutoff.x &
                     (log2FoldChange > log2FC.cutoff.x | log2FoldChange < -log2FC.cutoff.x))
  x.df.Pval = x.df.Pval[order(x.df.Pval$log2FoldChange, decreasing = TRUE), ]

  x.df.AdjP = subset(x.df, padj < p.adj.cutoff.x &
                     (log2FoldChange > log2FC.cutoff.x | log2FoldChange < -log2FC.cutoff.x))
  x.df.AdjP = x.df.AdjP[order(x.df.AdjP$log2FoldChange, decreasing = TRUE), ]

  # Merged workbook: one file per comparison in DEG.dir
  wb = openxlsx::createWorkbook()
  Add.Styled.Sheet(wb, "All_genes", x.df)
  Add.Styled.Sheet(wb, paste0("Pval_", p.value.cutoff, "_log2FC_", log2FC.cutoff), x.df.Pval)
  Add.Styled.Sheet(wb, paste0("Padj_", p.adj.cutoff, "_log2FC_", log2FC.cutoff), x.df.AdjP)
  openxlsx::saveWorkbook(wb,
                         file = paste0(DEG.dir, x.name, "_DE_results.xlsx"),
                         overwrite = TRUE)

  output.list = list("All" = x.df, "Pval_Significant" = x.df.Pval, "AdjP_Significant" = x.df.AdjP)
  return(output.list)
}

## SECTION 7: VOLCANO PLOTS
# 4-colour volcano plot (EnhancedVolcano)
Do.VolcanoPlot = function(x.df, x.name, label.genes = NA,
                          convert.Ensembl = FALSE,
                          set.xlim = NA,
                          set.ylim = NA,
                          p_value.type = "padj",
                          p.cutoff.x = 0.05,
                          legend.color = c("grey70", "#00A651", "#4169E1", "#CC0000")) {

  print(paste("Generating volcano plot:", x.name))

  if (p_value.type == "padj") {
    p_value.label = "-log10 adjusted p-value"
    suffix = "_FDR_4colour.pdf"
    p_value_legend = c("NS", "Log2 FC", "Adjusted p-value", "Adjusted p-value and log2 FC")
  } else {
    p_value.label = "-log10 p-value"
    suffix = "_Pval_4colour.pdf"
    p_value_legend = c("NS", "Log2 FC", "p-value", "p-value and log2 FC")
  }

  x.df = data.frame(x.df)
  x.df$GeneName = rownames(x.df)
  x.df = x.df[c("GeneName", setdiff(colnames(x.df), "GeneName"))]

  if (!p_value.type %in% colnames(x.df) || all(is.na(x.df[[p_value.type]]))) {
    message(paste("Skipping volcano for", x.name, "— column", p_value.type, "is absent or all NA"))
    return(invisible(NULL))
  }

  # Helper: replace text layers with italic equivalents
  Add.ItalicLabels = function(ev.plot, df, p_col, selected) {
    if (length(selected) == 0) {
      label.df = df[0, , drop = FALSE]
    } else if (!all(is.na(selected))) {
      label.df = df[df$GeneName %in% selected, , drop = FALSE]
    } else {
      label.df = df
    }

    # Always strip EnhancedVolcano's own text layers first
    ev.plot$layers = ev.plot$layers[!sapply(ev.plot$layers, function(l)
                                            inherits(l$geom, c("GeomText", "GeomLabel",
                             "GeomTextRepel", "GeomLabelRepel")))]

    if (nrow(label.df) == 0) return(ev.plot)

    label.df$neg_log10_p = -log10(label.df[[p_col]])

    ev.plot = ev.plot +
      ggrepel::geom_text_repel(data = label.df,
          aes(x = log2FoldChange, y = neg_log10_p, label = GeneName),
          fontface = "italic",
          size = 5.5,
          box.padding = 0.5,
          segment.size = 0.3,
          segment.color = "grey50",
          max.overlaps = Inf,
          inherit.aes = FALSE)
    return(ev.plot)
  }

  # 4-colour plot (NS / FC only / p-value only / both)
  ev.args = list(toptable = x.df,
      lab = x.df$GeneName,
      x = "log2FoldChange",
      y = p_value.type,
      title = x.name,
      subtitle = "",
      selectLab = label.genes,
      ylab = p_value.label,
      drawConnectors = TRUE,
      arrowheads = FALSE,
      legendLabels = p_value_legend,
      legendLabSize = 12,
      legendIconSize = 4,
      pCutoff = p.cutoff.x,
      FCcutoff = log2FC.cutoff,
      pointSize = 2.0,
      labSize = 0,
      gridlines.major = FALSE,
      gridlines.minor = FALSE,
      col = legend.color)

  if (!is.na(set.xlim)) ev.args$xlim = set.xlim
  if (!is.na(set.ylim)) ev.args$ylim = set.ylim

  Volcano.plot = do.call(EnhancedVolcano, ev.args)
  Volcano.plot = Add.ItalicLabels(Volcano.plot, x.df, p_value.type, label.genes)

  ggsave2(plot = Volcano.plot,
          filename = paste0(DEG.dir, "Volcano_", x.name, suffix),
          width = 8, height = 7, dpi = 700)
}

## SECTION 8: HEATMAPS

# Heatmap of DEGs or a selected gene list
Do.Heatmap.fun = function(trans.df, x.name, selected.name = "",
                          DEG.df = NULL, selected.genes = NULL,
                          reorder.col = TRUE,
                          height.x = 10,
                          width.x = 6,
                          set.rownames = TRUE,
                          set_gaps_rows = NULL,
                          set_gaps_cols = NULL,
                          order.samples = NULL,
                          hierarchical.clustering = FALSE,
                          hierarchical.clustering.rows = FALSE) {

  if (is.null(DEG.df) && is.null(selected.genes)) { print("Nothing to plot"); return(NA) }

  output.list = list()

  if (reorder.col) {
    trans.df = assay(trans.df)
    trans.df = trans.df[order(rowMeans(trans.df), decreasing = TRUE), ]
  } else {
    trans.df = assay(trans.df)
  }

  if (!is.null(order.samples)) {
    valid.samples = order.samples[order.samples %in% colnames(trans.df)]
    if (length(valid.samples) > 0) trans.df = trans.df[, valid.samples, drop = FALSE]
  }

  anno.colours = NA

  # DEG heatmaps
  if (!is.null(DEG.df) && is.null(selected.genes)) {

    if (nrow(DEG.df) <= 1) { print("Fewer than 2 DEGs — skipping heatmap"); return(NA) }

    DEG.index = match(DEG.df$GeneName, rownames(trans.df))
    DEG.index = DEG.index[!is.na(DEG.index)]

    if (length(DEG.index) == 0) { print("No DEGs found in transformed data"); return(NA) }

    if (!hierarchical.clustering) {
      heatmap.x = pheatmap(trans.df[DEG.index, ],
                           cluster_rows = FALSE, cluster_cols = FALSE,
                           show_rownames = set.rownames, show_colnames = TRUE,
                           annotation_col = NA, annotation_colors = anno.colours,
                           gaps_col = set_gaps_cols, gaps_row = set_gaps_rows,
                           scale = "row")
      ggsave2(plot = heatmap.x,
              filename = paste0(DEG.dir, "Heatmap_", x.name, "_DEGs.pdf"),
              height = height.x, width = width.x, dpi = 700)
      output.list[["Heatmap_DEGs"]] = heatmap.x
    }

    if (hierarchical.clustering) {
      heatmap.clustered = pheatmap(trans.df[DEG.index, ],
                                   cluster_rows = TRUE, cluster_cols = TRUE,
                                   show_rownames = set.rownames, show_colnames = TRUE,
                                   annotation_col = NA, annotation_colors = anno.colours,
                                   gaps_col = NULL,
                                   scale = "row")
      ggsave2(plot = heatmap.clustered,
              filename = paste0(DEG.dir, "Heatmap_", x.name, "_DEGs_clustered.pdf"),
              height = height.x, width = width.x, dpi = 700)
      output.list[["Heatmap_DEGs_clustered"]] = heatmap.clustered
    }

    if (hierarchical.clustering.rows) {
      heatmap.clustered.rows = pheatmap(trans.df[DEG.index, ],
                                        cluster_rows = TRUE, cluster_cols = FALSE,
                                        show_rownames = set.rownames, show_colnames = TRUE,
                                        annotation_col = NA, annotation_colors = anno.colours,
                                        gaps_col = set_gaps_cols,
                                        scale = "row")
      ggsave2(plot = heatmap.clustered.rows,
              filename = paste0(DEG.dir, "Heatmap_", x.name, "_DEGs_rows_clustered.pdf"),
              height = height.x, width = width.x, dpi = 700)
      output.list[["Heatmap_DEGs_clustered"]] = heatmap.clustered.rows
    }

  }

  # Selected gene heatmaps
  if (!is.null(selected.genes)) {

    sel.index = match(selected.genes, rownames(trans.df))
    sel.index = sel.index[!is.na(sel.index)]

    if (length(sel.index) == 0) { print("No selected genes found in data"); return(NA) }

    if (!hierarchical.clustering) {
      heatmap.x = pheatmap(trans.df[sel.index, ],
                           cluster_rows = FALSE, cluster_cols = FALSE,
                           show_rownames = set.rownames, show_colnames = TRUE,
                           annotation_col = NA, annotation_colors = anno.colours,
                           gaps_col = set_gaps_cols, gaps_row = set_gaps_rows,
                           scale = "row")
      ggsave2(plot = heatmap.x,
              filename = paste0(DEG.dir, "Heatmap_", x.name, "_DEGs.pdf"),
              height = height.x, width = width.x, dpi = 700)
      output.list[["Heatmap_DEGs"]] = heatmap.x
    }

    if (hierarchical.clustering) {
      heatmap.clustered = pheatmap(trans.df[sel.index, ],
                                   cluster_rows = TRUE, cluster_cols = TRUE,
                                   show_rownames = set.rownames, show_colnames = TRUE,
                                   annotation_col = NA, annotation_colors = anno.colours,
                                   gaps_col = NULL,
                                   scale = "row")
      ggsave2(plot = heatmap.clustered,
              filename = paste0(DEG.dir, "Heatmap_", x.name, "_DEGs_clustered.pdf"),
              height = height.x, width = width.x, dpi = 700)
      output.list[["Heatmap_DEGs_clustered"]] = heatmap.clustered
    }

    if (hierarchical.clustering.rows) {
      heatmap.clustered.rows = pheatmap(trans.df[sel.index, ],
                                        cluster_rows = TRUE, cluster_cols = FALSE,
                                        show_rownames = set.rownames, show_colnames = TRUE,
                                        annotation_col = NA, annotation_colors = anno.colours,
                                        gaps_col = set_gaps_cols,
                                        scale = "row")
      ggsave2(plot = heatmap.clustered.rows,
              filename = paste0(DEG.dir, "Heatmap_", x.name, "_DEGs_rows_clustered.pdf"),
              height = height.x, width = width.x, dpi = 700)
      output.list[["Heatmap_DEGs_clustered"]] = heatmap.clustered.rows
    }

  }

  return(output.list)
}

## SECTION 9: VENN DIAGRAMS

# Venn diagram of DEG overlap between comparisons
Create.DEG.Venn = function(res.list, comparison.names,
                           p.threshold = 0.05,
                           log2FC.threshold = log2FC.cutoff,
                           output.name = "Venn_Comparison",
                           output.dir.x = DEG.dir,
                           use.padj = FALSE,
                           max.comparisons = 5,
                           Venn.color = NULL) {

  library(ggvenn)

  if (length(comparison.names) < 2) stop("Need at least 2 comparisons.")
  if (length(comparison.names) > max.comparisons) {
    warning(paste("Limiting to first", max.comparisons, "comparisons."))
    comparison.names = comparison.names[1:max.comparisons]
  }

  gene.lists = list()
  for (comp.name in comparison.names) {
    if (!comp.name %in% names(res.list)) {
      warning(paste("Comparison", comp.name, "not found")); next
    }
    res = res.list[[comp.name]]

    if (use.padj) {
      p.col = res$padj
      threshold.label = paste0("FDR < ", p.threshold)
    } else {
      p.col = res$pvalue
      threshold.label = paste0("p < ", p.threshold)
    }

    # Apply both p-value and |log2FC| thresholds
    sig.mask = !is.na(p.col) & p.col < p.threshold &
      !is.na(res$log2FoldChange) & abs(res$log2FoldChange) >= log2FC.threshold
    sig.genes = rownames(res)[sig.mask]

    gene.lists[[comp.name]] = sig.genes
  }

  if (length(gene.lists) < 2) { warning("Not enough comparisons with genes."); return(NULL) }

  if (!is.null(Venn.color)) {
    if (length(Venn.color) < length(gene.lists)) {
      stop(paste0("Venn.color must have at least ", length(gene.lists),
                  " color(s) for ", length(gene.lists), " comparison(s)."))
    }
    fill.colors = Venn.color[1:length(gene.lists)]
  } else {
    fill.colors = brewer.pal(max(3, length(gene.lists)), "Set2")
  }

  # Encode both thresholds in the filename
  lfc.label = paste0("LFC", log2FC.threshold)
  filename = paste0(output.dir.x, output.name, "_",
                    gsub("\\.", "", gsub(" ", "_", threshold.label)),
                    "_", lfc.label, ".pdf")

  if (length(gene.lists) <= 4) {
    p = ggvenn(gene.lists,
               fill_color = fill.colors,
               stroke_size = 0.5,
               set_name_size = 3.8,
               text_size = 3.2,
               show_percentage = TRUE) +
      labs(title = output.name,
           subtitle = paste0(threshold.label, "  |log₂FC| ≥ ", log2FC.threshold)) +
      theme(plot.title = element_text(hjust = 0.5, size = 12, face = "bold"),
            plot.subtitle = element_text(hjust = 0.5, size = 9, colour = "grey40"))
    ggsave2(plot = p, filename = filename, width = 7, height = 5.5, dpi = 700)
  }

  cat("Venn diagram saved:", filename, "\n")
  result = list(gene.lists = gene.lists, filename = filename)
  return(invisible(result))
}

# log2FC scatter of genes that are DEGs in both of two comparisons
Plot.Shared.DEG.Scatter = function(df.A, df.B, name.A, name.B,
                                   p.col = c("padj", "pvalue"),
                                   lfc.cutoff.x = log2FC.cutoff,
                                   lfc.label.x = "log2FC",
                                   label.top.n = 30, # Inf = label all
                                   min.n = 3,
                                   out.dir.x) {

  p.col = match.arg(p.col)
  cutoff.x = if (p.col == "padj") p.adj.cutoff else p.value.cutoff
  label.tag = if (p.col == "padj") "FDR" else "Pval"
  p.label = if (p.col == "padj") paste0("FDR < ", cutoff.x) else paste0("p < ", cutoff.x)

  # Significant genes in each table
  Sig = function(df) {
    df = as.data.frame(df)
    df$GeneName = rownames(df)
    df[which(df[[p.col]] < cutoff.x & abs(df$log2FoldChange) > lfc.cutoff.x),
       c("GeneName", "log2FoldChange")]
  }
  df.m = merge(setNames(Sig(df.A), c("GeneName", "LFC_A")),
               setNames(Sig(df.B), c("GeneName", "LFC_B")),
               by = "GeneName")

  df.m$Direction = ifelse(df.m$LFC_A > 0 & df.m$LFC_B > 0, "Both Up",
                          ifelse(df.m$LFC_A < 0 & df.m$LFC_B < 0, "Both Down", "Discordant"))

  # Stats row (NA when skipped)
  n = nrow(df.m)
  ok = n >= min.n
  rho = if (ok) cor.test(df.m$LFC_A, df.m$LFC_B, method = "spearman", exact = FALSE) else NULL
  fit = if (ok) lm(LFC_B ~ LFC_A, data = df.m) else NULL
  stats = data.frame(Comparison_A = name.A,
                     Comparison_B = name.B,
                     P_type = p.col,
                     N_shared = n,
                     N_both_up = sum(df.m$Direction == "Both Up"),
                     N_both_down = sum(df.m$Direction == "Both Down"),
                     N_discordant = sum(df.m$Direction == "Discordant"),
                     Spearman_rho = if (ok) unname(rho$estimate) else NA,
                     Spearman_p = if (ok) rho$p.value else NA,
                     Slope_B_on_A = if (ok) unname(coef(fit)[2]) else NA,
                     R2 = if (ok) summary(fit)$r.squared else NA)

  if (!ok) {
    message("Skipping ", label.tag, " ", name.A, " x ", name.B, ": only ", n, " shared DEG(s)")
    return(list(merged = df.m, plot = NULL, stats = stats))
  }

  # Labels: top N by largest |log2FC|
  top = head(df.m$GeneName[order(-pmax(abs(df.m$LFC_A), abs(df.m$LFC_B)))], label.top.n)
  df.m$Label = ifelse(df.m$GeneName %in% top, df.m$GeneName, "")

  p = ggplot(df.m, aes(LFC_A, LFC_B, colour = Direction)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
    geom_point(size = 2.5, alpha = 0.8) +
    geom_smooth(aes(group = 1), method = "lm", formula = y ~ x, se = TRUE,
                colour = "black", fill = "grey85", linewidth = 0.8) +
    ggrepel::geom_text_repel(aes(label = Label), colour = "black", size = 3.2,
                             fontface = "italic", max.overlaps = Inf,
                             segment.size = 0.3, box.padding = 0.4, seed = 42) +
    scale_colour_manual(values = c("Both Up" = "#CC0000", "Both Down" = "#0000FF",
                                   "Discordant" = "#FF8C00")) +
    labs(x = paste0(lfc.label.x, " (", name.A, ")"),
         y = paste0(lfc.label.x, " (", name.B, ")"),
         title = paste0("DEGs only (", label.tag, "): ", name.A, " x ", name.B),
         subtitle = sprintf("Spearman rho = %.3f, R2 = %.3f, p = %.3g\nn = %d genes (DEGs in both, %s)",
                            stats$Spearman_rho, stats$R2, stats$Spearman_p, n, p.label)) +
    theme_cowplot() +
    theme(legend.position = "bottom",
          plot.title = element_text(size = 10),
          plot.subtitle = element_text(size = 8, colour = "grey30", lineheight = 1.1))

  ggsave2(plot = p, width = 6.5, height = 7.2, dpi = 700,
          filename = paste0(out.dir.x, "Scatter_DEGsOnly_", label.tag, "_", name.A, "_vs_", name.B, ".pdf"))

  df.m$Label = NULL
  list(merged = df.m, plot = p, stats = stats)
}


# Shared plotting and table engine for the GO, KEGG and Reactome wrappers
Plot.Enrichment = function(res.list,
                           x.name,
                           DEG.df,
                           out.dir,
                           prefix,
                           number.show = 10,
                           count.cutoff = 3,
                           compare.obj = NULL,
                           scale.color = c("#CC0000", "grey80"),
                           gradient.color = c("#3C5488FF", "white", "#CC0000")) {

  # Shared FC vector
  fc.vec = setNames(DEG.df$log2FoldChange, DEG.df$GeneName)
  fc.limit = ceiling(max(abs(fc.vec), na.rm = TRUE))

  n.treeplot.cluster = 3

  gradient.color = c("Upregulated" = gradient.color[3],
                     "Zero" = gradient.color[2],
                     "Downregulated" = gradient.color[1])

  # Per-slot plots: dotplot, barplot, heatplot, upsetplot, goplot, volplot
  for (i in names(res.list)) {

    if (i == "Compare") next

    res.i = res.list[[i]]
    if (is.null(res.i) || nrow(res.i@result) == 0) {
      message(sprintf("  [%s] No terms for %s — skipping plots", prefix, i)); next
    }

    enrich.x = clusterProfiler::filter(res.i, Count >= count.cutoff)
    if (nrow(enrich.x) == 0) {
      message(sprintf("  [%s] No terms pass count cutoff for %s — skipping plots",
                      prefix, i)); next
    }

    # Dotplot
    i.dotplot = enrichplot::dotplot(enrich.x, showCategory = number.show,
                                    x = "GeneRatio", color = "p.adjust") +
      scale_colour_gradient(low = scale.color[1], high = scale.color[2],
                            name = "Adjusted\np-value") +
      labs(title = paste0(prefix, " — ", i, " — ", x.name)) +
      theme_cowplot() +
      theme(axis.text.y = element_text(size = 9))
    ggsave2(plot = i.dotplot,
            filename = paste0(out.dir, "Dotplot_", prefix, "_", x.name, "_", i, ".pdf"),
            height = max(4, nrow(i.dotplot$data) * 0.55 + 1.5),
            width = 7.5, dpi = 700)

    # Barplot
    i.barplot = barplot(enrich.x, showCategory = number.show, x = "Count") +
      scale_fill_gradient(low = scale.color[1], high = scale.color[2],
                          name = "Adjusted\np-value") +
      labs(title = paste0(prefix, " — ", i, " — ", x.name)) +
      theme_cowplot() +
      theme(axis.text.y = element_text(size = 9))
    ggsave2(plot = i.barplot,
            filename = paste0(out.dir, "Barplot_", prefix, "_", x.name, "_", i, ".pdf"),
            height = max(4, nrow(i.barplot$data) * 0.55 + 1.5),
            width = 8, dpi = 700)

    # Heatplot
    n.cats = min(number.show, nrow(res.i@result))
    n.genes = length(unique(unlist(strsplit(head(res.i@result$geneID, n.cats), "/"))))

    i.heatplot = suppressWarnings(enrichplot::heatplot(enrich.x, showCategory = number.show,
                                                       foldChange = fc.vec) +
                                  scale_fill_gradient2(low = gradient.color[1], mid = gradient.color[2], high = gradient.color[3],
                               midpoint = 0, limits = c(-fc.limit, fc.limit),
                               na.value = "grey88",
                               name = expression(log[2]~"FC")) +
                                  theme_cowplot() +
                                  theme(axis.text.x = element_text(angle = 60, hjust = 1, vjust = 1,
                                                                   size = 7.5, face = "italic"),
                axis.text.y = element_text(size = 9),
                axis.title = element_blank(),
                legend.title = element_text(size = 9),
                legend.text = element_text(size = 8),
                plot.title = element_text(size = 11, face = "bold"),
                panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3)) +
                                  labs(title = paste0(prefix, " heatplot — ", i, " — ", x.name)))
    ggsave2(plot = i.heatplot,
            filename = paste0(out.dir, "Heatplot_", prefix, "_", x.name, "_", i, ".pdf"),
            width = max(8, n.genes * 0.18 + 3),
            height = max(3, n.cats * 0.45 + 2),
            limitsize = FALSE,
            dpi = 700)

    # Upsetplot
    if (nrow(enrich.x) >= 2) {
      tryCatch({
        i.upsetplot = enrichplot::upsetplot(enrich.x, n = min(number.show, 10)) +
          labs(title = paste0(prefix, " upsetplot — ", i, " — ", x.name)) +
          theme_cowplot() +
          theme(plot.title = element_text(size = 11, face = "bold"))
        ggsave2(plot = i.upsetplot,
                filename = paste0(out.dir, "Upsetplot_", prefix, "_", x.name, "_", i, ".pdf"),
                width = 10, height = 6, dpi = 700)
      }, error = function(e) message(sprintf("  [upsetplot %s] Skipped for %s — %s: %s",
                                             prefix, x.name, i, conditionMessage(e))))
    } else {
      message(sprintf("  [upsetplot %s] Skipped for %s — %s: fewer than 2 terms",
                      prefix, x.name, i))
    }

    # goplot
    if (prefix == "GO_BP") {
      tryCatch({
        i.goplot = enrichplot::goplot(enrich.x, showCategory = number.show,
                                      color = "p.adjust") +
          labs(title = paste0(prefix, " goplot — ", i, " — ", x.name)) +
          scale_colour_gradient(low = scale.color[1], high = scale.color[2],
                                name = "Adjusted\np-value")
        ggsave2(plot = i.goplot,
                filename = paste0(out.dir, "Goplot_", prefix, "_", x.name, "_", i, ".pdf"),
                width = 12, height = 10, dpi = 700)
      }, error = function(e) message(sprintf("  [goplot %s] Skipped for %s — %s: %s",
                                             prefix, x.name, i, conditionMessage(e))))
    }

    # volplot (volcano plot for ORA)
    tryCatch({
      i.volplot = enrichplot::volplot(enrich.x, showCategory = number.show) +
        scale_colour_gradient(low = scale.color[1], high = scale.color[2],
                              name = "Adjusted\np-value") +
        labs(title = paste0(prefix, " volplot — ", i, " — ", x.name)) +
        theme_cowplot() +
        theme(axis.text.y = element_text(size = 9))
      ggsave2(plot = i.volplot,
              filename = paste0(out.dir, "Volplot_", prefix, "_", x.name, "_", i, ".pdf"),
              width = 8, height = 7, dpi = 700)
    }, error = function(e) message(sprintf("  [volplot %s] Skipped for %s — %s: %s",
                                           prefix, x.name, i, conditionMessage(e))))
  }

  # Treeplot - All slot only
  if (!is.null(res.list$All)) {

    n.sig = nrow(res.list$All@result[res.list$All@result$p.adjust <= padj.value.GO, ])
    n.show = min(number.show, n.sig)

    if (n.sig > n.treeplot.cluster) {
      tryCatch({
        tree.all = enrichplot::pairwise_termsim(res.list$All)
        if (nrow(tree.all@termsim) <= n.treeplot.cluster) {
          message(sprintf("  [treeplot %s] Skipped for %s — termsim too small (n = %d)",
                          prefix, x.name, nrow(tree.all@termsim)))
        } else {
          i.treeplot = enrichplot::treeplot(tree.all, showCategory = n.show,
                                            nCluster = n.treeplot.cluster,
                                            hilight = TRUE) +
            labs(title = paste0(prefix, " treeplot — All — ", x.name)) +
            theme_cowplot()
          ggsave2(plot = i.treeplot,
                  filename = paste0(out.dir, "Treeplot_", prefix, "_All_", x.name, ".pdf"),
                  height = 10, width = 14, dpi = 700)
        }
      }, error = function(e) message(sprintf("  [treeplot %s] Skipped for %s: %s",
                                             prefix, x.name, conditionMessage(e))))
    } else {
      message(sprintf("  [treeplot %s] Skipped for %s — too few sig terms (n = %d)",
                      prefix, x.name, n.sig))
    }
  }

  # compareCluster plots
  if (!is.null(compare.obj)) {

    enrich.cmp = clusterProfiler::filter(compare.obj, Count >= count.cutoff)

    tryCatch({
      i.dotplot.cmp = dotplot(enrich.cmp, by = "Count") +
        theme_cowplot() +
        labs(title = paste0(prefix, " Up vs Down — ", x.name))
      ggsave2(plot = i.dotplot.cmp,
              filename = paste0(out.dir, "Dotplot_", prefix, "_", x.name, "_UpDown.pdf"),
              height = max(4, nrow(i.dotplot.cmp$data) * 0.55 + 1.5),
              width = 7.5, dpi = 700)
    }, error = function(e) message(sprintf("  [compare dotplot %s] Skipped for %s: %s",
                                           prefix, x.name, conditionMessage(e))))

    # Mirrored directional barplot
    cmp.df = compare.obj@compareClusterResult
    cmp.df$Log10_padj = -log10(cmp.df$p.adjust)
    cmp.df$Log10_padj[cmp.df$Cluster == "Downregulated"] =
      -abs(cmp.df$Log10_padj[cmp.df$Cluster == "Downregulated"])
    cmp.df = cmp.df[order(cmp.df$Log10_padj, decreasing = TRUE), ]
    cmp.df = cmp.df[cmp.df$Count >= count.cutoff, ]
    cmp.df = cmp.df[cmp.df$p.adjust <= padj.value.GO, ]

    if (nrow(cmp.df) > 0) {
      df.mirror = rbind(head(cmp.df, number.show), tail(cmp.df, number.show))
      df.mirror = df.mirror[!duplicated(df.mirror$Description), ]
      log10.min = round(min(df.mirror$Log10_padj) - 1)
      log10.max = round(max(df.mirror$Log10_padj) + 1)

      i.barplot.dir = ggplot(df.mirror,
                             aes(x = reorder(Description, Log10_padj),
                                 y = Log10_padj, fill = Cluster)) +
        geom_col(colour = "white", linewidth = 0.25) +
        scale_fill_manual(values = gradient.color[c("Upregulated", "Downregulated")]) +
        geom_hline(yintercept = 0, colour = "black", linewidth = 0.5) +
        ylim(log10.min, log10.max) +
        coord_flip() +
        scale_x_discrete(position = "top") +
        labs(x = NULL,
             y = expression(-log[10]~"(adj. p-value)"),
             title = paste0(prefix, " directional — ", x.name),
             fill = "Direction") +
        theme_cowplot()
      ggsave2(plot = i.barplot.dir,
              filename = paste0(out.dir, "Barplot_", prefix, "_", x.name,
                                "_UpDown_directional.pdf"),
              height = 7, width = 9, dpi = 700)
    }
  }

  return(invisible(NULL))
}


## SECTION 10: GO ENRICHMENT

# GO enrichment (clusterProfiler) on a DEG list
Do.GO_enrichment = function(DEG.df, x.name, number.GOs = 10, count.cutoff = 3,
                            LRT.input = FALSE, Species.ref = Ensembl.species,
                            split.up_down = FALSE, universe.x = NULL,
                            custom.col.scale = c("#CC0000", "grey80"),
                            custom.gradient.scale = c("#3C5488FF", "white", "#CC0000")) {


  if (nrow(DEG.df) < count.cutoff) {
    print("No DEGs to analyse or fewer than count cutoff"); return(NA)
  }

  print(paste(nrow(DEG.df), if (LRT.input) "DEGs from LRT" else "DEGs from Wald's test"))

  up.df = DEG.df[DEG.df$regulation == "Upregulated", ]
  down.df = DEG.df[DEG.df$regulation == "Downregulated", ]
  print(paste(nrow(up.df), "upregulated |", nrow(down.df), "downregulated"))

  if (Species.ref == "Human") Species.ref = "org.Hs.eg.db"
  else if (Species.ref == "Mouse") Species.ref = "org.Mm.eg.db"

  universe.genes = if (!is.null(universe.x)) {
    print(paste("Using provided universe of", length(universe.x), "gene symbols"))
    universe.x
  } else { warning("No universe provided."); NULL }

  # All genes
  enrichGO.all = enrichGO(DEG.df$GeneName, OrgDb = Species.ref, ont = "BP", keyType = "SYMBOL",
      readable = TRUE, pvalueCutoff = padj.value.GO, qvalueCutoff = q.value.GO,
      universe = universe.genes)

  if (is.null(enrichGO.all) || nrow(enrichGO.all@result) == 0 ||
      nrow(enrichGO.all@result[enrichGO.all@result$p.adjust <= padj.value.GO, ]) == 0) {
    print(paste("No significant GO BP terms for", x.name, "— returning NULL"))
    return(NULL)
  }

  enrichGO.res.list = list(All = enrichGO.all)

  # compareCluster Up vs Down
  enrichGO.compare = NULL
  if (nrow(up.df) >= count.cutoff && nrow(down.df) >= count.cutoff) {
    enrichGO.compare = tryCatch(compareCluster(geneClusters = GeneName ~ regulation, data = DEG.df,
                                               fun = "enrichGO", OrgDb = Species.ref,
                                               keyType = "SYMBOL", ont = "BP",
                                               pAdjustMethod = "BH",
                                               pvalueCutoff = padj.value.GO, qvalueCutoff = q.value.GO,
                                               universe = universe.genes),
        error = function(e) { message("[compareCluster GO] Failed: ", e$message); NULL })
    if (!is.null(enrichGO.compare)) {
      cmp.df = enrichGO.compare@compareClusterResult
      if (nrow(cmp.df[cmp.df$p.adjust <= padj.value.GO & cmp.df$Count >= count.cutoff, ]) >= 1)
        enrichGO.res.list$Compare = enrichGO.compare
    }
  }

  # Split up/down if requested
  if (split.up_down) {
    for (direction in c("Up", "Down")) {
      sub.df = if (direction == "Up") up.df else down.df
      if (nrow(sub.df) > count.cutoff) {
        enrich.x = enrichGO(sub.df$GeneName, OrgDb = Species.ref, ont = "BP",
                            keyType = "SYMBOL", readable = TRUE,
                            pvalueCutoff = padj.value.GO, qvalueCutoff = q.value.GO,
                            universe = universe.genes)
        if (!is.null(enrich.x) &&
            nrow(enrich.x@result[enrich.x@result$p.adjust <= padj.value.GO, ]) >= 1)
          enrichGO.res.list[[direction]] = enrich.x
      }
    }
  }

  # Workbook
  wb = openxlsx::createWorkbook()
  Add.Styled.Sheet(wb, "GO_BP_All", enrichGO.all@result)
  if (!is.null(enrichGO.compare))
    Add.Styled.Sheet(wb, "GO_BP_UpDown", enrichGO.compare@compareClusterResult)
  openxlsx::saveWorkbook(wb,
                         file = paste0(GO.dir, "GO_BP_", x.name, "_tables.xlsx"),
                         overwrite = TRUE)

  # Plots via shared engine
  Plot.Enrichment(res.list = enrichGO.res.list,
                  x.name = x.name,
                  DEG.df = DEG.df,
                  out.dir = GO.dir,
                  prefix = "GO_BP",
                  number.show = number.GOs,
                  count.cutoff = count.cutoff,
                  compare.obj = enrichGO.compare,
                  scale.color = custom.col.scale,
                  gradient.color = custom.gradient.scale)

  return(enrichGO.res.list)
}


## SECTION 11: LRT CLUSTER ANALYSIS


# Cluster LRT genes by expression pattern (degPatterns)
LRT.cluster = function(LRT.x, dds.x = dds, coldata.x = coldata, minc.x = NULL,
                       degPatterns.time = "Timepoint", degPatterns.col = "Condition",
                       cluster.colors = NULL) {

  if (nrow(LRT.x$AdjP_Significant) >= 3) {
    print("Significant DEGs found with adjusted p-value")
    sig_res_LRT = LRT.x$All %>%
      data.frame() %>% rownames_to_column(var = "gene") %>%
      as_tibble() %>% filter(padj < p.adj.LRT.cutoff)
  } else {
    print("No significant DEGs with adjusted p-value — using unadjusted p-value")
    sig_res_LRT = LRT.x$All %>%
      data.frame() %>% rownames_to_column(var = "gene") %>%
      as_tibble() %>% filter(pvalue < p.value.LRT.cutoff)
    if (nrow(sig_res_LRT) == 0) { print("NO DEGs FOUND"); return() }
    print("WARNING: proceeding with unadjusted p-value DEGs")
  }

  sigLRT_genes = sig_res_LRT %>% pull(gene)
  print(paste(length(sigLRT_genes), "significant LRT genes"))

  clustering_sig_genes = sig_res_LRT %>% arrange(pvalue)

  dds.rld = rlogTransformation(dds.x)
  matrix.rld = assay(dds.rld)
  cluster.rlog = matrix.rld[clustering_sig_genes$gene, ]

  minc.use = if (is.null(minc.x)) 1 else minc.x
  message(paste("Using minc =", minc.use, "for degPatterns clustering"))

  clusters = degPatterns(cluster.rlog, metadata = coldata.x,
                         time = degPatterns.time, col = degPatterns.col,
                         minc = minc.use, plot = FALSE)

  # validate / apply custom colors
  if (!is.null(cluster.colors)) {
    group.levels = coldata.x[[degPatterns.col]]
    group.levels = if (is.factor(group.levels)) levels(group.levels) else unique(as.character(group.levels))

    missing.groups = setdiff(group.levels, names(cluster.colors))
    if (length(missing.groups) > 0) {
      stop(paste("cluster.colors is missing colors for:",
                 paste(missing.groups, collapse = ", "),
                 "\nLevels present in", degPatterns.col, "are:",
                 paste(group.levels, collapse = ", ")))
    }

    clusters$plot = clusters$plot +
      scale_color_manual(values = cluster.colors) +
      scale_fill_manual(values = cluster.colors)
  }

  # --- combined plot: all clusters together, faceted ---
  pdf(paste0(LRT.dir, "LRT_cluster_degPatterns_plot_all.pdf"))
  print(clusters$plot)
  dev.off()

  # --- one plot per cluster ---
  cluster.ids = sort(unique(clusters$df$cluster))
  cluster.plots = list()

  for (cl in cluster.ids) {

    cluster.data = clusters$normalized %>% filter(cluster == cl)

    p.cluster = degPlotCluster(cluster.data,
                               time = degPatterns.time,
                               color = degPatterns.col,
                               min_genes = minc.use)

    if (!is.null(cluster.colors)) {
      p.cluster = p.cluster +
        scale_color_manual(values = cluster.colors) +
        scale_fill_manual(values = cluster.colors)
    }

    cluster.plots[[as.character(cl)]] = p.cluster

    pdf(paste0(LRT.dir, "LRT_cluster_degPatterns_plot_cluster", cl, ".pdf"))
    print(p.cluster)
    dev.off()
  }

  cluster.df = clusters$df
  output.list = list(LRT.cluster.df = cluster.df,
                     LRT.cluster.obj = clusters,
                     LRT.plot = clusters$plot,
                     LRT.cluster.plots = cluster.plots)
  return(output.list)
}

# Merge Excel files matching a filename pattern
merge_excel_by_pattern = function(directory,
                                  pattern,
                                  output_filename,
                                  cluster_pattern = "cluster_([0-9]+)") {

  # Get all Excel files matching pattern in directory
  files = list.files(directory,
                     pattern = pattern,
                     full.names = TRUE)

  if (length(files) == 0) {
    cat(sprintf("No files found matching '%s' in %s\n", pattern, directory))
    return(NULL)
  }

  cat(sprintf("Found %d files matching '%s'\n", length(files), pattern))

  df_list = list()
  for (file in files) {

    # Extract cluster number from filename
    filename = basename(file)
    cluster_match = regexpr(cluster_pattern, filename, perl = TRUE)

    if (cluster_match[1] != -1) {
      # Extract the cluster number
      match_start = attr(cluster_match, "capture.start")[1]
      match_length = attr(cluster_match, "capture.length")[1]
      cluster_num = substr(filename, match_start, match_start + match_length - 1)
      cluster_label = paste0("Cluster_", cluster_num)
    } else {
      cluster_label = "Unknown"
    }

    # Read file
    df = readxl::read_excel(file)

    if (nrow(df) > 0) {
      # Add Cluster column as FIRST column
      df = cbind(Cluster = cluster_label, df, stringsAsFactors = FALSE)

      df_list[[length(df_list) + 1]] = df
      cat(sprintf("  Read: %s -> %s (%d rows)\n",
                  basename(file), cluster_label, nrow(df)))
    }
  }

  # Merge with rbind
  if (length(df_list) > 0) {
    merged = do.call(rbind, df_list)
    rownames(merged) = NULL

    # Save
    output_path = file.path(directory, output_filename)
    writexl::write_xlsx(merged, path = output_path)

    cat(sprintf("\n✓ Merged %d files -> %s (%d total rows)\n",
                length(df_list), output_filename, nrow(merged)))
    cat(sprintf("✓ Saved to: %s\n\n", output_path))

    return(merged)
  }

  return(NULL)
}


# Jaccard Index for DEG set overlap

# Jaccard index of DEG overlap between comparisons
Compute_Jaccard.DEG = function(deg.list.x,
                               label.map = NULL) {

  gene.sets = lapply(deg.list.x, function(df) {
    if (is.null(df) || nrow(df) == 0) return(character(0))
    if ("GeneName" %in% colnames(df)) return(as.character(df$GeneName))
    warning("No GeneName column found — returning empty gene set")
    return(character(0))
  })

  if (!is.null(label.map)) {
    matched = names(label.map)[names(label.map) %in% names(gene.sets)]
    if (length(matched) > 0)
      names(gene.sets)[match(matched, names(gene.sets))] = label.map[matched]
  }

  n = length(gene.sets)
  nms = names(gene.sets)

  j.mat = matrix(NA_real_, n, n, dimnames = list(nms, nms))
  c.mat = matrix(NA_integer_, n, n, dimnames = list(nms, nms))
  u.mat = matrix(NA_integer_, n, n, dimnames = list(nms, nms))

  for (i in seq_len(n)) {
    for (j in seq_len(n)) {
      a = gene.sets[[i]]; b = gene.sets[[j]]
      inter = length(intersect(a, b))
      uni = length(union(a, b))
      j.mat[i, j] = if (uni == 0) 0 else inter / uni
      c.mat[i, j] = as.integer(inter)
      u.mat[i, j] = as.integer(uni)
    }
  }
  diag(j.mat) = 1L

  n.deg = setNames(lengths(gene.sets), nms)

  message("Compute_Jaccard.DEG — ", n, " comparisons")
  for (nm in nms) message("  ", nm, ": ", n.deg[nm], " DEGs")

  return(list(jaccard.mat = j.mat,
              count.mat = c.mat,
              union.mat = u.mat,
              n.deg = n.deg))
}

# Plot a Jaccard index matrix as a heatmap
Plot.Jaccard.DEG = function(jac.out,
                            x.name = "DEG_Jaccard",
                            out.dir = DEG.dir,
                            col.low = "#f7f7f7",
                            col.high = "#1a6696",
                            fontsize = 12,
                            width.x = 7,
                            height.x = 6,
                            save.xlsx = TRUE,
                            lower.tri.only = FALSE) {

  jac.mat = jac.out$jaccard.mat
  count.mat = jac.out$count.mat
  union.mat = jac.out$union.mat
  n.deg = jac.out$n.deg
  n = nrow(jac.mat)

  # Axis labels: comparison name + DEG count
  axis.labels = paste0(rownames(jac.mat), "\n(n = ", n.deg[rownames(jac.mat)], ")")

  # Mask for lower-triangle-only display
  show.cell = matrix(TRUE, n, n, dimnames = dimnames(jac.mat))
  if (lower.tri.only) {
    show.cell = lower.tri(show.cell, diag = FALSE)
    jac.mat[!show.cell] = NA_real_
  }

  # Cell text: "J = x.xx" off-diagonal, "-" on diagonal
  cell.labels = matrix("", n, n, dimnames = dimnames(jac.mat))
  for (i in seq_len(n)) {
    for (j in seq_len(n)) {
      cell.labels[i, j] = if (i == j) "—" else sprintf("J = %.2f", jac.out$jaccard.mat[i, j])
    }
  }

  # Colour scale
  col.fun = circlize::colorRamp2(c(0, 0.25, 0.5, 1),
      colorRampPalette(c(col.low, col.high))(4))

  # Cell rendering
  cell.fun = function(j, i, x, y, width, height, fill) {

    # Hidden cells (upper triangle + diagonal when lower.tri.only): draw nothing
    if (lower.tri.only && !show.cell[i, j]) return(invisible(NULL))

    if (i == j) {
      # Diagonal: grey rectangle + em dash (only reached when NOT lower.tri.only)
      grid::grid.rect(x = x, y = y, width = width, height = height,
                      gp = grid::gpar(fill = "#d9d9d9", col = "white", lwd = 2))
      grid::grid.text(cell.labels[i, j], x = x, y = y,
                      gp = grid::gpar(fontsize = fontsize - 1, col = "grey60"))
    } else {
      grid::grid.rect(x = x, y = y, width = width, height = height,
                      gp = grid::gpar(fill = fill, col = "white", lwd = 2))
      grid::grid.text(cell.labels[i, j], x = x, y = y,
          gp = grid::gpar(fontsize = fontsize - 1,
              fontface = "bold",
              col = ifelse(jac.out$jaccard.mat[i, j] > 0.5, "white", "grey15")))
    }
  }

  # Build heatmap
  ht = ComplexHeatmap::Heatmap(jac.mat,
      name = "Jaccard\nIndex",
      col = col.fun,
      na_col = "white",
      cell_fun = cell.fun,
      cluster_rows = FALSE,
      cluster_columns = FALSE,
      row_labels = axis.labels,
      column_labels = axis.labels,
      row_names_side = "left",
      row_names_gp = grid::gpar(fontsize = fontsize),
      column_names_gp = grid::gpar(fontsize = fontsize),
      column_names_rot = 45,
      rect_gp = if (lower.tri.only)
                               grid::gpar(type = "none")
      else
                               grid::gpar(col = "white", lwd = 2),
      heatmap_legend_param = list(at = c(0, 0.25, 0.5, 0.75, 1),
          labels = c("0", "0.25", "0.50", "0.75", "1.00"),
          legend_height = grid::unit(3, "cm"),
          title_gp = grid::gpar(fontsize = fontsize - 1, fontface = "bold"),
          labels_gp = grid::gpar(fontsize = fontsize - 2)),
      column_title = character(0))

  padding = grid::unit(c(4, 4, 4, 4), "mm")

  # Save PDF
  pdf.path = paste0(out.dir, "Jaccard_", x.name, ".pdf")
  pdf(pdf.path, width = width.x, height = height.x)
  ComplexHeatmap::draw(ht, padding = padding)
  dev.off()

  # Save PNG (600 dpi)
  png.path = paste0(out.dir, "Jaccard_", x.name, ".png")
  png(png.path, width = width.x * 600, height = height.x * 600, res = 600)
  ComplexHeatmap::draw(ht, padding = padding)
  dev.off()

  # Save xlsx (always the FULL matrix, not the masked one)
  if (save.xlsx) {
    full.jac = jac.out$jaccard.mat
    wb = openxlsx::createWorkbook()
    Add.Styled.Sheet(wb, "Jaccard_Index",
                     cbind(Comparison = rownames(full.jac), as.data.frame(round(full.jac, 4))))
    Add.Styled.Sheet(wb, "Intersection_n",
                     cbind(Comparison = rownames(count.mat), as.data.frame(count.mat)))
    Add.Styled.Sheet(wb, "Union_n",
                     cbind(Comparison = rownames(union.mat), as.data.frame(union.mat)))
    Add.Styled.Sheet(wb, "DEG_counts",
                     data.frame(Comparison = names(n.deg), N_DEGs = as.integer(n.deg)))
    openxlsx::saveWorkbook(wb,
                           file = paste0(out.dir, "Jaccard_", x.name, "_tables.xlsx"),
                           overwrite = TRUE)
  }

  message("Plot.Jaccard.DEG — saved: ", pdf.path)
  return(invisible(ht))
}


## SECTION 12: CLINICAL CORRELATION ANALYSIS (BULK RNA-SEQ)

# Correlate DEGs (or all genes) with clinical variables, with a Case-only and Control-only rho filter
Do.Clinical_Correlation = function(dds.x = dds, gene.universe = "DEG", min.mean.count = NULL,
    DEG.df = NULL, x.name = "Correlation", Clin.df = NULL, Sample_ID.col = "Sample_ID",
    Group.col = "Group", gene.col = "GeneName", Group.subset = NULL, Case.name = "PCOS",
    Control.name = "Control", corr.method = "spearman", corr.cutoff = 0.7, p.cutoff.x = 0.05,
    p.cutoff.type = c("FDR", "raw"), require.group.rho = TRUE, group.rho.cutoff = 0.5,
    group.na.action = c("drop", "keep"), sample.rename.pattern = NULL,
    sample.rename.replacement = "", run.shapiro = TRUE, Group.colors = NULL, save.plots = TRUE,
    check.outliers = TRUE, loo.fragile.threshold = 0.15, out.dir = NULL) {

  # Input checks
  p.cutoff.type = match.arg(p.cutoff.type)
  group.na.action = match.arg(group.na.action)

  # Pooled test column: Q.value (default) or P.value when p.cutoff.type = "raw"
  Sig.pval.col = if (p.cutoff.type == "FDR") "Q.value" else "P.value"

  if (!gene.universe %in% c("DEG", "all")) stop("gene.universe must be 'DEG' or 'all'.")
  if (gene.universe == "DEG" && (is.null(DEG.df) || nrow(DEG.df) == 0)) {
    stop("DEG.df must be supplied and non-empty when gene.universe = 'DEG'. ",
        "(Use gene.universe = 'all' to correlate every gene and treat DEG.df as an optional annotation.)")
  }
  if (!is.null(DEG.df) && !gene.col %in% colnames(DEG.df)) {
    stop(paste0("gene.col '", gene.col, "' not found in DEG.df."))
  }
  if (is.null(Clin.df)) stop("Clin.df must be supplied.")
  if (!Sample_ID.col %in% colnames(Clin.df)) stop(paste0("Sample_ID.col '", Sample_ID.col, "' not found in Clin.df."))
  if (!Group.col %in% colnames(Clin.df)) stop(paste0("Group.col '", Group.col, "' not found in Clin.df."))
  if (group.rho.cutoff < 0 || group.rho.cutoff > 1) stop("group.rho.cutoff must be between 0 and 1.")
  if (require.group.rho && !is.null(Group.subset) && length(Group.subset) < 2) {
    stop("require.group.rho = TRUE needs both groups — do not restrict Group.subset to one group.")
  }

  if (is.null(out.dir)) {
    out.dir = Make.dir(paste0(base.dir, "7_Correlation/", x.name))
  } else {
    out.dir = Make.dir(out.dir)
  }
  Plot.dir = Make.dir(paste0(out.dir, "Plots"))

  # Leave-one-out check on the pooled correlation (also flags negative correlations)
  LOO.Correlation = function(x, y, method = "spearman") {
    n = length(x)
    na.out = list(loo.rho = rep(NA_real_, n), min.rho = NA_real_, max.rho = NA_real_,
        max.drop = NA_real_, influential.idx = NA_integer_)
    if (n < 4) return(na.out)

    full.rho = suppressWarnings(stats::cor(x, y, method = method))
    loo.rho = vapply(seq_len(n), function(i) suppressWarnings(stats::cor(x[-i], y[-i], method = method)), numeric(1))
    if (is.na(full.rho) || all(is.na(loo.rho))) return(na.out)

    drop.vec = sign(full.rho) * (full.rho - loo.rho)
    return(list(loo.rho = loo.rho, min.rho = min(loo.rho, na.rm = TRUE),
        max.rho = max(loo.rho, na.rm = TRUE), max.drop = max(drop.vec, na.rm = TRUE),
        influential.idx = which.max(drop.vec)))
  }

  DEG.gene.set = character(0)
  DEG.annot = NULL
  if (!is.null(DEG.df)) {
    DEG.gene.set = unique(DEG.df[[gene.col]])

    annot.cols = intersect(c("log2FoldChange", "padj", "regulation"), colnames(DEG.df))
    if (length(annot.cols) > 0) {
      DEG.annot = DEG.df[!duplicated(DEG.df[[gene.col]]), c(gene.col, annot.cols), drop = FALSE]
      colnames(DEG.annot)[colnames(DEG.annot) == gene.col] = "Gene"
      colnames(DEG.annot)[colnames(DEG.annot) %in% annot.cols] = paste0("DEG_", annot.cols)
    }
  }

  # Clinical variable subset & Group filtering
  if (!is.null(Group.subset)) {
    Clin.df = Clin.df[Clin.df[[Group.col]] %in% Group.subset, ]
  }
  Clin.cols = setdiff(colnames(Clin.df), c(Sample_ID.col, Group.col))

  print(paste0("=== Do.Clinical_Correlation: ", x.name, " (gene.universe = '", gene.universe, "') ==="))
  print(paste0("Donors: ", nrow(Clin.df),
      " | ", Case.name, ": ", sum(Clin.df[[Group.col]] == Case.name, na.rm = TRUE),
      " | ", Control.name, ": ", sum(Clin.df[[Group.col]] == Control.name, na.rm = TRUE)))
  print(paste("Clinical variables:", length(Clin.cols)))
  print(paste0("Significance: pooled ", Sig.pval.col, " <= ", p.cutoff.x,
      if (require.group.rho) paste0(" AND |rho| >= ", group.rho.cutoff, " in both ", Case.name, " and ",
          Control.name, " (same sign as pooled rho; groups with < 3 donors: ", group.na.action, ")") else ""))

  n.case.x = sum(Clin.df[[Group.col]] == Case.name, na.rm = TRUE)
  n.control.x = sum(Clin.df[[Group.col]] == Control.name, na.rm = TRUE)
  if (require.group.rho && group.na.action == "drop" && min(n.case.x, n.control.x) < 3) {
    warning(paste0(x.name, ": a group has < 3 donors, so no group rho can be computed and every ",
        "pair will be removed by the group rho filter (group.na.action = 'drop')."))
  }

  # Colour palette for scatter plots
  if (is.null(Group.colors)) {
    Group.colors = setNames(c("#758407", "#611242"), c(Control.name, Case.name))
  }

  # Shapiro-Wilk normality screen (optional)
  Shapiro.df = NULL
  if (run.shapiro) {
    Shapiro.df = data.frame(Variable = Clin.cols, Case = NA_real_, Control = NA_real_,
        Case_Control = NA_real_, Case_N = NA_integer_, Control_N = NA_integer_, Total_N = NA_integer_)

    for (i in seq_along(Clin.cols)) {
      var.x = Clin.cols[i]

      case.vals = na.omit(Clin.df[[var.x]][Clin.df[[Group.col]] == Case.name])
      control.vals = na.omit(Clin.df[[var.x]][Clin.df[[Group.col]] == Control.name])
      all.vals = na.omit(Clin.df[[var.x]])

      Shapiro.df$Case_N[i] = length(case.vals)
      Shapiro.df$Control_N[i] = length(control.vals)
      Shapiro.df$Total_N[i] = length(all.vals)

      if (length(case.vals) >= 3) Shapiro.df$Case[i] = shapiro.test(case.vals)$p.value
      if (length(control.vals) >= 3) Shapiro.df$Control[i] = shapiro.test(control.vals)$p.value
      if (length(all.vals) >= 3) Shapiro.df$Case_Control[i] = shapiro.test(all.vals)$p.value

      if (save.plots) {
        dist.plot = ggplot(data.frame(values = all.vals), aes(x = values)) +
          geom_histogram(aes(y = after_stat(density)), fill = "steelblue",
              colour = "black", alpha = 0.7, bins = 10) +
          geom_density(colour = "darkred", linewidth = 1.1) +
          labs(title = paste0(var.x, " (n = ", length(all.vals), ")"), x = var.x, y = "Density") +
          theme_cowplot()
        ggsave2(filename = paste0(out.dir, "Distribution_", var.x, ".pdf"),
            plot = dist.plot, width = 6, height = 4.5)
      }
    }
  }

  # Normalised counts
  norm.counts = counts(dds.x, normalized = TRUE)

  sample.ids = colnames(norm.counts)
  if (!is.null(sample.rename.pattern)) {
    sample.ids = gsub(sample.rename.pattern, sample.rename.replacement, sample.ids)
  }
  colnames(norm.counts) = sample.ids

  # Build the gene universe to test
  if (gene.universe == "DEG") {
    DEG.vec = intersect(unique(DEG.df[[gene.col]]), rownames(norm.counts))
    missing.genes = setdiff(unique(DEG.df[[gene.col]]), rownames(norm.counts))
    if (length(missing.genes) > 0) {
      print(paste("Warning:", length(missing.genes), "DEG.df genes not found in dds.x — skipped"))
    }
  } else {
    DEG.vec = rownames(norm.counts)
    if (!is.null(min.mean.count)) {
      keep = rowMeans(norm.counts) >= min.mean.count
      DEG.vec = rownames(norm.counts)[keep]
      print(paste0("min.mean.count = ", min.mean.count, " — retaining ", length(DEG.vec),
          " of ", nrow(norm.counts), " genes"))
    }
    if (length(DEG.gene.set) > 0) {
      print(paste0(sum(DEG.vec %in% DEG.gene.set), " of ", length(DEG.vec),
          " tested genes are annotated as DEGs (Is_DEG = TRUE)"))
    }
  }
  print(paste("Genes to correlate:", length(DEG.vec)))
  print(paste("Total tests to run (genes x clinical variables):", length(DEG.vec) * length(Clin.cols)))
  if (gene.universe == "all" && length(DEG.vec) * length(Clin.cols) > 50000) {
    print("This is a large test set — expect this to take a few minutes.")
  }

  All_Corr.list = list()
  Case_Corr.list = list()
  Control_Corr.list = list()
  Cutoff_All.list = list()
  Cutoff_Case.list = list()
  Cutoff_Control.list = list()
  Overlap.list = list()
  Sig_test.list = list()
  Clin_Expr.list = list()

  gene.counter = 0

  for (gene.x in DEG.vec) {

    gene.counter = gene.counter + 1
    if (gene.universe == "all" && gene.counter %% 2000 == 0) {
      print(paste0("  ...", gene.counter, " / ", length(DEG.vec), " genes processed"))
    }

    gene.expr = data.frame(Sample_ID = colnames(norm.counts),
        Expression = as.numeric(norm.counts[gene.x, ]), stringsAsFactors = FALSE)
    colnames(gene.expr)[1] = Sample_ID.col

    Clin_Expr.df = merge(Clin.df, gene.expr, by = Sample_ID.col, all.x = TRUE)

    if (sum(!is.na(Clin_Expr.df$Expression)) < 3) {
      next
    }

    Clin_Expr.list[[gene.x]] = Clin_Expr.df

    corr.cols = c(Clin.cols, "Expression")

    Corr.mat_all = cor(Clin_Expr.df[, corr.cols], use = "pairwise.complete.obs", method = corr.method)
    Corr.vec_all = Corr.mat_all["Expression", ]
    Corr.vec_all = Corr.vec_all[names(Corr.vec_all) != "Expression"]

    Corr.vec_case = setNames(rep(NA_real_, length(Clin.cols)), Clin.cols)
    Corr.vec_control = Corr.vec_case

    case.rows = !is.na(Clin_Expr.df[[Group.col]]) & Clin_Expr.df[[Group.col]] == Case.name
    control.rows = !is.na(Clin_Expr.df[[Group.col]]) & Clin_Expr.df[[Group.col]] == Control.name

    if (sum(case.rows) >= 3) {
      Corr.mat_case = cor(Clin_Expr.df[case.rows, corr.cols], use = "pairwise.complete.obs", method = corr.method)
      Corr.vec_case = Corr.mat_case["Expression", names(Corr.vec_case)]
    }
    if (sum(control.rows) >= 3) {
      Corr.mat_control = cor(Clin_Expr.df[control.rows, corr.cols], use = "pairwise.complete.obs", method = corr.method)
      Corr.vec_control = Corr.mat_control["Expression", names(Corr.vec_control)]
    }

    All_Corr.list[[gene.x]] = data.frame(Comparison = x.name, Gene = gene.x, t(as.data.frame(Corr.vec_all)))
    Case_Corr.list[[gene.x]] = data.frame(Comparison = x.name, Gene = gene.x, t(as.data.frame(Corr.vec_case)))
    Control_Corr.list[[gene.x]] = data.frame(Comparison = x.name, Gene = gene.x, t(as.data.frame(Corr.vec_control)))

    pass.all = names(Corr.vec_all)[!is.na(Corr.vec_all) & abs(Corr.vec_all) >= corr.cutoff]
    pass.case = names(Corr.vec_case)[!is.na(Corr.vec_case) & abs(Corr.vec_case) >= corr.cutoff]
    pass.control = names(Corr.vec_control)[!is.na(Corr.vec_control) & abs(Corr.vec_control) >= corr.cutoff]

    if (length(pass.all) > 0) {
      Cutoff_All.list[[gene.x]] = data.frame(Comparison = x.name, Gene = gene.x,
          t(as.data.frame(Corr.vec_all[pass.all])))
    }
    if (length(pass.case) > 0) {
      Cutoff_Case.list[[gene.x]] = data.frame(Comparison = x.name, Gene = gene.x,
          t(as.data.frame(Corr.vec_case[pass.case])))
    }
    if (length(pass.control) > 0) {
      Cutoff_Control.list[[gene.x]] = data.frame(Comparison = x.name, Gene = gene.x,
          t(as.data.frame(Corr.vec_control[pass.control])))
    }

    # Cutoff_Overlap: |rho| >= corr.cutoff in both groups with the same sign
    overlap.vars = intersect(pass.case, pass.control)
    overlap.vars = overlap.vars[sign(Corr.vec_case[overlap.vars]) == sign(Corr.vec_control[overlap.vars])]
    if (length(overlap.vars) > 0) {
      Overlap.list[[gene.x]] = data.frame(Comparison = x.name, Gene = gene.x, Measurement = overlap.vars,
          Correlation_Rho = unname(Corr.vec_all[overlap.vars]),
          Case_Correlation_Rho = unname(Corr.vec_case[overlap.vars]),
          Control_Correlation_Rho = unname(Corr.vec_control[overlap.vars]))
    }

    for (var.x in Clin.cols) {

      n.x = sum(!is.na(Clin_Expr.df$Expression) & !is.na(Clin_Expr.df[[var.x]]))
      if (n.x < 3) next

      # Pooled (all-donor) test
      test.x = cor.test(Clin_Expr.df$Expression, Clin_Expr.df[[var.x]], method = corr.method)

      # Group-specific correlation + significance (Case-only / Control-only)
      case.expr = Clin_Expr.df$Expression[case.rows]
      case.var = Clin_Expr.df[[var.x]][case.rows]
      case.keep = !is.na(case.expr) & !is.na(case.var)
      Case.N.x = sum(case.keep)
      Case.Rho.x = NA_real_
      Case.P.x = NA_real_
      if (Case.N.x >= 3) {
        case.test = tryCatch(suppressWarnings(cor.test(case.expr[case.keep], case.var[case.keep], method = corr.method)),
            error = function(e) NULL)
        if (!is.null(case.test)) {
          Case.Rho.x = unname(case.test$estimate)
          Case.P.x = case.test$p.value
        }
      }

      control.expr = Clin_Expr.df$Expression[control.rows]
      control.var = Clin_Expr.df[[var.x]][control.rows]
      control.keep = !is.na(control.expr) & !is.na(control.var)
      Control.N.x = sum(control.keep)
      Control.Rho.x = NA_real_
      Control.P.x = NA_real_
      if (Control.N.x >= 3) {
        control.test = tryCatch(suppressWarnings(cor.test(control.expr[control.keep], control.var[control.keep], method = corr.method)),
            error = function(e) NULL)
        if (!is.null(control.test)) {
          Control.Rho.x = unname(control.test$estimate)
          Control.P.x = control.test$p.value
        }
      }

      Sig_test.list[[paste0(gene.x, "_", var.x)]] = data.frame(Comparison = x.name, Gene = gene.x,
          Measurement = var.x, Correlation_Rho = unname(test.x$estimate), P.value = test.x$p.value,
          N = n.x, Case_Correlation_Rho = Case.Rho.x, Case_P.value = Case.P.x, Case_N = Case.N.x,
          Control_Correlation_Rho = Control.Rho.x, Control_P.value = Control.P.x, Control_N = Control.N.x)
    }
  }

  All_Corr.df = bind_rows(All_Corr.list)
  Case_Corr.df = bind_rows(Case_Corr.list)
  Control_Corr.df = bind_rows(Control_Corr.list)
  Cutoff_All.df = bind_rows(Cutoff_All.list)
  Cutoff_Case.df = bind_rows(Cutoff_Case.list)
  Cutoff_Control.df = bind_rows(Cutoff_Control.list)
  Overlap.df = bind_rows(Overlap.list)
  Sig_test.df = bind_rows(Sig_test.list)

  if (nrow(Sig_test.df) > 0) {
    # BH correction per clinical variable
    Sig_test.df = Sig_test.df %>%
      dplyr::group_by(Measurement) %>%
      dplyr::mutate(Q.value = p.adjust(P.value, method = "BH"),
          Case_Q.value = p.adjust(Case_P.value, method = "BH"),
          Control_Q.value = p.adjust(Control_P.value, method = "BH")) %>%
      dplyr::ungroup() %>%
      as.data.frame()

    Sig_test.df$Effect_Size = cut(abs(Sig_test.df$Correlation_Rho), breaks = c(0, 0.3, 0.5, 0.7, 1.0),
        labels = c("Weak", "Moderate", "Strong", "Very Strong"), include.lowest = TRUE)

    # Concordant = Case-only and Control-only rho have the same sign
    case.sign = sign(Sig_test.df$Case_Correlation_Rho)
    control.sign = sign(Sig_test.df$Control_Correlation_Rho)
    Sig_test.df$Concordance = dplyr::case_when(is.na(case.sign) | is.na(control.sign) ~ NA_character_,
        case.sign == 0 | control.sign == 0 ~ NA_character_,
        case.sign == control.sign ~ "Concordant",
        TRUE ~ "Discordant")

    # Group rho filter: Pass, Fail or Untestable (a group has < 3 donors)
    untestable = is.na(Sig_test.df$Case_Correlation_Rho) | is.na(Sig_test.df$Control_Correlation_Rho)
    pooled.sign = sign(Sig_test.df$Correlation_Rho)
    group.pass = !untestable &
      abs(Sig_test.df$Case_Correlation_Rho) >= group.rho.cutoff &
      abs(Sig_test.df$Control_Correlation_Rho) >= group.rho.cutoff &
      case.sign == pooled.sign & control.sign == pooled.sign
    Sig_test.df$Group_Rho_Filter = ifelse(untestable, "Untestable", ifelse(group.pass %in% TRUE, "Pass", "Fail"))

    Sig_test.df$Is_DEG = Sig_test.df$Gene %in% DEG.gene.set
    if (!is.null(DEG.annot)) {
      Sig_test.df = merge(Sig_test.df, DEG.annot, by = "Gene", all.x = TRUE, sort = FALSE)
    }

    print(paste0("Total tests: ", nrow(Sig_test.df),
        " | pooled p<=", p.cutoff.x, ": ", sum(Sig_test.df$P.value <= p.cutoff.x, na.rm = TRUE),
        " | pooled q<=", p.cutoff.x, ": ", sum(Sig_test.df$Q.value <= p.cutoff.x, na.rm = TRUE),
        " | both groups |rho| >= ", group.rho.cutoff, ": ", sum(Sig_test.df$Group_Rho_Filter == "Pass")))
    print(paste0("Group-specific tests — ", Case.name, ": ",
        sum(!is.na(Sig_test.df$Case_Correlation_Rho)), " valid (n>=3) | ",
        Control.name, ": ", sum(!is.na(Sig_test.df$Control_Correlation_Rho)), " valid (n>=3)"))
  } else {
    Sig_test.df = data.frame(Comparison = character(0), Gene = character(0), Measurement = character(0),
        Correlation_Rho = numeric(0), P.value = numeric(0), N = integer(0),
        Case_Correlation_Rho = numeric(0), Case_P.value = numeric(0), Case_N = integer(0),
        Control_Correlation_Rho = numeric(0), Control_P.value = numeric(0), Control_N = integer(0),
        Q.value = numeric(0), Case_Q.value = numeric(0), Control_Q.value = numeric(0),
        Effect_Size = character(0), Concordance = character(0), Group_Rho_Filter = character(0),
        Is_DEG = logical(0))
  }

  ## SIGNIFICANCE CALL

  # Step 1: pooled test significant on Sig.pval.col
  Significant_Before_Group_Filter.df = Sig_test.df[!is.na(Sig_test.df[[Sig.pval.col]]) &
      Sig_test.df[[Sig.pval.col]] <= p.cutoff.x, ]

  # Step 2: |rho| >= group.rho.cutoff in Case and in Control, same sign as the pooled rho
  if (require.group.rho) {
    keep.x = Significant_Before_Group_Filter.df$Group_Rho_Filter == "Pass"
    if (group.na.action == "keep") {
      keep.x = keep.x | Significant_Before_Group_Filter.df$Group_Rho_Filter == "Untestable"
    }
    Significant.df = Significant_Before_Group_Filter.df[keep.x, ]
    print(paste0("Group rho filter: kept ", nrow(Significant.df), " of ", nrow(Significant_Before_Group_Filter.df),
        " pooled-significant pairs (Pass: ", sum(Significant_Before_Group_Filter.df$Group_Rho_Filter == "Pass"),
        " | Fail: ", sum(Significant_Before_Group_Filter.df$Group_Rho_Filter == "Fail"),
        " | Untestable: ", sum(Significant_Before_Group_Filter.df$Group_Rho_Filter == "Untestable"), ")"))
  } else {
    Significant.df = Significant_Before_Group_Filter.df
  }

  if (length(DEG.gene.set) > 0 && nrow(Significant.df) > 0) {
    print(paste0("Significant pairs also flagged as DEGs (Is_DEG): ",
        sum(Significant.df$Is_DEG, na.rm = TRUE), " of ", nrow(Significant.df)))
  }

  ## LEAVE-ONE-OUT ROBUSTNESS
  Outlier.df = NULL

  if (check.outliers && nrow(Significant.df) > 0) {

    outlier.rows = vector("list", nrow(Significant.df))

    for (i in seq_len(nrow(Significant.df))) {
      gene.x = Significant.df$Gene[i]
      var.x = Significant.df$Measurement[i]

      Clin_Expr.df = Clin_Expr.list[[gene.x]]
      keep = !is.na(Clin_Expr.df$Expression) & !is.na(Clin_Expr.df[[var.x]])
      expr.vec = Clin_Expr.df$Expression[keep]
      clin.vec = Clin_Expr.df[[var.x]][keep]
      sample.vec = Clin_Expr.df[[Sample_ID.col]][keep]

      loo = LOO.Correlation(clin.vec, expr.vec, method = corr.method)

      outlier.rows[[i]] = data.frame(Gene = gene.x, Measurement = var.x,
          LOO_Rho_Min = round(loo$min.rho, 3),
          LOO_Rho_Max = round(loo$max.rho, 3),
          LOO_Max_Rho_Drop = round(loo$max.drop, 3),
          LOO_Fragile = !is.na(loo$max.drop) && loo$max.drop > loo.fragile.threshold,
          LOO_Influential_Sample = if (!is.na(loo$influential.idx)) sample.vec[loo$influential.idx] else NA_character_)
    }

    Outlier.df = bind_rows(outlier.rows)
    Significant.df = merge(Significant.df, Outlier.df, by = c("Gene", "Measurement"), all.x = TRUE, sort = FALSE)
  }

  ## SCATTER PLOTS
  # Plotted when significant
  Plot_candidates.df = Significant.df[which(abs(Significant.df$Correlation_Rho) >= corr.cutoff), ]

  plot.list = list()
  if (save.plots && nrow(Plot_candidates.df) > 0) {
    for (i in seq_len(nrow(Plot_candidates.df))) {

      gene.x = Plot_candidates.df$Gene[i]
      var.x = Plot_candidates.df$Measurement[i]
      rho.x = Plot_candidates.df$Correlation_Rho[i]
      p.x = Plot_candidates.df$P.value[i]
      q.x = Plot_candidates.df$Q.value[i]
      n.x = Plot_candidates.df$N[i]
      deg.x = if ("Is_DEG" %in% colnames(Plot_candidates.df)) Plot_candidates.df$Is_DEG[i] else NA
      fragile.x = if ("LOO_Fragile" %in% colnames(Plot_candidates.df)) isTRUE(Plot_candidates.df$LOO_Fragile[i]) else FALSE

      Clin_Expr.df = Clin_Expr.list[[gene.x]]

      subtitle.x = sprintf("rho = %.2f, p = %.3g, q = %.3g, n = %d%s%s",
          rho.x, p.x, q.x, n.x,
          ifelse(isTRUE(deg.x), " | DEG", ""),
          ifelse(fragile.x, " | ⚠ LOO-fragile", ""))

      plot.x = ggplot(Clin_Expr.df, aes(x = .data[[var.x]], y = Expression)) +
        geom_point(aes(colour = .data[[Group.col]], shape = .data[[Group.col]]), size = 3.5) +
        scale_colour_manual(values = Group.colors) +
        geom_smooth(method = "lm", se = TRUE, colour = "red", fill = "red",
            alpha = 0.15, linewidth = 0.9) +
        labs(title = x.name, subtitle = subtitle.x, x = var.x, y = paste(gene.x, "(normalised counts)")) +
        theme_cowplot() +
        theme(legend.title = element_blank())

      plot.name = paste0(gene.x, "_", var.x)
      plot.list[[plot.name]] = plot.x

      ggsave2(filename = paste0(Plot.dir, plot.name, "_sig.pdf"), plot = plot.x, width = 6, height = 5)
    }
  }

  ## SUMMARIES
  Summary_Gene.df = NULL
  Summary_Var.df = NULL
  if (nrow(Sig_test.df) > 0) {
    Summary_Gene.df = Sig_test.df %>%
      group_by(Gene) %>%
      summarise(Is_DEG = any(Is_DEG),
          Total_Tests = n(),
          Sig_Nominal = sum(P.value <= p.cutoff.x, na.rm = TRUE),
          Sig_FDR = sum(Q.value <= p.cutoff.x, na.rm = TRUE),
          N_Group_Rho_Pass = sum(Group_Rho_Filter == "Pass", na.rm = TRUE),
          N_Concordant = sum(Concordance == "Concordant", na.rm = TRUE),
          Mean_N = round(mean(N, na.rm = TRUE), 1),
          Mean_Abs_Rho = round(mean(abs(Correlation_Rho), na.rm = TRUE), 3),
          .groups = "drop")

    Summary_Var.df = Sig_test.df %>%
      group_by(Measurement) %>%
      summarise(Total_Tests = n(),
          Sig_Nominal = sum(P.value <= p.cutoff.x, na.rm = TRUE),
          Sig_FDR = sum(Q.value <= p.cutoff.x, na.rm = TRUE),
          N_Group_Rho_Pass = sum(Group_Rho_Filter == "Pass", na.rm = TRUE),
          N_Concordant = sum(Concordance == "Concordant", na.rm = TRUE),
          Mean_Abs_Rho = round(mean(abs(Correlation_Rho), na.rm = TRUE), 3),
          Max_Abs_Rho = round(max(abs(Correlation_Rho), na.rm = TRUE), 3),
          .groups = "drop") %>%
      arrange(desc(Sig_FDR))
  }

  print(paste("Correlation tests run:", nrow(Sig_test.df)))
  print(paste0("Pooled ", Sig.pval.col, " <= ", p.cutoff.x, ": ", nrow(Significant_Before_Group_Filter.df),
      " | after group rho filter: ", nrow(Significant.df),
      " | of those, also |pooled rho| >= ", corr.cutoff, " (plotted): ", nrow(Plot_candidates.df)))
  if (check.outliers && !is.null(Outlier.df)) {
    print(paste0("LOO-fragile among significant pairs: ", sum(Outlier.df$LOO_Fragile, na.rm = TRUE),
        " of ", nrow(Outlier.df)))
  }

  # Save combined workbook
  wb = openxlsx::createWorkbook()
  if (!is.null(Shapiro.df)) Add.Styled.Sheet(wb, "Shapiro_Wilks", Shapiro.df)
  Add.Styled.Sheet(wb, "All_Correlations", All_Corr.df)
  Add.Styled.Sheet(wb, "Case_Correlations", Case_Corr.df)
  Add.Styled.Sheet(wb, "Control_Correlations", Control_Corr.df)
  Add.Styled.Sheet(wb, "Cutoff_All", Cutoff_All.df)
  Add.Styled.Sheet(wb, "Cutoff_Case", Cutoff_Case.df)
  Add.Styled.Sheet(wb, "Cutoff_Control", Cutoff_Control.df)
  Add.Styled.Sheet(wb, "Cutoff_Overlap", Overlap.df)
  Add.Styled.Sheet(wb, "Significance_Tests", Sig_test.df)
  Add.Styled.Sheet(wb, "Significant_Before_Group_Filter", Significant_Before_Group_Filter.df)
  Add.Styled.Sheet(wb, paste0("Significant_", p.cutoff.type), Significant.df)
  Add.Styled.Sheet(wb, "Plot_Candidates", Plot_candidates.df)
  if (!is.null(Outlier.df)) Add.Styled.Sheet(wb, "Outlier_Diagnostics", Outlier.df)
  Add.Styled.Sheet(wb, "Summary_by_Gene", Summary_Gene.df)
  Add.Styled.Sheet(wb, "Summary_by_Variable", Summary_Var.df)
  openxlsx::saveWorkbook(wb, file = paste0(out.dir, x.name, "_Clinical_Correlation.xlsx"), overwrite = TRUE)

  print(paste("Do.Clinical_Correlation complete — output saved to", out.dir))

  return(list(Shapiro = Shapiro.df, All_Correlations = All_Corr.df, Case_Correlations = Case_Corr.df,
      Control_Correlations = Control_Corr.df, Cutoff_All = Cutoff_All.df, Cutoff_Case = Cutoff_Case.df,
      Cutoff_Control = Cutoff_Control.df, Cutoff_Overlap = Overlap.df, Significance_Tests = Sig_test.df,
      Significant_Before_Group_Filter = Significant_Before_Group_Filter.df, Significant = Significant.df,
      Plot_Candidates = Plot_candidates.df, Outlier_Diagnostics = Outlier.df,
      Summary_by_Gene = Summary_Gene.df, Summary_by_Variable = Summary_Var.df, Plots = plot.list,
      P_cutoff_Type = p.cutoff.type, Group_Rho_Cutoff = if (require.group.rho) group.rho.cutoff else NA))
}

# Export the significant gene x clinical correlations as a supplementary table
Export.Supplementary_Table = function(Sig.df, run.col = "Run", strip.prefix = NULL, round.digits = 3,
    x.name = "All_Treatments", sheet.name = "Supplementary_Data", out.dir = Correlation.dir,
    save.xlsx = TRUE) {

  # Input checks
  if (is.null(Sig.df) || nrow(Sig.df) == 0) {
    print("Export.Supplementary_Table: Sig.df is empty — nothing to export.")
    return(invisible(NULL))
  }
  if (!run.col %in% colnames(Sig.df)) {
    stop(paste0("run.col '", run.col, "' not found in Sig.df."))
  }

  out.dir = Make.dir(out.dir)

  # Treatment label
  Treatment = as.character(Sig.df[[run.col]])
  if (!is.null(strip.prefix)) {
    Treatment = sub(strip.prefix, "", Treatment)
  }

  # Core columns: the pooled (all-donor) correlation test
  Supp.df = data.frame(Treatment = Treatment, Gene = Sig.df$Gene, Clinical_Variable = Sig.df$Measurement,
      N = Sig.df$N, Spearman_Rho = round(Sig.df$Correlation_Rho, round.digits),
      Direction = ifelse(Sig.df$Correlation_Rho >= 0, "Positive", "Negative"),
      P_value = signif(Sig.df$P.value, 3), FDR_Q_value = signif(Sig.df$Q.value, 3),
      Effect_Size = as.character(Sig.df$Effect_Size), stringsAsFactors = FALSE)

  # Group-specific (Case-only / Control-only) rho + significance
  has.case = all(c("Case_Correlation_Rho", "Case_P.value", "Case_N") %in% colnames(Sig.df))
  has.control = all(c("Control_Correlation_Rho", "Control_P.value", "Control_N") %in% colnames(Sig.df))

  if (has.case) {
    Supp.df$Case_N = Sig.df$Case_N
    Supp.df$Case_Spearman_Rho = round(Sig.df$Case_Correlation_Rho, round.digits)
    Supp.df$Case_P_value = signif(Sig.df$Case_P.value, 3)
    if ("Case_Q.value" %in% colnames(Sig.df)) {
      Supp.df$Case_FDR_Q_value = signif(Sig.df$Case_Q.value, 3)
    }
  }
  if (has.control) {
    Supp.df$Control_N = Sig.df$Control_N
    Supp.df$Control_Spearman_Rho = round(Sig.df$Control_Correlation_Rho, round.digits)
    Supp.df$Control_P_value = signif(Sig.df$Control_P.value, 3)
    if ("Control_Q.value" %in% colnames(Sig.df)) {
      Supp.df$Control_FDR_Q_value = signif(Sig.df$Control_Q.value, 3)
    }
  }

  # Concordance
  if ("Concordance" %in% colnames(Sig.df)) {
    Supp.df$Concordance = Sig.df$Concordance
  } else if (has.case && has.control) {
    case.sign = sign(Sig.df$Case_Correlation_Rho)
    control.sign = sign(Sig.df$Control_Correlation_Rho)
    Supp.df$Concordance = dplyr::case_when(is.na(case.sign) | is.na(control.sign) ~ NA_character_,
        case.sign == 0 | control.sign == 0 ~ NA_character_,
        case.sign == control.sign ~ "Concordant",
        TRUE ~ "Discordant")
  }
  if ("Group_Rho_Filter" %in% colnames(Sig.df)) {
    Supp.df$Group_Rho_Filter = Sig.df$Group_Rho_Filter
  }

  # DEG annotation columns
  if ("Is_DEG" %in% colnames(Sig.df)) {
    Supp.df$Is_DEG = ifelse(Sig.df$Is_DEG, "Yes", "No")
  }
  if ("DEG_log2FoldChange" %in% colnames(Sig.df)) {
    Supp.df$DEG_log2FoldChange = round(Sig.df$DEG_log2FoldChange, round.digits)
  }
  if ("DEG_padj" %in% colnames(Sig.df)) {
    Supp.df$DEG_padj = signif(Sig.df$DEG_padj, 3)
  }
  if ("DEG_regulation" %in% colnames(Sig.df)) {
    Supp.df$DEG_regulation = Sig.df$DEG_regulation
  }

  # Leave-one-out robustness
  if ("LOO_Fragile" %in% colnames(Sig.df)) {
    Supp.df$LOO_Robust = ifelse(is.na(Sig.df$LOO_Fragile), NA_character_,
        ifelse(Sig.df$LOO_Fragile, "No", "Yes"))
  }
  if ("LOO_Max_Rho_Drop" %in% colnames(Sig.df)) {
    Supp.df$LOO_Max_Rho_Drop = round(Sig.df$LOO_Max_Rho_Drop, round.digits)
  }
  if ("LOO_Influential_Sample" %in% colnames(Sig.df)) {
    Supp.df$LOO_Influential_Sample = Sig.df$LOO_Influential_Sample
  }

  # Order: by Treatment, then most significant (lowest FDR q) first
  Supp.df = Supp.df[order(Supp.df$Treatment, Supp.df$FDR_Q_value), ]
  rownames(Supp.df) = NULL

  print(paste0("Export.Supplementary_Table: ", nrow(Supp.df),
      " rows across ", length(unique(Supp.df$Treatment)), " treatment(s)"))
  if ("Concordance" %in% colnames(Supp.df)) {
    print(paste0("Export.Supplementary_Table: Concordance — Concordant: ",
        sum(Supp.df$Concordance == "Concordant", na.rm = TRUE),
        " | Discordant: ", sum(Supp.df$Concordance == "Discordant", na.rm = TRUE),
        " | NA (insufficient group N or zero rho): ", sum(is.na(Supp.df$Concordance))))
  }

  if (save.xlsx) {
    wb = openxlsx::createWorkbook()
    Add.Styled.Sheet(wb, sheet.name, Supp.df)
    out.file = paste0(out.dir, x.name, "_Supplementary_Table.xlsx")
    openxlsx::saveWorkbook(wb, file = out.file, overwrite = TRUE)
    print(paste("Export.Supplementary_Table: saved to", out.file))
  }

  return(Supp.df)
}

# Heatmap of clinical-correlation significance
Plot.Correlation.Heatmap = function(Sig.df,
                                    row.col = "Run",
                                    col.col = "Measurement",
                                    all.rows = NULL,
                                    all.cols = NULL,
                                    row.order = NULL,
                                    col.order = NULL,
                                    orientation = c("horizontal", "vertical"),
                                    text.threshold = 25,
                                    fill.low = "#FFF5E6",
                                    fill.high = "#D62828",
                                    legend.title = "Significant\nCorrelations",
                                    x.lab = NULL,
                                    y.lab = NULL,
                                    x.name = "All_Runs",
                                    out.dir = Correlation.dir,
                                    width.x = NULL,
                                    height.x = NULL,
                                    save.xlsx = TRUE) {

  orientation = match.arg(orientation)

  if (!row.col %in% colnames(Sig.df)) stop(paste0("row.col '", row.col, "' not found in Sig.df."))
  if (!col.col %in% colnames(Sig.df)) stop(paste0("col.col '", col.col, "' not found in Sig.df."))

  out.dir = Make.dir(out.dir)

  Sig.df[[row.col]] = as.character(Sig.df[[row.col]])
  Sig.df[[col.col]] = as.character(Sig.df[[col.col]])

  # Count significant hits per row.col x col.col cell
  count.df = Sig.df %>%
    dplyr::group_by(.data[[row.col]], .data[[col.col]]) %>%
    dplyr::summarise(N_Sig = dplyr::n(), .groups = "drop")

  row.levels.all = as.character(if (!is.null(all.rows)) union(all.rows, unique(count.df[[row.col]])) else unique(count.df[[row.col]]))
  col.levels.all = as.character(if (!is.null(all.cols)) union(all.cols, unique(count.df[[col.col]])) else unique(count.df[[col.col]]))

  grid.df = expand.grid(row.col.vals = row.levels.all, col.col.vals = col.levels.all,
                        stringsAsFactors = FALSE, KEEP.OUT.ATTRS = FALSE)
  colnames(grid.df) = c(row.col, col.col)
  count.df = merge(grid.df, count.df, by = c(row.col, col.col), all.x = TRUE)

  row.totals = count.df %>% dplyr::group_by(.data[[row.col]]) %>%
    dplyr::summarise(Total = sum(N_Sig, na.rm = TRUE)) %>% dplyr::arrange(dplyr::desc(Total))
  col.totals = count.df %>% dplyr::group_by(.data[[col.col]]) %>%
    dplyr::summarise(Total = sum(N_Sig, na.rm = TRUE)) %>% dplyr::arrange(dplyr::desc(Total))

  row.levels = if (!is.null(row.order)) row.order[row.order %in% row.levels.all] else row.totals[[row.col]]
  col.levels = if (!is.null(col.order)) col.order[col.order %in% col.levels.all] else col.totals[[col.col]]

  count.df[[row.col]] = factor(count.df[[row.col]], levels = row.levels)
  count.df[[col.col]] = factor(count.df[[col.col]], levels = col.levels)
  count.df = count.df[!is.na(count.df[[row.col]]) & !is.na(count.df[[col.col]]), ]

  # Axis assignment per orientation
  if (orientation == "horizontal") {
    x.col.x = col.col; y.col.x = row.col
    x.lab.x = if (is.null(x.lab)) col.col else x.lab
    y.lab.x = if (is.null(y.lab)) row.col else y.lab
  } else {
    x.col.x = row.col; y.col.x = col.col
    x.lab.x = if (is.null(x.lab)) row.col else x.lab
    y.lab.x = if (is.null(y.lab)) col.col else y.lab
  }

  p.heat = ggplot(count.df, aes(x = .data[[x.col.x]], y = .data[[y.col.x]], fill = N_Sig)) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(aes(label = ifelse(is.na(N_Sig), "", N_Sig), color = !is.na(N_Sig) & N_Sig > text.threshold),
              size = 3, show.legend = FALSE) +
    scale_color_manual(values = c("TRUE" = "white", "FALSE" = "black")) +
    scale_fill_gradient(low = fill.low, high = fill.high, name = legend.title, na.value = "grey90") +
    scale_x_discrete(expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0)) +
    theme_minimal(base_size = 12) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 12),
        axis.text.y = element_text(size = 12),
        axis.title = element_text(size = 12),
        plot.title = element_text(size = 12),
        legend.title = element_text(size = 12),
        legend.text = element_text(size = 12),
        legend.position = "right",
        panel.grid = element_blank(),
        plot.margin = margin(5, 5, 5, 5)) +
    labs(x = x.lab.x, y = y.lab.x,
         title = paste0("Significant correlations — ", x.name))

  # Size the PDF to the grid unless the caller overrides
  if (is.null(width.x)) width.x = max(5, 0.6 * length(unique(count.df[[x.col.x]])) + 2)
  if (is.null(height.x)) height.x = max(4, 0.4 * length(unique(count.df[[y.col.x]])) + 2)

  pdf.path = paste0(out.dir, "Heatmap_Significant_Correlations_", x.name, "_", orientation, ".pdf")
  ggsave2(filename = pdf.path, plot = p.heat, width = width.x, height = height.x, dpi = 700)
  message("Plot.Correlation.Heatmap — saved: ", pdf.path)

  wide.mat = tapply(count.df$N_Sig, list(count.df[[row.col]], count.df[[col.col]]), FUN = function(x) x[1])
  wide.df = data.frame(RowGroup = rownames(wide.mat), as.data.frame(wide.mat),
                       check.names = FALSE, stringsAsFactors = FALSE, row.names = NULL)
  colnames(wide.df)[1] = row.col

  if (save.xlsx) {
    wb = openxlsx::createWorkbook()
    Add.Styled.Sheet(wb, "Sig_Counts_Long", as.data.frame(count.df))
    Add.Styled.Sheet(wb, "Sig_Counts_Wide", wide.df)
    openxlsx::saveWorkbook(wb, file = paste0(out.dir, "Heatmap_Significant_Correlations_", x.name, ".xlsx"),
                           overwrite = TRUE)
  }

  return(list(plot = p.heat, matrix.df = as.data.frame(count.df), wide.df = wide.df))
}

# Gene x clinical-variable heatmap of rho for one medium (plus all values if Full.df is given)
Plot.Gene_Clinical.Heatmap = function(Sig.df,
                                      media.x,
                                      Full.df = NULL,
                                      run.col = "Run",
                                      gene.col = "Gene",
                                      clin.col = "Measurement",
                                      rho.col = "Correlation_Rho",
                                      genes.to.plot = NULL,
                                      clin.vars.to.plot = NULL,
                                      max.genes = 10,
                                      max.clin.vars = 10,
                                      drop.blank.clin.vars = TRUE,
                                      fill.low = "#2166AC",
                                      fill.mid = "white",
                                      fill.high = "#B2182B",
                                      text.size = 3,
                                      x.name = media.x,
                                      out.dir = Correlation.dir,
                                      width.x = NULL,
                                      height.x = NULL,
                                      save.xlsx = TRUE) {

  if (!run.col %in% colnames(Sig.df)) stop(paste0("run.col '", run.col, "' not found in Sig.df."))
  if (!gene.col %in% colnames(Sig.df)) stop(paste0("gene.col '", gene.col, "' not found in Sig.df."))
  if (!clin.col %in% colnames(Sig.df)) stop(paste0("clin.col '", clin.col, "' not found in Sig.df."))
  if (!rho.col %in% colnames(Sig.df)) stop(paste0("rho.col '", rho.col, "' not found in Sig.df."))

  out.dir = Make.dir(out.dir)

  # Restrict to this one media/treatment
  media.rows = grepl(media.x, Sig.df[[run.col]], fixed = TRUE)
  media.df = Sig.df[media.rows, , drop = FALSE]

  if (nrow(media.df) == 0) {
    message("Plot.Gene_Clinical.Heatmap: no significant correlations found for media '",
            media.x, "' (matched against '", run.col, "') — nothing to plot")
    return(invisible(NULL))
  }

  media.df[[gene.col]] = as.character(media.df[[gene.col]])
  media.df[[clin.col]] = as.character(media.df[[clin.col]])

  # Gene selection
  if (!is.null(genes.to.plot)) {
    genes.sel = genes.to.plot
    missing.genes = setdiff(genes.sel, unique(media.df[[gene.col]]))
    if (length(missing.genes) > 0)
      message("Plot.Gene_Clinical.Heatmap: ", length(missing.genes),
              " requested gene(s) have no significant correlation in '", media.x,
              "' and will show as blank rows: ", paste(missing.genes, collapse = ", "))
  } else {
    gene.counts = media.df %>% dplyr::group_by(.data[[gene.col]]) %>%
      dplyr::summarise(N_Sig = dplyr::n(), .groups = "drop") %>%
      dplyr::arrange(dplyr::desc(N_Sig))
    genes.sel = head(gene.counts[[gene.col]], max.genes)
  }

  # Clinical variable selection
  if (!is.null(clin.vars.to.plot)) {
    clin.sel = clin.vars.to.plot
    missing.vars = setdiff(clin.sel, unique(media.df[[clin.col]]))
    if (length(missing.vars) > 0)
      message("Plot.Gene_Clinical.Heatmap: ", length(missing.vars),
              " requested clinical variable(s) have no significant correlation in '",
              media.x, "' and will show as blank columns: ", paste(missing.vars, collapse = ", "))
  } else {
    clin.counts = media.df %>% dplyr::group_by(.data[[clin.col]]) %>%
      dplyr::summarise(N_Sig = dplyr::n(), .groups = "drop") %>%
      dplyr::arrange(dplyr::desc(N_Sig))
    clin.sel = head(clin.counts[[clin.col]], max.clin.vars)
  }

  if (length(genes.sel) == 0 || length(clin.sel) == 0) {
    message("Plot.Gene_Clinical.Heatmap: nothing left to plot for '", media.x,
            "' after gene/variable selection")
    return(invisible(NULL))
  }

  # Build the plotting grid
  plot.df = media.df[media.df[[gene.col]] %in% genes.sel & media.df[[clin.col]] %in% clin.sel, ]

  # Keep the strongest |rho| if a gene x variable pair is duplicated
  if (anyDuplicated(plot.df[, c(gene.col, clin.col)]) > 0) {
    plot.df = plot.df %>%
      dplyr::group_by(.data[[gene.col]], .data[[clin.col]]) %>%
      dplyr::slice_max(order_by = abs(.data[[rho.col]]), n = 1, with_ties = FALSE) %>%
      dplyr::ungroup() %>%
      as.data.frame()
  }

  # Keep the original (pre-drop) variable selection around
  clin.sel.full = clin.sel

  grid.df = expand.grid(GeneRow = genes.sel, ClinCol = clin.sel,
                        stringsAsFactors = FALSE, KEEP.OUT.ATTRS = FALSE)
  colnames(grid.df) = c(gene.col, clin.col)
  grid.df = merge(grid.df, plot.df[, c(gene.col, clin.col, rho.col)],
                  by = c(gene.col, clin.col), all.x = TRUE)

  # Drop clinical variables with no significant hit among the plotted genes
  if (drop.blank.clin.vars) {
    nonblank.vars = grid.df %>%
      dplyr::group_by(.data[[clin.col]]) %>%
      dplyr::summarise(has.value = any(!is.na(.data[[rho.col]])), .groups = "drop") %>%
      dplyr::filter(has.value) %>%
      dplyr::pull(.data[[clin.col]])
    nonblank.vars = as.character(nonblank.vars)

    dropped.vars = setdiff(clin.sel, nonblank.vars)
    if (length(dropped.vars) > 0) {
      message("Plot.Gene_Clinical.Heatmap: dropping ", length(dropped.vars),
              " clinical variable(s) with no significant correlation among the ",
              length(genes.sel), " plotted gene(s) in '", media.x, "': ",
              paste(dropped.vars, collapse = ", "))
    }

    clin.sel = intersect(clin.sel, nonblank.vars) # preserve original order
    grid.df = grid.df[as.character(grid.df[[clin.col]]) %in% clin.sel, ]

    if (length(clin.sel) == 0) {
      message("Plot.Gene_Clinical.Heatmap: nothing left to plot for '", media.x,
              "' after dropping all-blank clinical variables")
      return(invisible(NULL))
    }
  }

  # Keep the selection order for rows and columns
  grid.df[[gene.col]] = factor(grid.df[[gene.col]], levels = rev(genes.sel))
  grid.df[[clin.col]] = factor(grid.df[[clin.col]], levels = clin.sel)

  rho.range = suppressWarnings(max(abs(grid.df[[rho.col]]), na.rm = TRUE))
  if (!is.finite(rho.range) || rho.range == 0) rho.range = 1

  p.heat = ggplot(grid.df, aes(x = .data[[clin.col]], y = .data[[gene.col]], fill = .data[[rho.col]])) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(aes(label = ifelse(is.na(.data[[rho.col]]), "", sprintf("%.2f", .data[[rho.col]]))),
              size = text.size, colour = "black") +
    scale_fill_gradient2(low = fill.low, mid = fill.mid, high = fill.high,
                         midpoint = 0, limits = c(-rho.range, rho.range),
                         na.value = "grey90", name = "Spearman\nrho") +
    scale_x_discrete(expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0)) +
    theme_minimal(base_size = 12) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 11),
        axis.text.y = element_text(size = 11, face = "italic"),
        axis.title = element_text(size = 12),
        plot.title = element_text(size = 12),
        legend.title = element_text(size = 11),
        legend.text = element_text(size = 10),
        legend.position = "right",
        panel.grid = element_blank(),
        plot.margin = margin(5, 5, 5, 5)) +
    labs(x = NULL, y = NULL,
         title = paste0("Significant gene × clinical correlations — ", x.name))

  if (is.null(width.x)) width.x = max(5, 0.7 * length(clin.sel) + 2.5)
  if (is.null(height.x)) height.x = max(4, 0.4 * length(genes.sel) + 2)

  pdf.path = paste0(out.dir, "Heatmap_Gene_Clinical_Rho_", x.name, ".pdf")
  ggsave2(filename = pdf.path, plot = p.heat, width = width.x, height = height.x, dpi = 700)
  message("Plot.Gene_Clinical.Heatmap — saved: ", pdf.path)

  wide.mat = tapply(grid.df[[rho.col]], list(grid.df[[gene.col]], grid.df[[clin.col]]), FUN = function(x) x[1])
  wide.df = data.frame(Gene = rownames(wide.mat), as.data.frame(wide.mat),
                       check.names = FALSE, stringsAsFactors = FALSE, row.names = NULL)

  if (save.xlsx) {
    wb = openxlsx::createWorkbook()
    Add.Styled.Sheet(wb, "Rho_Long", as.data.frame(grid.df))
    Add.Styled.Sheet(wb, "Rho_Wide", wide.df)
    openxlsx::saveWorkbook(wb, file = paste0(out.dir, "Heatmap_Gene_Clinical_Rho_", x.name, ".xlsx"),
                           overwrite = TRUE)
  }

  output.list = list(plot = p.heat, matrix.df = as.data.frame(grid.df), wide.df = wide.df,
                     genes.plotted = genes.sel, clin.vars.plotted = clin.sel)

  # Companion heatmap
  if (!is.null(Full.df)) {

    full.cols.ok = all(c(run.col, gene.col, clin.col, rho.col) %in% colnames(Full.df))
    if (!full.cols.ok) {
      warning("Plot.Gene_Clinical.Heatmap: Full.df is missing one of run.col/gene.col/clin.col/rho.col — ",
              "skipping the companion 'all values' heatmap for '", x.name, "'")
    } else {

      full.media.rows = grepl(media.x, Full.df[[run.col]], fixed = TRUE)
      full.media.df = Full.df[full.media.rows, , drop = FALSE]
      full.media.df[[gene.col]] = as.character(full.media.df[[gene.col]])
      full.media.df[[clin.col]] = as.character(full.media.df[[clin.col]])

      full.plot.df = full.media.df[full.media.df[[gene.col]] %in% genes.sel &
                                   full.media.df[[clin.col]] %in% clin.sel.full, ]

      if (nrow(full.plot.df) == 0) {
        message("Plot.Gene_Clinical.Heatmap: Full.df has no tests for '", media.x,
                "' among the plotted genes/variables — skipping the companion 'all values' heatmap")
      } else {

        if (anyDuplicated(full.plot.df[, c(gene.col, clin.col)]) > 0) {
          full.plot.df = full.plot.df %>%
            dplyr::group_by(.data[[gene.col]], .data[[clin.col]]) %>%
            dplyr::slice_max(order_by = abs(.data[[rho.col]]), n = 1, with_ties = FALSE) %>%
            dplyr::ungroup() %>%
            as.data.frame()
        }

        grid.full.df = expand.grid(GeneRow = genes.sel, ClinCol = clin.sel.full,
                                   stringsAsFactors = FALSE, KEEP.OUT.ATTRS = FALSE)
        colnames(grid.full.df) = c(gene.col, clin.col)
        grid.full.df = merge(grid.full.df, full.plot.df[, c(gene.col, clin.col, rho.col)],
                             by = c(gene.col, clin.col), all.x = TRUE)

        grid.full.df[[gene.col]] = factor(grid.full.df[[gene.col]], levels = rev(genes.sel))
        grid.full.df[[clin.col]] = factor(grid.full.df[[clin.col]], levels = clin.sel.full)

        rho.range.full = suppressWarnings(max(abs(grid.full.df[[rho.col]]), na.rm = TRUE))
        if (!is.finite(rho.range.full) || rho.range.full == 0) rho.range.full = 1

        p.heat.full = ggplot(grid.full.df, aes(x = .data[[clin.col]], y = .data[[gene.col]], fill = .data[[rho.col]])) +
          geom_tile(color = "white", linewidth = 0.5) +
          geom_text(aes(label = ifelse(is.na(.data[[rho.col]]), "", sprintf("%.2f", .data[[rho.col]]))),
                    size = text.size, colour = "black") +
          scale_fill_gradient2(low = fill.low, mid = fill.mid, high = fill.high,
                               midpoint = 0, limits = c(-rho.range.full, rho.range.full),
                               na.value = "grey90", name = "Spearman\nrho") +
          scale_x_discrete(expand = c(0, 0)) +
          scale_y_discrete(expand = c(0, 0)) +
          theme_minimal(base_size = 12) +
          theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 11),
              axis.text.y = element_text(size = 11, face = "italic"),
              axis.title = element_text(size = 12),
              plot.title = element_text(size = 12),
              plot.subtitle = element_text(size = 10, colour = "grey40"),
              legend.title = element_text(size = 11),
              legend.text = element_text(size = 10),
              legend.position = "right",
              panel.grid = element_blank(),
              plot.margin = margin(5, 5, 5, 5)) +
          labs(x = NULL, y = NULL,
               title = paste0("Gene × clinical correlations (all tested values) — ", x.name),
               subtitle = "Colour/number shown for every tested pair, regardless of significance")

        width.full.x = max(5, 0.7 * length(clin.sel.full) + 2.5)
        height.full.x = max(4, 0.4 * length(genes.sel) + 2)

        pdf.full.path = paste0(out.dir, "Heatmap_Gene_Clinical_Rho_", x.name, "_AllValues.pdf")
        ggsave2(filename = pdf.full.path, plot = p.heat.full,
                width = width.full.x, height = height.full.x, dpi = 700)
        message("Plot.Gene_Clinical.Heatmap — saved (all values): ", pdf.full.path)

        wide.full.mat = tapply(grid.full.df[[rho.col]], list(grid.full.df[[gene.col]], grid.full.df[[clin.col]]),
                               FUN = function(x) x[1])
        wide.full.df = data.frame(Gene = rownames(wide.full.mat), as.data.frame(wide.full.mat),
                                  check.names = FALSE, stringsAsFactors = FALSE, row.names = NULL)

        if (save.xlsx) {
          wb.full = openxlsx::createWorkbook()
          Add.Styled.Sheet(wb.full, "Rho_Long_All", as.data.frame(grid.full.df))
          Add.Styled.Sheet(wb.full, "Rho_Wide_All", wide.full.df)
          openxlsx::saveWorkbook(wb.full,
                                 file = paste0(out.dir, "Heatmap_Gene_Clinical_Rho_", x.name, "_AllValues.xlsx"),
                                 overwrite = TRUE)
        }

        output.list$plot.full = p.heat.full
        output.list$matrix.df.full = as.data.frame(grid.full.df)
        output.list$wide.df.full = wide.full.df
        output.list$clin.vars.full = clin.sel.full
      }
    }
  }

  return(output.list)
}

## SECTION 13: GENE MODULE / SIGNATURE SCORES

# Compute a per-sample gene-panel score from VST/rlog-transformed data
Compute.Module_Score = function(dds.trans.x,
                                gene.vec,
                                score.name = "Module_Score",
                                method = c("zscore", "pca"),
                                coldata.x = coldata,
                                group.col = NULL,
                                group.color.vec = NULL,
                                group.level.order = NULL,
                                group.y = NULL,
                                sample.color.vec = NULL,
                                save.plot = TRUE,
                                out.dir = QC.dir) {

  method = match.arg(method)

  expr = assay(dds.trans.x)
  genes.present = intersect(gene.vec, rownames(expr))
  genes.missing = setdiff(gene.vec, rownames(expr))

  if (length(genes.missing) > 0)
    message(score.name, ": ", length(genes.missing), " gene(s) not found in dds.trans.x — ",
            paste(genes.missing, collapse = ", "))
  if (length(genes.present) < 2)
    stop(score.name, ": fewer than 2 panel genes found in dds.trans.x — cannot build a score.")

  print(paste0(score.name, ": using ", length(genes.present), " of ",
               length(gene.vec), " panel genes"))

  panel.expr = expr[genes.present, , drop = FALSE]

  if (method == "zscore") {

    z.mat = t(scale(t(panel.expr)))
    z.mat[is.nan(z.mat)] = NA
    score = colMeans(z.mat, na.rm = TRUE)

  } else {

    pca.x = prcomp(t(panel.expr), scale. = TRUE)
    score = pca.x$x[, 1]

    mean.expr = colMeans(panel.expr)
    if (cor(score, mean.expr, method = "spearman") < 0) score = -score

    print(paste0(score.name, ": PC1 explains ",
                 round(100 * summary(pca.x)$importance[2, 1], 1), "% of panel variance"))
  }

  score.df = data.frame(Sample_ID = names(score), stringsAsFactors = FALSE)
  score.df[[score.name]] = as.numeric(score)

  if (!is.null(coldata.x)) {
    score.df = merge(score.df, coldata.x, by = "Sample_ID", all.x = TRUE)
  }

  # Optional group boxplot (e.g. Condition, Treatment, Group)
  plot.x = NULL
  plot.lines.x = NULL

  if (save.plot && !is.null(group.col) && group.col %in% colnames(score.df)) {

    existing.groups = unique(as.character(score.df[[group.col]]))
    if (!is.null(group.level.order)) {
      missing.groups = setdiff(group.level.order, existing.groups)
      if (length(missing.groups) > 0)
        warning(paste("Groups not found in data:", paste(missing.groups, collapse = ", ")))
      ordered.levels = intersect(group.level.order, existing.groups)
    } else {
      ordered.levels = existing.groups
    }
    score.df[[group.col]] = factor(score.df[[group.col]], levels = ordered.levels)

    n.groups = nlevels(score.df[[group.col]])
    if (is.null(group.color.vec)) {
      group.color.vec = colorRampPalette(c("#2C7BB6", "#ABD9E9", "#FDAE61",
                                           "#D7191C", "#1A9641"))(n.groups)
    }

    # Variant 1: boxplot + beeswarm, no sample connections
    plot.x = ggplot(score.df, aes(x = .data[[group.col]], y = .data[[score.name]])) +
      geom_boxplot(aes(fill = .data[[group.col]]), outlier.shape = NA, width = 0.55,
                   alpha = 0.45, linewidth = 0.55, colour = "grey30") +
      geom_beeswarm(aes(colour = .data[[group.col]]), cex = 3, size = 2.5, alpha = 0.9) +
      scale_fill_manual(values = group.color.vec) +
      scale_colour_manual(values = group.color.vec, guide = "none") +
      labs(x = NULL, y = score.name, title = paste0(score.name, " by ", group.col)) +
      theme_cowplot() +
      theme(legend.position = "none",
            axis.text.x = element_text(angle = 45, hjust = 1))

    ggsave2(plot = plot.x,
            filename = paste0(out.dir, score.name, "_by_", group.col, ".pdf"),
            width = 6, height = 5, dpi = 700)

    if (!is.null(group.y) && group.y %in% colnames(score.df)) {

      score.df[[group.y]] = factor(score.df[[group.y]])
      n.patients = nlevels(score.df[[group.y]])

      if (!is.null(sample.color.vec)) {
        patient.cols = setNames(rep_len(sample.color.vec, n.patients),
                                levels(score.df[[group.y]]))
      } else {
        patient.cols = setNames(colorRampPalette(c("#2C7BB6", "#ABD9E9", "#FDAE61", "#D7191C",
                                                   "#1A9641", "#A6D96A", "#762A83", "#C2A5CF"))(n.patients),
            levels(score.df[[group.y]]))
      }

      plot.lines.x = ggplot(score.df, aes(x = .data[[group.col]], y = .data[[score.name]])) +
        geom_boxplot(aes(fill = .data[[group.col]]), outlier.shape = NA, width = 0.55,
                     alpha = 0.45, linewidth = 0.55, colour = "grey30") +
        scale_fill_manual(values = group.color.vec) +
        geom_line(aes(colour = .data[[group.y]], group = .data[[group.y]]),
                  linewidth = 0.75, alpha = 0.7) +
        geom_beeswarm(aes(colour = .data[[group.y]]), cex = 3, size = 2.8, alpha = 0.85) +
        scale_colour_manual(values = patient.cols) +
        labs(x = NULL, y = score.name, title = paste0(score.name, " by ", group.col)) +
        theme_cowplot() +
        theme(legend.title = element_blank(),
              axis.text.x = element_text(angle = 45, hjust = 1))

      ggsave2(plot = plot.lines.x,
              filename = paste0(out.dir, score.name, "_by_", group.col, "_", group.y, "Lines.pdf"),
              width = 6, height = 5, dpi = 700)
    }
  }

  if (save.plot) {
    openxlsx::write.xlsx(score.df,
                         file = paste0(out.dir, score.name, "_per_sample.xlsx"),
                         overwrite = TRUE)
  }

  return(list(score = score,
              score.df = score.df,
              genes.used = genes.present,
              genes.missing = genes.missing,
              plot = plot.x,
              plot.lines = plot.lines.x))
}


## CROSS-EXPERIMENT / CROSS-METHOD COMPARISON

# Compare DEG tables from separate analyses (overlap, direction, log2FC concordance), merge
# count matrices from different platforms and follow the same donors across Methods.

## SECTION 14: MIXED-FORMAT COUNT MATRIX INPUT

# Read a count table with annotation columns (e.g. Novogene gene_count.xls) and keep the sample columns
Read.Count_Table = function(path.x,
                            gene.id.col = "gene_id",
                            sample.cols = NULL,
                            annot.pattern = "^gene_|^tf_family$",
                            sep.x = "\t") {

  # Input checks
  if (!file.exists(path.x)) stop(paste0("Count table not found: ", path.x))

  cts.df = read.table(file = path.x, sep = sep.x, header = TRUE,
                      quote = "", comment.char = "",
                      check.names = FALSE, stringsAsFactors = FALSE)

  if (!gene.id.col %in% colnames(cts.df)) {
    stop(paste0("gene.id.col '", gene.id.col, "' not found in ", path.x))
  }
  if (anyDuplicated(cts.df[[gene.id.col]])) {
    stop(paste0("Duplicated gene IDs in '", gene.id.col, "' of ", path.x))
  }

  if (is.null(sample.cols)) {
    candidate.cols = setdiff(colnames(cts.df), gene.id.col)
    candidate.cols = candidate.cols[!grepl(annot.pattern, candidate.cols)]
    is.count.col = vapply(cts.df[candidate.cols], is.numeric, logical(1))
    sample.cols = candidate.cols[is.count.col]
    if (any(!is.count.col)) {
      message("Read.Count_Table: dropping non-numeric column(s): ",
              paste(candidate.cols[!is.count.col], collapse = ", "))
    }
  } else {
    missing.cols = setdiff(sample.cols, colnames(cts.df))
    if (length(missing.cols) > 0) {
      stop(paste0("sample.cols not found in ", path.x, ": ", paste(missing.cols, collapse = ", ")))
    }
  }
  if (length(sample.cols) == 0) stop(paste0("No sample columns found in ", path.x))

  dropped.cols = setdiff(colnames(cts.df), c(gene.id.col, sample.cols))
  if (length(dropped.cols) > 0) {
    message("Read.Count_Table: annotation column(s) dropped: ", paste(dropped.cols, collapse = ", "))
  }

  cts = as.matrix(cts.df[, sample.cols, drop = FALSE])
  rownames(cts) = cts.df[[gene.id.col]]

  if (any(is.na(cts))) stop(paste0("NA counts found in ", path.x))
  if (any(cts != round(cts))) warning("Read.Count_Table: non-integer counts found - they are rounded")
  cts = round(cts)
  storage.mode(cts) = "integer"

  print(paste0("Read.Count_Table: ", ncol(cts), " samples x ", nrow(cts), " genes from ", basename(path.x)))
  return(cts)
}

# Merge count matrices from different platforms on shared Ensembl IDs (version suffix removed)
Merge.CTS.Mixed = function(cts.list,
                           strip.version = TRUE) {

  # Input checks
  if (is.null(names(cts.list)) || any(names(cts.list) == "")) {
    stop("cts.list must be a named list (names = platform/batch labels).")
  }
  sample.names = unlist(lapply(cts.list, colnames), use.names = FALSE)
  if (anyDuplicated(sample.names)) {
    stop(paste0("Duplicated sample names across count matrices: ",
                paste(unique(sample.names[duplicated(sample.names)]), collapse = ", ")))
  }

  cts.list = setNames(lapply(names(cts.list), function(name.x) {
    cts.x = as.matrix(cts.list[[name.x]])
    if (strip.version) {
      gene.ids = sub("\\..*", "", rownames(cts.x))
      if (anyDuplicated(gene.ids)) {
        message("Merge.CTS.Mixed: ", name.x, " - ", sum(duplicated(gene.ids)),
                " ID(s) duplicated after removing version suffixes, counts summed")
        cts.x = rowsum(cts.x, group = gene.ids, reorder = FALSE)
      } else {
        rownames(cts.x) = gene.ids
      }
    }
    cts.x
  }), names(cts.list))

  common.genes = Reduce(intersect, lapply(cts.list, rownames))
  if (length(common.genes) == 0) stop("No gene IDs are shared between the count matrices.")

  Gene.summary = data.frame(Input = names(cts.list),
                            N_samples = vapply(cts.list, ncol, integer(1)),
                            N_genes = vapply(cts.list, nrow, integer(1)),
                            N_shared = length(common.genes),
                            N_dropped = vapply(cts.list, nrow, integer(1)) - length(common.genes),
                            row.names = NULL)
  print(Gene.summary)

  cts = do.call(cbind, lapply(cts.list, function(x) x[common.genes, , drop = FALSE]))
  cts = round(cts)
  storage.mode(cts) = "integer"

  Platform = setNames(rep(names(cts.list), vapply(cts.list, ncol, integer(1))), colnames(cts))

  print(paste0("Merge.CTS.Mixed: ", ncol(cts), " samples x ", nrow(cts), " shared genes"))

  output.list = list("cts" = cts,
                     "LibSize.prefiltering" = colSums(cts),
                     "Platform" = Platform,
                     "Gene.summary" = Gene.summary)
  return(output.list)
}

## SECTION 15: DEG TABLE I/O

# Read one sheet of a DEG workbook and check the GeneName/log2FoldChange/pvalue/padj columns
Read.DEG.table = function(path.x, sheet.x = "All_genes") {
  if (!file.exists(path.x)) stop("DEG table not found: ", path.x)
  df.x = openxlsx::read.xlsx(path.x, sheet = sheet.x)
  req.cols = c("GeneName", "log2FoldChange", "pvalue", "padj")
  missing.cols = setdiff(req.cols, colnames(df.x))
  if (length(missing.cols) > 0)
    stop("DEG table ", path.x, " is missing column(s): ", paste(missing.cols, collapse = ", "))
  df.x[!is.na(df.x$GeneName) & !duplicated(df.x$GeneName), ]
}


## SECTION 16: SIGNIFICANT-GENE EXTRACTION

# Threshold for a p-value column: p.adj.cutoff for "padj", p.value.cutoff for "pvalue"
Get.P_Cutoff = function(p.col = c("pvalue", "padj"), p.cutoff.x = NULL) {
  p.col = match.arg(p.col)
  if (!is.null(p.cutoff.x)) return(p.cutoff.x)
  if (p.col == "padj") p.adj.cutoff else p.value.cutoff
}

# Significant genes of a DEG table, all/up/down
Get.Sig.Genes = function(df.x, p.col = c("pvalue", "padj"),
                         p.cutoff.x = NULL, lfc.cutoff.x = log2FC.cutoff,
                         direction = c("all", "up", "down")) {
  p.col = match.arg(p.col)
  direction = match.arg(direction)
  p.cutoff.x = Get.P_Cutoff(p.col, p.cutoff.x)
  p.vals = df.x[[p.col]]
  lfc = df.x$log2FoldChange
  sig.mask = !is.na(p.vals) & p.vals < p.cutoff.x & !is.na(lfc) & abs(lfc) >= lfc.cutoff.x
  dir.mask = switch(direction,
                    all = TRUE,
                    up = !is.na(lfc) & lfc > 0,
                    down = !is.na(lfc) & lfc < 0)
  df.x$GeneName[sig.mask & dir.mask]
}


## SECTION 17: VENN OVERLAP

# Venn diagram (2-4 sets) from a named list of gene vectors
Plot.DEG.Venn2 = function(gene.list.x, out.name.x, out.dir.x,
                          subtitle.x = "", fill.colors.x) {
  out.dir.x = Make.dir(sub("/$", "", out.dir.x))
  p = ggvenn::ggvenn(gene.list.x,
                     fill_color = fill.colors.x,
                     stroke_size = 0.5,
                     set_name_size = 3.8,
                     text_size = 3.2,
                     show_percentage = TRUE) +
    labs(title = out.name.x, subtitle = subtitle.x) +
    theme(plot.title = element_text(hjust = 0.5, size = 12, face = "bold"),
          plot.subtitle = element_text(hjust = 0.5, size = 9, colour = "grey40"))
  ggsave2(plot = p, filename = paste0(out.dir.x, out.name.x, ".pdf"), width = 6.5, height = 5.5, dpi = 700)
  return(invisible(p))
}


## SECTION 18: OVERLAP ENRICHMENT

# Hypergeometric test of the overlap between two gene sets in a shared background
Test.Overlap.Enrichment = function(set.A, set.B, background.genes) {
  set.A = intersect(set.A, background.genes)
  set.B = intersect(set.B, background.genes)
  background.n = length(background.genes)
  n.A = length(set.A); n.B = length(set.B); n.overlap = length(intersect(set.A, set.B))
  if (n.A == 0 || n.B == 0 || background.n == 0) return(NA_real_)
  phyper(q = n.overlap - 1, m = n.A, n = background.n - n.A, k = n.B, lower.tail = FALSE)
}


## SECTION 19: CORRELATION ANNOTATION

# Correlation (Spearman by default) values and a rho/rho2/p label for the scatters
Get.Cor.Annotation = function(x, y, method = "spearman") {
  method = match.arg(method, c("spearman", "pearson"))
  method.cap = paste0(toupper(substr(method, 1, 1)), substr(method, 2, 99))
  keep.x = !is.na(x) & !is.na(y)
  n.x = sum(keep.x)
  if (n.x < 3 || length(unique(x[keep.x])) < 2 || length(unique(y[keep.x])) < 2) {
    return(list(r = NA_real_, r2 = NA_real_, p.value = NA_real_, p.str = "= NA", n = n.x,
        label = paste0(method.cap, ": not tested (", n.x, " complete pair(s) or a constant value)")))
  }
  r.val = cor(x, y, method = method, use = "complete.obs")
  p.test = suppressWarnings(cor.test(x, y, method = method))
  p.str = if (p.test$p.value < 0.001) "< 0.001" else paste0("= ", round(p.test$p.value, 3))
  r.symbol = if (method == "spearman") "ρ" else "R" # rho for Spearman, R for Pearson
  list(r = unname(r.val), r2 = unname(r.val^2), p.value = p.test$p.value, p.str = p.str,
       n = n.x,
       label = paste0(method.cap, ": ", r.symbol, " = ", round(r.val, 3),
                      "\n", r.symbol, "² = ", round(r.val^2, 3),
                      "\np ", p.str))
}


## SECTION 20: LOG2FC CONCORDANCE SCATTERS (two experiments)

# Slope and R2 of y ~ x (NA with fewer than 3 pairs)
Get.Lm_Summary = function(x, y) {
  keep.x = !is.na(x) & !is.na(y)
  if (sum(keep.x) < 3 || length(unique(x[keep.x])) < 2) return(list(slope = NA_real_, r2 = NA_real_))
  lm.fit = lm(y[keep.x] ~ x[keep.x])
  return(list(slope = unname(coef(lm.fit)[2]), r2 = summary(lm.fit)$r.squared))
}

# log2FC scatter of all shared genes, coloured by significance in both tables
Plot.AllGenes.Scatter = function(df.A, df.B, name.A, name.B,
                                 p.cutoff.x = p.value.cutoff, padj.cutoff.x = p.adj.cutoff,
                                 lfc.cutoff.x = log2FC.cutoff, n.label.genes = 12,
                                 lfc.label.x = "log2FC", out.dir.x) {
  out.dir.x = Make.dir(sub("/$", "", out.dir.x))

  merged = merge(df.A[, c("GeneName", "log2FoldChange", "pvalue", "padj")],
                 df.B[, c("GeneName", "log2FoldChange", "pvalue", "padj")],
                 by = "GeneName", suffixes = c(paste0(".", name.A), paste0(".", name.B)))

  colA.lfc = paste0("log2FoldChange.", name.A); colB.lfc = paste0("log2FoldChange.", name.B)
  colA.pv = paste0("pvalue.", name.A); colB.pv = paste0("pvalue.", name.B)
  colA.adj = paste0("padj.", name.A); colB.adj = paste0("padj.", name.B)

  # A gene with an NA p-value or log2FoldChange is not significant
  lfc.ok.A = !is.na(merged[[colA.lfc]]) & abs(merged[[colA.lfc]]) >= lfc.cutoff.x
  lfc.ok.B = !is.na(merged[[colB.lfc]]) & abs(merged[[colB.lfc]]) >= lfc.cutoff.x
  sig.A.pval = !is.na(merged[[colA.pv]]) & merged[[colA.pv]] < p.cutoff.x & lfc.ok.A
  sig.B.pval = !is.na(merged[[colB.pv]]) & merged[[colB.pv]] < p.cutoff.x & lfc.ok.B
  sig.A.fdr = !is.na(merged[[colA.adj]]) & merged[[colA.adj]] < padj.cutoff.x & lfc.ok.A
  sig.B.fdr = !is.na(merged[[colB.adj]]) & merged[[colB.adj]] < padj.cutoff.x & lfc.ok.B

  merged$Sig.category = dplyr::case_when(sig.A.fdr & sig.B.fdr ~ "Sig in both (FDR)",
      sig.A.pval & sig.B.pval ~ "Sig in both (Pval)",
      TRUE ~ "Not sig in both")
  merged$Sig.category = factor(merged$Sig.category,
                               levels = c("Not sig in both", "Sig in both (Pval)", "Sig in both (FDR)"))

  n.both.fdr = sum(merged$Sig.category == "Sig in both (FDR)")
  n.both.pval = sum(merged$Sig.category == "Sig in both (Pval)")

  cor.ann = Get.Cor.Annotation(merged[[colA.lfc]], merged[[colB.lfc]], method = "spearman")
  ann.txt = paste0(cor.ann$label,
                   "\nn = ", nrow(merged), " genes",
                   "\nSig in both (FDR): ", n.both.fdr, "  |  (Pval): ", n.both.pval)

  sig.both.cols = c("Sig in both (FDR)" = "#CC0000",
                    "Sig in both (Pval)" = "#F39B7FFF",
                    "Not sig in both" = "grey75")
  sig.both.sizes = c("Sig in both (FDR)" = 2.0,
                     "Sig in both (Pval)" = 1.7,
                     "Not sig in both" = 0.9)
  sig.both.alpha = c("Sig in both (FDR)" = 0.85,
                     "Sig in both (Pval)" = 0.75,
                     "Not sig in both" = 0.30)

  # Label top hits by |log2FC in A|
  fdr.both.rows = merged[merged$Sig.category == "Sig in both (FDR)", ]
  pval.both.rows = merged[merged$Sig.category == "Sig in both (Pval)", ]
  if (nrow(fdr.both.rows) > 0) {
    label.genes = head(fdr.both.rows$GeneName[order(abs(fdr.both.rows[[colA.lfc]]), decreasing = TRUE)], n.label.genes)
  } else if (nrow(pval.both.rows) > 0) {
    label.genes = head(pval.both.rows$GeneName[order(abs(pval.both.rows[[colA.lfc]]), decreasing = TRUE)], n.label.genes)
  } else {
    label.genes = character(0)
  }
  merged$gene.label = ifelse(merged$GeneName %in% label.genes, merged$GeneName, "")

  p.scatter = ggplot(merged, aes(x = .data[[colA.lfc]], y = .data[[colB.lfc]])) +
    geom_point(data = merged[merged$Sig.category == "Not sig in both", ],
               aes(colour = Sig.category, size = Sig.category, alpha = Sig.category)) +
    geom_point(data = merged[merged$Sig.category != "Not sig in both", ],
               aes(colour = Sig.category, size = Sig.category, alpha = Sig.category)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "red", linewidth = 0.7) +
    geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = "black", fill = "grey85", linewidth = 0.7) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.35) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.35) +
    ggrepel::geom_text_repel(aes(label = gene.label), colour = "black", size = 3.0,
                             max.overlaps = 25, segment.size = 0.3, box.padding = 0.4) +
    scale_colour_manual(values = sig.both.cols, name = "Significance") +
    scale_size_manual(values = sig.both.sizes, name = "Significance") +
    scale_alpha_manual(values = sig.both.alpha, name = "Significance") +
    labs(x = paste0(lfc.label.x, " (", name.A, ")"),
         y = paste0(lfc.label.x, " (", name.B, ")"),
         title = paste0("Effect Size Concordance: ", name.A, "  ×  ", name.B),
         subtitle = ann.txt) +
    theme_cowplot() +
    theme(legend.position = "top",
          plot.title = element_text(size = 10),
          plot.subtitle = element_text(size = 8, colour = "grey30", lineheight = 1.1))

  ggsave2(plot = p.scatter,
          filename = paste0(out.dir.x, "Scatter_AllGenes_", name.A, "_vs_", name.B, ".pdf"),
          width = 7, height = 7.8, dpi = 700)

  # Regression B ~ A (all shared genes)
  lm.x = Get.Lm_Summary(merged[[colA.lfc]], merged[[colB.lfc]])

  stats.row = data.frame(Comparison_A = name.A, Comparison_B = name.B,
      N_shared_genes = nrow(merged),
      N_sig_A_pval = sum(sig.A.pval), N_sig_B_pval = sum(sig.B.pval),
      N_sig_A_fdr = sum(sig.A.fdr), N_sig_B_fdr = sum(sig.B.fdr),
      N_sig_both_pval = n.both.pval, N_sig_both_fdr = n.both.fdr,
      Spearman_rho = cor.ann$r, Spearman_rho2 = cor.ann$r2, Spearman_p = cor.ann$p.value,
      Lm_slope_B_on_A = lm.x$slope, Lm_R2 = lm.x$r2)

  return(list(merged = merged, plot = p.scatter, stats = stats.row))
}

# log2FC scatter of genes that are DEGs in both tables, coloured by direction
Plot.DEGsOnly.Scatter = function(df.A, df.B, name.A, name.B,
                                 p.col = c("pvalue", "padj"), p.cutoff.x = NULL,
                                 lfc.cutoff.x = log2FC.cutoff, min.n = 3,
                                 n.label.genes = Inf,
                                 lfc.label.x = "log2FC", out.dir.x) {
  p.col = match.arg(p.col)
  cutoff.x = Get.P_Cutoff(p.col, p.cutoff.x)
  out.dir.x = Make.dir(sub("/$", "", out.dir.x))
  p.label = ifelse(p.col == "padj", paste0("FDR < ", cutoff.x), paste0("p < ", cutoff.x))
  label.tag = ifelse(p.col == "padj", "FDR", "Pval")

  genes.A = Get.Sig.Genes(df.A, p.col = p.col, p.cutoff.x = cutoff.x, lfc.cutoff.x = lfc.cutoff.x, direction = "all")
  genes.B = Get.Sig.Genes(df.B, p.col = p.col, p.cutoff.x = cutoff.x, lfc.cutoff.x = lfc.cutoff.x, direction = "all")

  df.i = setNames(df.A[df.A$GeneName %in% genes.A, c("GeneName", "log2FoldChange")], c("GeneName", "LFC_A"))
  df.j = setNames(df.B[df.B$GeneName %in% genes.B, c("GeneName", "log2FoldChange")], c("GeneName", "LFC_B"))
  df.m = merge(df.i, df.j, by = "GeneName") # inner join — DEG in BOTH experiments

  if (nrow(df.m) < min.n) {
    message("Skipping DEGs-only scatter (", label.tag, "): only ", nrow(df.m),
            " gene(s) are DEGs in both ", name.A, " and ", name.B, " (need >= ", min.n, ")")
    return(list(merged = df.m, plot = NULL,
                stats = data.frame(Comparison_A = name.A, Comparison_B = name.B, P_type = p.col,
                                   N_shared_DEGs = nrow(df.m),
                                   Spearman_rho = NA_real_, Spearman_p = NA_real_,
                                   Lm_slope_B_on_A = NA_real_, Lm_R2 = NA_real_, Skipped = TRUE)))
  }

  df.m$reg.col = dplyr::case_when(df.m$LFC_A >= 0 & df.m$LFC_B >= 0 ~ "Both Up",
      df.m$LFC_A < 0 & df.m$LFC_B < 0 ~ "Both Down",
      TRUE ~ "Discordant")
  point.cols = c("Both Up" = "#CC0000", "Both Down" = "#0000FF", "Discordant" = "#FF8C00")

  cor.ann.s = Get.Cor.Annotation(df.m$LFC_A, df.m$LFC_B, method = "spearman")
  ann.txt = paste0(cor.ann.s$label, "\nn = ", nrow(df.m), " genes (DEGs in both, ", p.label, ")")

  # Every row is already a DEG in both experiments
  if (is.finite(n.label.genes) && nrow(df.m) > n.label.genes) {
    top.label = df.m$GeneName[order(abs(df.m$LFC_A) + abs(df.m$LFC_B), decreasing = TRUE)][seq_len(n.label.genes)]
    df.m$gene.label = ifelse(df.m$GeneName %in% top.label, df.m$GeneName, "")
  } else {
    df.m$gene.label = df.m$GeneName
  }

  p.scatter = ggplot(df.m, aes(x = LFC_A, y = LFC_B, colour = reg.col)) +
    geom_point(size = 2.5, alpha = 0.8) +
    geom_smooth(aes(group = 1), method = "lm", formula = y ~ x, se = TRUE, colour = "black",
                fill = "grey85", linewidth = 0.8) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
    ggrepel::geom_text_repel(aes(label = gene.label), colour = "black", size = 3.2,
                             max.overlaps = Inf, segment.size = 0.3, box.padding = 0.4) +
    scale_colour_manual(values = point.cols, name = "Direction") +
    labs(x = paste0(lfc.label.x, " (", name.A, ")"),
         y = paste0(lfc.label.x, " (", name.B, ")"),
         title = paste0("DEGs only (", label.tag, "): ", name.A, "  ×  ", name.B),
         subtitle = ann.txt) +
    theme_cowplot() +
    theme(legend.position = "bottom",
          plot.title = element_text(size = 10),
          plot.subtitle = element_text(size = 8, colour = "grey30", lineheight = 1.1))

  ggsave2(plot = p.scatter,
          filename = paste0(out.dir.x, "Scatter_DEGsOnly_", label.tag, "_", name.A, "_vs_", name.B, ".pdf"),
          width = 6.5, height = 7.2, dpi = 700)

  lm.x = Get.Lm_Summary(df.m$LFC_A, df.m$LFC_B)

  return(list(merged = df.m, plot = p.scatter,
              stats = data.frame(Comparison_A = name.A, Comparison_B = name.B, P_type = p.col,
                                 N_shared_DEGs = nrow(df.m),
                                 Spearman_rho = cor.ann.s$r, Spearman_p = cor.ann.s$p.value,
                                 Lm_slope_B_on_A = lm.x$slope, Lm_R2 = lm.x$r2,
                                 Skipped = FALSE)))
}

# log2FC scatter of all shared genes, coloured by shared or table-specific DEG
Plot.DEGStatus.Scatter = function(df.A, df.B, name.A, name.B,
                                  p.col = c("pvalue", "padj"), p.cutoff.x = NULL,
                                  lfc.cutoff.x = log2FC.cutoff,
                                  color.A, color.B, color.shared = "#D96C6C",
                                  color.not.deg = "grey80",
                                  genes.to.label = NULL,
                                  max.overlaps.x = Inf,
                                  lfc.label.x = "log2FC", out.dir.x) {
  p.col = match.arg(p.col)
  cutoff.x = Get.P_Cutoff(p.col, p.cutoff.x)
  p.label = ifelse(p.col == "padj", paste0("FDR < ", cutoff.x), paste0("p < ", cutoff.x))
  label.tag = ifelse(p.col == "padj", "FDR", "Pval")
  out.dir.x = Make.dir(sub("/$", "", out.dir.x))

  genes.A = Get.Sig.Genes(df.A, p.col = p.col, p.cutoff.x = cutoff.x, lfc.cutoff.x = lfc.cutoff.x, direction = "all")
  genes.B = Get.Sig.Genes(df.B, p.col = p.col, p.cutoff.x = cutoff.x, lfc.cutoff.x = lfc.cutoff.x, direction = "all")

  merged = merge(df.A[, c("GeneName", "log2FoldChange")], df.B[, c("GeneName", "log2FoldChange")],
                 by = "GeneName", suffixes = c(paste0(".", name.A), paste0(".", name.B)))
  colA.lfc = paste0("log2FoldChange.", name.A)
  colB.lfc = paste0("log2FoldChange.", name.B)

  label.A = paste0(name.A, "-specific DEG")
  label.B = paste0(name.B, "-specific DEG")

  merged$DEG.status = dplyr::case_when(merged$GeneName %in% genes.A & merged$GeneName %in% genes.B ~ "Shared DEG",
      merged$GeneName %in% genes.A ~ label.A,
      merged$GeneName %in% genes.B ~ label.B,
      TRUE ~ "Not a DEG")
  status.levels = c("Not a DEG", label.A, label.B, "Shared DEG")
  merged$DEG.status = factor(merged$DEG.status, levels = status.levels)

  status.cols = setNames(c(color.not.deg, color.A, color.B, color.shared), status.levels)
  status.sizes = setNames(c(0.9, 1.8, 1.8, 2.1), status.levels)
  status.alpha = setNames(c(0.30, 0.80, 0.80, 0.90), status.levels)

  n.shared = sum(merged$DEG.status == "Shared DEG")
  n.A.only = sum(merged$DEG.status == label.A)
  n.B.only = sum(merged$DEG.status == label.B)

  cor.ann = Get.Cor.Annotation(merged[[colA.lfc]], merged[[colB.lfc]], method = "spearman")
  ann.txt = paste0(cor.ann$label,
                   "\nn = ", nrow(merged), " genes tested in both (", p.label, ")",
                   "\nShared DEGs: ", n.shared, "  |  ", name.A, "-specific: ", n.A.only,
                   "  |  ", name.B, "-specific: ", n.B.only)

  # Label every DEG point (all three DEG categories) by default
  merged$gene.label = if (!is.null(genes.to.label)) {
    ifelse(merged$GeneName %in% genes.to.label, merged$GeneName, "")
  } else {
    ifelse(merged$DEG.status != "Not a DEG", merged$GeneName, "")
  }

  p.scatter = ggplot(merged, aes(x = .data[[colA.lfc]], y = .data[[colB.lfc]])) +
    geom_point(data = merged[merged$DEG.status == "Not a DEG", ],
               aes(colour = DEG.status, size = DEG.status, alpha = DEG.status)) +
    geom_point(data = merged[merged$DEG.status != "Not a DEG", ],
               aes(colour = DEG.status, size = DEG.status, alpha = DEG.status)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "red", linewidth = 0.7) +
    geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = "black", fill = "grey85", linewidth = 0.7) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.35) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.35) +
    ggrepel::geom_text_repel(aes(label = gene.label), colour = "black", size = 3.0,
                             max.overlaps = max.overlaps.x, segment.size = 0.3, box.padding = 0.4) +
    scale_colour_manual(values = status.cols, name = "DEG status") +
    scale_size_manual(values = status.sizes, name = "DEG status") +
    scale_alpha_manual(values = status.alpha, name = "DEG status") +
    labs(x = paste0(lfc.label.x, " (", name.A, ")"),
         y = paste0(lfc.label.x, " (", name.B, ")"),
         title = paste0("DEG Specificity (", label.tag, "): ", name.A, "  ×  ", name.B),
         subtitle = ann.txt) +
    theme_cowplot() +
    theme(legend.position = "bottom",
          plot.title = element_text(size = 10),
          plot.subtitle = element_text(size = 8, colour = "grey30", lineheight = 1.1))

  ggsave2(plot = p.scatter,
          filename = paste0(out.dir.x, "Scatter_DEGStatus_", label.tag, "_", name.A, "_vs_", name.B, ".pdf"),
          width = 7, height = 7.8, dpi = 700)

  lm.x = Get.Lm_Summary(merged[[colA.lfc]], merged[[colB.lfc]])

  return(list(merged = merged, plot = p.scatter,
              stats = data.frame(Comparison_A = name.A, Comparison_B = name.B, P_type = p.col,
                                 N_shared_genes = nrow(merged),
                                 N_shared_DEG = n.shared,
                                 N_A_specific_DEG = n.A.only,
                                 N_B_specific_DEG = n.B.only,
                                 Spearman_rho = cor.ann$r, Spearman_p = cor.ann$p.value,
                                 Lm_slope_B_on_A = lm.x$slope, Lm_R2 = lm.x$r2)))
}


## SECTION 21: SIDE-BY-SIDE DEG TABLES

# Side-by-side table of the genes that are DEGs in both tables, with Concordance
Build.DEGsOnly.Table = function(df.A, df.B, name.A, name.B,
                                p.col = c("pvalue", "padj"), p.cutoff.x = NULL,
                                lfc.cutoff.x = log2FC.cutoff) {
  p.col = match.arg(p.col)
  cutoff.x = Get.P_Cutoff(p.col, p.cutoff.x)

  genes.A = Get.Sig.Genes(df.A, p.col = p.col, p.cutoff.x = cutoff.x, lfc.cutoff.x = lfc.cutoff.x, direction = "all")
  genes.B = Get.Sig.Genes(df.B, p.col = p.col, p.cutoff.x = cutoff.x, lfc.cutoff.x = lfc.cutoff.x, direction = "all")

  # Keep whichever of these columns are actually present
  wanted.cols = c("GeneName", "baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj", "regulation")
  cols.A = intersect(wanted.cols, colnames(df.A))
  cols.B = intersect(wanted.cols, colnames(df.B))

  df.A.sub = df.A[df.A$GeneName %in% genes.A, cols.A, drop = FALSE]
  df.B.sub = df.B[df.B$GeneName %in% genes.B, cols.B, drop = FALSE]

  colnames(df.A.sub)[-1] = paste0(colnames(df.A.sub)[-1], "_", name.A)
  colnames(df.B.sub)[-1] = paste0(colnames(df.B.sub)[-1], "_", name.B)

  tab = merge(df.A.sub, df.B.sub, by = "GeneName") # inner join — DEG in BOTH experiments

  if (nrow(tab) == 0) {
    message("Build.DEGsOnly.Table: no genes are DEGs in both ", name.A, " and ", name.B,
            " at ", p.col, " < ", cutoff.x, " — table will be empty")
    return(tab)
  }

  lfcA.col = paste0("log2FoldChange_", name.A)
  lfcB.col = paste0("log2FoldChange_", name.B)

  tab$Concordance = dplyr::case_when(tab[[lfcA.col]] >= 0 & tab[[lfcB.col]] >= 0 ~ "Both Up",
      tab[[lfcA.col]] < 0 & tab[[lfcB.col]] < 0 ~ "Both Down",
      TRUE ~ "Discordant")

  tab = tab[order(-abs(tab[[lfcA.col]])), ]
  rownames(tab) = NULL
  return(tab)
}


## SECTION 22: N-EXPERIMENT LOG2FC CORRELATION MATRIX

# Gene x table log2FoldChange matrix of the genes tested in every table
Build.LFC.Matrix = function(deg.tables.list) {

  # Input checks
  if (is.null(names(deg.tables.list)) || any(names(deg.tables.list) == "")) {
    stop("deg.tables.list must be a named list.")
  }
  common.genes = Reduce(intersect, lapply(deg.tables.list, function(df.x) df.x$GeneName))
  if (length(common.genes) < 3) {
    stop(paste0("Build.LFC.Matrix: only ", length(common.genes), " gene(s) are shared by every table."))
  }

  lfc.wide = do.call(cbind, lapply(deg.tables.list, function(df.x) {
    df.x$log2FoldChange[match(common.genes, df.x$GeneName)]
  }))
  dimnames(lfc.wide) = list(common.genes, names(deg.tables.list))
  print(paste0("Build.LFC.Matrix: ", nrow(lfc.wide), " shared genes x ", ncol(lfc.wide), " tables"))
  return(lfc.wide)
}

# Heatmap of the table x table log2FC correlation
Plot.LFC.Correlation.Heatmap = function(lfc.matrix.x, method = "spearman",
                                        out.dir.x, file.name.x = "Heatmap_log2FC_correlation") {
  out.dir.x = Make.dir(sub("/$", "", out.dir.x))
  cor.mat = cor(lfc.matrix.x, method = method, use = "pairwise.complete.obs")
  n.genes = sum(stats::complete.cases(lfc.matrix.x))
  heatmap.x = pheatmap::pheatmap(cor.mat, display_numbers = TRUE, number_format = "%.2f",
                                 cluster_rows = FALSE, cluster_cols = FALSE,
                                 main = paste0(tools::toTitleCase(method), " log2FC correlation (n=", n.genes, " shared genes)"),
                                 color = colorRampPalette(c("#f7f7f7", "#1a6696"))(100),
                                 silent = TRUE)
  ggsave2(plot = heatmap.x, filename = paste0(out.dir.x, file.name.x, "_", method, ".pdf"),
          width = max(6, 0.6 * ncol(cor.mat) + 3), height = max(5.5, 0.6 * ncol(cor.mat) + 2.5), dpi = 700)
  return(invisible(cor.mat))
}

# Corrplot (upper triangle, circles) of the table x table log2FC correlation
Plot.LFC.Correlation.Corrplot = function(lfc.matrix.x, method = "spearman",
                                         out.dir.x, file.name.x = "Corrplot_log2FC_correlation",
                                         title.x = NULL) {
  out.dir.x = Make.dir(sub("/$", "", out.dir.x))
  cor.mat = cor(lfc.matrix.x, method = method, use = "pairwise.complete.obs")
  n.genes = sum(stats::complete.cases(lfc.matrix.x))
  if (is.null(title.x))
    title.x = paste0("Effect Size Correlations — All genes\n", method, " | n = ", n.genes, " genes")
  corrplot.colours = colorRampPalette(c("#0000FF", "white", "#CC0000"))(200)
  pdf(paste0(out.dir.x, file.name.x, "_", method, ".pdf"),
      width = max(6, ncol(cor.mat) * 1.5 + 1), height = max(5, nrow(cor.mat) * 1.5 + 1))
  # Close the PDF device even if corrplot() stops
  on.exit(dev.off(), add = TRUE)
  corrplot::corrplot(cor.mat, method = "circle", type = "upper",
                     col = corrplot.colours, addCoef.col = "black", number.cex = 1.2,
                     tl.col = "black", tl.srt = 45, tl.cex = 1.0, cl.cex = 0.9,
                     title = title.x, mar = c(0, 0, 3, 0))
  return(invisible(cor.mat))
}

## SECTION 23: MULTI-TABLE DEG OVERLAP

# One row per gene that is a DEG in any table: DEG flags, log2FC, p-values and Concordance
Build.DEG.Membership.Table = function(deg.tables.list,
                                      p.col = c("pvalue", "padj"),
                                      p.cutoff.x = NULL,
                                      lfc.cutoff.x = log2FC.cutoff) {

  # Input checks
  p.col = match.arg(p.col)
  if (is.null(names(deg.tables.list)) || any(names(deg.tables.list) == "")) {
    stop("deg.tables.list must be a named list.")
  }
  p.cutoff.x = Get.P_Cutoff(p.col, p.cutoff.x)

  table.names = names(deg.tables.list)
  sig.list = lapply(deg.tables.list, Get.Sig.Genes, p.col = p.col, p.cutoff.x = p.cutoff.x,
                    lfc.cutoff.x = lfc.cutoff.x, direction = "all")
  union.genes = Reduce(union, sig.list)

  if (length(union.genes) == 0) {
    message("Build.DEG.Membership.Table: no DEGs at ", p.col, " < ", p.cutoff.x,
            " in any of ", paste(table.names, collapse = ", "))
    return(data.frame())
  }

  tab = data.frame(GeneName = union.genes, stringsAsFactors = FALSE)
  for (name.x in table.names) {
    df.x = deg.tables.list[[name.x]]
    idx = match(union.genes, df.x$GeneName)
    tab[[paste0("DEG_", name.x)]] = union.genes %in% sig.list[[name.x]]
    tab[[paste0("log2FoldChange_", name.x)]] = df.x$log2FoldChange[idx]
    tab[[paste0(p.col, "_", name.x)]] = df.x[[p.col]][idx]
  }

  deg.mat = as.matrix(tab[, paste0("DEG_", table.names), drop = FALSE])
  lfc.mat = as.matrix(tab[, paste0("log2FoldChange_", table.names), drop = FALSE])
  lfc.mat[!deg.mat] = NA # direction is judged only where the gene is a DEG

  tab$N_tables_DEG = rowSums(deg.mat)
  tab$DEG_in = apply(deg.mat, 1, function(x) paste(table.names[x], collapse = " + "))
  tab$Concordance = apply(lfc.mat, 1, function(x) {
    x = x[!is.na(x)]
    if (length(x) < 2) "Single table"
    else if (all(x > 0)) "All Up"
    else if (all(x < 0)) "All Down"
    else "Discordant"
  })

  tab = tab[order(-tab$N_tables_DEG, tab$GeneName), ]
  rownames(tab) = NULL

  print(paste0("Build.DEG.Membership.Table (", p.col, " < ", p.cutoff.x, "): ",
               nrow(tab), " gene(s) DEG in >= 1 table, ",
               sum(tab$N_tables_DEG == length(table.names)), " in all ", length(table.names)))
  return(tab)
}


## SECTION 24: DONOR-MATCHED EXPRESSION (INDIVIDUALS ACROSS METHODS)

# Same donors in several culture Methods (e.g. 2D, 3D and MA)


# Many genes on one page: one panel per gene, one line per donor across the states
Plot.Donor_Method.Overview = function(expr.mat,
                                      coldata.x,
                                      feature.vec,
                                      x.col = "Method_Day",
                                      x.order = NULL,
                                      donor.col = "Patient",
                                      donor.color.vec = NULL,
                                      y.label = "Normalised counts",
                                      log.y = TRUE,
                                      ncol.x = 4,
                                      title.x = "Genes",
                                      out.dir = NULL) {

  # Input checks
  for (col.x in c(x.col, donor.col)) {
    if (!col.x %in% colnames(coldata.x)) stop(paste0("Column '", col.x, "' not found in coldata.x."))
  }
  feature.vec = intersect(feature.vec, rownames(expr.mat))
  if (length(feature.vec) == 0) {
    message("Plot.Donor_Method.Overview: no genes of '", title.x, "' found - skipped")
    return(invisible(NULL))
  }
  if (!is.null(out.dir)) out.dir = Make.dir(sub("/$", "", out.dir))
  if (is.null(x.order)) x.order = unique(as.character(coldata.x[colnames(expr.mat), x.col]))

  long.df = do.call(rbind, lapply(feature.vec, function(feature.x) {
    data.frame(Gene = feature.x,
               X = as.character(coldata.x[colnames(expr.mat), x.col]),
               Donor = as.character(coldata.x[colnames(expr.mat), donor.col]),
               Value = as.numeric(expr.mat[feature.x, ]) + if (log.y) 1 else 0)
  }))
  long.df$Gene = factor(long.df$Gene, levels = feature.vec)
  long.df$X = factor(long.df$X, levels = x.order)
  long.df$Donor = factor(long.df$Donor)
  if (is.null(donor.color.vec)) {
    donor.color.vec = setNames(scales::hue_pal()(nlevels(long.df$Donor)), levels(long.df$Donor))
  }
  # Average replicate samples of a donor in a state (none in a 1-sample-per-donor design)
  long.df = aggregate(Value ~ Gene + X + Donor, data = long.df, FUN = mean)

  plot.x = ggplot(long.df, aes(x = X, y = Value, colour = Donor, group = Donor)) +
    geom_line(linewidth = 0.6, alpha = 0.8) +
    geom_point(size = 1.8) +
    facet_wrap(~ Gene, ncol = ncol.x, scales = "free_y") +
    scale_colour_manual(values = donor.color.vec, name = "Donor") +
    labs(x = NULL, y = if (log.y) paste0(y.label, " + 1 (log10)") else y.label, title = title.x) +
    theme_cowplot(font_size = 10) +
    theme(strip.text = element_text(face = "italic"),
          strip.background = element_rect(fill = "grey95", colour = NA),
          axis.text.x = element_text(angle = 60, hjust = 1, size = 7))
  if (log.y) plot.x = plot.x + scale_y_log10()

  n.rows = ceiling(length(feature.vec) / ncol.x)
  if (!is.null(out.dir)) {
    ggsave2(plot = plot.x,
            filename = paste0(out.dir, "Donor_Overview_", gsub("[^A-Za-z0-9]+", "_", title.x), ".pdf"),
            width = 3 * ncol.x + 1.5, height = 2.6 * n.rows + 1.2, dpi = 700, limitsize = FALSE)
  }
  return(invisible(plot.x))
}

# One plot per gene or score: boxplot per Method, one line per donor across the Methods
Plot.Donor_by_Method = function(expr.mat,
                                coldata.x,
                                feature.vec = rownames(expr.mat),
                                method.col = "Method",
                                donor.col = "Patient",
                                shape.col = "Condition",
                                method.order = NULL,
                                donor.color.vec = NULL,
                                method.color.vec = NULL,
                                y.label = "Normalised counts",
                                log.y = TRUE,
                                file.prefix = "Donor_by_Method_",
                                out.dir = NULL,
                                width.x = 5,
                                height.x = 4.5) {

  # Input checks
  for (col.x in c(method.col, donor.col, shape.col)) {
    if (!col.x %in% colnames(coldata.x)) stop(paste0("Column '", col.x, "' not found in coldata.x."))
  }
  missing.samples = setdiff(colnames(expr.mat), rownames(coldata.x))
  if (length(missing.samples) > 0) {
    stop(paste0("expr.mat sample(s) not in rownames(coldata.x): ", paste(missing.samples, collapse = ", ")))
  }
  missing.features = setdiff(feature.vec, rownames(expr.mat))
  if (length(missing.features) > 0) {
    message("Plot.Donor_by_Method: ", length(missing.features), " feature(s) not found - skipped: ",
            paste(missing.features, collapse = ", "))
  }
  feature.vec = intersect(feature.vec, rownames(expr.mat))
  if (!is.null(out.dir)) out.dir = Make.dir(sub("/$", "", out.dir))

  meta.df = coldata.x[colnames(expr.mat), c(method.col, donor.col, shape.col), drop = FALSE]
  colnames(meta.df) = c("Method.x", "Donor.x", "Shape.x")
  if (is.null(method.order)) method.order = unique(as.character(meta.df$Method.x))
  meta.df$Method.x = factor(as.character(meta.df$Method.x), levels = intersect(method.order, meta.df$Method.x))
  meta.df$Donor.x = factor(meta.df$Donor.x)
  meta.df$Shape.x = factor(meta.df$Shape.x)

  if (is.null(donor.color.vec)) {
    donor.color.vec = setNames(scales::hue_pal()(nlevels(meta.df$Donor.x)), levels(meta.df$Donor.x))
  }
  if (is.null(method.color.vec)) {
    method.color.vec = setNames(scales::hue_pal()(nlevels(meta.df$Method.x)), levels(meta.df$Method.x))
  }
  y.label.x = if (log.y) paste0("log2(", y.label, " + 1)") else y.label

  output.plot = list()
  for (feature.x in feature.vec) {

    plot.df = cbind(meta.df, Value = as.numeric(expr.mat[feature.x, ]))
    if (log.y) plot.df$Value = log2(plot.df$Value + 1)

    # Donor mean per Method for the connecting lines
    line.df = aggregate(Value ~ Method.x + Donor.x, data = plot.df, FUN = mean)

    plot.x = ggplot(plot.df, aes(x = Method.x, y = Value)) +
      geom_boxplot(aes(fill = Method.x), outlier.shape = NA, width = 0.55,
                   alpha = 0.45, linewidth = 0.55, colour = "grey30") +
      geom_line(data = line.df, aes(colour = Donor.x, group = Donor.x),
                linewidth = 0.75, alpha = 0.7) +
      geom_point(aes(colour = Donor.x, shape = Shape.x), size = 2.8, alpha = 0.85) +
      scale_fill_manual(values = method.color.vec, guide = "none") +
      scale_colour_manual(values = donor.color.vec, name = "Donor") +
      scale_shape_manual(values = rep_len(c(16, 17, 15, 18, 8, 3, 4), nlevels(plot.df$Shape.x)), name = shape.col) +
      labs(x = NULL, y = y.label.x, title = feature.x) +
      theme_cowplot() +
      theme(plot.title = element_text(face = "italic"))

    file.x = paste0(file.prefix, feature.x, ".pdf")
    output.plot[[file.x]] = plot.x
    if (!is.null(out.dir)) {
      ggsave2(plot = plot.x, filename = paste0(out.dir, file.x), width = width.x, height = height.x, dpi = 700)
    }
  }

  print(paste0("Plot.Donor_by_Method: ", length(output.plot), " plot(s)",
               if (!is.null(out.dir)) paste0(" saved to ", out.dir) else ""))
  return(invisible(output.plot))
}
