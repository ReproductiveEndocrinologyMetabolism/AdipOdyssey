                                     _ _        ____      _
                            /\      | (_)      / __ \    | |
                           /  \   __| |_ _ __ | |  | | __| |_   _ ___ ___  ___ _   _
                          / /\ \ / _` | | '_ \| |  | |/ _` | | | / __/ __|/ _ \ | | |
                         / ____ \ (_| | | |_) | |__| | (_| | |_| \__ \__ \  __/ |_| |
                        /_/    \_\__,_|_| .__/ \____/ \__,_|\__, |___/___/\___|\__, |
                                        | |                  __/ |              __/ |
                                        |_|                 |___/              |___/
                        
                                                      /\
                                                     /  \
                                                    /____\
                                                       ||
                                                __     ||     __
                                             __/  \___/\/\___/  \__
                           2D               (____________________)               3D
                          Day 0    ~╮  ╭~╮  ╭~╮   ~╮  ╭~╮  ╭~╮   ╭~  ╭~╮   ~╮  Day 12
                          ~~~~~~~~~~╯╰~~╯ ╰~~╯ ╰~~~╯╰~~╯ ╰~~╯ ╰~~╯ ╰~~╯ ╰~~╯ ╰~~~~~~~~
                           ≈≈≈  ~~~  ≈≈≈≈  ~~~~  ≈≈≈  ~~~~~  ≈≈≈  ~~~  ≈≈≈≈  ~~~  ≈≈≈
                                  A long voyage through fat, form, and time



Author: Gustaw Eriksson  
Date: 04-12-2026  
Version: 1.0  
Contact: gustaw.eriksson@ki.se  

# Introduction
AdipoOdyssey is a set of bulk RNA-seq pipelines (DESeq2) for PCOS vs Control adipocytes in three culture systems: 2D monolayer adipogenesis, 3D spheroids and mature adipocytes (MA). Three pipelines analyse one system each, and three pipelines compare the systems with each other.

## Description
Every pipeline is a script that sets its variables and calls functions kept in one tools file, `bin/AdipoOdyssey_tools.R`, which every pipeline sources:
- SECTION 0-13: functions for a single experiment (count input, DESeq2, QC, DEG tables, volcano plots, heatmaps, GO, LRT clusters, clinical correlation, module scores).
- SECTION 14-24: functions that compare experiments or Methods (mixed-platform count merging, DEG overlap, log2FC concordance, DEG membership, log2FC correlation matrix, donor-matched plots).

## Project directory
```
AdipoOdyssey/
  bin/
    AdipoOdyssey_tools.R
  1_Single_Method/
    2D_Adipogenesis/          2D_Adipogenesis_AdipoOdyssey_DESeq2.R
    3D_Spheroid/              3D_Spheroid_AdipoOdyssey_DESeq2.R
    Fresh_Mature_Adipocytes/  Fresh_Mature_Adipocytes_AdipoOdyssey_DESeq2.R
  2_Method_Comparison/
    2D_3D/                    2D_3D_Method_Comparison_DESeq2.R
    2D_3D_MA/                 Mature_Adipocytes_2D_3D_Method_Comparison_DESeq2.R
    Matched_2D_3D_MA/         Matched_Mature_Adipocytes_2D_3D_Method_Comparison_DESeq2.R
```
Every pipeline sits two folders below the project folder, so its `source("../../bin/AdipoOdyssey_tools.R")` line finds the tools file.

## Input directory
Each pipeline reads its input from a `Data/` folder in its own folder (e.g. `2_Method_Comparison/2D_3D_MA/Data/RNA_data/`). The paths are left empty in the `######### Input paths ##########` block at the top of each script; the comment next to each path says which file it should point to. Samples are excluded with `remove.samples` (Sample_ID) or `remove.patients` (the anonymised Patient ID in the experimental design). The three Method comparison pipelines use the same count matrices in `Data/RNA_data/`, so that folder can be one shared folder linked into each of them:
```
ln -s ../../Data 2_Method_Comparison/2D_3D/Data
```
The 2D_3D and 2D_3D_MA pipelines also read DEG workbooks written by the single-Method pipelines (`DEG.table.paths`).

## Output directory
Each pipeline writes to `Output_<run.metrics>/` in its own folder, with numbered sub-folders (`1_QC`, `2_DEG`, `3_GO`, ...).

## Running the scripts
Open the pipeline's folder as the working directory and run the script, e.g.
```
cd 2_Method_Comparison/2D_3D_MA
Rscript Mature_Adipocytes_2D_3D_Method_Comparison_DESeq2.R
```
Please edit the variable section of each script to fit your analysis.

### 1. Single-Method pipelines
PCOS vs Control within one culture system: QC, DESeq2 Wald test and LRT, DEG tables, volcano plots, heatmaps, GO enrichment and, for 3D spheroids, clinical correlation.

### 2. Method comparison pipelines
- `2D_3D` - 2D vs 3D, and overlap of the PCOS vs Control DEGs between 2D day 12 and each 3D medium.
- `2D_3D_MA` - 2D, 3D and MA in one model, plus DEG overlap and membership across all three systems.
- `Matched_2D_3D_MA` - the same three donors in 2D, 3D and MA, followed per donor (no DE analysis).
