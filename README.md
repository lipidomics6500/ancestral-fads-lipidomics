
# Ancestral FADS lipidomics

Analysis code for the manuscript *"An Ancestral FADS Haplotype Defines a Distinct Form of Cardiometabolic Disease Driven by Carbohydrate-sensitive Dyslipidemia in Latinos of Mexican Ancestry"*.

Serum lipids were profiled by FIA-DMS-MS/MS (SCIEX QTRAP 6500+) and compared across FADS1 rs174537 genotypes (GG, GT, TT).

## System requirements

- Windows 11 x64 (build 26300)
- R 4.4.2 for the scripts in this repository; Quarto for the `.qmd` file
- Package versions: readxl 1.4.4, dplyr 1.1.4, tidyr 1.3.1, tibble 3.2.1, stringr 1.5.1, ggplot2 4.0.3, ggrepel 0.9.6, openxlsx 4.2.8.1, pheatmap 1.0.13, RColorBrewer 1.1-3
- Also required: tidyverse, patchwork, svglite
- No non-standard hardware is required for the R scripts

## Installation

```r
install.packages(c("tidyverse", "readxl", "openxlsx", "ggrepel",
                   "patchwork", "pheatmap", "RColorBrewer", "svglite", "car"))
```

## Workflow

| Step | Script | Main input | Main output |
|---|---|---|---|
| 0 | SLA (external) | mzML files (converted from WIFF with ProteoWizard) | Lipid concentration tables (`FADS_EXP1_lipids.xlsx`) |
| 3 | `statistical-analysis-volcano-ajuste.qmd` | `1-Archivos/FADS_EXP1_lipids.xlsx`, `1-Archivos/finaldata.csv` | `2-output_final/` (statistics), `3-figures_final/` (volcano plots) |
| 6 | `lolipop_TG.R` | `2-output/stat_results_logfc_0.5.csv` | TG lollipop plot |
| 7 | `Volcano_TG_db.R` | `2-output/stat_results_logfc_0.5.csv` | TG volcano plot, significant TG table |
| - | `lollipop-script_from_csv_fixed.R` | `lolipop_ALL_TT_vs_GG.csv` | Multi-class lollipop panel |


### Manual steps

- Step 3 expects its inputs inside `1-Archivos/`.
- Step 3 writes to `2-output_final/`, while steps 6 and 7 read from `2-output/`. Copy `stat_results_logfc_0.5.csv` or edit the path.
- In `lollipop-script_from_csv_fixed.R`, change `output_dir` to a local folder.

## Statistical analysis (step 3)

- Missing values are imputed per lipid with the minimum observed value (floor 0.0001) plus small uniform noise (`set.seed(123)`).
- Species ending in `_2` are removed; values are log2-transformed.
- Per-species linear model: `lipid ~ genotype + age + sex`.
- Thresholds: |log2FC| > 0.5 and nominal P < 0.05.

## Running the analysis

Place the inputs as listed above, set the repository root as the working directory, and run the scripts in order:

```bash
quarto render statistical-analysis-volcano-ajuste.qmd
Rscript lolipop_TG.R
Rscript Volcano_TG_db.R
```
Expected run time: 5 minutes on a standard desktop computer.

## Demo

Input: FADS_EXP1_lipids.xlsx and finaldata.csv (place both in 1-Archivos/).
Run: quarto render statistical-analysis-volcano-ajuste.qmd
Expected output: see the expected_output/ folder.
Expected run time: 2 minutes on a standard desktop computer.

## License

The code in this repository is released under the MIT License (see the LICENSE file).
