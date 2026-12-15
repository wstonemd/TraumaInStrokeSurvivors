# TraumaInStrokeSurvivors

Analytic code for the study

**Trauma in Stroke Survivors: Mechanism, Anatomical Distribution, Severity, and
Outcomes in a Nationwide Registry in Japan**

Repository: https://github.com/wstonemd/TraumaInStrokeSurvivors

Publication: submitted (under review); the citation will be added here.

## What the study does

The study compares adult trauma patients with and without a history of stroke
in the Japan Trauma Data Bank (JTDB). The two JTDB datasets (injuries 2004-2019
and 2019-2024) are analyzed separately and then combined. Missing values are
multiply imputed; the effects of a history of stroke are estimated by doubly
robust estimation (stabilized inverse probability weights plus outcome
regression), with confidence intervals from a facility-cluster bootstrap.

## Data

The data are NOT in this repository. JTDB data are available only to
institutions that participate in the registry and cannot be shared by the
authors. The repository contains code only: no data file, no result file, no
manuscript file.

The scripts read the data and write their results under directories outside
the repository, set by the path helpers in `BeforePrepareDataset.R` and
`BeforeAnalysis.R` (`DriveLetter()`, `datasource2004.loc()`,
`datasource2025.loc()`, `data.loc()`). Change these helpers to your own
locations before running anything. The names of all result files are set in
`ResultsConfig.R`, and only there.

## Order of execution

Each step reads the files written by the steps before it. Steps 2, 4, 5 and 6
take hours to weeks on a multi-core computer.

1. Data preparation
   - `BeforePrepareDataset.R` - path helpers; loads the two JTDB datasets
   - `PrepareDataset.R` - cleaning, variable harmonization across the two
     datasets, AIS classification, data-handling rules; starts the imputation
2. Multiple imputation (chained equations with random forests)
   - `functions_mi.R` - imputation setup and the chain engine
   - `MiceDiagRun.R`, `MiceProdEra1.R` - runs for the 2004-2019 dataset
     (the 2019-2024 dataset is imputed from `PrepareDataset.R`)
3. Main analysis
   - `BeforeAnalysis.R` - path helpers and shared functions
   - `Analysis.R` - propensity score, weights, doubly robust estimates
4. Bootstrap (facility-cluster bootstrap, confidence intervals)
   - `ClusterBootstrap.R` - main analysis
   - `BootRunReport.R` - run record written when a bootstrap run ends
5. Sensitivity and exploratory analyses
   - `ExploratoryAnalyses.R`, `functions_expl.R` - point estimates (by sex,
     by age, by AIS cutpoint, by lower-extremity injury site)
   - `ClusterBootstrapExt.R` - bootstrap for the weight-truncation
     sensitivity analysis and the exploratory analyses
   - `BootExtPost.R` - post-processing of those bootstrap runs
6. Result tables (post-processing; no model is fitted)
   - `functions_results.R` - combining the two datasets
   - `BuildResultTables.R` - main results
   - `BuildSensTables.R` - weight-truncation sensitivity analysis
   - `BuildExplTables.R` - exploratory analyses
   - `BuildDescDigits.R`, `BuildProofCounts.R`, `BuildAbstractCounts.R`,
     `MakeTableMortalityRule.R` - descriptive values and counts quoted in the
     text
7. Tables and figures of the manuscript
   - `ResultsConfig.R` - names of the result files; loader with checks
   - `InlineHelpers.R` - numbers quoted in the text
   - `TablesResults.R`, `TablesExploratory.R`, `TablesDocx.R` - tables
   - `MakeFigureTree.R` (Figure 1), `MakeFigureAIS.R` (Figure 2 and
     Supplemental Figures S2, S3), `MakeFigure3.R` (Figure 3 and Supplemental
     Figure S4), `MakeFigureDAG.R` (Supplemental Figure S1)
8. `RecordVersions.R` - writes the R and package versions of a computer

The manuscript sources (Quarto files) are not part of this repository; the
table and figure scripts are the code those files call.

## Software

The analyses were run with R 4.6.1 (Linux) and R 4.6.2 (macOS). Main packages
(version on Linux / on macOS where they differed):

| Package | Version |
|---|---|
| mice | 3.19.0 |
| ranger | 0.18.0 |
| glmmTMB | 1.1.14 / 1.1.15.2 |
| TMB | 1.9.23 / 1.9.25 |
| mgcv | 1.9.4 |
| survey | 4.5 |
| smd | 0.8.0 |
| MASS | 7.3.66 |
| broom.mixed | 0.2.9.7 |
| pbapply | 1.7.4 / 1.7.5 |
| tidyverse | 2.0.0 |
| dplyr | 1.2.1 |
| gtsummary | 2.5.1 / 2.6.1 |
| huxtable | 5.8.0 / 6.0.2 |
| ggplot2 | 4.0.3 |
| RColorBrewer | 1.1.3 |
| conflicted | 1.2.0 |

Used for the tables and figures on macOS only: flextable 0.10.5, officer 0.7.9,
patchwork 1.3.2, svglite 2.2.2, png 0.1.9. The figure scripts also call
`pdftoppm` (poppler) to check every PDF they write against the PNG of the same
figure. The car package (outlier test in
`PrepareDataset.R`) is also required; its version at the time of data
preparation was not recorded.

## License

The code is released under the MIT License (see `LICENSE`).

## Contact

Atsushi Shiraishi, MD, PhD
Emergency and Trauma Center, Kameda Medical Center, Kamogawa, Chiba, Japan
