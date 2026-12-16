# S1R/VAChT C-bouton synapses in ALS: analysis code

R code for the statistical analysis and figures of a study of C-bouton synapses in human motor neurons. It compares control and amyotrophic lateral sclerosis (ALS) cases in the lumbar spinal cord and the medulla.

C-bouton synapses were studied with two markers: the sigma-1 receptor (S1R), which labels the postsynaptic subsurface cistern (SSC), and the vesicular acetylcholine transporter (VAChT), which labels the presynaptic terminal.

## Scripts

| Script | Analysis | Figure | Input file |
|---|---|---|---|
| `01_Puncta_Threshold_Validation.R` | Validation of the distance and intensity thresholds | Supplementary Figure 1 | `Puncta_Coloc_Analyze_Final.xlsx` |
| `02_Control_Puncta_ByCase.R` | Paired and unpaired puncta in each control case | Figure 2 | `Puncta_Coloc_Analyze_Final.xlsx` |
| `03_Control_Soma_Class.R` | Soma area of three neuron classes in controls | Figure 7A | `Soma_Analyze_Final.xlsx` |
| `04_Puncta_Control_vs_ALS.R` | S1R and VAChT puncta, control vs ALS | Figure 5 | `Puncta_Coloc_Analyze_Final.xlsx` |
| `05_SSC_TDP43.R` | S1R-SSC per motor neuron by TDP-43 status | Figure 6 | `SSC_TDP-43_Analyze_Final.xlsx` |
| `06_Soma_Control_vs_ALS.R` | Soma area by neuron class, control vs ALS | Figure 7B | `Soma_Analyze_Final.xlsx` |
| `00_Software_Versions_Citations.R` | Software versions and citations of all analyses (run last) | none | any of the files above |

Each script works on its own. Scripts 01-06 can be run in any order.

## How to run

1. Open a script in RStudio.
2. Press Ctrl + A, then Ctrl + Enter to run the whole script.
3. Select the input Excel file in the window that opens.
4. Wait until the console shows `DONE`.

Missing R packages are installed automatically on the first run, except in script 00, which installs nothing. Script 05 takes about 3 to 5 minutes.

Scripts 01-06 create a result folder next to the Excel file. It contains the figure (PDF, PNG and TIFF), the result tables (Excel) and the R and package versions.

## Statistical methods

| Analysis | Method |
|---|---|
| Threshold validation | Random reassignment of VAChT puncta within each neuron; count mixed models across thresholds |
| Paired percentage in controls | Percentage per case with bootstrap 95% confidence intervals (neurons resampled within each case) |
| Soma area | Linear mixed models on log-transformed area, with Satterthwaite degrees of freedom |
| Paired percentage, control vs ALS | Binomial generalized linear mixed models |
| Puncta and SSC counts | Generalized linear mixed models for counts; the distribution is chosen by simulation checks and AIC |

- All mixed models include case as a random effect, because neurons from the same case are not independent.
- The lumbar spinal cord and the medulla are analysed separately.
- P values are Holm-adjusted. The header of each script states the comparisons.
- A punctum is valid if its normalized intensity is at least 1.2. S1R and VAChT puncta are paired if both are valid and their centres of mass are at most 1.0 µm apart.
- Random seeds are fixed, so repeated runs give the same result with the same software versions.

## Input data

The data files are not included in this repository. See the "Availability of data and materials" section of the article.

The scripts need these columns:

| File | Sheet | Columns |
|---|---|---|
| `Puncta_Coloc_Analyze_Final.xlsx` | `Sheet1` | `Case`, `Group`, `Region`, `Cell ID`, `Cell Area (um^2)`, `Obj1_Index`, `Obj2_Index`, `CoM Distance`, `S1R Puncta Mean Norm`, `VAChT Puncta Mean Norm`, `Obj1_Coord_X`, `Obj1_Coord_Y`, `Obj2_Coord_X`, `Obj2_Coord_Y` |
| `Soma_Analyze_Final.xlsx` | `Sheet1` | `Group`, `Case`, `Region`, `Class`, `Area (um^2)` |
| `SSC_TDP-43_Analyze_Final.xlsx` | `Analyzed data` | `Section`, `Control`, `Case`, `Cell #`, `Size (um)`, `TDP-43`, `Total SSC` |

Case numbers in the scripts are internal laboratory codes.

## Software

The analyses use R with the packages lme4, lmerTest, glmmTMB, emmeans, ggplot2, patchwork, dplyr, readxl, writexl, ragg and systemfonts. Script 00 collects the exact versions and citations from the final analyses.

## Contact

Gulshan Yunisova. For questions about the code, please open an issue in this repository.
