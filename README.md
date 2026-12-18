# ASC_eCB_HeatPainSensitivity
Analysis code for: Baseline Circulating FAAH Substrate Levels are Associated with Individual Differences in Heat Pain Sensitivity in Healthy Individuals – The Story Heats Up! (Murray et al.)

## Repository Overview

This repository contains the analysis pipeline and anonymised data used in the paper:

1. An R script (`/ASC_eCB_analysis/eCB_ASC_analysis.R`) that reproduces all reported analyses: the principal component analysis of the FAAH substrates (AEA, PEA, OEA), the linear mixed models of the temperature–pain relationship and their comparison, the robustness and validation analyses (two-stage regression, censoring and calibration checks, leave-one-participant-out, cross-validation), the FAAH C385A genotype and group comparisons, and the power calculations.
2. The anonymised data file (`/ASC_eCB_data/eCB_ASC_LMM_FINAL_long_format_data.csv`) on which the script runs.
3. A data dictionary (`/ASC_eCB_data/eCB_ASC_LMM_FINAL_long_format_key.csv`) describing each column of the data file, its units and its coding.

## Running the analysis

Requires R (version 4.x) and the packages `lme4`, `lmerTest`, `emmeans`, `pbkrtest` and `psych`:

```r
install.packages(c("lme4", "lmerTest", "emmeans", "pbkrtest", "psych"))
```

Open `/ASC_eCB_analysis/eCB_ASC_analysis.R` in RStudio, choose **Session > Set Working Directory > To Source File Location**, and run the whole script. It reads the data from `/ASC_eCB_data/` automatically. The full run takes several minutes, mostly for the profile confidence intervals, leave-one-out refits and cross-validation. Random fold assignment uses `set.seed(123)`.

## Data

`/ASC_eCB_data/eCB_ASC_LMM_FINAL_long_format_data.csv` holds one row per heat stimulus: 48 healthy adult participants × 24 stimuli = 1,152 rows. Each participant's baseline measures are repeated on all 24 of their rows. The columns are described below and in `/ASC_eCB_data/eCB_ASC_LMM_FINAL_long_format_key.csv`.

| Column | Meaning | Unit or type | Notes |
|---|---|---|---|
| `ID` | Participant number | Number, 1–48 | Randomly reassigned; not the original study ID. |
| `Sex` | Self-reported sex | Category | `Male`; `Female`. |
| `SNP` | FAAH C385A genotype (rs324420) | Category | `C385A` = A-allele carrier (A/A or A/C); `NOT C385A` = non-carrier (C/C). |
| `DFAQ` | Cannabis use, from the DFAQ-CU questionnaire | Category | `Never` = has never used cannabis; `Use` = current use (in the past 6 months) or previous use (before that). |
| `Site` | Skin site stimulated on the dominant volar forearm | Number, 1–8 | Eight separate 30 × 30 mm sites; three stimuli per site, one high, one medium and one low (see Figure 2 of the paper). |
| `Temperature` | Temperature of the heat stimulus | °C | The first three stimuli were 41, 44 and 47 °C for every participant; the rest were set individually by the ASC procedure. Capped at 49.5 °C. |
| `Pain Rating` | Pain intensity reported straight after the stimulus | vNRS, 0–10 | 0 = no sensation; 1 = warmth, heat or hot, but not painful; 2 = start of pain sensation; 5 = moderately painful; 8 = maximum amount of pain the person is willing to experience; 10 = most imaginable pain. |
| `Baseline 2AG` | Baseline serum 2-AG | pmol/mL | Blood sample taken before the ASC. |
| `Baseline AEA` | Baseline serum AEA | pmol/mL | As above. |
| `Baseline PEA` | Baseline serum PEA | pmol/mL | As above. |
| `Baseline OEA` | Baseline serum OEA | pmol/mL | As above. |
| `Baseline FAAH Substrates` | FAAH substrate composite | Component score (mean 0, SD 1) | Principal component of `zAEA`, `zPEA` and `zOEA`. Higher = higher substrate levels. |
| `z2AG`, `zAEA`, `zPEA`, `zOEA` | Baseline concentrations, standardised | z-score | (value − mean) ÷ SD, calculated across the 48 participants. |

Sex, genotype, cannabis use and all baseline measures have the same value on all 24 of a participant's rows.

Abbreviations: 2-AG, 2-arachidonoylglycerol; AEA, anandamide (N-arachidonoylethanolamine); ASC, adaptive staircase calibration; DFAQ-CU, Daily Sessions, Frequency, Age of Onset, and Quantity of Cannabis Use Inventory; FAAH, fatty acid amide hydrolase; OEA, oleoylethanolamide; PEA, palmitoylethanolamide; SNP, single nucleotide polymorphism; vNRS, verbal numerical rating scale.

The file contains only the variables needed to reproduce the reported analyses. Other variables collected in the study, such as demographics beyond sex and the time of testing, are not included. The data were collected at the University of Toronto under Research Ethics Board approval (Protocol #45552) and are shared in accordance with that approval.

## Licence

The code is released under the MIT Licence (see `LICENSE`).

## Acknowledgements

This work was supported by a Canadian Institutes of Health Research (CIHR) Project Grant awarded to M. M., D. P. F. and L. Y. A. (183703). Parts of the analysis code were drafted with the help of an AI assistant (Claude, Anthropic). All code was reviewed and tested by the authors, who take full responsibility for it.

If you use this repository, please cite the associated paper.
