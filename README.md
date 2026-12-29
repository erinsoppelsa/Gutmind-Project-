# Gutmind-Project

Which gut microbial species are linked to Parkinson's disease (PD), and are these links stable across network inference methods?

MLBioNetw course project, 2026. Erin Soppelsa and Régina Seca.

## Data

Wallen cohort (`Source_Data_24Oct2022.xlsx`): 724 subjects (490 PD, 234 controls) and 719 gut species.

## Run

Open `Project.Rproj` in RStudio, then:

```r
install.packages(c("readxl", "dplyr", "tidyr", "ggplot2", "knitr", "rmarkdown"))
source("Wallen_prep_final_EN.R")
```

The script cleans the data, draws two figures and saves the network-ready datasets in `csv/`:

| Prevalence threshold | Subjects | Species |
|---|---|---|
| 40% (main analysis) | 640 | 85 |
| 60% (robustness check) | 640 | 48 |

## Files

- `Wallen_prep_final_EN.R` / `.Rmd`: data preparation (current version)
- `Wallen_prep.R`, `GUTMIND.R`: earlier work
- `Ressources/`: course guidelines and data proposal

## Next step

Network inference with MIIC, PC and ARACNe.
