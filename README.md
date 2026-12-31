# Gutmind-Project

Which gut microbial species are linked to Parkinson's disease (PD), and are these links stable when the settings and the network inference method change?

MLBioNetw course project, 2026. Erin Soppelsa and Régina Seca.

## Data

Wallen cohort (`data_files/Source_Data_24Oct2022.xlsx`): 724 subjects (490 PD, 234 controls) and 719 gut species.

## Run

Install the packages once, in the RStudio Console:

```r
install.packages(c("readxl", "dplyr", "tidyr", "ggplot2", "miic", "igraph", "knitr", "rmarkdown"))
```

Then open `R_files/Gutmind_analysis.Rmd` and click **Knit**.

It takes less than a minute, because the MIIC networks are already saved in `R_files/Wallen_miic_*.rds`. To compute them again, delete these files first (about 10 minutes or more).

## What the analysis does

1. **Preparation:** selects the species by prevalence, keeps the 640 subjects with complete clinical data, and applies a CLR transformation.
2. **Network inference:** runs MIIC on two datasets.
3. **Stability:** compares the two networks.

| Prevalence threshold | Subjects | Species | MIIC links |
|---|---|---|---|
| 40% (main analysis) | 640 | 85 | 229 |
| 60% (robustness check) | 640 | 48 | 122 |

## Main results

- PD is directly linked to constipation, sex and stool type, at both thresholds.
- At 40%, no species keeps a direct link with PD. Most species links go through *Actinomyces oris* or constipation.
- At 60%, *Clostridium leptum* and *Blautia wexlerae* become directly linked to PD, but *A. oris* is no longer in the data.
- Among the variables shared by both datasets, 79% of the 40% links are found again at 60%.

The data are observational: these links do not prove cause and effect.

## Files

- `R_files/Gutmind_analysis.Rmd` / `.html`: the whole analysis (start here)
- `R_files/Wallen_miic_*.rds`: saved MIIC networks
- `figures/`: the five figures, created by the analysis
- `csv/`: prepared datasets (`MIIC_site_*`, `Wallen_network_ready*`) and MIIC links (`MIIC_edges_*`)
- `data_files/`: source data
- `Ressources/`: course guidelines and data proposal
- `R_files/Wallen_prep_final_EN.*`, `R_files/Wallen_miic_EN.*`: the two separate parts, now merged in `Gutmind_analysis.Rmd`
- `R_files/Wallen_prep.R`, `R_files/GUTMIND.R`: earlier work

## Use of AI

Claude (Anthropic) was used to help write and check the R code, the figures and this README.

## Next step

Compare the MIIC network with PC and ARACNe.
