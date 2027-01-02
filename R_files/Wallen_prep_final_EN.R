library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)

input_file <- "Source_Data_24Oct2022.xlsx"
prevalence_threshold <- 0.40
tuning_threshold <- 0.60
rho_threshold <- 0.30
group_colors <- c(Control = "steelblue", PD = "firebrick")

metadata <- read_excel(input_file, sheet = "subject_metadata")
microbes <- read_excel(input_file, sheet = "metaphlan_rel_ab")

species_matrix <- microbes %>%
  filter(grepl("s__[^|]+$", clade_name), !grepl("t__", clade_name)) %>%
  pivot_longer(-clade_name, names_to = "sample_name", values_to = "abundance") %>%
  pivot_wider(names_from = clade_name, values_from = abundance)

species_names <- setdiff(names(species_matrix), "sample_name")

stopifnot(
  !anyDuplicated(metadata$sample_name),
  !anyDuplicated(species_matrix$sample_name),
  setequal(metadata$sample_name, species_matrix$sample_name)
)

data <- inner_join(metadata, species_matrix, by = "sample_name")

cat("Subjects:", nrow(data), "| Species:", length(species_names), "\n")

# Subject profile
subject_profile <- metadata %>%
  group_by(Case_status) %>%
  summarise(
    Subjects = n(),
    Female_pct = round(mean(Sex == "F", na.rm = TRUE) * 100, 1),
    Median_age = median(Age_at_collection, na.rm = TRUE),
    Median_BMI = round(median(BMI, na.rm = TRUE), 1),
    .groups = "drop"
  )

print(subject_profile)

# Mean abundance of the ten most abundant genera
genera <- microbes %>%
  filter(grepl("g__[^|]+$", clade_name)) %>%
  mutate(Genus = gsub("_", " ", sub(".*g__", "", clade_name))) %>%
  select(-clade_name) %>%
  pivot_longer(-Genus, names_to = "sample_name", values_to = "abundance") %>%
  left_join(select(metadata, sample_name, Case_status), by = "sample_name")

top_genera <- genera %>%
  group_by(Genus) %>%
  summarise(mean_abundance = mean(abundance), .groups = "drop") %>%
  slice_max(mean_abundance, n = 10) %>%
  pull(Genus)

fig1 <- genera %>%
  mutate(Genus = factor(ifelse(Genus %in% top_genera, Genus, "Other"),
                        levels = c(top_genera, "Other"))) %>%
  group_by(Case_status, sample_name, Genus) %>%
  summarise(abundance = sum(abundance), .groups = "drop") %>%
  group_by(Case_status, Genus) %>%
  summarise(abundance = mean(abundance), .groups = "drop") %>%
  ggplot(aes(Case_status, abundance, fill = Genus)) +
  geom_col(color = "white", width = 0.7) +
  scale_fill_manual(values = c(hcl.colors(10, "Spectral"), "grey80")) +
  labs(x = NULL, y = "Mean relative abundance (%)") +
  theme_minimal()

print(fig1)
ggsave("fig1_composition_EN.png", fig1, width = 7, height = 5,
       dpi = 300, bg = "white")

# Keep species detected in at least 40% of subjects
species_prevalence <- tibble(
  Species = species_names,
  Prevalence = colMeans(as.matrix(species_matrix[, species_names]) > 0)
) %>%
  arrange(desc(Prevalence))

species_keep <- species_prevalence %>%
  filter(Prevalence >= prevalence_threshold)

cat("Species kept:", nrow(species_keep), "out of", length(species_names), "\n")

# Descriptive carrier percentages
figure_species <- c(
  "Actinomyces_oris",
  "Clostridium_leptum",
  "Escherichia_coli",
  "Roseburia_intestinalis",
  "Eubacterium_sp_CAG_38",
  "Anaerostipes_hadrus"
)

carriers <- data %>%
  select(Case_status, all_of(species_keep$Species)) %>%
  pivot_longer(-Case_status, names_to = "Species", values_to = "abundance") %>%
  mutate(Species = sub(".*s__", "", Species)) %>%
  filter(Species %in% figure_species) %>%
  mutate(
    Species = factor(
      Species,
      levels = figure_species,
      labels = gsub("_", " ", figure_species)
    )
  ) %>%
  group_by(Case_status, Species) %>%
  summarise(pct = mean(abundance > 0) * 100, .groups = "drop")

fig2 <- ggplot(carriers, aes(Case_status, pct, fill = Case_status)) +
  geom_col(width = 0.65) +
  geom_text(aes(label = paste0(round(pct), "%")), vjust = -0.4) +
  facet_wrap(~ Species, ncol = 3) +
  scale_fill_manual(values = group_colors) +
  ylim(0, 100) +
  labs(x = NULL, y = "Carriers (% of subjects)") +
  theme_minimal(base_size = 13) +
  theme(
    legend.position = "none",
    strip.text = element_text(face = "italic"),
    panel.grid.major.x = element_blank()
  )

print(fig2)
ggsave("fig2_carriers_EN.png", fig2, width = 8, height = 5.5,
       dpi = 200, bg = "white")

binary_vars <- c(
  "Constipation",
  "Laxatives",
  "Antibiotics_current",
  "Antibiotics_past_3_months",
  "Probiotic"
)

core_vars <- c(
  "Case_status",
  "Age_at_collection",
  "Sex",
  "BMI",
  binary_vars,
  "Bristol_stool_chart",
  "log10_total_sequences"
)

network_core <- data %>%
  mutate(
    Case_status = factor(Case_status, levels = c("Control", "PD")),
    Sex = factor(Sex, levels = c("F", "M")),
    across(all_of(binary_vars), ~ factor(.x, levels = c("N", "Y"))),
    Bristol_stool_chart = ordered(
      as.character(Bristol_stool_chart),
      levels = as.character(1:7)
    ),
    log10_total_sequences = log10(total_sequences)
  ) %>%
  select(sample_name, all_of(core_vars), all_of(species_keep$Species))

complete_rows <- complete.cases(network_core)

complete_summary <- network_core %>%
  mutate(is_complete = complete_rows) %>%
  group_by(Case_status) %>%
  summarise(
    Total = n(),
    Complete = sum(is_complete),
    Complete_pct = round(mean(is_complete) * 100, 1),
    .groups = "drop"
  )

print(complete_summary)

compute_clr <- function(abundances, pseudocount) {
  abundances[abundances == 0] <- pseudocount
  log(abundances) - rowMeans(log(abundances))
}

abund_40 <- as.matrix(network_core[, species_keep$Species])
pseudocount <- min(abund_40[abund_40 > 0]) / 2
clr_40 <- compute_clr(abund_40, pseudocount)

stopifnot(all(is.finite(clr_40)))

cat(
  "Pseudocount:", pseudocount,
  "| Zeros:", round(mean(abund_40 == 0) * 100, 1), "%\n"
)

compare_pairs <- function(clr_a, clr_b) {
  cor_a <- cor(clr_a, method = "spearman")
  cor_b <- cor(clr_b, method = "spearman")
  once <- upper.tri(cor_a)
  strong_a <- abs(cor_a[once]) > rho_threshold
  strong_b <- abs(cor_b[once]) > rho_threshold

  c(
    A = sum(strong_a),
    B = sum(strong_b),
    Shared = sum(strong_a & strong_b)
  )
}

pairs_pseudo <- compare_pairs(
  compute_clr(abund_40, 1e-6),
  clr_40
)

cat(
  "Correlated pairs: with 1e-6", pairs_pseudo[["A"]],
  "| chosen pseudocount", pairs_pseudo[["B"]],
  "| shared", pairs_pseudo[["Shared"]], "\n"
)

build_dataset <- function(clr) {
  colnames(clr) <- paste0("CLR__", colnames(clr))

  bind_cols(
    network_core[complete_rows, c("sample_name", core_vars)],
    as_tibble(clr[complete_rows, ])
  )
}

network_ready <- build_dataset(clr_40)

cat(nrow(network_ready), "subjects x", ncol(network_ready) - 1, "variables\n")

# Repeat with a 60% prevalence threshold
species_60 <- species_prevalence %>%
  filter(Prevalence >= tuning_threshold) %>%
  pull(Species)

abund_60 <- as.matrix(network_core[, species_60])
clr_60 <- compute_clr(abund_60, min(abund_60[abund_60 > 0]) / 2)
network_ready_60 <- build_dataset(clr_60)

tuning_summary <- tibble(
  Threshold = c("40%", "60%"),
  Subjects = c(nrow(network_ready), nrow(network_ready_60)),
  Species = c(ncol(clr_40), ncol(clr_60)),
  Variables = c(ncol(network_ready), ncol(network_ready_60)) - 1,
  Zeros_pct = round(
    100 * c(mean(abund_40 == 0), mean(abund_60 == 0)),
    1
  )
)

print(tuning_summary)

pairs_threshold <- compare_pairs(
  clr_40[complete_rows, species_60],
  clr_60[complete_rows, ]
)

cat(
  "Correlated pairs: at 40%", pairs_threshold[["A"]],
  "| at 60%", pairs_threshold[["B"]],
  "| shared", pairs_threshold[["Shared"]], "\n"
)

save_dataset <- function(dataset, name, miic_name) {
  saveRDS(dataset, paste0(name, ".rds"))
  write.csv(dataset, paste0(name, ".csv"), row.names = FALSE)

  short <- select(dataset, -sample_name)
  names(short) <- sub("^CLR__.*s__", "", names(short))
  write.csv(short, miic_name, row.names = FALSE, quote = FALSE)
}

save_dataset(
  network_ready,
  "Wallen_network_ready",
  "MIIC_site_40.csv"
)

save_dataset(
  network_ready_60,
  "Wallen_network_ready_60",
  "MIIC_site_60.csv"
)
