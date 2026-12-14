
# ==============================================================================
# GUTMIND - ANALYSE COMPLETE DU MICROBIOTE
# 1. Reseau PATHOLOGIES - ESPECES
# 2. Reseau ETUDES - ESPECES
# Visualisations + statistiques + exports
# ==============================================================================


# ==============================================================================
# 0. INSTALLATION ET CHARGEMENT DES PACKAGES
# ==============================================================================

options(repos = c(CRAN = "https://cloud.r-project.org"))

packages <- c(
  "readxl",
  "dplyr",
  "tidyr",
  "igraph",
  "ggplot2",
  "scales",
  "tibble"
)

for (p in packages) {
  if (!requireNamespace(p, quietly = TRUE)) {
    install.packages(p)
  }
}

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(igraph)
  library(ggplot2)
  library(scales)
  library(tibble)
})

theme_set(
  theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(color = "grey40"),
      panel.grid.minor = element_blank()
    )
)


# ==============================================================================
# 1. CHEMINS ET DOSSIERS
# ==============================================================================

base_path <- file.path(
  path.expand("~"),
  "Desktop",
  "SCOLARITÉ",
  "ESPCI",
  "Machine learning for bionetwork",
  "dataset"
)

f <- file.path(base_path, "29580419", "sTable3.xlsx")

if (!file.exists(f)) {
  stop("Fichier introuvable : ", f)
}

out_dir <- file.path(
  path.expand("~"),
  "Desktop",
  "GutMIND_results"
)

dir.create(
  out_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

cat("\nDossier de sortie :", out_dir, "\n")


# ==============================================================================
# 2. LECTURE DU FICHIER EXCEL
# ==============================================================================

na_symbols <- c(
  "", "NA", "N/A", "-", "null",
  "Missing", "missing", " "
)

raw <- suppressMessages(
  read_excel(
    f,
    col_names = FALSE,
    na = na_symbols,
    .name_repair = "minimal"
  )
)

if (nrow(raw) == 0) {
  stop("Le fichier Excel est vide.")
}

# Detection automatique de l'en-tete
nn <- rowSums(!is.na(raw))

if (max(nn) == 0) {
  stop("Aucune donnée détectée.")
}

hdr <- which(nn >= 0.5 * max(nn))[1]

nm <- as.character(unlist(raw[hdr, ]))

missing_names <- is.na(nm) | trimws(nm) == ""
nm[missing_names] <- paste0("V", which(missing_names))

d <- as.data.frame(
  raw[-seq_len(hdr), , drop = FALSE],
  stringsAsFactors = FALSE
)

names(d) <- make.names(nm, unique = TRUE)


# ==============================================================================
# 3. NETTOYAGE DES DONNEES
# ==============================================================================

needed <- c(
  "Species",
  "Coef",
  "Qval_individual",
  "DiseaseOrStudy",
  "DiseaseType",
  "ID"
)

if (!all(needed %in% names(d))) {
  stop(
    "Colonnes manquantes : ",
    paste(setdiff(needed, names(d)), collapse = ", ")
  )
}

d$Coef <- suppressWarnings(as.numeric(d$Coef))

d$Qval_individual <- suppressWarnings(
  as.numeric(d$Qval_individual)
)

for (v in c("Species", "DiseaseOrStudy", "DiseaseType", "ID")) {
  d[[v]] <- trimws(as.character(d[[v]]))
}

d <- d %>%
  filter(
    !is.na(Species),
    Species != "",
    !is.na(Coef),
    is.finite(Coef),
    !is.na(DiseaseOrStudy),
    !is.na(ID),
    !is.na(DiseaseType)
  )

if (nrow(d) == 0) {
  stop("Aucune ligne exploitable après nettoyage.")
}

cat("\n========== DATASET ==========\n")
cat("Lignes :", nrow(d), "\n")
cat("Espèces :", n_distinct(d$Species), "\n")
cat("ID :", n_distinct(d$ID), "\n")
cat("Pathologies :", n_distinct(d$DiseaseType), "\n")

print(table(d$DiseaseOrStudy))
print(table(d$DiseaseType))


# ==============================================================================
# 4. SEPARATION DES DEUX NIVEAUX D'ANALYSE
# ==============================================================================

# RESEAU 1 : PATHOLOGIES
# On utilise les lignes Disease et DiseaseType.

disease_data <- d %>%
  filter(
    DiseaseOrStudy == "Disease",
    !is.na(Qval_individual),
    Qval_individual >= 0,
    Qval_individual <= 1
  ) %>%
  group_by(Species, DiseaseType) %>%
  summarise(
    Coef = mean(Coef, na.rm = TRUE),
    Qval = min(Qval_individual, na.rm = TRUE),
    .groups = "drop"
  )

# RESEAU 2 : ETUDES
# On utilise les lignes Study et ID.

study_data <- d %>%
  filter(
    DiseaseOrStudy == "Study",
    !is.na(Qval_individual),
    Qval_individual >= 0,
    Qval_individual <= 1
  ) %>%
  group_by(Species, ID, DiseaseType) %>%
  summarise(
    Coef = mean(Coef, na.rm = TRUE),
    Qval = min(Qval_individual, na.rm = TRUE),
    .groups = "drop"
  )

cat("\n========== SEPARATION ==========\n")
cat("Pathologies :", n_distinct(disease_data$DiseaseType), "\n")
cat("Etudes :", n_distinct(study_data$ID), "\n")


# ==============================================================================
# 5. FONCTION DE CREATION DES RESEAUX BIPARTITES
# ==============================================================================

# Cette fonction construit un réseau à partir des associations
# significatives entre un groupe et une espèce.

create_bipartite <- function(data, group_column, prefix, output_name,
                             plot_title) {
  
  selected <- data %>%
    filter(Qval < 0.05) %>%
    arrange(Qval, desc(abs(Coef)))
  
  if (nrow(selected) == 0) {
    warning("Aucune association significative pour ", output_name)
    return(NULL)
  }
  
  # Un lien par paire groupe-espece
  edges <- selected %>%
    transmute(
      from = paste0(prefix, .data[[group_column]]),
      to = paste0("Species_", Species),
      coef = Coef,
      qval = Qval
    )
  
  g <- graph_from_data_frame(
    edges,
    directed = FALSE
  )
  
  # Identifier les types de noeuds
  group_nodes <- startsWith(
    V(g)$name,
    prefix
  )
  
  deg <- degree(g)
  
  # Couleurs des arêtes
  E(g)$color <- ifelse(
    E(g)$coef > 0,
    "firebrick",
    "steelblue"
  )
  
  # Tailles des noeuds
  V(g)$size <- pmin(6 + deg * 2, 30)
  
  # Export PNG
  png(
    file.path(out_dir, output_name),
    width = 2000,
    height = 1500,
    res = 160
  )
  
  set.seed(42)
  
  plot(
    g,
    layout = layout_with_fr(g),
    vertex.color = ifelse(
      group_nodes,
      "tomato",
      "skyblue"
    ),
    vertex.size = V(g)$size,
    vertex.label = sub(
      paste0("^", prefix, "|^Species_"),
      "",
      V(g)$name
    ),
    vertex.label.cex = 0.55,
    vertex.label.color = "black",
    edge.color = E(g)$color,
    edge.width = pmin(
      1 + abs(E(g)$coef),
      5
    ),
    main = plot_title
  )
  
  legend(
    "bottomright",
    legend = c(
      "Maladie / étude",
      "Espèce",
      "Coefficient positif",
      "Coefficient négatif"
    ),
    col = c(
      "tomato",
      "skyblue",
      "firebrick",
      "steelblue"
    ),
    pch = c(19, 19, NA, NA),
    lty = c(NA, NA, 1, 1),
    bty = "n",
    cex = 0.85
  )
  
  dev.off()
  
  # Export GraphML
  write_graph(
    g,
    file.path(
      out_dir,
      paste0(output_name, ".graphml")
    ),
    format = "graphml"
  )
  
  # Statistiques des noeuds
  hubs <- data.frame(
    Node = V(g)$name,
    Degree = deg,
    Type = ifelse(
      group_nodes,
      "Group",
      "Species"
    )
  ) %>%
    arrange(desc(Degree))
  
  write.csv(
    hubs,
    file.path(
      out_dir,
      paste0(output_name, "_hubs.csv")
    ),
    row.names = FALSE
  )
  
  cat("\nRéseau :", plot_title, "\n")
  cat("Noeuds :", vcount(g), "\n")
  cat("Liens :", ecount(g), "\n")
  
  cat("\nTop 10 hubs :\n")
  print(head(hubs, 10))
  
  return(g)
}


# ==============================================================================
# 6. RESEAU 1 : PATHOLOGIES - ESPECES
# ==============================================================================

cat("\n========== RESEAU 1 ==========\n")

g_disease <- create_bipartite(
  data = disease_data,
  group_column = "DiseaseType",
  prefix = "Disease_",
  output_name = "01_network_diseases_species",
  plot_title = "GutMIND - Pathologies et espèces"
)


# ==============================================================================
# 7. RESEAU 2 : ETUDES - ESPECES
# ==============================================================================

cat("\n========== RESEAU 2 ==========\n")

g_study <- create_bipartite(
  data = study_data,
  group_column = "ID",
  prefix = "Study_",
  output_name = "02_network_studies_species",
  plot_title = "GutMIND - Etudes individuelles et espèces"
)


# ==============================================================================
# 8. STATISTIQUES PAR PATHOLOGIE
# ==============================================================================

disease_stats <- disease_data %>%
  group_by(DiseaseType) %>%
  summarise(
    n_species = n_distinct(Species),
    n_significant = sum(Qval < 0.05),
    mean_coef = mean(Coef),
    .groups = "drop"
  ) %>%
  arrange(desc(n_significant))

print(disease_stats)

p1 <- ggplot(
  disease_stats,
  aes(
    x = reorder(DiseaseType, n_significant),
    y = n_significant
  )
) +
  geom_col(fill = "tomato") +
  coord_flip() +
  labs(
    title = "Associations significatives par pathologie",
    x = "Pathologie",
    y = "Nombre d'associations"
  )

ggsave(
  file.path(out_dir, "03_disease_statistics.png"),
  p1,
  width = 9,
  height = 6,
  dpi = 300
)


# ==============================================================================
# 9. TOP 20 ASSOCIATIONS
# ==============================================================================

top20 <- disease_data %>%
  filter(Qval < 0.05) %>%
  slice_max(
    order_by = abs(Coef),
    n = 20,
    with_ties = FALSE
  ) %>%
  mutate(
    Association = paste(
      DiseaseType,
      Species,
      sep = " - "
    )
  )

p2 <- ggplot(
  top20,
  aes(
    x = reorder(Association, Coef),
    y = Coef,
    fill = Coef > 0
  )
) +
  geom_col() +
  coord_flip() +
  scale_fill_manual(
    values = c(
      "TRUE" = "firebrick",
      "FALSE" = "steelblue"
    )
  ) +
  labs(
    title = "Top 20 associations pathologies - espèces",
    x = "Association",
    y = "Coefficient",
    fill = "Coefficient positif"
  )

ggsave(
  file.path(out_dir, "04_top20_associations.png"),
  p2,
  width = 12,
  height = 9,
  dpi = 300
)


# ==============================================================================
# 10. HEATMAP PATHOLOGIES X ESPECES
# ==============================================================================

# Matrice avec les valeurs manquantes conservées en NA.
# On ne transforme pas les absences en zéro.

heatmap_data <- disease_data %>%
  select(Species, DiseaseType, Coef)

# Sélection des 40 espèces les plus variables
top_species <- heatmap_data %>%
  group_by(Species) %>%
  summarise(
    variability = var(Coef),
    .groups = "drop"
  ) %>%
  filter(is.finite(variability)) %>%
  slice_max(
    order_by = variability,
    n = 40,
    with_ties = FALSE
  ) %>%
  pull(Species)

heatmap_data <- heatmap_data %>%
  filter(Species %in% top_species)

p3 <- ggplot(
  heatmap_data,
  aes(
    x = DiseaseType,
    y = Species,
    fill = Coef
  )
) +
  geom_tile(color = "white") +
  scale_fill_gradient2(
    low = "steelblue",
    mid = "white",
    high = "firebrick",
    midpoint = 0
  ) +
  labs(
    title = "Heatmap - Pathologies et espèces",
    subtitle = "Rouge : coefficient positif | Bleu : coefficient négatif",
    x = "Pathologie",
    y = "Espèce",
    fill = "Coefficient"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.text.y = element_text(size = 7)
  )

ggsave(
  file.path(out_dir, "05_heatmap_diseases.png"),
  p3,
  width = 12,
  height = 11,
  dpi = 300
)


# ==============================================================================
# 11. HEATMAP ETUDES X ESPECES
# ==============================================================================

study_heatmap <- study_data %>%
  filter(Qval < 0.05) %>%
  select(Species, ID, Coef)

top_study_species <- study_heatmap %>%
  group_by(Species) %>%
  summarise(
    n_studies = n_distinct(ID),
    .groups = "drop"
  ) %>%
  slice_max(
    order_by = n_studies,
    n = 40,
    with_ties = FALSE
  ) %>%
  pull(Species)

study_heatmap <- study_heatmap %>%
  filter(Species %in% top_study_species)

p4 <- ggplot(
  study_heatmap,
  aes(
    x = ID,
    y = Species,
    fill = Coef
  )
) +
  geom_tile(color = "white") +
  scale_fill_gradient2(
    low = "steelblue",
    mid = "white",
    high = "firebrick",
    midpoint = 0
  ) +
  labs(
    title = "Heatmap - Etudes individuelles et espèces",
    subtitle = "Associations significatives uniquement",
    x = "Etude",
    y = "Espèce",
    fill = "Coefficient"
  ) +
  theme(
    axis.text.x = element_text(
      angle = 60,
      hjust = 1,
      size = 7
    ),
    axis.text.y = element_text(size = 7)
  )

ggsave(
  file.path(out_dir, "06_heatmap_studies.png"),
  p4,
  width = 16,
  height = 11,
  dpi = 300
)


# ==============================================================================
# 12. ANALYSE DE REPRODUCTIBILITE ENTRE ETUDES
# ==============================================================================

# On recherche les espèces retrouvées dans plusieurs études
# avec un coefficient de même signe.

reproducibility <- study_data %>%
  filter(Qval < 0.05) %>%
  group_by(Species, DiseaseType) %>%
  summarise(
    n_studies = n_distinct(ID),
    n_positive = sum(Coef > 0),
    n_negative = sum(Coef < 0),
    mean_coef = mean(Coef),
    .groups = "drop"
  ) %>%
  mutate(
    direction_consistent = pmax(
      n_positive,
      n_negative
    ) / (n_positive + n_negative)
  ) %>%
  arrange(
    desc(n_studies),
    desc(direction_consistent)
  )

write.csv(
  reproducibility,
  file.path(out_dir, "07_reproducibility.csv"),
  row.names = FALSE
)

cat("\n========== REPRODUCTIBILITE ==========\n")
print(head(reproducibility, 20))


# ==============================================================================
# 13. EXPORT DES TABLEAUX
# ==============================================================================

write.csv(
  disease_data,
  file.path(out_dir, "all_disease_associations.csv"),
  row.names = FALSE
)

write.csv(
  study_data,
  file.path(out_dir, "all_study_associations.csv"),
  row.names = FALSE
)

write.csv(
  disease_stats,
  file.path(out_dir, "disease_statistics.csv"),
  row.names = FALSE
)

write.csv(
  disease_data %>% filter(Qval < 0.05),
  file.path(out_dir, "significant_disease_associations.csv"),
  row.names = FALSE
)

write.csv(
  study_data %>% filter(Qval < 0.05),
  file.path(out_dir, "significant_study_associations.csv"),
  row.names = FALSE
)


# ==============================================================================
# 14. BILAN FINAL
# ==============================================================================

cat("\n")
cat("====================================================\n")
cat("             GUTMIND - ANALYSE TERMINEE\n")
cat("====================================================\n")

cat("\nDONNEES :\n")
cat("Nombre de lignes :", nrow(d), "\n")
cat("Nombre d'especes :", n_distinct(d$Species), "\n")
cat("Nombre de pathologies :", n_distinct(disease_data$DiseaseType), "\n")
cat("Nombre d'etudes :", n_distinct(study_data$ID), "\n")

cat("\nRESEAU 1 - PATHOLOGIES :\n")

if (!is.null(g_disease)) {
  cat("Noeuds :", vcount(g_disease), "\n")
  cat("Liens :", ecount(g_disease), "\n")
}

cat("\nRESEAU 2 - ETUDES :\n")

if (!is.null(g_study)) {
  cat("Noeuds :", vcount(g_study), "\n")
  cat("Liens :", ecount(g_study), "\n")
}

cat("\nRESULTATS ENREGISTRES DANS :\n")
cat(out_dir, "\n")

cat("\n====================================================\n")
cat("                  FIN DU SCRIPT\n")
cat("====================================================\n")

    