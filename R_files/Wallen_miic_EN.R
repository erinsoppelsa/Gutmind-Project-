#' ---
#' title: "Gut microbiome and Parkinson's disease"
#' subtitle: "Network inference with MIIC"
#' author: "Erin Soppelsa and Régina Seca"
#' date: "December 2026"
#' output:
#'   html_document:
#'     toc: true
#'     toc_float: true
#'     number_sections: true
#' ---

#+ setup, include=FALSE
knitr::opts_chunk$set(message = FALSE, warning = FALSE, fig.align = "center",
                      dpi = 150)

#' # Objective
#'
#' `Wallen_prep_final_EN.R` prepared the data. Here we build the network with
#' MIIC, as in TD3, and ask three questions:
#'
#' 1. Which variables are directly linked to Parkinson's disease (PD)?
#' 2. Which species look linked to PD, but only through another variable?
#' 3. Do the links remain when the prevalence threshold goes from 40% to 60%?
#'
#' In TD3 the true graph was known. Here it is not, so we cannot count right and
#' wrong edges: we check the stability of the links instead.

#+ packages
library(miic)    # network inference
library(igraph)  # draw networks
library(ggplot2) # draw figures

#' # Settings

#+ settings
file_40        <- "../csv/MIIC_site_40.csv" # main analysis
file_60        <- "../csv/MIIC_site_60.csv" # tuning
n_shuffles     <- 100  # shuffled datasets used to compute edge confidence
conf_threshold <- 0.01 # edges above this value are removed (lower = safer)
n_threads      <- 4    # processor cores used
seed           <- 2026

group_colors <- c(Control = "steelblue", PD = "firebrick")
sign_colors  <- c(Positive = "#00897B", Negative = "#E8710A")
pd <- "Case_status"

#' # Data

#+ data
data_40 <- read.csv(file_40)
data_60 <- read.csv(file_60)
stopifnot(!anyNA(data_40), !anyNA(data_60), nrow(data_40) == nrow(data_60),
          all(names(data_60) %in% names(data_40)))

# the first 11 columns are clinical or technical, the others are species
clinical_vars <- names(data_40)[1:11]
stopifnot(clinical_vars[1] == pd, clinical_vars[11] == "log10_total_sequences",
          identical(clinical_vars, names(data_60)[1:11]))
cat(nrow(data_40), "subjects |", ncol(data_40), "variables at 40% |",
    ncol(data_60), "variables at 60%\n")

#' # Running MIIC
#'
#' ## Information given to MIIC
#'
#' * **Order of the categories** (`Control < PD`, `N < Y`, `F < M`): it only gives
#'   a sign to the links. Positive with PD means "higher in PD".
#' * **Contextual variables**: nothing measured here can cause age or sex, so no
#'   arrow may point to them. This is our own knowledge, not a result.

#+ state_order
make_state_order <- function(data) {
  lev <- vapply(data, function(v) {
    if (is.numeric(v)) return(NA_character_)
    paste(sort(unique(v)), collapse = ",") # Control,PD / F,M / N,Y
  }, character(1))
  data.frame(var_names = names(data),
             levels_increasing_order = unname(lev),
             is_contextual = as.integer(names(data) %in%
                                          c("Age_at_collection", "Sex")))
}

#' ## Parameters
#'
#' | Parameter | Value | Reason |
#' |---|---|---|
#' | `cplx` | `"nml"` | default, suited to a limited number of subjects |
#' | `latent` | `"orientation"` | default, allows hidden common causes (double arrows) |
#' | `propagation` | `FALSE` | default, keeps only arrows supported by the data |
#' | `n_shuffles`, `conf_threshold` | 100, 0.01 | removes the fragile links |
#'
#' One run takes several minutes. The result is saved as `.rds` and reused if the
#' data and the parameters have not changed. Delete the `.rds` files to start again.

#+ run_miic
run_miic <- function(data, cache_file, propagation = FALSE) {
  key <- list(data = data, n_shuffles = n_shuffles, seed = seed,
              conf_threshold = conf_threshold, propagation = propagation)
  if (file.exists(cache_file)) {
    saved <- readRDS(cache_file)
    if (isTRUE(all.equal(saved$key, key))) return(saved$result)
  }
  set.seed(seed)
  result <- miic(data, state_order = make_state_order(data),
                 propagation = propagation, latent = "orientation", cplx = "nml",
                 n_shuffles = n_shuffles, conf_threshold = conf_threshold,
                 n_threads = n_threads)
  saveRDS(list(key = key, result = result), cache_file)
  result
}

miic_40 <- run_miic(data_40, "Wallen_miic_40.rds")
miic_60 <- run_miic(data_60, "Wallen_miic_60.rds")

#' ## Retained links
#'
#' In the MIIC summary, `P` marks a retained link and `N` a removed one.

#+ edges
clean <- function(x) { # readable names
  x <- gsub("_", " ", x)
  x <- sub("Case status", "PD", x)
  x <- sub("Age at collection", "Age", x)
  x <- sub("log10 total sequences", "Sequencing depth", x)
  x <- sub("Antibiotics past 3 months", "Antibiotics (3 months)", x)
  sub("Antibiotics current", "Antibiotics (now)", x)
}
pair_id <- function(x, y) paste(pmin(x, y), pmax(x, y), sep = " | ")

get_edges <- function(result) {
  e <- result$summary[result$summary$type == "P", ]
  e$pair <- pair_id(e$x, e$y)
  stopifnot(!anyNA(e$sign))
  e$link_sign <- ifelse(e$sign == "+", "Positive", "Negative")
  e
}
edges_40 <- get_edges(miic_40)
edges_60 <- get_edges(miic_60)

type_of <- function(e) {
  n_clin <- (e$x %in% clinical_vars) + (e$y %in% clinical_vars)
  factor(c("species - species", "species - clinical", "clinical - clinical")[n_clin + 1],
         levels = c("species - species", "species - clinical", "clinical - clinical"))
}
knitr::kable(data.frame(table(type_of(edges_40)),
                        as.vector(table(type_of(edges_60)))),
             col.names = c("Type of link", "40%", "60%"))

#' # The whole network (40%)
#'
#' Each point is a variable. Only the clinical variables are named;
#' the most connected species are listed below. An arrow is drawn only when MIIC could orient the link.

#+ graph_functions
# ort_inferred: 1 = no arrow, 2 = x to y, -2 = y to x, 6 = double arrow
make_graph <- function(edges) {
  flip <- edges$ort_inferred == -2
  arrow <- c("1" = 0, "2" = 2, "-2" = 2, "6" = 3)[as.character(edges$ort_inferred)]
  g <- graph_from_data_frame(
    data.frame(from = ifelse(flip, edges$y, edges$x),
               to = ifelse(flip, edges$x, edges$y),
               arrow.mode = unname(arrow),
               color = unname(sign_colors[edges$link_sign]),
               lty = ifelse(edges$link_sign == "Negative", 2, 1)),
    directed = TRUE)
  V(g)$color <- ifelse(V(g)$name == pd, "firebrick",
                       ifelse(V(g)$name %in% clinical_vars, "#F2C14E", "grey80"))
  V(g)$frame.color <- "white"
  g
}
add_legend <- function() {
  legend("bottomleft", bty = "n", cex = 0.8, pch = 21, pt.cex = 1.6, col = "white",
         pt.bg = c("firebrick", "#F2C14E", "grey80"),
         legend = c("PD", "Clinical / technical", "Species"))
  legend("bottomright", bty = "n", cex = 0.8, lwd = 2, lty = c(1, 2),
         col = sign_colors, legend = c("Positive link", "Negative link"))
}

#+ figure3, fig.width=8, fig.height=7
g40 <- make_graph(edges_40)
top_species <- names(head(sort(degree(g40)[!V(g40)$name %in% clinical_vars],
                               decreasing = TRUE), 5))
shown <- V(g40)$name %in% clinical_vars

draw_network <- function() {
  par(mar = c(0, 0, 2, 0))
  set.seed(seed)
  # labels above the points, or on the right in the crowded area around PD
  label_side <- ifelse(V(g40)$name %in% c(pd, "Constipation", "Bristol_stool_chart",
                                          "Laxatives"), 0, -pi / 2)
  plot(g40, layout = layout_with_fr(g40, niter = 3000),
       vertex.size = ifelse(V(g40)$name == pd, 9, ifelse(shown, 6, 4)),
       vertex.label = ifelse(shown, clean(V(g40)$name), NA),
       vertex.label.cex = 0.75, vertex.label.color = "black",
       vertex.label.family = "sans",
       vertex.label.dist = ifelse(label_side == 0, nchar(clean(V(g40)$name)) * 0.2 + 0.95, 1),
       vertex.label.degree = label_side,
       edge.arrow.size = 0.35, edge.width = 1.3,
       main = "MIIC network, 40% prevalence threshold")
  add_legend()
}
draw_network()

knitr::kable(data.frame(clean(top_species), degree(g40)[top_species]),
             col.names = c("Most connected species", "Links"), row.names = FALSE)

#' # Zoom on Parkinson's disease
#'
#' PD, its direct neighbours, and the neighbours of these neighbours.

#+ figure4, fig.width=8, fig.height=6.5
g_pd <- make_ego_graph(g40, order = 2, nodes = pd, mode = "all")[[1]]
direct <- neighbors(g40, pd, mode = "all")$name

draw_pd <- function() {
  par(mar = c(0, 1, 2, 1))
  set.seed(seed)
  is_direct <- V(g_pd)$name %in% direct
  plot(g_pd, layout = layout_with_kk(as_undirected(g_pd)),
       vertex.size = ifelse(V(g_pd)$name == pd, 18, ifelse(is_direct, 12, 7)),
       vertex.label = clean(V(g_pd)$name),
       vertex.label.cex = ifelse(V(g_pd)$name == pd | is_direct, 0.9, 0.7),
       vertex.label.font = ifelse(V(g_pd)$name == pd | is_direct, 2, 1),
       vertex.label.color = "black", vertex.label.family = "sans",
       vertex.label.degree = -pi / 2,
       vertex.label.dist = ifelse(V(g_pd)$name == pd, 2.6, ifelse(is_direct, 1.9, 1.3)),
       edge.width = 2, edge.arrow.size = 0.6,
       main = "What surrounds Parkinson's disease in the network")
  add_legend()
}
draw_pd()

#' The direct links, with their confidence (closer to 0 = safer):

#+ pd_table
pd_edges <- edges_40[edges_40$x == pd | edges_40$y == pd, ]
pd_edges$neighbour <- ifelse(pd_edges$x == pd, pd_edges$y, pd_edges$x)
into_pd <- (pd_edges$y == pd & pd_edges$ort_inferred == 2) |
  (pd_edges$x == pd & pd_edges$ort_inferred == -2)
pd_edges$direction <- ifelse(pd_edges$ort_inferred == 1, "not oriented",
                             ifelse(pd_edges$ort_inferred == 6, "hidden common cause",
                                    ifelse(into_pd, "towards PD", "from PD")))
pd_edges$at_60 <- ifelse(!pd_edges$neighbour %in% names(data_60), "species absent at 60%",
                         ifelse(pd_edges$pair %in% edges_60$pair, "yes", "no"))
pd_edges <- pd_edges[order(-pd_edges$info_shifted), ]
knitr::kable(data.frame(clean(pd_edges$neighbour), pd_edges$link_sign,
                        pd_edges$direction, signif(pd_edges$confidence, 2),
                        pd_edges$at_60),
             col.names = c("Linked to PD", "Sign", "Direction", "Confidence",
                           "Found again at 60%"), row.names = FALSE)

#' **How to read the arrows.** "Towards PD" does not prove a cause. The arrow from
#' sex relies on our own rule (nothing points to sex). For constipation, MIIC is
#' confident about the arrow head but not about the other end, so a hidden common
#' cause remains possible.

#' # Direct or indirect?
#'
#' This is what a network adds to a simple correlation. MIIC starts from the
#' variables that share information with PD, then removes a link when other
#' variables explain it. The summary keeps the names of these variables (`ai`).

#+ figure5, fig.width=8, fig.height=6
all_pd <- miic_40$summary[miic_40$summary$x == pd | miic_40$summary$y == pd, ]
all_pd$variable <- clean(ifelse(all_pd$x == pd, all_pd$y, all_pd$x))
# a removed link with info_shifted > 0 was cut by the confidence filter
status_levels <- c("Direct link kept", "Too weak: removed by the confidence filter",
                   "Explained by other variables")
all_pd$status <- factor(ifelse(all_pd$type == "P", status_levels[1],
                               ifelse(all_pd$info_shifted > 0, status_levels[2],
                                      status_levels[3])), levels = status_levels)
all_pd$note <- ifelse(all_pd$type == "P", "",
                      paste("via", gsub(",", " + ", clean(all_pd$ai))))

fig5 <- ggplot(all_pd, aes(info, reorder(variable, info), fill = status)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = note), hjust = 0, nudge_x = 0.4, size = 3, color = "grey30") +
  scale_fill_manual(values = c("firebrick", "#E3A6A1", "grey75")) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(title = "No species keeps a direct link with PD at 40%",
       subtitle = "'via': the variables that explain or weaken the link",
       x = "Information shared with PD, before looking at other variables",
       y = NULL, fill = NULL) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom", panel.grid.major.y = element_blank(),
        panel.grid.minor = element_blank(), plot.title.position = "plot")
fig5

#' ## The borderline links
#'
#' Some links were not explained, only judged too weak. Their confidence is not in
#' the summary, but it is very close to `exp(-info_shifted)`; we check this on the
#' links that were kept. A link below 0.05 would come back with a less strict filter.

#+ borderline
with(edges_40[edges_40$confidence > 0, ],
     stopifnot(max(abs(log(confidence) + info_shifted)) < 0.5))
borderline <- all_pd[all_pd$status == status_levels[2], ]
borderline$confidence <- exp(-borderline$info_shifted)
borderline <- borderline[order(borderline$confidence), ]
knitr::kable(data.frame(borderline$variable, round(borderline$confidence, 3),
                        ifelse(borderline$confidence < 0.05, "yes", "no")),
             col.names = c("Variable", "Estimated confidence", "Kept with 0.05"))

#' ## Going back to the data
#'
#' For the species explained by constipation alone, we compare the correlation with
#' PD (Spearman) in all subjects, then separately without and with constipation.

#+ check_constipation
via_constipation <- all_pd[all_pd$status == status_levels[3] &
                             all_pd$ai == "Constipation", ]
via_species <- setdiff(c(via_constipation$x, via_constipation$y), pd)
rho_pd <- function(rows, species) {
  round(cor(data_40[rows, species], data_40[rows, pd] == "PD",
            method = "spearman"), 2)
}
no_const <- data_40$Constipation == "N"
knitr::kable(data.frame(
  clean(via_species),
  sapply(via_species, function(s) rho_pd(rep(TRUE, nrow(data_40)), s)),
  sapply(via_species, function(s) rho_pd(no_const, s)),
  sapply(via_species, function(s) rho_pd(!no_const, s))),
  col.names = c("Species", "All subjects", "Without constipation", "With constipation"),
  row.names = FALSE)
cat("Controls with constipation:", sum(!no_const & data_40[[pd]] == "Control"), "\n")

#' The correlation gets weaker but does not reach zero. A removed link means that the
#' remaining signal is too small to be kept with 640 subjects, not that there is none.

#' # Tuning: 40% against 60%
#'
#' We compare only the variables present in both datasets.

#+ tuning
shared_vars <- names(data_60)
common_40 <- edges_40$pair[edges_40$x %in% shared_vars & edges_40$y %in% shared_vars]
both <- intersect(common_40, edges_60$pair)
knitr::kable(data.frame(
  c("Links at 40% (shared variables)", "Links at 60%", "Found in both"),
  c(length(common_40), nrow(edges_60), length(both))), col.names = c("", "Links"))
cat(round(100 * length(both) / length(common_40)), "% of the 40% links are found at 60%\n")

#' Why are there more links at 60%? We take the links seen only at 60% and look at
#' what removed them at 40%.

#+ only_60
only_60 <- setdiff(edges_60$pair, common_40)
s40 <- miic_40$summary
reason <- s40[match(only_60, pair_id(s40$x, s40$y)), ]
uses_dropped <- vapply(strsplit(ifelse(is.na(reason$ai), "", reason$ai), ","),
                       function(a) any(!a %in% shared_vars & a != ""), logical(1))
cat("Links seen only at 60%:", length(only_60),
    "| removed at 40% using a species that is absent at 60%:", sum(uses_dropped), "\n")

pd_60 <- edges_60[edges_60$x == pd | edges_60$y == pd, ]
cat("Linked to PD at 60%:",
    paste(clean(ifelse(pd_60$x == pd, pd_60$y, pd_60$x)), collapse = ", "), "\n")

#' ## Propagation, as in TD3
#'
#' In TD3 we switched on the propagation of arrows. The links stay the same, only
#' the number of arrows changes. We test it on the 60% data, which run faster.

#+ propagation
miic_60_prop <- run_miic(data_60, "Wallen_miic_60_prop.rds", propagation = TRUE)
edges_60_prop <- get_edges(miic_60_prop)
stopifnot(setequal(edges_60$pair, edges_60_prop$pair))
cat("Links with an arrow: without propagation", sum(edges_60$ort_inferred != 1),
    "| with propagation", sum(edges_60_prop$ort_inferred != 1), "\n")

#' # Conclusion
#'
#' * PD is directly linked to constipation, sex and stool type, at both thresholds.
#' * At 40%, no species keeps a direct link with PD. Most species links go through
#'   *Actinomyces oris* or constipation.
#' * At 60%, *Clostridium leptum* and *Blautia wexlerae* become direct neighbours of
#'   PD. *A. oris*, which weakened these links at 40%, is no longer in the data:
#'   removing a variable can create apparent direct links.
#' * *A. oris* and *B. wexlerae* are borderline: a 0.05 confidence threshold would
#'   keep them at 40%. They should be compared with PC and ARACNe.
#' * The data are observational: these links are not proof of cause and effect.

#' # Saving the links

#+ saving
export_edges <- function(edges, file) {
  flip <- edges$ort_inferred == -2
  out <- data.frame(
    from = ifelse(flip, edges$y, edges$x), to = ifelse(flip, edges$x, edges$y),
    sign = edges$link_sign,
    orientation = c("1" = "none", "2" = "directed", "-2" = "directed",
                    "6" = "bidirected")[as.character(edges$ort_inferred)],
    confidence = signif(edges$confidence, 3),
    in_both_thresholds = edges$pair %in% both)
  write.csv(out, file.path("../csv", file), row.names = FALSE)
}
export_edges(edges_40, "MIIC_edges_40.csv")
export_edges(edges_60, "MIIC_edges_60.csv")

#' # Session information

#+ versions
sessionInfo()
