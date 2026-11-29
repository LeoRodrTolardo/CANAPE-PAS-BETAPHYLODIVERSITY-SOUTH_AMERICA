# =====================================================================
# Partitioning phylogenetic beta diversity among endemism centers
# βsor (total) = βsim (turnover) + βsne (nestedness)
# Baselga (2010); Leprieur et al. (2012); betapart package
# βratio = βsim / βsor (Dobrovolski et al., 2012)
# =====================================================================
# Place the three input files in the same folder as this script and,
# in RStudio, use: Session > Set Working Directory > To Source File Location
# Then run the whole script (Ctrl + Shift + Enter).
# =====================================================================

# ---- 0. Input files (edit the names if needed) -----------------------
tree_file   <- "3167_Neotrop_Freshwater_Fish_spp_time_tree.tre"
pa_file     <- "TESTE_PRESABS_TOTAL.csv"
canape_file <- "canape_novo_cem_mil_projecoes.csv"

# ---- 1. Packages -----------------------------------------------------
packages <- c("ape", "betapart", "dplyr", "tidyr", "ggplot2")
missing_pkgs <- packages[!packages %in% installed.packages()[, "Package"]]
if (length(missing_pkgs)) install.packages(missing_pkgs)
suppressPackageStartupMessages(invisible(lapply(packages, library, character.only = TRUE)))

# ---- 2. Phylogeny ----------------------------------------------------
# The tree file is in NEXUS format: use read.nexus(), not read.tree()
tree <- read.nexus(tree_file)
if (inherits(tree, "multiPhylo")) tree <- tree[[1]]

# Remove the family prefix from tip labels:
# "Cichlidae_Geophagus_pellegrini" -> "Geophagus_pellegrini"
tree$tip.label <- sub("^[^_]+_", "", trimws(tree$tip.label))
stopifnot(!any(duplicated(tree$tip.label)))
cat("Tree:", Ntip(tree), "species | ultrametric:", is.ultrametric(tree),
    "| rooted:", is.rooted(tree), "| binary:", is.binary(tree), "\n")

# ---- 3. CANAPE: endemism centers -------------------------------------
canape <- read.csv(canape_file, colClasses = c(HYBAS_ID = "character"))
print(table(canape$endem_type, useNA = "ifany"))

centers <- canape %>%
  filter(endem_type %in% c("neo", "paleo", "mixed", "super")) %>%
  transmute(center = HYBAS_ID,
            category = factor(endem_type,
                              levels = c("paleo", "neo", "mixed", "super"),
                              labels = c("Paleo", "Neo", "Mixed", "Super")))
cat("Endemism centers:", nrow(centers), "\n")

# ---- 4. Presence-absence matrix --------------------------------------
pa <- read.csv(pa_file, colClasses = c(HYBAS_ID = "character"),
               na.strings = c("Nan", "NaN", "NA", ""), check.names = FALSE)
rownames(pa) <- pa$HYBAS_ID
pa <- as.matrix(pa[, -1])
colnames(pa) <- gsub(" ", "_", trimws(colnames(pa)))

# Keep only the sub-basins classified as endemism centers
not_found <- setdiff(centers$center, rownames(pa))
if (length(not_found)) stop("Centers missing from the matrix: ", paste(not_found, collapse = ", "))
pa <- pa[centers$center, , drop = FALSE]
if (anyNA(pa)) stop("Missing values (NaN) found in the rows of endemism centers.")
pa[pa > 0] <- 1

# Remove species absent from all centers
pa <- pa[, colSums(pa) > 0, drop = FALSE]

# ---- 5. Match matrix and phylogeny -----------------------------------
not_in_tree <- setdiff(colnames(pa), tree$tip.label)
cat("Species occurring in centers:", ncol(pa),
    "| absent from the tree (excluded):", length(not_in_tree), "\n")
write.csv(data.frame(species = not_in_tree), "species_not_in_tree.csv", row.names = FALSE)

shared <- intersect(colnames(pa), tree$tip.label)
pa     <- pa[, shared, drop = FALSE]
tree   <- keep.tip(tree, shared)
cat("Analysis with", nrow(pa), "centers and", ncol(pa), "species\n")

# The root of this tree is a trichotomy (three branches from the same node),
# so R treats it as "unrooted", and betapart requires a rooted tree.
# multi2di() resolves the trichotomy with a zero-length branch
# (no phylogenetic diversity values are changed) and would also resolve
# any other polytomies.
set.seed(123)
if (!is.rooted(tree) || !is.binary(tree)) tree <- multi2di(tree, random = TRUE)
stopifnot(is.rooted(tree), is.binary(tree))

# ---- 6. Partitioning phylogenetic beta diversity ---------------------
res <- phylo.beta.pair(pa, tree, index.family = "sorensen")

# ---- 7. Pairwise table -----------------------------------------------
dist_to_long <- function(d, name) {
  m   <- as.matrix(d)
  idx <- which(upper.tri(m), arr.ind = TRUE)
  out <- data.frame(center1 = rownames(m)[idx[, 1]],
                    center2 = colnames(m)[idx[, 2]],
                    value   = m[idx])
  names(out)[3] <- name
  out
}

pairs <- dist_to_long(res$phylo.beta.sim, "beta_sim") %>%
  left_join(dist_to_long(res$phylo.beta.sne, "beta_sne"), by = c("center1", "center2")) %>%
  left_join(dist_to_long(res$phylo.beta.sor, "beta_sor"), by = c("center1", "center2")) %>%
  mutate(beta_ratio = ifelse(beta_sor > 0, beta_sim / beta_sor, NA)) %>%
  left_join(rename(centers, center1 = center, category1 = category), by = "center1") %>%
  left_join(rename(centers, center2 = center, category2 = category), by = "center2")
write.csv(pairs, "phylo_beta_pairs.csv", row.names = FALSE)

# ---- 8. Mean values per center ---------------------------------------
pairs_both <- bind_rows(
  pairs %>% select(center = center1, beta_sim, beta_sne, beta_sor),
  pairs %>% select(center = center2, beta_sim, beta_sne, beta_sor)
)

by_center <- pairs_both %>%
  group_by(center) %>%
  summarise(across(c(beta_sim, beta_sne, beta_sor), mean), .groups = "drop") %>%
  mutate(beta_ratio       = beta_sim / beta_sor,
         dominant_process = ifelse(beta_ratio > 0.5, "Turnover", "Nestedness")) %>%
  left_join(centers, by = "center") %>%
  mutate(richness = rowSums(pa)[center]) %>%
  relocate(category, richness, .after = center) %>%
  arrange(category, desc(beta_sor))
write.csv(by_center, "phylo_beta_by_center.csv", row.names = FALSE)

# ---- 9. Summary by endemism type (table for the manuscript) ----------
fmt <- function(x) sprintf("%.2f (%.2f-%.2f)", mean(x), min(x), max(x))
by_category <- by_center %>%
  group_by(category) %>%
  summarise(n              = n(),
            beta_sim       = fmt(beta_sim),
            beta_sne       = fmt(beta_sne),
            beta_sor       = fmt(beta_sor),
            beta_ratio_pct = sprintf("%.1f", 100 * mean(beta_ratio)),
            .groups = "drop")
overall <- by_center %>%
  summarise(category = "All centers", n = n(),
            beta_sim = fmt(beta_sim), beta_sne = fmt(beta_sne), beta_sor = fmt(beta_sor),
            beta_ratio_pct = sprintf("%.1f", 100 * mean(beta_ratio)))
by_category <- bind_rows(mutate(by_category, category = as.character(category)), overall)
write.csv(by_category, "phylo_beta_by_category.csv", row.names = FALSE)
print(as.data.frame(by_category))

# ---- 10. Statistical tests -------------------------------------------
cat("\nKruskal-Wallis tests among endemism types:\n")
for (v in c("beta_sor", "beta_sim", "beta_sne", "beta_ratio")) {
  kw <- kruskal.test(by_center[[v]] ~ by_center$category)
  cat(sprintf("  %-10s chi2 = %6.2f, df = %d, p = %.4f\n",
              v, kw$statistic, kw$parameter, kw$p.value))
}

cat("\nSpearman correlations with species richness:\n")
for (v in c("beta_sor", "beta_sim", "beta_sne", "beta_ratio")) {
  sp <- cor.test(by_center$richness, by_center[[v]], method = "spearman", exact = FALSE)
  cat(sprintf("  %-10s rho = %5.2f, p = %.4f\n", v, sp$estimate, sp$p.value))
}

# ---- 11. Figures -----------------------------------------------------
# (a) Proportion of turnover by endemism type
p_box <- ggplot(by_center, aes(x = category, y = beta_ratio)) +
  geom_boxplot(fill = "grey85", outlier.shape = NA, width = 0.6) +
  geom_jitter(width = 0.12, size = 1.8, alpha = 0.7) +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey40") +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = NULL, y = expression("Proportion of turnover (" * beta[sim] / beta[sor] * ")")) +
  theme_classic(base_size = 12)
ggsave("fig_beta_ratio_by_category.png", p_box, width = 5, height = 4.5, dpi = 300)

# (b) Turnover and nestedness components per center (stacked bars)
plot_data <- by_center %>%
  select(center, category, Turnover = beta_sim, Nestedness = beta_sne) %>%
  pivot_longer(c(Turnover, Nestedness), names_to = "component", values_to = "value") %>%
  mutate(component = factor(component, levels = c("Nestedness", "Turnover")))

p_bar <- ggplot(plot_data, aes(x = reorder(center, value, sum), y = value, fill = component)) +
  geom_col(width = 0.8) +
  coord_flip() +
  facet_grid(category ~ ., scales = "free_y", space = "free_y") +
  scale_fill_manual(values = c(Turnover = "#2b6cb0", Nestedness = "#dd8452")) +
  labs(x = "Sub-basin (HYBAS_ID)", y = expression("Mean phylogenetic " * beta[sor]), fill = NULL) +
  theme_classic(base_size = 9) +
  theme(legend.position = "top", strip.text.y = element_text(angle = 0))
ggsave("fig_components_by_center.png", p_bar, width = 6, height = 14, dpi = 300)

cat("\nDone. Output files written to the working directory:\n",
    "phylo_beta_pairs.csv, phylo_beta_by_center.csv, phylo_beta_by_category.csv,\n",
    "fig_beta_ratio_by_category.png, fig_components_by_center.png,\n",
    "species_not_in_tree.csv\n")
