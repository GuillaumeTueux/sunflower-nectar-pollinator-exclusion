# Floret volatile organic compounds (VOCs, SPME GC-MS).
# Blend composition (Bray-Curtis PERMANOVA and PCoA), per-compound treatment effects
# within each cultivar, and comparison of antimicrobial compounds between cultivars
# under no access.
# Produces Figure 5, Table S9 and Figure S6.
#
# Input files, semicolon-separated, in data/VOC/:
#   Data_VOC.csv      one row per compound: compound information (Metabolite_ID, Name,
#                     Retention_time, CAS, library match scores, retention indices...),
#                     then one column of peak areas per sample. Four compounds are
#                     literally named "NA" (not checked), so only empty cells are read
#                     as missing.
#   metadata_VOC.csv  one row per sample: Identifier, genotype (CEL, IDI, QC), rep and
#                     Treatment_modality (N-O: no access, O: continuous access,
#                     O-D: daytime access, O-N: nighttime access)

library(readr)
library(dplyr)
library(tidyr)
library(tibble)
library(emmeans)
library(ggplot2)
library(vegan)
library(pheatmap)
library(ragg)

dir.create("output", showWarnings = FALSE)


# --- Import data -----------------------------------------------------------------

voc <- read_delim("data/VOC/Data_VOC.csv", delim = ";", locale = locale(decimal_mark = "."),
                  na = "", col_types = cols(.default = "c"))

metadata <- read_delim("data/VOC/metadata_VOC.csv", delim = ";",
                       locale = locale(decimal_mark = "."))


# --- Peak area table ----------------------------------------------------------------
# One row per sample, one column per compound (VOC_ followed by Metabolite_ID).
# Quality-control samples are removed.

compound_info_cols <- c("Metabolite_ID", "Retention_time", "Name", "CAS", "Forward", "Reverse",
                        "Avg", "RI_expermental", "RI_literature", "Diff_RI", "mass",
                        "max_sample_name", "max_value")
sample_cols <- setdiff(names(voc), compound_info_cols)

areas <- voc %>%
  select(Metabolite_ID, all_of(sample_cols)) %>%
  mutate(across(all_of(sample_cols), as.numeric)) %>%
  column_to_rownames("Metabolite_ID") %>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column("Identifier")
colnames(areas)[-1] <- paste0("VOC_", colnames(areas)[-1])

data_all <- metadata %>%
  select(Identifier, genotype, rep, Treatment_modality) %>%
  mutate(Treatment_modality = gsub("-", "_", Treatment_modality)) %>%
  left_join(areas, by = "Identifier") %>%
  filter(genotype != "QC")


# --- Outlier check ------------------------------------------------------------------
# PCA (scaled) of log10(x + 1) peak areas of all compounds and samples. Visual
# inspection of this ordination identified one Celesto sample (series_57) as an outlier.

outlier <- "20260519_helex_inra_florets_series_57"

pca <- prcomp(log10(as.matrix(select(data_all, starts_with("VOC_"))) + 1), scale. = TRUE)
pca_scores <- data.frame(data_all[, c("Identifier", "genotype", "Treatment_modality")], pca$x[, 1:2])
pca_variance <- round(100 * summary(pca)$importance[2, 1:2], 1)

ggplot(pca_scores, aes(PC1, PC2, colour = genotype, shape = Treatment_modality)) +
  geom_point(size = 3, alpha = 0.85) +
  geom_text(data = filter(pca_scores, Identifier == outlier), aes(PC1, PC2, label = "series_57"),
            vjust = -1.3, colour = "black", fontface = "bold", inherit.aes = FALSE) +
  scale_colour_manual(values = c(CEL = "#D55E00", IDI = "#0072B2")) +
  labs(x = paste0("PC1 (", pca_variance[1], "%)"), y = paste0("PC2 (", pca_variance[2], "%)"),
       colour = "Genotype", shape = "Treatment") +
  theme_minimal(base_size = 13)


# --- Analysed data ------------------------------------------------------------------
# The outlier is removed. VOC_8339, a putative contaminant with an artefactual
# presence/absence pattern, is not analysed. A log10(x + 1) version of the table is
# used for the per-compound analyses.

data_raw <- data_all %>%
  filter(Identifier != outlier) %>%
  select(-VOC_8339)

voc_cols <- grep("^VOC_", names(data_raw), value = TRUE)

data_log <- data_raw %>%
  mutate(across(all_of(voc_cols), ~ log10(.x + 1)))

length(voc_cols)
table(data_log$genotype, data_log$Treatment_modality)

treatment_labels <- c(N_O = "No access", O = "Continuous access",
                      O_D = "Daytime access", O_N = "Nighttime access")
treatment_colours <- c("No access" = "#000000", "Continuous access" = "#CC79A7",
                       "Daytime access" = "#F5C400", "Nighttime access" = "#0072B2")


# --- Volatile blend composition -------------------------------------------------------
# Bray-Curtis dissimilarities on relative peak areas. The treatment effect is tested
# within each cultivar, then the cultivar effect on all samples (PERMANOVA, 9,999
# permutations), each with a test of homogeneity of dispersions (betadisper). The tests
# are run in this order after the seed, which reproduces the reported P-values.

relative <- decostand(as.matrix(data_raw[, voc_cols]), method = "total")
celesto <- data_raw$genotype == "CEL"
idillic <- data_raw$genotype == "IDI"

d_all <- vegdist(relative, method = "bray")
d_celesto <- vegdist(relative[celesto, ], method = "bray")
d_idillic <- vegdist(relative[idillic, ], method = "bray")

set.seed(64621)
permutest(betadisper(d_celesto, data_raw$Treatment_modality[celesto]), permutations = 9999)
adonis2(d_celesto ~ Treatment_modality, data = data_raw[celesto, ], permutations = 9999)
permutest(betadisper(d_idillic, data_raw$Treatment_modality[idillic]), permutations = 9999)
adonis2(d_idillic ~ Treatment_modality, data = data_raw[idillic, ], permutations = 9999)
permutest(betadisper(d_all, data_raw$genotype), permutations = 9999)
adonis2(d_all ~ genotype, data = data_raw, permutations = 9999)


# --- Figure 5 -------------------------------------------------------------------------
# PCoA of all samples on the Bray-Curtis dissimilarities, with the percentage of variance
# of the first two axes. Colour: access treatment; shape: cultivar. Ellipses: 95%
# (multivariate t) around the samples of each cultivar.

pcoa <- cmdscale(d_all, k = 2, eig = TRUE)
pcoa_variance <- round(100 * pcoa$eig[1:2] / sum(pcoa$eig[pcoa$eig > 0]), 1)
pcoa_variance

pcoa_points <- data.frame(PCo1 = pcoa$points[, 1], PCo2 = pcoa$points[, 2],
                          Cultivar = factor(data_raw$genotype, levels = c("CEL", "IDI"),
                                            labels = c("CELESTO", "IDILLIC")),
                          Treatment = factor(treatment_labels[data_raw$Treatment_modality],
                                             levels = treatment_labels))

figure_5 <- ggplot(pcoa_points, aes(PCo1, PCo2)) +
  stat_ellipse(aes(group = Cultivar), type = "t", level = 0.95, colour = "grey60", linewidth = 0.5) +
  geom_point(aes(colour = Treatment, shape = Cultivar), size = 5) +
  scale_colour_manual(values = treatment_colours) +
  scale_shape_manual(values = c(CELESTO = 16, IDILLIC = 17)) +
  guides(colour = guide_legend(order = 1), shape = guide_legend(order = 2)) +
  labs(x = paste0("PCo1 (", pcoa_variance[1], "%)"), y = paste0("PCo2 (", pcoa_variance[2], "%)")) +
  theme_bw(base_size = 35) +
  theme(legend.title = element_text(face = "bold"))
figure_5

ggsave("output/Figure_5.tiff", figure_5, width = 18, height = 8, units = "in", dpi = 300,
       device = agg_tiff, compression = "lzw", bg = "white")


# --- Per-compound treatment effect (Table S9) ------------------------------------------
# For each compound and cultivar, log10(x + 1) peak area is modelled against the four
# treatments (linear model, ANOVA). P-values are Benjamini-Hochberg adjusted across
# compounds within each cultivar. For compounds with q < 0.05, Sidak-adjusted pairwise
# comparisons between treatments are summarised as compact letter groupings. Estimated
# means (emmean) give the direction of the differences.

celesto_log <- filter(data_log, genotype == "CEL")
idillic_log <- filter(data_log, genotype == "IDI")

fit_models <- function(d) {
  lapply(setNames(voc_cols, voc_cols), function(v) lm(reformulate("Treatment_modality", v), data = d))
}
models_celesto <- fit_models(celesto_log)
models_idillic <- fit_models(idillic_log)

anova_table <- function(models, cultivar) {
  data.frame(Compound = names(models), Cultivar = cultivar,
             F = sapply(models, function(m) anova(m)["Treatment_modality", "F value"]),
             P = sapply(models, function(m) anova(m)["Treatment_modality", "Pr(>F)"])) %>%
    mutate(q = p.adjust(P, method = "BH"))
}
anova_celesto <- anova_table(models_celesto, "CELESTO")
anova_idillic <- anova_table(models_idillic, "IDILLIC")

sig_celesto <- anova_celesto$Compound[which(anova_celesto$q < 0.05)]
sig_idillic <- anova_idillic$Compound[which(anova_idillic$q < 0.05)]

sidak_letters <- function(models, compounds, cultivar) {
  bind_rows(lapply(compounds, function(v) {
    emm <- emmeans(models[[v]], ~ Treatment_modality)
    as.data.frame(multcomp::cld(emm, Letters = letters, adjust = "sidak", sort = FALSE)) %>%
      mutate(Compound = v, Cultivar = cultivar)
  }))
}
groups <- bind_rows(sidak_letters(models_celesto, sig_celesto, "CELESTO"),
                    sidak_letters(models_idillic, sig_idillic, "IDILLIC"))
groups %>% select(Compound, Cultivar, Treatment_modality, emmean, .group)

compound_names <- setNames(trimws(voc$Name), paste0("VOC_", voc$Metabolite_ID))

table_s9 <- groups %>%
  mutate(Modality = treatment_labels[as.character(Treatment_modality)],
         Group = trimws(.group)) %>%
  select(Compound, Cultivar, Modality, Group) %>%
  pivot_wider(names_from = Modality, values_from = Group) %>%
  left_join(bind_rows(anova_celesto, anova_idillic), by = c("Compound", "Cultivar")) %>%
  mutate(Annotation = unname(compound_names[Compound]),
         Annotation = ifelse(Annotation == "NA", "Not checked", Annotation),
         `Model F` = round(F, 2), `Model P` = signif(P, 3), `Model q` = signif(q, 3)) %>%
  select(Compound, Annotation, Cultivar, `No access`, `Continuous access`, `Daytime access`,
         `Nighttime access`, `Model F`, `Model P`, `Model q`) %>%
  arrange(Cultivar, Compound)
table_s9
write_excel_csv(table_s9, "output/Table_S9_VOC_compounds.csv")


# --- Figure S6 --------------------------------------------------------------------------
# Heatmaps of the significant compounds in each cultivar: row-scaled log10(x + 1) peak
# areas, samples ordered by treatment, compounds clustered by correlation distance.

plot_heatmap <- function(d, compounds, title, file) {
  d <- arrange(d, factor(Treatment_modality, levels = names(treatment_labels)), rep)
  mat <- t(as.matrix(d[, compounds]))
  colnames(mat) <- d$Identifier
  treatment <- data.frame(Treatment = factor(treatment_labels[d$Treatment_modality],
                                             levels = treatment_labels),
                          row.names = d$Identifier)
  pheatmap(mat, scale = "row", annotation_col = treatment,
           annotation_colors = list(Treatment = treatment_colours),
           show_rownames = TRUE, show_colnames = FALSE, cluster_cols = FALSE,
           clustering_distance_rows = "correlation", main = title,
           fontsize = 12, fontsize_row = 9, border_color = "black", filename = file,
           width = ncol(mat) * 0.22 + max(nchar(compounds)) / 11 + 2.8,
           height = max(4, 1.2 + length(compounds) * 0.22), res = 300)
}

plot_heatmap(celesto_log, sig_celesto, "CELESTO", "output/Figure_S6A.png")
plot_heatmap(idillic_log, sig_idillic, "IDILLIC", "output/Figure_S6B.png")


# --- Antimicrobial compounds under no access ---------------------------------------------
# Named compounds for which inhibition of bacteria or fungi was reported for the pure
# compound (list and references in the data repository) are compared between cultivars
# under no access: Wilcoxon rank-sum tests on log10(x + 1) peak areas, with
# Benjamini-Hochberg correction across the compounds. Fold change is the ratio of median
# peak areas, Idillic / Celesto.

antimicrobial <- tribble(
  ~Compound,  ~Name,                ~Reference,
  "VOC_8627", "(iso)spathulenol",   "Ulubelen et al. 1994",
  "VOC_342",  "dimethyl disulfide", "Tyagi et al. 2020",
  "VOC_4358", "alpha-terpineol",    "Carson & Riley 1995",
  "VOC_2130", "heptanoic acid",     "Lee et al. 2021",
  "VOC_6098", "dodecanal",          "Fujita et al. 2015"
)

no_access <- filter(data_log, Treatment_modality == "N_O")

antimicrobial_tests <- bind_rows(lapply(antimicrobial$Compound, function(v) {
  cel <- no_access[[v]][no_access$genotype == "CEL"]
  idi <- no_access[[v]][no_access$genotype == "IDI"]
  test <- wilcox.test(cel, idi, exact = TRUE)
  data.frame(Compound = v, n_Celesto = length(cel), n_Idillic = length(idi),
             fold_change = median(10^idi - 1) / median(10^cel - 1),
             W = unname(test$statistic), P = test$p.value)
})) %>%
  mutate(q = p.adjust(P, method = "BH")) %>%
  left_join(antimicrobial, by = "Compound")
antimicrobial_tests