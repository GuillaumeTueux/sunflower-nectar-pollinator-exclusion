# Nectar fungal communities (ITS).
# Filtering, alpha diversity (Hill numbers), community composition by cultivar,
# Metschnikowia detection and abundance, family composition, comparison of cultivars
# under no access, and visitor activity as a predictor of fungal diversity and
# composition.
# Produces Figure 4A, Figure 4B, Table S4, Figure S3, Figure S4 and Figure S5.
#
# Run first: Metschnikowia_tree_merge.R, then Merge_metschnikowia_otus.py (merged OTU
# table and taxonomy), and Pollinator_visits.R (visitor activity per plant).
#
# Input files:
#   output/otutable_merged.txt  read counts after merging of Metschnikowia OTUs, one row
#                               per OTU (OTU IDs in the first column), one column per sample
#   output/taxonomy_merged.tsv  OTU IDs and UNITE taxonomy (column Taxon)
#   output/plant_means.csv      visitor activity per plant (mean detections per photo)
#   data/ITS/metadata.txt       one row per sample (sample IDs in the first column), with
#                               columns PLANT_ID, genotype (SY_CELESTO, ES_IDILLIC) and
#                               modality (No_Visitors, All_Visitors, Day_Visitors,
#                               Night_Visitors; tem for sampling blanks)
# Sample IDs start with the trial code (24MO11: 2024, 25ZM05: 2025).

library(phyloseq)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(ggh4x)
library(ggtext)
library(patchwork)
library(vegan)
library(iNEXT)
library(emmeans)
library(pairwiseAdonis)

dir.create("output", showWarnings = FALSE)


# --- Import data -----------------------------------------------------------------------
# Only OTUs assigned to Fungi at the kingdom level are kept.

otu <- read.table("output/otutable_merged.txt", header = TRUE, sep = "\t", comment.char = "",
                  fileEncoding = "latin1", check.names = FALSE, row.names = 1)

taxonomy <- read.table("output/taxonomy_merged.tsv", header = TRUE, sep = "\t", quote = "",
                       comment.char = "", fill = TRUE, row.names = 1, check.names = FALSE) %>%
  separate(Taxon, into = c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"),
           sep = ";", fill = "right", extra = "drop") %>%
  mutate(across(Kingdom:Species, ~ sub("^.*__", "", .x))) %>%
  filter(Kingdom == "Fungi")

metadata <- read.table("data/ITS/metadata.txt", header = TRUE, sep = "\t",
                       stringsAsFactors = TRUE, row.names = 1)
metadata$Trial <- factor(substr(rownames(metadata), 1, 6))

physeq <- phyloseq(otu_table(as.matrix(otu), taxa_are_rows = TRUE),
                   tax_table(as.matrix(taxonomy)),
                   sample_data(metadata))


# --- Mock community --------------------------------------------------------------------
# Fungal OTUs recovered in the mock community samples, to compare with the yeasts of
# the ZymoBIOMICS standard. Mock samples are then removed.

mock_samples <- c("Mock_2023", "Mock_2024", "Mock_2025")
mock <- prune_samples(mock_samples, physeq)
mock <- prune_taxa(taxa_sums(mock) > 0, mock)
data.frame(tax_table(mock)[, c("Genus", "Species")], otu_table(mock))

physeq <- prune_samples(!sample_names(physeq) %in% mock_samples, physeq)


# --- Contaminant OTUs ------------------------------------------------------------------
# OTUs exceeding 5% of the reads in an extraction blank (water) are removed from the
# whole dataset. OTUs exceeding 5% of the reads in a sampling blank (modality "tem")
# are set to zero in the samples of the same trial only. Blanks are then removed.

contaminant_otus <- function(blank_reads) {
  blank_prop <- sweep(blank_reads, 2, colSums(blank_reads), "/")
  apply(blank_prop, 1, max, na.rm = TRUE) > 0.05
}

extraction_blanks <- c("Water_2024", "Water_2025")
reads <- as(otu_table(physeq), "matrix")
physeq <- prune_taxa(!contaminant_otus(reads[, extraction_blanks]), physeq)
physeq <- prune_samples(!sample_names(physeq) %in% extraction_blanks, physeq)

reads <- as(otu_table(physeq), "matrix")
trial <- sample_data(physeq)$Trial
sampling_blank <- tolower(sample_data(physeq)$modality) %in% "tem"
contaminants_2024 <- contaminant_otus(reads[, sampling_blank & trial == "24MO11", drop = FALSE])
contaminants_2025 <- contaminant_otus(reads[, sampling_blank & trial == "25ZM05", drop = FALSE])
reads[contaminants_2024, !sampling_blank & trial == "24MO11"] <- 0
reads[contaminants_2025, !sampling_blank & trial == "25ZM05"] <- 0
otu_table(physeq) <- otu_table(reads, taxa_are_rows = TRUE)
physeq <- prune_samples(!sampling_blank, physeq)


# --- Malasseziomycetes and low-abundance filters ---------------------------------------
# Malasseziomycetes OTUs (skin commensals) are removed. OTUs with fewer than 10 reads
# are removed, then samples with 1,000 reads or fewer and OTUs with fewer than 10 reads
# are removed in turn until both thresholds hold. This gives the final dataset: number
# of samples and OTUs, mean number of OTUs per sample and mean read depth.

physeq <- subset_taxa(physeq, is.na(Class) | Class != "Malasseziomycetes")
physeq <- prune_taxa(taxa_sums(physeq) >= 10, physeq)
repeat {
  size <- dim(otu_table(physeq))
  physeq <- prune_samples(sample_sums(physeq) > 1000, physeq)
  physeq <- prune_taxa(taxa_sums(physeq) >= 10, physeq)
  if (all(dim(otu_table(physeq)) == size)) break
}

physeq
mean(colSums(as(otu_table(physeq), "matrix") > 0))
mean(sample_sums(physeq))


# --- Alpha diversity (Hill numbers) ----------------------------------------------------
# Richness (q = 0), ENS1 (q = 1) and ENS2 (q = 2) estimated at 95% sample coverage with
# iNEXT, one estimate per sample and order q. They are added to the sample table, with
# richness square-root transformed and ENS1, ENS2 log-transformed for the models.

hill <- estimateD(as(otu_table(physeq), "matrix"), q = 0:2, datatype = "abundance",
                  base = "coverage", level = 0.95) %>%
  arrange(Assemblage, Order.q, desc(Method)) %>%
  group_by(Assemblage, Order.q) %>%
  slice(1) %>%
  ungroup() %>%
  pivot_wider(id_cols = Assemblage, names_from = Order.q, values_from = qD, names_prefix = "q") %>%
  select(SampleID = Assemblage, Richness_corr = q0, ENS1 = q1, ENS2 = q2)

samples <- data.frame(sample_data(physeq)) %>%
  rownames_to_column("SampleID") %>%
  left_join(hill, by = "SampleID") %>%
  mutate(modality = factor(modality, levels = c("All_Visitors", "Day_Visitors", "Night_Visitors", "No_Visitors")),
         genotype = factor(genotype),
         Trial = factor(Trial),
         Richness_sqrt = sqrt(Richness_corr),
         ENS1_log = log(ENS1),
         ENS2_log = log(ENS2))


# --- Treatment x cultivar ANOVA --------------------------------------------------------
# For each metric: ANOVA with treatment, cultivar, their interaction and trial year,
# normality (Shapiro-Wilk) and homogeneity of variance (Levene) of the residuals, then
# Tukey-adjusted contrasts between treatments within each cultivar and compact letters
# for Figure 4A.

aov_richness <- aov(Richness_sqrt ~ modality * genotype + Trial, data = samples)
summary(aov_richness)
shapiro.test(residuals(aov_richness))
car::leveneTest(residuals(aov_richness) ~ samples$modality)
emm_richness <- emmeans(aov_richness, ~ modality | genotype)
pairs(emm_richness, adjust = "tukey")
cld_richness <- multcomp::cld(emm_richness, adjust = "tukey", Letters = letters)

aov_ens1 <- aov(ENS1_log ~ modality * genotype + Trial, data = samples)
summary(aov_ens1)
shapiro.test(residuals(aov_ens1))
car::leveneTest(residuals(aov_ens1) ~ samples$modality)
emm_ens1 <- emmeans(aov_ens1, ~ modality | genotype)
pairs(emm_ens1, adjust = "tukey")
cld_ens1 <- multcomp::cld(emm_ens1, adjust = "tukey", Letters = letters)

aov_ens2 <- aov(ENS2_log ~ modality * genotype + Trial, data = samples)
summary(aov_ens2)
shapiro.test(residuals(aov_ens2))
car::leveneTest(residuals(aov_ens2) ~ samples$modality)
emm_ens2 <- emmeans(aov_ens2, ~ modality | genotype)
pairs(emm_ens2, adjust = "tukey")
cld_ens2 <- multcomp::cld(emm_ens2, adjust = "tukey", Letters = letters)


# --- Figure 4A -------------------------------------------------------------------------
# Hill numbers per sample by treatment and cultivar, with the Tukey letters. When all
# treatments of a panel share the same letter, "ns" is shown instead.

treatment_labels <- c(No_Visitors = "No access", All_Visitors = "Continuous access",
                      Day_Visitors = "Daytime access", Night_Visitors = "Nighttime access")
treatment_colours <- c("No access" = "#000000", "Continuous access" = "#CC79A7",
                       "Daytime access" = "#F5C400", "Nighttime access" = "#0072B2")
cultivar_labels <- c(SY_CELESTO = "CELESTO", ES_IDILLIC = "IDILLIC")
trial_labels <- c("24MO11" = "2024", "25ZM05" = "2025")
index_labels <- c(Richness_corr = "Richness (q=0)", ENS1 = "ENS1 (q=1)", ENS2 = "ENS2 (q=2)")

alpha_long <- samples %>%
  select(genotype, Trial, modality, Richness_corr, ENS1, ENS2) %>%
  pivot_longer(c(Richness_corr, ENS1, ENS2), names_to = "Index", values_to = "Diversity") %>%
  mutate(Index = factor(index_labels[Index], levels = index_labels),
         modality = factor(treatment_labels[as.character(modality)], levels = treatment_labels),
         genotype = factor(cultivar_labels[as.character(genotype)], levels = cultivar_labels),
         Trial = factor(trial_labels[as.character(Trial)], levels = trial_labels))

y_limits <- alpha_long %>%
  group_by(Index) %>%
  summarise(ymax = 1.2 * max(Diversity))
ymax_richness <- y_limits$ymax[y_limits$Index == "Richness (q=0)"]
ymax_ens1 <- y_limits$ymax[y_limits$Index == "ENS1 (q=1)"]
ymax_ens2 <- y_limits$ymax[y_limits$Index == "ENS2 (q=2)"]

letters_4a <- bind_rows(
  mutate(as.data.frame(cld_richness), Index = "Richness (q=0)"),
  mutate(as.data.frame(cld_ens1), Index = "ENS1 (q=1)"),
  mutate(as.data.frame(cld_ens2), Index = "ENS2 (q=2)")) %>%
  mutate(.group = trimws(.group),
         Index = factor(Index, levels = index_labels),
         modality = factor(treatment_labels[as.character(modality)], levels = treatment_labels),
         genotype = factor(cultivar_labels[as.character(genotype)], levels = cultivar_labels)) %>%
  left_join(alpha_long %>%
              group_by(Index, genotype, modality) %>%
              summarise(top = max(Diversity), .groups = "drop"),
            by = c("Index", "genotype", "modality")) %>%
  left_join(y_limits, by = "Index") %>%
  group_by(Index, genotype) %>%
  mutate(n_groups = n_distinct(.group)) %>%
  ungroup() %>%
  mutate(y = top + 0.10 * ymax)

ns_4a <- letters_4a %>%
  filter(n_groups == 1) %>%
  group_by(Index, genotype) %>%
  summarise(y = max(y), .groups = "drop")
letters_4a <- filter(letters_4a, n_groups > 1)

set.seed(64121)
figure_4a <- ggplot(alpha_long, aes(modality, Diversity, fill = modality)) +
  geom_boxplot(outlier.shape = NA, width = 0.68, alpha = 0.85, colour = "black", linewidth = 0.4) +
  geom_jitter(aes(shape = Trial), fill = "white", colour = "black", width = 0.16,
              size = 2.5, alpha = 0.9, stroke = 0.5) +
  geom_text(data = letters_4a, aes(modality, y, label = .group),
            inherit.aes = FALSE, size = 8, fontface = "bold") +
  geom_text(data = ns_4a, aes(2.5, y, label = "ns"),
            inherit.aes = FALSE, size = 8, fontface = "italic") +
  facet_grid2(genotype ~ Index, scales = "free_y", independent = "y") +
  facetted_pos_scales(y = list(
    Index == "Richness (q=0)" ~ scale_y_continuous(limits = c(0, ymax_richness), expand = expansion(mult = c(0, 0))),
    Index == "ENS1 (q=1)" ~ scale_y_continuous(limits = c(0, ymax_ens1), expand = expansion(mult = c(0, 0))),
    Index == "ENS2 (q=2)" ~ scale_y_continuous(limits = c(0, ymax_ens2), expand = expansion(mult = c(0, 0)))
  )) +
  scale_fill_manual(values = treatment_colours, guide = "none") +
  scale_shape_manual(values = c("2024" = 21, "2025" = 24), name = "Trial") +
  coord_cartesian(clip = "off") +
  labs(x = NULL, y = "Fungal alpha diversity") +
  theme_bw(base_size = 35) +
  theme(axis.text.x = element_text(size = 16, angle = 45, hjust = 1, vjust = 1),
        axis.text.y = element_text(size = 30),
        strip.text.x = element_markdown(size = 26, face = "bold"),
        strip.text.y = element_text(size = 26, face = "bold"),
        strip.background = element_rect(fill = "grey90"),
        strip.clip = "off",
        panel.border = element_rect(colour = "black", linewidth = 0.8),
        axis.line = element_line(linewidth = 0.7),
        axis.ticks = element_line(linewidth = 0.7),
        plot.margin = margin(t = 4, r = 4, b = 15, l = 4, unit = "mm"),
        panel.spacing.x = unit(15, "mm"),
        panel.spacing.y = unit(8, "mm"))
figure_4a


# --- Distance matrices -----------------------------------------------------------------
# Bray-Curtis on relative abundances and Jaccard on presence/absence, for a set of
# samples given by their IDs. Computed here within each cultivar.

counts <- t(as(otu_table(physeq), "matrix"))
bray_curtis <- function(ids) vegdist(counts[ids, ] / rowSums(counts[ids, ]), method = "bray")
jaccard <- function(ids) vegdist(counts[ids, ], method = "jaccard", binary = TRUE)

celesto <- filter(samples, genotype == "SY_CELESTO")
idillic <- filter(samples, genotype == "ES_IDILLIC")
bray_celesto <- bray_curtis(celesto$SampleID)
jaccard_celesto <- jaccard(celesto$SampleID)
bray_idillic <- bray_curtis(idillic$SampleID)
jaccard_idillic <- jaccard(idillic$SampleID)


# --- Community composition by cultivar (Table S4) --------------------------------------
# Within each cultivar and metric: homogeneity of dispersion between treatments
# (betadisper, 9,999 permutations), then PERMANOVA with treatment and trial year
# (marginal tests, 99,999 permutations). The tests are run in this order after a
# single seed, as for the manuscript, so that the permutation P-values are reproduced.

set.seed(64121)
dispersion_bray_idillic <- permutest(betadisper(bray_idillic, idillic$modality), permutations = 9999)
dispersion_jaccard_idillic <- permutest(betadisper(jaccard_idillic, idillic$modality), permutations = 9999)
dispersion_bray_celesto <- permutest(betadisper(bray_celesto, celesto$modality), permutations = 9999)
dispersion_jaccard_celesto <- permutest(betadisper(jaccard_celesto, celesto$modality), permutations = 9999)
permanova_bray_idillic <- adonis2(bray_idillic ~ modality + Trial, data = idillic, permutations = 99999, by = "margin")
permanova_jaccard_idillic <- adonis2(jaccard_idillic ~ modality + Trial, data = idillic, permutations = 99999, by = "margin")
permanova_bray_celesto <- adonis2(bray_celesto ~ modality + Trial, data = celesto, permutations = 99999, by = "margin")
permanova_jaccard_celesto <- adonis2(jaccard_celesto ~ modality + Trial, data = celesto, permutations = 99999, by = "margin")

table_s4_row <- function(cultivar, distance, permanova, dispersion) {
  data.frame(Cultivar = cultivar, Distance = distance,
             Treatment_R2 = permanova["modality", "R2"],
             Treatment_F = permanova["modality", "F"],
             Treatment_P = permanova["modality", "Pr(>F)"],
             Treatment_betadisper_P = dispersion$tab["Groups", "Pr(>F)"],
             Trial_R2 = permanova["Trial", "R2"],
             Trial_F = permanova["Trial", "F"],
             Trial_P = permanova["Trial", "Pr(>F)"],
             Residual_df = permanova["Residual", "Df"])
}

table_s4 <- rbind(
  table_s4_row("IDILLIC", "Bray-Curtis", permanova_bray_idillic, dispersion_bray_idillic),
  table_s4_row("IDILLIC", "Jaccard", permanova_jaccard_idillic, dispersion_jaccard_idillic),
  table_s4_row("CELESTO", "Bray-Curtis", permanova_bray_celesto, dispersion_bray_celesto),
  table_s4_row("CELESTO", "Jaccard", permanova_jaccard_celesto, dispersion_jaccard_celesto))
table_s4
write.csv(table_s4, "output/Table_S4_ITS_permanova.csv", row.names = FALSE)


# --- Pairwise PERMANOVA between treatments ---------------------------------------------
# Within each cultivar and metric, PERMANOVA for each of the six pairs of treatments
# (9,999 permutations, trial year not included), with Benjamini-Hochberg correction
# across the six pairs. The seed is set before each set of six tests.

pairwise_permanova <- function(d, data, cultivar, metric) {
  set.seed(64121)
  res <- pairwise.adonis2(d ~ modality, data = data, permutations = 9999)
  res$parent_call <- NULL
  p <- sapply(res, function(x) x$`Pr(>F)`[1])
  data.frame(Cultivar = cultivar, Metric = metric, Comparison = names(p),
             p = round(p, 4), q = round(p.adjust(p, method = "BH"), 4), row.names = NULL)
}

rbind(
  pairwise_permanova(bray_celesto, celesto, "CELESTO", "Bray-Curtis"),
  pairwise_permanova(jaccard_celesto, celesto, "CELESTO", "Jaccard"),
  pairwise_permanova(bray_idillic, idillic, "IDILLIC", "Bray-Curtis"),
  pairwise_permanova(jaccard_idillic, idillic, "IDILLIC", "Jaccard"))


# --- Figure S3 -------------------------------------------------------------------------
# PCoA of each distance matrix, cultivars in rows and metrics in columns, with 95%
# ellipses per treatment.

plot_pcoa <- function(d, data, title, subtitle) {
  pcoa <- ape::pcoa(d)
  eig <- pcoa$values$Eigenvalues
  variance <- round(100 * eig[eig > 0] / sum(eig[eig > 0]), 1)
  points <- data.frame(PC1 = pcoa$vectors[, 1], PC2 = pcoa$vectors[, 2],
                       modality = factor(treatment_labels[as.character(data$modality)], levels = treatment_labels),
                       Trial = factor(trial_labels[as.character(data$Trial)], levels = trial_labels))
  ggplot(points, aes(PC1, PC2, colour = modality)) +
    stat_ellipse(level = 0.95, linewidth = 0.6, linetype = "dashed", show.legend = FALSE) +
    geom_point(aes(shape = Trial, fill = modality), size = 4, alpha = 0.85, stroke = 0.5) +
    scale_colour_manual(values = treatment_colours, guide = "none") +
    scale_fill_manual(values = treatment_colours, name = "Treatment",
                      guide = guide_legend(override.aes = list(shape = 21, size = 5, stroke = 0.5))) +
    scale_shape_manual(values = c("2024" = 21, "2025" = 24), name = "Trial") +
    labs(title = title, subtitle = subtitle,
         x = paste0("PC1 (", variance[1], "%)"), y = paste0("PC2 (", variance[2], "%)")) +
    theme_bw(base_size = 35) +
    theme(plot.title = element_text(size = 36, face = "bold", hjust = 0.5),
          plot.subtitle = element_text(size = 24, hjust = 0.5, colour = "grey40", face = "italic"),
          axis.title = element_text(size = 30),
          axis.text = element_text(size = 28),
          panel.border = element_rect(colour = "black", linewidth = 0.8),
          axis.line = element_line(linewidth = 0.7),
          axis.ticks = element_line(linewidth = 0.7),
          plot.margin = unit(rep(4, 4), "mm"),
          legend.text = element_text(size = 24),
          legend.title = element_text(size = 26))
}

figure_s3 <- (plot_pcoa(bray_celesto, celesto, "CELESTO", "Bray-Curtis") |
                plot_pcoa(jaccard_celesto, celesto, NULL, "Jaccard")) /
  (plot_pcoa(bray_idillic, idillic, "IDILLIC", "Bray-Curtis") |
     plot_pcoa(jaccard_idillic, idillic, NULL, "Jaccard")) +
  plot_layout(guides = "collect") &
  theme(legend.position = "right")
ggsave("output/Figure_S3.png", figure_s3, width = 15, height = 14, dpi = 300, bg = "white")


# --- Metschnikowia ---------------------------------------------------------------------
# Share of the reads of each sample assigned to Metschnikowia OTUs. Per cultivar and
# treatment: detection frequency (share > 0) and mean relative abundance over all
# samples, with its standard error.

relative <- transform_sample_counts(physeq, function(x) x / sum(x))
metschnikowia_share <- sample_sums(subset_taxa(relative, Genus == "Metschnikowia"))

metschnikowia <- samples %>%
  mutate(prop = metschnikowia_share[SampleID],
         genotype = factor(cultivar_labels[as.character(genotype)], levels = cultivar_labels),
         modality = factor(treatment_labels[as.character(modality)], levels = treatment_labels)) %>%
  select(SampleID, genotype, modality, prop)

metschnikowia_summary <- metschnikowia %>%
  group_by(genotype, modality) %>%
  summarise(n_samples = n(),
            n_detected = sum(prop > 0),
            detection_pct = 100 * n_detected / n_samples,
            abundance_pct = 100 * mean(prop),
            se_pct = 100 * sd(prop) / sqrt(n_samples),
            .groups = "drop")
metschnikowia_summary


# --- Figure 4B -------------------------------------------------------------------------
# Detection frequency and mean relative abundance (+/- SE, with per-sample values) of
# Metschnikowia by treatment and cultivar.

label_detection <- "*Metschnikowia* detection frequency (%)"
label_abundance <- "*Metschnikowia* relative abundance (%)"

bars_4b <- bind_rows(
  transmute(metschnikowia_summary, genotype, modality, metric = label_detection, value = detection_pct, se = NA),
  transmute(metschnikowia_summary, genotype, modality, metric = label_abundance, value = abundance_pct, se = se_pct)) %>%
  mutate(metric = factor(metric, levels = c(label_detection, label_abundance)))

points_4b <- metschnikowia %>%
  mutate(value = 100 * prop,
         metric = factor(label_abundance, levels = c(label_detection, label_abundance)))

set.seed(64121)
figure_4b <- ggplot(bars_4b, aes(modality, value, fill = modality)) +
  geom_col(width = 0.72, colour = "black", linewidth = 0.4) +
  geom_errorbar(data = filter(bars_4b, metric == label_abundance),
                aes(ymin = pmax(value - se, 0), ymax = value + se), width = 0.18, linewidth = 0.8) +
  geom_point(data = points_4b, aes(modality, value), position = position_jitter(width = 0.12),
             size = 2.2, shape = 21, fill = "white", colour = "black", stroke = 0.5, inherit.aes = FALSE) +
  facet_grid(genotype ~ metric) +
  scale_fill_manual(values = treatment_colours, guide = "none") +
  scale_y_continuous(limits = c(-2, 100), expand = expansion(mult = c(0, 0.05)),
                     breaks = c(0, 25, 50, 75, 100)) +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = 35) +
  theme(axis.text.x = element_text(size = 16, angle = 45, hjust = 1, vjust = 1),
        axis.text.y = element_text(size = 30),
        strip.text.x = element_markdown(size = 26, face = "bold"),
        strip.text.y = element_text(size = 26, face = "bold"),
        strip.background = element_rect(fill = "grey90"),
        strip.clip = "off",
        panel.border = element_rect(colour = "black", linewidth = 0.8),
        axis.line = element_line(linewidth = 0.7),
        axis.ticks = element_line(linewidth = 0.7),
        plot.margin = margin(t = 4, r = 4, b = 15, l = 4, unit = "mm"),
        panel.spacing.x = unit(30, "mm"),
        panel.spacing.y = unit(8, "mm"))
figure_4b


# --- Figure S4 -------------------------------------------------------------------------
# OTUs grouped by family. Mean relative abundance per cultivar and treatment of the 15
# families with the highest summed relative abundance over all samples. Other families
# are pooled as "Other", and OTUs without family assignment shown as "Unassigned".

family <- tax_glom(physeq, taxrank = "Family", NArm = FALSE)
family <- transform_sample_counts(family, function(x) x / sum(x))
family_name <- as.character(tax_table(family)[, "Family"])
family_name[is.na(family_name) | family_name == ""] <- "Unassigned"
family_name <- gsub("_", " ", gsub("_fam_Incertae_sedis", " (unclassified)", family_name))

family_long <- data.frame(Family = family_name, as(otu_table(family), "matrix"), check.names = FALSE) %>%
  pivot_longer(-Family, names_to = "SampleID", values_to = "prop") %>%
  left_join(select(samples, SampleID, genotype, modality), by = "SampleID")

top_families <- family_long %>%
  group_by(Family) %>%
  summarise(total = sum(prop)) %>%
  arrange(desc(total)) %>%
  slice_head(n = 15) %>%
  pull(Family)

family_summary <- family_long %>%
  mutate(Family = ifelse(Family %in% top_families, Family, "Other")) %>%
  group_by(SampleID, genotype, modality, Family) %>%
  summarise(prop = sum(prop), .groups = "drop") %>%
  group_by(genotype, modality, Family) %>%
  summarise(mean_pct = 100 * mean(prop), .groups = "drop") %>%
  mutate(modality = factor(treatment_labels[as.character(modality)], levels = treatment_labels),
         genotype = factor(cultivar_labels[as.character(genotype)], levels = cultivar_labels),
         Family = factor(Family, levels = rev(c(top_families, "Other"))))

family_colours <- setNames(c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2",
                             "#D55E00", "#CC79A7", "#44AA99", "#882255", "#117733",
                             "#DDCC77", "#332288", "#AA4499", "#88CCEE", "#661100"),
                           top_families)
family_colours[["Unassigned"]] <- "#7B2D8B"
family_colours[["Other"]] <- "grey80"

figure_s4 <- ggplot(family_summary, aes(modality, mean_pct, fill = Family)) +
  geom_col(colour = NA, width = 0.8) +
  facet_wrap(~ genotype, nrow = 1) +
  scale_fill_manual(values = family_colours, name = "Family",
                    guide = guide_legend(ncol = 1, reverse = TRUE, override.aes = list(colour = NA))) +
  labs(x = NULL, y = "Mean relative abundance (%)") +
  theme_bw(base_size = 22) +
  theme(axis.title.y = element_text(size = 20),
        axis.text.x = element_text(size = 18, angle = 25, hjust = 1),
        axis.text.y = element_text(size = 18),
        strip.text = element_text(size = 22, face = "bold"),
        panel.border = element_rect(colour = "black", linewidth = 0.8),
        axis.line = element_line(linewidth = 0.7),
        axis.ticks = element_line(linewidth = 0.7),
        plot.margin = unit(rep(4, 4), "mm"),
        legend.text = element_text(size = 18),
        legend.title = element_text(size = 20),
        legend.key.size = unit(6, "mm"))
figure_s4


# --- Cultivars under no access ---------------------------------------------------------
# No-access samples only. Hill numbers: ANOVA with cultivar and trial year (sequential,
# then type II sums of squares), with the residual checks. Composition: PERMANOVA with
# cultivar and trial year (marginal tests, 99,999 permutations) and dispersion between
# cultivars, for each metric, each test after the seed. Metschnikowia: detection
# compared with Fisher's exact test, and mean relative abundance in the samples where
# it was detected.

no_access <- filter(samples, modality == "No_Visitors")

aov_richness_no_access <- aov(Richness_sqrt ~ genotype + Trial, data = no_access)
summary(aov_richness_no_access)
car::Anova(aov_richness_no_access, type = 2)
shapiro.test(residuals(aov_richness_no_access))
car::leveneTest(residuals(aov_richness_no_access) ~ no_access$genotype)

aov_ens1_no_access <- aov(ENS1_log ~ genotype + Trial, data = no_access)
summary(aov_ens1_no_access)
car::Anova(aov_ens1_no_access, type = 2)
shapiro.test(residuals(aov_ens1_no_access))
car::leveneTest(residuals(aov_ens1_no_access) ~ no_access$genotype)

aov_ens2_no_access <- aov(ENS2_log ~ genotype + Trial, data = no_access)
summary(aov_ens2_no_access)
car::Anova(aov_ens2_no_access, type = 2)
shapiro.test(residuals(aov_ens2_no_access))
car::leveneTest(residuals(aov_ens2_no_access) ~ no_access$genotype)

bray_no_access <- bray_curtis(no_access$SampleID)
jaccard_no_access <- jaccard(no_access$SampleID)

set.seed(64121)
adonis2(bray_no_access ~ genotype + Trial, data = no_access, permutations = 99999, by = "margin")
set.seed(64121)
permutest(betadisper(bray_no_access, no_access$genotype), permutations = 9999)
set.seed(64121)
adonis2(jaccard_no_access ~ genotype + Trial, data = no_access, permutations = 99999, by = "margin")
set.seed(64121)
permutest(betadisper(jaccard_no_access, no_access$genotype), permutations = 9999)

metschnikowia_no_access <- filter(metschnikowia, modality == "No access")
table(metschnikowia_no_access$genotype, metschnikowia_no_access$prop > 0)
fisher.test(table(metschnikowia_no_access$genotype, metschnikowia_no_access$prop > 0))
metschnikowia_no_access %>%
  filter(prop > 0) %>%
  group_by(genotype) %>%
  summarise(n_detected = n(), mean_pct = 100 * mean(prop))


# --- Visitor activity ------------------------------------------------------------------
# Plants under visitor access with camera data. Diurnal activity (non-Bombus bees +
# bumblebees) is analysed with daytime- and continuous-access plants, nocturnal
# activity (moths) with nighttime- and continuous-access plants, separately by
# cultivar. Number of samples per cultivar and treatment.

camera <- read.csv("output/plant_means.csv")

samples_camera <- samples %>%
  left_join(select(camera, PLANT_ID, mean_bee, mean_bumblebee, mean_moth), by = "PLANT_ID") %>%
  filter(modality != "No_Visitors", !is.na(mean_bee)) %>%
  mutate(mean_day = mean_bee + mean_bumblebee)
count(samples_camera, genotype, modality)

day_celesto <- droplevels(filter(samples_camera, genotype == "SY_CELESTO", modality %in% c("All_Visitors", "Day_Visitors")))
day_idillic <- droplevels(filter(samples_camera, genotype == "ES_IDILLIC", modality %in% c("All_Visitors", "Day_Visitors")))
night_celesto <- droplevels(filter(samples_camera, genotype == "SY_CELESTO", modality %in% c("All_Visitors", "Night_Visitors")))
night_idillic <- droplevels(filter(samples_camera, genotype == "ES_IDILLIC", modality %in% c("All_Visitors", "Night_Visitors")))


# --- Visitor activity and alpha diversity ----------------------------------------------
# Linear models of each transformed Hill number on treatment, visitor activity and
# trial year. The activity effect is read on its row: F(1, residual df) = t^2.

summary(lm(Richness_sqrt ~ modality + mean_day + Trial, data = day_celesto))
summary(lm(ENS1_log ~ modality + mean_day + Trial, data = day_celesto))
summary(lm(ENS2_log ~ modality + mean_day + Trial, data = day_celesto))

summary(lm(Richness_sqrt ~ modality + mean_day + Trial, data = day_idillic))
summary(lm(ENS1_log ~ modality + mean_day + Trial, data = day_idillic))
summary(lm(ENS2_log ~ modality + mean_day + Trial, data = day_idillic))

summary(lm(Richness_sqrt ~ modality + mean_moth + Trial, data = night_celesto))
summary(lm(ENS1_log ~ modality + mean_moth + Trial, data = night_celesto))
summary(lm(ENS2_log ~ modality + mean_moth + Trial, data = night_celesto))

summary(lm(Richness_sqrt ~ modality + mean_moth + Trial, data = night_idillic))
summary(lm(ENS1_log ~ modality + mean_moth + Trial, data = night_idillic))
summary(lm(ENS2_log ~ modality + mean_moth + Trial, data = night_idillic))


# --- Figure S5 -------------------------------------------------------------------------
# Hill numbers (untransformed) against visitor activity, per cultivar. Each line is
# the activity slope of a linear model with treatment and trial year, drawn through
# the mean of the data over the observed activity range. This is the model prediction
# averaged over the observed treatments and trial years.

metric_labels <- c(Richness_corr = "Richness", ENS1 = "ENS1", ENS2 = "ENS2")

activity_lines <- function(data, activity) {
  x <- range(data[[activity]])
  bind_rows(lapply(names(metric_labels), function(metric) {
    fit <- lm(reformulate(c("modality", "Trial", activity), metric), data = data)
    data.frame(genotype = as.character(data$genotype[1]), metric = metric, x = x,
               y = mean(data[[metric]]) + coef(fit)[[activity]] * (x - mean(data[[activity]])))
  }))
}

plot_activity <- function(data_celesto, data_idillic, activity, x_label) {
  lines <- bind_rows(activity_lines(data_celesto, activity), activity_lines(data_idillic, activity)) %>%
    mutate(genotype = factor(cultivar_labels[genotype], levels = cultivar_labels),
           metric = factor(metric_labels[metric], levels = metric_labels))
  points <- bind_rows(data_celesto, data_idillic) %>%
    pivot_longer(names(metric_labels), names_to = "metric", values_to = "y") %>%
    mutate(x = .data[[activity]],
           genotype = factor(cultivar_labels[as.character(genotype)], levels = cultivar_labels),
           metric = factor(metric_labels[metric], levels = metric_labels))
  ggplot(lines, aes(x, y)) +
    geom_line(colour = "black", linewidth = 1.5) +
    geom_point(data = points, colour = "black", size = 2) +
    facet_grid2(genotype ~ metric, scales = "free", independent = "y") +
    labs(x = x_label, y = "Fungal alpha diversity") +
    theme_bw(base_size = 35) +
    theme(axis.title = element_text(size = 36),
          axis.title.x = element_markdown(size = 36),
          axis.text.y = element_text(size = 25),
          strip.text = element_text(size = 32, face = "bold"),
          panel.border = element_rect(colour = "black", linewidth = 0.8, fill = NA),
          axis.line = element_line(linewidth = 0.7),
          axis.ticks = element_line(linewidth = 0.7),
          plot.margin = margin(4, 4, 4, 4, unit = "mm"))
}

figure_s5a <- plot_activity(day_celesto, day_idillic, "mean_day",
                            "Non-*Bombus* bee and bumblebee activity (detections/photo)")
figure_s5a
figure_s5b <- plot_activity(night_celesto, night_idillic, "mean_moth",
                            "Moth activity (detections/photo)")
figure_s5b


# --- Visitor activity and community composition ----------------------------------------
# PERMANOVA of each distance matrix on visitor activity, treatment and trial year
# (marginal tests, 99,999 permutations, seed set before each test). Activity effect
# only.

activity_permanova <- function(data, activity) {
  bray <- bray_curtis(data$SampleID)
  jacc <- jaccard(data$SampleID)
  set.seed(64121)
  res_bray <- adonis2(as.formula(paste("bray ~", activity, "+ modality + Trial")),
                      data = data, permutations = 99999, by = "margin")
  set.seed(64121)
  res_jacc <- adonis2(as.formula(paste("jacc ~", activity, "+ modality + Trial")),
                      data = data, permutations = 99999, by = "margin")
  data.frame(Metric = c("Bray-Curtis", "Jaccard"),
             R2 = c(res_bray[activity, "R2"], res_jacc[activity, "R2"]),
             F = c(res_bray[activity, "F"], res_jacc[activity, "F"]),
             Residual_df = c(res_bray["Residual", "Df"], res_jacc["Residual", "Df"]),
             P = c(res_bray[activity, "Pr(>F)"], res_jacc[activity, "Pr(>F)"]))
}

activity_permanova(day_celesto, "mean_day")
activity_permanova(day_idillic, "mean_day")
activity_permanova(night_celesto, "mean_moth")
activity_permanova(night_idillic, "mean_moth")