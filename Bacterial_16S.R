# Nectar bacterial communities (16S rRNA gene).
# Filtering, bacterial detection (>= 1,000 bacterial reads), Fisher's exact tests
# between access treatments and genus composition of detected samples.
# Produces Figure 3A, Figure 3B and Table S7.
#
# Input files, exported from QIIME 2, in data/16S/:
#   otutable.txt  read counts, one row per OTU (OTU IDs in the first column),
#                 one column per sample
#   taxonomy.tsv  OTU IDs and SILVA 138 taxonomy (column Taxon)
#   metadata.txt  one row per sample (sample IDs in the first column), with
#                 columns genotype (CELESTO, IDILLIC) and modality (No_Visitors,
#                 All_Visitors, Day_Visitors, Night_Visitors)
# Sample IDs start with the trial code (24MO11: 2024, 25ZM05: 2025).

library(phyloseq)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(ggtext)
library(patchwork)
library(grid)
library(ragg)

dir.create("output", showWarnings = FALSE)


# --- Import data -----------------------------------------------------------------
# Only OTUs assigned to Bacteria at the kingdom level are kept.

otu <- read.table("data/16S/otutable.txt", header = TRUE, sep = "\t",
                  fileEncoding = "latin1", check.names = FALSE, row.names = 1)

taxonomy <- read.table("data/16S/taxonomy.tsv", header = TRUE, sep = "\t", quote = "",
                       comment.char = "", fill = TRUE, row.names = 1, check.names = FALSE) %>%
  separate(Taxon, into = c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"),
           sep = ";", fill = "right", extra = "drop") %>%
  mutate(across(Kingdom:Species, ~ sub("^.*__", "", .x))) %>%
  filter(Kingdom == "Bacteria")

metadata <- read.table("data/16S/metadata.txt", header = TRUE, sep = "\t",
                       stringsAsFactors = TRUE, row.names = 1)
metadata$Trial <- factor(substr(rownames(metadata), 1, 6))

physeq <- phyloseq(otu_table(as.matrix(otu), taxa_are_rows = TRUE),
                   tax_table(as.matrix(taxonomy)),
                   sample_data(metadata))


# --- Control samples and mock community ------------------------------------------
# Control samples: mock communities, extraction blanks (water) and sampling blanks.
# OTUs recovered in the mock community samples are listed, to compare with the
# expected species. Mock samples are then removed.

mock_samples <- c("Mock_2023", "Mock_2024", "Mock_2025")
extraction_blanks <- c("Water_2024", "Water_2025", "Water_2025_2")
sampling_blanks <- c("24MO11_T1", "24MO11_T2", "25ZM05_T1", "25ZM05_T2")

mock <- prune_samples(mock_samples, physeq)
mock <- prune_taxa(taxa_sums(mock) > 0, mock)
data.frame(tax_table(mock)[, c("Genus", "Species")], otu_table(mock))

physeq <- prune_samples(!sample_names(physeq) %in% mock_samples, physeq)


# --- Plastid and mitochondrial OTUs ------------------------------------------------
# Chloroplast and mitochondrial OTUs are amplified from plant DNA and are removed.
# Before removal, in nectar samples: chloroplast OTUs ranked by reads (the most
# abundant one is the chloroplast OTU of Table S8), share of chloroplast reads per
# sample, and number of samples where they exceed half of the reads.

nectar <- prune_samples(!sample_names(physeq) %in% c(extraction_blanks, sampling_blanks), physeq)
chloroplasts <- subset_taxa(nectar, Order %in% "Chloroplast")
head(sort(taxa_sums(chloroplasts), decreasing = TRUE))

chloroplast_share <- sample_sums(chloroplasts) / sample_sums(nectar)
summary(chloroplast_share)
table(chloroplast_share > 0.5)

physeq <- subset_taxa(physeq, !(Order %in% "Chloroplast" | Family %in% "Mitochondria"))


# --- Contaminant OTUs --------------------------------------------------------------
# OTUs exceeding 5% of the bacterial reads in at least one extraction blank
# (water) or sampling blank are removed. Blanks are then set aside.

blank_reads <- as(otu_table(physeq), "matrix")[, c(extraction_blanks, sampling_blanks)]
blank_prop <- sweep(blank_reads, 2, colSums(blank_reads), "/")
contaminants <- rownames(blank_prop)[apply(blank_prop, 1, max, na.rm = TRUE) > 0.05]
physeq <- prune_taxa(!taxa_names(physeq) %in% contaminants, physeq)

blanks <- prune_samples(c(extraction_blanks, sampling_blanks), physeq)
physeq <- prune_samples(!sample_names(physeq) %in% c(extraction_blanks, sampling_blanks), physeq)


# --- Low-abundance OTUs ------------------------------------------------------------
# OTUs with fewer than 10 reads in total are removed. This gives the final dataset.

physeq <- prune_taxa(taxa_sums(physeq) >= 10, physeq)
physeq


# --- Bacterial reads left in the blanks ----------------------------------------------
# Reads of the final OTUs in each extraction and sampling blank.

sample_sums(prune_taxa(taxa_names(physeq), blanks))


# --- Bacterial detection -------------------------------------------------------------
# Bacterial reads and share of Acinetobacter reads per sample. A sample is
# considered to carry a detectable bacterial community with >= 1,000 bacterial reads.

otu_matrix <- as(otu_table(physeq), "matrix")
tax <- as.data.frame(tax_table(physeq))[rownames(otu_matrix), ]
acinetobacter_otus <- rownames(tax)[tax$Genus %in% "Acinetobacter"]

samples <- data.frame(sample_data(physeq)) %>%
  rownames_to_column("SampleID") %>%
  mutate(
    bacterial_reads = colSums(otu_matrix)[SampleID],
    acinetobacter_pct = 100 * colSums(otu_matrix[acinetobacter_otus, , drop = FALSE])[SampleID] / bacterial_reads,
    detected = bacterial_reads >= 1000,
    genotype = factor(genotype, levels = c("CELESTO", "IDILLIC"), labels = c("Celesto", "Idillic")),
    modality = factor(modality,
                      levels = c("No_Visitors", "All_Visitors", "Day_Visitors", "Night_Visitors"),
                      labels = c("No access", "Continuous access", "Daytime access", "Nighttime access"))
  )

detection <- samples %>%
  group_by(genotype, modality) %>%
  summarise(n_total = n(), n_detected = sum(detected), .groups = "drop") %>%
  mutate(pct_detected = 100 * n_detected / n_total)
detection

samples %>%
  filter(detected) %>%
  count(genotype, modality, Trial)


# --- Fisher's exact tests (Table S7) ----------------------------------------------------
# Detection frequency is compared between the four access treatments within each
# cultivar (global test), then between pairs of treatments with Benjamini-Hochberg
# correction across the six pairs.

celesto <- filter(samples, genotype == "Celesto")
idillic <- filter(samples, genotype == "Idillic")

fisher.test(table(celesto$modality, celesto$detected))
fisher.test(table(idillic$modality, idillic$detected))

pairwise_fisher <- function(d) {
  pairs <- combn(levels(d$modality), 2)
  p <- apply(pairs, 2, function(x) {
    d_pair <- droplevels(filter(d, modality %in% x))
    fisher.test(table(d_pair$modality, factor(d_pair$detected, levels = c(FALSE, TRUE))))$p.value
  })
  data.frame(contrast = paste(pairs[1, ], "vs", pairs[2, ]), p = p, q_BH = p.adjust(p, "BH"))
}

table_s7 <- rbind(data.frame(genotype = "Celesto", pairwise_fisher(celesto)),
                  data.frame(genotype = "Idillic", pairwise_fisher(idillic)))
table_s7
write.csv(table_s7, "output/Table_S7_bacterial_detection.csv", row.names = FALSE)


# --- Figure 3A -----------------------------------------------------------------------
# Percentage of samples with >= 1,000 bacterial reads, per cultivar and treatment.

theme_figure <- theme_bw(base_size = 35) +
  theme(axis.title = element_text(size = 36),
        axis.text.x = element_text(size = 26),
        axis.text.y = element_text(size = 34),
        legend.title = element_text(size = 35),
        legend.text = element_text(size = 34),
        strip.text = element_text(size = 36, face = "bold"),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.8),
        panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line(linewidth = 0.7),
        axis.ticks = element_line(linewidth = 0.7),
        plot.margin = margin(4, 4, 4, 4, "mm"))

treatment_colours <- c("No access" = "#000000", "Continuous access" = "#CC79A7",
                       "Daytime access" = "#F5C400", "Nighttime access" = "#0072B2")

figure_3a <- ggplot(detection, aes(modality, pct_detected, fill = modality)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = paste0(n_detected, "/", n_total)), vjust = -0.4, size = 10) +
  facet_grid(. ~ genotype) +
  scale_x_discrete(labels = function(x) sub(" ", "\n", x)) +
  scale_fill_manual(values = treatment_colours, guide = "none") +
  scale_y_continuous(limits = c(0, 115), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  labs(x = NULL, y = "Samples with \u2265 1,000\nbacterial reads (%)") +
  theme_figure
figure_3a

ggsave("output/Figure_3A.tiff", figure_3a, width = 20, height = 9, units = "in", dpi = 300,
       device = agg_tiff, compression = "lzw", bg = "white")


# --- Acinetobacter -------------------------------------------------------------------
# Share of all bacterial reads assigned to Acinetobacter, and reads per Acinetobacter OTU.

100 * sum(otu_matrix[acinetobacter_otus, ]) / sum(otu_matrix)
sort(rowSums(otu_matrix[acinetobacter_otus, , drop = FALSE]), decreasing = TRUE)


# --- Genus composition of detected samples ------------------------------------------------
# Reads are summed per genus in each detected sample and expressed as a percentage
# of its bacterial reads. OTUs without a genus, or with an uncultured or unassigned
# genus, are pooled as "Not assigned". The most abundant genus of each sample is listed.

genus <- ifelse(is.na(tax$Genus) | tax$Genus == "" |
                  grepl("^uncultured|^unassigned", tax$Genus, ignore.case = TRUE),
                "Not assigned", tax$Genus)

genus_long <- as.data.frame(rowsum(otu_matrix, group = genus)) %>%
  rownames_to_column("Taxon") %>%
  pivot_longer(-Taxon, names_to = "SampleID", values_to = "reads") %>%
  left_join(samples, by = "SampleID") %>%
  filter(detected) %>%
  mutate(p = 100 * reads / bacterial_reads)

genus_long %>%
  group_by(genotype, modality, SampleID) %>%
  slice_max(p, n = 1, with_ties = FALSE) %>%
  select(genotype, modality, SampleID, Taxon, p) %>%
  print(n = Inf)


# --- Figure 3B ----------------------------------------------------------------------
# One bar per detected sample. Within each cultivar, genera reaching >= 10% of the
# bacterial reads in at least one sample are shown; the others are pooled as
# "Other genera (<10%)". Samples are ordered by decreasing share of Acinetobacter.
# Genus colours are fixed across cultivars; genera without a set colour take the
# Polychrome 36 palette, without its first two greys. In the legend, genus names are
# in italics, except SILVA clades without a formal name (e.g. Subgroup_7, KD4-96).

named <- genus_long %>%
  filter(Taxon != "Not assigned") %>%
  group_by(genotype, Taxon) %>%
  summarise(max_p = max(p), .groups = "drop") %>%
  filter(max_p >= 10) %>%
  arrange(genotype, desc(max_p))
named_celesto <- named$Taxon[named$genotype == "Celesto"]
named_idillic <- named$Taxon[named$genotype == "Idillic"]

genus_colours <- c(Acinetobacter = "#D55E00", Rosenbergiella = "#009E73", Enterococcus = "#56B4E9",
                   Stenotrophomonas = "#E69F00", Arsenophonus = "#CC79A7", Bacillus = "#0072B2",
                   Cutibacterium = "#882255", Aridibacter = "#8C564B", Lactobacillus = "#AA3377")
new_genera <- setdiff(unique(c(named_celesto, named_idillic)), names(genus_colours))
polychrome <- unname(palette.colors(36, "Polychrome 36"))[-(1:2)]
genus_colours <- c(genus_colours, setNames(polychrome[seq_along(new_genera)], new_genera),
                   "Other genera (<10%)" = "grey55", "Not assigned" = "grey92")

italic_genus <- function(x) {
  x <- gsub("_", " ", x)
  case_when(x %in% c("Other genera (<10%)", "Not assigned") ~ x,
            grepl("^Candidatus ", x) ~ sub("^Candidatus ", "*Candidatus* ", x),
            grepl("^Subgroup|^[A-Z0-9]{1,4}-", x) ~ x,
            TRUE ~ paste0("*", x, "*"))
}

plot_composition <- function(cultivar, named_genera) {
  fill_levels <- c(named_genera, "Other genera (<10%)", "Not assigned")
  sample_order <- samples %>%
    filter(genotype == cultivar, detected) %>%
    arrange(modality, desc(acinetobacter_pct)) %>%
    pull(SampleID)
  
  d <- genus_long %>%
    filter(genotype == cultivar) %>%
    mutate(Taxon = ifelse(Taxon %in% c(named_genera, "Not assigned"), Taxon, "Other genera (<10%)")) %>%
    group_by(modality, SampleID, Taxon) %>%
    summarise(p = sum(p), .groups = "drop") %>%
    mutate(Taxon = factor(Taxon, levels = fill_levels),
           SampleID = factor(SampleID, levels = sample_order))
  
  ggplot(d, aes(SampleID, p, fill = Taxon)) +
    geom_col(width = 0.9, colour = "black", linewidth = 0.25, position = position_stack(reverse = TRUE)) +
    facet_grid(. ~ modality, scales = "free_x", space = "free_x") +
    scale_x_discrete(expand = c(0, 0.6)) +
    scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25), expand = c(0, 0)) +
    scale_fill_manual(values = genus_colours[fill_levels],
                      labels = setNames(italic_genus(fill_levels), fill_levels),
                      name = NULL, drop = FALSE) +
    labs(title = cultivar, x = NULL, y = NULL) +
    theme_figure +
    theme(legend.text = element_markdown(size = 24),
          legend.key.size = unit(0.8, "cm"),
          plot.title = element_text(size = 30, face = "bold", hjust = 0.5),
          axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 16),
          axis.text.y = element_text(size = 24),
          strip.text = element_text(size = 20, face = "bold"),
          panel.spacing.x = unit(3, "mm"))
}

y_title <- wrap_elements(full = textGrob("Relative abundance\n(% of bacterial reads)", rot = 90,
                                         gp = gpar(fontsize = 36, lineheight = 0.95)))

figure_3b <- (y_title | (plot_composition("Celesto", named_celesto) /
                           plot_composition("Idillic", named_idillic))) +
  plot_layout(widths = c(1.5, 30), guides = "keep")
figure_3b

ggsave("output/Figure_3B.tiff", figure_3b, width = 26, height = 16, units = "in", dpi = 300,
       device = agg_tiff, compression = "lzw", bg = "white")