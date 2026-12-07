# Phylogeny-informed merging of Metschnikowia OTUs.
# The merging threshold is calibrated on the tree from the M. reukaufii reference
# sequences, then OTU clades below this threshold are merged into single features.
# Produces Figure S1 and the merge map used by Merge_metschnikowia_otus.py.
#
# Input file, in data/metschnikowia/:
#   FastTree_GTR_gamma.tree  FastTree2 (GTR + gamma) tree of the 184 Metschnikowia OTU
#                            sequences (SHA1 hash labels) and the 169 UNITE reference
#                            sequences of Metschnikowia, Clavispora and Kodamaea

library(ape)
library(phytools)
library(dplyr)
library(ggplot2)
library(ggtree)
library(ggtreeExtra)
library(ggnewscale)

dir.create("output", showWarnings = FALSE)


# --- Import and root the tree --------------------------------------------------------
# The byte-order mark and the taxonomy suffixes of the reference labels are removed
# before reading. The tree is rooted at the midpoint.

tree_text <- paste(readLines("data/metschnikowia/FastTree_GTR_gamma.tree"), collapse = "")
tree_text <- sub("^\xEF\xBB\xBF", "", tree_text)
tree_text <- gsub("\\|", "_", tree_text)
tree_text <- gsub("_k__Fungi[^:,)]+", "", tree_text)
tree <- midpoint.root(read.tree(text = trimws(tree_text)))


# --- Tips, clades and distances ------------------------------------------------------
# OTU tips are SHA1 hashes; the other tips are references, whose species name is the
# first two words of the label. For each node: the tips it contains. Patristic
# distances between all tips.

otu_tips <- grep("^[0-9a-f]{40}$", tree$tip.label, value = TRUE)
ref_tips <- setdiff(tree$tip.label, otu_tips)
ref_species <- setNames(sub("^([A-Z][a-z]+_[a-z]+)_.*", "\\1", ref_tips), ref_tips)
length(otu_tips)
length(ref_tips)

nodes <- (Ntip(tree) + 1):(Ntip(tree) + Nnode(tree))
clade_tips <- setNames(lapply(nodes, function(n) extract.clade(tree, n)$tip.label), nodes)
clade_otus <- lapply(clade_tips, intersect, otu_tips)

dist_mat <- cophenetic.phylo(tree)

named_species <- function(tips) {
  species <- unique(ref_species[names(ref_species) %in% tips])
  species[!grepl("_sp$", species)]
}


# --- Merging threshold ---------------------------------------------------------------
# Starting from the smallest clade containing all M. reukaufii references, the clade is
# expanded node by node toward the root until it includes a reference of another named
# species. The threshold is the maximum patristic distance between OTUs of the clade
# just before that point, plus a negligible epsilon.

reukaufii_node <- getMRCA(tree, names(ref_species)[ref_species == "Metschnikowia_reukaufii"])
path_to_root <- rev(nodepath(tree, Ntip(tree) + 1, reukaufii_node))

threshold <- NA
previous_max <- NA
for (n in path_to_root) {
  tips <- clade_tips[[as.character(n)]]
  if (length(setdiff(named_species(tips), "Metschnikowia_reukaufii")) > 0) {
    threshold <- previous_max + 1e-9
    break
  }
  otus <- clade_otus[[as.character(n)]]
  previous_max <- if (length(otus) >= 2) max(dist_mat[otus, otus]) else NA
}
threshold


# --- Merge groups ------------------------------------------------------------------------
# Clades of two or more OTUs whose maximum pairwise distance is below the threshold are
# candidates. Starting with the largest, a clade is kept if none of its OTUs is already in
# a kept clade. Each kept clade becomes one OTU, named after its first OTU; the other
# OTUs stay as they are.

candidates <- data.frame(node = nodes, n_otus = lengths(clade_otus))
candidates <- filter(candidates, n_otus >= 2)
candidates$max_dist <- sapply(as.character(candidates$node),
                              function(n) max(dist_mat[clade_otus[[n]], clade_otus[[n]]]))
candidates <- candidates %>%
  filter(max_dist < threshold) %>%
  arrange(desc(n_otus))

groups <- list()
for (n in as.character(candidates$node)) {
  if (!any(clade_otus[[n]] %in% unlist(groups))) groups[[length(groups) + 1]] <- clade_otus[[n]]
}

merge_table <- bind_rows(
  bind_rows(lapply(seq_along(groups), function(i) {
    data.frame(otu_original = groups[[i]], otu_merged = groups[[i]][1], group_id = i)
  })),
  data.frame(otu_original = setdiff(otu_tips, unlist(groups)),
             otu_merged = setdiff(otu_tips, unlist(groups)), group_id = NA)
)

length(groups)
length(unique(merge_table$otu_merged))

write.table(select(merge_table, feature_id = otu_original, merged_id = otu_merged),
            "output/metschnikowia_merge_map.tsv", sep = "\t", row.names = FALSE, quote = FALSE)


# --- Reference species of each group ------------------------------------------------------
# Named reference species within the smallest clade containing all OTUs of the group or,
# when there is none, the reference species at the smallest mean patristic distance from
# the group's OTUs (if below the threshold).

group_species <- sapply(groups, function(otus) {
  refs <- intersect(extract.clade(tree, getMRCA(tree, otus))$tip.label, ref_tips)
  if (length(refs) > 0) {
    species <- named_species(refs)
    if (length(species) > 0) paste(species, collapse = " / ") else "no_named_ref"
  } else {
    mean_dist <- colMeans(dist_mat[otus, ref_tips, drop = FALSE])
    if (min(mean_dist) < threshold) ref_species[[names(which.min(mean_dist))]] else "no_ref"
  }
})
group_species


# --- Figure S1 -------------------------------------------------------------------------
# Circular cladogram. Outer ring: merge group of each OTU (one colour per group, labelled
# with its reference species), unmerged OTUs in grey, references in black. Species names
# are shown for reference tips only.

tip_type <- data.frame(label = tree$tip.label) %>%
  left_join(select(merge_table, label = otu_original, group_id), by = "label") %>%
  mutate(species = group_species[group_id],
         species = case_when(
           grepl("pulcherrima|fructicola|kunwiensis|picachoensis|leonuri|sinensis|rubicola|citriensis|chrysoperlae|pimensis|_sp$", species) ~ "Metschnikowia pulcherrima complex",
           grepl("chrysomelidarum|rancensis|vanudenii", species) ~ "Metschnikowia spp. (unresolved clade)",
           TRUE ~ gsub("_", " ", species)),
         type = case_when(label %in% ref_tips ~ "reference",
                          !is.na(group_id) ~ paste0("Cluster ", group_id, " \u2014 ", species),
                          TRUE ~ "singleton"),
         display = ifelse(label %in% ref_tips,
                          gsub("_", " ", sub("^([A-Z][a-z]+_[a-z]+).*", "\\1", label)), ""))

cluster_levels <- unique(tip_type$type[!is.na(tip_type$group_id)])
cluster_levels <- cluster_levels[order(as.integer(sub("Cluster ([0-9]+).*", "\\1", cluster_levels)))]
tip_type$type <- factor(tip_type$type, levels = c(cluster_levels, "singleton", "reference"))

cluster_colours <- c("#E41A1C", "#377EB8", "#4DAF4A", "#FF7F00", "#984EA3",
                     "#A65628", "#F781BF", "#00CED1", "#FFD700", "#1B9E77")
type_colours <- c(setNames(cluster_colours[seq_along(cluster_levels)], cluster_levels),
                  singleton = "grey80", reference = "#1a1a1a")

figure_s1 <- ggtree(tree, layout = "circular", branch.length = "none",
                    linewidth = 0.2, color = "grey40") %<+% tip_type +
  new_scale_fill() +
  geom_fruit(geom = geom_tile, mapping = aes(y = label, fill = type), width = 1.5, offset = 0.02) +
  scale_fill_manual(values = type_colours, name = "Assigned species", na.value = "grey90",
                    guide = guide_legend(override.aes = list(size = 10),
                                         title.theme = element_text(size = 28, face = "bold"),
                                         label.theme = element_text(size = 25, face = "italic"))) +
  geom_tiplab(aes(label = display), size = 4.5, offset = 1.75, hjust = 0,
              fontface = "italic", color = "grey30") +
  theme(legend.position = "right", legend.key.size = unit(1, "cm"))

ggsave("output/Figure_S1.tiff", figure_s1, width = 30, height = 30, units = "in", compression = "lzw")