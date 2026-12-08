# Merging of Metschnikowia OTUs in the fungal (ITS) feature table.
# The OTUs of each merge group (merge map from Metschnikowia_tree_merge.R) are renamed
# after the group's representative OTU and their read counts are summed. The taxonomy
# is then restricted to the remaining OTUs.
# Produces the feature table and taxonomy read by Its_microbiome_analysis.R.
#
# Input files:
#   output/metschnikowia_merge_map.tsv  written by Metschnikowia_tree_merge.R
#                                       (columns feature_id and merged_id)
#   data/ITS/otutable.txt               QIIME 2 feature table exported as text
#                                       (one comment line, then OTUs x samples)
#   data/ITS/taxonomy.tsv               QIIME 2 taxonomy (Feature ID, Taxon, Confidence)

import pandas as pd


# --- Import data -------------------------------------------------------------------

merge_map = pd.read_csv("output/metschnikowia_merge_map.tsv", sep="\t")
otu_table = pd.read_csv("data/ITS/otutable.txt", sep="\t", skiprows=1, index_col=0)
taxonomy = pd.read_csv("data/ITS/taxonomy.tsv", sep="\t")


# --- Merged feature table ------------------------------------------------------------
# Metschnikowia OTUs take the name of their merge group; the other OTUs keep their
# name. Read counts are summed per name.

merged_id = dict(zip(merge_map["feature_id"], merge_map["merged_id"]))
otu_table.index = otu_table.index.map(lambda otu: merged_id.get(otu, otu))
otu_table_merged = otu_table.groupby(otu_table.index).sum()
otu_table_merged.to_csv("output/otutable_merged.txt", sep="\t")


# --- Taxonomy of the remaining OTUs ---------------------------------------------------

taxonomy_merged = taxonomy[taxonomy.iloc[:, 0].isin(otu_table_merged.index)]
taxonomy_merged.to_csv("output/taxonomy_merged.tsv", sep="\t", index=False)