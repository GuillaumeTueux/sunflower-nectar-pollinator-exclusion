# Analysis code for: "Sunflower cultivars differ in their nectar microbiome responses to diurnal and nocturnal visitor access"

Tueux G., Mumm R., Cankar K., Jacquemot M.-P., Renard O., Langlade N.B., Carlier A.

Two sunflower cultivars (Celesto, Idillic) contrasting in nectar volume and sugar
composition were grown over two field seasons (2024, 2025). Plants received one of
four 24-h visitor access treatments: no access, continuous access, daytime access or
nighttime access. Nectar fungal (ITS) and bacterial (16S) communities, culturable
microbial load, visitor activity (camera traps) and floret volatiles were measured.

## Data

- Raw 16S and ITS reads: ENA study [PRJEB121466](https://www.ebi.ac.uk/ena/browser/view/PRJEB121466)
- Nectar traits and sugar composition, camera-trap detections, culturability scores,
  floret volatiles and the *Metschnikowia* ITS sequences used for OTU merging:
  Recherche Data Gouv, [doi:10.57745/LGKSOT](https://doi.org/10.57745/LGKSOT)

The 16S and ITS feature tables and taxonomy are not deposited: they are produced from
the ENA reads with the read-processing pipeline. The *Metschnikowia* tree is built from
the deposited FASTA file. Both steps are described under "Upstream steps".

The scripts are run from the repository root and read their input files from `data/`,
organised as below. These are the files used for the analyses: the deposited files can differ in name and column names. The content of each file is described in the header of the script
that reads it. Tables and some figures are written to `output/` (created by the
scripts); the other figures are displayed in R.

```
data/
  16S/            otutable.txt, taxonomy.tsv, metadata.txt
  ITS/            otutable.txt, taxonomy.tsv, metadata.txt
  metschnikowia/  FastTree_GTR_gamma.tree
  visits/         results_predpolli_V092025.csv, metadata2024.xlsx, metadata2025.xlsx
  nectar_traits/  Nectar_volume.tsv, Data_Comp.xlsx
  culturability/  Data_isolates.csv
  VOC/            Data_VOC.csv, metadata_VOC.csv
```

## Scripts

| Script | Content | Figures and tables |
|---|---|---|
| `Nectar_traits.R` | Nectar volume, sugar mass, sugar concentration and sugar composition | Figure 1B |
| `Pollinator_visits.R` | Visitor activity per plant from camera-trap detections, day and night windows | Figure 2, Table S2 (camera columns) |
| `Bacterial_16S.R` | 16S filtering, bacterial detection and Fisher's exact tests, genus composition | Figure 3A, 3B, Table S7 |
| `Metschnikowia_tree_merge.R` | Phylogeny-informed merging of *Metschnikowia* OTUs | Figure S1 |
| `Merge_metschnikowia_otus.py` | Merged ITS feature table and taxonomy | - |
| `Its_microbiome_analysis.R` | ITS filtering, Hill numbers, PERMANOVA, *Metschnikowia*, family composition, cultivars under no access, visitor activity | Figure 4A, 4B, S3, S4, S5, Table S4 |
| `Culturability.R` | Culturable microbial load (growth scores) | Figure 4C, Table S5 |
| `Voc_analysis.R` | Floret volatiles: blend composition, per-compound treatment effects, antimicrobial compounds | Figure 5, S6, Table S9 |

Not produced by these scripts: Figure 1A and Figure S2 (photographs), Table S1
(validation of the detection model), Table S3 (primers), Table S6 (sugar assay
data), Table S8 (BLAST results) and the microbiota sample sizes of Table S2.

## Running order

1. `Pollinator_visits.R` writes `output/plant_means.csv`.
2. `Metschnikowia_tree_merge.R` writes `output/metschnikowia_merge_map.tsv`.
3. `Merge_metschnikowia_otus.py` writes `output/otutable_merged.txt` and
   `output/taxonomy_merged.tsv`.
4. `Its_microbiome_analysis.R` reads the outputs of steps 1 and 3.

The other scripts are independent. Each R script should be run in a fresh R session.

## Reproducibility

Permutation tests and jittered points depend on the random seed set in the scripts.
Running the scripts reproduces the values reported in the manuscript, except two
dispersion P-values of Table S4 (Celesto, Bray-Curtis and Jaccard: 0.226 and 0.362
instead of 0.234 and 0.352). The published values were obtained in a separate run
with a different sequence of random numbers. Conclusions are unchanged. The positions
of jittered points may differ slightly from the published figures.

## Upstream steps (not included)

- Basecalling: Dorado v0.9 (dna_r10.4.1_e8.2_400bps_sup@v5.0.0).
- Read processing, OTU clustering (VSEARCH, 97%), removal of chimeras and artefacts
  (UChime, mumu): https://forge.inrae.fr/aurelien.carlier/ont-metabarcoding
- Taxonomic assignment: QIIME 2 v2023.9.15, VSEARCH classifier (80% identity), SILVA
  138 NR99 (16S) and UNITE NR99 (ITS). Feature tables and taxonomy exported as text
  (`otutable.txt`, `taxonomy.tsv`).
- *Metschnikowia* phylogeny: the 184 OTU sequences and 169 UNITE reference sequences
  of the deposited FASTA file aligned with MAFFT v7.505, trimmed with trimAl (columns
  with > 95% gaps), tree inferred with FastTree2 (`-gtr -gamma`).
- Visitor detection and classification: PolliCrop model (YOLO11x, model 09-25),
  https://forge.inrae.fr/astr/public/pollicrop
- GC-MS data processing: MetAlign and MSClust (Supplementary Methods).
- *Acinetobacter* identification: EzBioCloud 16S-based ID and BLASTn against NCBI
  (Table S8).

## Software

R 4.5.1 (packages and versions in the Methods of the manuscript, plus ragg for TIFF
export) and Python 3 with pandas. phyloseq, ggtree and ggtreeExtra are installed from
Bioconductor, pairwiseAdonis from GitHub (pmartinezarbizu/pairwiseAdonis).

## Citation

Tueux G., Mumm R., Cankar K., Jacquemot M.-P., Renard O., Langlade N.B., Carlier A.
Sunflower cultivars differ in their nectar microbiome responses to diurnal and
nocturnal visitor access. Philosophical Transactions of the Royal Society B, theme
issue "Phyllosphere microbiomes across spatial and temporal scales" (in review).

Preprint of an earlier version: bioRxiv,
https://www.biorxiv.org/content/10.64898/2026.09.11.750984v1
