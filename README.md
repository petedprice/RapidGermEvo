# Rapid evolution of the female germline across birds

Analysis code for *"Rapid evolution of the female germline across birds"* (Price et al., in prep).

We use single-cell RNA-seq of developing embryonic gonads from three galliform/anseriform birds — **mallard** (*Anas platyrhynchos*), **pheasant** (*Phasianus colchicus*) and **guineafowl** (*Numida meleagris*) — sampled at two stages (HH41 / ED17 "Early" and HH45 / ED24 "Late"), covering the onset of meiosis through to female meiotic arrest at prophase I. The analyses test how selection acts on sex-biased genes across somatic and germline cell types, combining:

- cell-type identification and sex-biased gene expression (DGE) per cell type and stage
- tissue/cell-type specificity (tau)
- rates of molecular evolution (dN/dS from PAML) and polymorphism (piN/piS, McDonald–Kreitman test, Direction of Selection)
- gene co-expression / regulatory networks (SCENIC, network centrality)
- germline trajectories (oogenesis and spermatogenesis, pseudotime)
- turnover of sex-biased expression across the three species

## Repository layout

```
Female_germ_evo.Rmd        Main R Markdown document: builds all figures, stats and supp. tables
text/                      Abstract, introduction and results text pulled into the Rmd
scripts/
  pre_markdown/            Heavy processing scripts — run once, they write .RData to data/
  dur_markdown/            Scripts sourced by Female_germ_evo.Rmd ("during markdown")
  nextflow_pipeline_tools/ Helpers that make inputs for the upstream Nextflow pipeline
  Save_pre_markdown_061126/  Snapshot of the scripts from 6 Nov 2026
illustrations/             Ovary schematic (SVG) used in figures
save_mkd101126.Rmd         Snapshot of the main Rmd from 10 Nov 2026
*.csv / *.tsv              Small result tables (dN/dS per gene, chi-squared supp. table, species distances)
```

## Workflow

### 1. Pre-processing (`scripts/pre_markdown/`)

Run these first; each reads raw/intermediate data from `data/` and saves processed objects back to `data/`.

| Script | What it does |
|---|---|
| `ANNOTATION.R` | Builds gene annotation tables (chromosome, GC content, exon lengths) from the GFFs |
| `APLS_celltype_ID.R` | Integrates mallard samples within sex across stages (Harmony) and assigns cell types |
| `GUI_PHE_cluster.R` | Integrates guineafowl and pheasant samples within sex across stages (Harmony) |
| `GUI_PHE_celltype_ID.R` | Assigns cell types for guineafowl and pheasant |
| `Pheasant_Duck_integrate.R` | Cross-species integration of pheasant and mallard |
| `ADDITIONAL_METADATA.R` | Adds per-cell metadata (e.g. feature counts, lncRNA / intergenic read types) |
| `ALL_SPECIES_DGE_TAU.R` | Pseudobulk sex-biased expression (edgeR) per cell type, stage and species; tau specificity |
| `MEAN_EXP_CT.R` | Mean expression and variance per cell type and sex |
| `OMEGAS.R` | Reads PAML output; makes per-gene dN/dS tables with annotation |
| `POPGEN_MKT.R` | Reads pixy diversity stats; runs McDonald–Kreitman tests and computes DoS |
| `GC_CONTENT.R` | GC, GC3 and effective number of codons (ENC) per gene |
| `APLS_GRAPHS.R` | Mallard co-expression network summaries (centrality per gene, by sex) |
| `OOGENESIS.R` | Subsets germ cells to oogenesis stages; UMAPs and stage markers |
| `SPERMATOGENESIS.R` | Same for spermatogenesis |
| `PSEUDOTIME.R` | Slingshot pseudotime through mitotic → leptotene → zygotene → pachytene |
| `GRANULOSA_DEVO.R` | Granulosa / supporting cell development |
| `UMAP_PLOT_DATA.R` | Extracts lightweight UMAP coordinates for plotting |

### 2. Figures and statistics (`Female_germ_evo.Rmd`)

Knit `Female_germ_evo.Rmd` (to PDF or HTML). It loads packages, then sources:

| Script | Role |
|---|---|
| `load_data.R` | Loads all processed datasets (DGE, markers, dN/dS, popgen, GC, networks, UMAP data) |
| `FUNCTIONS.R`, `USEFULL_OBJECTS.R` | Shared plotting helpers and ggplot themes |
| `figure_1.R` | Cell-type atlases across species and sexes |
| `figure_2_umap_dge.R`, `figure_2_stats.R` | Mallard gonad atlas and sex-biased expression (binomial GLMMs, glmmTMB) |
| `figure_3_data.R`, `dNdS_piNpiS_models.R`, `figure_3_data_stage_aware.R`, `figure_3_graph_bootstrap_supplementary.R` | Evolution of sex-biased genes: dN/dS, piN/piS models, network centrality (with bootstrap check for network size) |
| `figure_4_mallard_oogenesis_scindex.R` | Selection across mallard oogenesis |
| `figure_5_turnover_data.R`, `figure_5_phylo_panel.R`, `figure_5.R` | Turnover of sex-biased expression across the three species, with phylogeny |
| `OLDYS/` | Older versions and supplementary-figure scripts |

Script numbers follow the analysis order and don't always match figure numbers in the current manuscript (see the headings in the Rmd).

## Data (not included)

Data are not in this repository because of their size (~80 GB): Seurat objects, `.RData` intermediates, genomes/GFFs, VCFs, PAML output, SCENIC/cisTarget databases and OrthoDB tables. Scripts expect them in a `data/` folder in the project root, e.g.:

- `data/metadata_full.csv`, `data/markers.csv`
- `data/seurat_objects/`, `data/gui_phe_objs/`
- `data/genome_files/` (GFFs and CDS FASTAs)
- `data/DGE_data_har.RData`, `data/all_sp_omega_genes.csv`, `data/germ_stage*.RData`, …

Raw sequencing data will be made available on publication.

## Requirements

R (developed with R 4.5, Seurat v5) with: `tidyverse`, `Seurat`, `harmony`, `edgeR`, `SCENIC`, `slingshot`, `glmmTMB`, `DHARMa`, `emmeans`, `broom.mixed`, `ape`, `phangorn`, `ggtree`, `aplot`, `rtracklayer`, `GenomicRanges`, `GenomicFeatures`, `vcfR`, `seqinr`, `coRdon`, `igraph`, `patchwork`, `cowplot`, `ggpubr`, `ggrepel`, `gt`, `rstatix`, `boot`, `magick`, `ggpattern`.

Scripts assume the working directory is the project root (open `Network_analyses.Rproj` in RStudio).
