# Samuel et al. — melanocyte lineage analysis code

Analysis code for *Temporally distinct neural crest progenitors generate melanocytes
with discrete identities*.

Organized by figure, as requested in review. Notebooks under `pipeline/` build the
objects that the figure notebooks consume; each figure notebook then reproduces the
panels of one main figure together with its supplementary panels.

Figure and panel labels throughout use the **revised** manuscript numbering.

## Layout

```
00_setup.R                     shared colour palettes
00_setup_python_env.sh         conda environment for pipeline steps 12-15
R/                             shared helper functions
pipeline/                      upstream processing, run in order
figures/                       one notebook per figure
```

## Running order

1. `00_setup.R`
2. `pipeline/01` through `pipeline/15`, in order
3. any notebook in `figures/`

Steps 12 to 15 run Python through reticulate and need the conda environment built by
`00_setup_python_env.sh`; everything else runs in R.

## Pipeline

| Notebook | Contents |
|---|---|
| `01_qc_and_clustering.Rmd` | Per-dataset QC, clustering, annotation. Parameters in Supplementary Table 7 |
| `02_ncc_subclustering.Rmd` | SOX10+ subclustering; merged T1/T2 melanocyte object |
| `03_scenic.Rmd` | SCENIC regulon activity |
| `04_cellchat.Rmd` | CellChat ligand-receptor analysis |
| `05_monocle.Rmd` | Monocle3 pseudotime |
| `06_kastriti_reference_setup.Rmd` | Kastriti et al. (GSE201257) reference object |
| `07_scfates_harmonized_ncc.Rmd` | Harmonized S2-S4 scFates analysis. **Produces Figures S2C-S2G** |
| `08_surface_marker_screen.Rmd` | Surface antigen screen image quantification (Supplementary Table 1) |
| `09_bulk_rna_atac_processing.Rmd` | CD44-sorted bulk RNA-seq and ATAC-seq processing |
| `10_published_melanocyte_datasets.Rmd` | Eight published datasets, harmonization and integration |
| `11_tcga_bayesprism.Rmd` | TCGA-SKCM BayesPrism deconvolution and survival helpers |
| `12_reference_integration_scANVI.Rmd` | scANVI integration of the S2-S5 progenitor and melanocyte datasets |
| `13_subtype_relationships.Rmd` | Subtype relationships within and between collections; writes the allowed-transition set in Supplementary Table 8 |
| `14_trajectory_scFates_moscot.Rmd` | Principal tree and moscot temporal optimal transport. **Produces Figures S4M and S5J** |
| `15_build_projection_reference.Rmd` | Assembles the projection reference object |

## Figures

| Notebook | Panels |
|---|---|
| `Figure_1_and_S1.Rmd` | 1C, 1D, 1E-G; S1A-D, S1F-I |
| `Figure_2_S2_S3.Rmd` | 2B, 2C, 2E-I, 2K; S2A, S2B; S3A, S3B |
| `Figure_S4.Rmd` | S4B, S4C, S4D, S4F, S4I |
| `Figure_3_S5.Rmd` | 3E, 3I, 3J, 3L, 3M; S5D-H, S5K, S5M |
| `Figure_S5J.Rmd` | S5J |
| `Figure_4_S6_S7.Rmd` | Provenance only; see below |
| `Figure_5_S9.Rmd` | 5C-E, 5G, 5H, 5J, 5K; S9A-G |
| `Figure_S8.Rmd` | S8A-F |

Panels not produced by code in this repository are schematics, representative
immunofluorescence or flow cytometry images, or quantifications performed outside R:

- **Figures 4, S6, S7** — mouse cell calling in FIJI, statistics in GraphPad Prism.
  Source data are in Supplementary Tables 4 and 5. See `figures/Figure_4_S6_S7.Rmd`.
- **Figure 6** — summary schematic, drawn in Illustrator.
- Flow cytometry quantifications (S1E, S1K, S4L, S5A-C) were performed in FlowJo.
