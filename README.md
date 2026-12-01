# Glial multicellular programs reveal distinct patient stratification in Parkinson's disease

Analysis repository for **Munoz-Manchado, Barba Reyes, Marco Salas et al. 2026** — preprint available at Research Square ([doi:10.21203/rs.3.rs-9520754/v1](https://doi.org/10.21203/rs.3.rs-9520754/v1)).

[![Preprint](https://img.shields.io/badge/Preprint-ResearchSquare-orange)](https://www.researchsquare.com/article/rs-9520754/v1)

This repository contains the full analysis code, notebooks, and pipeline configuration used to generate the results described in the paper. The study integrates single-nucleus RNA sequencing with targeted spatial transcriptomics (10x Genomics Xenium) to characterise glial multicellular programs and patient stratification in the human dorsal striatum across Parkinson's Disease (PD) and control samples.

---

## Dataset overview

| Feature | Detail |
|---|---|
| Technology | 10x Genomics Xenium |
| Tissue | Human striatum (postmortem) |
| Samples | 48 tissue sections = 24 donors × caudate and putamen: 12 PD, 8 controls, 4 controls with Alzheimer's co-pathology (N1–N4; excluded from PD vs control comparisons) |
| Slides | 16 (3 samples/slide) |
| Sex (donors) | PD: 4F / 8M · Control: 3F / 5M · N1–N4: 3F / 1M |
| Cohorts | NIH (3 donors, 6 sections), Harvard (21 donors, 42 sections) |
| Age range | 58 – ≥90 years (one control donor aged 25) |
| Gene panel | Xenium Human Brain panel (266 genes) + 100 custom genes = 366 genes (Supplementary Table 19) |

---

## Repository structure

```
.
├── notebooks/
│   ├── 1_formatting_and_clustering/              # Data formatting, clustering, cell type annotation
│   ├── 2_module_analysis_hotspot/                # Gene module analysis (Hotspot)
│   ├── 4_integration_of_analysis/               # Spatial domains, DEG, neighbourhood enrichment, composition
│   ├── 5_patient_representation_&_visualization/ # Patient stratification and visualisation (patpy env)
│   ├── 6_snRNAseq_vs_xenium/                     # Panel sufficiency, label transfer, snRNA-seq vs Xenium agreement
│   ├── _shared/                                  # common.py, style.py: paths, donor codes, palettes (shared with the snRNA-seq repository)
│   └── other_analysis/                           # Supplementary and exploratory analyses
├── slurm/                            # SLURM job files for the numbered scripts
├── docs/                             # SPATIAL_SCRIPTS.md (how to run), SPATIAL_SCRIPTS_CATALOGUE.md (inputs, outputs, panels)
├── src/
│   └── pd_analysis/                  # Helper Python modules (formatting, plotting)
├── nf-core/                          # Nextflow pipeline for NicheCompass spatial domain inference
│   ├── main.nf
│   ├── nextflow.config
│   ├── environment.yaml
│   └── modules/
│       ├── local/                    # Project-specific modules
│       └── nf-core/nichecompass/     # NicheCompass module
├── env/
│   ├── nichecompass_env.yml          # Conda environment for NicheCompass
│   └── patpy.yml                     # Conda environment for patient representation (rapids_singlecell)
└── Doc/                              # Project documentation and figures
```

---

## Analysis workflow

The analysis is organised by question. Each folder holds the notebooks of the first analysis round and the numbered scripts added during the revision for the same question (`NN_name.py`). The numbered scripts are steps of the shared pipeline: the same files, with the same step numbers, are in the snRNA-seq repository, [Moldia/PD_striatial_scRNAseq](https://github.com/Moldia/PD_striatial_scRNAseq). That repository holds the full pipeline and its `docs/FIGURE_TO_CODE.md`, which maps every figure panel to its code, including the notebooks below. How to run the scripts: [`docs/SPATIAL_SCRIPTS.md`](docs/SPATIAL_SCRIPTS.md).

### 1. Data formatting and cell type annotation
`notebooks/1_formatting_and_clustering/`

- **1_1** — Convert Xenium output to AnnData format
- **1_2** — Quality control, normalisation, clustering, and cell type annotation
- **1_3** — Subclustering of interneuron populations
- **EXTRA** — Bulk expression summaries and image formatting for the TissUUmaps viewer

### 2. Gene module analysis
`notebooks/2_module_analysis_hotspot/`

- **2** — Identification of co-expressed gene modules across all cells using [Hotspot](https://github.com/YosefLab/Hotspot)
- **56** — Xenium module scores, PD vs control (Extended Data Fig. 3D)

### 3. Spatial domain analysis
Spatial domains (niches) are inferred using two complementary approaches:

- **NicheCompass** — run via the Nextflow pipeline in `nf-core/` (see [NicheCompass docs](https://nichecompass.readthedocs.io/en/latest/installation.html))
- **Banksy** — run via `notebooks/4_integration_of_analysis/Banksy_PD.ipynb`

### 4. Downstream integration
`notebooks/4_integration_of_analysis/`

- **3_1** — Domain annotation and refinement
- **3_2** — Pairwise neighbourhood enrichment analysis
- **3_3** — Spatial visualisation and figure generation
- **3** — Cell type–specific differential gene expression (DEG)
- **7** — DEG by spatial domain
- **8** — Cell type compositional analysis ([scCODA](https://github.com/theislab/scCODA))
- **9** — Subclustering of astrocytes and microglia
- **27a → 27** — Whole-section maps and regions of interest per sample (Extended Data Fig. 4A). `27a` also writes the spatial donor group of each replicate, which later steps read.
- **50a → 50b** — Cell-class and domain composition per replicate, representative sections (a redraw of Fig. 1E–H; the published panels come from 3_3)
- **64** — Astrocyte and microglia subtype fractions in grey matter, PD vs control per region (Fig. 2D, 3D)
- **32a, 32c** — Distance of glial states to the nearest vessel cell (Extended Data Fig. 6F–K)
- **21** — Does the lateral-ventricle domain explain the caudate UPR calls?
- **60** — Export of the manuscript colour maps (cell classes, subtypes, domains, groups)

### 5. Patient representation and visualisation
`notebooks/5_patient_representation_&_visualization/`

> **Environment:** these notebooks require the `rapids_singlecell` conda environment (`env/patpy.yml`).

- **5_0** — Sample-level representation and patient stratification using [GloScope](https://github.com/epurdom/GloScope) (via [patpy](https://github.com/theislab/patpy)). Computes pairwise sample distances from cell-level PCA embeddings, embeds samples in UMAP space, and benchmarks which covariates (disease status, Braak stage, Lewy body burden, technical) explain inter-patient variation.
- **5_1** — Cell type compositional analysis and differential gene expression between PD and control, stratified by striatal region (caudate vs putamen). Uses CLR-transformed abundances with Mann-Whitney U tests and Cohen's d effect sizes; includes marker gene dot plots for annotated cell type levels.
- **19b** — Sources of variation between samples (Extended Data Fig. 8F–G)
- **44a → 44b** — Spatial donor groups with and without neurons; neuronal composition by group (Extended Data Fig. 7D–F)
- **45** — PD enrichment in the spatial donor groups (Fisher, GEE, donor-level permutation; Extended Data Fig. 8E)
- **53** — Fig. 4B (spatial groups by PD status and sex) and the snRNA-seq group panels 4F–G
- **5_2** — Gene co-expression module scoring and spatial autocorrelation (Moran's I). Identifies which pre-computed Hotspot modules are dysregulated in PD across cell types and quantifies their spatial clustering within tissue sections.

### 6. snRNA-seq vs Xenium
`notebooks/6_snRNAseq_vs_xenium/`

- **6_1** — Glial subtype proportions in snRNA-seq vs Xenium for the 20 donors profiled with both. It writes the cross-validation tables that steps 10 and 63 read.
- **6_xenium_panel_sufficiency_run** — First classifier test of the 366-gene panel; writes the panel gene list that `26a` reads
- **26a, 26b, 26c** — Is the panel enough to resolve the snRNA-seq subpopulations? snRNA-seq → Xenium label transfer compared with the independent Xenium annotation (Response Figure 7)
- **63** — Agreement of subtype frequencies between the modalities (Extended Data Fig. 6E, 7K)
- **48, 49a → 49b** — Cell numbers per class in both modalities and the snRNA-seq overview panels (Fig. 1B–D)

`notebooks/_shared/` holds `common.py` and `style.py`. The numbered scripts import them, and each other, through one `sys.path` line at their top, so they run from any folder. Donor labels come from a private key, `config/donor_codes.tsv`, which is not in git (see `docs/DONOR_IDS.md` in the snRNA-seq repository).

Spatial donor groups (Fig. 4A) are the Leiden clusters of the GloScope representation: 0 = Homeostatic 1, 1 = Reactive, 2 = Homeostatic 2, 3 = UPR-high.

---

## Getting started

### Environment setup

A conda environment for NicheCompass is provided:

```bash
conda env create -f env/nichecompass_env.yml
conda activate nichecompass
```

For notebooks in `5_patient_representation_&_visualization/`, use the `rapids_singlecell` environment (includes [patpy](https://github.com/theislab/patpy), scanpy, squidpy, RAPIDS, and spatial analysis tools):

```bash
conda env create -f env/patpy.yml
conda activate rapids_singlecell
```

For the Nextflow pipeline:

```bash
# Requires Nextflow >= 23.x and conda
cd nf-core
nextflow run main.nf -profile conda -params-file <your_params.json>
```

### Input data

The primary input is an AnnData `.h5ad` object containing all samples with cell segmentation, gene expression counts, and spatial coordinates produced by the Xenium pipeline. After running step 1, the main annotated object used for downstream analysis is:

```
adata_annotated_modules_domains_sparse.h5ad
```

---

## Data availability

Raw Xenium output files and processed AnnData objects will be made publicly available upon acceptance of the manuscript. Links to the data repositories (GEO / Zenodo) will be added here at that point.

> **Data links will be included on acceptance.** The links are in the Data availability statement of the paper: processed and annotated Xenium AnnData objects and a KaroSpace viewer on Zenodo, and raw Xenium outputs in the Zenodo records of Barba-Reyes et al. and Garma et al.

---

## License

MIT License; see [`LICENSE`](LICENSE). The license covers the code. The data are under the terms of their repositories.

---

## Citation

If you use this code or data, please cite:

> Munoz-Manchado A, Barba Reyes JM, Marco Salas S, González Ulloa G, Harder L, Rafati N, Chatzinikolaou M, Theis FJ, Hyman B, Serrano-Pozo A, Nilsson M. *Glial multicellular programs reveal distinct patient stratification in Parkinson's disease.* Research Square (preprint). 2026. DOI: [10.21203/rs.3.rs-9520754/v1](https://doi.org/10.21203/rs.3.rs-9520754/v1)

---

## Contact

For questions about the analysis, open an issue in this repository or contact [Sergio Marco Salas](mailto:sergio.salas@helmholtz-munich.de).
