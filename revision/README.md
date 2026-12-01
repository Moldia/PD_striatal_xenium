# Revision (2026): spatial analyses

These are the analyses added during the revision that use the Xenium data, either alone or together with the snRNA-seq data. They are copies of the scripts in the snRNA-seq repository **[Moldia/PD_striatial_scRNAseq](https://github.com/Moldia/PD_striatial_scRNAseq)** (`revision/scripts/`), and the file names and step numbers are the same. That repository holds the full revision pipeline, the shared documentation (`docs/FIGURE_TO_CODE.md`, `docs/ANALYSIS_CATALOGUE.md`, `docs/KNOWN_ISSUES.md`, `docs/DATA_AND_PATHS.md`) and the driver `run_all.sh`. `CATALOGUE.md` in this folder lists the scripts here, with inputs, outputs and where each result is used.

## What is here

| script | question | paper |
|---|---|---|
| `19b_xenium_sources_of_variation_v2.py` | How much of the variation between Xenium samples comes from donor, region, PD status and covariates? (spatial donor groups 0 = Homeostatic 1, 1 = Reactive, 2 = Homeostatic 2, 3 = UPR-high) | Extended Data Fig. 8F–G; Response Figure 11 (R1.10, R3) |
| `27a_spatial_prepare.py` → `27_spatial_multipanel.py` | Whole-section maps and regions of interest per sample (cell class, astrocyte and microglia subtypes, marker genes). `27a` also writes `replicates.csv` (spatial group per Xenium replicate), which later steps read. | Extended Data Fig. 4A; Response Figure 8 (R1.7) |
| `32a_xenium_vascular_proximity.py`, `32c_vascular_immune_figure.py` | Distance of glial states to the nearest endothelial cell or pericyte | Extended Data Fig. 6F–K; Response Figure 19 (R1.17) |
| `44a_xenium_neurons_prepare.py` → `44b_xenium_neurons_summary.py` | Are the spatial donor groups reproduced without neurons, and do neuronal composition and expression differ between groups? | Extended Data Fig. 7D–F; Response Figure 29 (R2.3 / R3.1) |
| `45_spatial_group_pd_enrichment.py` | PD enrichment in the spatial donor groups (Fisher, GEE, donor-level permutation) | Extended Data Fig. 8E; Fig. 4B text; Response Figure 27 (R3) |
| `50a_xenium_domains_prepare.py` → `50b_fig1fgh_figure.py` | Cell-class and domain composition per replicate, representative sections | revision redraw of Fig. 1E–H; **not placed** (the final Fig. 1E–H are the original panels from `notebooks/4_integration_of_analysis/3_3_plotting_PD.ipynb`) |
| `56_ed3d_xenium_modules_pd_vs_control.py` | Xenium Hotspot module scores, PD vs control | Extended Data Fig. 3D |
| `64_fig2d_3d_xenium_gm_composition.py` | Astrocyte and microglia subtype fractions in grey matter, PD vs control per region (CLR, MWU, BH) | Fig. 2D, 3D; Extended Data Fig. 6D |
| `21_ventricle_niche.py` | Could caudate UPR calls come from tissue next to the ventricle? (snRNA-seq ependymal / SVZC content; Xenium lateral-ventricle domain vs grey matter) | response text (R1.8, R2 minor 2); no figure |
| `26a_panel_sufficiency_snrna.py`, `26b_panel_transfer_xenium.py`, `26c_panel_sufficiency_figure.py` | Is the 366-gene panel enough to resolve the snRNA-seq subpopulations? snRNA-seq → Xenium label transfer vs the independent Xenium annotation | response R1.6 (Response Figure 7) |
| `63_xenium_snrna_frequency_agreement.py` | Agreement of subtype frequencies between snRNA-seq and Xenium for donors in both | Extended Data Fig. 6E, 7K; Response Figure 9 (R1.8) |
| `48_fig1d_summary.py`, `49a/b_fig1bc_*`, `53_fig4bef_figure.py` | Figure builders that combine both modalities (cell numbers per class; spatial and snRNA-seq donor groups) | Fig. 1B–D (48, 49b), Fig. 4B, F, G (53) |
| `60_export_color_maps.py` | Exports the manuscript colour maps (cell classes, subtypes, domains, groups) | all figures |
| `common.py`, `style.py` | Shared paths, metadata loader, donor codes, palettes, editable-PDF style | — |
| `sc_exploration_panel_checks/6_xenium_panel_sufficiency_run.py` | First panel-sufficiency classifier; writes the panel gene list that 26a reads | response R1.6 |

`docs/FIGURE_TO_CODE.md` in the snRNA-seq repository maps every panel to its code, including the panels made by the original notebooks in `notebooks/1_…`–`5_…` of this repository.

The notebook `notebooks/6_reviewer_response_figures/6_1_glia_subtype_crossvalidation_sc_vs_xenium.ipynb` belongs to the revision as well. It cross-validates snRNA-seq and Xenium subtype proportions for the 20 donors profiled with both (R1.8), and writes the tables that steps 10 and 63 read.

## Running

The scripts run from this folder with the same layout as in the snRNA-seq repository (`revision/scripts`, `revision/slurm`, and `results/` and `figures/` written next to them). Steps that combine both modalities need the snRNA-seq results of the other repository. The simplest setup is therefore to run them from the snRNA-seq repository, where the same files are present. Paths and environments: `docs/DATA_AND_PATHS.md` and `envs/README.md` there. Donor labels need the private key `config/donor_codes.tsv` (`docs/DONOR_IDS.md` there).

Single step on SLURM: `sbatch -J <name> revision/slurm/run_py.sbatch revision/scripts/<step>.py`. `27a` needs 120 GB of memory.
