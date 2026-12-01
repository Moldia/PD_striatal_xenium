# Spatial analysis scripts: how to run

The numbered scripts in `notebooks/<topic>/` (for example `notebooks/4_integration_of_analysis/64_fig2d_3d_xenium_gm_composition.py`) are steps of the pipeline shared with the snRNA-seq repository, [Moldia/PD_striatial_scRNAseq](https://github.com/Moldia/PD_striatial_scRNAseq). The file names and step numbers are the same in both repositories. [`SPATIAL_SCRIPTS_CATALOGUE.md`](SPATIAL_SCRIPTS_CATALOGUE.md) lists each script with its inputs, outputs, the steps that must run first, and the panels it makes.

- **Shared code.** `notebooks/_shared/common.py` and `notebooks/_shared/style.py` provide the paths, metadata loader, donor codes, palettes and editable-PDF style. Each script puts the `notebooks/` folders on its import path, so it runs from anywhere.
- **Outputs.** Results go to `results/<step>/` and figures to `figures/<step>/` at the repository root. These folders are not tracked.
- **Paths and data.** The code uses the absolute paths of the cluster where it ran. The snRNA-seq repository has `tools/relocate_paths.sh`, which adapts them, and `docs/DATA_AND_PATHS.md`, which lists the data objects. The Xenium objects are produced by notebooks 1–5 of this repository.
- **Steps that combine both modalities** (21, 26a–c, 32c, 48, 49a/b, 53, 63) also read snRNA-seq results. Run those from the snRNA-seq repository, where the whole pipeline and its order (`docs/PIPELINE_ORDER.md`) are.
- **SLURM.** Run a single step with `sbatch -J <name> slurm/run_py.sbatch notebooks/<topic>/<step>.py` from the repository root. `27a` needs 120 GB of memory.
- **Donor labels** need the private key `config/donor_codes.tsv`. Without it, steps that do not label donors still run.

The spatial donor groups (Fig. 4A) are the Leiden clusters of the GloScope representation: 0 = Homeostatic 1, 1 = Reactive, 2 = Homeostatic 2, 3 = UPR-high.
