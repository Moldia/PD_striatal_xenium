#!/usr/bin/env python
import argparse
import scanpy as sc
import matplotlib.pyplot as plt
from nichecompass.models import NicheCompass

def plot_niche_composition(adata, latent_cluster_key, cell_type_key, latent_leiden_resolution, output_file):
    df_counts = (adata.obs.groupby([latent_cluster_key, cell_type_key])
                 .size().unstack())
    fig, ax = plt.subplots(figsize=(10, 10))
    df_counts.plot(kind="bar", stacked=True, ax=ax)
    legend = ax.legend(bbox_to_anchor=(1, 1), loc="upper left", prop={'size': 10})
    legend.set_title("Cell Type Annotations", prop={'size': 10})
    plt.title("Cell Type Composition of Niches")
    plt.xlabel("Niche")
    plt.ylabel("Cell Counts")
    plt.tight_layout()
    plt.savefig(output_file, bbox_extra_artists=(legend,), bbox_inches="tight")
    plt.close(fig)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Plot niche composition')
    parser.add_argument('--adata_path', type=str, required=True, help='Path to AnnData file')
    parser.add_argument('--latent_cluster_key', type=str, required=True, help='Key for latent cluster information in AnnData')
    parser.add_argument('--cell_type_key', type=str, required=True, help='Key for cell type information in AnnData')
    parser.add_argument('--latent_leiden_resolution', type=float, required=True, help='Leiden resolution for latent clusters')
    parser.add_argument('--output_file', type=str, required=True, help='Output file path')

    args = parser.parse_args()

#    adata = sc.read_h5ad(args.adata_path)
    model = NicheCompass.load(dir_path=model_folder_path,
                          adata=None,
                          adata_file_name="adata.h5ad",
                          gp_names_key=gp_names_key)
    adata = model.adata

    plot_niche_composition(adata, args.latent_cluster_key, args.cell_type_key, 
                           args.latent_leiden_resolution, args.output_file)