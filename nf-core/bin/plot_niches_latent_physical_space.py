#!/usr/bin/env python
import argparse
import scanpy as sc
import matplotlib.pyplot as plt
from matplotlib import gridspec
import json
from nichecompass.models import NicheCompass
from nichecompass.utils import create_new_color_dict


def plot_niches_latent_physical_space(adata, sample_key, latent_cluster_key, latent_cluster_colors, 
                                      spot_size, latent_leiden_resolution, output_file):
    latent_cluster_colors = create_new_color_dict(
        adata=adata,
        cat_key=latent_cluster_key)
    
    title = fig.suptitle(t="NicheCompass Niches in Latent and Physical Space",
                         y=0.96, x=0.55, fontsize=20)
    spec1 = gridspec.GridSpec(ncols=1, nrows=2, height_ratios=[3, 2])
    spec2 = gridspec.GridSpec(ncols=len(samples), nrows=2, height_ratios=[3, 2])
    axs = []
    axs.append(fig.add_subplot(spec1[0]))
    sc.pl.umap(adata=adata,
               color=[latent_cluster_key],
               palette=latent_cluster_colors,
               title="Niches in Latent Space",
               ax=axs[0],
               show=False)
    for idx, sample in enumerate(samples):
        axs.append(fig.add_subplot(spec2[len(samples) + idx]))
        sc.pl.spatial(adata=adata[adata.obs[sample_key] == sample],
                      color=[latent_cluster_key],
                      palette=latent_cluster_colors,
                      spot_size=spot_size,
                      title=f"(Sample: {sample})",
                      ax=axs[idx+1],
                      show=False)

    handles, labels = axs[0].get_legend_handles_labels()
    lgd = fig.legend(handles, labels, loc="center left", bbox_to_anchor=(0.98, 0.5))
    axs[0].get_legend().remove()

    plt.subplots_adjust(wspace=0.2, hspace=0.25)
    fig.savefig(output_file, bbox_extra_artists=(lgd, title), bbox_inches="tight")
    plt.close(fig)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Plot niches in latent and physical space')
    parser.add_argument('--adata_path', type=str, required=True, help='Path to AnnData file')
    parser.add_argument('--sample_key', type=str, required=True, help='Key for sample information in AnnData')
    parser.add_argument('--latent_cluster_key', type=str, required=True, help='Key for latent cluster information in AnnData')
    parser.add_argument('--latent_cluster_colors_path', type=str, required=True, help='Path to latent cluster colors JSON file')
    parser.add_argument('--spot_size', type=int, required=True, help='Spot size for spatial plots')
    parser.add_argument('--latent_leiden_resolution', type=float, required=True, help='Leiden resolution for latent clusters')
    parser.add_argument('--output_file', type=str, required=True, help='Output file path')

    args = parser.parse_args()

#    adata = sc.read_h5ad(args.adata_path)
    model = NicheCompass.load(dir_path=model_folder_path,
                          adata=None,
                          adata_file_name="adata.h5ad",
                          gp_names_key=gp_names_key)
    adata = model.adata

    plot_niches_latent_physical_space(adata, args.sample_key, args.latent_cluster_key, 
                                      latent_cluster_colors, args.spot_size, 
                                      args.latent_leiden_resolution, args.output_file)