process PLOT_BATCHES_LATENT_PHYSICAL_SPACE {
    conda '/home/nima/miniconda3/envs/nichecompass'
    
    input:
    path adata_path
    val sample_key
    val cat_covariates_keys
    path batch_colors_path
    val spot_size

    output:
    path "batches_latent_physical_space.png"

    script:
    """
    python3 ${projectDir}/bin/plot_batches_latent_physical_space.py \
        --adata_path ${adata_path} \
        --sample_key ${sample_key} \
        --cat_covariates_keys ${cat_covariates_keys} \
        --batch_colors_path ${batch_colors_path} \
        --spot_size ${spot_size} \
        --output_file batches_latent_physical_space.png
    """
}

process PLOT_NICHES_LATENT_PHYSICAL_SPACE {
    conda '/home/nima/miniconda3/envs/nichecompass'
    
    input:
    path adata_path
    val sample_key
    val latent_cluster_key
    path latent_cluster_colors_path
    val spot_size
    val latent_leiden_resolution

    output:
    path "niches_latent_physical_space.png"

    script:
    """
    python3 ${projectDir}/bin/plot_niches_latent_physical_space.py \
        --adata_path ${adata_path} \
        --sample_key ${sample_key} \
        --latent_cluster_key ${latent_cluster_key} \
        --latent_cluster_colors_path ${latent_cluster_colors_path} \
        --spot_size ${spot_size} \
        --latent_leiden_resolution ${latent_leiden_resolution} \
        --output_file niches_latent_physical_space.png
    """
}

process PLOT_NICHE_COMPOSITION {
    conda '/home/nima/miniconda3/envs/nichecompass'
    
    input:
    path adata_path
    val latent_cluster_key
    val cell_type_key
    val latent_leiden_resolution

    output:
    path "niche_composition_cell_types.png"

    script:
    """
    python3 ${projectDir}/bin/plot_niche_composition.py \
        --adata_path ${adata_path} \
        --latent_cluster_key ${latent_cluster_key} \
        --cell_type_key ${cell_type_key} \
        --latent_leiden_resolution ${latent_leiden_resolution} \
        --output_file niche_composition_cell_types.png
    """
}