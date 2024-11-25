process CHECK_SAMPLESHEET {
    conda '/home/nima/miniconda3/envs/nichecompass'

    input:
    tuple val(meta), path(samplesheet)

    output:
    tuple val(meta), path("validated_samplesheet.csv"), emit: validatedSheet

    script:
    """
    check_samples.py --samplesheet $samplesheet --output validated_samplesheet.csv
    """
}