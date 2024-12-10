// modules/local/check_mebocost_files.nf
process CHECK_MEBOCOST_FILES {
    input:
    path mebocost_dir

    output:
    path mebocost_dir

    script:
    """
    if [ ! -d "${mebocost_dir}" ]; then
        echo "Error: Directory ${mebocost_dir} does not exist"
        exit 1
    fi
    if [ ! -f "${mebocost_dir}/human_metabolite_enzymes.tsv" ]; then
        echo "Error: human_metabolite_enzymes.tsv not found in ${mebocost_dir}"
        exit 1
    fi
    echo "MEBOCOST files found in ${mebocost_dir}"
    """
}
