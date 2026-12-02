process RESOLVE_SILAC_CONFIG {

    tag "${meta.id}"
    label 'process_single'

    input:
    tuple val(meta), path(mzml)
    path openms_config
    path experimental_design
    path chemistry
    val fragment_tolerance_options
    path sdrf

    output:
    tuple val(meta), path(mzml), path("silac_config_${meta.id}.json"), emit: runs

    script:

    //explicit Comet fragment settings from params
    //unset ones derived from SDRF
    def fragmentOptions = [
        '--comet-fragment-mass-tolerance': fragment_tolerance_options.override,
        '--comet-fragment-bin-offset': fragment_tolerance_options.bin_offset
    ]

    //only pass the options that were set
    def fragmentArgs = fragmentOptions
        .findAll { flag, value -> value != null }
        .collect { flag, value -> "${flag}='" + value.toString().replace("'", "'\"'\"'") + "'" }
        .join(' ')

    //optional undeclared labels
    def undeclaredArgs = params.silac_allow_undeclared_labels.toString().toBoolean()
        ? '--allow-undeclared-labels'
        : ''

    """
    python3 "${projectDir}/bin/resolve_silac_config_experiment.py" \
        "${openms_config}" \
        "${experimental_design}" \
        "${mzml}" \
        "silac_config_${meta.id}.json" \
        "${chemistry}" \
        --sdrf "${sdrf}" \
        ${fragmentArgs} \
        ${undeclaredArgs}
    """
}
