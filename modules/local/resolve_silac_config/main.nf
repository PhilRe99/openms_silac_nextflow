process RESOLVE_SILAC_CONFIG {

    tag "${meta.id}"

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

    def override = fragment_tolerance_options.override
    def fragmentArgs = override != null
        ? "--comet-fragment-mass-tolerance='" + override.toString().replace("'", "'\"'\"'") + "'"
        : ''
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
