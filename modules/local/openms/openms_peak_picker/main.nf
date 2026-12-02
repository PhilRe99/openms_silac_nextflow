process OPENMS_PEAK_PICKER {

    tag "${meta.id}"
    label 'process_low'
    label 'openms'

    input:
    tuple val(meta), path(mzml)

    output:
    tuple val(meta), path("prepared/${mzml.name}"), emit: runs

    script:
    def msLevels = params.peakpicking_ms_levels
    def levelArgs = msLevels ? " -algorithm:ms_levels ${msLevels}" : ""

    """
    mkdir -p prepared

    PeakPickerHiRes \
        -in "${mzml}" \
        -out "prepared/${mzml.name}" \
        -threads ${task.cpus}${levelArgs}
    """
}
