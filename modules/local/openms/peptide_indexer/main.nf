process PEPTIDE_INDEXER {

    tag "${meta.id}"
    label 'process_low'
    label 'openms'
    
    input:
    tuple val(meta), path(mzml), path(idparquet)
    path(database)

    output:
    tuple val(meta), path(mzml), path("${meta.id}.comet.indexed.idparquet"), emit: runs
    
    script:
    """
    PeptideIndexer \
        -in "${idparquet}" \
        -fasta "${database}" \
        -out "${meta.id}.comet.indexed.idparquet" \
        -decoy_string DECOY_ \
        -decoy_string_position prefix \
        -threads ${task.cpus}
    """
}
