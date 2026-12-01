process GUNZIP {

    tag "${meta.id}"

    input:
    tuple val(meta), path(archive)

    output:
    //x.raw.gz -> x.raw, x.mzML.gz -> x.mzML
    tuple val(meta), path("${archive.baseName}"), emit: runs

    script:
    """
    gzip -cd "${archive}" > "${archive.baseName}"
    """
}
