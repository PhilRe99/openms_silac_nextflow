process SDRF_PARSING {
     
    tag "${sdrf.simpleName}"
        
    input:
    path sdrf

    output:
    path "metadata/${sdrf.name}", emit: source_sdrf
    path "${sdrf.baseName}_openms_design.tsv", emit: ch_expdesign
    path "${sdrf.baseName}_config.tsv"       , emit: ch_sdrf_config_file

    script:
    //gzipped inputs are decompressed before conversion, so the design names the mzML either way
    def extensionArgs = params.convert_raw.toString().toBoolean()
        ? '--extension_convert raw:mzML,raw.gz:mzML,mzML.gz:mzML'
        : '--extension_convert mzML.gz:mzML'

    """
    export XDG_CACHE_HOME=/opt/sdrf-cache

    parse_sdrf validate-sdrf   --sdrf_file "$sdrf"   --template ms-proteomics --use_ols_cache_only

    #copy for QPX/pMultiQC with .raw.gz/.mzML.gz data files named as the decompressed runs
    mkdir -p metadata
    strip_compressed_data_files.py "${sdrf}" "metadata/${sdrf.name}"

    parse_sdrf convert-openms -s "$sdrf" ${extensionArgs}

    mv openms.tsv ${sdrf.baseName}_config.tsv
    mv experimental_design.tsv ${sdrf.baseName}_openms_design.tsv
    """
}
