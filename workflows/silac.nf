include { CREATE_INPUT_CHANNEL } from '../subworkflows/local/create_input_channel/main'
include { RESOLVE_SILAC_CONFIG } from '../modules/local/resolve_silac_config/main'
include { OPENMS_PEAK_PICKER } from '../modules/local/openms/openms_peak_picker/main'
include { GENERATE_DECOY_DATABASE } from '../modules/local/openms/generate_decoy_database/main'
include { COMET } from '../modules/local/openms/comet/main'
include { PEPTIDE_INDEXER } from '../modules/local/openms/peptide_indexer/main'
include { PSM_FEATURE_EXTRACTOR } from '../modules/local/openms/psm_feature_extractor/main'
include { PERCOLATOR } from '../modules/local/openms/percolator/main'
include { MS1_LABELED_WORKFLOW } from '../modules/local/openms/ms1_labeled_workflow/main'
include { THERMORAWFILEPARSER } from '../modules/local/thermorawfileparser/main'
include { SAVE_SILAC_CHEMISTRY } from '../modules/local/save_silac_chemistry/main'
include { QPX_CONVERT } from '../modules/local/qpx/convert/main'
include { PMULTIQC as SUMMARY_PIPELINE } from '../modules/local/pmultiqc/main'

workflow SILAC {

    main:

    if (params.enable_pmultiqc.toString().toBoolean() &&
    !params.enable_qpx.toString().toBoolean()) {
    error 'enable_pmultiqc requires enable_qpx'
    }

    //safeguard for container selection
    if (workflow.profile.tokenize(',').contains('cluster') &&
        !(workflow.containerEngine in ['apptainer', 'singularity'])) {
        error '-profile cluster needs apptainer or singularity (e.g. -profile cluster,apptainer)'
    }

    ch_silac_chemistry = Channel.value(
        file(params.silac_chemistry, checkIfExists: true)
    )

    SAVE_SILAC_CHEMISTRY(ch_silac_chemistry)

    CREATE_INPUT_CHANNEL(
        Channel.value(file(params.input))
    )

    //extracting silac specific info from metadatat into config file
    RESOLVE_SILAC_CONFIG(
        CREATE_INPUT_CHANNEL.out.runs,
        CREATE_INPUT_CHANNEL.out.openms,
        CREATE_INPUT_CHANNEL.out.experimental_design,
        ch_silac_chemistry,
        Channel.value([
            override: params.comet_fragment_mass_tolerance,
            bin_offset: params.comet_fragment_bin_offset
            ]),
        Channel.value(file(params.input))
    )

    //expanding meta for the needed additional info
    RESOLVE_SILAC_CONFIG.out.runs.map { meta, mzml, config ->
        def cfg = new groovy.json.JsonSlurperClassic().parse(config.toFile())
        def final_meta = meta + [
            fixed_modifications: cfg.fixed_modifications,
            variable_modifications: cfg.variable_modifications,
            binary_modifications: cfg.binary_modifications,
            silac_labels: cfg.ffm_labels,
            comet_instrument: cfg.comet_fragment_settings.instrument,
            comet_fragment_mass_tolerance: cfg.comet_fragment_settings.fragment_mass_tolerance,
            comet_fragment_bin_offset: cfg.comet_fragment_settings.fragment_bin_offset
        ]
        tuple(final_meta, mzml)
    }.set { resolved_runs }

    //only accepts one shared chemistry for now (no mixed plex)
    resolved_runs
    .collect(flat: false)
    .map { runs ->
        def chemistries = runs.collect { run -> run[0].silac_labels }.unique()

        assert chemistries.size() == 1 :
            "Expected one SILAC chemistry, found ${chemistries}"

        runs
    }
    .flatMap { runs -> runs }
    .set { validated_runs }

    validated_runs.branch { meta, spectra ->
        raw: spectra.extension.toLowerCase() == 'raw'
        mzml: spectra.extension.toLowerCase() == 'mzml'
    }.set { spectra_inputs }

    THERMORAWFILEPARSER(spectra_inputs.raw)

    prepared_runs = spectra_inputs.mzml.mix(
        THERMORAWFILEPARSER.out.runs
    )

    if (params.openms_peakpicking.toString().toBoolean()) {
        OPENMS_PEAK_PICKER(prepared_runs)
        prepared_runs = OPENMS_PEAK_PICKER.out.runs
    }

    GENERATE_DECOY_DATABASE(
        validated_runs.first().map { run -> file(params.database, checkIfExists: true) },
        params.contaminant_database ? file(params.contaminant_database, checkIfExists: true) : []
    )

    prepared_runs
        .combine(GENERATE_DECOY_DATABASE.out.database)
        .set { comet_input }

    COMET(comet_input)

    PEPTIDE_INDEXER(
        COMET.out.runs,
        GENERATE_DECOY_DATABASE.out.database
    )

    PSM_FEATURE_EXTRACTOR(
        PEPTIDE_INDEXER.out.runs
    )

    PERCOLATOR(
        PSM_FEATURE_EXTRACTOR.out.runs
    )

    // Collect complete run records and sort them before extracting paired file lists.
    PERCOLATOR.out.runs
        .collect(flat: false)
        .map { runs ->
            def orderedRuns = runs.sort { a, b ->
                a[0].id.toString() <=> b[0].id.toString()
            }
            tuple(orderedRuns[0][0].silac_labels, orderedRuns)
        }
    .set { ms1_runs }

    //restructuring collected runs into form the MS1 workflow needs
    //run[1] = mzML
    //run[2] = idparquet directory bundle
    ms1_runs.map { labels, runs ->
        tuple(
            labels,
            runs.collect { run -> run[1] },
            runs.collect { run -> run[2] }
        )
    }.set { ms1_input }

    MS1_LABELED_WORKFLOW(
    ms1_input,
    CREATE_INPUT_CHANNEL.out.experimental_design,
    GENERATE_DECOY_DATABASE.out.database,
    params.enable_qpx.toString().toBoolean()
    )

    if (params.enable_qpx.toString().toBoolean()) {

        QPX_CONVERT(
            MS1_LABELED_WORKFLOW.out.consensus,
            CREATE_INPUT_CHANNEL.out.source_sdrf,
            GENERATE_DECOY_DATABASE.out.database
        )

        if (params.enable_pmultiqc.toString().toBoolean()) {
            ch_report_inputs = QPX_CONVERT.out.qpx.flatMap {
                directory -> files("${directory}/*.parquet", checkIfExists: true)
            }
            .mix(CREATE_INPUT_CHANNEL.out.source_sdrf)
            .mix(CREATE_INPUT_CHANNEL.out.experimental_design)
            .mix(MS1_LABELED_WORKFLOW.out.mztab)
            .mix(Channel.value(file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true)))
            .collect()
            SUMMARY_PIPELINE(ch_report_inputs)
        }
    }
}
