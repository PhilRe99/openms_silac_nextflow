# OpenMS SILAC Nextflow prototype

Nextflow DSL2 workflow for DDA peptide identification and MS1 SILAC
quantification with OpenMS. It accepts SDRF metadata, Thermo RAW or mzML files,
and a target-only FASTA. Integration into quantms is a longer-term goal.

The workflow validates metadata, resolves SILAC chemistry, prepares spectra,
searches with Comet, indexes peptides, rescores with Percolator, and runs
`MS1LabeledWorkflow`. Identification uses native `.idparquet` bundles;
quantification produces mzTab and consensusXML, with optional QPX output.

## Setup

Requirements: Nextflow **25.10.0+**, a compatible Java runtime, and Docker.
OpenMS is pinned by digest in [nextflow.config](nextflow.config) to a **3.7
development build**, revision `3e0a899` (nightly built November 27, 2026).
The current wrapper requires this newer CLI: selecting `842adef` via
`--openms_container` alone fails because four MS1 options are unsupported there.
Historical comparisons use the retained
[old-build configuration overlay](results/end_to_end_comparison_20261104/old.config).

All six images are published and pinned by digest in
[nextflow.config](nextflow.config): OpenMS, QPX, and the biocontainers images
for SDRF-pipelines 0.1.7, ThermoRawFileParser 1.4.5, Python 3.11 and pMultiQC
0.0.48. Nextflow pulls them on first use; no local image builds are needed.
Override any of them with the matching `--*_container` parameter. Enable
containers with `-profile docker` (or `apptainer` / `singularity`).

SDRF validation checks the file structure against the `ms-proteomics` template
and skips ontology-term lookups (`--skip-ontology`), so it needs no network or
ontology cache.

QPX conversion is enabled by default. QPX uses the public `ghcr.io/bigbio/qpx`
image pinned by digest in `--qpx_container` and runs
`qpxc convert openms-consensus`, the converter quantms uses. The pinned build
is QPX `main` at `2dadc0e` (published under the `dev` tag); released QPX 1.3.0
labels SILAC quantities as label-free and drops the heavy/light ratios.
pMultiQC reporting is off by default: the published pMultiQC 0.0.48 merges the
SILAC channels of a run in its sample views (light and heavy get identical
distributions), so those panels are not reliable for SILAC. Enable it with
`--enable_pmultiqc true` if the run-level panels are useful.

## Run

Supply an SDRF whose spectral filenames match the input directory and a
**target-only FASTA** for the organism. The workflow generates decoys.

For mzML inputs:

```bash
nextflow run . -profile docker \
    --input /path/to/study.sdrf.tsv \
    --mzml_dir /path/to/mzml \
    --database /path/to/targets.fasta \
    --outdir results/study \
    -resume
```

For Thermo RAW inputs:

```bash
nextflow run . -profile docker,low_memory \
    --input /path/to/study.sdrf.tsv \
    --spectra_dir /path/to/raw \
    --convert_raw \
    --database /path/to/targets.fasta \
    --outdir results/study_raw \
    -resume
```

`--spectra_dir` takes precedence over `--mzml_dir`. RAW conversion uses native
Thermo centroiding. For high-resolution profile mzML, add
`--openms_peakpicking true`; optionally restrict it with `--peakpicking_ms_levels 2`.
Already centroided mzML needs no additional picking. mzXML is unsupported.

Each invocation requires **one compatible SILAC chemistry**; process duplex
and triplex subsets separately. Chemistry definitions are in
[assets/silac_chemistry.json](assets/silac_chemistry.json).
The SDRF must declare the isotope labels of each run as variable modification
parameters (e.g. `NT=Label:13C(6)15N(2);AC=UNIMOD:259;TA=K;MT=Variable`); they
are checked against the chemistry file, and a run without them stops. If the
chemistry is known from another source, `--silac_allow_undeclared_labels true`
uses the chemistry file unchecked; each run's `sdrf/silac_config_*.json` records
`chemistry_source` (`sdrf_declared` or `chemistry_file_unchecked`).

**Comet fragment settings.** As in quantms, each run's SDRF
`comment[fragment mass tolerance]` decides Comet's instrument mode, so the SDRF
must give a tolerance that matches the analyzer that recorded the MS2 spectra
(a missing column is read as 20 ppm by sdrf-pipelines; `not available` stops):

| SDRF fragment tolerance | `-instrument` | `-fragment_mass_tolerance` | `-fragment_bin_offset` |
| --- | --- | --- | --- |
| below 50 ppm | `high_res` | 0.015 Da | 0.0 |
| 50 ppm or more | `low_res` | 0.50025 Da | 0.4 |
| 0.05 Da or less | `high_res` | the SDRF value | 0.0 |
| above 0.05 Da | `low_res` | 0.50025 Da | 0.4 |

Comet's bin is twice `-fragment_mass_tolerance`. Two deviations from quantms:
- quantms passes a Da tolerance to Comet as given. Here a `low_res` tolerance
  from the SDRF becomes Comet's 0.50025 Da (a 1.0005 Da bin, matching the
  spacing of peptide fragment masses): on PXD001963 ion-trap data, the SDRF's
  0.5 Da as given (a 1.0 Da bin) gave 14 % fewer target PSMs (67,158 vs 78,455).
- Comet runs without `-force`, so an inconsistent combination of explicit
  settings stops (CometAdapter needs a bin of at least 0.8 Da with an offset
  above 0.2 for `low_res`, and at most 0.1 Da with an offset of at most 0.1 for
  `high_res`).

`--comet_fragment_mass_tolerance` (Da, used as given) replaces the SDRF value for
every run and so also sets the mode: `0.02` gives `high_res` with offset 0.0,
`0.50025` gives `low_res` with offset 0.4. There is no `--instrument`: in quantms
it changes only the mode, which without `-force` makes Comet stop whenever it
disagrees with the tolerance. `--comet_fragment_bin_offset` overrides the offset.
Each run's `sdrf/silac_config_*.json` records the result under
`comet_fragment_settings`.
A wrong SDRF tolerance gives a wrong mode without a warning: an Orbitrap MS2
dataset annotated with 0.8 Da is searched as `low_res`. Correct the SDRF or set
`--comet_fragment_mass_tolerance 0.02`.

Precursor tolerance and enzyme come from the SDRF. The enzyme is used by Comet;
decoy generation and Percolator assume trypsin.
`--contaminant_database FILE` adds a contaminant FASTA to the target database
before decoy generation. Prefix its accessions with `CONT_` so pMultiQC flags them.

## Outputs and settings

Outputs are published directly under `--outdir`. Use a separate output
directory for each study, for example `--outdir results/my_study`.

```text
OUTDIR/
├── sdrf/
│   ├── study.sdrf.tsv
│   ├── study.sdrf_openms_design.tsv
│   ├── study.sdrf_config.tsv
│   ├── silac_chemistry.json
│   └── silac_config_<run-id>.json
├── quant_tables/
│   ├── experiment.mzTab
│   └── experiment.consensusXML
├── qpx/                         # converted QPX dataset, enabled by default
├── qpx_native/                  # OpenMS's own QPX tables, with QPX
└── pmultiqc/                    # with --enable_pmultiqc true
    ├── *.html
    └── *_data/
```

With `--enable_qpx true`, the workflow converts the consensusXML and SDRF into a
QPX dataset (`qpx/`), using the search database to fill protein properties. It
also publishes the QPX tables that `MS1LabeledWorkflow` writes itself
(`qpx_native/`, without SDRF metadata). The converted dataset keeps all PSM
identities and heavy/light protein ratios, but it currently fails strict PSM
validation (some PSM labels are missing from their linked features), drops the
ratio-count annotations, and reports a unique-peptide intensity sum as the
protein quantity. Keep the mzTab and consensusXML companions for native
quantities and peptide-level targeted/requantified evidence.
The report consumes the converted QPX and matching design/SDRF/mzTab context.
[assets/multiqc_config.yml](assets/multiqc_config.yml) supplies report identity
and file-recognition patterns; no quantms logo is staged. Its title also
determines the HTML/data basename in the tested MultiQC version. Report plots
summarize the available evidence; they do not establish native-ratio accuracy.

Reporting is off by default and requires QPX. Use `--enable_qpx false` to skip
both stages.
Intermediate mzML and idparquet bundles stay in `work/`. Keep `work/` and
`.nextflow/` to reuse completed tasks with `-resume`.

Key defaults are in [nextflow.config](nextflow.config); OpenMS command options
are in [conf/modules.config](conf/modules.config).

| Parameter | Default |
| --- | --- |
| `--cpus` | `2`: per-task CPU cap for local runs (labels request up to 12; see Resources) |
| `--contaminant_database` | none |
| `--comet_clip_nterm_methionine` | `true` (enables initiator-Met excision in Comet) |
| `--comet_fragment_mass_tolerance` / `--comet_fragment_bin_offset` | from the SDRF fragment tolerance (see Comet fragment settings) |
| `--psm_fdr` / `--protein_level_fdr_cutoff` | `0.01` / `0.01` |
| `--silac_reference_channel` | `1` (channels numbered from 1) |
| `--silac_min_ratio_count` | `2` |
| `--silac_normalize_ratios` | `false` |
| `--silac_knock_out` / `--silac_requantify` | `true` / `true` |
| `--silac_join_channels` | `true` |
| `--allowed_missed_cleavages` | `2` (Comet) |
| `--silac_max_labelled_aas` | `2` (up to 3 labelled residues per peptide; for trypsin keep it equal to `--allowed_missed_cleavages`, which only Comet uses) |
| `--silac_targeted_quantification` | `true` |
| `--silac_requantify_min_correlation` | `0.5` |
| `--silac_requantify_correlation_ratio` | `0.3` |
| `--silac_id_mz_reference` | `peptide` |
| `--silac_match_between_runs` | `false` |
| `--openms_peakpicking` | `false` |
| `--enable_qpx` / `--enable_pmultiqc` | `true` / `false` |

Targeted quantification is on by default; it extracts identified peptides
without a detected multiplet. Disable it with
`--silac_targeted_quantification false` for the conservative setting. Retain mzTab and consensusXML: they preserve peptide-level
targeted and re-quantified evidence counts that QPX feature tables do not carry.
Of the QPX outputs, only the protein-group table in `qpx_native/` retains the
corresponding protein-level counts.

The `low_memory` profile runs one task at a time.
The `test_duplex` and `test_triplex` profiles require local fixtures and data
that are absent from a fresh clone.

### Resources and cluster runs

Processes request CPUs, memory and time through the quantms labels in
[conf/base.config](conf/base.config) (`process_single` to `process_high`); a
task killed for memory or time is retried once with doubled requests. Locally,
`process.resourceLimits` in [nextflow.config](nextflow.config) caps every
request at `--cpus` CPUs, 12 GB and 24 h, and Docker enforces the memory cap.
Execution timeline, report and trace are written to `<outdir>/pipeline_info/`.

The engine profiles `docker`, `singularity` and `apptainer` follow quantms.
For SLURM, combine the `cluster`
profile ([conf/cluster.config](conf/cluster.config), adapted from quantms's
`pride_codon_slurm.config`) with `apptainer` or `singularity`:

```bash
nextflow run . -profile cluster,apptainer \
    --slurm_queue <partition> \
    --input /path/to/study.sdrf.tsv --mzml_dir /path/to/mzml \
    --database /path/to/targets.fasta --outdir results/study -resume
```

Use `cluster,singularity` where only Singularity is installed; `-profile cluster`
without one of these engines stops before submitting jobs. Nextflow pulls
the published images once on the node running Nextflow; set
`NXF_APPTAINER_CACHEDIR` (or `NXF_SINGULARITY_CACHEDIR`) to shared storage so
jobs reuse the converted images. Pass accounts or other sbatch flags with
`--slurm_options='--account=<project>'`. Use the `=` form: Nextflow drops a
single value that starts with `--` when it is given as a separate argument.

`resourceLimits`, `executor.queueSize` and `executor.submitRateLimit` in that
file are placeholders: set them to the target cluster's node limits and policy.
As in quantms, the experiment-wide MS1 step requests 72 GB and 12 CPUs below
200 runs and 250 GB and 24 CPUs from 200 runs, scaled by the attempt number.
Failed tasks are retried up to three times for the exit codes quantms retries on
the PRIDE cluster, except exit 1 (usually a deterministic tool error); other
errors let running jobs finish so `-resume` can reuse them. Every request is capped by `resourceLimits`, so a retry beyond the
node size gets no more memory.

## Local analysis and maintenance

Published mzTab and consensusXML retain native quantities and evidence for
downstream analysis. Local analysis prototypes are retained under
`bin/legacy/`; compatibility with the current output layout remains unverified.

Data, results, investigation reports, tests, and standalone analysis prototypes
remain local and Git-ignored. A fresh clone contains the processing workflow
and curated metadata, but lacks those local materials.

For failed tasks, inspect `.command.sh`, `.command.out`, and `.command.err` in
the task's `work/` directory. Preview cache cleanup with
`bash bin/cleanup_run.sh`; after stopping active runs, use `--delete` to remove
execution caches. Published results and inputs are retained; old runs can no
longer be resumed.

## Scientific scope

This is a prototype with dataset-specific validation. Missing ratios and
quantitative biases remain unresolved; reported coverage does not establish
accuracy. Keep the pinned scientific baseline; further attrition experiments
are paused by default. Phosphosite localization and quantms integration remain
separate work.

Historical multithreaded runs on earlier OpenMS builds showed small peptide-ratio
differences. The nightly dependency evaluation used retained IDs and one thread;
it does not establish end-to-end identification equivalence for the new build.
A completed old/new comparison from fresh searches covered E. coli duplex and
triplex, with all 56 tasks successful. Identification populations differ slightly
after rescoring. A separate duplex check established bounded one-/two-thread
replay; this does not establish reproducibility across all datasets.
Shared Percolator input preparation changed despite unchanged
external search/rescoring binaries. OpenMS also records a hardcoded Percolator
version of 3.07; the pinned image contains Percolator 3.06.0.
