/*
 * STRipy index pages - a separate workflow from main.nf
 * ======================================================
 *
 * From the stripy records registered in Metamist (main.nf), overwrites per dataset:
 *
 *     gs://cpg-<dataset>-main-web/stripy/<loci_version>/<dataset>_index.html   (versioned)
 *     gs://cpg-<dataset>-main-web/stripy/<dataset>_index.html                  (latest)
 *
 * (exomes: under exome/stripy/) and registers the versioned page as a dataset_report (report_type index, report_subtype stripy), linked to every
 * SG on it. The page covers every SG in the dataset with a stripy record, showing the report types in scope for the
 * dataset now, with missing loci measured against the current lists. It reads no STRipy files, only record meta.
 *
 * Both pages are overwritten in place, which standard access can't do, so this runs only at the full access level,
 * or at test (the -test-web bucket and <dataset>-test project).
 *
 * Usage, with production-pipelines-configuration's config/nf-stripy/params.yaml as the params file:
 *     analysis-runner seqera --dataset rdnow --access-level full --main-script stripy_index.nf --params-file ...
 *     nextflow run stripy_index.nf -params-file params.yaml --dataset rdnow --accessLevel full
 *
 * --index_datasets CPG,DATASETS indexes datasets other than the run's own (params.dataset).
 */

include { DATASET_STATE } from './modules/local/dataset_state'
include { MAKE_INDEX } from './modules/local/make_index'
include { REGISTER_ANALYSIS as REGISTER_INDEX } from './modules/local/register_analysis'
include { indexMeta; metamistProject } from './modules/local/common'

/*
 * Types only: the defaults are in nextflow.config, and the loci lists come from the params file. Both are shared
 * with main.nf; the params only main.nf reads aren't declared here.
 */
params {
    dataset: String
    index_datasets: String? // or a list, from a config file; default: dataset
    sequencing_type: String
    accessLevel: String
    arGuid: String
    output_root: String?

    register: Boolean
    register_wait_minutes: Integer

    loci_version: String
    loci_list_datasets: Map
    loci_lists: Map

    base_container: String
    stripy_population: String

}

workflow {
    if (!(params.accessLevel in ['full', 'test'])) {
        error("stripy_index.nf overwrites published pages, so only runs with --accessLevel full or test (got '${params.accessLevel}')")
    }
    if (!(params.sequencing_type in ['genome', 'exome'])) {
        error("--sequencing_type must be genome or exome, got '${params.sequencing_type}'")
    }
    def datasets = params.index_datasets
        ? ((params.index_datasets instanceof List) ? params.index_datasets : params.index_datasets.toString().tokenize(', '))
        : [params.dataset]

    // no records from this run to overlay: the state is Metamist's alone
    def states = DATASET_STATE(
        channel.fromList(datasets).map { ds -> [ds, metamistProject(ds), []] },
        params.sequencing_type,
    )

    MAKE_INDEX(
        states.map { ds, state -> [indexMeta(ds), state] },
        files("${projectDir}/assets/templates/{index.html.jinja,population_chart.js}", checkIfExists: true),
        file(params.stripy_population, checkIfExists: true),
        params.sequencing_type,
        params.loci_version,
        params.arGuid,
    )

    if (params.register) {
        REGISTER_INDEX(MAKE_INDEX.out.record.map { meta, spec -> [meta.dataset, spec] }, params.register_wait_minutes)
    }
}
