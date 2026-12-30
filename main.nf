/*
 * STRipy over Metamist cohorts or SGs: per-SG STRipy JSON and HTML, per-loci-list subset reports, and per

 * dataset a joint-call VCF. Metamist is the source of truth for inputs (CRAMs, existing stripy records) and the
 * record of outputs. See docs/PLAN.html and docs/IMPLEMENTATION.md.
 *
 * STRipy runs once per SG: an SG with a stripy record reuses its JSON (unless --rerun_stripy), and gets only the
 * report types in scope for its dataset that its record lacks. The joint call covers every SG in the dataset with
 * a stripy record, not only this run's.
 *
 * The index page is a separate workflow, stripy_index.nf: it overwrites published pages, which standard access
 * can't do.
 */

include { BUILD_SAMPLESHEET } from './modules/local/build_samplesheet'
include { RUN_STRIPY } from './modules/local/run_stripy'
include { MAKE_REPORTS } from './modules/local/make_reports'
include { DATASET_STATE } from './modules/local/dataset_state'
include { PARSE_GFF } from './modules/local/parse_gff'
include { JOINT_CALL } from './modules/local/joint_call'
include { REGISTER_ANALYSIS as REGISTER_STRIPY } from './modules/local/register_analysis'
include { REGISTER_ANALYSIS as REGISTER_JOINT_CALL } from './modules/local/register_analysis'
include { bucket; idList; metamistProject; stripyDir; toJson } from './modules/local/common'

/*
 * Types only: the defaults are in nextflow.config. STRipy settings and loci lists have none there: they come from
 * production-pipelines-configuration's config/nf-stripy/params.yaml, the run's params file.
 */
params {
    dataset: String
    sequencing_type: String
    accessLevel: String
    arGuid: String
    cohorts: String? // or a list, from a params file: see idList
    sgids: String?   // or a list, from a params file: see idList
    output_root: String?

    register: Boolean
    register_wait_minutes: Integer
    rerun_stripy: Boolean

    ref_fasta: String
    ref_fai: String
    stripy_analysis_type: String
    subset_svg_flag_threshold: Integer
    custom_bed_only: Boolean
    stripy_locus_list: String
    joint_call_loci_list: String
    stripy_config: Map
    stripy_dataset_config: Map

    loci_version: String
    custom_loci_bed: String?
    loci_list_datasets: Map
    loci_lists: Map

    gene_map: String
    stripy_population: String
    ensembl_gff3: String

    stripy_container: String
    base_container: String
}

// per-run records, in the analysis dataset: the sample sheet
def runDir() {
    "${bucket(params.dataset, '')}/stripy/runs/${params.arGuid}"
}

// the overrides merged over STRipy's own config.json: the dataset's, if it has any, else the standard ones.
// As cpg-flow-stripy: a dataset's config replaces the standard one, it isn't merged with it
def stripyConfig(ds) {
    groovy.json.JsonOutput.toJson(params.stripy_dataset_config[ds] ?: params.stripy_config)
}

// what the params block can't check
def validateParams() {
    if (!(params.sequencing_type in ['genome', 'exome'])) {
        error("--sequencing_type must be genome or exome, got '${params.sequencing_type}'")
    }
    if (!(params.accessLevel in ['full', 'standard', 'test'])) {
        error("--accessLevel must be full, standard or test, got '${params.accessLevel}'")
    }
    if (!(params.stripy_analysis_type in ['standard', 'extended'])) {
        error("--stripy_analysis_type must be standard or extended, got '${params.stripy_analysis_type}'")
    }
    if ([params.cohorts, params.sgids].count { input -> input } != 1) {
        error('Provide exactly one of --cohorts or --sgids')
    }
    def unknown = (params.loci_list_datasets.keySet() + [params.stripy_locus_list, params.joint_call_loci_list])
        .findAll { name -> !params.loci_lists.containsKey(name) }
    if (unknown) {
        error("No loci list in params.loci_lists for ${unknown}")
    }
    if (params.custom_bed_only && !params.custom_loci_bed) {
        error('--custom_bed_only needs --custom_loci_bed')
    }
}

/*
 * Fail before the sample sheet is built if this arGuid's run records already exist: arGuid is unique in
 * production, but set by hand while testing. A resumed run finds its own records there, so -resume skips it.
 */
def checkNoRunRecords() {
    if (workflow.resume) {
        return
    }
    def sheet = "${runDir()}/samplesheet.json"
    if (file(sheet).exists()) {
        error("Run records for arGuid ${params.arGuid} already exist. Launch with a new --arGuid:\n  ${sheet}")
    }
}

/*
 * A sample sheet row -> meta: what the SG needs, and where its outputs go. json and html are where this run
 * publishes a new JSON and raw HTML; a reused JSON stays where its record says (meta.previous.json).
 * Everything goes under stripy/ (exome/stripy/ for exomes), where cpg-flow-stripy wrote: the tool and its outputs are the same, only the
 * orchestration differs.
 */
def parseRow(r) {
    def mainDir = stripyDir(r.dataset, '')
    def webDir = stripyDir(r.dataset, 'web')
    def reportDir = "${webDir}/${params.loci_version}"
    [
        id: r.sg_id,
        dataset: r.dataset,
        project: r.project,
        externalId: r.external_id,
        sex: r.sex,
        cram: r.cram,
        crai: r.crai,
        ref: r.cram_ref ? cramRef(r.cram_ref) : [fasta: params.ref_fasta, fai: params.ref_fai],
        previous: r.previous,
        runStripy: r.run_stripy,
        reportsNeeded: r.reports_needed,
        stripyConfig: stripyConfig(r.dataset),
        mainDir: mainDir,
        webDir: webDir,
        reportDir: reportDir,
        json: "${mainDir}/${r.sg_id}.stripy.json".toString(),
        html: "${webDir}/${r.sg_id}.stripy.html".toString(),
        reports: r.reports_needed.collectEntries { type -> [(type): "${reportDir}/${r.sg_id}__${type}.html".toString()] },
    ]
}

/*
 * The reference a CRAM's analysis records (nf-align writes its CRAMs against its own reference, not
 * params.ref_fasta, so decoding them against the default would fail), with the .fai beside it
 */
def cramRef(fasta) {
    [fasta: fasta, fai: "${fasta}.fai".toString()]
}

/*
 * A dataset's joint call input: [meta, every stripy JSON, record spec], or null when it would repeat the last
 * one. The JSONs sit in Autoclass buckets, where each read costs, so the joint call only runs when this run made a
 * new JSON for the dataset, or the set of SGs with a stripy record differs from the set the last joint call linked.
 *
 * new_jsons, [[SG ID, JSON]], come straight from RUN_STRIPY: their published copies may not be there yet, or on a
 * rerun may still be the old ones. Only the other SGs' JSONs are read from where their records say.
 */
def jointCallInput(ds, state_file, new_jsons) {
    def state = new groovy.json.JsonSlurper().parseText(state_file.text)
    def sgs = state.records.keySet().sort()
    if (!sgs) {
        log.warn("${ds}: no SG has a stripy record, so no joint call")
        return null
    }
    def made = new_jsons.collectEntries { sg, json -> [(sg): json] }
    if (!sgs.any { sg -> made.containsKey(sg) } && state.joint_call_sgs != null && state.joint_call_sgs.sort() == sgs) {
        log.info("${ds}: joint call skipped, no new STRipy JSONs and the last one covers all ${sgs.size()} SGs with a stripy record")
        return null
    }
    def vcfDir = "${stripyDir(ds, '')}/joint_call/${params.arGuid}"
    def meta = [dataset: ds, vcfDir: vcfDir]
    def vcf = "${vcfDir}/joint_call.vcf.gz".toString()
    def record = toJson([
        project: metamistProject(ds),
        type: 'vcf',
        output: vcf,
        secondary: [index: "${vcf}.tbi".toString()],
        sgs: sgs,
        meta: [vcf_type: 'joint_call', vcf_subtype: 'stripy', dataset: ds, sequencing_type: params.sequencing_type, 'ar-guid': params.arGuid],
    ])
    [meta, sgs.collect { sg -> made[sg] ?: file(state.records[sg].json) }, record]
}

workflow {
    validateParams()
    checkNoRunRecords()

    // every run starts from a sheet built from Metamist. A resumed run takes it from the cache, so it carries on
    // with the same SGs and needs, even though Metamist now holds the records its first attempt registered
    def cohorts = params.cohorts ? idList(params.cohorts) : []
    def sgids = params.sgids ? idList(params.sgids) : []
    def sheet = BUILD_SAMPLESHEET(
        params.accessLevel,
        params.sequencing_type,
        cohorts,
        sgids,
        toJson(params.loci_list_datasets),
        params.rerun_stripy,
        runDir(),
    )
    def rows = sheet.splitJson().map { r -> parseRow(r) }

    // SGs with nothing new to make go no further than the dataset state
    def todo = rows
        .filter { meta -> meta.runStripy || meta.reportsNeeded }
        .branch { meta ->
            run: meta.runStripy
            reuse: true
        }

    // STRipy's built-in loci (none with --custom_bed_only), plus the custom BED's
    def custom_bed = params.custom_loci_bed ? file(params.custom_loci_bed) : []
    def builtin_loci = params.custom_bed_only ? [] : params.loci_lists[params.stripy_locus_list]
    RUN_STRIPY(
        todo.run.map { meta -> [meta, file(meta.cram), file(meta.crai), file(meta.ref.fasta), file(meta.ref.fai)] },
        custom_bed,
        builtin_loci,
        params.stripy_analysis_type,
    )

    // each SG's new JSON (with STRipy's flag log for its outlier meta), or its record's JSON
    def jsons = RUN_STRIPY.out.json.mix(todo.reuse.map { meta -> [meta, file(meta.previous.json), []] })
    MAKE_REPORTS(
        jsons,
        files("${projectDir}/assets/templates/{results_template.html,population_chart.js}", checkIfExists: true),
        file(params.stripy_population, checkIfExists: true),
        params.loci_lists,
        params.subset_svg_flag_threshold,
        params.loci_version,
        params.sequencing_type,
        params.arGuid,
    )

    if (params.register) {
        REGISTER_STRIPY(MAKE_REPORTS.out.record.map { meta, spec -> [meta.id, spec] }, params.register_wait_minutes)
    }

    // every dataset in the run, once all its SGs' records are built: this run's records overlay Metamist's. For
    // the joint call
    def datasets = rows.map { meta -> [meta.dataset, metamistProject(meta.dataset)] }.unique()
    def records = MAKE_REPORTS.out.record.map { meta, spec -> [meta.dataset, spec] }.groupTuple()
    def states = DATASET_STATE(
        datasets.join(records, remainder: true).map { ds, project, specs -> [ds, project, specs ?: []] },
        params.sequencing_type,
    )

    // built once, into the common references, if it isn't there yet
    def gene_map = file(params.gene_map).exists()
        ? channel.value(file(params.gene_map))
        : PARSE_GFF(file(params.ensembl_gff3), params.gene_map)
    // a dataset whose state failed has new JSONs but no state, and gets no joint call
    def new_jsons = RUN_STRIPY.out.json.map { meta, json, _log -> [meta.dataset, [meta.id, json]] }.groupTuple()
    JOINT_CALL(
        states
            .join(new_jsons, remainder: true)
            .filter { _ds, state, _made -> state != null }
            .map { ds, state, made -> jointCallInput(ds, state, made ?: []) }
            .filter { input -> input != null },
        gene_map,
        params.loci_lists[params.joint_call_loci_list],
    )

    if (params.register) {
        REGISTER_JOINT_CALL(JOINT_CALL.out.record.map { meta, spec -> [meta.dataset, spec] }, params.register_wait_minutes)
    }
}
