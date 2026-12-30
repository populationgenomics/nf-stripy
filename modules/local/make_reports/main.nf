/*
 * One SG's subset reports, one per report type it still needs (make_stripy_reports.py, unchanged logic), then its
 * stripy record spec: the full current state, new and carried-forward outputs (bin/stripy_record.py). Runs with
 * no reports needed too, for an SG whose new JSON still needs a record.
 */
process MAKE_REPORTS {
    tag "${meta.id}"

    input:
    tuple val(meta), path(stripy_json), path(stripy_log)  // stripy_log: [] when the JSON is reused
    path templates, stageAs: 'templates/*'  // results_template.html and population_chart.js
    path population           // params.stripy_population (STRipy catalog population data), for the reports' population charts
    val loci_lists            // [report type: [loci]], the types this SG needs
    val subset_svg_flag
    val loci_version
    val sequencing_type
    val ar_guid

    output:
    tuple val(meta), path("${meta.id}.record.json"), emit: record
    path "${meta.id}__*.html", optional: true, emit: reports

    script:
    // one command per line: no multi-line text is interpolated, so Nextflow's indent stripping can't shift anything
    def reports = meta.reportsNeeded.collect { type ->
        "make_stripy_reports.py --input_json ${stripy_json} --report_type ${type} --external_id ${shellQuote(meta.externalId)} " +
            "--loci_list ${loci_lists[type].join(' ')} --output ${meta.id}__${type}.html --log_file reports.log " +
            "--subset_svg_flag ${subset_svg_flag} --template templates/results_template.html " +
            "--population ${population} --chart_js templates/population_chart.js"
    }.join('\n')
    """
    ${setup(meta, loci_lists)}

    ${reports}

    ${recordCommand(meta, stripy_json, stripy_log, sequencing_type, ar_guid, loci_version)}
    """

    stub:
    // the reports are placeholders, but each gets the log line make_stripy_reports.py would write, so the record
    // spec comes from the real stripy_record.py
    def reports = meta.reportsNeeded.collect { type ->
        "touch ${meta.id}__${type}.html && printf '%s\\t%s\\tEXT\\t01.01.2026 00:00:00\\tNone\\t\\n' ${meta.id} ${type} >> reports.log"
    }.join('\n')
    """
    ${setup(meta, loci_lists)}

    ${reports}

    ${recordCommand(meta, stripy_json, stripy_log, sequencing_type, ar_guid, loci_version)}
    """
}

// the inputs stripy_record.py reads: the loci lists, and the previous record (empty if none)
def setup(meta, loci_lists) {
    def previous = meta.previous ? groovy.json.JsonOutput.toJson(meta.previous) : ''
    "printf '%s' ${shellQuote(groovy.json.JsonOutput.toJson(loci_lists))} > loci_lists.json && " +
        "printf '%s' ${shellQuote(previous)} > previous.json && touch reports.log"
}

// one line, for the same reason as the report commands
def recordCommand(meta, stripy_json, stripy_log, sequencing_type, ar_guid, loci_version) {
    def report_args = meta.reportsNeeded.collect { type -> "${type}=${meta.reports[type]}" }.join(' ')
    [
        'stripy_record.py',
        "--sg-id ${meta.id} --dataset ${meta.dataset} --project ${meta.project}",
        "--sequencing-type ${sequencing_type} --ar-guid ${ar_guid}",
        "--json ${meta.json} --html ${meta.html} --stripy-json ${stripy_json}",
        stripy_log ? "--stripy-log ${stripy_log}" : '',
        meta.previous ? '--previous previous.json' : '',
        report_args ? "--report ${report_args}" : '',
        "--report-log reports.log --loci-lists loci_lists.json --loci-version ${loci_version}",
        "--output ${meta.id}.record.json",
    ].findAll { part -> part }.join(' ')
}

// a value as one single-quoted shell word
def shellQuote(value) {
    "'" + value.toString().replace("'", "'\\''") + "'"
}
