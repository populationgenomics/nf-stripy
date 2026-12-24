/*
 * A dataset's index page over every SG with a stripy record (make_stripy_index.py, unchanged logic), from inputs
 * rebuilt out of the records' meta (bin/index_inputs.py). Reads no STRipy files. publishDir writes it twice:
 * versioned, and latest.
 */
process MAKE_INDEX {
    tag "${meta.dataset}"

    input:
    tuple val(meta), path(state)
    path templates, stageAs: 'templates/*'  // index.html.jinja and population_chart.js
    path population           // params.stripy_population (STRipy catalog population data), overlaid on the dataset distribution
    val sequencing_type
    val loci_version
    val ar_guid

    output:
    tuple val(meta), path("${meta.dataset}_index.html"), emit: index
    tuple val(meta), path('index.record.json'), optional: true, emit: record

    script:
    """
    printf '%s' ${shellQuote(groovy.json.JsonOutput.toJson(meta.lists))} > loci_lists.json

    index_inputs.py \\
        --state ${state} \\
        --loci-lists loci_lists.json \\
        --web-prefix ${meta.webRoot} \\
        --web-url ${meta.webUrl} \\
        --index-uri ${meta.index} \\
        --latest-uri ${meta.latest} \\
        --project ${meta.project} \\
        --sequencing-type ${sequencing_type} \\
        --loci-version ${loci_version} \\
        --ar-guid ${ar_guid}

    make_stripy_index.py \\
        --manifest manifest.tsv \\
        --dataset "\$(cat title.txt)" \\
        --output ${meta.dataset}_index.html \\
        --logfile reports.log \\
        --templates templates \\
        --distribution distribution.json \\
        --population ${population}
    """

    stub:
    // the page is a placeholder, but the record spec comes from the real index_inputs.py
    """
    printf '%s' ${shellQuote(groovy.json.JsonOutput.toJson(meta.lists))} > loci_lists.json

    index_inputs.py \\
        --state ${state} \\
        --loci-lists loci_lists.json \\
        --web-prefix ${meta.webRoot} \\
        --web-url ${meta.webUrl} \\
        --index-uri ${meta.index} \\
        --latest-uri ${meta.latest} \\
        --project ${meta.project} \\
        --sequencing-type ${sequencing_type} \\
        --loci-version ${loci_version} \\
        --ar-guid ${ar_guid}

    touch ${meta.dataset}_index.html
    """
}

// a value as one single-quoted shell word
def shellQuote(value) {
    "'" + value.toString().replace("'", "'\\''") + "'"
}
