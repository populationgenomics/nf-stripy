/*
 * Every STRipy JSON in a dataset -> one multi-sample VCF (stripy_to_vcf.py, unchanged logic), bgzipped and tabix
 * indexed (with pysam: STRipy's image has no tabix), once every JSON exists. Plus its record spec: type vcf, the
 * .tbi as secondary file index, linked to every SG in the VCF.
 */
process JOINT_CALL {
    tag "${meta.dataset}"

    input:
    tuple val(meta), path(jsons, stageAs: 'jsons/*', arity: '1..*'), val(record)  // record: the record spec, as JSON
    path gene_map
    val loci                  // only these loci are written
    val wait_minutes          // how long to wait for every JSON to be published

    output:
    tuple val(meta), path('joint_call.vcf.gz'), path('joint_call.vcf.gz.tbi'), emit: vcf
    tuple val(meta), path('joint_call.record.json'), emit: record

    script:
    def attempts = wait_minutes * 6
    """
    # publishDir copies asynchronously, so this run's JSONs may not be published yet: a missing one is a dangling link
    missing_jsons() {
        for json in jsons/*; do
            [ -e "\$json" ] || echo "\$json"
        done
    }
    for i in \$(seq ${attempts}); do
        [ -z "\$(missing_jsons)" ] && break
        sleep 10
    done
    missing=\$(missing_jsons)
    if [ -n "\$missing" ]; then
        echo "STRipy JSONs still missing after ${wait_minutes} minutes, so no joint call:" >&2
        echo "\$missing" >&2
        exit 1
    fi

    stripy_to_vcf.py \\
        --json ${jsons.join(' ')} \\
        --output joint_call.vcf.gz \\
        --mapping ${gene_map} \\
        --loci ${loci.join(' ')}
    python3 -c "import pysam; pysam.tabix_index('joint_call.vcf.gz', preset='vcf', force=True)"

    printf '%s' ${shellQuote(record)} > joint_call.record.json
    """

    stub:
    """
    touch joint_call.vcf.gz joint_call.vcf.gz.tbi
    printf '%s' ${shellQuote(record)} > joint_call.record.json
    """
}

// a value as one single-quoted shell word
def shellQuote(value) {
    "'" + value.toString().replace("'", "'\\''") + "'"
}
