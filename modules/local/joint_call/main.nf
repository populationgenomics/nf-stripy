/*
 * Every STRipy JSON in a dataset -> one multi-sample VCF (stripy_to_vcf.py, unchanged logic), bgzipped and tabix
 * indexed (with pysam: STRipy's image has no tabix), if every JSON exists. Plus its record spec: type vcf, the
 * .tbi as secondary file index, linked to every SG in the VCF.
 */
process JOINT_CALL {
    tag "${meta.dataset}"

    input:
    tuple val(meta), path(jsons, stageAs: 'jsons/*', arity: '1..*'), val(record)  // record: the record spec, as JSON
    path gene_map
    val loci                  // only these loci are written

    output:
    tuple val(meta), path('joint_call.vcf.gz'), path('joint_call.vcf.gz.tbi'), emit: vcf
    tuple val(meta), path('joint_call.record.json'), emit: record

    script:
    """
    # a missing input is a dangling link: a record pointing at a JSON that isn't there. List them all before starting
    missing=\$(for json in jsons/*; do [ -e "\$json" ] || echo "\$json"; done)
    if [ -n "\$missing" ]; then
        echo "Missing STRipy JSONs, so no joint call:" >&2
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
