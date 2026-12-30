/*
 * STRipy over one SG's CRAM, as cpg-flow-stripy's run_stripy_pipeline: the image's config.json patched with jq (meta.stripyConfig),
 * the CRAM linked as <sg>__<external id>.cram beside both index names. Google Batch stages gs:// inputs over
 * gcsfuse, so STRipy reads only the regions it needs, never the whole CRAM.
 */
process RUN_STRIPY {
    tag "${meta.id}"

    input:
    // fasta and fai: the reference the CRAM was written against (its analysis's ref_fasta, else params.ref_fasta)
    tuple val(meta), path(cram), path(crai), path(fasta, stageAs: 'ref/*'), path(fai, stageAs: 'ref/*')
    path custom_bed          // [] for none
    val loci                 // loci for --locus; empty for custom BED loci only
    val analysis_type        // standard | extended

    output:
    tuple val(meta), path("${meta.id}.stripy.json"), path("${meta.id}.stripy.log.txt"), emit: json
    path "${meta.id}.stripy.html", emit: html

    script:
    def name = "${meta.id}__${meta.externalId.replaceAll(/[^A-Za-z0-9._-]/, '_')}"
    def sex = meta.sex ? "--sex ${meta.sex}" : ''
    def custom = custom_bed ? "--custom ${custom_bed}" : ''
    def locus = loci ? "--locus ${loci.join(',')}" : ''
    """
    stripy_dir=/usr/local/bin/stripy-pipeline
    jq --argjson p ${shellQuote(meta.stripyConfig)} '. * \$p' \$stripy_dir/config.json > config.json
    cat config.json

    ln -s ${cram} ${name}.cram
    ln -s ${crai} ${name}.crai
    ln -s ${crai} ${name}.cram.crai

    mkdir out
    rc=0
    # -u: unbuffered, so a killed STRipy's log shows how far it really got
    python3 -u \$stripy_dir/stri.py \\
        --genome hg38 \\
        --reference ${fasta} \\
        ${sex} \\
        --output out/ \\
        --input ${name}.cram \\
        --logflags ${meta.id}.stripy.log.txt \\
        --config config.json \\
        --analysis ${analysis_type} ${custom} ${locus} || rc=\$?

    # stri.py exits 1 when the kernel kills one of its tools (ExpansionHunter, REViewer) for memory, which would
    # hide the OOM from the retry rule; report any OOM kill in this container as 137 so it retries on a bigger VM
    # peak memory and OOM count, for sizing the machine
    echo "STRipy exit \$rc; memory.peak \$(cat /sys/fs/cgroup/memory.peak 2>/dev/null || echo unknown) bytes; \$(grep oom /sys/fs/cgroup/memory.events 2>/dev/null | tr '\\n' ' ')" >&2
    if [ \$rc -ne 0 ]; then
        oom=\$(awk '\$1 == "oom_kill" {print \$2}' /sys/fs/cgroup/memory.events 2>/dev/null || true)
        if [ "\${oom:-0}" -gt 0 ]; then
            echo "STRipy failed (exit \$rc) after \$oom OOM kill(s); exiting 137 to retry with more memory" >&2
            exit 137
        fi
        exit \$rc
    fi

    # cpg-flow wrote an empty JSON when STRipy made none; failing keeps an empty one from being registered
    mv out/${name}.cram.json ${meta.id}.stripy.json
    mv out/${name}.cram.html ${meta.id}.stripy.html
    touch ${meta.id}.stripy.log.txt
    """

    stub:
    """
    echo '{}' > ${meta.id}.stripy.json
    touch ${meta.id}.stripy.html ${meta.id}.stripy.log.txt
    """
}

// a value as one single-quoted shell word
def shellQuote(value) {
    "'" + value.toString().replace("'", "'\\''") + "'"
}
