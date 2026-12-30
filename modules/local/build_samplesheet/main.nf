// cohorts or SG IDs -> one JSON object per SG, with what the run still has to make for it; see bin/build_samplesheet.py
process BUILD_SAMPLESHEET {
    tag "${access_level}"

    input:
    val access_level
    val sequencing_type
    val cohorts
    val sgids
    val scope        // JSON {report type: [datasets]}
    val rerun_stripy
    val run_dir      // only read by publishDir (conf/base.config)

    output:
    path 'samplesheet.json'

    script:
    """
    printf '%s' ${shellQuote(scope)} > scope.json

    build_samplesheet.py \\
        --access-level ${access_level} \\
        --sequencing-type ${sequencing_type} \\
        ${idArgs(cohorts, sgids)} \\
        --scope scope.json \\
        ${rerun_stripy ? '--rerun-stripy' : ''} \\
        --output samplesheet.json
    """

    stub:
    // stub runs have no Metamist, so a test config hands over a prepared sheet. The IDs are printed for the tests
    def prepared = task.ext.stub_samplesheet
    """
    echo '${idArgs(cohorts, sgids)}'
    ${prepared ? "cp ${prepared} samplesheet.json" : "echo '[]' > samplesheet.json"}
    """
}

// exactly one of cohorts and sgids is non-empty
def idArgs(cohorts, sgids) {
    cohorts ? "--cohorts ${cohorts.join(' ')}" : "--sgids ${sgids.join(' ')}"
}

// a value as one single-quoted shell word
def shellQuote(value) {
    "'" + value.toString().replace("'", "'\\''") + "'"
}
