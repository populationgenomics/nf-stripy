/*
 * Register one record spec as a Metamist analysis, once every file in it exists (bin/register.py). Included as
 * REGISTER_STRIPY, REGISTER_INDEX and REGISTER_JOINT_CALL. The URIs in the spec come from main.nf, built from the
 * same meta publishDir publishes with.
 */
process REGISTER_ANALYSIS {
    tag "${id}"

    input:
    tuple val(id), path(spec)
    val wait_minutes // how long to wait for every file to be published

    output:
    val id

    script:
    def attempts = wait_minutes * 6
    """
    # publishDir copies asynchronously, so the outputs may not be in GCS yet. A new python per check, as cpg_utils
    # caches what it finds for the life of the process
    for i in \$(seq ${attempts}); do
        python3 -c "import json, sys; from cpg_utils.existence_checks import exists; spec = json.load(open(sys.argv[1])); sys.exit(not all(map(exists, [spec['output'], *spec['secondary'].values()])))" \\
            ${spec} && break
        sleep 10
    done

    # fails (listing them) if any file is still missing
    register.py --spec ${spec}
    """

    stub:
    """
    echo register.py --spec ${spec}
    """
}
