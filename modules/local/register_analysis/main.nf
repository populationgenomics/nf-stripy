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
    # caches what it finds for the life of the process. The check exits 3 while a file is missing; any other failure
    # (e.g. no GCS access) is no reason to wait, so it stops the task at once with the check's own error
    for i in \$(seq ${attempts}); do
        rc=0
        python3 -c "import json, sys; from cpg_utils.existence_checks import exists; spec = json.load(open(sys.argv[1])); sys.exit(0 if all(map(exists, [spec['output'], *spec['secondary'].values()])) else 3)" \\
            ${spec} || rc=\$?
        if [ \$rc -eq 0 ]; then
            break
        elif [ \$rc -ne 3 ]; then
            echo "Existence check failed (exit \$rc), not waiting for files" >&2
            exit \$rc
        fi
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
