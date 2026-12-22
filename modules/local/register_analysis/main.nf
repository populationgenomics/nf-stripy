/*
 * Register one record spec as a Metamist analysis, once every file in it exists (bin/register.py). Included as
 * REGISTER_STRIPY, REGISTER_INDEX and REGISTER_JOINT_CALL. The URIs in the spec come from main.nf, built from the
 * same meta publishDir publishes with.
 */
process REGISTER_ANALYSIS {
    tag "${id}"

    input:
    tuple val(id), path(spec)
    val wait_minutes

    output:
    val id

    script:
    """
    register.py --spec ${spec} --wait-minutes ${wait_minutes}
    """

    stub:
    """
    echo register.py --spec ${spec} --wait-minutes ${wait_minutes}
    """
}
