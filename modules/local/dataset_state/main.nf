// a whole dataset's STRipy records, participant metadata and last joint call; see bin/dataset_state.py
process DATASET_STATE {
    tag "${dataset}"

    input:
    tuple val(dataset), val(project), path(records, stageAs: 'records/*', arity: '0..*')  // this run's record specs, maybe none
    val sequencing_type

    output:
    tuple val(dataset), path("${dataset}.state.json")

    script:
    """
    dataset_state.py \\
        --dataset ${dataset} \\
        --project ${project} \\
        --sequencing-type ${sequencing_type} \\
        ${records ? "--records ${records.join(' ')}" : ''} \\
        --output ${dataset}.state.json
    """

    stub:
    // no Metamist: a test config can hand over a prepared state (stub_state). Otherwise the state is this run's
    // records only, and a test config can set the last joint call's SGs
    if (task.ext.stub_state) {
        return "cp ${task.ext.stub_state} ${dataset}.state.json"
    }
    def joint_call_sgs = task.ext.stub_joint_call_sgs ? groovy.json.JsonOutput.toJson(task.ext.stub_joint_call_sgs) : 'None'
    """
    python3 - ${records.join(' ')} <<'END_STUB'
    import json, sys
    records = {}
    for path in sys.argv[1:]:
        spec = json.load(open(path))
        reports = {
            key.removeprefix('report_'): {'uri': uri} | spec['meta']['reports'][key.removeprefix('report_')]
            for key, uri in spec['secondary'].items() if key.startswith('report_')
        }
        records[spec['sgs'][0]] = {'json': spec['output'], 'reports': reports}
    blank = {'external_id': '', 'participant_id': '', 'family_id': '', 'affected': 0}
    state = {'dataset': '${dataset}', 'display_name': '${dataset}', 'records': records,
             'metadata': {sg: blank for sg in records}, 'joint_call_sgs': ${joint_call_sgs}}
    json.dump(state, open('${dataset}.state.json', 'w'), indent=2)
    END_STUB
    """
}
