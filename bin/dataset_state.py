#!/usr/bin/env python3

"""
The STRipy state of a whole dataset, for MAKE_INDEX and JOINT_CALL. Run once per dataset in the run, after every
SG's record spec is built.

- records: each SG's latest completed, active stripy record in Metamist, overlaid with this run's record specs
  (--records), which are newer, and not yet registered (or never, with --register false)
- metadata: per SG, the sample external ID, and the participant external ID, family ID and affected status the
  index shows, queried live. Blank (with a warning) where Metamist has none
- joint_call_sgs: the SGs linked to the latest completed, active vcf record with meta vcf_type joint_call and
  vcf_subtype stripy, or null if there is none. cpg-flow-stripy's joint calls (meta.stage only) don't count, so a
  dataset's first nf-stripy run makes a joint call. JOINT_CALL is skipped when the run made no new JSON and these
  are exactly the SGs with a stripy record
"""

import json
import logging
from argparse import ArgumentParser, Namespace
from pathlib import Path

from metamist.graphql import gql, query

logger = logging.getLogger(__name__)

REPORT_PREFIX = 'report_'
VCF_TYPE = 'joint_call'
VCF_SUBTYPE = 'stripy'

DATASET_QUERY = gql(
    """
query StripyDatasetState($project: String!, $sequencingType: String!) {
    project(name: $project) {
        meta
        sequencingGroups(type: {eq: $sequencingType}, technology: {eq: "short-read"}) {
            id
            sample {
                externalId
                participant {
                    externalId
                    families {
                        externalId
                    }
                    familyParticipants {
                        affected
                    }
                }
            }
            analyses(type: {in_: ["stripy", "vcf"]}, status: {eq: COMPLETED}, active: {eq: true}) {
                id
                type
                outputs
                meta
            }
        }
    }
}
"""
)


def record_from_analysis(analysis: dict) -> dict:
    """A Metamist stripy analysis -> {json, reports: {type: {uri, **report meta}}, alleles: {locus: [repeats]}}."""
    outputs = analysis.get('outputs') or {}
    secondary = outputs.get('secondary_files') or {}
    report_meta = (analysis.get('meta') or {}).get('reports') or {}
    reports = {}
    for key, value in secondary.items():
        report_type = key.removeprefix(REPORT_PREFIX)
        if key.startswith(REPORT_PREFIX) and (value or {}).get('path') and report_type in report_meta:
            reports[report_type] = {'uri': value['path']} | report_meta[report_type]
    alleles = (analysis.get('meta') or {}).get('alleles') or {}
    return {'json': outputs.get('path'), 'reports': reports, 'alleles': alleles}


def record_from_spec(spec: dict) -> dict:
    """A record spec from this run -> the same shape as record_from_analysis."""
    report_meta = spec['meta'].get('reports') or {}
    reports = {
        key.removeprefix(REPORT_PREFIX): {'uri': uri} | report_meta[key.removeprefix(REPORT_PREFIX)]
        for key, uri in spec['secondary'].items()
        if key.startswith(REPORT_PREFIX) and key.removeprefix(REPORT_PREFIX) in report_meta
    }
    return {'json': spec['output'], 'reports': reports, 'alleles': spec['meta'].get('alleles') or {}}


def participant_metadata(sg: dict) -> dict:
    """The index's columns for an SG. Blank where Metamist has none, instead of cpg-flow's KeyError."""
    sample = sg.get('sample') or {}
    participant = sample.get('participant') or {}
    families = participant.get('families') or []
    family_participants = participant.get('familyParticipants') or []
    metadata = {
        'external_id': sample.get('externalId') or '',
        'participant_id': participant.get('externalId') or '',
        'family_id': families[0]['externalId'] if families else '',
        'affected': family_participants[0]['affected'] if family_participants else 0,
    }
    if not (participant and families and family_participants):
        logger.warning(f'{sg["id"]}: missing participant or family metadata, shown blank on the index')
    return metadata


def latest_joint_call_sgs(sgs: list[dict], sequencing_type: str) -> list[str] | None:
    """The SGs of the latest joint call record: every SG linked to the vcf analysis with the highest ID."""
    linked: dict[int, set[str]] = {}
    for sg in sgs:
        for analysis in sg['analyses']:
            meta = analysis.get('meta') or {}
            if (
                analysis['type'] == 'vcf'
                and meta.get('vcf_type') == VCF_TYPE
                and meta.get('vcf_subtype') == VCF_SUBTYPE
                and meta.get('sequencing_type', sequencing_type) == sequencing_type
            ):
                linked.setdefault(analysis['id'], set()).add(sg['id'])
    if not linked:
        return None
    return sorted(linked[max(linked)])


def build_state(project: dict, dataset: str, sequencing_type: str, specs: list[dict]) -> dict:
    sgs = project['sequencingGroups']
    records = {}
    for sg in sgs:
        stripy = [a for a in sg['analyses'] if a['type'] == 'stripy' and (a.get('outputs') or {}).get('path')]
        if stripy:
            records[sg['id']] = record_from_analysis(max(stripy, key=lambda a: a['id']))
    for spec in specs:
        records[spec['sgs'][0]] = record_from_spec(spec)

    metadata = {sg['id']: participant_metadata(sg) for sg in sgs if sg['id'] in records}
    for sg_id in sorted(set(records) - set(metadata)):
        logger.warning(f'{sg_id}: this run made a stripy record, but Metamist does not list the SG in {dataset}')
        metadata[sg_id] = {'external_id': '', 'participant_id': '', 'family_id': '', 'affected': 0}

    return {
        'dataset': dataset,
        'display_name': (project.get('meta') or {}).get('display_name') or dataset,
        'records': dict(sorted(records.items())),
        'metadata': dict(sorted(metadata.items())),
        'joint_call_sgs': latest_joint_call_sgs(sgs, sequencing_type),
    }


def main(args: Namespace) -> None:
    specs = [json.loads(Path(path).read_text()) for path in args.records or []]
    result = query(DATASET_QUERY, variables={'project': args.project, 'sequencingType': args.sequencing_type})
    state = build_state(result['project'], args.dataset, args.sequencing_type, specs)
    Path(args.output).write_text(json.dumps(state, indent=2))
    logger.info(
        f'{args.dataset}: {len(state["records"])} SGs with a stripy record ({len(specs)} from this run), '
        f'last joint call over {len(state["joint_call_sgs"] or [])} SGs -> {args.output}',
    )


if __name__ == '__main__':
    logging.basicConfig(level=logging.INFO, format='%(levelname)s %(message)s')
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--dataset', required=True)
    parser.add_argument('--project', required=True, help='Metamist project: the dataset, -test at access level test')
    parser.add_argument('--sequencing-type', required=True)
    parser.add_argument('--records', nargs='*', help="this run's record specs for SGs in this dataset")
    parser.add_argument('--output', required=True, help='state JSON to write')
    main(parser.parse_args())
