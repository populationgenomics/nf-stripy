#!/usr/bin/env python3

"""
Build the nf-stripy sample sheet: one JSON object per sequencing group, from a list of cohorts or a list of SG IDs,
recording what the run still has to make for it.

Run by BUILD_SAMPLESHEET at the start of main.nf. Input rules follow nf-align's sample sheet builder:
- cohorts are looked up across projects; missing (or not visible to this run), inactive and empty cohorts fail
  the run
- SG IDs are looked up across projects; missing SGs, and SGs that aren't short-read of the requested sequencing
  type, fail the run, as they were asked for by name. From cohorts, such SGs are skipped with a warning
- an SG's dataset is its sample's project, without any -test suffix. Its project must match the access level
- each SG needs a completed, active 'cram' analysis (the latest is used, as cpg-flow does). SGs without one are
  skipped with a warning, as STRipy has nothing to read

Per SG, the latest completed, active 'stripy' analysis is its previous record. With none (or with
--rerun-stripy), STRipy runs and every report type in scope for the dataset is made. Otherwise the JSON is reused,
and only the in-scope report types the record lacks are made.

    build_samplesheet.py --access-level test --sequencing-type genome --cohorts COH1 \\
        --scope scope.json --ref-fasta gs://.../masked.fasta --output samplesheet.json
"""

import json
import logging
from argparse import ArgumentParser, Namespace
from pathlib import Path

from metamist.graphql import gql, query

logger = logging.getLogger(__name__)

SEQUENCING_TYPES = {'genome', 'exome'}
ACCESS_LEVELS = {'full', 'standard', 'test'}
REPORT_PREFIX = 'report_'  # secondary file key of a subset report: report_<report type>

# Metamist reportedSex -> STRipy's --sex
SEXES = {1: 'male', 2: 'female'}

SG_FIELDS = """
fragment SgFields on GraphQLSequencingGroup {
    id
    type
    technology
    sample {
        externalId
        project {
            name
        }
        participant {
            reportedSex
        }
    }
    analyses(type: {in_: ["cram", "stripy"]}, status: {eq: COMPLETED}, active: {eq: true}) {
        id
        type
        outputs
        meta
    }
}
"""

COHORTS_QUERY = (
    """
query StripySamplesheetFromCohorts($cohorts: [String!]!) {
    cohorts(id: {in_: $cohorts}) {
        id
        status
        sequencingGroups {
            ...SgFields
        }
    }
}
"""
    + SG_FIELDS
)

SGS_QUERY = (
    """
query StripySamplesheetFromSgs($sgids: [String!]!) {
    sequencingGroups(id: {in_: $sgids}) {
        ...SgFields
    }
}
"""
    + SG_FIELDS
)


class SamplesheetError(Exception):
    """Invalid cohorts, sequencing group IDs, or sequencing group metadata."""


def fetch_cohort_sgs(cohort_ids: list[str]) -> list[dict]:
    """The SGs of these cohorts, possibly repeated. Fails on a missing, inactive or empty cohort."""
    cohorts = query(gql(COHORTS_QUERY), variables={'cohorts': cohort_ids})['cohorts']
    missing = sorted(set(cohort_ids) - {cohort['id'] for cohort in cohorts})
    inactive = sorted(cohort['id'] for cohort in cohorts if cohort['status'] != 'active')
    empty = sorted(cohort['id'] for cohort in cohorts if not cohort['sequencingGroups'])
    if missing or inactive or empty:
        raise SamplesheetError(
            f'Unusable cohorts - missing or not visible to this run: {missing}, inactive: {inactive}, empty: {empty}',
        )
    return [sg for cohort in cohorts for sg in cohort['sequencingGroups']]


def fetch_sgs(sg_ids: list[str], sequencing_type: str) -> list[dict]:
    """The SGs with these IDs. Each was asked for by name, so a missing or wrong-type SG fails the run."""
    sgs = query(gql(SGS_QUERY), variables={'sgids': sg_ids})['sequencingGroups']
    missing = sorted(set(sg_ids) - {sg['id'] for sg in sgs})
    wrong_type = sorted(
        f'{sg["id"]} ({sg["technology"]} {sg["type"]})'
        for sg in sgs
        if sg['technology'] != 'short-read' or sg['type'] != sequencing_type
    )
    if missing or wrong_type:
        raise SamplesheetError(
            f'Unusable SGs - missing or not visible to this run: {missing}, '
            f'not short-read {sequencing_type}: {wrong_type}',
        )
    return sgs


def primary_path(analysis: dict) -> str | None:
    """An analysis's primary file, outputs.path; None for an analysis without one."""
    return (analysis.get('outputs') or {}).get('path')


def secondary_paths(analysis: dict) -> dict[str, str]:
    """An analysis's secondary files, {key: path}. Metamist returns them at outputs.secondary_files.<key>.path."""
    secondary = (analysis.get('outputs') or {}).get('secondary_files') or {}
    return {key: value['path'] for key, value in secondary.items() if (value or {}).get('path')}


def latest_analysis(analyses: list[dict], analysis_type: str) -> dict | None:
    """The latest analysis of this type that has a primary file, if any."""
    found = sorted((a for a in analyses if a['type'] == analysis_type and primary_path(a)), key=lambda a: a['id'])
    return found[-1] if found else None


def previous_record(analysis: dict | None) -> dict | None:
    """
    The parts of an SG's latest stripy record that a new record carries forward: the JSON, the raw HTML (absent
    on records made before nf-stripy), each subset report's path, and the meta.
    """
    if analysis is None:
        return None
    secondary = secondary_paths(analysis)
    return {
        'id': analysis['id'],
        'json': primary_path(analysis),
        'html': secondary.get('html', ''),
        'reports': {
            key.removeprefix(REPORT_PREFIX): path for key, path in secondary.items() if key.startswith(REPORT_PREFIX)
        },
        'meta': analysis.get('meta') or {},
    }


def in_scope(dataset: str, scope: dict[str, list[str]]) -> list[str]:
    """The report types in scope for a dataset, in config order."""
    return [report_type for report_type, datasets in scope.items() if dataset in datasets]


def row_for(sg: dict, dataset: str, scope: dict[str, list[str]], ref_fasta: str, rerun_stripy: bool) -> dict | None:
    """One sample sheet row, or None (with a warning) for an SG without a CRAM."""
    sg_id = sg['id']
    cram = latest_analysis(sg['analyses'], 'cram')
    if cram is None:
        logger.warning(f'{sg_id}: skipping, no completed active cram analysis')
        return None
    previous = previous_record(latest_analysis(sg['analyses'], 'stripy'))
    report_types = in_scope(dataset, scope)
    run_stripy = rerun_stripy or previous is None
    have = set() if run_stripy else set(((previous or {}).get('meta') or {}).get('reports') or {})
    participant = sg['sample'].get('participant') or {}
    cram_path = primary_path(cram)
    return {
        'sg_id': sg_id,
        'dataset': dataset,
        'project': sg['sample']['project']['name'],
        'external_id': sg['sample']['externalId'],
        'sex': SEXES.get(participant.get('reportedSex'), ''),
        'cram': cram_path,
        'crai': f'{cram_path}.crai',
        # recorded by nf-align's registration; older CRAMs were written against ref_fasta
        'cram_ref': (cram.get('meta') or {}).get('ref_fasta') or ref_fasta,
        'previous': previous,
        'run_stripy': run_stripy,
        'reports_needed': [report_type for report_type in report_types if report_type not in have],
    }


def build_rows(
    sgs: list[dict],
    access_level: str,
    sequencing_type: str,
    scope: dict[str, list[str]],
    ref_fasta: str,
    rerun_stripy: bool,
) -> list[dict]:
    """A row per in-scope SG, each SG once. Reports every bad SG at once."""
    rows: list[dict] = []
    seen: set[str] = set()
    errors: list[str] = []
    for sg in sgs:
        if sg['id'] in seen:
            continue
        seen.add(sg['id'])
        project = sg['sample']['project']['name']
        if project.endswith('-test') != (access_level == 'test'):
            errors.append(f'{sg["id"]}: project {project} does not match access level {access_level}')
            continue
        if sg['technology'] != 'short-read' or sg['type'] != sequencing_type:
            logger.warning(
                f'{sg["id"]}: skipping {sg["technology"]} {sg["type"]}, this run is short-read {sequencing_type}',
            )
            continue
        if row := row_for(sg, project.removesuffix('-test'), scope, ref_fasta, rerun_stripy):
            rows.append(row)
    if errors:
        raise SamplesheetError('\n'.join(errors))
    if not rows:
        raise SamplesheetError(f'No short-read {sequencing_type} sequencing groups with a CRAM')
    return rows


def main(args: Namespace) -> None:
    scope = json.loads(Path(args.scope).read_text())
    if args.cohorts:
        sgs = fetch_cohort_sgs(sorted(set(args.cohorts)))
    else:
        sgs = fetch_sgs(sorted(set(args.sgids)), args.sequencing_type)
    rows = build_rows(sgs, args.access_level, args.sequencing_type, scope, args.ref_fasta, args.rerun_stripy)
    Path(args.output).write_text(json.dumps(rows, indent=2))
    n_run = sum(row['run_stripy'] for row in rows)
    n_reports = sum(bool(row['reports_needed']) and not row['run_stripy'] for row in rows)
    logger.info(
        f'{len(rows)} SGs from {len({row["dataset"] for row in rows})} dataset(s): STRipy runs for {n_run}, '
        f'{n_reports} more need reports only -> {args.output}',
    )


if __name__ == '__main__':
    logging.basicConfig(level=logging.INFO, format='%(levelname)s %(message)s')
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--access-level', required=True, choices=sorted(ACCESS_LEVELS))
    parser.add_argument('--sequencing-type', required=True, choices=sorted(SEQUENCING_TYPES))
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument('--cohorts', nargs='+', help='Metamist cohort IDs')
    inputs.add_argument('--sgids', nargs='+', help='Metamist sequencing group IDs, queried directly')
    parser.add_argument('--scope', required=True, help='JSON {report type: [datasets]} (params.loci_list_datasets)')
    parser.add_argument('--ref-fasta', required=True, help="the reference of a CRAM whose analysis doesn't record one")
    parser.add_argument('--rerun-stripy', action='store_true', help='run STRipy even for SGs with a stripy record')
    parser.add_argument('--output', required=True, help='Sample sheet JSON to write')
    main(parser.parse_args())
