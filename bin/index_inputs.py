#!/usr/bin/env python3

"""
Turn a dataset's STRipy state (dataset_state.py) into the inputs make_stripy_index.py reads, unchanged from
cpg-flow-stripy, plus the index's record spec.

- manifest.tsv: SG, family ID, participant external ID, report type, report URL, affected status
- reports.log: SG, report type, sample external ID, TimeOfAnalysis, missing loci, flagged loci - the line
  make_stripy_reports.py logged, rebuilt from the record's meta. Missing loci are measured against the current
  list: a report made before loci were added to its list shows them as missing
- distribution.json: the dataset's allele repeat counts per locus, over the SGs on the page, from each record's
  alleles meta (records made before nf-stripy added it have none, and are counted as without data)
- title.txt: the dataset title, from the project's display name as cpg-flow did
- index.record.json: type dataset_report with meta report_type index and report_subtype stripy, which hold
  whichever workflow made it. Primary the versioned index, secondary latest, linked to every SG on the page

Fails when no SG has a report in scope, so an empty page is never published over a real one.

Only report types in scope for the dataset now are shown, and an SG without a report of one of them is left off
that type's rows.
"""

import json
import re
from argparse import ArgumentParser, Namespace
from pathlib import Path

REPORT_TYPE = 'index'
REPORT_SUBTYPE = 'stripy'


def affected_status(affected: int | str) -> str:
    """Metamist's affected value -> the index's label. As cpg-flow-stripy's make_index_page."""
    match affected:
        case 1:
            return 'Unaffected'
        case 2:
            return 'Affected'
        case _:
            return 'Unknown'


def index_lines(state: dict, loci_lists: dict[str, list[str]], web_prefix: str, web_url: str) -> tuple[list, list]:
    """(manifest lines, log lines), one each per SG and report type in scope."""
    manifest, log = [], []
    for sg_id, record in state['records'].items():
        metadata = state['metadata'][sg_id]
        for report_type, current_loci in loci_lists.items():
            report = record['reports'].get(report_type)
            if report is None:
                continue
            url = report['uri'].replace(web_prefix, web_url, 1)
            shown = set(report['loci'])
            missing = [locus for locus in current_loci if locus not in shown]
            flags = ','.join(f'{locus}:{colour}' for locus, colour in report['flags'].items())
            manifest.append(
                '\t'.join(
                    [
                        sg_id,
                        metadata['family_id'],
                        metadata['participant_id'],
                        report_type,
                        url,
                        affected_status(metadata['affected']),
                    ]
                )
            )
            log.append(
                '\t'.join(
                    [
                        sg_id,
                        report_type,
                        metadata['external_id'],
                        report['time_of_analysis'],
                        ', '.join(missing) if missing else 'None',
                        flags,
                    ]
                )
            )
    return manifest, log


def distribution(state: dict, sgs: list[str]) -> dict:
    """{loci: {locus: {counts: {repeats: alleles}, samples}}, samples_with_data, samples_total} over these SGs."""
    loci: dict[str, dict] = {}
    with_data = 0
    for sg_id in sgs:
        alleles = state['records'][sg_id].get('alleles') or {}
        if alleles:
            with_data += 1
        for locus, repeats in alleles.items():
            entry = loci.setdefault(locus, {'counts': {}, 'samples': 0})
            entry['samples'] += 1
            for r in repeats:
                entry['counts'][str(r)] = entry['counts'].get(str(r), 0) + 1
    for entry in loci.values():
        entry['counts'] = dict(sorted(entry['counts'].items(), key=lambda item: int(item[0])))
    return {'loci': dict(sorted(loci.items())), 'samples_with_data': with_data, 'samples_total': len(sgs)}


def main(args: Namespace) -> None:
    state = json.loads(Path(args.state).read_text())
    loci_lists = json.loads(Path(args.loci_lists).read_text())
    manifest, log = index_lines(state, loci_lists, args.web_prefix, args.web_url)
    if not manifest:
        raise ValueError(
            f'{state["dataset"]}: no SG has a report in scope ({", ".join(loci_lists) or "none"}), so no index'
        )
    Path('manifest.tsv').write_text('\n'.join(manifest) + '\n')
    Path('reports.log').write_text('\n'.join(log) + '\n')
    Path('title.txt').write_text(re.sub(r'[-_]', ' ', state['display_name']).title())

    sgs = sorted({line.split('\t')[0] for line in manifest})
    Path('distribution.json').write_text(json.dumps(distribution(state, sgs), separators=(',', ':')))
    record = {
        'project': args.project,
        'type': 'dataset_report',
        'output': args.index_uri,
        'secondary': {'latest': args.latest_uri},
        'sgs': sgs,
        'meta': {
            'report_type': REPORT_TYPE,
            'report_subtype': REPORT_SUBTYPE,
            'dataset': state['dataset'],
            'sequencing_type': args.sequencing_type,
            'loci_version': args.loci_version,
            'ar-guid': args.ar_guid,
        },
    }
    Path('index.record.json').write_text(json.dumps(record, indent=2))


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--state', required=True, help="dataset_state.py's output")
    parser.add_argument('--loci-lists', required=True, help='JSON {report type: [loci]}, the types in scope now')
    parser.add_argument('--web-prefix', required=True, help="the dataset's web bucket, gs://cpg-<ds>-<main|test>-web")
    parser.add_argument('--web-url', required=True, help='what the web bucket is served as')
    parser.add_argument('--index-uri', required=True, help='published URI of the versioned index')
    parser.add_argument('--latest-uri', required=True, help='published URI of the latest index')
    parser.add_argument('--project', required=True)
    parser.add_argument('--sequencing-type', required=True)
    parser.add_argument('--loci-version', required=True)
    parser.add_argument('--ar-guid', required=True)
    main(parser.parse_args())
