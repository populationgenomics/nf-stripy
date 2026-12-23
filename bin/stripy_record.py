#!/usr/bin/env python3

"""
Build an SG's stripy record spec: the full current state of its STRipy outputs, for register.py to send to
Metamist and for DATASET_STATE to read. Run by MAKE_REPORTS after the SG's reports are made.

- primary: the STRipy JSON. Secondary files: the raw STRipy HTML (html) and each subset report (report_<type>)
- with a new JSON (--stripy-log given), outlier meta comes from STRipy's flag log, and earlier reports are dropped:
  they were made from the old JSON, and this run remakes every report type in scope
- with a reused JSON, the JSON, raw HTML, outlier meta and reports are carried forward from the previous record
- alleles: each locus's allele repeat counts from the JSON (new or reused), for the index page's dataset
  distribution. Only loci that passed STRipy's filters
- each new report's meta comes from its make_stripy_reports.py log line: the loci it shows (its list minus the
  loci missing from the JSON), the colour flagged per locus, and STRipy's TimeOfAnalysis

Each output keeps its own origin (ar-guid and date), so a record never claims its run made a file it reused.
"""

import json
from argparse import ArgumentParser, Namespace
from datetime import date
from pathlib import Path

REPORT_PREFIX = 'report_'


def outlier_meta(stripy_log: str) -> dict:
    """
    The loci STRipy flagged as outliers, from its --logflags file: path, locus, score per line. Copied from
    cpg-flow-stripy's _update_meta.
    """
    outlier_loci = {}
    with open(stripy_log) as f:
        for line in f:
            if not line.strip():
                continue
            _path, symbol, score = line.strip().split('\t')
            if not score.isdigit():
                continue
            if int(score) > 0:
                outlier_loci[symbol] = score
    return {'outlier_loci': outlier_loci, 'outliers_detected': bool(outlier_loci)}


def parse_report_log(report_log: str) -> dict[str, dict]:
    """
    make_stripy_reports.py's log lines, by report type: sample, report type, external ID, TimeOfAnalysis, missing
    loci (', '-joined, or None), flagged loci (locus:colour, ','-joined).
    """
    parsed: dict[str, dict] = {}
    if not Path(report_log).exists():
        return parsed
    for line in Path(report_log).read_text().splitlines():
        if not line.strip():
            continue
        fields = line.split('\t')
        missing = fields[4].strip()
        flags = {}
        if len(fields) > 5 and fields[5]:  # noqa: PLR2004
            for entry in fields[5].split(','):
                locus, _, colour = entry.partition(':')
                flags[locus] = colour
        parsed[fields[1]] = {
            'missing': [] if missing == 'None' else [locus.strip() for locus in missing.split(',')],
            'flags': flags,
            'time_of_analysis': fields[3],
        }
    return parsed


def allele_meta(stripy_json: str) -> dict[str, list[int]]:
    """Each locus's allele repeat counts, from a STRipy JSON: only loci that passed STRipy's filters."""
    data = json.loads(Path(stripy_json).read_text())
    alleles: dict[str, list[int]] = {}
    for result in data.get('GenotypingResults') or []:
        for locus, details in result.items():
            if details.get('Filter') != 'PASS':
                continue
            repeats = [a.get('Repeats') for a in details.get('Alleles') or []]
            repeats = [r for r in repeats if isinstance(r, int) and not isinstance(r, bool)]
            if repeats:
                alleles[locus] = repeats
    return alleles


def report_meta(loci_list: list[str], logged: dict, loci_version: str, ar_guid: str, today: str) -> dict:
    missing = set(logged['missing'])
    return {
        'loci_version': loci_version,
        'loci': [locus for locus in loci_list if locus not in missing],
        'flags': logged['flags'],
        'time_of_analysis': logged['time_of_analysis'],
        'ar-guid': ar_guid,
        'date': today,
    }


def build_record(args: Namespace, today: str) -> dict:
    previous = json.loads(Path(args.previous).read_text()) if args.previous else None
    new_json = bool(args.stripy_log)
    if not new_json and previous is None:
        raise ValueError(f'{args.sg_id}: no new STRipy JSON and no previous record to reuse one from')

    meta: dict = {'dataset': args.dataset, 'sequencing_type': args.sequencing_type, 'ar-guid': args.ar_guid}
    secondary: dict[str, str] = {}
    reports: dict[str, dict] = {}
    if new_json:
        json_uri = args.json
        secondary['html'] = args.html
        meta |= outlier_meta(args.stripy_log)
        meta['json'] = {'ar-guid': args.ar_guid, 'date': today}
    else:
        old_meta = previous['meta']
        json_uri = previous['json']
        if previous.get('html'):
            secondary['html'] = previous['html']
        for key in ['outlier_loci', 'outliers_detected', 'json']:
            if key in old_meta:
                meta[key] = old_meta[key]
        old_reports = old_meta.get('reports') or {}
        for report_type, uri in previous['reports'].items():
            secondary[f'{REPORT_PREFIX}{report_type}'] = uri
            if report_type in old_reports:
                reports[report_type] = old_reports[report_type]

    loci_lists = json.loads(Path(args.loci_lists).read_text())
    logged = parse_report_log(args.report_log)
    for entry in args.report or []:
        report_type, _, uri = entry.partition('=')
        if report_type not in logged:
            raise ValueError(f'{args.sg_id}: no make_stripy_reports.py log line for {report_type}')
        secondary[f'{REPORT_PREFIX}{report_type}'] = uri
        reports[report_type] = report_meta(
            loci_lists[report_type], logged[report_type], args.loci_version, args.ar_guid, today
        )
    meta['reports'] = reports

    return {
        'project': args.project,
        'type': 'stripy',
        'output': json_uri,
        'secondary': secondary,
        'sgs': [args.sg_id],
        'meta': meta,
    }


def main(args: Namespace) -> None:
    record = build_record(args, date.today().isoformat())
    if args.stripy_json:
        record['meta']['alleles'] = allele_meta(args.stripy_json)
    Path(args.output).write_text(json.dumps(record, indent=2))


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--sg-id', required=True)
    parser.add_argument('--dataset', required=True)
    parser.add_argument('--project', required=True, help='Metamist project to register in')
    parser.add_argument('--sequencing-type', required=True)
    parser.add_argument('--ar-guid', required=True)
    parser.add_argument('--json', required=True, help='published URI of a new STRipy JSON')
    parser.add_argument('--html', required=True, help='published URI of a new raw STRipy HTML')
    parser.add_argument('--stripy-json', default='', help='the STRipy JSON (new or reused), for allele meta')
    parser.add_argument('--stripy-log', default='', help="STRipy's flag log, given only when the JSON is new")
    parser.add_argument('--previous', default='', help='JSON file holding the previous record, if any')
    parser.add_argument('--report', nargs='*', help='report_type=published URI, per report made in this task')
    parser.add_argument('--report-log', required=True, help="make_stripy_reports.py's log file")
    parser.add_argument('--loci-lists', required=True, help='JSON {report type: [loci]}')
    parser.add_argument('--loci-version', required=True)
    parser.add_argument('--output', required=True, help='record spec JSON to write')
    main(parser.parse_args())
