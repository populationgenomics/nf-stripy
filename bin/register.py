#!/usr/bin/env python3

"""
Register one record spec (from stripy_record.py, index_inputs.py or JOINT_CALL) as a Metamist analysis.

publishDir copies asynchronously, so this first waits until every file in the spec exists, then calls
cpg_utils.metamist_registration.create_new, which checks again and fails listing any still missing. The CLI of
that module is not used: it takes flat k=v meta, and these records carry nested meta.

Spec: {"project", "type", "output", "secondary": {key: uri}, "sgs": [...], "meta": {...}}
"""

import json
import sys
import time
from argparse import ArgumentParser
from pathlib import Path

from cpg_utils.existence_checks import exists
from cpg_utils.metamist_registration import create_new

POLL_SECONDS = 10


def wait_for(paths: list[str], wait_minutes: int) -> None:
    deadline = time.monotonic() + wait_minutes * 60
    while not all(exists(path) for path in paths) and time.monotonic() < deadline:
        time.sleep(POLL_SECONDS)


def main() -> None:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--spec', required=True, help='record spec JSON')
    parser.add_argument('--wait-minutes', type=int, default=30, help='how long to wait for every file')
    parser.add_argument('--dry', action='store_true', help='print the payload without sending it')
    args = parser.parse_args()

    spec = json.loads(Path(args.spec).read_text())
    wait_for([spec['output'], *spec['secondary'].values()], args.wait_minutes)
    create_new(
        project=spec['project'],
        output=spec['output'],
        analysis_type=spec['type'],
        meta=spec['meta'],
        secondary=spec['secondary'],
        sgs=spec['sgs'],
        dry=args.dry,
    )


if __name__ == '__main__':
    sys.exit(main())
