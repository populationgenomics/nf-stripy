#!/usr/bin/env python3

"""
Register one record spec (from stripy_record.py, index_inputs.py or JOINT_CALL) as a Metamist analysis.

Calls cpg_utils.metamist_registration.create_new, which fails listing any file in the spec that doesn't exist:
REGISTER_ANALYSIS waits for them to be published before running this. The CLI of that module is not used: it takes
flat k=v meta, and these records carry nested meta.

Spec: {"project", "type", "output", "secondary": {key: uri}, "sgs": [...], "meta": {...}}
"""

import json
import sys
from argparse import ArgumentParser
from pathlib import Path

from cpg_utils.metamist_registration import create_new


def main() -> None:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--spec', required=True, help='record spec JSON')
    parser.add_argument('--dry', action='store_true', help='print the payload without sending it')
    args = parser.parse_args()

    spec = json.loads(Path(args.spec).read_text())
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
