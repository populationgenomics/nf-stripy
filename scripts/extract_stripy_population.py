#!/usr/bin/env python3

"""
Extract STRipy's per-locus population data and disease ranges from its catalog.json into the JSON the subset
reports and the index page chart from: params.stripy_population, in the common references bucket. A copy is kept in
test/data/ for the tests and mockups.

Run again whenever the STRipy commit in the stripy image changes, naming the file for the commit:

    curl -sfL -o catalog.json https://gitlab.com/andreassh/stripy-pipeline/-/raw/<commit>/catalog.json
    python3 scripts/extract_stripy_population.py --catalog catalog.json --commit <commit> \
        --output test/data/stripy_population.json
    gcloud storage cp test/data/stripy_population.json \
        gs://cpg-common-main/references/stripy/stripy_population_<short commit>.json

then point params.stripy_population (nextflow.config) at the new file.
"""

import json
from argparse import ArgumentParser
from pathlib import Path


def as_int(value: object) -> int | None:
    """A catalog number, which may be an int, a digit string, or a string such as '200-?' (first number taken)."""
    if isinstance(value, int):
        return value
    digits = ''
    for char in str(value):
        if char.isdigit():
            digits += char
        elif digits:
            break
    return int(digits) if digits else None


def as_range(value: object) -> list[int] | None:
    if isinstance(value, dict) and as_int(value.get('Min')) is not None and as_int(value.get('Max')) is not None:
        return [as_int(value['Min']), as_int(value['Max'])]
    return None


def locus_entry(entry: dict) -> dict:
    populations = {}
    for name, data in (entry.get('PopulationData') or {}).items():
        repeats = [as_int(r) for r in data['Repeats'].split(', ')]
        counts = [as_int(c) for c in data['Counts'].split(', ')]
        pairs = [(r, c) for r, c in zip(repeats, counts, strict=True) if r is not None and c is not None]
        populations[name] = {'repeats': [r for r, _ in pairs], 'counts': [c for _, c in pairs]}
    diseases = [
        {
            'symbol': disease.get('DiseaseSymbol', symbol),
            'inheritance': disease.get('Inheritance', ''),
            'normal': as_range(disease.get('NormalRange')),
            'intermediate': as_range(disease.get('IntermediateRange')),
            'pathogenic': as_int(disease.get('PathogenicCutoff')),
        }
        for symbol, disease in (entry.get('Diseases') or {}).items()
    ]
    return {'motif': entry.get('MotifPlusStrand', ''), 'populations': populations, 'diseases': diseases}


def main(catalog: str, commit: str, output: str) -> None:
    entries = json.loads(Path(catalog).read_text())
    loci = {entry['Locus']: locus_entry(entry) for entry in entries if entry.get('PopulationData')}
    asset = {'source': f'stripy-pipeline catalog.json at {commit}', 'loci': dict(sorted(loci.items()))}
    Path(output).write_text(json.dumps(asset, separators=(',', ':')) + '\n')


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--catalog', required=True)
    parser.add_argument('--commit', required=True, help='the stripy-pipeline commit the catalog came from')
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    main(args.catalog, args.commit, args.output)
