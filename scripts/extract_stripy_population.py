#!/usr/bin/env python3

"""
Build the reference population JSON the subset reports and the index page chart from (params.stripy_population):
per locus, STRipy's disease ranges and two sets of reference populations.

- 1000 Genomes, from STRipy's catalog.json: All, AFR, AMR, EAS, EUR, SAS
- gnomAD v3.1.3's tandem repeat distributions (optional): All (every gnomAD group), AFR, AMR, ASJ, EAS, FIN, MID, NFE
  and SAS, keyed 'gnomAD:<group>'. Matched to STRipy loci by gnomAD's STRipyName, both sexes and every quality
  review level summed. Where gnomAD calls more than one repeat unit at a locus (RFC1, and the loci where a pathogenic
  motif inserts into a benign repeat, e.g. BEAN1), STRipy counts only its motif (MotifPlusStrand, or the ':<motif>'
  of an RFC1 locus), so an allele of another unit counts as 0 repeats, as in STRipy's 1000 Genomes data

A copy is kept in test/data/ for the tests and mockups. Run again when the STRipy commit in the stripy image or the
gnomAD release changes, and name the file for both, with the date it was made, as for the custom loci BED:

    curl -sfL -o catalog.json https://gitlab.com/andreassh/stripy-pipeline/-/raw/<commit>/catalog.json
    gcloud storage cp gs://gcp-public-data--gnomad/release/3.1.3/json/gnomAD_STR_distributions__<date>.json.gz .
    python3 scripts/extract_stripy_population.py --catalog catalog.json --commit <commit> \
        --gnomad gnomAD_STR_distributions__<date>.json.gz --output test/data/stripy_population.json
    gcloud storage cp test/data/stripy_population.json \
        gs://cpg-common-main/references/stripy/<yymmdd>_stripy_population_<short commit>_gnomad_<date>.json

then point params.stripy_population (nextflow.config) at the new file, in the same change as any stripy_container
bump it goes with.
"""

import gzip
import json
from argparse import ArgumentParser
from collections import Counter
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


GNOMAD_GROUPS = ['afr', 'amr', 'asj', 'eas', 'fin', 'mid', 'nfe', 'sas']  # 'All' also has ami and oth (remaining)
COMPLEMENT = str.maketrans('ACGTN', 'TGCAN')


def canonical_motif(motif: str) -> str:
    """A motif's name regardless of strand and starting base: the least rotation of it or its reverse complement."""
    motif = motif.upper()
    reverse = motif[::-1].translate(COMPLEMENT)
    return min(m[i:] + m[:i] for m in (motif, reverse) for i in range(len(m)))


def gnomad_populations(entry: dict, motif: str) -> dict[str, dict[str, list[int]]]:
    """
    gnomAD's allele size distributions for one locus, per group and summed, in STRipy's units: repeats of `motif`.
    AlleleCountHistogram keys are '<group>/<sex>/<repeat unit>/<review level>/<quality score>'.
    """
    histograms = entry.get('AlleleCountHistogram') or {}
    units = {key.split('/')[2] for key in histograms}
    counts: dict[str, Counter] = {'All': Counter(), **{group: Counter() for group in GNOMAD_GROUPS}}
    for key, histogram in histograms.items():
        group, _sex, unit = key.split('/')[:3]
        stripy_unit = len(units) == 1 or canonical_motif(unit) == canonical_motif(motif)
        for repeats, n in histogram.items():
            size = int(repeats) if stripy_unit else 0
            counts['All'][size] += n
            if group in counts:
                counts[group][size] += n
    return {
        ('gnomAD:All' if group == 'All' else f'gnomAD:{group.upper()}'): {
            'repeats': sorted(c),
            'counts': [c[r] for r in sorted(c)],
        }
        for group, c in counts.items()
        if c
    }


def add_gnomad(loci: dict[str, dict], gnomad: dict[str, dict]) -> None:
    """gnomAD's populations into each STRipy locus gnomAD has (by STRipyName; RFC1:<motif> by RFC1)."""
    by_stripy_name = {entry['STRipyName']: entry for entry in gnomad.values() if entry.get('STRipyName')}
    for name, locus in loci.items():
        base, _, motif = name.partition(':')
        if entry := by_stripy_name.get(name) or by_stripy_name.get(base):
            locus['populations'].update(gnomad_populations(entry, motif or locus['motif']))


def main(catalog: str, commit: str, output: str, gnomad: str | None = None) -> None:
    entries = json.loads(Path(catalog).read_text())
    loci = {entry['Locus']: locus_entry(entry) for entry in entries if entry.get('PopulationData')}
    source = f'stripy-pipeline catalog.json at {commit}'
    if gnomad:
        with gzip.open(gnomad) as distributions:
            add_gnomad(loci, json.load(distributions))
        source += f'; gnomAD {Path(gnomad).name.removesuffix(".gz")}'
    asset = {'source': source, 'loci': dict(sorted(loci.items()))}
    Path(output).write_text(json.dumps(asset, separators=(',', ':')) + '\n')


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--catalog', required=True)
    parser.add_argument('--commit', required=True, help='the stripy-pipeline commit the catalog came from')
    parser.add_argument('--gnomad', help="gnomAD's gnomAD_STR_distributions__<date>.json.gz")
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    main(args.catalog, args.commit, args.output, args.gnomad)
