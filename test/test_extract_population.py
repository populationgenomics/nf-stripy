"""scripts/extract_stripy_population.py's gnomAD merge, over gnomAD-shaped histograms."""

import importlib.util
from pathlib import Path

SCRIPT = Path(__file__).parents[1] / 'scripts' / 'extract_stripy_population.py'
spec = importlib.util.spec_from_file_location('extract_stripy_population', SCRIPT)
extract = importlib.util.module_from_spec(spec)
spec.loader.exec_module(extract)


def gnomad_locus(stripy_name: str, histograms: dict[str, dict[str, int]]) -> dict:
    return {'STRipyName': stripy_name, 'AlleleCountHistogram': histograms}


def test_canonical_motif_ignores_strand_and_start():
    assert extract.canonical_motif('CTG') == extract.canonical_motif('TGC') == extract.canonical_motif('CAG')
    assert extract.canonical_motif('AAGGG') == extract.canonical_motif('CCCTT')
    assert extract.canonical_motif('AAGGG') != extract.canonical_motif('AAAAG')


def test_single_unit_locus_sums_sexes_and_review_levels_per_group():
    entry = gnomad_locus(
        'ATXN1',
        {
            'afr/XX/TGC/high/1.0': {'30': 2, '31': 1},
            'afr/XY/TGC/not-reviewed/0.2': {'30': 3},
            'nfe/XX/TGC/low/0.4': {'29': 4},
            'ami/XY/TGC/high/1.0': {'28': 1},  # in All only
        },
    )
    populations = extract.gnomad_populations(entry, 'CTG')
    assert populations['gnomAD:AFR'] == {'repeats': [30, 31], 'counts': [5, 1]}
    assert populations['gnomAD:NFE'] == {'repeats': [29], 'counts': [4]}
    assert populations['gnomAD:All'] == {'repeats': [28, 29, 30, 31], 'counts': [1, 4, 5, 1]}
    assert set(populations) == {'gnomAD:All', 'gnomAD:AFR', 'gnomAD:NFE'}  # no empty groups, no AMI


def test_multi_unit_locus_counts_only_the_stripy_motif():
    # RFC1: a benign AAAAG allele has no AAGGG repeats, so it counts as 0, as in STRipy's 1000 Genomes data
    entry = gnomad_locus(
        'RFC1',
        {
            'eas/XX/AAAAG/not-reviewed/0.5': {'11': 6},
            'eas/XX/AAGGG/high/1.0': {'400': 1},
            'eas/XY/CCCTT/high/1.0': {'500': 1},  # the same motif on the other strand
        },
    )
    assert extract.gnomad_populations(entry, 'AAGGG')['gnomAD:EAS'] == {'repeats': [0, 400, 500], 'counts': [6, 1, 1]}
    assert extract.gnomad_populations(entry, 'ACAGG')['gnomAD:EAS'] == {'repeats': [0], 'counts': [8]}


def test_add_gnomad_matches_by_stripy_name_and_rfc1_motif():
    loci = {
        'ATXN1': {'motif': 'CTG', 'populations': {'All': {}}},
        'RFC1:AAGGG': {'motif': 'AAGGG', 'populations': {'All': {}}},
        'NOTINGNOMAD': {'motif': 'CAG', 'populations': {'All': {}}},
    }
    gnomad = {
        'ATXN1': gnomad_locus('ATXN1', {'sas/XX/TGC/high/1.0': {'30': 1}}),
        'RFC1': gnomad_locus('RFC1', {'sas/XX/AAGGG/high/1.0': {'300': 1}, 'sas/XX/AAAAG/high/1.0': {'11': 1}}),
    }
    extract.add_gnomad(loci, gnomad)
    assert loci['ATXN1']['populations']['gnomAD:SAS'] == {'repeats': [30], 'counts': [1]}
    assert loci['RFC1:AAGGG']['populations']['gnomAD:SAS'] == {'repeats': [0, 300], 'counts': [1, 1]}
    assert set(loci['NOTINGNOMAD']['populations']) == {'All'}
