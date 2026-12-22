"""Metamist- and STRipy-shaped fixtures shared by the script and stub-run tests. Metamist is never contacted."""

import json
from pathlib import Path

PROJECT = 'ds'

# a cut-down loci config: report type -> datasets, and list -> loci
SCOPE = {'default': ['other'], 'paediatric': [PROJECT, 'other'], 'kidney': [PROJECT]}
LOCI_LISTS = {
    'default': ['AR', 'ATXN1', 'HTT'],
    'paediatric': ['AR', 'ATXN1', 'FMR1'],
    'kidney': ['MUC1', 'HTT'],
}


def touch(path: Path) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.touch()
    return str(path)


def cram(analysis_id: int, path: str, **meta: object) -> dict:
    return {'id': analysis_id, 'type': 'cram', 'outputs': {'path': path}, 'meta': meta}


def stripy(analysis_id: int, json_path: str, secondary: dict[str, str] | None = None, **meta: object) -> dict:
    """A stripy analysis as Metamist returns it: secondary files at outputs.secondary_files.<key>.path."""
    outputs = {'path': json_path, 'secondary_files': {k: {'path': v} for k, v in (secondary or {}).items()}}
    return {'id': analysis_id, 'type': 'stripy', 'outputs': outputs, 'meta': meta}


def sg(
    sg_id: str,
    analyses: list[dict] | None = None,
    project: str = PROJECT,
    sex: int | None = 1,
    **fields: object,
) -> dict:
    """A sequencing group, shaped like the SgFields fragment of build_samplesheet.py's queries."""
    return {
        'id': sg_id,
        'type': 'genome',
        'technology': 'short-read',
        'sample': {'externalId': f'EXT-{sg_id}', 'project': {'name': project}, 'participant': {'reportedSex': sex}},
        'analyses': analyses or [],
    } | fields


def locus(flag: int = 0, ranges: tuple[str, ...] = ('normal', 'normal'), coords: str = 'chr1:1-10') -> dict:
    """One GenotypingResults entry's details, as STRipy writes them."""
    return {
        'Flag': flag,
        'Alleles': [{'Range': r, 'Repeats': 10, 'IsPopulationOutlier': False} for r in ranges],
        'TargetedLocus': {'Coordinates': coords},
        'SVG': '<svg/>',
    }


def stripy_json(path: Path, loci: dict[str, dict], sex: str = 'Female') -> str:
    """A minimal STRipy JSON: one GenotypingResults entry per locus."""
    data = {
        'GenotypingResults': [{name: details} for name, details in loci.items()],
        'JobDetails': {'TimeOfAnalysis': '27.02.2026 10:00:00', 'SampleSex': sex, 'InputFile': f'{path.stem}.cram'},
    }
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data))
    return str(path)
