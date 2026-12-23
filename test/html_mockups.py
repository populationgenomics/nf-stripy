"""
Synthetic STRipy outputs, made into real subset reports and a real index page with the pipeline's own scripts, for
the browser tests (test_html_pages.py) and for looking at by hand:

    uv run python test/html_mockups.py --output /tmp/nf-stripy-mockups

Alleles are drawn from STRipy's catalog population data, with a few expansions, so the charts look like real ones.
No real sample data is involved.
"""

import base64
import json
import random
import subprocess
import sys
from argparse import ArgumentParser
from pathlib import Path

ROOT = Path(__file__).parents[1]
BIN = ROOT / 'bin'
TEMPLATES = ROOT / 'assets' / 'templates'
POPULATION = ROOT / 'test' / 'data' / 'stripy_population.json'  # the same file as params.stripy_population

REPORT_LOCI = {
    'paediatric': ['AFF2', 'ATXN7', 'DMPK', 'FMR1', 'FXN', 'PHOX2B', 'TBP', 'ZIC2', 'ZIC3'],
    'default_with_exclusions': ['AR', 'ATXN1', 'ATXN2', 'ATXN3', 'ATXN7', 'CACNA1A', 'DMPK', 'FMR1', 'FXN', 'JPH3'],
}


def run(*args: str | Path) -> None:
    subprocess.run([sys.executable, *map(str, args)], check=True, capture_output=True, text=True)


def draw_allele(rng: random.Random, locus: dict) -> int:
    pop = locus['populations']['All']
    return rng.choices(pop['repeats'], weights=pop['counts'])[0]


def range_of(repeats: int, disease: dict) -> str:
    if disease['pathogenic'] is not None and repeats >= disease['pathogenic']:
        return 'Pathogenic'
    if disease['intermediate'] and disease['intermediate'][0] <= repeats <= disease['intermediate'][1]:
        return 'Intermediate'
    return 'Normal'


def reviewer_svg(locus: str, repeats: list[int]) -> str:
    """A stand-in for REViewer's read pileup SVG: wide and tall, as the real ones are. Base64, as STRipy embeds it."""
    rows = []
    for n in range(40):
        y = 20 + n * 14
        rows.append(
            f'<rect x="{20 + (n * 37) % 300}" y="{y}" width="{900 + (n * 53) % 500}" height="10" fill="#9ecae1"/>'
        )
    svg = (
        '<svg xmlns="http://www.w3.org/2000/svg" width="1800" height="620" viewBox="0 0 1800 620">'
        f'<rect width="1800" height="620" fill="#fff" stroke="#ccc"/>{"".join(rows)}'
        f'<text x="20" y="610" font-size="14">REViewer mockup: {locus} {repeats}</text></svg>'
    )
    return base64.b64encode(svg.encode()).decode()


def locus_result(rng: random.Random, name: str, locus: dict, expanded: bool, big: int | None = None) -> dict:
    repeats = [draw_allele(rng, locus), draw_allele(rng, locus)]
    disease = locus['diseases'][0]
    if expanded and disease['pathogenic'] is not None:
        repeats[1] = disease['pathogenic'] + rng.randint(0, 8)
    if big is not None:
        repeats[1] = big
    ranges = [range_of(r, disease) for r in repeats]
    flag = 3 if 'Pathogenic' in ranges else 2 if 'Intermediate' in ranges else 0
    diseases = {
        d['symbol']: {
            'DiseaseSymbol': d['symbol'],
            'DiseaseName': f'{d["symbol"]} (mockup)',
            'Inheritance': d['inheritance'],
            'NormalRange': {'Min': d['normal'][0], 'Max': d['normal'][1]} if d['normal'] else 'NA',
            'IntermediateRange': {'Min': d['intermediate'][0], 'Max': d['intermediate'][1]}
            if d['intermediate']
            else 'NA',
            'PathogenicCutoff': str(d['pathogenic']),
        }
        for d in locus['diseases']
    }
    return {
        name: {
            'TargetedLocus': {
                'LocusID': name,
                'Motif': locus['motif'],
                'Coordinates': 'chr1:1000-1030',
                'CorrespondingDisease': diseases,
            },
            'Flag': flag,
            'Filter': 'PASS',
            'Alleles': [
                {
                    'Repeats': r,
                    'CI': {'Min': max(0, r - 1), 'Max': r + 1},
                    'Range': rng_label,
                    'IsPopulationOutlier': rng_label != 'Normal',
                    'PopulationZscore': round(
                        rng.uniform(-1.5, 1.5) if rng_label == 'Normal' else rng.uniform(4, 9), 3
                    ),
                }
                for r, rng_label in zip(repeats, ranges, strict=True)
            ],
            'Metadata': {
                'Coverage': rng.randint(25, 45),
                'ReadLength': 151,
                'FragmentLength': 400,
                'TotalOfSpanningReads': [rng.randint(5, 20), rng.randint(5, 20)],
                'TotalOfFlankingReads': [rng.randint(0, 10), rng.randint(0, 10)],
                'TotalOfInrepeatReads': [0, 0],
                'FilterStatus': 'PASS',
                'MatesFullOfRepeats': 0,
                'HighestPathRepeatsInFlanking': {},
                'FullyRepeatedReadSources': {},
            },
            'SVG': reviewer_svg(name, repeats),
        }
    }


def stripy_json(
    rng: random.Random, path: Path, population: dict, expanded_locus: str | None, big: dict[str, int] | None = None
) -> dict:
    loci = sorted({locus for loci in REPORT_LOCI.values() for locus in loci})
    data = {
        'JobDetails': {
            'SoftwareVersion': 'STRipy v2.5 (mockup)',
            'AnalysisType': 'Extended',
            'TimeOfAnalysis': '22.12.2026 10:00',
            'InputFile': '/mockup/SAMPLE.cram',
            'OutputFiles': '/mockup/out',
            'TargetedLoci': loci,
            'SampleSex': 'Female',
            'Reference': {'Genome': 'hg38', 'File': 'mockup.fasta'},
        },
        'GenotypingResults': [
            locus_result(rng, locus, population['loci'][locus], locus == expanded_locus, (big or {}).get(locus))
            for locus in loci
        ],
    }
    path.write_text(json.dumps(data))
    return data


def build_report(
    out: Path,
    sg_id: str = 'CPG1001',
    seed: int = 1,
    population: bool = True,
    svg_flag: int = 1,
    big_alleles: dict[str, int] | None = None,
) -> Path:
    """
    One SG's paediatric subset report, made by make_stripy_reports.py. FMR1 is expanded. Every locus has a REViewer
    stand-in image: svg_flag 1 keeps it for flagged loci only (the pipeline's default), 0 for all.
    """
    out.mkdir(parents=True, exist_ok=True)
    rng = random.Random(seed)  # noqa: S311 - reproducible mock data, not security
    pop = json.loads(POPULATION.read_text())
    json_path = out / f'{sg_id}.stripy.json'
    stripy_json(rng, json_path, pop, expanded_locus='FMR1', big=big_alleles)
    html = out / f'{sg_id}__paediatric.html'
    extra = ['--population', POPULATION, '--chart_js', TEMPLATES / 'population_chart.js'] if population else []
    run(
        BIN / 'make_stripy_reports.py', '--input_json', json_path, '--report_type', 'paediatric',
        '--external_id', f'EXT-{sg_id}', '--loci_list', *REPORT_LOCI['paediatric'], '--output', html,
        '--log_file', out / 'reports.log', '--subset_svg_flag', str(svg_flag),
        '--template', TEMPLATES / 'results_template.html', *extra,
    )  # fmt: skip
    return html


def build_index(out: Path, n_sgs: int = 120, with_alleles: int | None = None, seed: int = 2) -> tuple[Path, dict]:
    """
    A dataset index over n_sgs SGs with both report types (2 rows each), made by index_inputs.py and
    make_stripy_index.py. The first with_alleles SGs (default all) have allele meta. Returns the page and the state.
    """
    out.mkdir(parents=True, exist_ok=True)
    rng = random.Random(seed)  # noqa: S311 - reproducible mock data, not security
    pop = json.loads(POPULATION.read_text())
    records, metadata = {}, {}
    for n in range(n_sgs):
        sg_id = f'CPG{2000 + n}'
        alleles = {}
        if with_alleles is None or n < with_alleles:
            for locus in sorted({locus for loci in REPORT_LOCI.values() for locus in loci}):
                alleles[locus] = [draw_allele(rng, pop['loci'][locus]) for _ in range(2)]
            if n % 17 == 0:
                alleles['FMR1'][1] = 60 + n % 10
        flagged = {'FMR1': 'Red'} if n % 17 == 0 else {'ATXN7': 'Orange'} if n % 11 == 0 else {}
        reports = {
            report_type: {
                'uri': f'gs://cpg-mock-test-web/stripy/1.3/{sg_id}__{report_type}.html',
                'loci': loci if n % 13 else loci[:-1],
                'flags': {k: v for k, v in flagged.items() if k in loci},
                'time_of_analysis': f'{1 + n % 28:02d}.11.2026 10:00',
            }
            for report_type, loci in REPORT_LOCI.items()
        }
        records[sg_id] = {
            'json': f'gs://cpg-mock-test/stripy/{sg_id}.stripy.json',
            'reports': reports,
            'alleles': alleles,
        }
        metadata[sg_id] = {
            'family_id': f'FAM{n // 3:03d}',
            'participant_id': f'PT{n:04d}',
            'external_id': f'S{n:04d}',
            'affected': [1, 2, 0][n % 3],
        }
    state = {'dataset': 'mock', 'display_name': 'mock-dataset', 'records': records, 'metadata': metadata}
    (out / 'state.json').write_text(json.dumps(state))
    (out / 'loci_lists.json').write_text(json.dumps(REPORT_LOCI))
    subprocess.run(
        [
            sys.executable, BIN / 'index_inputs.py', '--state', 'state.json', '--loci-lists', 'loci_lists.json',
            '--web-prefix', 'gs://cpg-mock-test-web', '--web-url', 'https://test-web.example/mock',
            '--index-uri', 'gs://cpg-mock-test-web/stripy/1.3/mock_index.html',
            '--latest-uri', 'gs://cpg-mock-test-web/stripy/mock_index.html', '--project', 'mock-test',
            '--sequencing-type', 'genome', '--loci-version', '1.3', '--ar-guid', 'mock',
        ],
        cwd=out, check=True, capture_output=True, text=True,
    )  # fmt: skip
    page = out / 'mock_index.html'
    subprocess.run(
        [
            sys.executable, BIN / 'make_stripy_index.py', '--manifest', 'manifest.tsv',
            '--dataset', (out / 'title.txt').read_text(), '--output', page.name, '--logfile', 'reports.log',
            '--templates', TEMPLATES, '--distribution', 'distribution.json', '--population', POPULATION,
        ],
        cwd=out, check=True, capture_output=True, text=True,
    )  # fmt: skip
    return page, state


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    root = Path(args.output)
    print(build_report(root / 'report', svg_flag=0, big_alleles={'FXN': 800}))
    print(build_index(root / 'index')[0])
