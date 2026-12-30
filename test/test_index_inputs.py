"""index_inputs.py rebuilds the manifest and log that make_stripy_index.py reads, from a dataset's state."""

import json
import re
import subprocess
import sys
from pathlib import Path

import pytest
from index_inputs import affected_status, distribution, index_lines

BIN = Path(__file__).parents[1] / 'bin'
TEMPLATES = Path(__file__).parents[1] / 'assets' / 'templates'

WEB = 'gs://cpg-ds-main-web'
URL = 'https://main-web.populationgenomics.org.au/ds'


def report(loci, flags=None, version='1.3'):
    return {
        'uri': f'{WEB}/stripy/{version}/x.html',
        'loci_version': version,
        'loci': loci,
        'flags': flags or {},
        'time_of_analysis': '27.02.2026 10:00:00',
    }


STATE = {
    'dataset': 'ds',
    'display_name': 'my-dataset',
    'records': {
        'CPG1': {'json': 'j1', 'reports': {'paediatric': report(['AR', 'ATXN1'], {'ATXN1': 'Pink'}, '1.1')}},
        'CPG2': {'json': 'j2', 'reports': {'paediatric': report(['AR', 'ATXN1', 'FMR1']), 'old': report(['X'])}},
        'CPG3': {'json': 'j3', 'reports': {}},
    },
    'metadata': {
        'CPG1': {'external_id': 'S1', 'participant_id': 'P1', 'family_id': 'F1', 'affected': 2},
        'CPG2': {'external_id': 'S2', 'participant_id': '', 'family_id': '', 'affected': 0},
        'CPG3': {'external_id': 'S3', 'participant_id': 'P3', 'family_id': 'F3', 'affected': 1},
    },
    'joint_call_sgs': None,
}
LISTS = {'paediatric': ['AR', 'ATXN1', 'FMR1'], 'kidney': ['MUC1']}


def test_lines_measure_missing_against_the_current_list():
    manifest, log = index_lines(STATE, LISTS, WEB, URL)
    assert manifest == [
        f'CPG1\tF1\tP1\tpaediatric\t{URL}/stripy/1.1/x.html\tAffected',
        f'CPG2\t\t\tpaediatric\t{URL}/stripy/1.3/x.html\tUnknown',
    ]
    # CPG1's report predates FMR1 joining the list, so FMR1 shows as missing. 'old' is no longer in scope, and no
    # SG has a kidney report, so neither shows
    assert log == [
        'CPG1\tpaediatric\tS1\t27.02.2026 10:00:00\tFMR1\tATXN1:Pink',
        'CPG2\tpaediatric\tS2\t27.02.2026 10:00:00\tNone\t',
    ]


def test_affected_labels():
    assert [affected_status(a) for a in [1, 2, 0, -9, 'Unknown', 7]] == ['Unaffected', 'Affected'] + ['Unknown'] * 4


def run_index_inputs(tmp_path, state):
    (tmp_path / 'state.json').write_text(json.dumps(state))
    (tmp_path / 'lists.json').write_text(json.dumps(LISTS))
    subprocess.run(
        [
            sys.executable, str(BIN / 'index_inputs.py'),
            '--state', 'state.json', '--loci-lists', 'lists.json',
            '--web-prefix', WEB, '--web-url', URL,
            '--index-uri', f'{WEB}/stripy/1.3/ds_index.html', '--latest-uri', f'{WEB}/stripy/ds_index.html',
            '--project', 'ds', '--sequencing-type', 'genome', '--loci-version', '1.3', '--ar-guid', 'run1',
        ],
        cwd=tmp_path,
        check=True,
    )  # fmt: skip


def test_index_page_and_record(tmp_path):
    run_index_inputs(tmp_path, STATE)
    assert (tmp_path / 'title.txt').read_text() == 'My Dataset'
    record = json.loads((tmp_path / 'index.record.json').read_text())
    assert record == {
        'project': 'ds',
        'type': 'dataset_report',
        'output': f'{WEB}/stripy/1.3/ds_index.html',
        'secondary': {'latest': f'{WEB}/stripy/ds_index.html'},
        'sgs': ['CPG1', 'CPG2'],
        'meta': {
            'report_type': 'index',
            'report_subtype': 'stripy',
            'dataset': 'ds',
            'sequencing_type': 'genome',
            'loci_version': '1.3',
            'ar-guid': 'run1',
        },
    }
    # the unchanged index script renders from these inputs
    subprocess.run(
        [
            sys.executable, str(BIN / 'make_stripy_index.py'),
            '--manifest', 'manifest.tsv', '--dataset', 'My Dataset', '--output', 'index.html',
            '--logfile', 'reports.log', '--templates', str(TEMPLATES),
        ],
        cwd=tmp_path,
        check=True,
    )  # fmt: skip
    page = (tmp_path / 'index.html').read_text()
    assert 'My Dataset' in page
    assert f'{URL}/stripy/1.1/x.html' in page
    assert 'CPG2' in page
    assert 'CPG3' not in page
    # SG, family, then the participant's ID under Ext.ID and the sample's under Ext.Sample
    table = page.split('id="report-table"')[1]
    headers = re.findall(r'<th [^>]*>([^<]*)</th>', table)[:4]
    cells = re.findall(r'<td>([^<]*)</td>', table)[:4]
    assert dict(zip(headers, cells, strict=True)) == {
        'Sample': 'CPG1',
        'Family': 'F1',
        'Ext.ID': 'P1',
        'Ext.Sample': 'S1',
    }


def test_no_reports_fails(tmp_path):
    with pytest.raises(subprocess.CalledProcessError):
        run_index_inputs(tmp_path, STATE | {'records': {'CPG3': STATE['records']['CPG3']}})
    assert not (tmp_path / 'index.record.json').exists()


def test_distribution_counts_alleles_over_the_page_sgs():
    state = {
        'records': {
            'CPG1': {'alleles': {'AR': [21, 24], 'FMR1': [30]}},
            'CPG2': {'alleles': {'AR': [21, 21]}},
            'CPG3': {'reports': {}},  # a record made before alleles meta
            'CPG4': {'alleles': {'AR': [99]}},  # not on the page
        }
    }
    assert distribution(state, ['CPG1', 'CPG2', 'CPG3']) == {
        'loci': {
            'AR': {'counts': {'21': 3, '24': 1}, 'samples': 2},
            'FMR1': {'counts': {'30': 1}, 'samples': 1},
        },
        'samples_with_data': 2,
        'samples_total': 3,
    }


def test_distribution_counts_sort_numerically():
    state = {'records': {'CPG1': {'alleles': {'AR': [100, 9, 21]}}}}
    assert list(distribution(state, ['CPG1'])['loci']['AR']['counts']) == ['9', '21', '100']


def test_index_page_embeds_distribution_and_population(tmp_path):
    state = json.loads(json.dumps(STATE))
    state['records']['CPG1']['alleles'] = {'AR': [21, 24]}
    run_index_inputs(tmp_path, state)
    dist = json.loads((tmp_path / 'distribution.json').read_text())
    assert dist['loci'] == {'AR': {'counts': {'21': 1, '24': 1}, 'samples': 1}}
    subprocess.run(
        [
            sys.executable, str(BIN / 'make_stripy_index.py'),
            '--manifest', 'manifest.tsv', '--dataset', 'My Dataset', '--output', 'index.html',
            '--logfile', 'reports.log', '--templates', str(TEMPLATES),
            '--distribution', 'distribution.json',
            '--population', str(Path(__file__).parent / 'data' / 'stripy_population.json'),
        ],
        cwd=tmp_path,
        check=True,
    )  # fmt: skip
    page = (tmp_path / 'index.html').read_text()
    embedded = page.split('<script type="application/json" id="dataset-distribution">')[1].split('</script>')[0]
    assert json.loads(embedded) == dist
    assert 'global.StripyCharts' in page  # the chart code is included


def test_index_page_without_distribution_embeds_null(tmp_path):
    run_index_inputs(tmp_path, STATE)
    subprocess.run(
        [
            sys.executable, str(BIN / 'make_stripy_index.py'),
            '--manifest', 'manifest.tsv', '--dataset', 'My Dataset', '--output', 'index.html',
            '--logfile', 'reports.log', '--templates', str(TEMPLATES),
        ],
        cwd=tmp_path,
        check=True,
    )  # fmt: skip
    page = (tmp_path / 'index.html').read_text()
    assert '<script type="application/json" id="dataset-distribution">null</script>' in page
