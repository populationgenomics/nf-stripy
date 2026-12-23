"""make_stripy_reports.py's log, as stripy_record.py reads it into a record spec, and dataset_state.py's view of
records from Metamist and from this run."""

import json
import subprocess
import sys
from argparse import Namespace
from pathlib import Path

import make_stripy_reports
import pytest
from conftest import LOCI_LISTS, PROJECT, locus, stripy, stripy_json
from dataset_state import build_state, latest_joint_call_sgs, record_from_analysis, record_from_spec
from stripy_record import allele_meta, build_record, outlier_meta

TEMPLATE = str(Path(__file__).parents[1] / 'assets' / 'templates' / 'results_template.html')


def make_report(tmp_path: Path, json_path: str, report_type: str) -> Path:
    out = tmp_path / f'CPG1__{report_type}.html'
    make_stripy_reports.main(
        json_path, str(out), 'EXT1', report_type, LOCI_LISTS[report_type], 1, str(tmp_path / 'reports.log'), TEMPLATE
    )
    return out


def record_args(tmp_path: Path, **overrides: object) -> Namespace:
    (tmp_path / 'lists.json').write_text(json.dumps(LOCI_LISTS))
    args = {
        'sg_id': 'CPG1',
        'dataset': PROJECT,
        'project': PROJECT,
        'sequencing_type': 'genome',
        'ar_guid': 'run2',
        'json': 'gs://a/stripy/CPG1.stripy.json',
        'html': 'gs://w/stripy/CPG1.stripy.html',
        'stripy_json': '',
        'stripy_log': '',
        'previous': '',
        'report': [],
        'report_log': str(tmp_path / 'reports.log'),
        'loci_lists': str(tmp_path / 'lists.json'),
        'loci_version': '1.3',
    }
    return Namespace(**(args | overrides))


@pytest.fixture
def sample_json(tmp_path):
    # FMR1 is in the paediatric list but not in the JSON; ATXN1 is pathogenic (Pink), AR an X-linked male Red
    loci = {
        'AR': locus(1, ('pathogenic', 'normal'), coords='chrX:1-10'),
        'ATXN1': locus(1, ('pathogenic', 'normal')),
        'HTT': locus(0),
    }
    return stripy_json(tmp_path / 'CPG1.stripy.json', loci, sex='Male')


def test_report_embeds_subset_and_logs_flags(tmp_path, sample_json):
    html = make_report(tmp_path, sample_json, 'paediatric').read_text()
    assert '"MissingGenes": [\n            "FMR1"' in html
    assert '"HTT"' not in html
    log = (tmp_path / 'reports.log').read_text()
    assert log == 'CPG1\tpaediatric\tEXT1\t27.02.2026 10:00:00\tFMR1\tAR:Red,ATXN1:Pink\n'


def test_new_json_record(tmp_path, sample_json):
    make_report(tmp_path, sample_json, 'paediatric')
    stripy_log = tmp_path / 'CPG1.stripy.log.txt'
    stripy_log.write_text('x.cram\tATXN1\t2\nx.cram\tHTT\t0\nx.cram\tAR\tNA\n')
    args = record_args(
        tmp_path, stripy_log=str(stripy_log), report=['paediatric=gs://w/stripy/1.3/CPG1__paediatric.html']
    )
    record = build_record(args, '2026-12-22')
    assert record['output'] == 'gs://a/stripy/CPG1.stripy.json'
    assert record['secondary'] == {
        'html': 'gs://w/stripy/CPG1.stripy.html',
        'report_paediatric': 'gs://w/stripy/1.3/CPG1__paediatric.html',
    }
    assert record['sgs'] == ['CPG1']
    meta = record['meta']
    assert meta['outlier_loci'] == {'ATXN1': '2'}
    assert meta['outliers_detected'] is True
    assert meta['json'] == {'ar-guid': 'run2', 'date': '2026-12-22'}
    assert meta['reports'] == {
        'paediatric': {
            'loci_version': '1.3',
            'loci': ['AR', 'ATXN1'],
            'flags': {'AR': 'Red', 'ATXN1': 'Pink'},
            'time_of_analysis': '27.02.2026 10:00:00',
            'ar-guid': 'run2',
            'date': '2026-12-22',
        }
    }


def test_reused_json_record_carries_forward_with_origins(tmp_path, sample_json):
    make_report(tmp_path, sample_json, 'kidney')
    old_report = {'loci_version': '1.2', 'loci': ['AR'], 'flags': {}, 'ar-guid': 'run1', 'date': '2026-01-01'}
    previous = {
        'id': 9,
        'json': 'gs://a/stripy/CPG1.stripy.json',
        'html': 'gs://w/stripy/CPG1.stripy.html',
        'reports': {'paediatric': 'gs://w/stripy/1.2/CPG1__paediatric.html'},
        'meta': {
            'outlier_loci': {},
            'outliers_detected': False,
            'json': {'ar-guid': 'run1', 'date': '2026-01-01'},
            'reports': {'paediatric': old_report},
            'ar-guid': 'run1',
        },
    }
    (tmp_path / 'previous.json').write_text(json.dumps(previous))
    args = record_args(
        tmp_path, previous=str(tmp_path / 'previous.json'), report=['kidney=gs://w/stripy/1.3/CPG1__kidney.html']
    )
    record = build_record(args, '2026-12-22')
    assert record['output'] == 'gs://a/stripy/CPG1.stripy.json'
    assert record['secondary'] == {
        'html': 'gs://w/stripy/CPG1.stripy.html',
        'report_paediatric': 'gs://w/stripy/1.2/CPG1__paediatric.html',
        'report_kidney': 'gs://w/stripy/1.3/CPG1__kidney.html',
    }
    meta = record['meta']
    assert meta['ar-guid'] == 'run2'
    assert meta['json'] == {'ar-guid': 'run1', 'date': '2026-01-01'}
    assert meta['reports']['paediatric'] == old_report
    # MUC1 isn't in the JSON, so it isn't among the loci the report shows
    assert meta['reports']['kidney']['loci'] == ['HTT']
    assert meta['reports']['kidney']['ar-guid'] == 'run2'


def test_record_without_json_fails(tmp_path):
    with pytest.raises(ValueError, match='no previous record'):
        build_record(record_args(tmp_path), '2026-12-22')


def test_outlier_meta_ignores_blank_and_non_numeric(tmp_path):
    log = tmp_path / 'log.txt'
    log.write_text('\nx\tA\t0\nx\tB\tNA\n')
    assert outlier_meta(str(log)) == {'outlier_loci': {}, 'outliers_detected': False}


REPORT_META = {'loci_version': '1.3', 'loci': ['AR'], 'flags': {}, 'time_of_analysis': 't'}


def test_metamist_and_spec_records_read_the_same():
    analysis = stripy(
        1,
        'gs://j.json',
        {'html': 'gs://h', 'report_kidney': 'gs://k', 'report_old': 'gs://o'},
        reports={'kidney': REPORT_META},
    )
    spec = {
        'output': 'gs://j.json',
        'secondary': {'html': 'gs://h', 'report_kidney': 'gs://k'},
        'meta': {'reports': {'kidney': REPORT_META}},
    }
    expected = {'json': 'gs://j.json', 'reports': {'kidney': {'uri': 'gs://k'} | REPORT_META}, 'alleles': {}}
    # a report without meta (made before nf-stripy) can't be measured against its list, so it's left out
    assert record_from_analysis(analysis) == expected
    assert record_from_spec(spec) == expected


def state_sg(sg_id, analyses=(), participant=True):
    sample = {'externalId': f'S-{sg_id}', 'participant': None}
    if participant:
        sample['participant'] = {
            'externalId': f'P-{sg_id}',
            'families': [{'externalId': 'FAM1'}],
            'familyParticipants': [{'affected': 2}],
        }
    return {'id': sg_id, 'sample': sample, 'analyses': list(analyses)}


def vcf(analysis_id, **meta):
    meta = meta or {'vcf_type': 'joint_call', 'vcf_subtype': 'stripy'}
    return {'id': analysis_id, 'type': 'vcf', 'outputs': {'path': 'gs://v'}, 'meta': meta}


def test_dataset_state_overlays_this_runs_records(caplog):
    project = {
        'meta': {'display_name': 'My Dataset'},
        'sequencingGroups': [
            state_sg('CPG1', [stripy(1, 'gs://old1.json'), stripy(4, 'gs://new1.json'), vcf(7)]),
            state_sg('CPG2', [stripy(2, 'gs://old2.json')], participant=False),
            state_sg('CPG3', [vcf(7), vcf(3)]),
        ],
    }
    spec = {'sgs': ['CPG2'], 'output': 'gs://run2.json', 'secondary': {}, 'meta': {'reports': {}}}
    state = build_state(project, PROJECT, 'genome', [spec])
    assert state['display_name'] == 'My Dataset'
    assert {sg: r['json'] for sg, r in state['records'].items()} == {'CPG1': 'gs://new1.json', 'CPG2': 'gs://run2.json'}
    assert state['metadata']['CPG1'] == {
        'external_id': 'S-CPG1',
        'participant_id': 'P-CPG1',
        'family_id': 'FAM1',
        'affected': 2,
    }
    assert state['metadata']['CPG2'] == {'external_id': 'S-CPG2', 'participant_id': '', 'family_id': '', 'affected': 0}
    assert 'CPG2: missing participant or family metadata' in caplog.text
    assert state['joint_call_sgs'] == ['CPG1', 'CPG3']


def test_latest_joint_call_ignores_other_vcfs():
    # cpg-flow-stripy's joint call is identified only by its stage; another workflow's joint call by its subtype
    sgs = [
        state_sg('CPG1', [vcf(9, stage='MakeStripyJointCall')]),
        state_sg('CPG2', [vcf(10, vcf_type='joint_call', vcf_subtype='other')]),
    ]
    assert latest_joint_call_sgs(sgs, 'genome') is None


def test_allele_meta_keeps_passing_loci_with_numeric_repeats(tmp_path):
    path = tmp_path / 'CPG1.stripy.json'
    path.write_text(
        json.dumps(
            {
                'GenotypingResults': [
                    {'AR': {'Filter': 'PASS', 'Alleles': [{'Repeats': 21}, {'Repeats': 24}]}},
                    {'FMR1': {'Filter': 'PASS', 'Alleles': [{'Repeats': 30}]}},  # male X: one allele
                    {'HTT': {'Filter': 'LowNumberReads (<10)', 'Alleles': [{'Repeats': 17}, {'Repeats': 19}]}},
                    {'ATXN1': {'Filter': 'PASS'}},  # no alleles called
                    {'DMPK': {'Filter': 'PASS', 'Alleles': [{'Repeats': 'NA'}, {'Repeats': True}]}},
                ]
            }
        )
    )
    assert allele_meta(str(path)) == {'AR': [21, 24], 'FMR1': [30]}


def test_record_cli_adds_alleles_from_the_json(tmp_path):
    """stripy_record.py adds alleles meta from --stripy-json, new or reused; without it, none."""
    data = tmp_path / 'CPG1.stripy.json'
    data.write_text(json.dumps({'GenotypingResults': [{'AR': {'Filter': 'PASS', 'Alleles': [{'Repeats': 21}]}}]}))
    (tmp_path / 'lists.json').write_text(json.dumps(LOCI_LISTS))
    flags = touch_log(tmp_path)
    base = [
        sys.executable, str(Path(__file__).parents[1] / 'bin' / 'stripy_record.py'),
        '--sg-id', 'CPG1', '--dataset', PROJECT, '--project', PROJECT, '--sequencing-type', 'genome',
        '--ar-guid', 'run2', '--json', 'gs://a/CPG1.stripy.json', '--html', 'gs://w/CPG1.stripy.html',
        '--stripy-log', str(flags), '--report-log', str(tmp_path / 'reports.log'),
        '--loci-lists', str(tmp_path / 'lists.json'), '--loci-version', '1.3',
    ]  # fmt: skip
    subprocess.run([*base, '--stripy-json', str(data), '--output', 'with.json'], cwd=tmp_path, check=True)
    subprocess.run([*base, '--output', 'without.json'], cwd=tmp_path, check=True)
    assert json.loads((tmp_path / 'with.json').read_text())['meta']['alleles'] == {'AR': [21]}
    assert 'alleles' not in json.loads((tmp_path / 'without.json').read_text())['meta']


def touch_log(tmp_path):
    log = tmp_path / 'flags.log'
    log.write_text('')
    return log


def test_dataset_state_reads_alleles_from_metamist_and_specs():
    analysis = {'outputs': {'path': 'gs://j.json', 'secondary_files': {}}, 'meta': {'alleles': {'AR': [21, 24]}}}
    assert record_from_analysis(analysis)['alleles'] == {'AR': [21, 24]}
    assert record_from_analysis({'outputs': {'path': 'gs://j.json'}, 'meta': {}})['alleles'] == {}
    spec = {'output': 'gs://j.json', 'secondary': {}, 'meta': {'alleles': {'AR': [20]}}}
    assert record_from_spec(spec)['alleles'] == {'AR': [20]}


def test_report_embeds_population_for_its_loci_only(tmp_path, sample_json):
    population = Path(__file__).parents[1] / 'assets' / 'stripy_population.json'
    chart = Path(__file__).parents[1] / 'assets' / 'templates' / 'population_chart.js'
    out = tmp_path / 'r.html'
    make_stripy_reports.main(
        sample_json, str(out), 'EXT1', 'paediatric', ['AR', 'FMR1', 'NOT_A_LOCUS'], 1,
        logfile=str(tmp_path / 'reports.log'), template=TEMPLATE, population=str(population), chart_js=str(chart),
    )  # fmt: skip
    page = out.read_text()
    assert '/*PopulationDataJSON*/' not in page
    assert '/*PopulationChartJS*/' not in page
    assert 'StripyCharts' in page
    embedded = page.split('<script type="application/json" id="stripy-population-data">')[1].split('</script>')[0]
    assert sorted(json.loads(embedded)['loci']) == ['AR', 'FMR1']


def test_report_without_population_keeps_placeholders_inert(tmp_path, sample_json):
    out = tmp_path / 'r.html'
    make_stripy_reports.main(
        sample_json, str(out), 'EXT1', 'paediatric', ['AR'], 1, logfile=str(tmp_path / 'reports.log'), template=TEMPLATE
    )
    page = out.read_text()
    assert '<script type="application/json" id="stripy-population-data">/*PopulationDataJSON*/</script>' in page
