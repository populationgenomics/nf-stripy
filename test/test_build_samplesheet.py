"""build_samplesheet.py's row rules, over Metamist-shaped SGs."""

import pytest
from build_samplesheet import SamplesheetError, build_rows
from conftest import PROJECT, SCOPE, cram, sg, stripy


def rows(sgs, access_level='standard', rerun=False):
    return {row['sg_id']: row for row in build_rows(sgs, access_level, 'genome', SCOPE, rerun)}


def test_new_sg_runs_stripy_and_needs_every_report_in_scope():
    row = rows([sg('CPG1', [cram(1, 'gs://cpg-ds-main/cram/CPG1.cram')])])['CPG1']
    assert row['run_stripy'] is True
    assert row['reports_needed'] == ['paediatric', 'kidney']  # config order; 'default' isn't in scope for ds
    assert row['previous'] is None
    assert row['dataset'] == PROJECT
    assert row['crai'] == 'gs://cpg-ds-main/cram/CPG1.cram.crai'
    assert row['sex'] == 'male'
    assert row['external_id'] == 'EXT-CPG1'


def test_latest_cram():
    row = rows([sg('CPG1', [cram(1, 'gs://old.cram'), cram(5, 'gs://new.cram')])])['CPG1']
    assert row['cram'] == 'gs://new.cram'


def test_cram_reference_from_its_analysis():
    recorded = cram(1, 'gs://c.cram', ref_fasta='gs://refs/new_align.fasta')
    assert rows([sg('CPG1', [recorded])])['CPG1']['cram_ref'] == 'gs://refs/new_align.fasta'
    # an older CRAM's analysis records none: main.nf falls back to params.ref_fasta
    assert rows([sg('CPG2', [cram(2, 'gs://c.cram')])])['CPG2']['cram_ref'] == ''


def test_existing_record_reuses_json_and_needs_only_missing_reports():
    record = stripy(
        9,
        'gs://a/stripy/CPG1.stripy.json',
        {'html': 'gs://w/CPG1.stripy.html', 'report_paediatric': 'gs://w/1.2/CPG1__paediatric.html'},
        reports={'paediatric': {'loci_version': '1.2'}},
    )
    row = rows([sg('CPG1', [cram(1, 'gs://c.cram'), stripy(3, 'gs://older.json'), record])])['CPG1']
    assert row['run_stripy'] is False
    assert row['reports_needed'] == ['kidney']
    assert row['previous'] == {
        'id': 9,
        'json': 'gs://a/stripy/CPG1.stripy.json',
        'html': 'gs://w/CPG1.stripy.html',
        'reports': {'paediatric': 'gs://w/1.2/CPG1__paediatric.html'},
        'meta': {'reports': {'paediatric': {'loci_version': '1.2'}}},
    }


def test_up_to_date_sg_needs_nothing():
    record = stripy(9, 'gs://j.json', reports={'paediatric': {}, 'kidney': {}})
    row = rows([sg('CPG1', [cram(1, 'gs://c.cram'), record])])['CPG1']
    assert row['run_stripy'] is False
    assert row['reports_needed'] == []


def test_rerun_stripy_remakes_every_report():
    record = stripy(9, 'gs://j.json', reports={'paediatric': {}, 'kidney': {}})
    row = rows([sg('CPG1', [cram(1, 'gs://c.cram'), record])], rerun=True)['CPG1']
    assert row['run_stripy'] is True
    assert row['reports_needed'] == ['paediatric', 'kidney']


def test_skips_sgs_without_cram_and_of_other_types(caplog):
    sgs = [
        sg('CPG1', [cram(1, 'gs://c.cram')]),
        sg('CPG2'),
        sg('CPG3', [cram(2, 'gs://e.cram')], type='exome'),
        sg('CPG1', [cram(1, 'gs://c.cram')]),  # repeated across cohorts
    ]
    assert list(rows(sgs)) == ['CPG1']
    assert 'CPG2: skipping, no completed active cram analysis' in caplog.text
    assert 'CPG3: skipping short-read exome' in caplog.text


def test_unknown_sex_is_blank():
    assert rows([sg('CPG1', [cram(1, 'gs://c.cram')], sex=0)])['CPG1']['sex'] == ''
    no_participant = sg('CPG2', [cram(2, 'gs://c.cram')])
    no_participant['sample']['participant'] = None
    assert rows([no_participant])['CPG2']['sex'] == ''


def test_test_access_level_needs_test_projects():
    assert rows([sg('CPG1', [cram(1, 'gs://c.cram')], project='ds-test')], 'test')['CPG1']['dataset'] == PROJECT
    with pytest.raises(SamplesheetError, match='does not match access level test'):
        rows([sg('CPG1', [cram(1, 'gs://c.cram')])], 'test')
    with pytest.raises(SamplesheetError, match='does not match access level standard'):
        rows([sg('CPG1', [cram(1, 'gs://c.cram')], project='ds-test')])


def test_nothing_to_run_fails():
    with pytest.raises(SamplesheetError, match='No short-read genome'):
        rows([sg('CPG1')])
