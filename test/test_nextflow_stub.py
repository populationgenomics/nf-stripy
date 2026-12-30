"""Offline `nextflow run -stub` checks of main.nf's wiring: who runs STRipy, who gets which reports, published paths
per dataset, record specs (from the real stripy_record.py), the dataset-wide index and joint call, and the joint
call skip rule. Placeholder files stand in for data; skipped when nextflow isn't on PATH."""

import json
import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest

pytestmark = pytest.mark.skipif(shutil.which('nextflow') is None, reason='nextflow not installed')

MAIN_NF = Path(__file__).parents[1] / 'main.nf'
INDEX_NF = Path(__file__).parents[1] / 'stripy_index.nf'
VERSION = '1.3'

# a cut-down stand-in for production-pipelines-configuration's config/nf-stripy/params.yaml, written per test
STUB_PARAMS = {
    'loci_version': VERSION,
    'stripy_analysis_type': 'extended',
    'custom_bed_only': False,
    'subset_svg_flag_threshold': 1,
    'stripy_locus_list': 'default',
    'joint_call_loci_list': 'default_with_exclusions',
    'stripy_config': {'output_json': True},
    'stripy_dataset_config': {},
    'loci_list_datasets': {
        'default_with_exclusions': ['rdnow'],
        'paediatric': ['rdnow'],
        'neuro_with_research_inclusions': ['perth-neuro'],
    },
    'loci_lists': {
        'default': ['AR', 'ATXN1', 'HTT'],
        'default_with_exclusions': ['AR', 'ATXN1'],
        'paediatric': ['AR', 'FMR1'],
        'neuro_with_research_inclusions': ['ATXN1', 'HTT'],
    },
}


def params_file(directory: Path, extra: dict | None = None) -> Path:
    """STUB_PARAMS, and any extra, as a params file (JSON, which -params-file reads as well as YAML)."""
    path = directory / 'params.json'
    path.write_text(json.dumps(STUB_PARAMS | (extra or {})))
    return path


def row(
    sg_id: str,
    dataset: str,
    data: Path,
    run: bool,
    needed: list[str],
    previous: dict | None = None,
    cram_ref: str = '',
) -> dict:
    return {
        'sg_id': sg_id,
        'dataset': dataset,
        'project': dataset,
        'external_id': f'EXT {sg_id}',
        'sex': 'female',
        'cram': str(data / 'x.cram'),
        'crai': str(data / 'x.cram.crai'),
        'cram_ref': cram_ref,
        'previous': previous,
        'run_stripy': run,
        'reports_needed': needed,
    }


@pytest.fixture
def run(tmp_path):
    """
    Run main.nf in stub mode over a prepared sheet: CPG1 new and CPG2 needing one more report (rdnow), CPG3 up to
    date (rdnow), CPG4 new (perth-neuro). Returns a runner giving (result, output root, trace rows, work dir).
    """
    data = tmp_path / 'data'
    data.mkdir()
    for name in ['x.cram', 'x.cram.crai', 'ref.fa', 'ref.fa.fai', 'align.fa', 'align.fa.fai', 'gff3.gz']:
        (data / name).touch()
    (data / 'CPG2.stripy.json').write_text('{}')
    previous = {
        'id': 9,
        'json': str(data / 'CPG2.stripy.json'),
        'html': 'gs://cpg-rdnow-main-web/stripy/CPG2.stripy.html',
        'reports': {'paediatric': 'gs://cpg-rdnow-main-web/stripy/1.2/CPG2__paediatric.html'},
        'meta': {'reports': {'paediatric': {'loci_version': '1.2', 'loci': ['AR'], 'flags': {}}}},
    }
    sheet = [
        row('CPG1', 'rdnow', data, True, ['default_with_exclusions', 'paediatric']),
        row('CPG2', 'rdnow', data, False, ['default_with_exclusions'], previous),
        row('CPG3', 'rdnow', data, False, [], previous),
        # its cram analysis records the reference it was written against, read in place of --ref_fasta
        row('CPG4', 'perth-neuro', data, True, ['neuro_with_research_inclusions'], cram_ref=str(data / 'align.fa')),
    ]
    (tmp_path / 'sheet.json').write_text(json.dumps(sheet))

    def _run(
        *args: str,
        joint_call_sgs: list[str] | None = None,
        gene_map_exists: bool = True,
        params: bool = True,
        ids: dict[str, list[str]] | None = None,  # in the params file, instead of --cohorts
        only: list[str] | None = None,  # the SGs to keep in the sheet, if not all
    ):
        if only:
            (tmp_path / 'sheet.json').write_text(json.dumps([r for r in sheet if r['sg_id'] in only]))
        config = (
            f"process {{ withName: 'BUILD_SAMPLESHEET' {{ ext.stub_samplesheet = '{tmp_path / 'sheet.json'}' }} }}\n"
        )
        if joint_call_sgs is not None:
            sgs = json.dumps(joint_call_sgs)
            config += f"process {{ withName: 'DATASET_STATE' {{ ext.stub_joint_call_sgs = {sgs} }} }}\n"
        (tmp_path / 'stub.config').write_text(config)
        gene_map = data / 'gene_map.json'
        if gene_map_exists:
            gene_map.write_text('{}')
        out = tmp_path / 'results'
        trace = tmp_path / 'trace.txt'
        trace.unlink(missing_ok=True)
        result = subprocess.run(
            [
                'nextflow', 'run', str(MAIN_NF), '-stub', '-profile', 'test',
                '-c', str(tmp_path / 'stub.config'),
                *(['-params-file', str(params_file(tmp_path, ids))] if params else []),
                '-with-trace', str(trace),
                *([] if ids else ['--cohorts', 'COH1']),
                '--output_root', str(out),
                '--gene_map', str(gene_map),
                '--ensembl_gff3', str(data / 'gff3.gz'),
                '--ref_fasta', str(data / 'ref.fa'),
                '--ref_fai', str(data / 'ref.fa.fai'),
                *args,
            ],
            cwd=tmp_path,
            capture_output=True,
            text=True,
            env=os.environ | {'NXF_DISABLE_CHECK_LATEST': 'true'},
            check=False,
        )  # fmt: skip
        rows = []
        if trace.exists():
            lines = trace.read_text().splitlines()
            header = lines[0].split('\t')
            rows = [dict(zip(header, line.split('\t'), strict=True)) for line in lines[1:]]
        return result, out, rows, tmp_path / 'work'

    return _run


def tasks(trace: list[dict], process: str) -> set[str]:
    """The tags of a process's tasks, e.g. RUN_STRIPY (CPG1) -> CPG1."""
    return {r['name'].split(' (')[1].rstrip(')') for r in trace if r['name'].startswith(f'{process} (')}


def published(root: Path) -> set[str]:
    return {str(path.relative_to(root)) for path in root.rglob('*') if path.is_file()}


def record(work: Path, name: str) -> dict:
    [path] = work.glob(f'*/*/{name}')
    return json.loads(path.read_text())


def test_full_run(run):
    result, out, trace, work = run()
    assert result.returncode == 0, result.stdout + result.stderr

    assert tasks(trace, 'RUN_STRIPY') == {'CPG1', 'CPG4'}
    assert tasks(trace, 'MAKE_REPORTS') == {'CPG1', 'CPG2', 'CPG4'}  # CPG3 has every report in scope
    assert tasks(trace, 'DATASET_STATE') == {'rdnow', 'perth-neuro'}
    assert not [r for r in trace if r['name'].startswith('MAKE_INDEX')]  # stripy_index.nf's job
    assert tasks(trace, 'JOINT_CALL') == {'rdnow', 'perth-neuro'}
    assert not [r for r in trace if r['name'].startswith('PARSE_GFF')]
    assert not [r for r in trace if r['name'].startswith('REGISTER')]  # --register false in the test profile

    # each CRAM is read with the reference its analysis records, else --ref_fasta
    staged = {
        re.search(r'(CPG\d+)\.stripy\.json', task.joinpath('.command.sh').read_text())[1]: sorted(
            p.name for p in (task / 'ref').iterdir()
        )
        for task in (ref.parent for ref in work.glob('*/*/ref'))
    }
    assert staged == {'CPG1': ['ref.fa', 'ref.fa.fai'], 'CPG4': ['align.fa', 'align.fa.fai']}

    assert published(out) == {
        'ds/main/stripy/runs/local-test/samplesheet.json',
        'rdnow/main/stripy/CPG1.stripy.json',
        'rdnow/main/stripy/CPG1.stripy.log.txt',
        'rdnow/main-web/stripy/CPG1.stripy.html',
        f'rdnow/main-web/stripy/{VERSION}/CPG1__default_with_exclusions.html',
        f'rdnow/main-web/stripy/{VERSION}/CPG1__paediatric.html',
        f'rdnow/main-web/stripy/{VERSION}/CPG2__default_with_exclusions.html',
        'rdnow/main/stripy/joint_call/local-test/joint_call.vcf.gz',
        'rdnow/main/stripy/joint_call/local-test/joint_call.vcf.gz.tbi',
        'perth-neuro/main/stripy/CPG4.stripy.json',
        'perth-neuro/main/stripy/CPG4.stripy.log.txt',
        'perth-neuro/main-web/stripy/CPG4.stripy.html',
        f'perth-neuro/main-web/stripy/{VERSION}/CPG4__neuro_with_research_inclusions.html',
        'perth-neuro/main/stripy/joint_call/local-test/joint_call.vcf.gz',
        'perth-neuro/main/stripy/joint_call/local-test/joint_call.vcf.gz.tbi',
    }

    # a new SG's record points at what this run published
    new = record(work, 'CPG1.record.json')
    assert new['output'] == str(out / 'rdnow/main/stripy/CPG1.stripy.json')
    assert set(new['secondary']) == {'html', 'report_default_with_exclusions', 'report_paediatric'}
    assert new['meta']['json']['ar-guid'] == 'local-test'

    # a reused JSON keeps its record's files, and adds the new report
    reused = record(work, 'CPG2.record.json')
    assert reused['output'].endswith('data/CPG2.stripy.json')
    assert reused['secondary'] == {
        'html': 'gs://cpg-rdnow-main-web/stripy/CPG2.stripy.html',
        'report_paediatric': 'gs://cpg-rdnow-main-web/stripy/1.2/CPG2__paediatric.html',
        'report_default_with_exclusions': str(
            out / f'rdnow/main-web/stripy/{VERSION}/CPG2__default_with_exclusions.html'
        ),
    }
    assert reused['meta']['reports']['paediatric']['loci_version'] == '1.2'
    assert 'json' not in reused['meta']  # its origin isn't known, and this run didn't make it

    # each dataset's joint call links every SG in the dataset with a stripy record
    joint_calls = [json.loads(path.read_text()) for path in work.glob('*/*/joint_call.record.json')]
    assert {spec['meta']['dataset']: spec['sgs'] for spec in joint_calls} == {
        'rdnow': ['CPG1', 'CPG2'],
        'perth-neuro': ['CPG4'],
    }
    for spec in joint_calls:
        assert spec['type'] == 'vcf'
        assert spec['meta']['vcf_type'] == 'joint_call'
        assert spec['meta']['vcf_subtype'] == 'stripy'
        assert 'stage' not in spec['meta']
        assert spec['secondary'] == {'index': f'{spec["output"]}.tbi'}


@pytest.mark.parametrize('param', ['cohorts', 'sgids'])
def test_id_list_in_params_file(run, param):
    result, _out, _trace, work = run(ids={param: ['ID1', 'ID2']})
    assert result.returncode == 0, result.stdout + result.stderr
    printed = [path.read_text().splitlines() for path in work.glob('*/*/.command.out')]
    assert [f'--{param} ID1 ID2'] in printed


def test_exome_outputs_have_their_own_directory(run):
    result, out, _trace, work = run('--sequencing_type', 'exome')
    assert result.returncode == 0, result.stdout + result.stderr
    outputs = {path for path in published(out) if '/runs/' not in path}
    assert outputs
    assert all(path.split('/')[2:4] == ['exome', 'stripy'] for path in outputs), outputs
    assert record(work, 'CPG1.record.json')['output'] == str(out / 'rdnow/main/exome/stripy/CPG1.stripy.json')


def test_joint_call_skipped_when_sgs_unchanged(run):
    result, _out, trace, _work = run(joint_call_sgs=['CPG2'], only=['CPG2', 'CPG3', 'CPG4'])
    assert result.returncode == 0, result.stdout + result.stderr
    # rdnow has no new JSON, and its last joint call covers CPG2; perth-neuro has a new one, CPG4's
    assert tasks(trace, 'JOINT_CALL') == {'perth-neuro'}
    assert 'rdnow: joint call skipped' in result.stdout + (Path(_work).parent / '.nextflow.log').read_text()


def test_new_json_remakes_the_joint_call_from_the_task_output(run):
    # the last joint call covers rdnow's SGs already, but CPG1's JSON is new
    result, _out, trace, work = run(joint_call_sgs=['CPG1', 'CPG2'])
    assert result.returncode == 0, result.stdout + result.stderr
    assert tasks(trace, 'JOINT_CALL') == {'rdnow', 'perth-neuro'}
    # CPG1's is RUN_STRIPY's own output, not the published copy; CPG2's is where its record says
    [new] = work.glob('*/*/jsons/CPG1.stripy.json')
    [reused] = work.glob('*/*/jsons/CPG2.stripy.json')
    assert new.resolve().is_relative_to(work.resolve())
    assert reused.resolve() == (work.parent / 'data' / 'CPG2.stripy.json').resolve()


def test_gene_map_built_when_missing(run, tmp_path):
    result, _out, trace, _work = run(gene_map_exists=False)
    assert result.returncode == 0, result.stdout + result.stderr
    assert [r['name'] for r in trace if r['name'].startswith('PARSE_GFF')] == ['PARSE_GFF']
    assert (tmp_path / 'data' / 'gene_map.json').exists()


def test_cohorts_and_sgids_together_fail(run):
    result, *_ = run('--sgids', 'CPG1')
    assert result.returncode != 0
    assert 'Provide exactly one of --cohorts or --sgids' in result.stdout + result.stderr


def test_without_params_file_fails(run):
    """The loci lists and STRipy settings have no defaults in nf-stripy: they come from the params file."""
    result, *_ = run(params=False)
    assert result.returncode != 0
    assert 'is required but no value was provided' in result.stdout + result.stderr


STATE = {
    'dataset': 'rdnow',
    'display_name': 'RDNow (test)',
    'records': {
        'CPG1': {
            'json': 'gs://cpg-rdnow-test/stripy/CPG1.stripy.json',
            'reports': {
                'paediatric': {
                    'uri': 'gs://cpg-rdnow-test-web/stripy/1.3/CPG1__paediatric.html',
                    'loci_version': '1.3',
                    'loci': ['AR'],
                    'flags': {},
                    'time_of_analysis': '27.02.2026 10:00:00',
                }
            },
        },
        'CPG2': {'json': 'gs://cpg-rdnow-test/stripy/CPG2.stripy.json', 'reports': {}},
    },
    'metadata': {
        sg: {'external_id': '', 'participant_id': '', 'family_id': '', 'affected': 0} for sg in ['CPG1', 'CPG2']
    },
    'joint_call_sgs': None,
}


def run_index(
    tmp_path: Path, *args: str, state_data: dict | None = None, extra: dict | None = None
) -> tuple[subprocess.CompletedProcess, Path, Path]:
    """Run stripy_index.nf in stub mode, with a prepared dataset state standing in for Metamist."""
    state = tmp_path / 'state.json'
    state.write_text(json.dumps(state_data or STATE))
    config = tmp_path / 'stub.config'
    config.write_text(f"process {{ withName: 'DATASET_STATE' {{ ext.stub_state = '{state}' }} }}\n")
    out = tmp_path / 'results'
    result = subprocess.run(
        [
            'nextflow', 'run', str(INDEX_NF), '-stub', '-profile', 'test',
            '-c', str(config),
            '-params-file', str(params_file(tmp_path, extra)),
            '--dataset', 'rdnow',
            '--output_root', str(out),
            *args,
        ],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        env=os.environ | {'NXF_DISABLE_CHECK_LATEST': 'true'},
        check=False,
    )  # fmt: skip
    return result, out, tmp_path / 'work'


def test_index_workflow(tmp_path):
    result, out, work = run_index(tmp_path, '--accessLevel', 'test')
    assert result.returncode == 0, result.stdout + result.stderr
    assert published(out) == {
        f'rdnow/test-web/stripy/{VERSION}/rdnow_index.html',
        'rdnow/test-web/stripy/rdnow_index.html',
    }
    spec = record(work, 'index.record.json')
    assert spec['type'] == 'dataset_report'
    assert spec['project'] == 'rdnow-test'
    assert spec['output'] == str(out / f'rdnow/test-web/stripy/{VERSION}/rdnow_index.html')
    assert spec['secondary'] == {'latest': str(out / 'rdnow/test-web/stripy/rdnow_index.html')}
    assert spec['sgs'] == ['CPG1']  # CPG2 has no report in scope, so it isn't on the page
    assert spec['meta']['report_type'] == 'index'
    assert spec['meta']['report_subtype'] == 'stripy'


def test_index_datasets_list_in_params_file(tmp_path):
    datasets = ['rdnow', 'udn-aus']
    extra = {'index_datasets': datasets, 'loci_list_datasets': {'paediatric': datasets}}
    result, out, _work = run_index(tmp_path, '--accessLevel', 'test', extra=extra)
    assert result.returncode == 0, result.stdout + result.stderr
    assert {path.split('/')[0] for path in published(out)} == set(datasets)


def test_exome_index_has_its_own_directory(tmp_path):
    result, out, work = run_index(tmp_path, '--accessLevel', 'test', '--sequencing_type', 'exome')
    assert result.returncode == 0, result.stdout + result.stderr
    pages = {f'rdnow/test-web/exome/stripy/{VERSION}/rdnow_index.html', 'rdnow/test-web/exome/stripy/rdnow_index.html'}
    assert published(out) == pages
    spec = record(work, 'index.record.json')
    assert {spec['output'], spec['secondary']['latest']} == {str(out / page) for page in pages}


def test_empty_index_fails_and_publishes_nothing(tmp_path):
    result, out, _work = run_index(
        tmp_path, '--accessLevel', 'test', state_data=STATE | {'records': {}, 'metadata': {}}
    )
    assert result.returncode != 0
    assert published(out) == set()


def test_index_workflow_refuses_standard(tmp_path):
    result, *_ = run_index(tmp_path, '--accessLevel', 'standard')
    assert result.returncode != 0
    assert 'only runs with --accessLevel full or test' in result.stdout + result.stderr
