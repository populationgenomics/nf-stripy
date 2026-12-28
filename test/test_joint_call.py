"""JOINT_CALL, run for real: it makes an indexed VCF, and fails naming any STRipy JSON that is missing."""

import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
from conftest import stripy_json

ROOT = Path(__file__).parents[1]

pytestmark = pytest.mark.skipif(shutil.which('nextflow') is None, reason='nextflow not installed')


def run_joint_call(tmp_path: Path, existing: list[str]) -> subprocess.CompletedProcess:
    """JOINT_CALL over CPG1's and CPG2's JSONs, of which only some exist."""
    for sg in existing:
        stripy_json(tmp_path / 'published' / f'{sg}.stripy.json', {})
    (tmp_path / 'gene_map.json').write_text('{}')
    (tmp_path / 'bin').symlink_to(ROOT / 'bin')
    (tmp_path / 'main.nf').write_text(
        f"""
include {{ JOINT_CALL }} from '{ROOT}/modules/local/joint_call'
workflow {{
    def jsons = ['CPG1', 'CPG2'].collect {{ sg -> file("${{projectDir}}/published/${{sg}}.stripy.json") }}
    def gene_map = file("${{projectDir}}/gene_map.json")
    JOINT_CALL(channel.of([[dataset: 'ds'], jsons, '{{}}']), gene_map, ['AR'])
}}
"""
    )
    path = f'{Path(sys.executable).parent}{os.pathsep}{os.environ["PATH"]}'
    return subprocess.run(
        ['nextflow', 'run', 'main.nf'],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        env=os.environ | {'NXF_DISABLE_CHECK_LATEST': 'true', 'PATH': path},
        check=False,
    )


def test_makes_an_indexed_vcf(tmp_path):
    result = run_joint_call(tmp_path, ['CPG1', 'CPG2'])
    assert result.returncode == 0, result.stdout + result.stderr
    assert list(tmp_path.glob('work/*/*/joint_call.vcf.gz.tbi'))


def test_fails_naming_a_missing_json(tmp_path):
    result = run_joint_call(tmp_path, ['CPG1'])
    assert result.returncode != 0
    [log] = tmp_path.glob('work/*/*/.command.err')
    assert log.read_text().splitlines()[1:] == ['jsons/CPG2.stripy.json']
    assert not list(tmp_path.glob('work/*/*/joint_call.vcf.gz'))
