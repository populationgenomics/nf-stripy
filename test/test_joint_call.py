"""JOINT_CALL, run for real: it waits for a STRipy JSON that isn't published yet, and fails if one never is."""

import os
import shutil
import subprocess
import sys
import threading
import time
from pathlib import Path

import pytest
from conftest import stripy_json

ROOT = Path(__file__).parents[1]

pytestmark = pytest.mark.skipif(shutil.which('nextflow') is None, reason='nextflow not installed')


def run_joint_call(tmp_path: Path, wait_minutes: int) -> subprocess.CompletedProcess:
    """JOINT_CALL over CPG1's JSON, which exists, and CPG2's, which doesn't yet."""
    stripy_json(tmp_path / 'published' / 'CPG1.stripy.json', {})
    (tmp_path / 'gene_map.json').write_text('{}')
    (tmp_path / 'bin').symlink_to(ROOT / 'bin')
    (tmp_path / 'main.nf').write_text(
        f"""
include {{ JOINT_CALL }} from '{ROOT}/modules/local/joint_call'
workflow {{
    def jsons = ['CPG1', 'CPG2'].collect {{ sg -> file("${{projectDir}}/published/${{sg}}.stripy.json") }}
    def gene_map = file("${{projectDir}}/gene_map.json")
    JOINT_CALL(channel.of([[dataset: 'ds'], jsons, '{{}}']), gene_map, ['AR'], {wait_minutes})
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


def test_waits_for_a_late_json(tmp_path):
    def publish_once_started():
        deadline = time.monotonic() + 60
        while not list(tmp_path.glob('work/*/*/.command.begin')) and time.monotonic() < deadline:
            time.sleep(0.1)
        time.sleep(1)
        stripy_json(tmp_path / 'published' / 'CPG2.stripy.json', {})

    publisher = threading.Thread(target=publish_once_started)
    publisher.start()
    result = run_joint_call(tmp_path, wait_minutes=1)
    publisher.join()
    assert result.returncode == 0, result.stdout + result.stderr
    assert list(tmp_path.glob('work/*/*/joint_call.vcf.gz.tbi'))


def test_fails_naming_a_json_that_never_appears(tmp_path):
    result = run_joint_call(tmp_path, wait_minutes=0)
    assert result.returncode != 0
    [log] = tmp_path.glob('work/*/*/.command.err')
    assert log.read_text().splitlines()[1:] == ['jsons/CPG2.stripy.json']
    assert not list(tmp_path.glob('work/*/*/joint_call.vcf.gz'))
