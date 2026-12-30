"""REGISTER_ANALYSIS, run for real over a stand-in cpg_utils that caches like the real one: a file published after the
first check is still seen."""

import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

import pytest

ROOT = Path(__file__).parents[1]

# exists() caches for the life of the process, as cpg_utils' does. The late file is published after its first check
EXISTENCE_CHECKS = """
from functools import lru_cache
from pathlib import Path

@lru_cache
def exists(path):
    found = Path(path).exists()
    if path.endswith('late.html'):
        Path(path).touch()
    return found
"""
REGISTRATION = """
import json
from pathlib import Path
from cpg_utils.existence_checks import exists

def create_new(**kwargs):
    missing = [p for p in [kwargs['output'], *kwargs['secondary'].values()] if not exists(p)]
    if missing:
        raise ValueError(f'Missing files detected: {missing}')
    Path('registered.json').write_text(json.dumps(kwargs))
"""


# an existence check that can't run at all, e.g. without GCS access
BROKEN_EXISTENCE_CHECKS = """
def exists(path):
    raise PermissionError('no access to the bucket')
"""


def run_register(tmp_path: Path, existence_checks: str, wait_minutes: int = 1) -> subprocess.CompletedProcess:
    """REGISTER_ANALYSIS over a spec of main.json and late.html, with this stand-in cpg_utils.existence_checks."""
    package = tmp_path / 'fake' / 'cpg_utils'
    package.mkdir(parents=True)
    (package / '__init__.py').touch()
    (package / 'existence_checks.py').write_text(existence_checks)
    (package / 'metamist_registration.py').write_text(REGISTRATION)

    (tmp_path / 'main.json').touch()
    spec = {
        'project': 'ds',
        'type': 'stripy',
        'output': str(tmp_path / 'main.json'),
        'secondary': {'html': str(tmp_path / 'late.html')},
        'sgs': ['CPG1'],
        'meta': {'reports': {'paediatric': {'loci': ['AR']}}},
    }
    (tmp_path / 'spec.json').write_text(json.dumps(spec))
    # bin/ is found beside the main script
    (tmp_path / 'bin').symlink_to(ROOT / 'bin')
    (tmp_path / 'main.nf').write_text(
        f"include {{ REGISTER_ANALYSIS }} from '{ROOT}/modules/local/register_analysis'\n"
        'workflow { REGISTER_ANALYSIS(channel.of([\'CPG1\', file("${projectDir}/spec.json")]), '
        f'{wait_minutes}) }}\n'
    )
    return subprocess.run(
        ['nextflow', 'run', 'main.nf'],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        env=os.environ
        | {
            'NXF_DISABLE_CHECK_LATEST': 'true',
            'PYTHONPATH': str(package.parent),
            'PATH': f'{Path(sys.executable).parent}{os.pathsep}{os.environ["PATH"]}',
        },
        check=False,
    )


@pytest.mark.skipif(shutil.which('nextflow') is None, reason='nextflow not installed')
def test_waits_for_a_late_file(tmp_path):
    result = run_register(tmp_path, EXISTENCE_CHECKS)
    assert result.returncode == 0, result.stdout + result.stderr
    [registered] = (tmp_path / 'work').glob('*/*/registered.json')
    spec = json.loads((tmp_path / 'spec.json').read_text())
    assert json.loads(registered.read_text())['meta'] == spec['meta']


@pytest.mark.skipif(shutil.which('nextflow') is None, reason='nextflow not installed')
def test_failing_check_stops_without_waiting(tmp_path):
    # with 10 minutes to wait, a check that crashes must fail the task straight away, with its own error
    started = time.monotonic()
    result = run_register(tmp_path, BROKEN_EXISTENCE_CHECKS, wait_minutes=10)
    assert time.monotonic() - started < 120
    assert result.returncode != 0
    [err] = (tmp_path / 'work').glob('*/*/.command.err')
    assert 'PermissionError: no access to the bucket' in err.read_text()
    assert 'Existence check failed (exit 1), not waiting for files' in err.read_text()
    assert not list((tmp_path / 'work').glob('*/*/registered.json'))
