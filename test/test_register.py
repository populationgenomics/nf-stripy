"""REGISTER_ANALYSIS, run for real over a stand-in cpg_utils that caches like the real one: a file published after the
first check is still seen."""

import json
import os
import shutil
import subprocess
import sys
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


@pytest.mark.skipif(shutil.which('nextflow') is None, reason='nextflow not installed')
def test_waits_for_a_late_file(tmp_path):
    package = tmp_path / 'fake' / 'cpg_utils'
    package.mkdir(parents=True)
    (package / '__init__.py').touch()
    (package / 'existence_checks.py').write_text(EXISTENCE_CHECKS)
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
        'workflow { REGISTER_ANALYSIS(channel.of([\'CPG1\', file("${projectDir}/spec.json")]), 1) }\n'
    )
    result = subprocess.run(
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
    assert result.returncode == 0, result.stdout + result.stderr
    [registered] = (tmp_path / 'work').glob('*/*/registered.json')
    assert json.loads(registered.read_text())['meta'] == spec['meta']
