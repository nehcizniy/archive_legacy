#!/usr/bin/env python3
"""Verify the restored files and run short legacy jobs in a temporary directory."""
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    manifest = json.loads((HERE / 'PROVENANCE.json').read_text())
    for item in manifest['files']:
        if sha(HERE / item['path']) != item['working_sha256']:
            raise ValueError('Packaged source changed: ' + item['path'])
    checks = Path(tempfile.mkdtemp(prefix='glauber-legacy-check-'))
    tested = []
    root_version = None
    for index, scenario in enumerate(manifest['supported_scenarios']):
        output = checks / (scenario + '.root')
        log = checks / (scenario + '.log')
        command = [str(HERE / 'run.sh'), scenario, '50', str(193001 + index), str(output)]
        env = dict(os.environ, LEGACY_LOG=str(log))
        print('CHECK ' + scenario, flush=True)
        subprocess.run(command, env=env, check=True)
        text = log.read_text()
        if 'PASS legacy scenario=' + scenario not in text:
            raise ValueError('Missing validation receipt for ' + scenario)
        root_version = re.search(r'ROOT=([^ ]+)', text).group(1)
        before = sha(output)
        repeat = subprocess.run(command, env=env, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, universal_newlines=True)
        if repeat.returncode != 2 or 'Refusing to overwrite' not in repeat.stdout or sha(output) != before:
            raise ValueError('Output overwrite protection failed')
        tested.append(dict(scenario=scenario, accepted_events=50, seed=193001+index,
                           root_sha256=before, status='PASS'))
    unsupported = subprocess.run([str(HERE / 'run.sh'), 'UU193'],
                                 stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                 universal_newlines=True)
    if unsupported.returncode != 2 or 'Unsupported legacy scenario' not in unsupported.stdout:
        raise ValueError('Unsupported scenario was not rejected')
    image = Path(os.environ.get('SIF', '/home/nehcizniy/eic/local/lib/eic_xl-nightly.sif'))
    environment = dict(root=root_version, container_image=str(image),
                       resolved_image=str(image.resolve()),
                       container_bytes=image.stat().st_size if image.exists() else None,
                       container_mtime_ns=image.stat().st_mtime_ns if image.exists() else None,
                       runtime=os.environ.get('SINGULARITY', '/usr/bin/singularity'),
                       native_root_override=os.environ.get('LEGACY_ROOT_BIN'),
                       shared_container_not_copied=True)
    (HERE / 'ENVIRONMENT.json').write_text(json.dumps(environment, indent=2) + '\n')
    report = dict(status='PASS', root=root_version, runs=tested,
                  checks=['source/header/macro hashes', 'library load and original macro execution',
                          'requested QQ event count', 'QQ selection', 'nucleon/quark participant bounds',
                          'finite impact parameter and response', 'existing output refusal',
                          'unsupported scenario refusal'],
                  temporary_test_directory=str(checks),
                  package_files={str(p.relative_to(HERE)): sha(p)
                                 for p in sorted(HERE.rglob('*'))
                                 if p.is_file() and (p.suffix in ('.C', '.h', '.sh', '.py')
                                                    or p.name in ('README.md', 'PROVENANCE.json', 'ZIP_COMPATIBILITY.patch'))
                                 and 'install' not in p.parts})
    (HERE / 'VALIDATION.json').write_text(json.dumps(report, indent=2) + '\n')
    print('PASS: all %d legacy scenarios; samples/logs are in %s' % (len(tested), checks), flush=True)


if __name__ == '__main__':
    main()
