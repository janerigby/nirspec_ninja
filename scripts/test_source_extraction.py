#!/usr/bin/env python3
"""Run offline extraction checks in the user's JWST Python environment.

Save separate suite logs and a machine-readable summary for review. Use the
checkout's source, regardless of the working directory or installed version.
No science files or notebook cells are processed.
"""
import argparse
from datetime import datetime
import importlib.metadata
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, help='New output directory; must not already exist')
    parser.add_argument('--timeout', type=int, default=900, help='Seconds per suite (default 900)')
    args = parser.parse_args(argv)
    if args.timeout <= 0:
        parser.error('--timeout must be positive')
    root = Path(__file__).resolve().parents[1]
    if args.output:
        output = args.output.expanduser().resolve()
        output.mkdir(parents=True, exist_ok=False)
    else:
        parent = Path.home() / 'AI_experiments' / 'Temp' / 'source_extraction_review'
        parent.mkdir(parents=True, exist_ok=True)
        output = Path(tempfile.mkdtemp(prefix=datetime.now().strftime('%Y%m%d_%H%M%S_'), dir=parent))
    env = os.environ.copy()
    env['PYTHONPATH'] = str(root / 'src') + (os.pathsep + env['PYTHONPATH'] if env.get('PYTHONPATH') else '')
    env['MPLBACKEND'] = 'Agg'
    env['MPLCONFIGDIR'] = str(output / 'mplconfig')
    env['TMPDIR'] = str(output / 'scratch')
    Path(env['TMPDIR']).mkdir()
    versions = {}
    for package in ('jwst', 'numpy', 'astropy', 'scipy', 'pandas', 'matplotlib'):
        try:
            versions[package] = importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError:
            versions[package] = 'not installed'
    summary = dict(started=datetime.now().astimezone().isoformat(),
                   checkout=str(root), python=sys.executable, python_version=sys.version,
                   packages=versions, suites=[])
    summary_path = output / 'summary.json'

    def save():
        summary_path.write_text(json.dumps(summary, indent=2) + '\n')

    save()
    print(f'Review output: {output}', flush=True)
    for pattern in ('test_source_extraction.py', 'test_fixed_slit_extraction.py',
                    'test_source_detection.py', 'test_notebook_stage_settings.py',
                    'test_source_redshift.py', 'test_source_review.py', 'test_bobcat.py'):
        log = output / (Path(pattern).stem + '.log')
        command = [sys.executable, '-u', '-m', 'unittest', 'discover',
                   '-s', str(root / 'tests'), '-p', pattern, '-v']
        result = dict(suite=pattern, command=command, log=str(log))
        print(f'Running {pattern}...', flush=True)
        with log.open('w') as handle:
            handle.write('Command: ' + repr(command) + '\n\n')
            handle.flush()
            try:
                completed = subprocess.run(command, cwd=root, env=env, stdout=handle,
                                           stderr=subprocess.STDOUT, timeout=args.timeout)
                result.update(returncode=completed.returncode,
                              status='passed' if completed.returncode == 0 else 'failed')
            except subprocess.TimeoutExpired:
                handle.write(f'\nTIMEOUT after {args.timeout} seconds\n')
                result.update(returncode=None, status='timeout')
            except OSError as error:
                handle.write(f'\nCould not launch tests: {error}\n')
                result.update(returncode=None, status='failed', reason=str(error))
        summary['suites'].append(result)
        save()
        print(f"  {result['status']}: {log}", flush=True)
    summary['finished'] = datetime.now().astimezone().isoformat()
    summary['status'] = 'passed' if all(s['status'] == 'passed' for s in summary['suites']) else 'failed'
    save()
    print(f"Overall: {summary['status']}. Summary: {summary_path}")
    return 0 if summary['status'] == 'passed' else 1


if __name__ == '__main__':
    raise SystemExit(main())
