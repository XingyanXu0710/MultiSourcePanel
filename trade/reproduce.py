"""Portable entry point for the frozen 45-economy empirical replication."""

from pathlib import Path
import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def run(command, env=None):
    print('Running: ' + subprocess.list2cmdline([str(x) for x in command]), flush=True)
    subprocess.run([str(x) for x in command], cwd=ROOT, env=env, check=True)


def verify():
    path = ROOT / 'artifact_checksums.json'
    if not path.exists():
        raise SystemExit(
            'artifact_checksums.json is missing; use the complete release archive.'
        )
    manifest = json.loads(path.read_text(encoding='utf-8'))
    errors = []
    for relative, expected in manifest['files'].items():
        file = ROOT / relative
        actual = hashlib.sha256(file.read_bytes()).hexdigest() if file.is_file() else None
        if actual != expected['sha256']:
            errors.append(relative)
    if errors:
        raise SystemExit('Checksum mismatch or missing files: ' + ', '.join(errors))
    print(f'Verified {len(manifest["files"])} packaged source/reference/data files.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        'action',
        nargs='?',
        default='tables',
        choices=[
            'tables',
            'profiles',
            'partitions',
            'seasonality',
            'evidence',
            'raw',
            'identify',
            'sample',
            'prepare',
            'export',
            'export-oof',
            'refit',
            'refit-single',
            'cv',
            'cv-audit',
            'smoke',
            'verify',
        ],
    )
    parser.add_argument(
        '--rscript', default=os.environ.get('RSCRIPT') or shutil.which('Rscript')
    )
    parser.add_argument('--workers', type=int, default=1)
    parser.add_argument(
        '--source', choices=['joint', 'metals', 'machinery', 'all'], default='all'
    )
    parser.add_argument('--input-dir', type=Path)
    parser.add_argument('--output-dir', type=Path)
    parser.add_argument('--run-dir', type=Path)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error('--workers must be positive')
    if args.action == 'verify':
        verify()
        return
    if args.action == 'sample':
        command = [sys.executable, ROOT / 'scripts/prepare_sample.py']
        if args.output_dir:
            command += ['--output-dir', args.output_dir]
        run(command)
        return
    if args.action == 'raw':
        command = [sys.executable, ROOT / 'scripts/rebuild_upstream.py']
        if args.rscript:
            command += ['--rscript', args.rscript]
        run(command)
        return
    if args.action == 'evidence':
        for script in ['build_extended_profiles.py', 'build_partition_comparison.py']:
            prerequisite = [sys.executable, ROOT / 'scripts' / script]
            if args.output_dir:
                prerequisite += ['--output-dir', args.output_dir]
            run(prerequisite)
        command = [sys.executable, ROOT / 'scripts/build_current_evidence.py']
        if args.output_dir:
            command += ['--output-dir', args.output_dir]
        run(command)
        return
    if args.action == 'partitions':
        if args.input_dir:
            parser.error(
                'partitions redraws the archived independently CV-selected partitions; --input-dir is not supported.'
            )
        command = [sys.executable, ROOT / 'scripts/build_partition_comparison.py']
        if args.output_dir:
            command += ['--output-dir', args.output_dir]
        run(command)
        return
    if args.action == 'seasonality':
        if args.input_dir:
            parser.error(
                'seasonality redraws the archived T120 factor and external reference; --input-dir is not supported.'
            )
        command = [sys.executable, ROOT / 'scripts/build_group_factor_seasonality.py']
        if args.output_dir:
            command += ['--output-dir', args.output_dir]
        run(command)
        return
    if args.action == 'profiles':
        if args.input_dir:
            parser.error(
                'profiles uses the fixed archived 20/25 partition; --input-dir is not supported.'
            )
        command = [sys.executable, ROOT / 'scripts/build_extended_profiles.py']
        if args.output_dir:
            command += ['--output-dir', args.output_dir]
        run(command)
        return
    if args.action == 'tables':
        command = [sys.executable, ROOT / 'scripts/build_tables_figures.py']
        if args.input_dir:
            command += ['--input-dir', args.input_dir]
        if args.output_dir:
            command += ['--output-dir', args.output_dir]
        run(command)
        if not args.input_dir:
            extended = [sys.executable, ROOT / 'scripts/build_extended_profiles.py']
            if args.output_dir:
                extended += ['--output-dir', args.output_dir]
            run(extended)
            partitions = [sys.executable, ROOT / 'scripts/build_partition_comparison.py']
            if args.output_dir:
                partitions += ['--output-dir', args.output_dir]
            run(partitions)
            seasonal = [sys.executable, ROOT / 'scripts/build_group_factor_seasonality.py']
            if args.output_dir:
                seasonal += ['--output-dir', args.output_dir]
            run(seasonal)
            current = [sys.executable, ROOT / 'scripts/build_current_evidence.py']
            if args.output_dir:
                current += ['--output-dir', args.output_dir]
            run(current)
        return
    if args.action == 'cv-audit':
        run(
            [
                sys.executable,
                ROOT / 'scripts/blocked_cv/run.py',
                '--stage',
                'audit',
                '--source',
                args.source,
                '--out',
                args.run_dir or Path('runs/cv_audit'),
            ]
        )
        return
    if not args.rscript:
        parser.error(
            'Rscript is not on PATH; supply --rscript /path/to/Rscript (or set RSCRIPT).'
        )
    env = os.environ.copy()
    for key in ['OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS']:
        env[key] = '1'
    run_dir = args.run_dir or Path('runs') / args.action
    if args.action == 'identify':
        run([args.rscript, '--vanilla', ROOT / 'scripts/normalize_identification.R'], env)
        return
    if args.action in ['cv', 'prepare', 'smoke', 'export-oof', 'refit-single']:
        stage = {
            'cv': 'all',
            'prepare': 'prepare',
            'smoke': 'smoke',
            'export-oof': 'export',
            'refit-single': 'refit',
        }[args.action]
        command = [
            sys.executable,
            ROOT / 'scripts/blocked_cv/run.py',
            '--stage',
            stage,
            '--source',
            args.source,
            '--out',
            args.run_dir or Path('runs/blocked_cv'),
            '--workers',
            args.workers,
            '--rscript',
            args.rscript,
        ]
        run(command, env)
        return
    mode = 'reference' if args.action == 'export' else 'refit'
    run(
        [
            args.rscript,
            '--vanilla',
            ROOT / 'scripts/run_analysis.R',
            '--mode',
            mode,
            '--out',
            run_dir,
            '--workers',
            args.workers,
        ],
        env,
    )
    output_dir = args.output_dir or Path('output') / args.action
    run(
        [
            sys.executable,
            ROOT / 'scripts/build_tables_figures.py',
            '--input-dir',
            run_dir,
            '--output-dir',
            output_dir,
        ],
        env,
    )


if __name__ == '__main__':
    main()
