"""Portable consecutive-two-year CV, selected OOF export, and 40-start refitting."""

from pathlib import Path
import argparse
import json
import os
import shutil
import subprocess
import sys
import pandas as pd
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
SOURCES = ('joint', 'metals', 'machinery')


def score(folder, source, output=None, audit=False, paper=False):
    output = folder if output is None else output
    if audit:
        reference = pd.read_csv(folder / 'cv_ranking.csv')
        paper = len(reference) == 1 and 'scope' in reference and reference.scope.iloc[0] == 'fixed_structure'
        if 'scope' in reference and not reference.scope.eq(
            'fixed_structure' if paper else 'full_grid'
        ).all():
            raise RuntimeError(f'{source}: inconsistent selection scope in ranking')
    files = sorted((folder / 'fits').glob('h*_c*.csv'))
    n_candidates = 1 if paper else 615
    if len(files) != 10 * n_candidates:
        raise RuntimeError(
            f'{source}: expected {10 * n_candidates} fold fits, found {len(files)}. '
            'Use a separate run directory for the published structure and the full grid.'
        )
    df = pd.concat([pd.read_csv(p, dtype={'r_label': str}) for p in files], ignore_index=True)
    if 'SSSE' not in df or not df.source_name.eq(source).all():
        raise RuntimeError(f'{source}: expected source-specific SMSE fold records')
    if len(df) != len(files) or not df.groupby('id').score_cells.sum().eq(5400).all():
        raise RuntimeError(f'{source}: incomplete validation coverage')
    assert not df[['id', 'mask_id']].duplicated().any()
    assert df.groupby('id').mask_id.nunique().eq(10).all()
    assert set(df.id) == set(range(1, n_candidates + 1)) and set(df.mask_id) == set(range(1, 11))
    rows = []
    for cid, z in df.groupby('id'):
        f = z.iloc[0]
        # Pool held-out cells to account for the unequal economy fold sizes.
        active = ('metals', 'machinery') if source == 'joint' else (source,)
        cols = [f'SSSE_{name}' for name in active]
        valid = z.valid.all() and np.isfinite(z[cols].to_numpy()).all()
        if valid and not np.allclose(z[cols].sum(axis=1), z.SSSE, rtol=1e-12, atol=1e-12):
            raise ValueError(f'{source}: inconsistent standardized errors for candidate {cid}')
        smse = z.SSSE.sum() / (len(active) * z.score_cells.sum()) if valid else float('inf')
        row = dict(
            id=int(cid),
            K=int(f.K),
            rc=int(f.rc),
            r_label=f.r_label,
            cv=smse,
            failed_masks=int((~z.valid).sum()),
            nonconverged_masks=int((z.valid & ~z.converged).sum()),
        )
        if source == 'joint':
            row.update(
                smse_metals=z.SSSE_metals.sum() / 5400,
                smse_machinery=z.SSSE_machinery.sum() / 5400,
            )
        else:
            row['sum_r'] = int(f.sum_r)
        rows.append(row)
    order = (
        ['cv', 'K', 'rc', 'r_label', 'id']
        if source == 'joint'
        else ['cv', 'K', 'rc', 'sum_r', 'id']
    )
    rank = pd.DataFrame(rows).sort_values(order).reset_index(drop=True)
    if not np.isfinite(rank.cv.min()):
        raise RuntimeError(f'{source}: no candidate scored all ten folds successfully')
    rank['rank'] = rank.index + 1
    rank['delta_cv'] = rank.cv - rank.cv.min()
    rank['metric'] = 'SMSE'
    rank['scope'] = 'fixed_structure' if paper else 'full_grid'
    output.mkdir(parents=True, exist_ok=True)
    rank.to_csv(output / 'cv_ranking.csv', index=False)
    df.to_csv(output / 'cv_masks.csv', index=False)
    summary = dict(
        source=source,
        method='years2_5',
        metric='SMSE',
        candidates=n_candidates,
        training_fits=len(df),
        selection_performed=not paper,
        all_masks_valid=bool(df.valid.all()),
    )
    summary['fixed_structure' if paper else 'winner'] = rank.iloc[0].to_dict()
    if audit:
        reference = reference.set_index('id').sort_index()
        computed = rank.set_index('id').sort_index()
        fields = ['K', 'rc', 'r_label', 'metric', 'rank']
        if source == 'joint':
            for col in ('smse_metals', 'smse_machinery'):
                np.testing.assert_allclose(reference[col], computed[col], rtol=1e-12, atol=1e-13)
        if not reference[fields].equals(computed[fields]) or not np.allclose(
            reference.cv, computed.cv, rtol=1e-12, atol=1e-13
        ):
            raise RuntimeError(f'{source}: candidate identities or scores differ from the ranking')
        if int(reference.sort_values('rank').index[0]) != int(rank.iloc[0].id):
            raise RuntimeError(f'{source}: top candidate mismatch')
        finite = np.isfinite(reference.cv) & np.isfinite(computed.cv)
        summary.update(
            status='passed',
            reference_scores_equal=True,
            max_abs_cv_difference=float(
                np.max(np.abs(reference.cv[finite] - computed.cv[finite]))
            ),
            input_scores_unmodified=True,
        )
    (output / 'summary.json').write_text(json.dumps(summary, indent=2), encoding='utf-8')
    print(source, rank.head(5).to_string(index=False), sep='\n', flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        '--stage',
        choices=['prepare', 'all', 'paper', 'train', 'score', 'audit', 'export', 'refit', 'smoke'],
        help='all searches all 615 structures, paper evaluates the published structure only.',
        default='prepare',
    )
    p.add_argument('--source', choices=[*SOURCES, 'all'], default='all')
    p.add_argument('--out')
    p.add_argument(
        '--input', default='runs/blocked_cv', help='Input for audit, prediction export or refitting.'
    )
    p.add_argument('--workers', type=int, default=1)
    p.add_argument('--rscript', default=os.environ.get('RSCRIPT') or shutil.which('Rscript'))
    a = p.parse_args()
    if not a.out:
        a.out = 'runs/cv_audit' if a.stage == 'audit' else 'runs/blocked_cv'
    if a.workers < 1:
        p.error('--workers must be positive')
    output = Path(a.out)
    if (
        output.is_absolute()
        or '..' in output.parts
        or not output.parts
        or output.parts[0] != 'runs'
    ):
        p.error('--out must be package-relative under runs/')
    if a.stage not in ('score', 'audit') and not a.rscript:
        p.error('Specify --rscript or set RSCRIPT.')
    sources = SOURCES if a.source == 'all' else [a.source]
    env = os.environ.copy()
    for key in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
        env[key] = '1'

    def r(script, *args):
        cmd = [a.rscript, '--vanilla', str(HERE / script), *map(str, args)]
        print('Running:', subprocess.list2cmdline(cmd), flush=True)
        subprocess.run(cmd, cwd=ROOT, env=env, check=True)

    paper = a.stage == 'paper'
    if paper:
        a.workers = min(a.workers, 10)
        print('Fixed structure K=2, rc=1, r=(1,1). No structure selection.', flush=True)
        for name in sources:
            fits = ROOT / output / name / 'fits'
            if any(not f.name.endswith('_c0001.csv') for f in fits.glob('h*_c*.csv')):
                p.error('Choose a separate --out folder for the fixed-structure run.')
    if a.stage in ('prepare', 'all', 'paper', 'smoke'):
        r('prepare.R', '--out', a.out, '--source', a.source)
    if a.stage in ('train', 'all', 'paper', 'smoke'):
        for source in sources:
            if a.workers == 1 and a.stage != 'smoke':
                r('worker.R', '--out', a.out, '--source', source, '--grid', 'paper' if paper else 'all')
                continue
            # Serial first job compiles the shared cache and also validates the worker.
            r(
                'worker.R',
                '--out',
                a.out,
                '--source',
                source,
                '--worker',
                '1',
                '--workers',
                '1',
                '--smoke',
                'true',
            )
            if a.stage == 'smoke':
                continue
            logs = ROOT / output / source / 'logs'
            logs.mkdir(parents=True, exist_ok=True)
            children = []
            try:
                for worker in range(1, a.workers + 1):
                    stream = (logs / f'worker_{worker:02d}.log').open('wb')
                    cmd = [
                        a.rscript,
                        '--vanilla',
                        str(HERE / 'worker.R'),
                        '--out',
                        a.out,
                        '--source',
                        source,
                        '--worker',
                        str(worker),
                        '--workers',
                        str(a.workers),
                        '--smoke',
                        'false',
                        '--grid',
                        'paper' if paper else 'all',
                    ]
                    proc = subprocess.Popen(
                        cmd,
                        cwd=ROOT,
                        env=env,
                        stdin=subprocess.DEVNULL,
                        stdout=stream,
                        stderr=subprocess.STDOUT,
                        creationflags=subprocess.CREATE_NO_WINDOW if os.name == 'nt' else 0,
                    )
                    children.append((worker, proc, stream))
                failed = []
                for worker, proc, stream in children:
                    rc = proc.wait()
                    stream.close()
                    if rc:
                        failed.append((worker, rc))
                if failed:
                    raise RuntimeError(f'{source} workers failed: {failed}; see {logs}')
            finally:
                for _, proc, stream in children:
                    if proc.poll() is None:
                        proc.terminate()
                    stream.close()
    if a.stage in ('all', 'paper', 'score'):
        for source in sources:
            score(ROOT / output / source, source, paper=paper)
    if a.stage == 'audit':
        inp = Path(a.input)
        if inp.is_absolute() or '..' in inp.parts:
            p.error('--input must be a package-relative path')
        if (ROOT / inp).resolve() == (ROOT / output).resolve():
            p.error('Audit output must differ from input')
        for source in sources:
            score(ROOT / inp / source, source, ROOT / output / source, audit=True)
    if a.stage == 'export':
        r('export.R', '--input', a.input, '--out', a.out, '--source', a.source)
    if a.stage == 'refit':
        r('refit.R', '--input', a.input, '--out', a.out, '--source', a.source)


if __name__ == '__main__':
    main()
