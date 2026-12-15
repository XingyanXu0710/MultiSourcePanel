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


def score(folder, source, output=None, audit=False):
    output = folder if output is None else output
    files = sorted((folder / 'fits').glob('h*_c*.csv'))
    if len(files) != 6090:
        raise RuntimeError(
            f'{source}: {len(files)} of 6090 fits; incomplete grid cannot select a winner.'
        )
    df = pd.concat([pd.read_csv(p) for p in files], ignore_index=True)
    assert not df[['id', 'mask_id']].duplicated().any()
    assert df.groupby('id').mask_id.nunique().eq(10).all()
    assert set(df.id) == set(range(1, 610)) and set(df.mask_id) == set(range(1, 11))
    rows = []
    for cid, z in df.groupby('id'):
        f = z.iloc[0]
        sse = z.SSE.sum() if 'SSE' in z else z.SSE_metals.sum() + z.SSE_machinery.sum()
        cols = ['SSE'] if 'SSE' in z else ['SSE_metals', 'SSE_machinery']
        if not z.valid.all() or not np.isfinite(z[cols].to_numpy()).all():
            sse = float('inf')
        row = dict(
            id=int(cid),
            K=int(f.K),
            rc=int(f.rc),
            r_label=f.r_label,
            cv=sse / (10800 if source == 'joint' else 5400),
            failed_masks=int((~z.valid).sum()),
            nonconverged_masks=int((z.valid & ~z.converged).sum()),
        )
        if source == 'joint':
            row.update(
                mse_metals=z.SSE_metals.sum() / 5400, mse_machinery=z.SSE_machinery.sum() / 5400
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
    rank['rank'] = rank.index + 1
    rank['delta_cv'] = rank.cv - rank.cv.min()
    output.mkdir(parents=True, exist_ok=True)
    rank.to_csv(output / 'cv_ranking.csv', index=False)
    df.to_csv(output / 'cv_masks.csv', index=False)
    summary = dict(
        source=source,
        method='years2_5',
        candidates=609,
        training_fits=len(df),
        winner=rank.iloc[0].to_dict(),
        all_masks_valid=bool(df.valid.all()),
    )
    if audit:
        reference = pd.read_csv(folder / 'cv_ranking.csv').set_index('id').sort_index()
        computed = rank.set_index('id').sort_index()
        assert reference.index.equals(computed.index)
        assert np.allclose(reference.cv, computed.cv, rtol=1e-12, atol=1e-13)
        assert int(reference.sort_values('rank').index[0]) == int(rank.iloc[0].id)
        finite = np.isfinite(reference.cv) & np.isfinite(computed.cv)
        summary.update(
            status='passed',
            reference_scores_equal=True,
            max_abs_cv_difference=float(
                np.max(np.abs(reference.cv[finite] - computed.cv[finite]))
            ),
            frozen_inputs_unmodified=True,
        )
    (output / 'summary.json').write_text(json.dumps(summary, indent=2), encoding='utf-8')
    print(source, rank.head(5).to_string(index=False), sep='\n', flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        '--stage',
        choices=['prepare', 'all', 'train', 'score', 'audit', 'export', 'refit', 'smoke'],
        default='prepare',
    )
    p.add_argument('--source', choices=[*SOURCES, 'all'], default='all')
    p.add_argument('--out', default='runs/blocked_cv')
    p.add_argument(
        '--input', default='reference/blocked_cv', help='Read-only input for export/refit.'
    )
    p.add_argument('--workers', type=int, default=1)
    p.add_argument('--rscript', default=os.environ.get('RSCRIPT') or shutil.which('Rscript'))
    a = p.parse_args()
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

    if a.stage in ('prepare', 'all', 'smoke'):
        r('prepare.R', '--out', a.out, '--source', a.source)
    if a.stage in ('train', 'all', 'smoke'):
        for source in sources:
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
    if a.stage in ('all', 'score'):
        for source in sources:
            score(ROOT / output / source, source)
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
