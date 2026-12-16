"""Redraw joint-versus-single-source alluvial comparisons from local fits."""

from pathlib import Path
import os
import argparse
import hashlib
import itertools
import json
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.path import Path as MplPath
from matplotlib.patches import PathPatch, Rectangle

ROOT = Path(__file__).resolve().parents[1]
CV = ROOT / os.environ.get("TRADE_CV_DIR", "runs/blocked_cv")
COLORS = {1: '#2e80b5', 2: '#49a747'}
PALE = {1: '#deedf6', 2: '#e0f0da'}


def read_groups(path):
    d = pd.read_csv(path).rename(columns={'iso3': 'country'})
    assert d.country.is_unique and len(d) == 45
    assert set(d.group) == {1, 2}
    return d.set_index('country').group.astype(int)


def align(groups, reference):
    assert set(groups.index) == set(reference.index)
    g = groups.reindex(reference.index)
    options = []
    for perm in itertools.permutations([1, 2]):
        mapping = dict(zip([1, 2], perm))
        adjusted = g.map(mapping)
        options.append((int((adjusted == reference).sum()), mapping, adjusted))
    _, mapping, adjusted = max(options, key=lambda x: x[0])
    return mapping, adjusted


def node_spans(sizes, gap=3.2):
    top = sum(sizes) + gap
    spans = {}
    for group, n in enumerate(sizes, 1):
        spans[group] = (top - n, top)
        top = top - n - gap
    return spans


def flow(ax, x0, x1, left, right, color):
    lo0, hi0 = left
    lo1, hi1 = right
    bend = 0.48 * (x1 - x0)
    points = [
        (x0, hi0),
        (x0 + bend, hi0),
        (x1 - bend, hi1),
        (x1, hi1),
        (x1, lo1),
        (x1 - bend, lo1),
        (x0 + bend, lo0),
        (x0, lo0),
        (x0, hi0),
    ]
    codes = (
        [MplPath.MOVETO]
        + [MplPath.CURVE4] * 3
        + [MplPath.LINETO]
        + [MplPath.CURVE4] * 3
        + [MplPath.CLOSEPOLY]
    )
    ax.add_patch(
        PathPatch(
            MplPath(points, codes),
            facecolor=color,
            edgecolor='white',
            alpha=0.67,
            linewidth=1.2,
            zorder=1,
        )
    )


def draw_panel(ax, counts, title, single_name):
    left = node_spans(counts.sum(axis=1))
    right = node_spans(counts.sum(axis=0))
    a, b, c, d = 0.025, 0.27, 0.77, 0.975
    outgoing = {g: left[g][1] for g in [1, 2]}
    incoming = {g: right[g][1] for g in [1, 2]}
    for i in [1, 2]:
        for j in [1, 2]:
            n = int(counts[i - 1, j - 1])
            if n == 0:
                continue
            yl = (outgoing[i] - n, outgoing[i])
            yr = (incoming[j] - n, incoming[j])
            flow(ax, b, c, yl, yr, COLORS[i])
            outgoing[i] -= n
            incoming[j] -= n
    for spans, x0, x1, is_joint in [(left, a, b, True), (right, c, d, False)]:
        for g in [1, 2]:
            lo, hi = spans[g]
            ax.add_patch(
                Rectangle(
                    (x0, lo),
                    x1 - x0,
                    hi - lo,
                    facecolor=COLORS[g] if is_joint else PALE[g],
                    edgecolor='#535b62',
                    linewidth=1.3,
                    zorder=3,
                )
            )
            if is_joint:
                profile = 'Global mixed' if g == 1 else 'Europe-centered'
                text = f"Joint G{g}\n{profile}\nn = {int(round(hi-lo))}"
            elif single_name == 'Machinery':
                text = f"M&E G{g}\nn = {int(round(hi-lo))}"
            else:
                text = f"{single_name} G{g}\nn = {int(round(hi-lo))}"
            ax.text(
                (x0 + x1) / 2,
                (lo + hi) / 2,
                text,
                ha='center',
                va='center',
                fontsize=12.5,
                linespacing=1.35,
                color='#18252d',
                zorder=4,
            )
    for g in [1, 2]:
        assert abs(outgoing[g] - left[g][0]) < 1e-9
        assert abs(incoming[g] - right[g][0]) < 1e-9
    ax.set_xlim(0, 1)
    ax.set_ylim(-0.5, 48.7)
    ax.axis('off')
    ax.set_title(title, loc='left', fontsize=16, fontweight='bold', pad=17, color='#18252d')


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--output-dir', type=Path, default=ROOT / 'output')
    args = ap.parse_args()
    output = args.output_dir.resolve()
    figdir = output / 'figures'
    tabdir = output / 'tables'
    figdir.mkdir(parents=True, exist_ok=True)
    tabdir.mkdir(parents=True, exist_ok=True)
    paths = {
        'joint': ROOT / 'runs/reader/analysis/country_groups.csv',
        'metals': CV / 'single_source/metals_groups_raw.csv',
        'machinery': CV / 'single_source/machinery_groups_raw.csv',
    }
    ref = read_groups(paths['joint'])
    assert ref.value_counts().to_dict() == {2: 25, 1: 20}
    selection = json.loads(
        (CV / 'single_source/cv_selection_summary.json').read_text()
    )
    assert selection['status'] == 'complete'
    assert all(s['K'] == 2 and s['rc'] == 1 and s['r'] == [1, 1] for s in selection['sources'])
    assert all(
        s['grid_summary']['all_requested_complete_10_masks'] for s in selection['sources']
    )
    data = pd.DataFrame({'joint': ref})
    maps = {}
    tables = {}
    rows = []
    changes = []
    for key in ['metals', 'machinery']:
        maps[key], data[key] = align(read_groups(paths[key]), ref)
        ct = pd.crosstab(data.joint, data[key]).reindex(
            index=[1, 2], columns=[1, 2], fill_value=0
        )
        assert ct.to_numpy().sum() == 45
        tables[key] = ct.to_numpy()
        for i, j in itertools.product([1, 2], repeat=2):
            members = sorted(data.index[(data.joint == i) & (data[key] == j)])
            rows.append(
                dict(
                    source=key,
                    joint_group=i,
                    single_group=j,
                    count=len(members),
                    economies=';'.join(members),
                )
            )
            if i != j:
                changes.extend(
                    dict(source=key, country=e, joint_group=i, single_group=j) for e in members
                )
    data.rename_axis('country').reset_index().to_csv(
        tabdir / '14_source_group_memberships.csv', index=False
    )
    pd.DataFrame(rows).to_csv(tabdir / '15_partition_flows.csv', index=False)
    pd.DataFrame(changes).to_csv(tabdir / '16_partition_membership_changes.csv', index=False)
    plt.rcParams.update(
        {
            'font.family': 'DejaVu Sans',
            'pdf.fonttype': 42,
            'ps.fonttype': 42,
            'svg.fonttype': 'none',
            'savefig.facecolor': 'white',
        }
    )
    fig = plt.figure(figsize=(15.2, 8.0), facecolor='white')
    fig.text(
        0.045,
        0.96,
        'Comparison of Joint and Single-Source Group Partitions',
        fontsize=24,
        fontweight='bold',
        ha='left',
        va='top',
        color='#142532',
    )
    panel_x = [0.04, 0.53]
    for j, (key, title, name) in enumerate(
        [
            ('metals', '(A) Joint vs. metals only', 'Metals'),
            ('machinery', '(B) Joint vs. machinery/electrical only', 'Machinery'),
        ]
    ):
        ax = fig.add_axes([panel_x[j], 0.045, 0.43, 0.755])
        draw_panel(ax, tables[key], title, name)
    stem = 'joint_vs_single_group_partitions'
    for ext in ['png', 'pdf', 'svg']:
        fig.savefig(figdir / f'{stem}.{ext}', dpi=300)
    plt.close(fig)
    caption = r'''\begin{figure}[htbp]
\centering
\includegraphics[width=\textwidth]{figures/joint_vs_single_group_partitions.pdf}
\caption{Joint and single-source group partitions. The left panel compares the joint partition with the metals-only partition, and the right panel compares it with the machinery-and-electrical-only partition. Rectangle heights and ribbon widths are proportional to the numbers of economies. Ribbon colors indicate joint-model groups. Single-source group labels are aligned to maximize agreement with the joint partition. Each model's structure is independently selected by cross-validation.}
\label{fig:joint_single_partitions}
\end{figure}
'''
    fixed = CV.name == 'paper_cv'
    if fixed:
        caption = caption.replace("Each model's structure is independently selected by cross-validation.",
                                  "All three models use the fixed structure reported in the paper.")
    (figdir / f'{stem}.tex').write_text(caption, encoding='utf-8')
    audit = {
        'n': 45,
        'T': 120,
        'structures': {
            'joint': [2, 1, [1, 1]],
            'metals': [2, 1, [1, 1]],
            'machinery': [2, 1, [1, 1]],
        },
        'display_label_maps': maps,
        'flow_counts': {k: v.tolist() for k, v in tables.items()},
        'agreement_counts': {k: int(np.trace(v)) for k, v in tables.items()},
        'input_sha256': {
            k: hashlib.sha256(p.read_bytes()).hexdigest() for k, p in paths.items()
        },
        'geography_used_for_alignment': False,
        'fit_type': 'Fixed paper structure' if fixed else 'Independent CV searches and refits',
        'plot_style': 'Reference-style minimal text: overall/panel titles and node group names/sizes only',
        'joint_group_descriptors': {'1': 'Global mixed', '2': 'Europe-centered'},
        'notes': 'Ribbon direction compares model assignments, not transitions over time.',
    }
    (output / 'partition_comparison_audit.json').write_text(
        json.dumps(audit, indent=2), encoding='utf-8'
    )
    print(json.dumps(audit, indent=2))
    print(figdir / f'{stem}.png')


if __name__ == '__main__':
    main()
