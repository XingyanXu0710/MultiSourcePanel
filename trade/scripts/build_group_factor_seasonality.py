"""Compare the estimated Group 2 factor / Eurostat seasonal-reference figure."""

from pathlib import Path
import argparse, hashlib, json
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.dates as mdates

ROOT = Path(__file__).resolve().parents[1]


def std(x):
    x = np.asarray(x, dtype=float)
    return (x - x.mean()) / x.std(ddof=1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', type=Path, default=ROOT / 'output')
    args = parser.parse_args()
    figures, dataout = args.output_dir / 'figures', args.output_dir / 'data'
    figures.mkdir(parents=True, exist_ok=True)
    dataout.mkdir(parents=True, exist_ok=True)
    source = ROOT / 'runs/reader/analysis/all_matched_oriented_series.csv'
    d = pd.read_csv(source).sort_values('period')
    date = pd.to_datetime(d.period.astype(str), format='%Y%m')
    assert len(d) == 120 and d.period.is_unique
    assert date.iloc[0] == pd.Timestamp('2010-01-01') and date.iloc[-1] == pd.Timestamp(
        '2019-12-01'
    )
    factor = d.group2.to_numpy()
    q = np.log(d.euro_area_manufacturing_ca / d.euro_area_manufacturing_sca).to_numpy()
    np.testing.assert_allclose(q, d.euro_manufacturing_adjustment_log, atol=1e-13)
    x = pd.DataFrame(
        {'year': date.dt.year, 'month': date.dt.month, 'group2': factor, 'eurostat_q': q}
    )
    assert x.groupby('year').size().eq(12).all()
    profiles = {}
    for key in ['group2', 'eurostat_q']:
        residual = x[key] - x.groupby('year')[key].transform('mean')
        profiles[key] = residual.groupby(x.month).mean().reindex(range(1, 13)).to_numpy()
    df, dq = np.diff(factor), np.diff(q)
    r1 = float(np.corrcoef(df, dq)[0, 1])
    r2 = float(np.corrcoef(profiles['group2'], profiles['eurostat_q'])[0, 1])
    assert np.isfinite([r1, r2]).all()
    plt.rcParams.update(
        {
            'font.family': 'DejaVu Sans',
            'font.size': 11,
            'axes.spines.top': False,
            'axes.spines.right': False,
            'pdf.fonttype': 42,
            'svg.fonttype': 'none',
        }
    )
    fig, axes = plt.subplots(1, 2, figsize=(13.8, 4.65), layout='constrained')
    blue, orange = '#477ca8', '#d1733b'
    ax = axes[0]
    ax.plot(date.iloc[1:], std(df), color=blue, lw=1.5, label='Group 2 factor')
    ax.plot(date.iloc[1:], std(dq), color=orange, lw=1.5, label='Eurostat log(CA/SCA)')
    ax.set(
        title=f'Group 2 / log(CA/SCA): first differences\nr = {r1:.3f}',
        ylabel='Standardized first difference',
        xlabel='Year',
    )
    ax.set_xlim(pd.Timestamp('2010-01-01'), pd.Timestamp('2019-12-31'))
    ax.xaxis.set_major_locator(mdates.YearLocator(2))
    ax.xaxis.set_major_formatter(mdates.DateFormatter('%Y'))
    ax = axes[1]
    months = np.arange(1, 13)
    ax.plot(
        months, std(profiles['group2']), 'o-', color=blue, lw=1.5, ms=5, label='Group 2 factor'
    )
    ax.plot(
        months,
        std(profiles['eurostat_q']),
        'o-',
        color=orange,
        lw=1.5,
        ms=5,
        label='Eurostat log(CA/SCA)',
    )
    ax.set(
        title=f'Year-demeaned calendar profiles (12 points)\nr = {r2:.3f}',
        xlabel='Calendar month',
        ylabel='Standardized profile',
        xticks=months,
    )
    for ax in axes:
        ax.grid(alpha=0.18)
        ax.legend(frameon=False, fontsize=9, loc='lower left')
    name = 'group_factor_external_seasonality'
    for ext in ['png', 'pdf', 'svg']:
        fig.savefig(figures / f'{name}.{ext}', dpi=300, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    pd.DataFrame(
        {
            'period': d.period.iloc[1:].to_numpy(),
            'group2_difference': df,
            'q_difference': dq,
            'group2_standardized': std(df),
            'q_standardized': std(dq),
        }
    ).to_csv(dataout / f'{name}_differences.csv', index=False)
    pd.DataFrame(
        {
            'month': months,
            **profiles,
            'group2_standardized': std(profiles['group2']),
            'q_standardized': std(profiles['eurostat_q']),
        }
    ).to_csv(dataout / f'{name}_profiles.csv', index=False)
    audit = {
        'input_sha256': hashlib.sha256(source.read_bytes()).hexdigest(),
        'months': 120,
        'first_difference_points': 119,
        'calendar_profile_points': 12,
        'first_difference_correlation': r1,
        'calendar_profile_correlation': r2,
        'profile_definition': 'Subtract each series own annual mean, average by calendar month over 2010-2019.',
        'standardization': 'Each difference series and each 12-point profile separately centered and divided by its sample SD.',
        'orientation': 'Estimated loading-based orientation; no external-correlation sign selection.',
        'factor_input': 'runs/reader/analysis/factors_raw.csv',
    }
    (dataout / f'{name}_audit.json').write_text(json.dumps(audit, indent=2), encoding='utf-8')
    print(json.dumps(audit, indent=2))
    print(figures / f'{name}.png')


if __name__ == '__main__':
    main()
