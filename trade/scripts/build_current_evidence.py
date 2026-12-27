"""Rebuild the current manuscript's seasonal and model-free evidence offline."""

from pathlib import Path
import os
import argparse
import json
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
CV = ROOT / os.environ.get("TRADE_CV_DIR", "runs/blocked_cv")


def residualize(x, design):
    return x - design @ np.linalg.lstsq(design, x, rcond=None)[0]


def r2(y, x):
    x = np.column_stack([np.ones(len(y)), x])
    return float(1 - np.square(residualize(y, x)).sum() / np.square(y - y.mean()).sum())


def separation(values, groups):
    values = np.asarray(values)
    total = np.square(values - values.mean()).sum()
    within = sum(
        np.square(values[groups == g] - values[groups == g].mean()).sum()
        for g in np.unique(groups)
    )
    return float(1 - within / total)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--output-dir', type=Path, default=ROOT / 'output')
    args = ap.parse_args()
    out = args.output_dir.resolve()
    for sub in ['tables', 'data']:
        (out / sub).mkdir(parents=True, exist_ok=True)
    series = pd.read_csv(ROOT / 'runs/reader/analysis/all_matched_oriented_series.csv')
    assert len(series) == 120 and series.period.is_unique
    dates = pd.to_datetime(series.period.astype(str), format='%Y%m')
    trend = np.column_stack([np.ones(120), np.arange(120)])
    month = np.column_stack(
        [trend, pd.get_dummies(dates.dt.month, drop_first=True, dtype=float)]
    )
    benchmark = 'euro_manufacturing_adjustment_log'
    models = {
        'Full: common': ['common_grouped'],
        'Full: common + G1': ['common_grouped', 'group1'],
        'Full: common + G2': ['common_grouped', 'group2'],
        'Two common factors': ['common_rc2_1', 'common_rc2_2'],
    }
    rows = []
    for model, columns in models.items():
        z = series[[benchmark] + columns].to_numpy()
        for name, transformed in [
            ('First differences', np.diff(z, axis=0)),
            ('Linear detrending', residualize(z, trend)),
            ('Trend and month removal', residualize(z, month)),
        ]:
            rows.append(
                dict(
                    model=model,
                    transformation=name,
                    observations=len(transformed),
                    R2=r2(transformed[:, 0], transformed[:, 1:]),
                )
            )
    regressions = pd.DataFrame(rows)
    regressions.to_csv(out / 'tables/19_seasonal_factor_space.csv', index=False)
    assert np.isfinite(regressions.R2).all()

    memberships = pd.read_csv(out / 'tables/14_source_group_memberships.csv').set_index(
        'country'
    )
    obs = pd.read_csv(
        ROOT / 'runs/reader/analysis/country_components_long.csv',
        usecols=['country', 'source', 'period', 'year', 'month', 'log_amount'],
    )
    assert len(obs) == 10800 and not obs.duplicated(['country', 'source', 'period']).any()
    features, profiles = [], []
    for (country, source), d in obs.groupby(['country', 'source']):
        d = d.sort_values('period')
        assert len(d) == 120
        within = d.log_amount - d.groupby('year').log_amount.transform('mean')
        p = within.groupby(d.month).mean().reindex(range(1, 13))
        fitted = d.month.map(p).to_numpy()
        strength = float(np.square(fitted).sum() / np.square(within).sum())
        assert np.isclose(
            strength, 1 - np.square(within - fitted).sum() / np.square(within).sum()
        )
        features.append(dict(country=country, source=source, seasonal_strength=strength))
        profiles.extend(
            dict(country=country, source=source, month=int(m), profile=float(v))
            for m, v in p.items()
        )
    features = pd.DataFrame(features).merge(memberships.reset_index(), validate='many_to_one')
    features.to_csv(out / 'data/observed_seasonal_strength.csv', index=False)
    pd.DataFrame(profiles).to_csv(out / 'data/economy_calendar_profiles.csv', index=False)
    evidence = []
    for source, label in [
        (1, 'Metals seasonal strength'),
        (2, 'Machinery/electrical seasonal strength'),
    ]:
        d = features[features.source.eq(source)]
        for model in ['joint', 'metals', 'machinery']:
            evidence.append(
                dict(
                    feature=label,
                    model=model,
                    N=len(d),
                    between_SS_fraction=separation(
                        d.seasonal_strength.to_numpy(), d[model].to_numpy()
                    ),
                )
            )

    ext = pd.read_csv(out / 'data/external_profiles_extended_country.csv')
    indicators = ['NV.MNF.MTRN.ZS.UN', 'GB.XPD.RSDV.GD.ZS', 'EXGR_FVA', 'TX.VAL.MMTL.ZS.UN']
    labels = [
        'Machinery and transport equipment share',
        'R&D expenditure',
        'Foreign value added in exports',
        'Ores and metals exports',
    ]
    selected = ext[ext.indicator.isin(indicators)]
    # The joint/single external comparison used a common sample of 44 economies.
    wide = selected.pivot(index='country', columns='indicator', values='mean_2010_2019')[
        indicators
    ]
    complete = wide.dropna()
    assert len(complete) == 44 and list(wide.index[wide.isna().any(axis=1)]) == ['TWN']
    joined = complete.join(memberships)
    profiles_rows = []
    for indicator, label in zip(indicators, labels):
        for model in ['joint', 'metals', 'machinery']:
            evidence.append(
                dict(
                    feature=label,
                    model=model,
                    N=len(joined),
                    between_SS_fraction=separation(
                        joined[indicator].to_numpy(), joined[model].to_numpy()
                    ),
                )
            )
        row = {'indicator': indicator, 'characteristic': label}
        for group in [1, 2]:
            values = selected.loc[
                selected.indicator.eq(indicator) & selected.group.eq(group), 'mean_2010_2019'
            ].dropna()
            row.update(
                {
                    f'G{group}_mean': float(values.mean()),
                    f'G{group}_median': float(values.median()),
                    f'G{group}_N': len(values),
                }
            )
        profiles_rows.append(row)
    table = pd.DataFrame(profiles_rows)
    table.to_csv(out / 'tables/paper_external_group_profiles.csv', index=False)
    lines = [
        r'\begin{table}[htbp]',
        r'\centering\small',
        r'\caption{External profiles of estimated groups}',
        r'\label{tab:external_group_profiles}',
        r'\begin{tabular}{lcc}',
        r'\toprule',
        r'External characteristic & Group 1 & Group 2 \\',
        r'\midrule',
    ]
    for row in profiles_rows:
        label = row['characteristic'].replace('&', r'\&')
        lines.append(
            f"{label} & {row['G1_mean']:.2f} / {row['G1_median']:.2f} & {row['G2_mean']:.2f} / {row['G2_median']:.2f} "
            + r'\\'
        )
    lines += [
        r'\bottomrule',
        r'\end{tabular}',
        r'\par\smallskip\parbox{0.98\textwidth}{\footnotesize Entries report means/medians, in percent. Economy-level averages use available years in 2010--2019. Taiwan is unavailable for the World Bank indicators. These indicators are not used in estimation.}',
        r'\end{table}',
    ]
    (out / 'tables/paper_external_group_profiles.tex').write_text(
        '\n'.join(lines) + '\n', encoding='utf-8'
    )
    evidence = pd.DataFrame(evidence)
    evidence.to_csv(out / 'tables/20_partition_observed_external_evidence.csv', index=False)
    assert evidence.between_SS_fraction.between(0, 1).all()

    cv = []
    for name in ['joint', 'metals', 'machinery']:
        ranking = pd.read_csv(CV / f'{name}/cv_ranking.csv')
        fixed = CV.name == 'paper_cv'
        best = ranking.sort_values('cv').iloc[0]
        comparison = ranking.loc[ranking.id == 1].iloc[0]
        assert len(ranking) == (1 if fixed else 615) and ranking.metric.eq('SMSE').all()
        assert (comparison.K, comparison.rc, comparison.r_label) == (2, 1, '1-1')
        if name == 'joint':
            assert int(best.id) == int(comparison.id)
        cv.append(
            dict(
                model=name,
                candidates=len(ranking),
                masks=10,
                K=int(best.K),
                rc=int(best.rc),
                ranks=best.r_label,
                SMSE=float(best.cv),
                comparison_K=int(comparison.K),
                comparison_rc=int(comparison.rc),
                comparison_ranks=comparison.r_label,
                comparison_SMSE=float(comparison.cv),
            )
        )
    fixed = CV.name == 'paper_cv'
    filename = '21_fixed_structure_scores.csv' if fixed else '21_current_blocked_cv_selection.csv'
    pd.DataFrame(cv).to_csv(out / 'tables' / filename, index=False)
    audit = dict(
        status='passed',
        fixed_sample=[45, 120, 2],
        seasonal_strength='After removing each calendar-year mean from raw log imports, divide sum of squared fitted month profiles by within-year sum of squares.',
        separation='1 - within-group feature sum of squares / total feature sum of squares.',
        raw_features_role='Descriptive analysis of fitting data; external indicators are not used in estimation.',
        current_cv='SMSE over two economy folds crossed with five consecutive two-year blocks.',
        structure_search=not fixed,
        CV=cv,
        transformations='OLS residualize on intercept+trend, optionally 11 month indicators; external regression includes intercept.',
    )
    (out / 'current_evidence_audit.json').write_text(
        json.dumps(audit, indent=2) + '\n', encoding='utf-8'
    )
    print(regressions.to_string(index=False))
    print(evidence.to_string(index=False))
    print('Fixed structure results:' if fixed else 'Full search results:', out)


if __name__ == '__main__':
    main()
