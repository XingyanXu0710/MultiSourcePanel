"""Offline reproducible, country-equally-weighted TiVA profile of fixed groups.

Run from any working directory: python summarize_gvc.py
Input: raw_gvc.csv, an official SDMX-CSV download, plus locally estimated joint group file.
No fitting, grouping, data-dependent feature selection, or missing-value imputation.
"""

from pathlib import Path
from collections import defaultdict
import csv
import hashlib
import json
import math
import statistics
import argparse

BASE = Path(__file__).resolve().parent
PKG = BASE.parents[2]
GROUP_PATH = PKG / 'runs' / 'reader' / 'analysis' / 'external_profiles_country.csv'


def read_csv(path):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def write_csv(name, rows):
    with (BASE / name).open('w', encoding='utf-8-sig', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--source', choices=['tiva', 'pyp'], default='tiva')
    args = parser.parse_args()
    raw_path = BASE / ('raw_gvc.csv' if args.source == 'tiva' else 'raw_pyp_backward.csv')
    metric = 'foreign_value_added_share_gross_exports'
    prefix = 'gvc'
    price_basis = 'Current prices'
    if args.source == 'pyp':
        metric += '_chain_linked_1995'
        prefix = 'gvc_pyp'
        price_basis = 'Chain-linked volume, reference year = 1995'
    fixed = read_csv(GROUP_PATH)
    assert len(fixed) == 45 and len({r['country'] for r in fixed}) == 45
    assert sum(r['group'] == '1' for r in fixed) == 20
    assert sum(r['group'] == '2' for r in fixed) == 25
    fixed_by_country = {r['country']: r for r in fixed}
    original = read_csv(raw_path)
    if args.source == 'pyp':
        assert {r['MEASURE'] for r in original} == {'BACKWARD_GVC_PARTICIPATION'}
        assert {r['UNIT_MEASURE'] for r in original} == {'Percentage of gross exports'}
        assert {r['PRICE_BASE'] for r in original} == {price_basis}
        selected = [
            r
            for r in original
            if r['ACTIVITY'] == 'DTOTAL' and 2010 <= int(r['TIME_PERIOD']) <= 2019
        ]
        selected = [
            dict(
                r,
                MEASURE='EXGR_FVA',
                ACTIVITY='_T',
                COUNTERPART_AREA='W',
                UNIT_MEASURE='PT_EXGR',
                FREQ='A',
            )
            for r in selected
        ]
    else:
        selected = original
        assert {r['DATAFLOW'] for r in selected} == {
            'OECD.STI.PIE:DSD_TIVA_MAINSH@DF_MAINSH(1.0)'
        }
        assert {r['UNIT_MULT'] for r in selected} == {'0'}
    required = {
        'MEASURE',
        'REF_AREA',
        'ACTIVITY',
        'COUNTERPART_AREA',
        'UNIT_MEASURE',
        'FREQ',
        'TIME_PERIOD',
        'OBS_VALUE',
    }
    assert selected and required.issubset(selected[0]), list(selected[0]) if selected else []
    assert {r['MEASURE'] for r in selected} == {'EXGR_FVA'}
    assert {r['ACTIVITY'] for r in selected} == {'_T'}
    assert {r['COUNTERPART_AREA'] for r in selected} == {'W'}
    assert {r['FREQ'] for r in selected} == {'A'}
    assert {r['UNIT_MEASURE'] for r in selected} == {'PT_EXGR'}
    seen, values, panel = set(), defaultdict(list), []
    for r in selected:
        country, year = r['REF_AREA'], int(r['TIME_PERIOD'])
        assert 2010 <= year <= 2019
        if country not in fixed_by_country:
            continue
        key = country, year
        assert key not in seen, key
        seen.add(key)
        if not r['OBS_VALUE'].strip():
            continue
        value = float(r['OBS_VALUE'])
        assert math.isfinite(value) and 0 <= value <= 100, (key, value)
        group = fixed_by_country[country]
        values[country].append((year, value))
        panel.append(
            {
                'country': country,
                'group': group['group'],
                'year': year,
                'indicator': metric,
                'value': value,
                'unit': '% of gross exports',
                'price_basis': price_basis,
                'oecd_obs_status': r.get('OBS_STATUS', ''),
            }
        )
    countries = []
    for r in fixed:
        obs = sorted(values[r['country']])
        countries.append(
            {
                'country': r['country'],
                'name_en': r['name_en'],
                'group': r['group'],
                'europe': r['europe'],
                'indicator': metric,
                'price_basis': price_basis,
                'mean_2010_2019': statistics.mean(x[1] for x in obs) if obs else '',
                'n_years': len(obs),
                'years': ';'.join(str(x[0]) for x in obs),
            }
        )
    groups = []
    for group in ('1', '2'):
        subset = [r for r in countries if r['group'] == group]
        available = [r for r in subset if r['n_years'] > 0]
        means = [r['mean_2010_2019'] for r in available]
        groups.append(
            {
                'group': group,
                'description': 'mixed' if group == '1' else 'European-majority',
                'indicator': metric,
                'unit': '% of gross exports',
                'price_basis': price_basis,
                'n_countries_target': len(subset),
                'n_countries_available': len(available),
                'n_country_years': sum(r['n_years'] for r in available),
                'n_countries_complete_10_years': sum(r['n_years'] == 10 for r in available),
                'mean_of_country_means': statistics.mean(means) if means else '',
                'median_of_country_means': statistics.median(means) if means else '',
                'sd_of_country_means': statistics.stdev(means) if len(means) > 1 else '',
                'min_country_mean': min(means) if means else '',
                'max_country_mean': max(means) if means else '',
                'missing_countries': ';'.join(r['country'] for r in subset if not r['n_years']),
            }
        )
    write_csv(
        prefix + '_country_year.csv', sorted(panel, key=lambda r: (r['country'], r['year']))
    )
    write_csv(prefix + '_country.csv', countries)
    write_csv(prefix + '_group_summary.csv', groups)
    sensitivities = []
    for sensitivity in ('all_countries', 'complete_10_years', 'exclude_CHN'):
        subset = [
            r
            for r in countries
            if r['n_years'] > 0
            and (sensitivity != 'complete_10_years' or r['n_years'] == 10)
            and (sensitivity != 'exclude_CHN' or r['country'] != 'CHN')
        ]
        row = {'sensitivity': sensitivity, 'indicator': metric, 'price_basis': price_basis}
        for group in ('1', '2'):
            xs = [r['mean_2010_2019'] for r in subset if r['group'] == group]
            row['group' + group + '_n'] = len(xs)
            row['group' + group + '_mean'] = statistics.mean(xs)
            row['group' + group + '_median'] = statistics.median(xs)
        row['mean_difference_group2_minus_group1_pp'] = row['group2_mean'] - row['group1_mean']
        row['median_difference_group2_minus_group1_pp'] = (
            row['group2_median'] - row['group1_median']
        )
        sensitivities.append(row)
    write_csv(prefix + '_sensitivity.csv', sensitivities)
    audit = {
        'raw_file': raw_path.name,
        'raw_sha256': hashlib.sha256(raw_path.read_bytes()).hexdigest(),
        'price_basis': price_basis,
        'group_file_relative_to_package': 'runs/reader/analysis/external_profiles_country.csv',
        'group_file_sha256': hashlib.sha256(GROUP_PATH.read_bytes()).hexdigest(),
        'raw_rows': len(original),
        'selected_observed_country_years': len(panel),
        'countries_target': len(fixed),
        'groups_unchanged': True,
        'window': [2010, 2019],
        'country_weighting': 'equal',
        'country_average': 'arithmetic mean over available annual values; no imputation',
        'mean_difference_group2_minus_group1_pp': groups[1]['mean_of_country_means']
        - groups[0]['mean_of_country_means'],
        'median_difference_group2_minus_group1_pp': groups[1]['median_of_country_means']
        - groups[0]['median_of_country_means'],
        'inference': 'descriptive only; no significance test or causal claim',
    }
    (BASE / (prefix + '_summary_audit.json')).write_text(
        json.dumps(audit, indent=2), encoding='utf-8'
    )
    print(json.dumps({'groups': groups, 'audit': audit}, indent=2))


if __name__ == '__main__':
    main()
