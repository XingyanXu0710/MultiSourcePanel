"""Download a fixed, economically motivated WDI indicator set and compare groups.

No estimation, member changes, interpolation, or outcome-based indicator search.
The primary comparison averages each economy over available 2010--2019 years,
then gives each available economy equal weight. Complete-ten-year results are
retained alongside it. Missing is never interpreted as zero.
"""

from __future__ import annotations
from pathlib import Path
import argparse
import csv
from datetime import datetime, timezone
import hashlib
import json
import math
import statistics
import time
import urllib.request
import urllib.error
from concurrent.futures import ThreadPoolExecutor

HERE = Path(__file__).resolve().parent
PACKAGE = HERE.parents[2]
YEARS = tuple(range(2010, 2020))
INDICATORS = {
    'NV.MNF.TECH.ZS.UN': dict(
        slug='medium_high_tech_manufacturing',
        label='Medium/high-tech manufacturing (% manufacturing value added)',
        label_zh='中高技术制造业增加值占制造业比重',
        unit='percent',
        rationale='Production technology and machinery/electrical industrial structure; broader than HS84-85',
    ),
    'NV.MNF.MTRN.ZS.UN': dict(
        slug='machinery_transport_manufacturing',
        label='Machinery and transport equipment (% manufacturing value added)',
        label_zh='机械及运输设备增加值占制造业比重',
        unit='percent',
        rationale='Direct machinery-related production structure; also includes transport equipment outside HS84-85',
    ),
    'TX.VAL.MANF.ZS.UN': dict(
        slug='manufactures_exports',
        label='Manufactures exports (% merchandise exports)',
        label_zh='制成品占商品出口比重',
        unit='percent',
        rationale='Downstream manufactured-goods orientation versus primary-resource specialization',
    ),
    'GB.XPD.RSDV.GD.ZS': dict(
        slug='rd_intensity',
        label='Research and development expenditure (% GDP)',
        label_zh='研发支出占GDP比重',
        unit='percent',
        rationale='Innovation intensity relevant to machinery and electrical production, not a direct measure of the two import baskets',
    ),
    'NY.GDP.MINR.RT.ZS': dict(
        slug='mineral_rents',
        label='Mineral rents (% GDP)',
        label_zh='矿产资源租金占GDP比重',
        unit='percent',
        rationale='Upstream mineral-resource dependence, distinct from metal-products imports',
    ),
    'NE.TRD.GNFS.ZS': dict(
        slug='trade_openness',
        label='Trade (% GDP)',
        label_zh='贸易开放度',
        unit='percent',
        rationale='Previously reported broad trade integration benchmark',
    ),
    'NV.IND.MANF.ZS': dict(
        slug='manufacturing',
        label='Manufacturing value added (% GDP)',
        label_zh='制造业增加值占GDP比重',
        unit='percent',
        rationale='Previously reported overall manufacturing scale benchmark',
    ),
    'TX.VAL.MMTL.ZS.UN': dict(
        slug='ores_metals_exports',
        label='Ores and metals exports (% merchandise exports)',
        label_zh='矿石和金属占商品出口比重',
        unit='percent',
        rationale='Previously reported upstream/export resource exposure benchmark',
    ),
}


def write_json(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(obj, indent=2, ensure_ascii=False, allow_nan=False), encoding='utf-8'
    )


def write_csv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        return
    with path.open('w', newline='', encoding='utf-8-sig') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def download(code, kind, refresh):
    raw = HERE / 'raw'
    raw.mkdir(parents=True, exist_ok=True)
    url = (
        f'https://api.worldbank.org/v2/country/all/indicator/{code}?date=2010:2019&format=json&per_page=20000'
        if kind == 'observations'
        else f'https://api.worldbank.org/v2/indicator/{code}?source=2&format=json&per_page=100'
    )
    path = raw / f'{code}_{kind}.json'
    meta_path = raw / f'{code}_{kind}.download.json'
    if not refresh and path.exists() and meta_path.exists():
        meta = json.loads(meta_path.read_text(encoding='utf-8'))
        assert (
            meta['url'] == url
            and meta['sha256'] == hashlib.sha256(path.read_bytes()).hexdigest()
        )
        return code, kind, json.loads(path.read_bytes()), meta
    error = None
    for attempt in range(3):
        try:
            request = urllib.request.Request(
                url, headers={'User-Agent': 'Academic trade-group profile replication'}
            )
            with urllib.request.urlopen(request, timeout=50) as response:
                blob = response.read()
                obj = json.loads(blob)
                if (
                    not isinstance(obj, list)
                    or len(obj) != 2
                    or not isinstance(obj[0], dict)
                    or 'pages' not in obj[0]
                ):
                    raise ValueError(f'Unexpected WDI response: {str(obj)[:300]}')
                if obj[0]['pages'] is not None and int(obj[0]['pages']) > 1:
                    raise ValueError('Incomplete pagination')
                meta = dict(
                    url=url,
                    final_url=response.url,
                    retrieved_utc=datetime.now(timezone.utc).isoformat(),
                    status=response.status,
                    bytes=len(blob),
                    sha256=hashlib.sha256(blob).hexdigest(),
                    response_header_date=response.headers.get('Date'),
                    api_header=obj[0],
                )
            path.write_bytes(blob)
            write_json(meta_path, meta)
            return code, kind, obj, meta
        except (urllib.error.URLError, OSError, ValueError) as exc:
            error = repr(exc)
            if attempt < 2:
                time.sleep(1 + attempt)
    return (
        code,
        kind,
        None,
        dict(url=url, error=error, retrieved_utc=datetime.now(timezone.utc).isoformat()),
    )


def mean(values):
    return statistics.mean(values) if values else None


def median(values):
    return statistics.median(values) if values else None


def quantile(values, q):
    if not values:
        return None
    values = sorted(values)
    position = (len(values) - 1) * q
    lower = int(math.floor(position))
    upper = int(math.ceil(position))
    return values[lower] + (position - lower) * (values[upper] - values[lower])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--refresh', action='store_true')
    parser.add_argument('--offline', action='store_true')
    args = parser.parse_args()
    if args.offline and args.refresh:
        parser.error('Use either --offline or --refresh')
    with (PACKAGE / 'runs/reader/analysis/external_profiles_country.csv').open(
        encoding='utf-8-sig', newline=''
    ) as f:
        members = list(csv.DictReader(f))
    assert len(members) == 45 and len({r['country'] for r in members}) == 45
    assert {g: sum(int(r['group']) == g for r in members) for g in [1, 2]} == {1: 20, 2: 25}
    jobs = [(code, kind) for code in INDICATORS for kind in ['observations', 'metadata']]
    if args.offline:
        missing = [
            f'{code}_{kind}.json'
            for code, kind in jobs
            if not (HERE / 'raw' / f'{code}_{kind}.json').exists()
        ]
        if missing:
            raise SystemExit('Missing offline cache: ' + ', '.join(missing))
    write_json(
        HERE / 'indicator_plan.json',
        {
            'period': [2010, 2019],
            'indicators': INDICATORS,
            'selection': 'Fixed conceptual set before comparing group statistics; retain all requested indicators regardless of direction',
            'group_file': 'runs/reader/analysis/external_profiles_country.csv',
        },
    )
    with ThreadPoolExecutor(max_workers=4) as pool:
        fetched = list(pool.map(lambda job: download(*job, args.refresh), jobs))
    observations = {}
    definitions = {}
    downloads = []
    for code, kind, obj, meta in fetched:
        downloads.append(dict(indicator=code, kind=kind, **meta))
        if obj is None:
            continue
        if kind == 'metadata':
            definitions[code] = obj[1]
        else:
            rows = obj[1] or []
            keys = [
                (r['countryiso3code'], int(r['date'])) for r in rows if r['countryiso3code']
            ]
            assert len(keys) == len(set(keys))
            observations[code] = {
                (r['countryiso3code'], int(r['date'])): r['value'] for r in rows
            }
    write_json(
        HERE / 'download_manifest.json',
        {'downloads': downloads, 'indicator_definitions': definitions},
    )
    country_year = []
    country = []
    for code, definition in INDICATORS.items():
        series = observations.get(code, {})
        for member in members:
            iso = member['country']
            g = int(member['group'])
            values = []
            dates = []
            for year in YEARS:
                value = series.get((iso, year))
                if value is not None:
                    value = float(value)
                    assert math.isfinite(value)
                    values.append(value)
                    dates.append(year)
                country_year.append(
                    dict(
                        indicator=code,
                        country=iso,
                        group=g,
                        year=year,
                        value=value,
                        unit=definition['unit'],
                        missing_reason=(
                            ''
                            if value is not None
                            else (
                                'WDI economy-year unavailable'
                                if code in observations
                                else 'Download unavailable'
                            )
                        ),
                    )
                )
            country.append(
                dict(
                    indicator=code,
                    slug=definition['slug'],
                    label=definition['label'],
                    label_zh=definition['label_zh'],
                    country=iso,
                    name_en=member['name_en'],
                    group=g,
                    mean_2010_2019=mean(values),
                    n_years=len(values),
                    years=';'.join(map(str, dates)),
                    unit=definition['unit'],
                    source_url=f'https://data.worldbank.org/indicator/{code}',
                )
            )
    summary = []
    sensitivity = []
    for code, definition in INDICATORS.items():
        all_rows = [r for r in country if r['indicator'] == code]
        for g, total in [(1, 20), (2, 25)]:
            rows = [r for r in all_rows if r['group'] == g]
            available = [r for r in rows if r['mean_2010_2019'] is not None]
            complete = [r for r in available if r['n_years'] == 10]
            values = [r['mean_2010_2019'] for r in available]
            balanced = [r['mean_2010_2019'] for r in complete]
            summary.append(
                dict(
                    indicator=code,
                    slug=definition['slug'],
                    label=definition['label'],
                    label_zh=definition['label_zh'],
                    group=g,
                    mean=mean(values),
                    median=median(values),
                    q25=quantile(values, 0.25),
                    q75=quantile(values, 0.75),
                    n_countries=len(available),
                    n_total_countries=total,
                    n_country_years=sum(r['n_years'] for r in available),
                    min_years=min([r['n_years'] for r in available], default=None),
                    max_years=max([r['n_years'] for r in available], default=None),
                    complete10_n=len(complete),
                    complete10_mean=mean(balanced),
                    complete10_median=median(balanced),
                    unit=definition['unit'],
                    source_url=f'https://data.worldbank.org/indicator/{code}',
                )
            )
            for exclude in ['', 'CHN']:
                eligible = [r for r in available if r['country'] != exclude]
                if not eligible:
                    continue
                vals = [r['mean_2010_2019'] for r in eligible]
                loo = [
                    mean(
                        [x['mean_2010_2019'] for x in eligible if x['country'] != r['country']]
                    )
                    for r in eligible
                ]
                sensitivity.append(
                    dict(
                        indicator=code,
                        group=g,
                        excluded_country=exclude or 'none',
                        n_countries=len(vals),
                        mean=mean(vals),
                        median=median(vals),
                        leave_one_country_out_mean_min=(
                            min(x for x in loo if x is not None) if len(vals) > 1 else None
                        ),
                        leave_one_country_out_mean_max=(
                            max(x for x in loo if x is not None) if len(vals) > 1 else None
                        ),
                    )
                )
    for name, rows in [
        ('country_year.csv', country_year),
        ('country_means.csv', country),
        ('group_summary.csv', summary),
        ('sensitivity.csv', sensitivity),
    ]:
        write_csv(HERE / 'results' / name, rows)
    write_json(
        HERE / 'results/audit.json',
        {
            'status': 'passed' if len(observations) == len(INDICATORS) else 'partial_download',
            'downloaded_indicators': list(observations),
            'requested_indicators': list(INDICATORS),
            'n_countries': 45,
            'n_years_expected': 10,
            'rows': len(country_year),
            'partition_changed': False,
            'aggregation': 'Each economy mean over available years; unweighted group mean and median. Complete10 and leave-one-country-out sensitivity retained.',
            'missingness': 'No interpolation, no imputation, no zero substitution',
            'current_member_sha256': hashlib.sha256(
                (PACKAGE / 'runs/reader/analysis/external_profiles_country.csv').read_bytes()
            ).hexdigest(),
        },
    )
    for code, definition in INDICATORS.items():
        rows = [r for r in summary if r['indicator'] == code]
        print(
            definition['slug'],
            [
                (r['group'], r['mean'], r['median'], r['n_countries'], r['complete10_n'])
                for r in rows
            ],
            flush=True,
        )


if __name__ == '__main__':
    main()
