"""Read Trade Map XLSX exports without modifying them or imposing a country list.

Accepts the six identifier-column export layout observed in the user's original
Trade Map exports. Preserves blanks, explicit zeroes and original country codes.
Unexpected layouts, mixed units and duplicate row keys are reported, never
silently repaired. No network access, imputation, supplementation, or model fit.
"""

import argparse
import collections
import csv
import hashlib
import json
import math
import posixpath
import re
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

NS = {
    'm': 'http://schemas.openxmlformats.org/spreadsheetml/2006/main',
    'r': 'http://schemas.openxmlformats.org/officeDocument/2006/relationships',
}
ID = ['reporterCd', 'reporterLabel', 'partnerCd', 'partnerLabel', 'productCd', 'productLabel']


def read_workbook(path):
    with zipfile.ZipFile(path) as z:
        ss = []
        if 'xl/sharedStrings.xml' in z.namelist():
            ss = [
                ''.join(x.text or '' for x in s.findall('.//m:t', NS))
                for s in ET.fromstring(z.read('xl/sharedStrings.xml')).findall('m:si', NS)
            ]
        rel = {
            x.get('Id'): x.get('Target')
            for x in ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))
        }
        sheets = []
        for sheet in ET.fromstring(z.read('xl/workbook.xml')).findall('m:sheets/m:sheet', NS):
            target = rel[sheet.get('{' + NS['r'] + '}id')]
            target = (
                target.lstrip('/')
                if target.startswith('/')
                else posixpath.normpath('xl/' + target)
            )
            root = ET.fromstring(z.read(target))
            rows = {}
            styles = collections.Counter()
            formulas = 0
            cell_styles = {}
            for r in root.findall('m:sheetData/m:row', NS):
                cells = {}
                for c in r.findall('m:c', NS):
                    val = c.find('m:v', NS)
                    v = val.text if val is not None else None
                    if c.get('t') == 's':
                        v = ss[int(v)]
                    elif c.get('t') == 'inlineStr':
                        v = ''.join(t.text or '' for t in c.findall('m:is//m:t', NS))
                    cells[re.sub(r'\d', '', c.get('r'))] = v
                    styles[c.get('s', '0')] += 1
                    cell_styles[c.get('r')] = c.get('s', '0')
                    formulas += c.find('m:f', NS) is not None
                rows[int(r.get('r'))] = cells
            sheets.append(
                dict(
                    name=sheet.get('name'),
                    rows=rows,
                    styles=dict(styles),
                    formula_cells=formulas,
                    cell_styles=cell_styles,
                )
            )
        return sheets, [n for n in z.namelist() if 'comment' in n.lower()]


def month_range(start, end):
    y, m = int(start[:4]), int(start[4:])
    result = []
    assert 1 <= m <= 12 and len(start) == 6 and len(end) == 6 and start <= end
    while f'{y}{m:02d}' <= end:
        result.append(f'{y}{m:02d}')
        m += 1
        if m == 13:
            y += 1
            m = 1
    return result


def audit_file(path, periods, expected_product=None):
    raw = path.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    sheets, comments = read_workbook(path)
    coverage = []
    long = []
    details = []
    for s in sheets:
        match = [
            (idx, r)
            for idx, r in s['rows'].items()
            if set(ID) <= set(v for v in r.values() if v)
        ]
        schema = 'machine_identifier_header'
        flow_evidence = 'not in recognized column names'
        if not match:
            match = [
                (idx, r)
                for idx, r in s['rows'].items()
                if r.get('A') == 'Importer'
                and r.get('C') == 'Exporter'
                and r.get('E') == 'Code'
                and r.get('F') == 'Product label'
            ]
            if match:
                schema = 'formatted_importing_economies_export'
                flow_evidence = 'Importer is the reporting row; Exporter is the partner column'
        if not match:
            details.append(
                dict(sheet=s['name'], status='unrecognized_header', rows=len(s['rows']))
            )
            continue
        if len(match) != 1:
            raise ValueError('Multiple candidate headers require explicit review')
        hi, h = match[0]
        columns = (
            {v: k for k, v in h.items() if v in ID}
            if schema == 'machine_identifier_header'
            else dict(zip(ID, ['A', 'B', 'C', 'D', 'E', 'F']))
        )
        monthcols = {}
        units = set()
        for col, val in h.items():
            mt = re.fullmatch(r'(\d{6})\s*\((.+)\)', val or '')
            if mt:
                period, unit = mt.groups()
                if not 1 <= int(period[4:]) <= 12:
                    raise ValueError('Invalid month header')
                if period in monthcols:
                    raise ValueError('Duplicate month header')
                monthcols[period] = col
                units.add(unit)
        if not monthcols:
            raise ValueError('No YYYYMM (unit) monthly columns')
        if len(units) != 1:
            raise ValueError('Mixed units require explicit conversion review')
        unit = next(iter(units))
        keys = []
        ignored = []
        for index, row in s['rows'].items():
            if index <= hi:
                continue
            identity = {k: row.get(col) for k, col in columns.items()}
            if not identity['reporterCd'] or not identity['productCd']:
                if any(v not in (None, '') for v in row.values()):
                    ignored.append(index)
                continue
            key = tuple(identity[k] for k in ['reporterCd', 'partnerCd', 'productCd'])
            keys.append(key)
            numeric = positive = 0
            zeros = []
            missing = []
            invalid = []
            for period in periods:
                col = monthcols.get(period)
                v = row.get(col) if col else None
                flag = (
                    'missing_header'
                    if col is None
                    else ('blank' if v in (None, '') else 'numeric')
                )
                number = None
                if flag == 'numeric':
                    try:
                        number = float(v)
                        if not math.isfinite(number) or number < 0:
                            raise ValueError()
                        numeric += 1
                        positive += number > 0
                        if number == 0:
                            zeros.append(period)
                    except (ValueError, TypeError):
                        flag = 'invalid_numeric'
                        invalid.append(period)
                else:
                    missing.append(period)
                long.append(
                    dict(
                        file=str(path.resolve()),
                        sha256=digest,
                        sheet=s['name'],
                        row=index,
                        **identity,
                        period=period,
                        cell=f'{col}{index}' if col else '',
                        unit=unit,
                        raw_value=v,
                        value=number,
                        status=flag,
                        cell_style=s['cell_styles'].get(f'{col}{index}', ''),
                    )
                )
            coverage.append(
                dict(
                    file=str(path.resolve()),
                    sha256=digest,
                    sheet=s['name'],
                    row=index,
                    **identity,
                    unit=unit,
                    numeric_months=numeric,
                    positive_months=positive,
                    missing_months=';'.join(missing),
                    zero_months=';'.join(zeros),
                    invalid_months=';'.join(invalid),
                    is_world_row=identity['reporterCd'].isdigit()
                    and int(identity['reporterCd']) == 0,
                    partner_is_world=identity['partnerCd'] is not None
                    and identity['partnerCd'].isdigit()
                    and int(identity['partnerCd']) == 0,
                    expected_product_matches=expected_product is None
                    or identity['productCd'] == expected_product,
                )
            )
        details.append(
            dict(
                sheet=s['name'],
                status='parsed_known_export_schema',
                header_schema=schema,
                flow_evidence=flow_evidence,
                header_row=hi,
                month_count=len(monthcols),
                month_start=min(monthcols),
                month_end=max(monthcols),
                unit=unit,
                missing_target_month_headers=[p for p in periods if p not in monthcols],
                duplicate_identifier_keys=len(keys) - len(set(keys)),
                ignored_nonempty_rows=ignored,
                cell_style_counts=s['styles'],
                formula_cells=s['formula_cells'],
            )
        )
    if not coverage:
        raise ValueError(f'No recognized trade data in {path}')
    economies = [r for r in coverage if not r['is_world_row']]
    audit = dict(
        path=str(path.resolve()),
        bytes=len(raw),
        sha256=digest,
        sheets=details,
        total_data_rows=len(coverage),
        non_world_rows=len(economies),
        complete_numeric_nonworld_rows=sum(
            r['numeric_months'] == len(periods) for r in economies
        ),
        complete_positive_nonworld_rows=sum(
            r['positive_months'] == len(periods) for r in economies
        ),
        comments_parts=comments,
        direct_or_mirror_mode_not_in_known_export_columns=True,
        country_mapping='Retained original codes. World excluded only from counts. No Comtrade isGroup filter applied.',
        no_input_modified=hashlib.sha256(path.read_bytes()).hexdigest() == digest,
    )
    return audit, coverage, long


def write_csv(path, rows):
    with path.open('w', encoding='utf-8-sig', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('files', nargs='+', type=Path)
    p.add_argument('--start', default='201001')
    p.add_argument('--end', default='201912')
    p.add_argument('--expected-product')
    p.add_argument('--include-long', action='store_true')
    p.add_argument(
        '--out', type=Path, default=Path(__file__).resolve().parents[1] / 'new_export_audit'
    )
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    audits = []
    coverage = []
    long = []
    for file in args.files:
        a, c, l = audit_file(file, month_range(args.start, args.end), args.expected_product)
        audits.append(a)
        coverage.extend(c)
        long.extend(l)
    write_csv(args.out / 'country_product_coverage.csv', coverage)
    if args.include_long:
        write_csv(args.out / 'monthly_values_with_raw_status.csv', long)
    summary = dict(
        status='complete_read_only_xlsx_audit',
        start=args.start,
        end=args.end,
        files=audits,
        no_imputation=True,
        no_network=True,
        no_country_subset_applied=True,
    )
    (args.out / 'summary.json').write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding='utf-8'
    )
    print(
        json.dumps(
            {
                str(Path(a['path']).name): {
                    k: a[k]
                    for k in [
                        'non_world_rows',
                        'complete_numeric_nonworld_rows',
                        'complete_positive_nonworld_rows',
                    ]
                }
                for a in audits
            },
            ensure_ascii=False,
        )
    )


if __name__ == '__main__':
    main()
