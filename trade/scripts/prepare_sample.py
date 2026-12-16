"""Reconstruct the fixed 95% union sample from the new import panel, without fitting.

Uses only the Python standard library. Relative output paths are package-relative.
The panel country order is preserved after independently checking its membership.
"""

from __future__ import annotations

import argparse
import csv
from decimal import Decimal
import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SOURCES = ("metals_72_83", "machinery_electrical_84_85")
PERIODS = {f"{y}{m:02d}" for y in range(2010, 2020) for m in range(1, 13)}
TARGET = Decimal("0.95")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv(path, rows):
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", "--out", default="runs/sample_audit")
    args = parser.parse_args()
    out = Path(args.output_dir)
    if not out.is_absolute():
        out = ROOT / out
    out = out.resolve()
    for protected in ("data", "reference", "archive", "engine", "scripts", "docs"):
        require(
            not out.is_relative_to((ROOT / protected).resolve()),
            f"Output directory must not overwrite local inputs: {out}",
        )

    raw_path = ROOT / "data/raw/patched155_source_country_month.csv"
    roster_path = ROOT / "data/country_roster.csv"
    rows, roster = read_csv(raw_path), read_csv(roster_path)
    for row in rows + roster:
        row["reporter_code"] = row["reporter_code"].zfill(3)
    require(len(rows) == 155 * 120 * 2, "Expected 37,200 cached source-month rows")
    require(len(roster) == 45, "Expected 45 generated roster entries")
    panel_codes = {r["reporter_code"] for r in roster}
    require(len(panel_codes) == 45, "Duplicate panel country codes")

    cells, labels, patches = {}, {}, []
    for row in rows:
        code, source, period = row["reporter_code"], row["source"], row["period"]
        require(code != "000", "World aggregate must not enter the sample")
        require(source in SOURCES and period in PERIODS, "Unexpected source or month")
        key = (code, source, period)
        require(key not in cells, f"Duplicate observation: {key}")
        text = row["strict_complete_usd"].strip()
        value = None if text.lower() in ("", "nan", "na") else Decimal(text)
        require(
            value is None or (value.is_finite() and value >= 0), f"Invalid trade amount: {key}"
        )
        cells[key] = value
        label = row["reporter_label"]
        require(code not in labels or labels[code] == label, f"Inconsistent label: {code}")
        labels[code] = label
        if row["patched_existing_mexico_completion"].lower() == "true":
            require(
                code == "484" and period.startswith("2019") and value is not None,
                "Unexpected Mexico supplement",
            )
            patches.append(key)
    codes = sorted(labels)
    require(len(codes) == 155 and len(patches) == 24, "Unexpected country/patch count")
    require(
        set(cells) == {(c, s, p) for c in codes for s in SOURCES for p in PERIODS},
        "Input panel is not the expected rectangular source-month grid",
    )

    coverage, complete_codes, positive_codes = [], set(), set()
    for code in codes:
        values = [cells[code, s, p] for s in SOURCES for p in PERIODS]
        missing = sum(v is None for v in values)
        zeros = sum(v == 0 for v in values)
        complete = missing == 0
        positive = complete and zeros == 0
        if complete:
            complete_codes.add(code)
        if positive:
            positive_codes.add(code)
        row = dict(
            reporter_code=code,
            reporter_label=labels[code],
            expected_cells=240,
            missing_cells=missing,
            zero_cells=zeros,
            complete_numeric=complete,
            complete_positive=positive,
        )
        for source in SOURCES:
            row[f"missing_{source}"] = sum(cells[code, source, p] is None for p in PERIODS)
        coverage.append(row)
    require(
        len(complete_codes) == 101 and len(positive_codes) == 100,
        "Cached sample must contain 101 numeric-complete and 100 positive-complete economies",
    )

    rankings, selected_by_source, source_audit = [], {}, {}
    for source in SOURCES:
        totals = {
            c: sum((cells[c, source, p] for p in PERIODS), Decimal(0)) for c in positive_codes
        }
        denominator = sum(totals.values(), Decimal(0))
        order = sorted(totals, key=lambda c: (-totals[c], c))
        cumulative, selected = Decimal(0), set()
        for rank, code in enumerate(order, 1):
            included = cumulative < TARGET * denominator
            if included:
                selected.add(code)
            cumulative += totals[code]
            rankings.append(
                dict(
                    source=source,
                    descending_rank=rank,
                    reporter_code=code,
                    reporter_label=labels[code],
                    total_2010_2019_usd=str(totals[code]),
                    share_within_positive100=float(totals[code] / denominator),
                    cumulative_share=float(cumulative / denominator),
                    selected_source_prefix=included,
                )
            )
        selected_by_source[source] = selected
        numerator = sum((totals[c] for c in selected), Decimal(0))
        source_audit[source] = dict(
            denominator_usd=int(denominator),
            prefix_N=len(selected),
            prefix_coverage=float(numerator / denominator),
            prefix_codes=[c for c in order if c in selected],
        )

    union = set.union(*selected_by_source.values())
    require(
        union == panel_codes,
        f"Recomputed union differs from generated roster; missing={sorted(panel_codes-union)}, "
        f"extra={sorted(union-panel_codes)}",
    )
    for row in coverage:
        code = row["reporter_code"]
        row["selected_by_metals"] = code in selected_by_source[SOURCES[0]]
        row["selected_by_machinery"] = code in selected_by_source[SOURCES[1]]
        row["retained_in_union"] = code in union
    for row in rankings:
        row["retained_in_union"] = row["reporter_code"] in union
    for source in SOURCES:
        numerator = sum((cells[c, source, p] for c in union for p in PERIODS), Decimal(0))
        source_audit[source]["union_coverage"] = float(
            numerator / source_audit[source]["denominator_usd"]
        )

    inputs = {
        "data/raw/patched155_source_country_month.csv": sha(raw_path),
        "data/country_roster.csv": sha(roster_path),
    }
    audit = dict(
        status="passed",
        N_raw=155,
        T=120,
        sources=list(SOURCES),
        patched_source_months=len(patches),
        complete_numeric_N=len(complete_codes),
        complete_positive_N=len(positive_codes),
        retained_N=len(union),
        target=float(TARGET),
        panel_roster_membership_exact=True,
        panel_country_order_preserved=True,
        denominator="Source-specific 2010-2019 total within complete-positive 100 economies",
        rule="Shortest descending-value prefix reaching 95% per source; union; ties by reporter code",
        source_details=source_audit,
        input_sha256=inputs,
        no_model_fit=True,
        no_download=True,
    )
    old_audit_path = ROOT / "data/raw/raw_audit_summary.json"
    if old_audit_path.exists():
        old = json.loads(old_audit_path.read_text(encoding="utf-8-sig"))
        require(
            old["N_raw"] == 155 and old["patched"]["positive_country_count"] == 100,
            "Panel raw audit disagrees with reconstructed sample",
        )
        missing = sum(v is None for v in cells.values())
        previous = {r["source"]: r for r in old["patched"]["missingness"]}
        require(
            previous["both_sources"]["missing_cells"] == missing,
            "Panel missingness differs from cached panel",
        )
        audit["unpatched_stage"] = dict(
            provenance="Computed from chapter workbooks by reader_panel.py",
            complete_numeric_N=old["raw"]["complete_country_count"],
            complete_positive_N=old["raw"]["positive_country_count"],
            missingness=old["raw"]["missingness"],
        )
        inputs["data/raw/raw_audit_summary.json"] = sha(old_audit_path)
    membership_path = ROOT / "data/raw/cumulative_share_union_membership.csv"
    if membership_path.exists():
        prior = read_csv(membership_path)
        prior_union = {
            r["reporter_code"].zfill(3)
            for r in prior
            if abs(Decimal(r["target"]) - TARGET) < Decimal("1e-12")
            and r["retained_in_union"].lower() == "true"
        }
        require(prior_union == union, "Panel threshold membership differs")
        audit["panel_membership_exact"] = True
        inputs["data/raw/cumulative_share_union_membership.csv"] = sha(membership_path)

    out.mkdir(parents=True, exist_ok=True)
    write_csv(out / "country_coverage.csv", coverage)
    write_csv(out / "source_rankings.csv", rankings)
    write_csv(out / "selected_country_roster.csv", roster)
    (out / "sample_selection_audit.json").write_text(
        json.dumps(audit, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(
        json.dumps(
            dict(
                status="passed",
                complete_positive_N=100,
                retained_N=45,
                panel_roster_membership_exact=True,
                output_dir=str(out),
            )
        )
    )


if __name__ == "__main__":
    main()
