"""Generate data/raw, the 45-economy estimation panel and the two economy folds.

Run from trade/ with python scripts/reader_panel.py. The only data inputs are
the 27 provider downloads listed in data/README.md. No estimates enter selection.
"""

import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

import numpy as np
import pandas as pd

from rebuild_upstream import (
    CHAPTERS, PERIODS, ROOT, SOURCES, UP, build_covariates, csv, parse_trade,
    read_json, require, sha,
)


# Trade Map reporter : PWT ISO3 : Bruegel suffix. This preserves the original
# panel's index order for sampling and RNG initialization. Screen all reporters
# by trade values before using this key for joins or applying the order.
KEYS = """
842:USA:US 276:DEU:DE 156:CHN:CN 410:KOR:KR 381:ITA:IT 251:FRA:FR 528:NLD:NL
792:TUR:TR 764:THA:TH 484:MEX:MX 124:CAN:CA 056:BEL:BE 826:GBR:GB 699:IND:IN
392:JPN:JP 724:ESP:ES 616:POL:PL 360:IDN:ID 643:RUS:RU 490:TWN:TW 203:CZE:CZ
682:SAU:SA 040:AUT:AT 458:MYS:MY 752:SWE:SE 702:SGP:SG 036:AUS:AU 757:CHE:CH
076:BRA:BR 642:ROU:RO 579:NOR:NO 703:SVK:SK 208:DNK:DK 348:HUN:HU 246:FIN:FI
620:PRT:PT 608:PHL:PH 398:KAZ:KZ 170:COL:CO 152:CHL:CL 604:PER:PE 705:SVN:SI
376:ISR:IL 710:ZAF:ZA 504:MAR:MA 032:ARG:AR 442:LUX:LU 100:BGR:BG 300:GRC:GR
372:IRL:IE 218:ECU:EC 231:ETH:ET 440:LTU:LT 191:HRV:HR 428:LVA:LV 554:NZL:NZ
404:KEN:KE 688:SRB:SQ 233:EST:EE 788:TUN:TN 214:DOM:DO 188:CRI:CR 320:GTM:GT
068:BOL:BO 024:AGO:AO 516:NAM:NA 600:PRY:PY
"""
DATA = ROOT / "data"
SAMPLE = "Union of per-source shortest descending-value prefixes reaching 95% within 100 complete, positive economies"


def downloads():
    return [
        *(UP / "trademap/raw" / f"trademap_HS{ch}_original.xlsx" for ch in CHAPTERS),
        *(UP / "mexico/raw" / f"mexico_AG2_{period}.json" for period in PERIODS[-12:]),
        UP / "source_snapshots/pwt1001.xlsx",
        UP / "source_snapshots/REER_database_ver19Nov2026.xls",
    ]


def write_json(path, obj):
    path.write_text(json.dumps(obj, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
                    encoding="utf-8")


def completeness(panel, stage):
    rows = []
    for source in [*SOURCES, "both_sources"]:
        sub = panel if source == "both_sources" else panel[panel.source == source]
        grouped = sub.groupby("reporter_code").strict_complete_usd
        missing = grouped.size() - grouped.count()
        totals = grouped.sum()
        count, cells = int((missing > 0).sum()), int(missing.sum())
        incomplete = float(totals[missing > 0].sum())
        total = float(totals.sum())
        rows.append(dict(
            stage=stage, source=source, N=len(missing), expected_cells=len(sub),
            missing_cells=cells, missing_cell_pct=100 * cells / len(sub),
            incomplete_N=count, incomplete_country_pct=100 * count / len(missing),
            observed_total_usd=total, incomplete_country_observed_usd=incomplete,
            incomplete_country_observed_share_pct=100 * incomplete / total,
        ))
    return rows


def select_sample(panel, out):
    raw = panel.copy()
    patch = raw.patched_existing_mexico_completion
    require(patch.sum() == 24, "Expected 24 Mexico source-month supplements.")
    raw.loc[patch, "strict_complete_usd"] = np.nan
    before, after = completeness(raw, "raw"), completeness(panel, "patched")
    by_code = panel.groupby("reporter_code").strict_complete_usd
    positive = (by_code.count() == 2 * len(PERIODS)) & (by_code.min() > 0)
    eligible = positive.index[positive]
    complete_n = len(positive) - after[-1]["incomplete_N"]
    require(complete_n == 101 and len(eligible) == 100,
            f"Sample changed ({complete_n} complete, {len(eligible)} positive). Check the source vintages.")
    labels = panel.groupby("reporter_code").reporter_label.first()
    prefixes, details = {}, {}
    for source in SOURCES:
        sub = panel[(panel.source == source) & panel.reporter_code.isin(eligible)]
        # Group in code order and keep that order to break ties.
        totals = sub.groupby("reporter_code").strict_complete_usd.sum().sort_values(
            ascending=False, kind="stable")
        denom = float(totals.sum())
        n = int(totals.cumsum().searchsorted(0.95 * denom)) + 1
        prefixes[source] = set(totals.index[:n])
        details[source] = dict(prefix_N=n, denominator_usd=denom,
                               prefix_coverage=float(totals.iloc[:n].sum() / denom))
    union = set.union(*prefixes.values())
    require(len(union) == 45, f"95% union contains {len(union)} economies. Check download settings.")
    roster = []
    for key in KEYS.split():
        code, iso, short = key.split(":")
        if code in union:
            roster.append(dict(country_index0=len(roster), country_order=len(roster) + 1,
                               country=iso, country_iso3=iso, reporter_code=code,
                               reporter_label=labels[code], bruegel_country_code=short,
                               bruegel_series=f"REER_120_{short}", selection_rule=SAMPLE))
    roster = pd.DataFrame(roster)
    missing = union - set(roster.reporter_code)
    require(not missing, f"Unknown reporter codes in selected sample: {sorted(missing)}")
    # The displayed country table uses integer codes. Keep padded keys for joins.
    csv(roster.assign(reporter_code=roster.reporter_code.astype(int)), out / "country_roster.csv")
    coverage = []
    for source in sorted(SOURCES):
        sub = panel[panel.source == source]
        kept = float(sub.loc[sub.reporter_code.isin(union), "strict_complete_usd"].sum())
        d = details[source]
        d["union_coverage"] = kept / d["denominator_usd"]
        coverage.append(dict(
            source=source, complete100_total_usd=d["denominator_usd"],
            minimum_prefix_N=d["prefix_N"], prefix_coverage_pct=100 * d["prefix_coverage"],
            retained45_total_usd=kept, retained45_coverage_complete100_pct=100 * d["union_coverage"],
            retained45_coverage_all_observed155_pct=100 * kept / float(sub.strict_complete_usd.sum()),
        ))
    scope = {"selection": {"0.95": {"N": len(union), "source_details": details}}}
    write_json(out / "sample_threshold_scope.json", scope)
    funnel = dict(raw_N=len(positive), raw_incomplete_N=before[-1]["incomplete_N"],
                  mexico_official_patched_source_months=int(patch.sum()),
                  patched_incomplete_N=after[-1]["incomplete_N"], complete_N=complete_n,
                  nonpositive_N=complete_n - len(eligible), complete_positive_N=len(eligible),
                  threshold95_union_N=len(union))
    membership = pd.DataFrame({
        "target": 0.95, "reporter_code": eligible, "reporter_label": labels.loc[eligible],
        "selected_by_metals": eligible.isin(prefixes[SOURCES[0]]),
        "selected_by_machinery": eligible.isin(prefixes[SOURCES[1]]),
        "retained_in_union": eligible.isin(union),
    })
    raw_dir = out / "raw"
    raw_dir.mkdir()
    csv(membership, raw_dir / "cumulative_share_union_membership.csv")
    csv(panel, raw_dir / "patched155_source_country_month.csv")
    raw_summary = {"N_raw": len(positive)}
    for name, rows, data in (("raw", before, raw), ("patched", after, panel)):
        valid = data.strict_complete_usd.gt(0).groupby(data.reporter_code).all()
        raw_summary[name] = dict(complete_country_count=len(positive) - rows[-1]["incomplete_N"],
                                 positive_country_count=int(valid.sum()), missingness=rows)
    write_json(raw_dir / "raw_audit_summary.json", raw_summary)
    return roster, dict(sample_funnel=funnel, missingness=before + after, coverage=coverage)


def build(out, rscript):
    inputs = {}
    panel, chapters = parse_trade(out, inputs)
    roster, audit = select_sample(panel, out)
    gdp, reer = build_covariates(roster, out, inputs, rscript)
    levels = {"GDP": gdp, "REER": reer}
    for name, source in zip(("metals", "machinery"), SOURCES):
        values = panel[panel.source == source].pivot(
            index="reporter_code", columns="period", values="strict_complete_usd")
        levels[name] = values.loc[roster.reporter_code, list(map(int, PERIODS))].to_numpy()
    for name, matrix in levels.items():
        require(matrix.shape == (45, 120) and np.isfinite(matrix).all() and (matrix > 0).all(),
                f"Invalid data in {name}")
        np.asarray(matrix, dtype="<f8").tofile(out / f"{name}.bin")
    subprocess.run([rscript, "--vanilla", str(ROOT / "scripts/reader_panel.R"), str(out)], check=True)
    audit["model_input_audit"] = read_json(out / "model_input_audit.json")
    audit["chapter_workbooks"] = chapters
    require(all(sha(path) == digest for path, digest in inputs.items()), "Input changed during rebuild.")
    audit["input_sha256"] = {p.relative_to(ROOT).as_posix(): value for p, value in inputs.items()}
    write_json(out / "data_cv_audit.json", audit)
    return audit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rscript", default=os.environ.get("RSCRIPT") or shutil.which("Rscript"))
    args = parser.parse_args()
    if not args.rscript:
        parser.error("Install R and put Rscript on PATH or supply --rscript.")
    missing = [p.relative_to(ROOT).as_posix() for p in downloads() if not p.is_file()]
    if missing:
        parser.error("Missing downloads. See data/README.md.\n" + "\n".join(missing))
    run = ROOT / "runs/reader"
    run.mkdir(parents=True, exist_ok=True)
    if (DATA / "model.rds").exists() and not (run / "data_cv_audit.json").is_file():
        parser.error("Found an existing panel from another workflow. Use a fresh source directory.")
    with tempfile.TemporaryDirectory(dir=run) as folder:
        out = Path(folder)
        audit = build(out, args.rscript)
        for filename in ("country_roster.csv", "country_fold_assignment.csv", "model.rds",
                         "base45.rds", "sample_threshold_scope.json"):
            (out / filename).replace(DATA / filename)
        (DATA / "raw").mkdir(exist_ok=True)
        for f in (out / "raw").iterdir():
            f.replace(DATA / "raw" / f.name)
        for filename in ("mexico_patch_rebuilt_from_json.csv", "data_cv_audit.json"):
            (out / filename).replace(run / filename)
    print(json.dumps(audit["sample_funnel"]))
    print("Wrote data/base45.rds, data/model.rds and runs/reader/data_cv_audit.json.")


if __name__ == "__main__":
    main()
