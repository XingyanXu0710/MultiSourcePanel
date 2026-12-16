"""Parse original monthly exports and covariate workbooks for reader_panel.py."""

from pathlib import Path
import hashlib
import importlib.util
import json
import math
import subprocess

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
UP = ROOT / "data/upstream"
CHAPTERS = [str(x) for x in range(72, 86) if x != 77]
SOURCES = ["metals_72_83", "machinery_electrical_84_85"]
PERIODS = [f"{y}{m:02d}" for y in range(2010, 2020) for m in range(1, 13)]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def csv(frame, path):
    frame.to_csv(path, index=False, encoding="utf-8-sig", float_format="%.17g")


def parse_trade(out, inputs):
    tm = UP / "trademap"
    parser_path = tm / "code/audit_trademap_xlsx.py"
    inputs[parser_path] = sha(parser_path)
    spec = importlib.util.spec_from_file_location("trade_xlsx_offline", parser_path)
    parser = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(parser)
    records, labels, chapter_audits = {}, {}, []
    for chapter in CHAPTERS:
        path = tm / "raw" / f"trademap_HS{chapter}_original.xlsx"
        inputs[path] = sha(path)
        audit, coverage, rows = parser.audit_file(path, PERIODS, chapter)
        require(
            all(
                x["partner_is_world"]
                and x["expected_product_matches"]
                and not x["invalid_months"]
                and x["unit"] == "USD Thousand"
                for x in coverage
            ),
            f"Unexpected country/product/unit/numeric field in chapter {chapter}",
        )
        require(
            all(
                not s.get("duplicate_identifier_keys", 0)
                and not s.get("missing_target_month_headers", [])
                for s in audit["sheets"]
            ),
            f"Duplicate rows or missing headers: {chapter}",
        )
        for row in rows:
            code = str(row["reporterCd"]).zfill(3)
            if code == "000":
                continue
            labels.setdefault(code, row["reporterLabel"])
            key = (code, row["period"], chapter)
            require(key not in records, f"Duplicate source cell: {key}")
            records[key] = float(row["value"]) * 1000 if row["value"] is not None else np.nan
        chapter_audits.append(
            {
                "chapter": chapter,
                "economies": audit["non_world_rows"],
                "sha256": inputs[path],
            }
        )
    require(len(labels) == 155, "Expected 155 reporters. Check the Trade Map export settings and vintage.")
    # Only 2019 Mexico cells are supplemented. Observed amounts must be preserved.
    patches = []
    for period in PERIODS[-12:]:
        path = UP / "mexico/raw" / f"mexico_AG2_{period}.json"
        inputs[path] = sha(path)
        payload = read_json(path)
        require(
            not payload.get("error") and len(payload["data"]) == payload["count"] < 500,
            f"Incomplete Comtrade response: {period}",
        )
        for chapter in CHAPTERS:
            hits = [r for r in payload["data"] if str(r["cmdCode"]) == chapter]
            require(len(hits) == 1, f"Ambiguous Comtrade chapter: {period}/{chapter}")
            r = hits[0]
            require(
                r["reporterCode"] == 484
                and r["flowCode"] == "M"
                and r["partnerCode"] == r["partner2Code"] == 0
                and r["freqCode"] == "M"
                and r["typeCode"] == "C"
                and str(r["period"]) == period
                and r["customsCode"] == "C00"
                and r["motCode"] == 0
                and r["aggrLevel"] == 2
                and r["isOriginalClassification"] is True,
                f"Unexpected Comtrade dimensions: {period}/{chapter}",
            )
            value = float(r["primaryValue"])
            require(np.isfinite(value) and value >= 0, "Invalid Comtrade amount")
            key = ("484", period, chapter)
            require(
                not np.isfinite(records.get(key, np.nan)),
                "Patch would replace an observed Trade Map cell",
            )
            records[key] = value
            patches.append(
                dict(
                    reporter_code="484",
                    period=period,
                    chapter=chapter,
                    value_usd=value,
                    classification=r["classificationCode"],
                    value_field="primaryValue",
                    cifvalue=r.get("cifvalue"),
                    fobvalue=r.get("fobvalue"),
                    isReported=r["isReported"],
                    isAggregate=r["isAggregate"],
                    source_sha256=inputs[path],
                )
            )
    require(len(patches) == 156, "Expected exactly 156 supplemented chapter-months")
    rows = []
    for code in sorted(labels):
        for period in PERIODS:
            for s, chapters in enumerate([CHAPTERS[:11], CHAPTERS[11:]]):
                values = [records.get((code, period, chapter), np.nan) for chapter in chapters]
                complete = bool(np.isfinite(values).all())
                rows.append(
                    dict(
                        reporter_code=code,
                        reporter_label=labels[code],
                        period=int(period),
                        source=SOURCES[s],
                        source_index=s + 1,
                        strict_complete_usd=math.fsum(values) if complete else np.nan,
                        expected_chapters=len(chapters),
                        numeric_chapters=int(np.isfinite(values).sum()),
                        patched_existing_mexico_completion=code == "484"
                        and period.startswith("2019"),
                    )
                )
    panel = pd.DataFrame(rows)
    csv(pd.DataFrame(patches), out / "mexico_patch_rebuilt_from_json.csv")
    return panel, chapter_audits


def read_reer(path, roster, out, rscript):
    # The CSV interchange and round-trip parser preserve the precision used
    # for the paper's historical monthly exchange-rate series.
    subprocess.run(
        [rscript, "--vanilla", str(ROOT / "scripts/reader_panel.R"), str(out),
         "--extract-reer", str(path)], check=True,
    )
    frame = pd.read_csv(out / "reer_original_workbook_extract.csv", float_precision="round_trip")
    key = [f"{p[:4]}M{p[4:]}" for p in PERIODS]
    frame = frame.set_index(frame.columns[0])
    require(not frame.index.duplicated().any(), "Duplicate REER date")
    values = frame.loc[key, roster.bruegel_series.tolist()].to_numpy(dtype=float).T
    require(
        values.shape == (45, 120) and np.isfinite(values).all() and (values > 0).all(),
        "Invalid REER extraction",
    )
    return values


def build_covariates(roster, out, inputs, rscript):
    snap = UP / "source_snapshots"
    pwt_path, reer_path = snap / "pwt1001.xlsx", snap / "REER_database_ver19Nov2026.xls"
    for path in [pwt_path, reer_path]:
        inputs[path] = sha(path)
    pwt = pd.read_excel(
        pwt_path,
        sheet_name="Data",
        usecols=["countrycode", "year", "rgdpna"],
        engine="openpyxl",
    )
    require(not pwt.duplicated(["countrycode", "year"]).any(), "Duplicate PWT country/year")
    pwt = pwt.set_index(["countrycode", "year"])
    gdp = np.array(
        [
            [pwt.loc[(country, int(p[:4])), "rgdpna"] for p in PERIODS]
            for country in roster.country
        ],
        dtype=float,
    )
    require(np.isfinite(gdp).all() and (gdp > 0).all(), "Missing/nonpositive GDP")
    return gdp, read_reer(reer_path, roster, out, rscript)


if __name__ == "__main__":
    from reader_panel import main

    main()
