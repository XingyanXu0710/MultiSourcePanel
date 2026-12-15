"""Rebuild current empirical responses and covariates from cached source workbooks.

Offline; no model fitting and no modification of frozen inputs. Trade Map XLSX
chapter values and UN Comtrade JSON patches are parsed again. GDP and REER are
read from the original PWT and Bruegel workbooks. REER's legacy XLS requires
either Python xlrd or R/readxl. Outputs are written to runs/upstream by default.
"""

from pathlib import Path
import argparse
import hashlib
import importlib.util
import json
import math
import os
import shutil
import subprocess
import sys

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
    manifest = tm / "source_manifest.json"
    inputs[manifest] = sha(manifest)
    entries = read_json(manifest)["files"]
    require(
        {str(x["chapter"]) for x in entries} == set(CHAPTERS), "Expected 13 original chapters"
    )
    parser_path = tm / "code/audit_trademap_xlsx.py"
    inputs[parser_path] = sha(parser_path)
    spec = importlib.util.spec_from_file_location("trade_xlsx_offline", parser_path)
    parser = importlib.util.module_from_spec(spec)
    sys.dont_write_bytecode = True
    spec.loader.exec_module(parser)
    records, labels, chapter_audits = {}, {}, []
    for entry in entries:
        chapter = str(entry["chapter"])
        path = tm / entry["archived_file"]
        require(sha(path) == entry["sha256"], f"Changed Trade Map workbook: {chapter}")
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
                "sha256": entry["sha256"],
            }
        )
    require(len(labels) == 155, "Original workbooks must contain the frozen 155-economy union")
    # Only the already-authorized 2019 Mexico patch is applied. 2018 JSON is an
    # archived overlap comparison, never substituted for observed Trade Map cells.
    mex = UP / "mexico"
    manifest_path = mex / "download_manifest.json"
    inputs[manifest_path] = sha(manifest_path)
    queries = {str(x["period"]): x for x in read_json(manifest_path)["requests"]}
    patches = []
    for period in PERIODS[-12:]:
        path = mex / "raw" / f"mexico_AG2_{period}.json"
        require(sha(path) == queries[period]["sha256"], f"Changed Comtrade response: {period}")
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
    frozen_path = ROOT / "data/raw/patched155_source_country_month.csv"
    inputs[frozen_path] = sha(frozen_path)
    frozen = pd.read_csv(
        frozen_path, dtype={"reporter_code": str}, float_precision="round_trip"
    )
    frozen.reporter_code = frozen.reporter_code.str.zfill(3)
    keys = ["reporter_code", "period", "source"]
    a = panel.set_index(keys).strict_complete_usd.sort_index()
    b = frozen.set_index(keys).strict_complete_usd.sort_index()
    require(a.index.equals(b.index), "155-economy source/month keys differ")
    require(
        np.array_equal(a.to_numpy(), b.to_numpy(), equal_nan=True),
        "Rebuilt source totals differ from frozen panel",
    )
    csv(panel, out / "rebuilt155_source_country_month.csv")
    csv(pd.DataFrame(patches), out / "mexico_patch_rebuilt_from_json.csv")
    return panel, chapter_audits


def select_sample(panel, roster, out):
    good = panel.groupby("reporter_code").strict_complete_usd.apply(
        lambda x: x.notna().all() and x.gt(0).all()
    )
    complete = panel.groupby("reporter_code").strict_complete_usd.apply(
        lambda x: x.notna().all()
    )
    eligible = good.index[good].tolist()
    require(
        len(eligible) == 100 and int(complete.sum()) == 101,
        "Unexpected complete-positive sample count",
    )
    union, info, rank_frames = set(), {}, []
    for source in SOURCES:
        sub = panel[(panel.source == source) & panel.reporter_code.isin(eligible)]
        totals = sub.groupby("reporter_code", as_index=False).strict_complete_usd.sum()
        totals = totals.sort_values(
            ["strict_complete_usd", "reporter_code"], ascending=[False, True]
        )
        total = float(totals.strict_complete_usd.sum())
        totals["cumulative_share"] = totals.strict_complete_usd.cumsum() / total
        k = int(np.searchsorted(totals.cumulative_share.to_numpy(), 0.95)) + 1
        chosen = set(totals.iloc[:k].reporter_code)
        union |= chosen
        totals["source"] = source
        totals["selected_prefix"] = totals.reporter_code.isin(chosen)
        rank_frames.append(totals)
        info[source] = {
            "prefix_n": k,
            "eligible_total_usd": total,
            "prefix_coverage": float(totals.cumulative_share.iloc[k - 1]),
        }
    require(
        union == set(roster.reporter_code) and len(union) == 45,
        "Rebuilt 95% union differs from current 45 economies",
    )
    for source in SOURCES:
        kept = panel[
            (panel.source == source) & panel.reporter_code.isin(union)
        ].strict_complete_usd.sum()
        info[source]["union_coverage"] = float(kept / info[source]["eligible_total_usd"])
    csv(pd.concat(rank_frames, ignore_index=True), out / "rebuilt_source_rankings.csv")
    csv(roster, out / "country_roster.csv")
    return {
        "candidate_economies": 155,
        "complete_economies": int(complete.sum()),
        "complete_positive_economies": len(eligible),
        "selected_economies": len(union),
        "sources": info,
    }


def read_reer(path, roster, out, rscript):
    if importlib.util.find_spec("xlrd") is not None:
        frame = pd.read_excel(path, sheet_name="REER_MONTHLY_120", engine="xlrd")
        method = "Python xlrd: original Bruegel XLS workbook"
    else:
        require(
            rscript is not None,
            "REER .xls needs either Python xlrd or --rscript with R/readxl installed",
        )
        env = os.environ.copy()
        env.update(
            EMP_REER_INPUT=str(path),
            EMP_REER_OUTPUT=str(out / "reer_original_workbook_extract.csv"),
            EMP_ROSTER=str(ROOT / "data/country_roster.csv"),
        )
        expr = """options(digits=17)
          r<-read.csv(Sys.getenv('EMP_ROSTER'),stringsAsFactors=FALSE)
          x<-readxl::read_excel(Sys.getenv('EMP_REER_INPUT'),sheet='REER_MONTHLY_120',.name_repair='minimal')
          periods<-sprintf('%dM%02d',rep(2010:2019,each=12),rep(1:12,10))
          ix<-match(periods,x[[1]]);stopifnot(!anyNA(ix),all(r$bruegel_series%in%names(x)))
          z<-as.data.frame(x[ix,c(names(x)[1],r$bruegel_series)])
          write.csv(z,Sys.getenv('EMP_REER_OUTPUT'),row.names=FALSE,na='')"""
        r_path = out / "extract_reer_workbook.R"
        r_path.write_text(expr, encoding="utf-8")
        subprocess.run([rscript, "--vanilla", str(r_path)], env=env, check=True)
        frame = pd.read_csv(
            out / "reer_original_workbook_extract.csv", float_precision="round_trip"
        )
        method = "R readxl: original Bruegel XLS workbook"
    key = [f"{p[:4]}M{p[4:]}" for p in PERIODS]
    frame = frame.set_index(frame.columns[0])
    require(not frame.index.duplicated().any(), "Duplicate REER date")
    values = frame.loc[key, roster.bruegel_series.tolist()].to_numpy(dtype=float).T
    require(
        values.shape == (45, 120) and np.isfinite(values).all() and (values > 0).all(),
        "Invalid REER extraction",
    )
    return values, method


def build_covariates(roster, out, inputs, rscript):
    snap = UP / "source_snapshots"
    pwt_path, reer_path = snap / "pwt1001.xlsx", snap / "REER_database_ver19Nov2026.xls"
    meta_path, reer_meta = snap / "pwt1001.download.json", snap / "reer_source_summary.json"
    for path in [pwt_path, reer_path, meta_path, reer_meta]:
        inputs[path] = sha(path)
    require(inputs[pwt_path] == read_json(meta_path)["sha256"], "Changed PWT workbook")
    expected = [
        v
        for k, v in read_json(reer_meta)["input_sha256"].items()
        if k.replace("\\", "/").endswith("/REER_database_ver19Nov2026.xls")
    ]
    require(len(expected) == 1 and inputs[reer_path] == expected[0], "Changed Bruegel workbook")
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
    reer, method = read_reer(reer_path, roster, out, rscript)
    # Independent check against the exact historical source extraction feeding
    # base45. All current 45 economies are contained in the archived original64.
    checks = {}
    for filename, column, rebuilt in [
        ("old64_country_month_real_gdp.csv", "rgdpna", gdp),
        ("old64_country_month_reer.csv", "reer", reer),
    ]:
        path = snap / filename
        inputs[path] = sha(path)
        saved = pd.read_csv(
            path, dtype={"period": str}, float_precision="round_trip"
        ).set_index(["iso3", "period"])
        previous = np.array(
            [[saved.loc[(c, p), column] for p in PERIODS] for c in roster.country], dtype=float
        )
        error = float(np.max(np.abs(rebuilt - previous)))
        tolerance = 1e-8 if column == "rgdpna" else 1e-9
        require(
            error < tolerance,
            f"Original workbook differs from archived {column} extraction: {error}",
        )
        checks[column] = {"max_absolute_difference": error, "absolute_tolerance": tolerance}
    rows = []
    for i, country in enumerate(roster.country):
        for t, period in enumerate(PERIODS):
            rows.append(
                dict(
                    country=country,
                    reporter_code=roster.reporter_code.iloc[i],
                    period=int(period),
                    year=int(period[:4]),
                    month=int(period[4:]),
                    real_GDP=gdp[i, t],
                    log_GDP=np.log(gdp[i, t]),
                    REER=reer[i, t],
                    log_REER=np.log(reer[i, t]),
                    intercept=1.0,
                    log_GDP_relative_2010=np.log(gdp[i, t]) - np.log(gdp[i, 0]),
                    log_REER_relative_201001=np.log(reer[i, t]) - np.log(reer[i, 0]),
                )
            )
    frame = pd.DataFrame(rows)
    csv(frame, out / "covariates45_monthly.csv")
    return frame, gdp, reer, {"REER_reader": method, "frozen_extraction_checks": checks}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output-dir", type=Path, default=Path("runs/upstream"))
    ap.add_argument("--rscript", default=os.environ.get("RSCRIPT") or shutil.which("Rscript"))
    args = ap.parse_args()
    out = args.output_dir if args.output_dir.is_absolute() else ROOT / args.output_dir
    out = out.resolve()
    require(
        out != ROOT
        and not out.is_relative_to(ROOT / "data")
        and not out.is_relative_to(ROOT / "reference"),
        "Output must not overwrite frozen data/reference inputs",
    )
    out.mkdir(parents=True, exist_ok=True)
    inputs = {Path(__file__).resolve(): sha(Path(__file__).resolve())}
    roster_path = ROOT / "data/country_roster.csv"
    inputs[roster_path] = sha(roster_path)
    roster = pd.read_csv(roster_path, dtype={"reporter_code": str}).sort_values("country_order")
    roster.reporter_code = roster.reporter_code.str.zfill(3)
    require(len(roster) == 45 and roster.country.is_unique, "Invalid current roster")
    panel, chapter_audits = parse_trade(out, inputs)
    sample = select_sample(panel, roster, out)
    cov, gdp, reer, cov_audit = build_covariates(roster, out, inputs, args.rscript)
    amount_index = panel.set_index(["source", "reporter_code", "period"])
    amounts = np.array(
        [
            [
                [
                    amount_index.loc[(source, code, int(p)), "strict_complete_usd"]
                    for p in PERIODS
                ]
                for code in roster.reporter_code
            ]
            for source in SOURCES
        ]
    )
    require(
        amounts.shape == (2, 45, 120) and np.isfinite(amounts).all() and (amounts > 0).all(),
        "Invalid selected response array",
    )
    logs = np.log(amounts)
    centers = logs[:, :, :12].mean(axis=2, keepdims=True)
    rows = []
    for m, source in enumerate(SOURCES):
        for i, country in enumerate(roster.country):
            for t, period in enumerate(PERIODS):
                rows.append(
                    dict(
                        country=country,
                        source=m + 1,
                        source_name=source,
                        period=int(period),
                        amount_usd=amounts[m, i, t],
                        log_amount=logs[m, i, t],
                        mean_log_2010=centers[m, i, 0],
                        centered_log_response=logs[m, i, t] - centers[m, i, 0],
                    )
                )
    responses = pd.DataFrame(rows)
    refpath = ROOT / "reference/analysis/country_components_long.csv"
    inputs[refpath] = sha(refpath)
    ref = pd.read_csv(refpath, float_precision="round_trip").set_index(
        ["source", "country", "period"]
    )
    response_keys = ["source", "country", "period"]
    current = responses.set_index(response_keys).reindex(ref.index)
    log_error = float(np.max(np.abs(current.log_amount - ref.log_amount)))
    center_error = float(np.max(np.abs(current.centered_log_response - ref.centered_response)))
    require(
        log_error < 1e-12 and center_error < 1e-12,
        "Rebuilt responses differ from fitted-data export",
    )
    csv(responses, out / "responses45_monthly.csv")
    merged = responses.merge(cov, on=["country", "period"], validate="many_to_one")
    csv(merged, out / "model_inputs45_long.csv")
    np.savez_compressed(
        out / "model_inputs45.npz",
        country=roster.country.to_numpy(dtype="U3"),
        periods=np.array(PERIODS, dtype="U6"),
        sources=np.array(SOURCES),
        amount_usd=amounts,
        log_amount=logs,
        centered_response=logs - centers,
        GDP=gdp,
        REER=reer,
        raw_X=np.stack(
            [
                np.ones_like(gdp),
                np.log(gdp) - np.log(gdp[:, :1]),
                np.log(reer) - np.log(reer[:, :1]),
            ],
            axis=2,
        ),
    )
    require(
        all(sha(path) == before for path, before in inputs.items()),
        "An input changed during reconstruction",
    )
    audit = {
        "status": "passed",
        "offline": True,
        "model_fitted": False,
        "origin": "13 original Trade Map workbooks + 12 Mexico JSON responses + original PWT/Bruegel workbooks",
        "sample": sample,
        "chapter_workbooks": chapter_audits,
        "covariates": cov_audit,
        "source_totals_equal_frozen155": True,
        "original_fit_export_max_log_difference": log_error,
        "original_fit_export_max_centered_response_difference": center_error,
        "response_rows": len(responses),
        "covariate_rows": len(cov),
        "full_sample_centering": "Own economy/source mean log imports over all 12 months of 2010",
        "cv_preprocessing": "Not performed here; each blocked-CV training input recomputes its own centering/scaling",
        "no_interpolation_or_new_imputation": True,
        "input_sha256": {str(p.relative_to(ROOT)): v for p, v in inputs.items()},
        "outputs": [
            p.name
            for p in sorted(out.iterdir())
            if p.is_file() and p.name != "upstream_audit.json"
        ],
    }
    (out / "upstream_audit.json").write_text(
        json.dumps(audit, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(
        json.dumps(
            {
                "status": "passed",
                "output_dir": str(out),
                "N": 45,
                "T": 120,
                "response_rows": len(responses),
                "max_log_difference": log_error,
            },
            ensure_ascii=False,
        )
    )


if __name__ == "__main__":
    main()
