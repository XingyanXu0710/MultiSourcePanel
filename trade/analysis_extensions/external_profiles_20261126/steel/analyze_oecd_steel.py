"""Match unchanged fixed groups to OECD annual capacity, then aggregate by country.

Offline, Python standard library only. Missing source observations remain missing;
explicit numeric zeros remain observed zeros. No interpolation or group refitting.
"""

import csv
import hashlib
import json
import math
from pathlib import Path
import statistics
from collections import Counter

HERE = Path(__file__).resolve().parent
PKG = HERE.parents[2]
GROUPS = PKG / "runs" / "reader" / "analysis" / "external_profiles_country.csv"
RAW = HERE / "raw" / "oecd_steel_2010_2019.csv"
YEARS = list(range(2010, 2020))
SOURCE_URL = "https://sdmx.oecd.org/public/rest/v1/data/OECD.STI.SIP,DSD_STEEL_CAPACITY@DF_CRUDE_STEEL,1.0/.?startPeriod=2010&endPeriod=2019&format=csvfilewithlabels"
LANDING_URL = "https://data-explorer.oecd.org/vis?df%5Bag%5D=OECD.STI.SIP&df%5Bds%5D=dsDisseminateFinalDMZ&df%5Bid%5D=DSD_STEEL_CAPACITY%40DF_CRUDE_STEEL"


def read_csv(path):
    with path.open(newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8-sig") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def summarize(values):
    if not values:
        return {k: None for k in ["mean", "median", "sd", "min", "q1", "q3", "max", "sum"]}
    quantiles = (
        statistics.quantiles(values, n=4, method="inclusive") if len(values) > 1 else values * 3
    )
    return {
        "mean": statistics.mean(values),
        "median": statistics.median(values),
        "sd": statistics.stdev(values) if len(values) > 1 else None,
        "min": min(values),
        "q1": quantiles[0],
        "q3": quantiles[2],
        "max": max(values),
        "sum": sum(values),
    }


def main():
    groups = read_csv(GROUPS)
    assert len(groups) == len({r["country"] for r in groups}) == 45
    assert Counter(r["group"] for r in groups) == Counter({"1": 20, "2": 25})
    raw_rows = read_csv(RAW)
    expected = {
        "FREQ": "A",
        "MEASURE": "CRUDE_STEEL_CAP",
        "EQUIPMENT": "_T",
        "UNIT_MEASURE": "T",
        "UNIT_MULT": "6",
    }
    for key, value in expected.items():
        assert {r[key] for r in raw_rows} == {value}, (key, {r[key] for r in raw_rows})
    lookup = {}
    for row_number, r in enumerate(raw_rows, start=2):
        key = (r["REF_AREA"], int(r["TIME_PERIOD"]))
        assert key not in lookup, f"Duplicate country-year: {key}"
        assert key[1] in YEARS
        value = float(r["OBS_VALUE"]) if r["OBS_VALUE"].strip() else None
        assert value is None or (math.isfinite(value) and value >= 0)
        lookup[key] = (r, row_number, value)
    annual = []
    profiles = []
    for country in groups:
        values = []
        valid_years = []
        zero_years = []
        for year in YEARS:
            source, row_number, value = lookup.get((country["country"], year), ({}, None, None))
            if value is not None:
                # OECD OBS_VALUE already expresses tonnes in millions (UNIT_MULT=6).
                value = value * 10 ** (int(source["UNIT_MULT"]) - 6)
                values.append(value)
                valid_years.append(year)
                if value == 0:
                    zero_years.append(year)
            annual.append(
                {
                    "country": country["country"],
                    "name_en": country["name_en"],
                    "group": int(country["group"]),
                    "year": year,
                    "steel_capacity_mmt": value,
                    "observed": int(value is not None),
                    "source_ref_area": source.get("REF_AREA"),
                    "source_area_label": source.get("Reference area"),
                    "source_measure": source.get("MEASURE"),
                    "source_equipment": source.get("EQUIPMENT"),
                    "source_unit_measure": source.get("UNIT_MEASURE"),
                    "source_unit_multiplier": source.get("UNIT_MULT"),
                    "source_obs_value": source.get("OBS_VALUE"),
                    "source_obs_status": source.get("OBS_STATUS"),
                    "source_row_number": row_number,
                }
            )
        summary = summarize(values)
        profiles.append(
            {
                "country": country["country"],
                "name_en": country["name_en"],
                "name_zh": country["name_zh"],
                "group": int(country["group"]),
                "steel_capacity_mean_2010_2019": summary["mean"],
                "steel_capacity_median_2010_2019": summary["median"],
                "steel_capacity_min_2010_2019": summary["min"],
                "steel_capacity_max_2010_2019": summary["max"],
                "steel_capacity_n_years": len(valid_years),
                "steel_capacity_years": ";".join(map(str, valid_years)),
                "steel_capacity_missing_years": ";".join(
                    str(y) for y in YEARS if y not in valid_years
                ),
                "steel_capacity_explicit_zero_years": ";".join(map(str, zero_years)),
                "steel_capacity_unit": "million metric tonnes",
                "source_ref_area": country["country"] if valid_years else None,
                "country_code_mapping": "exact ISO3 match" if valid_years else "unmatched",
            }
        )
    summaries = []
    for group in [1, 2]:
        members = [p for p in profiles if p["group"] == group]
        for statistic in ["mean", "median"]:
            field = f"steel_capacity_{statistic}_2010_2019"
            vals = [p[field] for p in members if p[field] is not None]
            summaries.append(
                {
                    "group": group,
                    "indicator": "steel_capacity_mmt",
                    "country_time_statistic": statistic,
                    "years": "2010-2019",
                    "n_countries_total": len(members),
                    "n_countries_valid": len(vals),
                    "n_countries_complete_10years": sum(
                        p["steel_capacity_n_years"] == 10 for p in members
                    ),
                    "n_country_years_valid": sum(p["steel_capacity_n_years"] for p in members),
                    **summarize(vals),
                }
            )
    write_csv(HERE / "steel_country_year_2010_2019.csv", annual)
    write_csv(HERE / "steel_country_profiles_2010_2019.csv", profiles)
    write_csv(HERE / "steel_group_summary_2010_2019.csv", summaries)
    zero_records = [a for a in annual if a["observed"] and a["steel_capacity_mmt"] == 0]
    validation = {
        "audit_note": "Deterministic offline validation; download timestamps are recorded in raw/download_manifest.json.",
        "publisher": "OECD",
        "dataset": "Crude steelmaking capacity",
        "flow": "OECD.STI.SIP:DSD_STEEL_CAPACITY@DF_CRUDE_STEEL(1.0)",
        "official_api_url": SOURCE_URL,
        "official_landing_url": LANDING_URL,
        "raw_csv_sha256": sha256(RAW),
        "fixed_group_file_sha256": sha256(GROUPS),
        "raw_rows": len(raw_rows),
        "raw_economies": len({r["REF_AREA"] for r in raw_rows}),
        "requested_period": YEARS,
        "target_countries": len(profiles),
        "group_counts": {str(g): sum(p["group"] == g for p in profiles) for g in [1, 2]},
        "target_rows": len(annual),
        "valid_country_years": sum(a["observed"] for a in annual),
        "missing_country_years": sum(not a["observed"] for a in annual),
        "countries_complete_10years": sum(p["steel_capacity_n_years"] == 10 for p in profiles),
        "unmatched_countries": [
            p["country"] for p in profiles if p["steel_capacity_n_years"] == 0
        ],
        "explicit_zero_country_years": len(zero_records),
        "explicit_zero_countries": sorted({a["country"] for a in zero_records}),
        "source_observation_statuses": sorted({r["OBS_STATUS"] for r in raw_rows}),
        "dimensions_verified": expected,
        "checks": {
            "country_year_unique": True,
            "all_target_iso3_exact_matches": all(
                p["country_code_mapping"] == "exact ISO3 match" for p in profiles
            ),
            "no_imputation": True,
            "groups_unchanged": True,
            "historical_years_only": True,
            "raw_capacity_units_verified": True,
        },
        "aggregation": "First unweighted within-country mean (and separately median) over valid 2010-2019 annual capacity; then unweighted group summary over those country statistics. Group median in primary mean rows is median of country temporal means.",
        "interpretation": "End-of-year nominal crude steelmaking equipment capacity, not actual production, utilisation, or effective capacity. Download is current-vintage historical data and can contain revisions to earlier publications. Absolute scale is sensitive to large economies; group means and medians must be read together.",
    }
    (HERE / "steel_validation.json").write_text(
        json.dumps(validation, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(
        json.dumps(
            {
                "validation": {
                    k: validation[k]
                    for k in [
                        "raw_rows",
                        "raw_economies",
                        "target_countries",
                        "group_counts",
                        "valid_country_years",
                        "missing_country_years",
                        "explicit_zero_countries",
                    ]
                },
                "group_summaries": summaries,
            },
            indent=2,
            ensure_ascii=False,
        )
    )


if __name__ == "__main__":
    main()
