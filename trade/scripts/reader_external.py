"""Prepare external series from provider files and join them to a new joint fit."""

import argparse
import hashlib
import json
import statistics
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from openpyxl import load_workbook


ROOT = Path(__file__).resolve().parents[1]
ECON = ROOT / "data/upstream/economic_factors"
EXT = ROOT / "analysis_extensions/external_profiles_20261126"
ANALYSIS = ROOT / "runs/reader/analysis"
CPB = ECON / "cpb/cpb-world-trade-monitor-september-2025.xlsx"
PINK = ECON / "prices_fx/CMO-Historical-Data-Monthly.xlsx"
OECD_TIVA = EXT / "gvc/raw_gvc.csv"
OECD_STEEL = EXT / "steel/raw/oecd_steel_2010_2019.csv"
MONTHS = pd.date_range("2010-01-01", "2019-12-01", freq="MS")
WDI = (
    "NV.MNF.MTRN.ZS.UN", "NV.MNF.TECH.ZS.UN", "TX.VAL.MANF.ZS.UN", "GB.XPD.RSDV.GD.ZS",
    "NY.GDP.MINR.RT.ZS", "TX.VAL.MMTL.ZS.UN", "NE.TRD.GNFS.ZS", "NV.IND.MANF.ZS",
)


def eurostat_file(adjustment):
    return ECON / f"europe/eurostat_ea19_manufacturing_{adjustment.lower()}.json"


def wdi_file(code, kind):
    return EXT / "wdi/raw" / f"{code}_{kind}.json"


def sources():
    files = {
        CPB: f"https://www.cpb.nl/system/files/cpbmedia/{CPB.name}",
        PINK: "https://thedocs.worldbank.org/en/doc/74e8be41ceb20fa0da750cda2f6b9e4e-0050012026/"
              f"related/{PINK.name}",
        OECD_TIVA: "https://sdmx.oecd.org/sti-public/rest/data/"
                   "OECD.STI.PIE,DSD_TIVA_MAINSH@DF_MAINSH,1.0/EXGR_FVA.._T.W..A"
                   "?startPeriod=2010&endPeriod=2019&dimensionAtObservation=AllDimensions&format=csvfile",
        OECD_STEEL: "https://sdmx.oecd.org/public/rest/v1/data/"
                    "OECD.STI.SIP,DSD_STEEL_CAPACITY@DF_CRUDE_STEEL,1.0/."
                    "?startPeriod=2010&endPeriod=2019&format=csvfilewithlabels",
    }
    for adj in ("CA", "SCA"):
        files[eurostat_file(adj)] = (
            "https://ec.europa.eu/eurostat/api/dissemination/statistics/1.0/data/sts_inpr_m"
            "?lang=EN&freq=M&indic_bt=PRD&nace_r2=C&unit=I21&geo=EA19"
            f"&sinceTimePeriod=2010-01&untilTimePeriod=2019-12&s_adj={adj}"
        )
    for code in WDI:
        files[wdi_file(code, "observations")] = (
            f"https://api.worldbank.org/v2/country/all/indicator/{code}"
            "?date=2010:2019&format=json&per_page=20000"
        )
        files[wdi_file(code, "metadata")] = (
            f"https://api.worldbank.org/v2/indicator/{code}?source=2&format=json&per_page=100"
        )
    return files


def retrieve(path, url):
    """Only requested explicitly. Do not replace a user's local vintage."""
    headers = {"User-Agent": "MultiSourcePanel academic replication"}
    if path.suffix == ".csv":
        headers["Accept"] = "text/csv"
    with urllib.request.urlopen(urllib.request.Request(url, headers=headers), timeout=60) as f:
        blob = f.read()
    if path.suffix == ".json":
        json.loads(blob)
    if path.suffix == ".xlsx" and not blob.startswith(b"PK"):
        raise ValueError("Expected an Excel workbook")
    if path.suffix == ".csv" and b"OBS_VALUE" not in blob.split(b"\n", 1)[0]:
        raise ValueError("Expected an SDMX CSV")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("xb") as f:
        f.write(blob)


def inventory(download=False):
    files = sources()
    if download:
        for path, url in files.items():
            if not path.exists():
                print("Downloading", path.name, flush=True)
                try:
                    retrieve(path, url)
                except (OSError, ValueError) as exc:
                    print("Download failed:", exc)
    missing = [p for p in files if not p.is_file()]
    if missing:
        raise SystemExit("Save the following provider files under trade/ and repeat:\n" +
                         "\n".join(f"{p.relative_to(ROOT)}\n{files[p]}" for p in missing))
    records = {p.relative_to(ROOT).as_posix(): {
        "url": url, "sha256": hashlib.sha256(p.read_bytes()).hexdigest(),
    } for p, url in files.items()}
    target = ROOT / "runs/reader/external_sources.json"
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps(records, indent=2) + "\n", encoding="utf-8")
    return records


def monthly():
    """Extract exactly the months, series and adjustment flags used by the figures."""
    out = pd.DataFrame({"period": MONTHS.strftime("%Y%m").astype(int)})
    book = load_workbook(CPB, read_only=True, data_only=True)
    try:
        sheet = book["trade_out"]
        sheet.reset_dimensions()
        rows = list(sheet.values)
        columns = [rows[3].index(k) for k in MONTHS.strftime("%Ym%m")]
        price, = [r for r in rows if len(r) > 2 and r[2] == "tgz_w1_pdmi_sn"]
        out["cpb_world_trade_price_usd_sa"] = [price[i] for i in columns]
    finally:
        book.close()
    book = load_workbook(PINK, read_only=True, data_only=True)
    try:
        rows = list(book["Monthly Indices"].values)
        column, = [j for j, val in enumerate(rows[6]) if " ".join(str(val).split()) == "Metals & Minerals"]
        values = {r[0]: r[column] for r in rows[9:]}
        out["wb_metals_minerals_usd"] = [values[key] for key in MONTHS.strftime("%YM%m")]
    finally:
        book.close()
    for adj in ("CA", "SCA"):
        data = json.loads(eurostat_file(adj).read_bytes())
        dimensions = dict(freq="M", indic_bt="PRD", nace_r2="C", s_adj=adj, unit="I21", geo="EA19")
        if set(data["id"]) != set(dimensions) | {"time"}:
            raise ValueError("Unexpected Eurostat dimensions")
        for key, val in dimensions.items():
            if data["dimension"][key]["category"]["index"] != {val: 0}:
                raise ValueError(f"Expected Eurostat {key}={val}")
        times = data["dimension"]["time"]["category"]["index"]
        out["euro_area_manufacturing_" + adj.lower()] = [
            data["value"][str(times[key])] for key in MONTHS.strftime("%Y-%m")
        ]
    x = out.iloc[:, 1:].to_numpy(float)
    if not np.isfinite(x).all() or not (x > 0).all():
        raise ValueError("Missing or nonpositive external series value")
    return out


def annual(records):
    """Validate the provider responses and build the offline WDI cache index."""
    for path, fields in [
        (OECD_TIVA, dict(MEASURE="EXGR_FVA", ACTIVITY="_T", COUNTERPART_AREA="W",
                         FREQ="A", UNIT_MEASURE="PT_EXGR", UNIT_MULT="0",
                         DATAFLOW="OECD.STI.PIE:DSD_TIVA_MAINSH@DF_MAINSH(1.0)")),
        (OECD_STEEL, dict(MEASURE="CRUDE_STEEL_CAP", EQUIPMENT="_T", UNIT_MEASURE="T",
                          FREQ="A", UNIT_MULT="6")),
    ]:
        sheet = pd.read_csv(path, dtype=str)
        if not all(sheet[k].eq(v).all() for k, v in fields.items()):
            raise ValueError(f"Check the series codes and units in {path.name}")
        if ("OBS_VALUE" not in sheet or sheet.duplicated(["REF_AREA", "TIME_PERIOD"]).any()
                or set(sheet.TIME_PERIOD.astype(int)) != set(range(2010, 2020))):
            raise ValueError(f"Check country-year coverage in {path.name}")
    observations = {}
    for code in WDI:
        for kind in ("metadata", "observations"):
            path = wdi_file(code, kind)
            header, rows = json.loads(path.read_bytes())
            if not rows or int(header["pages"]) != 1 or int(header["total"]) != len(rows):
                raise ValueError(f"Expected one complete API page in {path.name}")
            if kind == "metadata":
                if rows[0]["id"] != code or str(rows[0]["source"]["id"]) != "2":
                    raise ValueError(f"Check indicator metadata in {path.name}")
            else:
                if str(header["sourceid"]) != "2" or any(r["indicator"]["id"] != code for r in rows):
                    raise ValueError(f"Check WDI observations in {path.name}")
                named = [r for r in rows if r["countryiso3code"]]
                x = {(r["countryiso3code"], int(r["date"])): r["value"] for r in named}
                if len(x) != len(named) or {year for _, year in x} != set(range(2010, 2020)):
                    raise ValueError(f"Check country-year coverage in {path.name}")
                observations[code] = x
            # The legacy offline profile script requires both the JSON and a checksum sidecar.
            metadata = dict(records[path.relative_to(ROOT).as_posix()], api_header=header)
            sidecar = path.with_suffix(".download.json")
            if sidecar.exists():
                previous = json.loads(sidecar.read_bytes())
                if previous.get("sha256") == metadata["sha256"] and previous.get("url") == metadata["url"]:
                    continue
            sidecar.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    return observations


# Geography and 2010–2019 G20 membership only enter the descriptive profile table.
REGIONS = {
    ("Africa", "Southern Africa"): "ZAF:南非",
    ("Asia", "Central Asia"): "KAZ:哈萨克斯坦",
    ("Asia", "Eastern Asia"): "CHN:中国大陆 KOR:韩国 JPN:日本 TWN:中国台湾",
    ("Asia", "South-Eastern Asia"): "THA:泰国 IDN:印度尼西亚 MYS:马来西亚 SGP:新加坡 PHL:菲律宾",
    ("Asia", "Southern Asia"): "IND:印度",
    ("Asia", "Western Asia"): "TUR:土耳其 SAU:沙特阿拉伯 ISR:以色列",
    ("Europe", "Eastern Europe"): "POL:波兰 RUS:俄罗斯 CZE:捷克 ROU:罗马尼亚 SVK:斯洛伐克 HUN:匈牙利",
    ("Europe", "Northern Europe"): "GBR:英国 SWE:瑞典 NOR:挪威 DNK:丹麦 FIN:芬兰",
    ("Europe", "Southern Europe"): "ITA:意大利 ESP:西班牙 PRT:葡萄牙 SVN:斯洛文尼亚 GRC:希腊",
    ("Europe", "Western Europe"): "DEU:德国 FRA:法国 NLD:荷兰 BEL:比利时 AUT:奥地利 CHE:瑞士",
    ("North America", "Central America"): "MEX:墨西哥",
    ("North America", "Northern America"): "USA:美国 CAN:加拿大",
    ("Oceania", "Australia and New Zealand"): "AUS:澳大利亚",
    ("South America", "South America"): "BRA:巴西 COL:哥伦比亚 CHL:智利 ARG:阿根廷",
}
G20 = set("USA DEU CHN KOR ITA FRA TUR MEX CAN GBR IND JPN IDN RUS SAU AUS BRA ZAF ARG".split())
DISPLAY = {"KOR": "South Korea", "TUR": "Turkey", "RUS": "Russia", "TWN": "Taiwan", "CZE": "Czechia"}


def profiles(observations):
    labels = pd.read_csv(ROOT / "data/country_roster.csv").set_index("country").reporter_label
    groups = pd.read_csv(ANALYSIS / "country_groups.csv")
    if not labels.index.is_unique or groups.country.duplicated().any() or set(groups.country) != set(labels.index):
        raise ValueError("Fitted membership and sample roster disagree")
    geography = {}
    for (continent, subregion), entries in REGIONS.items():
        for item in entries.split():
            iso, label = item.split(":")
            geography[iso] = dict(name_zh=label, continent=continent, subregion=subregion,
                                  europe=int(continent == "Europe"), g20_2010_2019=int(iso in G20))
    output = []
    for iso, group in groups[["country", "group"]].itertuples(index=False):
        row = dict(country=iso, name_en=DISPLAY.get(iso, labels[iso]), **geography[iso])
        for code, name in [
            ("NE.TRD.GNFS.ZS", "trade_openness"),
            ("NV.IND.MANF.ZS", "manufacturing"),
            ("TX.VAL.MMTL.ZS.UN", "ores_metals_exports"),
        ]:
            x = observations[code]
            years = [y for y in range(2010, 2020) if x.get((iso, y)) is not None]
            row[name + "_mean_2010_2019"] = statistics.mean(x[iso, y] for y in years) if years else None
            row[name + "_n_years"] = len(years)
            row[name + "_years"] = ";".join(map(str, years))
        row["group"] = int(group)
        output.append(row)
    return pd.DataFrame(output)


def match(series):
    factors = pd.read_csv(ANALYSIS / "factors_raw.csv")
    orientation = json.loads((ANALYSIS / "factor_loading_orientation.json").read_bytes())
    for name, record in orientation.items():
        if record["sign"] not in (-1, 1):
            raise ValueError(f"Invalid loading sign for {name}")
        factors[name] *= record["sign"]
    if sorted(factors.period) != list(series.period):
        raise ValueError("Mismatched factor months")
    matched = factors.merge(series, on="period", validate="one_to_one").sort_values("period")
    matched["euro_manufacturing_adjustment_log"] = np.log(
        matched.euro_area_manufacturing_ca / matched.euro_area_manufacturing_sca
    )
    return matched


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group()
    action.add_argument("--list", action="store_true", help="Print relative paths and provider URLs")
    action.add_argument("--download", action="store_true", help="Fetch missing files, then check inputs")
    action.add_argument("--check", action="store_true", help="Check local sources without fitting")
    args = parser.parse_args()
    if args.list:
        for path, url in sources().items():
            print(path.relative_to(ROOT).as_posix(), url, sep="\t")
        return
    records = inventory(args.download)
    series, observations = monthly(), annual(records)
    print(f"Checked {len(records)} external provider files for 2010-2019.")
    if args.check or args.download:
        return
    members, matched = profiles(observations), match(series)
    dest = ROOT / "data/external"
    dest.mkdir(parents=True, exist_ok=True)
    for filename, prefix in [("cpb", "cpb_"), ("prices_fx", "wb_"), ("europe", "euro_")]:
        fields = ["period"] + [c for c in series if c.startswith(prefix)]
        series[fields].to_csv(dest / f"{filename}_selected.csv", index=False)
    members.to_csv(ANALYSIS / "external_profiles_country.csv", index=False)
    matched.to_csv(ANALYSIS / "all_matched_oriented_series.csv", index=False)
    print(f"Joined the new fit to {len(matched)} monthly and {len(members)} economy profiles.")


if __name__ == "__main__":
    main()
