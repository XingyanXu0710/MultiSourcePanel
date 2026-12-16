# Obtaining the original data

[中文说明](README_CN.md) · [Empirical workflow](../README.md) · [All 49 paths, URLs and SHA-256 checksums](sources.json)

Start from a clean checkout. Obtain the data under the providers' terms and keep all downloads and locally produced estimates outside version control. No processed data, estimates or author-supplied archive are needed. The 27 original panel files suffice for model estimation. All 49 files are needed for the complete study, including external comparisons.

Install dependencies as described in the [empirical guide](../README.md). On this page all commands, input paths and output paths are relative to `trade/`. Run `python reproduce.py sources` to list each destination and its provider link. Create missing folders. For Trade Map use the Excel export. For Bruegel extract the listed workbook from the ZIP. Save JSON and CSV responses directly.

## Imports and model covariates (27 provider files)

The paths below are relative to `trade/`. Create the subdirectories as needed. Use the original provider files without editing or re-saving them. The trade downloads for the study were obtained on 21 November 2026. Providers may revise past series or change the export format. If a sample or validation check fails, check the download settings and data vintage before continuing.

1. **ITC Trade Map, 13 XLSX files.** Open [Trade Map](https://www.trademap.org/) under your own access terms. Select imports, all reporting economies, World as partner, by country, direct monthly trade values in USD, January 2010 through December 2020. Export one two-digit HS chapter at a time for `72, 73, 74, 75, 76, 78, 79, 80, 81, 82, 83, 84, 85`. See [the HS 85 query](https://www.trademap.org/en/goods/time-series/imports/c/000/c/000/p/85/byCountry/month/201001-202012/direct/values/USD/table). Save the files as `data/upstream/trademap/raw/trademap_HS72_original.xlsx` through `trademap_HS85_original.xlsx`, skipping reserved chapter 77. Use the Excel export with six identifier columns and monthly columns such as `201001 (USD Thousand)`. The script converts values to dollars, removes the World aggregate, and reads only 2010–2019. A missing chapter leaves the category total missing.
2. **UN Comtrade, 12 JSON files.** Open the [January 2019 request](https://comtradeapi.un.org/public/v1/preview/C/M/HS?reporterCode=484&period=201901&partnerCode=0&partner2Code=0&cmdCode=AG2&flowCode=M&customsCode=C00&motCode=0&maxRecords=500&includeDesc=true) and replace `period=201901` with each month through `201912`. Save each complete response as `data/upstream/mexico/raw/mexico_AG2_YYYYMM.json`. The query covers Mexico's imports from World, all customs procedures and transport modes, HS as reported. The script uses `primaryValue` in dollars for the 13 chapters and refuses to overwrite any observed Trade Map cell.
3. **Penn World Table 10.01.** Download the [Excel file](https://dataverse.nl/api/access/datafile/354095) from [the versioned dataset](https://doi.org/10.34894/QT5BCC) into `data/upstream/source_snapshots/pwt1001.xlsx`. The `Data` sheet supplies `rgdpna` in millions of 2017 US dollars at constant national prices. Each annual value is used for the twelve months of that year.
4. **Bruegel REER.** Download the [19 November 2026 ZIP](https://www.bruegel.org/sites/default/files/2026-11/REER_database_ver19Nov2026.zip) from the [Darvas database](https://www.bruegel.org/publications/datasets/real-effective-exchange-rates-for-178-countries-a-new-database). Extract `REER_database_ver19Nov2026.xls` into `data/upstream/source_snapshots/`. The reader uses sheet `REER_MONTHLY_120`, the monthly CPI-based index for 120 trading partners, December 2007 = 100. The R package `readxl` is required.

After installing the dependencies, run `python reproduce.py panel` from `trade/`. This command builds `data/raw/`, `data/base45.rds`, `data/model.rds`, `data/country_roster.csv` and `data/country_fold_assignment.csv`. The input hashes, sample counts and transformation checks are recorded in `runs/reader/data_cv_audit.json`. No fitted groups or validation scores enter the reconstruction.

Expected checks are 155 reporting economies, 101 with complete data after the Mexican supplement and 100 with strictly positive imports in every month and category. Ranking each category by cumulative import value over 2010–2019 and retaining the shortest prefix reaching 95% gives 44 and 39 economies. Their union includes 45 economies and 10,800 observations. The lookup in `reader_panel.py` maps reporter codes to PWT and Bruegel keys and preserves the original ordering **after** the value-based screen. R seed `2026100801` generates the two ordered economy folds of sizes 22 and 23. The blocked-CV scripts recompute offsets and covariate scales on each training set.

## External indicators

Run these commands in `trade/`. The first prints all 22 destination paths and exact provider URLs. Download the files yourself, or run the second command to request only missing files from their providers. The last command checks an existing collection offline. Neither check requires an estimated model.

```sh
python scripts/reader_external.py --list
python scripts/reader_external.py --download
python scripts/reader_external.py --check
```

All monthly series span January 2010 through December 2019. Under `data/upstream/economic_factors/`, save the four files below.

| Path | Source and series |
| --- | --- |
| `cpb/cpb-world-trade-monitor-september-2025.xlsx` | [CPB World Trade Monitor, September 2025](https://www.cpb.nl/system/files/cpbmedia/cpb-world-trade-monitor-september-2025.xlsx). Sheet `trade_out`, world trade price index in US dollars, seasonally adjusted, code `tgz_w1_pdmi_sn`. |
| `prices_fx/CMO-Historical-Data-Monthly.xlsx` | [World Bank Pink Sheet](https://www.worldbank.org/en/research/commodity-markets), monthly historical workbook, November 2026 vintage. Sheet `Monthly Indices`, Metals & Minerals, nominal USD, 2010 = 100. |
| `europe/eurostat_ea19_manufacturing_ca.json`, `europe/eurostat_ea19_manufacturing_sca.json` | [Eurostat industrial production](https://ec.europa.eu/eurostat/databrowser/view/sts_inpr_m/default/table?lang=en), two JSON-stat responses from `sts_inpr_m`. Select `M`, `PRD`, `C`, `I21`, `EA19` and each of `CA` and `SCA`. The script computes `log(CA / SCA)`. |

If CPB is unreachable, the study used the [documented workbook mirror](https://janmarvin.github.io/ox2-book/chapters/openxlsx2_reading.html#another-real-world-data). The [September workbook](https://janmarvin.github.io/openxlsx-data/cpb-world-trade-monitor-september-2025.xlsx) has SHA-256 `f97ee9b5da2ccf6c8ee1d5b542f8ebdc5759d3f0013db2d1a1138f5283aa9887`. Save it at the same CPB path. The optional downloader uses official sources only.

For annual data, retain 2010–2019. Under `analysis_extensions/external_profiles_20261126/`, save the following 18 files.

| Path | Source and filters |
| --- | --- |
| `wdi/raw/<code>_observations.json` and `wdi/raw/<code>_metadata.json` | [World Bank Indicators API](https://datahelpdesk.worldbank.org/knowledgebase/articles/889392), observations for all economies and indicator definitions from WDI (source 2). Save both files for each of `NV.MNF.MTRN.ZS.UN`, `NV.MNF.TECH.ZS.UN`, `TX.VAL.MANF.ZS.UN`, `GB.XPD.RSDV.GD.ZS`, `NY.GDP.MINR.RT.ZS`, `TX.VAL.MMTL.ZS.UN`, `NE.TRD.GNFS.ZS` and `NV.IND.MANF.ZS`. |
| `gvc/raw_gvc.csv` | [OECD TiVA 2023, version 1.0](https://sdmx.oecd.org/sti-public/rest/data/OECD.STI.PIE,DSD_TIVA_MAINSH@DF_MAINSH,1.0/EXGR_FVA.._T.W..A?startPeriod=2010&endPeriod=2019&dimensionAtObservation=AllDimensions&format=csvfile). Foreign value added as a percentage of gross exports (`EXGR_FVA`, `PT_EXGR`), all industries (`_T`), world partner (`W`), annual, current prices. |
| `steel/raw/oecd_steel_2010_2019.csv` | [OECD crude steelmaking capacity](https://sdmx.oecd.org/public/rest/v1/data/OECD.STI.SIP,DSD_STEEL_CAPACITY@DF_CRUDE_STEEL,1.0/.?startPeriod=2010&endPeriod=2019&format=csvfilewithlabels), all equipment, million tonnes, annual. Retain CSV labels. |

Word processors and spreadsheet applications may change the provider files. Save the original responses. The study used the Eurostat update of 19 November 2026 and WDI update of 11 November 2026. Revisions may change the comparisons. The input check records URLs and local SHA-256 values in `runs/reader/external_sources.json`. After the joint fit, `python scripts/reader_external.py` joins the new factor series by month and group assignments by economy. Descriptive indicators use available years within each economy and equal weights across economies. No external indicator enters estimation.

## Validate and run

```sh
python reproduce.py verify
python reproduce.py all --workers 4
```

The first command reports missing files, checks the external input schemas and lists files whose SHA-256 digests differ. Run `python reproduce.py verify --strict` to require identical file bytes. Revised downloads and workbook metadata can change the digests. Compare vintages, series and units before interpreting any differences. The second command generates the processed data, fits and exhibits. See the [results checklist](../README.md#3-inspect-the-results) for expected values.
