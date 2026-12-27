# 实证数据准备

[English](README.md) · [49 份文件的下载链接、存放路径和 SHA-256 校验值](sources.json) · [运行说明](../README.md)

请按各提供方的要求自行下载原始数据。程序在本地生成处理后的面板、分组、估计结果和图表。仅估计模型需准备前 27 份文件，完整复现实证部分需准备全部 49 份文件。无需向作者索取中间数据或估计结果。

## 一、查看下载清单

在仓库根目录运行以下命令。需要安装 R、适用于 Rcpp 的 C++ 编译工具和 Python 3.10 或更高版本。

```sh
Rscript --vanilla trade/scripts/install_dependencies.R
python -m pip install -r trade/requirements.txt
Rscript --vanilla run.R --task trade-sources
```

下文的**文件路径均相对于 `trade/`**，目录不存在时自行新建。清单逐项列出了目标路径和对应网址。保留原始文件格式和内容，避免用 Excel 打开后另存。

## 二、获取进口额和协变量

| 数据 | 获取方式和目标位置 |
| --- | --- |
| [ITC Trade Map](https://www.trademap.org/)（13 份） | 选择进口、全部报告经济体、伙伴为世界、直接报告、按月、美元、2010 年 1 月至 2020 年 12 月。按 HS 两位章号 72–76、78–85 分别导出 Excel，跳过 77。参照 [HS 85 查询](https://www.trademap.org/en/goods/time-series/imports/c/000/c/000/p/85/byCountry/month/201001-202012/direct/values/USD/table)，保存为 `data/upstream/trademap/raw/trademap_HS85_original.xlsx`，其余章号同理。需要前 6 列为标识、月份列如 `201001 (USD Thousand)` 的版本。程序将千美元换算成美元，只使用 2010–2019 年。 |
| [UN Comtrade](https://comtradeapi.un.org/public/v1/preview/C/M/HS?reporterCode=484&period=201901&partnerCode=0&partner2Code=0&cmdCode=AG2&flowCode=M&customsCode=C00&motCode=0&maxRecords=500&includeDesc=true)（12 份） | 依次打开清单中 2019 年各月的墨西哥进口查询，完整保存为 `data/upstream/mexico/raw/mexico_AG2_YYYYMM.json`。程序使用 `primaryValue` 补齐缺失值，保留已有的贸易记录。 |
| [Penn World Table 10.01](https://doi.org/10.34894/QT5BCC) | [下载工作簿](https://dataverse.nl/api/access/datafile/354095)至 `data/upstream/source_snapshots/pwt1001.xlsx`。使用 `Data` 表中 `rgdpna`，全年各月沿用当年值。 |
| [Bruegel REER](https://www.bruegel.org/publications/datasets/real-effective-exchange-rates-for-178-countries-a-new-database) | 从 [2026 年 11 月 19 日版 ZIP](https://www.bruegel.org/sites/default/files/2026-11/REER_database_ver19Nov2026.zip) 中解压 `REER_database_ver19Nov2026.xls` 至 `data/upstream/source_snapshots/`，使用 `REER_MONTHLY_120` 表。 |

贸易数据的研究下载日期为 2026 年 11 月 21 日。可先在仓库根目录运行 `Rscript --vanilla run.R --task trade-panel`。程序从 155 个报告经济体中筛得 101 个完整样本，其中 100 个经济体在两类产品的每个月都有正进口额。按各类累计进口额从高到低取覆盖至少 95% 的最小集合，分别得到 44 和 39 个经济体，并集为 45 个经济体。具体检查记录见 `runs/reader/data_cv_audit.json`。`data/raw/` 下的面板和 `data/model.rds` 等由程序生成。

## 三、获取外部指标

所有外部指标均用于估计后的比较。按 [清单](sources.json) 中的链接下载以下 22 份文件，或在仓库根目录运行 `python trade/scripts/reader_external.py --download`，从提供方获取本地缺失的外部文件。该命令不下载第二节的 27 份文件。

以下 4 份文件放在 `data/upstream/economic_factors/` 下。

- [CPB 全球贸易监测](https://www.cpb.nl/system/files/cpbmedia/cpb-world-trade-monitor-september-2025.xlsx) 2025 年 9 月版放在 `cpb/cpb-world-trade-monitor-september-2025.xlsx`，使用 `trade_out` 中的美元计价季调世界贸易价格指数 `tgz_w1_pdmi_sn`。如官网历史链接不可用，可核对[研究使用的工作簿镜像](https://janmarvin.github.io/openxlsx-data/cpb-world-trade-monitor-september-2025.xlsx)及清单中的校验值。
- [世界银行大宗商品价格](https://www.worldbank.org/en/research/commodity-markets) 2026 年 11 月版放在 `prices_fx/CMO-Historical-Data-Monthly.xlsx`，使用 `Monthly Indices` 中的金属与矿物价格指数。
- [Eurostat 制造业生产指数](https://ec.europa.eu/eurostat/databrowser/view/sts_inpr_m/default/table?lang=en) 选 `M/PRD/C/I21/EA19`，将 CA、SCA 两份 JSON 分别保存为 `europe/eurostat_ea19_manufacturing_ca.json` 和 `europe/eurostat_ea19_manufacturing_sca.json`。研究使用 2026 年 11 月 19 日更新版本。

以下 18 份文件放在 `analysis_extensions/external_profiles_20261126/` 下。

- 世界银行 WDI 的 8 项指标各下载观测值和元数据两份 JSON，依清单保存在 `wdi/raw/`。研究使用 2026 年 11 月 11 日更新版本。
- OECD TiVA 2023 年版的全行业出口国外增加值占比保存为 `gvc/raw_gvc.csv`。
- OECD 2010–2019 年粗钢产能的带标签 CSV 保存为 `steel/raw/oecd_steel_2010_2019.csv`。

## 四、核验并运行

回到仓库根目录运行以下命令。

```sh
Rscript --vanilla run.R --task trade-verify
Rscript --vanilla run.R --task trade-all --workers 4
```

核验程序会列出缺失文件及校验值不同的文件。如要求逐字节相同，运行 `python trade/reproduce.py verify --strict`。提供方修订历史数据或导出文件元数据都可能改变校验值。请先核对版本、单位和样本。

联合模型和两个单源模型各比较 615 个候选结构，按标准化均方误差（SMSE）选择结构。每个留出观测的平方预测误差除以同一经济体、同一来源在该折 96 个训练月份的样本方差。论文比较分组时，两个单源模型均采用联合模型选出的两组结构。结果见 `runs/blocked_cv/`、`output/tables/` 和 `output/figures/`。

若只想快速检验论文给定的结构，使用 `Rscript --vanilla run.R --task trade-paper --workers 4`，结果在 `output/fixed/`。此命令不进行结构选择。已有本地拟合结果时，使用 `Rscript --vanilla run.R --task trade-tables` 重新生成上次分析的图表。
