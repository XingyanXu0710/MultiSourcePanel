# 月度进口数据准备与复现

[English](README.md) · [实证流程](../README.md) · [项目主页](../../README.md)

本页的命令都在含有 `run.R` 的仓库根目录运行。模拟实验不需要实证数据包。

## 1. 下载数据

登录有权访问本私有仓库的 GitHub 账号，在 [Releases](https://github.com/XingyanXu0710/MultiSourcePanel/releases/tag/trade-20261215) 的 **Assets** 下下载 [`trade_inputs_local_20261215.zip`](https://github.com/XingyanXu0710/MultiSourcePanel/releases/download/trade-20261215/trade_inputs_local_20261215.zip)，放在 `run.R` 旁边。GitHub 的 **Source code** 压缩包只包含代码和版本库中的文件，需另外下载此附件。

压缩包大小为 37,587,722 字节，SHA-256 校验值为 `1cec15bda252db587022122f7ebc4a18f3f52211311a5a9a8bbd28bc62908f23`。

## 2. 解压并校验

```sh
python -m zipfile -e trade_inputs_local_20261215.zip trade
python trade/reproduce.py verify
```

如果校验已通过，可跳过解压。正常输出为 `Verified 18448 packaged source/reference/data files.`。校验清单应位于 `trade/artifact_checksums.json`。若校验失败，请确认解压时没有多套一层文件夹，并检查代码版本与附件是否配套。

| 相对于 `trade/` 的本地路径 | 内容 |
| --- | --- |
| `data/upstream/` | Trade Map 分章工作簿、UN Comtrade 补充数据、GDP 和 REER |
| [`data/raw/`](raw/README.md) | 155 个经济体的月度面板、覆盖率筛选记录和核查结果 |
| `data/base45.rds`、`data/model.rds` | 估计面板、协变量、响应变量与交叉验证分折 |
| `data/external/`、`analysis_extensions/` | 经济指标及外部参照序列 |
| `reference/` | 双源及单源拟合结果、交叉验证评分与分析数据 |

## 3. 复现论文结果

```sh
python -m pip install -r trade/requirements.txt
python trade/reproduce.py sample
python trade/reproduce.py cv-audit
python trade/reproduce.py tables
```

样本筛选从 100 个合格经济体中保留 45 个。两类产品各有 120 个月，共 10,800 个观测。交叉验证核查涵盖双源模型和两个单源模型，每个模型有 609 种候选结构、10 折。双源模型选出两组，分别含 20 和 25 个经济体，共同因子和各组因子维数均为 1。

表格与图片分别输出到 `trade/output/tables/` 和 `trade/output/figures/`。这些命令使用已保存的估计结果。如需从上游文件重建面板或重新拟合，见[估计说明](../README.md#3-estimate-the-models)。

## 4. 使用范围

本附件保留论文所用的数据版本。详见[来源和变量定义](../README.md#data-sources)。请将压缩包和解压后的数据保留在私有环境中。分享数据、新增仓库读者或公开仓库前请核实各提供方的授权，并在公开前移除受限附件。
