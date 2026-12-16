# Import panel and sample selection

After downloading the [empirical archive](https://github.com/XingyanXu0710/MultiSourcePanel/releases/tag/trade-20261215), follow the [data preparation guide](../README.md) ([中文版](../README_CN.md)). Extraction adds three files to this directory.

| File | Contents |
| --- | --- |
| `patched155_source_country_month.csv` | Monthly imports for 155 economies and two product categories, 2010–2019 |
| `cumulative_share_union_membership.csv` | Selection by product category and the union of both sets |
| `raw_audit_summary.json` | Completeness, positivity and coverage checks |

Original workbooks are under `trade/data/upstream/trademap/raw/` after extraction. The monthly panel above combines the chapter files and the supplemental observations.

From the repository root, run `python trade/reproduce.py sample` to verify the sample. The selected economy list appears in `trade/runs/sample_audit/selected_country_roster.csv`.
