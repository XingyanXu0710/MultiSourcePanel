"""Rebuild external country profiles offline for the frozen 45-economy partition."""

from pathlib import Path
import argparse
import hashlib
import html
import json
import subprocess
import sys

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[1]
EXT = ROOT / "analysis_extensions/external_profiles_20261126"
SOURCE_STEEL = "https://data-explorer.oecd.org/vis?df%5Bag%5D=OECD.STI.SIP&df%5Bds%5D=dsDisseminateFinalDMZ&df%5Bid%5D=DSD_STEEL_CAPACITY%40DF_CRUDE_STEEL"
SOURCE_GVC = "https://www.oecd.org/en/topics/sub-issues/trade-in-value-added.html"
ORDER = [
    "NV.MNF.MTRN.ZS.UN",
    "NV.MNF.TECH.ZS.UN",
    "TX.VAL.MANF.ZS.UN",
    "GB.XPD.RSDV.GD.ZS",
    "EXGR_FVA",
    "NY.GDP.MINR.RT.ZS",
    "TX.VAL.MMTL.ZS.UN",
    "NE.TRD.GNFS.ZS",
    "NV.IND.MANF.ZS",
    "CRUDE_STEEL_CAP",
]
LABELS = {
    "NV.MNF.MTRN.ZS.UN": "Machinery and transport equipment (% manuf. VA)",
    "NV.MNF.TECH.ZS.UN": "Medium/high-tech manufacturing (% manuf. VA)",
    "TX.VAL.MANF.ZS.UN": "Manufactures exports (% merchandise exports)",
    "GB.XPD.RSDV.GD.ZS": "R&D expenditure (% GDP)",
    "EXGR_FVA": "Foreign value added (% gross exports)",
    "NY.GDP.MINR.RT.ZS": "Mineral rents (% GDP)",
    "TX.VAL.MMTL.ZS.UN": "Ores and metals exports (% merchandise exports)",
    "NE.TRD.GNFS.ZS": "Trade (% GDP)",
    "NV.IND.MANF.ZS": "Manufacturing value added (% GDP)",
    "CRUDE_STEEL_CAP": "Crude steelmaking capacity (million tonnes)",
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", default="output")
    args = parser.parse_args()
    out = Path(args.output_dir)
    if not out.is_absolute():
        out = ROOT / out
    out = out.resolve()
    if out == ROOT or ROOT.is_relative_to(out) or out == EXT or EXT.is_relative_to(out):
        raise ValueError("Output must be a dedicated directory, not a source directory")
    for folder in ["tables", "figures", "data"]:
        (out / folder).mkdir(parents=True, exist_ok=True)

    # Recalculate from cached source downloads without any network access.
    subprocess.run(
        [sys.executable, str(EXT / "wdi/build_wdi_profiles.py"), "--offline"],
        check=True,
        stdout=subprocess.DEVNULL,
    )
    subprocess.run(
        [sys.executable, str(EXT / "steel/analyze_oecd_steel.py")],
        check=True,
        stdout=subprocess.DEVNULL,
    )
    subprocess.run(
        [sys.executable, str(EXT / "gvc/summarize_gvc.py"), "--source", "tiva"],
        check=True,
        stdout=subprocess.DEVNULL,
    )
    paths = [
        EXT / "wdi/results/country_means.csv",
        EXT / "steel/steel_country_profiles_2010_2019.csv",
        EXT / "gvc/gvc_country.csv",
        ROOT / "reference/analysis/external_profiles_country.csv",
    ]
    wdi, steel, gvc, member = [pd.read_csv(p) for p in paths]
    assert member.country.nunique() == 45 and member.groupby("group").size().to_dict() == {
        1: 20,
        2: 25,
    }
    for frame in [wdi, steel, gvc]:
        joined = frame.merge(
            member[["country", "group"]],
            on="country",
            suffixes=("", "_fixed"),
            validate="many_to_one",
        )
        assert len(joined) == len(frame) and joined.group.eq(joined.group_fixed).all()
    assert steel.steel_capacity_n_years.eq(10).all() and gvc.n_years.eq(10).all()
    assert set(gvc.price_basis) == {
        "Current prices"
    }, "Do not substitute the volume-based PYP series"
    cols = [
        "indicator",
        "country",
        "name_en",
        "group",
        "mean_2010_2019",
        "n_years",
        "unit",
        "source_url",
    ]
    steel = steel.rename(
        columns={
            "steel_capacity_mean_2010_2019": "mean_2010_2019",
            "steel_capacity_n_years": "n_years",
        }
    )
    steel = steel.assign(
        indicator="CRUDE_STEEL_CAP", unit="million metric tonnes", source_url=SOURCE_STEEL
    )
    gvc = gvc.assign(indicator="EXGR_FVA", unit="percent", source_url=SOURCE_GVC)
    countries = pd.concat([wdi[cols], steel[cols], gvc[cols]], ignore_index=True)
    assert len(countries) == 450 and not countries.duplicated(["indicator", "country"]).any()
    countries["label"] = countries.indicator.map(LABELS)
    countries.to_csv(
        out / "data/external_profiles_extended_country.csv", index=False, encoding="utf-8-sig"
    )

    rows, wide, sensitivity = [], [], []
    for indicator in ORDER:
        block = countries[countries.indicator.eq(indicator)]
        pair = {}
        for group, total in [(1, 20), (2, 25)]:
            part = block[block.group.eq(group)]
            observed = part[part.mean_2010_2019.notna()]
            values = observed.mean_2010_2019
            record = dict(
                indicator=indicator,
                label=LABELS[indicator],
                group=group,
                n_total=total,
                n_valid=len(values),
                mean=values.mean(),
                median=values.median(),
                min_years=int(observed.n_years.min()),
                max_years=int(observed.n_years.max()),
                missing_countries=";".join(part.loc[part.mean_2010_2019.isna(), "country"]),
                partial_year_countries=";".join(
                    observed.loc[observed.n_years.lt(10), "country"]
                ),
                unit=part.unit.iloc[0],
                source_url=part.source_url.iloc[0],
            )
            rows.append(record)
            pair[group] = record
        wide.append(
            dict(
                indicator=indicator,
                label=LABELS[indicator],
                g1_mean=pair[1]["mean"],
                g1_median=pair[1]["median"],
                g1_n=pair[1]["n_valid"],
                g2_mean=pair[2]["mean"],
                g2_median=pair[2]["median"],
                g2_n=pair[2]["n_valid"],
                mean_difference_g2_g1=pair[2]["mean"] - pair[1]["mean"],
                unit=pair[1]["unit"],
            )
        )
        for mode, keep in [
            ("all_available", pd.Series(True, index=block.index)),
            ("complete_10_years", block.n_years.eq(10)),
            ("exclude_CHN", block.country.ne("CHN")),
        ]:
            filtered = block[keep & block.mean_2010_2019.notna()]
            stats = filtered.groupby("group").mean_2010_2019.agg(["mean", "median", "count"])
            sensitivity.append(
                dict(
                    indicator=indicator,
                    scenario=mode,
                    g1_n=int(stats.loc[1, "count"]),
                    g2_n=int(stats.loc[2, "count"]),
                    g1_mean=stats.loc[1, "mean"],
                    g2_mean=stats.loc[2, "mean"],
                    g1_median=stats.loc[1, "median"],
                    g2_median=stats.loc[2, "median"],
                    mean_difference_g2_g1=stats.loc[2, "mean"] - stats.loc[1, "mean"],
                )
            )
    summary, comparison = pd.DataFrame(rows), pd.DataFrame(wide)
    summary.to_csv(
        out / "tables/12_extended_external_profiles_long.csv", index=False, encoding="utf-8-sig"
    )
    comparison.to_csv(
        out / "tables/12_extended_external_profiles.csv", index=False, encoding="utf-8-sig"
    )
    pd.DataFrame(sensitivity).to_csv(
        out / "tables/13_external_profiles_sensitivity.csv", index=False, encoding="utf-8-sig"
    )
    # Independently cross-check the three previously published WDI profile metrics.
    old = member.set_index("country")
    for indicator, field in [
        ("NE.TRD.GNFS.ZS", "trade_openness"),
        ("NV.IND.MANF.ZS", "manufacturing"),
        ("TX.VAL.MMTL.ZS.UN", "ores_metals_exports"),
    ]:
        field += "_mean_2010_2019"
        assert field in old
        new = countries[countries.indicator.eq(indicator)].set_index("country").mean_2010_2019
        assert np.allclose(new.reindex(old.index), old[field], equal_nan=True, atol=1e-9)

    def tex_escape(s):
        return str(s).replace("&", r"\&").replace("%", r"\%")

    short_labels = dict(
        zip(
            ORDER,
            [
                "Machinery/transport share (%)",
                "Medium/high-tech share (%)",
                "Manufactures exports (%)",
                "R&D / GDP (%)",
                "Foreign VA in exports (%)",
                "Mineral rents / GDP (%)",
                "Ores/metals exports (%)",
                "Trade / GDP (%)",
                "Manufacturing VA / GDP (%)",
                "Steel capacity (million tonnes)",
            ],
        )
    )
    tex = [
        r"\begin{table}[htbp]",
        r"\centering",
        r"\caption{Extended external profiles of the estimated groups}",
        r"\label{tab:external_group_profiles_extended}",
        r"\small",
        r"\setlength{\tabcolsep}{4pt}",
        r"\begin{tabular}{lccc}",
        r"\toprule",
        r"External characteristic & G1: Mean / median & G2: Mean / median & $n_1/n_2$ \\",
        r"\midrule",
    ]
    for row in wide:
        tex.append(
            f"{tex_escape(short_labels[row['indicator']])} & {row['g1_mean']:.2f} / {row['g1_median']:.2f} & "
            f"{row['g2_mean']:.2f} / {row['g2_median']:.2f} & {row['g1_n']} / {row['g2_n']} "
            + r"\\"
        )
    tex += [
        r"\bottomrule",
        r"\end{tabular}",
        r"\par\smallskip",
        r"\begin{minipage}{0.98\textwidth}\footnotesize",
        r"\textit{Notes:} Each economy is first averaged over available years in 2010--2019; group statistics give equal weight to economies. "
        r"Missing values are not imputed. The WDI indicators cover 19 of 20 economies in G1 and all 25 in G2; Taiwan is unavailable. "
        r"OECD steel capacity and TiVA cover all 45 economies in all ten years. TiVA is the foreign value-added share of total gross exports at current prices. "
        r"Machinery and transport equipment follows ISIC Rev.~3 divisions 29--35, a broader scope than HS84--85. "
        r"The first two shares use manufacturing value added as the denominator; export composition shares use merchandise exports. "
        r"These indicators are descriptive profiles and were not used to estimate the partition.",
        r"\end{minipage}",
        r"\end{table}",
    ]
    (out / "tables/12_extended_external_profiles.tex").write_text(
        "\n".join(tex) + "\n", encoding="utf-8"
    )

    plot_ids = [
        "NV.MNF.MTRN.ZS.UN",
        "TX.VAL.MANF.ZS.UN",
        "GB.XPD.RSDV.GD.ZS",
        "EXGR_FVA",
        "NY.GDP.MINR.RT.ZS",
        "CRUDE_STEEL_CAP",
    ]
    plot_titles = [
        "Machinery/transport VA\n(% manufacturing VA)",
        "Manufactures exports\n(% merchandise exports)",
        "R&D expenditure\n(% GDP)",
        "Foreign value added in exports\n(% gross exports; current prices)",
        "Mineral rents\n(% GDP)",
        "Crude steelmaking capacity\n(million tonnes; linear scale)",
    ]
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "pdf.fonttype": 42,
            "svg.fonttype": "path",
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )
    fig, axes = plt.subplots(2, 3, figsize=(13, 8))
    colors = ["#4479A8", "#BE6C30"]
    for ax, indicator, title in zip(axes.flat, plot_ids, plot_titles):
        for group, color in [(1, colors[0]), (2, colors[1])]:
            part = (
                countries[countries.indicator.eq(indicator) & countries.group.eq(group)]
                .dropna(subset=["mean_2010_2019"])
                .sort_values("country")
            )
            values = part.mean_2010_2019.to_numpy()
            jitter = np.random.default_rng(100 + group).uniform(-0.14, 0.14, len(part))
            ax.scatter(group + jitter, values, color=color, alpha=0.72, s=22, zorder=3)
            ax.plot(
                [group - 0.23, group + 0.23],
                [np.median(values)] * 2,
                color=color,
                lw=2.5,
                zorder=4,
            )
            ax.scatter(
                [group],
                [values.mean()],
                marker="D",
                s=65,
                facecolor="white",
                edgecolor="black",
                zorder=5,
            )
            if indicator == "CRUDE_STEEL_CAP" and group == 2:
                chn = part[part.country.eq("CHN")].iloc[0]
                ax.annotate(
                    "CHN",
                    (group, chn.mean_2010_2019),
                    xytext=(12, 0),
                    textcoords="offset points",
                    fontsize=9,
                )
        ax.set_title(title, fontsize=11)
        ax.set_xticks([1, 2], ["G1: Mixed", "G2: Europe-majority"])
        ax.set_xlim(0.5, 2.5)
        ax.set_ylim(bottom=-0.04 * ax.get_ylim()[1])
        ax.grid(axis="y", alpha=0.17)
    legend = [
        Line2D([], [], marker="o", color="gray", linestyle="", label="Economy: 2010–2019 mean"),
        Line2D(
            [],
            [],
            marker="D",
            markerfacecolor="white",
            color="black",
            linestyle="",
            label="Group mean",
        ),
        Line2D([], [], color="gray", lw=2.5, label="Group median"),
    ]
    fig.legend(
        handles=legend, loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, 0.015)
    )
    fig.suptitle("External profiles of the fixed 20 / 25 economy groups", fontsize=17)
    fig.text(
        0.5,
        0.925,
        "WDI: 19 / 25 observed economies; OECD TiVA and steel: 20 / 25. Missing observations are excluded.",
        ha="center",
        fontsize=10,
    )
    fig.subplots_adjust(top=0.84, bottom=0.13, hspace=0.42, wspace=0.29)
    for ext in ["png", "pdf", "svg"]:
        fig.savefig(
            out / f"figures/external_group_profiles_extended.{ext}",
            dpi=170,
            bbox_inches="tight",
        )
    plt.close(fig)

    show = comparison.copy()
    show["G1: mean / median"] = show.apply(
        lambda r: f"{r.g1_mean:.2f} / {r.g1_median:.2f}", axis=1
    )
    show["G2: mean / median"] = show.apply(
        lambda r: f"{r.g2_mean:.2f} / {r.g2_median:.2f}", axis=1
    )
    show["Valid economies G1 / G2"] = show.apply(lambda r: f"{r.g1_n} / {r.g2_n}", axis=1)
    steel_no_chn = next(
        r
        for r in sensitivity
        if r["indicator"] == "CRUDE_STEEL_CAP" and r["scenario"] == "exclude_CHN"
    )
    sources = "".join(
        f'<li>{html.escape(LABELS[i])}: <a href="{html.escape(summary[summary.indicator.eq(i)].source_url.iloc[0], quote=True)}">Official source</a></li>'
        for i in ORDER
    )
    page = '<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>External group profiles</title>'
    page += '<style>body{font:16px/1.65 system-ui,sans-serif;max-width:1180px;margin:40px auto;padding:0 20px;color:#203044}h1{font-size:28px}table{border-collapse:collapse;width:100%;font-size:14px}th,td{padding:8px;border-bottom:1px solid #dce4ec;text-align:left}th{background:#eaf0f6}img{width:100%}a{color:#225b8f}</style>'
    page += '<h1>当前45经济体分组：外部经济特征</h1><p>固定模型分组：G1为20个混合经济体，G2为22个欧洲经济体及中国、日本、韩国。所有外部指标仅用于估计后的描述，不用于分组或结构选择。</p>'
    page += '<p>计算方法：先求每个经济体在2010—2019年可用年度的均值，再等权计算组内均值和中位数。缺失不补零。所有10项候选指标完整报告，不只保留差异大的指标。</p>'
    page += show[
        ["label", "G1: mean / median", "G2: mean / median", "Valid economies G1 / G2"]
    ].to_html(index=False, border=0)
    page += '<p>WDI各指标缺台湾，故G1有效19国。机械及运输设备指标G1有2国仅7年；研发G1有6国、G2有1国不足10年，具体国家见CSV。完整十年样本敏感性另表列出。OECD两项全部45国都有10年。</p>'
    page += '<h2>可支持的解释</h2><p>G2在机械及运输设备制造业比重、中高技术制造业比重、制成品出口比重、研发强度以及出口中的国外增加值占比上更高；G1的矿产租金与矿石金属出口占比更高。整体制造业占GDP比重相近，分组更适合解释为制造业结构与资源暴露的差异，而非工业化与非工业化之分。</p>'
    page += f'<p>钢铁产能的均值和中位数方向不同。G2剔除中国后的均值为{steel_no_chn["g2_mean"]:.2f}百万吨、中位数为{steel_no_chn["g2_median"]:.2f}百万吨，说明其原均值较高主要由中国带动；该敏感性不改变原估计分组。</p>'
    page += '<p>指标口径：机械及运输设备按ISIC Rev.3的29—35部门，包含运输设备，范围宽于HS84—85；TiVA为全行业、现价（current prices）国外增加值占总出口比重，衡量出口生产对国外投入的依赖，不能据此证明特定经济体与欧洲的双边联系。钢铁产能是名义粗钢生产能力，不是产量。研发衡量创新投入，矿产租金衡量资源收益暴露。</p>'
    page += '<p>建议正文优先选机械及运输设备占比、研发强度、TiVA后向参与度、矿石金属出口占比，结合原有贸易开放度与地区构成。钢铁产能及其余指标放补充表。这里是描述性比较，不报告未经设计的显著性结论，也不能直接证明哪项特征造成了分组。</p>'
    page += (
        '<img src="figures/external_group_profiles_extended.png" alt="Country-level distributions and group summaries"><h2>来源与复现</h2><p>新增数据下载于2026-11-26。运行 <code>python reproduce.py profiles</code> 离线重建。原始官方响应、定义、URL、下载时间和哈希均保存在analysis_extensions/external_profiles_20261126；所有国家年度数据及敏感性结果随包提供。</p><ul>'
        + sources
        + '</ul></html>'
    )
    (out / "external_profiles_report.html").write_text(page, encoding="utf-8")
    audit = dict(
        status="passed",
        period="2010-2019",
        fixed_group_sizes={1: 20, 2: 25},
        indicator_count=len(ORDER),
        country_indicator_rows=len(countries),
        imputation=False,
        mean_definition="Average available years within country, then equal country weights",
        gvc_price_basis="Current prices; total industry; TiVA 2023 version 1.0",
        input_hashes={
            str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths
        },
    )
    (out / "extended_profiles_audit.json").write_text(
        json.dumps(audit, indent=2) + "\n", encoding="utf-8"
    )
    print(
        show[
            ["label", "G1: mean / median", "G2: mean / median", "Valid economies G1 / G2"]
        ].to_string(index=False)
    )
    print(f"Validated extended external profiles: {out}")


if __name__ == "__main__":
    main()
