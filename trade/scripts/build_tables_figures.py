#!/usr/bin/env python3
"""Rebuild the 45-economy, 120-month empirical tables and scientific figures.

Run from any working directory. Requires numpy, pandas, and matplotlib only.
All fit statistics are reconstructed from observations and fitted values.
"""
from __future__ import annotations

import os
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as mdates

ROOT = Path(__file__).resolve().parents[1]
CV = ROOT / os.environ.get("TRADE_CV_DIR", "runs/blocked_cv")
MODELS = {
    "covariates_only": "Covariates only",
    "restricted_rc1": "Covariates + 1 common factor",
    "common_only_rc2": "Covariates + 2 common factors",
    "grouped": "Common + group factors",
}
SOURCE_NAMES = {1: "Metals", 2: "Machinery/electrical"}
BENCHMARKS = {
    "cpb_world_trade_price_usd_sa": "CPB world trade prices (USD, SA)",
    "wb_metals_minerals_usd": "World Bank metals/minerals prices",
}


def check(condition, message):
    if not condition:
        raise ValueError(message)


def root_path(value):
    path = Path(value).expanduser()
    return path.resolve() if path.is_absolute() else (ROOT / path).resolve()


def locate(folder, name, required=True):
    """Accept the packaged flat layout and fresh R data/results exports."""
    for path in (folder / name, folder / "data" / name, folder / "results" / name):
        if path.is_file():
            return path
    if required:
        raise FileNotFoundError(f"Missing {name} under {folder} (flat or data/results)")
    return None


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def close(actual, expected, label, atol=1e-9):
    check(
        np.allclose(actual, expected, rtol=0, atol=atol, equal_nan=True),
        f"Validation failed: {label}",
    )


def tex_escape(value):
    mapping = {
        "\\": r"\textbackslash{}",
        "&": r"\&",
        "%": r"\%",
        "$": r"\$",
        "#": r"\#",
        "_": r"\_",
        "{": r"\{",
        "}": r"\}",
        "~": r"\textasciitilde{}",
        "^": r"\textasciicircum{}",
    }
    return "".join(mapping.get(char, char) for char in str(value))


def cell(value):
    if pd.isna(value):
        return "--"
    if isinstance(value, (float, np.floating)):
        return f"{value:.6f}".rstrip("0").rstrip(".")
    return tex_escape(value)


class Writer:
    def __init__(self, folder):
        self.folder = folder
        self.generated = []
        for subdir in ("tables", "figures", "data"):
            (folder / subdir).mkdir(parents=True, exist_ok=True)

    def table(self, name, frame, caption, columns=None, note="", widths=None):
        """CSV retains precision; LaTeX uses publication-oriented column subsets."""
        csv_path = self.folder / "tables" / f"{name}.csv"
        frame.to_csv(csv_path, index=False, encoding="utf-8", float_format="%.15g")
        view = frame.rename(columns=columns)[list(columns.values())] if columns else frame
        align = widths or ("l" * len(view.columns))
        lines = [
            r"% Requires \usepackage{booktabs,longtable}",
            r"\begingroup\small",
            r"\setlength{\tabcolsep}{4pt}",
            r"\begin{longtable}{" + align + "}",
            r"\caption{" + tex_escape(caption) + r"}\label{tab:" + name + r"}\\",
            r"\toprule",
            " & ".join(map(tex_escape, view.columns)) + r" \\",
            r"\midrule\endfirsthead",
            r"\toprule",
            " & ".join(map(tex_escape, view.columns)) + r" \\",
            r"\midrule\endhead",
        ]
        lines.extend(
            " & ".join(cell(v) for v in row) + r" \\"
            for row in view.itertuples(index=False, name=None)
        )
        lines.extend([r"\bottomrule", r"\end{longtable}"])
        if note:
            lines.append(
                r"\noindent\parbox{\linewidth}{\footnotesize " + tex_escape(note) + "}"
            )
        lines.extend([r"\endgroup", ""])
        tex_path = csv_path.with_suffix(".tex")
        tex_path.write_text("\n".join(lines), encoding="utf-8")
        self.generated.extend(
            [str(csv_path.relative_to(self.folder)), str(tex_path.relative_to(self.folder))]
        )

    def data(self, name, frame):
        path = self.folder / "data" / f"{name}.csv"
        frame.to_csv(path, index=False, encoding="utf-8", float_format="%.15g")
        self.generated.append(str(path.relative_to(self.folder)))

    def figure(self, name, fig, dpi=220, pad_inches=.1):
        for extension in ("png", "pdf", "svg"):
            path = self.folder / "figures" / f"{name}.{extension}"
            fig.savefig(path, dpi=dpi, bbox_inches="tight", pad_inches=pad_inches, facecolor="white")
            self.generated.append(str(path.relative_to(self.folder)))
        plt.close(fig)


def dimension(N, T, M, P, rc, sizes=(), ranks=()):
    check(len(sizes) == len(ranks), "Group-size and rank vectors differ")
    return (
        M * N * P
        + (T - 1) * (rc + sum(ranks))
        + M * N * rc
        + sum(M * nj * rj for nj, rj in zip(sizes, ranks))
        - rc**2
        - sum(rj * rj for rj in ranks)
        - rc * sum(ranks)
    )


def build_fit_tables(folder, writer):
    residual_path = locate(folder, "model_residuals_long.csv")
    raw = pd.read_csv(residual_path)
    check(
        set(MODELS).issubset(raw.model.unique()), "All four requested models must be exported"
    )
    residuals = raw[raw.model.isin(MODELS)].copy()
    check(
        np.isfinite(residuals[["observed", "fitted", "residual"]]).all().all(),
        "Nonfinite model values",
    )
    check(
        not residuals.duplicated(["model", "source", "country", "period"]).any(),
        "Duplicate fitted cells",
    )
    close(
        residuals.observed - residuals.fitted,
        residuals.residual,
        "saved residual identity",
        1e-10,
    )
    grouped = residuals[residuals.model.eq("grouped")]
    N, T, M, P = (
        grouped.country.nunique(),
        grouped.period.nunique(),
        grouped.source.nunique(),
        3,
    )
    check(
        (N, T, M) == (45, 120, 2),
        "This package is scoped to 45 economies, 120 months, two sources",
    )
    check(
        set(grouped.period)
        == set(
            int(p.strftime("%Y%m")) for p in pd.date_range("2010-01-01", periods=120, freq="MS")
        ),
        "The sample must include every month from January 2010 to December 2019",
    )
    membership = grouped[["country", "group"]].drop_duplicates()
    check(not membership.country.duplicated().any(), "Each economy must have exactly one group")
    sizes = membership.groupby("group").size().sort_index()
    check(list(sizes.index) == [1, 2], "The main specification requires two displayed groups")
    summary_path = locate(folder, "core_summary.json")
    core = read_json(summary_path)
    spec = core.get("structure_display") or core["structure"]
    ranks = list(map(int, spec["r"]))
    check(
        int(spec["rc"]) == 1 and ranks == [1, 1] and int(spec["K"]) == 2,
        "The paper tables require K=2, rc=1, r=(1,1) specification",
    )
    n, d0 = M * N * T, M * N
    dimensions = {
        "covariates_only": dimension(N, T, M, P, 0),
        "restricted_rc1": dimension(N, T, M, P, 1),
        "common_only_rc2": dimension(N, T, M, P, 2),
        "grouped": dimension(N, T, M, P, 1, sizes.tolist(), ranks),
    }
    close(list(dimensions.values()), [270, 478, 684, 802], "nominal dimensions", 0)
    rows, source_rows = [], []
    reference_observed = grouped.set_index(
        ["source", "country", "period"]
    ).observed.sort_index()
    for model, label in MODELS.items():
        data = residuals[residuals.model.eq(model)]
        check(
            len(data) == n and data.groupby(["source", "country"]).size().eq(T).all(),
            f"Incomplete cells: {model}",
        )
        observed = data.set_index(["source", "country", "period"]).observed.sort_index()
        check(
            observed.index.equals(reference_observed.index),
            f"Model cell correspondence failed: {model}",
        )
        close(
            observed.values,
            reference_observed.values,
            f"Common response values: {model}",
            1e-12,
        )
        sse = float(np.square(data.observed - data.fitted).sum())
        centered = data.observed - data.groupby(["source", "country"])["observed"].transform(
            "mean"
        )
        sst = float(np.square(centered).sum())
        d = dimensions[model]
        k = d + 1
        minus2ll = n * (np.log(2 * np.pi) + 1 + np.log(sse / n))
        rows.append(
            dict(
                model=model,
                label=label,
                n=n,
                d0=d0,
                mean_dimension=d,
                working_likelihood_parameters=k,
                SSE=sse,
                within_SST=sst,
                pooled_within_R2=1 - sse / sst,
                nominal_dimension_adjusted_R2=1 - (sse / (n - d)) / (sst / (n - d0)),
                Gaussian_working_minus2loglik=minus2ll,
                BIC_style_existing_fit=minus2ll + k * np.log(n),
            )
        )
        for source, subset in data.groupby("source"):
            se = float(np.square(subset.observed - subset.fitted).sum())
            st = float(
                np.square(
                    subset.observed - subset.groupby("country")["observed"].transform("mean")
                ).sum()
            )
            source_rows.append(
                dict(
                    model=model,
                    label=label,
                    source=int(source),
                    source_name=SOURCE_NAMES[source],
                    n=len(subset),
                    SSE=se,
                    within_country_TSS=st,
                    within_country_R2=1 - se / st,
                    training_MSE=se / len(subset),
                )
            )
    comparison = pd.DataFrame(rows)
    comparison["delta_BIC_style"] = (
        comparison.BIC_style_existing_fit - comparison.BIC_style_existing_fit.min()
    )
    by_source = pd.DataFrame(source_rows)
    saved_path = locate(folder, "within_country_fit_comparison.csv", required=False)
    if saved_path:
        saved = pd.read_csv(saved_path).set_index(["model", "source"])
        actual = by_source.set_index(["model", "source"])
        for column in ("SSE", "within_country_TSS", "within_country_R2"):
            close(
                actual[column], saved.reindex(actual.index)[column], f"Reconstructed {column}"
            )
    structure = pd.DataFrame(
        [
            dict(
                group=int(g),
                economies=int(size),
                group_rank=ranks[i],
                common_rank=1,
                K=2,
                N=N,
                T=T,
                M=M,
                temporal_paths=1 + sum(ranks),
                mean_dimension=dimensions["grouped"],
            )
            for i, (g, size) in enumerate(sizes.items())
        ]
    )
    fixed = CV.name == "paper_cv"
    writer.table(
        "01_selected_structure",
        structure,
        "Fixed common and group factor structure" if fixed else "Selected common and group factor structure",
        {
            "group": "Group",
            "economies": "Economies",
            "group_rank": "Group rank",
            "common_rank": "Common rank",
        },
        "Two economy folds crossed with five consecutive two-year blocks; 45 economies, 120 months, two sources. Group labels follow ascending group size.",
    )
    writer.table(
        "02_fit_comparison",
        comparison,
        "Four-model within-country fit and nominal-dimension sensitivity",
        {
            "label": "Model",
            "mean_dimension": "d",
            "pooled_within_R2": "Within R2",
            "nominal_dimension_adjusted_R2": "Adjusted R2",
            "BIC_style_existing_fit": "Working BIC",
            "delta_BIC_style": "Delta BIC",
        },
        "Pooled within R2 uses summed SSE and country-source-demeaned SST. Adjusted R2 uses nominal fixed-partition dimensions. Working BIC is descriptive for existing regularized fits; it is not a maximized-likelihood model-selection criterion.",
        widths="p{4.1cm}rrrrr",
    )
    writer.table(
        "03_source_fit",
        by_source,
        "Within-country fit by source",
        {
            "label": "Model",
            "source_name": "Source",
            "within_country_R2": "Within R2",
            "SSE": "SSE",
            "training_MSE": "MSE",
        },
        widths="p{4.0cm}p{3.2cm}rrr",
    )
    return (
        membership,
        comparison,
        [residual_path, summary_path] + ([saved_path] if saved_path else []),
    )


def build_sample_tables(writer, membership):
    audit_path = ROOT / "runs/reader/data_cv_audit.json"
    audit = read_json(audit_path)
    funnel = audit["sample_funnel"]
    stage_keys = [
        ("Raw economies", "raw_N"),
        ("Raw incomplete economies", "raw_incomplete_N"),
        ("Incomplete after official patch", "patched_incomplete_N"),
        ("Complete economies", "complete_N"),
        ("Complete and strictly positive", "complete_positive_N"),
        ("95% source-prefix union", "threshold95_union_N"),
    ]
    writer.table(
        "04_sample_funnel",
        pd.DataFrame([{"stage": label, "economies": funnel[key]} for label, key in stage_keys]),
        "Sample construction",
        {"stage": "Stage", "economies": "Economies"},
        "The Mexico supplement supplies 24 source-months. One complete economy (Lesotho) is excluded for a nonpositive amount. Counts are taken from the new input audit.",
    )
    source_names = {
        "metals_72_83": "Metals",
        "machinery_electrical_84_85": "Machinery/electrical",
        "both_sources": "Both sources",
    }
    missing = pd.DataFrame(audit["missingness"])
    missing["source_name"] = missing.source.map(source_names)
    writer.table(
        "05_missingness",
        missing,
        "Missingness before and after the official data patch",
        {
            "stage": "Stage",
            "source_name": "Source",
            "missing_cells": "Missing cells",
            "missing_cell_pct": "Missing (%)",
            "incomplete_N": "Incomplete economies",
        },
        "Required chapter amounts must all be numeric. Blank chapters are not zero, and partial sums are not complete source amounts.",
        widths="lp{3.2cm}rrp{2.6cm}",
    )
    coverage = pd.DataFrame(audit["coverage"])
    coverage["source_name"] = coverage.source.map(source_names)
    scope_path = ROOT / "data/sample_threshold_scope.json"
    scope = read_json(scope_path)["selection"]["0.95"]
    check(scope["N"] == 45, "95% selection must retain 45 economies")
    for row in coverage.itertuples():
        detail = scope["source_details"][row.source]
        close(
            row.retained45_coverage_complete100_pct,
            100 * detail["union_coverage"],
            "95% coverage audit",
        )
    writer.table(
        "06_coverage",
        coverage,
        "Trade-value coverage of the retained sample",
        {
            "source_name": "Source",
            "minimum_prefix_N": "Prefix N",
            "prefix_coverage_pct": "Prefix (%)",
            "retained45_coverage_complete100_pct": "Union / eligible (%)",
            "retained45_coverage_all_observed155_pct": "Union / observed (%)",
        },
        "The 95% threshold denominator is the source-specific value total in the 100 complete-positive economies, not world trade. The last column uses observed values across all 155 economies, including incomplete records.",
        widths="p{3.1cm}rrp{2.9cm}p{2.9cm}",
    )
    roster_path = ROOT / "data/country_roster.csv"
    roster = pd.read_csv(roster_path, dtype={"reporter_code": str})
    countries = roster[["country_order", "country", "reporter_label", "reporter_code"]].merge(
        membership, on="country", validate="one_to_one"
    )
    check(len(countries) == 45, "Country roster and model membership must match")
    writer.table(
        "07_countries",
        countries.sort_values("country_order"),
        "Retained economies and displayed groups",
        {
            "country_order": "Order",
            "country": "ISO3",
            "reporter_label": "Economy",
            "reporter_code": "Reporter",
            "group": "Group",
        },
        widths="rlp{7cm}rr",
    )
    model_audit = audit["model_input_audit"]
    for flag in (
        "original_log_equals_log_amount",
        "full_response_equals_first12_log_center",
        "covariate_realGDP_relative2010_log",
        "covariate_REER_relative201001_log",
        "full_X_country_mean_sampleSD_standardization",
    ):
        check(model_audit[flag], f"Variable-transformation audit failed: {flag}")
    variables = pd.DataFrame(
        [
            {
                "variable": "Response, source 1",
                "definition": "Natural log of nominal USD imports from World: HS72-83, excluding reserved HS77.",
                "transformation": "Subtract the country-source mean log amount over January-December 2010 for the full-data fit.",
            },
            {
                "variable": "Response, source 2",
                "definition": "Natural log of nominal USD imports from World: HS84+85.",
                "transformation": "The same first-year centering; all 120 original months remain in the model.",
            },
            {
                "variable": "Real GDP",
                "definition": "Log real GDP relative to 2010.",
                "transformation": "Full-data X is standardized within economy using the time mean and sample standard deviation.",
            },
            {
                "variable": "REER",
                "definition": "Log real effective exchange-rate index relative to January 2010.",
                "transformation": "The same within-economy time standardization; an intercept is also included.",
            },
        ]
    )
    writer.table(
        "08_model_variables",
        variables,
        "Response and covariate definitions",
        {
            "variable": "Variable",
            "definition": "Definition",
            "transformation": "Transformation",
        },
        "These are full-data definitions verified by the model-input audit. Held-out prediction uses training-only preprocessing; the held-out scatter subtracts the recorded training offset from both coordinates. No local seasonal adjustment or deflation is applied to import amounts.",
        widths="p{2.3cm}p{5.4cm}p{6cm}",
    )
    return [audit_path, scope_path, roster_path]


def build_paper_tables(writer, membership, comparison):
    """Compact manuscript fragment with the requested existing cross-reference labels."""
    sizes = membership.groupby("group").size().sort_index()
    short_names = {
        "covariates_only": "Cov. only",
        "restricted_rc1": "Cov. + 1 CF",
        "common_only_rc2": "Cov. + 2 CF",
        "grouped": "Full model",
    }
    lines = [
        r"% Requires \usepackage{booktabs,caption}",
        r"% Insert at text width, or inside a table* in a two-column manuscript.",
        r"\noindent",
        r"\begin{minipage}[t]{0.34\linewidth}",
        r"\vspace{0pt}\centering\small",
        r"\captionof{table}{Fixed factor dimensions}" if CV.name == "paper_cv" else r"\captionof{table}{Selected factor dimensions}",
        r"\label{tab:model_dimensions}",
        r"\begin{tabular}{lrr}",
        r"\toprule",
        r"Group & $N_j$ & $r_j$ \\",
        r"\midrule",
    ]
    lines.extend(f"G{group} & {size} & 1 " + r"\\" for group, size in sizes.items())
    lines.extend(
        [
            r"\bottomrule",
            r"\end{tabular}",
            r"\par\smallskip\footnotesize Common rank $r_c=1$; $K=2$.",
            r"\end{minipage}\hfill",
            r"\begin{minipage}[t]{0.64\linewidth}",
            r"\vspace{0pt}\centering\small",
            r"\captionof{table}{Adjusted within-country fit}",
            r"\label{tab:variance_decomposition}",
            r"\begin{tabular}{lrr}",
            r"\toprule",
            r"Model & $R^2_{\mathrm{adj,within}}$ & Working BIC \\",
            r"\midrule",
        ]
    )
    for row in comparison.itertuples():
        lines.append(
            f"{short_names[row.model]} & {row.nominal_dimension_adjusted_R2:.4f} & {row.BIC_style_existing_fit:.2f} "
            + r"\\"
        )
    lines.extend(
        [
            r"\bottomrule",
            r"\end{tabular}",
            r"\par\smallskip\footnotesize Nominal dimensions: $270,478,684,802$. Working BIC is descriptive for the existing fits.",
            r"\end{minipage}",
            "",
        ]
    )
    path = writer.folder / "tables/paper_main_tables.tex"
    path.write_text("\n".join(lines), encoding="utf-8")
    writer.generated.append(str(path.relative_to(writer.folder)))


def standardize(values):
    values = np.asarray(values, dtype=float)
    check(
        np.isfinite(values).all() and np.std(values, ddof=1) > 0,
        "Series must be complete and nonconstant",
    )
    return (values - values.mean()) / values.std(ddof=1)


def build_factor_outputs(folder, writer, appendices):
    factors_path = locate(folder, "factors_raw.csv")
    orientation_path = locate(folder, "factor_loading_orientation.json")
    factors = pd.read_csv(factors_path).sort_values("period")
    orientation = read_json(orientation_path)
    data = factors[["period", "common_grouped"]].copy()
    sign = int(orientation["common_grouped"]["sign"])
    check(sign in (-1, 1), "Common factor orientation must be +1 or -1")
    data["common_grouped"] *= sign
    used = [factors_path, orientation_path]
    for filename in ("cpb_selected.csv", "prices_fx_selected.csv"):
        path = ROOT / "data/external" / filename
        external = pd.read_csv(path)
        wanted = [c for c in BENCHMARKS if c in external.columns]
        data = data.merge(
            external[["period"] + wanted], on="period", how="left", validate="one_to_one"
        )
        used.append(path)
    check(
        len(data) == 120 and not data.period.duplicated().any(),
        "Factor/reference alignment must retain all 120 months",
    )
    check(
        np.isfinite(data[["common_grouped"] + list(BENCHMARKS)]).all().all(),
        "Missing matched external observations",
    )
    dates = pd.to_datetime(data.period.astype(str), format="%Y%m")
    month = dates.dt.month
    design = np.column_stack(
        [
            np.ones(len(data)),
            np.arange(len(data)),
            pd.get_dummies(month, drop_first=True, dtype=float),
        ]
    )
    check(
        np.linalg.matrix_rank(design) == 13,
        "Controls must span intercept, linear trend and eleven month dummies",
    )
    controlled = {}
    for name in ["common_grouped"] + list(BENCHMARKS):
        values = data[name].to_numpy()
        controlled[name] = values - design @ np.linalg.lstsq(design, values, rcond=None)[0]
        close(
            design.T @ controlled[name],
            np.zeros(13),
            f"OLS residual orthogonality: {name}",
            1e-6,
        )
    rows = []
    for name, label in BENCHMARKS.items():
        rows.append(
            dict(
                benchmark=name,
                label=label,
                n_months=len(data),
                level_correlation=float(data.common_grouped.corr(data[name])),
                trend_month_residual_correlation=float(
                    np.corrcoef(controlled["common_grouped"], controlled[name])[0, 1]
                ),
                first_difference_correlation=float(
                    np.corrcoef(np.diff(data.common_grouped), np.diff(data[name]))[0, 1]
                ),
                first_difference_pairs=len(data) - 1,
            )
        )
    correlations = pd.DataFrame(rows)
    matched_path = locate(folder, "all_matched_oriented_series.csv", required=False)
    if matched_path:
        matched = pd.read_csv(matched_path).set_index("period").reindex(data.period)
        for name in ["common_grouped"] + list(BENCHMARKS):
            close(
                data[name].values,
                matched[name].values,
                f"Matched series: {name}",
                1e-10,
            )
        used.append(matched_path)
    writer.table(
        "09_common_factor_correlations",
        correlations,
        "Common factor and external price references",
        {
            "label": "External reference",
            "n_months": "Months",
            "level_correlation": "Levels",
            "trend_month_residual_correlation": "Trend + month residuals",
        },
        "Signed contemporaneous Pearson correlations; no lag search. Residualize both series separately on an intercept, linear trend and eleven month dummies. Factor sign follows the positive mean assigned loading rule. These are descriptive associations, not causal estimates.",
        widths="p{6cm}rrr",
    )
    writer.table(
        "A01_first_difference_correlations",
        correlations,
        "Appendix: first-difference correlations",
        {
            "label": "External reference",
            "first_difference_pairs": "Pairs",
            "first_difference_correlation": "Correlation",
        },
        "First differences are calculated across adjacent months within the full January 2010-December 2019 series.",
        widths="p{8cm}rr",
    )
    plotdata = pd.DataFrame({"period": data.period, "date": dates.dt.strftime("%Y-%m-%d")})
    for name in controlled:
        plotdata[f"{name}_level"] = data[name].values
        plotdata[f"{name}_residual"] = controlled[name]
        plotdata[f"{name}_residual_z"] = standardize(controlled[name])
    writer.data("common_factor_external_plot_data", plotdata)
    fig, axes = plt.subplots(1, 2, figsize=(12.8, 4.5), sharey=True, layout="constrained")
    for ax, (name, label), correlation in zip(
        axes, BENCHMARKS.items(), correlations.trend_month_residual_correlation
    ):
        ax.plot(
            dates,
            standardize(controlled["common_grouped"]),
            color="#267ba6",
            lw=1.6,
            label="Estimated common factor",
        )
        ax.plot(
            dates,
            standardize(controlled[name]),
            color="#d46e36",
            lw=1.5,
            alpha=0.9,
            label="External reference",
        )
        ax.set_title(f"{label}\nr = {correlation:.3f}", fontsize=11)
        ax.set_ylabel("Standard deviations")
        ax.xaxis.set_major_locator(mdates.YearLocator(2))
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
        ax.set_xlim(dates.iloc[0], dates.iloc[-1])
        ax.grid(alpha=0.18)
        ax.legend(frameon=False, fontsize=9, loc="lower left")
    fig.suptitle("Common factor and external prices", fontsize=15)
    fig.supxlabel(
        "2010-2019 | Each series residualized on intercept, linear trend and month indicators",
        fontsize=10,
    )
    writer.figure("common_factor_external_controls", fig)
    if appendices:
        fig, axes = plt.subplots(1, 2, figsize=(12.8, 4.5), layout="constrained")
        for ax, (name, label) in zip(axes, BENCHMARKS.items()):
            ax.plot(
                dates,
                standardize(data.common_grouped),
                label="Estimated common factor",
                color="#267ba6",
            )
            ax.plot(dates, standardize(data[name]), label="External reference", color="#d46e36")
            ax.set(title=label, ylabel="Standard deviations")
            ax.grid(alpha=0.18)
            ax.legend(frameon=False, fontsize=9)
        fig.suptitle("Appendix: common factor and external prices in levels")
        writer.figure("appendix_common_factor_levels", fig)
    return correlations, used


def build_profiles(folder, writer, membership):
    path = locate(folder, "external_profiles_country.csv", required=False)
    if path is None:
        path = ROOT / "runs/reader/analysis/external_profiles_country.csv"
    profiles = pd.read_csv(path).drop(columns=["group", "name_zh"], errors="ignore")
    profiles = profiles.merge(membership, on="country", validate="one_to_one")
    check(len(profiles) == 45, "Profiles must cover all model economies")
    rows = []
    labels = {
        "europe": "Europe (%)",
        "g20_2010_2019": "G20 economy (%)",
        "trade_openness": "Trade / GDP (%)",
        "manufacturing": "Manufacturing / GDP (%)",
        "ores_metals_exports": "Ores and metals / merchandise exports (%)",
    }
    for group, data in profiles.groupby("group"):
        for indicator, label in labels.items():
            binary = indicator in ("europe", "g20_2010_2019")
            col = indicator if binary else f"{indicator}_mean_2010_2019"
            values = data[col].dropna()
            rows.append(
                dict(
                    group=int(group),
                    indicator=indicator,
                    label=label,
                    mean=float(values.mean() * (100 if binary else 1)),
                    median=float(values.median()) if not binary else np.nan,
                    n_countries=len(values),
                    n_total_countries=len(data),
                    count_flag=int(values.sum()) if binary else np.nan,
                )
            )
    summary = pd.DataFrame(rows)
    writer.table(
        "10_group_external_profiles",
        summary,
        "Descriptive external profiles of the two groups",
        {
            "group": "Group",
            "label": "Indicator",
            "mean": "Mean",
            "median": "Median",
            "n_countries": "Observed N",
            "n_total_countries": "Group N",
        },
        "Country indicators are averaged over available 2010-2019 years before equal-weight averaging across economies. Missing countries are excluded separately per indicator. Europe denotes geography, not EU membership; G20 uses the 2010-2019 definition. Profiles are descriptive and do not determine the fitted groups.",
        widths="rp{6cm}rrrr",
    )
    writer.data("external_profiles_country", profiles)
    return [path]


def build_heldout(writer):
    """Use identical held-out cells and the same training offset on both axes."""
    ranking_path = CV / "joint/cv_ranking.csv"
    ranking = pd.read_csv(ranking_path)
    winner = ranking.sort_values("cv").iloc[0]
    check(int(winner.id) == 1, "The paper figure requires candidate 1")
    path = CV / "joint/selected_validation_predictions.csv"
    data = pd.read_csv(path).rename(
        columns={
            "observed_log": "truth",
            "prediction_log": "prediction_original",
            "training_offset": "offset",
        }
    )
    check(
        len(data) == 10800 and not data.duplicated(["source", "country", "month"]).any(),
        "Held-out cell correspondence failed",
    )
    check(
        data.groupby(["source", "country"]).size().eq(120).all(), "Held-out grid is incomplete"
    )
    close(
        data.prediction_transformed,
        data.prediction_original - data.offset,
        "Held-out prediction-offset identity",
        1e-10,
    )
    check(ranking.metric.eq("SMSE").all(), "Expected SMSE scores")
    # Check each denominator independently from the raw log imports.
    for _, block in data.groupby(["source", "country"]):
        for fold, held in block.groupby("mask_id"):
            train = block.loc[block.mask_id.ne(fold), "truth"]
            check(len(train) == 96 and len(held) == 24, "Unexpected training window")
            close(held.training_variance, train.var(ddof=1), "Training variance", 1e-11)
    err = data.prediction_original - data.truth
    close(data.standardized_squared_error, err**2 / data.training_variance,
          "Standardized errors", 1e-8)
    smse = data.groupby("source").standardized_squared_error.mean()
    close(smse.loc[[1, 2]], [winner.smse_metals, winner.smse_machinery], "Source SMSE")
    close(smse.mean(), winner.cv, "Equal-weight SMSE")
    if CV.name != "paper_cv":
        top = ranking.nsmallest(5, "cv").copy()
        top["r_label"] = top.r_label.map(
            lambda r: "--" if str(r) == "0" else "(" + str(r).replace("-", ",") + ")"
        )
        writer.table(
            "blocked_cv_top5", top, "Top five specifications under blocked cross-validation",
            {"rank": "Rank", "K": "K", "rc": "Common", "r_label": "Group ranks",
             "smse_metals": "Metals", "smse_machinery": "Machinery", "cv": "SMSE"},
            "The SMSE averages the two source-specific scores.", widths="rrrcrrr",
        )
    rows = [dict(source=i, label=name, n=int(data.source.eq(i).sum()),
                 heldout_SMSE=smse.loc[i], within_01=err[data.source.eq(i)].abs().le(.1).mean())
            for i, name in SOURCE_NAMES.items()]
    writer.table(
        "11_heldout_prediction", pd.DataFrame(rows), "Held-out prediction errors",
        {"label": "Source", "n": "Held-out cells", "heldout_SMSE": "SMSE",
         "within_01": "Share within 0.1"},
        "Shares refer to absolute errors within 0.1 log units.",
    )
    with matplotlib.rc_context({
        "font.family": "STIXGeneral", "font.size": 11, "mathtext.fontset": "stix",
        "axes.edgecolor": "#39404c", "axes.labelcolor": "#18202d",
        "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .75,
        "xtick.color": "#283039", "ytick.color": "#283039", "axes.axisbelow": True,
        "axes.unicode_minus": True,
    }):
        fig, axes = plt.subplots(1, 2, figsize=(9.4, 4.88))
        fig.subplots_adjust(left=.073, right=.992, bottom=.120, top=.917, wspace=.21)
        titles = ["(a) Metals and metal products", "(b) Machinery and electrical products"]
        for i, ax in enumerate(axes, 1):
            part = data[data.source == i]
            x, y = part.observed_transformed, part.prediction_transformed
            lo, hi = min(-1.82, x.min(), y.min()), max(2.32, x.max(), y.max())
            ticks = np.arange(np.ceil(lo * 2) / 2, hi, .5)
            ax.set(xlim=(lo, hi), ylim=(lo, hi), xticks=ticks, yticks=ticks)
            ax.set_aspect("equal", adjustable="box")
            ax.grid(color="#e1e6eb", lw=.5)
            ax.tick_params(length=2.5, width=.6, labelsize=10.6, pad=3)
            ax.scatter(x, y, s=5.6, c="#17699c", alpha=.34, linewidths=0)
            ax.plot([lo, hi], [lo, hi], lw=1.25, color="#d65d18", ls=(0, (4, 2.8)))
            ax.set_title(titles[i-1], fontsize=13, pad=8)
            ax.text(.04, .955, f"SMSE = {smse.loc[i]:.6f}", ha="left", va="top",
                    transform=ax.transAxes, fontsize=11.4, color="#253748")
            ax.set_xlabel("Observed log imports (centered)", fontsize=12.1, labelpad=4)
            ax.set_ylabel("Predicted log imports (centered)", fontsize=12.1, labelpad=4)
        writer.figure("blocked_cv_predictions_panels", fig, dpi=480, pad_inches=.045)
    return [ranking_path, path]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input-dir",
        default="runs/reader/analysis",
        help="Analysis directory, absolute or relative to package root; flat or data/results layout",
    )
    parser.add_argument(
        "--output-dir",
        help="Destination, absolute or relative to package root; default output/",
    )
    parser.add_argument(
        "--appendix-figures",
        action="store_true",
        help="Also create the optional price-level comparison figure",
    )
    args = parser.parse_args()
    folder = root_path(args.input_dir)
    out = (
        root_path(args.output_dir)
        if args.output_dir
        else ROOT / "output"
    )
    check(
        out != folder and not folder.is_relative_to(out),
        "Output directory must not contain or equal the analysis-input directory",
    )
    previous = out / "build_audit.json"
    if previous.is_file():
        previous_mode = read_json(previous).get("mode")
        mode = "fresh-analysis-exports"
        check(
            previous_mode == mode,
            "Use a separate --output-dir for fresh versus archived results to avoid mixed artifacts",
        )
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "pdf.fonttype": 42,
            "svg.fonttype": "path",
        }
    )
    writer = Writer(out)
    membership, comparison, used = build_fit_tables(folder, writer)
    build_paper_tables(writer, membership, comparison)
    used.extend(build_sample_tables(writer, membership))
    correlations, paths = build_factor_outputs(folder, writer, args.appendix_figures)
    used.extend(paths)
    used.extend(build_profiles(folder, writer, membership))
    used.extend(build_heldout(writer))
    audit = {
        "status": "passed",
        "mode": "fresh-analysis-exports",
        "input_dir": str(folder),
        "output_dir": str(out),
        "models": list(MODELS),
        "n_economies": 45,
        "n_months": 120,
        "n_sources": 2,
        "n_model_cells": 10800,
        "mean_dimensions": dict(zip(comparison.model, comparison.mean_dimension.astype(int))),
        "correlations": correlations.to_dict("records"),
        "heldout_artifacts_generated": True,
        "checks": [
            "Residual identity, complete cell grid, identical responses across four models",
            "SSE/SST reconstructed; optional saved fit statistics agree",
            "Nominal dimensions 270, 478, 684, 802",
            "120-month external merge, orientation and OLS residual orthogonality",
            "Matched series checked against fresh exports and merged provider data",
            "Profile means reaggregated from country observations and current memberships",
        ],
        "inputs": [],
        "generated": writer.generated,
    }
    for path in sorted(set(used)):
        name = str(path.relative_to(ROOT)) if path.is_relative_to(ROOT) else str(path)
        audit["inputs"].append(
            {"path": name, "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
        )
    (out / "build_audit.json").write_text(
        json.dumps(audit, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    print(
        comparison[
            [
                "label",
                "mean_dimension",
                "pooled_within_R2",
                "nominal_dimension_adjusted_R2",
                "BIC_style_existing_fit",
            ]
        ].to_string(index=False)
    )
    print(
        correlations[
            ["label", "level_correlation", "trend_month_residual_correlation"]
        ].to_string(index=False)
    )
    print(f"Validated and wrote {len(writer.generated)} artifacts to {out}")


if __name__ == "__main__":
    main()
