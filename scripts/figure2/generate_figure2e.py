#!/usr/bin/env python3
"""Generate the two summary-data Figure 2E presentations.

The input workbook contains precomputed mean OD600 curves and pointwise SD,
not individual wells.  This script never reconstructs replicates or subtracts
background a second time.
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from openpyxl import load_workbook


PROTEINS = ("LigA", "DnaN", "YdhQ")
COLORS = {"pStr": "#747B83", "pGp10": "#C56B37"}
CONDITIONS = (
    ("pStr + Ara", "pStr", False, "Ara"),
    ("pStr + Ara + IPTG", "pStr", True, "IPTG+Ara"),
    ("pGp10 + Ara", "pGp10", False, "Ara"),
    ("pGp10 + Ara + IPTG", "pGp10", True, "IPTG+Ara"),
)
FULL_CONDITIONS = (
    ("pStr + Gln", "pStr", False, "Gln"),
    ("pStr + Ara", "pStr", False, "Ara"),
    ("pStr + IPTG", "pStr", True, "IPTG"),
    ("pStr + Ara + IPTG", "pStr", True, "IPTG+Ara"),
    ("pGp10 + Gln", "pGp10", False, "Gln"),
    ("pGp10 + Ara", "pGp10", False, "Ara"),
    ("pGp10 + IPTG", "pGp10", True, "IPTG"),
    ("pGp10 + Ara + IPTG", "pGp10", True, "IPTG+Ara"),
)


def configure_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "Arial",
            "font.sans-serif": ["Arial", "DejaVu Sans"],
            "font.size": 8.5,
            "axes.labelsize": 9,
            "xtick.labelsize": 8,
            "ytick.labelsize": 8,
            "axes.linewidth": 0.8,
            "xtick.major.width": 0.7,
            "ytick.major.width": 0.7,
            "xtick.major.size": 3,
            "ytick.major.size": 3,
            "axes.facecolor": "white",
            "figure.facecolor": "white",
            "savefig.facecolor": "white",
            "svg.fonttype": "none",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def expected_label(protein: str, background: str, suffix: str) -> str:
    return f"{protein}{background}+{suffix}"


def read_summary_workbook(path: Path):
    wb = load_workbook(path, data_only=True, read_only=True)
    if not wb.worksheets:
        raise ValueError("Workbook contains no worksheets.")
    ws = wb.worksheets[0]
    if ws.title != "Лист1":
        raise ValueError(f"Expected worksheet 'Лист1', found {ws.title!r}.")
    if ws.cell(1, 1).value != "Average OD600" or ws.cell(29, 1).value != "STD":
        raise ValueError("Workbook does not have the expected Average OD600/STD headers.")
    if ws.cell(55, 1).value != "time, min":
        raise ValueError("Workbook does not have the expected time row at row 55.")

    times_min = np.asarray([ws.cell(55, c).value for c in range(2, 47)], dtype=float)
    if len(times_min) != 45 or np.isnan(times_min).any():
        raise ValueError("Expected 45 numeric time points.")

    row_records = []
    for mean_row in range(2, 26):
        sd_row = mean_row + 28
        mean_label = ws.cell(mean_row, 1).value
        sd_label = ws.cell(sd_row, 1).value
        if mean_label != sd_label:
            raise ValueError(f"Mean/SD label mismatch at rows {mean_row}/{sd_row}: {mean_label!r} vs {sd_label!r}")
        mean = np.asarray([ws.cell(mean_row, c).value for c in range(2, 47)], dtype=float)
        sd = np.asarray([ws.cell(sd_row, c).value for c in range(2, 47)], dtype=float)
        if len(mean) != 45 or len(sd) != 45 or np.isnan(mean).any() or np.isnan(sd).any():
            raise ValueError(f"Missing or nonnumeric values in rows {mean_row}/{sd_row}.")
        if np.any(sd < 0):
            raise ValueError(f"Negative SD value in row {sd_row}.")
        row_records.append({"mean_row": mean_row, "sd_row": sd_row, "label": mean_label, "mean": mean, "sd": sd})
    return times_min, row_records, ws.title


def label_to_metadata(label: str):
    for protein in PROTEINS:
        for background in ("pStr", "pGp10"):
            prefix = f"{protein}{background}+"
            if label.startswith(prefix):
                suffix = label[len(prefix):]
                if suffix == "Gln":
                    return protein, background, False, "Gln", "pStr + Gln" if background == "pStr" else "pGp10 + Gln"
                if suffix == "Ara":
                    return protein, background, False, "Ara", "pStr + Ara" if background == "pStr" else "pGp10 + Ara"
                if suffix == "IPTG":
                    return protein, background, True, "IPTG", "pStr + IPTG" if background == "pStr" else "pGp10 + IPTG"
                if suffix == "IPTG+Ara":
                    return protein, background, True, "IPTG+Ara", "pStr + Ara + IPTG" if background == "pStr" else "pGp10 + Ara + IPTG"
    raise ValueError(f"Unrecognized experimental condition label: {label!r}")


def make_processed(times_min, row_records) -> pd.DataFrame:
    records = []
    for rec in row_records:
        protein, background, iptg, supplement, condition = label_to_metadata(rec["label"])
        for i, (tmin, mean, sd) in enumerate(zip(times_min, rec["mean"], rec["sd"]), start=1):
            records.append(
                {
                    "protein": protein,
                    "original_label": rec["label"],
                    "condition": condition,
                    "background": background,
                    "iptg": "with IPTG" if iptg else "without IPTG",
                    "supplement": supplement,
                    "mean_row": rec["mean_row"],
                    "sd_row": rec["sd_row"],
                    "time_index": i,
                    "time_min": float(tmin),
                    "time_h": float(tmin) / 60.0,
                    "mean_od600": float(mean),
                    "sd_od600": float(sd),
                    "negative_mean": bool(mean < 0),
                    "data_type": "precomputed summary curve; no replicate-level observations",
                }
            )
    return pd.DataFrame(records)


def validate_source(times_min, row_records, processed) -> list[str]:
    if len(row_records) != 24:
        raise ValueError(f"Expected 24 mean/SD curve pairs, found {len(row_records)}.")
    if times_min[0] != 0 or times_min[-1] != 440:
        raise ValueError(f"Expected time range 0–440 min, found {times_min[0]}–{times_min[-1]} min.")
    if len(times_min) != 45 or len(set(times_min)) != 45:
        raise ValueError("Time axis must contain 45 unique measured points.")
    expected = {expected_label(p, b, s) for p in PROTEINS for b in ("pStr", "pGp10") for s in ("Gln", "Ara", "IPTG", "IPTG+Ara")}
    actual = {r["label"] for r in row_records}
    if actual != expected:
        raise ValueError(f"Condition label set does not match the expected 24 labels. Missing: {sorted(expected-actual)}; extra: {sorted(actual-expected)}")
    checks = [
        ("LigA/pGp10/Ara B7", processed.loc[(processed.mean_row == 7) & (processed.time_index == 1), "mean_od600"].iloc[0], 0.0052),
        ("LigA/pGp10/Ara AT7", processed.loc[(processed.mean_row == 7) & (processed.time_index == 45), "mean_od600"].iloc[0], 0.4279667),
        ("LigA/pGp10/IPTG+Ara B9", processed.loc[(processed.mean_row == 9) & (processed.time_index == 1), "mean_od600"].iloc[0], 0.0108667),
        ("LigA/pGp10/IPTG+Ara AT9", processed.loc[(processed.mean_row == 9) & (processed.time_index == 45), "mean_od600"].iloc[0], 0.4528),
        ("DnaN/pGp10/IPTG+Ara B17", processed.loc[(processed.mean_row == 17) & (processed.time_index == 1), "mean_od600"].iloc[0], -0.0014),
        ("DnaN/pGp10/IPTG+Ara AT17", processed.loc[(processed.mean_row == 17) & (processed.time_index == 45), "mean_od600"].iloc[0], 0.4871667),
        ("YdhQ/pGp10/IPTG+Ara B25", processed.loc[(processed.mean_row == 25) & (processed.time_index == 1), "mean_od600"].iloc[0], 0.0049667),
        ("YdhQ/pGp10/IPTG+Ara AT25", processed.loc[(processed.mean_row == 25) & (processed.time_index == 45), "mean_od600"].iloc[0], 0.1841667),
    ]
    for name, value, expected_value in checks:
        if not np.isclose(value, expected_value, atol=2e-5):
            raise ValueError(f"Source validation failed for {name}: got {value}, expected approximately {expected_value}.")
    sd_counts = processed.groupby(["protein", "original_label"])["sd_od600"].count()
    if len(sd_counts) != 24 or not (sd_counts == 45).all():
        raise ValueError("Every one of the 24 curves must have 45 numeric SD values.")
    negative_count = int(processed["negative_mean"].sum())
    return [
        "PASS: input contains 24 mean curves and 24 corresponding SD curves.",
        "PASS: every curve contains 45 mean points and 45 numeric SD points; time range is 0–440 min.",
        "PASS: mean and SD labels match for all 24 curves; SD values are nonnegative.",
        "PASS: LigA, DnaN, and YdhQ labels and rows remain separated.",
        "PASS: supplied source-value checks passed.",
        f"WARNING: {negative_count} early mean OD600 values are negative; they were retained unchanged.",
        "INFO: workbook contains summary curves only; no replicate observations were fabricated.",
        "INFO: Gln labels were retained as Gln; they were not relabeled as glucose without confirmation.",
    ]


def trapezoid(x, y):
    if hasattr(np, "trapezoid"):
        return float(np.trapezoid(y, x))
    return float(np.sum((x[1:] - x[:-1]) * (y[1:] + y[:-1]) / 2.0))


def calculate_auc(processed: pd.DataFrame) -> pd.DataFrame:
    final_conditions = {x[0]: x for x in CONDITIONS}
    rows = []
    for protein in PROTEINS:
        for condition, background, iptg, _supplement in CONDITIONS:
            sub = processed[(processed.protein == protein) & (processed.condition == condition)].sort_values("time_h")
            if len(sub) != 45:
                raise ValueError(f"Expected 45 points for {protein}/{condition}, found {len(sub)}.")
            rows.append(
                {
                    "protein": protein,
                    "condition": condition,
                    "background": background,
                    "iptg": "with IPTG" if iptg else "without IPTG",
                    "original_label": sub.original_label.iloc[0],
                    "mean_row": int(sub.mean_row.iloc[0]),
                    "sd_row": int(sub.sd_row.iloc[0]),
                    "time_start_h": float(sub.time_h.iloc[0]),
                    "time_end_h": float(sub.time_h.iloc[-1]),
                    "n_timepoints": 45,
                    "auc_od600_h": trapezoid(sub.time_h.to_numpy(), sub.mean_od600.to_numpy()),
                    "data_type": "integral of precomputed mean curve; no AUC SD calculated",
                }
            )
    return pd.DataFrame(rows)


def calculate_delta_delta(auc: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for protein in PROTEINS:
        sub = auc[auc.protein == protein].set_index("condition")
        gp10 = float(sub.loc["pGp10 + Ara + IPTG", "auc_od600_h"] - sub.loc["pGp10 + Ara", "auc_od600_h"])
        pstr = float(sub.loc["pStr + Ara + IPTG", "auc_od600_h"] - sub.loc["pStr + Ara", "auc_od600_h"])
        rows.append(
            {
                "protein": protein,
                "auc_gp10_ara_od600_h": float(sub.loc["pGp10 + Ara", "auc_od600_h"]),
                "auc_gp10_ara_iptg_od600_h": float(sub.loc["pGp10 + Ara + IPTG", "auc_od600_h"]),
                "delta_auc_gp10_od600_h": gp10,
                "auc_pstr_ara_od600_h": float(sub.loc["pStr + Ara", "auc_od600_h"]),
                "auc_pstr_ara_iptg_od600_h": float(sub.loc["pStr + Ara + IPTG", "auc_od600_h"]),
                "delta_auc_pstr_od600_h": pstr,
                "delta_delta_auc_od600_h": gp10 - pstr,
                "interpretation_note": "Descriptive comparison of summary curves; not proof of a direct molecular interaction.",
            }
        )
    return pd.DataFrame(rows)


def linestyle_for(supplement: str, iptg: bool) -> str:
    if supplement == "Gln":
        return ":"
    if supplement == "Ara" and not iptg:
        return "--"
    if supplement == "IPTG":
        return "-"
    return "-."


def common_curve_limits(processed: pd.DataFrame):
    low = float((processed.mean_od600 - processed.sd_od600).min())
    high = float((processed.mean_od600 + processed.sd_od600).max())
    span = max(high - low, 0.1)
    return low - 0.04 * span, high + 0.05 * span


def save_figure(fig, base: Path, exports):
    for fmt in exports:
        fig.savefig(base.with_suffix("." + fmt), dpi=600 if fmt == "png" else None, bbox_inches="tight", pad_inches=0.04)
    plt.close(fig)


def kinetics_panel(processed, protein, y_limits, show_axis_labels=False, show_panel_label=False, panel_label=None, full=False):
    fig, ax = plt.subplots(figsize=(2.35, 2.25) if not full else (3.0, 2.35), constrained_layout=True)
    sub = processed[processed.protein == protein]
    condition_list = FULL_CONDITIONS if full else CONDITIONS
    for condition, background, iptg, supplement in condition_list:
        s = sub[sub.condition == condition].sort_values("time_h")
        x = s.time_h.to_numpy()
        y = s.mean_od600.to_numpy()
        sd = s.sd_od600.to_numpy()
        color = COLORS[background]
        # Version 1 follows the supplied legend exactly: dashed = without IPTG,
        # solid = with IPTG.  The supplementary eight-condition figure keeps
        # its more detailed line coding below.
        ls = ("-" if iptg else "--") if not full else linestyle_for(supplement, iptg)
        ax.plot(x, y, color=color, linestyle=ls, linewidth=1.25)
        ax.fill_between(x, y - sd, y + sd, color=color, alpha=0.15, linewidth=0)
    ax.set_xlim(float(processed.time_h.min()), float(processed.time_h.max()))
    ax.set_ylim(*y_limits)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(direction="out")
    if show_axis_labels:
        ax.set_xlabel("Time (h)")
        ax.set_ylabel("OD600")
    if show_panel_label and panel_label:
        ax.text(0, 1.03, panel_label, transform=ax.transAxes, fontweight="bold", va="bottom")
    return fig


def kinetics_combined(processed, y_limits, args):
    fig, axes = plt.subplots(1, 3, figsize=(7.0, 2.45), sharex=True, sharey=True, constrained_layout=True)
    for ax, protein in zip(axes, PROTEINS):
        sub = processed[processed.protein == protein]
        for condition, background, iptg, supplement in CONDITIONS:
            s = sub[sub.condition == condition].sort_values("time_h")
            x, y, sd = s.time_h.to_numpy(), s.mean_od600.to_numpy(), s.sd_od600.to_numpy()
            ax.plot(x, y, color=COLORS[background], linestyle=("-" if iptg else "--"), linewidth=1.2)
            ax.fill_between(x, y - sd, y + sd, color=COLORS[background], alpha=0.15, linewidth=0)
        if args.show_panel_label:
            ax.set_title(protein, fontsize=9, pad=4)
        ax.set_ylim(*y_limits)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.tick_params(direction="out")
        if args.show_axis_labels:
            ax.set_xlabel("Time (h)")
    if args.show_axis_labels:
        axes[0].set_ylabel("OD600")
    if args.show_legend:
        fig.legend(handles=kinetics_handles(), frameon=False, ncol=4, loc="lower center", bbox_to_anchor=(0.5, -0.08), fontsize=7)
    return fig


def kinetics_handles():
    return [
        Line2D([0], [0], color=COLORS["pStr"], ls="--", lw=1.5, label="pStr + Ara"),
        Line2D([0], [0], color=COLORS["pStr"], ls="-", lw=1.5, label="pStr + Ara + IPTG"),
        Line2D([0], [0], color=COLORS["pGp10"], ls="--", lw=1.5, label="pGp10 + Ara"),
        Line2D([0], [0], color=COLORS["pGp10"], ls="-", lw=1.5, label="pGp10 + Ara + IPTG"),
    ]


def auc_panel(auc, protein, y_limits, show_axis_labels=False, show_panel_label=False):
    fig, ax = plt.subplots(figsize=(2.35, 2.25), constrained_layout=True)
    sub = auc[auc.protein == protein]
    for i, (condition, background, iptg, _supplement) in enumerate(CONDITIONS):
        row = sub[sub.condition == condition].iloc[0]
        ax.scatter(i, row.auc_od600_h, s=34, color=COLORS[background], marker="s" if iptg else "o", zorder=2)
    ax.set_xticks(range(4), ["pStr\nAra", "pStr\nAra + IPTG", "pGp10\nAra", "pGp10\nAra + IPTG"], fontsize=7)
    ax.set_ylim(*y_limits)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(direction="out")
    if show_axis_labels:
        ax.set_ylabel("AUC (OD600 × h)")
    if show_panel_label:
        ax.set_title(protein, fontsize=9, pad=4)
    return fig


def auc_combined(auc, y_limits, args):
    fig, axes = plt.subplots(1, 3, figsize=(7.0, 2.45), sharey=True, constrained_layout=True)
    for ax, protein in zip(axes, PROTEINS):
        sub = auc[auc.protein == protein]
        for i, (condition, background, iptg, _supplement) in enumerate(CONDITIONS):
            row = sub[sub.condition == condition].iloc[0]
            ax.scatter(i, row.auc_od600_h, s=32, color=COLORS[background], marker="s" if iptg else "o")
        ax.set_xticks(range(4), ["pStr\nAra", "pStr\nAra +\nIPTG", "pGp10\nAra", "pGp10\nAra +\nIPTG"], fontsize=6.8)
        ax.set_ylim(*y_limits)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.tick_params(direction="out")
        if args.show_panel_label:
            ax.set_title(protein, fontsize=9, pad=4)
    if args.show_axis_labels:
        axes[0].set_ylabel("AUC (OD600 × h)")
    if args.show_legend:
        fig.legend(handles=auc_handles(), frameon=False, ncol=4, loc="lower center", bbox_to_anchor=(0.5, -0.08), fontsize=7)
    return fig


def auc_handles():
    return [
        Line2D([0], [0], marker="o", color="none", markerfacecolor="black", markeredgecolor="black", ms=5.5, label="without IPTG"),
        Line2D([0], [0], marker="s", color="none", markerfacecolor="black", markeredgecolor="black", ms=5.5, label="with IPTG"),
        Line2D([0], [0], marker="o", color=COLORS["pStr"], markerfacecolor=COLORS["pStr"], markeredgecolor=COLORS["pStr"], ms=5.5, label="pStr"),
        Line2D([0], [0], marker="o", color=COLORS["pGp10"], markerfacecolor=COLORS["pGp10"], markeredgecolor=COLORS["pGp10"], ms=5.5, label="pGp10"),
    ]


def delta_plot(delta, args):
    fig, ax = plt.subplots(figsize=(3.2, 2.35), constrained_layout=True)
    values = [float(delta.loc[delta.protein == p, "delta_delta_auc_od600_h"].iloc[0]) for p in PROTEINS]
    ax.axhline(0, color="#444444", lw=0.8)
    ax.scatter(range(3), values, color="#333333", s=32)
    ax.set_xticks(range(3), PROTEINS)
    if args.show_axis_labels:
        ax.set_ylabel("ΔΔAUC (OD600 × h)")
    lo, hi = min(values), max(values)
    span = max(hi - lo, 0.1)
    ax.set_ylim(min(0, lo - 0.2 * span), max(0, hi + 0.2 * span))
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(direction="out")
    return fig


def legend_figure(kind):
    fig, ax = plt.subplots(figsize=(6.8, 0.6), constrained_layout=True)
    ax.axis("off")
    ax.legend(handles=kinetics_handles() if kind == "kinetics" else auc_handles(), frameon=False, ncol=4, loc="center", fontsize=8)
    return fig


def supplementary_figure(processed, y_limits, args):
    fig, axes = plt.subplots(3, 2, figsize=(7.0, 7.0), sharex=True, sharey=True, constrained_layout=True)
    for r, protein in enumerate(PROTEINS):
        for c, background in enumerate(("pStr", "pGp10")):
            ax = axes[r, c]
            sub = processed[(processed.protein == protein) & (processed.background == background)]
            for condition, bg, iptg, supplement in FULL_CONDITIONS:
                if bg != background:
                    continue
                s = sub[sub.condition == condition].sort_values("time_h")
                x, y, sd = s.time_h.to_numpy(), s.mean_od600.to_numpy(), s.sd_od600.to_numpy()
                ax.plot(x, y, color=COLORS[background], linestyle=linestyle_for(supplement, iptg), lw=1.05)
                ax.fill_between(x, y - sd, y + sd, color=COLORS[background], alpha=0.14, linewidth=0)
            if r == 0:
                ax.set_title(background, fontsize=9, pad=4)
            if c == 0:
                ax.set_ylabel(f"{protein}\nOD600")
            if r == 2:
                ax.set_xlabel("Time (h)")
            ax.set_ylim(*y_limits)
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
            ax.tick_params(direction="out")
    return fig


def feature_table(processed):
    rows = []
    for protein in PROTEINS:
        for condition, background, iptg, supplement in CONDITIONS:
            s = processed[(processed.protein == protein) & (processed.condition == condition)].sort_values("time_h")
            x, y = s.time_h.to_numpy(), s.mean_od600.to_numpy()
            slopes = np.diff(y) / np.diff(x)
            crossing = np.flatnonzero(y >= 0.2)
            rows.append({"protein": protein, "condition": condition, "endpoint_od600": y[-1], "max_slope_od600_per_h": np.max(slopes), "time_to_0.2_od600_h": x[crossing[0]] if len(crossing) else math.nan})
    return pd.DataFrame(rows)


def write_report(output_dir, input_path, times_min, auc, delta, features, qc):
    lines = [
        "# Figure 2E report",
        "",
        f"Input: `{input_path}`",
        f"Worksheet: `Лист1`; source time range: {times_min[0]:.0f}–{times_min[-1]:.0f} min ({times_min[-1]/60:.6f} h); 45 measured points.",
        "",
        "The workbook contains precomputed mean curves and pointwise SD. No replicate-level observations were reconstructed, no second background subtraction was applied, and no AUC SD or inferential statistics were calculated.",
        "",
        "## Summary",
        "",
        "| Protein | pGp10 AUC without IPTG | pGp10 AUC with IPTG | ΔAUC pGp10 | ΔAUC pStr | ΔΔAUC |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for _, row in delta.iterrows():
        lines.append(f"| {row.protein} | {row.auc_gp10_ara_od600_h:.4f} | {row.auc_gp10_ara_iptg_od600_h:.4f} | {row.delta_auc_gp10_od600_h:+.4f} | {row.delta_auc_pstr_od600_h:+.4f} | {row.delta_delta_auc_od600_h:+.4f} |")
    lines += ["", "## Descriptive kinetic observations", ""]
    for protein in PROTEINS:
        sub = features[features.protein == protein].set_index("condition")
        gp10_no = sub.loc["pGp10 + Ara"]
        gp10_yes = sub.loc["pGp10 + Ara + IPTG"]
        pstr_no = sub.loc["pStr + Ara"]
        pstr_yes = sub.loc["pStr + Ara + IPTG"]
        delta_gp10 = float(gp10_yes.endpoint_od600 - gp10_no.endpoint_od600)
        delta_pstr = float(pstr_yes.endpoint_od600 - pstr_no.endpoint_od600)
        timing = "not estimable for both curves"
        if np.isfinite(gp10_yes["time_to_0.2_od600_h"]) and np.isfinite(gp10_no["time_to_0.2_od600_h"]):
            timing = f"Gp10 0.2-OD600 timing changed by {gp10_yes['time_to_0.2_od600_h']-gp10_no['time_to_0.2_od600_h']:+.2f} h"
        lines.append(f"- **{protein}:** pGp10 Ara+IPTG versus pGp10 Ara changed the endpoint by {delta_gp10:+.3f} OD600; the corresponding pStr endpoint change was {delta_pstr:+.3f} OD600; {timing}. These are changes in growth kinetics, not claims about viability.")
    lines += ["", "A positive ΔΔAUC would indicate a more favorable IPTG-associated growth change in the Gp10 background than in pStr; a negative value indicates a less favorable change. This is descriptive and does not establish a direct molecular interaction.", "", "## Quality control", ""]
    lines.extend(f"- {x}" for x in qc)
    (output_dir / "Figure2E_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    parser.add_argument("--figure-version", choices=("kinetics", "summary", "both"), default="both")
    parser.add_argument("--export", nargs="+", choices=("svg", "pdf", "png"), default=["svg", "pdf", "png"])
    parser.add_argument("--show-axis-labels", action="store_true")
    parser.add_argument("--show-panel-label", action="store_true")
    parser.add_argument("--show-legend", action="store_true")
    args = parser.parse_args(argv)
    configure_style()
    if not args.input.exists():
        raise SystemExit(f"Input workbook not found: {args.input}")
    times_min, row_records, sheet = read_summary_workbook(args.input)
    processed = make_processed(times_min, row_records)
    qc = validate_source(times_min, row_records, processed)
    auc = calculate_auc(processed)
    delta = calculate_delta_delta(auc)
    features = feature_table(processed)
    output_dir = args.output_dir
    output_dir.mkdir(parents=True, exist_ok=True)
    processed.to_csv(output_dir / "Figure2E_processed_mean_sd.csv", index=False)
    auc.to_csv(output_dir / "Figure2E_AUC_summary.csv", index=False)
    delta.to_csv(output_dir / "Figure2E_delta_delta_AUC.csv", index=False)
    (output_dir / "Figure2E_quality_report.txt").write_text("\n".join(qc) + "\n", encoding="utf-8")
    write_report(output_dir, args.input, times_min, auc, delta, features, qc)

    y_limits = common_curve_limits(processed)
    if args.figure_version in ("kinetics", "both"):
        for protein in PROTEINS:
            save_figure(kinetics_panel(processed, protein, y_limits, args.show_axis_labels), output_dir / f"Figure2E_V1_{protein}", args.export)
        save_figure(kinetics_combined(processed, y_limits, args), output_dir / "Figure2E_V1_combined", args.export)
        save_figure(legend_figure("kinetics"), output_dir / "Figure2E_V1_legend", args.export)
    if args.figure_version in ("summary", "both"):
        auc_min = float(auc.auc_od600_h.min())
        auc_max = float(auc.auc_od600_h.max())
        auc_pad = max((auc_max - auc_min) * 0.08, 0.05)
        auc_limits = (min(0, auc_min - auc_pad), auc_max + auc_pad)
        for protein in PROTEINS:
            save_figure(auc_panel(auc, protein, auc_limits, args.show_axis_labels), output_dir / f"Figure2E_V2_AUC_{protein}", args.export)
        save_figure(auc_combined(auc, auc_limits, args), output_dir / "Figure2E_V2_AUC_combined", args.export)
        save_figure(delta_plot(delta, args), output_dir / "Figure2E_V2_DeltaDelta_AUC", args.export)
        save_figure(legend_figure("auc"), output_dir / "Figure2E_V2_legend", args.export)
    if args.figure_version in ("kinetics", "both"):
        save_figure(supplementary_figure(processed, y_limits, args), output_dir / "FigureS_Gp10_ASKA_full", args.export)
    print(f"Generated Figure 2E outputs in {output_dir.resolve()}")


if __name__ == "__main__":
    main()
