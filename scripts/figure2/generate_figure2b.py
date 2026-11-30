#!/usr/bin/env python3
"""Generate publication-ready alternatives for Figure 2B.

The workbook contains summary means and standard deviations.  This script
reads those values directly from the XLSX XML, validates the requested source
layout, and produces two equivalent two-panel presentations:

* ``genotype``: naive versus polA R688C, with plasmid encoded by colour.
* ``plasmid``: pStr1 versus pGp10, with genotype encoded by colour.

No replicate values are reconstructed, and no background correction,
normalisation, smoothing, interpolation, or statistical testing is applied.
"""

from __future__ import annotations

import argparse
import csv
import math
import re
import zipfile
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable
from xml.etree import ElementTree as ET

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D


FONT = "Arial"
TIME_MIN = tuple(range(0, 461, 10))
TIME_END_H = 460 / 60.0
EXPECTED_CONDITIONS = (
    "NpStr1+Gln",
    "NpStr1+ARA",
    "NpGp10+Gln",
    "NpGp10+Ara",
    "MpStr1+Gln",
    "MpStr1+Ara",
    "MpGp10+Gln",
    "MpGp10+Ara",
)
EXPECTED_FINAL_VALUES = {
    "NpStr1+Gln": 0.6044,
    "NpStr1+ARA": 0.5689,
    "NpGp10+Gln": 0.6124,
    "NpGp10+Ara": 0.0806,
    "MpStr1+Gln": 0.6406,
    "MpStr1+Ara": 0.6149,
    "MpGp10+Gln": 0.6465,
    "MpGp10+Ara": 0.3628,
}

CONDITION_INFO = {
    "NpStr1+Gln": ("N", "Naive", "pStr1", "Glucose"),
    "NpStr1+ARA": ("N", "Naive", "pStr1", "Arabinose"),
    "NpGp10+Gln": ("N", "Naive", "pGp10", "Glucose"),
    "NpGp10+Ara": ("N", "Naive", "pGp10", "Arabinose"),
    "MpStr1+Gln": ("M", "PolA R688C", "pStr1", "Glucose"),
    "MpStr1+Ara": ("M", "PolA R688C", "pStr1", "Arabinose"),
    "MpGp10+Gln": ("M", "PolA R688C", "pGp10", "Glucose"),
    "MpGp10+Ara": ("M", "PolA R688C", "pGp10", "Arabinose"),
}

PLASMID_COLORS = {"pStr1": "#747B83", "pGp10": "#C56B37"}
GENOTYPE_COLORS = {"Naive": "#747B83", "PolA R688C": "#8363A8"}
GENOTYPE_COLORS_ORANGE = {"Naive": "#747B83", "PolA R688C": "#C56B37"}
LINE_STYLES = {"Glucose": "--", "Arabinose": "-"}
LINE_WIDTHS = {"pStr1": 1.5, "pGp10": 2.0}


@dataclass(frozen=True)
class Curve:
    condition_id: str
    genotype_code: str
    genotype: str
    plasmid: str
    induction: str
    times_min: tuple[int, ...]
    mean: tuple[float, ...]
    sd: tuple[float, ...]
    mean_row: int
    sd_row: int


def _local(tag: str) -> str:
    return tag.rsplit("}", 1)[-1]


def _column_number(ref: str) -> int:
    letters = re.match(r"[A-Z]+", ref.upper())
    if not letters:
        raise ValueError(f"Invalid cell reference: {ref}")
    number = 0
    for letter in letters.group(0):
        number = number * 26 + ord(letter) - ord("A") + 1
    return number


def _column_name(number: int) -> str:
    out = ""
    while number:
        number, remainder = divmod(number - 1, 26)
        out = chr(ord("A") + remainder) + out
    return out


def _read_xlsx(path: Path) -> tuple[str, dict[str, str]]:
    """Read the first worksheet and return its name and non-empty cell values."""
    with zipfile.ZipFile(path) as archive:
        shared: list[str] = []
        if "xl/sharedStrings.xml" in archive.namelist():
            root = ET.fromstring(archive.read("xl/sharedStrings.xml"))
            for item in root.iter():
                if _local(item.tag) == "si":
                    shared.append("".join(t.text or "" for t in item.iter() if _local(t.tag) == "t"))

        workbook = ET.fromstring(archive.read("xl/workbook.xml"))
        sheet = next((node for node in workbook.iter() if _local(node.tag) == "sheet"), None)
        sheet_name = sheet.attrib.get("name", "unknown") if sheet is not None else "unknown"
        sheet_path = "xl/worksheets/sheet1.xml"
        root = ET.fromstring(archive.read(sheet_path))
        cells: dict[str, str] = {}
        for cell in root.iter():
            if _local(cell.tag) != "c":
                continue
            ref = cell.attrib.get("r")
            if not ref:
                continue
            value_node = next((child for child in cell if _local(child.tag) == "v"), None)
            inline_node = next((child for child in cell if _local(child.tag) == "is"), None)
            if value_node is None and inline_node is None:
                continue
            if inline_node is not None:
                value = "".join(t.text or "" for t in inline_node.iter() if _local(t.tag) == "t")
            else:
                value = value_node.text or ""
                if cell.attrib.get("t") == "s":
                    value = shared[int(value)]
            cells[ref] = value
        return sheet_name, cells


def _number(cells: dict[str, str], ref: str) -> float:
    value = cells.get(ref)
    if value in (None, ""):
        raise ValueError(f"Missing numeric value at {ref}")
    try:
        return float(value)
    except ValueError as exc:
        raise ValueError(f"Non-numeric value at {ref}: {value!r}") from exc


def _text(cells: dict[str, str], ref: str) -> str:
    return str(cells.get(ref, "")).strip()


def load_curves(input_path: Path) -> tuple[str, list[Curve]]:
    """Load all eight experimental curves, preserving mean/SD source rows."""
    sheet_name, cells = _read_xlsx(input_path)
    labels = [_text(cells, f"A{row}") for row in range(4, 12)]
    if tuple(labels) != EXPECTED_CONDITIONS:
        raise ValueError(f"Unexpected condition labels in A4:A11: {labels}")

    times = tuple(int(_number(cells, f"{_column_name(col)}25")) for col in range(2, 49))
    if times != TIME_MIN:
        raise ValueError(f"Unexpected time axis: {times}")

    curves: list[Curve] = []
    for mean_row in range(4, 12):
        condition_id = _text(cells, f"A{mean_row}")
        sd_row = mean_row + 12
        if _text(cells, f"A{sd_row}") != condition_id:
            raise ValueError(f"SD row {sd_row} does not correspond to mean row {mean_row}")
        genotype_code, genotype, plasmid, induction = CONDITION_INFO[condition_id]
        means = tuple(_number(cells, f"{_column_name(col)}{mean_row}") for col in range(2, 49))
        sds = tuple(_number(cells, f"{_column_name(col)}{sd_row}") for col in range(2, 49))
        curves.append(Curve(condition_id, genotype_code, genotype, plasmid, induction,
                            times, means, sds, mean_row, sd_row))
    return sheet_name, curves


def validate_curves(sheet_name: str, curves: Iterable[Curve]) -> list[str]:
    """Return validation issues; an empty list means the source passed QC."""
    curves = list(curves)
    issues: list[str] = []
    if sheet_name != "Лист1":
        issues.append(f"Expected worksheet 'Лист1'; found {sheet_name!r}")
    if len(curves) != 8:
        issues.append(f"Expected eight experimental curves; found {len(curves)}")
    if {curve.condition_id for curve in curves} != set(EXPECTED_CONDITIONS):
        issues.append("Experimental condition set does not match the required eight labels")
    for curve in curves:
        if curve.times_min != TIME_MIN:
            issues.append(f"{curve.condition_id}: expected 47 time points from 0 to 460 min")
        if len(curve.mean) != 47 or len(curve.sd) != 47:
            issues.append(f"{curve.condition_id}: mean/SD does not contain 47 values")
        if any(not math.isfinite(value) for value in curve.mean + curve.sd):
            issues.append(f"{curve.condition_id}: non-finite mean or SD")
        if any(value < 0 for value in curve.sd):
            issues.append(f"{curve.condition_id}: negative SD")
        expected = EXPECTED_FINAL_VALUES[curve.condition_id]
        # The task supplies four-decimal approximate checks; allow the
        # expected rounding interval while still detecting real mismatches.
        if not math.isclose(curve.mean[-1], expected, rel_tol=0.0, abs_tol=5e-4):
            issues.append(f"{curve.condition_id}: final value {curve.mean[-1]:.8f} != expected ~{expected}")
    return issues


def _curve_lookup(curves: Iterable[Curve]) -> dict[str, Curve]:
    return {curve.condition_id: curve for curve in curves}


def _auc(curve: Curve) -> float:
    values = np.asarray(curve.mean, dtype=float)
    times_h = np.asarray(curve.times_min, dtype=float) / 60.0
    trapezoid = getattr(np, "trapezoid", None)
    if trapezoid is None:  # NumPy < 2.0 compatibility.
        trapezoid = np.trapz
    return float(trapezoid(values, times_h))


def _max_slope(curve: Curve) -> float:
    values = np.asarray(curve.mean, dtype=float)
    times_h = np.asarray(curve.times_min, dtype=float) / 60.0
    return float(np.max(np.diff(values) / np.diff(times_h)))


def _threshold_time(curve: Curve, threshold: float) -> float | str:
    for time, value in zip(curve.times_min, curve.mean):
        if value >= threshold:
            return time / 60.0
    return "not reached"


def calculate_metrics(curves: Iterable[Curve], threshold: float = 0.5) -> list[dict[str, object]]:
    """Calculate descriptive endpoint, AUC, slope, and ratio metrics."""
    lookup = _curve_lookup(curves)
    rows: list[dict[str, object]] = []
    for curve in lookup.values():
        rows.append({
            "row_type": "curve",
            "condition_id": curve.condition_id,
            "genotype_code": curve.genotype_code,
            "genotype": curve.genotype,
            "plasmid": curve.plasmid,
            "induction": curve.induction,
            "final_od600": curve.mean[-1],
            "auc_od600_h": _auc(curve),
            "max_observed_slope_od600_per_h": _max_slope(curve),
            "threshold_od600": threshold,
            "time_to_threshold_h": _threshold_time(curve, threshold),
            "final_ratio_gp10_over_pstr1": "",
            "auc_ratio_gp10_over_pstr1": "",
            "delta_r_auc": "",
        })

    for genotype_code, genotype in (("N", "Naive"), ("M", "PolA R688C")):
        pstr1_id = "NpStr1+ARA" if genotype_code == "N" else "MpStr1+Ara"
        pstr1 = lookup[pstr1_id]
        gp10 = lookup[f"{genotype_code}pGp10+Ara"]
        final_ratio = gp10.mean[-1] / pstr1.mean[-1]
        auc_ratio = _auc(gp10) / _auc(pstr1)
        rows.append({
            "row_type": "genotype_summary",
            "condition_id": f"{genotype_code}_arabinose_ratio",
            "genotype_code": genotype_code,
            "genotype": genotype,
            "plasmid": "pGp10 / pStr1",
            "induction": "Arabinose",
            "final_od600": "",
            "auc_od600_h": "",
            "max_observed_slope_od600_per_h": "",
            "threshold_od600": threshold,
            "time_to_threshold_h": "",
            "final_ratio_gp10_over_pstr1": final_ratio,
            "auc_ratio_gp10_over_pstr1": auc_ratio,
            "delta_r_auc": "",
        })

    naive_ratio = _auc(lookup["NpGp10+Ara"]) / _auc(lookup["NpStr1+ARA"])
    mutant_ratio = _auc(lookup["MpGp10+Ara"]) / _auc(lookup["MpStr1+Ara"])
    rows.append({
        "row_type": "contrast",
        "condition_id": "Delta_R",
        "genotype_code": "N_vs_M",
        "genotype": "Naive versus PolA R688C",
        "plasmid": "Gp10 / Str1",
        "induction": "Arabinose",
        "final_od600": "",
        "auc_od600_h": "",
        "max_observed_slope_od600_per_h": "",
        "threshold_od600": threshold,
        "time_to_threshold_h": "",
        "final_ratio_gp10_over_pstr1": "",
        "auc_ratio_gp10_over_pstr1": "",
        "delta_r_auc": mutant_ratio - naive_ratio,
    })
    return rows


def _write_csv(path: Path, rows: Iterable[dict[str, object]], fields: list[str]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows({field: row.get(field, "") for field in fields} for row in rows)


def export_data(output_dir: Path, curves: list[Curve], threshold: float) -> None:
    processed_fields = [
        "condition_id", "genotype_code", "genotype", "plasmid", "induction",
        "time_min", "time_h", "mean_od600", "sd_od600", "mean_row", "sd_row",
        "mean_cell", "sd_cell",
    ]
    processed: list[dict[str, object]] = []
    for curve in curves:
        for time, mean, sd in zip(curve.times_min, curve.mean, curve.sd):
            col = _column_name(time // 10 + 2)
            processed.append({
                "condition_id": curve.condition_id,
                "genotype_code": curve.genotype_code,
                "genotype": curve.genotype,
                "plasmid": curve.plasmid,
                "induction": curve.induction,
                "time_min": time,
                "time_h": time / 60.0,
                "mean_od600": mean,
                "sd_od600": sd,
                "mean_row": curve.mean_row,
                "sd_row": curve.sd_row,
                "mean_cell": f"{col}{curve.mean_row}",
                "sd_cell": f"{col}{curve.sd_row}",
            })
    _write_csv(output_dir / "Figure2B_processed_mean_sd.csv", processed, processed_fields)

    metric_fields = [
        "row_type", "condition_id", "genotype_code", "genotype", "plasmid", "induction",
        "final_od600", "auc_od600_h", "max_observed_slope_od600_per_h", "threshold_od600",
        "time_to_threshold_h", "final_ratio_gp10_over_pstr1", "auc_ratio_gp10_over_pstr1", "delta_r_auc",
    ]
    _write_csv(output_dir / "Figure2B_growth_metrics.csv", calculate_metrics(curves, threshold), metric_fields)


def _style_axes(ax: plt.Axes, y_limits: tuple[float, float], show_axis_labels: bool) -> None:
    ax.set_xlim(0, TIME_END_H)
    ax.set_ylim(*y_limits)
    ax.set_xticks([0, 2, 4, 6])
    ax.tick_params(axis="both", labelsize=8, width=0.7, length=3, colors="#222222")
    for spine in ax.spines.values():
        spine.set_linewidth(0.8)
        spine.set_color("#222222")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.set_facecolor("white")
    if show_axis_labels:
        ax.set_xlabel("Time (h)", fontsize=9, fontfamily=FONT)
        ax.set_ylabel("OD600", fontsize=9, fontfamily=FONT)


def _plot_curves(ax: plt.Axes, curves: Iterable[Curve], colour_mode: str, show_axis_labels: bool,
                 show_panel_label: str | None, y_limits: tuple[float, float], show_legend: bool,
                 color_scheme: str = "purple") -> None:
    curves = list(curves)
    _style_axes(ax, y_limits, show_axis_labels)
    genotype_colors = GENOTYPE_COLORS_ORANGE if color_scheme == "orange" else GENOTYPE_COLORS
    for curve in curves:
        color = (PLASMID_COLORS if colour_mode == "plasmid" else genotype_colors)[
            curve.plasmid if colour_mode == "plasmid" else curve.genotype
        ]
        x = np.asarray(curve.times_min, dtype=float) / 60.0
        mean = np.asarray(curve.mean)
        sd = np.asarray(curve.sd)
        ax.fill_between(x, mean - sd, mean + sd, color=color, alpha=0.11, linewidth=0, zorder=1)
        ax.plot(x, mean, color=color, linestyle=LINE_STYLES[curve.induction],
                linewidth=LINE_WIDTHS[curve.plasmid], solid_capstyle="round", zorder=2)
    if show_panel_label:
        ax.text(-0.18, 1.04, show_panel_label, transform=ax.transAxes, fontsize=10,
                fontfamily=FONT, fontweight="bold", va="bottom", ha="left")
    if show_legend:
        handles = [Line2D([0], [0], color=(PLASMID_COLORS if colour_mode == "plasmid" else genotype_colors)[
            curve.plasmid if colour_mode == "plasmid" else curve.genotype],
            linestyle=LINE_STYLES[curve.induction], linewidth=1.8,
            label=f"{curve.genotype if colour_mode == 'plasmid' else curve.plasmid} + {curve.induction}")
                   for curve in curves]
        ax.legend(handles=handles, frameon=False, fontsize=7, loc="best", handlelength=2.2)


def _y_limits(curves: Iterable[Curve]) -> tuple[float, float]:
    lower = min(min(curve.mean[i] - curve.sd[i] for i in range(47)) for curve in curves)
    upper = max(max(curve.mean[i] + curve.sd[i] for i in range(47)) for curve in curves)
    lower = min(0.0, math.floor(lower / 0.05) * 0.05)
    upper = math.ceil((upper + 0.005) / 0.1) * 0.1
    return lower, upper


def _save_figure(fig: plt.Figure, stem: Path, exports: set[str]) -> None:
    if "svg" in exports:
        fig.savefig(stem.with_suffix(".svg"), format="svg", facecolor="white")
    if "pdf" in exports:
        fig.savefig(stem.with_suffix(".pdf"), format="pdf", facecolor="white")
    if "png" in exports:
        fig.savefig(stem.with_suffix(".png"), format="png", dpi=600, facecolor="white")


def _legend_handles(version: str, color_scheme: str = "purple") -> tuple[list[Line2D], list[str]]:
    handles: list[Line2D] = []
    labels: list[str] = []
    if version == "genotype":
        entries = [("pStr1", "Glucose"), ("pStr1", "Arabinose"), ("pGp10", "Glucose"), ("pGp10", "Arabinose")]
        colors = PLASMID_COLORS
        labels = [f"{plasmid} + {'Glucose' if induction == 'Glucose' else 'Ara'}" for plasmid, induction in entries]
        for plasmid, induction in entries:
            handles.append(Line2D([0], [0], color=colors[plasmid], linestyle=LINE_STYLES[induction],
                                  linewidth=LINE_WIDTHS[plasmid], label=f"{plasmid} + {induction}"))
    else:
        entries = [("Naive", "Glucose"), ("Naive", "Arabinose"), ("PolA R688C", "Glucose"), ("PolA R688C", "Arabinose")]
        colors = GENOTYPE_COLORS_ORANGE if color_scheme == "orange" else GENOTYPE_COLORS
        labels = [f"{genotype} + {'Glucose' if induction == 'Glucose' else 'Ara'}" for genotype, induction in entries]
        for genotype, induction in entries:
            handles.append(Line2D([0], [0], color=colors[genotype], linestyle=LINE_STYLES[induction],
                                  linewidth=1.8, label=f"{genotype} + {induction}"))
    return handles, labels


def _make_panel_figure(curves: list[Curve], mode: str, subset: list[Curve], y_limits: tuple[float, float],
                       show_axis_labels: bool, show_panel_label: bool, show_legend: bool,
                       color_scheme: str = "purple") -> plt.Figure:
    fig, ax = plt.subplots(figsize=(85 / 25.4, 66 / 25.4), facecolor="white")
    # Keep a visible white margin around every spine and terminal tick label.
    fig.subplots_adjust(left=0.21, right=0.94, bottom=0.23, top=0.94)
    _plot_curves(ax, subset, mode, show_axis_labels, "A" if show_panel_label else None,
                 y_limits, show_legend, color_scheme)
    return fig


def _make_combined_figure(mode: str, left: list[Curve], right: list[Curve], y_limits: tuple[float, float],
                          show_axis_labels: bool, show_panel_label: bool, include_legend: bool,
                          show_legend: bool, color_scheme: str = "purple") -> plt.Figure:
    fig, axes = plt.subplots(1, 2, figsize=(178 / 25.4, 79 / 25.4), sharex=True, sharey=True, facecolor="white")
    fig.subplots_adjust(left=0.10, right=0.96, bottom=0.32 if include_legend else 0.23, top=0.94, wspace=0.20)
    _plot_curves(axes[0], left, mode, show_axis_labels, "A" if show_panel_label else None,
                 y_limits, show_legend, color_scheme)
    _plot_curves(axes[1], right, mode, show_axis_labels, "B" if show_panel_label else None,
                 y_limits, show_legend, color_scheme)
    if include_legend:
        legend_version = "genotype" if mode == "plasmid" else "plasmid"
        handles, labels = _legend_handles(legend_version, color_scheme)
        fig.legend(handles, labels, ncol=4, loc="lower center", bbox_to_anchor=(0.5, 0.025),
                   frameon=False, fontsize=8, handlelength=2.5, columnspacing=1.5)
    return fig


def _make_legend_figure(version: str, color_scheme: str = "purple") -> plt.Figure:
    fig = plt.figure(figsize=(178 / 25.4, 16 / 25.4), facecolor="white")
    handles, labels = _legend_handles(version, color_scheme)
    fig.legend(handles, labels, ncol=4, loc="center", frameon=False, fontsize=8,
               handlelength=2.5, columnspacing=1.5)
    return fig


def write_quality_report(path: Path, input_path: Path, sheet_name: str, curves: list[Curve], threshold: float,
                         validation_issues: list[str]) -> None:
    lookup = _curve_lookup(curves)
    lines = [
        "Figure 2B quality report",
        "========================",
        f"Input: {input_path}",
        f"Worksheet: {sheet_name}",
        "",
        "Validation:",
        f"- Eight experimental mean curves: {'PASS' if len(curves) == 8 else 'FAIL'}",
        f"- Eight corresponding SD curves: {'PASS' if all(len(c.sd) == 47 for c in curves) else 'FAIL'}",
        f"- 47 time points, 0–460 min, 10-min spacing: {'PASS' if all(c.times_min == TIME_MIN for c in curves) else 'FAIL'}",
        f"- Numeric means/SDs and nonnegative SDs: {'PASS' if not validation_issues else 'FAIL'}",
        f"- Final-time numeric checks: {'PASS' if not validation_issues else 'FAIL'}",
        "",
        "Source handling:",
        "- Mean and SD values were used directly from the workbook.",
        "- Rows 2–3 (LB+Gln and LB+ARA) were retained as source context but were not plotted as bacterial growth data.",
        "- Background-correction status: not independently verified; no blank subtraction was applied.",
        "- The workbook uses Gln; its interpretation as glucose was not independently verified and is expanded as Glucose in plot labels per task mapping.",
        "- No replicate-level values were reconstructed and no statistical tests or significance markers were generated.",
        "",
        "Final OD600 at 460 min:",
    ]
    for condition in EXPECTED_CONDITIONS:
        lines.append(f"- {condition}: {lookup[condition].mean[-1]:.10f}")
    lines += [
        "",
        f"Optional threshold for time-to-threshold metrics: OD600 = {threshold:g}",
        "",
        "Validation issues:",
    ]
    lines.extend(f"- {issue}" for issue in validation_issues) if validation_issues else lines.append("- None")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def generate(input_path: Path, output_dir: Path, figure_version: str = "both",
             exports: Iterable[str] = ("svg", "pdf", "png"), show_axis_labels: bool = False,
             show_panel_label: bool = False, show_legend: bool = False, show_sd: bool = True,
             threshold: float = 0.5) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    sheet_name, curves = load_curves(input_path)
    issues = validate_curves(sheet_name, curves)
    write_quality_report(output_dir / "Figure2B_quality_report.txt", input_path, sheet_name, curves, threshold, issues)
    if issues:
        raise ValueError("Source validation failed:\n" + "\n".join(issues))
    # ``show_sd`` is retained as a command-line switch for explicit control;
    # the default is enabled as required by the task.
    if not show_sd:
        curves = [Curve(c.condition_id, c.genotype_code, c.genotype, c.plasmid, c.induction,
                        c.times_min, c.mean, tuple(0.0 for _ in c.sd), c.mean_row, c.sd_row) for c in curves]
    export_set = set(exports)
    export_data(output_dir, curves, threshold)
    y_limits = _y_limits(curves)
    lookup = _curve_lookup(curves)
    modes = ["genotype", "plasmid"] if figure_version == "both" else [figure_version]
    for mode in modes:
        if mode == "genotype":
            left = [lookup[name] for name in EXPECTED_CONDITIONS[:4]]
            right = [lookup[name] for name in EXPECTED_CONDITIONS[4:]]
            prefix = "Figure2B_V1"
        else:
            left = [lookup[name] for name in ("NpStr1+Gln", "NpStr1+ARA", "MpStr1+Gln", "MpStr1+Ara")]
            right = [lookup[name] for name in ("NpGp10+Gln", "NpGp10+Ara", "MpGp10+Gln", "MpGp10+Ara")]
            prefix = "Figure2B_V2"
        colour_mode = "plasmid" if mode == "genotype" else "genotype"
        left_name = "Naive" if mode == "genotype" else "pStr1"
        right_name = "PolAR688C" if mode == "genotype" else "pGp10"
        # Version 2 retains the original gray/purple presentation and also
        # emits the requested gray/orange alternative without overwriting it.
        schemes = [("purple", prefix)] if mode == "genotype" else [
            ("purple", prefix), ("orange", "Figure2B_V2_GrayOrange")
        ]
        for color_scheme, output_prefix in schemes:
            for name, subset in ((left_name, left), (right_name, right)):
                fig = _make_panel_figure(curves, colour_mode, subset, y_limits, show_axis_labels,
                                         show_panel_label, show_legend, color_scheme)
                _save_figure(fig, output_dir / f"{output_prefix}_{name}", export_set)
                plt.close(fig)
            combined = _make_combined_figure(colour_mode, left, right, y_limits, show_axis_labels,
                                             show_panel_label, include_legend=True, show_legend=show_legend,
                                             color_scheme=color_scheme)
            _save_figure(combined, output_dir / f"{output_prefix}_combined", export_set)
            plt.close(combined)
            legend = _make_legend_figure(mode, color_scheme)
            _save_figure(legend, output_dir / f"{output_prefix}_legend", export_set)
            plt.close(legend)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path, help="Source XLSX workbook")
    parser.add_argument("--output-dir", type=Path, default=Path("results"), help="Output directory")
    parser.add_argument("--figure-version", choices=("genotype", "plasmid", "both"), default="both")
    parser.add_argument("--export", nargs="+", choices=("svg", "pdf", "png"), default=["svg", "pdf", "png"])
    parser.add_argument("--show-axis-labels", action="store_true")
    parser.add_argument("--show-panel-label", action="store_true")
    parser.add_argument("--show-legend", action="store_true", help="Add legends inside plot panels")
    parser.add_argument("--show-sd", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--threshold-od600", type=float, default=0.5, help="OD600 threshold for optional metrics")
    return parser


def main() -> None:
    args = build_parser().parse_args()
    generate(args.input, args.output_dir, args.figure_version, args.export,
             args.show_axis_labels, args.show_panel_label, args.show_legend, args.show_sd,
             args.threshold_od600)
    print(f"Generated Figure 2B outputs in {args.output_dir}")


if __name__ == "__main__":
    main()
