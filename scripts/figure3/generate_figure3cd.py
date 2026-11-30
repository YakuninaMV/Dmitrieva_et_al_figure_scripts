#!/usr/bin/env python3
"""Generate normalized ATP-associated luminescence and OD600 figures.

The workbook is read directly as an XLSX ZIP/XML file so that the script has
no dependency on Excel or openpyxl.  The default figures show normalized means
only.  ``--uncertainty propagated`` adds approximate ratio-of-means error bars
and writes files with a ``_propagated`` suffix.
"""

from __future__ import annotations

import argparse
import csv
import math
import re
import sys
import zipfile
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable
from xml.etree import ElementTree as ET

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D


TIMES = (0, 30, 120)
MAIN_CONSTRUCTS = ("pStr1", "pStr1+ARA", "pGp19", "pGp19+ARA")
T5_CONSTRUCTS = ("33", "33+ARA", "33-008", "33-008+Ara")

COLORS = {"pStr1": "#747B83", "pGp19": "#007F86", "p33": "#747B83", "Gp008": "#9A83B7"}
FONT = "Arial"


@dataclass(frozen=True)
class Record:
    dataset: str
    organism: str
    parameter: str
    construct_id: str
    raw_header: str
    condition_label: str
    arabinose: str
    time_min: int
    mean: float
    sd: float | None
    mean_cell: str
    sd_cell: str


def _local(tag: str) -> str:
    return tag.rsplit("}", 1)[-1]


def read_xlsx_cells(path: Path) -> dict[str, str]:
    """Return non-empty XLSX cell values, resolving shared strings."""
    with zipfile.ZipFile(path) as zf:
        shared: list[str] = []
        if "xl/sharedStrings.xml" in zf.namelist():
            root = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for item in root:
                text = "".join(t.text or "" for t in item.iter() if _local(t.tag) == "t")
                shared.append(text)
        sheet = ET.fromstring(zf.read("xl/worksheets/sheet1.xml"))

    cells: dict[str, str] = {}
    for cell in sheet.iter():
        if _local(cell.tag) != "c":
            continue
        ref = cell.attrib.get("r")
        if not ref:
            continue
        v = next((child.text for child in cell if _local(child.tag) == "v"), None)
        if v is None:
            continue
        value = shared[int(v)] if cell.attrib.get("t") == "s" else v
        cells[ref] = value
    return cells


def _float(cells: dict[str, str], ref: str) -> float | None:
    value = cells.get(ref)
    if value in (None, ""):
        return None
    return float(value)


def _header(cells: dict[str, str], ref: str) -> str:
    value = cells.get(ref)
    return "" if value is None else value.strip()


def _condition_info(raw: str, dataset: str, col: str) -> tuple[str, str, str, str]:
    """Map workbook identifiers to plotting labels without discarding raw IDs."""
    # The T5 block uses the original identifiers 33 and 33-008.  These are
    # retained in processed data and are only expanded in plot labels.
    if dataset == "T5_Ecoli":
        mapping = {
            "33": ("33", "p33", "−Ara", "p33 −Ara"),
            "33+ARA": ("33+ARA", "p33", "+Ara", "p33 +Ara"),
            "33-008": ("33-008", "Gp008", "−Ara", "p33-Gp008 −Ara"),
            "33-008+Ara": ("33-008+Ara", "Gp008", "+Ara", "p33-Gp008 +Ara"),
        }
        if raw in mapping:
            return mapping[raw]
    if raw in {"Str1", "pStr1"}:
        return ("pStr1", "pStr1", "−Ara", "pStr1 −Ara")
    if raw in {"Str1+ARA", "pStr1+ARA"}:
        return ("pStr1+ARA", "pStr1", "+Ara", "pStr1 +Ara")
    if raw in {"Gp19", "pGp19"}:
        return ("pGp19", "pGp19", "−Ara", "pGp19 −Ara")
    # The PAO1 ATP sheet has a workbook typo, Cp19+ARA.  Its column position,
    # paired OD header, and requested experimental design identify it as the
    # induced Gp19 condition; the original header is retained in raw_header.
    if raw in {"Gp19+ARA", "pGp19+ARA", "Cp19+ARA"}:
        return ("pGp19+ARA", "pGp19", "+Ara", "pGp19 +Ara")
    raise ValueError(f"Unrecognized condition header {raw!r} in {dataset} column {col}")


def _block(
    cells: dict[str, str],
    *,
    dataset: str,
    organism: str,
    parameter: str,
    header_cols: list[str],
    header_row: int,
    mean_rows: list[int],
    sd_rows: list[int],
) -> list[Record]:
    headers = {col: _header(cells, f"{col}{header_row}") for col in header_cols}
    # This function is called with header_cols as spreadsheet column letters
    # and mean_rows/sd_rows as rows for 0, 30, and 120 min respectively.
    out: list[Record] = []
    for col in header_cols:
        raw = headers[col]
        construct_id, family, arabinose, label = _condition_info(raw, dataset, col)
        for time, mean_row, sd_row in zip(TIMES, mean_rows, sd_rows):
            mean_ref = f"{col}{mean_row}"
            sd_ref = f"{col}{sd_row}"
            mean = _float(cells, mean_ref)
            sd = _float(cells, sd_ref)
            if mean is None:
                raise ValueError(f"Missing mean at {mean_ref} for {raw}")
            out.append(Record(dataset, organism, parameter, construct_id, raw, label,
                              arabinose, time, mean, sd, mean_ref, sd_ref))
    return out


def load_records(input_path: Path) -> list[Record]:
    cells = read_xlsx_cells(input_path)
    records: list[Record] = []
    records += _block(cells, dataset="Ecoli_main", organism="E. coli", parameter="ATP-associated luminescence",
                      header_cols=list("CDEF"), header_row=3, mean_rows=[4, 5, 6], sd_rows=[10, 11, 12])
    records += _block(cells, dataset="Ecoli_main", organism="E. coli", parameter="OD600",
                      header_cols=list("CDEF"), header_row=17, mean_rows=[18, 19, 20], sd_rows=[24, 25, 26])
    records += _block(cells, dataset="T5_Ecoli", organism="E. coli", parameter="ATP-associated luminescence",
                      header_cols=list("GHIJ"), header_row=3, mean_rows=[4, 5, 6], sd_rows=[10, 11, 12])
    records += _block(cells, dataset="T5_Ecoli", organism="E. coli", parameter="OD600",
                      header_cols=list("GHIJ"), header_row=17, mean_rows=[18, 19, 20], sd_rows=[24, 25, 26])
    records += _block(cells, dataset="PAO1_main", organism="P. aeruginosa PAO1", parameter="ATP-associated luminescence",
                      header_cols=list("CDEF"), header_row=32, mean_rows=[33, 34, 35], sd_rows=[38, 39, 40])
    # PAO1 OD600 is intentionally B:E, not C:F: it is shifted one column.
    records += _block(cells, dataset="PAO1_main", organism="P. aeruginosa PAO1", parameter="OD600",
                      header_cols=list("BCDE"), header_row=44, mean_rows=[45, 46, 47], sd_rows=[50, 51, 52])
    return records


def normalize(records: Iterable[Record], uncertainty: str = "none") -> list[dict[str, object]]:
    rows = list(records)
    by_key: dict[tuple[str, str, str], list[Record]] = {}
    for record in rows:
        by_key.setdefault((record.dataset, record.parameter, record.construct_id), []).append(record)
    output: list[dict[str, object]] = []
    for key, group in by_key.items():
        group = sorted(group, key=lambda r: r.time_min)
        if [r.time_min for r in group] != list(TIMES):
            raise ValueError(f"Expected times {TIMES} for {key}, got {[r.time_min for r in group]}")
        baseline = group[0].mean
        if baseline <= 0:
            raise ValueError(f"Non-positive baseline for {key}: {baseline}")
        for r in group:
            ratio = r.mean / baseline
            err: float | None = None
            if uncertainty == "propagated" and r.time_min != 0:
                if r.sd is not None and group[0].sd is not None:
                    err = ratio * math.sqrt((r.sd / r.mean) ** 2 + (group[0].sd / baseline) ** 2)
            output.append({
                "dataset": r.dataset, "organism": r.organism, "parameter": r.parameter,
                "construct_id": r.construct_id, "raw_header": r.raw_header,
                "condition_label": r.condition_label, "arabinose": r.arabinose,
                "time_min": r.time_min, "raw_mean": r.mean, "raw_sd": r.sd,
                "baseline_mean": baseline, "normalized_mean": ratio,
                "approx_propagated_sd": err, "mean_cell": r.mean_cell, "sd_cell": r.sd_cell,
            })
    return output


def validate(records: list[Record], normalized: list[dict[str, object]]) -> list[str]:
    issues: list[str] = []
    expected = {"Ecoli_main": 4, "PAO1_main": 4, "T5_Ecoli": 4}
    for dataset, n in expected.items():
        for parameter in ("ATP-associated luminescence", "OD600"):
            subset = [r for r in records if r.dataset == dataset and r.parameter == parameter]
            if len(subset) != n * 3:
                issues.append(f"Expected {n*3} records for {dataset}/{parameter}; found {len(subset)}")
            for construct in sorted({r.construct_id for r in subset}):
                times = sorted(r.time_min for r in subset if r.construct_id == construct)
                if times != list(TIMES):
                    issues.append(f"Incorrect time points for {dataset}/{parameter}/{construct}: {times}")
                if any(r.mean <= 0 for r in subset if r.construct_id == construct and r.time_min == 0):
                    issues.append(f"Non-positive baseline for {dataset}/{parameter}/{construct}")
    for row in normalized:
        if row["time_min"] == 0 and not math.isclose(float(row["normalized_mean"]), 1.0, abs_tol=1e-12):
            issues.append(f"Baseline did not normalize to 1.0: {row}")

    # Explicit numeric checks required by the task.
    checks = [
        ("Ecoli_main", "ATP-associated luminescence", "pGp19+ARA", 30, 1752558 / 7017464, 1e-12),
        ("Ecoli_main", "ATP-associated luminescence", "pGp19+ARA", 120, 2214309 / 7017464, 1e-12),
        ("PAO1_main", "ATP-associated luminescence", "pGp19+ARA", 120, 6287668 / 2842398, 1e-12),
        ("PAO1_main", "ATP-associated luminescence", "pStr1+ARA", 120, 18337728 / 3272607, 1e-12),
    ]
    for dataset, parameter, construct, time, expected_value, tol in checks:
        found = [r for r in normalized if r["dataset"] == dataset and r["parameter"] == parameter
                 and r["construct_id"] == construct and r["time_min"] == time]
        if len(found) != 1 or not math.isclose(float(found[0]["normalized_mean"]), expected_value, rel_tol=tol, abs_tol=tol):
            issues.append(f"Numeric check failed for {dataset}/{construct}/{time}: {found}")
    if not any(r.raw_header == "Cp19+ARA" for r in records):
        issues.append("Expected PAO1 ATP workbook header Cp19+ARA was not found")
    return issues


def _write_csv(path: Path, rows: list[dict[str, object]], fields: list[str]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows({field: row.get(field) for field in fields} for row in rows)


def export_tables(output_dir: Path, records: list[Record], normalized: list[dict[str, object]]) -> None:
    processed = [{
        "dataset": r.dataset, "organism": r.organism, "parameter": r.parameter,
        "construct_id": r.construct_id, "raw_header": r.raw_header,
        "condition_label": r.condition_label, "arabinose": r.arabinose,
        "time_min": r.time_min, "raw_mean": r.mean, "raw_sd": r.sd,
        "mean_cell": r.mean_cell, "sd_cell": r.sd_cell,
    } for r in records]
    _write_csv(output_dir / "Figure3CD_processed_data.csv", processed, list(processed[0]))
    fields = ["dataset", "organism", "parameter", "construct_id", "raw_header", "condition_label",
              "arabinose", "time_min", "raw_mean", "raw_sd", "baseline_mean", "normalized_mean",
              "approx_propagated_sd", "mean_cell", "sd_cell"]
    _write_csv(output_dir / "Figure3CD_normalized_means.csv", normalized, fields)

    # Exact data used by the four final Figure 3C/3D panels.  T5 records are
    # intentionally excluded because they are not part of the final panels.
    final_rows = [row for row in normalized if row["dataset"] in {"Ecoli_main", "PAO1_main"}]
    final_fields = ["dataset", "organism", "parameter", "construct_id", "raw_header",
                    "condition_label", "arabinose", "time_min", "raw_mean", "raw_sd",
                    "baseline_mean", "normalized_mean", "approx_propagated_sd",
                    "mean_cell", "sd_cell"]
    _write_csv(output_dir / "Figure3CD_final_graph_data.csv", final_rows, final_fields)


def quality_report(path: Path, records: list[Record], normalized: list[dict[str, object]], issues: list[str]) -> None:
    missing_sd = [r for r in records if r.sd is None]
    zero_sd = [r for r in records if r.sd == 0]
    pao1_control_zero = [r for r in records if r.dataset == "PAO1_main" and r.parameter == "ATP-associated luminescence"
                         and r.construct_id == "pStr1+ARA" and r.time_min == 120 and r.sd == 0]
    lines = [
        "Figure 3C/3D normalized time-course quality-control report",
        "",
        "Status: PASS" if not issues else "Status: REVIEW REQUIRED",
        "",
        "Checks:",
        f"- records loaded: {len(records)}",
        f"- normalized rows: {len(normalized)}",
        "- default normalization: each condition's own reported 0-min mean",
        "- raw values: preserved in Figure3CD_processed_data.csv; no imputation performed",
        "- significance tests/markers: none generated",
        "- T5 conditions: isolated to FigureS_T5_Gp008_normalized outputs",
        "",
        "Known data-quality notes:",
        "- PAO1 ATP Gp19 and Gp19+Ara baselines differ (2,946,001 vs 2,842,398); each was normalized to its own baseline. Verify the source measurements.",
        "- PAO1 control ATP SD at 120 min is reported as zero; preserved and flagged for review." if pao1_control_zero else "- PAO1 control ATP SD at 120 min was not zero in the parsed workbook.",
        "- Approximate propagated uncertainty, when requested, treats time-point and baseline summary uncertainties as independent; pairing/correlation may make it inaccurate.",
        "- SD is not interpreted as zero when the workbook cell is blank.",
        "",
        "Missing SD records:",
    ]
    lines += [f"- {r.dataset}/{r.parameter}/{r.raw_header}/{r.time_min} min ({r.sd_cell})" for r in missing_sd] or ["- none"]
    lines += ["", "Zero SD records (review):"]
    lines += [f"- {r.dataset}/{r.parameter}/{r.raw_header}/{r.time_min} min = 0 ({r.sd_cell})" for r in zero_sd] or ["- none"]
    lines += ["", "Automated numeric checks:",
              "- E. coli pGp19+Ara ATP at 30 min = 1,752,558 / 7,017,464",
              "- E. coli pGp19+Ara ATP at 120 min = 2,214,309 / 7,017,464",
              "- PAO1 pGp19+Ara ATP at 120 min = 6,287,668 / 2,842,398",
              "- PAO1 pStr1+Ara ATP at 120 min = 18,337,728 / 3,272,607",
              ""]
    if issues:
        lines += ["Validation issues:"] + [f"- {issue}" for issue in issues]
    else:
        lines += ["Validation issues:", "- none"]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _style_axis(ax: plt.Axes, ylabel: str | None, show_xlabel: bool, ylim: tuple[float, float] | None = None) -> None:
    ax.set_xlim(-3, 123)
    ax.set_xticks(TIMES)
    if ylim is not None:
        ax.set_ylim(*ylim)
    if show_xlabel:
        ax.set_xlabel("Time after induction (min)", fontsize=8)
    else:
        ax.set_xlabel("")
    if ylabel:
        ax.set_ylabel(ylabel + "\n(fold change from 0 min)", fontsize=8)
    else:
        ax.set_ylabel("")
    ax.tick_params(axis="both", labelsize=7, width=0.7, length=3)
    for spine in ax.spines.values():
        spine.set_linewidth(0.7)
    ax.axhline(1.0, color="#B7B7B7", linewidth=0.7, zorder=0)
    ax.grid(False)


def _plot_panel(ax: plt.Axes, rows: list[dict[str, object]], parameter: str,
                uncertainty: str, show_xlabel: bool, legend_handles: dict[str, object]) -> None:
    _style_axis(ax, "Relative " + parameter, show_xlabel)
    family_by_condition = {
        "pStr1": "pStr1", "pStr1+ARA": "pStr1", "pGp19": "pGp19", "pGp19+ARA": "pGp19",
        "33": "p33", "33+ARA": "p33", "33-008": "Gp008", "33-008+Ara": "Gp008",
    }
    for family in ("pStr1", "pGp19", "p33", "Gp008"):
      for arabinose in ("−Ara", "+Ara"):
        subset = [r for r in rows if family_by_condition.get(str(r["construct_id"])) == family
                  and r["arabinose"] == arabinose and r["parameter"] == parameter]
        if not subset:
            continue
        subset.sort(key=lambda r: int(r["time_min"]))
        x = np.array([r["time_min"] for r in subset], dtype=float)
        y = np.array([r["normalized_mean"] for r in subset], dtype=float)
        err = [r["approx_propagated_sd"] for r in subset]
        family_color = COLORS[family]
        label = str(subset[0]["condition_label"])
        linestyle = "--" if arabinose == "−Ara" else "-"
        linewidth = 2.0 if family in {"pGp19", "Gp008"} and linestyle == "-" else 1.6
        marker = "o" if family in {"pStr1", "p33"} else "s"
        kwargs = dict(color=family_color, linestyle=linestyle, linewidth=linewidth, marker=marker,
                      markersize=4.2, markerfacecolor="white", markeredgewidth=1.0, label=label, zorder=3)
        has_nonbaseline_error = uncertainty == "propagated" and any(v is not None for v in err[1:])
        if has_nonbaseline_error:
            # Missing SDs remain missing in the tables and are rendered without
            # an error bar; they are never converted to zero uncertainty.
            kwargs["yerr"] = np.array([0.0 if v is None else float(v) for v in err])
            kwargs["capsize"] = 2.0
            kwargs["elinewidth"] = 0.7
        container = ax.errorbar(x, y, **kwargs) if has_nonbaseline_error else ax.plot(x, y, **kwargs)[0]
        legend_handles[label] = container


def _figure(rows: list[dict[str, object]], title: str, filename_stem: str, output_dir: Path,
            uncertainty: str, panel_labels: tuple[str, str] = ("C", "D"), combined: bool = False) -> None:
    plt.rcParams.update({"font.family": FONT, "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42})
    if combined:
        fig, axes = plt.subplots(2, 2, figsize=(3.50, 3.55), sharex="col", constrained_layout=False)
        groups = [("E. coli", "Ecoli_main"), ("P. aeruginosa PAO1", "PAO1_main")]
        handles: dict[str, object] = {}
        for col, (organism, dataset) in enumerate(groups):
            part = [r for r in rows if r["dataset"] == dataset]
            _plot_panel(axes[0, col], part, "ATP-associated luminescence", uncertainty, False, handles)
            _plot_panel(axes[1, col], part, "OD600", uncertainty, True, handles)
            axes[0, col].set_title(organism, fontsize=8.5, pad=2)
            axes[0, col].text(-0.18, 1.08, panel_labels[col], transform=axes[0, col].transAxes, fontsize=11, fontweight="bold")
        axes[0, 0].set_ylabel("Relative ATP-associated\nluminescence\n(fold change from 0 min)", fontsize=7.0)
        axes[1, 0].set_ylabel("Relative OD600\n(fold change from 0 min)", fontsize=7.5)
        axes[0, 1].set_ylabel("")
        axes[1, 1].set_ylabel("")
        fig.subplots_adjust(left=0.19, right=0.98, top=0.68, bottom=0.16, hspace=0.50, wspace=0.34)
    else:
        fig, axes = plt.subplots(2, 1, figsize=(3.45, 5.0), sharex=True, constrained_layout=False)
        handles = {}
        _plot_panel(axes[0], rows, "ATP-associated luminescence", uncertainty, False, handles)
        _plot_panel(axes[1], rows, "OD600", uncertainty, True, handles)
        fig.subplots_adjust(left=0.20, right=0.98, top=0.85, bottom=0.13, hspace=0.38)
        axes[0].text(-0.14, 1.08, panel_labels[0], transform=axes[0].transAxes, fontsize=11, fontweight="bold")
        axes[1].text(-0.14, 1.08, panel_labels[1], transform=axes[1].transAxes, fontsize=11, fontweight="bold")
    if uncertainty == "propagated":
        title += " (approx. propagated uncertainty preview)"
    fig.suptitle(title, fontsize=9.5, y=0.98)
    if handles:
        ordered = list(handles)
        fig.legend([handles[k] for k in ordered], ordered, loc="upper center", bbox_to_anchor=(0.5, 0.875),
                   ncol=2, frameon=False, fontsize=7, handlelength=2.8, columnspacing=1.2)
    suffix = "_propagated" if uncertainty == "propagated" else ""
    stem = filename_stem + suffix
    for ext, kwargs in (("svg", {}), ("pdf", {}), ("png", {"dpi": 600})):
        fig.savefig(output_dir / f"{stem}.{ext}", bbox_inches="tight", **kwargs)
    plt.close(fig)


MODULAR_Y_LIMITS = {
    ("Ecoli_main", "ATP-associated luminescence"): (0.0, 3.0),
    ("PAO1_main", "ATP-associated luminescence"): (0.0, 9.0),
    ("Ecoli_main", "OD600"): (0.0, 3.0),
    ("PAO1_main", "OD600"): (0.0, 6.0),
    # T5 propagated intervals reach 5.660 (ATP) and 3.788 (OD600); the
    # rounded upper limits leave a small margin above the largest whisker.
    ("T5_Ecoli", "ATP-associated luminescence"): (0.0, 6.0),
    ("T5_Ecoli", "OD600"): (0.0, 4.0),
}


def _modular_panel(rows: list[dict[str, object]], dataset: str, parameter: str,
                   output_dir: Path, filename_stem: str, uncertainty: str) -> None:
    """Export one title-free, label-free plot panel at a fixed physical size."""
    plt.rcParams.update({"font.family": FONT, "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42})
    fig, ax = plt.subplots(figsize=(3.45, 2.35), constrained_layout=False)
    _style_axis(ax, None, False, MODULAR_Y_LIMITS[(dataset, parameter)])
    _plot_panel(ax, [r for r in rows if r["dataset"] == dataset], parameter, uncertainty, False, {})
    # _plot_panel styles the axis as well; restore the modular no-label style
    # after drawing so this remains true if its internals evolve.
    _style_axis(ax, None, False, MODULAR_Y_LIMITS[(dataset, parameter)])
    fig.subplots_adjust(left=0.08, right=0.98, top=0.98, bottom=0.12)
    suffix = "_propagated" if uncertainty == "propagated" else ""
    for ext, kwargs in (("svg", {}), ("pdf", {}), ("png", {"dpi": 600})):
        # Keep the fixed figsize intact so all four panels have identical
        # physical dimensions for manual assembly.
        fig.savefig(output_dir / f"{filename_stem}{suffix}.{ext}", facecolor="white", **kwargs)
    plt.close(fig)


def _shared_legend(output_dir: Path, uncertainty: str, t5: bool = False) -> None:
    """Export the main-figure legend as a standalone white-background image."""
    plt.rcParams.update({"font.family": FONT, "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42})
    if t5:
        specs = [
            ("p33 −Ara", COLORS["p33"], "--", "o", 1.6),
            ("p33 +Ara", COLORS["p33"], "-", "o", 1.6),
            ("p33-Gp008 −Ara", COLORS["Gp008"], "--", "s", 1.6),
            ("p33-Gp008 +Ara", COLORS["Gp008"], "-", "s", 2.0),
        ]
    else:
        specs = [
            ("pStr1 −Ara", COLORS["pStr1"], "--", "o", 1.6),
            ("pStr1 +Ara", COLORS["pStr1"], "-", "o", 1.6),
            ("pGp19 −Ara", COLORS["pGp19"], "--", "s", 1.6),
            ("pGp19 +Ara", COLORS["pGp19"], "-", "s", 2.0),
        ]
    handles = [Line2D([0], [0], color=color, linestyle=style, linewidth=width,
                      marker=marker, markersize=4.2, markerfacecolor="white",
                      markeredgewidth=1.0, label=label)
               for label, color, style, marker, width in specs]
    fig = plt.figure(figsize=(3.45, 0.72), facecolor="white")
    fig.legend(handles=handles, labels=[h.get_label() for h in handles], loc="center",
               ncol=2, frameon=False, fontsize=7.5, handlelength=2.8,
               columnspacing=1.2, handletextpad=0.5)
    suffix = "_propagated" if uncertainty == "propagated" else ""
    legend_stem = "FigureS_T5_Gp008_shared_legend" if t5 else "Figure3CD_shared_legend"
    for ext, kwargs in (("svg", {}), ("pdf", {}), ("png", {"dpi": 600})):
        fig.savefig(output_dir / f"{legend_stem}{suffix}.{ext}",
                    bbox_inches="tight", pad_inches=0.04, facecolor="white", **kwargs)
    plt.close(fig)


def _remove_legacy_plot_exports(output_dir: Path) -> None:
    """Remove only plot files produced by the superseded monolithic renderer."""
    stems = ["Figure3C_Ecoli_normalized", "Figure3D_PAO1_normalized",
             "Figure3CD_combined", "FigureS_T5_Gp008_normalized"]
    for stem in stems:
        for suffix in ("", "_propagated"):
            for ext in ("svg", "pdf", "png"):
                target = output_dir / f"{stem}{suffix}.{ext}"
                if target.exists():
                    target.unlink()


def _generate_modular_outputs(main: list[dict[str, object]], output_dir: Path, uncertainty: str) -> None:
    _modular_panel(main, "Ecoli_main", "ATP-associated luminescence", output_dir,
                   "Figure3C_Ecoli_ATP", uncertainty)
    _modular_panel(main, "Ecoli_main", "OD600", output_dir,
                   "Figure3C_Ecoli_OD600", uncertainty)
    _modular_panel(main, "PAO1_main", "ATP-associated luminescence", output_dir,
                   "Figure3D_PAO1_ATP", uncertainty)
    _modular_panel(main, "PAO1_main", "OD600", output_dir,
                   "Figure3D_PAO1_OD600", uncertainty)
    _shared_legend(output_dir, uncertainty)
    _modular_panel(main, "T5_Ecoli", "ATP-associated luminescence", output_dir,
                   "FigureS_T5_Gp008_ATP", uncertainty)
    _modular_panel(main, "T5_Ecoli", "OD600", output_dir,
                   "FigureS_T5_Gp008_OD600", uncertainty)
    _shared_legend(output_dir, uncertainty, t5=True)


def generate(input_path: Path, output_dir: Path, uncertainty: str = "none", export: tuple[str, ...] = ("svg", "pdf", "png")) -> list[str]:
    # ``export`` is accepted for CLI compatibility; all three requested formats
    # are emitted because they are the required deliverables.
    del export
    output_dir.mkdir(parents=True, exist_ok=True)
    _remove_legacy_plot_exports(output_dir)
    records = load_records(input_path)
    normalized = normalize(records, uncertainty="propagated" if uncertainty == "propagated" else "none")
    issues = validate(records, normalized)
    export_tables(output_dir, records, normalized)
    quality_report(output_dir / "Figure3CD_quality_report.txt", records, normalized, issues)
    if issues:
        raise ValueError("Validation failed: " + "; ".join(issues))
    _generate_modular_outputs(normalized, output_dir, uncertainty)
    return issues


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--normalization", choices=["baseline"], default="baseline")
    parser.add_argument("--uncertainty", choices=["none", "propagated"], default="none")
    parser.add_argument("--export", nargs="+", choices=["svg", "pdf", "png"], default=["svg", "pdf", "png"])
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        generate(args.input, args.output_dir, args.uncertainty, tuple(args.export))
    except Exception as exc:  # provide a concise CLI error while retaining tracebacks for tests/importers
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    print(f"Generated Figure 3C/3D outputs in {args.output_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
