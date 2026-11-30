#!/usr/bin/env python3
"""
Figure 1B - relative E. coli DH5a cell length under Gp10 / Gp19 expression.

Reads summary statistics (mean, SD) from "Fig1 B raw data.xlsx", normalizes each
condition to its own empty-vector control (same protein experiment, same
arabinose condition), and exports a compact bar chart for placement to the
right of the transmitted-light microscopy images in Figure 1B.

Usage:
    python generate_figure1b.py \
        --input "Fig1 B raw data.xlsx" \
        --output-dir results \
        --uncertainty both \
        --width-mm 55 \
        --height-mm 95 \
        --export svg pdf png

Notes on uncertainty:
    The workbook contains only mean and SD per condition. The SD of a ratio
    cannot be recovered exactly from these summaries. The "propagated" mode
    shows a first-order approximation assuming independent numerator and
    denominator:  SD_R ~ R * sqrt((SD_A/A)^2 + (SD_B/B)^2).
    It is NOT an observed SD and must not be used for significance testing.
"""

import argparse
import csv
import datetime
import math
import os
import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from matplotlib.transforms import blended_transform_factory  # noqa: E402
import openpyxl  # noqa: E402

MM_PER_INCH = 25.4
SHEET_NAME = "Sheet1"

# Row in the worksheet -> (key, pattern the label in column A must match).
# Patterns tolerate spacing/case differences ("gp 19" vs "gp19 + ara").
ROW_MAP = {
    2: ("gp19_noara", r"^gp\s*19$"),
    3: ("gp19_ara", r"^gp\s*19\s*\+\s*ara$"),
    4: ("vec19_noara", r"^vector$"),
    5: ("vec19_ara", r"^vector\s*\+\s*ara$"),
    7: ("gp10_noara", r"^gp\s*10$"),
    8: ("gp10_ara", r"^gp\s*10\s*\+\s*ara$"),
    9: ("vec10_noara", r"^vector$"),
    10: ("vec10_ara", r"^vector\s*\+\s*ara$"),
}

# Plot order, numerator -> its own control, color, expected relative value.
CONDITIONS = [
    # id,           protein, induction, numerator,    denominator,   color,     expected
    ("Gp10_-Ara", "Gp10", "−Ara", "gp10_noara", "vec10_noara", "#E9B7A1", 0.927),
    ("Gp10_+Ara", "Gp10", "+Ara", "gp10_ara", "vec10_ara", "#C56B37", 1.073),
    ("Gp19_-Ara", "Gp19", "−Ara", "gp19_noara", "vec19_noara", "#A6D2C6", 1.587),
    ("Gp19_+Ara", "Gp19", "+Ara", "gp19_ara", "vec19_ara", "#007F86", 2.019),
]
EXPECTED_TOL = 0.005

# Bar geometry (data units): equal widths, slightly larger gap between groups.
BAR_WIDTH = 0.72
X_POS = [0.0, 1.0, 2.45, 3.45]

Y_MAX = 2.5
Y_TICKS = [0, 0.5, 1.0, 1.5, 2.0, 2.5]


class ValidationError(Exception):
    pass


# ----------------------------------------------------------------------------
# Data loading and validation
# ----------------------------------------------------------------------------
def load_workbook_data(path, log):
    if not os.path.isfile(path):
        raise ValidationError(f"Input file not found: {path}")
    wb = openpyxl.load_workbook(path, data_only=True, read_only=True)
    log.append(f"Workbook: {os.path.basename(path)}")
    log.append(f"Worksheets present: {wb.sheetnames}")
    if SHEET_NAME not in wb.sheetnames:
        raise ValidationError(f"Worksheet '{SHEET_NAME}' not found (found {wb.sheetnames}).")
    ws = wb[SHEET_NAME]
    log.append(f"[OK] Worksheet '{SHEET_NAME}' found.")

    data = {}
    errors = []
    for row, (key, pattern) in ROW_MAP.items():
        label = ws.cell(row=row, column=1).value
        mean = ws.cell(row=row, column=2).value
        sd = ws.cell(row=row, column=3).value
        label_norm = re.sub(r"\s+", " ", str(label or "")).strip().lower()
        if not re.match(pattern, label_norm):
            errors.append(f"Row {row}: label {label!r} does not match expected condition '{key}'.")
            continue
        for name, val in (("mean", mean), ("SD", sd)):
            if val is None:
                errors.append(f"Row {row} ({label!r}): {name} is missing.")
            elif not isinstance(val, (int, float)) or isinstance(val, bool) or not math.isfinite(val):
                errors.append(f"Row {row} ({label!r}): {name} is non-numeric ({val!r}).")
        if errors and errors[-1].startswith(f"Row {row} "):
            continue
        if mean <= 0:
            errors.append(f"Row {row} ({label!r}): mean must be positive (got {mean}).")
        if sd < 0:
            errors.append(f"Row {row} ({label!r}): SD must be nonnegative (got {sd}).")
        data[key] = {"row": row, "label": str(label).strip(), "mean": float(mean), "sd": float(sd)}
        log.append(f"[OK] B{row}/C{row}  {key:<12} label={str(label).strip()!r:<16} "
                   f"mean={mean:.6f}  SD={sd:.6f}")
    wb.close()

    if errors:
        raise ValidationError("Input data validation failed:\n  " + "\n  ".join(errors))
    log.append("[OK] All eight required conditions present; means > 0; SDs >= 0.")
    return data


def compute_ratios(data, log):
    results = []
    for cid, protein, induction, num_key, den_key, color, expected in CONDITIONS:
        num, den = data[num_key], data[den_key]
        # Control mapping check: control must sit in the same experiment block
        # (rows 2-5 for Gp19, 7-10 for Gp10) and share the arabinose condition.
        same_block = (num["row"] <= 5) == (den["row"] <= 5)
        same_ara = ("ara" in num["label"].lower()) == ("ara" in den["label"].lower())
        if not (same_block and same_ara and den_key.startswith("vec")):
            raise ValidationError(f"{cid}: invalid control mapping ({num_key} -> {den_key}).")

        r = num["mean"] / den["mean"]
        cv_a = num["sd"] / num["mean"]
        cv_b = den["sd"] / den["mean"]
        sd_r = r * math.sqrt(cv_a ** 2 + cv_b ** 2)
        if abs(r - expected) > EXPECTED_TOL:
            raise ValidationError(
                f"{cid}: relative length {r:.4f} differs from expected ~{expected} "
                f"by more than {EXPECTED_TOL}.")
        log.append(f"[OK] {cid:<10} = B{num['row']}/B{den['row']} = "
                   f"{num['mean']:.6f}/{den['mean']:.6f} = {r:.4f} "
                   f"(expected ~{expected}); approx. propagated SD = {sd_r:.4f}")
        results.append({
            "id": cid, "protein": protein, "induction": induction, "color": color,
            "num": num, "den": den, "ratio": r, "sd_prop": sd_r, "expected": expected,
        })

    # Each protein must use its own control set.
    dens10 = {res["den"]["row"] for res in results if res["protein"] == "Gp10"}
    dens19 = {res["den"]["row"] for res in results if res["protein"] == "Gp19"}
    if dens10 & dens19:
        raise ValidationError("Gp10 and Gp19 share a control denominator.")
    log.append(f"[OK] Gp10 controls: rows {sorted(dens10)}; Gp19 controls: rows {sorted(dens19)} "
               "(independent, no shared denominator).")
    return results


# ----------------------------------------------------------------------------
# Plotting
# ----------------------------------------------------------------------------
def set_style(font_size):
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
        "font.size": font_size,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
        "xtick.labelsize": font_size,
        "ytick.labelsize": font_size,
        "svg.fonttype": "none",  # keep text as text in SVG
        "pdf.fonttype": 42,      # embed TrueType, text stays editable in PDF
        "ps.fonttype": 42,
        "savefig.facecolor": "white",
        "figure.facecolor": "white",
    })


def make_figure(results, args, with_errors):
    w_in, h_in = args.width_mm / MM_PER_INCH, args.height_mm / MM_PER_INCH
    fig = plt.figure(figsize=(w_in, h_in))

    # Fixed physical margins (mm) so resizing changes only the plotting area,
    # not fonts, line widths or tick lengths.
    left_mm = 11.0 if args.ylabel else 7.0
    right_mm = 1.5
    top_mm = 2.0
    if args.no_xlabels:
        bottom_mm = 2.5
    else:
        bottom_mm = 9.5 if args.label_mode == "grouped" else 13.0
    ax = fig.add_axes([
        left_mm / args.width_mm,
        bottom_mm / args.height_mm,
        1 - (left_mm + right_mm) / args.width_mm,
        1 - (top_mm + bottom_mm) / args.height_mm,
    ])

    ratios = [r["ratio"] for r in results]
    colors = [r["color"] for r in results]
    ax.bar(X_POS, ratios, width=BAR_WIDTH, color=colors, edgecolor="none", zorder=2)

    if with_errors:
        ax.errorbar(X_POS, ratios, yerr=[r["sd_prop"] for r in results], fmt="none",
                    ecolor="black", elinewidth=0.6, capsize=2.0, capthick=0.6, zorder=4)

    # Reference line: corresponding empty-vector control = 1.0
    ax.axhline(1.0, color="#555555", linewidth=0.6, linestyle=(0, (3, 2)), zorder=3)

    ax.set_ylim(0, Y_MAX)
    ax.set_yticks(Y_TICKS)
    ax.set_yticklabels(["0", "0.5", "1.0", "1.5", "2.0", "2.5"])
    ax.set_xlim(X_POS[0] - 0.6, X_POS[-1] + 0.6)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.tick_params(axis="x", length=0)

    if args.ylabel:
        ax.set_ylabel(args.ylabel, fontsize=args.font_size, labelpad=3)

    if args.no_xlabels:
        ax.set_xticks([])
    elif args.label_mode == "grouped":
        ax.set_xticks(X_POS)
        ax.set_xticklabels([r["induction"] for r in results])
        ax.tick_params(axis="x", pad=2)
        trans = blended_transform_factory(ax.transData, ax.transAxes)
        offset = -(args.font_size * 1.25 + 4) / 72 * MM_PER_INCH / (
            args.height_mm - top_mm - bottom_mm)
        for protein in ("Gp10", "Gp19"):
            xs = [x for x, r in zip(X_POS, results) if r["protein"] == protein]
            ax.text(sum(xs) / len(xs), offset, protein, transform=trans,
                    ha="center", va="top", fontsize=args.font_size)
    else:  # single row of four full labels
        ax.set_xticks(X_POS)
        ax.set_xticklabels([f"{r['protein']} {r['induction']}" for r in results],
                           rotation=45, ha="right", rotation_mode="anchor")
        ax.tick_params(axis="x", pad=2)

    return fig


def make_legend(results, args):
    set_style(args.font_size)
    handles = [Patch(facecolor=r["color"], edgecolor="none",
                     label=f"{r['protein']} {r['induction']}") for r in results]
    handles.append(plt.Line2D([], [], color="#555555", linewidth=0.6, linestyle=(0, (3, 2)),
                              label="Empty vector (= 1.0)"))
    fig = plt.figure(figsize=(1, 1))
    leg = fig.legend(handles=handles, loc="center", frameon=False, ncol=1,
                     handlelength=1.2, handleheight=0.9, borderaxespad=0, borderpad=0.2)
    fig.canvas.draw()
    bb = leg.get_window_extent().transformed(fig.dpi_scale_trans.inverted())
    fig.set_size_inches(bb.width + 0.05, bb.height + 0.05)
    return fig


def save(fig, out_dir, stem, formats, dpi, written):
    for fmt in formats:
        path = os.path.join(out_dir, f"{stem}.{fmt}")
        kw = {"dpi": dpi} if fmt == "png" else {}
        fig.savefig(path, format=fmt, facecolor="white", **kw)
        written.append(path)
    plt.close(fig)


# ----------------------------------------------------------------------------
# Outputs: CSV and report
# ----------------------------------------------------------------------------
def write_csv(results, path):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow([
            "condition", "protein", "arabinose",
            "numerator_cell", "numerator_label", "numerator_mean_um", "numerator_sd_um",
            "control_cell", "control_label", "control_mean_um", "control_sd_um",
            "relative_length", "approx_propagated_sd", "uncertainty_note",
        ])
        for r in results:
            w.writerow([
                r["id"], r["protein"], "+" if r["induction"] == "+Ara" else "-",
                f"B{r['num']['row']}", r["num"]["label"], f"{r['num']['mean']:.6f}",
                f"{r['num']['sd']:.6f}",
                f"B{r['den']['row']}", r["den"]["label"], f"{r['den']['mean']:.6f}",
                f"{r['den']['sd']:.6f}",
                f"{r['ratio']:.4f}", f"{r['sd_prop']:.4f}",
                "first-order approximation assuming independence; not an observed SD",
            ])


def write_report(path, args, log, results, written):
    lines = [
        "Figure 1B - relative cell length: quality report",
        f"Generated: {datetime.datetime.now():%Y-%m-%d %H:%M:%S}",
        f"Script: {os.path.basename(__file__)}",
        f"Input: {os.path.abspath(args.input)}",
        f"Size: {args.width_mm} x {args.height_mm} mm; font {args.font_size} pt; "
        f"PNG {args.dpi} dpi; label mode '{args.label_mode}'",
        "",
        "== Validation ==",
        *log,
        "",
        "== Normalization ==",
        "Each condition is divided by the empty-vector control from the SAME experiment",
        "and the SAME arabinose condition. Gp10 and Gp19 use different controls.",
        "",
        f"{'Condition':<11}{'Formula':<10}{'Relative':>10}{'~SD (prop.)':>13}{'Expected':>10}",
    ]
    for r in results:
        lines.append(f"{r['id']:<11}{'B%d/B%d' % (r['num']['row'], r['den']['row']):<10}"
                     f"{r['ratio']:>10.4f}{r['sd_prop']:>13.4f}{r['expected']:>10.3f}")
    max_top = max(r["ratio"] + r["sd_prop"] for r in results)
    lines += [
        "",
        f"Highest bar + approx. SD = {max_top:.3f} (y-axis limit {Y_MAX}) -> "
        + ("[OK] fits" if max_top <= Y_MAX else "[WARN] exceeds axis"),
        "",
        "== Uncertainty caveats ==",
        "- Workbook holds only mean and SD per condition; no per-cell or per-replicate values.",
        "- The exact SD of the normalized ratio cannot be recovered from these summaries.",
        "- 'propagated_uncertainty' files show SD_R ~ R*sqrt((SD_A/A)^2 + (SD_B/B)^2),",
        "  assuming independent numerator and denominator. This is an approximation,",
        "  not observed biological variability, and is not used for significance tests.",
        "- No replicate-level data were simulated; no statistical tests were run.",
        "",
        "== Figure content ==",
        "- 4 bars (Gp10 -Ara, Gp10 +Ara, Gp19 -Ara, Gp19 +Ara), equal widths,",
        "  larger gap between protein groups; dashed reference line at y = 1.0.",
        "- Colors: Gp10 -Ara #E9B7A1, Gp10 +Ara #C56B37, Gp19 -Ara #A6D2C6, Gp19 +Ara #007F86.",
        "- No panel letter, title, value labels, significance marks or in-plot text.",
        f"- Y-axis title: {args.ylabel!r}" if args.ylabel else "- Y-axis title: none",
        "- X-axis condition labels: none" if args.no_xlabels else "- X-axis condition labels: shown",
        "",
        "== Files written ==",
        *[f"- {os.path.basename(p)}" for p in written],
        f"- {os.path.basename(path)}",
    ]
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")


# ----------------------------------------------------------------------------
def parse_args(argv=None):
    p = argparse.ArgumentParser(description="Generate Figure 1B relative cell-length bar chart.")
    p.add_argument("--input", default="Fig1 B raw data.xlsx")
    p.add_argument("--output-dir", default="results")
    p.add_argument("--uncertainty", choices=["none", "propagated", "both"], default="both")
    p.add_argument("--width-mm", type=float, default=55.0)
    p.add_argument("--height-mm", type=float, default=95.0)
    p.add_argument("--export", nargs="+", choices=["svg", "pdf", "png"],
                   default=["svg", "pdf", "png"])
    p.add_argument("--dpi", type=int, default=600)
    p.add_argument("--font-size", type=float, default=7.5, help="Tick/label size in pt (7-8).")
    p.add_argument("--label-mode", choices=["grouped", "single"], default="grouped",
                   help="grouped: -Ara/+Ara under each bar with Gp10/Gp19 below; "
                        "single: four full labels in one row.")
    p.add_argument("--ylabel", default="Relative cell length",
                   help="Y-axis title; pass an empty string to omit.")
    p.add_argument("--no-legend", action="store_true", help="Skip the separate legend files.")
    p.add_argument("--no-xlabels", action="store_true",
                   help="Omit x-axis condition labels (-Ara/+Ara, Gp10/Gp19).")
    p.add_argument("--suffix", default="",
                   help="Appended to every output file name, e.g. '_no_axis_labels'.")
    return p.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    if not 6.5 <= args.font_size <= 9:
        print(f"Warning: font size {args.font_size} pt is outside the 7-8 pt guideline.",
              file=sys.stderr)
    log = []
    try:
        data = load_workbook_data(args.input, log)
        results = compute_ratios(data, log)
    except ValidationError as e:
        sys.exit(f"ERROR: {e}")

    os.makedirs(args.output_dir, exist_ok=True)
    set_style(args.font_size)
    written = []

    if args.uncertainty in ("none", "both"):
        save(make_figure(results, args, with_errors=False), args.output_dir,
             "Figure1B_cell_length_mean" + args.suffix, args.export, args.dpi, written)
    if args.uncertainty in ("propagated", "both"):
        save(make_figure(results, args, with_errors=True), args.output_dir,
             "Figure1B_cell_length_propagated_uncertainty" + args.suffix, args.export, args.dpi, written)
    if not args.no_legend:
        save(make_legend(results, args), args.output_dir,
             "Figure1B_cell_length_legend" + args.suffix, args.export, args.dpi, written)

    csv_path = os.path.join(args.output_dir, f"Figure1B_cell_length_data{args.suffix}.csv")
    write_csv(results, csv_path)
    written.append(csv_path)

    report_path = os.path.join(args.output_dir, f"Figure1B_quality_report{args.suffix}.txt")
    write_report(report_path, args, log, results, written)

    for r in results:
        print(f"{r['id']:<10} {r['ratio']:.4f}  (~SD {r['sd_prop']:.4f})")
    print(f"Wrote {len(written) + 1} files to {os.path.abspath(args.output_dir)}")


if __name__ == "__main__":
    main()
