#!/usr/bin/env python3
"""
Figure 1A - growth curves of P. aeruginosa PAO1 and E. coli DH5a expressing
phiKZ early proteins (pBAD, -/+ 0.2% arabinose).

Reads mean/SD time series from "Fig 1A raw data.xlsx" (sheets "PAO", "E coli")
and exports a compact 2-panel figure plus a separate shared legend.

Encoding:
    color      = construct (empty vector dark gray, Gp10 orange, Gp19 teal,
                 all other early proteins light gray)
    line style = induction (solid +0.2% Ara, dashed -Ara)
    SD bands   = only for empty vector, Gp10, Gp19

Data repair:
    Some cells were stored as text like "01,01,2654" (a corrupted decimal).
    They are decoded as 1.2654; every repair is listed in the quality report.

Outputs (file names carry the Excel sheet name):
    Figure1A_growth_curves_PAO.*, Figure1A_growth_curves_E_coli.*   (default)
    Figure1A_growth_curves.*  (2-panel, only with --layout combined/both)
    Figure1A_legend.*, Figure1A_legend_vertical.*
    Axis titles are off by default (--axis-titles to add them).

Usage:
    python generate_figure1a.py --input "Fig 1A raw data.xlsx" --output-dir results/Fig1A
"""

import argparse
import csv
import datetime
import os
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import FormatStrFormatter, MultipleLocator  # noqa: E402
import openpyxl  # noqa: E402

MM_PER_INCH = 25.4

PANELS = [
    ("PAO", "P. aeruginosa PAO1"),
    ("E coli", "E. coli DH5α"),
]

C_VECTOR = "#4A4F55"
C_GP10 = "#D9822B"
C_GP19 = "#00838A"
C_OTHER = "#C9CDD1"

HIGHLIGHT = {
    "str": ("Empty vector", C_VECTOR),
    "gp10": ("Gp10", C_GP10),
    "gp19": ("Gp19", C_GP19),
}
# Overlay order: control first, then Gp10, then Gp19 on top.
HIGHLIGHT_ORDER = ["str", "gp10", "gp19"]

LS_ARA = "-"
LS_NOARA = (0, (3.2, 1.8))

CORRUPT_RE = re.compile(r"^\s*0?1,0?1,(\d+)\s*$")


def parse_value(val, repairs, where):
    if val is None:
        return None
    if isinstance(val, (int, float)):
        return float(val)
    s = str(val).strip()
    m = CORRUPT_RE.match(s)
    if m:
        fixed = float("1." + m.group(1))
        repairs.append((*where, s, fixed))
        return fixed
    try:
        return float(s.replace(",", "."))
    except ValueError:
        repairs.append((*where, s, None))
        return None


def read_sheet(ws, sheet, repairs):
    """Return times and {construct: {'ara'|'noara': (mean[], sd[])}}."""
    rows = list(ws.iter_rows(values_only=True))
    labels = rows[1]
    data_rows = [r for r in rows[2:] if r[0] is not None]
    times = [float(r[0]) for r in data_rows]
    out = {}
    for c in range(1, len(labels)):
        lab = labels[c]
        if lab is None:
            continue
        lab = str(lab).strip().lower()
        ara = lab.endswith("+ara")
        base = lab.replace("+ara", "").strip()
        means = [parse_value(r[c], repairs, (sheet, lab, "mean", r[0])) for r in data_rows]
        sds = [parse_value(r[c + 1], repairs, (sheet, lab, "SD", r[0])) for r in data_rows]
        out.setdefault(base, {})["ara" if ara else "noara"] = (means, sds)
    return times, out


def set_style(font_size):
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "font.size": font_size,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
        "xtick.labelsize": font_size,
        "ytick.labelsize": font_size,
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "figure.facecolor": "white",
        "savefig.facecolor": "white",
    })


def clean(times, ys):
    pts = [(t, y) for t, y in zip(times, ys) if y is not None]
    return [p[0] for p in pts], [p[1] for p in pts]


def draw_panel(ax, times, data, args, show_ylabel):
    # 1) background: all other early proteins, light gray, thin
    for base in sorted(data):
        if base in HIGHLIGHT:
            continue
        for cond, ls in (("noara", LS_NOARA), ("ara", LS_ARA)):
            if cond in data[base]:
                t, m = clean(times, data[base][cond][0])
                ax.plot(t, m, color=C_OTHER, lw=0.6, ls=ls, zorder=1,
                        solid_capstyle="round", dash_capstyle="round")

    # 2) overlay: control, Gp10, Gp19 with SD bands
    for base in HIGHLIGHT_ORDER:
        if base not in data:
            continue
        _, color = HIGHLIGHT[base]
        for cond, ls in (("noara", LS_NOARA), ("ara", LS_ARA)):
            if cond not in data[base]:
                continue
            means, sds = data[base][cond]
            pts = [(t, m, s or 0.0) for t, m, s in zip(times, means, sds) if m is not None]
            t = [p[0] for p in pts]
            m = [p[1] for p in pts]
            lo = [p[1] - p[2] for p in pts]
            hi = [p[1] + p[2] for p in pts]
            ax.fill_between(t, lo, hi, color=color, alpha=0.16, lw=0, zorder=2)
            ax.plot(t, m, color=color, lw=1.4, ls=ls, zorder=3,
                    solid_capstyle="round", dash_capstyle="round")

    ax.set_xlim(0, 12)
    ax.set_xticks(range(0, 13, 2))
    ax.set_ylim(args.ymin, args.ymax)
    ax.yaxis.set_major_locator(MultipleLocator(args.ystep))
    ax.yaxis.set_major_formatter(FormatStrFormatter("%.1f"))
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    if args.axis_titles:
        ax.set_xlabel("Time (h)", labelpad=2)
        if show_ylabel:
            ax.set_ylabel(r"OD$_{600}$", labelpad=3)
    if not show_ylabel:
        ax.tick_params(labelleft=False)


def strain_label(ax, text, font_size):
    genus, rest = text.split(" ", 1)
    species, *strain = rest.split(" ")
    ax.text(0.03, 0.98, rf"$\it{{{genus}}}$ $\it{{{species}}}$ " + " ".join(strain),
            transform=ax.transAxes, ha="left", va="top", fontsize=font_size)


def make_figure(sheets, args):
    set_style(args.font_size)
    fig, axes = plt.subplots(1, 2, figsize=(args.width_mm / MM_PER_INCH,
                                            args.height_mm / MM_PER_INCH),
                             sharey=True)
    for i, (ax, (sheet, name)) in enumerate(zip(axes, PANELS)):
        times, data = sheets[sheet]
        draw_panel(ax, times, data, args, show_ylabel=(i == 0))
        if args.strain_labels:
            strain_label(ax, name, args.font_size)
    fig.subplots_adjust(left=0.13 if args.axis_titles else 0.09, right=0.98,
                        top=0.97, bottom=0.2 if args.axis_titles else 0.12, wspace=0.12)
    return fig


def make_single(sheets, sheet, name, args):
    set_style(args.font_size)
    fig, ax = plt.subplots(figsize=(args.single_width_mm / MM_PER_INCH,
                                    args.height_mm / MM_PER_INCH))
    times, data = sheets[sheet]
    draw_panel(ax, times, data, args, show_ylabel=True)
    if args.strain_labels:
        strain_label(ax, name, args.font_size)
    # Fixed margins in mm so both single panels have identical plot areas.
    w, h = args.single_width_mm, args.height_mm
    left = (12 if args.axis_titles else 8) / w
    bottom = (10 if args.axis_titles else 6) / h
    fig.subplots_adjust(left=left, right=1 - 2.5 / w, top=1 - 1.5 / h, bottom=bottom)
    return fig


def make_legend(args, vertical):
    """Two titled blocks: color = construct, line style = induction.

    Line-style keys are drawn thin and black (not dark gray) so they cannot be
    read as a second "Empty vector" entry.
    """
    set_style(args.font_size)
    construct = [Line2D([], [], color=c, lw=1.4, label=n)
                 for n, c in (HIGHLIGHT[k] for k in HIGHLIGHT_ORDER)]
    construct.append(Line2D([], [], color=C_OTHER, lw=1.0, label="Other early proteins"))
    induction = [
        Line2D([], [], color="black", lw=0.8, ls=LS_ARA, label="+0.2% arabinose"),
        Line2D([], [], color="black", lw=0.8, ls=LS_NOARA, label="− arabinose"),
    ]
    kw = dict(frameon=False, handlelength=2.4, handletextpad=0.5, columnspacing=1.4,
              labelspacing=0.35, borderaxespad=0, borderpad=0,
              title_fontsize=args.font_size, alignment="left")

    fig = plt.figure(figsize=(4, 4))
    leg1 = fig.legend(handles=construct, title="Construct", loc="upper left",
                      bbox_to_anchor=(0, 1), ncol=1 if vertical else len(construct), **kw)
    fig.canvas.draw()
    box = leg1.get_window_extent().transformed(fig.transFigure.inverted())
    gap = 0.035 if vertical else 0.04
    anchor = (0, box.y0 - gap) if vertical else (box.x1 + gap, 1)
    leg2 = fig.legend(handles=induction, title="Arabinose", loc="upper left",
                      bbox_to_anchor=anchor, ncol=1 if vertical else len(induction), **kw)
    return fig, [leg1, leg2]


def save(fig, base, formats, **kw):
    for fmt in formats:
        fig.savefig(f"{base}.{fmt}", dpi=600 if fmt == "png" else None, **kw)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input", default="Fig 1A raw data.xlsx")
    p.add_argument("--output-dir", default=os.path.join("results", "Fig1A"))
    p.add_argument("--width-mm", type=float, default=120)
    p.add_argument("--height-mm", type=float, default=50)
    p.add_argument("--single-width-mm", type=float, default=62,
                   help="Width of each separately exported panel.")
    p.add_argument("--font-size", type=float, default=7.5)
    p.add_argument("--ymin", type=float, default=0.0)
    p.add_argument("--ymax", type=float, default=2.0)
    p.add_argument("--ystep", type=float, default=0.5)
    p.add_argument("--axis-titles", action="store_true",
                   help="Add 'Time (h)' / 'OD600' axis titles (off by default; added in layout).")
    p.add_argument("--strain-labels", action="store_true",
                   help="Small italic strain label in each panel corner (off by default).")
    p.add_argument("--layout", choices=["single", "combined", "both"], default="single",
                   help="single = one file per sheet (default), combined = 2-panel figure.")
    p.add_argument("--export", nargs="+", default=["svg", "pdf", "png"])
    args = p.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)
    wb = openpyxl.load_workbook(args.input, data_only=True)
    repairs = []
    sheets = {s: read_sheet(wb[s], s, repairs) for s, _ in PANELS}

    out = lambda n: os.path.join(args.output_dir, n)  # noqa: E731
    if args.layout in ("combined", "both"):
        save(make_figure(sheets, args), out("Figure1A_growth_curves"), args.export)
    if args.layout in ("single", "both"):
        for sheet, name in PANELS:
            tag = sheet.replace(" ", "_")
            save(make_single(sheets, sheet, name, args), out(f"Figure1A_growth_curves_{tag}"),
                 args.export)
    for vertical, suffix in ((False, ""), (True, "_vertical")):
        fig, legs = make_legend(args, vertical)
        save(fig, out(f"Figure1A_legend{suffix}"), args.export,
             bbox_inches="tight", bbox_extra_artists=legs, pad_inches=0.02)

    with open(out("Figure1A_processed_data.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["strain_sheet", "construct", "arabinose", "time_h", "mean_OD600", "SD"])
        for s, _ in PANELS:
            times, data = sheets[s]
            for base in sorted(data):
                for cond in ("noara", "ara"):
                    if cond in data[base]:
                        m, sd = data[base][cond]
                        for t, a, b in zip(times, m, sd):
                            w.writerow([s, base, "+0.2%" if cond == "ara" else "-", t, a, b])

    with open(out("Figure1A_quality_report.txt"), "w", encoding="utf-8") as f:
        f.write(f"Figure 1A quality report - {datetime.datetime.now():%Y-%m-%d %H:%M}\n")
        f.write(f"Input: {os.path.abspath(args.input)}\n")
        f.write(f"Size: {args.width_mm} x {args.height_mm} mm; font {args.font_size} pt; "
                f"y {args.ymin}-{args.ymax}\n\n")
        f.write("Constructs per sheet:\n")
        for s, _ in PANELS:
            f.write(f"  {s}: {', '.join(sorted(sheets[s][1]))}\n")
        f.write("  ('str' = empty vector control)\n\n")
        f.write(f"Repaired / unreadable cells: {len(repairs)}\n")
        for sheet, lab, kind, t, raw, fixed in repairs:
            f.write(f"  {sheet:7s} {lab:10s} {kind:4s} t={t:>4} h  '{raw}' -> {fixed}\n")
        f.write("\nPlease verify the repaired values against the original plate-reader export.\n")
        f.write("SD bands: shown only for empty vector, Gp10, Gp19 (mean ± SD, alpha 0.16).\n")
    print(f"Done. {len(repairs)} cells repaired. Output: {os.path.abspath(args.output_dir)}")


if __name__ == "__main__":
    main()
