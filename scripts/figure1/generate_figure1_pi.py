#!/usr/bin/env python3
"""
Figure 1 - percentage of propidium iodide (PI)-positive cells after expression
of phage phiKZ proteins Gp10 and Gp19 in P. aeruginosa PAO1 and E. coli DH5alpha.

Reads mean fraction and SD (both 0-1) from "Fig 1 CD raw data.xlsx"
(worksheets PAO1 and DH5alpha), converts them to percent / percentage points,
and exports four independent grouped bar charts, a 2 x 2 preview, a separate
legend, tidy data tables and a quality-control report.

Usage:
    python generate_figure1_pi.py \
        --input "Fig 1 CD raw data.xlsx" \
        --output-dir results \
        --layout both \
        --errorbar-mode auto \
        --export svg pdf png

Error-bar modes (mean +/- SD is always plotted unchanged):
    auto      common y-axis 0-100 %, upper limit raised only if an upper SD limit
              exceeds 100 %. Lower whiskers below 0 % are cut by the axis at 0
              and listed in the QC report.
    fixed100  y-axis 0-100 %; every whisker cut by the axis is listed in the report.
    full      y-axis extended in both directions so every SD interval is visible.

PI staining reports compromised membrane integrity; the plotted values are
PI-positive cells, not necessarily irreversibly dead cells.
"""

import argparse
import csv
import datetime
import hashlib
import math
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
import openpyxl  # noqa: E402

MM_PER_INCH = 25.4

SPECIES = [
    # sheet,      key,        label for preview (mathtext italics)
    ("PAO1", "PAO1", r"$\mathit{P.}$ $\mathit{aeruginosa}$ PAO1"),
    ("DH5alpha", "DH5alpha", r"$\mathit{E.}$ $\mathit{coli}$ DH5" + "α"),
]
PROTEINS = ["Gp10", "Gp19"]

# Block layout shared by both sheets: (first row, column-A identifier, condition, induction)
BLOCKS = [
    (5, "gp10", "Gp10", "+Ara"),
    (9, None, "Gp10", "-Ara"),
    (13, "gp19", "Gp19", "+Ara"),
    (17, None, "Gp19", "-Ara"),
    (21, "контроль", "Empty vector", "+Ara"),
    (25, None, "Empty vector", "-Ara"),
]
INDUCTION_TEXT = {"+Ara": "на индукторе", "-Ara": "без индуктора"}
TIMES = [0, 1, 2, 3]

COLORS = {
    ("Empty vector", "-Ara"): "#D5D9DC",
    ("Empty vector", "+Ara"): "#747B83",
    ("Gp10", "-Ara"): "#E9B7A1",
    ("Gp10", "+Ara"): "#C56B37",
    ("Gp19", "-Ara"): "#A6D2C6",
    ("Gp19", "+Ara"): "#007F86",
}
ERR_COLOR = "#3A3F44"

# Expected 3-h values (percent) for numerical verification.
EXPECTED_3H = {
    ("PAO1", "Gp10", "+Ara"): 67.56879363748655,
    ("PAO1", "Gp19", "+Ara"): 81.36757793265262,
    ("PAO1", "Empty vector", "+Ara"): 0.5418072010413916,
    ("DH5alpha", "Gp10", "+Ara"): 54.32323888277977,
    ("DH5alpha", "Gp19", "+Ara"): 54.08020899310099,
    ("DH5alpha", "Empty vector", "+Ara"): 2.9021720869028458,
}
EXPECTED_TOL = 1e-6  # percentage points

# Bar geometry (data units): group centres at 0..3, equal within-group gaps,
# larger gap between time points.
BAR_WIDTH = 0.17
BAR_STEP = 0.195

# Fixed physical layout of one plot (mm). The plot area is identical in the
# individual exports and in the combined preview.
MARGIN_L, MARGIN_R, MARGIN_T, MARGIN_B = 8.5, 1.0, 3.0, 5.5
TITLE_EXTRA_L, TITLE_EXTRA_B = 4.5, 4.0


class ValidationError(Exception):
    pass


def unicode_minus(s):
    return s.replace("-Ara", "−Ara")


# ----------------------------------------------------------------------------
# Data loading and validation
# ----------------------------------------------------------------------------
def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def is_number(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)


def load_data(path, log):
    if not os.path.isfile(path):
        raise ValidationError(f"Input file not found: {path}")
    wb = openpyxl.load_workbook(path, data_only=True, read_only=True)
    log.append(f"Worksheets present: {wb.sheetnames}")
    missing = [s for s, _, _ in SPECIES if s not in wb.sheetnames]
    if missing:
        raise ValidationError(f"Missing worksheet(s): {missing}")
    log.append("[OK] Worksheets 'PAO1' and 'DH5alpha' present.")

    records, errors = [], []
    for sheet, species, _ in SPECIES:
        ws = wb[sheet]
        rows = {r: row for r, row in enumerate(ws.iter_rows(min_row=1, max_row=28,
                                                            max_col=7, values_only=True), 1)}
        for start, ident, condition, induction in BLOCKS:
            a = rows[start][0]
            if ident is not None and str(a or "").strip().lower() != ident:
                errors.append(f"{sheet}!A{start}: expected '{ident}', found {a!r}.")
            for col_idx, col in ((3, "D"), (6, "G")):
                txt = str(rows[start][col_idx] or "").strip().lower()
                if txt != INDUCTION_TEXT[induction]:
                    errors.append(f"{sheet}!{col}{start}: expected '{INDUCTION_TEXT[induction]}' "
                                  f"({induction}), found {rows[start][col_idx]!r}.")
            for i, t_expected in enumerate(TIMES):
                r = start + i
                t, mean, sd = rows[r][1], rows[r][2], rows[r][5]
                where = f"{sheet} row {r} ({condition} {induction})"
                bad = False
                for name, v, col in (("time", t, "B"), ("mean", mean, "C"), ("SD", sd, "F")):
                    if v is None:
                        errors.append(f"{where}: {name} ({col}{r}) is missing.")
                        bad = True
                    elif not is_number(v):
                        errors.append(f"{where}: {name} ({col}{r}) is non-numeric: {v!r}.")
                        bad = True
                if bad:
                    continue
                if t != t_expected:
                    errors.append(f"{where}: time {t} h, expected {t_expected} h.")
                if not 0 <= mean <= 1:
                    errors.append(f"{where}: mean fraction {mean} outside 0-1.")
                if sd < 0:
                    errors.append(f"{where}: SD {sd} is negative.")
                records.append({
                    "species": species, "sheet": sheet, "row": r,
                    "protein": "control" if condition == "Empty vector" else condition,
                    "condition": condition, "induction": induction, "time_h": int(t),
                    "mean_fraction": float(mean), "sd_fraction": float(sd),
                    "mean_percent": float(mean) * 100.0,
                    "sd_percentage_points": float(sd) * 100.0,
                })
    wb.close()
    if errors:
        raise ValidationError("Input data validation failed:\n  " + "\n  ".join(errors))

    # Completeness: every species x condition x induction has exactly 0,1,2,3 h.
    for _, species, _ in SPECIES:
        for _, _, condition, induction in BLOCKS:
            ts = sorted(r["time_h"] for r in records if r["species"] == species
                        and r["condition"] == condition and r["induction"] == induction)
            if ts != TIMES:
                raise ValidationError(f"{species} {condition} {induction}: time points {ts}.")
    log.append(f"[OK] {len(records)} observations: 2 species x 6 conditions x 4 time points; "
               "times exactly 0,1,2,3 h.")
    log.append("[OK] All means within 0-1 (fractions); all SDs >= 0; no missing values.")
    log.append("[OK] Column D and G induction descriptions match the expected row blocks "
               "('на индукторе' = +Ara, 'без индуктора' = -Ara).")

    # Conversion check (x100 applied exactly once).
    for r in records:
        if not (math.isclose(r["mean_percent"], r["mean_fraction"] * 100)
                and math.isclose(r["sd_percentage_points"], r["sd_fraction"] * 100)
                and r["mean_percent"] <= 100):
            raise ValidationError(f"Percent conversion error at {r['sheet']} row {r['row']}.")
    log.append("[OK] Mean and SD multiplied by 100 exactly once (all means <= 100 %).")

    # Numerical verification at 3 h.
    for (species, condition, induction), exp in EXPECTED_3H.items():
        got = get(records, species, condition, induction, 3)["mean_percent"]
        if abs(got - exp) > EXPECTED_TOL:
            raise ValidationError(f"3-h check failed: {species} {condition} {induction} = "
                                  f"{got!r} %, expected {exp!r} %.")
        log.append(f"[OK] 3 h {species:<8} {condition:<12} {induction}: {got:.10f} % "
                   f"(expected {exp:.10f} %)")
    return records


def get(records, species, condition, induction, t):
    (r,) = [x for x in records if x["species"] == species and x["condition"] == condition
            and x["induction"] == induction and x["time_h"] == t]
    return r


def plot_conditions(protein):
    return [("Empty vector", "-Ara"), ("Empty vector", "+Ara"),
            (protein, "-Ara"), (protein, "+Ara")]


# ----------------------------------------------------------------------------
# Axis limits and clipping report
# ----------------------------------------------------------------------------
def y_limits(records, mode):
    upper = max(r["mean_percent"] + r["sd_percentage_points"] for r in records)
    lower = min(r["mean_percent"] - r["sd_percentage_points"] for r in records)
    ymin, ymax = 0.0, 100.0
    if mode in ("auto", "full") and upper > 100:
        ymax = math.ceil(upper / 10) * 10
    if mode == "full" and lower < 0:
        ymin = math.floor(lower / 5) * 5
    return ymin, ymax


def clipping(records, ymin, ymax):
    out = []
    for r in records:
        lo = r["mean_percent"] - r["sd_percentage_points"]
        hi = r["mean_percent"] + r["sd_percentage_points"]
        if lo < ymin or hi > ymax:
            out.append((r, lo, hi))
    return out


# ----------------------------------------------------------------------------
# Plotting
# ----------------------------------------------------------------------------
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


def margins(args):
    left = MARGIN_L + (TITLE_EXTRA_L if args.axis_titles else 0)
    bottom = MARGIN_B + (TITLE_EXTRA_B if args.axis_titles else 0)
    return left, MARGIN_R, MARGIN_T, bottom


def draw_panel(ax, records, species, protein, ylim, args):
    conds = plot_conditions(protein)
    for i, (condition, induction) in enumerate(conds):
        offset = (i - (len(conds) - 1) / 2) * BAR_STEP
        xs = [t + offset for t in TIMES]
        rows = [get(records, species, condition, induction, t) for t in TIMES]
        means = [r["mean_percent"] for r in rows]
        sds = [r["sd_percentage_points"] for r in rows]
        ax.bar(xs, means, width=BAR_WIDTH, color=COLORS[(condition, induction)],
               edgecolor="none", zorder=2)
        ax.errorbar(xs, means, yerr=sds, fmt="none", ecolor=ERR_COLOR, elinewidth=0.5,
                    capsize=1.2, capthick=0.5, zorder=3)

    ymin, ymax = ylim
    ax.set_ylim(ymin, ymax)
    ticks = list(range(0, int(ymax) + 1, 20))
    ax.set_yticks(ticks)
    ax.set_xticks(TIMES)
    ax.set_xticklabels([str(t) for t in TIMES])
    half = (len(conds) / 2) * BAR_STEP + 0.12
    ax.set_xlim(TIMES[0] - half, TIMES[-1] + half)
    ax.tick_params(axis="x", length=0, pad=2)
    ax.tick_params(axis="y", pad=1.5)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    if ymin < 0:
        # In 'full' mode the baseline (0 %) is drawn explicitly above the axis spine.
        ax.axhline(0, color="black", linewidth=0.6, zorder=1)
        ax.spines["left"].set_bounds(ymin, ymax)
    if args.axis_titles:
        ax.set_xlabel("Time (h)", labelpad=2)
        ax.set_ylabel("PI-positive cells (%)", labelpad=2)


def add_axes_mm(fig, fig_w, fig_h, x0, y0, w, h, args):
    """Place a plot whose outer box starts at (x0, y0) mm (bottom-left)."""
    ml, mr, mt, mb = margins(args)
    return fig.add_axes([(x0 + ml) / fig_w, (y0 + mb) / fig_h,
                         (w - ml - mr) / fig_w, (h - mt - mb) / fig_h])


def make_individual(records, species, protein, ylim, args):
    w, h = args.width_mm, args.height_mm
    fig = plt.figure(figsize=(w / MM_PER_INCH, h / MM_PER_INCH))
    ax = add_axes_mm(fig, w, h, 0, 0, w, h, args)
    draw_panel(ax, records, species, protein, ylim, args)
    return fig


def legend_handles(vertical=False):
    order = [("Empty vector", "-Ara"), ("Empty vector", "+Ara"),
             ("Gp10", "-Ara"), ("Gp10", "+Ara"),
             ("Gp19", "-Ara"), ("Gp19", "+Ara")]
    if vertical:
        # ncol=2 fills column-wise: column 1 = all -Ara, column 2 = all +Ara,
        # so each row holds the -/+ pair of one construct.
        order = order[0::2] + order[1::2]
    return [Patch(facecolor=COLORS[k], edgecolor="none",
                  label=unicode_minus(f"{k[0]} {k[1]}")) for k in order]


def add_legend(fig, loc_xy, anchor="center", vertical=False):
    # Horizontal: ncol=3 fills column-wise -> row 1 = all -Ara, row 2 = all +Ara.
    # Vertical: 3 rows (Empty vector, Gp10, Gp19) x 2 columns (-Ara, +Ara).
    return fig.legend(handles=legend_handles(vertical), ncol=2 if vertical else 3,
                      loc=anchor, bbox_to_anchor=loc_xy,
                      frameon=False, handlelength=1.1, handleheight=0.8, handletextpad=0.4,
                      columnspacing=1.0 if vertical else 1.2,
                      labelspacing=0.5 if vertical else 0.3,
                      borderaxespad=0, borderpad=0.1)


def make_legend(args, vertical=False):
    fig = plt.figure(figsize=(3, 1))
    leg = add_legend(fig, (0.5, 0.5), vertical=vertical)
    fig.canvas.draw()
    bb = leg.get_window_extent().transformed(fig.dpi_scale_trans.inverted())
    fig.set_size_inches(bb.width + 0.04, bb.height + 0.04)
    return fig


def make_combined(records, ylim, args):
    w, h = args.width_mm, args.height_mm
    label_col, header_row, gap_x, gap_y, legend_row = 8.0, 5.0, 4.0, 3.0, 9.0
    total_w = max(args.combined_width_mm, label_col + 2 * w + gap_x)
    gap_x = total_w - label_col - 2 * w
    total_h = header_row + 2 * h + gap_y + legend_row
    fig = plt.figure(figsize=(total_w / MM_PER_INCH, total_h / MM_PER_INCH))

    for row, (_, species, species_label) in enumerate(SPECIES):
        y0 = legend_row + (1 - row) * (h + gap_y)
        for col, protein in enumerate(PROTEINS):
            x0 = label_col + col * (w + gap_x)
            ax = add_axes_mm(fig, total_w, total_h, x0, y0, w, h, args)
            draw_panel(ax, records, species, protein, ylim, args)
            if row == 0:
                ml, mr, _, _ = margins(args)
                xc = x0 + ml + (w - ml - mr) / 2
                fig.text(xc / total_w, 1 - (header_row / 2) / total_h, protein,
                         ha="center", va="center", fontsize=args.font_size + 0.5,
                         fontweight="bold")
        fig.text(2.5 / total_w, (y0 + h / 2) / total_h, species_label, rotation=90,
                 ha="center", va="center", fontsize=args.font_size + 0.5)

    add_legend(fig, (0.5, (legend_row / 2) / total_h))
    return fig


def save(fig, out_dir, stem, formats, dpi, written):
    for fmt in formats:
        path = os.path.join(out_dir, f"{stem}.{fmt}")
        kw = {"dpi": dpi} if fmt == "png" else {}
        fig.savefig(path, format=fmt, facecolor="white", **kw)
        written.append(path)
    plt.close(fig)


# ----------------------------------------------------------------------------
# Tables and report
# ----------------------------------------------------------------------------
def write_processed(records, path):
    cols = ["species", "protein", "condition", "induction", "time_h", "mean_fraction",
            "sd_fraction", "mean_percent", "sd_percentage_points", "source_sheet", "source_row"]
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        for r in records:
            w.writerow([r["species"], r["protein"], r["condition"], r["induction"], r["time_h"],
                        repr(r["mean_fraction"]), repr(r["sd_fraction"]),
                        repr(r["mean_percent"]), repr(r["sd_percentage_points"]),
                        r["sheet"], r["row"]])


def summary_rows(records):
    out = []
    for _, species, _ in SPECIES:
        ctrl = get(records, species, "Empty vector", "+Ara", 3)["mean_percent"]
        for protein in PROTEINS:
            prot = get(records, species, protein, "+Ara", 3)["mean_percent"]
            out.append((species, protein, ctrl, prot, prot - ctrl))
    return out


def write_summary(records, path):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["Species", "Protein", "Control +Ara (%)", "Protein +Ara (%)",
                    "Difference (percentage points)", "Note"])
        for species, protein, c, p, d in summary_rows(records):
            w.writerow([species, protein, f"{c:.4f}", f"{p:.4f}", f"{d:.4f}",
                        "3 h; descriptive difference of means only, no significance test"])


def write_report(path, args, log, records, modes_done, hash_before, hash_after, written):
    L = [
        "Figure 1 - PI-positive cells: quality report",
        f"Generated: {datetime.datetime.now():%Y-%m-%d %H:%M:%S}",
        f"Script: {os.path.basename(__file__)}",
        f"Input: {os.path.abspath(args.input)}",
        f"Individual plot: {args.width_mm} x {args.height_mm} mm; combined width "
        f"{args.combined_width_mm} mm; tick font {args.font_size} pt; PNG {args.dpi} dpi",
        f"Axis titles embedded: {'yes' if args.axis_titles else 'no'}",
        "",
        "== Validation ==",
        *log,
        "[OK] Each plot contains exactly 4 conditions: Empty vector -Ara, Empty vector +Ara, "
        "protein -Ara, protein +Ara.",
        "[OK] Controls are taken from the same worksheet (species) as the protein data;",
        "     the same control values appear in the Gp10 and Gp19 plot of a species",
        "     (one shared control set, not independent experiments).",
        "[OK] No control subtraction or normalization; values are directly observed %.",
        "",
        "== Original workbook integrity ==",
        f"SHA-256 before: {hash_before}",
        f"SHA-256 after:  {hash_after}",
        "[OK] Workbook unchanged." if hash_before == hash_after else "[FAIL] Workbook changed!",
        "",
        "== SD intervals outside the physical range 0-100 % (mean and SD kept unchanged) ==",
    ]
    outside = [(r, r["mean_percent"] - r["sd_percentage_points"],
                r["mean_percent"] + r["sd_percentage_points"]) for r in records]
    outside = [x for x in outside if x[1] < 0 or x[2] > 100]
    if not outside:
        L.append("None.")
    for r, lo, hi in outside:
        side = "lower < 0 %" if lo < 0 else "upper > 100 %"
        L.append(f"- {r['species']:<8} {r['condition']:<12} {r['induction']} {r['time_h']} h: "
                 f"mean {r['mean_percent']:.2f} %, SD {r['sd_percentage_points']:.2f} pp "
                 f"-> [{lo:.2f}, {hi:.2f}] ({side})")
    n_up = sum(1 for _, _, hi in outside if hi > 100)
    L.append(f"Upper limits > 100 %: {n_up}. Lower limits < 0 %: {len(outside) - n_up}.")
    L.append("")
    L.append("== Error-bar display per exported mode ==")
    for mode, (ymin, ymax) in modes_done:
        clipped = clipping(records, ymin, ymax)
        L.append(f"Mode '{mode}': y-axis {ymin:g} to {ymax:g} %.")
        if clipped:
            L.append(f"  [FLAG] {len(clipped)} whisker(s) visually cut by the axis limits "
                     "(values themselves are not altered):")
            for r, lo, hi in clipped:
                L.append(f"    {r['species']:<8} {r['condition']:<12} {r['induction']} "
                         f"{r['time_h']} h: interval [{lo:.2f}, {hi:.2f}] %")
        else:
            L.append("  All SD intervals fully visible.")
    L += [
        "",
        "== 3-h summary (descriptive only) ==",
        f"{'Species':<10}{'Protein':<8}{'Ctrl +Ara %':>12}{'Prot +Ara %':>13}{'Diff pp':>10}",
    ]
    for species, protein, c, p, d in summary_rows(records):
        L.append(f"{species:<10}{protein:<8}{c:>12.2f}{p:>13.2f}{d:>10.2f}")
    L += [
        "",
        "== Notes ==",
        "- Column C header reads '<%> летальности' but values are fractions (0-1);",
        "  converted to % by x100. Column F (SD) converted to percentage points by x100.",
        "- Number of replicates/cells per condition is not given in the workbook; no SEM,",
        "  confidence intervals, p-values or significance symbols were calculated.",
        "- No replicate-level measurements were generated.",
        "- PI positivity indicates compromised membrane integrity; it is not labelled",
        "  as irreversible cell death.",
        "- Combined preview carries species/protein headers for review only;",
        "  individual exports carry no titles, organism names or legends.",
        "",
        "== Files written ==",
        *[f"- {os.path.basename(p)}" for p in written],
        f"- {os.path.basename(path)}",
    ]
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")


# ----------------------------------------------------------------------------
def parse_args(argv=None):
    p = argparse.ArgumentParser(description="Generate Figure 1 PI-positive cell bar charts.")
    p.add_argument("--input", default="Fig 1 CD raw data.xlsx")
    p.add_argument("--output-dir", default="results")
    p.add_argument("--layout", choices=["separate", "combined", "both"], default="both")
    p.add_argument("--errorbar-mode", choices=["auto", "fixed100", "full", "all"],
                   default="auto",
                   help="'all' exports every mode; non-auto modes get a file-name suffix.")
    p.add_argument("--export", nargs="+", choices=["svg", "pdf", "png"],
                   default=["svg", "pdf", "png"])
    p.add_argument("--width-mm", type=float, default=80.0, help="Individual plot width.")
    p.add_argument("--height-mm", type=float, default=60.0, help="Individual plot height.")
    p.add_argument("--combined-width-mm", type=float, default=178.0)
    p.add_argument("--font-size", type=float, default=8.5, help="Tick label size, pt (8-9).")
    p.add_argument("--dpi", type=int, default=600)
    p.add_argument("--axis-titles", action="store_true",
                   help="Embed 'Time (h)' and 'PI-positive cells (%%)' axis titles.")
    p.add_argument("--no-legend", action="store_true", help="Skip the legend-only file.")
    return p.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    log = []
    try:
        hash_before = sha256(args.input) if os.path.isfile(args.input) else None
        records = load_data(args.input, log)
    except ValidationError as e:
        sys.exit(f"ERROR: {e}")

    os.makedirs(args.output_dir, exist_ok=True)
    set_style(args.font_size)
    written = []
    modes = ["auto", "fixed100", "full"] if args.errorbar_mode == "all" else [args.errorbar_mode]
    modes_done = []

    for mode in modes:
        ylim = y_limits(records, mode)  # one common range for all four plots
        modes_done.append((mode, ylim))
        suffix = "" if mode == "auto" else f"_{mode}"
        if args.layout in ("separate", "both"):
            for _, species, _ in SPECIES:
                for protein in PROTEINS:
                    save(make_individual(records, species, protein, ylim, args), args.output_dir,
                         f"Figure1_PI_{protein}_{species}{suffix}", args.export, args.dpi,
                         written)
        if args.layout in ("combined", "both"):
            save(make_combined(records, ylim, args), args.output_dir,
                 f"Figure1_PI_combined{suffix}", args.export, args.dpi, written)

    if not args.no_legend:
        save(make_legend(args), args.output_dir, "Figure1_PI_legend", args.export, args.dpi,
             written)
        save(make_legend(args, vertical=True), args.output_dir, "Figure1_PI_legend_vertical",
             args.export, args.dpi, written)

    p1 = os.path.join(args.output_dir, "Figure1_PI_processed_data.csv")
    write_processed(records, p1)
    p2 = os.path.join(args.output_dir, "Figure1_PI_3h_summary.csv")
    write_summary(records, p2)
    written += [p1, p2]

    hash_after = sha256(args.input)
    report = os.path.join(args.output_dir, "Figure1_PI_quality_report.txt")
    write_report(report, args, log, records, modes_done, hash_before, hash_after, written)
    if hash_before != hash_after:
        sys.exit("ERROR: input workbook changed during the run.")

    for species, protein, c, p, d in summary_rows(records):
        print(f"3 h {species:<8} {protein}: control +Ara {c:6.2f} %, protein +Ara {p:6.2f} %, "
              f"diff {d:+6.2f} pp")
    for mode, (ymin, ymax) in modes_done:
        print(f"mode {mode}: y {ymin:g}..{ymax:g} %, "
              f"{len(clipping(records, ymin, ymax))} whisker(s) cut by axis (see report)")
    print(f"Wrote {len(written) + 1} files to {os.path.abspath(args.output_dir)}")


if __name__ == "__main__":
    main()
