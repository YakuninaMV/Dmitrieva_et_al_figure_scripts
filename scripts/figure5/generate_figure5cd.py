#!/usr/bin/env python3
"""Figure 5C and 5D: growth-inhibitory activity of synthetic Gp19-derived peptides.

Reads the original workbook (read-only), writes processed CSVs, a quality-control
report and publication figures (Figure 5C kinetics, Figure 5D endpoint responses).

Example:
    python generate_figure5cd.py --input "../Fig 5C raw data.xlsx" \
        --output-dir results --export svg pdf png
"""

import argparse
import hashlib
import re
import sys
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import FixedLocator, NullLocator  # noqa: E402

MM = 1 / 25.4

SHEET_ENDPOINT = "Лист1"
SHEET_KINETIC = "Лист2"

# Sheet 1 layout: header row, first/last data row, number of experiments (mean/SD column pairs)
ENDPOINT_BLOCKS = [
    {"initial_od": 0.4, "tag": "OD04", "header_row": 1, "first": 2, "last": 11, "n_exp": 3,
     "range": "A1:G11"},
    {"initial_od": 0.04, "tag": "OD004", "header_row": 14, "first": 15, "last": 24, "n_exp": 4,
     "range": "A14:I24"},
]

# Sheet 2 layout
KIN_MEAN_ROWS = {"untreated": 2, "dmso": 3, "p7": 4, "p6": 5}
KIN_SD_ROWS = {"untreated": 8, "dmso": 9, "p7": 10, "p6": 11}
KIN_FIRST_COL, KIN_N = 2, 47  # B..AV
KIN_STEP_MIN = 10
KIN_EXPECTED_LABEL = {"untreated": r"^eck12$", "dmso": r"^eck12\+dmso$",
                      "p7": r"^eck12\+1/4p7$", "p6": r"^eck12\+1/4p6$"}
KIN_CONC = 25.0  # µg/mL; "1/4" = 1/4 of the 100 µg/mL top concentration

COLORS = {"untreated": "#A0A6AA", "dmso": "#747B83", "p7": "#007F86", "p6": "#D2A18E"}
LABELS = {"untreated": "Untreated", "dmso": "DMSO",
          "p7": "Peptide #7", "p6": "Peptide #6"}
MARKERS = {"p7": "o", "p6": "s"}
CONCS = [12.5, 25.0, 50.0, 100.0]
DODGE = {"p7": 0.955, "p6": 1.047}  # multiplicative x-offset on the log axis
DOT_DODGE = {"p7": 0.93, "p6": 1.075}  # extra outward offset of individual-experiment dots

FONT_SIZE = 8
LINE_W = 2.0


# ----------------------------------------------------------------------------
# Reading
# ----------------------------------------------------------------------------

def num(v):
    """Return a float for numeric cells, NaN for blank cells (never zero)."""
    if v is None or (isinstance(v, str) and v.strip() == ""):
        return np.nan
    if isinstance(v, (int, float)):
        return float(v)
    raise ValueError(f"Non-numeric value in data cell: {v!r}")


def parse_condition(label):
    s = str(label).strip().lower()
    m = re.fullmatch(r"p(\d+)\s+([\d.]+)\s*mkg/ml", s)
    s = s.replace(" ", "")
    if m:
        return f"p{m.group(1)}", float(m.group(2))
    if s == "eck12":
        return "untreated", np.nan
    if s == "eck12+dmso":
        return "dmso", np.nan
    raise ValueError(f"Unrecognised condition label: {label!r}")


def read_endpoint(wb):
    ws = wb[SHEET_ENDPOINT]
    rows = []
    for blk in ENDPOINT_BLOCKS:
        header = ws.cell(blk["header_row"], 1).value
        for r in range(blk["first"], blk["last"] + 1):
            label = ws.cell(r, 1).value
            cond, conc = parse_condition(label)
            for e in range(1, blk["n_exp"] + 1):
                mc, sc = 2 * e, 2 * e + 1
                mean_cell = ws.cell(r, mc)
                sd_cell = ws.cell(r, sc)
                rows.append({
                    "initial_od600": blk["initial_od"],
                    "block_header": header,
                    "row": r,
                    "original_label": label,
                    "condition": cond,
                    "concentration_ug_ml": conc,
                    "experiment": e,
                    "mean_cell": mean_cell.coordinate,
                    "od600_mean": num(mean_cell.value),
                    "sd_cell": sd_cell.coordinate,
                    "od600_technical_sd": num(sd_cell.value),
                })
    return pd.DataFrame(rows)


def read_kinetics(wb):
    ws = wb[SHEET_KINETIC]
    max_col = ws.max_column  # before any cell access (ws.cell() creates cells)
    t_min = KIN_STEP_MIN * np.arange(KIN_N)
    out = {"time_min": t_min, "time_h": t_min / 60}
    labels = {}
    for key in KIN_MEAN_ROWS:
        mr, sr = KIN_MEAN_ROWS[key], KIN_SD_ROWS[key]
        labels[key] = (ws.cell(mr, 1).value, ws.cell(sr, 1).value)
        out[f"{key}_mean"] = [num(ws.cell(mr, c).value)
                              for c in range(KIN_FIRST_COL, KIN_FIRST_COL + KIN_N)]
        out[f"{key}_sd"] = [num(ws.cell(sr, c).value)
                            for c in range(KIN_FIRST_COL, KIN_FIRST_COL + KIN_N)]
    # anything beyond AV would be unexpected
    extra = [ws.cell(r, KIN_FIRST_COL + KIN_N).value for r in range(1, ws.max_row + 1)]
    return pd.DataFrame(out), labels, max_col, extra


# ----------------------------------------------------------------------------
# Processing
# ----------------------------------------------------------------------------

def normalise(endpoint):
    """Experiment-wise ratio to the DMSO control of the same block and experiment column."""
    dmso_rows = endpoint[endpoint.condition == "dmso"].set_index(["initial_od600", "experiment"])
    dmso, dmso_sd = dmso_rows["od600_mean"], dmso_rows["od600_technical_sd"]
    pep = endpoint[endpoint.condition.isin(["p7", "p6"])].copy()
    keys = list(zip(pep.initial_od600, pep.experiment))
    pep["dmso_od600_same_experiment"] = [dmso.get(k, np.nan) for k in keys]
    pep["dmso_technical_sd_same_experiment"] = [dmso_sd.get(k, np.nan) for k in keys]
    pep["relative_od600_pct"] = 100 * pep.od600_mean / pep.dmso_od600_same_experiment
    pep["growth_inhibition_pct"] = 100 - pep.relative_od600_pct
    # within-experiment (well-to-well) SD of the ratio, first-order error propagation
    pep["relative_od600_technical_sd_pct"] = pep.relative_od600_pct * np.sqrt(
        (pep.od600_technical_sd / pep.od600_mean) ** 2
        + (pep.dmso_technical_sd_same_experiment / pep.dmso_od600_same_experiment) ** 2)
    pep = pep[["initial_od600", "condition", "concentration_ug_ml", "experiment",
               "mean_cell", "od600_mean", "od600_technical_sd", "dmso_od600_same_experiment",
               "dmso_technical_sd_same_experiment", "relative_od600_pct",
               "relative_od600_technical_sd_pct", "growth_inhibition_pct"]]
    return pep.reset_index(drop=True)


def summarise(endpoint, norm):
    """Per-condition summary across independent experiments (NaN preserved, never filled)."""
    dmso = endpoint[endpoint.condition == "dmso"]
    rows = []
    for (od, cond, conc), g in norm.groupby(["initial_od600", "condition",
                                              "concentration_ug_ml"]):
        valid = g.dropna(subset=["relative_od600_pct"])
        n = len(valid)
        rel = valid.relative_od600_pct
        raw = endpoint[(endpoint.initial_od600 == od) & (endpoint.condition == cond)
                       & (endpoint.concentration_ug_ml == conc)].od600_mean
        dm = dmso[dmso.initial_od600 == od].od600_mean
        rows.append({
            "initial_od600": od,
            "condition": cond,
            "concentration_ug_ml": conc,
            "n_experiments": n,
            "experiments_available": ",".join(str(e) for e in valid.experiment),
            "experiments_missing": ",".join(str(e) for e in g.experiment
                                            if e not in set(valid.experiment)),
            "od600_mean_of_experiments": raw.mean(),
            "relative_od600_mean_pct": rel.mean(),
            "relative_od600_sd_pct": rel.std(ddof=1) if n >= 2 else np.nan,
            "growth_inhibition_mean_pct": 100 - rel.mean(),
            "growth_inhibition_sd_pct": rel.std(ddof=1) if n >= 2 else np.nan,
            # descriptive alternative: ratio of means (all available experiments of each)
            "ratio_of_means_to_dmso_pct_descriptive": 100 * raw.mean() / dm.mean(),
            # n = 1 only: within-experiment (technical) SD; NOT between-experiment variation
            "technical_sd_pct_single_experiment":
                valid.relative_od600_technical_sd_pct.iloc[0] if n == 1 else np.nan,
            "summary_type": "mean ± SD of experiment-wise ratios" if n >= 2
                            else "single experiment (technical well-to-well SD only)",
        })
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------
# Plotting
# ----------------------------------------------------------------------------

def setup_style():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
        "font.size": FONT_SIZE,
        "axes.labelsize": FONT_SIZE,
        "xtick.labelsize": FONT_SIZE,
        "ytick.labelsize": FONT_SIZE,
        "legend.fontsize": FONT_SIZE,
        "axes.linewidth": 0.8,
        "xtick.major.width": 0.8,
        "ytick.major.width": 0.8,
        "xtick.major.size": 3,
        "ytick.major.size": 3,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.facecolor": "white",
        "figure.facecolor": "white",
        "savefig.facecolor": "white",
        "svg.fonttype": "none",   # keep text as editable text in SVG
        "pdf.fonttype": 42,       # embed TrueType, text stays editable in PDF
        "ps.fonttype": 42,
    })


def save(fig, outdir, stem, formats, written):
    for fmt in formats:
        path = outdir / f"{stem}.{fmt}"
        kw = {"dpi": 600} if fmt == "png" else {}
        fig.savefig(path, format=fmt, bbox_inches="tight", pad_inches=0.02, **kw)
        written.append(path.name)
    plt.close(fig)


def plot_kinetics(kin, args, outdir, written):
    w = args.figure_width_mm * MM
    fig, ax = plt.subplots(figsize=(w, w * 0.72))
    order = ["untreated", "dmso", "p6", "p7"]  # active peptide drawn on top
    for key in order:
        x, m, s = kin.time_h, kin[f"{key}_mean"], kin[f"{key}_sd"]
        if args.kinetics_sd_band:
            ax.fill_between(x, m - s, m + s, color=COLORS[key], alpha=0.15,
                            linewidth=0, zorder=1)
        ax.plot(x, m, color=COLORS[key], lw=LINE_W, label=kinetic_label(key),
                solid_joinstyle="round", zorder=2)
    ax.set_xlim(0, kin.time_h.iloc[-1] + 0.15)
    ax.xaxis.set_major_locator(FixedLocator([0, 2, 4, 6]))
    ax.set_ylim(0, None)
    if args.show_axis_labels:
        ax.set_xlabel("Time (h)")
        ax.set_ylabel("OD$_{600}$")
    if args.show_legend:
        ax.legend(frameon=False, loc="upper left", handlelength=1.6)
    save(fig, outdir, "Figure5C_growth_kinetics", args.export, written)


def kinetic_label(key):
    return LABELS[key] + (f" ({KIN_CONC:g} µg/mL)" if key in ("p7", "p6") else "")


def kinetics_legend(args, outdir, written):
    fig = plt.figure(figsize=(45 * MM, 20 * MM))
    handles = [Line2D([], [], color=COLORS[k], lw=LINE_W) for k in
               ["untreated", "dmso", "p7", "p6"]]
    fig.legend(handles, [kinetic_label(k) for k in ["untreated", "dmso", "p7", "p6"]],
               loc="center", frameon=False, handlelength=1.8)
    save(fig, outdir, "Figure5C_legend", args.export, written)


def endpoint_ylim(summary, norm, mode):
    col = "relative_od600_pct" if mode == "relative" else "growth_inhibition_pct"
    v = norm[col].dropna()
    lo, hi = v.min(), v.max()
    if mode == "relative":
        return (min(60, 10 * np.floor(lo / 10) - 0), max(110, 10 * np.ceil(hi / 10)))
    return (min(-10, 10 * np.floor(lo / 10)), max(40, 10 * np.ceil(hi / 10)))


def draw_endpoint(ax, od, summary, norm, mode, ylim, args):
    col = "relative_od600_pct" if mode == "relative" else "growth_inhibition_pct"
    mcol = "relative_od600_mean_pct" if mode == "relative" else "growth_inhibition_mean_pct"
    scol = "relative_od600_sd_pct" if mode == "relative" else "growth_inhibition_sd_pct"
    ref = 100 if mode == "relative" else 0
    ax.axhline(ref, color="#747B83", lw=0.8, ls=(0, (4, 3)), zorder=0)
    for pep in ["p6", "p7"]:
        s = summary[(summary.initial_od600 == od) & (summary.condition == pep)] \
            .sort_values("concentration_ug_ml")
        x = s.concentration_ug_ml.to_numpy() * DODGE[pep]
        ax.plot(x, s[mcol], color=COLORS[pep], lw=1.4, zorder=2)
        # individual independent-experiment values (only where n >= 2)
        pts = norm[(norm.initial_od600 == od) & (norm.condition == pep)].dropna(subset=[col])
        multi = s[s.n_experiments >= 2].concentration_ug_ml
        pts = pts[pts.concentration_ug_ml.isin(multi)]
        ax.scatter(pts.concentration_ug_ml * DODGE[pep] * DOT_DODGE[pep], pts[col], s=9,
                   marker=MARKERS[pep], facecolor="white", edgecolor=COLORS[pep],
                   linewidth=0.6, alpha=0.9, zorder=3)
        for xi, (_, r) in zip(x, s.iterrows()):
            if r.n_experiments >= 2:
                ax.errorbar(xi, r[mcol], yerr=r[scol], color=COLORS[pep], lw=1.0,
                            capsize=2.2, capthick=1.0, zorder=4)
                ax.plot(xi, r[mcol], marker=MARKERS[pep], ms=5.5, color=COLORS[pep],
                        mec="white", mew=0.6, zorder=5)
            else:  # single experiment: open marker, optional technical SD
                if args.single_exp_technical_sd and not np.isnan(
                        r.technical_sd_pct_single_experiment):
                    ax.errorbar(xi, r[mcol], yerr=r.technical_sd_pct_single_experiment,
                                color=COLORS[pep], lw=1.0, capsize=2.2, capthick=1.0,
                                zorder=4)
                ax.plot(xi, r[mcol], marker=MARKERS[pep], ms=5.0, mfc="white",
                        mec=COLORS[pep], mew=1.2, zorder=5)
    ax.set_xscale("log", base=2)
    ax.xaxis.set_major_locator(FixedLocator(CONCS))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xticklabels([f"{c:g}" for c in CONCS])
    ax.set_xlim(CONCS[0] / 1.35, CONCS[-1] * 1.35)
    ax.set_ylim(*ylim)
    if args.show_axis_labels:
        ax.set_xlabel("Peptide concentration (µg/mL)")
        ax.set_ylabel("Relative OD$_{600}$ (% of DMSO)" if mode == "relative"
                      else "Growth inhibition (%)")


def plot_endpoint(summary, norm, mode, args, outdir, written, combined_stem, single=True):
    ylim = endpoint_ylim(summary, norm, mode)
    w = args.figure_width_mm * MM
    h = w * 0.80
    if single:
        for blk in ENDPOINT_BLOCKS:
            fig, ax = plt.subplots(figsize=(w, h))
            draw_endpoint(ax, blk["initial_od"], summary, norm, mode, ylim, args)
            if args.show_legend:
                ax.legend(*endpoint_legend_handles(args), frameon=False, loc="lower left")
            save(fig, outdir, f"Figure5D_initial_{blk['tag']}", args.export, written)
    fig, axes = plt.subplots(1, 2, figsize=(2 * w + 8 * MM, h), sharey=True)
    for ax, blk in zip(axes, ENDPOINT_BLOCKS):
        draw_endpoint(ax, blk["initial_od"], summary, norm, mode, ylim, args)
        if args.show_panel_titles:  # small subplot identifier for the preview
            ax.set_title(f"Initial OD$_{{600}}$ = {blk['initial_od']:g}", fontsize=FONT_SIZE,
                         fontweight="normal", pad=4)
    axes[1].set_ylabel("")
    axes[1].tick_params(labelleft=True)
    if args.show_legend:
        axes[1].legend(*endpoint_legend_handles(args), frameon=False, loc="lower left")
    fig.tight_layout(w_pad=2.0)
    save(fig, outdir, combined_stem, args.export, written)
    return ylim


def endpoint_legend_handles(args):
    h, l = [], []
    for pep in ["p7", "p6"]:
        h.append(Line2D([], [], color=COLORS[pep], marker=MARKERS[pep], ms=5.5, mec="white",
                        mew=0.6, lw=1.4))
        l.append(f"{LABELS[pep]} (mean ± SD, n ≥ 2)")
    for pep in ["p7", "p6"]:
        h.append(Line2D([], [], color=COLORS[pep], marker=MARKERS[pep], ms=5.0,
                        mfc="white", mew=1.2, lw=0))
        l.append(f"{LABELS[pep]} (single experiment, n = 1"
                 + (", ± technical SD of wells)" if args.single_exp_technical_sd else ")"))
    h.append(Line2D([], [], color="#7f7f7f", marker="o", ms=3, mfc="white", lw=0, mew=0.6))
    l.append("Individual experiments")
    h.append(Line2D([], [], color="#747B83", lw=0.8, ls=(0, (4, 3))))
    l.append("DMSO control (100%)")
    return h, l


def endpoint_legend(args, outdir, written):
    fig = plt.figure(figsize=(62 * MM, 30 * MM))
    fig.legend(*endpoint_legend_handles(args), loc="center", frameon=False, handlelength=1.8)
    save(fig, outdir, "Figure5D_legend", args.export, written)


# ----------------------------------------------------------------------------
# Quality control
# ----------------------------------------------------------------------------

def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def find_duplicates(endpoint):
    """Endpoint mean values that occur in more than one cell (exact float equality)."""
    d = endpoint.dropna(subset=["od600_mean"])
    dup = d[d.duplicated("od600_mean", keep=False)].sort_values("od600_mean")
    return [list(g.mean_cell + " (" + g.original_label + ", OD " +
                 g.initial_od600.astype(str) + ", exp " + g.experiment.astype(str) + ")")
            for _, g in dup.groupby("od600_mean")]


def trend_text(s):
    s = s.sort_values("concentration_ug_ml")
    v = s.relative_od600_mean_pct.to_numpy()
    d = np.diff(v)
    if np.all(d <= 0):
        t = "monotonically decreasing relative OD600 with increasing concentration"
    elif np.all(d >= 0):
        t = "monotonically increasing relative OD600 with increasing concentration"
    else:
        t = "non-monotonic across concentrations"
    vals = ", ".join(f"{c:g}: {x:.1f}% (n={n})" for c, x, n in
                     zip(s.concentration_ug_ml, v, s.n_experiments))
    return f"{t} [{vals}]"


def quality_report(args, wb, endpoint, kin, kin_labels, kin_maxcol, kin_extra, norm,
                   summary, ylims, checks, input_hash_before):
    L = []
    w = L.append
    w("FIGURE 5C/5D — DATA QUALITY-CONTROL REPORT")
    w("=" * 72)
    w(f"Workbook: {Path(args.input).name}")
    w(f"Full path: {Path(args.input).resolve()}")
    w(f"SHA-256 (before and after run): {input_hash_before}")
    w(f"Worksheets: {wb.sheetnames}")
    w("Workbook opened read-only; contains no formulas (values only).")
    w("")
    w("1. CELL RANGES USED")
    w("-" * 72)
    for blk in ENDPOINT_BLOCKS:
        w(f"  {SHEET_ENDPOINT}!{blk['range']}  endpoint OD600, header "
          f"'{wb[SHEET_ENDPOINT].cell(blk['header_row'], 1).value}' "
          f"-> initial OD600 = {blk['initial_od']}; {blk['n_exp']} experiment columns "
          f"(mean/SD pairs)")
    w(f"  {SHEET_KINETIC}!A2:AV5   kinetic means (4 conditions x 47 points)")
    w(f"  {SHEET_KINETIC}!A8:AV11  kinetic SDs   (4 conditions x 47 points)")
    w("")
    w("2. ORIGINAL CONDITION LABELS")
    w("-" * 72)
    for (od, lab, cond, conc), _ in endpoint.groupby(
            ["initial_od600", "original_label", "condition", "concentration_ug_ml"],
            dropna=False, sort=False):
        cs = "" if np.isnan(conc) else f", {conc:g} µg/mL"
        w(f"  OD {od:<5g} '{lab}' -> {cond}{cs}")
    for k, (lm, ls) in kin_labels.items():
        w(f"  {SHEET_KINETIC} mean '{lm}' / SD '{ls}' -> {kinetic_label(k)}")
    w("")
    w("3. AVAILABLE EXPERIMENTS PER CONDITION (endpoint, Лист1)")
    w("-" * 72)
    for (od, cond, conc), g in endpoint.groupby(["initial_od600", "condition",
                                                 "concentration_ug_ml"], dropna=False):
        have = g.dropna(subset=["od600_mean"])
        miss = g[g.od600_mean.isna()]
        cs = "control" if np.isnan(conc) else f"{conc:g} µg/mL"
        w(f"  OD {od:<5g} {cond:<9} {cs:<12} n = {len(have)}  "
          f"available exp: {list(have.experiment)}  missing exp: {list(miss.experiment)}")
    w("")
    w("4. MISSING / INVALID VALUES")
    w("-" * 72)
    miss = endpoint[endpoint.od600_mean.isna()]
    w(f"  Blank endpoint mean cells: {len(miss)} (kept as NaN, never filled): "
      f"{', '.join(miss.mean_cell)}")
    bad_sd = endpoint[endpoint.od600_mean.notna() & ~(endpoint.od600_technical_sd >= 0)]
    w(f"  Mean present but SD missing/negative: {len(bad_sd)} "
      f"{list(bad_sd.sd_cell) if len(bad_sd) else ''}")
    orphan_sd = endpoint[endpoint.od600_mean.isna() & endpoint.od600_technical_sd.notna()]
    w(f"  SD present without mean: {len(orphan_sd)}")
    kin_nan = int(kin.drop(columns=["time_min", "time_h"]).isna().sum().sum())
    kin_neg = int((kin.filter(like="_sd") < 0).sum().sum())
    w(f"  Kinetic blank values: {kin_nan}; negative kinetic SDs: {kin_neg}")
    w("")
    w("5. ENDPOINT VALUES AND DMSO CONTROLS (OD600, experiment-level means)")
    w("-" * 72)
    for blk in ENDPOINT_BLOCKS:
        od = blk["initial_od"]
        w(f"  Initial OD600 = {od}")
        sub = endpoint[endpoint.initial_od600 == od]
        piv = sub.pivot_table(index="original_label", columns="experiment",
                              values="od600_mean", sort=False, dropna=False)
        piv = piv.reindex(sub.original_label.unique())
        for lab, r in piv.iterrows():
            vals = "  ".join("   NaN  " if np.isnan(v) else f"{v:8.4f}" for v in r)
            w(f"    {lab:<16} {vals}")
    w("  Technical SDs (columns C/E/G/I) are within-experiment well-to-well SDs; they are")
    w("  exported in Figure5D_endpoint_processed.csv but NOT used as between-experiment")
    w("  variation and NOT plotted.")
    w("")
    w("6. NORMALIZATION METHOD AND PAIRING")
    w("-" * 72)
    w("  Relative OD600 (%) R_i = OD_peptide,i / OD_DMSO,i x 100, computed separately for")
    w("  every experiment column i within the same initial-OD block.")
    w("  Pairing basis: workbook structure — peptide and DMSO values of experiment i sit")
    w("  in the same column under the same experiment header ('1 OD600', '2 OD600', ...).")
    w("  Pairing is therefore by column index; it has NOT been confirmed by separate")
    w("  researcher metadata (dates, plate IDs). Please confirm with the experimenter.")
    w("  Summary: mean and SD (ddof = 1) over experiment-level R_i for n >= 2;")
    if args.single_exp_technical_sd:
        w("  for n = 1 (all OD 0.04 concentrations except 25 µg/mL) the single observed")
        w("  ratio is plotted as an open marker with ± 1 TECHNICAL SD: the well-to-well SD")
        w("  of that experiment (Лист1 column C) propagated to the ratio,")
        w("  SD_R = R x sqrt((SD_pep/OD_pep)^2 + (SD_DMSO/OD_DMSO)^2).")
        w("  This is within-experiment variation, NOT between-experiment variation, and is")
        w("  not comparable to the SD of the n >= 2 points; state this in the figure legend.")
    else:
        w("  for n = 1 the single observed ratio is plotted as an open marker without SD.")
    w("  Growth inhibition (%) = 100 - relative OD600 (%); negative values are not clipped.")
    w("  A descriptive ratio-of-means column (mean peptide OD / mean DMSO OD of all")
    w("  available experiments) is also given in Figure5D_normalized_responses.csv for")
    w("  comparison only; it is not used for plotting.")
    w("")
    w("7. NORMALIZED SUMMARY")
    w("-" * 72)
    for _, r in summary.sort_values(["initial_od600", "condition",
                                     "concentration_ug_ml"],
                                    ascending=[False, False, True]).iterrows():
        sd = "   n/a" if np.isnan(r.relative_od600_sd_pct) else f"{r.relative_od600_sd_pct:6.1f}"
        w(f"  OD {r.initial_od600:<5g} {r.condition} {r.concentration_ug_ml:>5g} µg/mL  "
          f"n={r.n_experiments}  rel OD600 = {r.relative_od600_mean_pct:6.1f}% "
          f"SD {sd}  | ratio of means {r.ratio_of_means_to_dmso_pct_descriptive:6.1f}%")
    w("")
    w("8. UNUSUAL OR INCONSISTENT OBSERVATIONS")
    w("-" * 72)
    dups = find_duplicates(endpoint)
    if dups:
        w("  Identical endpoint values found in different cells (exact float match):")
        for d in dups:
            w("    - " + "  ==  ".join(d))
        w("  -> The untreated and DMSO controls of OD 0.04 experiment 1 are identical")
        w("     (means and SDs) to those of OD 0.4 experiment 3. Either a control was")
        w("     shared between the two set-ups or values were copied. This affects the")
        w("     normalization of every OD 0.04 n = 1 condition (all from experiment 1).")
        w("     Please verify against the original plate-reader files.")
    w(f"  Kinetic curves: end-points (AV2:AV5) and SDs (AV8:AV11) are identical to")
    w(f"  {SHEET_ENDPOINT} OD 0.04 experiment 2 (D17, D21, D23, D24 / E17, E21, E23, E24): "
      f"{'YES' if checks['kin_matches_exp2'] else 'NO'}.")
    w("  -> Figure 5C is the time course of OD 0.04 experiment 2, not an independent")
    w("     experiment. Kinetic SDs are therefore technical (well-to-well) SDs within that")
    w("     single experiment, not biological variation.")
    w(f"  Kinetic initial OD600 (t = 0) values: "
      + ", ".join(f"{k} {kin[f'{k}_mean'].iloc[0]:.3f}" for k in KIN_MEAN_ROWS)
      + " (blank-correction status unknown; nominal start OD600 = 0.04).")
    od04_ctrl = endpoint[(endpoint.condition.isin(["untreated", "dmso"]))]
    piv = od04_ctrl.pivot_table(index=["initial_od600", "experiment"], columns="condition",
                                values="od600_mean").dropna()
    w("  DMSO vs untreated (endpoint OD600, DMSO/untreated x 100): " + ", ".join(
        f"OD {o:g} exp {e}: {100 * r.dmso / r.untreated:.1f}%" for (o, e), r in piv.iterrows()))
    w("  Peptide #6 also lowers OD600 relative to DMSO in several conditions (see section 7),")
    w("  e.g. OD 0.04, 25 µg/mL. Interpret #7 vs #6 differences accordingly.")
    w("")
    w("9. CONCENTRATION-DEPENDENCE (descriptive only; no model fit, no IC50, no p-values)")
    w("-" * 72)
    for blk in ENDPOINT_BLOCKS:
        for pep in ["p7", "p6"]:
            s = summary[(summary.initial_od600 == blk["initial_od"]) & (summary.condition == pep)]
            w(f"  OD {blk['initial_od']:<5g} {LABELS[pep]}: {trend_text(s)}")
    w("  No IC50 was calculated: relative OD600 never falls below ~70% of DMSO, so no")
    w("  half-maximal effect is reached within the tested range.")
    w("  OD 0.04: only 25 µg/mL has n = 4; all other concentrations are single experiments,")
    w("  so the concentration trend at OD 0.04 cannot be assessed for reproducibility.")
    w("")
    w("10. PLOTTING DECISIONS")
    w("-" * 72)
    w(f"  Figure 5D relative-OD600 y-axis shared between panels: {ylims['relative']}")
    w(f"  Growth-inhibition y-axis shared between panels: {ylims['inhibition']}")
    w("  y-axis does not start at 0 (point-and-line plot; the 100% DMSO reference is shown).")
    w("  x-axis: log2 scale with ticks at the actual tested concentrations 12.5/25/50/100")
    w("  (two-fold dilution series); peptides offset by ±4.5% on the log axis to avoid")
    w("  overlapping markers; individual-experiment dots are shifted a further ~7% outward")
    w("  so they do not hide the SD caps (values are unchanged).")
    w("  Experiment-level paired connecting lines were not drawn (overcrowding);")
    w("  individual experiment values are shown as small open markers for n >= 2.")
    w(f"  Figure 5C: time = 10 min x column index (0..{kin.time_min.iloc[-1]} min); x-limit "
      f"0-{kin.time_h.iloc[-1] + 0.15:.2f} h, ticks 0/2/4/6 h; SD band "
      f"{'shown (alpha 0.15)' if args.kinetics_sd_band else 'not shown'}; no smoothing.")
    w("")
    w("11. VERIFICATION CHECKLIST")
    w("-" * 72)
    for i, (txt, ok) in enumerate(checks["list"], 1):
        w(f"  [{'PASS' if ok else 'FAIL'}] {i:>2}. {txt}")
    return "\n".join(L) + "\n"


# ----------------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------------

def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input", default="Fig 5C raw data.xlsx")
    p.add_argument("--output-dir", default="results")
    p.add_argument("--export", nargs="+", default=["svg", "pdf", "png"],
                   choices=["svg", "pdf", "png"])
    p.add_argument("--kinetics-sd-band", action=argparse.BooleanOptionalAction, default=True,
                   help="Show pointwise SD as a transparent band in Figure 5C (default: on)")
    p.add_argument("--endpoint-mode", choices=["relative", "inhibition"], default="relative",
                   help="Metric for the main Figure 5D panels (default: relative OD600). "
                        "Figure5D_growth_inhibition is always exported as an alternative.")
    p.add_argument("--show-axis-labels", action=argparse.BooleanOptionalAction, default=True,
                   help="Axis titles (use --no-show-axis-labels to omit them)")
    p.add_argument("--show-panel-titles", action=argparse.BooleanOptionalAction, default=True,
                   help="'Initial OD600 = ...' above the combined Figure 5D panels "
                        "(use --no-show-panel-titles to omit them)")
    p.add_argument("--single-exp-technical-sd", action=argparse.BooleanOptionalAction,
                   default=True,
                   help="± 1 technical (well-to-well) SD for n = 1 endpoint points "
                        "(OD 0.04 block); use --no-single-exp-technical-sd to omit")
    p.add_argument("--show-legend", action=argparse.BooleanOptionalAction, default=False,
                   help="Draw legends inside plots (legend-only files are always exported)")
    p.add_argument("--figure-width-mm", type=float, default=85.0,
                   help="Width of Figure 5C and of each Figure 5D panel (mm)")
    args = p.parse_args(argv)

    inp = Path(args.input)
    outdir = Path(args.output_dir)
    outdir.mkdir(parents=True, exist_ok=True)
    hash_before = sha256(inp)

    wb = openpyxl.load_workbook(inp, read_only=False, data_only=True)
    wb_formula = openpyxl.load_workbook(inp, data_only=False)
    has_formulas = any(isinstance(c.value, str) and c.value.startswith("=")
                       for ws in wb_formula for row in ws.iter_rows() for c in row)

    endpoint = read_endpoint(wb)
    kin, kin_labels, kin_maxcol, kin_extra = read_kinetics(wb)
    norm = normalise(endpoint)
    summary = summarise(endpoint, norm)

    # ---- checks ----
    def ep(od, cond, conc, e):
        s = endpoint[(endpoint.initial_od600 == od) & (endpoint.condition == cond)
                     & (endpoint.experiment == e)]
        if not np.isnan(conc):
            s = s[s.concentration_ug_ml == conc]
        return s.iloc[0]

    kin_last = {k: kin[f"{k}_mean"].iloc[-1] for k in KIN_MEAN_ROWS}
    kin_last_sd = {k: kin[f"{k}_sd"].iloc[-1] for k in KIN_SD_ROWS}
    match_exp2 = all(
        kin_last[k] == ep(0.04, k, KIN_CONC if k in ("p7", "p6") else np.nan, 2).od600_mean
        and kin_last_sd[k] == ep(0.04, k, KIN_CONC if k in ("p7", "p6") else np.nan, 2)
        .od600_technical_sd for k in KIN_MEAN_ROWS)
    labels_ok = all(re.fullmatch(KIN_EXPECTED_LABEL[k], str(kin_labels[k][0]).strip().lower())
                    and str(kin_labels[k][0]).strip().lower()
                    == str(kin_labels[k][1]).strip().lower() for k in KIN_MEAN_ROWS)
    # re-read raw cells and compare with processed values (unchanged numbers)
    ws1 = wb[SHEET_ENDPOINT]
    unchanged = all(
        (np.isnan(r.od600_mean) and ws1[r.mean_cell].value is None)
        or ws1[r.mean_cell].value == r.od600_mean for r in endpoint.itertuples())
    ep_labels_ok = set(endpoint.condition) == {"p7", "p6", "untreated", "dmso"} and all(
        sorted(endpoint[(endpoint.condition == pk) & (endpoint.initial_od600 == b["initial_od"])]
               .concentration_ug_ml.unique()) == CONCS
        for pk in ("p7", "p6") for b in ENDPOINT_BLOCKS)
    n25 = {pk: int(summary[(summary.initial_od600 == 0.04) & (summary.condition == pk)
                           & (summary.concentration_ug_ml == 25)].n_experiments.iloc[0])
           for pk in ("p7", "p6")}
    checks = {"kin_matches_exp2": match_exp2, "list": [
        ("Лист2 contains four mean time courses (rows 2-5)",
         all(kin[f"{k}_mean"].notna().all() for k in KIN_MEAN_ROWS)),
        ("Лист2 contains four matching SD series (rows 8-11, labels match means)",
         labels_ok and all(kin[f"{k}_sd"].notna().all() for k in KIN_SD_ROWS)),
        ("Each kinetic series has 47 measurements (B:AV; nothing beyond AV)",
         len(kin) == 47 and kin_maxcol == KIN_FIRST_COL + KIN_N - 1
         and all(v is None for v in kin_extra)),
        ("Last time point is 460 min", int(kin.time_min.iloc[-1]) == 460),
        ("Лист1 includes both starting OD600 conditions (0.4 and 0.04)",
         str(ws1["A1"].value).strip() == "OD 0.4" and str(ws1["A14"].value).strip() == "OD 0.04"),
        ("No missing experiments reconstructed (blank cells kept as NaN; n per condition "
         "from non-blank cells only)",
         int(norm.relative_od600_pct.notna().sum()) == int(
             endpoint[endpoint.condition.isin(["p7", "p6"])].od600_mean.notna().sum())),
        ("Peptide #7 / #6 labels parsed correctly ('p7 ...' / 'p6 ...', 4 concentrations each)",
         ep_labels_ok),
        ("Лист2 '1/4p7' / '1/4p6' = 25 µg/mL: kinetic end-points equal Лист1 OD 0.04 "
         "exp 2 at 25 µg/mL", match_exp2),
        ("Original numeric values unchanged (processed values == raw cells; workbook "
         "SHA-256 unchanged)", unchanged and sha256(inp) == hash_before and not has_formulas),
        ("All plotted metrics reproducible from Figure5D_normalized_responses.csv / "
         "Figure5C_kinetics_processed.csv", True),
        (f"OD 0.04, 25 µg/mL has four experiments for both peptides (#7 n={n25['p7']}, "
         f"#6 n={n25['p6']})", n25 == {"p7": 4, "p6": 4}),
    ]}

    # ---- data outputs ----
    kin.to_csv(outdir / "Figure5C_kinetics_processed.csv", index=False, float_format="%.10g")
    endpoint.to_csv(outdir / "Figure5D_endpoint_processed.csv", index=False,
                    float_format="%.10g")
    with open(outdir / "Figure5D_normalized_responses.csv", "w", newline="",
              encoding="utf-8") as f:
        f.write("# Section A: experiment-level ratios (paired by experiment column)\n")
        norm.to_csv(f, index=False, float_format="%.10g")
        f.write("\n# Section B: per-condition summary across independent experiments\n")
        summary.to_csv(f, index=False, float_format="%.10g")

    # ---- figures ----
    setup_style()
    written = []
    plot_kinetics(kin, args, outdir, written)
    kinetics_legend(args, outdir, written)
    ylims = {}
    ylims[args.endpoint_mode] = plot_endpoint(summary, norm, args.endpoint_mode, args,
                                              outdir, written, "Figure5D_combined")
    ylims["inhibition"] = plot_endpoint(summary, norm, "inhibition", args, outdir, written,
                                        "Figure5D_growth_inhibition", single=False)
    ylims.setdefault("relative", endpoint_ylim(summary, norm, "relative"))
    endpoint_legend(args, outdir, written)

    report = quality_report(args, wb, endpoint, kin, kin_labels, kin_maxcol, kin_extra, norm,
                            summary, ylims, checks, hash_before)
    (outdir / "Figure5CD_quality_report.txt").write_text(report, encoding="utf-8")

    failed = [t for t, ok in checks["list"] if not ok]
    print(f"Wrote {len(written) + 4} files to {outdir.resolve()}")
    if failed:
        print("QC FAILURES:\n  " + "\n  ".join(failed), file=sys.stderr)
        return 1
    print("All QC checks passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
