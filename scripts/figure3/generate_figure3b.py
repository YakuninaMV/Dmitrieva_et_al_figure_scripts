"""Reproducible, semi-quantitative Gp19 spot-assay heatmaps."""
import argparse
from pathlib import Path
import warnings

import numpy as np
import pandas as pd
import openpyxl
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Patch

GENOTYPES = ['ΔptsI', 'ΔptsH', 'ΔptsG', 'Δcrr', 'ΔydhQ']
MEDIA = ['LB', 'M9 + fructose', 'M9 + glycerol']
BLOCKS = [3, 11, 19]
CMAP = LinearSegmentedColormap.from_list('peach_white_mint', ['#F2DFD5', '#F7F8F6', '#A6D2C6'])
CMAP = CMAP.with_extremes(bad='#EDEDED')


def extract_data(path):
    wb = openpyxl.load_workbook(path, data_only=True)
    ws = wb.worksheets[0]
    records, audit = [], []
    for medium, start in zip(MEDIA, BLOCKS):
        found = {}
        for row in range(start, start + 5):
            name = str(ws.cell(row, 1).value).strip().removeprefix('Δ')
            # The source/request also uses yhdQ; canonical figure label is ydhQ.
            name = {'yhdQ': 'ydhQ'}.get(name, name)
            genotype = 'Δ' + name
            if genotype not in GENOTYPES or genotype in found:
                raise ValueError(f'Unexpected/duplicate genotype at A{row}: {name}')
            values = []
            for col in (2, 3, 4):
                value = ws.cell(row, col).value if medium != MEDIA[1] or col != 4 else None
                if value is None:
                    if col != 4:
                        raise ValueError(f'Missing mean at {ws.cell(row, col).coordinate}')
                    values.append(np.nan)
                elif not isinstance(value, (int, float)) or not np.isfinite(value):
                    raise ValueError(f'Invalid number at {ws.cell(row, col).coordinate}')
                else:
                    values.append(value)
                audit.append(f'{medium}, {genotype}, {ws.cell(row, col).coordinate}: {values[-1]!r}')
            control, gp19, sd = values
            flags = []
            valid = control > 0 and gp19 >= 0
            if control == 0:
                flags.append('zero control denominator')
            if control < 0 or gp19 < 0 or (np.isfinite(sd) and sd < 0):
                flags.append('invalid negative input')
                valid = False
            if gp19 == 0:
                flags.append('zero observed Gp19 response')
            if control > 1 or gp19 > 1:
                flags.append('input response exceeds 1')
            normalized = gp19 / control if valid else np.nan
            if np.isfinite(normalized) and normalized > 1:
                flags.append('normalized response exceeds 1')
            found[genotype] = dict(medium=medium, genotype=genotype, control_mean=control,
                                   gp19_mean=gp19, gp19_sd=sd, normalized_response=normalized,
                                   valid_normalization=valid, quality_flag='; '.join(flags) or 'OK')
        if set(found) != set(GENOTYPES):
            raise ValueError(f'Incomplete block: {medium}')
        records.extend(found[g] for g in GENOTYPES)
    wb.close()
    return pd.DataFrame(records), audit


def matrix(data, column):
    result = data.pivot(index='genotype', columns='medium', values=column).reindex(index=GENOTYPES, columns=MEDIA)
    # Preserve negative raw inputs in CSV; exclude them from visualization.
    return result.mask(result < 0).to_numpy(dtype=float)


def figure_matrix(data, column):
    """Return display values, applying the requested M9 ΔptsI N/A rule."""
    values = matrix(data, column).copy()
    if column in {'control_mean', 'gp19_mean'}:
        # The M9 ΔptsI control and Gp19 observations are not interpretable
        # in the requested figures, while their source values remain in CSV.
        values[0, 1:] = np.nan
    return values


def upper_limit(arrays, requested=None):
    finite = np.concatenate([a[np.isfinite(a)] for a in arrays])
    actual = max(1., float(finite.max())) if finite.size else 1.
    if requested is not None:
        if not np.isfinite(requested) or requested <= 0 or requested < actual:
            raise ValueError(f'--vmax must be finite and at least {actual:g}; clipping is prohibited')
        return requested
    return actual


def draw(ax, values, vmax, title, show_sd=None, show_ylabels=True, image_aspect='equal'):
    ax.imshow(np.ma.masked_invalid(values), cmap=CMAP, vmin=0, vmax=vmax,
              aspect=image_aspect, interpolation='nearest')
    ax.set_xticks(range(3), ['LB', 'M9 +\nfructose', 'M9 +\nglycerol'], fontsize=9)
    ax.set_yticks(range(5), GENOTYPES if show_ylabels else [''] * 5, fontsize=9)
    if show_ylabels:
        for label in ax.get_yticklabels()[:-1]:
            label.set_fontstyle('italic')
        ax.get_yticklabels()[-1].set_fontweight('bold')
    ax.tick_params(length=0, pad=7)
    ax.set_title(title, fontsize=10, pad=12)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.axhline(3.5, color='#AAAAAA', lw=.6)
    for i in range(5):
        for j in range(3):
            value = values[i, j]
            label = f'{value:.2f}' if np.isfinite(value) else 'N/A'
            if show_sd is not None and np.isfinite(value) and np.isfinite(show_sd[i, j]):
                if show_sd[i, j] >= 0:
                    label += f'\n± {show_sd[i, j]:.2f}'
            ax.text(j, i, label, ha='center', va='center', fontsize=8.5, color='#252525')


def export(data, out, vmax=None, panel=False, show_sd=False):
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'svg.fonttype': 'none',
                         'pdf.fonttype': 42, 'font.size': 9, 'figure.facecolor': 'white'})
    raw, control, normalized = [figure_matrix(data, c) for c in ['gp19_mean', 'control_mean', 'normalized_response']]
    common = upper_limit([raw, control], vmax)
    specs = [('raw_heatmap', [raw], ['pGp19'], 'Gp19 Ara/Glucose mean ratio', common),
             ('normalized_heatmap', [normalized], ['pGp19 / pStr1'], 'Ratio of mean Ara/Glucose responses', upper_limit([normalized], vmax)),
             ('control_heatmap', [control], ['pStr1'], 'Empty-vector Ara/Glucose mean ratio', common),
             ('comparison', [control, raw], ['pStr1', 'pGp19'], 'Ara/Glucose growth ratio', common)]
    exports = []
    for name, arrays, titles, barlabel, limit in specs:
        is_comparison = len(arrays) == 2
        fig = plt.figure(figsize=((165 if is_comparison else 175) / 25.4,
                                  (94 if is_comparison else 112) / 25.4))
        # Fixed page width; nearly square cells with space for horizontal category labels.
        if len(arrays) == 2:
            # Keep cell dimensions fixed while halving the inter-plasmid gap.
            # Fill the axes directly so the 3-column panels have a compact,
            # controlled gap of about one quarter of a cell width.
            positions = [[.13, .22, .34, .68], [.50, .22, .34, .68]]
            cpos = [.85, .25, .022, .56]
        else:
            positions = [[.24, .22, .39, .65]]
            cpos = [.73, .27, .025, .55]
        for values, title, pos in zip(arrays, titles, positions):
            ax = fig.add_axes(pos)
            sd = figure_matrix(data, 'gp19_sd') if show_sd and title == 'pGp19' else None
            draw(ax, values, limit, title, sd,
                 show_ylabels=(not is_comparison or pos == positions[0]),
                 image_aspect=('auto' if is_comparison else 'equal'))
            if len(arrays) == 2:
                ax.set_xticklabels(['LB', 'M9 +\nfructose', 'M9 +\nglycerol'], fontsize=8)
            assert values.shape == (5, 3)
        cb = fig.colorbar(plt.cm.ScalarMappable(norm=Normalize(0, limit), cmap=CMAP), cax=fig.add_axes(cpos))
        cb.set_label(barlabel, fontsize=8)
        cb.ax.tick_params(labelsize=8)
        cb.outline.set_visible(False)
        if is_comparison:
            fig.legend(handles=[Patch(facecolor='#EDEDED', label='N/A — undefined ratio; 0.00 — measured zero')],
                       loc='lower center', bbox_to_anchor=(.49, .055), frameon=False, fontsize=8,
                       handlelength=.8, handleheight=.8, borderpad=.1, handletextpad=.35)
        else:
            fig.legend(handles=[Patch(facecolor='#EDEDED', label='N/A: missing or undefined; measured zero = 0.00')],
                       loc='lower center', bbox_to_anchor=(.5, .035), frameon=False, fontsize=8)
        if panel:
            fig.text(.025, .94, 'B', fontsize=11, weight='bold')
        for ext in ['svg', 'pdf', 'png']:
            target = out / f'Figure3B_{name}.{ext}'
            fig.savefig(target, dpi=600, facecolor='white', bbox_inches='tight', pad_inches=.03)
            exports.append(target.name)
        plt.close(fig)
    return exports


def summarize_replicates(counts):
    """Optional future adapter; never reconstruct counts from reported means."""
    keys = ['medium', 'genotype', 'plasmid']
    required = keys + ['replicate', 'positive_spots_arabinose', 'positive_spots_glucose']
    if not set(required).issubset(counts.columns):
        raise ValueError('Missing replicate columns')
    if counts.duplicated(keys + ['replicate']).any():
        raise ValueError('Duplicate replicate identifiers')
    c = counts.copy()
    spot = c[['positive_spots_arabinose', 'positive_spots_glucose']].to_numpy(dtype=float)
    if not np.isfinite(spot).all() or (spot < 0).any() or (spot != np.floor(spot)).any():
        raise ValueError('Spot counts must be finite nonnegative integers')
    c['ratio'] = c.positive_spots_arabinose.div(c.positive_spots_glucose.where(c.positive_spots_glucose > 0))
    return c.groupby(keys, sort=False).ratio.agg(['mean', 'std', 'count']).reset_index()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input', required=True, type=Path)
    p.add_argument('--output-dir', default=Path('results'), type=Path)
    p.add_argument('--show-panel-label', action='store_true')
    p.add_argument('--show-sd', action='store_true')
    p.add_argument('--vmax', type=float)
    args = p.parse_args()
    data, audit = extract_data(args.input)
    # Validate all color ranges before writing any figure.
    upper_limit([matrix(data, 'gp19_mean'), matrix(data, 'control_mean')], args.vmax)
    upper_limit([matrix(data, 'normalized_response')], args.vmax)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    data.to_csv(args.output_dir / 'Figure3B_processed_data.csv', index=False, na_rep='NaN')
    exports = export(data, args.output_dir, args.vmax, args.show_panel_label, args.show_sd)
    report = [f'Source: {args.input.resolve()}', 'Worksheet: first worksheet',
              'All 3 medium blocks and 5 genotypes validated; 15 combinations per panel.',
              f'Media order: {MEDIA}', f'Genotype order: {GENOTYPES}',
              'Source values preserved without rounding or imputation in CSV; negative values masked in figures.',
              'Figure display rule: ΔptsI control and Gp19 values in both M9 media are shown as N/A; source values remain in CSV.',
              'Raw/control share color limits, including in the comparison.',
              'Normalized response = ratio of two reported means, not mean of paired replicate ratios.',
              'Semi-quantitative positive-dilution-spot response; not CFU, survival fraction, or viability percentage.',
              'Three assay repeats reported by study context; replicate counts unavailable.',
              'SD is not propagated to normalized responses. No hypothesis tests performed.', '', 'Quality flags:']
    for r in data.itertuples():
        if r.quality_flag != 'OK':
            report.append(f'{r.medium} | {r.genotype}: {r.quality_flag}')
            warnings.warn(report[-1])
        if pd.isna(r.gp19_sd):
            report.append(f'{r.medium} | {r.genotype}: missing Gp19 SD (NaN)')
    report += ['', 'Cell-level extraction audit (Excel cached numerical values):'] + audit
    report += ['', 'Exports (each panel has all 15 positions; comparison has 15 per side):'] + exports
    (args.output_dir / 'Figure3B_quality_report.txt').write_text('\n'.join(report), encoding='utf-8')
    print(f'Created {len(exports)} figure files, CSV, and quality report in {args.output_dir}')


if __name__ == '__main__':
    main()
