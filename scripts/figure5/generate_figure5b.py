"""Validated MAFFT G-INS-i alignment and journal-sized Figure 5B."""
from __future__ import annotations
import argparse
import csv
import hashlib
import io
import itertools
import json
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tempfile

import Bio
from Bio import SeqIO
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np

IDS = ['5', '7', '3', '6']
ACTIVITY = {'5': '+', '7': '+', '3': '+/−', '6': '−'}
COLORS = dict(conserved='#CBE6DF', associated='#A6CEC3', substitution='#F2DFD5',
              neutral='#F0F0F0', gap='#FFFFFF', text='#223137')


def read_fasta(path):
    records = list(SeqIO.parse(path, 'fasta'))
    seqs = {r.id: str(r.seq) for r in records}
    if len(records) != 4 or set(seqs) != set(IDS):
        raise ValueError('FASTA must contain exactly IDs 5, 7, 3, 6, once each.')
    for key, seq in seqs.items():
        if not seq or set(seq) - set('ACDEFGHIKLMNPQRSTVWY'):
            raise ValueError(f'Invalid sequence for {key}: use uppercase canonical amino acids; no stops/gaps.')
    return seqs


def read_metadata(path):
    with open(path, encoding='utf-8-sig', newline='') as handle:
        rows = list(csv.DictReader(handle))
    if len(rows) != 4 or {r.get('id') for r in rows} != set(IDS):
        raise ValueError('Metadata requires exactly IDs 5, 7, 3, 6 and columns id,activity.')
    result = {r['id']: r.get('activity') for r in rows}
    if result != ACTIVITY:
        raise ValueError(f'Activity assignments must be {ACTIVITY}.')
    return result


def write_fasta(path, seqs):
    Path(path).write_text(''.join(f'>{key}\n{seq}\n' for key, seq in seqs.items()), encoding='utf-8')


def validate_alignment(aligned, original):
    if set(aligned) != set(original) or len({len(s) for s in aligned.values()}) != 1:
        raise ValueError('Alignment IDs or row lengths are invalid.')
    for key in original:
        if aligned[key].replace('-', '') != original[key]:
            raise ValueError(f'Alignment changed the input sequence {key}.')
    if any(all(s[i] == '-' for s in aligned.values()) for i in range(len(next(iter(aligned.values()))))):
        raise ValueError('Alignment contains an all-gap column.')


def align(seqs, executable, reference, gap_open, gap_extend, out):
    executable = shutil.which(executable) or str(Path(executable).resolve())
    if not Path(executable).is_file():
        raise ValueError('MAFFT not found; install MAFFT and supply --mafft PATH.')
    with tempfile.TemporaryDirectory(prefix='figure5b_') as tmp:
        work = Path(tmp)
        write_fasta(work / 'input.fasta', {k: seqs[k] for k in [reference] + [i for i in IDS if i != reference]})
        base = [executable, '--amino', '--globalpair', '--maxiterate', '1000', '--thread', '1',
                '--bl', '62', '--op', str(gap_open), '--ep', str(gap_extend), '--inputorder', 'input.fasta']
        def command(args):
            if Path(executable).suffix.lower() in ('.bat', '.cmd'):
                return 'cmd.exe /d /s /c "' + subprocess.list2cmdline(args) + '"'
            return args
        actual = command([base[0], '--out', 'aligned.fasta', *base[1:]]) if Path(executable).suffix.lower() in ('.bat', '.cmd') else base
        result = subprocess.run(actual, cwd=work, capture_output=True, text=True)
        (out / 'mafft.log').write_text(result.stderr + '\n' + result.stdout, encoding='utf-8')
        if result.returncode:
            raise ValueError('MAFFT failed; see mafft.log.')
        output = (work / 'aligned.fasta').read_text() if (work / 'aligned.fasta').exists() else result.stdout
        records = list(SeqIO.parse(io.StringIO(output), 'fasta'))
        aligned = {r.id: str(r.seq) for r in records}
        if len(records) != 4:
            raise ValueError('MAFFT output must contain exactly four records.')
        validate_alignment(aligned, seqs)
        version = subprocess.run(command([executable, '--version']), cwd=work, capture_output=True, text=True)
    return aligned, {'command': actual, 'mafft_version': (version.stdout + version.stderr).strip()}


def identity(a, b):
    pairs = [(x, y) for x, y in zip(a, b) if x != '-' and y != '-']
    matches = sum(x == y for x, y in pairs)
    return matches, len(pairs), 100 * matches / len(pairs) if pairs else None


def conserved(aligned, group):
    return [len(set(column)) == 1 and column[0] != '-'
            for column in zip(*(aligned[k] for k in group))]


def longest_region(mask):
    best = (0, 0)
    start = 0
    for end, value in enumerate(mask + [False]):
        if not value:
            if end - start > best[1] - best[0]:
                best = start, end
            start = end + 1
    return best


def classification(aligned, key, i, reference):
    aa, ref = aligned[key][i], aligned[reference][i]
    if aa == '-':
        return 'gap'
    if conserved(aligned, IDS)[i]:
        return 'conserved'
    # Both unequivocally active peptides agree, while the control differs (or has a gap).
    if aligned['5'][i] == aligned['7'][i] != '-' and aligned['6'][i] != aligned['5'][i] and aa == aligned['5'][i]:
        return 'associated'
    if ref != '-' and aa != ref:
        return 'substitution'
    return 'neutral'


def summary(aligned, seqs, out):
    rows = []
    def add(metric, a='', b='', value='', denominator='', sequence=''):
        rows.append(dict(metric=metric, peptide_a=a, peptide_b=b, value=value, denominator=denominator, sequence=sequence))
    for key in IDS:
        add('ungapped_length_aa', key, value=len(seqs[key]))
    for a, b in itertools.combinations(IDS, 2):
        matches, n, pct = identity(aligned[a], aligned[b])
        add('identity_percent_excluding_pair_gap_columns', a, b, pct, n)
        add('identical_residue_pairs', a, b, matches, n)
    add('fully_conserved_columns_all_four', value=sum(conserved(aligned, IDS)))
    mask = conserved(aligned, ['5', '7', '3'])
    add('identical_columns_5_7_3', value=sum(mask))
    start, end = longest_region(mask)
    add('longest_contiguous_identical_region_5_7_3_length', value=end-start, sequence=aligned['5'][start:end])
    add('longest_region_alignment_start_1based', value=start+1 if end > start else '')
    add('longest_region_alignment_end_1based', value=end if end > start else '')
    with open(out / 'Figure5B_similarity_summary.csv', 'w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    return rows


def plot(aligned, seqs, metadata, cfg, panel=True):
    width = cfg.get('width_mm', 175)
    height = cfg.get('height_mm', 62)
    fs = cfg.get('font_size', 9)
    aa_fs = cfg.get('residue_font_size', 8.5)
    colors = COLORS | cfg.get('colors', {})
    order = cfg.get('order', IDS)
    if len(order) != 4 or set(order) != set(IDS):
        raise ValueError('Configured order must contain each peptide ID once.')
    plt.rcParams.update({'svg.fonttype': 'none', 'pdf.fonttype': 42,
                         'font.family': cfg.get('font_family', 'DejaVu Sans'), 'text.color': colors['text']})
    fig = plt.figure(figsize=(width/25.4, height/25.4), facecolor='white')
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set(xlim=(0, width), ylim=(height, 0))
    ax.axis('off')
    n = len(aligned['5'])
    left, right = 20, width-47
    cell = (right-left)/n
    # A conservative physical-width guard; exact text extents checked below as well.
    if cell < aa_fs * .63 * 25.4/72:
        raise ValueError('Residues would be too crowded; increase --width-mm.')
    texts, residue_texts = [], []
    def label(x, y, text, size=fs, **kw):
        obj = ax.text(x, y, text, fontsize=size, va='center', **kw)
        texts.append(obj)
        return obj
    if panel:
        label(2, 4, 'B', 12, fontweight='bold')
    label(3, 11, 'Peptide')
    label((left+right)/2, 11, 'Aligned amino acid sequence', ha='center')
    label(width-34, 11, 'Length\n(aa)', 8, ha='center')
    label(width-14, 11, 'Growth\ninhibition', 8, ha='center')
    for row, key in enumerate(order):
        y = 20+row*7
        label(6, y, f'#{key}')
        for i, aa in enumerate(aligned[key]):
            kind = classification(aligned, key, i, cfg.get('reference', '5'))
            ax.add_patch(Rectangle((left+i*cell, y-2.5), cell, 5, facecolor=colors[kind], linewidth=0))
            residue_texts.append(label(left+(i+.5)*cell, y, aa, aa_fs,
                                      ha='center', fontfamily=cfg.get('mono_family', 'DejaVu Sans Mono')))
        label(width-34, y, str(len(seqs[key])), ha='center')
        label(width-14, y, metadata[key], ha='center')
    legend = [('conserved', 'Identical: all four'), ('associated', 'Identical: #5/#7; differs in #6'),
              ('substitution', 'Differs from reference'), ('neutral', 'Other residue /'), ('gap', 'gap (−)')]
    for x, y, (kind, caption) in zip([3, 65, 3, 65, 101], [49,49,54,54,54], legend):
        ax.add_patch(Rectangle((x,y-1.5), 3, 3, facecolor=colors[kind], edgecolor='#AAAAAA', linewidth=.3))
        label(x+4, y, caption, 6.5)
    label(3, 59, '+ inhibition; +/− partial/variable inhibition; − no inhibition (qualitative).', 6.5)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    boxes = [t.get_window_extent(renderer) for t in texts]
    for a, b in itertools.combinations(boxes, 2):
        if a.overlaps(b):
            plt.close(fig)
            raise ValueError('Text overlaps; increase figure dimensions or adjust font sizes.')
    frame = fig.bbox
    if any(b.x0 < frame.x0 or b.x1 > frame.x1 or b.y0 < frame.y0 or b.y1 > frame.y1 for b in boxes):
        raise ValueError('Text falls outside the figure; increase dimensions.')
    xs = [t.get_position()[0] for t in residue_texts[:n]]
    if not np.allclose(np.diff(xs), cell):
        raise ValueError('Alignment columns are not equally spaced.')
    return fig, {'no_text_overlap': True, 'equal_column_spacing': True, 'column_width_mm': cell,
                 'alignment_columns': n, 'width_mm': width, 'height_mm': height}


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--fasta', type=Path, required=True, help='Unaligned FASTA: IDs 5,7,3,6.')
    p.add_argument('--metadata', type=Path, required=True, help='CSV with id,activity columns.')
    p.add_argument('--reference', choices=IDS, default='5', help='First MAFFT input and coloring reference (default 5).')
    p.add_argument('--mafft', default='mafft', help='MAFFT executable or Windows .bat path.')
    p.add_argument('--outdir', type=Path, default=Path('results'), help='Output folder.')
    p.add_argument('--gap-open', type=float, default=1.53, help='MAFFT --op gap-opening penalty.')
    p.add_argument('--gap-extend', type=float, default=0.123, help='MAFFT --ep offset, extension-like penalty; not a conventional affine extension cost.')
    p.add_argument('--width-mm', type=float, help='Figure width (default 175 mm).')
    p.add_argument('--format', nargs='+', choices=['svg','pdf','png'], default=['svg','pdf','png'], help='Export formats; PNG uses 600 dpi.')
    p.add_argument('--show-panel-label', action=argparse.BooleanOptionalAction, default=True, help='Show B; disable with --no-show-panel-label.')
    p.add_argument('--config', type=Path, help='Optional JSON style configuration.')
    args = p.parse_args(argv)
    try:
        seqs, metadata = read_fasta(args.fasta), read_metadata(args.metadata)
        if args.gap_open < 0 or args.gap_extend < 0:
            raise ValueError('Gap penalties must be nonnegative.')
        cfg = json.loads(args.config.read_text(encoding='utf-8')) if args.config else {}
        cfg['reference'] = args.reference
        if args.width_mm is not None:
            cfg['width_mm'] = args.width_mm
        args.outdir.mkdir(parents=True, exist_ok=True)
        aligned, provenance = align(seqs, args.mafft, args.reference, args.gap_open, args.gap_extend, args.outdir)
        fig, layout = plot(aligned, seqs, metadata, cfg, args.show_panel_label)
        write_fasta(args.outdir / 'Figure5B_alignment.fasta', {k: aligned[k] for k in IDS})
        write_fasta(args.outdir / 'Figure5B_input.fasta', seqs)
        summary(aligned, seqs, args.outdir)
        for fmt in args.format:
            fig.savefig(args.outdir / f'Figure5B_peptide_alignment.{fmt}', dpi=600, facecolor='white')
        plt.close(fig)
        provenance.update(python=platform.python_version(), biopython=Bio.__version__, matplotlib=matplotlib.__version__,
                          numpy=np.__version__, argv=sys.argv, config=cfg, layout=layout,
                          input_sha256={str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in [args.fasta,args.metadata]},
                          sequence_source='User-supplied sequences; no PowerPoint extraction performed.',
                          identity_denominator='Columns in the joint MSA where neither member of the pair is a gap.')
        (args.outdir / 'provenance.json').write_text(json.dumps(provenance, indent=2, ensure_ascii=False), encoding='utf-8')
        print(f'Generated Figure 5B in {args.outdir.resolve()}')
    except (ValueError, OSError, KeyError) as exc:
        p.exit(2, f'Error: {exc}\n')


if __name__ == '__main__':
    main()
