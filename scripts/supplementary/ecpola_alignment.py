"""Reproducible full-length MAFFT L-INS-i alignment and reference-centred figure."""
from __future__ import annotations

import argparse
from collections import Counter
import csv
import hashlib
import io
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle, FancyArrow
import numpy as np
from Bio import SeqIO
from docx import Document

PANEL = [('E. coli', 'NP_418300.1'), ('P. aeruginosa', 'NP_254180.1'),
         ('S. sonnei', 'AAZ90553.1'), ('S. enterica', 'ACY91167.1'),
         ('V. cholerae', 'AAF93286.1'), ('B. subtilis', 'NP_390787.1'),
         ('T. aquaticus', 'AAA27507.1')]
AA = set('ACDEFGHIKLMNPQRSTVWY')
SHORT_NAMES = {'E. coli': 'E. coli', 'P. aeruginosa': 'P. aerug.',
               'S. sonnei': 'S. sonn.', 'S. enterica': 'S. enter.',
               'V. cholerae': 'V. chol.', 'B. subtilis': 'B. subt.',
               'T. aquaticus': 'T. aquat.'}


def read_docx(path):
    # XML paragraph order includes table cells, without duplicating merged cells.
    doc = Document(path)
    lines = [''.join(p.xpath('.//w:t/text()')) for p in doc.element.body.xpath('.//w:p')]
    sequences = {}
    current = None
    for line in lines:
        for text in line.splitlines():
            text = text.strip()
            if not text:
                continue
            if text.startswith('>'):
                hits = [acc for _, acc in PANEL if re.search(r'(?<![A-Z0-9])' + re.escape(acc) + r'(?![0-9])', text)]
                if len(hits) != 1:
                    raise ValueError(f'Unrecognised or ambiguous FASTA header: {text}')
                current = hits[0]
                if current in sequences:
                    raise ValueError(f'Duplicate accession: {current}')
                sequences[current] = ''
            else:
                seq = re.sub(r'\s+', '', text)
                if current is None or not set(seq) <= AA:
                    raise ValueError(f'Invalid sequence text in DOCX: {text[:80]}')
                sequences[current] += seq
    if set(sequences) != {acc for _, acc in PANEL} or not all(sequences.values()):
        raise ValueError('DOCX must contain exactly the seven nonempty requested sequences.')
    if len(sequences[PANEL[0][1]]) < 688 or sequences[PANEL[0][1]][687] != 'R':
        raise ValueError('Reference residue 688 is not R. Check DOCX and numbering.')
    return sequences


def fasta(path, seqs):
    path.write_text(''.join(f'>{acc}\n{seqs[acc]}\n' for _, acc in PANEL), encoding='ascii')


def run_mafft(seqs, executable, out):
    executable = shutil.which(executable) or (str(Path(executable).resolve()) if Path(executable).is_file() else None)
    if executable is None:
        raise ValueError('MAFFT unavailable. Install from https://mafft.ddbj.nig.ac.jp/alignment/software/ '
                         'or conda install -c conda-forge -c bioconda mafft; pass --mafft PATH. No fallback is used.')
    executable = str(Path(executable).resolve())
    with tempfile.TemporaryDirectory(prefix='pola_') as tmp:
        work = Path(tmp)
        fasta(work / 'input.fasta', seqs)
        command = [executable, '--localpair', '--maxiterate', '1000', '--thread', '1', 'input.fasta']
        if Path(executable).suffix.lower() in ('.bat', '.cmd'):
            # Official Windows wrapper writes with --out (stdout may include wrapper text).
            command = [executable, '--out', 'aligned.fasta', *command[1:]]
            command = 'cmd.exe /d /s /c "' + subprocess.list2cmdline(command) + '"'
        result = subprocess.run(command, cwd=work, capture_output=True, text=True)
        (out / 'mafft.log').write_text(result.stderr + '\n' + result.stdout, encoding='utf-8')
        if result.returncode:
            raise ValueError(f'MAFFT failed ({result.returncode}); see {out / "mafft.log"}')
        text = (work / 'aligned.fasta').read_text() if (work / 'aligned.fasta').exists() else result.stdout
        records = list(SeqIO.parse(io.StringIO(text), 'fasta'))
    aligned = {r.id: str(r.seq).upper() for r in records}
    if len(records) != 7 or set(aligned) != set(seqs) or len({len(s) for s in aligned.values()}) != 1:
        raise ValueError('MAFFT output has unexpected identifiers or unequal alignment lengths.')
    for acc, seq in aligned.items():
        if seq.replace('-', '') != seqs[acc]:
            raise ValueError(f'MAFFT output changed source sequence {acc}')
    return aligned, command


def column_numbers(seq):
    n = 0
    result = []
    for aa in seq:
        n += aa != '-'
        result.append(n if aa != '-' else None)
    return result


def conservation(column):
    counts = Counter(aa for aa in column if aa in AA)
    return max(counts.values(), default=0) / len(column)


def secondary(path, reference):
    """Explicit, experimentally sourced E. coli reference-numbered annotations only.

    TSV columns: residue, aa, state (H/E/C), source. Missing residues are omitted.
    The producer is responsible for experimental-chain to reference mapping.
    """
    states = {}
    with path.open(encoding='utf-8-sig', newline='') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            n = int(row['residue'])
            if n in states or not 1 <= n <= len(reference) or row['aa'] != reference[n-1]:
                raise ValueError(f'Secondary annotation numbering/sequence mismatch: {n}')
            if row['state'] not in ('H', 'E', 'C') or not row['source'].strip():
                raise ValueError('Secondary annotation needs H/E/C states and a documented source.')
            states[n] = row['state']
    return states


def draw(local, numbers, scores, target, args, out, states):
    plt.rcParams.update({'pdf.fonttype': 42, 'svg.fonttype': 'none', 'font.family': 'DejaVu Sans'})
    groups = [('AILMFWV', '#80a0f0'), ('KR', '#f01505'), ('DE', '#c048c0'),
              ('NQST', '#15c015'), ('C', '#f08080'), ('G', '#f09048'),
              ('P', '#ffff00'), ('HY', '#15a4a4')]
    if args.color_scheme == 'Zappo':
        groups = [('ILVAM', '#ffafaf'), ('FWY', '#ffc800'), ('KRH', '#6464ff'),
                  ('DE', '#ff0000'), ('STNQ', '#00ff00'), ('PG', '#ff00ff'), ('C', '#ffff00')]
    colors = {aa: color for letters, color in groups for aa in letters}
    if args.color_scheme == 'Taylor':
        # Fixed residue-specific palette matching the reference's multicolour cells.
        colors = dict(zip('ACDEFGHIKLMNPQRSTVWY',
                          ['#ccff00', '#ffff00', '#ff0000', '#ff0066', '#00ff66',
                           '#ff9900', '#0066ff', '#66ff00', '#6600ff', '#33ff00',
                           '#00ff00', '#cc00ff', '#ffcc00', '#ff00cc', '#0000ff',
                           '#ff3300', '#ff6600', '#99ff00', '#00ccff', '#00ffcc']))
    width = len(next(iter(local.values())))
    fig = plt.figure(figsize=(2.0 + width * .13, 3.7 + bool(states) * .48), facecolor='white')
    ax = fig.add_axes([.015, .04, .97, .94])
    ax.set_xlim(-18, width + 4)
    ax.set_ylim(9.25, -4.1 if states else -2.8)
    ax.axis('off')
    cmap = (LinearSegmentedColormap.from_list('ReferenceRed', ['#fffafa', '#ffb3b7', '#ef0000', '#b50000'])
            if args.conservation_cmap == 'ReferenceRed' else matplotlib.colormaps[args.conservation_cmap])
    column_counts = [Counter(local[acc][j] for _, acc in PANEL if local[acc][j] != '-')
                     for j in range(width)]
    # Gamma changes colour contrast only; exported identity fractions remain raw.
    def conservation_color(score):
        return cmap(score ** args.conservation_gamma)
    for i, (name, acc) in enumerate(PANEL):
        ax.text(-8.5, i, SHORT_NAMES[name], ha='right', fontstyle='italic', va='center', fontsize=9)
        ax.text(-1.1, i, acc, ha='right', va='center', fontsize=8)
        occupied = [n for n in numbers[acc] if n is not None]
        ax.text(width + .6, i, str(occupied[-1]) if occupied else '', va='center', fontsize=7)
        for j, aa in enumerate(local[acc]):
            text_color = 'black'
            if aa != '-':
                if args.color_scheme == 'Reference':
                    counts = column_counts[j]
                    frequency = counts[aa] / len(PANEL)
                    maximum = max(counts.values())
                    if counts[aa] == maximum:
                        face = conservation_color(frequency)
                        text_color = 'white' if frequency >= 6/7 else 'black'
                    else:
                        strength = .2 + .5 * (maximum / len(PANEL))
                        face = (1-strength*.65, 1-strength*.3, 1)
                    ax.add_patch(Rectangle((j-.5, i-.49), 1, .98, facecolor=face, linewidth=0))
                else:
                    ax.add_patch(Rectangle((j-.5, i-.49), 1, .98, facecolor=colors.get(aa, 'white'), alpha=.35, linewidth=0))
            ax.text(j, i, aa, ha='center', va='center', fontfamily='DejaVu Sans Mono', fontsize=9, color=text_color)
    refnums = numbers[PANEL[0][1]]
    for j, n in enumerate(refnums):
        if n is not None and n != 688 and (n-688) % 10 == 0:
            ax.text(j, -1.55, str(n), ha='center', va='center', fontsize=9)
            ax.plot([j, j], [-1.18, -.64], color='black', lw=.85)
    accent = '#d00000'
    ax.text(target, -2.45 if not states else -3.7, 'R688', ha='center',
            va='center', fontsize=11, color=accent)
    # Only an overhead arrow; the aligned cells are left unobscured.
    top = -2.13 if not states else -3.38
    ax.annotate('', xy=(target, -.52), xytext=(target, top),
                arrowprops={'arrowstyle': '-|>', 'color': accent, 'lw': 1.3}, zorder=5)
    if states:
        ax.text(-17, -2.7, 'EcPolA secondary structure', fontsize=9, va='center')
        # Split runs at gaps, unobserved residues, and structure transitions.
        j = 0
        while j < width:
            state = states.get(refnums[j])
            end = j+1
            while end < width and state and states.get(refnums[end]) == state:
                end += 1
            if state == 'H':
                x = np.linspace(j-.45, end-.55, max(20, (end-j)*20))
                ax.plot(x, -2.7 + .22*np.sin((x-j+.45)*2*np.pi), color='#00aeb3', lw=2.5)
            elif state == 'E':
                ax.add_patch(FancyArrow(j-.45, -2.7, end-j-.1, 0, width=.16,
                                       head_width=.4, head_length=min(.8, (end-j)*.4),
                                       length_includes_head=True, color='#00aeb3', linewidth=0))
            elif state == 'C':
                ax.plot([j-.45, end-.55], [-2.7, -2.7], color='black', lw=.8)
            j = end
    ax.text(-17, 7.15, 'Conservation', va='center', fontsize=9, fontweight='bold')
    for j, score in enumerate(scores):
        height = .95 * score
        ax.add_patch(Rectangle((j-.5, 7.55-height), 1, height, facecolor=conservation_color(score), edgecolor='white', linewidth=.25))
    ax.plot([-.5, width-.5], [7.55, 7.55], color='#999999', lw=.4)
    # Vector rectangles keep the legend fully vector in SVG/PDF.
    left, legend_width = max(-.5, width/2-10), 20
    for k in range(200):
        ax.add_patch(Rectangle((left+k*legend_width/200, 8.25), legend_width/200+.002, .28,
                               facecolor=conservation_color(k/199), linewidth=0))
    ax.text(left-.7, 8.4, '0%', fontsize=7, ha='right', va='center')
    ax.text(left+legend_width+.7, 8.4, '100% identity', fontsize=7, ha='left', va='center')
    for fraction in (4/7, 5/7, 6/7):
        x = left + legend_width*fraction
        ax.plot([x, x], [8.54, 8.66], color='#555555', lw=.5)
        ax.text(x, 8.92, f'{fraction:.0%}', fontsize=6, ha='center', va='center')
    for ext in ('png', 'svg', 'pdf'):
        fig.savefig(out / f'ecpola_r688_alignment.{ext}', dpi=args.dpi, facecolor='white')
    plt.close(fig)


def main():
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, default=here/'PolA-homologs1.docx')
    parser.add_argument('--output-dir', type=Path, default=here/'alignment_results')
    parser.add_argument('--window', type=int, default=30)
    parser.add_argument('--dpi', type=int, default=600)
    parser.add_argument('--show-secondary-structure', action=argparse.BooleanOptionalAction, default=False)
    parser.add_argument('--secondary-structure-tsv', type=Path)
    parser.add_argument('--color-scheme', choices=['Reference', 'Taylor', 'ClustalX', 'Zappo'], default='Reference')
    parser.add_argument('--conservation-cmap', default='ReferenceRed')
    parser.add_argument('--conservation-gamma', type=float, default=3.0,
                        help='Colour contrast exponent; 1 is linear, 3 separates high identities (default).')
    parser.add_argument('--mafft', default='mafft')
    args = parser.parse_args()
    try:
        if args.window < 0 or args.dpi < 300:
            raise ValueError('Window must be nonnegative; dpi must be at least 300.')
        if not np.isfinite(args.conservation_gamma) or args.conservation_gamma <= 0:
            raise ValueError('Conservation gamma must be finite and positive.')
        if args.conservation_cmap != 'ReferenceRed' and args.conservation_cmap not in matplotlib.colormaps:
            raise ValueError('Unknown conservation colormap.')
        seqs = read_docx(args.input)
        ref = PANEL[0][1]
        if args.window > min(687, len(seqs[ref])-688):
            raise ValueError('Requested symmetric window extends beyond the reference sequence.')
        states = {}
        if args.show_secondary_structure:
            if not args.secondary_structure_tsv:
                raise ValueError('--show-secondary-structure requires a verified --secondary-structure-tsv; see script docstring.')
            states = secondary(args.secondary_structure_tsv, seqs[ref])
        out = args.output_dir
        out.mkdir(parents=True, exist_ok=True)
        aligned, command = run_mafft(seqs, args.mafft, out)
        full_numbers = {acc: column_numbers(aligned[acc]) for _, acc in PANEL}
        start = full_numbers[ref].index(688-args.window)
        stop = full_numbers[ref].index(688+args.window)+1
        target = full_numbers[ref].index(688)-start
        local = {acc: aligned[acc][start:stop] for _, acc in PANEL}
        numbers = {acc: ns[start:stop] for acc, ns in full_numbers.items()}
        scores = [conservation([local[acc][j] for _, acc in PANEL]) for j in range(stop-start)]
        fasta(out/'ecpola_input_sequences.fasta', seqs)
        fasta(out/'ecpola_full_mafft_alignment.fasta', aligned)
        fasta(out/'ecpola_r688_local_alignment.fasta', local)
        with (out/'ecpola_alignment_column_map.tsv').open('w', newline='', encoding='utf-8') as handle:
            writer = csv.writer(handle, delimiter='\t')
            writer.writerow(['local_column_1based', 'full_msa_column_1based', *[acc+'_residue' for _, acc in PANEL]])
            for j in range(stop-start):
                writer.writerow([j+1, start+j+1, *[numbers[acc][j] for _, acc in PANEL]])
        with (out/'ecpola_conservation.tsv').open('w', newline='', encoding='utf-8') as handle:
            writer = csv.writer(handle, delimiter='\t')
            writer.writerow(['local_column_1based', 'full_msa_column_1based', 'ecoli_residue', 'column', 'identity_fraction', 'gap_count'])
            for j, score in enumerate(scores):
                col = ''.join(local[acc][j] for _, acc in PANEL)
                writer.writerow([j+1, start+j+1, numbers[ref][j], col, f'{score:.10f}', col.count('-')])
        draw(local, numbers, scores, target, args, out, states)
        metadata = {'input': str(args.input.resolve()), 'input_sha256': hashlib.sha256(args.input.read_bytes()).hexdigest(),
                    'mafft_command': command, 'window': args.window, 'dpi': args.dpi,
                    'color_scheme': args.color_scheme, 'conservation_cmap': args.conservation_cmap,
                    'conservation_gamma': args.conservation_gamma,
                    'secondary_structure': bool(states), 'secondary_annotation': str(args.secondary_structure_tsv),
                    'sequence_lengths': {acc: len(s) for acc, s in seqs.items()},
                    'full_alignment_columns': len(aligned[ref]), 'local_alignment_columns': stop-start,
                    'R688_local_column_1based': target+1, 'R688_full_column_1based': start+target+1,
                    'R688_homolog_residues': {acc: local[acc][target] for _, acc in PANEL},
                    'metric': 'maximum canonical amino-acid count / 7; gaps excluded from counts, included in denominator'}
        (out/'run_metadata.json').write_text(json.dumps(metadata, indent=2), encoding='utf-8')
        print(json.dumps(metadata, indent=2))
    except (ValueError, OSError, subprocess.SubprocessError) as error:
        parser.exit(1, f'Error: {error}\n')


if __name__ == '__main__':
    main()
