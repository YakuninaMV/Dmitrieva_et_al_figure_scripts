"""Create a Protter-like topology diagram for the Gp19 parent protein.

The diagram is a transparent, reproducible schematic: it uses the supplied
69-aa parent sequence, two user-specified membrane-spanning segments, and the
validated Figure 5B peptide alignment for coloring. It does not infer a new
topology or claim that sequence similarity proves function.
"""
from __future__ import annotations

import argparse
import csv
import io
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle
from Bio import SeqIO

EXPECTED_PARENT = 'MIYLGWFTIIFVTMSLCLFYVFCHRSIRESHPGVIEKQTTRKIVIWAGILLALAYLNEISRVYIEQMVT'
EXPECTED_PEPTIDES = {
    '5': 'MLLLYIVIWAGILLALAYLNEISRVYRR',
    '7': 'MLLLYIVIWAGIIGTRLLK',
    '3': 'MLLLYIVIWAGILWHSLT',
    '6': 'MLLLLLFGLVSIGTRLLK',
}
COLORS = {
    'all_four': '#CBE6DF',
    'active_shared': '#A6CEC3',
    'substitution': '#F2DFD5',
    'other_5': '#F0F0F0',
    'unmapped': '#FFFFFF',
    'membrane': '#F4A078',
    'text': '#223137',
}


def read_single_fasta(path: Path) -> str:
    records = list(SeqIO.parse(path, 'fasta'))
    if len(records) != 1:
        raise ValueError(f'{path} must contain exactly one FASTA record.')
    sequence = str(records[0].seq).upper()
    if not sequence or set(sequence) - set('ACDEFGHIKLMNPQRSTVWY'):
        raise ValueError(f'{path} contains invalid amino-acid symbols.')
    return sequence


def read_peptides(path: Path) -> dict[str, str]:
    records = list(SeqIO.parse(path, 'fasta'))
    peptides = {r.id: str(r.seq).upper() for r in records}
    if set(peptides) != set(EXPECTED_PEPTIDES) or len(records) != 4:
        raise ValueError('Peptide FASTA must contain exactly IDs 5, 7, 3, and 6.')
    if peptides != EXPECTED_PEPTIDES:
        raise ValueError('Peptide FASTA differs from the verified sequences used for Figure 5B.')
    return peptides


def read_alignment(path: Path, peptides: dict[str, str]) -> dict[str, str]:
    records = list(SeqIO.parse(path, 'fasta'))
    aligned = {r.id: str(r.seq).upper() for r in records}
    if set(aligned) != set(peptides) or len(records) != 4:
        raise ValueError('Alignment must contain exactly peptide IDs 5, 7, 3, and 6.')
    if len({len(s) for s in aligned.values()}) != 1:
        raise ValueError('Alignment rows have unequal lengths.')
    for key, sequence in peptides.items():
        if aligned[key].replace('-', '') != sequence:
            raise ValueError(f'Alignment changes peptide #{key}.')
    return aligned


def column_kind(aligned: dict[str, str], column: int) -> str:
    values = [aligned[key][column] for key in ('5', '7', '3', '6')]
    if values[0] != '-' and len(set(values)) == 1:
        return 'all_four'
    if aligned['5'][column] != '-' and aligned['5'][column] == aligned['7'][column] == aligned['3'][column] and aligned['6'][column] != aligned['5'][column]:
        return 'active_shared'
    if aligned['5'][column] != '-' and aligned['5'][column] != aligned['6'][column] and aligned['6'][column] != '-':
        return 'substitution'
    return 'other_5'


def parent_color(parent_position: int, aligned: dict[str, str], parent_start: int, peptide_start: int) -> str:
    """Return the same semantic color used in Figure 5B for a parent residue.

    The exact parent-derived anchor is peptide #5 residues 7--26 mapped to
    parent residues 44--63 by default. Positions outside this anchor are white.
    """
    column = peptide_start - 1 + (parent_position - parent_start)
    if parent_start <= parent_position < parent_start + 20 and 0 <= column < len(aligned['5']):
        return COLORS[column_kind(aligned, column)]
    return COLORS['unmapped']


def bezier(p0, p1, p2, p3, t):
    u = 1 - t
    return (u**3*p0[0] + 3*u*u*t*p1[0] + 3*u*t*t*p2[0] + t**3*p3[0],
            u**3*p0[1] + 3*u*u*t*p1[1] + 3*u*t*t*p2[1] + t**3*p3[1])


def topology_positions(n: int) -> list[tuple[float, float]]:
    """Place residues in the same N-to-C path as the reference schematic."""
    if n != 69:
        raise ValueError('The topology layout is defined for the 69-aa parent sequence.')
    positions: list[tuple[float, float]] = []
    positions.extend((2.20, y) for y in _linspace(11.25, 3.70, 24))      # 1--24
    positions.extend(bezier((2.20, 3.35), (2.00, .80), (6.35, .80), (6.25, 3.35), t)
                     for t in _linspace(.04, .96, 19))                   # 25--43
    positions.extend((6.25, y) for y in _linspace(3.70, 8.00, 20))       # 44--63
    positions.extend((6.25, y) for y in _linspace(8.40, 10.40, 6))      # 64--69
    return positions


def _linspace(start: float, stop: float, count: int) -> list[float]:
    if count == 1:
        return [start]
    return [start + (stop-start)*i/(count-1) for i in range(count)]


def draw(parent: str, aligned: dict[str, str], width_mm: float = 100, height_mm: float = 120,
         show_legend: bool = True):
    plt.rcParams.update({'svg.fonttype': 'none', 'pdf.fonttype': 42,
                         'font.family': 'DejaVu Sans', 'text.color': COLORS['text']})
    fig = plt.figure(figsize=(width_mm/25.4, height_mm/25.4), facecolor='white')
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 12.5)
    ax.axis('off')
    membrane = Rectangle((0.75, 4.75), 8.5, 2.45, facecolor=COLORS['membrane'],
                         edgecolor=COLORS['text'], linewidth=1.0, zorder=0)
    ax.add_patch(membrane)
    coords = topology_positions(len(parent))
    # Parent residues 44--63 correspond to peptide #5 residues 7--26.
    parent_start, peptide_start = 44, 7
    for index, ((x, y), aa) in enumerate(zip(coords, parent), start=1):
        face = parent_color(index, aligned, parent_start, peptide_start)
        ax.add_patch(Circle((x, y), radius=.155, facecolor=face, edgecolor=COLORS['text'], linewidth=.55, zorder=2))
        ax.text(x, y, aa, ha='center', va='center', fontsize=6.2, zorder=3)
    ax.text(1.05, 11.45, 'H2N', ha='right', va='center', fontsize=9, fontweight='bold')
    ax.text(6.62, 10.65, 'COOH', ha='left', va='center', fontsize=9, fontweight='bold')
    ax.text(8.95, 6.95, 'membrane', ha='right', va='top', fontsize=7.5)
    if show_legend:
        legend = [('all_four', 'identical in all four peptides'),
                  ('active_shared', 'identical in #3, #5, #7'),
                  ('substitution', '#5 substitution class'),
                  ('other_5', 'other mapped #5 position'),
                  ('unmapped', 'outside mapped #5 anchor')]
        x0, y0 = .75, .28
        for i, (kind, label) in enumerate(legend):
            x = x0 + (i % 3) * 3.15
            y = y0 + (1 - i // 3) * .42
            ax.add_patch(Rectangle((x, y), .20, .20, facecolor=COLORS[kind], edgecolor='#999999', linewidth=.4))
            ax.text(x+.28, y+.10, label, ha='left', va='center', fontsize=5.5)
    return fig


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    here = Path(__file__).resolve().parent
    parser.add_argument('--protein-fasta', type=Path, default=here/'protein_sequence.fasta')
    parser.add_argument('--peptide-fasta', type=Path, default=here/'peptides.fasta')
    parser.add_argument('--alignment-fasta', type=Path, default=here/'results'/'Figure5B_alignment.fasta')
    parser.add_argument('--outdir', type=Path, default=here/'topology_results')
    parser.add_argument('--width-mm', type=float, default=100)
    parser.add_argument('--height-mm', type=float, default=120)
    parser.add_argument('--format', nargs='+', choices=('svg', 'pdf', 'png'), default=('svg', 'pdf', 'png'))
    parser.add_argument('--show-legend', action=argparse.BooleanOptionalAction, default=True)
    args = parser.parse_args(argv)
    parent = read_single_fasta(args.protein_fasta)
    if parent != EXPECTED_PARENT:
        raise ValueError('The parent protein sequence differs from the verified supplied sequence.')
    peptides = read_peptides(args.peptide_fasta)
    aligned = read_alignment(args.alignment_fasta, peptides)
    args.outdir.mkdir(parents=True, exist_ok=True)
    fig = draw(parent, aligned, args.width_mm, args.height_mm, args.show_legend)
    for fmt in args.format:
        fig.savefig(args.outdir / f'Gp19_topology_peptide_mapping.{fmt}', dpi=600, facecolor='white')
    (args.outdir / 'Gp19_topology_mapping.json').write_text(json.dumps({
        'parent_length_aa': len(parent), 'mapped_parent_start_1based': 44,
        'mapped_parent_end_1based': 63, 'mapped_peptide': '#5 residues 7-26',
        'topology': 'two schematic membrane-spanning segments; no helix numbers displayed',
        'sequence_source': 'User-supplied parent protein sequence',
    }, indent=2, ensure_ascii=False), encoding='utf-8')
    print(f'Generated Gp19 topology figure in {args.outdir.resolve()}')


if __name__ == '__main__':
    main()
