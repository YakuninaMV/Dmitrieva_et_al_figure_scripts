"""Color the residue circles in the supplied MIYLGWFTII-2 topology image.

The source image remains the visual base. Circle locations are detected from
the raster, then the known parent-protein positions 44-63 are matched to the
right-hand transmembrane path (parent positions 44-63 correspond to peptide
#5 residues 7-26). Color is taken from the validated Figure 5B alignment.
Black outlines, letters, membrane lines, and the original topology labels are
left unchanged.
"""
from __future__ import annotations

import argparse
from pathlib import Path
import math

import numpy as np
from PIL import Image, ImageDraw, ImageFont

from generate_topology_figure import (COLORS, EXPECTED_PARENT, EXPECTED_PEPTIDES,
                                      read_alignment, read_peptides, read_single_fasta,
                                      column_kind)

# Coordinates are in the original 1654 x 2339 source image. They are ordered
# by parent positions 44 through 63, not by visual x/y sorting.
RIGHT_PATH_44_63 = [
    (906, 210), (888, 214), (869, 217), (917, 225), (899, 228),
    (881, 232), (862, 236), (910, 243), (892, 247), (873, 250),
    (855, 254), (903, 262), (884, 265), (866, 269), (914, 276),
    (895, 280), (877, 284), (858, 287), (906, 295), (888, 298),
]
IMAGE_SIZE = (1654, 2339)
ROI = (620, 30, 1020, 420)
PARENT_START = 44
PEPTIDE_START = 7
ANCHOR_LENGTH = 20
PALETTE = {
    'all_four': np.array([203, 230, 223], dtype=np.float32),
    'active_shared': np.array([166, 206, 195], dtype=np.float32),
    'substitution': np.array([242, 223, 213], dtype=np.float32),
    'other_5': np.array([240, 240, 240], dtype=np.float32),
}
DARK_OTHER = np.array([208, 208, 208], dtype=np.float32)  # #D0D0D0


def brighter_palette(steps: int, step_fraction: float = .12) -> dict[str, np.ndarray]:
    """Lighten each fill toward white by one or two reproducible steps."""
    if steps < 0:
        raise ValueError('Brightness steps must be nonnegative.')
    fraction = min(1.0, steps * step_fraction)
    return {kind: np.round(color + (255 - color) * fraction).astype(np.float32)
            for kind, color in PALETTE.items()}


def detect_circle_centers(image: Image.Image, dark_threshold: int = 100,
                          circle_radius: int = 9, min_ring_score: int = 18,
                          nms_distance: float = 13) -> list[tuple[int, int]]:
    """Detect the 69 black circle outlines in the supplied raster image."""
    gray = np.asarray(image.convert('L'))
    x0, y0, x1, y1 = ROI
    sub = gray[y0:y1, x0:x1] < dark_threshold
    h, w = sub.shape
    score = np.zeros((h, w), dtype=np.uint16)
    for theta in np.linspace(0, 2 * math.pi, 32, endpoint=False):
        dx = round(circle_radius * math.cos(theta))
        dy = round(circle_radius * math.sin(theta))
        ys, ye = max(0, -dy), min(h, h - dy)
        xs, xe = max(0, -dx), min(w, w - dx)
        score[ys:ye, xs:xe] += sub[ys+dy:ye+dy, xs+dx:xe+dx]
    ys, xs = np.where(score >= min_ring_score)
    candidates = sorted(((int(score[y, x]), x + x0, y + y0) for y, x in zip(ys, xs)), reverse=True)
    centers: list[tuple[int, int, int]] = []
    for value, x, y in candidates:
        if all((x-u)**2 + (y-v)**2 > nms_distance**2 for _, u, v in centers):
            centers.append((value, x, y))
    if len(centers) != 69:
        raise ValueError(f'Expected 69 residue circles in {IMAGE_SIZE}; detected {len(centers)}. Check the source image or detection parameters.')
    return [(x, y) for _, x, y in centers]


def match_path_centers(detected: list[tuple[int, int]], max_distance: float = 5) -> list[tuple[int, int]]:
    matched = []
    for expected in RIGHT_PATH_44_63:
        nearest = min(detected, key=lambda p: (p[0]-expected[0])**2 + (p[1]-expected[1])**2)
        distance = math.hypot(nearest[0]-expected[0], nearest[1]-expected[1])
        if distance > max_distance:
            raise ValueError(f'Could not match expected residue center {expected}; nearest is {nearest} ({distance:.1f}px).')
        matched.append(nearest)
    if len(set(matched)) != ANCHOR_LENGTH:
        raise ValueError('The matched parent anchor contains duplicate circle centers.')
    return matched


def color_anchor(image: Image.Image, centers: list[tuple[int, int]], aligned: dict[str, str],
                 palette: dict[str, np.ndarray] = PALETTE,
                 radius: float = 8.5, alpha: float = .78) -> Image.Image:
    rgb = np.asarray(image.convert('RGB')).copy().astype(np.float32)
    yy, xx = np.ogrid[:rgb.shape[0], :rgb.shape[1]]
    for column, (cx, cy) in enumerate(centers, start=6):  # peptide #5 residue 7
        kind = column_kind(aligned, column)
        color = palette[kind]
        mask = (xx-cx)**2 + (yy-cy)**2 <= radius**2
        # Preserve original outlines and amino-acid glyphs by coloring only
        # light interior pixels.
        ink = np.min(rgb, axis=2) < 135
        paint = mask & ~ink
        rgb[paint] = (1-alpha) * rgb[paint] + alpha * color
    return Image.fromarray(np.clip(rgb, 0, 255).astype(np.uint8), mode='RGB')


def color_anchor_two_classes(image: Image.Image, centers: list[tuple[int, int]],
                             aligned: dict[str, str], palette: dict[str, np.ndarray],
                             radius: float = 8.5, alpha: float = .78) -> Image.Image:
    """Color only two classes: identical #5/#7 and all other mapped residues."""
    rgb = np.asarray(image.convert('RGB')).copy().astype(np.float32)
    yy, xx = np.ogrid[:rgb.shape[0], :rgb.shape[1]]
    for column, (cx, cy) in enumerate(centers, start=6):
        same_57 = aligned['5'][column] != '-' and aligned['5'][column] == aligned['7'][column]
        color = palette['active_shared'] if same_57 else palette['other_5']
        mask = (xx-cx)**2 + (yy-cy)**2 <= radius**2
        ink = np.min(rgb, axis=2) < 135
        paint = mask & ~ink
        rgb[paint] = (1-alpha) * rgb[paint] + alpha * color
    return Image.fromarray(np.clip(rgb, 0, 255).astype(np.uint8), mode='RGB')


def add_legend(cropped: Image.Image, palette: dict[str, np.ndarray] = PALETTE, scale: int = 3) -> Image.Image:
    image = cropped.resize((cropped.width*scale, cropped.height*scale), Image.Resampling.LANCZOS)
    extra = 82 * scale
    canvas = Image.new('RGB', (image.width, image.height + extra), 'white')
    canvas.paste(image, (0, 0))
    draw = ImageDraw.Draw(canvas)
    try:
        font = ImageFont.truetype('arial.ttf', 13 * scale)
    except OSError:
        font = ImageFont.load_default()
    labels = [('all_four', 'identical in all four'), ('active_shared', 'identical in #3, #5, #7'),
              ('other_5', 'remaining mapped #5 positions')]
    x = 18 * scale
    y = image.height + 12 * scale
    for i, (kind, label) in enumerate(labels):
        if i == 2:
            x = 18 * scale
            y += 28 * scale
        draw.rectangle((x, y, x+16*scale, y+16*scale), fill=tuple(palette[kind].astype(int)), outline=(90,90,90), width=max(1, scale))
        draw.text((x+23*scale, y-1*scale), label, fill=(34,49,55), font=font)
        x += 160 * scale
    return canvas


def main(argv=None):
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--base-image', type=Path, required=True, help='Attached MIYLGWFTII-2.png.')
    parser.add_argument('--peptide-fasta', type=Path, default=here/'peptides.fasta')
    parser.add_argument('--alignment-fasta', type=Path, default=here/'results'/'Figure5B_alignment.fasta')
    parser.add_argument('--outdir', type=Path, default=here/'attached_base_results')
    parser.add_argument('--format', nargs='+', choices=('png', 'pdf'), default=('png', 'pdf'))
    parser.add_argument('--show-legend', action=argparse.BooleanOptionalAction, default=True)
    args = parser.parse_args(argv)
    source = Image.open(args.base_image).convert('RGB')
    if source.size != IMAGE_SIZE:
        raise ValueError(f'Expected source image size {IMAGE_SIZE}, got {source.size}.')
    peptides = read_peptides(args.peptide_fasta)
    aligned = read_alignment(args.alignment_fasta, peptides)
    detected = detect_circle_centers(source)
    centers = match_path_centers(detected)
    # Ensure the mapped anchor is exactly the verified parent-derived segment.
    if peptides['5'][PEPTIDE_START-1:PEPTIDE_START-1+ANCHOR_LENGTH] != 'VIWAGILLALAYLNEISRVY':
        raise ValueError('Peptide #5 anchor changed; refusing to color the source image.')
    colored = color_anchor(source, centers, aligned, PALETTE)
    args.outdir.mkdir(parents=True, exist_ok=True)
    full_png = args.outdir / 'MIYLGWFTII-2_colored.png'
    colored.save(full_png, dpi=(600, 600))
    # The source contains extensive white margin; provide a convenient cropped
    # preview while keeping the full-size base-derived image above.
    crop = colored.crop((650, 35, 980, 410))
    preview = add_legend(crop) if args.show_legend else crop.resize((crop.width*3, crop.height*3), Image.Resampling.LANCZOS)
    preview_png = args.outdir / 'MIYLGWFTII-2_colored_cropped.png'
    preview.save(preview_png, dpi=(600, 600))
    if 'pdf' in args.format:
        preview.save(args.outdir / 'MIYLGWFTII-2_colored_cropped.pdf', 'PDF', resolution=600.0)
    for steps, suffix in ((1, 'bright1'), (2, 'bright2')):
        palette = brighter_palette(steps)
        variant = color_anchor(source, centers, aligned, palette)
        variant.save(args.outdir / f'MIYLGWFTII-2_colored_{suffix}.png', dpi=(600, 600))
        variant_crop = variant.crop((650, 35, 980, 410))
        variant_preview = add_legend(variant_crop, palette) if args.show_legend else variant_crop.resize((variant_crop.width*3, variant_crop.height*3), Image.Resampling.LANCZOS)
        variant_preview.save(args.outdir / f'MIYLGWFTII-2_colored_{suffix}_cropped.png', dpi=(600, 600))
        if 'pdf' in args.format:
            variant_preview.save(args.outdir / f'MIYLGWFTII-2_colored_{suffix}_cropped.pdf', 'PDF', resolution=600.0)
    # Final requested variant: use the two-step-brighter palette, collapse the
    # all-four and active-shared distinction, and omit the legend/captions.
    two_palette = brighter_palette(2)
    two_palette['other_5'] = DARK_OTHER
    two_color = color_anchor_two_classes(source, centers, aligned, two_palette)
    two_color.save(args.outdir / 'MIYLGWFTII-2_colored_bright2_two_colors.png', dpi=(600, 600))
    two_crop = two_color.crop((650, 35, 980, 410)).resize((990, 1125), Image.Resampling.LANCZOS)
    two_crop.save(args.outdir / 'MIYLGWFTII-2_colored_bright2_two_colors_cropped.png', dpi=(600, 600))
    if 'pdf' in args.format:
        two_crop.save(args.outdir / 'MIYLGWFTII-2_colored_bright2_two_colors_cropped.pdf', 'PDF', resolution=600.0)
    (args.outdir / 'two_color_mapping.txt').write_text(
        'Base palette: bright2 (two 12% steps toward white) for identical #5/#7 positions.\n'
        'Class 1: mapped positions where peptide #5 and #7 are identical.\n'
        'Class 2: every other mapped parent position, dark gray #D0D0D0.\n'
        'The legend/captions below the image are intentionally omitted.\n', encoding='utf-8')
    (args.outdir / 'color_mapping.txt').write_text(
        'Source image: MIYLGWFTII-2.png\n'
        'Parent positions 44-63 -> peptide #5 residues 7-26.\n'
        'Active-shared color: exact identity in #3, #5, and #7.\n'
        'Other mapped #5 positions use the Figure 5B neutral/substitution colors.\n'
        'Source raster, circles, letters, membrane lines, and topology labels are preserved.\n', encoding='utf-8')
    (args.outdir / 'brightness_variants.txt').write_text(
        'Brightness variants are generated by blending fill colors toward white.\n'
        'bright1: one step, fraction 0.12 toward white.\n'
        'bright2: two steps, fraction 0.24 toward white.\n', encoding='utf-8')
    print(f'Generated {full_png} and {preview_png}')


if __name__ == '__main__':
    main()
