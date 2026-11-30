# Dmitrieva et al. — figure-generation scripts

This is a code-only export prepared for publication supplementary material. It contains the Python scripts identified in the working figure directory as generating or processing data for Figures 1–5, plus the small FASTA/CSV configuration files required by the Figure 5B workflow.

Raw Excel workbooks, microscopy images, generated results, local run metadata, virtual environments, cached packages, and test files containing machine-specific paths are intentionally not included. Add the approved raw-data files separately if the journal or repository requires full rerunnability.

## Figure-to-script map

| Manuscript panel | Script(s) | Input expected by the script | Main software |
|---|---|---|---|
| Fig. 1A | `scripts/figure1/generate_figure1a.py` | `Fig 1A raw data.xlsx` | Python, OpenPyXL, Matplotlib |
| Fig. 1B | `scripts/figure1/generate_figure1b.py` | `Fig1 B raw data.xlsx` | Python, OpenPyXL, Matplotlib |
| Fig. 1C | `scripts/figure1/generate_figure1_pi.py` | `Fig 1 CD raw data.xlsx` | Python, OpenPyXL, Matplotlib |
| Fig. 2B | `scripts/figure2/generate_figure2b.py` | `Raw fig2B.xlsx` | Python, NumPy, Matplotlib; direct XLSX XML parsing |
| Fig. 2E | `scripts/figure2/generate_figure2e.py` | `Raw fig2E.xlsx` | Python, NumPy, pandas, OpenPyXL, Matplotlib |
| Fig. 3B | `scripts/figure3/generate_figure3b.py` | `Fig2B heat map.xlsx` | Python, NumPy, pandas, OpenPyXL, Matplotlib |
| Fig. 3C–D | `scripts/figure3/generate_figure3cd.py` | `Fig 3C and D raw.xlsx` | Python, NumPy, Matplotlib; direct XLSX XML parsing |
| Fig. 5A–B | `scripts/figure5/generate_figure5b.py`, `generate_topology_figure.py`, `color_attached_topology.py` | FASTA/CSV files in `input_templates/figure5b/`; optional base topology image | Python, Biopython, MAFFT, NumPy, Matplotlib, Pillow |
| Fig. 5C–D | `scripts/figure5/generate_figure5cd.py` | `Fig 5C raw data.xlsx` | Python, NumPy, pandas, OpenPyXL, Matplotlib |
| Supplementary PolA alignment | `scripts/supplementary/ecpola_alignment.py` | PolA homologs DOCX/FASTA input supplied separately | Python, Biopython, python-docx, Matplotlib, MAFFT v7.526 |


## Environment files

The files under `requirements/` are separated by workflow. They preserve the dependency declarations used in the working directory; versions should be pinned before archival release if exact environment reproduction is required.

For a single environment containing all exported workflows, install `requirements/all.txt`.


## Example commands

Run each script from a directory containing the approved input workbook, or pass an explicit `--input` path. For Figure 5B, install MAFFT separately and pass its executable with `--mafft`; the script records the MAFFT version and command in its output provenance file.


