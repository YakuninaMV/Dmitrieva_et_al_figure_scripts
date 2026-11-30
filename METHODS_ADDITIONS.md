## General figure-generation statement

“Plots were generated with Python 3 using Matplotlib. Input workbooks were read with OpenPyXL, pandas, or direct XLSX XML parsing as specified below. Generated figures were exported as editable SVG and vector PDF files; PNG previews were rendered at 600 dpi. The script names and input/output conventions are provided in the accompanying GitHub repository.”

## Figure 1A

“Figure 1A growth curves were generated with `generate_figure1a.py`. The script read the mean OD600 and SD values for each construct and induction condition from `Fig 1A raw data.xlsx` using OpenPyXL. Time was plotted in hours. Mean curves were shown with SD bands for the empty-vector control, Gp10, and Gp19; other early-protein constructs were displayed as thin gray curves. Arabinose-induced and non-induced conditions were distinguished by line style. The script validated numeric cells and recorded any repaired or unreadable cells in a quality-control report.”

## Figure 1B

“Relative cell length in Figure 1B was calculated with `generate_figure1b.py` from `Fig1 B raw data.xlsx`. For each protein and induction condition, the reported mean cell length was divided by the corresponding empty-vector mean from the same condition. Uncertainty was propagated for a ratio as (R\sqrt{(SD_1/mean_1)^2+(SD_0/mean_0)^2}), assuming independent summary SD values. The empty-vector reference was plotted at 1.0. The script validated the eight expected conditions and exported the extracted values and quality-control report.”

## Figure 1C

“PI-positive cells in Figure 1C were plotted with `generate_figure1_pi.py`. The script read summary fractions and SD values for each species, protein, induction condition, and time point (0–3 h) from `Fig 1 CD raw data.xlsx`, converted fractions to percentages by multiplying by 100 once, and generated grouped bar plots with mean ± SD. Input completeness, the 0–1 fraction range, induction labels, and selected 3-h values were checked automatically.”

## Figure 2B

“Figure 2B growth curves were generated with `generate_figure2b.py` from the eight precomputed mean curves and corresponding SD curves in `Raw fig2B.xlsx`. The workbook was parsed directly from the XLSX XML structure and validated for the expected condition labels and 47 time points (0–460 min). Time was converted to hours for plotting. Curves were displayed as mean ± SD, with either genotype or plasmid encoded by color and induction encoded by line style. The script also exported descriptive endpoint, trapezoidal AUC, maximum observed slope, threshold-time, and plasmid-ratio metrics; these metrics were not used to infer replicate-level statistics.”

## Figure 2E

“Figure 2E was generated with `generate_figure2e.py` from `Raw fig2E.xlsx`. The script read 24 precomputed mean/SD OD600 curves, each containing 45 time points from 0 to 440 min, and plotted the specified protein, plasmid, arabinose, and IPTG conditions. For the summary representation, AUC was calculated by the trapezoidal rule on the mean curve after conversion of time to hours. The script additionally calculated descriptive ΔAUC and ΔΔAUC comparisons between IPTG conditions. No AUC SD or replicate-level statistical test was calculated from the summary workbook.”

## Figure 3B

“Figure 3B heatmaps were generated with `figure3b/generate_figure3b.py` from `Fig2B heat map.xlsx`. For each of five genotypes and three media, the primary response was the reported mean ratio of growth-supporting dilution spots on arabinose-containing versus glucose-containing plates. A normalized comparison was calculated as the reported Gp19 ratio divided by the reported empty-vector ratio. Undefined ratios, including zero denominators, were displayed as missing; measured zero numerators with positive denominators were retained as 0.00. The script preserved source values and missing SDs in a processed CSV and did not add error propagation or significance testing.”

## Figure 3C–D

“Figures 3C and 3D were generated with `generate_figure3cd.py` from `Fig 3C and D raw.xlsx`. ATP-associated luminescence and OD600 values were read for E. coli and P. aeruginosa PAO1 at 0, 30, and 120 min after induction. Each construct and measurement was normalized independently to its own reported 0-min mean; no per-cell normalization or imputation was performed. The T5 Gp008 control dataset was processed separately for the supplementary output. By default, the main panels show normalized means without error bars because replicate-level observations were not present in the workbook. An optional propagated-uncertainty preview treats time-point and baseline summary SDs as independent and is clearly labeled as approximate.”

## Figure 5A–B

“The peptide alignment in Figure 5B was generated with `figure5b/generate_figure5b.py`. Four Gp19-derived peptide sequences were read from FASTA and aligned with MAFFT v7.526 using the amino-acid global G-INS-i procedure (`--amino --globalpair --maxiterate 1000`); the supplied workflow used `--bl 62`, `--op 1.53`, `--ep 0.123`, and `--inputorder`. Biopython handled FASTA parsing and alignment validation. The alignment was colored by exact residue identity and reference-relative substitutions, and sequence identity was calculated over aligned columns in which neither sequence contained a gap. MAFFT version, command, input hashes, and the aligned FASTA were exported as provenance.

“The topology visualization associated with Figure 5A was rendered by `generate_topology_figure.py` from the parent-protein and peptide FASTA files and the validated Figure 5B alignment. The script draws a schematic residue-level topology and maps parent residues 44–63 to peptide #5 residues 7–26. `color_attached_topology.py` provides an alternative color overlay for a supplied raster topology image using Pillow. These scripts visualize supplied/precomputed sequence and topology information; they do not run SOSUI or Protter themselves.”

## Figure 5C–D

“Figures 5C and 5D were generated with `Figure5CD/generate_figure5cd.py` from the two worksheet blocks in `Fig 5C raw data.xlsx`. For endpoint measurements, peptide and DMSO OD600 values were paired by experiment and initial OD600, and relative OD600 was calculated as 100 × OD600(peptide)/OD600(DMSO); growth inhibition was calculated as 100 − relative OD600. Summary means and SDs were calculated across available independent experiments. For a condition represented by a single experiment, the script displayed within-experiment well-to-well technical uncertainty propagated to the ratio and did not interpret it as between-experiment variation. Figure 5C shows measured time-course points connected by straight line segments with an SD band; no smoothing, curve fitting, IC50 estimation, or p-value calculation was performed.”

## Supplementary PolA alignment

“The PolA conservation/alignment visualization was generated with `ecpola_alignment.py`, using Biopython and python-docx for sequence extraction, MAFFT v7.526 for local alignment (`--localpair --maxiterate 1000`), and Matplotlib for rendering. A reference-based amino-acid coloring scheme and a nonlinear red–white conservation scale (γ = 3.0) were applied to the selected region surrounding residue R688. Input sequences, the full and local alignments, conservation table, column map, MAFFT log, and rendering metadata were exported.”

## Panels without a matching script in the open folder

The following should not be attributed to the scripts in this export: the serial-dilution spot panels (Fig. 2A and Fig. 3A), the AlphaFold3/ChimeraX structural analysis (Fig. 2C), the in-vitro PolA/Gp10 assay (Fig. 2D), and the microscopy image acquisition/analysis panels in Fig. 4. The current manuscript methods already name relevant tools for these workflows (AlphaFold3, ChimeraX, ImageJ, and Micro-Manager), but a dedicated reproducible analysis script was not found in the open figures folder. If those analyses are to be linked from GitHub, their original scripts or a separate analysis notebook should be added before submission.