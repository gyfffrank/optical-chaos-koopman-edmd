# Write-ups

| Folder | What it is |
|---|---|
| `phys451-english-report/` | Report in English, 10 pages: what is on the SLM, one step of the feedback loop, the map x -> cos(g x), and the results of the bench run of 7 December 2026. |
| `chaos-tutorial/` | Tutorial in Chinese, 8 pages: what the chaos in this project is, with the same bench results as examples. |
| `phys451-slides/` | Slides in English for a 10-minute talk (beamer, 16:9, 9 pages): the loop, the ideal map, and the results of the bench run of 8 December 2026. |
| `phys451-final-report/` | Final report in English, 23 pages: the ideal map, a Fourier-optics model of the loop, EDMD on simulated data, and the bench run of 8 December 2026. Its appendix lists the MATLAB code in `code/`. |

Each folder holds the PDF, its LaTeX source, the figures and the script that
draws the figures made for that document.

## Building

- English report: `pdflatex PHYS451_optical_chaos_report.tex` (twice) in its folder.
- Chinese tutorial: `xelatex chaos_tutorial.tex` (twice) in its folder; needs the `ctex` package and its fonts.
- Slides: `pdflatex PHYS451_optical_chaos_slides.tex` (twice) in its folder.
- Final report: `pdflatex PHYS451_final_report.tex` (twice) in its folder.

## Figures

- `chaos-tutorial/make_figures.py` needs only numpy and matplotlib, and a font
  with Chinese glyphs (it asks `fc-match` for Noto Sans CJK SC). Run it as
  `python3 make_figures.py`.
- `phys451-english-report/make_figures.py <project root>` draws the SLM pattern
  and the ideal-map figures from numpy alone. Its phase-scan figure reads
  `lab_runs/fA/measured_calibration.mat`, a measurement file that is not part
  of this repository; without it the script stops at that figure.
- The figures named `lab_*.png` in both folders are copies of
  `results/lab_run_1/`, drawn by `scripts/run_lab_analysis.m`. That script also
  needs the measurement files.
- `phys451-slides/make_figures.py <project root>` draws the ideal-map
  figure from numpy alone. The other figures read the analysis output of the
  second bench run and its trajectory and preview files, which are not part of
  this repository; without a project root the script stops after the first.

- `phys451-final-report/code/programs/` holds three MATLAB programs,
  `ideal_map`, `fourier_model` and `edmd_study`. Each prints the simulated
  numbers of one section of the report (4.1 to 4.3) and saves the arrays behind
  its figure; `code/helpers/` holds the functions they call. The script that
  drew the eight figures is not in this folder, and the figures of the bench
  section were drawn from measurement files that are not part of this
  repository.

The measurement files of the bench run (`.mat`, `.csv`, full camera frames) are
not in this repository. The PNG files under `lab_runs/` are the plots the bench
scripts saved next to them.
