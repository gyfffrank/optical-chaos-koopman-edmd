# Write-ups

| Folder | What it is |
|---|---|
| `phys451-english-report/` | Report in English, 10 pages: what is on the SLM, one step of the feedback loop, the map x -> cos(g x), and the results of the bench run of 7 December 2026. |
| `chaos-tutorial/` | Tutorial in Chinese, 8 pages: what the chaos in this project is, with the same bench results as examples. |
| `phys451-slides/` | Slides in English for a 10-minute talk (beamer, 16:9, 10 pages): the loop, the ideal map, and the results of the bench runs of 7 and 8 December 2026. |

Each folder holds the PDF, its LaTeX source, the figures and the script that
draws the figures made for that document.

## Building

- English report: `pdflatex PHYS451_optical_chaos_report.tex` (twice) in its folder.
- Chinese tutorial: `xelatex chaos_tutorial.tex` (twice) in its folder; needs the `ctex` package and its fonts.
- Slides: `pdflatex PHYS451_optical_chaos_slides.tex` (twice) in its folder.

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
- `phys451-slides/make_figures.py <project root>` draws the SLM and ideal-map
  figures from numpy alone. The measured figures read the analysis output of the
  second bench run and its trajectory files, which are not part of this
  repository; without a project root the script stops after the first two.

The measurement files of the bench run (`.mat`, `.csv`, full camera frames) are
not in this repository. The PNG files under `lab_runs/` are the plots the bench
scripts saved next to them.
