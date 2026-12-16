# Bench measurements

Everything the bench scripts saved in the two runs. How the runs were taken is
in `docs/LAB_RUNBOOK.md`.

## Run 1, 7 December 2026 (`phys451-feedback-1`)

| Folder | What it is |
|---|---|
| `fA`, `fB` | Feedback loops of 1000 steps: gains 0.5, 1.0, 1.4, 1.9 (`fA`) and 2.0, 2.5, 2.6 (`fB`). One `measured_feedback_g<gain>.mat` per gain, a phase scan before and after (`measured_calibration*.mat`), `run_summary.mat`, and `raw/` with every 100th full camera frame. |
| `p1`, `p1b`, `p1d`, `p1e`, `p1f`, `p2`, `x200`, `x260`, `x300` | Previews (`lab451 preview`): four camera frames around the focal spot, the brightness gate and the ROI chosen from them (`preview.mat`, `roi.mat`). |
| `s1`, `s2` | Settling time of the SLM (`settle.mat`). |

Analysis: `scripts/run_lab_analysis.m` reads `fA` and `fB` and writes
`results/lab_run_1/`. Report: `docs/LAB_RUN_1_REPORT.md`.

## Run 2, 8 December 2026 (`phys451-trajectories-2`)

| Folder | What it is |
|---|---|
| `rA` | Replicas: 8 starts, each repeated 10 times for 10 steps, at g = 0.5, 1.4, 2.5. |
| `eA` | Seeds: 24 different starts of 40 steps, at g = 1.0 and 2.0. |
| `wA`, `wB` | Gain sweep: one trajectory of 120 steps per gain, 30 gains from 1.00 to 1.87 (`wA`) and 31 gains from 1.90 to 2.80 (`wB`). |
| `run2_p1`, `run2_p2`, `p3` | Previews, as in run 1. |
| `run2_s1` | Settling time of the SLM. |

Analysis: `scripts/run_lab_analysis_2.m` reads `rA`, `eA`, `wA` and `wB` and
writes `results/lab_run_2/`. Report: `docs/LAB_RUN_2_REPORT.md`.

## Files

- `trajectories_g<gain>.mat`, `measured_feedback_g<gain>.mat`: the loop itself, one row per step: the phase put on the SLM, the ROI sum, the normalized x, timestamps and the frame flags.
- `measured_calibration.mat`, `measured_calibration_after.mat`: the phase scan that gives A, B and delta, before and after the loops.
- `frames.csv`: one line per camera frame of the folder, with its time, maximum count, ROI sum and the `stale` and `saturated` flags.
- `raw/raw_<frameId>.mat` (run 1 only, 48 files in `fA` and 36 in `fB`): every 100th camera frame of the folder as the camera delivered it, `raw`, 3000 by 4096 unsigned 16-bit Bayer samples, and `info` with the frame number, timestamp and flags of the same line of `frames.csv`. Run 2 saved no full frames. `raw_frames.sha256` lists the SHA-256 of each file as it was on the lab disk.
- `*.png`: the plots the bench scripts saved next to the data.

## Two changes made for this repository

- On the bench the folders `run2_p1`, `run2_p2` and `run2_s1` were named `p1`, `p2` and `s1`, the same names as in run 1. They were renamed here so that both runs fit in one folder. No analysis script reads them; `papers/phys451-slides/make_figures.py` reads `run2_p1`.
- `run_summary.mat` and `preview.mat` record their own folder in the field `runDir`. The absolute path of the lab computer was replaced by the path relative to the project root, for example `lab_runs/fA`, and `result.outDir` in `results/lab_run_2/lab2_analysis.mat` likewise. Every other variable in those files is unchanged.
