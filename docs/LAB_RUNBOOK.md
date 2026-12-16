# Lab runbook: first live run on the bench

This is the plan for running the two-region feedback experiment once on the lab PC (Windows 11, MATLAB R2024a, Hamamatsu X10468 on display 2, Thorlabs colour camera at the Fourier plane). Nothing in it has been run on the bench. The code was tested on a separate machine with MATLAB R2026b against a mock camera and SLM; what that does and does not show is listed under [What was checked](#what-was-checked).

The lab's rules (PHYS-410 `lab/CONTROLLER.md`) say lab requests come from PHYS-410 control, so the request below is written for it to send. One point still needs the user's yes first; see [Before the request can be sent](#before-the-request-can-be-sent).

## How the live code is built

The SLM and the camera are driven through the PHYS-410 functions that already work on this bench. Nothing is copied from that repository, and nothing in it is changed.

| This project | Calls in PHYS-410 | What it adds |
|---|---|---|
| `callbacks.display(phase)` in `hardware/createLabCallbacks.m` | `optics.display(phase, slm_config('hamamatsu', lambda))` | checks the 600-by-800 panel size, wraps to [0, 2π), optional active region |
| `[frame, info] = callbacks.capture()` | `[~, raw] = camera.capture(cam, '')` | red Bayer samples (parity [2 2]) as double DN, window around the ROI, `frameId`, UTC `timestamp`, `stale`, `saturated` |
| `openLabBench` | `camera.init`, `camera.close`, `optics.close`, `thorlab_hardware_config` | sets exposure and gain, checks the camera accepted them, fills the calibration metadata |
| `labOptics` | `slm_config` | real panel size and pitch, and the PHYS-410 carrier grating, so the first order lands on the camera as in every PHYS-410 run |
| `labGuard` | (same method as `lab/labrun.m`) | refuses to start on a locked PC, holds the displays on, nudges the mouse every 4 minutes |

PHYS-410 must be at commit `e8b7339` (6 October 2026) or later: that is where `camera.capture` gained its raw output and `slm_config` its wavelength argument. The lab checkout is far newer than that, so it needs no pull. `lab451 check` verifies this on the lab PC.

Phase LUT: `optics.display` uses `gray = uint8(phase/(2π) · modMaxGray)`. At 632 nm and at 632.8 nm the PHYS-410 table gives `modMaxGray = 196`, so the phase step is 2π/196 = 0.032 rad.

Frame metadata:

- **frameId** counts delivered buffers. `camera.capture` does not expose the SDK frame number.
- **stale** is set when the trigger came sooner than the settling time after the last display, or when the raw buffer is bit-identical to the previous one. `camera.capture` arms the camera and issues one software trigger per call, so a frame is exposed after the call starts.
- **saturated** is set when any raw sample (any colour) inside the ROI window reaches 3900 of 4095 DN, before background subtraction. Samples outside the window, such as the zero order, are reported (`frameMaxDN`) but do not stop the loop.

`cfg.hardware.enableLive` is still `false` by default. Only the four hardware steps of `lab451` switch it on, for that call.

## Before the request can be sent

1. **The branch must be on GitHub.** Settled: the lab PC fetches over HTTPS only, and the branch `hardware-adapters` is pushed from the repository owner's side.
2. **The lab's rules need an exception from the user.** Open. `CONTROLLER.md` limits the lab to commands of the PHYS-410 repository and forbids work outside it. This run clones a second repository next to it and runs its code. The request says so in its notes; the user gives the exception to PHYS-410 control.
3. **Where the results go.** Settled: they are committed to this repository on a new branch `lab-run-1`, which the lab pushes. If the push is refused, the lab keeps the commit locally and reports the folder.

## The lab request

Paste as one message. `<PHYS-410 root>` is the folder the lab session already works in.

```text
LAB REQUEST phys451-feedback-1
repository: https://github.com/gyfffrank/optical-chaos-koopman-edmd (public), branch hardware-adapters
           This is NOT the PHYS-410 repository. Clone it once, next to the PHYS-410 folder:
           git clone --branch hardware-adapters https://github.com/gyfffrank/optical-chaos-koopman-edmd.git
           Do not pull or change the PHYS-410 checkout; its +optics and +camera functions are used as they are.
setup:     in the Bash tool, from the PHYS-410 root:   export PHYS410_ROOT="$(pwd -W)"
           then cd into optical-chaos-koopman-edmd and run everything below from there, in the same shell.
pre-flight: tasklist | grep -iE "thorcam|matlab|logonui"   (ThorCam closed, no other MATLAB, PC unlocked)
run, in order, each as   matlab -batch "<command>"   ; steps 3 to 7 in the background:
  1. lab451 tests                              no hardware; expect "LAB451 tests ok: 57 passed"
  2. lab451 check                              no hardware; expect "LAB451 check ok", display 2 = 800 x 600
  3. lab451 preview 300 p1                     4 frames; gate and ROI
  4. lab451 settle p1 s1                       SLM settling time, about 3 min
  5. lab451 feedback p1 s1 fA 0.5 1 1.4 1.9    phase scan + 4 loops of 1000 iterations
  6. lab451 preview 300 p2                     ROI again, because the far field drifts
  7. lab451 feedback p2 s1 fB 2 2.5 2.6        phase scan + 3 loops
then:      git checkout results/test_results.mat
           git checkout -b lab-run-1 && git add lab_runs && git diff --cached --stat
           git commit -m "lab: phys451-feedback-1" && git push -u origin lab-run-1
notes:
  - Success of a step is its line "LAB451 <step> ok ..."; ignore the exit code and "EDT pdv open failed".
  - Step 3 decides the exposure. If it ends "saturated in the ROI window", repeat once as
    "lab451 preview 150 p1b"; if it ends "below the 1000 DN gate", repeat once as "lab451 preview 600 p1c".
    Use the name that passed in steps 4 and 5, and its exposure in step 6. If neither passes, stop and report:
    the bench is dark or the first order is not on the camera.
  - Stop and report, without retrying, if any step prints "LAB451 ... failed" or "stopped", if a calibration
    prints passed=0, or if step 4 finds no settled plateau.
  - To abort a loop cleanly, create an empty file named STOP in its run folder (lab_runs/fA or lab_runs/fB).
  - Never reuse a run name; lab451 refuses a folder that already holds files.
  - If the push is refused, leave the commit in place and report the folder path instead.
send back: for each step its "LAB451" line; from step 3 and 6 the "Exposure" and "ROI proposal" lines; from
           step 4 the two "Settled fraction" lines and the recommended time; from steps 5 and 7 every
           "Calibration", "Scan before", "g=" and "Second scan" line; the commit and branch, or the folder.
```

## What each step does

| Step | Hardware | Time (estimate) | Writes into `lab_runs/<name>/` |
|---|---|---|---|
| `lab451 tests` | none | 2 min | `results/test_results.mat` (not to be committed) |
| `lab451 check` | none | 1 min | nothing |
| `lab451 preview E name` | SLM, camera | 1 min | `preview.mat` (4 full red frames, about 4 MB), `roi.mat`, `preview.png`, `frames.csv` |
| `lab451 settle p s` | SLM, camera | 3 min | `settle.mat`, `settle.png`, `frames.csv` |
| `lab451 feedback p s f gains` | SLM, camera | 10 to 15 min per gain | `measured_calibration.mat`, `measured_feedback_g<gain>.mat` per gain, `measured_calibration_after.mat`, two PNGs, `frames.csv`, `run_summary.mat`, `raw/` |

Times are estimates, not measurements. MATLAB takes about 40 s to start. One loop iteration is one display, the settling time and one capture; PHYS-410 scans use 0.3 s of settling, and the camera call time is unknown here (step 4 prints it). At 0.6 to 0.9 s per iteration, 1000 iterations take 10 to 15 minutes, so the two feedback steps together take about 1.5 hours. `labGuard` keeps the PC from locking during a step. Between steps the PC can still lock; each hardware step checks and refuses to start on a locked PC.

**Preview** shows θ = 0, π/2, π, 3π/2 on region 2 and takes one full frame each. It fits each red sample to A + C cos θ + D sin θ and proposes as ROI the samples around the strongest modulation that reach half of it and swing in phase with it. It keeps a window of ±48 red samples around that point for all later frames. It fails when the window is saturated, or when the brightest sample is below 1000 DN.

**Settle** alternates between the dark and the bright fringe, waits 0 to 0.8 s after each switch, and sums the ROI. The recommended settling time is 1.5 times the shortest delay from which both directions are within 3 % of the settled level, rounded up to 0.05 s. The feedback step reads it from `settle.mat`.

**Feedback** scans the phase (49 steps, 3 frames each), fits A, B and δ, and runs the loop only if the fit passes. It scans again before each further gain and once at the end, because the far field slides by several micrometres per half hour and the SLM response drifts. Each saved loop carries the calibration it used.

## Stop conditions

| Condition | What happens |
|---|---|
| A frame in the ROI window reaches 3900 DN during a loop | error `OpticalChaos:Saturation`; SLM back to the flat pattern; loop data of that gain is lost except `frames.csv` |
| Eight stale frames in a row | error `OpticalChaos:StaleFrame`; same |
| Calibration fails (contrast, residual above 5 %, saturation) | no loop is run; `measured_calibration.mat` is saved with the reasons |
| File `STOP` in the run folder, or the PC locks | the loop ends after the current iteration and saves what it has |
| PC locked at the start | the step refuses to start |
| Preview below 1000 DN or saturated | the step fails after saving its files |

`frames.csv` has one line per captured frame (frame id, UTC time, ROI sum, brightest sample, stale, saturated) and is written as the run goes, so it survives an error. With A and B from the calibration it gives back x for every frame.

On any exit the SLM shows the flat (zero) pattern until MATLAB closes its window. A crash of MATLAB or of the PC cannot guarantee that.

## What to commit

Everything in `lab_runs/` except the `raw/` folders, which the lab did not commit (they were added to this repository later, see `lab_runs/README.md`). In a dry run with a 2448-by-2048 mock sensor a feedback run folder was under 1 MB without `raw/`, and a preview folder about 4 MB, far below GitHub's 100 MB file limit. `raw/` holds every 100th full raw Bayer frame (about 1 MB each, so about 10 MB per gain).

## Questions only the user or the bench can answer

1. **Alignment.** PHYS-410 control says the camera geometry suits two-region interference. Not known: whether the beam is centred on the panel's vertical midline, which is where the two regions meet. If the preview's visibility is low, `bench.splitOffset_px` moves the boundary; that needs a second request.
2. **Exposure.** Starts at 300 us (read back as 294 us), where PHYS-410 saw 1200 to 1950 DN on a different pattern. The preview decides; the request allows one step down and one step up.
3. **Wavelength for the LUT.** The brief says 632 nm. The table gives the same gray level (196) for 632 and 632.8 nm, so this does not change the run.
4. **Settling time.** Not measured before; step 4 measures it. If it finds no plateau within 0.8 s the run stops.
5. **Iterations and gains.** The request runs 1000 iterations at each of the seven gains of the brief, with b = 0. Fewer iterations shorten the run and reduce drift within a loop; that is the user's call.
6. **Pass threshold for the fringe.** The project default accepts any visibility above 0.0001. The run prints the visibility and the frame-to-frame noise in units of x, so the user can judge the data afterwards. A stricter threshold has not been set.
7. **Whether the lab PC can push to this repository.** The results go to branch `lab-run-1` here; if the push is refused they stay on the lab disk until fetched another way.
8. **The exception to the lab's rules** (see above).
9. **ROI drift.** The far field has moved up to about 8 um in 34 minutes, a little more than one red sample (6.9 um). The ROI is fixed within a feedback step and found again at step 6. Whether that is enough shows in the "Scan before" and "Second scan" lines.

## What was checked

Checked on a separate machine, MATLAB R2026b:

- The 38 original tests and 19 new ones pass (`run_tests`: 57 passed). The new tests drive the adapters and all four lab steps against a mock bench: panel size and LUT gray levels, red-site extraction and window, metadata, saturation from raw samples, both stale rules, the carrier grating against the PHYS-410 formula, the preview gate, the settle measurement with an instant and a slow mock SLM, calibration and loop (x follows cos(b + g·x) within 0.06), stop on saturation, failed calibration, STOP file, and the safe pattern and camera close on every exit.
- `lab451 check` passes against read-only exports of PHYS-410 at `e8b7339` and at 48 commits before the tip of `arc-rays`.
- A full-size dry run (real `slm_config`, 600-by-800 patterns, mock 2448-by-2048 sensor): preview, settle, and feedback at two gains complete; the grating is 4.76 by 4.99 pixels per cycle.

Not checked, because it needs the lab PC:

- Any run under MATLAB R2024a. By reading the code: every MATLAB function it calls exists in R2024a (the newest ones are `clim`, R2022a, and `readlines`, R2020b), it uses no toolbox, and no syntax newer than R2021a. `lab451 tests` on the lab PC is the actual check.
- `optics.display` and `camera.capture` on the real devices through these adapters, including the camera's frame size and how long one capture call takes.
- `labGuard` on Windows (lock check, display hold, mouse nudge). It follows `lab/labrun.m`, which works there.
- The SLM window staying up and the camera staying open for a loop of 10 minutes or more in one `matlab -batch` process.
- All timings.

## Second run: replicas, seeds and a gain sweep

The first run (7 December 2026, branch `lab-run-1`) gave seven long loops. Its analysis is in `docs/LAB_RUN_1_REPORT.md`. Three things were left open, and this run measures them with many short trajectories (`scripts/run_lab_trajectories.m`).

| Step | What it measures | Size |
|---|---|---|
| `replicas` | The same start is run 10 times, for 8 starts, at g = 0.5, 1.4 and 2.5. The spread between repeats of one start shows how fast nearby states part. A simulation with the measured noise of 0.051 gives a spread of 0.05, 0.10, 0.17, 0.30, 0.44 over the first five steps at g = 2.5, and a plateau near 0.11 at g = 1.4. | 2400 loop steps |
| `seeds` | 24 different starts, 40 steps each, at g = 1.0 and 2.0. Transients toward the fixed point give its multiplier directly (the first run left -0.58 against -0.674 open). The data have the layout `run_edmd_study` uses for the simulated map. | 1920 loop steps |
| `sweep` | One trajectory of 120 steps at each of 61 gains from 1.00 to 2.80 in steps of 0.03, in two halves. This is the measured bifurcation diagram. | 7320 loop steps |

A phase scan is repeated after every five gains and whenever 15 minutes have passed on one scan, also inside a gain. Every trajectory records the scan it used. One loop step took 0.89 s in the first run and one phase scan about 2 minutes, which gives the times below.

### The lab request for the second run

Paste as one message. The clone from the first run is reused. The two `git` blocks depend on how the lab PC's clone and remotes are set up; PHYS-410 control fills them in.

```text
LAB REQUEST phys451-trajectories-2
repository: the optical-chaos-koopman-edmd clone already on the lab PC (not the PHYS-410 repository).
           Get the new code:   git fetch origin && git checkout -B lab-run-2 origin/hardware-adapters
           The folders of the first run stay on branch lab-run-1; do not delete or move them.
           Do not pull or change the PHYS-410 checkout.
setup:     as in the first run: PHYS410_ROOT set to the PHYS-410 root, same shell, run from the clone.
bench:     as it ended on 7 December (ND filter in, exposure 200 us). Laser on for 30 minutes before step 3.
pre-flight: tasklist | grep -iE "thorcam|matlab|logonui"   (ThorCam closed, no other MATLAB, PC unlocked)
run, in order, each as   matlab -batch "<command>"   ; steps 3 to 10 in the background:
  1. lab451 tests                                      no hardware; expect "LAB451 tests ok: 60 passed"
  2. lab451 check                                      no hardware; expect "LAB451 check ok"
  3. lab451 preview 200 p1                             4 frames; gate and ROI
  4. lab451 settle p1 s1                               SLM settling time, about 3 min
  5. lab451 replicas p1 s1 rA 8 10 10 0.5 1.4 2.5      240 trajectories of 10 steps, about 45 min
  6. lab451 seeds p1 s1 eA 24 40 1.0 2.0               48 trajectories of 40 steps, about 40 min
  7. lab451 preview 200 p2                             ROI again
  8. lab451 sweep p2 s1 wA 1.00 1.87 30 120            30 gains, 120 steps each, about 70 min
  9. lab451 preview 200 p3                             ROI again
 10. lab451 sweep p3 s1 wB 1.90 2.80 31 120            31 gains, 120 steps each, about 70 min
then:      git checkout results/test_results.mat
           git add lab_runs && git diff --cached --stat && git commit -m "lab: phys451-trajectories-2"
           Push branch lab-run-2 the way lab-run-1 was pushed (the private relay), NOT to the public origin.
notes:
  - Success of a step is its line "LAB451 <step> ok ..."; ignore the exit code and "EDT pdv open failed".
  - If a preview ends "saturated in the ROI window" or "below the 1000 DN gate", stop and report. The
    exposure of 200 us was found with the user at the bench; do not search for a new one alone.
  - Stop and report, without retrying, if any step prints "LAB451 ... failed" or "stopped", or if a
    "Calibration" or "Scan at" line prints passed=0. Steps already finished stay valid.
  - If step 5 or 6 stops, steps 7 to 10 may still be run. If step 8 stops, step 10 may still be run.
  - To abort a step cleanly, create an empty file named STOP in its run folder (for example lab_runs/wA).
  - Never reuse a run name; lab451 refuses a folder that already holds files.
send back: for each step its "LAB451" line; from the previews the "Exposure" and "ROI proposal" lines; from
           step 4 the recommended time; from steps 5, 6, 8 and 10 the "Plan", "Calibration", every "Scan at",
           every "g=" and the "Last scan" line; the commit and branch, or the folder.
```

### What was checked for the second run

- 60 unit tests pass on MATLAB R2026b, three of them new: the plans, a sweep, replicas and seeds on the mock bench (files written, phase scan repeated on the gain count and on the time limit, safe pattern restored), and the STOP file.
- The new code uses no function newer than the first run's code; it was not run on R2024a or on the real devices.
- The times are estimates from the first run's 0.89 s per loop step.
