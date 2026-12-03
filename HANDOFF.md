# Handoff: SBS imaging on the Squid, state on 2026-12-03

For the session that drives the microscope. Written by the analysis session that worked through
the Otto3 validation and the Squid Zion brieflow run.

## Goal

Decide whether this Squid can sequence well enough to run a screen (Annapurna), and find imaging
settings that separate G from T and A from C. Otto (the automated SBS cycler on this Squid) is
already validated: it cycles properly. The open problem is base-call quality, not chemistry.

## Where we ended up: the before/after test (the baseline to beat)

Same Zion plate, imaged at 4x before and after one chemistry cycle run on Otto, at the settings the
Blainey-lab Squid uses for Whitney:

| Channel | Laser | Power | Exposure | Gain |
|---|---|---|---|---|
| G, T | 561 nm | 100% | 300 ms | 10 |
| A, C | 638 nm | 90% | 100 ms | 10 |

- Before: `/lab/cheeseman_scratch/squid_imaging/KC/20261201_zion_1/_2026-12-01_11-18-04.511357`
- After: `/lab/cheeseman_scratch/squid_imaging/KC/20261201_zion_2/_2026-12-01_16-05-48.736423`
  (the 15:19 acquisition in that folder is misaligned, plate likely rotated 180°; do not use it)
- 6 wells × 12 fields, 589,474 cells, brightest read per cell, `threshold_peaks` 200.

Result: **same base before and after in 19.3% of cells** (every well 18.7–20.4%), against 23% in
the library for those positions and 26.3% by chance from the observed mixes. Base mix was steady
(A 31→31, C 21→20, G 30→31, T 18→18). So the chemistry cycles with no carryover, and the calls carry
real information at these settings.

Remaining bias in that test: C→C only 9%, G→T 11%, T→A 40%. C is under-called and G/T mix.

`squid-sbs-score pair` reproduces this test (see README). It needs a chemistry cycle between the
two acquisitions, so it is the validation step, not the inner loop.

## What is known about this scope

**Optics**

- Emission wheel per the Squid config: slot 1 penta-band, 2 578/21 (G), 3 624/40 (T), 4 680/42 (A),
  5 732/68 (C), 6–7 empty, 8 525/50.
- Dichroic, per Cephla: Chroma ZET408/473/545/635/750. The "561/638" laser labels come from a stock
  template; the real lines may be nearer 545/635.
- Each pair shares a laser and differs only by emission filter. Laser power and exposure cannot
  change the leak ratio within a pair. They can only move signal relative to noise and saturation.
- Measured leak direction: the longer-wavelength dye (T, C) shows up in the shorter-wavelength
  channel (G, A). Median spot intensities at the settings above, by called base:
  called G: G 2,392 / T 238; called T: G 1,389 / T 418; called A: A 1,985 / C 386;
  called C: A 1,168 / C 1,217.
  So a T spot is still brighter in the G image than in the T image. That is the core problem.
- On paired nuclei against Nikon calls (508 nuclei, Zion plate 1), the T-dye signal in slot 2 was
  about 4× that in slot 3, which contradicts the filter labels. The physical filter in slot 3, the
  wheel position, or the emitter seating is suspect. **A slot scan (image the same field through
  every wheel slot with the 561 laser, then the 638) has never been done and is the most
  informative single experiment.**
- The dye chemistry on each base has not been confirmed to us (ask Matteo), but the measured
  channel signature of each dye is in the Cephla section below.

**Exposure and gain**

- In KC's gain test (4x), 200 ms gave about 1.35× the signal of 20 ms. Exposure did not scale
  linearly there. Unexplained; check linearity directly (same field, 20/50/100/200/300 ms).
- 10x at 20 ms (the Otto cheese-plate runs, same exposure as the current AnnapuraR1 profile) gave
  T at 4% of calls. That was under-exposure: at 300 ms T came back to ~18–23%.
- C dye is dim and under-called (11–21% against ~26% in the library). C at 200–300 ms with A kept
  at 100 ms is the untested lever.
- Illumination correction did not improve G/T separability (it traded T for G).

**Calling (brieflow), not imaging**

- `threshold_peaks` 50 caused the worst T→G collapse. 200 is the working value at 4x Whitney
  settings; 125–400 behave similarly on G/T balance.
- `call_reads_method: percentile`, `peak_width` 10, reads assigned to nuclei (these plates have
  nuclear spots), `sort_calls: peak`.

## What Cephla (Hongquan Li) established

He opened two brieflow issues on 2026-11-26 from his own measurements on this optical setup. Both
are open with no replies: cheeseman-lab/brieflow #355 and #356. Read them; the short version:

**Cause of the G/T problem.** The multi-band dichroic's reflection band for the red laser blocks
the upper part of the T emission filter (624/40), so the T dye reads about 3.7× brighter in the G
channel than in its own. This is a property of the dichroic plus filter pair, which is why exposure
and laser power cannot fix it.

**Measured dye signatures** on one field (rows = dye, columns = channel G, T, A, C, row max 1):

| Dye | G | T | A | C |
|---|---|---|---|---|
| G | 1.00 | 0.09 | 0.14 | 0.07 |
| T | 1.00 | 0.27 | 0.13 | 0.08 |
| A | 0.15 | 0.05 | 1.00 | 0.25 |
| C | 0.20 | 0.07 | 0.72 | 1.00 |

So G and T differ only in the T-channel fraction (0.09 against 0.27), and the C dye puts 0.72 of
its signal in A. Any setting change should be judged by whether it moves these ratios apart.

**#355, calling.** brieflow's `median` caller groups reads by brightest raw channel, so it cannot
call a dye that is brightest in its partner's channel: 0 of 57 true T spots. `percentile` with a
strict enough `threshold_peaks` recovers it: 49 of 57 T at threshold 400, 93.4% of all matched
spots correct, on 224 spots with reference calls from single-band filter cubes. At threshold 50,
`percentile` also fails (0 of 58 T) because noise peaks fill its top-5% groups. This is where our
"use percentile, threshold 200+" rule comes from. Matteo's position (2026-11-29): brieflow already
handles this through `threshold_peaks` + `percentile`, so no code change is needed.

**#356, position dependence.** The dichroic's band edges shift with angle of incidence across the
field, so the T/G ratio of T-dye spots drifts with horizontal position (r = −0.63 over a ~4 mm
field; G-dye spots −0.52). Pooling a whole field therefore widens each dye's cluster. He proposes
applying the SBS illumination-correction field to the base channels before `log_filter` (brieflow
applies it only to the segmentation image), or dividing out the within-pair ratio as a smooth
function of position after `extract_bases`. We tried the first on Zion field A1_20: it traded T for
G with no separability gain. The second has not been tried.

**What this means for the scope session**

- Cephla has ground truth we do not: reference calls from single-band filter cubes on the same
  spots. If a single-band cube or a different dichroic can be put in the path, that is the direct
  test of how much of the error is the dichroic.
- Score a centre crop (`--crop 2048`) as well as the full field. If separation is clearly better in
  the crop, position drift is a large part of the G/T overlap and ratio-vs-position correction is
  worth doing before any more exposure tuning.
- The slot scan below should confirm or refute the "dichroic clips 624/40" explanation directly.

## Earlier measurements, in order

These are the experiments behind the statements above, with their numbers.

**2026-11-23, Otto cheese plate (10x, 20 ms, one cycle apart).** In focus, DAPI-aligned
(correlation 0.99), 94.8% of spot-positive cells kept. The second cycle was dim with T at 4–12% of
calls. log2(T/G) at spots was unimodal: no separate T population. Same base before/after was
34–36% against 31% chance, so not stuck but not clean. Later shown to be under-exposure plus
`threshold_peaks` 50.

**2026-11-25, Squid against Nikon on the same nuclei.** Nikon tile A1 75 lies inside Squid field
A1_20 on Zion plate 1; 508 nuclei paired by affine registration. With `threshold_peaks` 50 the
Squid called A, C and G correctly 94–98% of the time against the Nikon base, but 93% of true T was
called G. True-T spots were brighter in the Squid G channel than true-G spots. A classifier trained
on the Nikon truth separated G from T only 76–80%, which is the ceiling the optics allow on that
field regardless of caller.

**2026-11-25, KC's gain test (4x, well B2, one cycle).** No T population at any gain or exposure
tried, and 200 ms gave about 1.35× the signal of 20 ms.

**2026-11-25, Cephla on the hardware.** The dichroic is the Chroma ZET408/473/545/635/750 set; its
reflection band blocks 625–648 nm, which overlaps the 624/40 T filter. Cephla reports the same
dichroic on another working setup, so the dichroic alone may not be the whole difference: wheel
position, the physical part in slot 3, or emitter seating remain suspects.

**2026-11-26, threshold recall on Zion A1_20 (after #355).** Raising `threshold_peaks` from 50 to
400: T correct went from 5% to 66% (`percentile`) or 83% (`median`), G dropped to 77% / 64%, A and C
stayed at 95–99%, and 149 of 224 nuclei kept a read. A sweep on 139 common nuclei gave G/T balanced
accuracy of about 70% (T about 60%) at 125, 200 and 400 alike; 200 keeps the most nuclei (208 of
224). So calling explained the 0% T, and optics cap G/T at roughly 70–80%.

**2026-11-26, illumination correction on base channels.** Brieflow's SBS IC field applied to every
channel before `log_filter` on the same field: G +7 points, T −13 points, no separability gain.

**2026-12-01, KC at Whitney settings (4x, well B1, one cycle).** Balanced mix for the first time on
this scope: A 30–33%, C 11–13%, G 27–31%, T 23–33%, against A 57% in his second gain test.

**2026-12-01, before/after across one Otto cycle.** The baseline at the top of this file.

**2026-12-02, 12-cycle brieflow run** on the older-settings Zion data: next section.

## Full 12-cycle result on this scope (older settings)

Zion plate 1, wells A1–A3, cycles 1–12, imaged on this Squid at 4x with the old settings
(G/T 120 ms gain 16, A/C 100 ms gain 16), run through brieflow SBS end to end:
`/lab/ops_analysis_ssd/test_matteo/zion-squid-analysis/analysis`.

- 5.17M nuclei segmented, 1.23M (24%) with a read at `threshold_peaks` 200.
- **4.2% of cells with a read match a library 12-mer exactly** (shuffled barcodes: 0.2%).
- 23% are within one mismatch (shuffled 7.6%). The 44% "mapped" figure with `max_distance: 2` is
  mostly chance and should not be quoted.
- Among single-mismatch cells, 35% of errors are library T called G and 16% G called T. Errors are
  spread evenly over cycles.

This is why the question is open: real signal, but about 1 in 20 cells reads all 12 bases.
A 12-cycle run at the Whitney settings has not been done.

## Answers to the scope session's questions

1. **Dyes / spectra:** dye identities not confirmed to us; ask Matteo. The measured dye-by-channel
   signature matrix is in "What Cephla established".
2. **Known-good images or calls:** the before/after pair above is the best reference on this scope.
   There is no per-cell ground truth. Aligning 4x Squid fields to Nikon data was done once
   (`Otto3/analysis/out_zion_overlap/`) and is deliberately not part of this workflow.
3. **Plate, wells, density:** Zion plates are 6-well, genome-wide CRISPR-KO library (41,906 unique
   12-mer barcodes), nuclear spots, dense: about 24,000 nuclei per 4x field, so 3–4 fields per
   setting give tens of thousands of spots. Ask Matteo which plate and wells are loaded and which
   cycle it is on.
4. **Known issues at current settings:** T reads as G; C is dim and leaks into A; the AnnapuraR1
   10x profile at 20 ms is under-exposed for T.

## Suggested order of experiments

1. **Slot scan.** One field, 561 laser, every emission slot; then 638. Compare where the two dye
   populations actually separate best. If another slot or the penta-band splits G/T better than
   578/21 vs 624/40, that beats any exposure tuning.
2. **Exposure linearity.** Same field, same channel, a ladder of exposures. Establishes whether the
   camera/trigger does what the profile says.
3. **Per-channel exposure search**, scored with this repo: start from the Whitney settings above,
   vary C (100→300 ms), then T, then G; fresh position per setting; reference setting interleaved.
4. **Confirm the winner** with `pair` across one Otto cycle, then a multi-cycle run.

## How well the score is validated

Honest status: the single-cycle separation score runs and gives sensible structure (A/C well
separated, G/T not, matching everything above), but **it has not been shown to rank settings in the
same order as real sequencing accuracy.** In a first comparison across different plates, older
acquisitions with a badly skewed base mix (G 13–16%, or A 53%) scored higher on G/T separation
(1.8–2.2) than the Whitney-settings run (1.1) that has the balanced mix and passed the
before/after test. Those runs differ in plate and cycle, so it is not a clean test, but it means:

- do not optimize `score` alone; a setting that loses one base entirely can look well separated;
- keep base mix and `frac_nuclei_with_read` as hard constraints;
- every reference run so far trips the `saturated` flag through `spot_saturated` (5–10% of the
  brightest spots sit next to a clipped pixel, probably debris), so read that flag as a relative
  number until a clean reference exists;
- when a setting wins, confirm it with `pair`.

The first thing worth doing on a real plate is the missing validation: score 3–4 clearly different
settings on the same plate and cycle, and check that the ranking agrees with `pair`.

Reference scores from this repo are in `REFERENCE.md`.

## Pointers

| What | Where |
|---|---|
| Otto3 validation scripts and outputs | `/lab/ops_analysis_ssd/test_matteo/Otto3/analysis` |
| Before/after outputs (72 fields) | `.../Otto3/analysis/out_bf_zion4x_r1_r2b` |
| Squid Zion brieflow run | `/lab/ops_analysis_ssd/test_matteo/zion-squid-analysis/analysis` |
| Its config (4x Squid SBS params) | `.../zion-squid-analysis/analysis/config/config.yml` |
| Zion library | `.../zion-squid-analysis/analysis/config/barcode_library.tsv` |
| Zion Squid raw data, cycles 1–12 | `/lab/ops_data/zion/plate_1/input_sbs_squid` |
| KC's Squid test acquisitions | `/lab/cheeseman_scratch/squid_imaging/KC/` |
| Squid configs copied off the scope | `/lab/ops_analysis_ssd/test_matteo/Otto3/squid_config/` |
| Whitney (Blainey-lab Squid) analysis | `/lab/ops_analysis_hdd/cheeseman/whitney-analysis` |

Whitney was imaged on the other Squid, in the Blainey lab. It is not evidence about this scope.

## Working rules Matteo has set

- Use brieflow's functions and config for anything that looks like sequencing; no custom callers.
- Do not call data "not working" before ruling out your own processing.
- Report settings; do not overwrite the saved channel profile unless asked.
