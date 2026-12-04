# Notes from the scope session (2026-12-03)

Found by driving the Squid over the MCP server, with python_exec enabled from the GUI. Zion plate,
4x, profile AnnapuraR1. Images are under `/home/cephla/Documents/matteo_opt/` on the scope computer.

## Driving the Squid from python_exec

`Microscope.set_exposure_time` and `Microscope.set_illumination_intensity` change nothing, and
neither do the MCP tools `microscope_set_exposure` and `microscope_set_illumination_intensity` that
call them. `live_controller.get_channels()` rebuilds the channel objects from the config repository
on every call, so the setters edit a copy, and the next `acquire_single_fov` fetches fresh objects
with the saved values. Checked: DAPI "at" 10, 50 and 200 ms gave the same frame, and the camera
reported 50 ms each time.

What works, and leaves the saved profile untouched:

```python
cfg = live_controller.get_channel_by_name(objective_store.current_objective, "MiSeq C")
cfg.exposure_time = 300.0            # also illumination_intensity, analog_gain, filter_position
live_controller.set_microscope_mode(cfg)   # moves the emission wheel too
microscope._wait_for_microcontroller()
img = microscope.acquire_image()
microscope.save_image(img, f"{base}/0/{well}_{fov}_0_MiSeq_C")   # scorer layout
```

python_exec rules: `open` and most imports are blocked (numpy, math, time, json are allowed), and
names defined at the top of the code are not visible inside nested functions or comprehensions, so
write flat loops.

## Camera: exposure has a floor of about 150 ms

Same field, DAPI, centre median above the dark level, two frames at each setting:

| set exposure (ms) | 20 | 50 | 100 | 200 | 300 |
|---|---|---|---|---|---|
| signal above dark | ~1,480 | ~1,470 | ~1,470 | ~1,960 | ~2,930 |

The two frames agree at every setting, so it is not a lag of one frame, and there is no row gradient,
so it is not a rolling-shutter effect. Up to ~150 ms the effective exposure is about 150 ms; above
that it is linear at about 10 counts/ms. This explains KC's "200 ms gave 1.35x of 20 ms". Below
~150 ms, only laser power changes the signal. The cause (Toupcam trigger mode, or the light-on
window) is not known yet.

## Emission slot scan (one field, B1)

Each laser through every wheel slot, intensities read at spots called by brieflow on a reference set.

- The 561 line saturates the camera through slot 8 (525/50), and through the empty slots 6 and 7. A
  561 nm line should not pass a 500–550 filter; a ~545 nm line would (the dichroic is ZET 545/635).
- The 638 line saturates the camera through slot 3 (624/40): 638 is inside that band. It
  should be off whenever T is imaged.
- On the brightest 15% of spots, restricted to each laser's own arm:
  - A vs C through slots 4/5: Ashman D 3.77, so the A/C filters do separate the dyes.
  - G vs T through slots 2/3: Ashman D 1.68. A T spot is still about 2.3x brighter in slot 2 than
    in slot 3, as the handoff measured.
  - Slot 1 (penta) / slot 2 splits the 561 spots into two clean groups (D 3.65, 31% / 69%).
    **Corrected later (8-field unmixing set):** this is a dim-vs-bright split, not G vs T. The low
    penta/G group sits at the dimmest G intensities; real G and T dyes are both in the high group
    and differ only along T/G, where penta/G is flat. The penta frame carries no G/T information.
  - Using the penta image as T or G in brieflow raises G/T D a little (to ~1.1–1.2) but breaks the
    base mix (T 60% or A 5%), so it is not usable as is.

## Signal on this plate

At the reference settings (G/T 300 ms 100%, A/C 100 ms 90%), the threshold for 0.5 reads per
nucleus is ~125 here against 324 in REFERENCE.md, and spot intensities are about 10x lower than in
HANDOFF.md. At 0.5 reads per nucleus most reads are noise (A ~55% of calls), and the score is ~0.1
while the bright-spot A/C separation is 3.8. Repeat frames of one field gave G/T D 0.32 and 0.62:
that is the noise floor of the score at this signal level.

## Exposure grid (3 fresh fields per setting, different wells, reference interleaved)

561 line at 100%, 638 line at 90%. Images: `matteo_opt/20_exposure_grid/<block>`. Scores with this
repo (`score`, then `compare`); `@0.1` is the density sweep at 0.1 reads per nucleus.

| block | G/T ms | A/C ms | score | GT d | AC d | GT d@0.1 | AC d@0.1 | nuclei with read | mix G/T/A/C | flags |
|---|---|---|---|---|---|---|---|---|---|---|
| R1 | 300 | 100 | 0.04 | 0.33 | 0.04 | 0.60 | 0.57 | 0.25 | .27/.12/.49/.12 | mix |
| R2 | 300 | 100 | 0.04 | 0.62 | 0.04 | 0.03 | 0.35 | 0.23 | .26/.15/.49/.11 | mix |
| R3 | 300 | 100 | 0.00 | 0.46 | 0.00 | 0.00 | 0.88 | 0.25 | .25/.15/.50/.10 | mix |
| S1 | 600 | 300 | 0.13 | 0.28 | 0.13 | 1.06 | 3.18 | 0.30 | .24/.17/.50/.09 | mix |
| S2 | 1200 | 600 | 0.14 | 0.27 | 0.14 | 0.15 | 0.58 | 0.28 | .26/.17/.44/.14 | sat, mix |
| S3 | 300 | 300 | 0.14 | 1.32 | 0.14 | 1.74 | 1.24 | 0.31 | .09/.17/.64/.10 | mix |
| S4 | 600 | 100 | **0.28** | 0.28 | **1.83** | 1.66 | **4.94** | 0.29 | .47/.25/.16/.12 | mix |
| S5 | 1200 | 300 | 0.32 | 0.32 | 2.29 | 1.03 | 4.53 | 0.31 | .50/.29/.13/.08 | **sat**, mix |
| S6 | 900 | 600 | 0.07 | 0.66 | 0.07 | 0.70 | 4.04 | 0.33 | .17/.14/.60/.09 | sat, mix |

Reading:

- The reference is at the floor every time (score 0.00–0.04), so it is stable, not drifting.
- Doubling G/T to 600 ms with A/C kept at 100 ms (S4) lifts A/C D at full density from ~0.04 to
  1.83 and cuts A calls from ~49% to 16%. A/C exposure itself did not change: the A-called reads at
  the reference are mostly noise peaks, and brighter G/T spots take their place at the matched
  density.
- Raising A/C exposure (S3, S6, S2) makes it worse: A calls go to 44–64%. The A channel has the
  highest background (median ~4,600 at 100 ms), and longer exposure adds more A noise than signal.
- S5 scores highest but is flagged saturated (2.8% of spots near a clipped pixel); rejected by rule 3.
- G/T is not resolved by any exposure (full-density GT d ≤ 1.3; ≤ 1.7 at 0.1). Exposure is not the
  G/T lever; the filters/dyes are (see the slot scan).
- Three fields per setting and one block each: S4 needs a confirmation run before it is trusted.

## Confirmation run (4 fresh fields per setting, 6 for the reference, two interleaved passes)

Images: `matteo_opt/30_confirm/<setting>`. Full field, matched density 0.5 reads per nucleus:

| setting | G/T ms, % | A/C ms, % | score | GT d | AC d | mix G/T/A/C | nuclei with read |
|---|---|---|---|---|---|---|---|
| C_R | 300, 100 | 100, 90 | 0.10 | 0.47 | 0.10 | .25/.20/.44/.11 | 0.26 |
| C_S4 | 600, 100 | 100, 90 | 0.25 | 0.25 | 2.17 | .47/.27/.11/.16 | 0.28 |
| C_G800 | 800, 100 | 100, 90 | 0.12 | 0.12 | 2.68 | .51/.23/.07/.18 | 0.28 |
| C_S4lowA | 600, 100 | 100, 60 | 0.27 | 0.27 | 2.69 | .51/.24/.07/.18 | 0.28 |

The A/C gain from longer G/T exposure reproduces (grid S4 1.83, here 2.17–2.69), **but A falls to
7–11% of calls** (before/after test: A ~30%). At a matched read count, brighter G/T spots push A
spots out of the selection, which is the "setting that loses one base looks well separated" trap.
By the base-mix rule, none of these beats the reference. At a fixed `threshold_peaks` 200, S4 gives
2.6x more reads per nucleus than the reference (0.29 against 0.11) with similar A/C separation (3.3
against 2.2) and worse G/T (0.53 against 0.87).

Takeaway for the score: on a dim plate, the matched-density headline can reward settings that starve
one base. Read it together with the base mix and the fixed-threshold sweep; a mix-constrained
ranking would be a better headline.

## Position (brieflow #356)

- Confirmed on the slot-scan field: T/G of 561-arm bright spots against horizontal position,
  r = −0.68 (T-like) and −0.48 (G-like); Cephla measured −0.63 / −0.52. Median T/G goes from 0.56 to
  0.18 (T-like) and 0.25 to 0.10 (G-like) across the field, so right-edge T looks like left-edge G.
- Centre crop (`--crop 2048`) raises G/T D for every setting: reference 0.47 → 0.74 at matched
  density, 1.73 → 2.53 at `threshold_peaks` 400. Part of that may be signal-to-noise (the field edges
  are dimmer), not only drift.
- `--position-correct` (quadratic trend of each pair's log ratio over position, divided out before
  `call_reads`) did **not** help: G/T D moved ±0.3 with no consistent sign. Even fitting the trend
  only on the bright 561-arm spots being evaluated left D at 1.66–1.74 (from 1.68). Left in as an
  opt-in flag so the negative result is reproducible.
- Per quarter of the field, T/G separates the 561-arm spots at D 1.5–3.0 against 1.68 pooled, so
  drift does widen the clusters, but a smooth detrend did not recover it (strips hold ~140 spots;
  noisy). (An earlier note here called penta/578 the best G/T discriminator; that split turned out to
  be dim vs bright spots, see the slot scan.)

## Within-nucleus concordance (new metric)

A CRISPR-library cell carries one barcode, so at one cycle its spots should read the same base.
`nucleus_kappa` (in `summarize`, shown by `compare`) is the chance-corrected agreement of calls
between reads in the same nucleus. It does not depend on how channels were built or on the
separation fit, so it is an independent check on the score. On the confirmation run: reference
blocks 0.09–0.14, S4 0.18, G800 0.18, S4lowA 0.16; position correction no gain. So the A-starving
exposure settings are at least not worse per call, possibly slightly better.

## Penta-band unmixing: no basis

8 fresh fields with the 5 standard frames plus penta under each laser (`matteo_opt/40_unmix`).
Signatures fitted per fold from bright spots: the high-penta 561 population matches Cephla's T dye
on the standard channels (G 1.00 / T 0.30 / A 0.14 / C 0.07 against 1.00 / 0.27 / 0.13 / 0.08), but
the low-penta population is dim spots, not the G dye. In 2D (penta/G against T/G) the G and T dyes
share one penta/G value and differ only in T/G. The extra frame adds nothing for G/T, so the
unmixing code was dropped. What remains is the T-channel fraction itself (0.09 G dye against 0.27 T
dye), measured from the dim T frame: T-frame signal-to-noise is the limit, which motivates the
per-channel run below.

## Per-channel exposure (3 fresh fields per setting, reference 6, interleaved)

All earlier grids moved G with T and A with C. Moving one channel at a time (`matteo_opt/50_perchannel`):

| G/T/A/C ms | score | GT d | AC d | mix G/T/A/C | kappa |
|---|---|---|---|---|---|
| 300/300/100/100 (ref) | 0.15 | 0.51 | 0.15 | .25/.21/.44/.10 | 0.143 |
| 300/600/100/100 | 0.40 | 2.28 | 0.40 | .21/.37/.33/.09 | 0.203 |
| 300/1200/100/100 | 0.49 | 2.26 | 0.49 | .10/.61/.11/.18 | 0.222 |
| 300/2000/100/100 | 0.16 | 0.16 | 2.79 | .05/.73/.05/.18 | 0.184 |
| 300/300/100/300 | 0.43 | 0.43 | 1.63 | .23/.15/.49/.13 | 0.186 |
| 300/300/100/600 | 0.49 | 1.98 | 0.49 | .12/.19/.18/.51 | 0.198 |
| 300/1200/100/300 | 0.09 | | | .12/.63/.12/.13 | 0.303 |

T at 2x G and C at 3x A each fix their pair without starving a base; beyond that the bias flips
(T 61–73%, C 51%). Kappa cannot see a systematic flip (all spots in a nucleus flip together), so
the base mix is what rejects those.

## Combined: T600 + C300 (`matteo_opt/60_combo`, fresh non-overlapping fields, interleaved)

| G/T/A/C ms | fields | score | GT d | AC d | mix G/T/A/C | kappa | per-field score |
|---|---|---|---|---|---|---|---|
| 300/300/100/100 (ref) | 5 | 0.20 | 0.48 | 0.20 | .24/.17/.47/.12 | 0.133 | 0.00–0.21 |
| 300/450/100/300 | 5 | 1.66 | 2.32 | 1.66 | .27/.13/.50/.11 | 0.148 | 0.33–0.65 |
| **300/600/100/300** | 6 | **2.04** | 2.04 | 3.00 | .24/.32/.34/.10 | 0.197 | **1.23–2.07** |
| 300/800/100/300 | 5 | 2.28 | 2.28 | 3.15 | .16/.57/.19/.09 | 0.272 | 0.11–2.35 |

**Recommended single-cycle setting on this scope at 4x: G 300 ms, T 600 ms, A 100 ms, C 300 ms**
(561 nm 100%, 638 nm 90%, gain 10). Score 10x the reference and every field above 1.2; base mix
no further from the library than the reference (L1 0.32 both); kappa 0.133 -> 0.197; reads per
nucleus at `threshold_peaks` 200 0.11 -> 0.19. T800 scores higher but over-calls T (57%), rejected.
The physical reading: the dichroic clips the T filter, so T needs ~2x G's photons; C is the dim dye
and needs ~3x A's. C is still under-called (10% against ~20% in the library); C 400 ms is the
next small step (600 over-shot).

Not yet shown: that this ranking holds for real sequencing. Next is `pair` across one Otto cycle
at this setting against the reference, then a multi-cycle run.

## Expected base mix (this plate: cycle 15)

Zion is read with `barcode_type: multi` (Nikon config, `cheeseman/zion-analysis`): cycles 1–12 read
the 12-nt iBAR_2 (`prefix_map`), cycles 13–15 the first 3 nt of iBAR_1 (`prefix_recomb`). Library
base fractions per cycle (41,906 guides): cycles 4–12 and 15 are ~0.25 each; cycle 1 is
G .21 / T .06 / A .37 / C .36; cycle 13 is G .36 / T .37 / A .06 / C .21. Pass `--expected-mix`
for cycles 1–3, 13 and 14.

At cycle 15 (expected .25/.26/.25/.24), L1 distance of the called mix from the library:

| | 0.5 reads/nucleus | 0.1 reads/nucleus |
|---|---|---|
| reference 300/300/100/100 | 0.44 (.24/.17/.47/.12) | 0.38 (.33/.22/.36/.09) |
| T600 + C300 | 0.30 (.24/.32/.34/.10) | 0.24 (.31/.26/.31/.12) |

So T600 + C300 is closer to the library than the reference. C is under-called in both (10–12%
against 24%) and A takes the excess, consistent with C dye leaking into A; C 400–450 ms with T600 is
the next test.

## Accuracy against the Nikon truth (plate 4, cycle 15) — supersedes the proxy ranking

`scripts/nikon_truth/` (run from the scope PC; paths are specific to that machine). Nikon brieflow
cells of plate 4 that map to one library barcode with no recombination give a true cycle-15 base
(348,631 nuclei; mix G .25 / T .26 / A .26 / C .23). Squid fields are registered to Nikon tiles by
nuclei positions (coarse density match of one tile, neighbours from stage offsets, patch shifts ->
affine, mutual nearest neighbour < 3.5 um): typically 60–94% of Squid nuclei paired, median 0.6 um.
148 of 152 field-settings registered. Squid calls are brieflow `call_reads` (percentile) at
`threshold_peaks` 200, brightest read per nucleus, as in the real config.

Same cells at every setting (`70_paired`, 5 fields, 6,754 truth nuclei):

| G/T/A/C ms | nuclei called | accuracy | correct per nucleus | G | T | A | C |
|---|---|---|---|---|---|---|---|
| 300/300/100/100 (ref) | 0.70 | 0.834 | 0.581 | 0.89 | 0.65 | 0.97 | 0.90 |
| ref again, taken last | 0.69 | 0.836 | 0.580 | 0.89 | 0.64 | 0.98 | 0.90 |
| 300/600/100/100 | 0.70 | 0.847 | 0.592 | 0.93 | 0.66 | 0.98 | 0.88 |
| 300/300/100/300 | 0.74 | 0.856 | 0.631 | 0.90 | 0.66 | 0.99 | 0.96 |
| 300/600/100/300 | 0.74 | 0.864 | 0.638 | 0.94 | 0.65 | 0.99 | 0.95 |
| 300/600/100/400 | 0.76 | 0.871 | 0.663 | 0.94 | 0.65 | 0.99 | 0.97 |
| **300/600/100/500** | **0.79** | **0.875** | **0.687** | 0.93 | 0.66 | 0.99 | 0.98 |

- **C exposure is the real lever**: C accuracy 0.90 -> 0.98 and 9 points more nuclei called. Unpaired,
  C 600 ms (3 fields) is at least as good (accuracy 0.867, called 0.88, C 0.97, called mix
  .30/.20/.28/.23). The proxy had rejected C600 for "over-calling C"; that was wrong.
- **T exposure does little**: T accuracy stays ~0.65 at every setting; T600 lifts G by ~4 points.
  The proxy's 10x "G/T separation" gain for T600 was not an accuracy gain.
- **T -> G is the dominant error and no exposure fixes it.** T 1200 ms trades G for T (G 0.71, T 0.86):
  balanced G/T accuracy stays ~0.77–0.79, the optical ceiling the handoff estimated (76–80%).
- **Raising G together with T hurts** (600/600/100/100: T 0.50).
- Bleaching over the 13 frames is negligible (reference first vs last identical).
- Longest exposures everywhere (900/900/600/600) call 98% of nuclei at lower accuracy (0.80).

Limits: truth exists only for cells the Nikon read cleanly (~5% of nuclei); one plate, cycle 15;
settings other than the paired ones are 2–7 different fields each.

**Recommended: G 300, T 600, A 100, C 500 ms** (C 600 also supported). G/T needs optics
(dichroic / T filter), not exposure.

## Squid vs Nikon, 12 cycles, same plate (plate 1, A1–A3), no error correction

`scripts/nikon_truth/p1_compare.py`, from both runs' `cells.parquet` (`pre_correction_cell_barcode_0`,
first 12 bases against the library's 41,906 iBAR_2 12-mers).

| | Nikon | Squid (old settings: G/T 120 ms gain 16, A/C 100 ms gain 16) |
|---|---|---|
| segmented cells | 4.09M | 5.17M |
| cells with a 12-base read | 43.9% | 23.8% |
| exact match, of cells with a read | **39.0%** | **4.2%** |
| exact match, of all segmented cells | 17.1% | 1.0% |
| within 1 mismatch (shuffled control) | 53.3% (9.3%) | 21.9% (8.2%) |
| implied per-cycle accuracy (exact^(1/12)) | 0.924 | 0.768 |
| largest single-mismatch error | C -> A, 22% | T -> G, 37% (G -> T 16%) |

The Squid run predates the Whitney settings; a 12-cycle Squid run at current or recommended
settings does not exist. Single-cycle truth accuracy today (0.83 reference, 0.875 best) would give
roughly 0.83^12 = 11% and 0.875^12 = 20% if cycles were independent and all like cycle 15.

## Do the single-cycle, no-truth metrics predict true accuracy? Mostly no

81 fields, 23 settings: Spearman correlation of each scorer metric with Nikon-truth accuracy
(`threshold_peaks` 200): score 0.37, G/T Ashman D 0.46, A/C Ashman D 0.11, Q median 0.44,
nucleus kappa 0.22, base-mix distance −0.21. Only `frac_nuclei_with_read` tracks correct calls per
nucleus (0.77), partly by construction. So the separation score should not be used to pick settings.

## Channel signal-to-noise predicts correct calls per nucleus (first test of the optimizer idea)

`scripts/nikon_truth/features.py`: per field, with no truth, the signal-to-noise of each base channel
(90th percentile of brieflow LoG/max-filtered intensity at the brightest 0.3 spots per nucleus,
over the robust noise of that image inside nuclei). 133 field-settings with >= 300 truth nuclei.

- Spearman with truth at `threshold_peaks` 200: C SNR vs correct calls per nucleus 0.84; C/A SNR
  ratio vs C accuracy 0.74; nothing predicts T or G accuracy (<= 0.36).
- Ridge on log SNR of the four channels plus the two within-pair ratios, settings held out
  (8-fold by setting): correct calls per nucleus Spearman 0.79 per field and 0.82 per setting, mean
  error 0.039 (truth sd 0.076); C accuracy 0.64 / 0.68; overall accuracy 0.28 / 0.38; T 0.32; G −0.06.

So a truth-free, one-cycle readout can rank settings on the fixable part (signal balance, yield,
C) but not on G/T, which exposure cannot fix anyway. Fitted on one plate at one cycle.

## `optimize` command

`squid-sbs-score optimize --acq <A> <B> ...` implements the readout above (`snr.py`, model in
`snr_model.json`, fitted on all 133 field-settings). On today's folders it ranks C600 > T800+C300 >
S4 > S2 > T600+C300 > T1200 > T450+C300 > reference; truth (correct calls per nucleus) has
S2 0.78, C600 0.76, T800+C300 0.69, T600+C300 0.69, T450+C300 0.65, S4 0.62, T1200 0.61, reference
0.58. It over-rates settings that raise G with T (S4), because it cannot see G/T confusion.
This check is in-sample; the held-out numbers are in the section above.

## Next

1. G/T: the remaining error is optical. Test a different dichroic or T filter, or a single-band cube.
2. With the truth labels, fit the best G/T classifier on spot intensities (and position) to see how
   much a caller change could recover within the current optics.
3. Check the single-cycle scorer against the 12-cycle Squid run before using it to rank anything.
4. Confirm C 500–600 ms in a multi-cycle run.
