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
  - Slot 1 (penta) / slot 2 splits the 561 spots into two clean groups (D 3.65, 31% / 69%, the same
    at every distance from the field centre). One group is almost all G-called, the other holds
    nearly all T calls plus half the G calls. Which group is which dye needs the dye spectra.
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
- The penta-band / 578/21 ratio separates the two 561-arm populations at D 3.1–4.3 in every
  quarter of the field (T/G filter pair: 1.5–3.0). It is the most position-stable G/T discriminator
  measured so far; see "Next" below.

## Next

1. **Spectral unmixing with a penta-band frame.** Acquire one extra 561 frame through slot 1 and
   build a T channel from penta − k·G (− m·A for the A/C dyes that the 561 line also excites), with
   k, m from the measured dye signatures; then call with brieflow as usual. This keeps brieflow's
   caller and uses the one ratio that separates G/T well everywhere in the field. Needs the dye
   signatures per slot (the slot scan gives them; Cephla's matrix covers slots 2–5 only).
2. **A mix-constrained headline score**: e.g. per-base matched density, or the score at the
   `threshold_peaks` where the mix is closest to expected, so exposure changes cannot win by
   starving a base.
3. **Ground truth.** Ask Cephla for the single-band-cube reference calls; scoring against those
   would settle what the single-cycle score cannot.
