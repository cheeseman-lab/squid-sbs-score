# Reference scores

Produced by this repo on 2026-12-03, 8 fields each (wells A2, A3, B1, B2 for `score`), 4x, Whitney
settings (G/T 561 nm 100% 300 ms gain 10; A/C 638 nm 90% 100 ms gain 10), Zion plate.

## Single-cycle score (`score`, matched density 0.5 reads per nucleus)

| Run | score | field median | GT d | AC d | GT overlap | AC overlap | Q median | nuclei with read | threshold | mix G/T/A/C | max spot saturated |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Before Otto cycle (`out/kc_zion1_whitney`) | 1.12 | 1.38 | 1.12 | 5.02 | 0.28 | 0.01 | 0.35 | 0.43 | 324 | 0.32/0.23/0.33/0.12 | 0.075 |
| After Otto cycle (`out/kc_zion2_after_otto`) | 1.02 | 1.46 | 1.02 | 4.58 | 0.29 | 0.01 | 0.36 | 0.41 | 442 | 0.33/0.21/0.33/0.13 | 0.115 |

Both runs are flagged `saturated` and `base_mix_skewed` (C at 12–13% against a uniform expectation).
The two acquisitions are the same plate one cycle apart, so the difference between the rows is the
run-to-run noise floor of the score: a setting has to beat that gap to count as better.

## Before/after test (`pair`, threshold_peaks 200)

- Cells: 58,731 over 8 fields
- Same base: 0.188; chance from observed mixes: 0.263; library: 0.23
- Mix before: {'G': 0.3017, 'T': 0.1926, 'A': 0.2986, 'C': 0.2071}
- Mix after: {'G': 0.3096, 'T': 0.1733, 'A': 0.3141, 'C': 0.203}
- Verdict: cycles, calls informative

The full 72-field run in the Otto3 analysis gave 19.3% same base against 26.3% chance.

## Commands

```bash
R1=/lab/cheeseman_scratch/squid_imaging/KC/20261201_zion_1/_2026-12-01_11-18-04.511357
R2=/lab/cheeseman_scratch/squid_imaging/KC/20261201_zion_2/_2026-12-01_16-05-48.736423
sbatch run_score.sbatch score --acq $R1 --out out/kc_zion1_whitney --wells A2 A3 B1 B2 --fields 8
sbatch run_score.sbatch score --acq $R2 --out out/kc_zion2_after_otto --wells A2 A3 B1 B2 --fields 8
sbatch --mem=64G run_score.sbatch pair --before $R1 --after $R2 --out out/otto_pair_1201 --fields 8 --library-same 0.23
```
