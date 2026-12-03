# CLAUDE.md

This file provides guidance to Claude Code when working with this repository.

## Overview

Scores Squid SBS imaging with brieflow read calling and no ground truth, for tuning imaging
settings. Read `HANDOFF.md` before changing settings on the scope or interpreting a score, and
`README.md` for usage.

- `src/squid_sbs_score/call.py`: single-cycle brieflow chain for one field
- `src/squid_sbs_score/score.py`: separation, Q, read rate, base mix
- `src/squid_sbs_score/pair.py`: before/after same-base test across one chemistry cycle
- `src/squid_sbs_score/api.py`: `score_images` for arrays in memory
- `src/squid_sbs_score/cli.py`: `score`, `pair`, `compare`

## Development Setup

No dedicated env. On the cluster use the brieflow env; the package is run from source.

```bash
eval "$(conda shell.bash hook)" && conda activate brieflow_zion
export PYTHONPATH=src
```

Elsewhere set `BRIEFLOW_WORKFLOW` to a brieflow v1.5.1 checkout's `workflow/` folder.

## Rules

- Base calling goes through brieflow's `lib` functions. Do not write a custom caller.
- Scoring a full 4168² field takes about a minute of CPU and several GB; on the cluster run it with
  `sbatch run_score.sbatch ...`, not on the head node.
- Never use `/tmp`; write under `out/`.

## Code Style

```bash
ruff format src/
ruff check src/
```
