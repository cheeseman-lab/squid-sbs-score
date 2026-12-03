"""Score images that are already in memory, e.g. grabbed straight from the microscope."""

import numpy as np
import pandas as pd

from squid_sbs_score import BASES


def score_images(
    fields: list[np.ndarray],
    reads_per_nucleus: float = 0.5,
    threshold_peaks: float | None = None,
    expected_mix: dict | None = None,
    min_nuclei: int = 500,
    **call_params,
) -> dict:
    """Score a list of (5, I, J) arrays in DAPI, G, T, A, C order, all taken at one setting.

    Returns the pooled metrics dict from `score.summarize` plus per-field rows and saturation.
    `score` is min(G/T, A/C) Ashman D at the matched read density; higher is better.
    """
    from squid_sbs_score.call import (
        CallParams,
        call,
        detect_spots,
        saturation,
        segment,
        spot_saturation,
    )
    from squid_sbs_score.score import select_reads, summarize

    params = CallParams(**call_params)
    rows, all_reads, n_nuclei = [], [], 0
    for k, data in enumerate(fields):
        nuclei = segment(data[0], params)
        n = int(nuclei.max())
        if n < min_nuclei:
            continue
        bases, peaks = detect_spots(data, nuclei, "X1", k, params)
        if threshold_peaks is None:
            bases, used = select_reads(bases, peaks, n, reads_per_nucleus)
        else:
            spots = bases.drop_duplicates("read")
            keep = spots["read"][
                peaks[spots["i"].to_numpy(), spots["j"].to_numpy()] >= threshold_peaks
            ]
            bases, used = bases[bases["read"].isin(keep)], threshold_peaks
        reads = call(bases, peaks, params)
        row = {"field": k, "threshold_peaks": used, **summarize(reads, n, expected_mix)}
        row["spot_saturated"] = spot_saturation(data, reads)
        row.update({f"sat_{c}": float(v) for c, v in zip(["DAPI", *BASES], saturation(data))})
        rows.append(row)
        all_reads.append(reads.assign(fov=k))
        n_nuclei += n
    if not rows:
        return {"score": float("nan"), "fields": [], "error": "no field had enough nuclei"}
    reads = pd.concat(all_reads, ignore_index=True)
    out = summarize(reads, n_nuclei, expected_mix)
    out["frac_nuclei_with_read"] = float(reads.groupby("fov")["cell"].nunique().sum() / n_nuclei)
    out["fields"] = rows
    out["score_field_median"] = float(np.median([r["score"] for r in rows]))
    out["max_spot_saturated"] = float(max(r["spot_saturated"] for r in rows))
    return out
