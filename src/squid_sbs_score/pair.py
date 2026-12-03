"""Before/after test: the same fields imaged at two consecutive cycles, called with brieflow.

Per cell, take the brightest read and compare its base before and after. If the chemistry cycled
and the calls carry information, the same-base fraction sits near the library's value for those two
barcode positions and below chance; carryover or stuck calls push it above.
"""

import numpy as np
import pandas as pd

from squid_sbs_score import BASES
from squid_sbs_score.io import load_field


def call_pair(
    acq_before, acq_after, well: str, fov: int, threshold_peaks: float, params
) -> pd.DataFrame:
    """Align two cycles on DAPI and run the brieflow two-cycle chain; returns the reads table."""
    from lib.sbs.align_cycles import align_cycles
    from lib.sbs.call_reads import call_reads
    from lib.sbs.compute_standard_deviation import compute_standard_deviation
    from lib.sbs.extract_bases import extract_bases
    from lib.sbs.find_peaks import find_peaks
    from lib.sbs.max_filter import max_filter
    from lib.shared.log_filter import log_filter

    from squid_sbs_score.call import segment

    raw = np.array([load_field(acq_before, well, fov), load_field(acq_after, well, fov)])
    aligned = np.asarray(
        align_cycles(
            raw, channel_order=["DAPI", *BASES], method="DAPI", upsample_factor=2, window=2
        )
    )
    nuclei = segment(aligned[0, 0], params)
    loged = log_filter(aligned, sigma=1, skip_index=0)
    peaks = find_peaks(compute_standard_deviation(loged, remove_index=0), width=params.peak_width)
    maxed = max_filter(loged, width=params.max_filter_width, remove_index=0)
    bases = extract_bases(
        peaks, maxed, nuclei, threshold_peaks, wildcards={"well": well, "tile": fov}, bases=BASES
    )
    reads = call_reads(bases, peaks_data=peaks, method=params.method)
    return reads.assign(n_nuclei=int(nuclei.max()))


def summarize_pair(reads: pd.DataFrame, library_same: float | None = None) -> dict:
    """Same-base fraction for the brightest read per cell, with chance from the observed mixes."""
    top = reads[reads["cell"] > 0].sort_values("peak", ascending=False)
    top = top.drop_duplicates(["well", "tile", "cell"])
    before, after = top["barcode"].str[0], top["barcode"].str[1]
    mix_b = before.value_counts(normalize=True).reindex(list(BASES), fill_value=0)
    mix_a = after.value_counts(normalize=True).reindex(list(BASES), fill_value=0)
    trans = pd.crosstab(before, after, normalize="index").reindex(
        index=list(BASES), columns=list(BASES), fill_value=0
    )
    out = {
        "n_cells": int(len(top)),
        "same_base": float((before == after).mean()),
        "chance_same_base": float((mix_b * mix_a).sum()),
        "library_same_base": library_same,
        "mix_before": mix_b.round(4).to_dict(),
        "mix_after": mix_a.round(4).to_dict(),
        "p_after_given_before": trans.round(4).to_dict(orient="index"),
    }
    out["verdict"] = (
        "cycles, calls informative"
        if out["same_base"] < out["chance_same_base"]
        else "same base at or above chance: carryover, no cycling, or uninformative calls"
    )
    return out
