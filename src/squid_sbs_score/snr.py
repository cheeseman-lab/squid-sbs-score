"""Truth-free, one-cycle readout of an SBS acquisition: channel signal-to-noise and what it predicts.

For each base channel, signal is the 90th percentile of brieflow's LoG + max-filtered intensity at
the brightest 0.3 spots per nucleus, and noise is the robust spread of that image inside nuclei.
A ridge model fitted against Nikon ground truth (see SCOPE.md) turns the four signal-to-noise values
into predicted correct calls per nucleus and C accuracy. G/T errors on the Squid are optical and are
not predicted (or fixed) by these numbers.
"""

import json
from pathlib import Path

import numpy as np

from squid_sbs_score import BASES

MODEL = json.loads((Path(__file__).parent / "snr_model.json").read_text())
SAT_LIMIT = 1e-3
SPOT_DENSITY = 0.3


def channel_features(data: np.ndarray, params) -> dict:
    """Signal, noise and saturation per base channel for one (5, I, J) field (DAPI, G, T, A, C)."""
    from lib.sbs.compute_standard_deviation import compute_standard_deviation
    from lib.sbs.find_peaks import find_peaks
    from lib.sbs.max_filter import max_filter
    from lib.shared.log_filter import log_filter

    from squid_sbs_score.call import segment

    nuclei = segment(data[0], params)
    n = int(nuclei.max())
    out = {"n_nuclei": n}
    if n < 100:
        return out
    loged = np.asarray(log_filter(data[None], sigma=1, skip_index=0))
    maxed = np.asarray(max_filter(loged, width=params.max_filter_width, remove_index=0))[0]
    std = compute_standard_deviation(loged[0, 1:], remove_index=None)
    peaks = np.asarray(find_peaks(std, width=params.peak_width))
    inside = nuclei > 0
    ii, jj = np.nonzero((peaks > params.threshold_floor) & inside)
    pk = peaks[ii, jj]
    top = np.argsort(pk)[::-1][: int(SPOT_DENSITY * n)]
    out["spots_ge200_per_nucleus"] = float((pk >= 200).sum() / n)
    for k, b in enumerate(BASES):
        bg = maxed[k][inside][::7].astype(np.float32)
        noise = float(1.4826 * np.median(np.abs(bg - np.median(bg))))
        signal = float(np.percentile(maxed[k, ii[top], jj[top]], 90)) if len(top) else np.nan
        out[f"signal_{b}"], out[f"noise_{b}"] = signal, noise
        out[f"snr_{b}"] = signal / max(noise, 1e-9)
        out[f"sat_{b}"] = float((data[k + 1] >= np.iinfo(data.dtype).max).mean())
    return out


def predict(snr: dict) -> dict:
    """Model predictions from {'G': snr, 'T': ..., 'A': ..., 'C': ...}; clipped to the fitted range."""
    x = np.log([snr[b] for b in BASES])
    x = np.r_[x, x[1] - x[0], x[3] - x[2]]
    out = {}
    for name, t in MODEL["targets"].items():
        out[name] = float(np.clip(np.dot(t["coef"], x) + t["intercept"], t["lo"], t["hi"]))
    return out


def advise(snr: dict, sat: dict) -> list[str]:
    """Plain-language advice from the channel balance; thresholds from the plate 4 truth data."""
    tips = []
    for b in BASES:
        if sat[b] > SAT_LIMIT:
            tips.append(f"{b} is saturated ({sat[b]:.2%} of pixels): lower its exposure or power")
    ca = snr["C"] / snr["A"]
    if ca < 0.9:
        tips.append(
            f"C is weak against A (SNR ratio {ca:.2f}, want about 1): raise C exposure ~{min(1 / ca, 3):.1f}x"
        )
    elif ca > 1.6:
        tips.append(
            f"C is strong against A (SNR ratio {ca:.2f}): C may be over-called, lower C exposure"
        )
    tg = snr["T"] / snr["G"]
    if tg < 0.5:
        tips.append(
            f"T is weak against G (SNR ratio {tg:.2f}): raise T exposure up to ~2x G's; more trades G for T"
        )
    elif tg > 1.0:
        tips.append(
            f"T is as strong as G (SNR ratio {tg:.2f}): G is likely being read as T, lower T exposure"
        )
    if min(snr.values()) < 6:
        weak = min(snr, key=snr.get)
        tips.append(
            f"{weak} has the lowest signal-to-noise ({snr[weak]:.1f}): few of its spots will pass threshold"
        )
    tips.append(
        "G/T confusion (T read as G) is set by the dichroic and T filter, not by these settings"
    )
    return tips
