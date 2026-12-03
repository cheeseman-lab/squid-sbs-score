"""Single-cycle brieflow SBS spot detection and base calling for one Squid field."""
# ruff: noqa: I001

from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy import ndimage as ndi
from skimage.filters import threshold_otsu
from skimage.measure import regionprops

import squid_sbs_score  # noqa: F401  (puts the brieflow workflow on sys.path)
from squid_sbs_score import BASES

import lib.shared.segment_watershed as _sw  # noqa: E402
from lib.sbs.call_reads import call_reads  # noqa: E402
from lib.sbs.compute_standard_deviation import compute_standard_deviation  # noqa: E402
from lib.sbs.extract_bases import extract_bases  # noqa: E402
from lib.sbs.find_peaks import find_peaks  # noqa: E402
from lib.sbs.max_filter import max_filter  # noqa: E402
from lib.shared.log_filter import log_filter  # noqa: E402

if not hasattr(_sw, "regionprops"):
    _sw.regionprops = regionprops


@dataclass
class CallParams:
    """Brieflow SBS parameters; defaults are the ones used for the Squid 4x Zion analysis."""

    peak_width: int = 10
    max_filter_width: int = 3
    threshold_floor: float = 50
    method: str = "percentile"
    nuclei_area_min: int = 20
    nuclei_area_max: int = 700
    position_correct: bool = False


def correct_position(bases: pd.DataFrame, field_px: int = 4168) -> pd.DataFrame:
    """Divide out the drift of each pair's channel ratio across the field (brieflow #356).

    The multi-band dichroic's edges shift with angle across the field, so log2(T/G) and log2(C/A)
    of the same dye drift with position. For each pair, fit log2(second/first) at every spot as a
    quadratic in (i, j), and scale the second channel so that the fitted trend is flat at its
    median. Both dyes of a pair drift the same way, so the fit is on all spots, with one round of
    outlier rejection. Returns a corrected copy; call_reads is unchanged.
    """
    from squid_sbs_score import PAIRS

    out = bases.copy()
    wide = out.pivot_table(index="read", columns="channel", values="intensity")
    pos = out.drop_duplicates("read").set_index("read").loc[wide.index, ["i", "j"]] / field_px
    y, x = pos["i"].to_numpy() - 0.5, pos["j"].to_numpy() - 0.5
    design = np.column_stack([np.ones_like(x), x, y, x * x, y * y, x * y])
    for a, b in PAIRS.values():
        r = np.log2(wide[b].clip(lower=1).to_numpy() / wide[a].clip(lower=1).to_numpy())
        keep = np.isfinite(r)
        for _ in range(2):
            coef, *_ = np.linalg.lstsq(design[keep], r[keep], rcond=None)
            resid = r - design @ coef
            mad = np.median(np.abs(resid[keep] - np.median(resid[keep]))) + 1e-9
            keep = np.isfinite(r) & (np.abs(resid) < 3 * 1.4826 * mad)
        trend = design @ coef
        scale = pd.Series(2.0 ** -(trend - np.median(trend)), index=wide.index)
        rows = out["channel"] == b
        out.loc[rows, "intensity"] = out.loc[rows, "intensity"] * out.loc[rows, "read"].map(scale)
    return out


def nuclei_threshold(dapi: np.ndarray) -> float:
    """Otsu threshold on smoothed DAPI, clipped at its 99.9th percentile.

    Without the clip, a few hundred saturated debris pixels pull Otsu far above the nuclei (seen on
    the Squid: threshold 24,501 and 1 nucleus, against ~2,700 and ~23,000 on a clean field).
    """
    smooth = ndi.gaussian_filter(dapi, 2)
    return float(threshold_otsu(np.clip(smooth, None, np.percentile(smooth, 99.9))))


def segment(dapi: np.ndarray, params: CallParams) -> np.ndarray:
    """Brieflow watershed nuclei on DAPI (fast stand-in for cellpose, which takes ~1 h per tile)."""
    threshold = nuclei_threshold(dapi)
    return _sw.segment_nuclei(
        dapi, threshold=threshold, area_min=params.nuclei_area_min, area_max=params.nuclei_area_max
    )


def saturation(data: np.ndarray) -> np.ndarray:
    """Fraction of saturated pixels per channel."""
    return (data >= np.iinfo(data.dtype).max).mean(axis=(1, 2))


def detect_spots(data: np.ndarray, nuclei: np.ndarray, well: str, fov: int, params: CallParams):
    """Run log_filter, std, find_peaks, max_filter, extract_bases on one (CHANNEL, I, J) field.

    Returns the long brieflow bases table for every peak above `params.threshold_floor` that lies
    in a nucleus, plus the peaks image.
    """
    loged = log_filter(data[None], sigma=1, skip_index=0)
    # one cycle: brieflow takes the std across the base channels when given (CHANNEL, I, J)
    std = compute_standard_deviation(np.asarray(loged)[0, 1:], remove_index=None)
    peaks = find_peaks(std, width=params.peak_width)
    maxed = max_filter(loged, width=params.max_filter_width, remove_index=0)
    bases = extract_bases(
        peaks,
        maxed,
        nuclei,
        params.threshold_floor,
        wildcards={"well": well, "tile": fov},
        bases=BASES,
    )
    return bases, np.asarray(peaks)


def call(bases: pd.DataFrame, peaks: np.ndarray, params: CallParams) -> pd.DataFrame:
    """Run brieflow call_reads on a bases table; adds spot intensities as columns G, T, A, C."""
    if bases.empty:
        return pd.DataFrame()
    if params.position_correct:
        bases = correct_position(bases)
    try:
        reads = call_reads(bases, peaks_data=peaks, method=params.method)
    except np.linalg.LinAlgError:
        # brieflow's percentile transform inverts a per-base matrix; with too few spots of one base
        # (e.g. a high fixed threshold) it is singular: treat as no calls, not a failed run.
        return pd.DataFrame()
    wide = bases.pivot_table(index="read", columns="channel", values="intensity")
    return reads.merge(wide, left_on="read", right_index=True)


def spot_saturation(data: np.ndarray, reads: pd.DataFrame, radius: int = 2) -> float:
    """Fraction of called spots with a saturated raw pixel within `radius` px in a base channel."""
    if reads.empty:
        return 0.0
    sat = (data[1:] >= np.iinfo(data.dtype).max).any(axis=0)
    sat = ndi.maximum_filter(sat, size=2 * radius + 1)
    return float(sat[reads["i"].to_numpy(), reads["j"].to_numpy()].mean())
