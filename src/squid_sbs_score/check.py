"""Preflight checks on a few fields, to run before committing to an imaging run.

Problems that otherwise surface only after a full run has been segmented and called: nuclei that do
not segment (threshold pulled up by debris, wrong area limits for the objective), saturation,
focus, and too few spots to call at the target read density.
"""

import numpy as np
from scipy import ndimage as ndi

from squid_sbs_score import BASES

# thresholds for warnings; deliberately loose, they are meant to catch broken fields
MIN_NUCLEI = 500
MAX_SAT_FRACTION = 1e-3
MIN_SPOTS_PER_NUCLEUS = 0.5
MAX_THRESHOLD_SHIFT = 3.0


def focus_metric(dapi: np.ndarray) -> float:
    """Variance of the Laplacian of DAPI, normalised by its median; higher is sharper."""
    img = dapi.astype(np.float32)
    return float(ndi.laplace(ndi.gaussian_filter(img, 1)).var() / max(np.median(img), 1.0) ** 2)


def check_field(data: np.ndarray, params, target_reads_per_nucleus: float = 0.5) -> dict:
    """Check one (5, I, J) field in DAPI, G, T, A, C order; returns metrics and warnings."""
    from skimage.filters import threshold_otsu

    from squid_sbs_score.call import detect_spots, nuclei_threshold, saturation, segment

    dapi = data[0]
    thr = nuclei_threshold(dapi)
    raw_thr = float(threshold_otsu(ndi.gaussian_filter(dapi, 2)))
    nuclei = segment(dapi, params)
    n = int(nuclei.max())
    areas = np.bincount(nuclei.ravel())[1:] if n else np.array([0])
    out = {
        "n_nuclei": n,
        "nuclei_threshold": thr,
        "otsu_unclipped": raw_thr,
        "nuclei_area_median": float(np.median(areas)),
        "frac_nuclei_at_area_max": float((areas >= 0.9 * params.nuclei_area_max).mean()),
        "focus": focus_metric(dapi),
        **{f"sat_{c}": float(v) for c, v in zip(["DAPI", *BASES], saturation(data))},
    }
    if n:
        bases, _ = detect_spots(data, nuclei, "X1", 0, params)
        out["spots_per_nucleus"] = bases["read"].nunique() / n
    else:
        out["spots_per_nucleus"] = 0.0
    warn = []
    if n < MIN_NUCLEI:
        warn.append(f"only {n} nuclei")
    if raw_thr > MAX_THRESHOLD_SHIFT * thr:
        warn.append(f"debris pulls unclipped Otsu to {raw_thr:.0f} (clipped {thr:.0f})")
    if out["frac_nuclei_at_area_max"] > 0.2:
        warn.append("many nuclei near the area limit: --nuclei-area too small for this objective?")
    if max(out[f"sat_{b}"] for b in BASES) > MAX_SAT_FRACTION:
        warn.append("base channel saturated")
    if out["spots_per_nucleus"] < max(MIN_SPOTS_PER_NUCLEUS, target_reads_per_nucleus):
        warn.append(f"{out['spots_per_nucleus']:.2f} spots per nucleus, below target density")
    out["warnings"] = warn
    return out
