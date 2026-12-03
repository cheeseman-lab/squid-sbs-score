"""No-ground-truth metrics on single-cycle reads: channel separation, Q, read rate, base mix."""

import numpy as np
import pandas as pd
from sklearn.mixture import GaussianMixture

from squid_sbs_score import BASES, PAIRS

UNIFORM_MIX = {b: 0.25 for b in BASES}


def select_reads(bases: pd.DataFrame, peaks: np.ndarray, n_nuclei: int, reads_per_nucleus: float):
    """Keep the brightest peaks so that reads / nuclei equals `reads_per_nucleus`.

    Exposure changes the peak scale, so a fixed `threshold_peaks` is not comparable between
    settings. Matching the read density is. Returns the kept bases rows and the peak score of the
    dimmest kept read (the equivalent `threshold_peaks`).
    """
    spots = bases.drop_duplicates("read")[["read", "i", "j"]]
    score = peaks[spots["i"].to_numpy(), spots["j"].to_numpy()]
    n_keep = int(round(reads_per_nucleus * n_nuclei))
    if n_keep >= len(spots):
        return bases, float(score.min()) if len(score) else np.nan
    order = np.argsort(score)[::-1][:n_keep]
    keep = spots["read"].to_numpy()[order]
    return bases[bases["read"].isin(keep)], float(score[order[-1]])


def separation(reads: pd.DataFrame, pair: str, max_points: int = 200_000) -> dict:
    """Two-population separation of log2(first/second) for reads called as either base of a pair.

    Fits a two-component Gaussian mixture. `ashman_d` is sqrt(2)*|mu1-mu2|/sqrt(s1^2+s2^2); above
    2 means the two dye populations are cleanly resolved, below ~1.5 means they overlap.
    `overlap` is the mean posterior of the losing component, i.e. the expected miscall rate between
    the two bases if the mixture is right.
    """
    a, b = PAIRS[pair]
    sub = reads[reads["barcode"].isin([a, b])]
    out = {"n": len(sub), "ashman_d": np.nan, "overlap": np.nan, "minor_weight": np.nan}
    if len(sub) < 200:
        return out
    x = np.log2(sub[a].clip(lower=1) / sub[b].clip(lower=1)).to_numpy()
    if len(x) > max_points:
        x = np.random.default_rng(0).choice(x, max_points, replace=False)
    gm = GaussianMixture(2, n_init=3, random_state=0).fit(x[:, None])
    mu, sd = gm.means_.ravel(), np.sqrt(gm.covariances_.ravel())
    post = gm.predict_proba(x[:, None])
    out.update(
        ashman_d=float(np.sqrt(2) * abs(mu[0] - mu[1]) / np.sqrt(sd[0] ** 2 + sd[1] ** 2)),
        overlap=float(post.min(axis=1).mean()),
        minor_weight=float(gm.weights_.min()),
        mu_hi=float(mu.max()),
        mu_lo=float(mu.min()),
    )
    return out


def nucleus_concordance(reads: pd.DataFrame) -> dict:
    """Agreement of base calls between reads in the same nucleus, against chance.

    A CRISPR-library cell carries one barcode, so at one cycle all its spots should read the same
    base. Among nuclei with >= 2 reads, `nucleus_concordance` is the fraction of read pairs with
    the same call, `..._chance` what the base mix alone gives, and `nucleus_kappa` the
    chance-corrected agreement (0 = no better than chance). It does not depend on how the channels
    were built, so it can compare settings or channel transforms that the separation score cannot.
    Inflated by one amplicon detected as two peaks, deflated by cells with several barcodes.
    """
    r = reads[reads["cell"] > 0]
    key = ["fov", "cell"] if "fov" in r.columns else ["cell"]
    counts = r.groupby(key + ["barcode"]).size().rename("k").reset_index()
    per_cell = counts.groupby(key)["k"].agg(n="sum", same=lambda k: float((k * (k - 1)).sum() / 2))
    per_cell = per_cell[per_cell["n"] >= 2]
    pairs = float((per_cell["n"] * (per_cell["n"] - 1) / 2).sum())
    mix = r["barcode"].value_counts(normalize=True)
    chance = float((mix**2).sum()) if len(mix) else np.nan
    conc = float(per_cell["same"].sum() / pairs) if pairs else np.nan
    return {
        "nuclei_multi_read": int(len(per_cell)),
        "nucleus_concordance": conc,
        "nucleus_concordance_chance": chance,
        "nucleus_kappa": (conc - chance) / (1 - chance) if pairs and chance < 1 else np.nan,
    }


def base_mix(reads: pd.DataFrame) -> dict:
    """Fraction of reads called as each base."""
    counts = reads["barcode"].value_counts(normalize=True)
    return {b: float(counts.get(b, 0.0)) for b in BASES}


def summarize(
    reads: pd.DataFrame, n_nuclei: int, expected_mix: dict | None = None, q_cut: float = 0.3
) -> dict:
    """All read-level metrics for one set of called reads."""
    expected_mix = expected_mix or UNIFORM_MIX
    if reads.empty:
        return {"n_reads": 0, "n_nuclei": n_nuclei}
    mix = base_mix(reads)
    out = {
        "n_nuclei": int(n_nuclei),
        "n_reads": int(len(reads)),
        "reads_per_nucleus": len(reads) / max(n_nuclei, 1),
        "frac_nuclei_with_read": reads["cell"].nunique() / max(n_nuclei, 1),
        "q_median": float(reads["Q_0"].median()),
        f"frac_q_gt_{q_cut}": float((reads["Q_0"] > q_cut).mean()),
        "mix_l1_vs_expected": float(sum(abs(mix[b] - expected_mix[b]) for b in BASES)),
    }
    out.update({f"mix_{b}": v for b, v in mix.items()})
    out.update(nucleus_concordance(reads))
    for pair in PAIRS:
        out.update({f"{pair}_{k}": v for k, v in separation(reads, pair).items()})
    out["score"] = float(np.nanmin([out["GT_ashman_d"], out["AC_ashman_d"]]))
    return out
