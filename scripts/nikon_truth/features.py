"""Truth-free per-field channel features (signal, noise, ratios) for every field-setting in eval.jobs()."""
import sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd, tifffile
sys.path.insert(0, "truth")
from eval import jobs
OUT = Path("out/features"); OUT.mkdir(parents=True, exist_ok=True)


def run(job):
    tag = f"{job['run']}__{job['setting'].replace('/', '-').replace(' ', '_')}__{job['well']}_{job['fov']}"
    dst = OUT / f"{tag}.json"
    if dst.exists():
        return tag
    try:
        import json
        from squid_sbs_score.call import CallParams, segment
        from lib.shared.log_filter import log_filter
        from lib.sbs.max_filter import max_filter
        from lib.sbs.compute_standard_deviation import compute_standard_deviation
        from lib.sbs.find_peaks import find_peaks
        p = CallParams()
        stem = f"{job['folder']}/{job['well']}_{job['fov']}_0_"
        data = np.array([tifffile.imread(stem + "DAPI.tiff")] + [tifffile.imread(stem + job["chmap"][b] + ".tiff") for b in "GTAC"])
        nuc = segment(data[0], p)
        loged = np.asarray(log_filter(data[None], sigma=1, skip_index=0))
        maxed = np.asarray(max_filter(loged, width=3, remove_index=0))[0].astype(np.float32)
        peaks = np.asarray(find_peaks(compute_standard_deviation(loged[0, 1:], remove_index=None), width=10))
        inn = nuc > 0
        n = int(nuc.max())
        r = dict(run=job["run"], setting=job["setting"], well=job["well"], fov=job["fov"], n_nuclei=n)
        ii, jj = np.nonzero((peaks > 50) & inn)
        pk = peaks[ii, jj]
        order = np.argsort(pk)[::-1]
        raw_bg = [float(np.median(data[k + 1][inn])) for k in range(4)]
        for k, b in enumerate("GTAC"):
            bgv = maxed[k][inn][::7]
            med = np.median(bgv)
            r[f"noise_{b}"] = float(1.4826 * np.median(np.abs(bgv - med)))
            r[f"bg_{b}"] = float(med)
            r[f"rawbg_{b}"] = raw_bg[k]
            r[f"sat_{b}"] = float((data[k + 1] >= 65535).mean())
        for dens in (0.1, 0.3):
            top = order[: int(dens * n)]
            v = maxed[:, ii[top], jj[top]]  # (4, spots)
            arg = v.argmax(0)
            for k, b in enumerate("GTAC"):
                r[f"p90_{b}@{dens}"] = float(np.percentile(v[k], 90))
                own = v[:, arg == k]
                r[f"frac_argmax_{b}@{dens}"] = float((arg == k).mean())
                r[f"own_med_{b}@{dens}"] = float(np.median(own[k])) if own.shape[1] > 20 else np.nan
            r[f"peak_min@{dens}"] = float(pk[top].min()) if len(top) else np.nan
        r["spots_ge200_per_nucleus"] = float((pk >= 200).sum() / max(n, 1))
        json.dump(r, open(dst, "w"))
        return tag
    except Exception as e:
        return tag + " FAILED " + repr(e)[:200]


if __name__ == "__main__":
    js = jobs()
    with Pool(6, maxtasksperchild=4) as pool:
        for k, t in enumerate(pool.imap_unordered(run, js)):
            if "FAILED" in t or k % 20 == 0:
                print(k, t, flush=True)
    print("ALL DONE", flush=True)
