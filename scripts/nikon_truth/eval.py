"""Per-nucleus accuracy of Squid brieflow calls against the Nikon cycle-15 truth, for every field and setting."""
import glob, os, sys, traceback
from multiprocessing import Pool
from pathlib import Path
import numpy as np, pandas as pd, tifffile

M = "/home/cephla/Documents/matteo_opt"
STD = {"G": "MiSeq_G", "T": "MiSeq_T", "A": "MiSeq_A", "C": "MiSeq_C"}
OUT = Path("out/truth"); OUT.mkdir(parents=True, exist_ok=True)


def jobs():
    js = []
    def add(run, setting, folder, chmap=STD):
        for f in sorted(glob.glob(f"{folder}/*_0_DAPI.tiff")):
            well, fov = os.path.basename(f).split("_")[:2]
            js.append(dict(run=run, setting=setting, folder=folder, well=well, fov=int(fov), chmap=chmap))
    for b, s in [("R1", "300/300/100/100"), ("R2", "300/300/100/100"), ("R3", "300/300/100/100"), ("S1", "600/600/300/300"), ("S2", "1200/1200/600/600"),
                 ("S3", "300/300/300/300"), ("S4", "600/600/100/100"), ("S5", "1200/1200/300/300"), ("S6", "900/900/600/600")]:
        add("20_grid", s, f"{M}/20_exposure_grid/{b}/0")
    for b, s in [("C_R", "300/300/100/100"), ("C_S4", "600/600/100/100"), ("C_G800", "800/800/100/100"), ("C_S4lowA", "600/600/100/100 638@60%")]:
        add("30_confirm", s, f"{M}/30_confirm/{b}/0")
    for b, s in [("R", "300/300/100/100"), ("T600", "300/600/100/100"), ("T1200", "300/1200/100/100"), ("T2000", "300/2000/100/100"),
                 ("C300", "300/300/100/300"), ("C600", "300/300/100/600"), ("T1200C300", "300/1200/100/300")]:
        add("50_perchannel", s, f"{M}/50_perchannel/{b}/0")
    for b, s in [("R", "300/300/100/100"), ("TC", "300/600/100/300"), ("T450C", "300/450/100/300"), ("T800C", "300/800/100/300")]:
        add("60_combo", s, f"{M}/60_combo/{b}/0")
    add("40_unmix", "300/300/100/100", f"{M}/40_unmix/0")
    P = f"{M}/70_paired/0"
    for s, m in [("300/300/100/100", dict(G="G300a", T="T300a", A="A100a", C="C100a")), ("300/300/100/100 (repeat, last)", dict(G="G300b", T="T300b", A="A100b", C="C100b")),
                 ("300/600/100/100", dict(G="G300a", T="T600", A="A100a", C="C100a")), ("300/300/100/300", dict(G="G300a", T="T300a", A="A100a", C="C300")),
                 ("300/600/100/300", dict(G="G300a", T="T600", A="A100a", C="C300")), ("300/600/100/400", dict(G="G300a", T="T600", A="A100a", C="C400")),
                 ("300/600/100/500", dict(G="G300a", T="T600", A="A100a", C="C500")), ("300/300/100/400", dict(G="G300a", T="T300a", A="A100a", C="C400")),
                 ("300/300/100/500", dict(G="G300a", T="T300a", A="A100a", C="C500"))]:
        add("70_paired", s, P, m)
    return js


def run(job):
    tag = f"{job['run']}__{job['setting'].replace('/', '-').replace(' ', '_')}__{job['well']}_{job['fov']}"
    dst = OUT / f"{tag}.parquet"
    if dst.exists():
        return tag, "cached"
    try:
        sys.path.insert(0, "truth")
        import register as R
        from skimage.measure import regionprops_table
        from squid_sbs_score.call import CallParams, segment, detect_spots, call
        from squid_sbs_score.score import select_reads
        p = CallParams()
        stem = f"{job['folder']}/{job['well']}_{job['fov']}_0_"
        data = np.array([tifffile.imread(stem + "DAPI.tiff")] + [tifffile.imread(stem + job["chmap"][b] + ".tiff") for b in "GTAC"])
        nuc = segment(data[0], p)
        rp = regionprops_table(nuc, properties=("label", "centroid"))
        well, x, y = R.positions()[job["fov"]]
        pairs, anchor = R.register_field(rp["centroid-0"], rp["centroid-1"], well, x, y)
        nk = R.nikon()
        pairs["label"] = rp["label"][pairs.sq.to_numpy()]
        pairs["truth"] = nk.truth15.loc[pairs.nk].to_numpy()
        pairs["nk_call15"] = nk.prefix_recomb.loc[pairs.nk].str[2].to_numpy()
        pairs["nk_q15"] = nk.Q_14_0.loc[pairs.nk].to_numpy()
        n_nuc = int(nuc.max())
        bases, peaks = detect_spots(data, nuc, job["well"], job["fov"], p)
        sp = bases.drop_duplicates("read")[["read", "i", "j"]]
        pk = pd.Series(peaks[sp.i.to_numpy(), sp.j.to_numpy()], index=sp.read.to_numpy())
        rows = []
        modes = [("thr100", 100.0), ("thr200", 200.0), ("thr400", 400.0), ("dens0.5", None)]
        for mode, thr in modes:
            if thr is None:
                sel, used = select_reads(bases, peaks, n_nuc, 0.5)
            else:
                sel, used = bases[bases.read.isin(pk.index[pk >= thr])], thr
            reads = call(sel, peaks, p)
            if reads.empty:
                continue
            reads = reads[reads.cell > 0].sort_values("peak", ascending=False).drop_duplicates("cell")
            m = pairs.merge(reads[["cell", "barcode", "peak", "Q_0", "G", "T", "A", "C", "i", "j"]], left_on="label", right_on="cell", how="left")
            m["mode"], m["thr_used"] = mode, used
            rows.append(m)
        df = pd.concat(rows, ignore_index=True)
        for k in ("run", "setting", "well", "fov"):
            df[k] = job[k]
        df["n_nuclei"], df["n_paired"] = n_nuc, len(pairs)
        df.drop(columns=["cell"]).to_parquet(dst)
        return tag, f"nuclei {n_nuc} paired {len(pairs)} truth {pairs.truth.notna().sum()}"
    except Exception as e:
        return tag, "FAILED " + repr(e)[:200] + traceback.format_exc()[-300:]


if __name__ == "__main__":
    js = jobs()
    print(len(js), "jobs", flush=True)
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 6, maxtasksperchild=4) as pool:
        for tag, msg in pool.imap_unordered(run, js):
            print(tag, "|", msg, flush=True)
