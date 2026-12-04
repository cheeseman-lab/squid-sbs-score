"""Plate 4 Nikon nuclei in stage coordinates, with the true cycle-15 base where the cell maps cleanly."""
import glob, itertools, sys
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
N = "nikon_p4"
lib = pd.read_csv("truth/zion_lib.tsv", sep="\t")
lib_recomb = dict(zip(lib.prefix_map, lib.prefix_recomb))
rows = []
for well in ["A1", "A2", "A3", "B1", "B2", "B3"]:
    r, c = well[0], well[1]
    meta = pd.read_parquet(f"{N}/metadata/{r}/{c}/combined_metadata.parquet")
    meta = meta[meta.cycle == 1].set_index("tile")
    for d in glob.glob(f"{N}/parquets/{r}/{c}/*/sbs_info.parquet"):
        tile = int(d.split("/")[-2])
        info = pd.read_parquet(d, columns=["cell", "i", "j", "area"])
        try:
            cells = pd.read_parquet(d.replace("sbs_info", "cells"), columns=["cell", "cell_barcode_0", "cell_barcode_1", "no_recomb_0", "prefix_recomb", "gene_symbol_0", "Q_14_0"])
        except Exception:
            cells = pd.DataFrame(columns=["cell"])
        info = info.merge(cells, on="cell", how="left")
        info["well"], info["tile"] = well, tile
        info["tx"], info["ty"] = meta.x_pos[tile], meta.y_pos[tile]
        rows.append(info)
df = pd.concat(rows, ignore_index=True)
lr = df.cell_barcode_0.map(lib_recomb)
clean = df.gene_symbol_0.notna() & df.cell_barcode_1.isna() & (df.no_recomb_0 == True) & lr.notna() & (lr == df.prefix_recomb)
df["truth15"] = np.where(clean, lr.str[2], None)
print("nuclei", len(df), "with clean truth", clean.sum(), "truth mix", df.truth15.value_counts(normalize=True).round(3).to_dict())
print("tile px extent i", df.i.max().round(0), "j", df.j.max().round(0))
# find how (i, j) px map to stage (x, y): the orientation where neighbouring tiles' overlap nuclei coincide
sub = df[df.well == "A1"]
best = None
for swap in (False, True):
    for si, sj in itertools.product((1, -1), (1, -1)):
        a, b = (sub.j, sub.i) if not swap else (sub.i, sub.j)
        X = np.c_[sub.tx + si * 1.3 * a, sub.ty + sj * 1.3 * b]
        d, _ = cKDTree(X).query(X, k=2)
        near = (d[:, 1] < 4).mean()
        print(f"x uses {'i' if swap else 'j'} sign {si:+d}, y uses {'j' if swap else 'i'} sign {sj:+d}: frac nuclei with a duplicate within 4 um {near:.3f}")
        if best is None or near > best[0]: best = (near, swap, si, sj)
_, swap, si, sj = best
a, b = (df.j, df.i) if not swap else (df.i, df.j)
df["sx"], df["sy"] = df.tx + si * 1.3 * a, df.ty + sj * 1.3 * b
df.to_parquet("truth/nikon_p4_nuclei.parquet")
print("chosen", best)
for w, g in df.groupby("well"): print(w, len(g), "x", g.sx.min().round(0), g.sx.max().round(0), "y", g.sy.min().round(0), g.sy.max().round(0))
