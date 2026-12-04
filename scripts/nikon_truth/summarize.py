import glob, sys
import numpy as np, pandas as pd
df = pd.concat([pd.read_parquet(f) for f in glob.glob("out/truth/*.parquet")], ignore_index=True)
df.to_parquet("out/truth_all.parquet")
t = df[df.truth.notna()].copy()
t["called"] = t.barcode.notna(); t["ok"] = t.barcode == t.truth
def table(t, by):
    rows = []
    for key, g in t.groupby(by, sort=False):
        c = g[g.called]
        r = dict(zip(by, key if isinstance(key, tuple) else (key,)))
        r.update(fields=g[["run", "fov"]].drop_duplicates().shape[0], truth_nuclei=len(g), call_rate=g.called.mean(), acc=c.ok.mean() if len(c) else np.nan, correct_per_nucleus=g.ok.mean())
        for b in "GTAC":
            cb = c[c.truth == b]; r[f"acc_{b}"] = cb.ok.mean() if len(cb) else np.nan
        mix = c.barcode.value_counts(normalize=True); r["called_mix"] = "/".join(f"{mix.get(b,0):.2f}" for b in "GTAC")
        rows.append(r)
    return pd.DataFrame(rows)
pd.set_option("display.width", 250)
mode = sys.argv[1] if len(sys.argv) > 1 else "thr200"
m = t[t["mode"] == mode]
print(f"=== mode {mode}: unpaired runs pooled by setting (different fields per setting)")
print(table(m[m.run != "70_paired"], ["setting"]).sort_values("correct_per_nucleus", ascending=False).round(3).to_string(index=False))
print(f"\n=== mode {mode}: 70_paired (same cells in every row)")
print(table(m[m.run == "70_paired"], ["setting"]).sort_values("correct_per_nucleus", ascending=False).round(3).to_string(index=False))
