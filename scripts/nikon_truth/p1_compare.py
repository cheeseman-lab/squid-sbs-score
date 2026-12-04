import pandas as pd, numpy as np, glob
lib=pd.read_csv("truth/zion_lib.tsv",sep="\t").prefix_map.unique(); S=set(lib); L=np.array([list(b) for b in lib])
seg={"squid":{"A1":1658948,"A2":1708825,"A3":1799053},"nikon":{"A1":1288269,"A2":1359063,"A3":1439503}}
rng=np.random.default_rng(0)
def near(A):
    d=np.empty(len(A),int); ix=np.empty(len(A),int)
    for k,a in enumerate(A):
        x=(L!=a).sum(1); d[k]=x.min(); ix[k]=x.argmin()
    return d,ix
for scope in ["nikon","squid"]:
    c=pd.concat([pd.read_parquet(f,columns=["pre_correction_cell_barcode_0"]).assign(w=f[-10:-8]) for f in sorted(glob.glob(f"p1/{scope}/cells_*.parquet"))],ignore_index=True)
    c["pre"]=c.pre_correction_cell_barcode_0.str[:12]; c=c[c.pre.str.len()==12]; c["ex"]=c.pre.isin(S)
    nseg=sum(seg[scope].values())
    print(f"\n{scope}: segmented cells {nseg:,}; cells with a 12-base read {len(c):,} ({len(c)/nseg:.1%})")
    print(f"  exact 12-mer match, no error correction: {c.ex.mean():.1%} of cells with a read; {c.ex.sum()/nseg:.1%} of all segmented cells")
    print("  per well exact:", c.groupby('w').ex.mean().round(3).to_dict())
    A=np.array([list(b) for b in c.pre.sample(6000,random_state=0).values]); d,ix=near(A); ds,_=near(np.array([rng.permutation(a) for a in A]))
    print("  distance to nearest library barcode: "+", ".join(f"<={k}: {100*(d<=k).mean():.1f}% (shuffled {100*(ds<=k).mean():.1f}%)" for k in (0,1,2)))
    m=d==1; mis=A[m]!=L[ix[m]]
    print("  single-mismatch cells: error share by cycle 1-12 %:", (100*mis.mean(0)/mis.mean(0).sum()).round(0).astype(int).tolist())
    tr=pd.crosstab(pd.Series(L[ix[m]][mis],name="library"),pd.Series(A[m][mis],name="called"),normalize="all").mul(100).round(1)
    print("  single-mismatch errors, library (rows) -> called (cols), % of errors:\n    "+tr.to_string().replace("\n","\n    "))
    print(f"  implied mean per-cycle accuracy (exact^(1/12)): {c.ex.mean()**(1/12):.3f}")
