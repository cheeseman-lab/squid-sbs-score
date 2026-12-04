"""Pair Squid nuclei with Nikon nuclei (plate 4): coarse density match of one anchor tile, neighbours
placed from Nikon stage offsets, patch-wise fine shifts -> affine, then mutual nearest neighbours."""
import itertools, json
import numpy as np, pandas as pd
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from skimage.feature import match_template
from skimage.registration import phase_cross_correlation

SQ_UM, NK_UM, NK_N = 0.94, 1.3, 1200
FIELD_UM = 4168 * SQ_UM
_nk = None
STAGE_M = None  # 2x2 signed permutation: Nikon stage delta (x, y) um -> Squid image delta (row, col) um


def positions():
    pos = {i: (p["well"], p["x"], p["y"]) for i, p in enumerate(json.load(open("runs/positions_4x.json")))}
    pos.update({p["fov"]: (p["well"], p["x"], p["y"]) for p in json.load(open("runs/positions_round2.json"))})
    return pos


def nikon():
    global _nk
    if _nk is None:
        _nk = pd.read_parquet("truth/nikon_p4_nuclei.parquet")
    return _nk


def dens(pts_um, size_um, px, sigma, origin=(0.0, 0.0)):
    n = int(np.ceil(size_um / px)) + 1
    q = ((pts_um - np.asarray(origin)) / px).astype(int)
    ok = (q >= 0).all(1) & (q < n).all(1)
    img = np.zeros((n, n), np.float32)
    np.add.at(img, (q[ok, 0], q[ok, 1]), 1)
    return ndi.gaussian_filter(img, sigma)


def fine_affine(P, sq_pts, sq_tree):
    """Refine Nikon points P (already roughly in Squid um) onto Squid nuclei. Returns (affine 3x3, n patches)."""
    A = np.eye(3)
    px, psz = 1.3, 256
    sq_img = dens(sq_pts, FIELD_UM, px, 2.0)
    nP = 0
    for it in range(3):
        Q = (np.c_[P, np.ones(len(P))] @ A.T)[:, :2]
        nk_img = dens(Q, FIELD_UM, px, 2.0)
        lo = np.clip(Q.min(0) / px, 0, None).astype(int)
        hi = np.minimum(Q.max(0) / px, sq_img.shape[0] - 1).astype(int)
        src, dst = [], []
        for r in range(lo[0], hi[0] - psz + 1, psz // 2):
            for c in range(lo[1], hi[1] - psz + 1, psz // 2):
                a, b = sq_img[r:r + psz, c:c + psz], nk_img[r:r + psz, c:c + psz]
                if b.sum() < 40 or a.sum() < 40:
                    continue
                sh, _, _ = phase_cross_correlation(a, b, upsample_factor=4, normalization=None)
                if np.abs(sh).max() > psz / 3:
                    continue
                ctr = np.array([r + psz / 2, c + psz / 2]) * px
                src.append(ctr); dst.append(ctr + sh * px)
        nP = len(src)
        if nP < 4:
            return None, nP
        src, dst = np.array(src), np.array(dst)
        X = np.c_[src, np.ones(len(src))]
        keep = np.ones(len(src), bool)
        for _ in range(3):
            C, *_ = np.linalg.lstsq(X[keep], dst[keep], rcond=None)
            res = np.linalg.norm(X @ C - dst, axis=1)
            keep = res < max(2.0, 2.5 * np.median(res[keep]))
            if keep.sum() < 4:
                return None, nP
        A = np.vstack([C.T, [0, 0, 1]]) @ A
    for tol in (5, 4):  # ICP polish
        Q = (np.c_[P, np.ones(len(P))] @ A.T)[:, :2]
        d, idx = sq_tree.query(Q)
        ok = d < tol
        if ok.sum() < 50:
            break
        C, *_ = np.linalg.lstsq(np.c_[Q[ok], np.ones(ok.sum())], sq_tree.data[idx[ok]], rcond=None)
        A = np.vstack([C.T, [0, 0, 1]]) @ A
    return A, nP


def pair_tile(g, origin_um, sq_pts, sq_tree):
    P = np.c_[g.i.to_numpy(), g.j.to_numpy()] * NK_UM + origin_um
    if ((P > 150).all(1) & (P < FIELD_UM - 150).all(1)).sum() < 150:
        return None
    A, nP = fine_affine(P, sq_pts, sq_tree)
    if A is None:
        return None
    Q = (np.c_[P, np.ones(len(P))] @ A.T)[:, :2]
    inside = (Q > 0).all(1) & (Q < FIELD_UM).all(1)
    d, idx = sq_tree.query(Q)
    back = cKDTree(Q).query(sq_tree.data[idx])[1]
    mutual = (back == np.arange(len(Q))) & (d < 3.5)
    frac = mutual.sum() / max(inside.sum(), 1)
    return dict(frac=frac, n_inside=int(inside.sum()), origin=(A @ np.r_[origin_um, 1])[:2] if False else origin_um + A[:2, 2],
                rot_deg=float(np.degrees(np.arctan2(A[1, 0], A[0, 0]))),
                pairs=pd.DataFrame({"sq": idx[mutual], "nk": g.index.to_numpy()[mutual], "d_um": d[mutual], "tile": int(g.tile.iloc[0])}))


def register_field(sq_i, sq_j, well, x_mm, y_mm, verbose=False):
    global STAGE_M
    nk = nikon()
    nkw = nk[nk.well == well]
    sq_pts = np.c_[sq_i, sq_j] * SQ_UM
    sq_tree = cKDTree(sq_pts)
    cx, cy = 55650 - x_mm * 1000, y_mm * 1000 - 42700
    tiles = nkw.drop_duplicates("tile").set_index("tile")[["tx", "ty"]]
    tiles["dist"] = np.hypot(tiles.tx + 780 - cx, tiles.ty + 780 - cy)
    cand = tiles.sort_values("dist").head(25)
    sq_c = dens(sq_pts, FIELD_UM, 5.2, 2.0)
    best = None
    for tile in cand.index:
        g = nkw[nkw.tile == tile]
        if len(g) < 500:
            continue
        cc = match_template(sq_c, dens(np.c_[g.i, g.j] * NK_UM, NK_N * NK_UM, 5.2, 2.0))
        a, b = np.unravel_index(cc.argmax(), cc.shape)
        if best is None or cc.max() > best[0]:
            best = (float(cc.max()), tile, a * 5.2, b * 5.2)
        if best[0] > 0.5:
            break
    if best is None or best[0] < 0.35:
        if verbose: print("no anchor", best)
        return pd.DataFrame(columns=["sq", "nk", "d_um", "tile"]), None
    score, anchor, a_um, b_um = best
    res = pair_tile(nkw[nkw.tile == anchor], np.array([a_um, b_um]), sq_pts, sq_tree)
    if res is None or res["frac"] < 0.5:
        if verbose: print("anchor failed fine registration", anchor, None if res is None else res["frac"])
        return pd.DataFrame(columns=["sq", "nk", "d_um", "tile"]), None
    if verbose: print(f"anchor tile {anchor}: coarse {score:.2f}, paired {len(res['pairs'])} ({res['frac']:.0%}), rot {res['rot_deg']:.2f} deg, median d {res['pairs'].d_um.median():.2f} um")
    a0 = res["origin"]
    out = [res["pairs"]]
    near = tiles[(abs(tiles.tx - tiles.tx[anchor]) < 4500) & (abs(tiles.ty - tiles.ty[anchor]) < 4500)].drop(anchor)
    hyps = [STAGE_M] if STAGE_M is not None else [np.array(m) for m in
            [[[s1, 0], [0, s2]] for s1, s2 in itertools.product((1, -1), repeat=2)] + [[[0, s1], [s2, 0]] for s1, s2 in itertools.product((1, -1), repeat=2)]]
    scored = []
    for M in hyps:
        got = []
        for tile, t in near.iterrows():
            org = a0 + M @ np.array([t.tx - tiles.tx[anchor], t.ty - tiles.ty[anchor]])
            if (org > FIELD_UM - 200).any() or (org + NK_N * NK_UM < 200).any():
                continue
            r = pair_tile(nkw[nkw.tile == tile], org, sq_pts, sq_tree)
            if r is not None and r["frac"] > 0.5:
                got.append(r["pairs"])
        scored.append((sum(len(p) for p in got), M, got))
    n, M, got = max(scored, key=lambda s: s[0])
    if STAGE_M is None and n > 500:
        STAGE_M = M
        if verbose: print("stage matrix chosen", M.tolist(), "pairs per hypothesis", [s[0] for s in scored])
    out += got
    pairs = pd.concat(out, ignore_index=True).sort_values("d_um").drop_duplicates("sq").drop_duplicates("nk")
    return pairs, anchor
