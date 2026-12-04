"""Command line: score one acquisition, or tabulate several scored acquisitions."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from squid_sbs_score import BASES, PAIRS
from squid_sbs_score.io import list_fields, load_field, pick_fields

SAT_LIMIT = 0.001
MIX_L1_LIMIT = 0.30


def run_field(job: tuple) -> dict:
    """Detect spots on one field and return its bases table, peak scores and nuclei count."""
    from squid_sbs_score.call import detect_spots, saturation, segment

    acq, well, fov, crop, params = job
    data = load_field(acq, well, fov, crop)
    nuclei = segment(data[0], params)
    bases, peaks = detect_spots(data, nuclei, well, fov, params)
    spots = bases.drop_duplicates("read")[["read", "i", "j"]].copy()
    spots["peak"] = peaks[spots["i"].to_numpy(), spots["j"].to_numpy()]
    return {
        "well": well,
        "fov": fov,
        "n_nuclei": int(nuclei.max()),
        "bases": bases,
        "peaks_at_spots": spots,
        "peaks": peaks,
        "data_sat": saturation(data),
        "data": data,
    }


def score_field(res: dict, params, reads_per_nucleus: float | None, threshold: float | None, mix):
    """Call reads on one field at a matched read density or a fixed threshold, then summarize."""
    from squid_sbs_score.call import call, spot_saturation
    from squid_sbs_score.score import select_reads, summarize

    bases = res["bases"]
    if threshold is not None:
        keep = res["peaks_at_spots"].query("peak >= @threshold")["read"]
        bases, used = bases[bases["read"].isin(keep)], threshold
    else:
        bases, used = select_reads(bases, res["peaks"], res["n_nuclei"], reads_per_nucleus)
    reads = call(bases, res["peaks"], params)
    row = {"well": res["well"], "fov": res["fov"], "threshold_peaks": used}
    row.update(summarize(reads, res["n_nuclei"], mix))
    row["spot_saturated"] = spot_saturation(res["data"], reads)
    row.update({f"sat_{c}": float(v) for c, v in zip(["DAPI", *BASES], res["data_sat"])})
    if not reads.empty:
        reads = reads.assign(fov=res["fov"])
    return row, reads


def plot_ratios(reads: pd.DataFrame, path: Path, title: str) -> None:
    """Histograms of log2(G/T) and log2(A/C) for reads called as either base of the pair."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(9, 3.2))
    for ax, (pair, (a, b)) in zip(axes, PAIRS.items()):
        sub = reads[reads["barcode"].isin([a, b])]
        x = np.log2(sub[a].clip(lower=1) / sub[b].clip(lower=1))
        for base in (a, b):
            ax.hist(
                x[sub["barcode"] == base],
                bins=120,
                range=(-8, 8),
                alpha=0.6,
                label=f"called {base}",
            )
        ax.set_xlabel(f"log2({a}/{b}) at spot")
        ax.set_ylabel("reads")
        ax.legend(frameon=False)
    fig.suptitle(title, fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def cmd_score(args: argparse.Namespace) -> None:
    """Score one acquisition and write score.json, fields.tsv, reads.parquet and ratios.png."""
    from squid_sbs_score.call import CallParams
    from squid_sbs_score.score import summarize

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    params = CallParams(
        peak_width=args.peak_width,
        method=args.method,
        nuclei_area_min=args.nuclei_area[0],
        nuclei_area_max=args.nuclei_area[1],
        position_correct=args.position_correct,
    )
    mix = dict(zip(BASES, args.expected_mix)) if args.expected_mix else None
    fields = pick_fields(list_fields(args.acq, args.wells), args.fields)
    if not fields:
        raise SystemExit(f"no complete fields found under {args.acq}")
    jobs = [(args.acq, w, f, args.crop, params) for w, f in fields]
    if args.jobs > 1:
        with ProcessPoolExecutor(args.jobs) as pool:
            results = list(pool.map(run_field, jobs))
    else:
        results = [run_field(j) for j in jobs]

    skipped = [(r["well"], r["fov"]) for r in results if r["n_nuclei"] < args.min_nuclei]
    results = [r for r in results if r["n_nuclei"] >= args.min_nuclei]
    if not results:
        raise SystemExit(f"every field has fewer than {args.min_nuclei} nuclei")
    rows, all_reads = [], []
    for res in results:
        row, reads = score_field(res, params, args.reads_per_nucleus, args.threshold_peaks, mix)
        rows.append(row)
        all_reads.append(reads)
    per_field = pd.DataFrame(rows)
    reads = pd.concat([r for r in all_reads if len(r)], ignore_index=True)
    n_nuclei = int(per_field["n_nuclei"].sum())

    pooled = summarize(reads, n_nuclei, mix)
    pooled["frac_nuclei_with_read"] = float(
        reads.groupby("fov")["cell"].nunique().sum() / max(n_nuclei, 1)
    )
    sweep = []
    for t in args.sweep:
        t_rows = [score_field(res, params, None, t, mix)[0] for res in results]
        t_df = pd.DataFrame(t_rows)
        sweep.append(
            {
                "threshold_peaks": t,
                "reads_per_nucleus": float(t_df["n_reads"].sum() / max(n_nuclei, 1)),
                "frac_nuclei_with_read": float(
                    (t_df["frac_nuclei_with_read"] * t_df["n_nuclei"]).sum() / max(n_nuclei, 1)
                ),
                "GT_ashman_d": float(t_df["GT_ashman_d"].median()),
                "AC_ashman_d": float(t_df["AC_ashman_d"].median()),
                "q_median": float(t_df["q_median"].median()),
            }
        )

    density = []
    for d in args.density_sweep:
        d_rows, d_reads = zip(*[score_field(res, params, d, None, mix) for res in results])
        d_reads = pd.concat([r for r in d_reads if len(r)], ignore_index=True)
        d_pooled = summarize(d_reads, n_nuclei, mix) if len(d_reads) else {}
        density.append(
            {
                "reads_per_nucleus": d,
                "threshold_peaks_median": float(pd.DataFrame(d_rows)["threshold_peaks"].median()),
                **{
                    k: d_pooled.get(k, np.nan)
                    for k in ("score", "GT_ashman_d", "AC_ashman_d", "GT_n", "AC_n", "q_median")
                },
                **{f"mix_{b}": d_pooled.get(f"mix_{b}", np.nan) for b in BASES},
            }
        )

    sat = {c: float(per_field[f"sat_{c}"].max()) for c in ["DAPI", *BASES]}
    flags = []
    if max(sat[b] for b in BASES) > SAT_LIMIT or per_field["spot_saturated"].max() > 0.01:
        flags.append("saturated")
    if pooled["mix_l1_vs_expected"] > MIX_L1_LIMIT:
        flags.append("base_mix_skewed")
    if args.threshold_peaks is None and pooled["reads_per_nucleus"] < 0.9 * args.reads_per_nucleus:
        flags.append("too_few_spots_for_target_density")
    result = {
        "acq": str(args.acq),
        "n_fields": len(results),
        "skipped_fields_few_nuclei": skipped,
        "mode": "fixed_threshold" if args.threshold_peaks is not None else "matched_density",
        "reads_per_nucleus_target": args.reads_per_nucleus,
        "threshold_peaks_median": float(per_field["threshold_peaks"].median()),
        "score": pooled["score"],
        "score_field_median": float(per_field["score"].median()),
        "score_field_min": float(per_field["score"].min()),
        "flags": flags,
        "pooled": pooled,
        "max_saturated_pixel_fraction": sat,
        "max_spot_saturated": float(per_field["spot_saturated"].max()),
        "threshold_sweep": sweep,
        "density_sweep": density,
        "params": vars(params),
    }
    (out / "score.json").write_text(json.dumps(result, indent=2))
    per_field.to_csv(out / "fields.tsv", sep="\t", index=False)
    reads.to_parquet(out / "reads.parquet")
    plot_ratios(reads, out / "ratios.png", f"{Path(args.acq).name}  score {pooled['score']:.2f}")
    print(json.dumps({k: result[k] for k in ("score", "score_field_median", "flags")}))
    print(
        per_field[
            [
                "well",
                "fov",
                "n_nuclei",
                "threshold_peaks",
                "frac_nuclei_with_read",
                "GT_ashman_d",
                "AC_ashman_d",
                "q_median",
                "mix_G",
                "mix_T",
                "mix_A",
                "mix_C",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )


def cmd_compare(args: argparse.Namespace) -> None:
    """Print one row per scored acquisition, best score first."""
    rows = []
    for d in args.dirs:
        r = json.loads((Path(d) / "score.json").read_text())
        p = r["pooled"]
        rows.append(
            {
                "run": Path(d).name,
                "score": r["score"],
                "GT_d": p["GT_ashman_d"],
                "AC_d": p["AC_ashman_d"],
                "GT_overlap": p["GT_overlap"],
                "AC_overlap": p["AC_overlap"],
                "q_median": p["q_median"],
                "nuclei_with_read": p["frac_nuclei_with_read"],
                "kappa": p.get("nucleus_kappa", np.nan),
                "thr": r["threshold_peaks_median"],
                **{
                    f"{pair}_d@{d['reads_per_nucleus']:g}": d[f"{pair}_ashman_d"]
                    for d in r.get("density_sweep", [])
                    if d["reads_per_nucleus"] == args.bright_density
                    for pair in ("GT", "AC")
                },
                **{b: p[f"mix_{b}"] for b in BASES},
                "flags": ",".join(r["flags"]),
            }
        )
    print(pd.DataFrame(rows).sort_values("score", ascending=False).round(3).to_string(index=False))


def _check_field(job: tuple) -> dict:
    from squid_sbs_score.check import check_field

    acq, well, fov, crop, params, target = job
    return {
        "well": well,
        "fov": fov,
        **check_field(load_field(acq, well, fov, crop), params, target),
    }


def cmd_check(args: argparse.Namespace) -> None:
    """Preflight: segmentation, saturation, focus and spot density on a few fields."""
    from squid_sbs_score.call import CallParams

    params = CallParams(nuclei_area_min=args.nuclei_area[0], nuclei_area_max=args.nuclei_area[1])
    fields = pick_fields(list_fields(args.acq, args.wells), args.fields)
    if not fields:
        raise SystemExit(f"no complete fields found under {args.acq}")
    jobs = [(args.acq, w, f, args.crop, params, args.reads_per_nucleus) for w, f in fields]
    if args.jobs > 1:
        with ProcessPoolExecutor(args.jobs) as pool:
            rows = list(pool.map(_check_field, jobs))
    else:
        rows = [_check_field(j) for j in jobs]
    df = pd.DataFrame(rows)
    cols = ["well", "fov", "n_nuclei", "nuclei_threshold", "otsu_unclipped", "nuclei_area_median"]
    cols += ["focus", "spots_per_nucleus", *[f"sat_{b}" for b in BASES]]
    print(df[cols].round(4).to_string(index=False))
    bad = df[df["warnings"].str.len() > 0]
    for _, r in bad.iterrows():
        print(f"WARN {r['well']}_{r['fov']}: " + "; ".join(r["warnings"]))
    if args.out:
        Path(args.out).mkdir(parents=True, exist_ok=True)
        df.to_json(Path(args.out) / "check.json", orient="records", indent=2)
    print(f"{len(df) - len(bad)}/{len(df)} fields pass")


def _snr_field(job: tuple) -> dict:
    from squid_sbs_score.snr import channel_features

    acq, well, fov, crop, params = job
    return {"well": well, "fov": fov, **channel_features(load_field(acq, well, fov, crop), params)}


def cmd_optimize(args: argparse.Namespace) -> None:
    """Rank one or more acquisitions of one cycle by channel signal-to-noise; advise on exposures."""
    from squid_sbs_score.call import CallParams
    from squid_sbs_score.snr import MODEL, advise, predict

    params = CallParams(nuclei_area_min=args.nuclei_area[0], nuclei_area_max=args.nuclei_area[1])
    rows, tips = [], {}
    for acq in args.acq:
        fields = pick_fields(list_fields(acq, args.wells), args.fields)
        if not fields:
            raise SystemExit(f"no complete fields found under {acq}")
        jobs = [(acq, w, f, args.crop, params) for w, f in fields]
        if args.jobs > 1:
            with ProcessPoolExecutor(args.jobs) as pool:
                per_field = pd.DataFrame(list(pool.map(_snr_field, jobs)))
        else:
            per_field = pd.DataFrame([_snr_field(j) for j in jobs])
        per_field = (
            per_field.dropna(subset=["snr_G"]) if "snr_G" in per_field else per_field.iloc[:0]
        )
        if per_field.empty:
            raise SystemExit(f"no field under {acq} had enough nuclei")
        snr = {b: float(per_field[f"snr_{b}"].median()) for b in BASES}
        sat = {b: float(per_field[f"sat_{b}"].max()) for b in BASES}
        pred = predict(snr)
        name = Path(acq).name if Path(acq).name != "0" else Path(acq).parent.name
        rows.append(
            {
                "acquisition": name,
                "fields": len(per_field),
                **{f"snr_{b}": snr[b] for b in BASES},
                "pred_correct_per_nucleus": pred["correct"],
                "pred_C_accuracy": pred["acc_C"],
                "pred_nuclei_called": pred["call_rate"],
                "saturated": any(v > 1e-3 for v in sat.values()),
            }
        )
        tips[name] = advise(snr, sat)
    table = pd.DataFrame(rows).sort_values(
        ["saturated", "pred_correct_per_nucleus"], ascending=[True, False]
    )
    print(table.round(3).to_string(index=False))
    for name in table["acquisition"]:
        print(f"\n{name}:")
        for tip in tips[name]:
            print(f"  - {tip}")
    best = table.iloc[0]
    print(f"\nBest: {best['acquisition']}" + (" (but saturated)" if best["saturated"] else ""))
    print(
        f"Model fitted on: {MODEL['fitted_on']}. Predictions are relative; confirm on a new chemistry."
    )
    if args.out:
        Path(args.out).mkdir(parents=True, exist_ok=True)
        (Path(args.out) / "optimize.json").write_text(
            json.dumps({"table": table.to_dict("records"), "advice": tips}, indent=2)
        )


def _pair_field(job: tuple):
    from squid_sbs_score.pair import call_pair

    return call_pair(*job)


def cmd_pair(args: argparse.Namespace) -> None:
    """Before/after same-base test on two acquisitions of the same fields."""
    from squid_sbs_score.call import CallParams
    from squid_sbs_score.pair import summarize_pair

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    params = CallParams(
        peak_width=args.peak_width,
        method=args.method,
        nuclei_area_min=args.nuclei_area[0],
        nuclei_area_max=args.nuclei_area[1],
    )
    both = sorted(
        set(list_fields(args.before, args.wells)) & set(list_fields(args.after, args.wells))
    )
    fields = pick_fields(both, args.fields)
    jobs = [(args.before, args.after, w, f, args.threshold_peaks, params) for w, f in fields]
    if args.jobs > 1:
        with ProcessPoolExecutor(args.jobs) as pool:
            reads = list(pool.map(_pair_field, jobs))
    else:
        reads = [_pair_field(j) for j in jobs]
    reads = pd.concat(reads, ignore_index=True)
    result = summarize_pair(reads, args.library_same)
    result.update(
        before=str(args.before),
        after=str(args.after),
        n_fields=len(fields),
        threshold_peaks=args.threshold_peaks,
    )
    (out / "pair.json").write_text(json.dumps(result, indent=2))
    reads.to_parquet(out / "pair_reads.parquet")
    print(json.dumps(result, indent=2))


def main() -> None:
    """Entry point."""
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(required=True)
    s = sub.add_parser("score", help="score one Squid acquisition")
    s.add_argument("--acq", required=True, help="acquisition folder (the one holding `0/`)")
    s.add_argument("--out", required=True)
    s.add_argument("--wells", nargs="+")
    s.add_argument("--fields", type=int, help="number of fields to sample (default: all)")
    s.add_argument(
        "--crop", type=int, help="centre crop in px, to skip dim field edges and save time"
    )
    s.add_argument(
        "--reads-per-nucleus",
        type=float,
        default=0.5,
        help="matched read density used for the headline score",
    )
    s.add_argument("--threshold-peaks", type=float, help="use a fixed threshold instead")
    s.add_argument("--sweep", type=float, nargs="*", default=[100, 200, 400, 800])
    s.add_argument(
        "--density-sweep",
        type=float,
        nargs="*",
        default=[0.05, 0.1, 0.25, 0.5],
        help="also score at these read densities; the low ones show bright-spot separation",
    )
    s.add_argument("--peak-width", type=int, default=10)
    s.add_argument("--method", default="percentile", choices=["percentile", "median"])
    s.add_argument(
        "--expected-mix",
        type=float,
        nargs=4,
        metavar=("G", "T", "A", "C"),
        help="library base fractions at this cycle (default: uniform)",
    )
    s.add_argument(
        "--nuclei-area",
        type=int,
        nargs=2,
        default=[20, 700],
        metavar=("MIN", "MAX"),
        help="nuclei area limits in px; 20 700 for 4x, 150 4000 for 10x",
    )
    s.add_argument("--min-nuclei", type=int, default=500, help="skip fields with fewer nuclei")
    s.add_argument(
        "--position-correct",
        action="store_true",
        help="divide out the across-field drift of T/G and C/A before call_reads (brieflow #356)",
    )
    s.add_argument("--jobs", type=int, default=1)
    s.set_defaults(func=cmd_score)
    k = sub.add_parser("check", help="preflight: segmentation, saturation, focus, spot density")
    k.add_argument("--acq", required=True)
    k.add_argument("--out")
    k.add_argument("--wells", nargs="+")
    k.add_argument("--fields", type=int, default=4)
    k.add_argument("--crop", type=int)
    k.add_argument("--reads-per-nucleus", type=float, default=0.5)
    k.add_argument("--nuclei-area", type=int, nargs=2, default=[20, 700], metavar=("MIN", "MAX"))
    k.add_argument("--jobs", type=int, default=1)
    k.set_defaults(func=cmd_check)
    o = sub.add_parser(
        "optimize", help="one-cycle readout: rank acquisitions by channel signal-to-noise"
    )
    o.add_argument("--acq", required=True, nargs="+", help="one acquisition (preflight) or several")
    o.add_argument("--out")
    o.add_argument("--wells", nargs="+")
    o.add_argument("--fields", type=int, default=4)
    o.add_argument("--crop", type=int)
    o.add_argument("--nuclei-area", type=int, nargs=2, default=[20, 700], metavar=("MIN", "MAX"))
    o.add_argument("--jobs", type=int, default=1)
    o.set_defaults(func=cmd_optimize)
    c = sub.add_parser("compare", help="tabulate several scored acquisitions")
    c.add_argument("dirs", nargs="+")
    c.add_argument(
        "--bright-density",
        type=float,
        default=0.1,
        help="density_sweep entry to show as the bright-spot columns",
    )
    c.set_defaults(func=cmd_compare)
    p = sub.add_parser("pair", help="before/after same-base test across one chemistry cycle")
    p.add_argument("--before", required=True)
    p.add_argument("--after", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--wells", nargs="+")
    p.add_argument("--fields", type=int)
    p.add_argument("--threshold-peaks", type=float, default=200)
    p.add_argument("--peak-width", type=int, default=10)
    p.add_argument("--method", default="percentile", choices=["percentile", "median"])
    p.add_argument("--nuclei-area", type=int, nargs=2, default=[20, 700], metavar=("MIN", "MAX"))
    p.add_argument(
        "--library-same",
        type=float,
        help="library fraction with the same base at these two positions, for reference",
    )
    p.add_argument("--jobs", type=int, default=1)
    p.set_defaults(func=cmd_pair)
    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
