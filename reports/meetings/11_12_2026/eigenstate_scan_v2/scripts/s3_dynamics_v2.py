"""Stage S3 (Plan v2): Parallel full-grid spectral dynamics for Sets A (8), A' (8), and B (20)."""

from __future__ import annotations

import os

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["NUMEXPR_MAX_THREADS"] = "1"

import argparse
import csv
import json
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from s1_select_states_v2 import ensure_v2_mmap_cache
from v2_common import (
    DEFAULT_WORKERS,
    FULL_TIMES,
    PAIR_NAMES,
    PAIRS,
    RESULTS_DIR,
    _batch_worker,
    _init_dynamics_worker,
    conditional_spectra,
    refine_entangled_windows,
)


def summarize_v2_state(
    meta_row: dict,
    state_data: dict,
    c_branches: np.ndarray,
    evals_list: list[np.ndarray],
    o_ab_list: list[np.ndarray],
) -> dict:
    times = state_data["times"]
    neg = state_data["negativity"]
    conc = state_data["concurrence"]
    min_ppt = state_data["min_ppt"]
    rates = state_data["rates"]
    min_ov = state_data["min_ov"]
    min_pair_idx = state_data["min_pair_idx"]
    bulk_ret = state_data["bulk_return"]
    canon_res = state_data["canon_res"]

    idx_neg = int(np.argmax(neg))
    peak_neg = float(neg[idx_neg])
    t_peak_neg = float(times[idx_neg]) if peak_neg > 1e-8 else 0.0
    peak_conc = float(np.max(conc))

    first_birth, win_str, _ = refine_entangled_windows(
        times, min_ppt, neg, c_branches, evals_list, o_ab_list, threshold=1e-8
    )

    n_undef = int(np.sum(np.isnan(rates[:, 0])))
    if n_undef < len(times):
        idx_g1 = int(np.nanargmin(rates[:, 0]))
        g1_min = float(rates[idx_g1, 0])
        t_g1_min = float(times[idx_g1])
        g3_max = float(np.nanmax(rates[:, 2]))
        max_cres = float(np.nanmax(canon_res))
    else:
        g1_min = float("nan")
        t_g1_min = float("nan")
        g3_max = float("nan")
        max_cres = float("nan")

    idx_ov = int(np.argmin(min_ov))
    min_ov_val = float(min_ov[idx_ov])
    t_min_ov = float(times[idx_ov])
    pair_min_ov = PAIR_NAMES[int(min_pair_idx[idx_ov])]
    min_fe = float(np.min(bulk_ret))

    return {
        "label": meta_row["label"],
        "set": meta_row["set"],
        "n_index": meta_row["n_index"],
        "E": meta_row["E"],
        "d_k": meta_row["d_k"],
        "gap": meta_row["gap"],
        "S_max": meta_row["S_max"],
        "S_mean": meta_row["S_mean"],
        "K_eigenvalue": meta_row["K_eigenvalue"],
        "protection_norm": meta_row["protection_norm"],
        "overlap_with_helix": meta_row["overlap_with_helix"],
        "peak_negativity": f"{peak_neg:.10g}",
        "t_peak_negativity": f"{t_peak_neg:.6g}",
        "peak_concurrence": f"{peak_conc:.10g}",
        "first_birth_time": first_birth,
        "entangled_windows": win_str,
        "gamma1_min": f"{g1_min:.10g}",
        "t_gamma1_min": f"{t_g1_min:.6g}",
        "gamma3_max": f"{g3_max:.10g}",
        "min_overlap": f"{min_ov_val:.10g}",
        "t_min_overlap": f"{t_min_ov:.6g}",
        "pair_min_overlap": pair_min_ov,
        "n_times_rates_undefined": n_undef,
        "min_FE": f"{min_fe:.10g}",
        "max_canonical_residual": f"{max_cres:.6e}",
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--sets", default="A,Aprime,B", help="Comma-separated sets from {A, Aprime, B}")
    parser.add_argument("--stride", type=int, default=1)
    parser.add_argument("--batch-size", type=int, default=1000)
    parser.add_argument("--workers", type=int, default=DEFAULT_WORKERS)
    args = parser.parse_args()

    t0 = time.perf_counter()
    req_sets = {s.strip() for s in args.sets.split(",") if s.strip()}
    suffix = "" if args.stride == 1 else f"_stride{args.stride}"
    times = FULL_TIMES[:: args.stride]
    n_times = len(times)

    spectra, sigma_z = conditional_spectra()
    evals_list = [ev for ev, _ in spectra]
    vecs_list = [vc for _, vc in spectra]
    o_ab_list = [vecs_list[b].conj().T @ vecs_list[a] for a, b in PAIRS]
    mmap_dir = ensure_v2_mmap_cache(spectra, sigma_z)

    kets_npz = np.load(RESULTS_DIR / "S1_selected_states.npz")
    meta_rows = []
    with (RESULTS_DIR / "S1_selected_states.csv").open("r", encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f):
            if r["set"] in req_sets:
                meta_rows.append(r)

    if not meta_rows:
        raise RuntimeError(f"No states matched --sets={args.sets}")

    c_map: dict[str, np.ndarray] = {}
    tasks = []
    for r in meta_rows:
        lbl = r["label"]
        ket = kets_npz[lbl]
        c_br = np.vstack([vc.conj().T @ ket for vc in vecs_list])
        c_map[lbl] = c_br
        b_idx = 0
        for s in range(0, n_times, args.batch_size):
            e = min(s + args.batch_size, n_times)
            tasks.append((lbl, b_idx, s, e, times[s:e], c_br))
            b_idx += 1

    print(
        f"S3_v2 launching {len(tasks)} batches across {len(meta_rows)} states "
        f"(n_times={n_times}, stride={args.stride}, workers={args.workers})..."
    )

    t_pool0 = time.perf_counter()
    collected: dict[str, list[tuple[int, dict]]] = {r["label"]: [] for r in meta_rows}
    with ProcessPoolExecutor(
        max_workers=args.workers, initializer=_init_dynamics_worker, initargs=(str(mmap_dir),)
    ) as ex:
        for lbl, b_idx, s, e, out in ex.map(_batch_worker, tasks):
            collected[lbl].append((b_idx, out))
    t_pool_elapsed = time.perf_counter() - t_pool0

    new_summaries: dict[str, dict] = {}
    for r in meta_rows:
        lbl = r["label"]
        parts = sorted(collected[lbl], key=lambda x: x[0])
        cat_t = np.concatenate([p[1]["times"] for p in parts])
        if args.stride == 1:
            assert np.array_equal(cat_t, np.arange(50001) / 100.0), f"{lbl}: time grid mismatch"
        else:
            assert np.array_equal(cat_t, FULL_TIMES[:: args.stride]), f"{lbl}: strided grid mismatch"

        state_data = {
            "times": cat_t,
            "overlaps": np.vstack([p[1]["overlaps"] for p in parts]),
            "min_ov": np.concatenate([p[1]["min_ov"] for p in parts]),
            "min_pair_idx": np.concatenate([p[1]["min_pair_idx"] for p in parts]),
            "bulk_return": np.concatenate([p[1]["bulk_return"] for p in parts]),
            "full_return": np.concatenate([p[1]["full_return"] for p in parts]),
            "mz": np.vstack([p[1]["mz"] for p in parts]),
            "min_ppt": np.concatenate([p[1]["min_ppt"] for p in parts]),
            "negativity": np.concatenate([p[1]["negativity"] for p in parts]),
            "concurrence": np.concatenate([p[1]["concurrence"] for p in parts]),
            "rates": np.vstack([p[1]["rates"] for p in parts]),
            "jzz": np.concatenate([p[1]["jzz"] for p in parts]),
            "canon_res": np.concatenate([p[1]["canon_res"] for p in parts]),
        }

        np.savez_compressed(
            RESULTS_DIR / f"S3_{lbl}{suffix}.npz",
            Time=state_data["times"],
            overlaps=state_data["overlaps"],
            MinOverlap=state_data["min_ov"],
            MinOverlapPairIdx=state_data["min_pair_idx"],
            BulkReturn=state_data["bulk_return"],
            FullReturn=state_data["full_return"],
            Mz=state_data["mz"],
            MinPPT=state_data["min_ppt"],
            Negativity=state_data["negativity"],
            Concurrence=state_data["concurrence"],
            Rates=state_data["rates"],
            Jzz=state_data["jzz"],
            CanonicalResidual=state_data["canon_res"],
        )

        srow = summarize_v2_state(r, state_data, c_map[lbl], evals_list, o_ab_list)
        new_summaries[lbl] = srow
        print(
            f"  {lbl:6s} [{r['set']:6s}] E={float(r['E']):+8.4f} d={r['d_k']:>2s} S_mean={float(r['S_mean']):.3f}: "
            f"N_max={srow['peak_negativity']}, birth={srow['first_birth_time']}, "
            f"gamma1_min={srow['gamma1_min']} @ {srow['t_gamma1_min']}, undef={srow['n_times_rates_undefined']}"
        )

    sum_csv = RESULTS_DIR / f"S3_summary{suffix}.csv"
    existing: dict[str, dict] = {}
    if sum_csv.exists():
        with sum_csv.open("r", encoding="utf-8", newline="") as f:
            for row in csv.DictReader(f):
                existing[row["label"]] = row
    existing.update(new_summaries)

    # Maintain canonical order A0..A7, B0..B7, B_00..B_19
    all_s1_order = []
    with (RESULTS_DIR / "S1_selected_states.csv").open("r", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            if row["label"] in existing:
                all_s1_order.append(row["label"])

    fields = list(next(iter(new_summaries.values())).keys())
    with sum_csv.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        for k_lbl in all_s1_order:
            writer.writerow(existing[k_lbl])

    timing = {
        "sets": sorted(req_sets),
        "stride": args.stride,
        "n_states": len(meta_rows),
        "n_batches": len(tasks),
        "workers": args.workers,
        "pool_elapsed_seconds": t_pool_elapsed,
        "total_elapsed_seconds": time.perf_counter() - t0,
    }
    (RESULTS_DIR / f"S3_timing_{'_'.join(sorted(req_sets))}{suffix}.json").write_text(
        json.dumps(timing, indent=2), encoding="utf-8"
    )
    print(f"S3_v2 finished in {timing['total_elapsed_seconds']:.2f}s (pool={t_pool_elapsed:.2f}s)")


if __name__ == "__main__":
    main()
