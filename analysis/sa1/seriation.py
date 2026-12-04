import numpy as np
import os
import time
import multiprocessing as mp
from concurrent.futures import ProcessPoolExecutor, as_completed
from scipy.cluster.hierarchy import linkage, optimal_leaf_ordering, leaves_list
from scipy.spatial.distance import pdist

def contiguity_score(M):
    return (np.sum(M[:, :-1] == M[:, 1:]) + 
            np.sum(M[:-1, :] == M[1:, :]))

def spectral_seriation(M):
    U, _, Vt   = np.linalg.svd(M.astype(float), full_matrices=False)
    row_order  = np.argsort(U[:, 0])
    col_order  = np.argsort(Vt[0, :])
    return M[np.ix_(row_order, col_order)], row_order, col_order

def hclust_seriation(M, method="ward", metric="jaccard"):
    def _order(X):
        d  = pdist(X, metric=metric)
        Z  = linkage(d, method=method)
        return leaves_list(optimal_leaf_ordering(Z, d))
    ro = _order(M)
    co = _order(M.T)
    return M[np.ix_(ro, co)], ro, co

def greedy_adjacent_polish(M, ro, co, max_passes=8):
    """
    Deterministic local search over adjacent swaps after SA cools down.
    """
    ro = ro.copy()
    co = co.copy()
    best_score = contiguity_score(M[np.ix_(ro, co)])

    for _ in range(max_passes):
        improved = False

        for i in range(len(ro) - 1):
            trial_ro = ro.copy()
            trial_ro[i], trial_ro[i + 1] = trial_ro[i + 1], trial_ro[i]
            score = contiguity_score(M[np.ix_(trial_ro, co)])
            if score > best_score:
                ro = trial_ro
                best_score = score
                improved = True

        for j in range(len(co) - 1):
            trial_co = co.copy()
            trial_co[j], trial_co[j + 1] = trial_co[j + 1], trial_co[j]
            score = contiguity_score(M[np.ix_(ro, trial_co)])
            if score > best_score:
                co = trial_co
                best_score = score
                improved = True

        if not improved:
            break

    return ro, co

def sa_preset_params(M, profile="balanced"):
    """
    Preset SA schedules tuned for binary matrices with many more columns than rows
    (e.g., 57 x 345). Profiles trade off runtime vs search depth.
    """
    n_rows, n_cols = M.shape
    dim_scale = max(1.0, (n_rows * n_cols) / (57 * 345))
    profile = profile.lower()

    presets = {
        "fast": {
            "T_start": 5.0,
            "T_end": 5e-5,
            "cooling": 0.999,
            "steps_per_temp": int(12 * dim_scale),
            "max_no_improve": int(20000 * dim_scale),
            "max_reheats": 1,
            "reheat_factor": 0.5,
            "polish": True,
            "polish_passes": 4,
        },
        "balanced": {
            "T_start": 5.0,
            "T_end": 1e-5,
            "cooling": 0.9995,
            "steps_per_temp": int(25 * dim_scale),
            "max_no_improve": int(50000 * dim_scale),
            "max_reheats": 2,
            "reheat_factor": 0.5,
            "polish": True,
            "polish_passes": 8,
        },
        "strict": {
            "T_start": 6.0,
            "T_end": 1e-6,
            "cooling": 0.9997,
            "steps_per_temp": int(40 * dim_scale),
            "max_no_improve": int(120000 * dim_scale),
            "max_reheats": 3,
            "reheat_factor": 0.6,
            "polish": True,
            "polish_passes": 14,
        },
    }

    if profile not in presets:
        raise ValueError("profile must be one of: 'fast', 'balanced', 'strict'")

    return presets[profile]

def sa_seriation(M, row_order=None, col_order=None,
                 profile="balanced",
                 T_start=None, T_end=None, cooling=None,
                 steps_per_temp=None, max_no_improve=None,
                 max_reheats=None, reheat_factor=None,
                 polish=None, polish_passes=None,
                 verbose=False, log_every=50, run_label=None,
                 seed=42):
    """
    Warm-startable: pass in row_order/col_order from spectral as a head start.
    """
    params = sa_preset_params(M, profile=profile)
    T_start = params["T_start"] if T_start is None else T_start
    T_end = params["T_end"] if T_end is None else T_end
    cooling = params["cooling"] if cooling is None else cooling
    steps_per_temp = params["steps_per_temp"] if steps_per_temp is None else steps_per_temp
    max_no_improve = params["max_no_improve"] if max_no_improve is None else max_no_improve
    max_reheats = params["max_reheats"] if max_reheats is None else max_reheats
    reheat_factor = params["reheat_factor"] if reheat_factor is None else reheat_factor
    polish = params["polish"] if polish is None else polish
    polish_passes = params["polish_passes"] if polish_passes is None else polish_passes

    rng       = np.random.default_rng(seed)
    ro        = np.arange(M.shape[0]) if row_order is None else row_order.copy()
    co        = np.arange(M.shape[1]) if col_order is None else col_order.copy()
    best_M    = M[np.ix_(ro, co)]
    best_ro   = ro.copy()
    best_co   = co.copy()
    score     = contiguity_score(best_M)
    best_score = score
    T         = T_start

    no_improve = 0
    reheats = 0
    temp_step = 0

    if verbose:
        label = f" ({run_label})" if run_label else ""
        print(
            f"[SA{label}] start: profile={profile}, seed={seed}, T_start={T_start}, T_end={T_end}, "
            f"steps_per_temp={steps_per_temp}",
            flush=True,
        )

    while True:
        temp_step += 1
        for _ in range(steps_per_temp):
            # Swap two rows or two columns (weight toward columns — more of them)
            if rng.random() < M.shape[1] / (M.shape[0] + M.shape[1]):
                axis = "col"
                i, j = rng.choice(M.shape[1], 2, replace=False)
                co[[i, j]] = co[[j, i]]
            else:
                axis = "row"
                i, j = rng.choice(M.shape[0], 2, replace=False)
                ro[[i, j]] = ro[[j, i]]

            new_score = contiguity_score(M[np.ix_(ro, co)])
            delta = new_score - score

            if delta > 0 or rng.random() < np.exp(delta / max(T, 1e-12)):
                score = new_score
                if score > best_score:
                    best_score = score
                    best_ro = ro.copy()
                    best_co = co.copy()
                    no_improve = 0
                else:
                    no_improve += 1
            else:
                # Revert
                if axis == "col":
                    co[[i, j]] = co[[j, i]]
                else:
                    ro[[i, j]] = ro[[j, i]]
                no_improve += 1

        T *= cooling

        if verbose and (temp_step % max(1, log_every) == 0):
            label = f" ({run_label})" if run_label else ""
            print(
                f"[SA{label}] step={temp_step}, T={T:.6g}, current={score:,}, best={best_score:,}, "
                f"no_improve={no_improve:,}, reheats={reheats}",
                flush=True,
            )

        if T <= T_end:
            if reheats < max_reheats and no_improve < max_no_improve:
                reheats += 1
                T = T_start * (reheat_factor ** reheats)
                if verbose:
                    label = f" ({run_label})" if run_label else ""
                    print(
                        f"[SA{label}] reheating to T={T:.6g} (reheat {reheats}/{max_reheats})",
                        flush=True,
                    )
            else:
                break

        if no_improve >= max_no_improve:
            break

    if polish:
        best_ro, best_co = greedy_adjacent_polish(M, best_ro, best_co, max_passes=polish_passes)

    best_M = M[np.ix_(best_ro, best_co)]
    if verbose:
        label = f" ({run_label})" if run_label else ""
        final_score = contiguity_score(best_M)
        print(
            f"[SA{label}] done: final_best={final_score:,}",
            flush=True,
        )
    return best_M, best_ro, best_co

def _sa_single_run(M, row_order, col_order, profile, seed, sa_kwargs):
    _, ro, co = sa_seriation(
        M,
        row_order=row_order,
        col_order=col_order,
        profile=profile,
        seed=seed,
        verbose=False,
        **sa_kwargs,
    )
    score = contiguity_score(M[np.ix_(ro, co)])
    return score, ro, co, seed

def sa_seriation_multistart(M, row_order=None, col_order=None,
                            profile="strict", n_starts=8, n_jobs=None,
                            base_seed=42, verbose=True, **sa_kwargs):
    """
    Run multiple SA starts and keep the best solution.
    Uses multiple cores via ProcessPoolExecutor when n_jobs > 1.
    """
    if n_starts < 1:
        raise ValueError("n_starts must be >= 1")

    seeds = [base_seed + i for i in range(n_starts)]
    if n_jobs is None:
        cpu_count = os.cpu_count() or 1
        n_jobs = max(1, min(cpu_count - 1, n_starts))
    n_jobs = max(1, min(n_jobs, n_starts))

    if verbose:
        print(
            f"[SA multi] starting: profile={profile}, starts={n_starts}, workers={n_jobs}",
            flush=True,
        )

    start_time = time.time()
    best_score = -np.inf
    best_ro = None
    best_co = None
    completed = 0

    if n_jobs == 1:
        for seed in seeds:
            score, ro, co, _ = _sa_single_run(M, row_order, col_order, profile, seed, sa_kwargs)
            completed += 1
            if score > best_score:
                best_score = score
                best_ro = ro.copy()
                best_co = co.copy()
            if verbose:
                print(
                    f"[SA multi] done {completed}/{n_starts}: seed={seed}, score={score:,}, best={best_score:,}",
                    flush=True,
                )
    else:
        try:
            executor_kwargs = {}
            try:
                executor_kwargs["mp_context"] = mp.get_context("fork")
            except ValueError:
                pass

            with ProcessPoolExecutor(max_workers=n_jobs, **executor_kwargs) as pool:
                futures = {
                    pool.submit(_sa_single_run, M, row_order, col_order, profile, seed, sa_kwargs): seed
                    for seed in seeds
                }

                for future in as_completed(futures):
                    score, ro, co, seed = future.result()
                    completed += 1
                    if score > best_score:
                        best_score = score
                        best_ro = ro.copy()
                        best_co = co.copy()
                    if verbose:
                        print(
                            f"[SA multi] done {completed}/{n_starts}: seed={seed}, score={score:,}, best={best_score:,}",
                            flush=True,
                        )
        except Exception as err:
            if verbose:
                print(
                    f"[SA multi] parallel run failed ({err}); falling back to sequential",
                    flush=True,
                )
            best_score = -np.inf
            best_ro = None
            best_co = None
            completed = 0
            for seed in seeds:
                score, ro, co, _ = _sa_single_run(M, row_order, col_order, profile, seed, sa_kwargs)
                completed += 1
                if score > best_score:
                    best_score = score
                    best_ro = ro.copy()
                    best_co = co.copy()
                if verbose:
                    print(
                        f"[SA multi] done {completed}/{n_starts}: seed={seed}, score={score:,}, best={best_score:,}",
                        flush=True,
                    )

    elapsed = time.time() - start_time
    best_M = M[np.ix_(best_ro, best_co)]
    if verbose:
        print(
            f"[SA multi] completed in {elapsed:.1f}s; best score={best_score:,}",
            flush=True,
        )
    return best_M, best_ro, best_co

if globals().get("RUN_SERIATION_DEMO", False):
    # ── Optional demo run (disabled by default for reticulate workflows) ────
    # Requires M to be defined in globals.
    M_svd, ro_svd, co_svd = spectral_seriation(M)
    M_hcl, ro_hcl, co_hcl = hclust_seriation(M)

    # Warm-start SA from the SVD solution with strict profile, multi-start, and parallel workers
    M_sa, ro_sa, co_sa = sa_seriation_multistart(
        M,
        row_order=ro_svd,
        col_order=co_svd,
        profile="strict",
        n_starts=8,
        n_jobs=None,
        base_seed=42,
        verbose=True,
    )

    for name, mat in [("SVD", M_svd), ("HClust+OLO", M_hcl), ("SA (warm)", M_sa)]:
        print(f"{name:12s}  contiguity = {contiguity_score(mat):,}")


# ── Step 1: largest all-1s rectangle (histogram stack algorithm) ──────────────
def largest_ones_rectangle(M: np.ndarray) -> tuple[int,int,int,int,int]:
    """
    Returns (r1, c1, r2, c2, area) of the largest contiguous all-1s rectangle.
    O(n_rows * n_cols).
    """
    nrows, ncols = M.shape
    heights = np.zeros(ncols, dtype=int)
    best_area = 0
    best = (0, 0, 0, 0)

    for r in range(nrows):
        heights = (heights + 1) * M[r]   # reset column height where M[r]==0

        # Largest rectangle in this histogram row (stack method)
        stack = []   # (start_col, height)
        for c in range(ncols + 1):
            h = int(heights[c]) if c < ncols else 0
            start = c
            while stack and stack[-1][1] > h:
                sc, sh = stack.pop()
                area = sh * (c - sc)
                if area > best_area:
                    best_area = area
                    best = (r - sh + 1, sc, r, c - 1)
                start = sc
            stack.append((start, h))

    r1, c1, r2, c2 = best
    return r1, c1, r2, c2, best_area


# ── Step 2+3: corner seriation ────────────────────────────────────────────────
def corner_seriation(
    M: np.ndarray,
    init_order: tuple[np.ndarray, np.ndarray] | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Permutes M so that:
      - The largest all-1s rectangle sits in the top-left corner.
      - Remaining rows are sorted by rightmost-1 descending  → horizontal tendrils.
      - Remaining cols are sorted by bottommost-1 descending → vertical tendrils.

    Parameters
    ----------
    M          : (n_rows, n_cols) binary array (original indices)
    init_order : optional (row_order, col_order) from a prior seriation step
                 used as the working matrix before finding the anchor block.
                 If None, uses spectral seriation as warm start.

    Returns
    -------
    M_out, row_order, col_order  (all in terms of original M indices)
    """
    # --- warm-start ordering ---
    if init_order is None:
        _, ro, co = spectral_seriation(M)
    else:
        ro, co = init_order

    W = M[np.ix_(ro, co)]   # working matrix in current order

    # --- find anchor block ---
    r1, c1, r2, c2, area = largest_ones_rectangle(W)
    print(f"Anchor block: rows {r1}–{r2}, cols {c1}–{c2}, area {area}")

    anchor_rows = list(range(r1, r2 + 1))
    anchor_cols = list(range(c1, c2 + 1))
    other_rows  = [r for r in range(W.shape[0]) if r not in set(anchor_rows)]
    other_cols  = [c for c in range(W.shape[1]) if c not in set(anchor_cols)]

    # --- sort non-anchor rows by rightmost 1, descending (horizontal tendrils) ---
    def rightmost_one(row_idx):
        ones = np.where(W[row_idx])[0]
        return ones[-1] if len(ones) else -1

    def bottommost_one(col_idx):
        ones = np.where(W[:, col_idx])[0]
        return ones[-1] if len(ones) else -1

    other_rows_sorted = sorted(other_rows, key=rightmost_one, reverse=True)
    other_cols_sorted = sorted(other_cols, key=bottommost_one, reverse=True)

    # --- final order in working-matrix indices ---
    final_row_w = np.array(anchor_rows + other_rows_sorted)
    final_col_w = np.array(anchor_cols + other_cols_sorted)

    # --- map back to original M indices ---
    final_ro = ro[final_row_w]
    final_co = co[final_col_w]

    return M[np.ix_(final_ro, final_co)], final_ro, final_co


# ── Convenience: chain spectral → hclust → corner ────────────────────────────
def full_pipeline(M: np.ndarray):
    B = (M > 0).astype(np.int32)          # binary view used by all seriation steps

    _, ro_s, co_s = spectral_seriation(B)
    _, ro_h, co_h = hclust_seriation(B)   # independent hclust pass
    M_c,  ro_c,  co_c  = corner_seriation(B, init_order=(ro_h, co_h))

    return {
        "spectral":  (M[np.ix_(ro_s, co_s)], ro_s, co_s),
        "hclust":    (M[np.ix_(ro_h, co_h)], ro_h, co_h),
        "corner":    (M[np.ix_(ro_c, co_c)], ro_c, co_c),
    }