# Copyright 2026 Demetrio Belenky (radiatus-generis)
# SPDX-License-Identifier: Apache-2.0
import ctypes
import json
import sys
import time
import numpy as np
from scipy.spatial import cKDTree
from src.gates import GENERATORS, to_su2, get_targets

WORKERS = 1
CHUNK = 250_000
MAX_DEPTH = 12


class Entry(ctypes.Structure):
    _fields_ = [
        ("q", ctypes.c_double * 4),
        ("word", ctypes.c_uint64),
        ("len", ctypes.c_uint8),
    ]


def load_lib():
    lib = ctypes.CDLL("./src/libmitm.so")
    lib.init_gens.argtypes = [ctypes.POINTER(ctypes.c_double)]
    lib.build_table.argtypes = [ctypes.c_int, ctypes.POINTER(Entry)]
    lib.build_table.restype = ctypes.c_size_t
    flat = np.zeros(4 * 4 * 2, dtype=np.float64)
    for k, G in enumerate(GENERATORS):
        for r in range(2):
            for c in range(2):
                idx = (k * 4 + r * 2 + c) * 2
                flat[idx] = G[r, c].real
                flat[idx + 1] = G[r, c].imag
    lib.init_gens(flat.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
    return lib


def count_entries(max_d: int) -> int:
    total = 1
    for d in range(1, max_d + 1):
        total += 4 * (3 ** (d - 1))
    return total


def unpack_word(word: int, length: int) -> list[int]:
    return [(word >> (2 * i)) & 3 for i in range(length)]


def reduce_word(word: list[int]) -> list[int]:
    out = []
    for g in word:
        if out and (out[-1] ^ 1) == g:
            out.pop()
        else:
            out.append(g)
    return out


def eval_word(word: list[int]) -> np.ndarray:
    U = np.eye(2, dtype=np.complex128)
    for g in word:
        U = U @ GENERATORS[g]
    return to_su2(U)


def projective_error(U_braid: np.ndarray, U_target: np.ndarray) -> float:
    tr = np.abs(np.trace(U_braid.conj().T @ U_target))
    val = max(0.0, 1.0 - 0.5 * min(2.0, float(tr)))
    return float(np.sqrt(val))


def su2_to_quat_batch(U_batch: np.ndarray) -> np.ndarray:
    q = np.empty((U_batch.shape[0], 4), dtype=np.float64)
    q[:, 0] = U_batch[:, 0, 0].real
    q[:, 1] = -U_batch[:, 0, 1].imag
    q[:, 2] = -U_batch[:, 0, 1].real
    q[:, 3] = -U_batch[:, 0, 0].imag
    return q


def quat_to_su2_batch(q: np.ndarray) -> np.ndarray:
    U = np.empty((q.shape[0], 2, 2), dtype=np.complex128)
    U[:, 0, 0] = q[:, 0] - 1j * q[:, 3]
    U[:, 0, 1] = -q[:, 2] - 1j * q[:, 1]
    U[:, 1, 0] = q[:, 2] - 1j * q[:, 1]
    U[:, 1, 1] = q[:, 0] + 1j * q[:, 3]
    return U


def canonicalize_quat_sign(qn: np.ndarray) -> np.ndarray:
    neg = np.zeros(len(qn), dtype=bool)
    decided = np.zeros(len(qn), dtype=bool)
    for col in range(4):
        nz = np.abs(qn[:, col]) > 1e-12
        pick = (~decided) & nz
        neg |= pick & (qn[:, col] < 0)
        decided |= pick
    qn[neg] = -qn[neg]
    return qn


def deduplicate_table(arr: np.ndarray):
    """Keep shortest-word representative for each unique canonicalized quaternion."""
    q_round = np.round(arr["q"] + 0.0, 8)
    _, uniq_idx = np.unique(q_round, axis=0, return_index=True)
    uniq_idx.sort()
    sub = arr[uniq_idx]
    return (
        np.ascontiguousarray(sub["q"]),
        np.ascontiguousarray(sub["word"]),
        np.ascontiguousarray(sub["len"]),
    )


def expand_bfs(q_all, w_all, l_all, base_d: int, target_d: int, max_entries: int = 1_000_000):
    """Expand deduplicated table from base_d to target_d via BFS."""
    seen_keys = set(map(bytes, np.round(q_all + 0.0, 8)))
    fmask = l_all == base_d
    fq, fw, fl = q_all[fmask], w_all[fmask], l_all[fmask]

    for _ in range(base_d + 1, target_d + 1):
        if len(q_all) >= max_entries or len(fq) == 0:
            break
        fU = quat_to_su2_batch(fq)
        nq_list, nw_list, nl_list = [], [], []
        last_g = (fw >> (2 * (fl - 1).astype(np.uint64))) & np.uint64(3)
        for g in range(4):
            keep = (last_g ^ np.uint64(1)) != np.uint64(g)
            U_next = np.einsum("nij,jk->nik", fU[keep], GENERATORS[g])
            dets = U_next[:, 0, 0] * U_next[:, 1, 1] - U_next[:, 0, 1] * U_next[:, 1, 0]
            U_next /= np.sqrt(dets)[:, None, None]
            qn = canonicalize_quat_sign(su2_to_quat_batch(U_next))
            wn = fw[keep] | (np.uint64(g) << (2 * fl[keep].astype(np.uint64)))
            ln = fl[keep] + np.uint8(1)
            nq_list.append(qn)
            nw_list.append(wn)
            nl_list.append(ln)

        cq = np.vstack(nq_list)
        cw = np.concatenate(nw_list)
        cl = np.concatenate(nl_list)
        cq_r = np.round(cq + 0.0, 8)
        _, uidx = np.unique(cq_r, axis=0, return_index=True)
        cq, cw, cl, cq_r = cq[uidx], cw[uidx], cl[uidx], cq_r[uidx]

        keep_new = [i for i, row in enumerate(cq_r) if row.tobytes() not in seen_keys]
        if not keep_new:
            break
        for i in keep_new:
            seen_keys.add(cq_r[i].tobytes())
        idx_arr = np.array(keep_new, dtype=np.int64)
        fq, fw, fl = cq[idx_arr], cw[idx_arr], cl[idx_arr]
        q_all = np.vstack([q_all, fq])
        w_all = np.concatenate([w_all, fw])
        l_all = np.concatenate([l_all, fl])

    return q_all, w_all, l_all


def build_mitm_state(d_left: int, d_right: int, expand_to: int | None = None):
    if d_left > MAX_DEPTH or d_right > MAX_DEPTH:
        raise ValueError(f"Depth limit exceeded: d_left={d_left}, d_right={d_right} (max {MAX_DEPTH})")
    lib = load_lib()
    n_left = count_entries(d_left)
    buf_l = (Entry * n_left)()
    got_l = lib.build_table(d_left, buf_l)
    arr_l = np.ctypeslib.as_array(buf_l)[:got_l]
    q_left, w_left, len_left = deduplicate_table(arr_l)

    if expand_to is not None and expand_to > d_left:
        q_left, w_left, len_left = expand_bfs(q_left, w_left, len_left, d_left, expand_to)

    got_l_uniq = len(q_left)
    q_tree = np.vstack([q_left, -q_left])
    tree = cKDTree(q_tree, leafsize=32)

    if d_right == d_left:
        q_right_conj = q_left.copy()
        q_right_conj[:, 1:] = -q_right_conj[:, 1:]
        w_right = w_left
        len_right = len_left
        got_r_uniq = got_l_uniq
    else:
        n_right = count_entries(d_right)
        buf_r = (Entry * n_right)()
        got_r = lib.build_table(d_right, buf_r)
        arr_r = np.ctypeslib.as_array(buf_r)[:got_r]
        q_right, w_right, len_right = deduplicate_table(arr_r)
        if expand_to is not None and expand_to > d_right:
            q_right, w_right, len_right = expand_bfs(q_right, w_right, len_right, d_right, expand_to)
        q_right_conj = q_right.copy()
        q_right_conj[:, 1:] = -q_right_conj[:, 1:]
        got_r_uniq = len(q_right)

    return {
        "raw_l": got_l,
        "got_l": got_l_uniq,
        "q_left": q_left,
        "w_left": w_left,
        "len_left": len_left,
        "tree": tree,
        "got_r": got_r_uniq,
        "q_right_conj": q_right_conj,
        "w_right": w_right,
        "len_right": len_right,
    }


def mitm_query_one(
    state: dict,
    U_t: np.ndarray,
    top_k: int = 16,
    max_word_len: int | None = None,
    dist_bound: float = np.inf,
    k_nn: int = 1,
) -> list[tuple[float, list[int]]]:
    """Query a single target against MITM tables in chunks of CHUNK=250_000 using WORKERS=2."""
    got_l = state["got_l"]
    q_left = state["q_left"]
    w_left = state["w_left"]
    len_left = state["len_left"]
    tree = state["tree"]
    got_r = state["got_r"]
    q_right_conj = state["q_right_conj"]
    w_right = state["w_right"]
    len_right = state["len_right"]

    qt = su2_to_quat_batch(U_t[None, :, :])[0]
    p0, p1, p2, p3 = float(qt[0]), float(qt[1]), float(qt[2]), float(qt[3])

    cands: list[tuple[float, list[int]]] = []
    for start in range(0, got_r, CHUNK):
        end = min(got_r, start + CHUNK)
        qc = q_right_conj[start:end]
        q0, q1, q2, q3 = qc[:, 0], qc[:, 1], qc[:, 2], qc[:, 3]
        q_query = np.column_stack([
            p0 * q0 - p1 * q1 - p2 * q2 - p3 * q3,
            p0 * q1 + p1 * q0 + p2 * q3 - p3 * q2,
            p0 * q2 - p1 * q3 + p2 * q0 + p3 * q1,
            p0 * q3 + p1 * q2 - p2 * q1 + p3 * q0,
        ])
        dists, idxs = tree.query(
            q_query, k=k_nn, workers=WORKERS, distance_upper_bound=dist_bound
        )
        if k_nn == 1:
            dists = dists[:, None]
            idxs = idxs[:, None]
        valid = np.isfinite(dists)
        if not np.any(valid):
            continue
        rows, cols = np.nonzero(valid)
        flat_dists = dists[rows, cols]
        keep = min(max(top_k * 4, 64), len(flat_dists))
        if len(flat_dists) > keep:
            part = np.argpartition(flat_dists, keep - 1)[:keep]
            rows = rows[part]
            cols = cols[part]

        for local_r, k_col in zip(rows, cols):
            r_i = start + int(local_r)
            l_i = int(idxs[local_r, k_col]) % got_l
            wl = unpack_word(int(w_left[l_i]), int(len_left[l_i]))
            wr = unpack_word(int(w_right[r_i]), int(len_right[r_i]))
            w_full = reduce_word(wl + wr)
            if max_word_len is not None and len(w_full) > max_word_len:
                continue
            dot = abs(float(np.dot(q_left[l_i], q_query[local_r])))
            eps = float(np.sqrt(max(0.0, 1.0 - min(1.0, dot))))
            cands.append((eps, w_full))

    seen = set()
    unique = []
    cands.sort(key=lambda x: (round(x[0], 12), len(x[1])))
    for eps, w in cands:
        wt = tuple(w)
        if wt not in seen:
            seen.add(wt)
            unique.append((eps, w))
            if len(unique) >= top_k:
                break
    return unique


def solve_residual(d_left: int, d_right: int, max_len: int, out_path: str) -> None:
    t0 = time.time()
    # Base C table (d<=12) for fast prefix generation, plus BFS-expanded deduplicated table
    base_state = build_mitm_state(d_left, d_right, expand_to=None)
    exp_d = 19 if max_len >= 60 else 18
    exp_state = build_mitm_state(d_left, d_right, expand_to=exp_d)
    print(
        f"Built MITM tables: base={base_state['got_l']} (d={d_left}), "
        f"expanded={exp_state['got_l']} (len<={exp_d}) in {time.time() - t0:.2f}s",
        flush=True,
    )

    eps_goal = 4.95e-5
    dist_bound = eps_goal * np.sqrt(2.0) * 1.05
    prefix_budget = max(6, max_len - 2 * exp_d)

    targets_dict = get_targets()
    names = list(targets_dict.keys())
    rng = np.random.default_rng(20261216)

    # Precompute short prefix pool from base_state (shortest first so exp_state fits!)
    p_len = min(prefix_budget, d_left)
    p_mask = base_state["len_left"] <= p_len
    p_idx = np.flatnonzero(p_mask)

    braids_out = {}
    for name in names:
        U_t = targets_dict[name]
        best_eps = 1.0
        best_w: list[int] = []

        # Stage 1: direct query on expanded table (len <= 2 * exp_d <= max_len)
        direct = mitm_query_one(exp_state, U_t, top_k=8, max_word_len=max_len)
        if direct:
            best_eps, best_w = direct[0]

        # Stage 2: residual refinement
        if best_eps > eps_goal and prefix_budget > 0:
            if prefix_budget > exp_d:
                # Looser-depth budget: sample reduced prefixes of length prefix_budget
                idx_exp = np.flatnonzero(exp_state["len_left"] == exp_d)
                n_pre = 1000
                chosen = rng.choice(idx_exp, size=n_pre, replace=True)
                prefix_words = []
                extra = prefix_budget - exp_d
                for i in chosen:
                    w = unpack_word(int(exp_state["w_left"][i]), int(exp_state["len_left"][i]))
                    for _ in range(extra):
                        avail = [g for g in range(4) if (w[-1] ^ 1) != g]
                        w.append(int(rng.choice(avail)))
                    prefix_words.append(w)
            elif prefix_budget == exp_d:
                # L3: sample independent len=18 prefixes directly from exp_state
                idx18 = np.flatnonzero(exp_state["len_left"] == 18)
                chosen = rng.choice(idx18, size=min(400, len(idx18)), replace=False)
                prefix_words = [
                    unpack_word(int(exp_state["w_left"][i]), int(exp_state["len_left"][i]))
                    for i in chosen
                ]
            else:
                s1_cands = mitm_query_one(base_state, U_t, top_k=32, max_word_len=prefix_budget)
                prefix_words = [w for _, w in s1_cands]
                seen_pre = {tuple(w) for w in prefix_words}
                p_sorted = sorted(
                    p_idx.tolist(),
                    key=lambda idx: (int(base_state["len_left"][idx]), float(rng.random())),
                )
                for i1 in p_sorted:
                    w1 = unpack_word(int(base_state["w_left"][i1]), int(base_state["len_left"][i1]))
                    wt = tuple(w1)
                    if len(w1) <= prefix_budget and wt not in seen_pre:
                        seen_pre.add(wt)
                        prefix_words.append(w1)
                        if len(prefix_words) >= 180:
                            break
                prefix_words.sort(key=len)
            for p_i, w_pre in enumerate(prefix_words):
                R1 = to_su2(eval_word(w_pre).conj().T @ U_t)
                rem = max_len - len(w_pre)
                res_cands = mitm_query_one(
                    exp_state, R1, top_k=2, max_word_len=rem, dist_bound=dist_bound, k_nn=(4 if rem < 36 else 1)
                )
                for _, w2 in res_cands:
                    w_comb = reduce_word(w_pre + w2)
                    if len(w_comb) <= max_len:
                        eps = projective_error(eval_word(w_comb), U_t)
                        if eps < best_eps:
                            best_eps, best_w = eps, w_comb
                if best_eps <= eps_goal:
                    break
                if (p_i + 1) % 50 == 0:
                    print(f"    [{name}] {p_i + 1}/{len(prefix_words)} best_eps={best_eps:.6e}", flush=True)

        braids_out[name] = best_w
        print(f"  {name:10s} -> len={len(best_w):2d}, eps={best_eps:.6e}", flush=True)

    payload = {
        "problem": "fibonacci-anyon-braid-compiler-v1",
        "contributor": "Demetrio Belenky | Independent researcher | radiatus-generis | solver",
        "params": {"d_left": d_left, "d_right": d_right, "max_len": max_len, "method": "residual_mitm_bfs"},
        "braids": braids_out,
    }
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)
    print(f"Saved {out_path} in {time.time() - t0:.2f}s", flush=True)


if __name__ == "__main__":
    dl = int(sys.argv[1]) if len(sys.argv) > 1 else 11
    dr = int(sys.argv[2]) if len(sys.argv) > 2 else 11
    ml = int(sys.argv[3]) if len(sys.argv) > 3 else 40
    out = sys.argv[4] if len(sys.argv) > 4 else "submissions/challenger_l2.json"
    solve_residual(dl, dr, ml, out)
