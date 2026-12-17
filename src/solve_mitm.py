# Copyright 2026 Demetrio Belenky (radiatus-generis)
# SPDX-License-Identifier: Apache-2.0
import ctypes
import json
import sys
import time
import numpy as np
from scipy.spatial import cKDTree
from src.gates import GENERATORS, to_su2, get_targets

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

def su2_to_quat_batch(U_batch: np.ndarray) -> np.ndarray:
    # U_batch shape: (N, 2, 2), already det=1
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

def solve(d_left: int, d_right: int, out_path: str) -> None:
    t0 = time.time()
    lib = load_lib()

    n_left = count_entries(d_left)
    buf_l = (Entry * n_left)()
    got_l = lib.build_table(d_left, buf_l)
    arr_l = np.ctypeslib.as_array(buf_l)[:got_l]
    q_left = np.ascontiguousarray(arr_l["q"])
    w_left = arr_l["word"]
    len_left = arr_l["len"]

    # Duplicate antipodal -q so Euclidean KDTree handles S^3 / {+-1} cleanly
    q_tree = np.vstack([q_left, -q_left])
    tree = cKDTree(q_tree)

    n_right = count_entries(d_right)
    buf_r = (Entry * n_right)()
    got_r = lib.build_table(d_right, buf_r)
    arr_r = np.ctypeslib.as_array(buf_r)[:got_r]
    U_right = quat_to_su2_batch(arr_r["q"])
    U_right_dag = np.swapaxes(U_right.conj(), 1, 2)
    w_right = arr_r["word"]
    len_right = arr_r["len"]

    print(f"Built tables L={got_l} (d={d_left}), R={got_r} (d={d_right}) in {time.time() - t0:.2f}s")

    targets = get_targets()
    braids = {}
    for name, U_t in targets.items():
        # Query U_t @ U_R^dag
        Q_mat = np.einsum("ij,njk->nik", U_t, U_right_dag)
        q_query = su2_to_quat_batch(Q_mat)
        dists, idxs = tree.query(q_query, k=1, workers=-1)
        idxs = idxs % got_l

        # Refine top-64 candidates with exact trace error and length tie-break
        top_k = np.argpartition(dists, min(64, len(dists) - 1))[:64]
        best_score = (1e9, 999)
        best_word = []
        for r_i in top_k:
            l_i = int(idxs[r_i])
            wl = unpack_word(int(w_left[l_i]), int(len_left[l_i]))
            wr = unpack_word(int(w_right[r_i]), int(len_right[r_i]))
            # Cancel adjacent inverse across join if present
            while wl and wr and (wl[-1] ^ 1) == wr[0]:
                wl.pop()
                wr.pop(0)
            w_full = wl + wr
            # Exact projective error from quaternion dot product: |tr(U_L^dag U_t U_R^dag)| = 2 |q_L . q_Q|
            dot = abs(float(np.dot(q_left[l_i], q_query[r_i])))
            eps = float(np.sqrt(max(0.0, 1.0 - min(1.0, dot))))
            cand = (round(eps, 12), len(w_full))
            if cand < best_score:
                best_score = cand
                best_word = w_full
        braids[name] = best_word
        print(f"  {name:10s} -> len={len(best_word):2d}, eps={best_score[0]:.6e}")

    payload = {
        "problem": "fibonacci-anyon-braid-compiler-v1",
        "contributor": "Demetrio Belenky | Independent researcher | radiatus-generis | solver",
        "params": {"d_left": d_left, "d_right": d_right},
        "braids": braids,
    }
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)
    print(f"Saved {out_path} in {time.time() - t0:.2f}s")

if __name__ == "__main__":
    dl = int(sys.argv[1]) if len(sys.argv) > 1 else 9
    dr = int(sys.argv[2]) if len(sys.argv) > 2 else 9
    out = sys.argv[3] if len(sys.argv) > 3 else "submissions/baseline.json"
    solve(dl, dr, out)
