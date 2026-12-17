# Copyright 2026 Demetrio Belenky (radiatus-generis)
# SPDX-License-Identifier: Apache-2.0
import json
import sys
import numpy as np
from src.gates import GENERATORS, to_su2, get_targets

EPS_LIMIT = 5.0e-5

# 1D milestone tiers over MAX_LEN = max_i |w_i| (tie-breaker: TOTAL_LEN = sum_i |w_i|)
# subject to hard validity constraint eps(w_i, U_i) <= 5.0e-5 on all 8 targets.
TIERS = [
    ("L3", 56),
    ("L2", 64),
    ("L1", 80),
    ("L0", 96),
]

def is_reduced(word: list[int]) -> bool:
    for i in range(len(word) - 1):
        if (word[i] ^ 1) == word[i + 1]:
            return False
    return True

def eval_word(word: list[int]) -> np.ndarray:
    U = np.eye(2, dtype=np.complex128)
    for g in word:
        if g not in (0, 1, 2, 3):
            raise ValueError(f"Invalid generator id: {g}")
        U = U @ GENERATORS[g]
    return to_su2(U)

def projective_error(U_braid: np.ndarray, U_target: np.ndarray) -> float:
    tr = np.abs(np.trace(U_braid.conj().T @ U_target))
    val = max(0.0, 1.0 - 0.5 * min(2.0, float(tr)))
    return float(np.sqrt(val))

def verify(path: str) -> None:
    with open(path, "r", encoding="utf-8") as f:
        data = json.load(f)
    targets = get_targets()
    braids = data.get("braids", {})
    if set(braids.keys()) != set(targets.keys()):
        raise ValueError(f"Expected keys {sorted(targets.keys())}, got {sorted(braids.keys())}")

    max_len = 0
    max_err = 0.0
    total_len = 0
    for name, U_t in targets.items():
        w = braids[name]
        if not isinstance(w, list):
            raise ValueError(f"Braid for {name} must be a list of ints")
        if not is_reduced(w):
            raise ValueError(f"Braid for {name} is not reduced (contains adjacent inverse cancellation)")
        U_b = eval_word(w)
        err = projective_error(U_b, U_t)
        if err > EPS_LIMIT:
            raise ValueError(f"Target {name} exceeds hard validity bound: eps={err:.6e} > {EPS_LIMIT:.1e}")
        max_len = max(max_len, len(w))
        max_err = max(max_err, err)
        total_len += len(w)
        print(f"{name:10s} | len={len(w):2d} | L*_i<={len(w):2d} | eps={err:.6e}")

    achieved = "NONE"
    for tier, l_lim in TIERS:
        if max_len <= l_lim:
            achieved = tier
            break
    print(f"\nMAX_LEN={max_len} | TOTAL_LEN={total_len} | MAX_EPS={max_err:.6e} | TIER={achieved}")

if __name__ == "__main__":
    verify(sys.argv[1] if len(sys.argv) > 1 else "submissions/baseline.json")
