# Copyright 2026 Demetrio Belenky (radiatus-generis)
# SPDX-License-Identifier: Apache-2.0
"""Deterministic exact-algebraic + interval-certified verifier for v2."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from mpmath import iv

sys.path.insert(0, str(Path(__file__).resolve().parent))
from src.gates import load_targets_iv
from src.zomega import eval_word_exact, exact_mat_to_su2_iv, projective_error_iv

EPS_LIMIT = 1.0e-8
HARD_TIER_EPS = 1.0e-10

# 1D milestone tiers over MAX_LEN = max_i |w_i| (tie-breaker: TOTAL_LEN = sum_i |w_i|)
# subject to hard validity constraint eps_upper(w_i, U_i) <= 1.0e-8 on all 8 targets.
TIERS = [
    ("L3", 410, 1.0e-10),
    ("L2", 320, 1.0e-8),
    ("L1", 340, 1.0e-8),
    ("L0", 460, 1.0e-8),
]


def is_reduced(word: list[int]) -> bool:
    for i in range(len(word) - 1):
        if (word[i] ^ 1) == word[i + 1]:
            return False
    return True


def verify(path: str, eps_limit: float = EPS_LIMIT) -> dict:
    iv.dps = 80
    with open(path, "r", encoding="utf-8") as f:
        data = json.load(f)
    targets = load_targets_iv()
    braids = data.get("braids", {})
    if set(braids.keys()) != set(targets.keys()):
        raise ValueError(f"Expected keys {sorted(targets.keys())}, got {sorted(braids.keys())}")

    max_len = 0
    max_err_upper = 0.0
    total_len = 0
    per_target = {}

    for name, U_t in targets.items():
        w = braids[name]
        if not isinstance(w, list):
            raise ValueError(f"Braid for {name} must be a list of ints")
        if not is_reduced(w):
            raise ValueError(f"Braid for {name} is not reduced (contains adjacent inverse cancellation)")
        M, exp_sum = eval_word_exact(w)
        U_b = exact_mat_to_su2_iv(M, exp_sum)
        eps_lo, eps_hi = projective_error_iv(U_b, U_t)
        err_hi = float(eps_hi)
        if err_hi > eps_limit:
            raise ValueError(
                f"Target {name} exceeds hard validity bound: eps_upper={err_hi:.6e} > {eps_limit:.1e}"
            )
        max_len = max(max_len, len(w))
        max_err_upper = max(max_err_upper, err_hi)
        total_len += len(w)
        per_target[name] = (len(w), float(eps_lo), err_hi)
        print(f"{name:10s} | len={len(w):4d} | L*_i<={len(w):4d} | eps_upper={err_hi:.6e}")

    achieved = "NONE"
    for tier, l_lim, e_lim in TIERS:
        if max_len <= l_lim and max_err_upper <= e_lim:
            achieved = tier
            break
    hard_ok = max_err_upper <= HARD_TIER_EPS
    print(
        f"\nMAX_LEN={max_len} | TOTAL_LEN={total_len} | MAX_EPS_UPPER={max_err_upper:.6e} "
        f"| TIER={achieved} | HARD_1E10={hard_ok}"
    )
    return {
        "max_len": max_len,
        "total_len": total_len,
        "max_err_upper": max_err_upper,
        "tier": achieved,
        "hard_1e10": hard_ok,
        "per_target": per_target,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Verify Fibonacci anyon braid compilation (v2).")
    parser.add_argument("submission", nargs="?", default="submissions/baseline.json")
    parser.add_argument("--eps", type=float, default=EPS_LIMIT, help="Projective error upper bound limit")
    args = parser.parse_args()
    verify(args.submission, eps_limit=args.eps)


if __name__ == "__main__":
    main()
