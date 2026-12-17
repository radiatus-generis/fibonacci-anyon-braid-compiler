# Copyright 2026 Demetrio Belenky (radiatus-generis)
# SPDX-License-Identifier: Apache-2.0
"""CLI driver for KBS + peephole braid compilation."""
from __future__ import annotations

import argparse
import json
import time
import mpmath as mp
from mpmath import iv

from src.gates import get_targets_mp, load_targets_iv
from src.kbs import build_psu2_peephole_index, compile_target_kbs
from src.zomega import eval_word_exact, exact_mat_to_su2_iv, projective_error_iv


def main() -> None:
    parser = argparse.ArgumentParser(description="Compile all 8 targets with KBS pipeline.")
    parser.add_argument("--eps", type=float, default=1.0e-8, help="Target projective error bound")
    parser.add_argument("--cands", type=int, default=1, help="Number of prime-norm candidates per R_z")
    parser.add_argument("--beam", type=int, default=1, help="Beam width for exact KBS synthesis")
    parser.add_argument("--box", type=int, default=3, help="LLL box radius")
    parser.add_argument("--peephole", action="store_true", help="Enable exact PSU(2) peephole optimization")
    parser.add_argument("-o", "--output", required=True, help="Output JSON path")
    args = parser.parse_args()

    iv.dps = 80
    targets_mp = get_targets_mp(dps=80)
    targets_iv = load_targets_iv()
    psu2_index = build_psu2_peephole_index(max_len=6) if args.peephole else None

    braids: dict[str, list[int]] = {}
    stats: dict[str, dict] = {}
    eps_mp = mp.mpf(str(args.eps))

    for name, U in targets_mp.items():
        t0 = time.perf_counter()
        w = compile_target_kbs(
            U,
            eps_mp,
            max_candidates=args.cands,
            beam_width=args.beam,
            box_radius=args.box,
            psu2_index=psu2_index,
        )
        dt = time.perf_counter() - t0
        M, exp_sum = eval_word_exact(w)
        U_b = exact_mat_to_su2_iv(M, exp_sum)
        _, eps_hi = projective_error_iv(U_b, targets_iv[name])
        braids[name] = w
        stats[name] = {
            "len": len(w),
            "eps_upper": float(eps_hi),
            "runtime_s": round(dt, 4),
        }
        print(f"{name:10s} | len={len(w):4d} | eps_upper={float(eps_hi):.6e} | time={dt:.3f}s")

    payload = {
        "problem": "fibonacci-anyon-braid-compiler-v2",
        "contributor": "Demetrio Belenky | Independent researcher | radiatus-generis | solver",
        "params": {
            "method": "kbs_lll_exact" + ("_peephole" if args.peephole else ""),
            "eps_target": args.eps,
            "max_candidates": args.cands,
            "beam_width": args.beam,
            "box_radius": args.box,
            "peephole": args.peephole,
        },
        "stats": stats,
        "braids": braids,
    }
    with open(args.output, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
