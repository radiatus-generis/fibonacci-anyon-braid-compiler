# `fibonacci-anyon-braid-compiler-v2`

Single-qubit topological quantum gate compiler for the 3-anyon ($\tau\tau\tau \to \tau$) Fibonacci anyon fusion basis in the high-precision ($\epsilon \le 10^{-8}$ and $\epsilon \le 10^{-10}$) number-theoretic regime.

## Overview

In the high-precision ($\epsilon \le 10^{-8}$ and $\epsilon \le 10^{-10}$) regime, the only known worst-case lower bound on minimal reduced braid length $L^*_i$ is the simple counting/volume bound over at most $2 \cdot 3^L - 1$ reduced words of length $\le L$ (about $50$ generators at $\epsilon \le 10^{-8}$ and about $63$ generators at $\epsilon \le 10^{-10}$). Our Kliuchnikov–Bocharov–Svore (KBS) pipeline establishes the following verified **upper bounds** in target order `(H, T, X, Rz_pi_3, R_phi, Ry_pi_4, H_T, U_euler)`:

- At $\epsilon \le 10^{-8}$ (`L2`, `submissions/challenger_l2.json`): $L^*_i \le (306, 101, 118, 101, 288, 317, 308, 310)$ (`TOTAL_LEN = 1849`, `MAX_LEN = 317`).
- At $\epsilon \le 10^{-10}$ (`L3`, `submissions/challenger_l3.json`): $L^*_i \le (392, 124, 154, 114, 388, 396, 396, 390)$ (`TOTAL_LEN = 2354`, `MAX_LEN = 396`).

Standard meet-in-the-middle (MITM) search cannot reach these upper-bound lengths on a 2 vCPU / 4 GB RAM machine. This benchmark provides:

- **Explicit, self-contained targets** in [targets.json](targets.json) (50-digit pinned values) and [src/gates.py](src/gates.py) (closed-form `mpmath` definitions): `H`, `T`, `X`, `Rz_pi_3`, `R_phi`, `Ry_pi_4`, `H_T`, `U_euler`.
- **Exact algebraic + interval verifier** in [check.py](check.py) using [src/zomega.py](src/zomega.py) ($\mathbb{Z}[\zeta_{10}]$ exact integer ring arithmetic + `mpmath.iv` 80-digit certified error upper bounds).
- **Number-theoretic KBS compilation pipeline** in [src/kbs.py](src/kbs.py) and [src/solve_kbs.py](src/solve_kbs.py) following Kliuchnikov–Bocharov–Svore (*PRL* **112**, 140504, `arXiv:1310.4150`), using 4D `mpmath`-LLL candidate search, prime-norm solving in $\mathbb{Z}[\phi] \subset \mathbb{Z}[\zeta_{10}]$, exact KBS reduction (greedy or beam search), and exact $PSU(2)$ peephole optimization.

See [SPEC.md](SPEC.md) for the formal specification and [problem.yaml](problem.yaml) for metadata and tier thresholds.

## Quickstart

Verify all 4 submissions with the exact algebraic + interval verifier:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 check.py submissions/baseline.json
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 check.py submissions/challenger_l1.json
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 check.py submissions/challenger_l2.json
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 check.py submissions/challenger_l3.json
```

Reproduce any tier with the single-threaded KBS solver:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -m src.solve_kbs --eps 1e-8 --cands 1 --beam 1 --box 3 -o submissions/baseline.json
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -m src.solve_kbs --eps 1e-8 --cands 4 --beam 3 --box 3 --peephole -o submissions/challenger_l1.json
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -m src.solve_kbs --eps 1e-8 --cands 25 --beam 8 --box 4 --peephole -o submissions/challenger_l2.json
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -m src.solve_kbs --eps 1e-10 --cands 10 --beam 4 --box 4 --peephole -o submissions/challenger_l3.json
```

## Verified Results Summary

| Submission | `MAX_LEN` | `TOTAL_LEN` | `MAX_EPS_UPPER` | Verified Tier | Notes |
| :--- | :---: | :---: | :---: | :---: | :--- |
| [baseline.json](submissions/baseline.json) | 436 | 2526 | `9.416988e-09` | `L0` | Standard greedy KBS + direct $R_z(\phi)X$ (`cands=1, beam=1`) |
| [challenger_l1.json](submissions/challenger_l1.json) | 324 | 1876 | `9.416988e-09` | `L1` | KBS + direct $R_z(\phi)X$ + `cands=4, beam=3` + peephole |
| [challenger_l2.json](submissions/challenger_l2.json) | 317 | 1849 | `8.372794e-09` | `L2` | KBS + direct $R_z(\phi)X$ + `cands=25, beam=8` + peephole |
| [challenger_l3.json](submissions/challenger_l3.json) | 396 | 2354 | `9.318513e-11` | `L3` | Harder `1e-10` tier (`cands=10, beam=4` + peephole) |

## Success Criteria

A submission or proof qualifies as a win under either of the following unambiguous criteria:

- **Construction win:** A reduced-word submission passing [check.py](check.py) at the stated tolerance ($\epsilon \le 10^{-8}$ or $\epsilon \le 10^{-10}$) with strictly smaller `TOTAL_LEN` across the 8 targets (`< 1849` at $10^{-8}$, or `< 2354` at $10^{-10}$), using `MAX_LEN` as tie-breaker (where thresholds reflect the published KBS single-step $R_z(\phi)X$ method for `X`, `arXiv:1310.4150` Lemma 2 and Sec. V). Improving any single target's certified length $L_i$ strictly below its current upper bound also qualifies as a per-target upper-bound improvement.
- **Lower-bound win:** An explicit integer bound $b_i$ together with a verifiable proof (e.g., exact/certified exhaustive pruning) that no reduced word of length strictly below $b_i$ achieves projective error $\le \epsilon$ for the named target $i$, strictly exceeding the simple counting bound ($\approx 50$ at $\epsilon \le 10^{-8}$ and $\approx 63$ at $\epsilon \le 10^{-10}$).

## References

- V. Kliuchnikov, A. Bocharov, and K. M. Svore, *Phys. Rev. Lett.* **112**, 140504 (2014), `arXiv:1310.4150`
- A. Yu. Kitaev, *Ann. Phys.* **303**, 2–30 (2003), `arXiv:quant-ph/9707021`
- N. E. Bonesteel, L. Hormozi, G. Zikos, and S. H. Simon, *Phys. Rev. Lett.* **95**, 140503 (2005), `arXiv:quant-ph/0505065`
- L. Hormozi, G. Zikos, N. E. Bonesteel, and S. H. Simon, *Phys. Rev. B* **75**, 165310 (2007), `arXiv:quant-ph/0610111`

---
Tools used: Python, NumPy, SciPy, mpmath, Gemini 4 (via Antigravity CLI).

Contributor: Demetrio Belenky | Independent researcher | radiatus-generis | solver
