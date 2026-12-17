# `fibonacci-anyon-braid-compiler-v2`

Single-qubit topological quantum gate compiler for the 3-anyon ($\tau\tau\tau \to \tau$) Fibonacci anyon fusion basis in the high-precision ($\epsilon \le 10^{-8}$ and $\epsilon \le 10^{-10}$) number-theoretic regime.

## Overview

In the $\epsilon \le 10^{-8}$ regime, minimal braid lengths exceed $100$ generators for axial rotations and $300+$ generators for general $SU(2)$ gates, placing standard meet-in-the-middle (MITM) completely out of reach on a 2 vCPU / 4 GB RAM machine. This benchmark provides:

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
| [baseline.json](submissions/baseline.json) | 436 | 2785 | `9.416988e-09` | `L0` | Standard greedy KBS (`cands=1, beam=1`) |
| [challenger_l1.json](submissions/challenger_l1.json) | 324 | 2079 | `9.416988e-09` | `L1` | KBS + `cands=4, beam=3` + peephole |
| [challenger_l2.json](submissions/challenger_l2.json) | 317 | 2044 | `8.372794e-09` | `L2` | KBS + `cands=25, beam=8` + peephole |
| [challenger_l3.json](submissions/challenger_l3.json) | 396 | 2567 | `9.318513e-11` | `L3` | Harder `1e-10` tier (`cands=10, beam=4` + peephole) |

## References

- V. Kliuchnikov, A. Bocharov, and K. M. Svore, *Phys. Rev. Lett.* **112**, 140504 (2014), `arXiv:1310.4150`
- A. Yu. Kitaev, *Ann. Phys.* **303**, 2–30 (2003), `arXiv:quant-ph/9707021`
- N. E. Bonesteel, L. Hormozi, G. Zikos, and S. H. Simon, *Phys. Rev. Lett.* **95**, 140503 (2005), `arXiv:quant-ph/0505065`
- L. Hormozi, G. Zikos, N. E. Bonesteel, and S. H. Simon, *Phys. Rev. B* **75**, 165310 (2007), `arXiv:quant-ph/0610111`

---
Tools used: Python, NumPy, SciPy, mpmath, Gemini 4 (via Antigravity CLI).

Contributor: Demetrio Belenky | Independent researcher | radiatus-generis | solver
