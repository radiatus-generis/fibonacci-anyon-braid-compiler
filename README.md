# `fibonacci-anyon-braid-compiler-v1`

Single-qubit topological quantum gate compiler for the 3-anyon ($\tau\tau\tau \to \tau$) Fibonacci anyon fusion basis.

## Problem Statement

For each of the 8 deterministic target $SU(2)$ unitaries $U_i$ (`H`, `T`, `X`, `R_phi`, `U_seed_0`..`U_seed_3`), determine the exact minimal reduced braid word length $L^*_i$ over $\{\sigma_1, \sigma_1^{-1}, \sigma_2, \sigma_2^{-1}\}$ such that some reduced word $w_i$ of length $L^*_i$ satisfies projective trace error $\epsilon(w_i, U_i) \le 5 \times 10^{-5}$.

- **Definite answer**: the exact 8-tuple $(L^*_1, \dots, L^*_8)$ (with derived $\max_i L^*_i$ and $\sum_i L^*_i$).
- **Feasible upper-bound milestones vs. full resolution**: `check.py` verifies reduced-word upper bounds $L^*_i \le |w_i|$ satisfying $\epsilon \le 5 \times 10^{-5}$ and ranks valid submissions strictly along 1D `MAX_LEN` $= \max_i |w_i|$ (tie-breaker: `TOTAL_LEN` $= \sum_i |w_i|$) across tiers `L0`–`L3`. Full exact resolution additionally requires a checkable lower-bound certificate (e.g., exhaustive reduced-word MITM enumeration with rigorous floating-point margin and high-precision checks of borderline hits) proving no shorter word exists.

See [SPEC.md](SPEC.md) for the formal mathematical specification and [problem.yaml](problem.yaml) for OpenRSI metadata and tier thresholds.

## Quickstart

Build the C meet-in-the-middle (MITM) table generator:
```bash
gcc -O3 -shared -fPIC src/mitm.c -o src/libmitm.so -lm
```

Verify any submission JSON with the deterministic verifier:
```bash
python3 check.py submissions/baseline.json
python3 check.py submissions/challenger_l1.json
python3 check.py submissions/challenger_l2.json
python3 check.py submissions/challenger_l3.json
```

Run the residual MITM + deduplicated BFS solver (`workers=1`, `chunk=250_000`):
```bash
python3 -m src.solve_residual 9 9 92 submissions/baseline.json
python3 -m src.solve_residual 10 10 76 submissions/challenger_l1.json
python3 -m src.solve_residual 11 11 64 submissions/challenger_l2.json
python3 -m src.solve_residual 12 12 56 submissions/challenger_l3.json
```

## Verified Upper-Bound Results

All results below satisfy $\epsilon \le 5 \times 10^{-5}$ with reduced words on all 8 targets and were verified directly with `python3 check.py`:

| Submission | `MAX_LEN` | `TOTAL_LEN` | `MAX_EPS` | Verified Tier | Notes |
| :--- | :---: | :---: | :---: | :---: | :--- |
| [baseline.json](submissions/baseline.json) | 92 | 723 | `4.806348e-05` | `L0` | Residual MITM + BFS (`d=9, 9`, `max_len=92`) |
| [challenger_l1.json](submissions/challenger_l1.json) | 76 | 592 | `4.598371e-05` | `L1` | Residual MITM + BFS (`d=10, 10`, `max_len=76`) |
| [challenger_l2.json](submissions/challenger_l2.json) | 64 | 509 | `4.872222e-05` | `L2` | Residual MITM + BFS (`d=11, 11`, `max_len=64`) |
| [challenger_l3.json](submissions/challenger_l3.json) | 54 | 422 | `4.821090e-05` | `L3` | Residual MITM + BFS (`d=12, 12`, `max_len=56`) |

### Per-Target Certified Upper Bounds for `challenger_l3.json` (`TIER=L3`)

| Target | Length ($\|w_i\|$) | Certified Bound | Projective Error $\epsilon$ |
| :--- | :---: | :---: | :---: |
| `H` | 52 | $L^*_{\text{H}} \le 52$ | `2.606850e-05` |
| `T` | 52 | $L^*_{\text{T}} \le 52$ | `4.484711e-05` |
| `X` | 52 | $L^*_{\text{X}} \le 52$ | `5.906257e-06` |
| `R_phi` | 54 | $L^*_{R_\phi} \le 54$ | `4.292681e-05` |
| `U_seed_0` | 54 | $L^*_{0} \le 54$ | `4.772374e-05` |
| `U_seed_1` | 50 | $L^*_{1} \le 50$ | `4.806119e-05` |
| `U_seed_2` | 54 | $L^*_{2} \le 54$ | `2.025892e-05` |
| `U_seed_3` | 54 | $L^*_{3} \le 54$ | `4.821090e-05` |

## References

- A. Yu. Kitaev, *Ann. Phys.* **303**, 2–30 (2003), `arXiv:quant-ph/9707021`, `doi:10.1016/S0003-4916(02)00018-0`
- N. E. Bonesteel, L. Hormozi, G. Zikos, and S. H. Simon, *Phys. Rev. Lett.* **95**, 140503 (2005), `arXiv:quant-ph/0505065`, `doi:10.1103/PhysRevLett.95.140503`
- L. Hormozi, G. Zikos, N. E. Bonesteel, and S. H. Simon, *Phys. Rev. B* **75**, 165310 (2007), `arXiv:quant-ph/0610111`, `doi:10.1103/PhysRevB.75.165310`

---
Contributor: Demetrio Belenky | Independent researcher | radiatus-generis | solver
