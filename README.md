# `fibonacci-anyon-braid-compiler-v1`

Single-qubit topological quantum gate compiler for the 3-anyon ($\tau\tau\tau \to \tau$) Fibonacci anyon fusion basis, compiling target $SU(2)$ unitaries into short braid words over $\{\sigma_1, \sigma_1^{-1}, \sigma_2, \sigma_2^{-1}\}$ while minimizing projective $SU(2)$ trace error $\epsilon$ and braid word length.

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

Run the residual MITM + deduplicated BFS solver (respecting `d_left, d_right <= 12`, `workers=2`, `chunk=250_000`):
```bash
python3 -m src.solve_residual 11 11 40 submissions/challenger_l2.json
python3 -m src.solve_residual 12 12 56 submissions/challenger_l3.json
```

## Verified Results

All results below were verified directly with `python3 check.py`:

| Submission | `MAX_LEN` | `TOTAL_LEN` | `MAX_EPS` | Verified Tier | Notes |
| :--- | :---: | :---: | :---: | :---: | :--- |
| [baseline.json](submissions/baseline.json) | 18 | 128 | `2.986209e-02` | `L0` | Direct MITM (`d=9, 9`) |
| [challenger_l1.json](submissions/challenger_l1.json) | 26 | 206 | `2.670972e-03` | `L1` | Direct MITM (`d=12, 14`) |
| [challenger_l2.json](submissions/challenger_l2.json) | 36 | 280 | `6.047035e-04` | `L2` | 7/8 targets $\le 3.18 \times 10^{-4}$; `X` at exhaustive `len <= 40` minimum `6.047035e-04` |
| [challenger_l3.json](submissions/challenger_l3.json) | 54 | 422 | `4.821090e-05` | `L3` | Residual MITM + deduplicated BFS (`d=12, 12`, `max_len=56`) |

### Per-Target Breakdown for `challenger_l3.json` (`TIER=L3`)

| Target | Length | Projective Error $\epsilon$ |
| :--- | :---: | :---: |
| `H` | 52 | `2.606850e-05` |
| `T` | 52 | `4.484711e-05` |
| `X` | 52 | `5.906257e-06` |
| `R_phi` | 54 | `4.292681e-05` |
| `U_seed_0` | 54 | `4.772374e-05` |
| `U_seed_1` | 50 | `4.806119e-05` |
| `U_seed_2` | 54 | `2.025892e-05` |
| `U_seed_3` | 54 | `4.821090e-05` |

## References

- A. Yu. Kitaev, *Ann. Phys.* **303**, 2–30 (2003), `arXiv:quant-ph/9707021`, `doi:10.1016/S0003-4916(02)00018-0`
- N. E. Bonesteel, L. Hormozi, G. Zikos, and S. H. Simon, *Phys. Rev. Lett.* **95**, 140503 (2005), `arXiv:quant-ph/0505065`, `doi:10.1103/PhysRevLett.95.140503`
- L. Hormozi, G. Zikos, N. E. Bonesteel, and S. H. Simon, *Phys. Rev. B* **75**, 165310 (2007), `arXiv:quant-ph/0610111`, `doi:10.1103/PhysRevB.75.165310`

---
Contributor: Demetrio Belenky | Independent researcher | radiatus-generis | solver
