# Specification: `fibonacci-anyon-braid-compiler-v2`

## 1. Fibonacci Anyon Fusion Basis
We encode a single topological qubit in the 2-dimensional fusion space $V_{\tau\tau\tau}^{\tau}$ of three Fibonacci anyons ($\tau \times \tau = 1 \oplus \tau$) with total topological charge $\tau$. The orthonormal computational basis is:
- $|0\rangle = |((\tau,\tau)_1, \tau)_\tau\rangle$
- $|1\rangle = |((\tau,\tau)_\tau, \tau)_\tau\rangle$

Let $\phi = \frac{1 + \sqrt{5}}{2}$ be the golden ratio. The $F$-matrix changing between the two associativity trees is:
$$F = \begin{pmatrix} \phi^{-1} & \phi^{-1/2} \\ \phi^{-1/2} & -\phi^{-1} \end{pmatrix}$$

## 2. Elementary Braid Generators & Exact $\mathbb{Z}[\zeta_{10}]$ Representation
The braid group $B_3$ acts on $V_{\tau\tau\tau}^{\tau}$ via two elementary generators $\sigma_1, \sigma_2$ and their inverses $\sigma_1^{-1}, \sigma_2^{-1}$:
$$\sigma_1 = \begin{pmatrix} e^{-4\pi i / 5} & 0 \\ 0 & e^{3\pi i / 5} \end{pmatrix}, \qquad \sigma_2 = F \sigma_1 F$$

In submissions, generator IDs are encoded as integers:
- `0`: $\sigma_1$ (`s1`)
- `1`: $\sigma_1^{-1}$ (`s1_inv`)
- `2`: $\sigma_2$ (`s2`)
- `3`: $\sigma_2^{-1}$ (`s2_inv`)

Let $\zeta_{10} = e^{i\pi/5}$ (with $\zeta_{10}^5 = -1$, $\Phi_{10}(\zeta_{10}) = \zeta_{10}^4 - \zeta_{10}^3 + \zeta_{10}^2 - \zeta_{10} + 1 = 0$, and $\phi = 1 + \zeta_{10}^2 - \zeta_{10}^3 \in \mathbb{Z}[\zeta_{10}]$). Every braid word $w = [g_0, \dots, g_{L-1}]$ evaluates **algebraically and exactly** over $\mathbb{Z}[\zeta_{10}]$ to:
$$M(w) = \begin{pmatrix} a & b\,\phi^{-1/2} \\ c\,\phi^{-1/2} & d \end{pmatrix}, \qquad a, b, c, d \in \mathbb{Z}[\zeta_{10}], \qquad \det M(w) = \zeta_{10}^{-\text{exp\_sum}(w)}$$
and is normalized to $SU(2)$ via $U(w) = \zeta_{20}^{\text{exp\_sum}(w)} M(w)$, where $\zeta_{20} = e^{i\pi/10}$.

## 3. Certified Projective $SU(2)$ Trace Error
For a compiled unitary $U_{\text{braid}} \in SU(2)$ and explicit target $U_{\text{target}} \in SU(2)$, global phase is factored out via the projective trace error:
$$\epsilon(U_{\text{braid}}, U_{\text{target}}) = \sqrt{\max\!\left(0,\; 1 - \frac{1}{2}\min\!\left(2,\; \left|\operatorname{Tr}\!\left(U_{\text{braid}}^\dagger U_{\text{target}}\right)\right|\right)\right)}$$

[check.py](check.py) evaluates $U(w)$ using exact integer arithmetic in $\mathbb{Z}[\zeta_{10}]$ (asserting exact unitarity and determinant), converts to `mpmath.iv` complex intervals at 80 decimal digits of precision, and checks the **certified interval upper bound** $\epsilon_{\text{upper}}(w_i, U_i)$ against the target threshold.

## 4. Explicit Self-Contained Target Set
All 8 canonical single-qubit $SU(2)$ targets are defined by closed-form algebraic/trigonometric formulas in [src/gates.py](src/gates.py) and pinned to 50 decimal digits in [targets.json](targets.json) (no PRNG seeds):

| Target | Exact $SU(2)$ Definition |
| :--- | :--- |
| `H` | $\frac{i}{\sqrt{2}}\begin{pmatrix} 1 & 1 \\ 1 & -1 \end{pmatrix}$ |
| `T` | $\operatorname{diag}(e^{-i\pi/8}, e^{i\pi/8}) = R_z(\pi/4)$ |
| `X` | $\begin{pmatrix} 0 & i \\ i & 0 \end{pmatrix}$ |
| `Rz_pi_3` | $\operatorname{diag}(e^{-i\pi/6}, e^{i\pi/6}) = R_z(\pi/3)$ |
| `R_phi` | $\cos(\pi/5) I - i\sin(\pi/5) X = R_x(2\pi/5)$ |
| `Ry_pi_4` | $\begin{pmatrix} \cos(\pi/8) & -\sin(\pi/8) \\ \sin(\pi/8) & \cos(\pi/8) \end{pmatrix} = R_y(\pi/4)$ |
| `H_T` | $H \cdot T \in SU(2)$ |
| `U_euler` | $R_z(\pi/7)\, R_y(\pi/5)\, R_z(\pi/11)$ |

## 5. Single Precisely Posed Unknown & Known Bounds
For each of the 8 explicit targets $U_i$ in order `(H, T, X, Rz_pi_3, R_phi, Ry_pi_4, H_T, U_euler)`, determine the minimal reduced braid word length $L^*_i(\epsilon)$ over $\{\sigma_1^{\pm 1}, \sigma_2^{\pm 1}\}$ such that some reduced word $w_i$ of length $L^*_i(\epsilon)$ satisfies $\epsilon(w_i, U_i) \le \epsilon$ at $\epsilon = 1.0 \times 10^{-8}$ (standard regime) or $\epsilon = 1.0 \times 10^{-10}$ (`L3` regime).

- **Verified KBS upper bounds:**
  - $\epsilon \le 1.0 \times 10^{-8}$ (`L2`, `submissions/challenger_l2.json`): $L^*_i \le (306, 101, 118, 101, 288, 317, 308, 310)$ (`TOTAL_LEN = 1849`, `MAX_LEN = 317`).
  - $\epsilon \le 1.0 \times 10^{-10}$ (`L3`, `submissions/challenger_l3.json`): $L^*_i \le (392, 124, 154, 114, 388, 396, 396, 390)$ (`TOTAL_LEN = 2354`, `MAX_LEN = 396`).
- **Known worst-case lower bound:** The only known worst-case lower bound is the simple counting/volume bound over at most $2 \cdot 3^L - 1$ reduced words of length $\le L$, which yields about $50$ generators at $\epsilon \le 10^{-8}$ and about $63$ generators at $\epsilon \le 10^{-10}$. Standard meet-in-the-middle (MITM) is computationally infeasible at the current upper-bound lengths on a 2 vCPU / 4 GB RAM machine.

## 6. Feasible Upper-Bound Milestone Tiers (`L0`–`L3`)
All submissions must use reduced words (no adjacent inverse cancellations) and pass exact $\mathbb{Z}[\zeta_{10}]$ + `mpmath.iv` verification in [check.py](check.py):

| Tier | `MAX_LEN` Limit | Certified $\epsilon_{\text{upper}}$ Limit | Method Profile |
| :--- | :---: | :---: | :--- |
| `L0` | $\le 460$ | $\le 1.0 \times 10^{-8}$ | Standard greedy KBS baseline |
| `L1` | $\le 340$ | $\le 1.0 \times 10^{-8}$ | KBS + multi-candidate + beam + peephole |
| `L2` | $\le 320$ | $\le 1.0 \times 10^{-8}$ | Deeper KBS + beam=8 + peephole |
| `L3` | $\le 410$ | $\le 1.0 \times 10^{-10}$ | Harder precision tier (`1e-10`) + peephole |

## 7. Unambiguous Judging Criteria

- **Construction win:** A reduced-word submission passing [check.py](check.py) at the stated tolerance ($\epsilon \le 1.0 \times 10^{-8}$ or $\epsilon \le 1.0 \times 10^{-10}$) with strictly smaller `TOTAL_LEN` across the 8 targets (`< 1849` at $10^{-8}$, or `< 2354` at $10^{-10}$), with `MAX_LEN` as tie-breaker (thresholds reflect the published KBS single-step $R_z(\phi)X$ method for `X`, `arXiv:1310.4150` Lemma 2 and Sec. V). Improving any single target's certified length $L_i$ strictly below its current upper bound also qualifies as a per-target upper-bound improvement.
- **Lower-bound win:** An explicit integer bound $b_i$ with a verifiable proof (e.g., exact/certified exhaustive pruning) that no reduced word of length strictly below $b_i$ achieves projective error $\le \epsilon$ for the named target $i$, strictly exceeding the $2 \cdot 3^L - 1$ counting bound ($\approx 50$ at $\epsilon \le 10^{-8}$ and $\approx 63$ at $\epsilon \le 10^{-10}$).
