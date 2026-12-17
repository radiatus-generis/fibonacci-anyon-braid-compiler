# Specification: `fibonacci-anyon-braid-compiler-v1`

## 1. Fibonacci Anyon Fusion Basis
We encode a single topological qubit in the 2-dimensional fusion space $V_{\tau\tau\tau}^{\tau}$ of three Fibonacci anyons ($\tau \times \tau = 1 \oplus \tau$) with total topological charge $\tau$. The orthonormal computational basis is:
- $|0\rangle = |((\tau,\tau)_1, \tau)_\tau\rangle$
- $|1\rangle = |((\tau,\tau)_\tau, \tau)_\tau\rangle$

Let $\phi = \frac{1 + \sqrt{5}}{2}$ be the golden ratio. The $F$-matrix changing between the two associativity trees is:
$$F = \begin{pmatrix} \phi^{-1} & \phi^{-1/2} \\ \phi^{-1/2} & -\phi^{-1} \end{pmatrix}$$

## 2. Elementary Braid Generators
The braid group $B_3$ acts on $V_{\tau\tau\tau}^{\tau}$ via two elementary generators $\sigma_1, \sigma_2$ and their inverses $\sigma_1^{-1}, \sigma_2^{-1}$:
$$\sigma_1 = \begin{pmatrix} e^{-4\pi i / 5} & 0 \\ 0 & e^{3\pi i / 5} \end{pmatrix}, \qquad \sigma_2 = F \sigma_1 F$$

In submissions, generator IDs are encoded as integers:
- `0`: $\sigma_1$ (`s1`)
- `1`: $\sigma_1^{-1}$ (`s1_inv`)
- `2`: $\sigma_2$ (`s2`)
- `3`: $\sigma_2^{-1}$ (`s2_inv`)

A braid word $w = [g_0, g_1, \dots, g_{L-1}]$ evaluates to:
$$U(w) = \text{to\_su2}\!\left(\prod_{k=0}^{L-1} G_{g_k}\right), \qquad \text{to\_su2}(M) = \frac{M}{\sqrt{\det M}} \in SU(2)$$

## 3. Projective $SU(2)$ Trace Error
For a compiled unitary $U_{\text{braid}} \in SU(2)$ and target $U_{\text{target}} \in SU(2)$, global phase is factored out via the projective trace error:
$$\epsilon(U_{\text{braid}}, U_{\text{target}}) = \sqrt{\max\!\left(0,\; 1 - \frac{1}{2}\min\!\left(2,\; \left|\operatorname{Tr}\!\left(U_{\text{braid}}^\dagger U_{\text{target}}\right)\right|\right)\right)}$$

## 4. Deterministic Target Set
All targets are normalized to $SU(2)$ via `to_su2` in [src/gates.py](src/gates.py):
- `H`: Hadamard gate $\frac{1}{\sqrt{2}}\begin{pmatrix}1 & 1 \\ 1 & -1\end{pmatrix}$
- `T`: $\pi/8$ phase gate $\operatorname{diag}(e^{-i\pi/8}, e^{i\pi/8})$
- `X`: Pauli-$X$ gate $\begin{pmatrix}0 & 1 \\ 1 & 0\end{pmatrix}$
- `R_phi`: $X$-rotation $\cos(\pi/5) I - i\sin(\pi/5) X$
- `U_seed_0` .. `U_seed_3`: Four deterministic Haar-random $SU(2)$ unitaries generated via QR decomposition of complex Ginibre matrices seeded with `np.random.PCG64(20261216 + k)` for $k \in \{0, 1, 2, 3\}$.

## 5. Milestone Tiers
A submission passes tier $T$ if $\max_i |w_i| \le L_{\max}$ and $\max_i \epsilon_i \le \epsilon_{\max}$ across all 8 targets:

| Tier | `MAX_LEN` Limit | `MAX_EPS` Limit |
| :--- | :---: | :---: |
| `L0` | $\le 18$ | $\le 5.0 \times 10^{-2}$ |
| `L1` | $\le 28$ | $\le 5.0 \times 10^{-3}$ |
| `L2` | $\le 40$ | $\le 5.0 \times 10^{-4}$ |
| `L3` | $\le 56$ | $\le 5.0 \times 10^{-5}$ |
