# Copyright 2026 Demetrio Belenky (radiatus-generis)
# SPDX-License-Identifier: Apache-2.0
"""Kliuchnikov-Bocharov-Svore (PRL 112, 140504 / arXiv:1310.4150) style
number-theoretic braid compilation pipeline + peephole/local optimization.
"""
from __future__ import annotations

import math
import mpmath as mp

from src.zomega import (
    EXACT_GENS,
    EXACT_ID,
    ExactMat,
    ONE_Z,
    PHI_INV_Z,
    PHI_Z,
    W_POW,
    ZERO_Z,
    ZOmega,
    eval_word_exact,
    mat_mul_exact,
    verify_exact_unitarity,
    z_add,
    z_conj,
    z_galois3,
    z_mul,
    z_neg,
    z_sub,
    z_to_zphi,
)

# Precompute cos/sin for abs2_gal3 fast float evaluation
_W1_RE = math.cos(math.pi / 5.0)
_W1_IM = math.sin(math.pi / 5.0)
_W1_POW_RE = [math.cos(k * math.pi / 5.0) for k in range(4)]
_W1_POW_IM = [math.sin(k * math.pi / 5.0) for k in range(4)]

# Exact F braid in <s1, s2>: F_braid = [0, 2, 0] = s1 * s2 * s1 (length 3)
F_BRAID_WORD = [0, 2, 0]


def _abs2_gal3_fast(x: ZOmega) -> float:
    g0, g1, g2, g3 = z_galois3(x)
    re = g0 + g1 * _W1_POW_RE[1] + g2 * _W1_POW_RE[2] + g3 * _W1_POW_RE[3]
    im = g1 * _W1_POW_IM[1] + g2 * _W1_POW_IM[2] + g3 * _W1_POW_IM[3]
    return re * re + im * im


def _lll_reduce_mp(B_mp: list[list[mp.mpf]], delta: mp.mpf = mp.mpf("0.75")) -> tuple[list[list[mp.mpf]], list[list[int]]]:
    """4x4 (or nxn) LLL lattice basis reduction tracking exact unimodular integer matrix U."""
    n = len(B_mp)
    m = len(B_mp[0])
    B = [list(row) for row in B_mp]
    U = [[1 if i == j else 0 for j in range(n)] for i in range(n)]

    def dot(a: list[mp.mpf], b: list[mp.mpf]) -> mp.mpf:
        return sum(x * y for x, y in zip(a, b))

    def gs(B_cur: list[list[mp.mpf]]):
        ortho = []
        mu = [[mp.mpf(0)] * n for _ in range(n)]
        norms = [mp.mpf(0)] * n
        for i in range(n):
            v = list(B_cur[i])
            for j in range(i):
                mu[i][j] = dot(B_cur[i], ortho[j]) / norms[j]
                v = [v[k] - mu[i][j] * ortho[j][k] for k in range(m)]
            ortho.append(v)
            norms[i] = dot(v, v)
        return ortho, mu, norms

    ortho, mu, norms = gs(B)
    k = 1
    while k < n:
        for j in range(k - 1, -1, -1):
            if abs(mu[k][j]) > mp.mpf("0.5"):
                q = int(mp.nint(mu[k][j]))
                if q != 0:
                    B[k] = [B[k][l] - q * B[j][l] for l in range(m)]
                    U[k] = [U[k][l] - q * U[j][l] for l in range(n)]
                    ortho, mu, norms = gs(B)
        if norms[k] >= (delta - mu[k][k - 1] ** 2) * norms[k - 1]:
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            U[k], U[k - 1] = U[k - 1], U[k]
            ortho, mu, norms = gs(B)
            k = max(k - 1, 1)
    return B, U


def _is_prime(n: int) -> bool:
    if n < 2:
        return False
    for d in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == d:
            return True
        if n % d == 0:
            return False
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23):
        if a >= n:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _solve_norm_prime(a: int, b: int, p: int) -> ZOmega | None:
    """Find v in Z[zeta_10] with |v|^2 = a + b*phi, where N(a + b*phi) = p is prime (p % 10 == 1)."""
    r = None
    for g in range(2, p):
        t = pow(g, (p - 1) // 10, p)
        if pow(t, 5, p) == p - 1 and (t + 1) % p != 0:
            for e in (1, 3, 7, 9):
                cand = pow(t, e, p)
                if (a + b * (cand - pow(cand, 4, p))) % p == 0:
                    r = cand
                    break
            if r is not None:
                break
    if r is None:
        return None

    ideal_int = [
        [p, 0, 0, 0],
        [-r % p, 1, 0, 0],
        [-(r * r) % p, 0, 1, 0],
        [-(r * r * r) % p, 0, 0, 1],
    ]
    x_val = a + b * mp.phi
    x_bul = a + b * (1 - mp.phi)
    s1 = 1 / mp.sqrt(x_val)
    s3 = 1 / mp.sqrt(x_bul)
    B_mp = []
    for row in ideal_int:
        z1 = sum(row[j] * mp.exp(1j * j * mp.pi / 5) for j in range(4))
        z3 = sum(row[j] * mp.exp(3j * j * mp.pi / 5) for j in range(4))
        B_mp.append([z1.real * s1, z1.imag * s1, z3.real * s3, z3.imag * s3])
    _, U = _lll_reduce_mp(B_mp)
    target = z_add((a, 0, 0, 0), z_mul((b, 0, 0, 0), PHI_Z))
    for i in range(4):
        v = tuple(sum(U[i][k] * ideal_int[k][j] for k in range(4)) for j in range(4))
        if z_mul(v, z_conj(v)) == target:
            return v  # type: ignore[return-value]
    return None


def _exact_synthesize_matrix(
    u: ZOmega,
    v: ZOmega,
    k_parity: int,
    beam_width: int = 1,
) -> list[int]:
    """Exact KBS reduction of M(u, v, k_parity) into a reduced word over {0,1,2,3}."""
    det_w = W_POW[(-k_parity) % 10]
    M: ExactMat = (
        u,
        z_neg(z_mul(det_w, z_conj(v))),
        v,
        z_mul(det_w, z_conj(u)),
    )
    verify_exact_unitarity(M, k_parity)

    # Precompute left-peel macro-steps: (s2_idx, m, left_mat, inverse_gens_for_word)
    # If L * M = M_next, then M = L^{-1} * M_next.
    # Here L = s2_g * s1^m, so L^{-1} = s1^{-m} * s2_g^{-1}.
    macro_moves: list[tuple[ExactMat, list[int]]] = []
    for s2_idx in (2, 3):
        s2_inv_idx = s2_idx ^ 1
        for m in range(-4, 6):
            # Build L = s2_g * s1^m
            L = EXACT_ID
            for _ in range(abs(m)):
                L = mat_mul_exact(EXACT_GENS[0 if m > 0 else 1], L)
            L = mat_mul_exact(EXACT_GENS[s2_idx], L)
            # Build L^{-1} = s1^{-m} * s2_g^{-1}
            inv_seq = ([1 if m > 0 else 0] * abs(m)) + [s2_inv_idx]
            macro_moves.append((L, inv_seq))

    # Beam state: (abs2_gal3, word_len, M, prefix_word)
    beam: list[tuple[float, int, ExactMat, list[int]]] = [
        (_abs2_gal3_fast(M[0]), 0, M, [])
    ]
    solved: list[tuple[int, ExactMat, list[int]]] = []

    max_steps = 300
    for _ in range(max_steps):
        next_beam: list[tuple[float, int, ExactMat, list[int]]] = []
        seen: set[ExactMat] = set()
        for cur_norm, cur_len, cur_M, cur_word in beam:
            if cur_M[2] == ZERO_Z:
                solved.append((cur_len, cur_M, cur_word))
                continue
            for L, inv_seq in macro_moves:
                M_next = mat_mul_exact(L, cur_M)
                val = _abs2_gal3_fast(M_next[0])
                if val < cur_norm - 1e-9:
                    if M_next not in seen:
                        seen.add(M_next)
                        next_beam.append((val, cur_len + len(inv_seq), M_next, cur_word + inv_seq))
        if solved:
            break
        if not next_beam:
            raise RuntimeError("KBS exact synthesis got stuck")
        if beam_width == 1:
            # Greedy KBS: minimize |gal3(u)|^2
            next_beam.sort(key=lambda t: t[0])
            beam = next_beam[:1]
        else:
            # Beam search: balance |gal3(u)|^2 and word length
            next_beam.sort(key=lambda t: (t[0] * (1.0 + 0.02 * t[1])))
            beam = next_beam[:beam_width]

    if not solved:
        # Check if any beam element reached v == 0
        for cur_norm, cur_len, cur_M, cur_word in beam:
            if cur_M[2] == ZERO_Z:
                solved.append((cur_len, cur_M, cur_word))
    if not solved:
        raise RuntimeError("KBS exact synthesis exceeded max_steps")

    best_word: list[int] | None = None
    for _, diag_M, prefix_word in solved:
        # Match diag_M against +- s1^m (m in -4..5)
        tail: list[int] | None = None
        for m in range(-4, 6):
            T_mat = EXACT_ID
            g_id = 0 if m > 0 else 1
            for _ in range(abs(m)):
                T_mat = mat_mul_exact(T_mat, EXACT_GENS[g_id])
            # Match up to any 10th root of unity global phase w^k (trivial in PSU(2))
            matched = False
            for k in range(10):
                wk = W_POW[k]
                if diag_M == (z_mul(wk, T_mat[0]), ZERO_Z, ZERO_Z, z_mul(wk, T_mat[3])):
                    tail = [g_id] * abs(m)
                    matched = True
                    break
            if matched:
                break
        if tail is None:
            continue
        full = reduce_word(prefix_word + tail)
        if best_word is None or len(full) < len(best_word):
            best_word = full

    if best_word is None:
        raise RuntimeError("Failed to match diagonal remainder to power of sigma_1")
    return best_word


def reduce_word(word: list[int]) -> list[int]:
    """Cancel adjacent inverses and reduce runs of length >= 6 using g^10 = I."""
    changed = True
    w = list(word)
    while changed:
        changed = False
        stack: list[int] = []
        for g in w:
            if stack and (stack[-1] ^ 1) == g:
                stack.pop()
                changed = True
            else:
                stack.append(g)
        # Reduce runs of identical generator of length >= 6 (since g^10 = I in PSU(2))
        out: list[int] = []
        i = 0
        while i < len(stack):
            j = i + 1
            while j < len(stack) and stack[j] == stack[i]:
                j += 1
            run = j - i
            if run >= 6:
                rem = 10 - (run % 10)
                if rem < run:
                    out.extend([stack[i] ^ 1] * rem)
                    changed = True
                else:
                    out.extend(stack[i:j])
            else:
                out.extend(stack[i:j])
            i = j
        w = out
    return w


def _synthesize_single_norm_step(
    rot_fn,
    norm_rhs_fn,
    uv_order_fn,
    eps_target: mp.mpf,
    max_candidates: int = 1,
    beam_width: int = 1,
    box_radius: int = 3,
    label: str = "single-step",
) -> tuple[list[int], mp.mpf]:
    """Shared KBS LLL + prime-norm + exact synthesis driver for R_z(theta) and R_z(theta)X."""
    old_dps = mp.mp.dps
    mp.mp.dps = 60
    try:
        candidates: list[tuple[int, list[int], mp.mpf]] = []

        for r_mult in (2.5, 5.0, 8.0, 16.0, 32.0, 64.0, 128.0, 256.0, 512.0, 1024.0):
            R = mp.mpf(str(r_mult)) * (eps_target ** mp.mpf("-1.5"))
            w_re = mp.mpf(1) / (mp.mpf("0.5") * eps_target ** 2)
            w_im = mp.mpf(1) / eps_target
            w_g = mp.mpf(1) / R

            for k_parity in (0, 1):
                rot = rot_fn(k_parity)
                basis = []
                for j in range(4):
                    z1 = mp.exp(1j * j * mp.pi / 5) * rot
                    z3 = mp.exp(3j * j * mp.pi / 5)
                    basis.append([z1.real * w_re, z1.imag * w_im, z3.real * w_g, z3.imag * w_g])
                _, U = _lll_reduce_mp(basis)
                # Recompute reduced basis with exact integer U for lu_solve stability
                B_red = []
                for i in range(4):
                    row_z = [sum(U[i][k] * basis[k][col] for k in range(4)) for col in range(4)]
                    B_red.append(row_z)
                A_mp = mp.matrix([[B_red[i][j] for i in range(4)] for j in range(4)])
                b_mp = mp.matrix([(1 - mp.mpf("0.5") * eps_target ** 2) * w_re, 0, 0, 0])
                c_mp = mp.lu_solve(A_mp, b_mp)
                c0 = [int(mp.nint(c_mp[i])) for i in range(4)]

                # Enumerate box around c0, sorted by distance to c_mp
                offsets = []
                rng = range(-box_radius, box_radius + 1)
                for d0 in rng:
                    for d1 in rng:
                        for d2 in rng:
                            for d3 in rng:
                                dist = (
                                    (c0[0] + d0 - float(c_mp[0])) ** 2
                                    + (c0[1] + d1 - float(c_mp[1])) ** 2
                                    + (c0[2] + d2 - float(c_mp[2])) ** 2
                                    + (c0[3] + d3 - float(c_mp[3])) ** 2
                                )
                                offsets.append((dist, d0, d1, d2, d3))
                offsets.sort(key=lambda t: t[0])

                for _, d0, d1, d2, d3 in offsets:
                    c = [c0[0] + d0, c0[1] + d1, c0[2] + d2, c0[3] + d3]
                    cand: ZOmega = tuple(sum(c[i] * U[i][j] for i in range(4)) for j in range(4))  # type: ignore[assignment]
                    x = norm_rhs_fn(cand)
                    a, b = z_to_zphi(x)
                    if a + b * mp.phi <= 0 or a + b * (1 - mp.phi) <= 0:
                        continue
                    cand_mp = sum(cand[j] * mp.exp(1j * j * mp.pi / 5) for j in range(4))
                    re_rot = abs((cand_mp * rot).real)
                    err = mp.mpf(0) if re_rot >= 1 else mp.sqrt(1 - re_rot)
                    if err > eps_target:
                        continue
                    N = a * a + a * b - b * b
                    if N > 1 and N % 10 == 1 and _is_prime(N):
                        partner = _solve_norm_prime(a, b, N)
                        if partner is not None:
                            u, v = uv_order_fn(cand, partner)
                            word = _exact_synthesize_matrix(u, v, k_parity, beam_width=beam_width)
                            candidates.append((len(word), word, err))
                            if len(candidates) >= max_candidates:
                                break
                if len(candidates) >= max_candidates:
                    break
            if candidates:
                break

        if not candidates:
            raise RuntimeError(f"No prime-norm candidate found for {label}, eps={float(eps_target):.2e}")

        candidates.sort(key=lambda t: (t[0], t[2]))
        _, best_w, best_err = candidates[0]
        return best_w, best_err
    finally:
        mp.mp.dps = old_dps


def synthesize_rz(
    theta: mp.mpf,
    eps_target: mp.mpf,
    max_candidates: int = 1,
    beam_width: int = 1,
    box_radius: int = 3,
) -> tuple[list[int], mp.mpf]:
    """Synthesize R_z(theta) = diag(exp(-i*theta/2), exp(i*theta/2)) within eps_target."""
    old_dps = mp.mp.dps
    mp.mp.dps = 60
    try:
        # Handle trivial theta ~ 0 mod 2pi
        theta_mod = mp.fmod(theta, 4 * mp.pi)
        if abs(theta_mod) < eps_target or abs(abs(theta_mod) - 4 * mp.pi) < eps_target:
            return [], mp.mpf(0)
        return _synthesize_single_norm_step(
            rot_fn=lambda k: mp.exp(1j * (theta / 2 + k * mp.pi / 10)),
            norm_rhs_fn=lambda u: z_mul(PHI_Z, z_sub(ONE_Z, z_mul(u, z_conj(u)))),
            uv_order_fn=lambda u, v: (u, v),
            eps_target=eps_target,
            max_candidates=max_candidates,
            beam_width=beam_width,
            box_radius=box_radius,
            label=f"R_z({float(theta):.6f})",
        )
    finally:
        mp.mp.dps = old_dps


def synthesize_rz_x(
    theta: mp.mpf,
    eps_target: mp.mpf,
    max_candidates: int = 1,
    beam_width: int = 1,
    box_radius: int = 3,
) -> tuple[list[int], mp.mpf]:
    """Synthesize R_z(theta)*X = [[0, i*exp(-i*theta/2)], [i*exp(i*theta/2), 0]] in one KBS step.

    Implements Kliuchnikov-Bocharov-Svore (arXiv:1310.4150, Lemma 2 and Sec. V) directly
    via the norm equation |u|^2 = 1 - phi^{-1}|v|^2 with v*phi^{-1/2} approximating (-i)*zeta_20^{-k}*exp(i*theta/2).
    """
    old_dps = mp.mp.dps
    mp.mp.dps = 60
    try:
        inv_s_phi = 1 / mp.sqrt(mp.phi)
        return _synthesize_single_norm_step(
            rot_fn=lambda k: -1j * mp.exp(1j * (-theta / 2 + k * mp.pi / 10)) * inv_s_phi,
            norm_rhs_fn=lambda v: z_sub(ONE_Z, z_mul(PHI_INV_Z, z_mul(v, z_conj(v)))),
            uv_order_fn=lambda v, u: (u, v),
            eps_target=eps_target,
            max_candidates=max_candidates,
            beam_width=beam_width,
            box_radius=box_radius,
            label=f"R_z({float(theta):.6f})*X",
        )
    finally:
        mp.mp.dps = old_dps


def decompose_su2_f(U: tuple[mp.mpc, mp.mpc, mp.mpc, mp.mpc]) -> tuple[bool, mp.mpf, mp.mpf, mp.mpf]:
    """Decompose U in SU(2) as (F_su2?) R_z(alpha) F_su2 R_z(beta) F_su2 R_z(gamma).

    Returns (leading_F, alpha, beta, gamma).
    """
    old_dps = mp.mp.dps
    mp.mp.dps = 60
    try:
        u00, u01, u10, u11 = U
        phi_inv = (mp.sqrt(5) - 1) / 2
        phi_inv3 = phi_inv ** 3
        leading_F = False
        if abs(u00) < phi_inv3 + mp.mpf("1e-6"):
            # Multiply on left by F_su2^{-1} = -i * F
            s_phi_inv = mp.sqrt(phi_inv)
            f00 = -1j * phi_inv
            f01 = -1j * s_phi_inv
            f10 = -1j * s_phi_inv
            f11 = 1j * phi_inv
            u00, u01, u10, u11 = (
                f00 * u00 + f01 * u10,
                f00 * u01 + f01 * u11,
                f10 * u00 + f11 * u10,
                f10 * u01 + f11 * u11,
            )
            leading_F = True

        # Solve |V(beta)_00|^2 = phi^-4 + phi^-2 + 2*phi^-3*cos(beta) = |u00|^2
        cos_beta = (abs(u00) ** 2 - phi_inv ** 4 - phi_inv ** 2) / (2 * phi_inv3)
        cos_beta = max(mp.mpf(-1), min(mp.mpf(1), cos_beta))
        beta = mp.acos(cos_beta)

        # V(beta) = F_su2 * R_z(beta) * F_su2
        em = mp.exp(-1j * beta / 2)
        ep = mp.exp(1j * beta / 2)
        v00 = -(phi_inv ** 2 * em + phi_inv * ep)
        v10 = -(phi_inv * mp.sqrt(phi_inv) * (em - ep))

        # Match phases:
        # -(alpha + gamma)/2 = arg(u00) - arg(v00)
        # (alpha - gamma)/2  = arg(u10) - arg(v10)
        d_sum = mp.arg(u00) - mp.arg(v00)
        d_diff = mp.arg(u10) - mp.arg(v10)
        alpha = d_diff - d_sum
        gamma = -d_sum - d_diff
        return leading_F, alpha, beta, gamma
    finally:
        mp.mp.dps = old_dps


# --- Peephole / Local Exact Algebraic Optimizer ---

def build_peephole_table(max_len: int = 6) -> dict[ExactMat, list[int]]:
    """Build exact PSU(2) lookup table for short reduced words up to max_len."""
    # Key by canonicalized ExactMat (we store all 20 phase-equivalent forms? No, only 2 signs: +-M!)
    # Wait: two words with the SAME exp_sum mod 20 have the SAME global phase;
    # in general, M1 and M2 represent the same PSU(2) element iff M1 = w^k * M2 (10 powers of w, plus -1 from zeta_20 -> 20).
    # Actually, we can canonicalize M by M[0] * conj(M[0])? No, M[0] determines M up to phase of M[0],
    # or simpler: round to_su2(M) to 10 digits for hash key, and verify exact PSU(2) equality!
    table: dict[ExactMat, list[int]] = {EXACT_ID: []}
    frontier: list[tuple[ExactMat, list[int]]] = [(EXACT_ID, [])]
    for _ in range(max_len):
        next_frontier: list[tuple[ExactMat, list[int]]] = []
        for cur_M, cur_w in frontier:
            for g in range(4):
                if cur_w and (cur_w[-1] ^ 1) == g:
                    continue
                M_next = mat_mul_exact(cur_M, EXACT_GENS[g])
                w_next = cur_w + [g]
                if M_next not in table:
                    table[M_next] = w_next
                    next_frontier.append((M_next, w_next))
        frontier = next_frontier
    return table


def _to_hash_key(M: ExactMat) -> tuple[int, int, int, int]:
    """Global-phase-invariant hash key in PSU(2) via exact invariants."""
    # |a|^2 in Z[phi] is invariant under global phase!
    # Also a * conj(d) * det^{-1}? No, det = a*d - b*c*phi^-1.
    # Under M -> z * M, det -> z^2 * det, so a*conj(d)*det? Wait:
    # M = [[a, b], [c, d]] -> a*d is invariant? No, a*d -> z^2 a*d.
    # a * conj(d) -> |z|^2 a * conj(d) = a * conj(d)!!
    #Wait: d = det * conj(a), so a * conj(d) = det^-1 * a^2, which is NOT invariant!
    # What IS invariant under M -> e^{i*phi} M?
    # 1) |a|^2 = a * conj(a)
    # 2) a * conj(b)
    # 3) c * conj(d)
    # All three are unchanged when M is multiplied by any unit-modulus scalar!
    a, b, c, d = M
    aa = z_mul(a, z_conj(a))
    ab = z_mul(a, z_conj(b))
    cd = z_mul(c, z_conj(d))
    return (aa[0], aa[2], ab[0], ab[1], cd[0], cd[1])  # type: ignore[return-value]


def _are_psu2_equal(M1: ExactMat, M2: ExactMat) -> bool:
    """Check if M1 and M2 are equal up to a root-of-unity global phase (+- w^k)."""
    # M1 = phase * M2 iff M1 * M2^dagger is scalar * I.
    # Since M2^dagger = [[conj(a2), conj(c2)], [conj(b2), conj(d2)]] (with phi^-1 on off-diag),
    # off-diagonal of M1 * M2^dagger is a1*conj(c2) + b1*conj(d2) == 0 and c1*conj(a2) + d1*conj(b2) == 0.
    a1, b1, c1, d1 = M1
    a2, b2, c2, d2 = M2
    off1 = z_add(z_mul(a1, z_conj(c2)), z_mul(b1, z_conj(d2)))
    if off1 != ZERO_Z:
        return False
    off2 = z_add(z_mul(c1, z_conj(a2)), z_mul(d1, z_conj(b2)))
    if off2 != ZERO_Z:
        return False
    # Also check diagonal entries are equal!
    diag0 = z_add(z_mul(a1, z_conj(a2)), z_mul(PHI_INV_Z, z_mul(b1, z_conj(b2))))
    diag1 = z_add(z_mul(PHI_INV_Z, z_mul(c1, z_conj(c2))), z_mul(d1, z_conj(d2)))
    return diag0 == diag1


def build_psu2_peephole_index(max_len: int = 6) -> dict[tuple[int, ...], list[tuple[ExactMat, list[int]]]]:
    """Build global-phase-invariant PSU(2) lookup index for reduced words up to max_len."""
    table = build_peephole_table(max_len=max_len)
    idx: dict[tuple[int, ...], list[tuple[ExactMat, list[int]]]] = {}
    for M, w in sorted(table.items(), key=lambda kv: len(kv[1])):
        hk = _to_hash_key(M)
        bucket = idx.setdefault(hk, [])
        if not any(_are_psu2_equal(M, M0) for M0, _ in bucket):
            bucket.append((M, w))
    return idx


def optimize_word(word: list[int], psu2_index: dict[tuple[int, ...], list[tuple[ExactMat, list[int]]]], max_win: int = 10) -> list[int]:
    """Shorten a braid word using exact algebraic peephole replacement + inverse cancellation."""
    w = reduce_word(word)
    improved = True
    while improved:
        improved = False
        n = len(w)
        i = 0
        while i < n:
            replaced = False
            for win_len in range(min(max_win, n - i), 6, -1):
                sub = w[i : i + win_len]
                M_sub, _ = eval_word_exact(sub)
                hk = _to_hash_key(M_sub)
                for M_cand, w_cand in psu2_index.get(hk, ()):
                    if len(w_cand) < win_len and _are_psu2_equal(M_sub, M_cand):
                        w = reduce_word(w[:i] + w_cand + w[i + win_len :])
                        n = len(w)
                        improved = True
                        replaced = True
                        break
                if replaced:
                    break
            if not replaced:
                i += 1
    return w


def compile_target_kbs(
    U: tuple[mp.mpc, mp.mpc, mp.mpc, mp.mpc],
    eps_target: mp.mpf,
    max_candidates: int = 1,
    beam_width: int = 1,
    box_radius: int = 3,
    psu2_index: dict[tuple[int, ...], list[tuple[ExactMat, list[int]]]] | None = None,
) -> list[int]:
    """Compile an arbitrary SU(2) target unitary using KBS + optional optimization."""
    u00, u01, u10, u11 = U
    # Check if U is already a Z-rotation (off-diagonals zero)
    if abs(u01) < mp.mpf("1e-30") and abs(u10) < mp.mpf("1e-30"):
        # U = diag(e^{-i*theta/2}, e^{i*theta/2})
        theta = -2 * mp.arg(u00)
        w, _ = synthesize_rz(
            theta, eps_target, max_candidates=max_candidates, beam_width=beam_width, box_radius=box_radius
        )
    elif abs(u00) < mp.mpf("1e-30") and abs(u11) < mp.mpf("1e-30"):
        # U = R_z(theta)*X = [[0, i*exp(-i*theta/2)], [i*exp(i*theta/2), 0]]
        theta = 2 * mp.arg(-1j * u10)
        w, _ = synthesize_rz_x(
            theta, eps_target, max_candidates=max_candidates, beam_width=beam_width, box_radius=box_radius
        )
    else:
        leading_F, alpha, beta, gamma = decompose_su2_f(U)
        eps_sub = eps_target / mp.mpf("3.5")
        w_a, _ = synthesize_rz(alpha, eps_sub, max_candidates=max_candidates, beam_width=beam_width, box_radius=box_radius)
        w_b, _ = synthesize_rz(beta, eps_sub, max_candidates=max_candidates, beam_width=beam_width, box_radius=box_radius)
        w_g, _ = synthesize_rz(gamma, eps_sub, max_candidates=max_candidates, beam_width=beam_width, box_radius=box_radius)
        w = []
        if leading_F:
            w.extend(F_BRAID_WORD)
        w.extend(w_a)
        w.extend(F_BRAID_WORD)
        w.extend(w_b)
        w.extend(F_BRAID_WORD)
        w.extend(w_g)
        w = reduce_word(w)

    if psu2_index is not None:
        w = optimize_word(w, psu2_index)
    return w
