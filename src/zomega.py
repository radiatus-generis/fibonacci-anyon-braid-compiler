# Copyright 2026 Demetrio Belenky (radiatus-generis)
# SPDX-License-Identifier: Apache-2.0
"""Exact algebraic arithmetic over the Fibonacci cyclotomic ring Z[zeta_10].

Let w = zeta_10 = exp(i * pi / 5), satisfying w^5 = -1 and
Phi_10(w) = w^4 - w^3 + w^2 - w + 1 = 0.
Elements of Z[zeta_10] are represented as 4-tuples of Python ints:
    (c0, c1, c2, c3) <-> c0 + c1*w + c2*w^2 + c3*w^3.

The golden ratio is phi = (1 + sqrt(5)) / 2 = 1 + w^2 - w^3, and
phi^{-1} = phi - 1 = w^2 - w^3.

Any braid word in <sigma_1^{+-1}, sigma_2^{+-1}> evaluates exactly to:
    M = [[a, b * phi^{-1/2}], [c * phi^{-1/2}, d]]
where a, b, c, d in Z[zeta_10] and det(M) = w^{-exp_sum}.
"""
from __future__ import annotations

import mpmath as mp
from mpmath import iv

ZOmega = tuple[int, int, int, int]
ExactMat = tuple[ZOmega, ZOmega, ZOmega, ZOmega]

ZERO_Z: ZOmega = (0, 0, 0, 0)
ONE_Z: ZOmega = (1, 0, 0, 0)
PHI_Z: ZOmega = (1, 0, 1, -1)
PHI_INV_Z: ZOmega = (0, 0, 1, -1)
PHI_INV2_Z: ZOmega = (1, 0, -1, 1)


def z_add(x: ZOmega, y: ZOmega) -> ZOmega:
    return (x[0] + y[0], x[1] + y[1], x[2] + y[2], x[3] + y[3])


def z_sub(x: ZOmega, y: ZOmega) -> ZOmega:
    return (x[0] - y[0], x[1] - y[1], x[2] - y[2], x[3] - y[3])


def z_neg(x: ZOmega) -> ZOmega:
    return (-x[0], -x[1], -x[2], -x[3])


def z_mul(x: ZOmega, y: ZOmega) -> ZOmega:
    r0 = x[0] * y[0]
    r1 = x[0] * y[1] + x[1] * y[0]
    r2 = x[0] * y[2] + x[1] * y[1] + x[2] * y[0]
    r3 = x[0] * y[3] + x[1] * y[2] + x[2] * y[1] + x[3] * y[0]
    r4 = x[1] * y[3] + x[2] * y[2] + x[3] * y[1]
    r5 = x[2] * y[3] + x[3] * y[2]
    r6 = x[3] * y[3]
    # Reduce w^5 = -1, w^6 = -w, and w^4 = w^3 - w^2 + w - 1
    return (
        r0 - r5 - r4,
        r1 - r6 + r4,
        r2 - r4,
        r3 + r4,
    )


def z_conj(x: ZOmega) -> ZOmega:
    """Complex conjugation w -> w^{-1} = 1 - w + w^2 - w^3."""
    c0, c1, c2, c3 = x
    return (c0 + c1, -c1, c1 - c3, -c1 - c2)


def z_galois3(x: ZOmega) -> ZOmega:
    """Galois automorphism sigma_3: w -> w^3 (maps phi -> -phi^{-1})."""
    c0, c1, c2, c3 = x
    return (c0 + c3, -c2 - c3, c3, c1 - c3)


def z_to_zphi(x: ZOmega) -> tuple[int, int]:
    """Convert x in Z[phi] subset Z[zeta_10] to (a, b) for a + b*phi."""
    if x[1] != 0 or x[2] != -x[3]:
        raise ValueError(f"Element {x} is not in Z[phi]")
    b = x[2]
    a = x[0] - b
    return a, b


def _build_w_powers() -> list[ZOmega]:
    pows = [ONE_Z]
    w = (0, 1, 0, 0)
    for _ in range(9):
        pows.append(z_mul(pows[-1], w))
    return pows


W_POW: list[ZOmega] = _build_w_powers()

# Exact generators in [[a, b*phi^{-1/2}], [c*phi^{-1/2}, d]] representation:
# sigma_1 = diag(w^{-4}, w^3) = diag(-w, w^3)
_S1_A = z_neg(W_POW[1])
_S1_D = W_POW[3]
_S2_A = z_add(z_mul(PHI_INV2_Z, _S1_A), z_mul(PHI_INV_Z, _S1_D))
_S2_B = z_mul(PHI_INV_Z, z_sub(_S1_A, _S1_D))
_S2_D = z_mul(W_POW[9], z_conj(_S2_A))

EXACT_GENS: tuple[ExactMat, ExactMat, ExactMat, ExactMat] = (
    (_S1_A, ZERO_Z, ZERO_Z, _S1_D),                                      # 0: s1
    (W_POW[4], ZERO_Z, ZERO_Z, z_neg(W_POW[2])),                        # 1: s1_inv
    (_S2_A, _S2_B, _S2_B, _S2_D),                                       # 2: s2
    (z_conj(_S2_A), z_conj(_S2_B), z_conj(_S2_B), z_conj(_S2_D)),       # 3: s2_inv
)

EXACT_ID: ExactMat = (ONE_Z, ZERO_Z, ZERO_Z, ONE_Z)


def mat_mul_exact(A: ExactMat, B: ExactMat) -> ExactMat:
    a1, b1, c1, d1 = A
    a2, b2, c2, d2 = B
    return (
        z_add(z_mul(a1, a2), z_mul(z_mul(b1, c2), PHI_INV_Z)),
        z_add(z_mul(a1, b2), z_mul(b1, d2)),
        z_add(z_mul(c1, a2), z_mul(d1, c2)),
        z_add(z_mul(z_mul(c1, b2), PHI_INV_Z), z_mul(d1, d2)),
    )


def eval_word_exact(word: list[int]) -> tuple[ExactMat, int]:
    """Evaluate a braid word exactly over Z[zeta_10], returning (M, exp_sum)."""
    M = EXACT_ID
    exp_sum = 0
    for g in word:
        if g not in (0, 1, 2, 3):
            raise ValueError(f"Invalid generator id: {g}")
        M = mat_mul_exact(M, EXACT_GENS[g])
        exp_sum += 1 if (g & 1) == 0 else -1
    verify_exact_unitarity(M, exp_sum)
    return M, exp_sum


def verify_exact_unitarity(M: ExactMat, exp_sum: int) -> None:
    """Assert exact algebraic unitarity and determinant in Z[zeta_10]."""
    a, b, c, d = M
    det = z_sub(z_mul(a, d), z_mul(z_mul(b, c), PHI_INV_Z))
    expected_det = W_POW[(-exp_sum) % 10]
    if det != expected_det:
        raise ValueError(f"Exact determinant mismatch: {det} != {expected_det}")
    norm_col0 = z_add(z_mul(a, z_conj(a)), z_mul(PHI_INV_Z, z_mul(b, z_conj(b))))
    if norm_col0 != ONE_Z:
        raise ValueError(f"Exact unitarity failed: |a|^2 + phi^-1 |b|^2 = {norm_col0}")
    if d != z_mul(expected_det, z_conj(a)) or c != z_neg(z_mul(expected_det, z_conj(b))):
        raise ValueError("Exact SU(2)*phase structure failed")


def zomega_to_iv(x: ZOmega) -> iv.mpc:
    """Convert exact Z[zeta_10] element to mpmath.iv complex interval."""
    pi_5 = iv.pi / 5
    res = iv.mpc(x[0], 0)
    for k in range(1, 4):
        if x[k] != 0:
            ang = k * pi_5
            res += x[k] * iv.mpc(iv.cos(ang), iv.sin(ang))
    return res


def exact_mat_to_su2_iv(M: ExactMat, exp_sum: int) -> tuple[iv.mpc, iv.mpc, iv.mpc, iv.mpc]:
    """Convert exact matrix M and exp_sum to SU(2) interval matrix (u00, u01, u10, u11)."""
    a, b, c, d = M
    phi_inv = (iv.sqrt(5) - 1) / 2
    s_phi_inv = iv.sqrt(phi_inv)
    # 1 / sqrt(det) = exp(i * pi * exp_sum / 10)
    k = exp_sum % 20
    ang = k * iv.pi / 10
    phase = iv.mpc(iv.cos(ang), iv.sin(ang))
    return (
        zomega_to_iv(a) * phase,
        zomega_to_iv(b) * s_phi_inv * phase,
        zomega_to_iv(c) * s_phi_inv * phase,
        zomega_to_iv(d) * phase,
    )


def projective_error_iv(
    U_braid: tuple[iv.mpc, iv.mpc, iv.mpc, iv.mpc],
    U_target: tuple[iv.mpc, iv.mpc, iv.mpc, iv.mpc],
) -> tuple[mp.mpf, mp.mpf]:
    """Compute certified interval [eps_lo, eps_hi] for projective trace error."""
    b00, b01, b10, b11 = U_braid
    t00, t01, t10, t11 = U_target
    def _conj(z: iv.mpc) -> iv.mpc:
        return iv.mpc(z.real, -z.imag)

    tr = _conj(b00) * t00 + _conj(b10) * t10 + _conj(b01) * t01 + _conj(b11) * t11
    tr_abs = abs(tr)
    diff = iv.mpf(1) - iv.mpf("0.5") * tr_abs
    if diff.b <= 0:
        return mp.mpf(0), mp.mpf(0)
    lo_sq = max(mp.mpf(0), diff.a)
    hi_sq = max(mp.mpf(0), diff.b)
    eps_iv = iv.sqrt(iv.mpf([lo_sq, hi_sq]))
    return eps_iv.a, eps_iv.b
