# Copyright 2026 Demetrio Belenky (radiatus-generis)
# SPDX-License-Identifier: Apache-2.0
"""Canonical single-qubit SU(2) target gates and generator definitions."""
from __future__ import annotations

import json
from pathlib import Path
import mpmath as mp
from mpmath import iv
import numpy as np

PHI = (1.0 + np.sqrt(5.0)) / 2.0
F_MAT = np.array(
    [[1.0 / PHI, 1.0 / np.sqrt(PHI)], [1.0 / np.sqrt(PHI), -1.0 / PHI]],
    dtype=np.complex128,
)

S1 = np.array(
    [[np.exp(-4j * np.pi / 5.0), 0.0], [0.0, np.exp(3j * np.pi / 5.0)]],
    dtype=np.complex128,
)
S1_INV = S1.conj().T
S2 = F_MAT @ S1 @ F_MAT
S2_INV = S2.conj().T

GENERATORS = [S1, S1_INV, S2, S2_INV]
GEN_NAMES = ["s1", "s1_inv", "s2", "s2_inv"]

TARGETS_JSON_PATH = Path(__file__).resolve().parent.parent / "targets.json"


def to_su2(U: np.ndarray) -> np.ndarray:
    det = np.linalg.det(U)
    return U / np.sqrt(det)


def _rz_mp(theta: mp.mpf) -> tuple[mp.mpc, mp.mpc, mp.mpc, mp.mpc]:
    e_m = mp.exp(-1j * theta / 2)
    e_p = mp.exp(1j * theta / 2)
    return (e_m, mp.mpc(0), mp.mpc(0), e_p)


def _ry_mp(theta: mp.mpf) -> tuple[mp.mpc, mp.mpc, mp.mpc, mp.mpc]:
    c = mp.cos(theta / 2)
    s = mp.sin(theta / 2)
    return (mp.mpc(c), mp.mpc(-s), mp.mpc(s), mp.mpc(c))


def _rx_mp(theta: mp.mpf) -> tuple[mp.mpc, mp.mpc, mp.mpc, mp.mpc]:
    c = mp.cos(theta / 2)
    s = -1j * mp.sin(theta / 2)
    return (mp.mpc(c), s, s, mp.mpc(c))


def _mat_mul_mp(
    A: tuple[mp.mpc, mp.mpc, mp.mpc, mp.mpc],
    B: tuple[mp.mpc, mp.mpc, mp.mpc, mp.mpc],
) -> tuple[mp.mpc, mp.mpc, mp.mpc, mp.mpc]:
    a00, a01, a10, a11 = A
    b00, b01, b10, b11 = B
    return (
        a00 * b00 + a01 * b10,
        a00 * b01 + a01 * b11,
        a10 * b00 + a11 * b10,
        a10 * b01 + a11 * b11,
    )


def get_targets_mp(dps: int = 80) -> dict[str, tuple[mp.mpc, mp.mpc, mp.mpc, mp.mpc]]:
    """Return exact SU(2) target matrices (u00, u01, u10, u11) at precision `dps`."""
    old_dps = mp.mp.dps
    mp.mp.dps = dps
    try:
        inv_sqrt2 = 1 / mp.sqrt(2)
        H = (
            1j * inv_sqrt2,
            1j * inv_sqrt2,
            1j * inv_sqrt2,
            -1j * inv_sqrt2,
        )
        T = _rz_mp(mp.pi / 4)
        X = (mp.mpc(0), mp.mpc(0, 1), mp.mpc(0, 1), mp.mpc(0))
        Rz_pi_3 = _rz_mp(mp.pi / 3)
        R_phi = _rx_mp(2 * mp.pi / 5)
        Ry_pi_4 = _ry_mp(mp.pi / 4)
        H_T = _mat_mul_mp(H, T)
        U_euler = _mat_mul_mp(_rz_mp(mp.pi / 7), _mat_mul_mp(_ry_mp(mp.pi / 5), _rz_mp(mp.pi / 11)))
        return {
            "H": H,
            "T": T,
            "X": X,
            "Rz_pi_3": Rz_pi_3,
            "R_phi": R_phi,
            "Ry_pi_4": Ry_pi_4,
            "H_T": H_T,
            "U_euler": U_euler,
        }
    finally:
        mp.mp.dps = old_dps


TARGET_FORMULAS: dict[str, str] = {
    "H": "i/sqrt(2) * [[1, 1], [1, -1]]",
    "T": "diag(exp(-i*pi/8), exp(i*pi/8))",
    "X": "[[0, i], [i, 0]]",
    "Rz_pi_3": "diag(exp(-i*pi/6), exp(i*pi/6))",
    "R_phi": "cos(pi/5)*I - i*sin(pi/5)*X",
    "Ry_pi_4": "[[cos(pi/8), -sin(pi/8)], [sin(pi/8), cos(pi/8)]]",
    "H_T": "H * T in SU(2)",
    "U_euler": "Rz(pi/7) * Ry(pi/5) * Rz(pi/11)",
}


def write_targets_json(path: Path = TARGETS_JSON_PATH) -> None:
    """Write self-contained targets.json with pinned 50-digit values."""
    targets = get_targets_mp(dps=80)
    old_dps = mp.mp.dps
    mp.mp.dps = 80
    try:
        payload = {
            "problem": "fibonacci-anyon-braid-compiler-v2",
            "precision_digits": 50,
            "targets": {},
        }
        for name, (u00, u01, u10, u11) in targets.items():
            def fmt(z: mp.mpc) -> list[str]:
                return [mp.nstr(z.real, 50), mp.nstr(z.imag, 50)]
            payload["targets"][name] = {
                "formula": TARGET_FORMULAS[name],
                "matrix": [
                    [fmt(u00), fmt(u01)],
                    [fmt(u10), fmt(u11)],
                ],
            }
        with open(path, "w", encoding="utf-8") as f:
            json.dump(payload, f, indent=2)
            f.write("\n")
    finally:
        mp.mp.dps = old_dps


def load_targets_iv(path: Path = TARGETS_JSON_PATH) -> dict[str, tuple[iv.mpc, iv.mpc, iv.mpc, iv.mpc]]:
    """Load explicit 50-digit target matrices from targets.json as mpmath.iv intervals."""
    with open(path, "r", encoding="utf-8") as f:
        data = json.load(f)
    tol = iv.mpf("1e-49")  # conservative rounding bound for 50-digit decimal representation
    out: dict[str, tuple[iv.mpc, iv.mpc, iv.mpc, iv.mpc]] = {}
    for name, entry in data["targets"].items():
        mat = entry["matrix"]
        def parse_c(pair: list[str]) -> iv.mpc:
            re_s, im_s = pair
            re_val = iv.mpf(re_s)
            im_val = iv.mpf(im_s)
            # Widen slightly if non-zero decimal to cover 50-digit truncation
            if "." in re_s or "e" in re_s.lower():
                re_val = iv.mpf([re_val.a - tol, re_val.b + tol])
            if "." in im_s or "e" in im_s.lower():
                im_val = iv.mpf([im_val.a - tol, im_val.b + tol])
            return iv.mpc(re_val, im_val)
        out[name] = (
            parse_c(mat[0][0]),
            parse_c(mat[0][1]),
            parse_c(mat[1][0]),
            parse_c(mat[1][1]),
        )
    return out
