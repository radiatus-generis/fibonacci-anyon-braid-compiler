# Copyright 2026 Demetrio Belenky (radiatus-generis)
# SPDX-License-Identifier: Apache-2.0
import numpy as np

PHI = (1.0 + np.sqrt(5.0)) / 2.0
F_MAT = np.array([
    [1.0 / PHI, 1.0 / np.sqrt(PHI)],
    [1.0 / np.sqrt(PHI), -1.0 / PHI]
], dtype=np.complex128)

S1 = np.array([
    [np.exp(-4j * np.pi / 5.0), 0.0],
    [0.0, np.exp(3j * np.pi / 5.0)]
], dtype=np.complex128)
S1_INV = S1.conj().T
S2 = F_MAT @ S1 @ F_MAT
S2_INV = S2.conj().T

GENERATORS = [S1, S1_INV, S2, S2_INV]
GEN_NAMES = ["s1", "s1_inv", "s2", "s2_inv"]

def to_su2(U: np.ndarray) -> np.ndarray:
    det = np.linalg.det(U)
    return U / np.sqrt(det)

def get_targets() -> dict[str, np.ndarray]:
    targets = {
        "H": to_su2(np.array([[1.0, 1.0], [1.0, -1.0]], dtype=np.complex128) / np.sqrt(2.0)),
        "T": np.array([[np.exp(-1j * np.pi / 8.0), 0.0], [0.0, np.exp(1j * np.pi / 8.0)]], dtype=np.complex128),
        "X": to_su2(np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)),
        "R_phi": np.cos(np.pi / 5.0) * np.eye(2, dtype=np.complex128) - 1j * np.sin(np.pi / 5.0) * np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128),
    }
    for k in range(4):
        rng = np.random.Generator(np.random.PCG64(20261216 + k))
        z = (rng.standard_normal((2, 2)) + 1j * rng.standard_normal((2, 2))) / np.sqrt(2.0)
        q, r = np.linalg.qr(z)
        d = np.diag(r)
        ph = d / np.abs(d)
        targets[f"U_seed_{k}"] = to_su2(q @ np.diag(ph))
    return targets
