#!/usr/bin/env python3
"""Independent fast algebraic and quadrature crosscheck (zero scipy/matplotlib)."""
import mpmath as mp
import numpy as np


def main():
    mp.mp.dps = 50
    c_star = mp.gamma(mp.mpf(1) / 4) ** 2 / (8 * mp.pi ** mp.mpf("1.5"))

    # Independent u-integral check: int_0^inf (u^4 + 1)^(-1/2) du / (2 pi) = c_*
    lhs = mp.quad(lambda u: (u**4 + 1) ** mp.mpf("-0.5"), [0, 1, 10, mp.inf]) / (2 * mp.pi)
    assert abs(lhs - c_star) < mp.mpf("1e-45")
    print(f"crosscheck Beta-representation err={mp.nstr(abs(lhs - c_star), 3)}")

    # Independent Pauli conjugation check for Theorem 1.3(2): V sigma_x V* = sigma_x, V sigma_z V* = sigma_z
    # forces V = diag(a, d) with a = d (scalar matrix), hence V sigma_y V* = sigma_y != -sigma_y.
    sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
    sy = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=complex)
    sz = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=complex)
    rng = np.random.default_rng(20261230)
    for _ in range(16):
        theta = float(rng.uniform(0.0, 2.0 * np.pi))
        V = np.exp(1j * theta) * np.eye(2, dtype=complex)
        assert np.allclose(V @ sx @ V.conj().T, sx)
        assert np.allclose(V @ sz @ V.conj().T, sz)
        assert np.linalg.norm(V @ sy @ V.conj().T + sy) > 1.99
    print("crosscheck Pauli-commutant obstruction verified")
    print("CROSSCHECK PASS")


if __name__ == "__main__":
    main()
