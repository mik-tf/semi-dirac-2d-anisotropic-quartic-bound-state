#!/usr/bin/env python3
"""Independent pure-Python verification (mpmath + numpy, zero scipy/matplotlib)
for the 2D anisotropic massive semi-Dirac Hamiltonian:
    H(v) = (-d_x^2) sigma_x - i d_y sigma_y + D sigma_z - v U(x, y) I.

Verifies:
1. 50-digit mpmath evaluation of the anisotropic momentum integral and Beta/Gamma constant c_*.
2. High-precision (dps=50) singularity-free computation of c_*, A, A^4, and b < 0 for U = sech^2(x)sech^2(y).
3. Cross-check of general 2D quadrature b routine against the exact benchmark.
4. Stretched momentum-space Birman-Schwinger spectrum for D=1, U(x,y)=sech^2(x)sech^2(y):
   - Convergence 1/v_1 - A*eps^{-1/4} -> b as eps -> 0^+.
   - Positive x-even second inverse eigenvalue v_{2,even} and x-odd inverse eigenvalue v_{1,odd}.
   - Discretized $K(E)$ spectral maxima on (-D, 0] at E in {0.0, -0.5, -0.95}.
5. General non-symmetric, non-separable potential check illustrating Theorems 1.1 & 1.2 without symmetry.
6. Boundary checks (compactly supported indicator box, D-scaling).
"""
import math
import numpy as np
import mpmath as mp


def analytic_integral_checks():
    print("[1] 50-Digit Analytic Momentum & Beta Integral Checks (mpmath dps=50)", flush=True)
    mp.mp.dps = 50
    c_star = mp.gamma(mp.mpf(1) / 4) ** 2 / (8 * mp.pi ** mp.mpf("1.5"))

    for a_val in [mp.mpf("0.3"), mp.mpf("1.7")]:
        lhs = mp.quad(lambda ky: 1 / (a_val**2 + ky**2), [-mp.inf, mp.inf]) / (2 * mp.pi)
        rhs = 1 / (2 * a_val)
        err = abs(lhs - rhs)
        assert err < mp.mpf("1e-40"), f"y-integral mismatch at a={a_val}: {err}"
        print(f"  y-integral at a={a_val}: err={mp.nstr(err, 3)}", flush=True)

    for s_val in [mp.mpf("0.25"), mp.mpf("3.5")]:
        lhs = mp.quad(lambda kx: (kx**4 + s_val) ** mp.mpf("-0.5"), [-mp.inf, mp.inf]) / (4 * mp.pi)
        rhs = c_star * s_val ** mp.mpf("-0.25")
        err = abs(lhs - rhs)
        assert err < mp.mpf("1e-40"), f"Beta integral mismatch at s={s_val}: {err}"
        print(f"  Beta integral at s={s_val}: err={mp.nstr(err, 3)}", flush=True)


def exact_constants(D=1.0):
    print("\n[2] Exact High-Precision Constants (mpmath dps=50, D=1, U=sech^2(x)sech^2(y))", flush=True)
    mp.mp.dps = 50
    M_U = mp.mpf(4)
    c_star = mp.gamma(mp.mpf(1) / 4) ** 2 / (8 * mp.pi ** mp.mpf("1.5"))
    A_exact = M_U * (2 * mp.mpf(D)) ** mp.mpf("0.75") * c_star
    A4_exact = A_exact**4

    # Singularity-free parabolic-polar coordinates:
    # k_x = u*(1 - s^2), k_y = u^2 * s * sqrt((2 - s^2)*(1 + (1 - s^2)^2)),
    # where rho = u^2, t = 1 - s^2, u in (0, inf), s in [0, 1].
    # Measure: 4 * int_{0}^{inf} int_{0}^{1} ... (2 du / u^2) * (2 ds / sqrt((2 - s^2)*(1 + (1 - s^2)^2))).
    def uhat_1d_mp(k):
        z = mp.pi * k / 2
        if abs(z) < mp.mpf("1e-6"):
            return 2 * (1 - z**2 / 6 + 7 * z**4 / 360 - 31 * z**6 / 15120)
        if z > 120:
            return mp.mpf(0)
        return 2 * z / mp.sinh(z)

    def leggauss_mp(n):
        """Refine binary64 Gauss-Legendre nodes/weights to full mpmath working precision."""
        t64, _ = np.polynomial.legendre.leggauss(n)
        nodes, weights = [], []
        one = mp.mpf(1)
        for t0 in t64:
            x = mp.mpf(str(float(t0)))
            for _ in range(3):
                p0, p1 = one, x
                for k in range(2, n + 1):
                    p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
                dp = n * (x * p1 - p0) / (x * x - one)
                x -= p1 / dp
            p0, p1 = one, x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - one)
            nodes.append(x)
            weights.append(2 / ((one - x * x) * dp * dp))
        return nodes, weights

    def b_sech2_quad(N_u, N_s, U_cut=80.0):
        # Split u in [0, 5], [5, 20], and [20, U_cut] with 50-digit Legendre nodes
        tu1, wu1 = leggauss_mp(N_u)
        tu2, wu2 = leggauss_mp(N_u // 2)
        tu3, wu3 = leggauss_mp(max(16, N_u // 4))
        u1, u2, u3 = mp.mpf(5), mp.mpf(20), mp.mpf(U_cut)
        u_pts = (
            [u1 * mp.mpf("0.5") * (t + 1) for t in tu1]
            + [u1 + (u2 - u1) * mp.mpf("0.5") * (t + 1) for t in tu2]
            + [u2 + (u3 - u2) * mp.mpf("0.5") * (t + 1) for t in tu3]
        )
        du_pts = (
            [u1 * mp.mpf("0.5") * w for w in wu1]
            + [(u2 - u1) * mp.mpf("0.5") * w for w in wu2]
            + [(u3 - u2) * mp.mpf("0.5") * w for w in wu3]
        )
        ts, ws = leggauss_mp(N_s)
        s_pts = [mp.mpf("0.5") * (t + 1) for t in ts]
        ds_pts = [mp.mpf("0.5") * w for w in ws]

        # Precompute s-weights
        s_jac = []
        s_one_minus = []
        s_ky_fac = []
        for s in s_pts:
            t = 1 - s**2
            rad = mp.sqrt((2 - s**2) * (1 + t**2))
            s_one_minus.append(t)
            s_ky_fac.append(s * rad)
            s_jac.append(2 / rad)

        total = mp.mpf(0)
        for u, du in zip(u_pts, du_pts):
            if u < mp.mpf("1e-18"):
                row = mp.mpf(0)
                for t, sj, ds in zip(s_one_minus, s_jac, ds_pts):
                    row += (-(4 * mp.pi**2 / 3) * t**2) * sj * ds
                total += 2 * row * du
            else:
                row = mp.mpf(0)
                for t, kf, sj, ds in zip(s_one_minus, s_ky_fac, s_jac, ds_pts):
                    kx = u * t
                    ky = u**2 * kf
                    uh = uhat_1d_mp(kx) * uhat_1d_mp(ky)
                    row += ((uh**2 - 16) / (u**2)) * sj * ds
                total += 2 * row * du

        # Analytic tail for u in [U_cut, inf) where max(|kx|,|ky|) >= U_cut/2 => |U_hat| < 10^{-25} at U_cut=80:
        # int_0^1 (2 ds / rad) = int_0^1 dt / sqrt(1 - t^4) = pi * sqrt(2) * c_star
        ang_full = mp.pi * mp.sqrt(2) * c_star
        tail = 4 * (2 / mp.mpf(U_cut)) * (-16) * ang_full
        integ_full = 4 * total + tail
        return (2 * mp.mpf(D) / M_U) * integ_full / (4 * mp.pi**2)

    b_coarse = b_sech2_quad(52, 38, U_cut=70.0)
    b_fine = b_sech2_quad(72, 52, U_cut=80.0)
    diff_b = abs(b_fine - b_coarse)
    assert diff_b < mp.mpf("1e-13"), f"b precision mismatch: {mp.nstr(diff_b, 5)}"
    assert b_fine < 0
    print(f"  M      = {mp.nstr(M_U, 15)}", flush=True)
    print(f"  c_*    = {mp.nstr(c_star, 16)}", flush=True)
    print(f"  A      = {mp.nstr(A_exact, 16)}", flush=True)
    print(f"  A^4    = {mp.nstr(A4_exact, 16)}", flush=True)
    print(f"  b      = {mp.nstr(b_fine, 16)} (grid diff = {mp.nstr(diff_b, 3)}, < 0)", flush=True)
    print(f"  4*b*A^4= {mp.nstr(4 * b_fine * A4_exact, 16)}", flush=True)
    return float(c_star), float(A_exact), float(A4_exact), float(b_fine)


def bs_sech2_eigenvalues(E, par_x=0, D_val=1.0, Nx=24, Ny=26, Npx=52, Npy=52, k_min=1e-5):
    """Birman-Schwinger spectrum for U(x, y) = sech^2(x) * sech^2(y) in x-even (par_x=0) or x-odd (par_x=1) sector."""
    tx, wx = np.polynomial.legendre.leggauss(Nx)
    x = 4.8 * (tx + 1.0)
    dx = 4.8 * wx
    ty2, wy2 = np.polynomial.legendre.leggauss(Ny)
    y2 = 5.2 * ty2
    dy2 = 5.2 * wy2
    ux = 1.0 / np.cosh(x)
    uy2 = 1.0 / np.cosh(y2)

    tpx, wpx = np.polynomial.legendre.leggauss(Npx)
    u_x = 0.5 * (math.log(12.0) - math.log(k_min)) * tpx + 0.5 * (math.log(12.0) + math.log(k_min))
    px = np.exp(u_x)
    dpx = px * 0.5 * (math.log(12.0) - math.log(k_min)) * wpx

    tpy, wpy = np.polynomial.legendre.leggauss(Npy // 2)
    u_y = 0.5 * (math.log(12.0) - math.log(k_min * 0.1)) * tpy + 0.5 * (math.log(12.0) + math.log(k_min * 0.1))
    py_pos = np.exp(u_y)
    dpy_pos = py_pos * 0.5 * (math.log(12.0) - math.log(k_min * 0.1)) * wpy
    py = np.concatenate([-py_pos[::-1], py_pos])
    dpy = np.concatenate([dpy_pos[::-1], dpy_pos])

    nx = math.sqrt(2.0 / math.pi)
    ny = 1.0 / math.sqrt(2.0 * math.pi)
    if par_x == 0:
        Fx = nx * np.cos(np.outer(px, x)) * np.sqrt(dpx)[:, None]
    else:
        Fx = nx * np.sin(np.outer(px, x)) * np.sqrt(dpx)[:, None]
    Fy = ny * np.exp(-1j * np.outer(py, y2)) * np.sqrt(dpy)[:, None]
    A_mat = np.einsum("ax,by,xy->abxy", Fx, Fy, np.outer(ux * np.sqrt(dx), uy2 * np.sqrt(dy2)))
    A_mat = A_mat.reshape(len(px) * len(py), Nx * Ny)

    PX, PY = np.meshgrid(px, py, indexing="ij")
    denom = (D_val**2 - E**2 + PX**4 + PY**2).ravel()
    R11 = (D_val + E) / denom
    R22 = (E - D_val) / denom
    R12 = ((PX**2) - 1j * PY).ravel() / denom
    R21 = ((PX**2) + 1j * PY).ravel() / denom
    Nxy = Nx * Ny
    M = np.zeros((2 * Nxy, 2 * Nxy), dtype=complex)
    AH = A_mat.conj().T
    M[:Nxy, :Nxy] = AH @ (R11[:, None] * A_mat)
    M[Nxy:, Nxy:] = AH @ (R22[:, None] * A_mat)
    M[:Nxy, Nxy:] = AH @ (R12[:, None] * A_mat)
    M[Nxy:, :Nxy] = AH @ (R21[:, None] * A_mat)
    M = 0.5 * (M + M.conj().T)
    ev = np.sort(np.linalg.eigvalsh(M))[::-1]
    return ev


def bs_general_2d(E, pot_fn, D_val=1.0, Lx=5.0, Ly=5.0, Nx=18, Ny=18, Npx=44, Npy=44, k_min=1e-5):
    """Full-plane Birman-Schwinger spectrum for an arbitrary (possibly nonsymmetric) potential U(x,y)."""
    tx, wx = np.polynomial.legendre.leggauss(Nx)
    x = Lx * tx
    dx = Lx * wx
    ty, wy = np.polynomial.legendre.leggauss(Ny)
    y = Ly * ty
    dy = Ly * wy
    X, Y = np.meshgrid(x, y, indexing="ij")
    Uxy = pot_fn(X, Y)
    Wxy = np.sqrt(np.maximum(Uxy, 0.0))

    tpx, wpx = np.polynomial.legendre.leggauss(Npx // 2)
    u_x = 0.5 * (math.log(12.0) - math.log(k_min)) * tpx + 0.5 * (math.log(12.0) + math.log(k_min))
    px_pos = np.exp(u_x)
    dpx_pos = px_pos * 0.5 * (math.log(12.0) - math.log(k_min)) * wpx
    px = np.concatenate([-px_pos[::-1], px_pos])
    dpx = np.concatenate([dpx_pos[::-1], dpx_pos])

    tpy, wpy = np.polynomial.legendre.leggauss(Npy // 2)
    u_y = 0.5 * (math.log(12.0) - math.log(k_min * 0.1)) * tpy + 0.5 * (math.log(12.0) + math.log(k_min * 0.1))
    py_pos = np.exp(u_y)
    dpy_pos = py_pos * 0.5 * (math.log(12.0) - math.log(k_min * 0.1)) * wpy
    py = np.concatenate([-py_pos[::-1], py_pos])
    dpy = np.concatenate([dpy_pos[::-1], dpy_pos])

    n_f = 1.0 / math.sqrt(2.0 * math.pi)
    Fx = n_f * np.exp(-1j * np.outer(px, x)) * np.sqrt(dpx)[:, None]
    Fy = n_f * np.exp(-1j * np.outer(py, y)) * np.sqrt(dpy)[:, None]
    WX = Wxy * np.sqrt(np.outer(dx, dy))
    A_mat = np.einsum("ax,by,xy->abxy", Fx, Fy, WX).reshape(len(px) * len(py), Nx * Ny)

    PX, PY = np.meshgrid(px, py, indexing="ij")
    denom = (D_val**2 - E**2 + PX**4 + PY**2).ravel()
    R11 = (D_val + E) / denom
    R22 = (E - D_val) / denom
    R12 = ((PX**2) - 1j * PY).ravel() / denom
    R21 = ((PX**2) + 1j * PY).ravel() / denom
    Nxy = Nx * Ny
    M = np.zeros((2 * Nxy, 2 * Nxy), dtype=complex)
    AH = A_mat.conj().T
    M[:Nxy, :Nxy] = AH @ (R11[:, None] * A_mat)
    M[Nxy:, Nxy:] = AH @ (R22[:, None] * A_mat)
    M[:Nxy, Nxy:] = AH @ (R12[:, None] * A_mat)
    M[Nxy:, :Nxy] = AH @ (R21[:, None] * A_mat)
    M = 0.5 * (M + M.conj().T)
    ev = np.sort(np.linalg.eigvalsh(M))[::-1]
    return ev


def compute_b_and_A_general(pot_fn, D_val=1.0, L_space=10.0, U_cut=20.0):
    """Illustrative discrete parabolic-polar quadrature truncated to [-L_space, L_space]^2 and |kx|,|ky| <= 12."""
    tx, wx = np.polynomial.legendre.leggauss(96)
    x = L_space * tx
    dx = L_space * wx
    ty, wy = np.polynomial.legendre.leggauss(96)
    y = L_space * ty
    dy = L_space * wy
    X, Y = np.meshgrid(x, y, indexing="ij")
    Uxy = pot_fn(X, Y)
    W_xy = Uxy * np.outer(dx, dy)
    M_val = float(np.sum(W_xy))
    c_star = float(mp.gamma(mp.mpf(1) / 4) ** 2 / (8 * mp.pi ** mp.mpf("1.5")))
    A_val = M_val * (2.0 * D_val) ** 0.75 * c_star

    # Parabolic-polar grid over all 4 quadrants, split [0, 4] and [4, U_cut]
    tu1, wu1 = np.polynomial.legendre.leggauss(72)
    tu2, wu2 = np.polynomial.legendre.leggauss(48)
    u = np.concatenate([4.0 * 0.5 * (tu1 + 1.0), 4.0 + (U_cut - 4.0) * 0.5 * (tu2 + 1.0)])
    du = np.concatenate([4.0 * 0.5 * wu1, (U_cut - 4.0) * 0.5 * wu2])
    ts, ws = np.polynomial.legendre.leggauss(64)
    s = 0.5 * (ts + 1.0)
    ds = 0.5 * ws
    t_ang = 1.0 - s**2
    rad = np.sqrt((2.0 - s**2) * (1.0 + t_ang**2))
    s_jac = (2.0 / rad) * ds

    U_g, S_t = np.meshgrid(u, t_ang, indexing="ij")
    _, S_kf = np.meshgrid(u, s * rad, indexing="ij")
    KX_p = U_g * S_t
    KY_p = (U_g**2) * S_kf
    W_us = np.outer(2.0 * du, s_jac)
    # Evaluate numerical Fourier transform inside truncated rectangular band |kx|,|ky| <= 12
    in_band = (KX_p <= 12.0) & (KY_p <= 12.0)

    total_int = 0.0
    for sx in (1.0, -1.0):
        for sy in (1.0, -1.0):
            uhat_sq = np.zeros(KX_p.shape)
            kx_sel = (sx * KX_p)[in_band]
            ky_sel = (sy * KY_p)[in_band]
            if kx_sel.size > 0:
                ex = np.exp(-1j * np.outer(kx_sel, x))
                ey = np.exp(-1j * np.outer(ky_sel, y))
                uhat_vals = np.einsum("ki,ij,kj->k", ex, W_xy, ey)
                uhat_sq[in_band] = np.abs(uhat_vals) ** 2
            diff_sq = uhat_sq - M_val**2
            total_int += float(np.sum((diff_sq / (U_g**2)) * W_us))

    # Analytic tail for u in [U_cut, inf) assuming |U_hat| << M_val
    ang_full = math.pi * math.sqrt(2.0) * c_star
    tail = 4.0 * (2.0 / U_cut) * (-(M_val**2)) * ang_full
    b_val = (2.0 * D_val / M_val) * (total_int + tail) / (4.0 * math.pi**2)
    return M_val, A_val, b_val


def main():
    analytic_integral_checks()
    c_star, A_f, A4_f, b_exact = exact_constants(D=1.0)

    print("\n[2b] Cross-Check General Singularity-Free Routine Against Benchmark", flush=True)
    M_chk, A_chk, b_chk = compute_b_and_A_general(
        lambda x, y: (1.0 / np.cosh(x) ** 2) * (1.0 / np.cosh(y) ** 2), D_val=1.0
    )
    print(f"  General routine on sech^2*sech^2: b={b_chk:.10f} vs exact b={b_exact:.10f} (err={abs(b_chk - b_exact):.2e})", flush=True)
    assert abs(b_chk - b_exact) < 1e-6, f"General b routine mismatch: {b_chk} vs {b_exact}"

    print("\n[3] Birman-Schwinger Convergence & Samples (D=1, U=sech^2(x)sech^2(y))", flush=True)
    eps_list = [1e-2, 1e-3, 1e-4, 1e-5]
    b_ests = []
    v2_evens = []
    v1_odds = []
    for eps in eps_list:
        ev_e = bs_sech2_eigenvalues(1.0 - eps, par_x=0)
        ev_o = bs_sech2_eigenvalues(1.0 - eps, par_x=1)
        v1_e = 1.0 / ev_e[0]
        v2_e = 1.0 / ev_e[1]
        v1_o = 1.0 / ev_o[0]
        b_est = (1.0 / v1_e) - A_f * (eps ** (-0.25))
        rat2 = eps / (A4_f * (v1_e**4) * (1.0 + 4.0 * b_exact * v1_e))
        b_ests.append(b_est)
        v2_evens.append(v2_e)
        v1_odds.append(v1_o)
        print(
            f"  eps={eps:6.0e} | v1={v1_e:.7f} | 1/v1 - A*eps^(-1/4)={b_est:10.5f} | 2-term ratio={rat2:.5f} | v2_even={v2_e:.5f} | v1_odd={v1_o:.5f}",
            flush=True,
        )

    assert abs(b_ests[-1] - b_exact) < 0.12, f"b_est did not approach b_exact: {b_ests[-1]} vs {b_exact}"
    assert all(abs(b_ests[i+1] - b_exact) < abs(b_ests[i] - b_exact) for i in range(len(b_ests)-1))
    assert min(v2_evens) > 1.70
    assert 1.30 < v1_odds[-1] < 1.55

    print("\n[3b] Direct Expectation <e, K(E) e> - A*eps^(-1/4) (eps=1e-2..1e-8)", flush=True)
    tpx, wpx = np.polynomial.legendre.leggauss(320)
    u_x = 0.5 * (math.log(25.0) - math.log(1e-13)) * tpx + 0.5 * (math.log(25.0) + math.log(1e-13))
    px = np.exp(u_x)
    dpx = px * 0.5 * (math.log(25.0) - math.log(1e-13)) * wpx
    tpy, wpy = np.polynomial.legendre.leggauss(300)
    u_y = 0.5 * (math.log(25.0) - math.log(1e-15)) * tpy + 0.5 * (math.log(25.0) + math.log(1e-15))
    py = np.exp(u_y)
    dpy = py * 0.5 * (math.log(25.0) - math.log(1e-15)) * wpy

    def uhat_1d_np(k):
        z = 0.5 * math.pi * k
        z_safe = np.minimum(z, 60.0)
        return np.where(
            z < 1e-4,
            2.0 * (1.0 - z**2 / 6.0 + 7.0 * z**4 / 360.0),
            np.where(z < 60.0, 2.0 * z_safe / np.sinh(z_safe), 0.0),
        )

    UX, UY = np.meshgrid(uhat_1d_np(px), uhat_1d_np(py), indexing="ij")
    PX, PY = np.meshgrid(px, py, indexing="ij")
    U2 = (UX * UY) ** 2
    W_k = np.outer(dpx, dpy) / (math.pi**2)
    for eps in [1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-8]:
        E = 1.0 - eps
        s = eps * (2.0 - eps)
        k11_diag = ((1.0 + E) / 4.0) * float(np.sum((U2 / (PX**4 + PY**2 + s)) * W_k))
        b_diag = k11_diag - A_f * (eps ** (-0.25))
        print(f"  eps={eps:6.0e} | <e, K(E) e> - A*eps^(-1/4) = {b_diag:11.6f} (exact b={b_exact:.6f})", flush=True)

    print("\n[4] Discretized Lower-Half Gap Illustration (E <= 0)", flush=True)
    for E_neg in [0.0, -0.5, -0.95]:
        ev_e = bs_sech2_eigenvalues(E_neg, par_x=0)
        ev_o = bs_sech2_eigenvalues(E_neg, par_x=1)
        print(f"  E={E_neg:5.2f} | lambda_max(K_even)={ev_e[0]:.6f} | lambda_max(K_odd)={ev_o[0]:.6f}", flush=True)
        assert ev_e[0] < 1.5

    print("\n[5] Illustrative Nonsymmetric Non-Separable Potential Check", flush=True)
    def U_asym(x, y):
        return (1.0 / np.cosh(x - 0.35) ** 2) * (1.0 / np.cosh(y + 0.25) ** 2) * (
            1.0 + 0.30 * np.tanh(x) + 0.25 * np.sin(y) / np.cosh(y)
        )

    M_a, A_a, b_a = compute_b_and_A_general(U_asym, D_val=1.0)
    print(f"  U_asym: M={M_a:.8f}, A={A_a:.8f}, b={b_a:.8f} (b < 0)", flush=True)
    assert b_a < 0.0
    b_ests_a = []
    for eps in [1e-2, 1e-3, 1e-4]:
        ev_a = bs_general_2d(1.0 - eps, U_asym, D_val=1.0)
        v1_a = 1.0 / ev_a[0]
        v2_a = 1.0 / ev_a[1]
        b_est_a = (1.0 / v1_a) - A_a * (eps ** (-0.25))
        b_ests_a.append(b_est_a)
        print(f"  eps={eps:6.0e} | v1={v1_a:.7f} | 1/v1 - A*eps^(-1/4)={b_est_a:9.5f} (b={b_a:.5f}) | v2={v2_a:.5f}", flush=True)
        assert v2_a > 1.0
    assert abs(b_ests_a[-1] - b_a) < abs(b_ests_a[0] - b_a)

    print("\n[6] Illustrative Check: Compactly Supported Non-Smooth Indicator Box", flush=True)
    def U_box(x, y):
        return np.where((np.abs(x) <= 1.0) & (np.abs(y) <= 1.0), 1.0, 0.0)

    ev_box_1 = bs_general_2d(1.0 - 1e-3, U_box, D_val=1.0, Lx=1.0, Ly=1.0, Nx=18, Ny=18)
    ev_box_2 = bs_general_2d(1.0 - 1e-4, U_box, D_val=1.0, Lx=1.0, Ly=1.0, Nx=18, Ny=18)
    M_box = 4.0
    A_box = M_box * (2.0 ** 0.75) * c_star
    b_est_1 = ev_box_1[0] - A_box * (1e-3 ** (-0.25))
    b_est_2 = ev_box_2[0] - A_box * (1e-4 ** (-0.25))
    print(f"  U_box: A={A_box:.8f} | eps=1e-3: 1/v1 - A*eps^-1/4={b_est_1:.5f}, v2={1/ev_box_1[1]:.4f}", flush=True)
    print(f"  U_box: A={A_box:.8f} | eps=1e-4: 1/v1 - A*eps^-1/4={b_est_2:.5f}, v2={1/ev_box_2[1]:.4f}", flush=True)
    assert 1.0 / ev_box_2[1] > 1.0

    print("\n[7] D-Scaling Illustration (A propto D^(3/4), b propto D)", flush=True)
    for D_test in [0.5, 2.0]:
        ev_d = bs_sech2_eigenvalues(D_test - 1e-4, par_x=0, D_val=D_test)
        A_d = 4.0 * (2.0 * D_test) ** 0.75 * c_star
        b_d = D_test * b_exact
        b_est_d = ev_d[0] - A_d * (1e-4 ** (-0.25))
        print(f"  D={D_test}: A(D)={A_d:.6f}, b(D)={b_d:.6f}, BS 1/v1 - A*eps^-1/4={b_est_d:.5f}", flush=True)
        assert abs(b_est_d - b_d) < 0.35

    print("\nALL PASS", flush=True)


if __name__ == "__main__":
    main()
