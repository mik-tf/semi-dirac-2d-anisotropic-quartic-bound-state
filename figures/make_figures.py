#!/usr/bin/env python3
"""Generate publication figures for the 2D anisotropic semi-Dirac paper."""
import math
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent


def bs_sech2_grid(E_val, par_x=0, D_val=1.0, Nx=24, Ny=26, Npx=52, Npy=52, k_min=1e-5):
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
    Fx = (nx * np.cos(np.outer(px, x)) if par_x == 0 else nx * np.sin(np.outer(px, x))) * np.sqrt(dpx)[:, None]
    Fy = ny * np.exp(-1j * np.outer(py, y2)) * np.sqrt(dpy)[:, None]
    A_mat = np.einsum("ax,by,xy->abxy", Fx, Fy, np.outer(ux * np.sqrt(dx), uy2 * np.sqrt(dy2)))
    A_mat = A_mat.reshape(len(px) * len(py), Nx * Ny)

    PX, PY = np.meshgrid(px, py, indexing="ij")
    denom = (D_val**2 - E_val**2 + PX**4 + PY**2).ravel()
    R11 = (D_val + E_val) / denom
    R22 = (E_val - D_val) / denom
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
    return np.sort(np.linalg.eigvalsh(M))[::-1]


def main():
    c_star = math.gamma(0.25) ** 2 / (8.0 * math.pi ** 1.5)
    A_exact = 4.0 * (2.0 ** 0.75) * c_star
    b_exact = -2.961385337248998

    eps_vals = np.array([2e-2, 1e-2, 5e-3, 2e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5])
    v1_even, v2_even, v1_odd = [], [], []
    for eps in eps_vals:
        ev_e = bs_sech2_grid(1.0 - float(eps), par_x=0)
        ev_o = bs_sech2_grid(1.0 - float(eps), par_x=1)
        v1_even.append(1.0 / ev_e[0])
        v2_even.append(1.0 / ev_e[1])
        v1_odd.append(1.0 / ev_o[0])
    v1_even = np.array(v1_even)
    v2_even = np.array(v2_even)
    v1_odd = np.array(v1_odd)
    eps_q = eps_vals ** 0.25
    b_est = (1.0 / v1_even) - A_exact * (eps_vals ** -0.25)

    # Panel (a) uses k_min=1e-13..25 matching code/verify_semi_dirac.py [3b]
    tpx, wpx = np.polynomial.legendre.leggauss(320)
    u_x = 0.5 * (math.log(25.0) - math.log(1e-13)) * tpx + 0.5 * (math.log(25.0) + math.log(1e-13))
    px = np.exp(u_x)
    dpx = px * 0.5 * (math.log(25.0) - math.log(1e-13)) * wpx
    tpy, wpy = np.polynomial.legendre.leggauss(300)
    u_y = 0.5 * (math.log(25.0) - math.log(1e-15)) * tpy + 0.5 * (math.log(25.0) + math.log(1e-15))
    py = np.exp(u_y)
    dpy = py * 0.5 * (math.log(25.0) - math.log(1e-15)) * wpy

    def uhat_1d(k):
        z = 0.5 * math.pi * k
        z_safe = np.minimum(z, 60.0)
        return np.where(z < 1e-4, 2.0 * (1.0 - z**2 / 6.0 + 7.0 * z**4 / 360.0), np.where(z < 60.0, 2.0 * z_safe / np.sinh(z_safe), 0.0))

    UX, UY = np.meshgrid(uhat_1d(px), uhat_1d(py), indexing="ij")
    PX, PY = np.meshgrid(px, py, indexing="ij")
    U2 = (UX * UY) ** 2
    Wk = np.outer(dpx, dpy) / (math.pi**2)
    b_diag = []
    for eps in eps_vals:
        E = 1.0 - float(eps)
        s = float(eps) * (2.0 - float(eps))
        k11 = ((1.0 + E) / 4.0) * float(np.sum((U2 / (PX**4 + PY**2 + s)) * Wk))
        b_diag.append(k11 - A_exact * (float(eps) ** -0.25))
    b_diag = np.array(b_diag)

    plt.rcParams.update({
        "font.family": "serif",
        "font.size": 10,
        "axes.labelsize": 11,
        "axes.titlesize": 11,
        "legend.fontsize": 9,
        "xtick.labelsize": 9.5,
        "ytick.labelsize": 9.5,
    })

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.6, 4.3), dpi=150)
    fig.subplots_adjust(wspace=0.28, bottom=0.15, top=0.89, left=0.08, right=0.98)

    # Panel (a): Residual 1/v1 - A*eps^{-1/4} vs eps^{1/4}
    ax1.axhline(b_exact, color="#b91c1c", ls="--", lw=1.4, label=rf"Exact $b = {b_exact:.5f}$")
    ax1.plot(eps_q, b_diag, "s-", color="#0f766e", lw=1.5, ms=4.5, label=r"$\langle e, K(E) e\rangle - A\varepsilon^{-1/4}$")
    ax1.plot(eps_q, b_est, "o-", color="#1d4ed8", lw=1.8, ms=5.0, label=r"Full BS: $v_1(\varepsilon)^{-1} - A\varepsilon^{-1/4}$")
    ax1.plot([0.0], [b_exact], "D", color="#b91c1c", ms=6.0, zorder=5)
    ax1.set_xlim(-0.01, 0.395)
    ax1.set_ylim(-3.12, -2.25)
    ax1.set_xlabel(r"$\varepsilon^{1/4} = (D - E)^{1/4}$")
    ax1.set_ylabel(r"Subleading residual")
    ax1.set_title(r"(a) Two-term extraction ($D=1$, $\mathrm{sech}^2 x\,\mathrm{sech}^2 y$)")
    ax1.grid(alpha=0.25, ls=":")
    ax1.legend(loc="upper left", frameon=True, framealpha=0.92)

    # Panel (b): Weak-coupling samples across sectors
    ax2.axhline(float(v1_odd[-1]), color="#0f766e", ls="--", lw=1.1, alpha=0.75)
    ax2.plot(eps_q, v1_even, "o-", color="#1d4ed8", lw=1.8, ms=5.0, label=r"$v_{1,\mathrm{even}}(\varepsilon)$ (top $x$-even)")
    ax2.plot(eps_q, v1_odd, "^-", color="#0f766e", lw=1.6, ms=5.0, label=rf"$v_{{1,\mathrm{{odd}}}}(\varepsilon)$ ($v_{{1,\mathrm{{odd}}}}(10^{{-5}}) \approx {v1_odd[-1]:.2f}$)")
    ax2.plot(eps_q, v2_even, "s-", color="#7c3aed", lw=1.6, ms=4.5, label=rf"$v_{{2,\mathrm{{even}}}}(\varepsilon)$ ($v_{{2,\mathrm{{even}}}}(10^{{-5}}) \approx {v2_even[-1]:.2f}$)")
    ax2.text(0.285, 0.50, r"Finite-$E$ samples:" + "\n" + r"$1/m(D-\varepsilon) > 1/m^*$", color="#0f766e", fontsize=8.6, ha="center", va="center",
             bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#0f766e", alpha=0.94, lw=0.8))
    ax2.set_xlim(0.0, 0.395)
    ax2.set_ylim(0.0, 2.35)
    ax2.set_xlabel(r"$\varepsilon^{1/4} = (D - E)^{1/4}$")
    ax2.set_ylabel(r"Coupling strength $v$")
    ax2.set_title(r"(b) Top $x$-even vs. higher-sector samples")
    ax2.grid(alpha=0.25, ls=":")
    ax2.legend(loc="upper left", bbox_to_anchor=(0.015, 0.59), frameon=True, framealpha=0.95, fontsize=8.3)

    out_pdf = HERE / "fig1_spectrum_asymptotics.pdf"
    out_png = HERE / "fig1_spectrum_asymptotics.png"
    fig.savefig(out_pdf)
    fig.savefig(out_png, dpi=180)
    plt.close(fig)
    print(f"Wrote {out_pdf} and {out_png}")


if __name__ == "__main__":
    main()
