#!/usr/bin/env python3
"""Generate companion introduction figure for the 2D anisotropic semi-Dirac paper."""
import math
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent


def bs_v1_even(eps_val, Nx=24, Ny=26, Npx=52, Npy=52, k_min=1e-5):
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
    Fx = nx * np.cos(np.outer(px, x)) * np.sqrt(dpx)[:, None]
    Fy = ny * np.exp(-1j * np.outer(py, y2)) * np.sqrt(dpy)[:, None]
    A_mat = np.einsum("ax,by,xy->abxy", Fx, Fy, np.outer(ux * np.sqrt(dx), uy2 * np.sqrt(dy2)))
    A_mat = A_mat.reshape(len(px) * len(py), Nx * Ny)

    E_val = 1.0 - float(eps_val)
    PX, PY = np.meshgrid(px, py, indexing="ij")
    denom = (1.0 - E_val**2 + PX**4 + PY**2).ravel()
    R11 = (1.0 + E_val) / denom
    R22 = (E_val - 1.0) / denom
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
    return 1.0 / ev[0]


def main():
    c_star = math.gamma(0.25) ** 2 / (8.0 * math.pi ** 1.5)
    A_exact = 4.0 * (2.0 ** 0.75) * c_star
    A4_exact = A_exact**4
    b_exact = -2.961385337248998

    plt.rcParams.update({
        "font.family": "serif",
        "font.size": 10,
        "axes.labelsize": 11,
        "axes.titlesize": 11,
        "legend.fontsize": 8.8,
        "xtick.labelsize": 9.5,
        "ytick.labelsize": 9.5,
    })

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.6, 4.3), dpi=150)
    fig.subplots_adjust(wspace=0.28, bottom=0.15, top=0.89, left=0.08, right=0.98)

    # Panel (a): Anisotropic dispersion slices & single bound state near +D
    k = np.linspace(-1.35, 1.35, 400)
    ep_x = np.sqrt(1.0 + k**4)
    em_x = -ep_x
    ep_y = np.sqrt(1.0 + k**2)
    em_y = -ep_y

    ax1.axhspan(-1.0, 1.0, color="#64748b", alpha=0.12)
    ax1.axhspan(-1.0, 0.0, color="#ef4444", alpha=0.09)
    ax1.axhline(1.0, color="#334155", lw=1.0, ls=":")
    ax1.axhline(-1.0, color="#334155", lw=1.0, ls=":")
    ax1.axhline(0.0, color="#94a3b8", lw=0.8, ls="-.")
    ax1.plot(k, ep_y, color="#0f766e", lw=1.6, ls="--", label=r"Massive Dirac axis ($k_x=0$): $\pm\sqrt{D^2+k_y^2}$")
    ax1.plot(k, em_y, color="#0f766e", lw=1.6, ls="--")
    ax1.plot(k, ep_x, color="#1d4ed8", lw=2.0, label=r"Quartic semi-Dirac axis ($k_y=0$): $\pm\sqrt{D^2+k_x^4}$")
    ax1.plot(k, em_x, color="#1d4ed8", lw=2.0)
    ax1.axhline(0.84, color="#b91c1c", lw=2.0, label=r"Single bound state $E(v) = D - \varepsilon(v)$")
    ax1.text(0.0, -0.52, "Lower gap $(-D, 0]$\n(no weak-coupling states)", ha="center", va="center", color="#991b1b", fontsize=8.8)
    ax1.set_xlim(-1.35, 1.35)
    ax1.set_ylim(-2.15, 2.95)
    ax1.set_xlabel(r"Momentum coordinate $k_x$ or $k_y$")
    ax1.set_ylabel(r"Energy $E / D$")
    ax1.set_title("(a) Anisotropic semi-Dirac edge & spectral gap")
    ax1.legend(loc="upper center", frameon=True, framealpha=0.95, fontsize=8.0)

    # Panel (b): Binding energy eps(v) vs one-term and two-term laws
    eps_grid = np.logspace(-5.0, -1.6, 12)
    v_grid = np.array([bs_v1_even(e) for e in eps_grid])
    v_smooth = np.linspace(0.025, float(v_grid[-1]), 200)
    v_two = np.linspace(0.025, 0.058, 120)
    eps_1term = A4_exact * (v_smooth**4)
    eps_2term = A4_exact * (v_two**4) * (1.0 + 4.0 * b_exact * v_two)

    ax2.loglog(v_smooth, eps_1term, "--", color="#64748b", lw=1.6, label=r"Leading term $A^4 v^4$")
    ax2.loglog(v_two, eps_2term, "-", color="#b91c1c", lw=1.9, label=r"Two-term law $A^4 v^4(1 + 4bv)$ ($b < 0$)")
    ax2.loglog(v_grid, eps_grid, "o", color="#1d4ed8", ms=5.2, label=r"Birman-Schwinger $\varepsilon(v) = D - E(v)$")
    ax2.set_xlim(0.025, 0.34)
    ax2.set_ylim(5e-6, 0.08)
    ax2.set_xticks([0.03, 0.05, 0.1, 0.2, 0.3])
    ax2.set_xticklabels(["0.03", "0.05", "0.1", "0.2", "0.3"])
    ax2.xaxis.set_minor_formatter(plt.NullFormatter())
    ax2.set_xlabel(r"Attractive coupling $v$")
    ax2.set_ylabel(r"Binding energy $\varepsilon(v) = D - E(v)$")
    ax2.set_title(r"(b) Quartic binding law ($D=1$, $\mathrm{sech}^2 x\,\mathrm{sech}^2 y$)")
    ax2.grid(which="both", alpha=0.22, ls=":")
    ax2.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=8.4)

    out_pdf = HERE / "fig1_anisotropic_edge.pdf"
    out_png = HERE / "fig1_anisotropic_edge.png"
    fig.savefig(out_pdf)
    fig.savefig(out_png, dpi=180)
    plt.close(fig)
    print(f"Wrote {out_pdf} and {out_png}")


if __name__ == "__main__":
    main()
