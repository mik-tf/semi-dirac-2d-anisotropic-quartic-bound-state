# Single weak-coupling bound state and exact two-term quartic asymptotics at a two-dimensional anisotropic massive semi-Dirac edge

Michaël Perreault (ORCID 0009-0003-0017-7658), Independent researcher

Version 1.0.1, 2026-12-31.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25840095.svg)](https://doi.org/10.5281/zenodo.25840095)

Prerelease snapshot; target public repository `https://github.com/mik-tf/semi-dirac-2d-anisotropic-quartic-bound-state` (DOI to be added on release).

An analytic proof (with Lean 4 formalization of four core finite-rank, inversion, and matrix-obstruction lemmas plus pure-Python numerical verification) of an unconditional single weak-coupling bound state, exact two-term quartic binding asymptotics, and parity-sector dichotomy for the two-dimensional anisotropic massive semi-Dirac Hamiltonian $H(v) = (-\partial_x^2)\sigma_x - i\partial_y\sigma_y + D\sigma_z - v U(x, y) I$ ($D > 0$, $v > 0$).

## Main results

- **Unconditional single weak-coupling bound state (Theorem 1.1):** For every bounded, nonnegative, nonzero potential $U \in L^\infty(\mathbb{R}^2)$ with finite fourth moment $\int_{\mathbb{R}^2} (1 + |x|^4) U(x)\,dx < \infty$ (without any spatial symmetry assumption), $H(v)$ has no eigenvalues in $(-D, 0]$ and possesses a unique simple eigenvalue $E(v) \in (0, D)$ near $+D$ for all sufficiently small $v > 0$.
- **Exact two-term quartic asymptotics (Theorem 1.2):** Setting $\varepsilon(v) = D - E(v) > 0$, $M = \int_{\mathbb{R}^2} U(x, y)\,dx\,dy > 0$, $c_* = \Gamma(1/4)^2 / (8\pi^{3/2})$, and $A = M(2D)^{3/4} c_*$, the binding energy obeys
  $$v^{-1} = A \varepsilon(v)^{-1/4} + b + o(1), \qquad \varepsilon(v) = A^4 v^4 (1 + 4 b v + o(v)) \qquad (v \to 0^+),$$
  where $b = \frac{2D}{M} \int_{\mathbb{R}^2} \frac{|\hat{U}(k)|^2 - M^2}{k_x^4 + k_y^2} \frac{dk}{(2\pi)^2} < 0$ is finite and strictly negative.
- **Parity-sector dichotomy (Theorem 1.3):** When $U(-x, y) = U(x, y)$, the $x$-odd restriction of the limiting Birman-Schwinger remainder $B_*$ is compact with strictly positive top eigenvalue $\lambda_{\max}(B_*|_{\mathrm{odd}}) > 0$; no $x$-odd gap eigenvalue exists for $0 < v \le v_c^{\mathrm{odd}} := 1/\lambda_{\max}(B_*|_{\mathrm{odd}})$, while an $x$-odd eigenvalue enters $(0, D)$ from $+D$ for $v > v_c^{\mathrm{odd}}$ sufficiently close to the threshold (specifically $v_c^{\mathrm{odd}} < v < 1/\lambda_{\max}(B(0)|_{\mathrm{odd}})$). Conversely, no constant $2 \times 2$ unitary matrix preserves $\sigma_x, \sigma_z$ and reverses $\sigma_y$, so no ordinary $y$-odd invariant sector exists.

## Contents

- `semi-dirac-2d-anisotropic-quartic-bound-state.pdf` and `paper.md`: the research paper.
- `intro/`: a plain-language companion introduction (`intro.md`, `intro.pdf`) and figure (`intro/figures/make_intro_figure.py`).
- `figures/`: the manuscript figure (`figures/fig1_spectrum_asymptotics.pdf`) and `figures/make_figures.py`.
- `lean/`: Lean 4 formalization of the finite-rank perturbation bound, quartic inversion, and y-parity unitary obstruction (`lean/SemiDirac.lean`, `lean/SemiDirac/RankOnePerturbation.lean`, `lean/SemiDirac/QuarticAsymptotics.lean`, `lean/SemiDirac/ParityObstruction.lean`, `lean/AxiomsCheck.lean`, and `lean/Challenge.lean`).
- `code/`: pure-Python numerical verification and illustrative spectral suite (`code/verify_semi_dirac.py`, `code/run_all.py`) using `numpy` and `mpmath`.
- `results/`: verification logs (`results/verify_semi_dirac.txt`, `results/boundary_scan.txt`, `results/lean_verify.txt`) and `results/SHA256SUMS`.
- `PROVENANCE.md`: timeline, authorship, and verification record.

## Verification

On Linux with Python 3 (`numpy` and `mpmath`):

```bash
OMP_NUM_THREADS=1 nice -n 19 python3 code/run_all.py
```

For the Lean 4 formalization (Lean 4.36.0 and Mathlib v4.36.0):

```bash
cd lean && lake build && lake env lean AxiomsCheck.lean
```

## Licenses

The manuscripts and figures are under CC BY 4.0 (`LICENSE-paper.md`). The code and Lean 4 formalization are under the MIT license (`LICENSE`).
