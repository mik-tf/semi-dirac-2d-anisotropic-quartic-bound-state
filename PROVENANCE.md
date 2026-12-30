# Provenance

Author model family: Gemini (Google)
Referee model family: ChatGPT (OpenAI)
Priority auditor model family: ChatGPT (OpenAI)

## Commit log

| Date (UTC) | Commit | Milestone |
|---|---|---|
| 2026-12-30 | `dbb5914a6` | Initial manuscript (`paper.md`), companion introduction (`intro/intro.md`), figures, pure-Python verification (`code/verify_semi_dirac.py`, `code/run_all.py`), Lean 4 formalization (`lean/SemiDirac.lean`, `lean/Challenge.lean`), and boundary scan (`results/boundary_scan.txt`). |
| 2026-12-30 | `da26238b7` | Round 1 fixes: psi = sgn(x) W odd-sector proof and endpoint 0 < v <= v_c^odd, singularity-free b quadrature, general routine tail fix, MT-431 prose inventory, and bib updates. |
| 2026-12-30 | `7a3208227` | Round 2 fixes: scalar T(k)^(-1) local non-integrability comparison, KVW07 pagination (827-838), lambda_max(K(E)) <= ||K(0)|| lower-gap bound, 50-digit leggauss_mp nodes, CFF software root type, and leanchecker EXIT=0 receipts. |

## Authorship

- Idea and mathematical direction: Michaël Perreault, ORCID 0009-0003-0017-7658 (with consent of all named authors).
- AI assistance: disclosed in the paper's `Use of AI` section using canonical product-family names (`ChatGPT (OpenAI)`, `Gemini (Google)`, and `Grok (xAI)`), checked by an independent cross-family referee.

## Unformalized-Prose Lemma Inventory

| Lemma / Result | Status (new or cited) | Why not in Lean/C99 | Checked by independent referee family |
|---|---|---|---|
| Lemma 2.1 (Essential spectrum and Hilbert-Schmidt resolvent) | new (uses cited Weyl theorem) | Infinite-dimensional Fourier multiplier and Hilbert-Schmidt / Weyl essential spectrum beyond current Mathlib scope | ChatGPT (OpenAI) |
| Lemma 2.2 (Birman-Schwinger equivalence, monotonicity, and lower half-gap exclusion) | new (uses standard Birman-Schwinger principle) | Unbounded self-adjoint resolvent derivative on Hilbert space domain beyond current Mathlib scope | ChatGPT (OpenAI) |
| Lemma 3.1 (Anisotropic Beta constant $c_* = \Gamma(1/4)^2/(8\pi^{3/2})$) | new (standard Beta integral evaluation) | Improper two-dimensional Fourier integral evaluation; checked independently to 50 digits in `mpmath` | ChatGPT (OpenAI) |
| Lemma 3.2 (Compact remainder convergence $B(E) \to B_*$ and $b < 0$) | new | Dyadic anisotropic shell decomposition, $L^2(\mathbb{R}^4)$ dominated convergence, and Fubini theorem beyond current Mathlib scope | ChatGPT (OpenAI) |
| Theorems 1.1 and 1.2 prose assembly (min-max crossing, simplicity, edge localization, and passage to Lean lemmas) | new | Spectral min-max principle for compact self-adjoint operators and uniform resolvent localization $[D/2, D-\delta]$ beyond current Mathlib scope | ChatGPT (OpenAI) |
| Theorem 1.3(1) ($x$-odd compactness, $\psi = \mathrm{sgn}(x) W$ positivity, and strict monotonicity $m(E) < m^*$) | new | Infinite-dimensional compact restriction, Plancherel positivity, and strict monotonicity on $(0, D)$ | ChatGPT (OpenAI) |

## Cross-Family Adversarial Priority Audit

- Auditor model family: ChatGPT (OpenAI)
- Adjacent proof bodies audited directly: `arXiv:2007.01643` / `doi:10.1016/j.physleta.2020.126991` (Krejčiřík & Antunes 2021, Eq. (1) and Eqs. (5)-(9) inspected) and `arXiv:1610.09891` (Hoang, Hundertmark, Richter & Vugalter 2023, Theorem 1.1 inspected). Abstract and publisher metadata verified for `doi:10.1103/PhysRevLett.103.016402` (Banerjee et al. 2009), `doi:10.1103/PhysRevLett.100.236405` (Dietl et al. 2008), `doi:10.1016/0003-4916(76)90038-5` (Simon 1976), `doi:10.1016/0003-4916(77)90015-X` (Klaus 1977), and `doi:10.1007/s00220-007-0318-z` (Kovařík, Vugalter & Weidl 2007).
- Scope note: Proof bodies and intermediate estimates of the closest semi-Dirac and weak-binding works (`KA21` Eq. (1) and Eqs. (5)-(9) where the gap parameter enters inside $\sigma_x$ giving a quadratic band minimum $(k_x^2+\delta)^2+k_y^2$, and `HHRV23` Theorem 1.1 on scalar kinetic-energy integrability without the $2\times 2$ spinor rank-one count or upper-diagonal correction $b < 0$) were inspected beyond title/abstract searches. Automated OpenAlex queries returned HTTP 429 rate-limit errors during the 2026-12-30 sweep, and Google Scholar, MathSciNet, and zbMATH were not separately queried (see the internal dated news-check record for per-source depth and limitations).
- Status: NO PRIOR PROOF IDENTIFIED IN SEARCHED SOURCES (partial-coverage audit; no prior proof of the combined Theorem 1.1-1.3 result found in the inspected proof bodies or searched records under the disclosed OpenAlex 429 and unqueried-database limits).
