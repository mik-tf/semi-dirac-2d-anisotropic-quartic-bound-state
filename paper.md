---
title: "Single weak-coupling bound state and exact two-term quartic asymptotics at a two-dimensional anisotropic massive semi-Dirac edge"
author: "Michaël Perreault"
description: "A proof of an unconditional single weak-coupling bound state and exact two-term quartic binding asymptotics for two-dimensional anisotropic massive semi-Dirac Hamiltonians without spatial symmetry, plus the parity threshold dichotomy and Lean 4 formalization."
date: "2026-12-31"
format: "article"
toc: false
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Anisotropic 2D semi-Dirac massive edge"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    \usepackage{needspace}
    \numberwithin{theorem}{section}\numberwithin{lemma}{section}
    \makeatletter\AtBeginDocument{\let\c@corollary\c@theorem\let\thecorollary\thetheorem}\makeatother
    ```
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** We prove an unconditional weak-coupling bound-state count and an exact two-term quartic binding expansion for the two-dimensional anisotropic massive semi-Dirac Hamiltonian $H(v) = (-\partial_x^2)\sigma_x - i\partial_y\sigma_y + D\sigma_z - v U(x, y) I$, where $D > 0$ and $U \in L^\infty(\mathbb{R}^2)$ is nonnegative, nonzero, and has finite fourth moment $\int_{\mathbb{R}^2} (1 + |x|^4) U(x)\,dx < \infty$, with no spatial symmetry assumed. Using the Birman-Schwinger operator $K(E) = \sqrt{U}(H_0 - E)^{-1}\sqrt{U}$ and an anisotropic infrared decomposition separating the rank-one singularity $(D + E) c_* (D^2 - E^2)^{-1/4} |g\rangle\langle g|$ (with $g = (\sqrt{U}, 0)^T$) from a compact remainder $B(E) \to B_*$ in operator norm, we prove three results. First, for all sufficiently small $v > 0$, $H(v)$ has no eigenvalues in $(-D, 0]$ and possesses exactly one simple eigenvalue $E(v) \in (0, D)$ near $+D$. Second, setting $\varepsilon(v) = D - E(v) > 0$, $M = \int_{\mathbb{R}^2} U$, $c_* = \Gamma(1/4)^2 / (8\pi^{3/2})$, and $A = M(2D)^{3/4} c_*$, the binding energy obeys $v^{-1} = A\varepsilon(v)^{-1/4} + b + o(1)$ and $\varepsilon(v) = A^4 v^4 (1 + 4 b v + o(v))$ as $v \to 0^+$, with finite strictly negative constant $b = \frac{2D}{M}\int_{\mathbb{R}^2} (|\hat{U}(k)|^2 - M^2)(k_x^4 + k_y^2)^{-1}\,dk/(2\pi)^2 < 0$. Third, when $U(-x, y) = U(x, y)$, the $x$-odd restriction yields a critical threshold $v_c^{\mathrm{odd}} = 1/\lambda_{\max}(B_*|_{\mathrm{odd}}) \in (0, \infty)$ below and at which no $x$-odd gap eigenvalue exists and above which an $x$-odd eigenvalue emerges from $+D$ near $v_c^{\mathrm{odd}}$, whereas no constant $2 \times 2$ unitary matrix preserves $\sigma_x, \sigma_z$ and reverses $\sigma_y$. Core Hilbert-space perturbation bounds, quartic inversion asymptotics, and the $y$-parity obstruction are formalized in Lean 4 without `sorry`, supported by pure-Python verification.

**Keywords.** semi-Dirac Hamiltonian, anisotropic dispersion, weak coupling, Birman-Schwinger operator, quartic asymptotics, Lean 4.

**MSC 2020.** 81Q10, 35P15, 47A55.

*Version 1.0.1, 2026-12-31. DOI: [10.5281/zenodo.25840095](https://doi.org/10.5281/zenodo.25840095). Preprint. CC BY 4.0.*

# Introduction {#sec.intro}

Semi-Dirac quasiparticles in two dimensions exhibit a hybrid massless dispersion that is quadratic along one momentum axis and linear along the perpendicular axis, emerging at merged Dirac cones in strained honeycomb lattices and $\mathrm{TiO}_2/\mathrm{VO}_2$ heterostructures as shown by Dietl, Piéchon, and Montambaux [DPM08] and Banerjee, Singh, Pardo, and Pickett [BSPP09]. When a constant mass term $D\sigma_z$ ($D > 0$) opens a spectral gap $(-D, D)$, the unperturbed Hamiltonian on $L^2(\mathbb{R}^2; \mathbb{C}^2)$ reads
$$H_0 = (-\partial_x^2)\sigma_x - i\partial_y\sigma_y + D\sigma_z,$$
where $\sigma_x, \sigma_y, \sigma_z$ denote the standard Pauli matrices, with self-adjoint domain $\mathcal{D}(H_0) = \{f \in L^2(\mathbb{R}^2; \mathbb{C}^2) : k_x^2 \hat{f}, k_y \hat{f} \in L^2(\mathbb{R}^2; \mathbb{C}^2)\}$ and purely essential spectrum $\sigma(H_0) = \sigma_{\mathrm{ess}}(H_0) = (-\infty, -D] \cup [D, \infty)$. At $v = 0$, the upper energy band near $k = 0$ expands as $\sqrt{D^2 + k_x^4 + k_y^2} = D + (k_x^4 + k_y^2)/(2D) + O((k_x^4+k_y^2)^2)$, quartic in $k_x$ and quadratic in $k_y$. Introducing an attractive scalar potential $-v U(x, y) I$ ($v > 0$), one asks how many discrete eigenvalues appear inside the gap $(-D, D)$ at weak coupling and what asymptotic law governs their binding energy.

In classical scalar quantum mechanics, Simon [Sim76] established weak-coupling Birman-Schwinger criteria for localized nonzero attractive potentials in one and two dimensions, and Klaus [Kla77] derived weak-coupling asymptotic expansions in one dimension. Planar Schrödinger operators satisfy logarithmic Lieb-Thirring estimates as shown by Kovařík, Vugalter, and Weidl [KVW07], while Hoang, Hundertmark, Richter, and Vugalter [HHRV23, Theorem 1.1] connected general scalar kinetic-energy integrability with weak-coupling binding. Notice that for the scalar relativistic dispersion $T(k) = \sqrt{D^2 + q(k)} - D$ ($q(k) = k_x^4 + k_y^2$), the reciprocal $T(k)^{-1} = (\sqrt{D^2 + q(k)} + D)/q(k) \sim 2D/q(k)$ is not locally integrable at $k = 0$ ($\int_{|k_y| \le k_x^2} q(k)^{-1}\,dk = \infty$), which yields scalar weak binding via [HHRV23, Theorem 1.1]; here the $2\times 2$ matrix spinor structure isolates that singularity into a single upper-component rank-one channel, yielding both the unconditional one-state count and the exact upper-diagonal finite-part correction $b < 0$. For semi-Dirac models specifically, Krejčiřík and Antunes [KA21, Eq. (1) and Eqs. (5)-(9)] studied bound states when the gap parameter $\delta > 0$ enters inside the quadratic Pauli component $\sigma_x$, giving $(k_x^2 + \delta)^2 + k_y^2 = q + 2\delta k_x^2 + \delta^2$ with a quadratic minimum at $k = 0$ rather than an anticommuting mass $D\sigma_z$ producing the quartic-quadratic massive band edge $\sqrt{D^2 + k_x^4 + k_y^2} = D + (k_x^4 + k_y^2)/(2D) + O(q^2)$.

A targeted literature search across arXiv, Crossref, and reference citation networks of prior semi-Dirac and weak-coupling works found no prior proof of an unconditional single weak-coupling bound-state count, an exact two-term quartic binding law with strictly negative subleading coefficient $b < 0$, or an $x$-odd threshold versus $y$-parity unitary obstruction for $H(v)$ (full database scope and search limitations are recorded separately in the provenance metadata).

Let $U \in L^\infty(\mathbb{R}^2)$ be nonnegative, not identically zero, and satisfy the finite fourth-moment condition
$$\int_{\mathbb{R}^2} (1 + |x|^4) U(x)\,dx < \infty \qquad \bigl(x = (x_1, x_2) \in \mathbb{R}^2\bigr).$$
No spatial symmetry of $U$ is assumed in the first two theorems. Throughout, we write $W := \sqrt{U}$, $M := \int_{\mathbb{R}^2} U(x)\,dx > 0$, $\hat{f}(k) := \int_{\mathbb{R}^2} e^{-i k \cdot x} f(x)\,dx$ for the unnormalized Fourier transform with inverse measure $dk/(2\pi)^2$, $q(k) := k_x^4 + k_y^2$, and $s := D^2 - E^2$. We now state our three main results.

```{=latex}
\needspace{6\baselineskip}
\begin{theorem}[Unconditional single weak-coupling bound state]\label{thm.count}
Let $D > 0$ and let $U \in L^\infty(\mathbb{R}^2)$ be nonnegative, nonzero, and satisfy $\int_{\mathbb{R}^2}(1 + |x|^4) U(x)\,dx < \infty$. Consider $H(v) := H_0 - v U I$ on $\mathcal{D}(H_0)$. For every sufficiently small $v > 0$:
\begin{enumerate}[label=(\arabic*)]
\item $\sigma_{\mathrm{ess}}(H(v)) = (-\infty, -D] \cup [D, \infty)$;
\item $H(v)$ has no eigenvalues in the lower half-gap $(-D, 0]$;
\item $H(v)$ has exactly one eigenvalue $E(v)$ in $(-D, D)$, lying in $(0, D)$ near $+D$, and $E(v)$ is simple.
\end{enumerate}
\end{theorem}
```

<!-- statement
id: thm-count
label: PROVED
-->

The next theorem gives the exact two-term weak-coupling expansion of the binding energy $\varepsilon(v) := D - E(v) > 0$, including the strictly negative subleading correction $b$.

```{=latex}
\begin{theorem}[Exact two-term quartic binding asymptotics]\label{thm.asymptotics}
Under the hypotheses of Theorem~\ref{thm.count}, define
\[c_* := \frac{\Gamma(1/4)^2}{8\pi^{3/2}}, \qquad A := M (2D)^{3/4} c_*, \qquad b := \frac{2D}{M} \int_{\mathbb{R}^2} \frac{|\hat{U}(k)|^2 - M^2}{k_x^4 + k_y^2}\,\frac{dk}{(2\pi)^2}.\]
Then the integral defining $b$ converges absolutely, $b < 0$ strictly, and as $v \to 0^+$ the unique gap eigenvalue $E(v) = D - \varepsilon(v)$ satisfies
\[\frac{1}{v} = A \varepsilon(v)^{-1/4} + b + o(1), \qquad \varepsilon(v) = A^4 v^4 \bigl(1 + 4 b v + o(v)\bigr).\]
\end{theorem}
```

<!-- statement
id: thm-asymptotics
label: PROVED
-->

Our third theorem resolves the discrete symmetry sectors of $H(v)$, showing why $x$-reflection produces a genuine positive threshold for excited binding whereas $y$-reflection fails to leave any constant unitary representation invariant.

```{=latex}
\begin{theorem}[Parity-sector dichotomy]\label{thm.parity}
Under the hypotheses of Theorem~\ref{thm.count}:
\begin{enumerate}[label=(\arabic*)]
\item If $U(-x, y) = U(x, y)$ for almost every $(x, y) \in \mathbb{R}^2$, then $H(v)$ commutes with the $x$-reflection operator $(R_x f)(x, y) := f(-x, y)$. On the $x$-odd invariant subspace, the limiting Birman-Schwinger operator $B_*|_{\mathrm{odd}}$ is compact, self-adjoint, and has strictly positive top eigenvalue $\lambda_{\max}(B_*|_{\mathrm{odd}}) > 0$. Defining $v_c^{\mathrm{odd}} := 1/\lambda_{\max}(B_*|_{\mathrm{odd}}) \in (0, \infty)$, the $x$-odd sector has no eigenvalues in $(-D, D)$ for $0 < v \le v_c^{\mathrm{odd}}$ (including equality), whereas for $v > v_c^{\mathrm{odd}}$ sufficiently close to $v_c^{\mathrm{odd}}$ (specifically $v_c^{\mathrm{odd}} < v < 1/\lambda_{\max}(B(0)|_{\mathrm{odd}})$) an $x$-odd eigenvalue $E_{\mathrm{odd}}(v) \in (0, D)$ exists and converges to $D^-$ as $v \downarrow v_c^{\mathrm{odd}}$.
\item Conversely, no constant $2 \times 2$ unitary matrix $V$ satisfies $V \sigma_x V^* = \sigma_x$, $V \sigma_z V^* = \sigma_z$, and $V \sigma_y V^* = -\sigma_y$. Hence $y$-reflection $(x, y) \mapsto (x, -y)$ cannot be lifted to an invariant symmetry of $H(v)$ by a constant spinor conjugation, even when $U(x, -y) = U(x, y)$.
\end{enumerate}
\end{theorem}
```

<!-- statement
id: thm-parity
label: PROVED
-->

The rest of the paper is organized as follows. Section \ref{sec.bs} establishes essential spectrum invariance, compactness and monotonicity on $(-D, D)$ (strictly increasing on $(\ker W)^\perp$) of the gap Birman-Schwinger operator $K(E)$, and lower half-gap exclusion. Section \ref{sec.ir} carries out the anisotropic infrared decomposition $K(E) = (D + E) c_* s^{-1/4} |g\rangle\langle g| + B(E)$, proves operator-norm convergence $B(E) \to B_*$, and evaluates $b = \langle e, B_* e\rangle < 0$. Section \ref{sec.proofs} combines Schur-complement elimination and quartic inversion to prove Theorems \ref{thm.count} and \ref{thm.asymptotics}, and establishes the parity dichotomy of Theorem \ref{thm.parity}. Section \ref{sec.verify} summarizes the Lean 4 core formalization and numerical benchmarks.

# Birman-Schwinger reduction and lower-gap exclusion {#sec.bs}

We first verify that the perturbation $-v U I$ preserves the essential spectrum and admits a compact monotone Birman-Schwinger operator across $(-D, D)$ (strictly increasing on $(\ker W)^\perp$).

```{=latex}
\begin{lemma}[Essential spectrum and Hilbert-Schmidt resolvent]\label{lem.hs}
Let $D > 0$ and $U \in L^\infty(\mathbb{R}^2) \cap L^1(\mathbb{R}^2)$ with $U \ge 0$ and $W = \sqrt{U}$. Then:
\begin{enumerate}[label=(\arabic*)]
\item For every $E \in (-D, D)$, the weighted free resolvent $W(H_0 - E)^{-1}$ is Hilbert-Schmidt on $L^2(\mathbb{R}^2; \mathbb{C}^2)$, and $K(E) := W (H_0 - E)^{-1} W$ is a compact self-adjoint operator.
\item For every $v \in \mathbb{R}$, $U(H_0 - i)^{-1}$ is compact and $\sigma_{\mathrm{ess}}(H(v)) = (-\infty, -D] \cup [D, \infty)$.
\end{enumerate}
\end{lemma}
```

<!-- statement
id: lem-hs
label: PROVED
-->

*Proof of Lemma \ref{lem.hs}.* In momentum space, $\hat{H}_0(k) = k_x^2 \sigma_x + k_y \sigma_y + D\sigma_z$ satisfies $\hat{H}_0(k)^2 = (q(k) + D^2) I_2$, where $q(k) = k_x^4 + k_y^2$. For $E \in (-D, D)$ and $s = D^2 - E^2 > 0$, the free resolvent has Fourier multiplier symbol
$$\hat{R}_0(k; E) = \frac{\hat{H}_0(k) + E}{q(k) + s} = \frac{1}{q(k) + s}\begin{pmatrix} D + E & k_x^2 - i k_y \\ k_x^2 + i k_y & E - D \end{pmatrix}.$$
Its Frobenius norm squared satisfies
$$\|\hat{R}_0(k; E)\|_{\mathrm{HS}}^2 = \frac{(D+E)^2 + (E-D)^2 + 2 q(k)}{(q(k) + s)^2} \le \frac{C_E}{q(k) + s}$$
for a constant $C_E > 0$. Integrating $k_y$ first gives
$$\int_{-\infty}^\infty \frac{dk_y}{k_x^4 + k_y^2 + s} = \frac{\pi}{\sqrt{k_x^4 + s}},$$
and $\int_{-\infty}^\infty (k_x^4 + s)^{-1/2}\,dk_x < \infty$ since $(k_x^4 + s)^{-1/2} \sim |k_x|^{-2}$ as $|k_x| \to \infty$. Thus $\hat{R}_0(\cdot; E) \in L^2(\mathbb{R}^2; M_2(\mathbb{C}))$. Since $W \in L^2(\mathbb{R}^2)$, Plancherel's theorem gives
$$\|W (H_0 - E)^{-1}\|_{\mathrm{HS}}^2 = \frac{\|U\|_{L^1}}{(2\pi)^2} \int_{\mathbb{R}^2} \|\hat{R}_0(k; E)\|_{\mathrm{HS}}^2\,dk < \infty.$$
Because $W \in L^\infty(\mathbb{R}^2)$, right-multiplication by $W$ preserves the Hilbert-Schmidt class, so $K(E) = W(H_0 - E)^{-1} W$ is Hilbert-Schmidt and hence compact; self-adjointness follows from $E \in \mathbb{R}$. The exact same $L^2$ estimate on $\hat{R}_0(k; i)$ shows $W(H_0 - i)^{-1}$ is Hilbert-Schmidt, so $U(H_0 - i)^{-1} = W \cdot W(H_0 - i)^{-1}$ is compact. By Weyl's essential spectrum theorem, $\sigma_{\mathrm{ess}}(H(v)) = \sigma_{\mathrm{ess}}(H_0) = (-\infty, -D] \cup [D, \infty)$. $\square$

Next, we record the Birman-Schwinger equivalence, strict gap monotonicity, and exclusion of $(-D, 0]$.

```{=latex}
\begin{lemma}[Monotonicity and lower half-gap exclusion]\label{lem.monotone}
For every $v > 0$ and $E \in (-D, D)$, $\dim\ker(H(v) - E) = \dim\ker(I - v K(E))$. Moreover, $E \mapsto K(E)$ is norm-analytic on $(-D, D)$ with positive derivative $K'(E) = W(H_0 - E)^{-2} W \ge 0$, strictly positive on $(\ker W)^\perp$, and $K(E) \le K(0)$ in quadratic form for all $E \in (-D, 0]$. In particular, for all $0 < v < \|K(0)\|^{-1}$, $H(v)$ has no eigenvalues in $(-D, 0]$.
\end{lemma}
```

<!-- statement
id: lem-monotone
label: PROVED
-->

*Proof of Lemma \ref{lem.monotone}.* By the standard self-adjoint Birman-Schwinger principle for non-negative perturbations $v W^2$, if $(H_0 - v W^2)\psi = E\psi$ with $\psi \in \mathcal{D}(H_0) \setminus \{0\}$, then $\phi := W\psi \ne 0$ satisfies $\phi = v K(E)\phi$; conversely, if $\phi = v K(E)\phi$ with $\phi \ne 0$, then $\psi := v (H_0 - E)^{-1} W \phi \in \mathcal{D}(H_0) \setminus \{0\}$ solves $(H_0 - v W^2)\psi = E\psi$, giving a bijection between eigenspaces.

Differentiating the resolvent identity on $(-D, D)$ yields $\partial_E (H_0 - E)^{-1} = (H_0 - E)^{-2}$, so for any $\phi \in L^2(\mathbb{R}^2; \mathbb{C}^2)$,
$$\frac{d}{dE}\langle \phi, K(E)\phi\rangle = \|(H_0 - E)^{-1} W\phi\|^2 \ge 0,$$
with strict positivity whenever $W\phi \ne 0$. In particular, for $E \in (-D, 0]$, integrating from $E$ to $0$ gives $\langle \phi, K(E)\phi\rangle \le \langle \phi, K(0)\phi\rangle$, so $\lambda_{\max}(K(E)) \le \|K(0)\|$. Testing with $\phi_0 = (W, 0)^T$ yields $\langle \phi_0, K(0)\phi_0\rangle = D \int_{\mathbb{R}^2} |\hat{U}(k)|^2 (q(k)+D^2)^{-1}\,dk/(2\pi)^2 > 0$, so $\|K(0)\| > 0$. If $0 < v < \|K(0)\|^{-1}$, then $1/v > \lambda_{\max}(K(E))$ for all $E \in (-D, 0]$, ruling out any eigenvalue in $(-D, 0]$. $\square$

# Anisotropic infrared decomposition {#sec.ir}

To isolate the singular behavior of $K(E)$ as $E \uparrow D$ ($s = D^2 - E^2 \to 0^+$), we first evaluate the scalar momentum integral.

```{=latex}
\begin{lemma}[Anisotropic Beta constant]\label{lem.cstar}
For every $s > 0$,
\[\int_{\mathbb{R}^2} \frac{1}{k_x^4 + k_y^2 + s}\,\frac{dk}{(2\pi)^2} = c_* s^{-1/4}, \qquad c_* := \frac{\Gamma(1/4)^2}{8\pi^{3/2}}.\]
\end{lemma}
```

<!-- statement
id: lem-cstar
label: PROVED
-->

*Proof of Lemma \ref{lem.cstar}.* Integrating over $k_y \in \mathbb{R}$ first gives
$$\int_{\mathbb{R}^2} \frac{1}{k_x^4 + k_y^2 + s}\,\frac{dk_x\,dk_y}{4\pi^2} = \frac{1}{4\pi}\int_{-\infty}^\infty \frac{dk_x}{\sqrt{k_x^4 + s}} = \frac{s^{-1/4}}{2\pi}\int_0^\infty \frac{du}{\sqrt{u^4 + 1}},$$
after substituting $k_x = s^{1/4} u$. Setting $u^4 = t/(1-t)$ with $t \in (0, 1)$ turns the $u$-integral into $\frac{1}{4}\int_0^1 t^{-3/4}(1-t)^{-3/4}\,dt = \frac{1}{4} B(1/4, 1/4) = \frac{\Gamma(1/4)^2}{4\Gamma(1/2)} = \frac{\Gamma(1/4)^2}{4\sqrt{\pi}}$, yielding $(8\pi^{3/2})^{-1}\Gamma(1/4)^2 s^{-1/4}$. $\square$

Define $g := (W, 0)^T \in L^2(\mathbb{R}^2; \mathbb{C}^2)$ with $\|g\|^2 = \int_{\mathbb{R}^2} U = M > 0$, and normalized unit vector $e := g/\sqrt{M}$. Write
$$K(E) = (D + E) c_* s^{-1/4} |g\rangle\langle g| + B(E) = M(D+E) c_* s^{-1/4} |e\rangle\langle e| + B(E),$$
where $B(E)$ has matrix blocks $B_{11}(E), B_{12}(E), B_{21}(E), B_{22}(E)$ acting on $L^2(\mathbb{R}^2)$ given by
$$(B_{11}(E) \varphi)(x) = (D+E) W(x) \int_{\mathbb{R}^2} W(y) \left(\int_{\mathbb{R}^2} \frac{e^{i k\cdot(x-y)} - 1}{q(k) + s}\,\frac{dk}{(2\pi)^2}\right) \varphi(y)\,dy,$$
$$B_{12}(E) = W \frac{k_x^2 - i k_y}{q(k) + s} W, \qquad B_{21}(E) = B_{12}(E)^*, \qquad B_{22}(E) = W \frac{E - D}{q(k) + s} W,$$
with Fourier-multiplier notation on the off-diagonal and lower-diagonal blocks. We now prove that $B(E)$ converges in operator norm to a compact limit $B_*$ as $E \uparrow D$.

```{=latex}
\begin{lemma}[Compact remainder convergence and finiteness of $b$]\label{lem.Bconv}
Under the finite fourth-moment hypothesis $\int_{\mathbb{R}^2}(1 + |x|^4) U(x)\,dx < \infty$, there exists a compact self-adjoint operator $B_*$ on $L^2(\mathbb{R}^2; \mathbb{C}^2)$ such that $\|B(E) - B_*\|_{\mathrm{op}} \to 0$ as $E \uparrow D$. Moreover, $B_{22,*} = 0$, the integral defining $b$ in Theorem~\ref{thm.asymptotics} converges absolutely, and
\[b = \langle e, B_* e\rangle = \frac{2D}{M} \int_{\mathbb{R}^2} \frac{|\hat{U}(k)|^2 - M^2}{k_x^4 + k_y^2}\,\frac{dk}{(2\pi)^2} < 0.\]
\end{lemma}
```

<!-- statement
id: lem-Bconv
label: PROVED
-->

*Proof of Lemma \ref{lem.Bconv}.* We analyze the four matrix blocks of $B(E)$ on $E \in [D/2, D)$ ($\varepsilon := D - E \to 0^+$, $s = D^2 - E^2 \to 0^+$) by splitting momentum space into the infrared region $\Omega_< := \{k \in \mathbb{R}^2 : q(k) \le 1\}$ and the ultraviolet region $\Omega_> := \{k \in \mathbb{R}^2 : q(k) > 1\}$.

1. *Lower-right block $B_{22}(E)$.* Since $\hat{g}_s(k) = (q(k)+s)^{-1} > 0$, its inverse transform satisfies $|\check{g}_s(z)| \le \check{g}_s(0) = c_* s^{-1/4}$ by Lemma \ref{lem.cstar}. Hence the kernel of $B_{22}(E)$ is pointwise bounded by $\varepsilon c_* s^{-1/4} W(x) W(y)$, so $\|B_{22}(E)\|_{\mathrm{HS}} \le \varepsilon c_* s^{-1/4} M = O(\varepsilon^{3/4}) \to 0$ as $E \uparrow D$.

2. *Upper-left block $B_{11}(E)$.* Put $z = x - y$. By the inversion symmetry $(k_x, k_y) \mapsto (-k_x, -k_y)$ of $q(k)$, the integral in $B_{11}(E)$ equals
$$\int_{\mathbb{R}^2} \frac{\cos(k \cdot z) - 1}{q(k) + s}\,\frac{dk}{(2\pi)^2}.$$
On $\Omega_<$, partition into dyadic anisotropic shells $S_n := \{k \in \mathbb{R}^2 : 2^{-n-1} < q(k)^{1/4} \le 2^{-n}\}$ ($n \ge 0$). Writing $r_n = 2^{-n}$, the anisotropic scaling $k_x = r u_x, k_y = r^2 u_y$ gives $|S_n| \le C_0 r_n^3$, while on $S_n$ we have $|k_x| \le r_n$, $|k_y| \le r_n^2$, and $q(k) \ge r_n^4 / 16$. Using $1 - \cos(k\cdot z) \le \frac{1}{2}(k_x z_x + k_y z_y)^2 \le k_x^2 z_x^2 + k_y^2 z_y^2$,
$$\int_{S_n} \frac{|\cos(k\cdot z) - 1|}{q(k)}\,dk \le 16 C_0 r_n^3 \frac{r_n^2 z_x^2 + r_n^4 z_y^2}{r_n^4} = 16 C_0 (r_n z_x^2 + r_n^3 z_y^2).$$
Summing over $n \ge 0$ shows $\int_{\Omega_<} \frac{|\cos(k\cdot z) - 1|}{q(k)}\,dk \le C_1 |z|^2 \le 2 C_1(|x|^2 + |y|^2)$. On $\Omega_>$, Lemma \ref{lem.cstar} implies $\int_{\Omega_>} q(k)^{-1}\,dk < \infty$ (since $(k_x^4 + k_y^2)^{-1} \le 2(k_x^4 + k_y^2 + 1)^{-1}$ on $q(k) > 1$), so $|\cos(k\cdot z) - 1|/(q(k)+s) \le 2/q(k) \in L^1(\Omega_>)$. Thus the kernel of $B_{11}(E)$ is dominated uniformly in $E \in [D/2, D)$ by $C_2 W(x) W(y)(1 + |x|^2 + |y|^2)$. Squaring and integrating over $\mathbb{R}^2 \times \mathbb{R}^2$ gives
$$\int_{\mathbb{R}^2\times\mathbb{R}^2} U(x) U(y) (1 + |x|^2 + |y|^2)^2\,dx\,dy \le 3\left(\int_{\mathbb{R}^2}(1 + 2|x|^4) U(x)\,dx\right)^2 < \infty.$$
By dominated convergence in $L^2(\mathbb{R}^2 \times \mathbb{R}^2)$, $B_{11}(E)$ converges in Hilbert-Schmidt norm (hence in operator norm to a compact limit $B_{11,*}$) as $s \to 0^+$.

3. *Off-diagonal blocks $B_{12}(E)$ and $B_{21}(E)$.* Split $B_{12}(E) = B_{12}^<(E) + B_{12}^>(E)$ according to $\mathbf{1}_{\Omega_<}$ and $\mathbf{1}_{\Omega_>}$. On $\Omega_<$, $|k_x^2 - i k_y| = q(k)^{1/2} \le r_n^2$ on $S_n$, so
$$\int_{S_n} \frac{|k_x^2 - i k_y|}{q(k)}\,dk \le 16 C_0 r_n^3 \frac{r_n^2}{r_n^4} = 16 C_0 r_n.$$
Summing over $n \ge 0$ shows $(k_x^2 - i k_y) q(k)^{-1} \mathbf{1}_{\Omega_<} \in L^1(\mathbb{R}^2)$; hence $B_{12}^<(E)$ converges in Hilbert-Schmidt norm to a compact limit as $s \to 0^+$. On $\Omega_>$, let $m_s(k) := \frac{k_x^2 - i k_y}{q(k) + s} \mathbf{1}_{\Omega_>}(k)$ and $m_0(k) := \frac{k_x^2 - i k_y}{q(k)} \mathbf{1}_{\Omega_>}(k)$. Then
$$\sup_{k \in \Omega_>} |m_s(k) - m_0(k)| = \sup_{q > 1} \frac{s q^{1/2}}{q(q+s)} \le s \to 0,$$
and $m_0$ vanishes at infinity since $|m_0(k)| = q(k)^{-1/2}$. Because $W \in L^\infty \cap L^2$, truncating $m_0$ to $m_{0,R}(k) := m_0(k)\mathbf{1}_{\{q(k) \le R\}}$ gives Hilbert-Schmidt operators $W \check{m}_{0,R} W$ (via Fourier multiplication by $m_{0,R} \in L^2$) converging in operator norm as $R \to \infty$ (since $\sup_{q > R} q^{-1/2} = R^{-1/2} \to 0$), so $B_{12}^>(E) \to B_{12,*}^>$ in operator norm with compact total limit $B_{12,*} := B_{12,*}^< + B_{12,*}^>$, and likewise $B_{21}(E) = B_{12}(E)^* \to B_{12,*}^*$.

4. *Evaluation and strict negativity of $b$.* Since $e = (W/\sqrt{M}, 0)^T$ has vanishing lower component, $\langle e, B_* e\rangle = \lim_{E \uparrow D} \langle W/\sqrt{M}, B_{11}(E)(W/\sqrt{M})\rangle$. Using the uniform kernel domination from Step 2, Fubini's theorem gives
$$\langle e, B(E) e\rangle = \frac{D + E}{M} \int_{\mathbb{R}^2} \frac{|\hat{U}(k)|^2 - M^2}{q(k) + s}\,\frac{dk}{(2\pi)^2}.$$
Because $U \ge 0$ with $M = \int U > 0$, $|\hat{U}(k)| \le M$ everywhere, and monotone convergence as $s \to 0^+$ proves absolute convergence and the stated integral formula for $b = \langle e, B_* e\rangle$. If $|\hat{U}(k)| = M$ at some $k \ne 0$, then choosing $\theta \in \mathbb{R}$ with $\hat{U}(k) = M e^{i\theta}$ gives $\int_{\mathbb{R}^2} U(x)(1 - \cos(k\cdot x + \theta))\,dx = 0$, forcing $\mathrm{supp}\,U$ to lie inside the union of hyperplanes $\{x : k\cdot x + \theta \in 2\pi\mathbb{Z}\}$, which has two-dimensional Lebesgue measure zero, contradicting $M > 0$. Hence $|\hat{U}(k)| < M$ for every $k \ne 0$, and $b < 0$ strictly. $\square$

# Proofs of Theorems 1.1, 1.2, and 1.3 {#sec.proofs}

We assemble the spectral count, two-term expansion, and parity-sector dichotomy.

*Proof of Theorems \ref{thm.count} and \ref{thm.asymptotics}.* Let $K(E) = a(E) |e\rangle\langle e| + B(E)$ with $a(E) := M(D+E)c_* s^{-1/4}$. By Lemma \ref{lem.Bconv}, $\|B(E)\| \le L$ uniformly for all $E \in [D/2, D)$ for a finite constant $L > 0$. Choose $0 < v < \min(\|K(0)\|^{-1}, \|K(D/2)\|^{-1}, L^{-1})$. By Lemma \ref{lem.monotone}, $H(v)$ has no eigenvalues in $(-D, 0]$ nor in $(0, D/2]$. For any $E \in [D/2, D)$ and any two-dimensional subspace $V_2 \subset L^2(\mathbb{R}^2; \mathbb{C}^2)$, picking a nonzero $z \in V_2$ orthogonal to $e$ yields $\langle z, K(E) z\rangle = \langle z, B(E) z\rangle \le L\|z\|^2$. By the min-max principle for compact self-adjoint operators, the second largest eigenvalue of $K(E)$ satisfies $\mu_2(K(E)) \le L < 1/v$ for every $E \in [D/2, D)$. Meanwhile, the top eigenvalue $\mu_1(K(E)) \ge \langle e, K(E) e\rangle = a(E) + \langle e, B(E) e\rangle \to +\infty$ as $E \uparrow D$, while $\mu_1(K(D/2)) \le \|K(D/2)\| < 1/v$. By Lemma \ref{lem.monotone}, $\mu_1(K(E))$ is continuous and strictly increasing on $[D/2, D)$, so there exists a unique $E(v) \in (D/2, D)$ with $\mu_1(K(E(v))) = 1/v$ and $\mu_2(K(E(v))) < 1/v$. By the Birman-Schwinger equivalence, $E(v)$ is the unique eigenvalue of $H(v)$ in $(-D, D)$ and is simple, proving Theorem \ref{thm.count}.

At $E = E(v)$, let $z$ be a normalized eigenvector of $K(E(v))$ for $t = 1/v > L$, and decompose $z = c e + w$ with $c = \langle e, z\rangle$ and $\langle e, w\rangle = 0$. Taking inner products with $w$ and $e$ against $a(E) c e + B(E) z = t z$ yields $(t - L)\|w\| \le L|c|$ and
$$\left|\frac{1}{v} - a(E(v)) - \langle e, B(E(v)) e\rangle\right| \le \frac{L^2}{1/v - L} = O(v).$$
As $v \to 0^+$, $\varepsilon(v) = D - E(v) \to 0^+$: indeed, along any subsequence with $E(v) \in [D/2, D - \delta]$ for some $\delta > 0$, $1/v = \mu_1(K(E(v))) \le \sup_{E \in [D/2, D - \delta]} \|K(E)\| < \infty$, contradicting $v \to 0^+$. Writing $s = \varepsilon(2D - \varepsilon) = 2D\varepsilon(1 - \varepsilon/(2D))$, we obtain
$$a(E(v)) = M(2D - \varepsilon) c_* (2D\varepsilon)^{-1/4} (1 - \varepsilon/(2D))^{-1/4} = A \varepsilon(v)^{-1/4} + O(\varepsilon(v)^{3/4}),$$
where $A = M(2D)^{3/4} c_*$. Since $\langle e, B(E(v)) e\rangle = b + o(1)$ by Lemma \ref{lem.Bconv} and $\varepsilon(v) \to 0^+$, we have $1/v = A \varepsilon(v)^{-1/4} + b + r(v)$ with $r(v) \to 0$ as $v \to 0^+$. Writing $1 - v(b + r(v)) = A v \varepsilon(v)^{-1/4}$ and raising to the $-4$ power gives
$$\frac{\varepsilon(v)}{A^4 v^4} = \bigl(1 - v(b + r(v))\bigr)^{-4} = 1 + 4 b v + o(v) \qquad (v \to 0^+),$$
completing Theorem \ref{thm.asymptotics}. $\square$

*Proof of Theorem \ref{thm.parity}.* (1) Suppose $U(-x, y) = U(x, y)$ almost everywhere. Because $(-\partial_x^2)$, $-i\partial_y$, and $D$ all commute with $R_x f(x, y) := f(-x, y)$, $H(v)$ commutes with $R_x$ and leaves the $x$-odd subspace $L^2_{\mathrm{odd}}(\mathbb{R}^2; \mathbb{C}^2) := \{f \in L^2 : f(-x, y) = -f(x, y)\}$ invariant. On $L^2_{\mathrm{odd}}$, $W$ maps $x$-odd functions to $x$-odd functions, so $\langle e, \varphi\rangle = 0$ for every $\varphi \in L^2_{\mathrm{odd}}$. Consequently, $K(E)|_{\mathrm{odd}} = B(E)|_{\mathrm{odd}} \to B_*|_{\mathrm{odd}}$ in operator norm as $E \uparrow D$, with compact self-adjoint limit $B_*|_{\mathrm{odd}}$ by Lemma \ref{lem.Bconv}. To see that $m^* := \lambda_{\max}(B_*|_{\mathrm{odd}}) > 0$ without assuming $U$ has nonempty interior, define $\psi(x, y) := \mathrm{sgn}(x) W(x, y)$, where $\mathrm{sgn}(x) = +1$ for $x > 0$, $-1$ for $x < 0$, and $0$ for $x = 0$. Then $\psi \in L^2(\mathbb{R}^2)$ is $x$-odd, and $W\psi = \mathrm{sgn}(x) U \in L^1(\mathbb{R}^2) \cap L^2(\mathbb{R}^2)$ is nonzero (since $M = \int U > 0$) with $\int_{\mathbb{R}^2} W\psi = 0$. For $\eta := (\psi, 0)^T \in L^2_{\mathrm{odd}}$, Plancherel's theorem yields for every $E \in (-D, D)$,
$$\langle \eta, K(E)\eta\rangle = (D + E)\int_{\mathbb{R}^2} \frac{|\widehat{W\psi}(k)|^2}{q(k) + s}\,\frac{dk}{(2\pi)^2} > 0,$$
so $m(E) := \lambda_{\max}(B(E)|_{\mathrm{odd}}) > 0$ on $(-D, D)$. By norm convergence $B(E)|_{\mathrm{odd}} \to B_*|_{\mathrm{odd}}$ and monotone convergence as $E \uparrow D$, we obtain $m^* = \lim_{E \uparrow D} m(E) = \sup_{E \in (-D, D)} m(E) \in (0, \infty)$ with $\langle \eta, B_* \eta\rangle = 2D\int_{\mathbb{R}^2} |\widehat{W\psi}(k)|^2 q(k)^{-1}\,dk/(2\pi)^2 > 0$. Furthermore, for any $E \in (-D, D)$, a maximizing unit eigenvector $\phi_E \in L^2_{\mathrm{odd}}$ of $K(E)|_{\mathrm{odd}}$ satisfies $W\phi_E \ne 0$ (otherwise $m(E)\phi_E = K(E)\phi_E = 0$, contradicting $m(E) > 0$). By Lemma \ref{lem.monotone}, for any $E < E' < D$ in $(-D, D)$, $m(E) = \langle \phi_E, K(E)\phi_E\rangle < \langle \phi_E, K(E')\phi_E\rangle \le m(E') \le m^*$. Thus $m(E) < m^*$ strictly for every $E \in (-D, D)$. Setting $v_c^{\mathrm{odd}} := 1/m^* \in (0, \infty)$, it follows that for all $0 < v \le v_c^{\mathrm{odd}}$ (including equality), $1/v \ge m^* > m(E)$ for every $E \in (-D, D)$, so $H(v)$ has no $x$-odd gap eigenvalues. For $v_c^{\mathrm{odd}} < v < 1/m(0)$, continuity and strict monotonicity of $m(E)$ on $[0, D)$ produce a top-branch crossing $E_{\mathrm{odd}}(v) \in (0, D)$ satisfying $m(E_{\mathrm{odd}}(v)) = 1/v$ and $E_{\mathrm{odd}}(v) \uparrow D$ as $v \downarrow v_c^{\mathrm{odd}}$.

(2) Under $y \mapsto -y$, the kinetic operator $-i\partial_y \sigma_y$ changes sign while $(-\partial_x^2)\sigma_x$ and $D\sigma_z$ remain unchanged. For a constant unitary matrix $V \in M_2(\mathbb{C})$ to restore $H_0$, it must satisfy $V \sigma_x V^* = \sigma_x$, $V \sigma_z V^* = \sigma_z$, and $V \sigma_y V^* = -\sigma_y$. Commuting with both $\sigma_z = \mathrm{diag}(1, -1)$ and $\sigma_x = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}$ forces $V$ to be a scalar multiple of the identity, $V = \alpha I_2$ with $|\alpha| = 1$. Then $V \sigma_y V^* = |\alpha|^2 \sigma_y = \sigma_y \ne -\sigma_y$, a contradiction. $\square$

# Formalization and numerical verification {#sec.verify}

To independently verify the core algebraic identities and illustrate spectral behavior across symmetric and nonsymmetric potentials, we pair the analytic proofs with a Lean 4 formalization of the finite-rank perturbation bound, quartic inversion, and $y$-parity obstruction and an independent pure-Python Birman-Schwinger suite.

## Lean 4 core formalization {#sec.lean}

Three Lean 4 modules verify the abstract Hilbert-space perturbation bound, the quartic two-term inversion limit, and the $2\times 2$ unitary obstruction against Mathlib using only standard axioms, independently checked against statement-only type declarations (file paths and verification commands are listed in Section \ref{sec.code}). Table 1 summarizes the formalized declarations and their roles.

```{=latex}
\needspace{18\baselineskip}
```

| Declaration | Domain | Role in proof | Axioms |
|:------------------------------|:--------------------|:-------------------|:------------:|
| Rank-one subspace bound | Inner product space | Min-max bound | Std (3) |
| Rank-one perturbation bound | Inner product space | Schur error bound | Std (3) |
| Quartic two-term inversion | Real asymptotics | Quartic inversion | Std (3) |
| Unitary $y$-parity obstruction | $2\times 2$ matrices | Parity obstruction | Std (3) |

: Core declarations verified in the Lean 4 development (`Std (3)` denotes the standard axioms).

Notice that the Hilbert-space lemmas hold in any complex inner product space without finite-dimensional truncation.

## Numerical verification and benchmarks {#sec.python}

Multiprecision 50-digit quadrature checks the analytic momentum integrals to $10^{-50}$ accuracy (benchmark refinement difference $2.82\times 10^{-16}$), while binary64 complex matrix discretizations evaluate the stretched momentum-space Birman-Schwinger eigenvalues across symmetric, nonsymmetric, and compactly supported box potentials. For the benchmark well $D = 1$, $U(x, y) = \mathrm{sech}^2 x\,\mathrm{sech}^2 y$ ($M = 4$), 50-digit Newton-refined parabolic-polar quadrature with analytic exponential-tail control yields
$$c_* \approx 0.2950851498, \qquad A \approx 1.9850883570, \qquad A^4 \approx 15.5281375175,$$
$$b \approx -2.9613853372, \qquad 4 b A^4 \approx -183.9391950368.$$
Table 2 reports the convergence of the Birman-Schwinger residual $v_1(\varepsilon)^{-1} - A\varepsilon^{-1/4}$ toward $b$, together with finite-$\varepsilon$ samples of the $x$-even second coupling $v_{2,\mathrm{even}}$ and the $x$-odd coupling $v_{1,\mathrm{odd}}$.

```{=latex}
\needspace{12\baselineskip}
```

| $\varepsilon$ | $v_1(\varepsilon)$ | $v_1^{-1} - A\varepsilon^{-1/4}$ | $\langle e, K(E) e\rangle - A\varepsilon^{-1/4}$ | $v_{2,\mathrm{even}}$ | $v_{1,\mathrm{odd}}$ |
|---:|---:|---:|---:|---:|---:|
| $10^{-2}$ | $0.2642466$ | $-2.49306$ | $-2.60745$ | $1.93195$ | $2.07211$ |
| $10^{-3}$ | $0.1180385$ | $-2.69116$ | $-2.76951$ | $1.80773$ | $1.69638$ |
| $10^{-4}$ | $0.0586559$ | $-2.80230$ | $-2.85506$ | $1.77779$ | $1.52197$ |
| $10^{-5}$ | $0.0308352$ | $-2.86995$ | $-2.90190$ | $1.76918$ | $1.43471$ |

: Stretched momentum-space Birman-Schwinger convergence for $D = 1$ and $U(x, y) = \mathrm{sech}^2 x\,\mathrm{sech}^2 y$ toward exact $b \approx -2.96139$.

We now inspect the asymptotic convergence and sector separation visually across $\varepsilon^{1/4}$. Figure 1 plots the subleading residuals in panel (a) alongside finite-$\varepsilon$ coupling samples in panel (b).

![Two-term quartic asymptotics and sector samples for $D = 1$ and $U(x, y) = \mathrm{sech}^2 x\,\mathrm{sech}^2 y$. Panel (a) shows the full Birman-Schwinger residual $v_1(\varepsilon)^{-1} - A\varepsilon^{-1/4}$ (solid blue circles) and the diagonal expectation $\langle e, K(E) e\rangle - A\varepsilon^{-1/4}$ (teal squares), displaying empirical near-linear approach in $\varepsilon^{1/4}$ toward the exact negative constant $b \approx -2.96139$ (red diamond and dashed line). Panel (b) compares the weak-coupling gap-state branch $v_{1,\mathrm{even}}(\varepsilon)$ against the finite-$\varepsilon$ samples $v_{1,\mathrm{odd}}(\varepsilon)$ ($1.435$ at $\varepsilon = 10^{-5}$) and $v_{2,\mathrm{even}}(\varepsilon)$ ($1.769$ at $\varepsilon = 10^{-5}$), with the dashed line marking the $\varepsilon = 10^{-5}$ sample rather than an asymptotic threshold.](figures/fig1_spectrum_asymptotics.pdf)

<!-- audio-description
Two-panel scientific plot for D = 1 and U(x, y) = sech^2(x) sech^2(y) against eps^(1/4) from 0 to 0.39. Panel (a) shows subleading residuals between -3.12 and -2.25: a dashed dark-red horizontal line at Exact b = -2.96139 ending in a red diamond at eps^(1/4) = 0, a teal square curve for <e, K(E)e> - A*eps^(-1/4) decreasing toward b, and a blue circle curve for v_1(eps)^(-1) - A*eps^(-1/4) approaching b monotonically from above. Panel (b) shows coupling strength v from 0 to 2.35: a blue circle curve v_{1,even}(eps) descending cleanly toward 0, contrasted with bounded higher-sector curves v_{1,odd}(eps) (teal triangles, 1.435 at eps = 10^-5, horizontal dashed guide) and v_{2,even}(eps) (purple squares, 1.769 at eps = 10^-5), plus an inset box noting Finite-E samples: 1/m(D-eps) > 1/m*.
-->

As numerical illustrations beyond the symmetric $\mathrm{sech}^2$ benchmark, the verification suite evaluates the discretized Birman-Schwinger operator at $E \in \{-0.95, -0.50, 0.00\}$ (yielding matrix maxima $\le 0.3576$, consistent with the gap-exclusion statement of Theorem \ref{thm.count}(2)), and evaluates both a nonsymmetric non-separable potential and the compactly supported non-smooth indicator box $U = \mathbf{1}_{[-1,1]^2}$, displaying one weak-coupling branch and negative subleading residuals without spatial symmetry.

# Concluding remarks {#sec.concluding}

For any positive mass $D > 0$ and any bounded, nonnegative, nonzero potential $U$ with finite fourth moment, the two-dimensional anisotropic massive semi-Dirac Hamiltonian $H(v) = (-\partial_x^2)\sigma_x - i\partial_y\sigma_y + D\sigma_z - v U I$ traps exactly one simple weak-coupling bound state inside the upper half-gap $(0, D)$ while leaving $(-D, 0]$ empty. The anisotropic $k_x^4 + k_y^2$ dispersion converts the familiar two-dimensional logarithmic singularity of isotropic Schrödinger operators into a $s^{-1/4}$ infrared singularity in a single upper-spinor rank-one channel, producing the quartic binding law $\varepsilon(v) = A^4 v^4 (1 + 4 b v + o(v))$ with an exact negative correction $b < 0$.

Unlike prior semi-Dirac models where a gap parameter sits inside $\sigma_x$ and yields a quadratic dispersion minimum [KA21], the anticommuting mass $D\sigma_z$ preserves the quartic-quadratic massive band edge $D + (k_x^4 + k_y^2)/(2D)$ and generates a clean algebraic parity dichotomy: $x$-reflection symmetry yields a finite positive $x$-odd threshold $v_c^{\mathrm{odd}} = 1/m^* > 0$ above which (near $v_c^{\mathrm{odd}}$) an $x$-odd eigenvalue emerges from $+D$, whereas no constant $2 \times 2$ unitary operator can implement $y$-reflection. All theorems apply unconditionally without spatial symmetry for the weak-coupling gap-state count and two-term law, and depend on $x$-evenness only for the $x$-odd threshold of Theorem \ref{thm.parity}(1).

# Code and data {#sec.code}

The code and data are archived at https://github.com/mik-tf/semi-dirac-2d-anisotropic-quartic-bound-state (DOI: 10.5281/zenodo.25840095): the pure-Python verification suite (`code/verify_semi_dirac.py`, `code/run_all.py`), the Lean 4 formalization (`lean/SemiDirac.lean`, `lean/SemiDirac/RankOnePerturbation.lean`, `lean/SemiDirac/QuarticAsymptotics.lean`, `lean/SemiDirac/ParityObstruction.lean`, `lean/AxiomsCheck.lean`, and `lean/Challenge.lean`), the figure generation scripts (`figures/make_figures.py` and `intro/figures/make_intro_figure.py`), and the recorded verification logs (`results/verify_semi_dirac.txt`, `results/boundary_scan.txt`, `results/lean_verify.txt`, and `results/SHA256SUMS`). To reproduce the numerical checks in Python with `numpy` and `mpmath`, run:

```bash
OMP_NUM_THREADS=1 nice -n 19 python3 code/run_all.py
```

To verify the Lean 4 proofs, kernel axioms, and `lean/Challenge.lean` contract under Lean 4.36.0 and Mathlib `v4.36.0`, run `lake build`, `lake env lean AxiomsCheck.lean`, per-module `lake env leanchecker` on `SemiDirac.RankOnePerturbation`, `SemiDirac.QuarticAsymptotics`, and `SemiDirac.ParityObstruction`, and `lean-challenge-check Challenge.lean` inside `lean/`.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Barry Simon, whose Birman-Schwinger weak-coupling analysis in *The bound state of weakly coupled Schrödinger operators in one and two dimensions* [Sim76], together with David Krejčiřík and Pedro R. S. Antunes's work *Bound states in semi-Dirac semi-metals* [KA21], provided the analytical starting point for the present study.

# Use of AI {#sec.ai .unnumbered}

ChatGPT (OpenAI), Gemini (Google) and Grok (xAI) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, literature search and drafting.

# References {#sec.refs .unnumbered}

**[BSPP09]** S. Banerjee, R. R. P. Singh, V. Pardo, and W. E. Pickett, *Tight-Binding Modeling and Low-Energy Behavior of the Semi-Dirac Point*, Phys. Rev. Lett. **103** (2009), 016402, doi:10.1103/PhysRevLett.103.016402.

**[DPM08]** P. Dietl, F. Piéchon, and G. Montambaux, *New Magnetic Field Dependence of Landau Levels in a Graphenelike Structure*, Phys. Rev. Lett. **100** (2008), 236405, doi:10.1103/PhysRevLett.100.236405.

**[HHRV23]** V. Hoang, D. Hundertmark, J. Richter, and S. Vugalter, *Quantitative bounds versus existence of weakly coupled bound states for Schrödinger type operators*, Ann. Henri Poincaré **24** (2023), 783-842, arXiv:1610.09891.

**[KA21]** D. Krejčiřík and P. R. S. Antunes, *Bound states in semi-Dirac semi-metals*, Phys. Lett. A **386** (2021), 126991, doi:10.1016/j.physleta.2020.126991, arXiv:2007.01643.

**[Kla77]** M. Klaus, *On the bound state of Schrödinger operators in one dimension*, Ann. Phys. **108** (1977), 288-300, doi:10.1016/0003-4916(77)90015-X.

**[KVW07]** H. Kovařík, S. Vugalter, and T. Weidl, *Spectral estimates for two-dimensional Schrödinger operators with application to quantum layers*, Commun. Math. Phys. **275** (2007), 827-838, doi:10.1007/s00220-007-0318-z, arXiv:math-ph/0612070.

**[Sim76]** B. Simon, *The bound state of weakly coupled Schrödinger operators in one and two dimensions*, Ann. Phys. **97** (1976), 279-288, doi:10.1016/0003-4916(76)90038-5.
