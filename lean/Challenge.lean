import Mathlib

/-!
# Challenge Statements for the 2D Anisotropic Semi-Dirac Massive Edge

Compact, human-auditable statement-only boundary (`sorry` placeholders, zero hidden axioms)
checked against the compiled `SemiDirac` library via `lean-challenge-check`.
-/

namespace SemiDirac

noncomputable def pauliX : Matrix (Fin 2) (Fin 2) ℂ :=
  !![0, 1; 1, 0]

noncomputable def pauliY : Matrix (Fin 2) (Fin 2) ℂ :=
  !![0, -Complex.I; Complex.I, 0]

noncomputable def pauliZ : Matrix (Fin 2) (Fin 2) ℂ :=
  !![1, 0; 0, -1]

theorem rank_one_subspace_bound
    {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
    (e : E) (B : E →L[ℂ] E) (a L : ℝ)
    (u v : E) (huv : ∀ α β : ℂ, α • u + β • v = 0 → α = 0 ∧ β = 0)
    (hB : ‖B‖ ≤ L) :
    ∃ z : E, z ≠ 0 ∧ (∃ α β : ℂ, z = α • u + β • v) ∧
      inner ℂ e z = 0 ∧
      (inner ℂ z (((a : ℂ) * inner ℂ e z) • e + B z)).re ≤ L * ‖z‖ ^ 2 := by
  sorry

theorem rank_one_perturbation_bound
    {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
    (e : E) (he : ‖e‖ = 1) (B : E →L[ℂ] E) (a L t : ℝ)
    (hB : ‖B‖ ≤ L) (ht : L < t)
    (z : E) (hz : ‖z‖ = 1)
    (heig : ((a : ℂ) * inner ℂ e z) • e + B z = (t : ℂ) • z) :
    inner ℂ e z ≠ 0 ∧
    (t - L) * ‖z - (inner ℂ e z) • e‖ ≤ L * ‖inner ℂ e z‖ ∧
    ‖(t : ℂ) - (a : ℂ) - inner ℂ e (B e)‖ ≤ L ^ 2 / (t - L) := by
  sorry

theorem quartic_two_term_inversion
    (ε r : ℝ → ℝ) (A b : ℝ) (hA : 0 < A)
    (hpos : ∀ᶠ v in nhdsWithin (0 : ℝ) (Set.Ioi 0), 0 < ε v)
    (hexp : ∀ᶠ v in nhdsWithin (0 : ℝ) (Set.Ioi 0),
      1 / v = A * (ε v) ^ (-(1 / 4 : ℝ)) + b + r v)
    (hr : Filter.Tendsto r (nhdsWithin (0 : ℝ) (Set.Ioi 0)) (nhds 0)) :
    Filter.Tendsto (fun v => ε v / (A ^ 4 * v ^ 4))
      (nhdsWithin (0 : ℝ) (Set.Ioi 0)) (nhds 1) ∧
    Filter.Tendsto (fun v => (ε v / (A ^ 4 * v ^ 4) - 1) / v)
      (nhdsWithin (0 : ℝ) (Set.Ioi 0)) (nhds (4 * b)) := by
  sorry

theorem no_y_parity_unitary
    (U : Matrix (Fin 2) (Fin 2) ℂ) (hU : U * U.conjTranspose = 1)
    (hx : U * pauliX * U.conjTranspose = pauliX)
    (hz : U * pauliZ * U.conjTranspose = pauliZ) :
    U * pauliY * U.conjTranspose ≠ -pauliY := by
  sorry

end SemiDirac
