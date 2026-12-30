import Mathlib

namespace SemiDirac

theorem rank_one_subspace_bound
    {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
    (e : E) (B : E →L[ℂ] E) (a L : ℝ)
    (u v : E) (huv : ∀ α β : ℂ, α • u + β • v = 0 → α = 0 ∧ β = 0)
    (hB : ‖B‖ ≤ L) :
    ∃ z : E, z ≠ 0 ∧ (∃ α β : ℂ, z = α • u + β • v) ∧
      inner ℂ e z = 0 ∧
      (inner ℂ z (((a : ℂ) * inner ℂ e z) • e + B z)).re ≤ L * ‖z‖ ^ 2 := by
  let T : E → E := fun z => ((a : ℂ) * inner ℂ e z) • e + B z
  change ∃ z : E, z ≠ 0 ∧ (∃ α β : ℂ, z = α • u + β • v) ∧
    inner ℂ e z = 0 ∧ (inner ℂ z (T z)).re ≤ L * ‖z‖ ^ 2
  by_cases hu : inner ℂ e u = 0
  · refine ⟨u, ?_, ⟨1, 0, by simp⟩, hu, ?_⟩
    · intro h0
      have := huv 1 0 (by simp [h0])
      exact one_ne_zero this.1
    · have hTu : T u = B u := by simp [T, hu]
      rw [hTu]
      calc (inner ℂ u (B u)).re
          ≤ ‖inner ℂ u (B u)‖ := Complex.re_le_norm _
        _ ≤ ‖u‖ * ‖B u‖ := norm_inner_le_norm u (B u)
        _ ≤ ‖u‖ * (‖B‖ * ‖u‖) := by gcongr; exact B.le_opNorm u
        _ ≤ ‖u‖ * (L * ‖u‖) := by gcongr
        _ = L * ‖u‖ ^ 2 := by ring
  · refine ⟨(inner ℂ e v) • u + (-(inner ℂ e u)) • v, ?_,
      ⟨inner ℂ e v, -(inner ℂ e u), rfl⟩, ?_, ?_⟩
    · intro h0
      have := huv (inner ℂ e v) (-(inner ℂ e u)) h0
      exact hu (neg_eq_zero.mp this.2)
    · simp [inner_smul_right]
      ring
    · set z := (inner ℂ e v) • u + (-(inner ℂ e u)) • v
      have hez : inner ℂ e z = 0 := by
        simp [z, inner_smul_right]
        ring
      have hTz : T z = B z := by simp [T, hez]
      rw [hTz]
      calc (inner ℂ z (B z)).re
          ≤ ‖inner ℂ z (B z)‖ := Complex.re_le_norm _
        _ ≤ ‖z‖ * ‖B z‖ := norm_inner_le_norm z (B z)
        _ ≤ ‖z‖ * (‖B‖ * ‖z‖) := by gcongr; exact B.le_opNorm z
        _ ≤ ‖z‖ * (L * ‖z‖) := by gcongr
        _ = L * ‖z‖ ^ 2 := by ring

theorem rank_one_perturbation_bound
    {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
    (e : E) (he : ‖e‖ = 1) (B : E →L[ℂ] E) (a L t : ℝ)
    (hB : ‖B‖ ≤ L) (ht : L < t)
    (z : E) (hz : ‖z‖ = 1)
    (heig : ((a : ℂ) * inner ℂ e z) • e + B z = (t : ℂ) • z) :
    inner ℂ e z ≠ 0 ∧
    (t - L) * ‖z - (inner ℂ e z) • e‖ ≤ L * ‖inner ℂ e z‖ ∧
    ‖(t : ℂ) - (a : ℂ) - inner ℂ e (B e)‖ ≤ L ^ 2 / (t - L) := by
  let c : ℂ := inner ℂ e z
  let w : E := z - c • e
  change c ≠ 0 ∧ (t - L) * ‖w‖ ≤ L * ‖c‖ ∧
    ‖(t : ℂ) - (a : ℂ) - inner ℂ e (B e)‖ ≤ L ^ 2 / (t - L)
  have htL : 0 < t - L := sub_pos.mpr ht
  have hew : inner ℂ e w = 0 := by
    simp [w, c, inner_self_eq_norm_sq_to_K, he]
  have hwe : inner ℂ w e = 0 :=
    inner_eq_zero_symm.mp hew
  have hzw : z = c • e + w := by simp [w]
  have hL0 : 0 ≤ L := le_trans (norm_nonneg B) hB
  have h_w_bound : (t - L) * ‖w‖ ≤ L * ‖c‖ := by
    by_cases hw0 : ‖w‖ = 0
    · rw [hw0, mul_zero]
      exact mul_nonneg hL0 (norm_nonneg c)
    · have hw_pos : 0 < ‖w‖ := lt_of_le_of_ne (norm_nonneg w) (Ne.symm hw0)
      have h_inner_w := congr_arg (fun x => inner ℂ w x) heig
      have h_lhs : inner ℂ w (((a : ℂ) * inner ℂ e z) • e + B z) =
          c * inner ℂ w (B e) + inner ℂ w (B w) := by
        rw [inner_add_right, inner_smul_right, hwe, mul_zero, zero_add]
        conv_lhs => rw [hzw]
        rw [map_add, map_smul, inner_add_right, inner_smul_right]
      have h_rhs : inner ℂ w ((t : ℂ) • z) = (t : ℂ) * ((‖w‖ ^ 2 : ℝ) : ℂ) := by
        conv_lhs => rw [hzw]
        rw [inner_smul_right, inner_add_right, inner_smul_right, hwe, mul_zero, zero_add,
          inner_self_eq_norm_sq_to_K]
        simp
      have h_eq : (t : ℂ) * ((‖w‖ ^ 2 : ℝ) : ℂ) = c * inner ℂ w (B e) + inner ℂ w (B w) :=
        h_rhs.symm.trans (h_inner_w.symm.trans h_lhs)
      have h_norm : t * ‖w‖ ^ 2 ≤ L * ‖c‖ * ‖w‖ + L * ‖w‖ ^ 2 := by
        have h_abs_t : ‖(t : ℂ) * ((‖w‖ ^ 2 : ℝ) : ℂ)‖ = |t| * ‖w‖ ^ 2 := by
          rw [norm_mul, Complex.norm_real, Complex.norm_real, Real.norm_eq_abs,
            Real.norm_of_nonneg (sq_nonneg ‖w‖)]
        have ht_pos : 0 < t := lt_of_le_of_lt hL0 ht
        rw [abs_of_pos ht_pos] at h_abs_t
        calc t * ‖w‖ ^ 2
            = ‖(t : ℂ) * ((‖w‖ ^ 2 : ℝ) : ℂ)‖ := h_abs_t.symm
          _ = ‖c * inner ℂ w (B e) + inner ℂ w (B w)‖ := by rw [h_eq]
          _ ≤ ‖c * inner ℂ w (B e)‖ + ‖inner ℂ w (B w)‖ := norm_add_le _ _
          _ ≤ ‖c‖ * (‖w‖ * ‖B e‖) + ‖w‖ * ‖B w‖ := by
              rw [norm_mul]
              gcongr
              · exact norm_inner_le_norm w (B e)
              · exact norm_inner_le_norm w (B w)
          _ ≤ ‖c‖ * (‖w‖ * (L * ‖e‖)) + ‖w‖ * (L * ‖w‖) := by
              gcongr
              · exact le_trans (B.le_opNorm e) (by gcongr)
              · exact le_trans (B.le_opNorm w) (by gcongr)
          _ = L * ‖c‖ * ‖w‖ + L * ‖w‖ ^ 2 := by rw [he]; ring
      have h_sq : (t - L) * ‖w‖ * ‖w‖ ≤ L * ‖c‖ * ‖w‖ := by linarith
      exact le_of_mul_le_mul_right h_sq hw_pos
  have hc0 : c ≠ 0 := by
    intro hc
    have hnorm_w : ‖w‖ = 1 := by simp [w, hc, hz]
    have hc_norm : ‖c‖ = 0 := by simp [hc]
    rw [hnorm_w, hc_norm, mul_zero, mul_one] at h_w_bound
    linarith
  have h_eig_bound : ‖(t : ℂ) - (a : ℂ) - inner ℂ e (B e)‖ ≤ L ^ 2 / (t - L) := by
    have h_inner_e := congr_arg (fun x => inner ℂ e x) heig
    have h_lhs : inner ℂ e (((a : ℂ) * inner ℂ e z) • e + B z) =
        (a : ℂ) * c + c * inner ℂ e (B e) + inner ℂ e (B w) := by
      rw [inner_add_right, inner_smul_right, inner_self_eq_norm_sq_to_K, he]
      conv_lhs =>
        arg 2
        rw [hzw, map_add, map_smul, inner_add_right, inner_smul_right]
      simp [c]
      ring
    have h_rhs : inner ℂ e ((t : ℂ) • z) = (t : ℂ) * c := by
      rw [inner_smul_right]
    have h_eq : ((t : ℂ) - (a : ℂ) - inner ℂ e (B e)) * c = inner ℂ e (B w) := by
      have h1 : (a : ℂ) * c + c * inner ℂ e (B e) + inner ℂ e (B w) = (t : ℂ) * c :=
        h_lhs.symm.trans (h_inner_e.trans h_rhs)
      linear_combination -h1
    have hc_pos : 0 < ‖c‖ := norm_pos_iff.mpr hc0
    have h_mul : ‖(t : ℂ) - (a : ℂ) - inner ℂ e (B e)‖ * ‖c‖ ≤ (L ^ 2 / (t - L)) * ‖c‖ := by
      calc ‖(t : ℂ) - (a : ℂ) - inner ℂ e (B e)‖ * ‖c‖
          = ‖((t : ℂ) - (a : ℂ) - inner ℂ e (B e)) * c‖ := (norm_mul _ _).symm
        _ = ‖inner ℂ e (B w)‖ := by rw [h_eq]
        _ ≤ ‖e‖ * ‖B w‖ := norm_inner_le_norm e (B w)
        _ ≤ 1 * (L * ‖w‖) := by
            rw [he]
            gcongr
            exact le_trans (B.le_opNorm w) (by gcongr)
        _ = L * ‖w‖ := one_mul _
        _ ≤ L * (L * ‖c‖ / (t - L)) := by
            gcongr
            exact (le_div_iff₀ htL).mpr (by linarith)
        _ = (L ^ 2 / (t - L)) * ‖c‖ := by ring
    exact le_of_mul_le_mul_right h_mul hc_pos
  exact ⟨hc0, h_w_bound, h_eig_bound⟩

end SemiDirac
