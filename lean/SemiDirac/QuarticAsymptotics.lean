import Mathlib

namespace SemiDirac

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
  let F := nhdsWithin (0 : ℝ) (Set.Ioi 0)
  have hv_pos : ∀ᶠ v in F, 0 < v := eventually_mem_nhdsWithin
  have ht_v : Filter.Tendsto (fun v : ℝ => v) F (nhds 0) :=
    tendsto_nhdsWithin_of_tendsto_nhds Filter.tendsto_id
  have ht_br : Filter.Tendsto (fun v => b + r v) F (nhds b) := by
    simpa using tendsto_const_nhds.add hr
  have hu_tend : Filter.Tendsto (fun v => v * (b + r v)) F (nhds 0) := by
    simpa using ht_v.mul ht_br
  have h1u_tend : Filter.Tendsto (fun v => 1 - v * (b + r v)) F (nhds 1) := by
    simpa using tendsto_const_nhds.sub hu_tend
  have h1u_pos : ∀ᶠ v in F, 0 < 1 - v * (b + r v) :=
    h1u_tend.eventually (lt_mem_nhds zero_lt_one)
  have h_eq : ∀ᶠ v in F, ε v / (A ^ 4 * v ^ 4) = 1 / (1 - v * (b + r v)) ^ 4 := by
    filter_upwards [hpos, hexp, hv_pos, h1u_pos] with v hε hv_exp hv_p h1u_p
    have hv_ne : v ≠ 0 := ne_of_gt hv_p
    have h1u_ne : 1 - v * (b + r v) ≠ 0 := ne_of_gt h1u_p
    have h1 : A * v * (ε v) ^ (-(1 / 4 : ℝ)) = 1 - v * (b + r v) := by
      have := congr_arg (fun x => v * x) hv_exp
      rw [mul_one_div_cancel hv_ne] at this
      linarith
    have h_rpow : (ε v) ^ (-(1 / 4 : ℝ)) = (1 - v * (b + r v)) / (A * v) := by
      rw [← h1]
      field_simp [ne_of_gt hA, hv_ne]
    have h_inv_rpow : (ε v) ^ (1 / 4 : ℝ) = (A * v) / (1 - v * (b + r v)) := by
      have h_neg : (ε v) ^ (1 / 4 : ℝ) = ((ε v) ^ (-(1 / 4 : ℝ)))⁻¹ := by
        rw [Real.rpow_neg (le_of_lt hε), inv_inv]
      rw [h_neg, h_rpow, inv_div]
    have h_pow4 : ((ε v) ^ (1 / 4 : ℝ)) ^ 4 = ε v := by
      rw [← Real.rpow_natCast ((ε v) ^ (1 / 4 : ℝ)) 4, ← Real.rpow_mul (le_of_lt hε)]
      norm_num
    rw [← h_pow4, h_inv_rpow, div_pow, mul_pow]
    field_simp [ne_of_gt hA, hv_ne, h1u_ne]
  have h_pow_tend : Filter.Tendsto (fun v => (1 - v * (b + r v)) ^ 4) F (nhds 1) := by
    simpa using h1u_tend.pow 4
  have h_tend1 : Filter.Tendsto (fun v => ε v / (A ^ 4 * v ^ 4)) F (nhds 1) := by
    refine Filter.Tendsto.congr' (h_eq.mono fun v hv => hv.symm) ?_
    simpa using (h_pow_tend.inv₀ one_ne_zero)
  have h_eq2 : ∀ᶠ v in F, (ε v / (A ^ 4 * v ^ 4) - 1) / v =
      (b + r v) * (4 - 6 * (v * (b + r v)) + 4 * (v * (b + r v)) ^ 2 - (v * (b + r v)) ^ 3) /
        (1 - v * (b + r v)) ^ 4 := by
    filter_upwards [h_eq, hv_pos, h1u_pos] with v hv_eq hv_p h1u_p
    have hv_ne : v ≠ 0 := ne_of_gt hv_p
    have h1u_ne : 1 - v * (b + r v) ≠ 0 := ne_of_gt h1u_p
    rw [hv_eq]
    field_simp [hv_ne, h1u_ne]
    ring
  have ht_poly : Filter.Tendsto
      (fun v => 4 - 6 * (v * (b + r v)) + 4 * (v * (b + r v)) ^ 2 - (v * (b + r v)) ^ 3) F (nhds 4) := by
    have h6 : Filter.Tendsto (fun v => 6 * (v * (b + r v))) F (nhds 0) := by
      simpa using hu_tend.const_mul 6
    have h4sq : Filter.Tendsto (fun v => 4 * (v * (b + r v)) ^ 2) F (nhds 0) := by
      simpa using (hu_tend.pow 2).const_mul 4
    have hcub : Filter.Tendsto (fun v => (v * (b + r v)) ^ 3) F (nhds 0) := by
      simpa using hu_tend.pow 3
    have hsub1 : Filter.Tendsto (fun v => 4 - 6 * (v * (b + r v))) F (nhds 4) := by
      simpa using tendsto_const_nhds.sub h6
    have hadd1 : Filter.Tendsto (fun v => 4 - 6 * (v * (b + r v)) + 4 * (v * (b + r v)) ^ 2) F (nhds 4) := by
      simpa using hsub1.add h4sq
    simpa using hadd1.sub hcub
  have h_tend2 : Filter.Tendsto (fun v => (ε v / (A ^ 4 * v ^ 4) - 1) / v) F (nhds (4 * b)) := by
    refine Filter.Tendsto.congr' (h_eq2.mono fun v hv => hv.symm) ?_
    have h_res := (ht_br.mul ht_poly).div h_pow_tend one_ne_zero
    simpa [Pi.div_def, mul_comm] using h_res
  exact ⟨h_tend1, h_tend2⟩

end SemiDirac
