import Mathlib

namespace SemiDirac

noncomputable def pauliX : Matrix (Fin 2) (Fin 2) ℂ :=
  !![0, 1; 1, 0]

noncomputable def pauliY : Matrix (Fin 2) (Fin 2) ℂ :=
  !![0, -Complex.I; Complex.I, 0]

noncomputable def pauliZ : Matrix (Fin 2) (Fin 2) ℂ :=
  !![1, 0; 0, -1]

theorem no_y_parity_unitary
    (U : Matrix (Fin 2) (Fin 2) ℂ) (hU : U * U.conjTranspose = 1)
    (hx : U * pauliX * U.conjTranspose = pauliX)
    (hz : U * pauliZ * U.conjTranspose = pauliZ) :
    U * pauliY * U.conjTranspose ≠ -pauliY := by
  intro hy
  have hdet : IsUnit U.det := isUnit_iff_ne_zero.mpr fun h0 => by
    have h1 : U.det * U.conjTranspose.det = 1 := by rw [← Matrix.det_mul, hU, Matrix.det_one]
    rw [h0, zero_mul] at h1
    exact zero_ne_one h1
  have hU_inv : U.conjTranspose * U = 1 := by
    rw [← Matrix.inv_eq_right_inv hU]
    exact Matrix.nonsing_inv_mul U hdet
  have hcommX : U * pauliX = pauliX * U := by
    calc U * pauliX = U * pauliX * 1 := by simp
      _ = U * pauliX * (U.conjTranspose * U) := by rw [hU_inv]
      _ = (U * pauliX * U.conjTranspose) * U := by simp [Matrix.mul_assoc]
      _ = pauliX * U := by rw [hx]
  have hcommZ : U * pauliZ = pauliZ * U := by
    calc U * pauliZ = U * pauliZ * 1 := by simp
      _ = U * pauliZ * (U.conjTranspose * U) := by rw [hU_inv]
      _ = (U * pauliZ * U.conjTranspose) * U := by simp [Matrix.mul_assoc]
      _ = pauliZ * U := by rw [hz]
  have hz01 := congr_arg (fun M : Matrix (Fin 2) (Fin 2) ℂ => M 0 1) hcommZ
  simp [Matrix.mul_apply, Fin.sum_univ_two, pauliZ] at hz01
  have h01 : U 0 1 = 0 := by
    have : 2 * U 0 1 = 0 := by linear_combination -hz01
    exact (mul_eq_zero.mp this).resolve_left two_ne_zero
  have hz10 := congr_arg (fun M : Matrix (Fin 2) (Fin 2) ℂ => M 1 0) hcommZ
  simp [Matrix.mul_apply, Fin.sum_univ_two, pauliZ] at hz10
  have h10 : U 1 0 = 0 := by
    have : 2 * U 1 0 = 0 := by linear_combination hz10
    exact (mul_eq_zero.mp this).resolve_left two_ne_zero
  have hx01 := congr_arg (fun M : Matrix (Fin 2) (Fin 2) ℂ => M 0 1) hcommX
  simp [Matrix.mul_apply, Fin.sum_univ_two, pauliX] at hx01
  have h00_11 : U 0 0 = U 1 1 := hx01
  have hy01 := congr_arg (fun M : Matrix (Fin 2) (Fin 2) ℂ => M 0 1) hy
  simp [Matrix.mul_apply, Fin.sum_univ_two, Matrix.conjTranspose_apply, pauliY, h01, h10, h00_11] at hy01
  have h_prod : U 1 1 * star (U 1 1) = -1 := by
    have hI : (-Complex.I : ℂ) ≠ 0 := neg_ne_zero.mpr Complex.I_ne_zero
    have h1 : (U 1 1 * (starRingEnd ℂ) (U 1 1)) * (-Complex.I) = (-1) * (-Complex.I) := by
      linear_combination hy01
    exact mul_right_cancel₀ hI h1
  have hre := congr_arg Complex.re h_prod
  have h_nonneg : 0 ≤ (U 1 1 * star (U 1 1)).re := by
    have := Complex.mul_conj (U 1 1)
    rw [Complex.star_def, this]
    exact Complex.normSq_nonneg _
  rw [hre] at h_nonneg
  norm_num at h_nonneg

end SemiDirac
