import Mathlib

/-! The Hermitian test for the normalized axial system in log radius. -/
namespace FluxAux
noncomputable section
open Real Complex Filter Topology
open scoped ComplexConjugate
set_option maxHeartbeats 600000

def Q (V T U H j : ℂ) : ℝ :=
  V.re * normSq H + T.re * normSq j + ((U-conj U)*H*conj j).re

theorem complete_square (V T U H j : ℂ) :
    V.re * Q V T U H j =
      normSq (V.re * H - U.im * I * j) +
      (V.re*T.re-U.im^2)*normSq j := by
  simp [Q, normSq_apply]
  ring

theorem hermitian_positive (V T U H j : ℂ) (ha : 0 < V.re)
    (hdet : U.im^2 < V.re*T.re) (hnz : H ≠ 0 ∨ j ≠ 0) :
    0 < Q V T U H j := by
  by_cases hj : j = 0
  · have hh := hnz.resolve_right (not_not.mpr hj)
    simpa [Q, hj] using mul_pos ha (normSq_pos.mpr hh)
  apply pos_of_mul_pos_right _ ha.le
  rw [complete_square]
  exact add_pos_of_nonneg_of_pos (normSq_nonneg _)
    (mul_pos (sub_pos.mpr hdet) (normSq_pos.mpr hj))

theorem diagonal_rescale (a b u c : ℝ) (hc : 0 < c) (ha : 0 < a) (hd : u^2 < a*b) :
    0 < a/c ∧ u^2 < (a/c)*(c*b) := by
  exact ⟨div_pos ha hc, hd.trans_eq (by field_simp)⟩

theorem row_identity (H j P R V T U : ℂ) (k w : ℝ)
    (hP : k * P = (k*(1-w)+U)*H + T*j)
    (hR : k * R = V*H + (-2*k-U)*j) :
    k*((P*conj j+H*conj R).re + (1+w)*(H*conj j).re) = Q V T U H j := by
  have h : (k : ℂ)*(P*conj j+H*conj R) = (k*P)*conj j+H*conj (k*R) := by
    simp
    ring
  rw [hP, hR] at h
  have hr := congrArg Complex.re h
  simp [Q, normSq_apply] at hr ⊢
  linear_combination hr

theorem weighted_flux (H j : ℝ → ℂ) (b : ℝ → ℝ) (x k w : ℝ) (P R V T U : ℂ)
    (hH : HasDerivAt H P x) (hj : HasDerivAt j R x)
    (hb : HasDerivAt b ((1+w)*b x) x)
    (hP : k * P = (k*(1-w)+U)*H x + T*j x)
    (hR : k * R = V*H x + (-2*k-U)*j x)
    (hk : 0 < k) (hbx : 0 < b x) (ha : 0 < V.re)
    (hdet : U.im^2 < V.re*T.re) (hnz : H x ≠ 0 ∨ j x ≠ 0) :
    ∃ d > 0, HasDerivAt (fun t => b t * (H t * conj (j t)).re) d x := by
  have hd : HasDerivAt (fun t => (H t * conj (j t)).re)
      (P*conj (j x)+H x*conj R).re x :=
    reCLM.hasFDerivAt.comp_hasDerivAt x (hH.fun_mul hj.star)
  refine ⟨_, ?_, hb.fun_mul hd⟩
  have hp := hermitian_positive V T U (H x) (j x) ha hdet hnz
  rw [← row_identity _ _ _ _ _ _ _ _ _ hP hR] at hp
  convert mul_pos hbx (pos_of_mul_pos_right hp hk.le) using 1
  ring

theorem no_equal_ends (F : ℝ → ℝ) (h : StrictMono F)
    (hL : Tendsto F atBot (𝓝 0)) (hR : Tendsto F atTop (𝓝 0)) : False := by
  have h₀ : 0 ≤ F 0 := le_of_tendsto hL ((eventually_le_atBot 0).mono fun _ ht => h.monotone ht)
  have h₁ : F 1 ≤ 0 := ge_of_tendsto hR ((eventually_ge_atTop 1).mono fun _ ht => h.monotone ht)
  exact (h (show (0:ℝ) < 1 by norm_num)).not_ge (h₁.trans h₀)

end
end FluxAux
