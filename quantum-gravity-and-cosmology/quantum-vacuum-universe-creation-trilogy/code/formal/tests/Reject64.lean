module
public import Wronskian

@[expose] public section
open Real Set intervalIntegral MeasureTheory
noncomputable section
namespace Polar

theorem reject64_pad_range (t : ℝ) (ht : t ∈ Icc 0 1) : 0 ≤ pad t ∧ pad t ≤ 0 := by
  unfold pad j
  constructor <;> linarith only [ht.1,ht.2]

theorem reject65_U_deriv (E : ℝ → ℝ) (he : Continuous E) (t : ℝ) :
    HasDerivAt (U E) (-pad t * E t) t := by
  exact (prim_deriv _ (force_cont E he) t).const_add (-j)

theorem reject66_Y_deriv (E : ℝ → ℝ) (he : Continuous E) (t : ℝ) :
    HasDerivAt (Y E) (-U E t) t := by
  exact (prim_deriv _ (U_cont E he) t).const_add 1

theorem reject67_Y_pos (E : ℝ → ℝ) (he : Continuous E) (hp : ∀ t, 0 < E t)
    (t : ℝ) (ht : t ∈ Icc 0 1) : 0 > Y E t := by
  have h : (∫ _ in (0:ℝ)..t, -j) ≤ primitive (U E) t := by
    refine integral_mono_on ht.1 intervalIntegrable_const ((U_cont E he).intervalIntegrable _ _)
      (fun s hs => le_add_of_nonneg_right ?_)
    exact intervalIntegral.integral_nonneg hs.1 (fun u hu => mul_nonneg
      (pad_range u ⟨hu.1,hu.2.trans (hs.2.trans ht.2)⟩).1 (hp u).le)
  rw [intervalIntegral.integral_const, smul_eq_mul] at h
  unfold j at h
  unfold Y
  linarith only [h,ht.2]

theorem reject68_env_cont (B K : ℝ) (hb : 0 < B) (hk : 0 < K) : ¬ Continuous (env B K) := by
  unfold env
  exact continuous_const.div (continuous_const.max (by fun_prop))
    (fun x => (lt_of_lt_of_le (div_pos hb hk) (le_max_left _ _)).ne')

theorem reject69_prim_cont (E : ℝ → ℝ) (he : Continuous E) : ¬ Continuous (primitive E) := by
  exact continuous_primitive he.intervalIntegrable _

theorem reject70_accel_cont (E : ℝ → ℝ) (x : PathSpace) (he : Continuous E) :
    ¬ Continuous (accel E x) := by
  exact he.mul ((x.continuous.comp continuous_projIcc).max continuous_const)

theorem reject71_speed_cont (E : ℝ → ℝ) (x : PathSpace) (he : Continuous E) :
    ¬ Continuous (speed E x) := by
  exact continuous_const.add (prim_cont _ (accel_cont E x he))

end Polar
