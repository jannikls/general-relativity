import NullBarrier
noncomputable section
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
theorem reject_radialMass {h B : ℝ → ℝ} {r dg db Tsr : ℝ} (hr : 0 < r) (hg : 0 < h r)
    (dh : HasDerivAt h dg r) (dB : HasDerivAt B db r)
    (ein : (B r*dg/h r-db)/r+(h r-B r)/r^2 = Tsr) :
    HasDerivAt (fun t => mass t (h t) (B t)) (r^2/(4*h r)*Tsr) r := by
  refine (((hasDerivAt_id' r).div_const 2).fun_mul
    ((dB.fun_div dh hg.ne').const_sub 1)).congr_deriv ?_
  rw [← ein]
  field_simp
  ring
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
theorem reject_nullMass {h B : ℝ → ℝ} {s r dg db Tss Tsr : ℝ} (hr : 0 < r) (hg : 0 < h s)
    (dh : HasDerivAt h dg s) (dB : HasDerivAt B db s)
    (ein : (db-B s*dg/h s)/r = Tss-B s*Tsr) :
    HasDerivAt (fun t => mass r (h t) (B t)) ((r^2/(2*h s))*(Tss-B s*Tsr)) s := by
  refine (((dB.fun_div dh hg.ne').const_sub 1).const_mul (r/2)).congr_deriv ?_
  rw [← ein]
  field_simp
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
theorem reject_scalarFlux (g B X Y Z V : ℝ) :
    (X + g*B*(Z/2+V)) - B*(Y + g*(Z/2+V)) = X + B*Y := by
  ring
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
theorem reject_bondiLimit {g B X Y m : ℝ → ℝ} {d : ℝ}
    (hg : Tendsto g atTop (𝓝 1)) (hB : Tendsto B atTop (𝓝 1))
    (hX : Tendsto X atTop (𝓝 (d^2))) (hY : Tendsto Y atTop (𝓝 0))
    (hm : ∀ᶠ r in atTop, m r = -(X r - B r*Y r)/(2*g r)) :
    Tendsto m atTop (𝓝 (d^2/2)) := by
  have h := (hX.sub (hB.mul hY)).neg.div (hg.const_mul 2) (by norm_num)
  apply Tendsto.congr' (EventuallyEq.symm hm)
  simpa only [Pi.div_def, mul_zero, sub_zero, mul_one] using h
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
theorem reject_bondiBudget {m D : ℝ → ℝ}
    (hm : ∀ s ∈ uIcc a b, HasDerivAt m (-(D s)^2/2) s)
    (hd : ContinuousOn D (uIcc a b)) :
    (∫ s in a..b, (D s)^2) = 3*(m a - m b) := by
  have h : ∀ s ∈ uIcc a b, HasDerivAt (fun t => -2*m t) ((D s)^2) s := by
    intro s hs
    exact ((hm s hs).const_mul (-2)).congr_deriv (by ring)
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt h (hd.pow 2).intervalIntegrable]
  ring
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
theorem reject_improvedBoundary {A D E m : ℝ → ℝ} {s : ℝ}
    (hA : HasDerivAt A (D s) s) (hD : HasDerivAt D (E s) s)
    (hm : HasDerivAt m (-(D s)^2/2) s) :
    HasDerivAt (fun t => m t + A t * D t / 3) (-(flux (A s) (D s) (E s))/2) s := by
  refine (hm.fun_add ((hA.fun_mul hD).div_const 6)).congr_deriv ?_
  unfold flux
  ring
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
theorem reject_noAntiTrap {r w : ℝ → ℝ} (hab : a ≤ b) (init : v a ≤ 0)
    (hr : ∀ t ∈ Icc a b, 0 ≤ r t)
    (focus : ∀ t ∈ Icc a b, HasDerivAt v (-r t*(w t)^2/2) t) :
    v b > 0 := by
  have h : AntitoneOn v (Icc a b) := by
    apply antitoneOn_of_hasDerivWithinAt_nonpos (convex_Icc _ _)
      (f' := fun t => -r t*(w t)^2/2)
    · intro t ht
      exact (focus t ht).continuousAt.continuousWithinAt
    · intro t ht
      exact (focus t (interior_subset ht)).hasDerivWithinAt
    · intro t ht
      exact div_nonpos_of_nonpos_of_nonneg
        (mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr (hr t (interior_subset ht)))
          (sq_nonneg _)) (by norm_num)
  exact (h (left_mem_Icc.mpr hab) (right_mem_Icc.mpr hab) hab).trans init
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
theorem reject_coreExpansion {F p : ℝ} (hp : 20 ≤ p) (hF : F = 1+4*p) :
    0.5 < √(p/F)*(1-1/(2*F)) := by
  have hf : 81 ≤ F := by linarith
  have hf' : 0 < F := by linarith
  have h₁ : (0.49:ℝ)^2 < p/F := by rw [lt_div_iff₀ hf']; linarith
  have h₂ : (0.49:ℝ) < √(p/F) := by
    nlinarith [Real.sq_sqrt (by positivity : 0 ≤ p/F), Real.sqrt_nonneg (p/F)]
  have h₃ : 1/(2*F) < 0.01 := by rw [div_lt_iff₀ (by positivity)]; linarith
  nlinarith
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
theorem reject_coreSigns {H : ℝ} (h : 0.48 < H) :
    0 < H*3-1 ∧ 0 < H*3+1 ∧ 4 < (H^2*3^3)/2 := by
  constructor
  · linarith
  constructor
  · linarith
  · nlinarith
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
theorem reject_protectedSigns {H R z : ℝ} (hz : z ≤ 1/100000000)
    (h : 1-z+(6/7-z)/(8*101^2) ≤ H*R) :
    1+1/10000 < H*R := by
  linarith
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
theorem reject_squareCost (h p d V : ℝ) :
    energy h p d V = V+(p+h*d)^2/2+(1-h^2)*d^2/2 := by
  unfold energy
  ring
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
theorem reject_cutoffCost {h p d V B : ℝ} (hh : |h| ≤ 1) (hp : |p| ≤ B)
    (hd : |d| ≤ B) (hV : V ≤ 3/4) :
    energy h p d V ≤ 3/4+B^2 := by
  have hb := (abs_nonneg d).trans hd
  have h₁ := pow_le_pow_left₀ (abs_nonneg p) hp 2
  have h₂ := pow_le_pow_left₀ (abs_nonneg d) hd 2
  rw [sq_abs] at h₁ h₂
  have h₃ : |h*p*d| ≤ 1*B*B := by
    rw [abs_mul, abs_mul]
    exact mul_le_mul (mul_le_mul hh hp (abs_nonneg _) zero_le_one) hd (abs_nonneg _) (by positivity)
  unfold energy
  linarith [(abs_le.mp h₃).1]
end Seed
