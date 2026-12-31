import Mathlib

open MeasureTheory Set Filter Topology
namespace Bridge
noncomputable section
section Paths
variable {Ω : Type*} [TopologicalSpace Ω] [CompactSpace Ω]
  [MeasurableSpace Ω] [OpensMeasurableSpace Ω]
  (μ : Measure Ω) [IsProbabilityMeasure μ]

def Z (a b : Ω → ℝ) (t : ℝ) := ∫ x, Real.exp (a x + t*b x) ∂μ
def M (a b : Ω → ℝ) (t : ℝ) := ∫ x, Real.exp (a x + t*b x)*b x ∂μ

theorem positive {a b : Ω → ℝ} (ha : Continuous a) (hb : Continuous b) (t : ℝ) :
    0 < Z μ a b t := by
  have hc : Continuous (fun x => Real.exp (a x + t*b x)) := by fun_prop
  unfold Z
  rw [integral_pos_iff_support_of_nonneg (fun _ => (Real.exp_pos _).le)
    (hc.integrable_of_hasCompactSupport (.of_compactSpace _)),
    Function.support_eq_univ (fun _ => (Real.exp_pos _).ne'), measure_univ]
  exact zero_lt_one

theorem partitionDeriv {a b : Ω → ℝ} (ha : Continuous a) (hb : Continuous b) (t : ℝ) :
    HasDerivAt (Z μ a b) (M μ a b t) t := by
  let f := fun (s : ℝ) (x : Ω) => Real.exp (a x + s*b x)
  let g := fun (s : ℝ) (x : Ω) => f s x * b x
  have hf (s : ℝ) : Continuous (f s) := by unfold f; fun_prop
  have hg : Continuous (Function.uncurry g) := by
    unfold Function.uncurry g f
    fun_prop
  have hc := (isCompact_Icc (a := t-1) (b := t+1)).prod (isCompact_univ (X := Ω))
  obtain ⟨C,hC⟩ := hc.exists_bound_of_continuousOn hg.continuousOn
  have h := hasDerivAt_integral_of_dominated_loc_of_deriv_le
    (μ := μ) (F := f) (F' := g) (bound := fun _ => C) (x₀ := t)
    (Icc_mem_nhds (show t-1 < t by linarith) (show t < t+1 by linarith))
    (.of_forall fun s => (hf s).aestronglyMeasurable)
    ((hf t).integrable_of_hasCompactSupport (.of_compactSpace _))
    (((hf t).mul hb).aestronglyMeasurable)
    (.of_forall fun x s hs => hC (s,x) ⟨hs,mem_univ _⟩)
    (integrable_const C) (.of_forall fun x s _ => by
      simpa [f,g] using (((hasDerivAt_id' s).mul_const (b x)).const_add (a x)).exp)
  exact h.2

theorem momentContinuous {a b : Ω → ℝ} (ha : Continuous a) (hb : Continuous b) :
    Continuous (M μ a b) := by
  have h : Continuous (Function.uncurry (fun (t : ℝ) (x : Ω) =>
        Real.exp (a x + t*b x) * b x)) := by unfold Function.uncurry; fun_prop
  unfold M; simpa only [Measure.restrict_univ] using continuous_parametric_integral_of_continuous (μ := μ) h isCompact_univ

def P (z w : ℝ → ℝ) (t : ℝ) := (z t + w t) / (2*z t)

theorem signedPath {a b c d : Ω → ℝ} (ha : Continuous a) (hb : Continuous b)
    (hc : Continuous c) (hd : Continuous d) :
    let z := Z μ a b;
    let w := Z μ c d;
    -(Real.log (P z w 0) - Real.log (P z w 1)) =
      ∫ t in (0 : ℝ)..(1 : ℝ), w t/(z t+w t) * (M μ c d t/w t - M μ a b t/z t) := by
  intro z w
  have zpos : ∀ t, 0 < z t := positive μ ha hb
  have wpos : ∀ t, 0 < w t := positive μ hc hd
  have dz : ∀ t, HasDerivAt z (M μ a b t) t := partitionDeriv μ ha hb
  have dw : ∀ t, HasDerivAt w (M μ c d t) t := partitionDeriv μ hc hd
  have cz : Continuous z := continuous_iff_continuousAt.mpr fun t => (dz t).continuousAt
  have cw : Continuous w := continuous_iff_continuousAt.mpr fun t => (dw t).continuousAt
  let H := fun t => Real.log (z t + w t) - Real.log (z t) - Real.log 2
  have hp (t) : Real.log (P z w t) = H t := by
    unfold H P
    rw [Real.log_div (add_pos (zpos t) (wpos t)).ne' (mul_pos (by norm_num) (zpos t)).ne',
        Real.log_mul (by norm_num) (zpos t).ne']
    ring
  rw [hp, hp, neg_sub]
  symm
  apply intervalIntegral.integral_eq_sub_of_hasDerivAt
  · intro t _
    have hz := zpos t
    have hw := wpos t
    have hs := add_pos hz hw
    convert (((dz t).add (dw t)).log hs.ne' |>.sub ((dz t).log hz.ne') |>.sub_const
        (Real.log 2)) using 1
    dsimp
    field_simp
    ring
  · exact ((cw.div (cz.add cw) (fun t => (add_pos (zpos t) (wpos t)).ne')).mul
      (((momentContinuous μ hc hd).div cw (fun t => (wpos t).ne')).sub
      ((momentContinuous μ ha hb).div cz (fun t => (zpos t).ne')))).intervalIntegrable _ _

end Paths

theorem fluxBudget (f c : ℝ) (hf : 0 < f) (hc : 0 < c) (hu : c ≤ 1) :
    1-f ≤ 1-c + max (-(Real.log f - Real.log c)) 0 := by
  let d := Real.log f - Real.log c
  have h : c * Real.exp d = f := by
    rw [show d = _ from rfl, Real.exp_sub, Real.exp_log hf, Real.exp_log hc]
    field_simp
  have he := mul_le_mul_of_nonneg_left (Real.add_one_le_exp d) hc.le
  change 1-f ≤ 1-c + max (-d) 0
  rcases le_total d 0 with hd|hd
  · rw [max_eq_left (by linarith : 0 ≤ -d)]
    nlinarith
  · rw [max_eq_right (by linarith : -d ≤ 0)]
    nlinarith

theorem planar (x : ℝ) (n : ℕ) :
    (x^4)^n = x^(4*n) := by rw [pow_mul]

theorem torus (c s : ℕ → ℝ) (n : ℕ) :
    (∑' j, s j * (c j ^ 4)^n) = ∑' j, s j * c j ^ (4*n) := by
  simp_rw [planar]

theorem quadratic (β r m x δ v : ℝ) (hβ : 0 ≤ β) (hm : 0 ≤ m) (hr : m ≤ r)
    (hd : δ^2 ≤ 2) (hx : x^2 ≤ δ^2) :
    β*m*(1-δ^2/2)*v^2 ≤ β*r*(1-x^2/2)*v^2 := by
  exact mul_le_mul_of_nonneg_right
    (mul_le_mul (mul_le_mul_of_nonneg_left hr hβ) (by linarith)
      (by linarith) (mul_nonneg hβ (hm.trans hr))) (sq_nonneg v)

end
-- A step along either twist axis. q marks the fixed coordinate on the
-- other axis. l and r mark the selected row on opposite edges.
def sign (x : Bool) : ℝ := if x then -1 else 1

theorem rowMove (q l r : Bool) :
    sign (q && l) * (sign (q && l) * sign (q && r)) = sign (q && r) := by
  cases q <;> cases l <;> cases r <;> norm_num [sign]

theorem parallelMove (p x : Bool) :
    sign p * (sign x * sign x) = sign p := by
  cases p <;> cases x <;> norm_num [sign]

section Center
variable {G E I : Type*} [Group G]
def face (e : Fin 4 → E) (u : E → G) :=
  u (e 0) * u (e 1) * (u (e 2))⁻¹ * (u (e 3))⁻¹
def cob (e : Fin 4 → E) (s : E → ℝ) :=
  s (e 0) * s (e 1) * s (e 2) * s (e 3)

theorem faceChange (e : Fin 4 → E) (u z : E → G) (s : E → ℝ) (X : G → ℝ)
    (inv : ∀ i, (z i)⁻¹ = z i) (cen : ∀ i g, g * z i = z i * g)
    (tr : ∀ i g, X (z i * g) = s i * X g) :
    X (face e (z * u)) = cob e s * X (face e u) := by
  unfold face cob
  simp only [Pi.mul_apply, mul_inv_rev, inv]
  rw [cen (e 2) (u (e 2))⁻¹, cen (e 3) (u (e 3))⁻¹]
  have pull (i : E) (x y : G) : x * (z i * y) = z i * (x * y) := by
    rw [← mul_assoc, cen, mul_assoc]
  simp only [mul_assoc]
  rw [tr, pull, tr, pull (e 2), pull (e 2), tr,
    pull (e 3), pull (e 3), pull (e 3), tr]

variable [MeasurableSpace (E → G)] [MeasurableMul (E → G)]
noncomputable section

def obs (e : I → Fin 4 → E) (X : G → ℝ) (p : I → ℝ) (u : E → G) :=
  fun i => p i * X (face (e i) u)

theorem slideFour (μ : Measure (E → G)) [μ.IsMulLeftInvariant]
    (e : I → Fin 4 → E) (X : G → ℝ) (p : I → ℝ)
    (z : Fin 4 → E → G) (s : Fin 4 → E → ℝ) (f : Fin 4 → (I → ℝ) → ℝ)
    (inv : ∀ k i, (z k i)⁻¹ = z k i) (cen : ∀ k i g, g * z k i = z k i * g)
    (tr : ∀ k i g, X (z k i * g) = s k i * X g) :
    (∑ k, ∫ u, f k (obs e X (fun i => p i * cob (e i) (s k)) u) ∂μ) =
      ∑ k, ∫ u, f k (obs e X p u) ∂μ := by
  apply Finset.sum_congr rfl
  intro k _
  have h (u : E → G) :
      obs e X (fun i => p i * cob (e i) (s k)) u = obs e X p (z k * u) := by
    funext i
    unfold obs
    rw [faceChange (e i) u (z k) (s k) X (inv k) (cen k) (tr k), mul_assoc]
  simp_rw [h]
  exact integral_mul_left_eq_self (fun u => f k (obs e X p u)) (z k)

end
end Center

theorem connectedFour (a R : ℝ) (x y : Fin 4 → ℝ) (hr : R ≠ 0) :
    (a-1)*(y 0/R-x 0) - (y 1/R-x 1) - (y 2/R-x 2) - (y 3/R-x 3) =
       (a*(y 0-x 0*R) - ∑ i, (y i-x i*R))/R := by
  rw [Fin.sum_univ_four]
  field_simp
  ring

theorem homogeneousFour (a r : ℝ) :
    (a-1)*r - r - r - r = (a-4)*r := by ring

theorem stapleMin (r u v w : ℝ) (hr : 1+u+v ≤ r) (hu : w ≤ u) (hv : w ≤ v) :
    1+2*w ≤ r := by linarith

theorem areaReduction (f c p : ℝ) (hf : 0 < f) (h : f ≤ 1) (hc : 0 < c) (hu : c ≤ 1)
    (hp : 1-f ≤ p) : max (Real.log c - Real.log f) 0 ≤ p/f := by
  have hz : 0 ≤ p := by linarith
  apply max_le _ (div_nonneg hz hf.le)
  rw [← Real.log_div hc.ne' hf.ne']
  apply (Real.log_le_sub_one_of_pos (div_pos hc hf)).trans
  field_simp
  linarith

-- A free SU(2) link is a unit quaternion. Along its geodesic of speed v
-- write the real component as c cos(tv) + s sin(tv).
theorem geodesic (β r c s v : ℝ) :
    HasDerivAt (fun t : ℝ => β*r*(1 - (c*Real.cos (t*v) + s*Real.sin (t*v))))
      (-β*r*s*v) 0 ∧
    HasDerivAt (fun t : ℝ => β*r*v*(c*Real.sin (t*v) - s*Real.cos (t*v)))
      (β*r*c*v^2) 0 := by
  have hc := ((hasDerivAt_id' (0 : ℝ)).mul_const v).cos
  have hs := ((hasDerivAt_id' (0 : ℝ)).mul_const v).sin
  constructor
  · convert ((((hc.const_mul c).add (hs.const_mul s)).const_sub 1).const_mul (β*r)) using 1
    simp
    ring
  · convert (((hs.const_mul c).sub (hc.const_mul s)).const_mul (β*r*v)) using 1
    simp
    ring

theorem relativeFour (β δ w : ℝ) (r x v : Fin 4 → ℝ)
    (hβ : 0 ≤ β) (hm : 0 ≤ 1+2*w) (hr : ∀ i, 1+2*w ≤ r i)
    (hd : δ^2 ≤ 2) (hx : ∀ i, x i ^ 2 ≤ δ^2) :
    β*(1+2*w)*(1-δ^2/2)*(∑ i, v i ^ 2) ≤
      ∑ i, β*r i*(1-x i ^ 2/2)*v i ^ 2 := by
  have h := Finset.sum_le_sum (s := Finset.univ) (fun (i : Fin 4) _ =>
    quadratic β (r i) (1+2*w) (x i) δ (v i) hβ hm (hr i) hd (hx i))
  rw [Finset.mul_sum]
  linarith only [h]

theorem dirichlet (lam a b X H : ℝ) (hX : 0 ≤ X) (h : (lam - a^2/2)*X ≤ H)
    (ha : 0 ≤ a) (hb : a ≤ b) :
    (lam-b^2/2)*X ≤ H := by
  exact le_trans (mul_le_mul_of_nonneg_right (by nlinarith) hX) h

end Bridge
