import Mathlib
open Set
namespace CoreBounds

theorem squareFlux (r b d e : ℝ) :
    (r^2*e^2 + 4*d^2 + 4*b^2) - 4*(d^2 + r*e*b) = (r*e-2*b)^2 := by
  ring

theorem upperAtTurn (u v : ℝ) (hp : 0 < u) (hv : 2*u ≤ v)
    (h : u*v ≤ 2) : u ≤ 1 := by
  nlinarith [mul_le_mul_of_nonneg_left hv hp.le]

theorem arcDirection (p z : ℝ)
    (hz : 2 < z) : -z + p - p^2 < 0 := by
  nlinarith [sq_nonneg (p - 1/2)]

theorem defectSlope (p u U z w D : ℝ) (hp : p ≤ 2) (hu : U ≤ u)
    (hw : -z ≤ w) (hD : 0 ≤ D)
    (h : D * (-z + p - p^2) = (p-2)*U) :
    (p-2)*u - D*(w + p - p^2) ≤ 0 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hu) (sub_nonneg.mpr hp),
    mul_nonneg hD (by linarith : 0 ≤ w+z)]

theorem arcBudget (p u U z w : ℝ) (hU : 0 < U) (hu : U ≤ u) (hz : 0 < z)
    (hw : (w^2 + 4*(1+p^2))*u^2 ≤ 24)
    (he : (z^2 + 4*(1+p^2))*U^2 = 24) : -z ≤ w := by
  have a : U^2 ≤ u^2 := by nlinarith
  have b := mul_le_mul_of_nonneg_left a (by positivity : 0 ≤ w^2 + 4*(1+p^2))
  have c : (w^2-z^2)*U^2 ≤ 0 := by linarith
  by_contra! h
  have d : 0 < w^2-z^2 := by nlinarith
  exact (not_lt.mpr c) (by positivity)

theorem noUpcrossing (f g : ℝ → ℝ) (a b : ℝ) (hab : a < b)
    (hc : ContinuousOn f (Icc a b))
    (hd : ∀ x ∈ Ico a b, HasDerivWithinAt f (g x) (Ici x) x)
    (h : ∀ x ∈ Ico a b, 0 < f x → g x ≤ 0) : f b ≤ max (f a) 0 := by
  by_contra! he
  let m := max (f a) 0
  let c := (f b + m)/2
  have hmc : m < c := by unfold c; change m < f b at he; linarith
  have hcb : c < f b := by unfold c; change m < f b at he; linarith
  let k := (f b - c)/(2*(b-a))
  have hk : 0 < k := div_pos (sub_pos.mpr hcb) (by linarith)
  let B := fun x => c + k*(x-a)
  have hB : ∀ x, HasDerivAt B k x := by
    intro x
    simpa [B] using (((hasDerivAt_id' x).sub_const a).const_mul k).const_add c
  have ha : f a ≤ B a := by
    simpa [B] using (le_max_left (f a) 0).trans hmc.le
  have hm : 0 ≤ m := le_max_right _ _
  have bound : ∀ x ∈ Ico a b, f x = B x → g x < k := by
    intro x hx eq
    apply lt_of_le_of_lt (h x hx _) hk
    rw [eq]
    exact add_pos_of_pos_of_nonneg (by linarith : 0 < c)
      (mul_nonneg hk.le (sub_nonneg.mpr hx.1))
  have hb : f b ≤ B b := image_le_of_deriv_right_lt_deriv_boundary hc hd ha hB bound
    (show b ∈ Icc a b from ⟨hab.le, le_rfl⟩)
  have hh : k * (2*(b-a)) = f b - c := div_mul_cancel₀ _ (by linarith)
  change f b ≤ c + k*(b-a) at hb
  change m < f b at he
  linarith

theorem compareArc (u U p w z D : ℝ → ℝ) (a b : ℝ) (hab : a < b)
    (hc : ContinuousOn (fun x => u x - U x) (Icc a b))
    (hd : ∀ x ∈ Ico a b, HasDerivWithinAt (fun x => u x - U x)
       ((p x-2)*u x - D x*(w x + p x - p x^2)) (Ici x) x)
    (hdata : ∀ x ∈ Ico a b,
      p x ≤ 2 ∧ 0 < U x ∧ 0 < z x ∧ 0 ≤ D x ∧
      (w x^2+4*(1+p x^2))*u x^2 ≤ 24 ∧
      (z x^2+4*(1+p x^2))*U x^2 = 24 ∧
      D x * (-z x+p x-p x^2) = (p x-2)*U x)
    (ha : u a ≤ U a) : u b ≤ U b := by
  have cmp := noUpcrossing _ (fun x => (p x-2)*u x - D x*(w x+p x-p x^2)) a b hab hc hd
  suffices h : u b - U b ≤ max (u a - U a) 0 by
    rw [max_eq_right (sub_nonpos.mpr ha)] at h
    exact sub_nonpos.mp h
  apply cmp
  intro x hx ht
  have hu := (sub_pos.mp ht).le
  obtain ⟨hp,hU,hz,hD,hw,he,hs⟩ := hdata x hx
  exact defectSlope _ _ _ _ _ _ hp hu (arcBudget _ _ _ _ _ hU hu hz hw he) hD hs

theorem matchRadius (R m U H : ℝ) (hm : 0 < m)
    (h : 2*m ≤ H*U*R^3) :
    96*m^2 ≤ (24*H^2)*U^2*R^6 := by
  have h1 := mul_nonneg (sub_nonneg.mpr h) (by linarith : 0 ≤ H*U*R^3+2*m)
  nlinarith

theorem hiddenTrace (n : ℕ) (hn : 3 ≤ n) : 4 - 4*(n:ℝ) < 0 := by
  have h : (3:ℝ) ≤ n := by exact_mod_cast hn
  linarith

theorem hermitianDelay (L x y : ℝ) :
    (L - Real.sqrt (x^2 + y^2))*(L + Real.sqrt (x^2 + y^2)) = L^2-x^2-y^2 := by
  nlinarith [Real.sq_sqrt (by positivity : 0 ≤ x^2 + y^2)]

theorem tadpole (a : ℝ) (ha : 0 < a) : 0 * a ≠ 2*a := by linarith

theorem waldEinstein (A R w F : ℝ) :
    4*A*F + 64*w - 4*w*R*A/3 = 4*A*(F-w*R/3)+64*w := by ring

theorem lawDefect (p q : ℝ) (hp : p < 1) :
    (1-p)*((2-p+q)/(1-p))/2 - 1 = (q-p)/2 := by
  field_simp [show 1-p ≠ 0 by linarith]
  ring

theorem proxyGrowth (p q : ℝ) (hp : p < 1) (h : 0 ≤ p) (law : q = p) :
    2 ≤ (2-p+q)/(1-p) := by
  rw [le_div_iff₀ (by linarith : 0 < 1-p)]
  linarith

theorem requiredTemperature (p : ℝ) (h : (3:ℝ)/4*(1-p)=2) : p = -5/3 := by linarith

theorem runningTuning (q : ℝ) (h : 2 - 2*q = 3/4) : q = 5/8 := by linarith

theorem spectralMismatch (d : ℝ) (hd : 1 < d) : (d-1)/d < 2 := by
  rw [div_lt_iff₀ (by linarith : 0 < d)]
  linarith

theorem fixedEta (g eta : ℝ) (hg : g ≠ 0) (h : (2+eta)*g = 0) : eta = -2 := by
  have := (mul_eq_zero.mp h).resolve_right hg
  linarith

theorem boxThreshold (q : ℝ) : 3*(1+q)/4 < 2 ↔ q < 5/3 := by constructor <;> intro <;> linarith

theorem coldBox (E L G : ℝ) (he : 0 < E) (hg : 0 < G) (h : 2*G*E ≤ L) :
    8*G^3*E^2*(E/L^3) ≤ 1 := by
  have hl : 0 < L := lt_of_lt_of_le (by positivity) h
  rw [← mul_div_assoc, div_le_iff₀ (by positivity : 0 < L^3)]
  have t := pow_le_pow_left₀ (by positivity : 0 ≤ 2*G*E) h 3
  linarith

theorem canonicalObstruction (A β E : ℝ) (he : 0 < E) (h : 2*β ≤ A*E) :
    A*E^2/2 ≤ A*E^2 - β*E := by
  nlinarith [mul_le_mul_of_nonneg_right h he.le]

theorem coexistence (u : ℝ) (h : 3 - 8*u + 5*u^4 = 0) :
    (1-u^4)^2 + (8/3)*(1-u^4)*u*u^3 = (8/3)*(1-u^4)*u := by
  linear_combination (1-u^4)/3 * h

theorem logGrowth (F D : ℝ → ℝ) (a b k : ℝ) (hab : a < b)
    (hc : ContinuousOn F (Icc a b))
    (hd : ∀ x ∈ Ioo a b, HasDerivAt F (D x) x)
    (bound : ∀ x ∈ Ioo a b, k ≤ D x) :
    k*(b-a) ≤ F b - F a := by
  obtain ⟨c,hc',eq⟩ := exists_hasDerivAt_eq_slope F D hab hc hd
  have h := bound c hc'
  rw [eq] at h
  exact (le_div_iff₀ (by linarith : 0 < b-a)).mp h

theorem entropySlope (A T C t : ℝ) (ha : 0 < A) (ht : 0 < T)
    (hC : A ≤ C) (ht' : T ≤ t) : 2/(C*t) ≤ 2/(A*T) := by
  have hh := mul_le_mul hC ht' ht.le (ha.le.trans hC)
  exact div_le_div_of_nonneg_left (by norm_num) (mul_pos ha ht) hh

theorem fluxBarrier (F g : ℝ → ℝ) (r : ℝ) (hr : 0 < r)
    (hc : ContinuousOn F (Icc 0 r)) (h0 : F 0 = 0)
    (hd : ∀ x ∈ Ioo 0 r, HasDerivAt F (g x) x)
    (hb : ∀ x ∈ Ioo 0 r, g x ≤ 6*x^2) : F r ≤ 2*r^3 := by
  let B := fun x : ℝ => 2*x^3 - F x
  have v : ∀ x ∈ Ioo 0 r, HasDerivAt B (6*x^2 - g x) x := by
    intro x hx
    have d : HasDerivAt (fun y : ℝ => 2*y^3) (6*x^2) x := by
      convert (((hasDerivAt_id' x).pow 3).const_mul (2:ℝ)) using 1
      norm_num
      ring
    exact d.sub (hd x hx)
  have c : ContinuousOn B (Icc 0 r) := by
    exact (continuousOn_const.mul (continuousOn_id.pow 3)).sub hc
  have m := logGrowth B _ _ _ 0 hr c v (fun x hx => sub_nonneg.mpr (hb x hx))
  simp [B, h0] at m
  linarith

theorem sectionalCap (u : ℝ) (hu : 0 ≤ u) (h : u ≤ 1 - u - (2-u)^2/8) :
    u ≤ 2 * Real.sqrt 10 - 6 := by
  have a := Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 10)
  have b := Real.sqrt_nonneg (10:ℝ)
  nlinarith

theorem delayCriterion (L x y : ℝ) (hl : 0 ≤ L) :
    0 ≤ L - Real.sqrt (x^2+y^2) ↔ x^2+y^2 ≤ L^2 := by
  rw [sub_nonneg, Real.sqrt_le_iff]
  exact and_iff_right hl

theorem freeCoefficient (x B : ℝ) (n : ℕ) (hx : 0 < x) :
    ∃ c : ℝ, B < c*x^n := by
  refine ⟨(B+1)/x^n, ?_⟩
  rw [div_mul_cancel₀ _ (by positivity)]
  linarith

theorem uniqueTrace (F D : ℝ → ℝ) (a b : ℝ) (hab : a < b)
    (hc : ContinuousOn F (Icc a b))
    (hd : ∀ x ∈ Ioo a b, HasDerivAt F (D x) x)
    (h : ∀ x ∈ Ioo a b, D x < 0) : F b < F a := by
  obtain ⟨c,hc',eq⟩ := exists_hasDerivAt_eq_slope F D hab hc hd
  have hh := h c hc'
  rw [eq, div_lt_iff₀ (by linarith : 0 < b-a)] at hh
  linarith

theorem scalarMass (t q r : ℝ) (ht : t < 0) (hq : 0 < q) (hr : 0 < r) :
    (t/q-r)/3 < 0 := by
  have a := div_neg_of_neg_of_pos ht hq
  linarith

theorem waldUnit (t r w P : ℝ) :
    16*(-t-P*w*r/3) + 64*P*w = -16*t + 64*P*w*(1-r/12) := by ring

theorem sameCounts (A B y : ℝ) (hy : 0 < y) (h : B < A*y^5) :
    B*y^3 < A*(y^4)^2 := by
  nlinarith [mul_lt_mul_of_pos_right h (by positivity : 0 < y^3)]

theorem firstLawFloor (S T : ℝ → ℝ) (a b c : ℝ) (hab : a < b)
    (hc : ContinuousOn S (Icc a b))
    (hd : ∀ x ∈ Ioo a b, HasDerivAt S (1/T x) x)
    (ht : ∀ x ∈ Ioo a b, 0 < T x ∧ 2*c*x*T x ≤ 1) :
    c*(b^2-a^2) ≤ S b - S a := by
  let F := fun x => S x - c*x^2
  have d : ∀ x ∈ Ioo a b, HasDerivAt F (1/T x - 2*c*x) x := by
    intro x hx
    have e : HasDerivAt (fun y : ℝ => c*y^2) (2*c*x) x := by
      convert (((hasDerivAt_id' x).pow 2).const_mul c) using 1
      norm_num
      ring
    exact (hd x hx).sub e
  have v : ContinuousOn F (Icc a b) := hc.sub (continuousOn_const.mul (continuousOn_id.pow 2))
  have m := logGrowth F _ _ _ 0 hab v d (by
    intro x hx
    exact sub_nonneg.mpr ((le_div_iff₀ (ht x hx).1).mpr (ht x hx).2))
  unfold F at m
  linarith

end CoreBounds
