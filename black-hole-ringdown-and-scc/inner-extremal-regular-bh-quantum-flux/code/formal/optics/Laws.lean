import Mathlib

set_option autoImplicit false
set_option maxHeartbeats 1500000
noncomputable section
open Real Filter Set Topology
namespace Horizon

def energy (uu uv vv ud vd : ℝ) : ℝ := uu*ud^2 + 2*uv*ud*vd + vv*vd^2
def phase (a : ℝ) (m : ℕ) (x : ℝ) : ℝ := a / x^m
def turns (R : ℝ → ℝ) (t : ℝ) : Prop := ∃ x ∈ Icc 0 t, 0 ≤ deriv R x
def firstEnd (A : ℝ → ℝ) (t : ℝ) : Prop :=
  0 < t ∧ A t = 0 ∧ ∀ x ∈ Ico 0 t, A x < 0

theorem polyakov (g h j : ℝ) (hg : g ≠ 0) :
    4 * (2*(-g^2)*(-2*(h^2+g*j)) - (-2*g*h)^2) / (192*π*(-g^2)^2) =
      j / (12*π*g) := by
  have hp := Real.pi_ne_zero
  field_simp
  ring

theorem polyJet (x g j p : ℝ) (hx : x ≠ 0) (hg : g ≠ 0)
    (hj : 4*x^2*j = p*(p-2)*g) :
    j / (12*π*g) = p*(p-2)/(48*π*x^2) := by
  have hp := Real.pi_ne_zero
  field_simp
  linear_combination 12 * hj

theorem polyLimit {p : ℕ} {a b d : ℝ → ℝ} {c : ℝ} (hc : c ≠ 0)
    (ha : Tendsto a (𝓝[>] 0) (𝓝 c))
    (hb : Tendsto b (𝓝[>] 0) (𝓝 (p*c)))
    (hd : Tendsto d (𝓝[>] 0) (𝓝 ((p:ℝ)*(p-1)*c))) :
    Tendsto (fun x => (2*a x*d x - b x^2)/(48*π*(a x)^2)) (𝓝[>] 0)
      (𝓝 ((p:ℝ)*(p-2)/(48*π))) := by
  have h := ((((ha.const_mul 2).mul hd).sub (hb.pow 2))).div
    ((ha.pow 2).const_mul (48*π)) (by positivity)
  have he : (2*c*((p:ℝ)*(p-1)*c) - (p*c)^2)/(48*π*c^2) =
      (p:ℝ)*(p-2)/(48*π) := by
    have hp := Real.pi_ne_zero
    field_simp
    ring
  rw [← he]
  exact h

theorem affine {vv f : ℝ → ℝ} {c C : ℝ} {p : ℕ} (hc : c ≠ 0)
    (hf : Tendsto (fun x => f x / x^p) (𝓝[>] 0) (𝓝 (-c)))
    (hv : Tendsto vv (𝓝[>] 0) (𝓝 C)) :
    Tendsto (fun x => x^(2*p)*(4*vv x/f x^2)) (𝓝[>] 0) (𝓝 (4*C/c^2)) := by
  have h := (hv.const_mul 4).div (hf.pow 2) (pow_ne_zero 2 (neg_ne_zero.mpr hc))
  rw [neg_sq] at h
  apply h.congr'
  filter_upwards with x
  simp only [Pi.div_apply]
  rw [div_pow, div_div_eq_mul_div, mul_comm 2 p, pow_mul]
  ring

theorem branch {E : ℝ} (hE : E < 0) {f ud vd : ℝ → ℝ}
    (hf : Tendsto f (𝓝[>] 0) (𝓝 0))
    (hu : ∀ x, f x * ud x = E + √(E^2-f x))
    (hv : ∀ x, f x * vd x = E - √(E^2-f x)) :
    Tendsto (fun x => f x * ud x) (𝓝[>] 0) (𝓝 0) ∧
    Tendsto (fun x => f x * vd x) (𝓝[>] 0) (𝓝 (2*E)) := by
  have h := ((tendsto_const_nhds (x := E^2)).sub hf).sqrt
  rw [sub_zero, Real.sqrt_sq_eq_abs, abs_of_neg hE] at h
  have a := (tendsto_const_nhds (x := E)).add h
  have b := (tendsto_const_nhds (x := E)).sub h
  rw [add_neg_cancel] at a
  rw [sub_neg_eq_add, ← two_mul] at b
  exact ⟨a.congr (fun x => (hu x).symm), b.congr (fun x => (hv x).symm)⟩

theorem crossing {E C M : ℝ} {f ud vd uu uv vv : ℝ → ℝ}
    (hu : Tendsto (fun x => f x * ud x) (𝓝[>] 0) (𝓝 0))
    (hv : Tendsto (fun x => f x * vd x) (𝓝[>] 0) (𝓝 (2*E)))
    (ht : Tendsto vv (𝓝[>] 0) (𝓝 C))
    (hm : Tendsto uv (𝓝[>] 0) (𝓝 0))
    (hb : ∀ᶠ x in 𝓝[>] (0:ℝ), |uu x| ≤ M) :
    Tendsto (fun x => f x^2 * energy (uu x) (uv x) (vv x) (ud x) (vd x))
      (𝓝[>] 0) (𝓝 (4*E^2*C)) := by
  have h : Tendsto (fun x => uu x * (f x * ud x)^2) (𝓝[>] 0) (𝓝 0) := by
    apply (tendsto_zero_iff_abs_tendsto_zero _).mpr
    have h0 := (hu.pow 2).const_mul M
    norm_num at h0
    refine squeeze_zero' (Eventually.of_forall fun x => abs_nonneg _) ?_ h0
    filter_upwards [hb] with x hx
    simp only [Function.comp_apply, abs_mul, abs_of_nonneg (sq_nonneg (f x * ud x))]
    exact mul_le_mul_of_nonneg_right hx (sq_nonneg _)
  have H := (h.add (((hm.const_mul 2).mul hu).mul hv)).add (ht.mul (hv.pow 2))
  rw [show 4*E^2*C = (0 + 2*0*0*(2*E)) + C*(2*E)^2 by ring]
  apply H.congr
  intro t
  unfold energy
  ring

theorem clock {x : ℝ → ℝ} {e : ℝ} (hx : HasDerivAt x e 0) (hz : x 0 = 0) :
    Tendsto (fun t => x t / t) (𝓝[>] 0) (𝓝 e) := by
  simpa only [zero_add, hz, sub_zero, smul_eq_mul, div_eq_mul_inv, mul_comm]
    using hx.tendsto_slope_zero_right

theorem properTime {E c C : ℝ} {p : ℕ} {x f ρ : ℝ → ℝ}
    (he : E < 0) (hc : c ≠ 0)
    (hx : Tendsto (fun t => x t / t) (𝓝[>] 0) (𝓝 |E|))
    (hf : Tendsto (fun t => f t / x t^p) (𝓝[>] 0) (𝓝 (-c)))
    (hr : Tendsto (fun t => f t^2 * ρ t) (𝓝[>] 0) (𝓝 (4*E^2*C))) :
    Tendsto (fun t => t^(2*p)*ρ t) (𝓝[>] 0) (𝓝 (4*E^2*C/(c^2*|E|^(2*p)))) := by
  have hE := ne_of_lt he
  have g := hf.mul (hx.pow p)
  have gn : -c * |E|^p ≠ 0 := mul_ne_zero (neg_ne_zero.mpr hc) (pow_ne_zero _ (abs_ne_zero.mpr hE))
  have h := hr.div (g.pow 2) (pow_ne_zero 2 gn)
  rw [mul_pow, neg_sq, ← pow_mul, Nat.mul_comm p 2] at h
  apply h.congr'
  filter_upwards [g.eventually_ne gn] with t ht
  simp only [Pi.div_apply] at ht ⊢
  have hF := (div_ne_zero_iff.mp (mul_ne_zero_iff.mp ht).1).1
  have hx' := (div_ne_zero_iff.mp (mul_ne_zero_iff.mp ht).1).2
  rw [div_pow, Nat.mul_comm 2 p, pow_mul]
  field_simp

theorem powerJet (a x : ℝ) (m : ℕ) (hm : 0 < m) (hx : 0 < x) :
    HasDerivAt (phase a m) (-(m:ℝ)*phase a m x / x) x := by
  have h := (hasDerivAt_const x a).div ((hasDerivAt_id' x).pow m) (pow_ne_zero _ hx.ne')
  change HasDerivAt (phase a m) ((0*x^m - a*(m*x^(m-1)*1))/(x^m)^2) x at h
  convert h using 1
  unfold phase
  have e : x^m = x^(m-1)*x := by rw [← pow_succ, Nat.sub_add_cancel hm]
  rw [e]
  field_simp
  ring

theorem rootJet (x : ℝ) (hx : 0 < x) :
    HasDerivAt (fun t => √t) (√x/(2*x)) x := by
  have h := (hasDerivAt_id' x).sqrt hx.ne'
  have r : 0 < √x := Real.sqrt_pos.mpr hx
  convert h using 1
  field_simp
  nlinarith [Real.sq_sqrt hx.le]

theorem firstJet {a x : ℝ} {m : ℕ} (hm : 0 < m) (hx : 0 < x) {J J₁ : ℝ → ℝ}
    (hj : HasDerivAt J (J₁ (phase a m x)) (phase a m x)) :
    HasDerivAt (fun t => √t*J (phase a m t))
      (√x*(J (phase a m x)/2-m*phase a m x*J₁ (phase a m x))/x) x := by
  have h := (rootJet x hx).mul (hj.comp x (powerJet a x m hm hx))
  convert h using 1
  · rfl
  simp only [Function.comp_apply]
  ring

theorem secondJet {a x : ℝ} {m : ℕ} (hm : 0 < m) (hx : 0 < x)
    {J J₁ : ℝ → ℝ} {J₂ : ℝ}
    (hj : HasDerivAt J (J₁ (phase a m x)) (phase a m x))
    (hk : HasDerivAt J₁ J₂ (phase a m x)) :
    HasDerivAt (fun t => √t*(J (phase a m t)/2-m*phase a m t*J₁ (phase a m t))/t)
      (√x/x^2*((m:ℝ)^2*((phase a m x)^2*J₂+phase a m x*J₁ (phase a m x))
        - J (phase a m x)/4)) x := by
  have dz := powerJet a x m hm hx
  have h := ((rootJet x hx).mul (((hj.comp x dz).div_const 2).sub
    ((dz.const_mul (m:ℝ)).mul (hk.comp x dz)))).div (hasDerivAt_id' x) hx.ne'
  convert h using 1
  · rfl
  simp only [Function.comp_apply, Pi.mul_apply, Pi.sub_apply]
  field_simp
  ring

theorem bessel {x a m z J J₁ J₂ : ℝ} (hm : 0 < m) (_hx : 0 < x) (ha : z = a/x)
    (hj : z^2*J₂ + z*J₁ + (z^2-(1/(2*m))^2)*J = 0) :
    m^2*(z^2*J₂+z*J₁)-J/4 = -(m*a/x)^2*J := by
  rw [mul_div_assoc, ← ha]
  field_simp at hj
  linear_combination hj / 4

theorem reduced {x a z J J₁ J₂ : ℝ} {m : ℕ} (hm : 0 < m) (hx : 0 < x)
    (hz : z = phase a m x)
    (hj : z^2*J₂ + z*J₁ + (z^2-(1/(2*(m:ℝ)))^2)*J = 0) :
    √x/x^2*((m:ℝ)^2*(z^2*J₂+z*J₁)-J/4) =
      -(m*a)^2 / x^(2*(m+1)) * (√x*J) := by
  rw [bessel (x:=x^m) (by exact_mod_cast hm) (by positivity) hz hj]
  rw [Nat.mul_comm 2, pow_mul, pow_succ]
  ring

theorem cancel (c u y m : ℝ) (hc : 0 < c) (hu : 0 < u) (_hm : 0 < m) :
    √(16*u^2/c^2)/(m*y) = 2*u*(2/(m*c*y)) := by
  rw [show 16*u^2/c^2 = (4*u/c)^2 by ring, Real.sqrt_sq (by positivity)]
  ring

theorem focusTime {c u y m j : ℝ} (hc : 0 < c) (hu : 0 < u) (hm : 0 < m)
    (hj : √(16*u^2/c^2)/(m*y) = j) :
    2/(m*c*y) = j/(2*u) := by
  rw [← hj, cancel c u y m hc hu hm]
  field_simp

theorem infrared (b : ℝ) :
    ((1/b-b)/2 - (1/b+b)/2)^2 = b^2 := by ring

theorem positiveSum (a : ℕ → ℝ) (ha : ∀ n, 0 ≤ a n) (hs : Summable a)
    (h : 0 < a 0) :
    0 < ∑' n, a n := by exact h.trans_le (hs.le_tsum 0 fun n _ => ha n)

theorem penrose {R : ℝ → ℝ} (hd : Differentiable ℝ R) (h0 : 0 < R 0)
    {d : ℝ} (hd0 : 0 < d) (hp : ∀ t ≥ 0, 0 < R t) :
    ∃ t ∈ Ioo 0 (R 0/d), -d < deriv R t := by
  have ht : 0 < R 0 / d := div_pos h0 hd0
  obtain ⟨t, h, h'⟩ := exists_deriv_eq_slope R ht hd.continuous.continuousOn hd.differentiableOn
  refine ⟨t,h,?_⟩
  rw [h',sub_zero,lt_div_iff₀ ht,neg_mul,mul_div_cancel₀ _ hd0.ne']
  linarith [hp _ ht.le]

theorem turnCost {G d y I : ℝ} (hg : 0 < G) (hy : 0 ≤ y)
    (he : y + d = -4*π*G*I) :
    I ≤ -d/(4*π*G) := by
  rw [le_div_iff₀ (by positivity)]
  linarith

theorem trichotomy {A R : ℝ → ℝ} (h : Continuous A) (ha : A 0 < 0)
    (hd : Differentiable ℝ R) (hp : ∀ t ≥ 0, 0 < R t) :
    (∃ t, firstEnd A t ∧ ¬ turns R t) ∨ (∃ t, firstEnd A t ∧ turns R t) ∨
    ((∀ t ≥ 0, A t < 0) ∧ ∀ d > 0, ∃ t ∈ Ioo 0 (R 0/d), -d < deriv R t) := by
  by_cases hn : ∀ t ≥ 0, A t < 0
  · exact Or.inr (Or.inr ⟨hn, fun _ h' => penrose hd (hp 0 le_rfl) h' hp⟩)
  push Not at hn
  obtain ⟨b,hb,hb'⟩ := hn
  let S := Icc 0 b ∩ A ⁻¹' Ici 0
  have compact : IsCompact S := isCompact_Icc.inter_right (isClosed_Ici.preimage h)
  obtain ⟨t,ht,least⟩ := compact.exists_isLeast ⟨b,⟨hb,le_rfl⟩,hb'⟩
  have hpos : 0 < t := lt_of_le_of_ne ht.1.1 (by
    intro he
    have hn' : 0 ≤ A t := ht.2
    rw [← he] at hn'
    linarith)
  have init : ∀ x ∈ Ico 0 t, A x < 0 := by
    intro x hx
    by_contra! h'
    exact (not_le_of_gt hx.2) (least ⟨⟨hx.1,hx.2.le.trans ht.1.2⟩,h'⟩)
  have eq : A t = 0 := by
    have he : 0 ≤ A t := ht.2
    obtain ⟨x,hx,hx'⟩ := intermediate_value_Icc hpos.le h.continuousOn (show (0:ℝ) ∈ Icc (A 0) (A t) from ⟨ha.le,he⟩)
    rcases hx.2.eq_or_lt with e|lt
    · exact e ▸ hx'
    · exact False.elim ((init x ⟨hx.1,lt⟩).ne hx')
  have e : firstEnd A t := ⟨hpos,eq,init⟩
  by_cases ht' : turns R t
  · exact Or.inr (Or.inl ⟨t,e,ht'⟩)
  · exact Or.inl ⟨t,e,ht'⟩

theorem uniqueEnd {A : ℝ → ℝ} {a b : ℝ} (ha : firstEnd A a) (hb : firstEnd A b) :
    a = b := by
  rcases lt_trichotomy a b with h | h | h
  · exact False.elim ((hb.2.2 a ⟨ha.1.le,h⟩).ne ha.2.1)
  · exact h
  · exact False.elim ((ha.2.2 b ⟨hb.1.le,h⟩).ne hb.2.1)

theorem species {L A N ell : ℝ} (hl : 0 < L)
    (hgeom : A ≤ -1/L^2) (hbound : -N*ell^2/L^4 ≤ A) :
    L^2 ≤ N*ell^2 := by
  have h := hbound.trans hgeom
  field_simp at h
  linarith

theorem exactPolyakov {a p x : ℝ} (ha : 0 < a) (hx : 0 < x) :
    deriv (deriv (fun t : ℝ => a*t^(p/2))) x / (12*π*(a*x^(p/2))) =
    p*(p-2)/(48*π*x^2) := by
  have h : HasDerivAt (deriv (fun t : ℝ => a*t^(p/2)))
      (a*((p/2)*((p/2-1)*x^(p/2-1-1)))) x := by
    have d := Real.hasDerivAt_rpow_const (x:=x) (p:=p/2-1) (Or.inl hx.ne')
    apply ((d.const_mul (p/2)).const_mul a).congr_of_eventuallyEq
    filter_upwards [eventually_gt_nhds hx] with y hy
    exact ((Real.hasDerivAt_rpow_const (x:=y) (p:=p/2) (Or.inl hy.ne')).const_mul a).deriv
  rw [h.deriv]
  apply polyJet x _ _ p hx.ne' (by positivity)
  rw [Real.rpow_sub_one hx.ne', Real.rpow_sub_one hx.ne']
  field_simp
  ring

theorem rayEquation {a x : ℝ} {m : ℕ} (hm : 0 < m) (hx : 0 < x)
    {J J₁ : ℝ → ℝ} {J₂ : ℝ}
    (hj : ∀ t > 0, HasDerivAt J (J₁ (phase a m t)) (phase a m t))
    (hk : HasDerivAt J₁ J₂ (phase a m x))
    (hb : (phase a m x)^2*J₂ + phase a m x*J₁ (phase a m x) +
      ((phase a m x)^2-(1/(2*(m:ℝ)))^2)*J (phase a m x) = 0) :
    deriv (deriv (fun t => √t*J (phase a m t))) x =
      -(m*a)^2 / x^(2*(m+1)) * (√x*J (phase a m x)) := by
  have d := secondJet hm hx (hj x hx) hk
  rw [reduced hm hx rfl hb] at d
  apply HasDerivAt.deriv
  apply d.congr_of_eventuallyEq
  filter_upwards [eventually_gt_nhds hx] with t ht
  exact (firstJet hm ht (hj t ht)).deriv

theorem firstZero {J W : ℝ → ℝ} {u j : ℝ} (hu : 0 < u) (_hj : 0 < j)
    (hz : J j = 0) (hn : ∀ z ∈ Ioo 0 j, 0 < J z) (hw : ∀ v > 0, 0 < W v) :
    W (j/(2*u))*J (2*u*(j/(2*u))) = 0 ∧
    ∀ v ∈ Ioo 0 (j/(2*u)), 0 < W v*J (2*u*v) := by
  have hp : 0 < 2*u := by positivity
  rw [mul_div_cancel₀ _ hp.ne',hz,mul_zero]
  refine ⟨rfl,?_⟩
  intro v hv
  apply mul_pos (hw _ hv.1)
  apply hn
  rw [Set.mem_Ioo, mul_comm (2*u)]
  exact ⟨mul_pos hv.1 hp,(lt_div_iff₀ hp).mp hv.2⟩

theorem occupation {A B r q : ℝ → ℂ} {b : ℝ}
    (ha : Tendsto A (𝓝[>] 0) (𝓝 (↑((1/b+b)/2) : ℂ)))
    (hb : Tendsto B (𝓝[>] 0) (𝓝 (↑((1/b-b)/2) : ℂ)))
    (hr : Tendsto r (𝓝[>] 0) (𝓝 (-1)))
    (hq : Tendsto q (𝓝[>] 0) (𝓝 1)) :
    Tendsto (fun w => ‖q w*B w+r w*(starRingEnd ℂ) (A w)‖^2) (𝓝[>] 0) (𝓝 (b^2)) := by
  have h := ((hq.mul hb).add (hr.mul ha.conj)).norm.pow 2
  rw [one_mul, neg_one_mul, Complex.conj_ofReal, ← sub_eq_add_neg, ← Complex.ofReal_sub,
      Complex.norm_real,Real.norm_eq_abs,sq_abs,infrared] at h
  exact h

theorem growthForm (k α z h : ℝ) :
    (z-k*h)*(z-α*h)+(h-k*z)*(α*z-h) = (1-k*α)*(z^2-h^2) := by
  ring

theorem finiteFocus {R : ℝ → ℝ} (hd : Differentiable ℝ R)
    (hd' : Differentiable ℝ (deriv R)) (h0 : 0 < R 0)
    (hc : ∀ t ≥ 0, deriv (deriv R) t ≤ 0) (h : deriv R 0 < 0) :
    ∃ t ∈ Icc 0 (R 0/(-deriv R 0)), R t = 0 := by
  have ht := div_pos h0 (neg_pos.mpr h)
  obtain ⟨c,hc',e⟩ := exists_deriv_eq_slope R ht hd.continuous.continuousOn hd.differentiableOn
  obtain ⟨z,hz,g⟩ := exists_deriv_eq_slope (deriv R) hc'.1 hd'.continuous.continuousOn hd'.differentiableOn
  have hh := hc z hz.1.le
  rw [g,sub_zero,div_nonpos_iff] at hh
  have hs : deriv R c ≤ deriv R 0 := by rcases hh with a|a <;> linarith [hc'.1,a.1,a.2]
  rw [e,sub_zero,div_le_iff₀ ht] at hs
  have eq : deriv R 0 * (R 0 / -deriv R 0) = -R 0 := by field_simp [h.ne]
  exact intermediate_value_Icc' ht.le hd.continuous.continuousOn
    (show (0:ℝ) ∈ Icc (R (R 0/(-deriv R 0))) (R 0) from ⟨by linarith,h0.le⟩)

end Horizon
