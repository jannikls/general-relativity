module
public import Mathlib

@[expose] public section
open Real Set Filter Topology MeasureTheory
noncomputable section
namespace Seed

/- At a fixed ray, u denotes the rescaled wave r times the field, x the radius.
   The pointwise radial estimates are hypotheses on that wave or one of its jets. -/
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}

theorem rayIncrement (hk : 0 ≤ k)
    (hu : ∀ t ≥ 1, HasDerivAt u (du t) t) (hd : ∀ t ≥ 1, |du t| ≤ k/t^2)
    (hx : 1 ≤ x) (hxy : x ≤ y) : |u y-u x| ≤ k/x := by
  have hp : ∀ t : ℝ, 1 ≤ t → 0 < t := by intros; linarith
  have h₁ : AntitoneOn (fun t => u t + k*t⁻¹) (Ici 1) := by
    apply antitoneOn_of_hasDerivWithinAt_nonpos (convex_Ici _)
      (f' := fun t => du t + k*(-(t^2)⁻¹))
    · intro t ht
      exact ((hu t ht).fun_add ((hasDerivAt_inv (hp t ht).ne').const_mul k)).continuousAt.continuousWithinAt
    · intro t ht
      have ht' := interior_subset ht
      exact ((hu t ht').fun_add ((hasDerivAt_inv (hp t ht').ne').const_mul k)).hasDerivWithinAt
    · intro t ht
      have h := (abs_le.mp (hd t (interior_subset ht))).2
      rw [div_eq_mul_inv] at h
      linarith
  have h₂ : MonotoneOn (fun t => u t - k*t⁻¹) (Ici 1) := by
    apply monotoneOn_of_hasDerivWithinAt_nonneg (convex_Ici _)
      (f' := fun t => du t - k*(-(t^2)⁻¹))
    · intro t ht
      exact ((hu t ht).fun_sub ((hasDerivAt_inv (hp t ht).ne').const_mul k)).continuousAt.continuousWithinAt
    · intro t ht
      have ht' := interior_subset ht
      exact ((hu t ht').fun_sub ((hasDerivAt_inv (hp t ht').ne').const_mul k)).hasDerivWithinAt
    · intro t ht
      have h := (abs_le.mp (hd t (interior_subset ht))).1
      rw [div_eq_mul_inv] at h
      linarith
  have hy := hx.trans hxy
  have hn := mul_nonneg hk (inv_nonneg.mpr (hp y hy).le)
  rw [div_eq_mul_inv, abs_le]
  constructor
  · linarith [h₂ hx hy hxy]
  · linarith [h₁ hx hy hxy]

theorem radiationLimit (hk : 0 ≤ k)
    (hu : ∀ t ≥ 1, HasDerivAt u (du t) t) (hd : ∀ t ≥ 1, |du t| ≤ k/t^2) :
    ∃ A : ℝ, Tendsto u atTop (𝓝 A) ∧ ∀ t ≥ 1, |A-u t| ≤ k/t := by
  have hc : Cauchy (map u atTop) := by
    refine Metric.cauchy_iff.mpr ⟨inferInstance, ?_⟩
    intro ε hε
    have hl : Tendsto (fun t : ℝ => k/t) atTop (𝓝 0) := by
      simpa only [div_eq_mul_inv, mul_zero] using tendsto_inv_atTop_zero.const_mul k
    obtain ⟨r, hr, he⟩ := ((eventually_ge_atTop (1:ℝ)).and
      (hl.eventually (gt_mem_nhds (half_pos hε)))).exists
    refine ⟨u '' Ici r, mem_map'.mpr (mem_of_superset (Ici_mem_atTop r) (fun t ht => ⟨t, ht, rfl⟩)), ?_⟩
    rintro _ ⟨s, hs, rfl⟩ _ ⟨t, ht, rfl⟩
    rw [Real.dist_eq]
    have h₁ := rayIncrement hk hu hd hr (show r ≤ s from hs)
    have h₂ := rayIncrement hk hu hd hr (show r ≤ t from ht)
    exact lt_of_le_of_lt (abs_sub_le (u s) (u r) (u t))
      (by rw [abs_sub_comm (u r)]; linarith)
  obtain ⟨A,hA⟩ := CompleteSpace.complete hc
  change Tendsto u atTop (𝓝 A) at hA
  refine ⟨A,hA,fun t ht => ?_⟩
  apply le_of_tendsto (hA.sub_const (u t)).abs
  filter_upwards [eventually_ge_atTop t] with s hs
  exact rayIncrement hk hu hd ht hs

theorem radiationLipschitz (hk : 0 ≤ k) (hx : 1 ≤ x)
    (hu : ∀ t ≥ 1, HasDerivAt u (du t) t) (hv : ∀ t ≥ 1, HasDerivAt v (dv t) t)
    (hd : ∀ t ≥ 1, |du t-dv t| ≤ k/t^2)
    (ha : Tendsto u atTop (𝓝 a)) (hb : Tendsto v atTop (𝓝 b)) :
    |a-b| ≤ |u x-v x| + k/x := by
  obtain ⟨A,hA,h⟩ := radiationLimit hk (fun t ht => (hu t ht).fun_sub (hv t ht)) hd
  rw [tendsto_nhds_unique (ha.sub hb) hA]
  have h₁ := abs_sub_abs_le_abs_sub A (u x-v x)
  linarith [h x hx]

/- A' = d, A'' = e.  Improved leading stress and exact radial flat T00. -/
def flux (A d e : ℝ) : ℝ := d^2 - (2*d^2+2*A*e)/6
def flat (r A d e : ℝ) : ℝ :=
  ((-d/r)^2 + (d/r-A/r^2)^2)/2 -
    ((2*d^2+2*A*e)/r^2-4*A*d/r^3+2*A^2/r^4)/6

theorem improvement (A d e : ℝ) : flux A d e = (2*d^2-A*e)/3 := by
  unfold flux
  ring

theorem subtractFlat (r A d e : ℝ) (hr : 0 < r) :
    flat r A d e - flux A d e / r^2 = (-A*d/3+A^2/(6*r))/r^3 := by
  unfold flux flat
  field_simp
  ring

theorem flatDecay {r A d e C : ℝ} (hr : 1 ≤ r) (hA : |A| ≤ C) (hd : |d| ≤ C) :
    |flat r A d e - flux A d e / r^2| ≤ C^2/(2*r^3) := by
  have hp : 0 < r := by linarith
  have hC := (abs_nonneg A).trans hA
  have h₁ : |A*d| ≤ C^2 := by rw [abs_mul, sq]; exact mul_le_mul hA hd (abs_nonneg d) hC
  have h₂ : A^2 ≤ C^2 := by rw [← sq_abs A]; exact pow_le_pow_left₀ (abs_nonneg _) hA 2
  have h₃ : A^2/(6*r) ≤ C^2/6 := by
    rw [div_le_div_iff₀ (by positivity) (by norm_num : (0:ℝ) < 6)]
    nlinarith [mul_le_mul_of_nonneg_left hr (sq_nonneg C)]
  rw [subtractFlat r A d e hp,abs_div,abs_of_pos (by positivity : 0 < r^3),
    show C^2/(2*r^3) = C^2/2/r^3 by ring]
  apply div_le_div_of_nonneg_right _ (by positivity)
  apply (abs_add_le _ _).trans
  rw [abs_of_nonneg (by positivity : 0 ≤ A^2/(6*r)), abs_div, neg_mul, abs_neg,
    abs_of_pos (by norm_num : (0:ℝ) < 3)]
  linarith

/- The physical label Q and the initial label q satisfy q=f(Q), f'=j, f''=l. -/
theorem relabel (A d e j l : ℝ) :
    flux A (d*j) (e*j^2+d*l) - flux A d e * j^2 = -(2*A*d)*l/6 := by
  unfold flux
  ring

theorem relabelObstruction {A d e j l : ℝ} (hA : A ≠ 0) (hd : d ≠ 0) (hl : l ≠ 0) :
    flux A (d*j) (e*j^2+d*l) ≠ flux A d e * j^2 := by
  apply sub_ne_zero.mp
  rw [relabel]
  exact div_ne_zero (mul_ne_zero (neg_ne_zero.mpr
    (mul_ne_zero (mul_ne_zero (by norm_num) hA) hd)) hl) (by norm_num)

theorem delayDerivative {M r : ℝ} (hr : 2*M < r) :
    HasDerivAt (fun x => x+2*M*log (x-2*M)) (r/(r-2*M)) r := by
  have hn := sub_ne_zero.mpr hr.ne'
  refine ((hasDerivAt_id' r).fun_add ((((hasDerivAt_id' r).sub_const (2*M)).log hn).const_mul (2*M))).congr_deriv ?_
  field_simp
  ring

theorem inverseDelayJet {q : ℝ → ℝ} {M Q : ℝ} (hr : 0 < q Q)
    (h : HasDerivAt q (1-2*M/q Q) Q) :
    HasDerivAt (fun t => 1-2*M/q t) (2*M*(1-2*M/q Q)/(q Q)^2) Q := by
  refine (((hasDerivAt_const Q (2*M)).fun_div h hr.ne').const_sub 1).congr_deriv ?_
  ring

theorem delayIntegral {T : ℝ} (hT : 1 ≤ T) :
    (∫ t in (1:ℝ)..T, (1+log t)/t^2) = 2-(2+log T)/T := by
  have hp : ∀ x ∈ uIcc (1:ℝ) T, 0 < x := by
    rw [uIcc_of_le hT]
    exact fun x hx => lt_of_lt_of_le zero_lt_one hx.1
  have hd : ∀ x ∈ uIcc (1:ℝ) T, HasDerivAt (fun t => -(2+log t)/t) ((1+log x)/x^2) x := by
    intro x hx
    have hn := (hp x hx).ne'
    refine (((((hasDerivAt_id' x).log hn).const_add 2).neg).fun_div (hasDerivAt_id' x) hn).congr_deriv ?_
    simp only [Pi.neg_apply]
    field_simp
    ring
  have hc : ContinuousOn (fun t => (1+log t)/t^2) (uIcc (1:ℝ) T) := by
    intro x hx
    have h := hp x hx
    exact (ContinuousAt.div (continuousAt_const.add (Real.continuousAt_log h.ne'))
      (continuousAt_id.pow 2) (pow_ne_zero _ h.ne')).continuousWithinAt
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hd hc.intervalIntegrable, log_one]
  ring

theorem delayUniform {T : ℝ} (hT : 1 ≤ T) :
    (∫ t in (1:ℝ)..T, (1+log t)/t^2) ≤ 2 := by
  rw [delayIntegral hT]
  exact sub_le_self _ (div_nonneg (add_nonneg (by norm_num) (Real.log_nonneg hT)) (by linarith))

/- Einstein equations in retarded areal coordinates
   ds² = -g b ds² - 2 g ds dr + r² dω², G_ab = T_ab.
   h represents g along one coordinate line. -/
def mass (r g b : ℝ) : ℝ := r/2*(1-b/g)

theorem radialMass {h B : ℝ → ℝ} {r dg db Tsr : ℝ} (hr : 0 < r) (hg : 0 < h r)
    (dh : HasDerivAt h dg r) (dB : HasDerivAt B db r)
    (ein : (B r*dg/h r-db)/r+(h r-B r)/r^2 = Tsr) :
    HasDerivAt (fun t => mass t (h t) (B t)) (r^2/(2*h r)*Tsr) r := by
  refine (((hasDerivAt_id' r).div_const 2).fun_mul
    ((dB.fun_div dh hg.ne').const_sub 1)).congr_deriv ?_
  rw [← ein]
  field_simp
  ring

theorem nullMass {h B : ℝ → ℝ} {s r dg db Tss Tsr : ℝ} (hr : 0 < r) (hg : 0 < h s)
    (dh : HasDerivAt h dg s) (dB : HasDerivAt B db s)
    (ein : (db-B s*dg/h s)/r = Tss-B s*Tsr) :
    HasDerivAt (fun t => mass r (h t) (B t)) (-(r^2/(2*h s))*(Tss-B s*Tsr)) s := by
  refine (((dB.fun_div dh hg.ne').const_sub 1).const_mul (r/2)).congr_deriv ?_
  rw [← ein]
  field_simp

theorem scalarFlux (g B X Y Z V : ℝ) :
    (X + g*B*(Z/2+V)) - B*(Y + g*(Z/2+V)) = X - B*Y := by
  ring

theorem bondiLimit {g B X Y m : ℝ → ℝ} {d : ℝ}
    (hg : Tendsto g atTop (𝓝 1)) (hB : Tendsto B atTop (𝓝 1))
    (hX : Tendsto X atTop (𝓝 (d^2))) (hY : Tendsto Y atTop (𝓝 0))
    (hm : ∀ᶠ r in atTop, m r = -(X r - B r*Y r)/(2*g r)) :
    Tendsto m atTop (𝓝 (-(d^2)/2)) := by
  have h := (hX.sub (hB.mul hY)).neg.div (hg.const_mul 2) (by norm_num)
  apply Tendsto.congr' (EventuallyEq.symm hm)
  simpa only [Pi.div_def, mul_zero, sub_zero, mul_one] using h

theorem bondiBudget {m D : ℝ → ℝ}
    (hm : ∀ s ∈ uIcc a b, HasDerivAt m (-(D s)^2/2) s)
    (hd : ContinuousOn D (uIcc a b)) :
    (∫ s in a..b, (D s)^2) = 2*(m a - m b) := by
  have h : ∀ s ∈ uIcc a b, HasDerivAt (fun t => -2*m t) ((D s)^2) s := by
    intro s hs
    exact ((hm s hs).const_mul (-2)).congr_deriv (by ring)
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt h (hd.pow 2).intervalIntegrable]
  ring

theorem improvedBoundary {A D E m : ℝ → ℝ} {s : ℝ}
    (hA : HasDerivAt A (D s) s) (hD : HasDerivAt D (E s) s)
    (hm : HasDerivAt m (-(D s)^2/2) s) :
    HasDerivAt (fun t => m t + A t * D t / 6) (-(flux (A s) (D s) (E s))/2) s := by
  refine (hm.fun_add ((hA.fun_mul hD).div_const 6)).congr_deriv ?_
  unfold flux
  ring

/- Affine radial focusing and expansion of a flat homogeneous core. -/
theorem noAntiTrap {r w : ℝ → ℝ} (hab : a ≤ b) (init : v a ≤ 0)
    (hr : ∀ t ∈ Icc a b, 0 ≤ r t)
    (focus : ∀ t ∈ Icc a b, HasDerivAt v (-r t*(w t)^2/2) t) :
    v b ≤ 0 := by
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

theorem coreExpansion {F p : ℝ} (hp : 20 ≤ p) (hF : F = 1+4*p) :
    0.48 < √(p/F)*(1-1/(2*F)) := by
  have hf : 81 ≤ F := by linarith
  have hf' : 0 < F := by linarith
  have h₁ : (0.49:ℝ)^2 < p/F := by rw [lt_div_iff₀ hf']; linarith
  have h₂ : (0.49:ℝ) < √(p/F) := by
    nlinarith [Real.sq_sqrt (by positivity : 0 ≤ p/F), Real.sqrt_nonneg (p/F)]
  have h₃ : 1/(2*F) < 0.01 := by rw [div_lt_iff₀ (by positivity)]; linarith
  nlinarith

theorem coreSigns {H : ℝ} (h : 0.48 < H) :
    0 < H*3-1 ∧ 0 < H*3+1 ∧ 3/2 < (H^2*3^3)/2 := by
  constructor
  · linarith
  constructor
  · linarith
  · nlinarith

theorem protectedSigns {H R z : ℝ} (hz : z ≤ 1/100000000)
    (h : 1-z+(6/7-z)/(8*101^2) ≤ H*R) :
    1+1/100000 < H*R := by
  linarith

/- Orthonormal data and radial mass equation, independent of the foliation.
   h = Nr/r_l, d = derivative in unit outward spatial direction, p = N φ. -/
def energy (h p d V : ℝ) : ℝ := V+(p^2+d^2)/2-h*p*d

theorem squareCost (h p d V : ℝ) :
    energy h p d V = V+(p-h*d)^2/2+(1-h^2)*d^2/2 := by
  unfold energy
  ring

theorem cutoffCost {h p d V B : ℝ} (hh : |h| ≤ 1) (hp : |p| ≤ B)
    (hd : |d| ≤ B) (hV : V ≤ 3/4) :
    energy h p d V ≤ 3/4+2*B^2 := by
  have hb := (abs_nonneg d).trans hd
  have h₁ := pow_le_pow_left₀ (abs_nonneg p) hp 2
  have h₂ := pow_le_pow_left₀ (abs_nonneg d) hd 2
  rw [sq_abs] at h₁ h₂
  have h₃ : |h*p*d| ≤ 1*B*B := by
    rw [abs_mul, abs_mul]
    exact mul_le_mul (mul_le_mul hh hp (abs_nonneg _) zero_le_one) hd (abs_nonneg _) (by positivity)
  unfold energy
  linarith [(abs_le.mp h₃).1]

theorem cutoffRadius {L B : ℝ} (h : L^2*(3/4+2*B^2) = 3) :
    B^2*L^2 ≤ 3/2 := by
  linarith [sq_nonneg L]

theorem massUpper {m E : ℝ → ℝ} {R C : ℝ} (hR : 0 ≤ R) (center : m 0 = 0)
    (h : ∀ t ∈ Icc 0 R, HasDerivAt m (t^2*E t/2) t) (cap : ∀ t ∈ Icc 0 R, E t ≤ C) :
    m R ≤ C*R^3/6 := by
  let f : ℝ → ℝ := fun t => m t - C*t^3/6
  have hd : ∀ t ∈ Icc 0 R, HasDerivAt f (t^2*(E t-C)/2) t := by
    intro t ht
    refine ((h t ht).fun_sub ((((hasDerivAt_id' t).fun_pow 3).const_mul C).div_const 6)).congr_deriv ?_
    norm_num
    ring
  have ha : AntitoneOn f (Icc 0 R) := by
    apply antitoneOn_of_hasDerivWithinAt_nonpos (convex_Icc _ _)
      (f' := fun t => t^2*(E t-C)/2)
    · intro t ht
      exact (hd t ht).continuousAt.continuousWithinAt
    · intro t ht
      exact (hd t (interior_subset ht)).hasDerivWithinAt
    · intro t ht
      exact div_nonpos_of_nonpos_of_nonneg (mul_nonpos_of_nonneg_of_nonpos
        (sq_nonneg _) (sub_nonpos.mpr (cap t (interior_subset ht)))) (by norm_num)
  have he := ha (left_mem_Icc.mpr hR) (right_mem_Icc.mpr hR) hR
  simp [f,center] at he
  linarith

theorem firstMarginal {R C M : ℝ} (hr : 0 < R)
    (hm : M ≤ C*R^3/6) (h : R ≤ 2*M) : 3 ≤ C*R^2 := by
  apply le_of_mul_le_mul_left _ hr
  linarith

/- The redshift variable z = sqrt(1-2μ/r). -/
theorem redshiftEquation {z : ℝ → ℝ} {r dz V p d : ℝ}
    (hz : HasDerivAt z dz r)
    (hm : HasDerivAt (fun t => t/2*(1-(z t)^2)) (r^2/2*(V+p^2/2+(z r)^2*d^2/2)) r) :
    (z r)^2+r^2*V-1+r^2*(z r)^2*d^2/2 ≤ 2*r*(z r)*(-dz) := by
  have he := hm.unique (((hasDerivAt_id' r).div_const 2).fun_mul
    ((hz.fun_pow 2).const_sub 1))
  norm_num at he
  linarith [sq_nonneg (r*p)]

theorem redshiftDrop {r z dz V d : ℝ} (hr : 3/2 ≤ r) (hz : 0 < z) (hV : 147/256 ≤ V)
    (h : z^2+r^2*V-1+r^2*z^2*d^2/2 ≤ 2*r*z*(-dz)) :
    3*|d|/8 ≤ -dz := by
  have hp : 0 < r := by linarith
  have hv : 299/1024 ≤ r^2*V-1 := by
    have h₁ : 9/4 ≤ r^2 := by nlinarith
    linarith [mul_le_mul_of_nonneg_left hV (sq_nonneg r)]
  apply le_of_mul_le_mul_left _ (show 0 < 2*r*z by positivity)
  have hs := sq_nonneg (r*z*|d|-3/4)
  have hi : (r*z*|d|)^2 = r^2*z^2*d^2 := by rw [mul_pow,mul_pow,sq_abs]
  linarith only [sq_nonneg z, hv, h, hs, hi]

theorem plateauWidth : (8:ℝ)/3 < √(3/2)*log 10 := by
  have hs : (1.22:ℝ) < √(3/2) := by
    nlinarith [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 3/2), Real.sqrt_nonneg (3/2)]
  have he : log (3:ℝ) * 2 < log 10 := by
    have h := Real.log_lt_log (by norm_num : (0:ℝ) < 3*3) (by norm_num : (3:ℝ)*3 < 10)
    rw [Real.log_mul (by norm_num) (by norm_num)] at h
    linarith
  nlinarith [Real.log_three_gt_d9]

theorem plateauBarrier {z dz Φ d V p : ℝ → ℝ} (hab : a ≤ b) (ha : 3/2 ≤ a)
    (h₀ : z a ≤ 1) (h₁ : 0 ≤ z b)
    (cz : ContinuousOn z (Icc a b)) (cf : ContinuousOn Φ (Icc a b))
    (hz : ∀ t ∈ Ioo a b, 0 < z t) (hV : ∀ t ∈ Ioo a b, 147/256 ≤ V t)
    (hd : ∀ t ∈ Ioo a b, HasDerivAt Φ (d t) t)
    (he : ∀ t ∈ Ioo a b, HasDerivAt z (dz t) t)
    (hm : ∀ t ∈ Ioo a b, HasDerivAt (fun r => r/2*(1-(z r)^2))
      (t^2/2*(V t+(p t)^2/2+(z t)^2*(d t)^2/2)) t) :
    Φ a-Φ b < √(3/2)*log 10 := by
  have h : AntitoneOn (fun t => z t-3*Φ t/8) (Icc a b) := by
    apply antitoneOn_of_hasDerivWithinAt_nonpos (convex_Icc _ _)
      (f' := fun t => dz t-3*d t/8)
    · exact cz.sub ((continuousOn_const.mul cf).div_const _)
    · rw [interior_Icc]
      intro t ht
      exact ((he t ht).fun_sub (((hd t ht).const_mul 3).div_const 8)).hasDerivWithinAt
    · rw [interior_Icc]
      intro t ht
      have hh := redshiftDrop (ha.trans ht.1.le) (hz t ht) (hV t ht)
        (redshiftEquation (he t ht) (hm t ht))
      linarith [neg_le_abs (d t)]
  have he := h (left_mem_Icc.mpr hab) (right_mem_Icc.mpr hab) hab
  linarith [plateauWidth]

/- Exterior mass obstruction, in spherical symmetry. Only a
   gradient inequality is required. The endpoint mass cap may saturate. -/
def boundFn (a : ℝ) (m Φ : ℝ → ℝ) (r : ℝ) :=
    a^2*√(1 - m r) - a*Φ r - arctan √(r-1)

theorem exteriorPoint {u b v w : ℝ} (a : ℝ) (hu : 1 < u) (hb : b < 1)
    (hw : u*(u-b)*v^2/2 ≤ w) :
    a^2*(-w/(2*√(1-b))) - a*v - 1/(2*u*√(u-1)) ≤ 0 := by
  have hu' : 0 < u := by linarith
  have hf : 0 < √(1-b) := sqrt_pos.mpr (by linarith)
  have hg : 0 < √(u-1) := sqrt_pos.mpr (by linarith)
  have hs : 2*√(u-1)*√(1-b) ≤ u-b := by
    nlinarith only [Real.sq_sqrt (sub_nonneg.mpr hu.le), Real.sq_sqrt (sub_nonneg.mpr hb.le),
      sq_nonneg (√(u-1) - √(1-b))]
  have hn : u*√(u-1)*√(1-b)*v^2 ≤ w := by
    linarith only [hw, mul_le_mul_of_nonneg_left hs (show 0 ≤ u*v^2 by positivity)]
  have he : a^2*(-w/(2*√(1-b))) ≤ -a^2*u*√(u-1)*v^2/2 := by
    rw [← mul_div_assoc, div_le_div_iff₀ (by positivity) (by norm_num : (0:ℝ) < 2)]
    linarith only [mul_le_mul_of_nonneg_left hn (sq_nonneg a)]
  have hj : -a^2*u*√(u-1)*v^2/2 - a*v ≤ 1/(2*u*√(u-1)) := by
    rw [le_div_iff₀ (by positivity)]
    linarith only [sq_nonneg (a*u*√(u-1)*v+1)]
  linarith

structure Exterior (m Φ d D : ℝ → ℝ) : Prop where
  start : 0 ≤ m 1
  field : ∀ t ∈ Ici 1, HasDerivAt Φ (d t) t
  mass : ∀ t ∈ Ici 1, HasDerivAt m (D t) t
  cost : ∀ t ∈ Ici 1, t*(t-m t)*(d t)^2/2 ≤ D t
  decay : Tendsto Φ atTop (𝓝 0)

variable {m Φ d D : ℝ → ℝ}

theorem exteriorMono (a : ℝ) (s : Exterior m Φ d D)
    (small : ∀ r ∈ Ici 1, m r < 1) :
    AntitoneOn (boundFn a m Φ) (Ici 1) := by
  apply antitoneOn_of_hasDerivWithinAt_nonpos (convex_Ici _)
    (f' := fun r => a^2*(-D r/(2*√(1-m r))) -
        a*d r - 1/(2*r*√(r-1)))
  · intro r hr
    have h₁ := (s.mass r hr).continuousAt
    have h₂ := (s.field r hr).continuousAt
    exact (((continuousAt_const.mul (continuousAt_const.sub h₁).sqrt).sub
      (continuousAt_const.mul h₂)).sub (continuous_arctan.continuousAt.comp (continuousAt_id.sub continuousAt_const).sqrt)).continuousWithinAt
  · intro r hr
    rw [interior_Ici] at hr
    have hr1 : 1 < r := hr
    have hb : 1 - m r ≠ 0 := sub_ne_zero.mpr (small r hr1.le).ne'
    have h₁ := ((s.mass r hr1.le).const_sub 1).sqrt hb
    have h₂ := (((hasDerivAt_id' r).sub_const 1).sqrt (sub_ne_zero.mpr hr1.ne')).arctan
    have h₃ : HasDerivAt (fun u => arctan √(u-1)) (1/(2*r*√(r-1))) r := by
      refine h₂.congr_deriv ?_
      rw [Real.sq_sqrt (sub_nonneg.mpr hr1.le)]
      rw [show 1+(r-1) = r by ring]
      ring
    exact (((h₁.const_mul (a^2)).fun_sub
      ((s.field r hr1.le).const_mul a)).fun_sub h₃).hasDerivWithinAt
  · intro r hr
    rw [interior_Ici] at hr
    exact exteriorPoint a hr (small r (le_of_lt hr))
      (s.cost r (le_of_lt hr))

theorem exteriorQuadratic (a : ℝ) (s : Exterior m Φ d D)
    (small : ∀ r ∈ Ici 1, m r < 1) :
    a*Φ 1 ≤ a^2 + π/2 := by
  have hm := exteriorMono a s small
  have ht : Tendsto (fun r => (0:ℝ)-a*Φ r - π/2) atTop (𝓝 ((0:ℝ)-a*0-π/2)) :=
    (tendsto_const_nhds.sub (s.decay.const_mul a)).sub_const _
  have hb : (0:ℝ)-a*0-π/2 ≤ boundFn a m Φ 1 := by
    apply le_of_tendsto ht
    filter_upwards [Ici_mem_atTop (1:ℝ)] with r hr
    apply le_trans _ (hm (show (1:ℝ) ∈ Ici 1 from le_rfl) hr hr)
    unfold boundFn
    have hc := mul_nonneg (sq_nonneg a) (Real.sqrt_nonneg (1-m r))
    linarith only [arctan_lt_pi_div_two (√(r-1)),hc]
  have hs : √(1-m 1) ≤ 1 :=
    (Real.sqrt_le_sqrt (show 1-m 1 ≤ 1 by linarith [s.start])).trans_eq Real.sqrt_one
  simp [boundFn] at hb
  linarith only [hb,mul_le_mul_of_nonneg_left hs (sq_nonneg a)]

theorem exteriorBound (s : Exterior m Φ d D) (small : ∀ r ∈ Ici 1, m r < 1) :
    (Φ 1)^2 ≤ 2*π := by
  linarith [exteriorQuadratic (Φ 1/2) s small]

theorem exteriorLimit {R : ℝ} (hc : ContinuousAt Φ R)
    (bounds : ∀ r > R, ∃ m ψ d D, Exterior m ψ d D ∧ (∀ t ∈ Ici 1, m t < 1) ∧ ψ 1 = Φ r) :
    (Φ R)^2 ≤ 2*π := by
  apply le_of_tendsto ((hc.pow 2).continuousWithinAt (s := Ioi R))
  filter_upwards [self_mem_nhdsWithin] with r hr
  obtain ⟨m,ψ,d,D,s,hs,h⟩ := bounds r hr
  change (Φ r)^2 ≤ 2*π
  rw [← h]
  exact exteriorBound s hs

theorem plateauHeight : √(2*π) < √(3/2)*(log 80-π/2) := by
  have hp := Real.pi_lt_d2
  have hs : (1.22:ℝ) < √(3/2) := by
    nlinarith [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 3/2), Real.sqrt_nonneg (3/2)]
  have he : log (2:ℝ) * 6 < log 80 := by
    have h := Real.log_lt_log (by norm_num : (0:ℝ) < 2^6) (by norm_num : (2:ℝ)^6 < 80)
    rw [Real.log_pow] at h
    norm_num at h
    linarith
  have h₁ : √(2*π) < 2.6 := by nlinarith [Real.sq_sqrt (by positivity : 0 ≤ 2*π)]
  nlinarith [Real.log_two_gt_d9]

theorem strictMass {R M : ℝ} (hc : ContinuousAt Φ R)
    (bounds : M ≤ R/2 → ∀ r > R, ∃ m ψ d D, Exterior m ψ d D ∧
      (∀ t ∈ Ici 1, m t < 1) ∧ ψ 1 = Φ r)
    (h : √(3/2)*(log 80-π/2) ≤ Φ R) : R/2 < M := by
  by_contra! h₁
  have h₂ := exteriorLimit hc (bounds h₁)
  have h₃ := plateauHeight.trans_le h
  nlinarith [Real.sq_sqrt (by positivity : 0 ≤ 2*π), Real.sqrt_nonneg (2*π)]

/- y = r/L, d normalized radial derivative of φ(L y), s = dr/dℓ. -/
theorem cutoffSlope {L B s p q y : ℝ} (hy : y ∈ Ioo (0:ℝ) 1) (hs : 1-y^2 ≤ s^2)
    (hp : |p| ≤ B) (hd : s*q = L*p) (hL : L^2*(3/4+2*B^2) = 3) :
    -q ≤ √(3/2)*(1/√(1-y^2)) := by
  have hh : 0 < 1-y^2 := by nlinarith [hy.1,hy.2]
  have h₁ := pow_le_pow_left₀ (abs_nonneg p) hp 2
  rw [sq_abs] at h₁
  have h₂ : (1-y^2)*q^2 ≤ 3/2 := by
    have hc := congrArg (fun z : ℝ => z^2) hd
    simp only [mul_pow] at hc
    linarith only [hc, mul_le_mul_of_nonneg_right hs (sq_nonneg q),
      mul_le_mul_of_nonneg_left h₁ (sq_nonneg L), cutoffRadius hL]
  rw [← mul_div_assoc, mul_one, le_div_iff₀ (by positivity)]
  have he : (-q*√(1-y^2))^2 ≤ (√(3/2))^2 := by
    rw [mul_pow, neg_sq, Real.sq_sqrt hh.le, Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 3/2)]
    linarith
  nlinarith [Real.sqrt_nonneg (3/2)]

theorem cutoffLoss (hc : ContinuousOn Φ (Icc 0 1))
    (hd : ∀ t ∈ Ioo 0 1, HasDerivAt Φ (d t) t)
    (hs : ∀ t ∈ Ioo 0 1, -d t ≤ √(3/2)*(1/√(1-t^2))) :
    Φ 0-Φ 1 ≤ √(3/2)*(π/2) := by
  have h : MonotoneOn (fun t => Φ t + √(3/2)*arcsin t) (Icc 0 1) := by
    apply monotoneOn_of_hasDerivWithinAt_nonneg (convex_Icc _ _)
      (f' := fun t => d t + √(3/2)*(1/√(1-t^2)))
    · exact hc.add (continuousOn_const.mul continuous_arcsin.continuousOn)
    · rw [interior_Icc]
      intro t ht
      have ha := Real.hasDerivAt_arcsin (by linarith [ht.1] : t ≠ -1) ht.2.ne
      exact ((hd t ht).fun_add (ha.const_mul _)).hasDerivWithinAt
    · rw [interior_Icc]
      intro t ht
      linarith [hs t ht]
  have he := h (left_mem_Icc.mpr zero_le_one) (right_mem_Icc.mpr zero_le_one) zero_le_one
  simp only [arcsin_zero, arcsin_one] at he
  linarith

def smallExterior (Φ : ℝ → ℝ) (M a : ℝ) : Prop :=
  M ≤ a/2 → ∀ r > a, ∃ m ψ d D, Exterior m ψ d D ∧ (∀ t ∈ Ici 1, m t < 1) ∧ ψ 1 = Φ r

theorem plateauMass {R L M : ℝ} (hR : √(3/2)*log 80 ≤ Φ R)
    (h₀ : √(3/2)*log 80 ≤ Φ 0) (loss : Φ 0-Φ L ≤ √(3/2)*(π/2))
    (cR : ContinuousAt Φ R) (cL : ContinuousAt Φ L)
    (eR : smallExterior Φ M R) (eL : smallExterior Φ M L) :
    max R L / 2 < M := by
  have hr := strictMass cR eR (by linarith [show 0 ≤ √(3/2)*(π/2) by positivity])
  have hl := strictMass cL eL (by linarith)
  rw [div_lt_iff₀ (by norm_num : (0:ℝ) < 2), max_lt_iff]
  constructor <;> linarith

/- The massless scalar form of the Einstein rows in GEOMETRY, equations 4–5. -/
theorem radialScalar {h B : ℝ → ℝ} {r dg db X : ℝ} (hr : 0 < r) (hg : 0 < h r)
    (dh : HasDerivAt h dg r) (dB : HasDerivAt B db r)
    (rr : dg = h r*X^2/(2*r)) (ang : B r + r*db = h r) :
    HasDerivAt (fun t => mass t (h t) (B t)) (B r/h r*X^2/4) r := by
  refine (((hasDerivAt_id' r).div_const 2).fun_mul
    ((dB.fun_div dh hg.ne').const_sub 1)).congr_deriv ?_
  rw [rr]
  rw [← ang] at hg ⊢
  field_simp
  ring

theorem incomingMass {r g B w z ms mr : ℝ}
    (hs : ms = -(r^2/(2*g))*w*(w-B*z)) (hr : mr = B/g*(r*z)^2/4) :
    ms-B/2*mr = -(r^2/(2*g))*(w-B/2*z)^2 := by
  rw [hs,hr]
  ring

theorem incomingSign {r g B w z ms mr : ℝ} (hg : 0 < g)
    (hs : ms = -(r^2/(2*g))*w*(w-B*z)) (hr : mr = B/g*(r*z)^2/4) :
    ms-B/2*mr ≤ 0 := by
  rw [incomingMass hs hr]
  exact mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr (by positivity)) (sq_nonneg _)

theorem requiredNegativeFlux {Y T : ℝ → ℝ} (hab : a ≤ b) (init : v a ≤ 0)
    (fin : 0 < v b) (hY : ∀ t ∈ Icc a b, 0 ≤ Y t)
    (cy : ContinuousOn Y (uIcc a b)) (ct : ContinuousOn T (uIcc a b))
    (focus : ∀ t ∈ uIcc a b, HasDerivAt v (-(Y t + T t)/2) t) :
    (∫ t in a..b, T t) < 0 := by
  have h : ∀ t ∈ uIcc a b, HasDerivAt (fun s => -2*v s) (Y t + T t) t := by
    intro t ht
    exact ((focus t ht).const_mul (-2)).congr_deriv (by ring)
  have he := intervalIntegral.integral_eq_sub_of_hasDerivAt h (cy.add ct).intervalIntegrable
  rw [intervalIntegral.integral_add cy.intervalIntegrable ct.intervalIntegrable] at he
  linarith [intervalIntegral.integral_nonneg (μ := volume) hab hY]

/- A persistent component bounded from below by c/t contradicts any terminal-time bound. -/
theorem survivingTail {f : ℝ → ℝ} {c : ℝ} (hc : 0 < c)
    (hf : ContinuousOn f (Ici 1)) (h : ∀ t ≥ 1, c/t ≤ f t) :
    Tendsto (fun T => ∫ t in (1:ℝ)..T, f t) atTop atTop := by
  apply tendsto_atTop_mono' _ _ (Real.tendsto_log_atTop.const_mul_atTop hc)
  filter_upwards [eventually_ge_atTop (1:ℝ)] with T hT
  have ht : uIcc (1:ℝ) T ⊆ Ici 1 := by rw [uIcc_of_le hT]; exact Icc_subset_Ici_self
  have hd : ∀ t ∈ uIcc (1:ℝ) T, HasDerivAt (fun z => c*log z) (c/t) t := by
    intro t h₁
    have hp : 0 < t := zero_lt_one.trans_le (ht h₁)
    exact (((hasDerivAt_id' t).log hp.ne').const_mul c).congr_deriv (by ring)
  have hg : ContinuousOn (fun t => c/t) (uIcc (1:ℝ) T) := by
    intro t h₁
    exact (continuousAt_const.div continuousAt_id
      (zero_lt_one.trans_le (ht h₁)).ne').continuousWithinAt
  have he := intervalIntegral.integral_mono_on (μ := volume) hT hg.intervalIntegrable
    (hf.mono ht).intervalIntegrable (fun t ht => h t ht.1)
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hd hg.intervalIntegrable, log_one, mul_zero,
      sub_zero] at he
  exact he

theorem opticalChain {q j A D : ℝ → ℝ} {Q e l : ℝ}
    (hq : HasDerivAt q (j Q) Q) (hj : HasDerivAt j l Q)
    (hA : HasDerivAt A (D (q Q)) (q Q)) (hD : HasDerivAt D e (q Q)) :
    HasDerivAt (fun z => A (q z)) (D (q Q)*j Q) Q ∧
    HasDerivAt (fun z => D (q z)*j z) (e*(j Q)^2+D (q Q)*l) Q := by
  exact ⟨hA.comp Q hq, ((hD.comp Q hq).fun_mul hj).congr_deriv
    (by simp only [Function.comp_apply]; ring)⟩

end Seed
