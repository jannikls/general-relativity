import Mathlib

set_option autoImplicit false
set_option maxHeartbeats 800000
noncomputable section
open Set Filter Topology MeasureTheory Asymptotics
namespace Horizon

-- Taylor coefficients of r times the field.  The characteristic reduction
-- and estimates for the lower-triangular source are analytic inputs.
theorem conserved {J : ℕ → ℝ → ℝ} {p : ℕ}
    (transport : ∀ i, 0 < i → i < p → ∀ v, HasDerivAt (J i) 0 v)
    {k : ℕ} (hk : 0 < k) (hkp : k < p) (v w : ℝ) :
    J k v = J k w := by
  exact is_const_of_deriv_eq_zero (fun t => (transport k hk hkp t).differentiableAt)
    (fun t => (transport k hk hkp t).deriv) v w

theorem resonance {c R L n d low : ℝ} (h : 2*d = (L/R^2 - c*n*(n+1)) + low)
    (hR : R ≠ 0) : 2*d = low ↔ L = R^2*c*n*(n+1) := by
  rw [h, add_eq_right, sub_eq_zero, div_eq_iff (pow_ne_zero 2 hR)]
  ring_nf

theorem rn_charge {l R P : ℝ} {a b : ℝ → ℝ} {a' b' v : ℝ}
    (da : HasDerivAt a a' v) (db : HasDerivAt b b' v)
    (e : 2*(R*b' + l*a') + l*(l+1)*P - l*(l+1)*P = 0) :
    HasDerivAt (fun x => R*b x + l*a x) 0 v := by
  have h := (db.const_mul R).add (da.const_mul l)
  rw [show R*b' + l*a' = 0 by linarith] at h
  exact h

-- A polynomial-denominator version of the mean value argument.
theorem integrate_power {F d : ℝ → ℝ} {n : ℕ} {L : ℝ}
    (hd : ∀ x, 0 < x → HasDerivAt F (d x) x)
    (hl : Tendsto (fun x => d x / x^n) atTop (𝓝 L)) :
    Tendsto (fun x => F x / x^(n+1)) atTop (𝓝 (L/(n+1 : ℝ))) := by
  rw [Metric.tendsto_nhds]
  intro ε he
  have hn : (0:ℝ) < n+1 := by positivity
  obtain ⟨A,hA⟩ := eventually_atTop.1
    ((Metric.tendsto_nhds.1 hl (ε/2*(n+1)) (by positivity)).and (eventually_gt_atTop 0))
  have ha := (hA A le_rfl).2
  let C := F A - L/(n+1)*A^(n+1)
  have hc : Tendsto (fun x : ℝ => C / x^(n+1)) atTop (𝓝 0) :=
    tendsto_const_nhds.div_atTop (tendsto_pow_atTop (by omega))
  filter_upwards [eventually_gt_atTop A, Metric.tendsto_nhds.1 hc (ε/2) (by positivity)] with x hx hC
  have hx0 := ha.trans hx
  obtain ⟨t,ht,eq⟩ := exists_ratio_hasDerivAt_eq_ratio_slope F d hx
    (fun y hy => (hd y (ha.trans_le hy.1)).continuousAt.continuousWithinAt)
    (fun y hy => hd y (ha.trans hy.1)) (fun y => y^(n+1))
    (fun y => (n+1:ℝ)*y^n) (by fun_prop)
    (fun y _ => by simpa using hasDerivAt_pow (n+1) y)
  have ht0 := ha.trans ht.1
  have hpow : A^(n+1) ≤ x^(n+1) := by gcongr
  have hbd := (hA t ht.1.le).1
  rw [Real.dist_eq] at hbd ⊢
  rw [Real.dist_eq, sub_zero] at hC
  have iden : F x / x^(n+1) - L/(n+1) =
      (d t / t^n - L) / (n+1) * ((x^(n+1)-A^(n+1))/x^(n+1)) + C/x^(n+1) := by
    dsimp [C]
    field_simp
    linarith
  rw [iden]
  apply lt_of_le_of_lt (abs_add_le _ _)
  rw [abs_mul, abs_div, abs_of_pos hn, abs_of_nonneg
    (show 0 ≤ (x^(n+1)-A^(n+1))/x^(n+1) from div_nonneg (by linarith) (by positivity))]
  have frac : (x^(n+1)-A^(n+1))/x^(n+1) ≤ 1 := by
    rw [div_le_iff₀ (by positivity)]
    linarith [show 0 < A^(n+1) by positivity]
  have h := mul_le_of_le_one_right (div_nonneg (abs_nonneg _) hn.le) frac
    (a := |d t / t^n - L| / (n+1))
  linarith [(div_lt_iff₀ hn).2 hbd]

def idx (p m : ℕ) := 1 + m*(p-1)
def link (p m : ℕ) (c : ℝ) := -c * (idx p m : ℝ) / 2

def lead (p : ℕ) (c H : ℝ) : ℕ → ℝ
  | 0 => H
  | m+1 => link p m c * lead p c H m / (m+1 : ℝ)

theorem staircase {p m : ℕ} (hp : 2 ≤ p) : (idx p m - 1) / (p-1) = m := by
  simp [idx, Nat.mul_div_cancel _ (show 0 < p-1 by omega)]

theorem leading_nonzero {p : ℕ} {c H : ℝ} (hc : c ≠ 0) (hh : H ≠ 0) (m : ℕ) :
    lead p c H m ≠ 0 := by
  induction m with
  | zero => exact hh
  | succ m ih =>
    have hv (i : ℕ) : (idx p i : ℝ) ≠ 0 := by unfold idx; positivity
    rw [lead, link]
    exact div_ne_zero (mul_ne_zero (div_ne_zero (mul_ne_zero
      (neg_ne_zero.mpr hc) (hv _)) (by norm_num)) ih) (by positivity)

theorem tower {p : ℕ} {c H : ℝ} {J E : ℕ → ℝ → ℝ}
    (h0 : ∀ x, J 1 x = H)
    (hd : ∀ m x, 0 < x → HasDerivAt (J (idx p (m+1)))
      (link p m c * J (idx p m) x + E m x) x)
    (he : ∀ m, Tendsto (fun x => E m x / x^m) atTop (𝓝 0)) (m : ℕ) :
    Tendsto (fun x => J (idx p m) x / x^m) atTop (𝓝 (lead p c H m)) := by
  induction m with
  | zero => simp [idx, lead, h0]
  | succ m ih =>
    rw [lead]
    apply integrate_power (hd m)
    simpa only [add_div, mul_div_assoc, add_zero] using
      (ih.const_mul (link p m c)).add (he m)

theorem first_slope {J : ℕ → ℝ → ℝ} {U : ℝ → ℝ} {c H R : ℝ} {p : ℕ}
    (hd : ∀ v, 0 < v → HasDerivAt (J p) (-c / 2 * (H - U v / R)) v)
    (ht : Tendsto U atTop (𝓝 0)) :
    Tendsto (fun v => J p v / v) atTop (𝓝 (-c / 2 * H)) := by
  have h := ((tendsto_const_nhds (x := H)).sub (ht.div_const R)).const_mul (-c/2)
  simp only [zero_div, sub_zero] at h
  have h' := integrate_power (n := 0) hd (by simpa using h :
    Tendsto (fun v => (-c/2*(H-U v/R))/v^0) atTop (𝓝 (-c/2*H)))
  simpa using h'

theorem tail_primitive {q v : ℝ} (hv : 0 < v) (hq : q ≠ 1) :
    HasDerivAt (fun t : ℝ => t^(1-q) / (1-q)) (v^(-q)) v := by
  have h := ((hasDerivAt_id' v).rpow_const (p := 1-q) (Or.inl hv.ne')).div_const (1-q)
  convert h using 1
  rw [show 1-q-1 = -q by ring]
  have : 1-q ≠ 0 := sub_ne_zero.mpr hq.symm
  field_simp

theorem tail_log {v : ℝ} (hv : 0 < v) :
    HasDerivAt Real.log (v^(-(1:ℝ))) v := by
  rw [Real.rpow_neg_one]
  exact Real.hasDerivAt_log hv.ne'

theorem crossing {R F i o d : ℝ} (hR : R ≠ 0) (hF : F ≠ 0)
    (h : (F-2*d/R)*F = (F-2*i/R)*(F-2*o/R)) :
    d = i + o - 2*i*o/(R*F) := by
  field_simp at h ⊢
  linarith

theorem jump {F b j m t : ℝ} (h : F*t = (F-2*b*j)*m) (hf : F ≠ 0) :
    t - m = -2*b*m/F*j := by
  field_simp
  linarith

theorem unfolding {x y D B z : ℝ} (p : ℕ)
    (hy : y = B*x^p-D) (hz : z = -(p:ℝ)*B*x^(p-1)*y) (hne : y ≠ 0) :
    (z + D)/y + (p:ℝ)*B*x^(p-1) = (B*x^p-y)/y := by
  field_simp
  rw [hz]
  linarith

theorem marginal {p C D B : ℝ} (hp : 1 < p) (hc : 0 < C) (hd : 0 < D)
    (balance : B = C/(p-1)+D) :
    p*B/C - p/(p-1) = p*D/C ∧ 0 < p*D/C := by
  have h : 0 < p - 1 := by linarith
  have h' : 0 < p := by linarith
  constructor
  · rw [balance]
    field_simp
    ring
  · positivity

def rate (p q : ℝ) := if q < p/(p-1) then -q*(p-1)/p else p/(p-1)-q-1

theorem threshold {p q : ℝ} (hp : 1 < p) {A : ℝ → ℝ}
    (hm : StronglyMeasurableAtFilter A atTop volume)
    (hg : StronglyMeasurableAtFilter (fun x : ℝ => x^(rate p q)) atTop volume)
    (growth : A =Θ[atTop] (fun x : ℝ => x^(rate p q))) :
    IntegrableAtFilter A atTop volume ↔ p/(p-1) < q := by
  have h : IntegrableAtFilter A atTop volume ↔
      IntegrableAtFilter (fun x : ℝ => x^(rate p q)) atTop volume :=
    ⟨growth.2.integrableAtFilter hg, growth.1.integrableAtFilter hm⟩
  rw [h, integrableAtFilter_rpow_atTop_iff, rate]
  split_ifs with hq
  · have hpos : 0 < p := by linarith
    have hb := (lt_div_iff₀ (show 0 < p-1 by linarith)).1 hq
    rw [div_lt_iff₀ hpos]
    constructor <;> intro <;> nlinarith
  · constructor <;> intro <;> linarith

def speed (p q : ℝ) := if q < p/(p-1) then -q/p-1 else -p/(p-1)

theorem speed_threshold {p q : ℝ} (hp : 1 < p) {A y I : ℝ → ℝ}
    (hm : StronglyMeasurableAtFilter A atTop volume)
    (hg : StronglyMeasurableAtFilter (fun x : ℝ => x^(rate p q)) atTop volume)
    (tail : I =Θ[atTop] (fun v => v^(-q-1)))
    (moving : y =Θ[atTop] (fun v => v^(speed p q)))
    (transport : A =ᶠ[atTop] (fun v => I v / y v)) :
    IntegrableAtFilter A atTop volume ↔ p/(p-1) < q := by
  apply threshold hp hm hg
  have eq : (fun v : ℝ => v^(-q-1)/v^(speed p q)) =ᶠ[atTop]
      (fun v => v^(rate p q)) := by
    filter_upwards [eventually_gt_atTop 0] with v hv
    rw [← Real.rpow_sub hv]
    congr 1
    unfold speed rate
    split_ifs
    · have h : p ≠ 0 := by linarith
      field_simp
      ring
    · ring
  exact transport.isTheta.trans ((tail.div moving).trans eq.isTheta)

theorem jump_limit {p q : ℝ} (hp : 1 < p) {A y I j : ℝ → ℝ}
    (hm : StronglyMeasurableAtFilter A atTop volume)
    (hg : StronglyMeasurableAtFilter (fun x : ℝ => x^(rate p q)) atTop volume)
    (tail : I =Θ[atTop] (fun v => v^(-q-1)))
    (moving : y =Θ[atTop] (fun v => v^(speed p q)))
    (transport : A =ᶠ[atTop] (fun v => I v / y v))
    (ode : ∀ᶠ v in atTop, 0 < j v ∧ 0 ≤ A v ∧ HasDerivAt j (A v * j v) v) :
    (∃ K : ℝ, 0 < K ∧ Tendsto j atTop (𝓝 K)) ↔ p/(p-1) < q := by
  rw [← speed_threshold hp hm hg tail moving transport]
  obtain ⟨a,ha⟩ := eventually_atTop.1 ode
  have derivlog (v : ℝ) (hv : a ≤ v) :
      HasDerivAt (fun x => Real.log (j x)) (A v) v := by
    obtain ⟨hj,_,hd⟩ := ha v hv
    have H := hd.log hj.ne'
    rwa [mul_div_cancel_right₀ _ hj.ne'] at H
  constructor
  · rintro ⟨K,hK,hl⟩
    exact ⟨Ioi a, Ioi_mem_atTop _, integrableOn_Ioi_deriv_of_nonneg' (a := a)
      (fun x hx => derivlog x hx) (fun x hx => (ha x hx.out.le).2.1) (hl.log hK.ne')⟩
  · intro h
    obtain ⟨b,hb⟩ := integrableAtFilter_atTop_iff.1 h
    have hi : IntegrableOn A (Ioi (max a b)) :=
      hb.mono_set (fun _ hx => (le_max_right _ _).trans hx.out.le)
    have hl := tendsto_limUnder_of_hasDerivAt_of_integrableOn_Ioi
      (fun v hv => derivlog v ((le_max_left _ _).trans hv.out.le)) hi
    refine ⟨_, Real.exp_pos _, hl.rexp.congr' ?_⟩
    filter_upwards [ode] with v hv
    exact Real.exp_log hv.1

theorem moving_root {y z u dy dz B : ℝ} (p : ℕ) (hy : y ≠ 0)
    (ext : dy = -B*y^p - u) (int : dz = -B*y^p - z/y*u) :
    (dz*y-z*dy)/y^2 = (B*y^p/y)*(z/y-1) := by
  rw [ext, int]
  field_simp
  ring

theorem critical_ray {v C B D β : ℝ} {p : ℕ} (hv : 0 < v)
    (power : β * p = β+1) (balance : B*C^p = β*C+D) :
    HasDerivAt (fun t : ℝ => C*t^(-β))
      (-B*(C*v^(-β))^p + D*v^(-β-1)) v := by
  have h := ((hasDerivAt_id' v).rpow_const (p := -β) (Or.inl hv.ne')).const_mul C
  convert h using 1
  rw [mul_pow, ← Real.rpow_mul_natCast hv.le, show -β * (p:ℝ) = -β-1 by linarith]
  linear_combination -v^(-β-1)*balance

theorem critical_solution {v K α : ℝ} (hv : 0 < v) :
    HasDerivAt (fun t : ℝ => K*t^α) (α/v*(K*v^α)) v := by
  have h := ((hasDerivAt_id' v).rpow_const (p := α) (Or.inl hv.ne')).const_mul K
  convert h using 1
  rw [Real.rpow_sub_one hv.ne']
  field_simp

theorem simple_rate {v κ q : ℝ} (hv : 0 < v) :
    HasDerivAt (fun t : ℝ => Real.exp (κ*t) * t^(-q-1))
      ((κ-(q+1)/v)*(Real.exp (κ*v)*v^(-q-1))) v := by
  have h := (((hasDerivAt_id' v).const_mul κ).exp).mul
    ((hasDerivAt_id' v).rpow_const (p := -q-1) (Or.inl hv.ne'))
  convert h using 1
  rw [show v^(-q-1-1) = v^(-q-1)/v by exact Real.rpow_sub_one hv.ne' _]
  field_simp
  ring

theorem quantum_gap {A B n s ρ : ℝ} (hb : 0 < B) (hn : 0 < n)
    (hr : A ≤ s*B) (hg : Real.sqrt (n+1)*s < Real.sqrt n*ρ) :
    0 < Real.sqrt n*ρ*B - Real.sqrt (n+1)*A := by
  have hs : 0 < Real.sqrt (n+1) := by positivity
  linarith [mul_lt_mul_of_pos_right hg hb, mul_le_mul_of_nonneg_left hr hs.le]

theorem ward {r f fp S Sp D Dp P : ℝ} (hr : r ≠ 0) (hf : f ≠ 0)
    (radial : Sp/f - S*fp/f^2 - 2*Dp + fp/(2*f)*(2*S/f) + 2/r*(S/f-2*D-P) = 0) :
    2*r*S + r^2*Sp = r^2*f*(2*Dp+(4*D+2*P)/r) := by
  field_simp at radial ⊢
  apply mul_left_cancel₀ hf
  linear_combination radial

theorem affine_limit {T F : ℝ → ℝ} {C c : ℝ} {p : ℕ} (hc : c ≠ 0)
    (hT : Tendsto T (𝓝[>] 0) (𝓝 C))
    (hF : Tendsto (fun x => F x / x^p) (𝓝[>] 0) (𝓝 c)) :
    Tendsto (fun x => x^(2*p)*(4*T x/F x^2)) (𝓝[>] 0) (𝓝 (4*C/c^2)) := by
  have hl := (hT.const_mul 4).div (hF.pow 2) (pow_ne_zero 2 hc)
  apply hl.congr'
  filter_upwards with x
  simp only [Pi.div_apply]
  rw [div_pow, div_div_eq_mul_div, mul_comm 2 p, pow_mul]
  ring

end Horizon
