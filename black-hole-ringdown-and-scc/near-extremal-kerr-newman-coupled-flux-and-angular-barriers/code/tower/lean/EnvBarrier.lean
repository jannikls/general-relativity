import Mathlib
/-! Coupled Kerr-Newman barrier: exact channel factorisation, tunnelling inequality, l-tails, and what the cone theorem needs.  M=1. -/
namespace EnvBarrier
open Real

/-! ### A. Exact factorisation of the a=0 coupling for arbitrary K(r);  s^2 = 9+4Q^2 l^2, q = Q^2/r -/
theorem eig_plus (Q l s : ℝ) (hs : s^2 = 9 + 4*Q^2*l^2) :
    6*(4*l*Q^2) + 4*l*Q^2*(3+s) = (9+s)*(4*l*Q^2) ∧ l*(4*l*Q^2) + 12*(3+s) = (9+s)*(3+s) := by
  constructor
  · ring
  · linear_combination -hs
theorem eig_minus (Q l s : ℝ) (hs : s^2 = 9 + 4*Q^2*l^2) :
    6*(4*l*Q^2) + 4*l*Q^2*(3-s) = (9-s)*(4*l*Q^2) ∧ l*(4*l*Q^2) + 12*(3-s) = (9-s)*(3-s) := by
  constructor
  · ring
  · linear_combination -hs
theorem mu_plus_factor (Q l s r : ℝ) (hQ : Q ≠ 0) (hr : r ≠ 0) (hs : s^2 = 9 + 4*Q^2*l^2) :
    l^2 + (9+s)/r - 8*Q^2/r^2 = (s - 3 + 8*(Q^2/r))*((s + 3 - 4*(Q^2/r))/(4*Q^2)) := by
  field_simp; linear_combination (-(r^2))*hs
theorem mu_minus_factor (Q l s r : ℝ) (hQ : Q ≠ 0) (hr : r ≠ 0) (hs : s^2 = 9 + 4*Q^2*l^2) :
    l^2 + (9-s)/r - 8*Q^2/r^2 = (s + 3 - 8*(Q^2/r))*((s - 3 + 4*(Q^2/r))/(4*Q^2)) := by
  field_simp; linear_combination (-(r^2))*hs
theorem pairing_isometry (Q l s B Z : ℝ) (hQ : Q ≠ 0) (h0 : s ≠ 0) (hs : s^2 = 9 + 4*Q^2*l^2) :
    ((l*B + 3*Z)/s)^2 + 4*Q^2*((3/(4*Q^2)*B - l*Z)/s)^2 = B^2/(4*Q^2) + Z^2 := by
  field_simp; linear_combination (-(B^2 + 4*Q^2*Z^2))*hs

/-! ### B. Positivity of the channel couplings, uniformly in l -/
theorem coupling_lower (s q : ℝ) (h0 : 0 ≤ q) (h1 : q ≤ 1) : s - 5 ≤ s + 3 - 8*q ∧ s - 3 ≤ s - 3 + 8*q := by
  constructor <;> linarith
theorem mu_minus_lower (s q : ℝ) (hs : 5 ≤ s) (h0 : 0 ≤ q) (h1 : q ≤ 1) :
    (s-5)*(s+1) ≤ (s + 3 - 8*q)*(s - 3 + 4*q) := by
  nlinarith [mul_nonneg h0 (sub_nonneg.2 h1), mul_nonneg (sub_nonneg.2 h1) (sub_nonneg.2 hs)]
theorem mu_minus_extremal (l : ℝ) : ((2*l+1) - 5)*((2*l+1) + 1)/4 = (l-2)*(l+1) := by ring
theorem mu_order (s l r c : ℝ) (hs : 0 ≤ s) (hr : 0 < r) : l^2 + (9-s)/r - c ≤ l^2 + (9+s)/r - c := by
  have : (9-s)/r ≤ (9+s)/r := by gcongr; linarith
  linarith

/-! ### C. The tunnelling inequality -/
theorem channel_amgm (h k D u v : ℝ) (hh : 0 ≤ h) (hk : 0 ≤ k) (hD : 0 < D)   :
    2*√(h*k/D)*(u*v) ≤ h*v^2 + k*u^2/D := by
  have e1 : √(h*k/D) = √h*√(k/D) := by rw [mul_div_assoc, Real.sqrt_mul hh]
  have a := Real.sq_sqrt hh
  have b := Real.sq_sqrt (div_nonneg hk hD.le)
  have c : k*u^2/D = (k/D)*u^2 := by ring
  rw [e1, c]
  nlinarith [sq_nonneg (√h*v - √(k/D)*u)]
theorem rotation_min (A κ : ℝ) (z : ℂ) (hκ : 0 ≤ κ) (h : κ ≤ A) :
    √(A^2-κ^2)*|z.re| ≤ A*‖z‖ - κ*|z.im| := by
  have hA : 0 ≤ A := hκ.trans h
  have h2 : 0 ≤ A^2-κ^2 := by nlinarith
  have hs := Real.sq_sqrt h2
  have hz : ‖z‖^2 = z.re^2 + z.im^2 := by rw [Complex.sq_norm, Complex.normSq_apply]; ring
  have hr := sq_abs z.re
  have hi := sq_abs z.im
  have key : √(A^2-κ^2)*|z.re| + κ*|z.im| ≤ A*‖z‖ := by
    apply le_of_sq_le_sq _ (by positivity)
    have : (A*‖z‖)^2 = A^2*(|z.re|^2+|z.im|^2) := by rw [mul_pow, hz, hr, hi]
    rw [this]
    nlinarith [sq_nonneg (√(A^2-κ^2)*|z.im| - κ*|z.re|)]
  linarith
theorem channel_sum {ι : Type*} (S : Finset ι) (A : ι → ℝ) (z : ι → ℂ) (A0 κ : ℝ) (hκ : 0 ≤ κ) (h : κ ≤ A0)
    (hA : ∀ i ∈ S, A0 ≤ A i) :
    √(A0^2-κ^2)*|(∑ i ∈ S, z i).re| ≤ ∑ i ∈ S, A i*‖z i‖ - κ*|(∑ i ∈ S, z i).im| := by
  have h1 := rotation_min A0 κ (∑ i ∈ S, z i) hκ h
  have h2 : A0*‖∑ i ∈ S, z i‖ ≤ ∑ i ∈ S, A i*‖z i‖ := by
    calc A0*‖∑ i ∈ S, z i‖ ≤ A0*∑ i ∈ S, ‖z i‖ := by
          apply mul_le_mul_of_nonneg_left (norm_sum_le _ _) (hκ.trans h)
      _ = ∑ i ∈ S, A0*‖z i‖ := Finset.mul_sum _ _ _
      _ ≤ _ := Finset.sum_le_sum fun i hi => mul_le_mul_of_nonneg_right (hA i hi) (norm_nonneg _)
  linarith
theorem absorb (N p e : ℝ) (hp : |p| ≤ e*N) : (1-e)*N ≤ N + p := by
  have := (abs_le.1 hp).1
  linarith
theorem cross_split (u v w : ℝ) (hw : 0 < w) : u*v ≤ (w*v^2 + u^2/w)/2 := by
  have : (w*v^2 + u^2/w)/2 - u*v = (w*v-u)^2/(2*w) := by field_simp; ring
  have h : 0 ≤ (w*v-u)^2/(2*w) := by positivity
  linarith

/-! ### D. Rotation enters only through bounded resolvents of i a cos(theta) -/
theorem norm_ge (r y : ℝ) : r ≤ ‖(r:ℂ) + Complex.I*y‖ := by
  have h := Complex.abs_re_le_norm ((r:ℂ) + Complex.I*y)
  simp at h
  exact (le_abs_self r).trans h
theorem resolvent_first (r a x : ℝ) (hr : 0 < r) (ha : 0 ≤ a) (hx : |x| ≤ 1) :
    ‖1/((r:ℂ) + Complex.I*(a*x : ℝ)) - 1/(r:ℂ)‖ ≤ a/r^2 := by
  have hn := norm_ge r (a*x)
  have hz : (r:ℂ) + Complex.I*(a*x : ℝ) ≠ 0 := by
    intro h; rw [h, norm_zero] at hn; linarith
  have hr' : (r:ℂ) ≠ 0 := by exact_mod_cast hr.ne'
  have e : 1/((r:ℂ) + Complex.I*(a*x : ℝ)) - 1/(r:ℂ) = -(Complex.I*(a*x : ℝ))/(((r:ℂ) + Complex.I*(a*x : ℝ))*r) := by
    field_simp; ring
  rw [e, norm_div, norm_neg, norm_mul, norm_mul, Complex.norm_I, one_mul, Complex.norm_real, Complex.norm_real,
    Real.norm_eq_abs, Real.norm_eq_abs, abs_mul, abs_of_nonneg ha, abs_of_pos hr]
  apply div_le_div₀ ha (by nlinarith) (by positivity) (by nlinarith)
theorem perturbation_at_corner (d a Q : ℝ) (h : d ≤ 1/200) (ha0 : 0 ≤ a) (ha : a ≤ 107/100*d) (hQ0 : 0 ≤ Q) (hQ : Q ≤ 1) :
    2*Q*(3*a) + 40*Q^2*a + 3*a ≤ 1/2 := by
  have h1 : a ≤ 107/20000 := by linarith
  have h2 : Q*a ≤ a := by nlinarith
  have h3 : Q^2*a ≤ a := by nlinarith [mul_nonneg hQ0 ha0]
  nlinarith

/-! ### E. Growth, decay and the dichotomy -/
theorem growth (f G f' G' : ℝ → ℝ) (a b : ℝ) (hab : a ≤ b)
    (hf : ∀ x ∈ Set.Icc a b, HasDerivAt f (f' x) x) (hG : ∀ x ∈ Set.Icc a b, HasDerivAt G (G' x) x)
    (h : ∀ x ∈ Set.Icc a b, G' x*f x ≤ f' x) : f a*exp (G b - G a) ≤ f b := by
  have hd : ∀ x ∈ Set.Icc a b, HasDerivAt (fun x => f x*exp (-G x)) (f' x*exp (-G x) + f x*(exp (-G x)*(-G' x))) x :=
    fun x hx => (hf x hx).mul ((hG x hx).neg.exp)
  have hm : MonotoneOn (fun x => f x*exp (-G x)) (Set.Icc a b) := by
    apply monotoneOn_of_deriv_nonneg (convex_Icc a b)
    · exact fun x hx => (hd x hx).continuousAt.continuousWithinAt
    · exact fun x hx => (hd x (interior_subset hx)).differentiableAt.differentiableWithinAt
    · intro x hx
      rw [(hd x (interior_subset hx)).deriv]
      have := h x (interior_subset hx)
      have e := exp_pos (-G x)
      nlinarith
  have h1 := hm (Set.left_mem_Icc.2 hab) (Set.right_mem_Icc.2 hab) hab
  simp only at h1
  have e2 : exp (G b - G a) = exp (G b)*exp (-G a) := by rw [← exp_add]; ring_nf
  have e3 : exp (-G b)*exp (G b) = 1 := by rw [← exp_add]; simp
  calc f a*exp (G b - G a) = (f a*exp (-G a))*exp (G b) := by rw [e2]; ring
    _ ≤ (f b*exp (-G b))*exp (G b) := mul_le_mul_of_nonneg_right h1 (exp_pos _).le
    _ = f b := by rw [mul_assoc, e3, mul_one]
/-- Barrier dichotomy: whatever the solution, inside the barrier Y/Delta is squeezed exponentially by its end values. -/
theorem dichotomy (f G f' G' : ℝ → ℝ) (a c b : ℝ) (hac : a ≤ c) (hcb : c ≤ b)
    (hf : ∀ x ∈ Set.Icc a b, HasDerivAt f (f' x) x) (hG : ∀ x ∈ Set.Icc a b, HasDerivAt G (G' x) x)
    (hg : ∀ x ∈ Set.Icc a b, 0 ≤ G' x) (h : ∀ x ∈ Set.Icc a b, G' x*|f x| ≤ f' x) :
    f c ≤ |f b| * exp (-(G b - G c)) ∧ -(|f a| * exp (-(G c - G a))) ≤ f c := by
  have up := growth f G f' G' c b hcb (fun x hx => hf x ⟨hac.trans hx.1, hx.2⟩) (fun x hx => hG x ⟨hac.trans hx.1, hx.2⟩)
    (fun x hx => (mul_le_mul_of_nonneg_left (le_abs_self _) (hg x ⟨hac.trans hx.1, hx.2⟩)).trans (h x ⟨hac.trans hx.1, hx.2⟩))
  have dn := growth f (fun x => -G x) f' (fun x => -G' x) a c hac (fun x hx => hf x ⟨hx.1, hx.2.trans hcb⟩)
    (fun x hx => (hG x ⟨hx.1, hx.2.trans hcb⟩).neg)
    (fun x hx => by
      have h1 := h x ⟨hx.1, hx.2.trans hcb⟩
      have h2 := mul_le_mul_of_nonneg_left (neg_abs_le (f x)) (hg x ⟨hx.1, hx.2.trans hcb⟩)
      linarith)
  constructor
  · have e : exp (G b - G c)*exp (-(G b - G c)) = 1 := by rw [← exp_add]; simp
    calc f c = f c*exp (G b - G c)*exp (-(G b - G c)) := by rw [mul_assoc, e, mul_one]
      _ ≤ |f b| * exp (-(G b - G c)) := mul_le_mul_of_nonneg_right (up.trans (le_abs_self _)) (exp_pos _).le
  · have e : -G c - -G a = -(G c - G a) := by ring
    rw [e] at dn
    have := mul_le_mul_of_nonneg_right (neg_abs_le (f a)) (exp_pos (-(G c - G a))).le
    linarith
theorem near_exponent (ρ d : ℝ) (hd : 0 < d) (h : d < ρ) :
    HasDerivAt (fun x => log (x + √(x^2-d^2))) (1/√(ρ^2-d^2)) ρ := by
  have hp : 0 < ρ^2-d^2 := by nlinarith
  have hs := Real.sqrt_pos.2 hp
  have h1 : HasDerivAt (fun x : ℝ => x^2-d^2) (2*ρ) ρ := by simpa using (hasDerivAt_pow 2 ρ).sub_const (d^2)
  have h2 := (hasDerivAt_id ρ).add (h1.sqrt hp.ne')
  have h3 := h2.log (by have : 0 < ρ := hd.trans h; simp only [id, Pi.add_apply]; positivity)
  have h4 : HasDerivAt (fun x => log (x + √(x^2-d^2))) ((1 + 2*ρ/(2*√(ρ^2-d^2)))/(ρ + √(ρ^2-d^2))) ρ := h3
  have hq : ρ + √(ρ^2-d^2) ≠ 0 := by have : 0 < ρ := hd.trans h; positivity
  have e : 1/√(ρ^2-d^2) = (1 + 2*ρ/(2*√(ρ^2-d^2)))/(ρ + √(ρ^2-d^2)) := by field_simp; ring
  rw [e]; exact h4

/-! ### F. Exponents and l-summability -/
theorem near_rate (l : ℝ) (h : 3 ≤ l) : l - 1 ≤ √((l-2)*(l+1)) := Real.le_sqrt_of_sq_le (by nlinarith)
theorem far_rate (l : ℝ) (h : 2 ≤ l) : l ≤ √((l-1)*(l+2)) := Real.le_sqrt_of_sq_le (by nlinarith)
theorem total_exponent (l : ℝ) (h : 3 ≤ l) : 4*l - 2 ≤ 2*√((l-2)*(l+1)) + 2*√((l-1)*(l+2)) := by
  linarith [near_rate l h, far_rate l (by linarith)]
theorem octupole_beats_ten : 103/10 < 2*√((3-2)*(3+1)) + 2*√((3-1)*(3+2)) := by
  have h1 : (2:ℝ) ≤ √((3-2)*(3+1)) := Real.le_sqrt_of_sq_le (by norm_num)
  have h2 : (316/100:ℝ) ≤ √((3-1)*(3+2)) := Real.le_sqrt_of_sq_le (by norm_num)
  linarith
theorem tail_sum (C x : ℝ) (hC : 0 ≤ C) (h : C*x^4 ≤ 1/2) :
    Summable (fun n : ℕ => C^(n+3)*x^(4*(n+3))) ∧ ∑' n : ℕ, C^(n+3)*x^(4*(n+3)) ≤ 2*C^3*x^12 := by
  have h0 : 0 ≤ C*x^4 := by positivity
  have e : (fun n : ℕ => C^(n+3)*x^(4*(n+3))) = fun n : ℕ => (C*x^4)^3*(C*x^4)^n := by
    funext n; rw [pow_mul, ← mul_pow, ← pow_add, add_comm]
  rw [e]
  have hs := summable_geometric_of_lt_one h0 (by linarith : C*x^4 < 1)
  refine ⟨hs.mul_left _, ?_⟩
  rw [tsum_mul_left, tsum_geometric_of_lt_one h0 (by linarith)]
  have h2 : (1 - C*x^4)⁻¹ ≤ 2 := by
    rw [inv_le_comm₀ (by linarith) (by norm_num)]; linarith
  calc (C*x^4)^3*(1 - C*x^4)⁻¹ ≤ (C*x^4)^3*2 := mul_le_mul_of_nonneg_left h2 (by positivity)
    _ = 2*C^3*x^12 := by ring

/-! ### G. How much remainder control the finite-d cone theorem really needs -/
noncomputable def P (a : ℝ) := -59/5544 - 2239/22680*a^2 - 1271/5670*a^4 + 1/90*a^6 + 328/945*a^8 + 59/324*a^10
noncomputable def Q (a : ℝ) := -59/5544 - 611/11340*a^2 - 1829/22680*a^4 + 1/180*a^6 + 701/7560*a^8 + 211/4536*a^10
noncomputable def P1 (a : ℝ) := -1019/2772 - 9487/2268*a^2 - 34933/2835*a^4 - 2381/270*a^6 + 3256/945*a^8 + 1031/810*a^10
noncomputable def Q1 (a : ℝ) := -1019/2772 - 4945/2268*a^2 - 9833/2268*a^4 - 269/108*a^6 + 689/756*a^8 + 3679/11340*a^10
theorem sq_up (a l : ℝ) (hl : 0 ≤ l) (h : l ≤ a) : ∃ v, 0 ≤ v ∧ a^2 = l^2 + v := ⟨a^2-l^2, by nlinarith, by ring⟩
theorem P_weak (a : ℝ) (h : 936/1000 ≤ a) : 3/100 < P a := by
  obtain ⟨v, hv, e⟩ := sq_up a _ (by norm_num) h
  have : P a = -59/5544 - 2239/22680*a^2 - 1271/5670*(a^2)^2 + 1/90*(a^2)^3 + 328/945*(a^2)^4 + 59/324*(a^2)^5 := by unfold P; ring
  rw [this, e]; ring_nf; nlinarith [pow_nonneg hv 2, pow_nonneg hv 3, pow_nonneg hv 4, pow_nonneg hv 5]
theorem Q_weak (a : ℝ) (h : 17/20 ≤ a) (h2 : a ≤ 936/1000) : Q a < -3/100 := by
  have h3 : (17/20:ℝ)^2 ≤ a^2 := by nlinarith
  have h4 : a^2 ≤ (936/1000:ℝ)^2 := by nlinarith
  have t := mul_nonneg (sub_nonneg.2 h3) (sub_nonneg.2 h4)
  have u := sq_nonneg a
  unfold Q
  nlinarith [t, mul_nonneg t u, mul_nonneg t (pow_nonneg u 2), mul_nonneg t (pow_nonneg u 3)]
/-- The weakest useful remainder hypothesis: 0.03 absolute accuracy at the given d. -/
def Weak (gp ge : ℝ → ℝ) : Prop := ∀ a, 17/20 ≤ a → a ≤ 107/100 → |gp a - P a| ≤ 3/100 ∧ |ge a - Q a| ≤ 3/100
theorem weak_bipolar (gp ge : ℝ → ℝ) (H : Weak gp ge) : 0 < gp (936/1000) ∧ ge (936/1000) < 0 := by
  obtain ⟨h1, h2⟩ := H (936/1000) (by norm_num) (by norm_num)
  have a1 := (abs_le.1 h1).1
  have a2 := (abs_le.1 h2).2
  constructor
  · linarith [P_weak (936/1000) le_rfl]
  · linarith [Q_weak (936/1000) (by norm_num) le_rfl]
theorem weak_separation (gp ge : ℝ → ℝ) (H : Weak gp ge) (a b : ℝ) (ha : 17/20 ≤ a) (ha2 : a ≤ 107/100)
    (hb : 17/20 ≤ b) (hb2 : b ≤ 107/100) (zp : gp a = 0) (ze : ge b = 0) : a < b := by
  have h1 : a < 936/1000 := by
    by_contra h; push Not at h
    have := (abs_le.1 (H a ha ha2).1).1
    linarith [P_weak a h]
  have h2 : 936/1000 < b := by
    by_contra h; push Not at h
    have := (abs_le.1 (H b hb hb2).2).2
    linarith [Q_weak b hb h]
  exact h1.trans h2
theorem weak_flips_exist (gp ge : ℝ → ℝ) (H : Weak gp ge) (cp : ContinuousOn gp (Set.Icc (17/20) (107/100)))
    (ce : ContinuousOn ge (Set.Icc (17/20) (107/100))) :
    (∃ a ∈ Set.Ioo (17/20:ℝ) (936/1000), gp a = 0) ∧ ∃ b ∈ Set.Ioo (936/1000:ℝ) (107/100), ge b = 0 := by
  obtain ⟨b1, b2⟩ := weak_bipolar gp ge H
  constructor
  · have h := (abs_le.1 (H (17/20) le_rfl (by norm_num)).1).2
    have h' : gp (17/20) < 0 := by unfold P at h; norm_num at h ⊢; linarith
    exact intermediate_value_Ioo (by norm_num) (cp.mono (Set.Icc_subset_Icc le_rfl (by norm_num))) ⟨h', b1⟩
  · have h := (abs_le.1 (H (107/100) (by norm_num) le_rfl).2).1
    have h' : 0 < ge (107/100) := by unfold Q at h; norm_num at h ⊢; linarith
    exact intermediate_value_Ioo (by norm_num) (ce.mono (Set.Icc_subset_Icc (by norm_num) le_rfl)) ⟨b2, h'⟩
/-- An explicit d0 from any power-law remainder bound. -/
theorem explicit_d0 (C d δ : ℝ) (hC : 0 < C) (hd : 0 ≤ d) (hδ : 0 < δ) (h : d ≤ (3/(100*C))^(1/δ)) : C*d^δ ≤ 3/100 := by
  have h1 : d^δ ≤ ((3/(100*C))^(1/δ))^δ := Real.rpow_le_rpow hd h hδ.le
  rw [← Real.rpow_mul (by positivity), one_div_mul_cancel hδ.ne', Real.rpow_one] at h1
  calc C*d^δ ≤ C*(3/(100*C)) := mul_le_mul_of_nonneg_left h1 hC.le
    _ = 3/100 := by field_simp
/-- The endpoint model's (Env) with its constant 100 replaced by 190, entered through err d ≤ 3.1635/100 d. -/
theorem relaxed_pole (d a g e : ℝ) (hd : 0 < d) (h : d ≤ 1/200) (h1 : 49/50 ≤ a) (he : e ≤ 317/10000*d)
    (H : |g - P a - d*P1 a| ≤ 190*e) : 0 < g := by
  have k0 : 0 < P a := by linarith [P_weak a (by linarith)]
  have k1 : 0 < P a + 1/200*(P1 a - 6023/1000) := by
    obtain ⟨v, hv, e⟩ := sq_up a _ (by norm_num) h1
    have : P a + 1/200*(P1 a - 6023/1000) = (-59/5544 - 2239/22680*a^2 - 1271/5670*(a^2)^2 + 1/90*(a^2)^3 + 328/945*(a^2)^4 + 59/324*(a^2)^5)
      + 1/200*((-1019/2772 - 9487/2268*a^2 - 34933/2835*(a^2)^2 - 2381/270*(a^2)^3 + 3256/945*(a^2)^4 + 1031/810*(a^2)^5) - 6023/1000) := by unfold P P1; ring
    rw [this, e]; ring_nf; nlinarith [pow_nonneg hv 2, pow_nonneg hv 3, pow_nonneg hv 4, pow_nonneg hv 5]
  have := (abs_le.1 H).1
  nlinarith [mul_pos hd k1, mul_nonneg (sub_nonneg.2 h) k0.le]
theorem relaxed_equator (d a g e : ℝ) (hd : 0 < d) (h : d ≤ 1/200) (h1 : 17/20 ≤ a) (h2 : a ≤ 49/50) (he : e ≤ 317/10000*d)
    (H : |g - Q a - d*Q1 a| ≤ 190*e) : g < 0 := by
  have h3 : (17/20:ℝ)^2 ≤ a^2 := by nlinarith
  have h4 : a^2 ≤ (49/50:ℝ)^2 := by nlinarith
  have t := mul_nonneg (sub_nonneg.2 h3) (sub_nonneg.2 h4)
  have u := sq_nonneg a
  have k0 : Q a < 0 := by
    unfold Q
    nlinarith [t, mul_nonneg t u, mul_nonneg t (pow_nonneg u 2), mul_nonneg t (pow_nonneg u 3)]
  have k1 : Q a + 1/200*(Q1 a + 6023/1000) < 0 := by
    unfold Q Q1
    nlinarith [t, mul_nonneg t u, mul_nonneg t (pow_nonneg u 2), mul_nonneg t (pow_nonneg u 3)]
  have := (abs_le.1 H).2
  nlinarith [mul_pos hd (neg_pos.2 k1), mul_nonneg (sub_nonneg.2 h) (neg_pos.2 k0).le]
/-! ### H. The vertical line r = 1 + i eta: no turning point, wave zone included -/
theorem vertical_delta (e d : ℝ) : ((1 + Complex.I*e : ℂ) - 1)^2 - (d:ℂ)^2 = -((e^2 + d^2 : ℝ) : ℂ) := by
  push_cast; linear_combination (e:ℂ)^2*Complex.I_sq
theorem vertical_trace (e d w a m : ℝ) :
    Complex.I*(2*Complex.I*((w:ℂ)*((1+Complex.I*e)^2+(a:ℂ)^2) - a*m) + 2*(Complex.I*e))
      = ((-2*(w*(1-e^2+a^2) - a*m) - 2*e : ℝ) : ℂ) + Complex.I*((-4*w*e : ℝ) : ℂ) := by
  push_cast; linear_combination (2*(w:ℂ)*(1+a^2) - 2*a*m + 2*e + 4*w*e*Complex.I + 2*w*e^2*(Complex.I^2-1))*Complex.I_sq
/-- Mid-zone rotation 3 eta/(1+eta^2) against the channel rate; p = 1/(1+eta^2), 9p(1-p) = (3 eta p)^2. -/
theorem midzone (s p : ℝ) (hs : 7 ≤ s) (h0 : 0 ≤ p) (h1 : p ≤ 1) : 37/10*(9*p*(1-p)) ≤ (s+3-8*p)*(s-3+4*p)/4 := by
  nlinarith [sq_nonneg (p - 313/506), mul_nonneg (sub_nonneg.2 hs) h0, mul_nonneg (sub_nonneg.2 hs) (sub_nonneg.2 h1), mul_nonneg (sub_nonneg.2 hs) (sub_nonneg.2 hs)]
/-- Near zone: the horizon-regular solution is a polynomial in eta/d with positive coefficients in the superradiant range x<0. -/
theorem near_zone_positive (N : ℕ) (hN : 4 ≤ N) (x : ℝ) (hx : x < 0) (r : ℕ → ℝ) (h0 : 0 < r N) (h1 : r (N+1) = 0)
    (rec : ∀ n < N, ((n:ℝ) - N)*(n + N - 3)*r n = 2*x*(n+1)*r (n+1) - (n+2)*(n+1)*r (n+2)) :
    ∀ k ≤ N, 0 < r (N-k) ∧ 0 ≤ r (N-k+1) := by
  intro k
  induction k with
  | zero => intro _; exact ⟨by simpa using h0, by simp [h1]⟩
  | succ k ih =>
    intro hk
    obtain ⟨a, b⟩ := ih (by omega)
    obtain ⟨n, hn⟩ : ∃ n, n = N-(k+1) := ⟨_, rfl⟩
    have e1 : N-k = n+1 := by omega
    rw [e1] at a b
    rw [← hn]
    have h := rec n (by omega)
    have c1 : (n:ℝ) - N < 0 := by have : (n:ℝ) < N := by exact_mod_cast (by omega : n < N)
                                  linarith
    have c2 : (0:ℝ) < n + N - 3 := by have : (4:ℝ) ≤ N := by exact_mod_cast hN
                                      have : (0:ℝ) ≤ n := Nat.cast_nonneg n
                                      linarith
    have c3 : 2*x*(n+1)*r (n+1) < 0 := by
      have : (0:ℝ) < (n+1)*r (n+1) := by positivity
      nlinarith
    have c4 : 0 ≤ ((n:ℝ)+2)*(n+1)*r (n+2) := by positivity
    refine ⟨?_, a.le⟩
    by_contra hc
    have := mul_nonneg (mul_pos (neg_pos.2 c1) c2).le (neg_nonneg.2 (not_lt.1 hc))
    nlinarith
/-- A solution with no ingoing part has negative pairing all along the line. -/
theorem outgoing_negative (f : ℝ → ℝ) (hf : StrictMono f) (hl : Filter.Tendsto f Filter.atTop (nhds 0)) (x : ℝ) : f x < 0 :=
  (hf (lt_add_one x)).trans_le (hf.monotone.ge_of_tendsto hl (x+1))
end EnvBarrier
