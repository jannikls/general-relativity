import Mathlib
open Finset
namespace KerrAxis
noncomputable def alpha (a : ℝ) : ℝ := 2*a^2/((1+√(1-a^2))*√(1-a^2))
/-- 1. alpha in terms of d alone -/
theorem alpha_of_d {a d : ℝ} (hd : 0 < d) (h : d^2 = 1 - a^2) : 2*a^2/((1+d)*d) = 2*(1-d)/d := by
  have h1 : (1+d) ≠ 0 := by positivity
  have h2 : a^2 = (1-d)*(1+d) := by nlinarith
  rw [h2]; field_simp
/-- 2. the inverse map -/
theorem d_of_alpha {d al : ℝ} (hd : 0 < d) (h : al = 2*(1-d)/d) : d = 2/(2+al) := by
  have : 2 + al = 2/d := by rw [h]; field_simp; ring
  rw [this]; field_simp
/-- 3. endpoint a=12/37 -/
theorem alpha_end : alpha (12/37) = 4/35 := by
  have h : √(1-(12/37:ℝ)^2) = 35/37 := by
    rw [show (1-(12/37:ℝ)^2) = (35/37)^2 by norm_num]; exact Real.sqrt_sq (by norm_num)
  unfold alpha; rw [h]; norm_num
/-- 4. strict monotonicity -/
theorem alpha_strictMono {a b : ℝ} (ha : 0 ≤ a) (hab : a < b) (hb : b < 1) : alpha a < alpha b := by
  have h1 : 0 < 1-b^2 := by nlinarith
  have h2 : 1-b^2 < 1-a^2 := by nlinarith
  have s1 : 0 < √(1-b^2) := Real.sqrt_pos.2 h1
  have s2 : √(1-b^2) < √(1-a^2) := Real.sqrt_lt_sqrt h1.le h2
  unfold alpha
  apply div_lt_div₀ (by nlinarith) _ (by positivity) (by positivity)
  exact (mul_le_mul (by linarith) s2.le s1.le (by linarith))
/-- 5. the sweep variable is a bijection [0,12/37] -> [0,4/35] -/
theorem alpha_bijOn : Set.BijOn alpha (Set.Icc 0 (12/37)) (Set.Icc 0 (4/35)) := by
  have h0 : alpha 0 = 0 := by simp [alpha]
  have mono : ∀ a b : ℝ, 0 ≤ a → a ≤ b → b < 1 → alpha a ≤ alpha b := by
    intro a b ha hab hb
    rcases hab.lt_or_eq with h | h
    · exact (alpha_strictMono ha h hb).le
    · rw [h]
  refine ⟨?_, ?_, ?_⟩
  · intro a ⟨h1, h2⟩
    exact ⟨by rw [← h0]; exact mono 0 a le_rfl h1 (by linarith), by rw [← alpha_end]; exact mono a _ h1 h2 (by norm_num)⟩
  · intro a ⟨h1, h2⟩ b ⟨h3, h4⟩ h
    rcases lt_trichotomy a b with h' | h' | h'
    · exact absurd h (alpha_strictMono h1 h' (by linarith)).ne
    · exact h'
    · exact absurd h (alpha_strictMono h3 h' (by linarith)).ne'
  · have hc : ContinuousOn alpha (Set.Icc 0 (12/37)) := by
      have hs : Continuous fun a : ℝ => √(1-a^2) := (continuous_const.sub (continuous_id.pow 2)).sqrt
      have hn : Continuous fun a : ℝ => 2*a^2 := continuous_const.mul (continuous_id.pow 2)
      have hd : Continuous fun a : ℝ => (1+√(1-a^2))*√(1-a^2) := (continuous_const.add hs).mul hs
      refine ContinuousOn.div hn.continuousOn hd.continuousOn ?_
      intro x ⟨h1, h2⟩
      have hx : 0 < √(1-x^2) := Real.sqrt_pos.2 (by nlinarith)
      exact (mul_pos (add_pos one_pos hx) hx).ne'
    have := intermediate_value_Icc (by norm_num : (0:ℝ) ≤ 12/37) hc
    rwa [h0, alpha_end] at this
/-- 6. eps*p = alpha: the apparent 1/p singularity is only a change of variables (w = sqrt(u d)) -/
theorem eps_mul_p {a d w : ℝ} (hd : 0 < d) (hw : 0 < w) : (a/w)*(2/(1+d)*a*(w/d)) = 2*a^2/((1+d)*d) := by
  field_simp
/-- 7. contour parameters: 4 kappa^2 rho = eps p -/
theorem kappa_rho {e p r k M : ℝ} (hM : 0 < M) (hk : k^2 = e*M/4) (hr : r = p/M) : 4*k^2*r = e*p := by
  rw [hk, hr]; field_simp
/-- 8. completed square of the s=-2 angular potential, every m -/
theorem potential_square {m c x : ℝ} (hx : 1-x^2 ≠ 0) :
    (m^2+4-4*m*x)/(1-x^2) + c^2 - 2*c*m - 4*c*x - c^2*x^2 = (m-2*x-c*(1-x^2))^2/(1-x^2) + 4 - 8*c*x := by
  field_simp; ring
/-- 9. hence V >= 4-8c for every m and every latitude -/
theorem potential_lower {m c x : ℝ} (hc : 0 ≤ c) (h1 : -1 < x) (h2 : x < 1) :
    4 - 8*c ≤ (m^2+4-4*m*x)/(1-x^2) + c^2 - 2*c*m - 4*c*x - c^2*x^2 := by
  have h : 0 < 1-x^2 := by nlinarith
  rw [potential_square h.ne']
  have : 0 ≤ (m-2*x-c*(1-x^2))^2/(1-x^2) := by positivity
  nlinarith
/-- 10. sectoral identity in log-derivative form, every m (l = psi'/psi, k = l') -/
theorem sectoral {m c x l k : ℝ} (h1 : 1+x ≠ 0) (h2 : 1-x ≠ 0)
    (hl : l = (m+2)/2/(1+x) - (m-2)/2/(1-x) + c) (hk : k = -((m+2)/2)/(1+x)^2 - (m-2)/2/(1-x)^2) :
    -((1-x^2)*(k+l^2) - 2*x*l) + ((m^2+4-4*m*x)/((1+x)*(1-x)) + c^2 - 2*c*m - 4*c*x - c^2*x^2)
      = m*(m+1) - 2*c*(m+2) + 2*c*(m-1)*x := by
  subst hl; subst hk; field_simp; ring
/-- 11. trial state at the pole: H psi = (6 - v) psi with v = 2c(1-x) -/
theorem trial_residual (c x : ℝ) : ((2:ℝ)*(2+1) - 2*c*(2+2) + 2*c*(2-1)*x) + 6*c = 6 - 2*c*(1-x) := by ring
/-- 12. Kato-Temple lower bound (finite spectral form) -/
theorem kato_temple {ι : Type*} (s : Finset ι) (w l : ι → ℝ) (l0 mu r : ℝ) (hw : ∀ i ∈ s, 0 ≤ w i) (h1 : ∑ i ∈ s, w i = 1)
    (hr : ∑ i ∈ s, w i * l i = r) (hl : ∀ i ∈ s, l i = l0 ∨ mu ≤ l i) (h0 : l0 ≤ mu) (hm : r < mu) :
    r - (∑ i ∈ s, w i * (l i - r)^2)/(mu - r) ≤ l0 := by
  have key : 0 ≤ ∑ i ∈ s, w i * ((l i - l0)*(l i - mu)) := by
    refine sum_nonneg fun i hi => mul_nonneg (hw i hi) ?_
    rcases hl i hi with h | h
    · simp [h]
    · exact mul_nonneg (by linarith) (by linarith)
  have e : ∑ i ∈ s, w i * ((l i - l0)*(l i - mu)) = ∑ i ∈ s, w i * (l i - r)^2 + (2*r - l0 - mu) * ∑ i ∈ s, w i * l i + (l0*mu - r^2) * ∑ i ∈ s, w i := by
    rw [mul_sum, mul_sum, ← sum_add_distrib, ← sum_add_distrib]; exact sum_congr rfl fun i _ => by ring
  rw [e, hr, h1] at key
  have hp : 0 < mu - r := by linarith
  rw [sub_le_iff_le_add, ← sub_le_iff_le_add', le_div_iff₀ hp]; nlinarith
/-- 13. defect of an approximate eigenvector: weight outside the target level -/
theorem sin_bound {ι : Type*} [DecidableEq ι] (s : Finset ι) (i0 : ι) (w l : ι → ℝ) (r G : ℝ) (hG : 0 < G) (hw : ∀ i ∈ s, 0 ≤ w i)
    (hg : ∀ i ∈ s.erase i0, G ≤ |l i - r|) : ∑ i ∈ s.erase i0, w i ≤ (∑ i ∈ s, w i * (l i - r)^2)/G^2 := by
  rw [le_div_iff₀ (by positivity), sum_mul]
  calc ∑ i ∈ s.erase i0, w i * G^2 ≤ ∑ i ∈ s.erase i0, w i * (l i - r)^2 := by
        refine sum_le_sum fun i hi => mul_le_mul_of_nonneg_left ?_ (hw i (mem_of_mem_erase hi))
        rw [← sq_abs (l i - r)]; exact pow_le_pow_left₀ hG.le (hg i hi) 2
    _ ≤ _ := sum_le_sum_of_subset_of_nonneg (erase_subset _ _) fun i hi _ => mul_nonneg (hw i hi) (sq_nonneg _)
/-- 14. Gershgorin lower bound for a real eigenvalue -/
theorem gershgorin_lower {n : ℕ} (A : Matrix (Fin n) (Fin n) ℝ) (mu z : ℝ) (h : Module.End.HasEigenvalue (Matrix.toLin' A) mu)
    (hz : ∀ k, z ≤ A k k - ∑ j ∈ univ.erase k, ‖A k j‖) : z ≤ mu := by
  obtain ⟨k, hk⟩ := eigenvalue_mem_ball h
  rw [Metric.mem_closedBall, Real.dist_eq] at hk
  have := (abs_le.1 hk).1; have := hz k; linarith
/-- 15. truncation: the coupling block is charged to the two sides -/
theorem coupling_charge (b x y : ℝ) : -(|b| * x^2) - |b| * y^2 ≤ 2*b*x*y := by
  rcases abs_cases b with ⟨h, _⟩ | ⟨h, _⟩ <;> rw [h] <;> nlinarith [sq_nonneg (x+y), sq_nonneg (x-y)]
/-- 16. pole sum: sum (2l+1)/(l(l+1))^2 <= 1/l0^2 -/
theorem pole_sum (l0 : ℝ) (h : 0 < l0) (n : ℕ) : ∑ k ∈ range n, (2*(l0+k)+1)/((l0+k)*(l0+k+1))^2 ≤ 1/l0^2 := by
  have e : ∀ n : ℕ, ∑ k ∈ range n, (2*(l0+k)+1)/((l0+k)*(l0+k+1))^2 = 1/l0^2 - 1/(l0+n)^2 := by
    intro n; induction n with
    | zero => simp
    | succ n ih =>
      rw [sum_range_succ, ih]; push_cast
      have h1 : l0 + n ≠ 0 := by positivity
      have h2 : l0 + n + 1 ≠ 0 := by positivity
      have h3 : l0 + (n+1) ≠ 0 := by positivity
      field_simp; ring
  rw [e]; have : 0 ≤ 1/(l0+n)^2 := by positivity
  linarith
/-- 17. pointwise from L2: |f(x)|^2 <= (sum phi^2/lam^2) ||(Q+Lam)f||^2 -/
theorem pointwise {ι : Type*} (s : Finset ι) (c p l : ι → ℝ) (hl : ∀ i ∈ s, l i ≠ 0) :
    (∑ i ∈ s, c i * p i)^2 ≤ (∑ i ∈ s, (p i / l i)^2) * ∑ i ∈ s, (l i * c i)^2 := by
  have : ∑ i ∈ s, c i * p i = ∑ i ∈ s, (p i / l i) * (l i * c i) := sum_congr rfl fun i hi => by have := hl i hi; field_simp
  rw [this]; exact sum_mul_sq_le_sq_mul_sq s _ _
/-- 18. constant of the S^2 heat trace bound -/
theorem heat_constant : (2 + 8*Real.exp (-(3/2)))/8 < 4732/10000 := by
  have h1 : Real.exp (-(3/2)) = (Real.exp (3/2))⁻¹ := Real.exp_neg _
  have h2 : (Real.exp (3/2))^2 = (Real.exp 1)^3 := by rw [← Real.exp_natCast_mul, ← Real.exp_natCast_mul]; norm_num
  have h3 : (2.7182818283:ℝ)^3 < (Real.exp 1)^3 := pow_lt_pow_left₀ Real.exp_one_gt_d9 (by norm_num) (by norm_num)
  have h4 : (4.4814:ℝ) < Real.exp (3/2) := by
    by_contra h; push Not at h
    have h6 := pow_le_pow_left₀ (Real.exp_pos (3/2)).le h 2
    rw [h2] at h6; have h7 := h3.trans_le h6; norm_num at h7
  have h5 : (Real.exp (3/2))⁻¹ < (4.4814:ℝ)⁻¹ := inv_strictAnti₀ (by norm_num) h4
  rw [h1]; have : (4.4814:ℝ)⁻¹ < 0.22315 := by norm_num
  linarith
/-- 19. mass through energy E from the heat trace -/
theorem chernoff {ι : Type*} (s : Finset ι) (g E : ι → ℝ) (E0 t : ℝ) (ht : 0 ≤ t) (hg : ∀ i ∈ s, 0 ≤ g i) :
    ∑ i ∈ s with E i ≤ E0, g i ≤ Real.exp (t*E0) * ∑ i ∈ s, g i * Real.exp (-(t*E i)) := by
  rw [mul_sum]
  calc _ ≤ ∑ i ∈ s with E i ≤ E0, Real.exp (t*E0) * (g i * Real.exp (-(t*E i))) := by
        refine sum_le_sum fun i hi => ?_
        rw [mem_filter] at hi
        have : 1 ≤ Real.exp (t*E0) * Real.exp (-(t*E i)) := by
          rw [← Real.exp_add]; exact Real.one_le_exp (by nlinarith [mul_le_mul_of_nonneg_left hi.2 ht])
        nlinarith [mul_le_mul_of_nonneg_left this (hg i hi.1)]
    _ ≤ _ := sum_le_sum_of_subset_of_nonneg (filter_subset _ _) fun i hi _ => by have := hg i hi; positivity
/-- 20. the heat time is scaled so that nothing blows up as a -> 0 -/
theorem heat_scaling {a w s : ℝ} (ha : 0 < a) (hw : 0 < w) (hs : 0 < s) :
    a/4*(1/(a*s/(2*w)) + 4732/10000) = 1/2*(w/s + 4732/10000*a/2) := by field_simp; ring
/-- 21. Abel summation of a nonincreasing loss against a mass bound -/
theorem abel_loss (L w m : ℕ → ℝ) (hL : ∀ k, L (k+1) ≤ L k) (h0 : ∀ k, 0 ≤ L k) (hm : ∀ n, ∑ k ∈ range (n+1), w k ≤ m n) (n : ℕ) :
    ∑ k ∈ range (n+1), L k * w k ≤ ∑ k ∈ range n, (L k - L (k+1)) * m k + L n * m n := by
  have e : ∀ n, ∑ k ∈ range (n+1), L k * w k = ∑ k ∈ range n, (L k - L (k+1)) * (∑ j ∈ range (k+1), w j) + L n * ∑ j ∈ range (n+1), w j := by
    intro n; induction n with
    | zero => simp
    | succ n ih => rw [sum_range_succ, ih, sum_range_succ (fun k => (L k - L (k+1)) * _), sum_range_succ w (n+1)]; ring
  rw [e]
  exact add_le_add (sum_le_sum fun k _ => mul_le_mul_of_nonneg_left (hm k) (by linarith [hL k])) (mul_le_mul_of_nonneg_left (hm n) (h0 n))
/-- 22. two-sided weight bound used for every c >= 40 -/
theorem weight_bounds {y : ℝ} (h0 : 0 ≤ y) (h1 : y ≤ 1) : 1-4*y+6*y^2-4*y^3 ≤ (1-y)^4 ∧ (1-y)^4 ≤ 1-4*y+6*y^2 := by
  constructor
  · nlinarith [pow_nonneg h0 4]
  · nlinarith [mul_nonneg (pow_nonneg h0 3) (by linarith : (0:ℝ) ≤ 4-y)]
/-- 23. potential beyond the Neumann point: concave, so its minimum is at an end -/
theorem outer_potential {e v v0 : ℝ} (he : 0 < e) (h1 : v0 ≤ v) (h2 : e*v ≤ 2) (h3 : 0 ≤ v0*(2-e*v0)/4 - 4 + 2*e*v0) :
    0 ≤ v*(2-e*v)/4 - 4 + 2*e*v := by
  have hv : 0 ≤ (v - v0)*(2-e*v) := mul_nonneg (by linarith) (by linarith)
  have k : (v*(2-e*v)/4 - 4 + 2*e*v) * (2-e*v0) = (v0*(2-e*v0)/4 - 4 + 2*e*v0)*(2-e*v) + (v-v0)*(2-e*v)*(2-e*v0)/4 := by ring
  rcases eq_or_lt_of_le (by nlinarith : e*v0 ≤ 2) with h | h
  · have : v = v0 := by
      have : e*v = e*v0 := le_antisymm (by linarith) (mul_le_mul_of_nonneg_left h1 he.le)
      exact mul_left_cancel₀ he.ne' this
    rw [this]; exact h3
  · have : 0 ≤ (v*(2-e*v)/4 - 4 + 2*e*v) * (2-e*v0) := by
      rw [k]; exact add_nonneg (mul_nonneg h3 (by linarith)) (by have := mul_nonneg hv (by linarith : (0:ℝ) ≤ 2-e*v0); linarith)
    exact nonneg_of_mul_nonneg_left this (by linarith)
/-- 24. far-field radial error, uniform in eps, p >= 0 -/
theorem far_error {E D K n : ℝ} (hK : K < n) (h : E ≤ (D + K*E)/n) (hn : 0 < n) : E ≤ D/(n-K) := by
  rw [le_div_iff₀ hn] at h; rw [le_div_iff₀ (by linarith)]; linarith
/-- 25. small-p glue: a box bound centred at (e0,p0) holds on the closed box, including e=0 and p=0 -/
theorem small_p_glue {D : ℝ → ℝ → ℝ} {e0 p0 de dp A B R c : ℝ} (h : ∀ e p, |e-e0| ≤ de → |p-p0| ≤ dp → |D e p - (c + A*(e-e0) + B*(p-p0))| ≤ R)
    (e p : ℝ) (he : |e-e0| ≤ de) (hp : |p-p0| ≤ dp) : c - |A| * de - |B| * dp - R ≤ D e p := by
  have h1 := (abs_le.1 (h e p he hp)).1
  have h2 : -(|A| * de) ≤ A*(e-e0) := by
    have := neg_abs_le (A*(e-e0)); rw [abs_mul] at this; nlinarith [mul_le_mul_of_nonneg_left he (abs_nonneg A)]
  have h3 : -(|B| * dp) ≤ B*(p-p0) := by
    have := neg_abs_le (B*(p-p0)); rw [abs_mul] at this; nlinarith [mul_le_mul_of_nonneg_left hp (abs_nonneg B)]
  linarith
/-- 26. thermal loss never exceeds 1/(2 pi) -/
theorem thermal_max {t : ℝ} (ht : 0 < t) : t/(Real.exp (2*Real.pi*t) - 1) ≤ 1/(2*Real.pi) := by
  have hp := Real.pi_pos
  have h : 2*Real.pi*t + 1 ≤ Real.exp (2*Real.pi*t) := Real.add_one_le_exp _
  rw [div_le_div_iff₀ (by nlinarith [mul_pos hp ht]) (by positivity)]; nlinarith
end KerrAxis

namespace Axis
open KerrAxis Real
/-- Uniform statements below use real parameters. Singular endpoints follow by continuity. -/
theorem shift_pos {l c Q : ℝ} (hl : 0 < l) (h : 4-8*c ≤ Q) :
    0 < Q + (l+8*c-15/4) := by linarith
theorem heat_shift (l c : ℝ) :
    (l+8*c-15/4)+(4-8*c)-1/4=l := by ring
theorem minus_potential {c x : ℝ} (hc : 0 ≤ c) (h : -1 < x) (g : x < 1) :
    4 ≤ ((-2:ℝ)^2+4-4*(-2)*x)/(1-x^2)+c^2-2*c*(-2)-4*c*x-c^2*x^2 := by
  have p : 0 < 1-x^2 := by nlinarith
  have e : (4+4-4*(-2:ℝ)*x)/(1-x^2) = 4+(-2-2*x)^2/(1-x^2) := by field_simp; ring
  have a : 0 ≤ (-2-2*x)^2/(1-x^2) := by positivity
  nlinarith [mul_nonneg (sq_nonneg c) p.le, mul_nonneg hc (sub_nonneg.mpr g.le)]
theorem pole_north (m : ℝ) : (m-2*1)^2=0 ↔ m=2 := by simp [sub_eq_zero]
theorem pole_south (m : ℝ) : (m-2*(-1))^2=0 ↔ m= -2 := by
  rw [sq_eq_zero_iff]; constructor <;> intro <;> linarith
theorem pole_reflection (m c x : ℝ) :
    (-m+2*x+c*(1-x^2))^2=(m-2*x-c*(1-x^2))^2 := by ring
theorem midpoint_kernel {y : ℝ} (h : |y| ≤ 1/2) : (1/2-|y|)^2/2 ≤ 1/8 := by
  nlinarith [abs_nonneg y]
theorem heat_arg (n : ℝ) : n*(n+1)=(n+1/2)^2-1/4 := by ring
theorem heat_density (t n : ℝ) :
    (2*n+1)/2 * exp (-t*(n*(n+1))) =
    exp (t/4)/2*(2*(n+1/2)*exp (-t*(n+1/2)^2)) := by
  rw [heat_arg, show -t*((n+1/2)^2-1/4)=t/4+ -t*(n+1/2)^2 by ring, exp_add]; ring
theorem variation (t : ℝ) : 2-(-4*t)+(0-(-4*t))=2+8*t := by ring
theorem heat_cost {a b k t : ℝ}
    (h : a ≤ b + (2+8*exp (-(3/2)))/8) (hb : b=1/t)
    (hk : k = exp (t/4)*a/2) : k ≤ exp (t/4)*(1/t+4732/10000)/2 := by
  rw [hk]; gcongr; linarith [heat_constant]
theorem graph_integrand (t l : ℝ) (ht : 0 < t) :
    t*exp (-l*t)*(1/t+4732/10000)/2 =
    (exp (-l*t)+4732/10000*(t*exp (-l*t)))/2 := by field_simp
theorem graph_finite {ι : Type*} (s : Finset ι) (c p l : ι → ℝ)
    (hl : ∀ i ∈ s, l i ≠ 0) {U : ℝ}
    (h : (∑ i ∈ s, (p i / l i)^2) ≤ (1/U+4732/10000/U^2)/2) :
    (∑ i ∈ s, c i*p i)^2 ≤ (1/U+4732/10000/U^2)/2*∑ i ∈ s,(l i*c i)^2 :=
  (pointwise s c p l hl).trans (mul_le_mul_of_nonneg_right h (by positivity))
theorem graph_limit {u v : ℕ → ℝ} {a b K : ℝ}
    (hu : Filter.Tendsto u Filter.atTop (nhds a))
    (hv : Filter.Tendsto v Filter.atTop (nhds b))
    (h : ∀ n, (u n)^2 ≤ K*v n) : a^2 ≤ K*b :=
  le_of_tendsto_of_tendsto' (hu.pow 2) (hv.const_mul K) h
theorem projected_residual {x y r s l : ℝ} (hx : |x| ≤ r) (hy : |y| ≤ s) :
    |x+l*y| ≤ r+|l| *s := by
  refine (abs_add_le ..).trans ?_
  rw [abs_mul]
  exact add_le_add hx (mul_le_mul_of_nonneg_left hy (abs_nonneg _))
theorem trial_lower {v f t e : ℝ} (ht : t ≤ 1) (hf : 0 ≤ f)
    (h : |v-t*f| ≤ e) : v-e ≤ f := by nlinarith [(abs_le.mp h).2]
theorem trial_upper {v f t e : ℝ} (ht : 0 < t) (h : |v-t*f| ≤ e) :
    f ≤ (v+e)/t := by rw [le_div_iff₀ ht]; nlinarith [(abs_le.mp h).1]
theorem large_c_kinetic {e v : ℝ} (he : 0 ≤ e) (h : v ≤ 10) (hv : 0 ≤ v) :
    2*(1-5*e)*v ≤ v*(2-e*v) := by nlinarith [mul_nonneg (mul_nonneg he hv) (show 0 ≤ 10-v by linarith)]
theorem large_c_outer {e : ℝ} (he : e ≤ 1/80) :
    0 ≤ 10*(2-e*10)/4-4+2*e*10 := by linarith
theorem large_c_gap : (1-5/80:ℝ)*(14/5)-4+3-5.052/80 > 1.56 := by norm_num
theorem alpha_seam : alpha (1580/6341)=400/6141 := by
  have h : √(1-(1580/6341:ℝ)^2)=6141/6341 := by
    rw [show (1-(1580/6341:ℝ)^2)=(6141/6341)^2 by norm_num]
    exact sqrt_sq (by norm_num)
  unfold alpha; rw [h]; norm_num
theorem d_floor {a d : ℝ} (hd : 0 ≤ d) (ha : 0 ≤ a) (hb : a ≤ 12/37)
    (h : d^2=1-a^2) : 35/37 ≤ d := by nlinarith
theorem k_ratio {d : ℝ} (hd : 35/37 ≤ d) : 2/((1+d)*d) ≤ 1369/1260 := by
  have hp : 0 < d := by linarith
  rw [div_le_iff₀ (by positivity)]
  nlinarith
theorem old_infrared_fails : 1.0282 < 2/((1+(35/37:ℝ))*(35/37)) := by norm_num
theorem alpha_cut {a d : ℝ} (hd : 35/37 ≤ d) (h : d^2=1-a^2) :
    2*a^2/((1+d)*d) ≤ 4/35 := by
  have hp : 0 < d := by linarith
  rw [alpha_of_d hp h, div_le_iff₀ hp]; linarith
theorem horizon {d a : ℝ} (hd : 0 < d) (h : d^2=1-a^2) :
    a^2/(1+d)=1-d := by rw [div_eq_iff (by positivity)]; nlinarith
theorem outer_phase {w d : ℝ} :
    2*(1-d)*w*2+4*w*d=4*w := by ring
theorem shifted_energy {a u Q s : ℝ} :
    (a*(Q-2)-6*u)/(2*s)=(a*Q-2*a-6*u)/(2*s) := by ring
theorem rescale_p {a u d : ℝ} (ha : 0 < a) (hd : 0 < d) (hu : 0 < u) :
    a/√(u*d) * (2/(1+d)*a*√(u/d)) = 2*a^2/((1+d)*d) := by
  rw [Real.sqrt_mul hu.le,Real.sqrt_div hu.le]
  have h1 := Real.sqrt_pos.mpr hu
  have h2 := Real.sqrt_pos.mpr hd
  field_simp
  nlinarith [Real.sq_sqrt hd.le]
theorem product_edge {p e α : ℝ} (h : e*p=α) (hp : p=0) : α=0 := by
  rw [← h,hp,mul_zero]
theorem positive_deformation {e p α : ℝ} (h : e*p=α) (hα : 0 < α) : p ≠ 0 := by
  intro hp; linarith [product_edge h hp]
theorem kappa_split {w r : ℝ} (hw : 0 < w) (hr : 0 < r) :
    1 < r/(4*w) ↔ 16*w^2 < r^2 := by
  rw [lt_div_iff₀ (by positivity)]
  constructor <;> intro h <;> nlinarith
theorem ray_real {e x y : ℝ} (he : 0 ≤ e) (hx : 0 ≤ x) :
    x^2+y^2 ≤ (x+e)^2+y^2 := by nlinarith
theorem ray_sign {x y p : ℝ} (hx : 0 ≤ x) (hy : y ≤ 0) (hp : 0 ≤ p) :
    2*x*y+p*y*(x^2+y^2) ≤ 0 := by
  have := mul_nonpos_of_nonpos_of_nonneg (mul_nonpos_of_nonneg_of_nonpos hp hy) (add_nonneg (sq_nonneg x) (sq_nonneg y))
  nlinarith [mul_nonpos_of_nonneg_of_nonpos hx hy]
theorem wrong_quadrant : (2:ℝ)*1*1+0*1*(1^2+1^2) > 0 := by norm_num
theorem ray_shift {e x y : ℝ} (he : 0 ≤ e) (hx : 0 ≤ x) :
    -( (e+x)^2+y^2 )+2*e*(e+x) ≤ (e+x)^2+y^2 := by nlinarith
theorem residual_div {r d q : ℝ} (hr : 0 < r) (hg : r^2 ≤ q) (hd : 0 ≤ d) :
    d*r^2/q ≤ d := by
  rw [div_le_iff₀ (by nlinarith : 0 < q)]
  exact mul_le_mul_of_nonneg_left hg hd
theorem bootstrap {D K E n : ℝ} (hK : K < n-1)
    (h : (n-1)*E ≤ D+K*E) : E ≤ D/(n-1-K) := by
  rw [le_div_iff₀ (by linarith)]; nlinarith
theorem log_cost {d e r : ℝ} (he : 0 < e) (k : ℕ) :
    d*e^(k+1)*(r/e)=r*(d*e^k) := by rw [pow_succ]; field_simp
theorem inner_bootstrap {V I J : ℝ} (h : V+I+J<1/2) :
    -2+J+(V+I)< -(3/2) := by linarith
theorem inner_integral {V I : ℝ} (h : 0 ≤ I) : (V+I)/(3/2) ≤ V/(3/2)+2*I := by linarith
theorem endpoint_credit {D s c : ℝ} (hs : 0 ≤ s) (hc : c ≤ 2) :
    D-s*(D+2) ≤ (1-s)*D-s*c := by nlinarith
theorem alpha_overlap : (400:ℝ)/6141 < 4/35 := by norm_num
end Axis
