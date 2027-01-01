import MB
open Real Filter Topology
namespace Families

theorem seed_product (P Q d : ℝ) (hp : d < P) (hq : Q = d*(P+1)/(P-d)) :
    P*Q = d*(P+Q+1) := by
  rw [eq_div_iff (by linarith : P-d ≠ 0)] at hq
  linarith

theorem seed_min (P Q d h : ℝ) (hd : 0 < d) (he : P*Q = d*h^2)
    (hs : h^2 = P+Q+1) (hh : 1 < h) : 2*√d*h ≤ h^2-1 := by
  apply le_of_sq_le_sq _ (by nlinarith)
  rw [mul_pow, mul_pow, sq_sqrt hd.le]
  nlinarith [sq_nonneg (P-Q), congrArg (fun z : ℝ => z^2) (show h^2-1 = P+Q by linarith)]

theorem seed_root (p q h : ℝ) (hp : 0 < p) (hq : 0 < q) (hh : 1 < h)
    (hr : p^2 = q^2+1) (he : 2*q*h ≤ h^2-1) : p+q ≤ h := by
  have : q < h := by nlinarith
  nlinarith

theorem seed_mass (h p q : ℝ) (hp : 0 < p) (hq : 0 < q)
    (he : 2*q*h ≤ h^2-1) (hh : p+q ≤ h) :
    q^2*(p+q)*h ≤ ((h^2-1)/2)^2 := by
  have h0 : 0 < h := by linarith
  calc _ ≤ q^2*h*h := by gcongr
       _ = (q*h)^2 := by ring
       _ ≤ _ := pow_le_pow_left₀ (by positivity) (by linarith) 2

theorem boost_amgm (a b : ℝ) : 2*a*b-1 ≤ 1+(a^2-1)+(b^2-1) := by
  nlinarith [sq_nonneg (a-b)]

theorem boost_small (P Q z : ℝ) (hz : 1 ≤ z) (hp : 0 < P) (hq : 0 < Q)
    (hc : P ≤ 3*Q) : ((P+Q)/2)^2*z ≤ ((P+Q*(2*z-1))/2)^2 := by
  have := mul_nonneg (sub_nonneg.mpr hz) (mul_nonneg (by linarith : 0 ≤ 3*Q-P)
    (by linarith : 0 ≤ P+Q))
  nlinarith [sq_nonneg (Q*(z-1))]

theorem boost_large (P Q z : ℝ) (hz : 1 ≤ z) (hq : 0 < Q)
    (hc : 3*Q ≤ P) : P*Q*z ≤ ((P+Q*(2*z-1))/2)^2 := by
  have := mul_nonneg (mul_nonneg hq.le (by linarith : 0 ≤ z)) (by linarith : 0 ≤ P-2*Q)
  nlinarith [sq_nonneg (P-Q-2*Q*z)]

theorem grs_mass (P Q p q h z M : ℝ) (hp : 0 < p) (hq : 0 < q)
    (hP : 0 < P) (hQ : 0 < Q) (hz : 1 ≤ z) (he : P*Q = q^2*h^2)
    (hs : h^2 = P+Q+1) (hh : p+q ≤ h) (hl : 2*q*h ≤ h^2-1)
    (hm : (P+Q*(2*z-1))/2 ≤ M) : q^2*(p+q)*h*z ≤ M^2 := by
  have h0 : 0 < h := by linarith
  have hz0 : 0 < z := by linarith
  refine le_trans ?_ (pow_le_pow_left₀ (by nlinarith) hm 2)
  rcases le_total P (3*Q) with c | c
  · have s := seed_mass h p q hp hq hl hh
    rw [show h^2-1 = P+Q by linarith] at s
    exact (mul_le_mul_of_nonneg_right s hz0.le).trans (boost_small P Q z hz hP hQ c)
  · refine le_trans ?_ (boost_large P Q z hz hQ c)
    rw [he, sq h]
    calc _ ≤ q^2*h*h*z := by gcongr
         _ = _ := by ring

/-- Two independent boost coshes, including the zero-boost boundary. -/
theorem grs_spin (P Q p a b : ℝ) (hp : 2 ≤ p) (hP : p^2-1 < P)
    (hQ : Q = (p^2-1)*(P+1)/(P-(p^2-1))) (ha : 1 ≤ a) (hb : 1 ≤ b) :
    p*√((p^2-1)*P*Q)*a*b/((P+Q*(a^2+b^2-1))/2)^2 ≤ p/(p+√(p^2-1)) := by
  have hd : 0 < p^2-1 := by nlinarith
  have hp0 : 0 < p := by linarith
  have hP0 : 0 < P := by linarith
  have hQ0 : 0 < Q := by rw [hQ]; exact div_pos (by positivity) (by linarith)
  set q := √(p^2-1)
  set h := √(P+Q+1)
  have hq : 0 < q := by positivity
  have hh0 : 0 < h := by positivity
  have hq2 : q^2 = p^2-1 := sq_sqrt hd.le
  have h2 : h^2 = P+Q+1 := sq_sqrt (by positivity)
  have hh : 1 < h := by nlinarith
  have he := seed_product P Q _ hP hQ
  rw [← h2] at he
  have hl := seed_min P Q _ h hd he h2 hh
  have hr := seed_root p q h hp0 hq hh (by linarith) hl
  have heq : P*Q = q^2*h^2 := by rw [hq2]; exact he
  have hz : 1 ≤ a*b := by nlinarith
  have hm : (P+Q*(2*(a*b)-1))/2 ≤ (P+Q*(a^2+b^2-1))/2 := by
    nlinarith [mul_le_mul_of_nonneg_left (boost_amgm a b) hQ0.le]
  have hM : 0 < (P+Q*(a^2+b^2-1))/2 := by
    have : 0 < a^2+b^2-1 := by nlinarith
    positivity
  have s := grs_mass P Q p q h _ _ hp0 hq hP0 hQ0 hz heq h2 hr hl hm
  have rt : √((p^2-1)*P*Q) = q^2*h := by
    rw [mul_assoc, heq, ← hq2, show q^2*(q^2*h^2) = (q^2*h)^2 by ring, sqrt_sq (by positivity)]
  rw [rt, div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_le_mul_of_nonneg_left s hp0.le]

/-- Pull back a fibre metric by dz -> dz + b dy. -/
theorem shear_det (A B C b : ℝ) :
    (A+2*b*B+b^2*C)*C-(B+b*C)^2 = A*C-B^2 := by ring

theorem shear_quadratic (A B C U V b : ℝ) :
    C*(U+b*V)^2-2*(B+b*C)*(U+b*V)*V+(A+2*b*B+b^2*C)*V^2 =
    C*U^2-2*B*U*V+A*V^2 := by ring

theorem time_shift (A B C U V t : ℝ) :
    (C*(U+t*B)^2-2*B*(U+t*B)*(V+t*C)+A*(V+t*C)^2) =
    (C*U^2-2*B*U*V+A*V^2)+(A*C-B^2)*(2*t*V+t^2*C) := by ring

theorem flow_lattice (n R P i : ℝ) (hn : n ≠ 0) (hR : R ≠ 0) :
    2*π*n*R*(4*i*P/(n*R)) = i*(8*π*P) := by field_simp; ring

theorem radius_condition (k a m : ℝ) (hm : 0 < m) (_hk : 1 < k)
    (he : k^2*(a^2-m) = a^2) : a^2/m = k^2/(k^2-1) := by
  rw [div_eq_div_iff hm.ne' (by nlinarith)]; linarith

theorem mass_factor (a b s j : ℝ) (hj : j ≠ 0) (hs : s ≠ 0)
    (hb : b = a*j^2) :
    a^2+b^2-a*b*(s^2+1/s^2) = a*b*((j+1/j)^2-(s+1/s)^2) := by
  rw [hb]; field_simp; ring

theorem smooth_sum (a b j : ℝ) (hj : j ≠ 0) (hb : b = a*j^2) :
    (a+b)^2 = a*b*(j+1/j)^2 := by rw [hb]; field_simp; ring

theorem smooth_diff (a b j : ℝ) (hj : j ≠ 0) (hb : b = a*j^2) :
    (a-b)^2 = a*b*(j-1/j)^2 := by rw [hb]; field_simp; ring

theorem mass_diff (s j : ℝ) (hj : j ≠ 0) (hs : s ≠ 0) :
    (j+1/j)^2-(s+1/s)^2 = (j-1/j)^2-(s-1/s)^2 := by field_simp; ring

theorem spin_abs (a b C S : ℝ) (h : 0 ≤ a*C-b*S) (h' : b*C-a*S ≤ 0) :
    |a*C-b*S|+|b*C-a*S| = (a-b)*(C+S) := by
  rw [abs_of_nonneg h, abs_of_nonpos h']; ring

theorem spin_sign (a b C S : ℝ) (ha : 0 ≤ a) (_hb : 0 ≤ b) (hab : b ≤ a)
    (hS : 0 ≤ S) (hC : S ≤ C) (h : b*C ≤ a*S) :
    |a*C-b*S|+|b*C-a*S| = (a-b)*(C+S) := by
  apply spin_abs
  · exact sub_nonneg.mpr (mul_le_mul hab hC hS ha)
  · linarith

theorem boost_cs (a b c x y z : ℝ) :
    (a*b*c+x*y*z)^2 ≤ (a^2+x^2)*(b^2+y^2)*(c^2+z^2) := by
  have h : (a^2+x^2)*(b^2+y^2)*(c^2+z^2)-(a*b*c+x*y*z)^2 =
      (a*b*z-x*y*c)^2 + (a*y*c)^2 + (a*y*z)^2 + (x*b*c)^2 + (x*b*z)^2 := by ring
  exact sub_nonneg.mp (by rw [h]; positivity)

theorem triple_mean (A B C : ℝ) (hA : 0 ≤ A) (hB : 0 ≤ B) (hC : 0 ≤ C) :
    27*(A*B*C) ≤ (A+B+C)^3 := by
  nlinarith [mul_nonneg hA (sq_nonneg (B-C)), mul_nonneg hB (sq_nonneg (A-C)),
    mul_nonneg hC (sq_nonneg (A-B)), mul_nonneg (by linarith : 0 ≤ A+B+C) (sq_nonneg (A-B)),
    mul_nonneg (by linarith : 0 ≤ A+B+C) (sq_nonneg (B-C)), mul_nonneg (by linarith : 0 ≤ A+B+C) (sq_nonneg (A-C))]

theorem boost_sum_bound (a b c x y z : ℝ) :
    27*(a*b*c+x*y*z)^2 ≤ (a^2+x^2+(b^2+y^2)+(c^2+z^2))^3 := by
  have h := triple_mean (a^2+x^2) (b^2+y^2) (c^2+z^2) (by positivity) (by positivity) (by positivity)
  linarith [boost_cs a b c x y z]

theorem mp_antitone (h k : ℝ) (hk : 1 < k) (hle : k ≤ h) :
    h^2/(h^2-1) ≤ k^2/(k^2-1) := by
  rw [div_le_div_iff₀ (by nlinarith) (by nlinarith)]; nlinarith

theorem absolute_ceiling (a b C S E m h k : ℝ)
    (he : 0 < E) (hm : 0 < m) (hk : 1 < k) (hle : k ≤ h)
    (hs : |a*C-b*S|+|b*C-a*S| = (a-b)*(C+S))
    (hr : (a-b)^2/m = h^2/(h^2-1)) (ham : 27*(C+S)^2 ≤ E^3) :
    27*(|a*C-b*S|+|b*C-a*S|)^2/(m*E^3) ≤ k^2/(k^2-1) := by
  refine le_trans ?_ (mp_antitone h k hk hle)
  rw [← hr, hs, mul_pow, div_le_div_iff₀ (by positivity) hm]
  nlinarith [mul_le_mul_of_nonneg_left ham (by positivity : 0 ≤ (a-b)^2*m)]

theorem root_ratio (k χ : ℝ) (hk : 1 < k) (h : χ^2 ≤ k^2/(k^2-1)) :
    χ ≤ k/√(k^2-1) := by
  have : 0 < k^2-1 := by nlinarith
  apply le_of_sq_le_sq _ (by positivity)
  rwa [div_pow, sq_sqrt this.le]

theorem mp_limit (k : ℝ) (hk : 1 < k) :
    Tendsto (fun t : ℝ => 27*(k^2/(k^2-1))*(1+t)^2/(3+4*t)^3)
      (𝓝[>] 0) (𝓝 (k^2/(k^2-1))) := by
  have : 0 < k^2-1 := by nlinarith
  have c : ContinuousAt (fun t : ℝ => 27*(k^2/(k^2-1))*(1+t)^2/(3+4*t)^3) 0 := by
    fun_prop (disch := norm_num)
  convert c.continuousWithinAt.tendsto (s := Set.Ioi (0 : ℝ)) using 2
  norm_num

theorem tube_unbounded (N R : ℝ) (hR : 0 < R) :
    ∃ Q : ℝ, 0 < Q ∧ N < √(27*Q/(64*R^2)) := by
  refine ⟨64*R^2*(N^2+1)/27, by positivity, ?_⟩
  rw [show 27*(64*R^2*(N^2+1)/27)/(64*R^2) = N^2+1 by field_simp]
  nlinarith [sq_sqrt (by positivity : 0 ≤ N^2+1), sqrt_nonneg (N^2+1)]

end Families
