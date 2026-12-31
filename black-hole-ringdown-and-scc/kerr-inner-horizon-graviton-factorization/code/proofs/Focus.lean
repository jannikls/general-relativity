import Mathlib
open Real Filter Topology
namespace Focus

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

omit [NormedSpace ℝ E] in
/-- Pullback variation in a transported frame. -/
theorem move (metric drag displacement : E) :
    (metric + drag) + (displacement - drag) = metric + displacement := by abel

theorem transport (s t F : ℝ → E) (k : ℝ)
    (hs : ∀ v, HasDerivAt s (F v - k • s v) v)
    (ht : ∀ v, HasDerivAt t (F v - k • t v) v) (v : ℝ) :
    s v - t v = exp (-k*v) • (s 0 - t 0) := by
  let g : ℝ → E := fun x => exp (k*x) • (s x - t x)
  have hg (x : ℝ) : HasDerivAt g 0 x := by
    have h : HasDerivAt (fun y : ℝ => k*y) k x := by
      simpa using (hasDerivAt_id x).const_mul k
    have H := h.exp.smul ((hs x).sub (ht x))
    convert H using 1
    simp only [Pi.sub_apply]
    module
  have H := is_const_of_deriv_eq_zero (fun x => (hg x).differentiableAt)
    (fun x => (hg x).deriv) v 0
  simp only [g, mul_zero, exp_zero, one_smul] at H
  rw [← H, smul_smul, ← exp_add, neg_mul, neg_add_cancel, exp_zero, one_smul]

omit [NormedSpace ℝ E] in
theorem square_bound (s t : E) (B : ℝ) (hb : ‖s‖ ≤ B) :
    |‖s‖^2 - ‖t‖^2| ≤ ‖s - t‖ * (2*B + ‖s - t‖) := by
  rw [sq_sub_sq, abs_mul, abs_of_nonneg (add_nonneg (norm_nonneg s) (norm_nonneg t))]
  have e : ‖t‖ ≤ ‖s‖ + ‖s - t‖ := by
    simpa [norm_sub_rev t s] using norm_le_insert' t s
  rw [mul_comm (‖s‖ + ‖t‖)]
  exact mul_le_mul (abs_norm_sub_norm_le s t) (by linarith)
    (by positivity) (norm_nonneg _)

theorem leading (s t F : ℝ → E) (k B : ℝ) (hk : 0 < k)
    (hs : ∀ v, HasDerivAt s (F v - k • s v) v)
    (ht : ∀ v, HasDerivAt t (F v - k • t v) v)
    (hb : ∀ᶠ v in atTop, ‖s v‖ ≤ B) :
    Tendsto (fun v => ‖s v‖^2 - ‖t v‖^2) atTop (𝓝 0) := by
  have he : Tendsto (fun x : ℝ => exp (-k*x)) atTop (𝓝 0) := by
    have a : Tendsto (fun x : ℝ => k*x) atTop atTop := tendsto_id.const_mul_atTop hk
    simpa [Function.comp_def, neg_mul] using tendsto_exp_neg_atTop_nhds_zero.comp a
  have hd : Tendsto (fun v => ‖s v - t v‖) atTop (𝓝 0) := by
    have eq (v : ℝ) : ‖s v - t v‖ = exp (-k*v)*‖s 0 - t 0‖ := by
      rw [transport s t F k hs ht v, norm_smul, Real.norm_eq_abs, abs_of_pos (exp_pos _)]
    rw [show (fun v => ‖s v - t v‖) = (fun v => exp (-k*v)*‖s 0 - t 0‖) from funext eq]
    simpa using he.mul_const ‖s 0 - t 0‖
  have lim : Tendsto (fun v => ‖s v - t v‖ * (2*B + ‖s v - t v‖)) atTop (𝓝 0) := by
    simpa using hd.mul (hd.const_add (2*B))
  apply squeeze_zero_norm' _ lim
  filter_upwards [hb] with v hv
  simpa only [Real.norm_eq_abs] using square_bound (s v) (t v) B hv

theorem affine (S k V : ℝ) (hV : V ≠ 0) :
    V^2 * (S / (k*|V|))^2 = S^2 / k^2 := by
  rw [div_pow, mul_pow, sq_abs]
  by_cases hk : k = 0
  · simp [hk]
  field_simp

theorem np (p q : ℝ) :
    p^2 + q^2 + q^2 + (-p)^2 = 2 * (p^2 + q^2) := by ring

/-- Equator, ingoing Kerr. k1,k2 are the mixed principal rates per unit normal speed. -/
def k1 (r : ℚ) := 1/r
def k2 (r a : ℚ) := (r-a^2/r^2)/(r^2+a^2+2*a^2/r)
def naive (r a : ℚ) := (k1 r-k2 r a)^2/2

theorem jet : let a : ℚ := 4/5
              let r : ℚ := 2/5
              r^2 - 2*r + a^2 = 0 ∧ naive r a = 289/50 ∧ 0 < naive r a := by
  norm_num [naive, k1, k2]

theorem displacement (u v α : ℝ) : (u + α - α - (v + α - α))^2 = (u-v)^2 := by ring

theorem exterior (A B r c h z : ℝ) (hr : r ≤ 1) (hc : 1 ≤ c) (hh : 0 ≤ h)
    (ha : 0 ≤ A) (hb : 0 ≤ B) (hz : |z| ≤ r*A*B) :
    (A^2 + B^2)*(1-h) ≤ A^2*(r^2*c + (1-r^2)) + B^2*c + 2*z*h := by
  have q : r*A*B ≤ A*B := by
    simpa using mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right hr ha) hb
  have q1 : 0 ≤ (A-B)^2*h := by positivity
  have q2 : 0 ≤ (z+A*B)*h := mul_nonneg (by linarith [(abs_le.mp hz).1]) hh
  have q3 : 0 ≤ (A^2*r^2+B^2)*(c-1) := mul_nonneg (by positivity) (by linarith)
  nlinarith

theorem occupation (p n thermal : ℝ) (hn : 0 ≤ n) :
    -(|p| * thermal) ≤ |p| * (n - thermal) := by
  nlinarith [mul_nonneg (abs_nonneg p) hn]

theorem cost (band rest G charge : ℝ) (h : G = band+rest)
    (hr : -charge ≤ rest) : band-charge ≤ G := by linarith

theorem join (low far strip G b d f : ℝ) (h : G = low + far + strip)
    (hl : b ≤ low) (hf : -f ≤ far) (hs : -d ≤ strip) (hm : d+f < b) :
    0 < G := by linarith

theorem domination (G m e : ℝ) (hg : 0 < G) (h : |m| ≤ e*G) (he : e < 1) :
    0 < G+m := by nlinarith [(abs_le.mp h).1]

theorem geometric (a q : ℝ) (hq : 0 ≤ q) (hl : q < 1) :
    HasSum (fun n : ℕ => a * q^n) (a / (1-q)) := by
  simpa [div_eq_mul_inv] using (hasSum_geometric_of_lt_one hq hl).mul_left a

theorem floor900 (low far strip G : ℝ) (h : G = low + far + strip)
    (hl : 356/10000 ≤ low) (hf : -(1/1000000) ≤ far) (hs : -(35/1000) ≤ strip) :
    0 < G :=
  join low far strip G (356/10000) (35/1000) (1/1000000) h hl hf hs (by norm_num)
/-- Here u^2 is n_X, v^2 is 1+n_X. z is the signed interference term.
    The extra channel e is nonnegative, including for superradiance. -/
theorem same_sign (A B r u v z e : ℝ)
    (hv : v^2 = 1+u^2) (hz : -2*u*v*r*A*B ≤ z) (he : 0 ≤ e) :
    0 ≤ B^2 + u^2*(r^2*A^2+B^2) + z + e := by
  nlinarith [sq_nonneg (v*B-u*r*A), congrArg (fun x : ℝ => x*B^2) hv]

theorem opposite_sign (A B r u v z : ℝ)
    (hv : v^2 = 1+u^2) (hz : -2*u*v*r*A*B ≤ z) (hr : r^2 ≤ 1) :
    0 ≤ A^2 + u^2*(r^2*A^2+B^2) + z := by
  nlinarith [sq_nonneg (v*r*A-u*B), congrArg (fun x : ℝ => x*r^2*A^2) hv,
    mul_le_mul_of_nonneg_right hr (sq_nonneg A)]

theorem weights (K D C : ℝ) (hk : K ≠ 0) (hd : 0 < D) (hc : C ≠ 0) :
    (16*K*(D+K^2)*(D+4*K^2)/(D^2*C)) / (1/(K*(4*K^2+D)))
    = D^2 * (1+4*K^2/D)^2 * (4*K^2/D) * (4+4*K^2/D) / C := by
  have b : 4*K^2+D ≠ 0 := by positivity
  field_simp
  ring

theorem cert_budget : (128/9 : ℚ)*(6/5)*(1/20000)*(1/(6*4^6)) < 1/1000000 := by
  norm_num
end Focus
#print axioms Focus.move
#print axioms Focus.transport
#print axioms Focus.square_bound
#print axioms Focus.leading
#print axioms Focus.affine
#print axioms Focus.np
#print axioms Focus.jet
#print axioms Focus.displacement
#print axioms Focus.exterior
#print axioms Focus.occupation
#print axioms Focus.cost
#print axioms Focus.join
#print axioms Focus.domination
#print axioms Focus.geometric
#print axioms Focus.floor900
#print axioms Focus.same_sign
#print axioms Focus.opposite_sign
#print axioms Focus.weights
#print axioms Focus.cert_budget
