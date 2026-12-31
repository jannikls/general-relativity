import Mathlib
open Real Finset
namespace Memory
set_option maxHeartbeats 800000

/-- Eliminate the shear and symplectic normalization, with G and hbar explicit. -/
theorem coefficient (G h L F W n c : ℝ) (hp : 0 < G) (hh : 0 < h) (hw : 0 < W)
    (hc : W * c^2 = 2 * (16 * π * G * F)^2)
    (hn : 32 * π^2 * G * h * n = c^2 * L) :
    n = 16 * G * F^2 * L / (h * W) := by
  have hp' := Real.pi_pos
  apply (eq_div_iff (by positivity : h*W ≠ 0)).2
  apply mul_left_cancel₀ (show 32 * π^2 * G ≠ 0 by positivity)
  linear_combination W * hn + L * hc

theorem spectrum (l : ℝ) (hl : 2 ≤ l) :
    l^4 ≤ (l-1)*l*(l+1)*(l+2) ∧
    (l^2+l-2)^2 ≤ (l-1)*l*(l+1)*(l+2) := by
  constructor
  · have h : 0 ≤ l * ((2*l+3)*(l-2)+4) := by
      have : 0 ≤ l := by linarith
      have : 0 ≤ l-2 := by linarith
      positivity
    linarith
  · nlinarith

theorem tile (l : ℝ) :
    (l^2+l-2) - (2*l+1)/2 = l^2-5/2 ∧
    (l^2+l-2) + (2*l+1)/2 = (l+1)^2-5/2 := by
  constructor <;> ring

/-- A finite Gibbs inequality. We allow a subprobability reference. -/
theorem gibbs {ι : Type} (s : Finset ι) (p q : ι → ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (hq : ∀ i ∈ s, 0 < q i)
    (one : ∑ i ∈ s, p i = 1) (sub : ∑ i ∈ s, q i ≤ 1) :
    ∑ i ∈ s, -(p i * log (p i)) ≤ ∑ i ∈ s, -(p i * log (q i)) := by
  have h : ∑ i ∈ s, (-(p i * log (p i)) - -(p i * log (q i))) ≤
      ∑ i ∈ s, (q i - p i) := by
    refine sum_le_sum ?_
    intro i hi
    have a := hp i hi
    have b := hq i hi
    have c := Real.log_le_sub_one_of_pos (div_pos b a)
    rw [Real.log_div b.ne' a.ne'] at c
    have d := mul_le_mul_of_nonneg_left c a.le
    rw [mul_sub, mul_sub, mul_div_cancel₀ _ a.ne', mul_one] at d
    linarith
  rw [sum_sub_distrib, sum_sub_distrib, one] at h
  linarith

theorem shell (z : ℝ) (hu : z < 1) :
    (1+z)/(1-z)^2 ≤ (1/(1-z))^3 := by
  have : 0 < 1-z := by linarith
  rw [div_pow, div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [sq_nonneg (z*(1-z))]

theorem log_cost (k : ℕ) :
    log (1+(8:ℝ)^k) ≤ 3*(k:ℝ)+1 ∧ log (1+1/(8:ℝ)^k) ≤ 1/(8:ℝ)^k := by
  constructor
  · have a : (1:ℝ) ≤ 8^k := one_le_pow₀ (by norm_num)
    have b := Real.log_le_log (by positivity : (0:ℝ) < 1+8^k)
      (show (1:ℝ)+8^k ≤ 2*8^k by linarith)
    rw [Real.log_mul (by norm_num) (by positivity), Real.log_pow] at b
    have c := Real.log_le_sub_one_of_pos (show (0:ℝ)<2 by norm_num)
    have d : log 8 = 3 * log 2 := by
      rw [show (8:ℝ) = 2^3 by norm_num, Real.log_pow]; norm_num
    rw [d] at b
    nlinarith [(show 0 ≤ (k:ℝ) by positivity)]
  · linarith [Real.log_le_sub_one_of_pos (show (0:ℝ)<1+1/8^k by positivity)]

/-- The two estimates are the scaled Gibbs bounds at t=2^k and t=2^(-k).
    B is the first moment coefficient divided by R, D the count times R^2. -/
noncomputable def budget (B D : ℝ) (k : ℕ) : ℝ :=
  (B*(6*k+8)+6*D)/2^k + (4*B/3+D*(12*k+8))/4^k

theorem pair_bound (B D : ℝ) (b : 0 ≤ B) (d : 0 ≤ D) (k : ℕ)
    (hi lo : ℝ)
    (h : hi ≤ B/2^k * log (1+8^k) + 3*D*4^k * log (1+1/8^k))
    (l : lo ≤ B*2^k * log (1+1/8^k) + 3*D/4^k * log (1+8^k)) :
    hi+lo ≤ budget B D k - budget B D (k+1) := by
  obtain ⟨p,q⟩ := log_cost k
  refine le_trans (add_le_add (h.trans (add_le_add
    (mul_le_mul_of_nonneg_left p (by positivity))
    (mul_le_mul_of_nonneg_left q (by positivity)))) (l.trans (add_le_add
    (mul_le_mul_of_nonneg_left q (by positivity))
    (mul_le_mul_of_nonneg_left p (by positivity))))) ?_
  apply le_of_eq
  unfold budget
  simp only [pow_succ, Nat.cast_add, Nat.cast_one]
  rw [show (8:ℝ)^k = 2^k * 4^k by rw [← mul_pow]; norm_num]
  field_simp
  ring

theorem finite_ceiling (B D : ℝ) (b : 0 ≤ B) (d : 0 ≤ D)
    (hi lo : ℕ → ℝ) (n : ℕ)
    (h : ∀ k, hi k ≤ B/2^k * log (1+8^k) + 3*D*4^k * log (1+1/8^k))
    (l : ∀ k, lo k ≤ B*2^k * log (1+1/8^k) + 3*D/4^k * log (1+8^k)) :
    ∑ k ∈ range n, (hi k+lo k) ≤ 28/3*B+14*D := by
  have a : ∑ k ∈ range n, (hi k+lo k) ≤
      ∑ k ∈ range n, (budget B D k - budget B D (k+1)) :=
    sum_le_sum (fun k _ => pair_bound B D b d k _ _ (h k) (l k))
  rw [sum_range_sub' ] at a
  have u : 0 ≤ budget B D n := by unfold budget; positivity
  have z : budget B D 0 = 28/3*B + 14*D := by unfold budget; norm_num; ring
  linarith

theorem dyadic_cube (H D X : ℝ) (h0 : 0 ≤ H) (e : D^3 = 32^2*X)
    (a : H ≤ 28/3*(3*D)+14*D) : H^3 ≤ 42^3*32^2*X := by
  have t : H ≤ 42*D := by linarith
  calc H^3 ≤ (42*D)^3 := by gcongr
       _ = _ := by rw [mul_pow,e]; ring

theorem charge_variance (v : ℝ) (hv : v^2 ≤ 1) :
    16*v^4/5 + 16*v^2/3 ≤ 9 := by nlinarith [sq_nonneg v, mul_le_mul_of_nonneg_left hv (sq_nonneg v)]

theorem kerr (x : ℝ) (hx : x^2 ≤ 1) :
    1/2 ≤ (1+√(1-x^2))/2 ∧ (1+√(1-x^2))/2 ≤ 1 := by
  constructor
  · linarith [Real.sqrt_nonneg (1-x^2)]
  · nlinarith [Real.sq_sqrt (sub_nonneg.mpr hx), sq_nonneg x]

theorem waiting (H S L U f : ℝ) (hs : 0 < S) (hu : 0 < U) (hf : 0 ≤ f)
    (target : f*S ≤ H) (bound : H^3 ≤ U^3*(S*L)) :
    f^3*S^2/U^3 ≤ L := by
  apply (div_le_iff₀ (by positivity : (0:ℝ)<U^3)).2
  apply le_of_mul_le_mul_left _ hs
  have d : (f*S)^3 ≤ H^3 := by gcongr
  linarith


theorem bump (d : ℝ) (hd : 0 < d) (hu : d ≤ 1) :
    2*π*4*(3*d^2-15*d+20)/(15*d) ≤ 32*π/(3*d) := by
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  have a : 3*d^2-15*d+20 ≤ 20 := by nlinarith
  linarith [mul_le_mul_of_nonneg_left a (show 0 ≤ π*d by positivity)]

/-- Scalar duality step for a collection of distinct jet pairs. -/
theorem separated (K X j q n : ℝ) (hk : 0 < K) (hj : 0 < j) (hn : 0 ≤ n)
    (cost : q ≤ j * (1024*π*K/3))
    (dual : 16*π*X*j^2 ≤ n*q*K^2) :
    j * (3*X/(64*K^3)) ≤ n := by
  have a := mul_le_mul_of_nonneg_left cost (show 0 ≤ n*K^2 by positivity)
  rw [← mul_div_assoc, div_le_iff₀ (by positivity)]
  apply le_of_mul_le_mul_left _ (show 0 < π*j by positivity)
  linarith

/-- Average product of overlap penalties on an independent bit cube. -/
theorem collision (u : ℝ) (K : ℕ) :
    (∑ A ∈ (range K).powerset, u^A.card) / 2^K = ((1+u)/2)^K := by
  have a := Finset.prod_one_add (s := range K) (f := fun _ => u)
  simp only [prod_const, card_range] at a
  rw [div_pow,a]

theorem gain (t : ℝ) (ht : 0 < t) : 0 < log (2/(1+exp (-t))) := by
  apply Real.log_pos
  rw [lt_div_iff₀ (by positivity)]
  linarith [Real.exp_lt_one_iff.mpr (show -t < 0 by linarith)]

theorem jets (K X : ℝ) (hk : 0 < K) (hx : 64*K^3 ≤ 3*X) :
    K * log (2/(1+exp (-1))) ≤ K * log (2/(1+exp (-(3*X/(64*K^3))))) := by
  have a : 1 ≤ 3*X/(64*K^3) := by rw [le_div_iff₀ (by positivity)]; linarith
  apply mul_le_mul_of_nonneg_left _ hk.le
  apply Real.log_le_log (by positivity)
  gcongr

/-- Consistency of packing a flat cell of side h, cost b, area A. -/
theorem cell_scaling (A B h b C r : ℝ) (hh : 0 < h)
    (pack : B*h^3 = A*b) (cr : r^3 = C^3*b^2) :
    (A/h^2*r)^3 = A*B^2*C^3 := by
  have p := congrArg (fun x : ℝ => x^2) pack
  field_simp
  linear_combination A^3 * cr - A*C^3 * p

/-- Cubic Holder for a finite sum via the scalar Young inequality. -/
theorem young_cube (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    3*a*b^2 ≤ a^3+2*b^3 := by
  linarith [mul_nonneg (sq_nonneg (a-b)) (show 0 ≤ a+2*b by positivity)]

theorem continuous_cube (A D R U H X : ℝ) (h : 0 ≤ H) (hr : 0 < R)
    (ratio : A = 3*D*R^3) (mass : A^2 = 9*D*X) (d : 0 < D)
    (bound : H ≤ U*(2*A/R + 3*D*R^2)) :
    H^3 ≤ (9*U)^3*D^2*X := by
  have m : X = D*R^6 := by
    apply mul_left_cancel₀ (show 9*D ≠ 0 by positivity)
    rw [ratio] at mass
    linarith
  have t := pow_le_pow_left₀ h bound 3
  rw [m]; rw [ratio] at t
  apply t.trans
  apply le_of_eq
  field_simp
  ring


/-- Uniform two-sided estimate. T is the cube root of X.
    The hypotheses isolate the physical channel and entropy comparison steps. -/
theorem exponent (T H : ℝ) (ht : 8 ≤ T)
    (hi lo : ℕ → ℝ)
    (cover : ∀ ε : ℝ, 0 < ε → ∃ n : ℕ, H ≤ ε + ∑ k ∈ range n, (hi k+lo k))
    (h : ∀ k, hi k ≤ (3*(11*T))/2^k * log (1+8^k) + 3*(11*T)*4^k * log (1+1/8^k))
    (l : ∀ k, lo k ≤ (3*(11*T))*2^k * log (1+1/8^k) + 3*(11*T)/4^k * log (1+8^k))
    (pack : ∀ k : ℕ, 0 < k → (k:ℝ) * log (2/(1+exp (-(3*T^3/(64*(k:ℝ)^3))))) ≤ H) :
    T/8*log (2/(1+exp (-1))) ≤ H ∧ H ≤ 462*T := by
  have t : 0 < T := by linarith
  constructor
  · let k := ⌊T/4⌋₊
    have low : T/8 ≤ (k:ℝ) := by
      have e : T/4 < (k:ℝ)+1 := Nat.lt_floor_add_one _
      linarith
    have kp : 0 < (k:ℝ) := by linarith
    have up : (k:ℝ) ≤ T/4 := Nat.floor_le (by positivity)
    have h3 := pow_le_pow_left₀ kp.le up 3
    have hj := jets (k:ℝ) (T^3) kp (by linarith [show (0:ℝ) ≤ T^3 by positivity])
    have bp := pack k (by exact_mod_cast kp)
    exact (mul_le_mul_of_nonneg_right low (gain 1 (by norm_num)).le).trans (hj.trans bp)
  · by_contra! hbad
    obtain ⟨n,hn⟩ := cover ((H-462*T)/2) (by linarith)
    have a := finite_ceiling (3*(11*T)) (11*T) (by positivity) (by positivity) hi lo n h l
    linarith

theorem photon_residual (B k D : ℝ) (b : 1 ≤ B) (p : 0 ≤ k) (d : 0 < D)
    (mesh : 96 * B^7 * k ≤ D) :
    k * B * (8*B^4 + 16*B^6) * (4/D) ≤ 1 := by
  have r : 0 ≤ B := by linarith
  have u : B^4 ≤ B^6 := by exact pow_le_pow_right₀ b (by decide)
  rw [← mul_div_assoc, div_le_iff₀ d]
  linarith [mul_le_mul_of_nonneg_left u (show 0 ≤ k*B by positivity)]

theorem photon_tail (n : ℕ) :
    ∑ k ∈ range n, (2*((k:ℝ)+1)+1) / (((k:ℝ)+1)*(k+2))^2 = 1-1/((n:ℝ)+1)^2 := by
  induction n with
  | zero => norm_num
  | succ n ih =>
    rw [sum_range_succ, ih]
    push_cast
    field_simp
    ring

/-- For an orthogonal auxiliary analysis, a diagonal attenuation with
    shell weights bounded by the inverse squared cutoff is a contraction. -/
theorem attenuation {ι : Type} (s : Finset ι) (x w : ι → ℝ) (r : ℝ)
    (hw : ∀ i ∈ s, (r^2*w i)^2 ≤ 1) :
    ∑ i ∈ s, (r^2*w i*x i)^2 ≤ ∑ i ∈ s, (x i)^2 := by
  apply sum_le_sum
  intro i hi
  rw [mul_pow]
  simpa only [one_mul] using mul_le_mul_of_nonneg_right (hw i hi) (sq_nonneg (x i))

/-- The expected weighted samples after rotation have total first moment
    bounded by the square root of the number of nodes times the L1 bound. -/
theorem sample_cost {ι : Type} (s : Finset ι) (w : ι → ℝ) (a : ℝ)
    (hw : ∑ i ∈ s, w i ^ 2 = 1) :
    (∑ i ∈ s, w i * a)^2 ≤ (s.card:ℝ) * a^2 := by
  have t := Finset.sum_mul_sq_le_sq_mul_sq s w (fun _ => a)
  simpa [hw] using t

theorem band_gibbs (r R A D n cost H : ℝ) (hr : 0 < r) (ht : 0 < R)
    (hc : cost ≤ A/r) (hn : n ≤ D*r^2)
    (g : ∀ β : ℝ, 0 < β → H ≤ β*cost + 3*n*log (1/(1-exp (-β)))) :
    H ≤ A/r*log (1+(r/R)^3) + 3*D*r^2*log (1+1/(r/R)^3) := by
  let t := (r/R)^3
  have hp : 0 < t := by unfold t; positivity
  have h := Real.log_pos (show 1 < 1+t by linarith)
  have he : 1/(1-exp (-log (1+t))) = 1+1/t := by
    rw [Real.exp_neg,Real.exp_log (by linarith : 0 < 1+t)]
    have he' : (1:ℝ)-(1+t)⁻¹ = t/(1+t) := by field_simp; ring
    rw [he']
    field_simp; ring
  have u := g _ h
  rw [he,mul_comm (log (1+t))] at u
  have v : 0 ≤ log (1+1/t) := Real.log_nonneg (by simp [hp.le])
  apply u.trans
  exact add_le_add (mul_le_mul_of_nonneg_right hc h.le)
    (mul_le_mul_of_nonneg_right (show 3*n ≤ 3*D*r^2 by linarith) v)

/-- Exact conversion between the area-measure cell coefficient and S0 L. -/
theorem area_conversion (A B X S L : ℝ) (ha : A = 4*π) (hb : B^2=A*X)
    (hx : π^2*X=S*L) : A*B^2 = 16*S*L := by
  rw [hb,ha]
  linear_combination 16*hx

/-- A comparison lemma for passage from the finite-size cell brackets to
    a genuine asymptotic coefficient, formulated with explicit epsilons. -/
theorem cell_squeeze (H : ℝ → ℝ) (c : ℝ)
    (lower : ∀ ε : ℝ, 0 < ε → ∃ B, ∀ x ≥ B, c-ε ≤ H x)
    (upper : ∀ ε : ℝ, 0 < ε → ∃ a : ℝ, ∃ E : ℝ, ∃ B : ℝ,
      a ≤ c + ε ∧ E ≤ ε ∧ ∀ x ≥ B, H x ≤ a + E + ε) :
    Filter.Tendsto H Filter.atTop (nhds c) := by
  rw [Metric.tendsto_nhds]
  intro ε he
  obtain ⟨B,hB⟩ := lower (ε/4) (by linarith)
  obtain ⟨a,E,D,h1,h2,h3⟩ := upper (ε/4) (by linarith)
  filter_upwards [Filter.eventually_ge_atTop B,Filter.eventually_ge_atTop D] with x hx hy
  rw [Real.dist_eq,abs_lt]
  constructor <;> linarith [hB x hx,h3 x hy]

/-- At scale T with X=T^3, positive linear two-sided bounds force the
    log-log power limit. -/
theorem log_exponent (H : ℝ → ℝ) (a b : ℝ) (ha : 0 < a) (hb : 0 < b)
    (sand : ∀ t : ℝ, 8 ≤ t → a*t ≤ H t ∧ H t ≤ b*t) :
    Filter.Tendsto (fun t => log (H t) / log (t^3)) Filter.atTop (nhds (1/3)) := by
  have aux (c : ℝ) (hc : 0 < c) : Filter.Tendsto (fun t : ℝ => log (c*t)/log (t^3))
      Filter.atTop (nhds (1/3)) := by
    have d : Filter.Tendsto (fun t : ℝ => 3*log t) Filter.atTop Filter.atTop :=
      Real.tendsto_log_atTop.const_mul_atTop (by norm_num)
    have h := (tendsto_const_nhds (x := log c)).div_atTop d
    have e := h.add (tendsto_const_nhds (x := (1:ℝ)/3))
    rw [zero_add] at e
    apply e.congr'
    filter_upwards [Filter.eventually_gt_atTop (1:ℝ)] with t ht
    have lt := Real.log_pos ht
    simp only [Real.log_pow,Real.log_mul hc.ne' (by linarith : t ≠ 0)]
    push_cast
    field_simp
  apply tendsto_of_tendsto_of_tendsto_of_le_of_le' (aux a ha) (aux b hb)
  · filter_upwards [Filter.eventually_ge_atTop (8:ℝ)] with t ht
    have p : 0 < t := by linarith
    have q : 0 < log (t^3) := Real.log_pos (one_lt_pow₀ (by linarith) (by decide))
    exact div_le_div_of_nonneg_right (Real.log_le_log (by positivity) (sand t ht).1) q.le
  · filter_upwards [Filter.eventually_ge_atTop (8:ℝ)] with t ht
    have p : 0 < t := by linarith
    have q : 0 < log (t^3) := Real.log_pos (one_lt_pow₀ (by linarith) (by decide))
    exact div_le_div_of_nonneg_right (Real.log_le_log
      (lt_of_lt_of_le (by positivity) (sand t ht).1) (sand t ht).2) q.le

/-- All-scale log limit under the two dyadic channel bounds and binary
    packing. H is the entropy supremum as a function of X. -/
theorem optimal_power (H : ℝ → ℝ)
    (channels : ∀ t : ℝ, 8 ≤ t → ∃ hi lo : ℕ → ℝ,
      (∀ ε : ℝ, 0 < ε → ∃ n : ℕ, H (t^3) ≤ ε + ∑ k ∈ range n, (hi k+lo k)) ∧
      (∀ k, hi k ≤ (3*(11*t))/2^k * log (1+8^k) + 3*(11*t)*4^k * log (1+1/8^k)) ∧
      (∀ k, lo k ≤ (3*(11*t))*2^k * log (1+1/8^k) + 3*(11*t)/4^k * log (1+8^k)))
    (codes : ∀ t : ℝ, 8 ≤ t → ∀ k : ℕ, 0 < k →
      (k:ℝ) * log (2/(1+exp (-(3*t^3/(64*(k:ℝ)^3))))) ≤ H (t^3)) :
    Filter.Tendsto (fun t => log (H (t^3)) / log (t^3)) Filter.atTop (nhds (1/3)) := by
  apply log_exponent (fun t => H (t^3)) (log (2/(1+exp (-1)))/8) 462
    (div_pos (gain 1 (by norm_num)) (by norm_num)) (by norm_num)
  intro t ht
  obtain ⟨hi,lo,cover,high,low⟩ := channels t ht
  obtain ⟨a,b⟩ := exponent t (H (t^3)) ht hi lo cover high low (codes t ht)
  exact ⟨by linarith,b⟩

end Memory
#print axioms Memory.coefficient
#print axioms Memory.spectrum
#print axioms Memory.tile
#print axioms Memory.gibbs
#print axioms Memory.shell
#print axioms Memory.log_cost
#print axioms Memory.pair_bound
#print axioms Memory.finite_ceiling
#print axioms Memory.dyadic_cube
#print axioms Memory.charge_variance
#print axioms Memory.kerr
#print axioms Memory.waiting
#print axioms Memory.bump
#print axioms Memory.separated
#print axioms Memory.collision
#print axioms Memory.gain
#print axioms Memory.jets
#print axioms Memory.cell_scaling
#print axioms Memory.young_cube
#print axioms Memory.continuous_cube
#print axioms Memory.exponent
#print axioms Memory.photon_residual
#print axioms Memory.photon_tail
#print axioms Memory.attenuation
#print axioms Memory.sample_cost
#print axioms Memory.band_gibbs
#print axioms Memory.area_conversion
#print axioms Memory.cell_squeeze
#print axioms Memory.log_exponent
#print axioms Memory.optimal_power
