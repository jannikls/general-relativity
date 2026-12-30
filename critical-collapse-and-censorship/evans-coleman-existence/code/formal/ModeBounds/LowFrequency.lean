module
public import ModeBounds.Ratios

/-!
The angular estimate for low frequencies. In the product below, P 0
denotes the field and P (j+1) its gradient at derivative order j.
Each step uses an angular ratio for P itself, separately from matter.
-/
@[expose] public section
namespace ModeBounds

noncomputable def downward (d : ℕ → ℝ) (k n : ℕ) : ℝ :=
  ∏ i ∈ Finset.range n, d (k-i)

theorem downward_bound {k n : ℕ} {P d : ℕ → ℝ} (hn : n ≤ k+1)
    (hd : ∀ i ≤ k, 0 ≤ d i) (hp : ∀ i ≤ k, P i ≤ d i * P (i+1)) :
    P (k+1-n) ≤ downward d k n * P (k+1) := by
  induction n with
  | zero => simp [downward]
  | succ n ih =>
    have h := hp (k-n) (by omega)
    rw [show k-n+1 = k+1-n by omega] at h
    rw [show k+1-(n+1) = k-n by omega]
    refine h.trans ((mul_le_mul_of_nonneg_left (ih (by omega)) (hd _ (by omega))).trans_eq ?_)
    rw [downward, downward, Finset.prod_range_succ]
    ring

/-- The order-j strain bounds the coefficient with j+1 hits on X.
The raw sphere norm inequality is the ordered Leibniz input. -/
noncomputable def transportFactor (k : ℕ) (M : ℝ) (d strain : ℕ → ℝ) : ℝ :=
  M * d k + ∑ j ∈ Finset.range k,
    (k.choose (j+1) : ℝ) * strain j * downward d k (j+1)

theorem transport_leibniz {k : ℕ} {P d strain : ℕ → ℝ} {M w ξ : ℝ} {s : ℂ}
    (cap : ‖s‖ ≤ M) (hd : ∀ i ≤ k, 0 ≤ d i)
    (hp : ∀ i ≤ k, P i ≤ d i * P (i+1)) (hP : ∀ i, 0 ≤ P i)
    (hs : ∀ i < k, 0 ≤ strain i)
    (raw : w ≤ ‖s‖ * P k + ∑ j ∈ Finset.range k,
      (k.choose (j+1) : ℝ) * strain j * P (k-j))
    (rounded : transportFactor k M d strain ≤ ξ) : w ≤ ξ * P (k+1) := by
  refine raw.trans (le_trans ?_ (mul_le_mul_of_nonneg_right rounded (hP _)))
  rw [transportFactor, add_mul, mul_assoc, Finset.sum_mul]
  refine add_le_add (mul_le_mul cap (hp k le_rfl) (hP k) ((norm_nonneg _).trans cap)) ?_
  apply Finset.sum_le_sum
  intro i hi
  have hi' := Finset.mem_range.mp hi
  rw [mul_assoc ((k.choose (i+1) : ℝ) * strain i)]
  have h := downward_bound (k := k) (n := i+1) (by omega) hd hp
  rw [show k+1-(i+1) = k-i by omega] at h
  exact mul_le_mul_of_nonneg_left h (mul_nonneg (by positivity) (hs i hi'))

/-- The matrix adds t times the square of V - x P₁ and subtracts
t ξ² on all gradient slots. -/
theorem transport_penalty {t w ξ P : ℝ} (ht : 0 ≤ t) (hw : 0 ≤ w)
    (bound : w ≤ ξ * P) : t*w^2 - t*ξ^2*P^2 ≤ 0 := by
  have h := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hw bound 2) ht
  rw [mul_pow, ← mul_assoc] at h
  exact sub_nonpos.mpr h

theorem transport_velocity {v w x P ξ : ℝ}
    (tri : v ≤ w + x*P) (bound : w ≤ ξ*P) : v ≤ (x+ξ)*P := by
  linarith

theorem hyp_increment {x y b : ℝ} (hb : 0 ≤ b) :
    (x+b)^2 + y^2 ≤ (Real.sqrt (x^2+y^2) + b)^2 := by
  have hs := Real.sq_sqrt (show 0 ≤ x^2+y^2 by positivity)
  have hx : x ≤ Real.sqrt (x^2+y^2) := le_of_sq_le_sq (by linarith [sq_nonneg y])
    (Real.sqrt_nonneg _)
  linarith [mul_le_mul_of_nonneg_right hx hb]

/-- At the previous order V, P and H are the velocity, gradient and
matter norms. At top order p is tangential, h contains all matter
and N is the full state. The permutation error is bounded by a N. -/
theorem low_transfer {V P H n x ξ δ lam a N p h : ℝ}
    (hv : 0 ≤ V) (hp : 0 ≤ P) (hH : 0 ≤ H) (hd : 0 ≤ δ)
    (hl : 0 ≤ lam) (ha : 0 ≤ a) (hn : 0 ≤ N)
    (state : n^2 = V^2 + P^2 + H^2)
    (vel : V ≤ (x+ξ)*P) (hyp : 1 + (x+ξ)^2 ≤ lam^2)
    (angularP : P ≤ δ*(p+a*N)) (angularH : H ≤ δ*h) :
    n ≤ δ*(Real.sqrt (lam^2*p^2 + h^2) + lam*a*N) := by
  apply le_of_sq_le_sq _ (by positivity)
  calc
    _ ≤ (1+(x+ξ)^2)*P^2 + H^2 := by
      have t := pow_le_pow_left₀ hv vel 2
      rw [mul_pow] at t
      linarith
    _ ≤ lam^2*P^2 + H^2 :=
      add_le_add_left (mul_le_mul_of_nonneg_right hyp (sq_nonneg P)) _
    _ ≤ lam^2*(δ*(p+a*N))^2 + (δ*h)^2 :=
      add_le_add (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hp angularP 2) (sq_nonneg _))
        (pow_le_pow_left₀ hH angularH 2)
    _ = δ^2*((lam*p+lam*a*N)^2 + h^2) := by ring
    _ ≤ δ^2*(Real.sqrt ((lam*p)^2 + h^2) + lam*a*N)^2 :=
      mul_le_mul_of_nonneg_left (hyp_increment (by positivity)) (sq_nonneg _)
    _ = _ := by rw [mul_pow lam p, mul_pow]

theorem low_young {f : ℝ} (hf : 0 < f) (N W : ℝ) :
    W*N ≤ f*N^2 + W^2/(4*f) := by
  rw [← sub_le_iff_le_add', le_div_iff₀ (by positivity : 0 < 4*f)]
  nlinarith [sq_nonneg (W-2*f*N)]

/-- If a square contains two lower factors, apply the coarse ratio
to just one. This includes squares of gauge and permutation errors. -/
theorem low_quadratic {c b n δ N : ℝ} (hb : 0 ≤ b) (hn : 0 ≤ n)
    (ratio : n ≤ δ*N) (charge : c ≤ b*n^2) : c ≤ (b*δ)*n*N := by
  calc
    _ ≤ b*n*n := by rw [mul_assoc, ← sq]; exact charge
    _ ≤ b*n*(δ*N) := mul_le_mul_of_nonneg_left ratio (mul_nonneg hb hn)
    _ = _ := by ring

/-- Only use this replacement for terms with a factor n from the
previous jet. T includes exactly one factor δ from this transfer.
No division by δ occurs, even at the centre. -/
theorem low_loss {ι : Type*} [Fintype ι] {c b : ι → ℝ} {n N δ lam a p h T f : ℝ}
    (hf : 0 < f) (hn : 0 ≤ N) (hd : 0 ≤ δ)
    (hb : ∀ i, 0 ≤ b i) (component : ∀ i, c i ≤ b i*n*N)
    (budget : (∑ i, b i)*δ ≤ T)
    (transfer : n ≤ δ*(Real.sqrt (lam^2*p^2 + h^2) + lam*a*N))
    (ha : 0 ≤ lam*a) :
    ∑ i, c i ≤ T*((f+lam*a)*N^2 + (lam^2*p^2+h^2)/(4*f)) := by
  let W := Real.sqrt (lam^2*p^2 + h^2)
  have hw : 0 ≤ W := Real.sqrt_nonneg _
  have hw2 : W^2 = lam^2*p^2+h^2 := Real.sq_sqrt (by positivity)
  have ht := (mul_nonneg (Finset.sum_nonneg (s := Finset.univ) (fun i _ ↦ hb i)) hd).trans budget
  calc
    _ ≤ ∑ i, b i*n*N := Finset.sum_le_sum fun i _ ↦ component i
    _ = (∑ i, b i)*n*N := by rw [Finset.sum_mul, Finset.sum_mul]
    _ ≤ (∑ i, b i)*(δ*(W+lam*a*N))*N :=
      mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left transfer
        (Finset.sum_nonneg fun i _ ↦ hb i)) hn
    _ = (∑ i, b i)*δ*((W+lam*a*N)*N) := by ring
    _ ≤ T*((W+lam*a*N)*N) := mul_le_mul_of_nonneg_right budget (by positivity)
    _ ≤ _ := by
      apply mul_le_mul_of_nonneg_left _ ht
      rw [← hw2]
      linarith [low_young hf N W]

/-- Outward rounding of the isotropic, tangential and matter losses
in the real matrix. Unrefined costs may remain in the base form. -/
theorem low_form {H err w N p h P ξ t T f lam a A B C : ℝ}
    (ht : 0 ≤ t) (hw : 0 ≤ w) (bound : w ≤ ξ*P)
    (loss : err ≤ T*((f+lam*a)*N^2 + (lam^2*p^2+h^2)/(4*f)))
    (iso : T*(f+lam*a) ≤ A) (tangent : T/(4*f)*lam^2 ≤ B) (matter : T/(4*f) ≤ C) :
    H + t*w^2 - t*ξ^2*P^2 - A*N^2 - B*p^2 - C*h^2 ≤ H - err := by
  have split : T*((f+lam*a)*N^2 + (lam^2*p^2+h^2)/(4*f)) =
      T*(f+lam*a)*N^2 + T/(4*f)*lam^2*p^2 + T/(4*f)*h^2 := by
    simp only [div_eq_mul_inv]
    ring
  rw [split] at loss
  linarith [transport_penalty ht hw bound, mul_le_mul_of_nonneg_right iso (sq_nonneg N),
    mul_le_mul_of_nonneg_right tangent (sq_nonneg p), mul_le_mul_of_nonneg_right matter (sq_nonneg h)]

/-- Include the positive gauge insertion G in the sum of charges.
The conclusion is exactly the sphere input to multiplier_core. -/
theorem low_matrix {ι : Type*} [Fintype ι] {c b : ι → ℝ}
    {H G err n N δ lam a p h T f w P ξ t A B C : ℝ}
    (hf : 0 < f) (hn : 0 ≤ N) (hd : 0 ≤ δ)
    (hb : ∀ i, 0 ≤ b i) (component : ∀ i, c i ≤ b i*n*N)
    (budget : (∑ i, b i)*δ ≤ T)
    (transfer : n ≤ δ*(Real.sqrt (lam^2*p^2 + h^2) + lam*a*N))
    (ha : 0 ≤ lam*a) (charged : err + G ≤ ∑ i, c i)
    (ht : 0 ≤ t) (hw : 0 ≤ w) (bound : w ≤ ξ*P)
    (iso : T*(f+lam*a) ≤ A) (tangent : T/(4*f)*lam^2 ≤ B) (matter : T/(4*f) ≤ C)
    (matrix : MatrixBound (N^2)
      (H + G + t*w^2 - t*ξ^2*P^2 - A*N^2 - B*p^2 - C*h^2)) :
    MatrixBound (N^2) (H - err) := by
  have loss := charged.trans (low_loss hf hn hd hb component budget transfer ha)
  apply matrix.weaken
  exact (low_form (H := H + G) ht hw bound loss iso tangent matter).trans_eq (by ring)

end ModeBounds
