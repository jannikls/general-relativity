module
public import ModeBounds.Fourier
public import ModeBounds.Endpoints
public import Mathlib.Topology.MetricSpace.Contracting

/-!
Scalar shifted resolvent on upper disks, and an a posteriori bound on
an abstract complete normed tail space. The regular operator estimate
and the residual at zero are inputs in the chosen coordinates.
-/
@[expose] public section
namespace Reduction

/-- Two rational envelopes suffice for all the disks in the table. -/
theorem square_gap {y R d : ℝ} (hd : 0 ≤ d) (hu : d ≤ 1.481)
    (hR : R ≤ 614) (h0 : 0 ≤ R) (hy : R ≤ y)
    (hcase : R ≤ 560 ∨ 3250 ≤ y^2 - R^2) :
    (56+d*R)^2 < (313:ℝ)^2 + (d*y)^2 := by
  rcases hcase with h|h
  · have h1 : 0 ≤ y^2 - R^2 := by nlinarith
    have h2 := mul_le_mul hu h h0 (by norm_num)
    nlinarith only [h2, mul_nonneg (sq_nonneg d) h1]
  have h2 := mul_le_mul_of_nonneg_left hR hd
  nlinarith only [h2, mul_le_mul_of_nonneg_left h (sq_nonneg d),
    sq_nonneg (d-1.481), hu]

/-- λ is an eigenvalue at the point, μ its value at the frequency
center. Only the absolute slope and the sign of the central real part
are needed. Constant negative and zero eigenvalues take d = 0. -/
theorem shifted_gap {y R d : ℝ} (hd : 0 ≤ d) (hu : d ≤ 1.481)
    (hR : R ≤ 614) (h0 : 0 ≤ R) (hy : R ≤ y)
    (hcase : R ≤ 560 ∨ 3250 ≤ y^2 - R^2)
    {μ z : ℂ} (hre : μ.re ≤ 0) (him : μ.im^2 = (d*y)^2)
    (hp : ‖z-μ‖ ≤ d*R) {j : ℕ} (hj : 313 ≤ j) :
    56 < ‖(j:ℂ)-z‖ := by
  have hn : (313:ℝ) ≤ j := by exact_mod_cast hj
  have he : (313:ℝ)^2 ≤ ((j:ℝ) - μ.re)^2 := by nlinarith
  have hsq : (56+d*R)^2 < ‖(j:ℂ)-μ‖^2 := by
    rw [Complex.sq_norm, Complex.normSq_apply]
    simp only [Complex.sub_re, Complex.natCast_re, Complex.sub_im, Complex.natCast_im,
      zero_sub, neg_sq, ← sq, him]
    exact (square_gap hd hu hR h0 hy hcase).trans_le (add_le_add_left he _)
  have ht := norm_sub_le_norm_sub_add_norm_sub (j:ℂ) z μ
  have hc : 56+d*R < ‖(j:ℂ)-μ‖ := by nlinarith [norm_nonneg ((j:ℂ)-μ)]
  linarith

theorem divisor_bound {j : ℕ} {z : ℂ} (h : 56 < ‖(j:ℂ)-z‖) (v : ℂ) :
    ‖v / ((j:ℂ)-z)‖ ≤ ‖v‖ / 56 := by
  rw [norm_div]
  exact div_le_div_of_nonneg_left (norm_nonneg _) (by norm_num) h.le

theorem shortened_step {M θ : ℝ} (hθ : 0 < θ) (hu : θ ≤ 1) (n : ℕ) (hn : 1 ≤ n)
    (hm : 0 ≤ M) : θ^n*M ≤ θ*M := by
  apply mul_le_mul_of_nonneg_right _ hm
  simpa using pow_le_pow_of_le_one hθ.le hu hn

/-- Use a complete space in the norm in which the shifted inverse and
regular convolution are bounded. Φ(0) is the inverse applied to the
discarded residual. -/
theorem prefix_tail {X : Type*} [NormedAddCommGroup X] [CompleteSpace X]
    (Φ : X → X) {b r : ℝ} (hb : 0 ≤ b) (hc : b < 56)
    (resid : 56*‖Φ 0‖ ≤ r)
    (lip : ∀ x y, 56*‖Φ x - Φ y‖ ≤ b*‖x-y‖) :
    ∃ e, Φ e = e ∧ ‖e‖ ≤ r/(56-b) ∧ ∀ u, Φ u = u → u = e := by
  let K : NNReal := ⟨b/56, div_nonneg hb (by norm_num)⟩
  have h : ContractingWith K Φ := by
    refine ⟨?_, LipschitzWith.of_dist_le_mul fun x y ↦ ?_⟩
    · change b/56 < (1:ℝ)
      linarith
    simp only [dist_eq_norm]
    change ‖Φ x - Φ y‖ ≤ b/56*‖x-y‖
    linarith [lip x y]
  let e := ContractingWith.fixedPoint Φ h
  have he : Φ e = e := h.fixedPoint_isFixedPt
  refine ⟨e, he, ?_, fun _ hu ↦ h.fixedPoint_unique hu⟩
  apply (le_div_iff₀ (sub_pos.mpr hc)).mpr
  have hx := lip e 0
  rw [he, sub_zero] at hx
  linarith only [hx, resid, norm_sub_norm_le e (Φ 0)]

/-- Matrix majorant form used when the shifted inverse is bounded by H
in the original coordinates and regular convolution by g. -/
theorem native_tail {X : Type*} [NormedAddCommGroup X] [CompleteSpace X]
    (Φ : X → X) {H g r : ℝ} (hH : 0 ≤ H) (hg : 0 ≤ g) (hc : H*g < 1)
    (resid : ‖Φ 0‖ ≤ H*r)
    (lip : ∀ x y, ‖Φ x - Φ y‖ ≤ H*g*‖x-y‖) :
    ∃ e, Φ e = e ∧ ‖e‖ ≤ H*r/(1-H*g) ∧ ∀ u, Φ u = u → u = e := by
  have he := prefix_tail Φ (b := 56*(H*g)) (r := 56*(H*r))
    (by positivity) (by linarith) (by linarith) (fun x y ↦ by linarith [lip x y])
  rw [show 56*(H*r)/(56-56*(H*g)) = H*r/(1-H*g) by
    rw [show 56-56*(H*g) = 56*(1-H*g) by ring, mul_div_mul_left _ _ (by norm_num)]] at he
  exact he

/-- The extra center pole is -u. Write Q = T(T+uI), so the annihilator
takes the form TQ = tQ. No frequency-dependent basis change is needed. -/
theorem center_inverse {ι : Type*} [Fintype ι] [DecidableEq ι]
    (T Q : Matrix ι ι ℂ) (t u j : ℂ) (hq : Q = T*T + u • T) (ht : T*Q = t • Q)
    (hj : j ≠ 0) (hju : j+u ≠ 0) (hjt : j-t ≠ 0) :
    (j • (1 : Matrix ι ι ℂ) - T) *
      (j⁻¹ • (1 + (j+u)⁻¹ • (T + (j-t)⁻¹ • Q))) = 1 := by
  have h1 : (j • (1 : Matrix ι ι ℂ) - T) * Q = (j-t) • Q := by
    rw [sub_mul, Matrix.smul_mul, Matrix.one_mul, ht, sub_smul]
  have h2 : (j • (1 : Matrix ι ι ℂ) - T) * (T + (j-t)⁻¹ • Q) = (j+u) • T := by
    rw [mul_add, Matrix.mul_smul, h1, inv_smul_smul₀ hjt, sub_mul, Matrix.smul_mul,
      Matrix.one_mul, hq, add_smul]
    abel
  rw [Matrix.mul_smul, mul_add, Matrix.mul_one, Matrix.mul_smul, h2,
    inv_smul_smul₀ hju, sub_add_cancel, inv_smul_smul₀ hj]

/-- Projected evaluation can use a real quadratic with opposite signs
on its leading and constant coefficients throughout the upper half-plane. -/
theorem pivot_nonreal {A B C : ℝ} (ha : A < 0) (hc : 0 < C) {s : ℂ} (hs : s.im ≠ 0) :
    (A:ℂ)*s^2 + B*s + C ≠ 0 := by
  intro he
  have hr := congrArg Complex.re he
  have hi := congrArg Complex.im he
  simp [sq] at hr hi
  have hz : (2*A*s.re + B)*s.im = 0 := by linear_combination hi
  have hb := (mul_eq_zero.mp hz).resolve_right hs
  have heq : A*(s.re^2 + s.im^2) = C := by linear_combination s.re*hb - hr
  exact hc.not_ge (heq ▸ mul_nonpos_of_nonpos_of_nonneg ha.le (add_nonneg
    (sq_nonneg s.re) (sq_nonneg s.im)))

/-- Full-grid DFT, with all input and transformed-coefficient errors. -/
theorem upper_dft {ω : ℂ} {m : ℕ} (hm : 0 < m) (hω : IsPrimitiveRoot ω m)
    (a v w d : ℕ → ℂ) (hv : ∀ i < m, HasSum (fun j ↦ a j * (ω^i)^j) (v i))
    {z f : ℂ} (hz : ‖z‖ ≤ 1) (hf : HasSum (fun j ↦ a j * z^j) f)
    {F : ℝ} (ha : ∀ j, ‖a j‖ ≤ F*(1/2)^j) :
    ‖f - ModeBounds.synth m d z‖ ≤ 4*F*(1/2)^m +
      (∑ i ∈ Finset.range m, ‖v i - w i‖) +
      (∑ k ∈ Finset.range m, ‖ModeBounds.fourier ω m w k - d k‖) := by
  have h := ModeBounds.interpolation_error hm hω a v w d hv hz hf (by norm_num) (by norm_num) ha
  ring_nf at h ⊢
  exact h

end Reduction
