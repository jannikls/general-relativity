import Price
open MeasureTheory Set Finset Filter Real Topology
noncomputable section
namespace Ghost
set_option maxHeartbeats 600000
/-- A rational dual function. Its norm constraint is checked separately. -/
def test (m : ℕ) (u x : ℕ → ℝ) (s : ℝ) := ∑ j ∈ range m, u j * K (x j) s
def gain (m : ℕ) (u : ℕ → ℝ) := -∑ j ∈ range m, u j
def charge (m : ℕ) (u x : ℕ → ℝ) := ∑ j ∈ range m, max 0 (-u j) / x j
variable {m : ℕ} {u x : ℕ → ℝ} {M P N : Measure ℝ} {c : ℝ}

theorem int_test [IsFiniteMeasure M] (hM : ∀ᵐ s ∂M, 0 < s)
    (hx : ∀ j ∈ range m, 1 ≤ x j) :
    Integrable (test m u x) M := by
  unfold test
  exact integrable_finsetSum _ fun j hj =>
    (kernel_integrable hM (lt_of_lt_of_le zero_lt_one (hx j hj))).const_mul _

theorem pair_test [IsFiniteMeasure M] (hM : ∀ᵐ s ∂M, 0 < s)
    (hx : ∀ j ∈ range m, 1 ≤ x j) :
    (∫ s, test m u x s ∂M) = ∑ j ∈ range m, u j * ∫ s, K (x j) s ∂M := by
  have hi : ∀ j ∈ range m, Integrable (fun s => u j * K (x j) s) M := fun j hj =>
    (kernel_integrable hM (lt_of_lt_of_le zero_lt_one (hx j hj))).const_mul _
  unfold test
  rw [integral_finsetSum _ hi]
  simp_rw [integral_const_mul]

theorem dual_identity [IsFiniteMeasure P] [IsFiniteMeasure N]
    (hP : ∀ᵐ s ∂P, 0 < s) (hN : ∀ᵐ s ∂N, 0 < s)
    (hx : ∀ j ∈ range m, 1 ≤ x j) :
    gain m u + ∑ j ∈ range m, u j * D P N (x j) =
    (∫ s, test m u x s ∂P) - ∫ s, test m u x s ∂N := by
  rw [pair_test hP hx, pair_test hN hx]
  simp only [D, gain, mul_sub, mul_add, mul_one, Finset.sum_sub_distrib, Finset.sum_add_distrib]
  ring

theorem band_cost {d y v : ℝ} (_hy : 0 < y) (hd : 0 ≤ d ∧ d ≤ 1/y) :
    -(max 0 (-v) / y) ≤ v*d := by
  rcases le_total 0 v with hv|hv
  · rw [max_eq_left (by linarith : -v ≤ 0), zero_div, neg_zero]
    exact mul_nonneg hv hd.1
  · rw [max_eq_right (by linarith : 0 ≤ -v), neg_div, neg_neg]
    simpa [div_eq_mul_inv] using mul_le_mul_of_nonpos_left hd.2 hv

/-- Weak duality for a continuous spectral measure and a finite signed rational witness.
For odd meshes test = -1 - D_Cheb. -/
theorem finite_dual [IsFiniteMeasure P] [IsFiniteMeasure N] (hc : 0 < c)
    (hP : ∀ᵐ s ∂P, c^2 ≤ s) (hN : ∀ᵐ s ∂N, c^2 ≤ s)
    (hx : ∀ j ∈ range m, 1 ≤ x j)
    (ht : ∀ s, c^2 ≤ s → -2 ≤ test m u x s ∧ test m u x s ≤ 0)
    (h : ∀ z : ℝ, 1 ≤ z → 0 ≤ D P N z ∧ D P N z ≤ 1/z) :
    gain m u - charge m u x ≤ 2*N.real univ := by
  have hp : ∀ᵐ s ∂P, 0 < s := hP.mono fun _ hs => lt_of_lt_of_le (sq_pos_of_pos hc) hs
  have hn : ∀ᵐ s ∂N, 0 < s := hN.mono fun _ hs => lt_of_lt_of_le (sq_pos_of_pos hc) hs
  have a : (∫ s, test m u x s ∂P) ≤ 0 :=
    integral_nonpos_of_ae (hP.mono fun s hs => (ht s hs).2)
  have b : -2*N.real univ ≤ ∫ s, test m u x s ∂N := by
    calc _ = ∫ _s, (-2:ℝ) ∂N := by simp [mul_comm]
         _ ≤ _ := integral_mono_ae (integrable_const _) (int_test hn hx)
           (hN.mono fun s hs => (ht s hs).1)
  have f : -charge m u x ≤ ∑ j ∈ range m, u j * D P N (x j) := by
    unfold charge
    rw [← Finset.sum_neg_distrib]
    exact Finset.sum_le_sum fun j hj => band_cost (zero_lt_one.trans_le (hx j hj)) (h _ (hx j hj))
  linarith [dual_identity (u := u) hp hn hx]

/-- A statement exclusively about rational functions. No measures or propagator
    occur. Its hyperbolic mesh construction is a paper lemma. -/
def MeshSupply : Prop :=
  ∀ r : ℝ, 0 < r → r < π → ∃ b : ℝ, 0 < b ∧
    ∀ᶠ c : ℝ in atTop, ∃ (m : ℕ) (u x : ℕ → ℝ),
      (∀ j ∈ range m, 1 ≤ x j) ∧
      (∀ s, c^2 ≤ s → -2 ≤ test m u x s ∧ test m u x s ≤ 0) ∧
      Real.exp (r*c) ≤ gain m u ∧ charge m u x ≤ (1-b)*gain m u

theorem absorb {r t b : ℝ} (hr : r < t) (hb : 0 < b) :
    ∀ᶠ c : ℝ in atTop, 2 * Real.exp (r*c) ≤ b * Real.exp (t*c) := by
  filter_upwards [eventually_ge_atTop (Real.log (2/b) / (t-r))] with c hc
  have h := (div_le_iff₀ (sub_pos.mpr hr)).mp hc
  have k : 2/b ≤ Real.exp (t*c-r*c) := by
    rw [← Real.log_le_iff_le_exp (by positivity)]
    linarith
  rw [Real.exp_sub, div_le_div_iff₀ hb (by positivity)] at k
  linarith

theorem pi_lower_from_mesh (supply : MeshSupply) {r : ℝ} (hr : 0 < r) (hrp : r < π) :
    ∀ᶠ c : ℝ in atTop, ∀ (P N : Measure ℝ) [IsFiniteMeasure P] [IsFiniteMeasure N],
      (∀ᵐ s ∂P, c^2 ≤ s) → (∀ᵐ s ∂N, c^2 ≤ s) →
      (∀ z : ℝ, 1 ≤ z → 0 ≤ D P N z ∧ D P N z ≤ 1/z) →
      Real.exp (r*c) ≤ N.real univ := by
  obtain ⟨t,hrt,htp⟩ := exists_between hrp
  obtain ⟨b,hb,hbnd⟩ := supply t (hr.trans hrt) htp
  filter_upwards [hbnd, absorb hrt hb, eventually_gt_atTop (0:ℝ)] with c h hc hpos
  obtain ⟨m,u,x,hx,ht,hg,hcharge⟩ := h
  intro P N _ _ hP hN hd
  have d := finite_dual hpos hP hN hx ht hd
  linarith [mul_le_mul_of_nonneg_left hg hb.le]
end Ghost
