module
public import ModeBounds.Disks
public import Mathlib.RingTheory.RootsOfUnity.Complex
public import Mathlib.Algebra.BigOperators.Field

/-!
The forward transform divides by the positive powers of ω. Each
monomial z^j aliases to exactly z^(j mod m). On the closed unit disk
this costs at most twice the Taylor tail in coefficient norm.
-/
@[expose] public section
namespace ModeBounds

open Complex

noncomputable def fourier (ω : ℂ) (m : ℕ) (v : ℕ → ℂ) (k : ℕ) : ℂ :=
  (∑ i ∈ Finset.range m, v i / (ω^k)^i) / (m:ℂ)

noncomputable def synth (m : ℕ) (d : ℕ → ℂ) (z : ℂ) : ℂ :=
  ∑ k ∈ Finset.range m, d k * z^k

theorem root_orthogonal {ω : ℂ} {m : ℕ} (hm : 0 < m) (hω : IsPrimitiveRoot ω m)
    (j k : ℕ) (hk : k < m) :
    (∑ i ∈ Finset.range m, (ω^j / ω^k)^i) = if j % m = k then (m:ℂ) else 0 := by
  have hn := pow_ne_zero k (hω.ne_zero hm.ne')
  have hp : ω^(j%m) = ω^j := by rw [hω.eq_orderOf, pow_mod_orderOf]
  split
  · next h => rw [← hp, h, div_self hn]; simp
  · next h =>
      have hd : ω^j / ω^k ≠ 1 := fun e ↦ h (hω.pow_inj (Nat.mod_lt _ hm) hk
        (hp.trans ((div_eq_one_iff_eq hn).mp e)))
      have ht : (ω^j / ω^k)^m = 1 := by
        rw [div_pow, ← pow_mul, ← pow_mul, mul_comm j, mul_comm k, pow_mul,
          pow_mul, hω.pow_eq_one, one_pow, one_pow, div_one]
      apply (mul_eq_zero.mp _).resolve_right (sub_ne_zero.mpr hd)
      rw [geom_sum_mul, ht, sub_self]

theorem fourier_monomial {ω : ℂ} {m : ℕ} (hm : 0 < m) (hω : IsPrimitiveRoot ω m)
    (j k : ℕ) (hk : k < m) (u : ℂ) :
    fourier ω m (fun i ↦ u * (ω^i)^j) k = if j%m = k then u else 0 := by
  have he : ∀ i : ℕ, u * (ω^i)^j / (ω^k)^i = u * (ω^j / ω^k)^i := by
    intro i
    rw [div_pow, ← pow_mul, ← pow_mul, ← pow_mul, mul_comm i j, mul_div_assoc]
  simp only [fourier, he, ← Finset.mul_sum, root_orthogonal hm hω j k hk]
  have hn : (m:ℂ) ≠ 0 := by exact_mod_cast hm.ne'
  split <;> simp [hn]

theorem alias_monomial {ω : ℂ} {m : ℕ} (hm : 0 < m) (hω : IsPrimitiveRoot ω m)
    (j : ℕ) (u z : ℂ) :
    synth m (fourier ω m (fun i ↦ u * (ω^i)^j)) z = u * z^(j%m) := by
  unfold synth
  calc
    _ = ∑ k ∈ Finset.range m, if j%m = k then u * z^k else 0 := by
      apply Finset.sum_congr rfl
      intro k hk
      rw [fourier_monomial hm hω j k (Finset.mem_range.mp hk)]
      split <;> simp
    _ = _ := by simp [Nat.mod_lt j hm]

theorem fourier_series {ω : ℂ} {m : ℕ} (hm : 0 < m) (hω : IsPrimitiveRoot ω m)
    (a v : ℕ → ℂ) (hv : ∀ i < m, HasSum (fun j ↦ a j * (ω^i)^j) (v i))
    (z : ℂ) :
    HasSum (fun j ↦ a j * z^(j%m)) (synth m (fourier ω m v) z) := by
  have hk : ∀ k, HasSum (fun j ↦ fourier ω m (fun i ↦ a j * (ω^i)^j) k)
      (fourier ω m v k) := by
    intro k
    unfold fourier
    apply HasSum.div_const
    exact hasSum_sum (f := fun i j ↦ a j * (ω^i)^j / (ω^k)^i)
      (fun i hi ↦ (hv i (Finset.mem_range.mp hi)).div_const _)
  have he : HasSum (fun j ↦ synth m (fourier ω m (fun i ↦ a j * (ω^i)^j)) z)
      (synth m (fourier ω m v) z) := by
    exact hasSum_sum (f := fun k j ↦ fourier ω m (fun i ↦ a j * (ω^i)^j) k * z^k)
      (fun k _ ↦ (hk k).mul_right _)
  exact he.congr_fun fun j ↦ (alias_monomial hm hω j (a j) z).symm

theorem alias_error {ω : ℂ} {m : ℕ} (hm : 0 < m) (hω : IsPrimitiveRoot ω m)
    (a v : ℕ → ℂ) (hv : ∀ i < m, HasSum (fun j ↦ a j * (ω^i)^j) (v i))
    {z f : ℂ} (hz : ‖z‖ ≤ 1) (hf : HasSum (fun j ↦ a j * z^j) f)
    {M r : ℝ} (hr : 0 ≤ r) (hr1 : r < 1) (ha : ∀ j, ‖a j‖ ≤ M*r^j) :
    ‖f - synth m (fourier ω m v) z‖ ≤ 2*M*r^m/(1-r) := by
  have he := (hasSum_nat_add_iff' m).mpr (hf.sub (fourier_series hm hω a v hv z))
  have h0 : (∑ i ∈ Finset.range m, (a i*z^i - a i*z^(i%m))) = 0 := by
    apply Finset.sum_eq_zero
    intro i hi
    rw [Nat.mod_eq_of_lt (Finset.mem_range.mp hi), sub_self]
  rw [h0, sub_zero] at he
  rw [div_eq_mul_inv]
  apply he.norm_le_of_bounded ((hasSum_geometric_of_lt_one hr hr1).mul_left (2*M*r^m))
  intro i
  have h : ∀ k : ℕ, ‖a (i+m) * z^k‖ ≤ M*r^(i+m) := by
    intro k
    rw [norm_mul, norm_pow]
    exact (mul_le_of_le_one_right (norm_nonneg _) (pow_le_one₀ (norm_nonneg _) hz)).trans (ha _)
  calc
    _ ≤ _ := norm_sub_le _ _
    _ ≤ _ := add_le_add (h (i+m)) (h ((i+m)%m))
    _ = _ := by rw [pow_add]; ring

theorem sample_error {ω : ℂ} {m : ℕ} (hm : 0 < m) (hω : IsPrimitiveRoot ω m)
    (v w : ℕ → ℂ) (k : ℕ) :
    ‖fourier ω m v k - fourier ω m w k‖ ≤
      (∑ i ∈ Finset.range m, ‖v i - w i‖) / (m:ℝ) := by
  rw [fourier, fourier, ← sub_div, ← Finset.sum_sub_distrib, norm_div, Complex.norm_natCast]
  apply div_le_div_of_nonneg_right _ (Nat.cast_nonneg _)
  apply (norm_sum_le _ _).trans
  apply Finset.sum_le_sum
  intro i _
  rw [← sub_div, norm_div, norm_pow, norm_pow, hω.norm'_eq_one hm.ne', one_pow, one_pow, div_one]

theorem synthesis_error {m : ℕ} (u v : ℕ → ℂ) {z : ℂ} (hz : ‖z‖ ≤ 1) :
    ‖synth m u z - synth m v z‖ ≤ ∑ i ∈ Finset.range m, ‖u i - v i‖ := by
  rw [synth, synth, ← Finset.sum_sub_distrib]
  apply (norm_sum_le _ _).trans
  apply Finset.sum_le_sum
  intro i _
  rw [← sub_mul, norm_mul, norm_pow]
  exact mul_le_of_le_one_right (norm_nonneg _) (pow_le_one₀ (norm_nonneg _) hz)

theorem sample_sum_error {ω : ℂ} {m : ℕ} (hm : 0 < m) (hω : IsPrimitiveRoot ω m)
    (v w : ℕ → ℂ) {z : ℂ} (hz : ‖z‖ ≤ 1) :
    ‖synth m (fourier ω m v) z - synth m (fourier ω m w) z‖ ≤
      ∑ i ∈ Finset.range m, ‖v i - w i‖ := by
  apply (synthesis_error _ _ hz).trans
  apply (Finset.sum_le_sum (fun k _ ↦ sample_error hm hω v w k)).trans
  have hn : (m:ℝ) ≠ 0 := by positivity
  rw [Finset.sum_const, nsmul_eq_mul, Finset.card_range, mul_div_cancel₀ _ hn]

/-- For discarded coefficients, take d k = 0. v is the exact sample
array, w the complex array supplied to the DFT. -/
theorem interpolation_error {ω : ℂ} {m : ℕ} (hm : 0 < m) (hω : IsPrimitiveRoot ω m)
    (a v w d : ℕ → ℂ) (hv : ∀ i < m, HasSum (fun j ↦ a j * (ω^i)^j) (v i))
    {z f : ℂ} (hz : ‖z‖ ≤ 1) (hf : HasSum (fun j ↦ a j * z^j) f)
    {M r : ℝ} (hr : 0 ≤ r) (hr1 : r < 1) (ha : ∀ j, ‖a j‖ ≤ M*r^j) :
    ‖f - synth m d z‖ ≤ 2*M*r^m/(1-r) +
      (∑ i ∈ Finset.range m, ‖v i - w i‖) +
      (∑ k ∈ Finset.range m, ‖fourier ω m w k - d k‖) := by
  apply (norm_sub_le_norm_sub_add_norm_sub f (synth m (fourier ω m w) z) _).trans
  apply add_le_add _ (synthesis_error _ _ hz)
  apply (norm_sub_le_norm_sub_add_norm_sub f (synth m (fourier ω m v) z) _).trans
  exact add_le_add (alias_error hm hω a v hv hz hf hr hr1 ha) (sample_sum_error hm hω v w hz)

theorem chord_disk {c y w : ℂ} {ρ ε : ℝ} {m : ℕ} (b : ℕ → ℂ)
    (he : y = c + ∑ k ∈ Finset.range m, b k * w^(k+1))
    (hw : ‖w‖ ≤ ρ)
    (hgap : (∑ k ∈ Finset.range m, ‖b k‖ * ρ^(k+1)) + ε < ‖c‖) :
    ‖y - c‖ + ε < ‖c‖ := by
  rw [he, add_sub_cancel_left]
  apply lt_of_le_of_lt _ hgap
  apply add_le_add_left _ _
  apply (norm_sum_le _ _).trans
  apply Finset.sum_le_sum
  intro k _
  rw [norm_mul, norm_pow]
  exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (norm_nonneg _) hw _) (norm_nonneg _)

end ModeBounds
