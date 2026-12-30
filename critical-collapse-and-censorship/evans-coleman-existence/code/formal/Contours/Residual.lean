module
public import Contours.Trace
public import Mathlib.Algebra.Polynomial.Eval.Degree

/-! Exact polynomial reproduction allows all arithmetic and discarded
terms to enter the error budget through node residuals. -/
@[expose] public section
namespace Contours

open ModeBounds
open scoped unitInterval

theorem poly_fourier {ω : ℂ} {m : ℕ} (hm : 0 < m) (hω : IsPrimitiveRoot ω m)
    (d : ℕ → ℂ) {k : ℕ} (hk : k < m) :
    fourier ω m (fun i ↦ synth m d (ω^i)) k = d k := by
  calc
    _ = ∑ j ∈ Finset.range m, fourier ω m (fun i ↦ d j * (ω^i)^j) k := by
      simp only [synth,fourier,Finset.sum_div]
      rw [Finset.sum_comm]
    _ = ∑ j ∈ Finset.range m, if j = k then d j else 0 := by
      apply Finset.sum_congr rfl
      intro j hj
      rw [fourier_monomial hm hω j k hk, Nat.mod_eq_of_lt (Finset.mem_range.mp hj)]
    _ = d k := by simp [hk]

theorem poly_reproduction {ω : ℂ} {m : ℕ} (hm : 0 < m) (hω : IsPrimitiveRoot ω m)
    {P : Polynomial ℂ} (hp : P.natDegree < m) (z : ℂ) :
    synth m (fourier ω m (fun i ↦ P.eval (ω^i))) z = P.eval z := by
  have he (w : ℂ) : P.eval w = synth m P.coeff w := Polynomial.eval_eq_sum_range' hp w
  simp only [he]
  apply Finset.sum_congr rfl
  intro k hk
  rw [poly_fourier hm hω _ (Finset.mem_range.mp hk)]

theorem residual_identity {ω : ℂ} {m : ℕ} (hm : 0 < m) (hω : IsPrimitiveRoot ω m)
    {P : Polynomial ℂ} (hp : P.natDegree < m) (z : ℂ) (v : ℕ → ℂ) :
    synth m (fourier ω m v) z - P.eval z =
      synth m (fourier ω m (fun i ↦ v i - P.eval (ω^i))) z := by
  rw [← poly_reproduction hm hω hp z]
  simp only [synth,fourier,sub_div,Finset.sum_sub_distrib,sub_mul]

theorem residual_cardinal {ω : ℂ} {m : ℕ} (hm : 0 < m) (hω : IsPrimitiveRoot ω m)
    {P : Polynomial ℂ} (hp : P.natDegree < m)
    {c ρ t z f : ℂ} {h : ℝ} (hz : ‖z‖ ≤ 1) (hs : ‖c + ρ*z - t‖ ≤ h)
    {a v : ℕ → ℂ} {e b : ℕ → ℝ} (he : ∀ i < m, ‖v i - P.eval (ω^i)‖ ≤ e i)
    (hb : ∀ i < m, b i ≤ ‖c + ρ*z - (c + ρ*ω^i)‖)
    (hv : ∀ i < m, HasSum (fun j ↦ a j * (ω^i)^j) (v i))
    (hf : HasSum (fun j ↦ a j * z^j) f)
    {M r : ℝ} (hr : 0 ≤ r) (hr1 : r < 1) (ha : ∀ j, ‖a j‖ ≤ M*r^j) :
    ‖f - P.eval z‖ ≤ 2*M*r^m/(1-r) + segmentCharge m ω c ρ t h e b := by
  apply (norm_sub_le_norm_sub_add_norm_sub f (synth m (fourier ω m v) z) _).trans
  apply add_le_add (alias_error hm hω a v hv hz hf hr hr1 ha)
  rw [← poly_reproduction hm hω hp z]
  exact subsegment_cardinal hm hω hz hs he hb

theorem alias_bits (T m : ℕ) :
    4*(2:ℝ)^T*(1/2)^m = (2:ℝ)^((T:ℤ)+2-(m:ℤ)) := by
  rw [zpow_sub₀ (by norm_num),zpow_add₀ (by norm_num),zpow_natCast,zpow_natCast,
      div_pow, one_pow]
  norm_num
  ring

theorem residual_fixed {F Q : I → ℂ} (S : SeriesTrace F Q)
    (hw : ∀ i < S.m, S.w i = synth S.m S.d (S.ω^i)) {T : ℕ} (ht : S.M = (2:ℝ)^T) :
    S.fixed = (2:ℝ)^((T:ℤ)+2-(S.m:ℤ)) := by
  unfold SeriesTrace.fixed
  rw [ht,alias_bits,add_eq_left]
  apply Finset.sum_eq_zero
  intro k hk
  have he : fourier S.ω S.m S.w k =
      fourier S.ω S.m (fun i ↦ synth S.m S.d (S.ω^i)) k := by
    unfold fourier
    congr 1
    apply Finset.sum_congr rfl
    intro i hi
    rw [hw i (Finset.mem_range.mp hi)]
  rw [he,poly_fourier S.hm S.hω _ (Finset.mem_range.mp hk),sub_self,norm_zero]


theorem residual_rounded {F Q : I → ℂ} (S : SeriesTrace F Q)
    (hw : ∀ i < S.m, S.w i = synth S.m S.d (S.ω^i)) {T : ℕ} (ht : S.M = (2:ℝ)^T)
    {t : I} {p : ℂ} {h scale : ℝ} (hs : ‖S.c + S.ρ*S.z t - p‖ ≤ h)
    (hu : 2*‖S.ρ‖ / S.m ≤ scale) {dist chargeUp : ℕ → ℝ}
    (hd : ∀ i < S.m, dist i ≤ max (S.b i) (‖p - (S.c + S.ρ*S.ω^i)‖ - h))
    (hw' : ∀ i < S.m, (if scale < dist i then scale / dist i else 1) ≤ chargeUp i) :
    ‖F t - Q t‖ ≤ (2:ℝ)^((T:ℤ)+2-(S.m:ℤ)) +
      ∑ i ∈ Finset.range S.m, S.e i * chargeUp i := by
  rw [← residual_fixed S hw ht]
  exact S.rounded hs hu hd hw'

end Contours
