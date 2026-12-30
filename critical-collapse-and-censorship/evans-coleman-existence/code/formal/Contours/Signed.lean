module
public import Contours.Bernstein

/-! The optional real off-diagonal corrections. The array stores
Bernstein coefficients in millionths and the first row vanishes at
the light endpoint. -/
@[expose] public section
namespace Contours

theorem bern_abs (n : ℕ) {f : ℕ → ℝ} {M : ℝ} (hf : ∀ i ≤ n, |f i| ≤ M)
    {x : ℝ} (hx : 0 ≤ x) (hu : x ≤ 1) : |bern n f x| ≤ M := by
  induction n generalizing f with
  | zero => exact hf 0 le_rfl
  | succ n ih =>
    have h := ih (fun i hi ↦ hf i (by omega))
    have h' := ih (f := fun i ↦ f (i+1)) (fun i hi ↦ hf (i+1) (by omega))
    have hn := sub_nonneg.mpr hu
    rw [bern]
    apply (abs_add_le _ _).trans
    rw [abs_mul, abs_mul, abs_of_nonneg hn, abs_of_nonneg hx]
    linarith only [mul_le_mul_of_nonneg_left h hn, mul_le_mul_of_nonneg_left h' hx]

structure Signed where
  degree : ℕ
  rows : List (List ℤ)

def Signed.E (D : Signed) (i j : ℕ) : ℤ := (D.rows[i]?.getD [])[j]?.getD 0

def Signed.valid (D : Signed) : Bool :=
  decide (0 < D.degree ∧ D.rows.length = 2 ∧ D.E 0 D.degree = 0) &&
  (List.range 2).all (fun i ↦ decide ((D.rows[i]?.getD []).length = D.degree+1) &&
    (List.range (D.degree+1)).all (fun j ↦ decide (|D.E i j| ≤ 45000000)))

noncomputable def Signed.poly (D : Signed) (i : ℕ) (x : ℝ) :=
  bern D.degree (fun j ↦ (D.E i j:ℝ)/1000000) x

noncomputable def Signed.first (D : Signed) (x : ℝ) :=
  (1-Real.sqrt 3*x) * (100*x^2*D.poly 0 x)

noncomputable def Signed.second (D : Signed) (x : ℝ) :=
  (1-x) * (100*x^2*D.poly 1 x)

theorem Signed.bound {D : Signed} (h : D.valid = true) {i : ℕ} (hi : i < 2)
    {x : ℝ} (hx : 0 ≤ x) (hu : x ≤ 1) : |D.poly i x| ≤ 45 := by
  simp only [valid,Bool.and_eq_true,decide_eq_true_eq] at h
  have he := List.all_eq_true.mp h.2 i (List.mem_range.mpr hi)
  simp only [Bool.and_eq_true,decide_eq_true_eq] at he
  unfold poly
  apply bern_abs _ _ hx hu
  intro j hj
  have hm := of_decide_eq_true (List.all_eq_true.mp he.2 j (List.mem_range.mpr (by omega)))
  have hb : |(D.E i j:ℝ)| ≤ 45000000 := by exact_mod_cast hm
  rw [abs_div,abs_of_pos (by norm_num : (0:ℝ) < 1000000)]
  linarith

theorem Signed.ends {D : Signed} (h : D.valid = true) :
    D.first 0 = 0 ∧ D.second 0 = 0 ∧ D.first 1 = 0 ∧ D.second 1 = 0 := by
  simp only [valid,Bool.and_eq_true,decide_eq_true_eq] at h
  simp [first,second,poly,(bern_endpoints _ _).2,h.1.2.2]

theorem Signed.sound (D : Signed) {x : ℝ} (h : Real.sqrt 3*x = 1) :
    D.first x = 0 := by simp [first,h]

/-- At the acoustic pair use y = √3 x. At the light pair use y = x.
The expression on the right extends to y = 1. -/
theorem signed_transport {ε u y d : ℂ} (he : ε ≠ 0) (hh : 1-y ≠ 0) (hk : 1+y ≠ 0) :
    (-Complex.I*d/(ε*(1+y))) * (ε*(1-y)*u) +
     (ε*(1-y)*u) * (Complex.I*d/(ε*(1-y))) = Complex.I*u*(2*d*y)/(1+y) := by
  field_simp
  ring

theorem signed_flux (ε a u v : ℝ → ℝ) (x l dε da du dv : ℝ)
    (he : HasDerivAt ε dε x) (ha : HasDerivAt a da x)
    (hu : HasDerivAt u du x) (hv : HasDerivAt v dv x) :
    HasDerivAt (fun t ↦ 2*ε t*a t*u t*v t)
      (2*ε x*(da+l*a x)*u x*v x + 2*ε x*a x*(du*v x + u x*dv)
        +2*(dε-l*ε x)*a x*u x*v x) x := by
  convert (((he.const_mul 2).mul ha).mul hu).mul hv using 1
  simp only [Pi.mul_apply]
  ring

end Contours
