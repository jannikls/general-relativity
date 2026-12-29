module

public import Rotscc.Ground
public import Mathlib.LinearAlgebra.Matrix.Block
public import Mathlib.LinearAlgebra.Matrix.NonsingularInverse

/-!
For a finite angular matrix in triangular form, compute the determinant
of the matrix power series from entrywise convergence. No simplicity
condition on the angular eigenvalues appears.
-/

public section
namespace Rotscc
open Matrix

variable {ι : Type*} [Fintype ι] [LinearOrder ι]

theorem diagonal_powers {A : Matrix ι ι ℂ} (ha : A.IsUpperTriangular) (n : ℕ) (i : ι) :
    (A ^ n) i i = (A i i) ^ n := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [pow_succ, pow_succ]
    have h := congrFun (Matrix.IsUpperTriangular.diag_mul (ha.pow n) ha) i
    simpa only [diag_apply, Pi.mul_apply, ih] using h

theorem cluster_determinant {A B : Matrix ι ι ℂ} {D : ℂ → ℂ} {c : ℕ → ℂ}
    (ha : A.IsUpperTriangular)
    (hb : ∀ i j, HasSum (fun n => c n * (A ^ n) i j) (B i j))
    (hd : ∀ i, HasSum (fun n => c n * (A i i) ^ n) (D (A i i))) :
    B.det = ∏ i, D (A i i) := by
  have ht : B.IsUpperTriangular := by
    intro i j hij
    have hs := hb i j
    have he : (fun n => c n * (A ^ n) i j) = 0 := by
      funext n
      simp only [ha.pow n hij, mul_zero, Pi.zero_apply]
    rw [he] at hs
    exact hs.unique hasSum_zero
  rw [Matrix.det_of_isUpperTriangular ht]
  refine Finset.prod_congr rfl (fun i _ => ?_)
  have hs := hb i i
  simp only [diagonal_powers ha] at hs
  exact hs.unique (hd i)

theorem cluster_singular {A B P : Matrix ι ι ℂ} {D : ℂ → ℂ} {c : ℕ → ℂ}
    (hp : IsUnit P) (ha : A.IsUpperTriangular)
    (hb : ∀ i j, HasSum (fun n => c n * (A ^ n) i j) (B i j))
    (hd : ∀ i, HasSum (fun n => c n * (A i i) ^ n) (D (A i i))) :
    (P * B * P⁻¹).det = 0 ↔ ∃ i, D (A i i) = 0 := by
  rw [Matrix.det_conj hp, cluster_determinant ha hb hd]
  simp [Finset.prod_eq_zero_iff]

theorem cluster_analytic {A : ℂ → Matrix ι ι ℂ} {z : ℂ}
    (ha : ∀ i j, AnalyticAt ℂ (fun w => A w i j) z) :
    AnalyticAt ℂ (fun w => (A w).det) z := by
  simp_rw [Matrix.det_apply']
  refine Finset.analyticAt_fun_sum _ (fun σ _ => ?_)
  exact analyticAt_const.mul (Finset.analyticAt_fun_prod _ fun i _ => ha (σ i) i)

end Rotscc
