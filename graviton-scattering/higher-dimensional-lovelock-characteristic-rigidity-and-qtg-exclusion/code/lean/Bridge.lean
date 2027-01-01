import CoreProof
namespace Audit
open Matrix
set_option maxHeartbeats 1500000

/- A specialization argument in terms of primitive cleared relations.
   f indices label unknown row multipliers, g indices the proposed data. -/
theorem leading_relation {R S F G : Type} [Zero R] [Zero S] [Zero F] [Zero G]
    (p : R → F) (q : S → G) (rel : F → G → Prop)
    (injective : ∀ a, rel a 0 → a = 0)
    (independent : ∀ a b, rel a b → b = 0)
    (x : R) (y : S) (prim : p x ≠ 0 ∨ q y ≠ 0) (r : rel (p x) (q y)) : False := by
  have h := independent _ _ r
  rw [h] at r
  exact prim.elim (fun e => e (injective _ r)) (fun e => e h)

theorem early_gradient (r j : ℕ) (h : j < 2*r) : 0 < 2*r-j := by omega

theorem early_drift (j r : ℕ) (h : r < j) : 2*r < 2*j := by omega

theorem first_jet_drift (r : ℕ) (h : 0 < r) : 2*r < 2*r+r := by omega

theorem intermediate_bound (m j : ℕ) (hm : 4 ≤ m ∧ m ≤ 5)
    (hj : m-2 < j ∧ j < 2*(m-2)) : j ≤ 5 := by omega

theorem partner_budget (j n a b : ℕ) (h : j = 2*n+a+b)
    (hv : 2 ≤ n) (hp : 2 ≤ a) : 6 ≤ j := by omega

theorem higher_cut (m k : ℕ) (h : 6 ≤ m) (hk : k+1=m) : 5 ≤ k := by omega

theorem drift_remainder (r j : ℕ) (h : r < j) : 2*r < j+r := by omega

theorem scaled_pencil (u x a b c : ℂ) :
    u*a+(u*x)*b+(u*x)^2*c = u*(a+x*b+u*x^2*c) := by ring

theorem null_tt_limit (A B H : ℂ) (s : ℂ) :
    A+s*B+(0:ℂ)*s^2*H = A+s*B := by ring

theorem rank_one_projection (a b k : ℝ) (h : a*b = k^2) :
    (a*b-k^2)^2=0 := by rw [h]; ring

theorem symmetric_to_skew {ι : Type} [Fintype ι] (A : Matrix ι ι ℂ)
    (h : Aᴴ = -A) : (Complex.I • A).IsHermitian := by
  change (Complex.I • A)ᴴ = _
  rw [conjTranspose_smul, h]
  simp

/- Spectral argument for the screen. Uses the eigenvector method
   with the determinant identity required on the whole complex line. -/
theorem screen_kill {ι : Type} [Fintype ι] [DecidableEq ι] (B : Matrix ι ι ℂ)
    (s : B.IsHermitian) (h : ∀ z : ℂ, (1+z • B).det=1) : B=0 := by
  apply s.eigenvalues_eq_zero_iff.mp
  funext i
  by_contra e
  have ei : (s.eigenvalues i : ℂ) ≠ 0 := by
    exact_mod_cast (show s.eigenvalues i ≠ 0 from e)
  let v := (s.eigenvectorBasis i).ofLp
  have vn : v ≠ 0 := by
    intro he
    apply s.eigenvectorBasis.orthonormal.ne_zero i
    ext j
    exact congrFun he j
  let z := -((s.eigenvalues i : ℂ)⁻¹)
  have hz : (1+z • B).det=0 := by
    apply Matrix.exists_mulVec_eq_zero_iff.mp
    refine ⟨v,vn,?_⟩
    dsimp [v,z]
    rw [add_mulVec,one_mulVec,smul_mulVec,s.mulVec_eigenvectorBasis]
    ext j
    simp only [Pi.add_apply,Pi.smul_apply,Pi.zero_apply,smul_eq_mul,Complex.real_smul]
    field_simp
    ring
  exact one_ne_zero ((h z).symm.trans hz)

theorem visible_slope (p q : ℚ) (hp : p ≠ 0) (hq : q ≠ 0) :
    288*p^2*q ≠ 0 := by positivity

theorem null_norm_trace (x y n : ℝ) (hn : n ≠ 0) (h : n*x=y^2) :
    x-y^2/n=0 := by rw [← h]; field_simp; ring

theorem lifting_identity (a b c d t : ℝ) :
    a + t*b + t^2*c + t^3*d - (a+t*b+t^2*c) = t^3*d := by ring

end Audit
