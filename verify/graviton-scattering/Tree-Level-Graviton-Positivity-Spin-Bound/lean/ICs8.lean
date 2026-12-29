import LCs8
import Integration
open Cert
set_option maxHeartbeats 0
set_option maxRecDepth 20000
open QG MeasureTheory
set_option linter.concreteInstances false
namespace Cs8

theorem certificate : Evidence 28 8 0 1 50599932048086722560000000000000000000 42785531688900000000000000000 mult Cs8A.P0 Cs8B.P0 :=
  ⟨by decide, by decide, by decide +kernel, eqA, eqB, Cs8B.edge, Cs8A.small,
    Cs8B.small, Cs8A.goodpriced, Cs8B.goodpriced⟩

theorem costEq : cost 0 1 = inB := by
  funext a
  cases h : a.B <;> by_cases hj : a.J = 4 <;> simp [cost,inB,h,hj]

theorem bound [MeasurableSpace Atom] {μ : Measure Atom} {q p : ℝ}
    (H : Reduced μ q 8) (hm : Mean μ inB p) :
    q ≤ (414999547667/570473755852:ℝ) * p ∧
    (0 < q → (∀ᵐ a ∂μ, a.B = true → a.J = 4 → a.x < 1) → q < (414999547667/570473755852:ℝ) * p) := by
  rw [← costEq] at hm
  have he := Cert.support certificate H hm
  have eq : ((50599932048086722560000000000000000000:ℤ):ℝ) / factor 8 42785531688900000000000000000 = (414999547667/570473755852:ℝ) := by
    norm_num [factor, Nat.factorial]
  rw [eq] at he
  exact he

end Cs8

theorem QG.Joint.s8 [MeasurableSpace Atom] {μ : Measure Atom} {q h w : ℝ} {N : ℕ}
    (H : Joint μ q h w N) (hn : 8 ≤ N) : q < (414999547667/570473755852:ℝ) * (1-|h|) := by
  have R : Reduced μ q 8 := ⟨H.support,H.cubic,fun i j hi hj hu =>
    H.rows i j hi hj (hu.trans hn)⟩
  obtain ⟨p,hp⟩ := H.sector
  obtain ⟨_,hs,hs'⟩ := H.sign
  exact lt_of_lt_of_le ((Cs8.bound R hp).2 H.positive H.noEdge)
    (mul_le_mul_of_nonneg_left (projected_sign hs hp H.one hs') (by norm_num))
#print axioms QG.Joint.s8
