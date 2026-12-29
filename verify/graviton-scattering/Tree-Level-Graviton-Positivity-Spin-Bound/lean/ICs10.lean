import LCs10
import Integration
open Cert
set_option maxHeartbeats 0
set_option maxRecDepth 20000
open QG MeasureTheory
set_option linter.concreteInstances false
namespace Cs10

theorem certificate : Evidence 28 10 0 1 9871305452927895904478208000000000000000000000 1030747616525526900000000000000000 mult Cs10A.P0 Cs10B.P0 :=
  ⟨by decide, by decide, by decide +kernel, eqA, eqB, Cs10B.edge, Cs10A.small,
    Cs10B.small, Cs10A.goodpriced, Cs10B.goodpriced⟩

theorem costEq : cost 0 1 = inB := by
  funext a
  cases h : a.B <;> by_cases hj : a.J = 4 <;> simp [cost,inB,h,hj]

theorem bound [MeasurableSpace Atom] {μ : Measure Atom} {q p : ℝ}
    (H : Reduced μ q 10) (hm : Mean μ inB p) :
    q ≤ (9995102716189251/13743301553673692:ℝ) * p ∧
    (0 < q → (∀ᵐ a ∂μ, a.B = true → a.J = 4 → a.x < 1) → q < (9995102716189251/13743301553673692:ℝ) * p) := by
  rw [← costEq] at hm
  have he := Cert.support certificate H hm
  have eq : ((9871305452927895904478208000000000000000000000:ℤ):ℝ) / factor 10 1030747616525526900000000000000000 = (9995102716189251/13743301553673692:ℝ) := by
    norm_num [factor, Nat.factorial]
  rw [eq] at he
  exact he

end Cs10

theorem QG.Joint.s10 [MeasurableSpace Atom] {μ : Measure Atom} {q h w : ℝ} {N : ℕ}
    (H : Joint μ q h w N) (hn : 10 ≤ N) : q < (9995102716189251/13743301553673692:ℝ) * (1-|h|) := by
  have R : Reduced μ q 10 := ⟨H.support,H.cubic,fun i j hi hj hu =>
    H.rows i j hi hj (hu.trans hn)⟩
  obtain ⟨p,hp⟩ := H.sector
  obtain ⟨_,hs,hs'⟩ := H.sign
  exact lt_of_lt_of_le ((Cs10.bound R hp).2 H.positive H.noEdge)
    (mul_le_mul_of_nonneg_left (projected_sign hs hp H.one hs') (by norm_num))
#print axioms QG.Joint.s10
