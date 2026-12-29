import LCs22
import Integration
open Cert
set_option maxHeartbeats 0
set_option maxRecDepth 20000
open QG MeasureTheory
set_option linter.concreteInstances false
namespace Cs22

theorem certificate : Evidence 56 22 0 1 17964682640567287351075116622855845449953422845187434689485488537289184570312500000000000000000000000000000000000000 19552945629457086089277636872392231976010600192239508032798767089843750000 mult Cs22A.P0 Cs22B.P0 :=
  ⟨by decide, by decide, by decide +kernel, eqA, eqB, Cs22B.edge, Cs22A.small,
    Cs22B.small, Cs22A.goodpriced, Cs22B.goodpriced⟩

theorem costEq : cost 0 1 = inB := by
  funext a
  cases h : a.B <;> by_cases hj : a.J = 4 <;> simp [cost,inB,h,hj]

theorem bound [MeasurableSpace Atom] {μ : Measure Atom} {q p : ℝ}
    (H : Reduced μ q 22) (hm : Mean μ inB p) :
    q ≤ (10666606853877959354184230956854684577355/14667365564973553239747174195844189374096:ℝ) * p ∧
    (0 < q → (∀ᵐ a ∂μ, a.B = true → a.J = 4 → a.x < 1) → q < (10666606853877959354184230956854684577355/14667365564973553239747174195844189374096:ℝ) * p) := by
  rw [← costEq] at hm
  have he := Cert.support certificate H hm
  have eq : ((17964682640567287351075116622855845449953422845187434689485488537289184570312500000000000000000000000000000000000000:ℤ):ℝ) / factor 22 19552945629457086089277636872392231976010600192239508032798767089843750000 = (10666606853877959354184230956854684577355/14667365564973553239747174195844189374096:ℝ) := by
    norm_num [factor, Nat.factorial]
  rw [eq] at he
  exact he

end Cs22

theorem QG.Joint.s22 [MeasurableSpace Atom] {μ : Measure Atom} {q h w : ℝ} {N : ℕ}
    (H : Joint μ q h w N) (hn : 22 ≤ N) : q < (10666606853877959354184230956854684577355/14667365564973553239747174195844189374096:ℝ) * (1-|h|) := by
  have R : Reduced μ q 22 := ⟨H.support,H.cubic,fun i j hi hj hu =>
    H.rows i j hi hj (hu.trans hn)⟩
  obtain ⟨p,hp⟩ := H.sector
  obtain ⟨_,hs,hs'⟩ := H.sign
  exact lt_of_lt_of_le ((Cs22.bound R hp).2 H.positive H.noEdge)
    (mul_le_mul_of_nonneg_left (projected_sign hs hp H.one hs') (by norm_num))
#print axioms QG.Joint.s22
