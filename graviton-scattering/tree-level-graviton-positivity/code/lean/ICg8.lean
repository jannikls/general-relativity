import LCg8
import Integration
open Cert
set_option maxHeartbeats 0
set_option maxRecDepth 20000
open QG MeasureTheory
set_option linter.concreteInstances false
namespace Cg8

theorem certificate : Evidence 28 8 0 0 10332708523947501093642240000000000000000000 8673556094626523100000000000000000 mult Cg8A.P0 Cg8B.P0 :=
  ⟨by decide, by decide, by decide +kernel, eqA, eqB, Cg8B.edge, Cg8A.small,
    Cg8B.small, Cg8A.goodpriced, Cg8B.goodpriced⟩

theorem costEq : cost 0 0 = inB4 := by
  funext a
  cases h : a.B <;> by_cases hj : a.J = 4 <;> simp [cost,inB4,h,hj]

theorem bound [MeasurableSpace Atom] {μ : Measure Atom} {q p : ℝ}
    (H : Reduced μ q 8) (hm : Mean μ inB4 p) :
    q ≤ (1244998643001/1698998275181:ℝ) * p ∧
    (0 < q → (∀ᵐ a ∂μ, a.B = true → a.J = 4 → a.x < 1) → q < (1244998643001/1698998275181:ℝ) * p) := by
  rw [← costEq] at hm
  have he := Cert.support certificate H hm
  have eq : ((10332708523947501093642240000000000000000000:ℤ):ℝ) / factor 8 8673556094626523100000000000000000 = (1244998643001/1698998275181:ℝ) := by
    norm_num [factor, Nat.factorial]
  rw [eq] at he
  exact he

end Cg8

theorem QG.Joint.g8 [MeasurableSpace Atom] {μ : Measure Atom} {q h w : ℝ} {N : ℕ}
    (H : Joint μ q h w N) (hn : 8 ≤ N) : q < (1244998643001/1698998275181:ℝ) * w := by
  have R : Reduced μ q 8 := ⟨H.support,H.cubic,fun i j hi hj hu =>
    H.rows i j hi hj (hu.trans hn)⟩
  exact (Cg8.bound R H.wave).2 H.positive H.noEdge
#print axioms QG.Joint.g8
