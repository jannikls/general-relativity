import LCb10
import Integration
open Cert
set_option maxHeartbeats 0
set_option maxRecDepth 20000
open QG MeasureTheory
set_option linter.concreteInstances false
namespace Cb10

theorem certificate : Evidence 28 10 1 1 7979050232392515218809019112960000000000000000000000 837391978775426613438900000000000000000 mult Cb10A.P0 Cb10B.P0 :=
  ⟨by decide, by decide, by decide +kernel, eqA, eqB, Cb10B.edge, Cb10A.small,
    Cb10B.small, Cb10A.goodpriced, Cb10B.goodpriced⟩

theorem costEq : cost 1 1 = mass := by
  funext a
  cases h : a.B <;> by_cases hj : a.J = 4 <;> simp [cost,mass,h,hj]

theorem bound [MeasurableSpace Atom] {μ : Measure Atom} {q p : ℝ}
    (H : Reduced μ q 10) (hm : Mean μ mass p) :
    q ≤ (49975513580946255/69065463228241448:ℝ) * p ∧
    (0 < q → (∀ᵐ a ∂μ, a.B = true → a.J = 4 → a.x < 1) → q < (49975513580946255/69065463228241448:ℝ) * p) := by
  rw [← costEq] at hm
  have he := Cert.support certificate H hm
  have eq : ((7979050232392515218809019112960000000000000000000000:ℤ):ℝ) / factor 10 837391978775426613438900000000000000000 = (49975513580946255/69065463228241448:ℝ) := by
    norm_num [factor, Nat.factorial]
  rw [eq] at he
  exact he

end Cb10

theorem QG.Joint.b10 [MeasurableSpace Atom] {μ : Measure Atom} {q h w : ℝ} {N : ℕ}
    (H : Joint μ q h w N) (hn : 10 ≤ N) : q < (49975513580946255/69065463228241448:ℝ) := by
  have R : Reduced μ q 10 := ⟨H.support,H.cubic,fun i j hi hj hu =>
    H.rows i j hi hj (hu.trans hn)⟩
  simpa only [mul_one] using (Cb10.bound R H.one).2 H.positive H.noEdge
#print axioms QG.Joint.b10
