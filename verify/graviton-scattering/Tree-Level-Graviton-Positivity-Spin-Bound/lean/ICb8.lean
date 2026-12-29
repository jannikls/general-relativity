import LCb8
import Integration
open Cert
set_option maxHeartbeats 0
set_option maxRecDepth 20000
open QG MeasureTheory
set_option linter.concreteInstances false
namespace Cb8

theorem certificate : Evidence 28 8 1 1 1013010639602696185651200000000000000000000 860917283738612100000000000000000 mult Cb8A.P0 Cb8B.P0 :=
  ⟨by decide, by decide, by decide +kernel, eqA, eqB, Cb8B.edge, Cb8A.small,
    Cb8B.small, Cb8A.goodpriced, Cb8B.goodpriced⟩

theorem costEq : cost 1 1 = mass := by
  funext a
  cases h : a.B <;> by_cases hj : a.J = 4 <;> simp [cost,mass,h,hj]

theorem bound [MeasurableSpace Atom] {μ : Measure Atom} {q p : ℝ}
    (H : Reduced μ q 8) (hm : Mean μ mass p) :
    q ≤ (2074997738335/2866857421707:ℝ) * p ∧
    (0 < q → (∀ᵐ a ∂μ, a.B = true → a.J = 4 → a.x < 1) → q < (2074997738335/2866857421707:ℝ) * p) := by
  rw [← costEq] at hm
  have he := Cert.support certificate H hm
  have eq : ((1013010639602696185651200000000000000000000:ℤ):ℝ) / factor 8 860917283738612100000000000000000 = (2074997738335/2866857421707:ℝ) := by
    norm_num [factor, Nat.factorial]
  rw [eq] at he
  exact he

end Cb8

theorem QG.Joint.b8 [MeasurableSpace Atom] {μ : Measure Atom} {q h w : ℝ} {N : ℕ}
    (H : Joint μ q h w N) (hn : 8 ≤ N) : q < (2074997738335/2866857421707:ℝ) := by
  have R : Reduced μ q 8 := ⟨H.support,H.cubic,fun i j hi hj hu =>
    H.rows i j hi hj (hu.trans hn)⟩
  simpa only [mul_one] using (Cb8.bound R H.one).2 H.positive H.noEdge
#print axioms QG.Joint.b8
