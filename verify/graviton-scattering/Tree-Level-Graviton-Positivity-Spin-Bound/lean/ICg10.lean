import LCg10
import Integration
open Cert
set_option maxHeartbeats 0
set_option maxRecDepth 20000
open QG MeasureTheory
set_option linter.concreteInstances false
namespace Cg10

theorem certificate : Evidence 28 10 0 0 3744834242402887142694366303682560000000000000000000000 388185398840609605776641100000000000000000 mult Cg10A.P0 Cg10B.P0 :=
  ⟨by decide, by decide, by decide +kernel, eqA, eqB, Cg10B.edge, Cg10A.small,
    Cg10B.small, Cg10A.goodpriced, Cg10B.goodpriced⟩

theorem costEq : cost 0 0 = inB4 := by
  funext a
  cases h : a.B <;> by_cases hj : a.J = 4 <;> simp [cost,inB4,h,hj]

theorem bound [MeasurableSpace Atom] {μ : Measure Atom} {q p : ℝ}
    (H : Reduced μ q 10) (hm : Mean μ inB4 p) :
    q ≤ (266536072431713360/363821748043315729:ℝ) * p ∧
    (0 < q → (∀ᵐ a ∂μ, a.B = true → a.J = 4 → a.x < 1) → q < (266536072431713360/363821748043315729:ℝ) * p) := by
  rw [← costEq] at hm
  have he := Cert.support certificate H hm
  have eq : ((3744834242402887142694366303682560000000000000000000000:ℤ):ℝ) / factor 10 388185398840609605776641100000000000000000 = (266536072431713360/363821748043315729:ℝ) := by
    norm_num [factor, Nat.factorial]
  rw [eq] at he
  exact he

end Cg10

theorem QG.Joint.g10 [MeasurableSpace Atom] {μ : Measure Atom} {q h w : ℝ} {N : ℕ}
    (H : Joint μ q h w N) (hn : 10 ≤ N) : q < (266536072431713360/363821748043315729:ℝ) * w := by
  have R : Reduced μ q 10 := ⟨H.support,H.cubic,fun i j hi hj hu =>
    H.rows i j hi hj (hu.trans hn)⟩
  exact (Cg10.bound R H.wave).2 H.positive H.noEdge
#print axioms QG.Joint.g10
