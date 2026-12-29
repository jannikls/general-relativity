import LCg22
import Integration
open Cert
set_option maxHeartbeats 0
set_option maxRecDepth 20000
open QG MeasureTheory
set_option linter.concreteInstances false
namespace Cg22

theorem certificate : Evidence 56 22 0 0 2919635501743690354882160290508880725834925715540398097567211748214105072778615811767578125000000000000000000000000000000000000000000 3154632075205709790127030977026468537693794669338007868935068472637794911861419677734375000 mult Cg22A.P0 Cg22B.P0 :=
  ⟨by decide, by decide, by decide +kernel, eqA, eqB, Cg22B.edge, Cg22A.small,
    Cg22B.small, Cg22A.goodpriced, Cg22B.goodpriced⟩

theorem costEq : cost 0 0 = inB4 := by
  funext a
  cases h : a.B <;> by_cases hj : a.J = 4 <;> simp [cost,inB4,h,hj]

theorem bound [MeasurableSpace Atom] {μ : Measure Atom} {q p : ℝ}
    (H : Reduced μ q 22) (hm : Mean μ inB4 p) :
    q ≤ (4635080675542695805216408450280330704599563393750/6327185414227758888206977596656448993246856531677:ℝ) * p ∧
    (0 < q → (∀ᵐ a ∂μ, a.B = true → a.J = 4 → a.x < 1) → q < (4635080675542695805216408450280330704599563393750/6327185414227758888206977596656448993246856531677:ℝ) * p) := by
  rw [← costEq] at hm
  have he := Cert.support certificate H hm
  have eq : ((2919635501743690354882160290508880725834925715540398097567211748214105072778615811767578125000000000000000000000000000000000000000000:ℤ):ℝ) / factor 22 3154632075205709790127030977026468537693794669338007868935068472637794911861419677734375000 = (4635080675542695805216408450280330704599563393750/6327185414227758888206977596656448993246856531677:ℝ) := by
    norm_num [factor, Nat.factorial]
  rw [eq] at he
  exact he

end Cg22

theorem QG.Joint.g22 [MeasurableSpace Atom] {μ : Measure Atom} {q h w : ℝ} {N : ℕ}
    (H : Joint μ q h w N) (hn : 22 ≤ N) : q < (4635080675542695805216408450280330704599563393750/6327185414227758888206977596656448993246856531677:ℝ) * w := by
  have R : Reduced μ q 22 := ⟨H.support,H.cubic,fun i j hi hj hu =>
    H.rows i j hi hj (hu.trans hn)⟩
  exact (Cg22.bound R H.wave).2 H.positive H.noEdge
#print axioms QG.Joint.g22
