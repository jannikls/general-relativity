import LCb22
import Integration
open Cert
set_option maxHeartbeats 0
set_option maxRecDepth 20000
open QG MeasureTheory
set_option linter.concreteInstances false
namespace Cb22

theorem certificate : Evidence 56 22 1 1 27515432825647323532082371501305907437749272773885946760388255054004291591685396830078125000000000000000000000000000000000000000000 30100154846053264879719496209930042865972540124966488853786358959041535854339599609375000 mult Cb22A.P0 Cb22B.P0 :=
  ⟨by decide, by decide, by decide +kernel, eqA, eqB, Cb22B.edge, Cb22A.small,
    Cb22B.small, Cb22A.goodpriced, Cb22B.goodpriced⟩

theorem costEq : cost 1 1 = mass := by
  funext a
  cases h : a.B <;> by_cases hj : a.J = 4 <;> simp [cost,mass,h,hj]

theorem bound [MeasurableSpace Atom] {μ : Measure Atom} {q p : ℝ}
    (H : Reduced μ q 22) (hm : Mean μ mass p) :
    q ≤ (131177931088991144137757672307398910932311790/181295215477185907017952558048689800526379353:ℝ) * p ∧
    (0 < q → (∀ᵐ a ∂μ, a.B = true → a.J = 4 → a.x < 1) → q < (131177931088991144137757672307398910932311790/181295215477185907017952558048689800526379353:ℝ) * p) := by
  rw [← costEq] at hm
  have he := Cert.support certificate H hm
  have eq : ((27515432825647323532082371501305907437749272773885946760388255054004291591685396830078125000000000000000000000000000000000000000000:ℤ):ℝ) / factor 22 30100154846053264879719496209930042865972540124966488853786358959041535854339599609375000 = (131177931088991144137757672307398910932311790/181295215477185907017952558048689800526379353:ℝ) := by
    norm_num [factor, Nat.factorial]
  rw [eq] at he
  exact he

end Cb22

theorem QG.Joint.b22 [MeasurableSpace Atom] {μ : Measure Atom} {q h w : ℝ} {N : ℕ}
    (H : Joint μ q h w N) (hn : 22 ≤ N) : q < (131177931088991144137757672307398910932311790/181295215477185907017952558048689800526379353:ℝ) := by
  have R : Reduced μ q 22 := ⟨H.support,H.cubic,fun i j hi hj hu =>
    H.rows i j hi hj (hu.trans hn)⟩
  simpa only [mul_one] using (Cb22.bound R H.one).2 H.positive H.noEdge
#print axioms QG.Joint.b22
