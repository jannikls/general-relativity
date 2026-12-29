import LCs28
import Integration
open Cert
set_option maxHeartbeats 0
set_option maxRecDepth 20000
open QG MeasureTheory
set_option linter.concreteInstances false
namespace Cs28

theorem certificate : Evidence 68 28 0 1 19233919422388631889595074011133674770381653199194331392059281046007147396375035545054859251960553299641900540688365952068344673214332848308224000000000000 284519460613742340546314557018698429149815675879564944845811997995436425237709826551751789223840 mult Cs28A.P0 Cs28B.P0 :=
  ⟨by decide, by decide, by decide +kernel, eqA, eqB, Cs28B.edge, Cs28A.small,
    Cs28B.small, Cs28A.goodpriced, Cs28B.goodpriced⟩

theorem costEq : cost 0 1 = inB := by
  funext a
  cases h : a.B <;> by_cases hj : a.J = 4 <;> simp [cost,inB,h,hj]

theorem bound [MeasurableSpace Atom] {μ : Measure Atom} {q p : ℝ}
    (H : Reduced μ q 28) (hm : Mean μ inB p) :
    q ≤ (275054986575440198803024621089843346942547011112260603/378220750321658361380427296871108890684383017948619680:ℝ) * p ∧
    (0 < q → (∀ᵐ a ∂μ, a.B = true → a.J = 4 → a.x < 1) → q < (275054986575440198803024621089843346942547011112260603/378220750321658361380427296871108890684383017948619680:ℝ) * p) := by
  rw [← costEq] at hm
  have he := Cert.support certificate H hm
  have eq : ((19233919422388631889595074011133674770381653199194331392059281046007147396375035545054859251960553299641900540688365952068344673214332848308224000000000000:ℤ):ℝ) / factor 28 284519460613742340546314557018698429149815675879564944845811997995436425237709826551751789223840 = (275054986575440198803024621089843346942547011112260603/378220750321658361380427296871108890684383017948619680:ℝ) := by
    norm_num [factor, Nat.factorial]
  rw [eq] at he
  exact he

end Cs28

theorem QG.Joint.s28 [MeasurableSpace Atom] {μ : Measure Atom} {q h w : ℝ} {N : ℕ}
    (H : Joint μ q h w N) (hn : 28 ≤ N) : q < (275054986575440198803024621089843346942547011112260603/378220750321658361380427296871108890684383017948619680:ℝ) * (1-|h|) := by
  have R : Reduced μ q 28 := ⟨H.support,H.cubic,fun i j hi hj hu =>
    H.rows i j hi hj (hu.trans hn)⟩
  obtain ⟨p,hp⟩ := H.sector
  obtain ⟨_,hs,hs'⟩ := H.sign
  exact lt_of_lt_of_le ((Cs28.bound R hp).2 H.positive H.noEdge)
    (mul_le_mul_of_nonneg_left (projected_sign hs hp H.one hs') (by norm_num))
#print axioms QG.Joint.s28
