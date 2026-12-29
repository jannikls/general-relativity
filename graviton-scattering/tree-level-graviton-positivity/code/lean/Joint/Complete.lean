import Joint.Inhabited
import Joint.Trace
import Joint.Tail
import Joint.Exclude
import ICb22
import ICs22
import ICg22

noncomputable section
namespace QG
open MeasureTheory Set Real
set_option linter.concreteInstances false
set_option maxHeartbeats 1500000

def B22 : ℝ := 131177931088991144137757672307398910932311790/181295215477185907017952558048689800526379353
def S22 : ℝ := 10666606853877959354184230956854684577355/14667365564973553239747174195844189374096
def G22 : ℝ := 4635080675542695805216408450280330704599563393750/6327185414227758888206977596656448993246856531677

/-- The angular test in the conclusion uses an actual angular mean if supplied.
    No angular equality or homogeneous dispersion relation is inferred from density caps. -/
def Compatible [MeasurableSpace Atom] (μ : Measure Atom) (q h w : ℝ) : Prop :=
  0 < q ∧ q < B22 ∧ q < S22 * (1-|h|) ∧ q < G22 * w ∧
  (∀ n, 3 ≤ n → n ≤ 22 → Mean μ (tailRow n) 0) ∧
  ∃ W κ c S p m T : ℝ,
    CapData μ W ∧ TraceData μ S T ∧ 0 < κ ∧ 0 < c ∧ 0 < T ∧
    W = 2*π*κ*S ∧ S = p+m ∧ h*S = p-m ∧ q*S = 9*c^2/4 ∧
    0 < p ∧ 0 < m ∧ S ≤ T/4 ∧ |p-m| ≤ T/8 ∧ max p m ≤ 3*T/16 ∧
    9*c^2/4 < min (B22*S) (2*S22*min p m) ∧ 9*c^2 < B22*T ∧
    (∀ Q, Mean μ Grid.angular Q → W*Q ≤ 18397)

theorem Joint.compatibility [MeasurableSpace Atom] {μ : Measure Atom} {q h w : ℝ} {N : ℕ}
    (H : Joint μ q h w N) (hn : 22 ≤ N) : Compatible μ q h w := by
  have b : q < B22 := H.b22 hn
  have s : q < S22 * (1-|h|) := H.s22 hn
  have g : q < G22 * w := H.g22 hn
  obtain ⟨W,S,T,hc,ht⟩ := H.joint
  obtain ⟨hs,hd⟩ := H.traceBounds ht
  have hw := hc.positive
  have hp := ht.quartic
  have hq := H.positive
  let κ := W/(2*π*S)
  let c := Real.sqrt (4*q*S/9)
  let p := (S+h*S)/2
  let m := (S-h*S)/2
  have he : q*S = 9*c^2/4 := by unfold c; rw [Real.sq_sqrt (by positivity)]; ring
  have h₁ : S = p+m := by unfold p m; ring
  have h₂ : h*S = p-m := by unfold p m; ring
  rw [← abs_of_pos hp,← abs_mul,h₂] at hd
  have hb : 9*c^2/4 < B22*S := he ▸ mul_lt_mul_of_pos_right b hp
  have hh : 9*c^2/4 < 2*S22*min p m := by
    have e : (1-|h|)*S = 2*min p m := by
      rw [sub_mul,one_mul,← abs_of_pos hp,← abs_mul,h₂,abs_of_pos hp,h₁]
      rcases le_total p m with hm|hm
      · rw [min_eq_left hm,abs_of_nonpos (sub_nonpos.mpr hm)]; ring
      · rw [min_eq_right hm,abs_of_nonneg (sub_nonneg.mpr hm)]; ring
    rw [← he]
    have := mul_lt_mul_of_pos_right s hp
    rw [mul_assoc, e] at this
    linarith only [this]
  have mm : 0 < min p m := pos_of_mul_pos_right
    (lt_trans (by rw [← he]; positivity) hh) (by norm_num [S22])
  refine ⟨hq,b,s,g,fun n h₃ h₂₂ => H.tail h₃ (h₂₂.trans hn), W,κ,c,S,p,m,T,hc,ht,
    by unfold κ; positivity, by unfold c; positivity, by linarith, by unfold κ; field_simp,
    h₁,h₂,he,(lt_min_iff.mp mm).1,(lt_min_iff.mp mm).2,hs,hd,?_,lt_min hb hh,?_,?_⟩
  · rw [max_le_iff]
    constructor <;> linarith [le_abs_self (p-m),neg_le_abs (p-m)]
  · linarith only [hb,mul_le_mul_of_nonneg_left hs (by norm_num [B22] : 0 ≤ B22)]
  · intro Q hQ
    simpa using Grid.residual hc H.support hQ
      (H.rows 0 2 (by omega) (by omega) (by omega)) (H.rows 0 10 (by omega) (by omega) (by omega))

attribute [local instance] Wit.waves
theorem compatible_example :
    ∃ q w, Joint (Wit.μ Wit.sample) q 0 w 22 ∧ 0 < q ∧ Compatible (Wit.μ Wit.sample) q 0 w := by
  obtain ⟨q,w,H⟩ := Wit.joint_inhabited
  exact ⟨q,w,H,H.positive,H.compatibility le_rfl⟩
end QG
#print axioms QG.Joint.compatibility
#print axioms QG.compatible_example
