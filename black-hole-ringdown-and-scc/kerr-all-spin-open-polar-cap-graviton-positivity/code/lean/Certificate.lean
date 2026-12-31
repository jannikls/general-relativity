import Budget
namespace Polar
noncomputable section
open Real Set
set_option maxHeartbeats 3000000
def rows : List Cell := [
  ⟨0, 2000, 7569, 4846⟩,
  ⟨2000, 2500, 13839, 4876⟩,
  ⟨2500, 3200, 13772, 4935⟩,
  ⟨3200, 4000, 13739, 4993⟩,
  ⟨4000, 5000, 13665, 5023⟩,
  ⟨5000, 6500, 13465, 5059⟩,
  ⟨6500, 8000, 13441, 5011⟩,
  ⟨8000, 10000, 13321, 4961⟩,
  ⟨10000, 13000, 12764, 5010⟩,
  ⟨13000, 17000, 13015, 5162⟩,
  ⟨17000, 22000, 12907, 5366⟩,
  ⟨22000, 28000, 12751, 5573⟩,
  ⟨28000, 35000, 12355, 5823⟩,
  ⟨35000, 42000, 12219, 6015⟩,
  ⟨42000, 46000, 12142, 6074⟩,
  ⟨46000, 50000, 12047, 6572⟩]
def upperRows : List Cell := rows.drop 1

theorem rowCount : rows.length = 16 := by decide
theorem allPay : ∀ r ∈ rows, pay r 127 := by decide
theorem upperPay : ∀ r ∈ upperRows, pay r 357 := by decide
theorem cover (a : ℝ) (ha : 0 ≤ a) (hb : a ≤ 1/20) :
    ∃ r ∈ rows, inside r a ∧ (1/500 ≤ a → r ∈ upperRows) := by
  by_cases b : a < spin 2000
  · refine ⟨rows[0], by decide, ⟨?_,b.le⟩, ?_⟩
    · change spin 0 ≤ a
      simpa [spin] using ha
    · intro h
      unfold spin at b
      linarith
  have v0 := le_of_not_gt b
  rcases le_total a (spin 2500) with h|v1
  · exact ⟨rows[1], by decide, ⟨v0,h⟩, fun _ => by decide⟩
  rcases le_total a (spin 3200) with h|v2
  · exact ⟨rows[2], by decide, ⟨v1,h⟩, fun _ => by decide⟩
  rcases le_total a (spin 4000) with h|v3
  · exact ⟨rows[3], by decide, ⟨v2,h⟩, fun _ => by decide⟩
  rcases le_total a (spin 5000) with h|v4
  · exact ⟨rows[4], by decide, ⟨v3,h⟩, fun _ => by decide⟩
  rcases le_total a (spin 6500) with h|v5
  · exact ⟨rows[5], by decide, ⟨v4,h⟩, fun _ => by decide⟩
  rcases le_total a (spin 8000) with h|v6
  · exact ⟨rows[6], by decide, ⟨v5,h⟩, fun _ => by decide⟩
  rcases le_total a (spin 10000) with h|v7
  · exact ⟨rows[7], by decide, ⟨v6,h⟩, fun _ => by decide⟩
  rcases le_total a (spin 13000) with h|v8
  · exact ⟨rows[8], by decide, ⟨v7,h⟩, fun _ => by decide⟩
  rcases le_total a (spin 17000) with h|v9
  · exact ⟨rows[9], by decide, ⟨v8,h⟩, fun _ => by decide⟩
  rcases le_total a (spin 22000) with h|v10
  · exact ⟨rows[10], by decide, ⟨v9,h⟩, fun _ => by decide⟩
  rcases le_total a (spin 28000) with h|v11
  · exact ⟨rows[11], by decide, ⟨v10,h⟩, fun _ => by decide⟩
  rcases le_total a (spin 35000) with h|v12
  · exact ⟨rows[12], by decide, ⟨v11,h⟩, fun _ => by decide⟩
  rcases le_total a (spin 42000) with h|v13
  · exact ⟨rows[13], by decide, ⟨v12,h⟩, fun _ => by decide⟩
  rcases le_total a (spin 46000) with h|v14
  · exact ⟨rows[14], by decide, ⟨v13,h⟩, fun _ => by decide⟩
  have v15 : a ≤ spin 50000 := by unfold spin; linarith
  exact ⟨rows[15],by decide,⟨v14,v15⟩,fun _ => by decide⟩

theorem northSmall {C : Field} (e : Inputs C rows) {a : ℝ} (ha : 0 < a) (hb : a ≤ 1/20) :
    ∀ t ∈ Icc (0:ℝ) (1/4), 127/10000 ≤ N C a t := by
  intro t ht
  obtain ⟨r,hr,h,_⟩ := cover a ha.le hb
  simpa using scaleBudget (e r hr a ha h t ht) (allPay r hr) ha hb (northInside ht)
theorem northStrong {C : Field} (e : Inputs C rows) {a : ℝ} (ha : 1/500 ≤ a) (hb : a ≤ 1/20) :
    ∀ t ∈ Icc (0:ℝ) (1/4), 357/10000 ≤ N C a t := by
  intro t ht
  have hp : 0 < a := by linarith
  obtain ⟨r,hr,h,k⟩ := cover a hp.le hb
  simpa using scaleBudget (e r hr a hp h t ht) (upperPay r (k ha)) hp hb (northInside ht)
theorem smallSpin {C : Field} (e : Inputs C rows) (sym : EvenPoles C)
    (a : ℝ) (ha : a ∈ Ioc (0:ℝ) (1/20)) : ∀ t ∈ caps, 127/10000 ≤ N C a t :=
  reflectBound sym ⟨ha.1,by linarith [ha.2]⟩ (northSmall e ha.1 ha.2)
theorem stronger {C : Field} (e : Inputs C rows) (sym : EvenPoles C)
    (a : ℝ) (ha : a ∈ Icc (1/500:ℝ) (1/20)) : ∀ t ∈ caps, 357/10000 ≤ N C a t :=
  reflectBound sym ⟨by linarith [ha.1],by linarith [ha.2]⟩ (northStrong e ha.1 ha.2)
theorem uniformAtZero {C : Field} (e : Inputs C rows) (sym : EvenPoles C)
    (δ : ℝ) (h : 0 < δ) :
    ∃ a : ℝ, 0 < a ∧ a < δ ∧ ∀ t ∈ caps, 127/10000 ≤ N C a t := by
  have hp : 0 < min (δ/2) (1/20) := by positivity
  exact ⟨_,hp,lt_of_le_of_lt (min_le_left _ _) (by linarith),smallSpin e sym _ ⟨hp,min_le_right _ _⟩⟩
theorem smallCoefficient {C : Field} (e : Inputs C rows) (sym : EvenPoles C)
    (a : ℝ) (ha : a ∈ Ioc (0:ℝ) (1/20)) (t : ℝ) (ht : t ∈ caps) :
    126/10000/a^3 ≤ C a t :=
  coefficient ha.1 (positiveScale ht ha.1 ha.2 (smallSpin e sym a ha t ht))

structure Evidence (C : Field) : Prop where
  low : Inputs C rows
  mirror : EvenPoles C
  ultra : Ultra.Inputs C Ultra.rows
  bridge : Join.CapInputs C
  old : Join.Old C

theorem aboveSeam {C : Field} (ev : Evidence C) (a : ℝ) (ha : a ∈ Ico (1/20:ℝ) 1)
    (t : ℝ) (ht : t ∈ caps) : Join.Target a (C a t) :=
  Join.bothCaps C ev.ultra ev.bridge ev.old a ha t ht (ev.mirror a ⟨by linarith [ha.1],ha.2⟩ t ht)

theorem doubleSeam {C : Field} (ev : Evidence C) (t : ℝ) (ht : t ∈ caps) :
    357/10000 ≤ N C (1/20) t ∧ Join.Target (1/20) (C (1/20) t) :=
  ⟨stronger ev.low ev.mirror _ (by constructor <;> norm_num) t ht,
    aboveSeam ev _ (by constructor <;> norm_num) t ht⟩

theorem allSpin {C : Field} (ev : Evidence C) (a : ℝ) (ha : a ∈ Ioo (0:ℝ) 1)
    (t : ℝ) (ht : t ∈ caps) : Join.Target a (C a t) := by
  rw [← spinInterval] at ha
  rcases ha with h|h
  · exact highScale h.1 h.2 (positiveScale ht h.1 h.2 (smallSpin ev.low ev.mirror a h t ht))
  · exact aboveSeam ev a h t ht

theorem positive {C : Field} (ev : Evidence C) (a : ℝ) (ha : a ∈ Ioo (0:ℝ) 1)
    (t : ℝ) (ht : t ∈ caps) : 0 < C a t :=
  lt_of_lt_of_le (by norm_num) (allSpin ev a ha t ht).1

theorem latitudeCap {t : ℝ} (ht : t ∈ Icc (0:ℝ) π) (hc : cos (1/4) ≤ |cos t|) : t ∈ caps := by
  rcases le_total 0 (cos t) with h|h
  · rw [abs_of_nonneg h] at hc
    exact Or.inl ⟨ht.1, Real.strictAntiOn_cos.le_iff_ge
      ⟨by norm_num, by linarith [pi_gt_three]⟩ ht |>.mp hc⟩
  · rw [abs_of_nonpos h,← Real.cos_pi_sub] at hc
    have u : π-t ∈ Icc (0:ℝ) π := ⟨by linarith [ht.2],by linarith [ht.1]⟩
    have k : π-t ≤ 1/4 := (Real.strictAntiOn_cos.le_iff_ge
      ⟨by norm_num, by linarith [pi_gt_three]⟩ u).mp hc
    exact Or.inr ⟨by linarith,ht.2⟩
theorem openDomain {X : Type*} [TopologicalSpace X] {z : X → ℝ} (hz : Continuous z) :
    IsOpen {p : X | cos (1/4) < |z p|} := isOpen_lt continuous_const hz.abs
theorem openPositive {C : Field} (ev : Evidence C) (a : ℝ) (ha : a ∈ Ioo (0:ℝ) 1)
    {t : ℝ} (ht : t ∈ Icc (0:ℝ) π) (hc : cos (1/4) < |cos t|) : 0 < C a t :=
  positive ev a ha t (latitudeCap ht hc.le)
end
end Polar
#print axioms Polar.rowCount
#print axioms Polar.allPay
#print axioms Polar.upperPay
#print axioms Polar.cover
#print axioms Polar.northSmall
#print axioms Polar.northStrong
#print axioms Polar.smallSpin
#print axioms Polar.stronger
#print axioms Polar.uniformAtZero
#print axioms Polar.smallCoefficient
#print axioms Polar.aboveSeam
#print axioms Polar.doubleSeam
#print axioms Polar.allSpin
#print axioms Polar.positive
#print axioms Polar.latitudeCap
#print axioms Polar.openDomain
#print axioms Polar.openPositive
