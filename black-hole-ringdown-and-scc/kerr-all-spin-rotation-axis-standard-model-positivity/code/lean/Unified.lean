import Budget
import Channels
open Set KerrCover
namespace Matter
set_option maxHeartbeats 4000000
set_option maxRecDepth 20000

abbrev Flux := ℝ → ℝ → ℝ

noncomputable def total (G P W : Flux) (n : ℕ) (a t : ℝ) :=
  (Channels.grav:ℝ)*G a t + (Channels.light:ℝ)*P a t +
  n*(Channels.weyl:ℝ)*W a t

-- The witnesses are nonnegative contributions to an upper bound on the loss,
-- in millionths. The comparison with the physical sum is an external premise.
def Paid (l : Loss) (x : ℝ) : Prop :=
  ∃ d h r f : ℝ, 0 ≤ d ∧ 0 ≤ h ∧ 0 ≤ r ∧ 0 ≤ f ∧
    d ≤ l.band ∧ h ≤ l.contour ∧ r ≤ l.vertical ∧ f ≤ l.tail ∧
    -(d+h+r+f) ≤ 1000000*x

theorem paid {l : Loss} {x : ℝ} (p : Paid l x) : -(l.sum:ℝ) ≤ 1000000*x := by
  obtain ⟨d,h,r,f,_,_,_,_,a,b,c,e,i⟩ := p
  unfold Loss.sum
  push_cast
  linarith

def Inputs (G P W : Flux) : Prop :=
  ∀ i ∈ cells, ∀ a ∈ Icc (L i.old) (R i.old), ∀ t ∈ Icc 0 (Real.pi/2),
    Estimate i.updated (G a t) ∧ Paid i.photon (P a t) ∧ Paid i.neutrino (W a t)

theorem locate (a : ℝ) (ha : a ∈ Icc (2040/3001:ℝ) (1300/1301)) :
    ∃ i ∈ cells, a ∈ Icc (L i.old) (R i.old) := by
  rw [← Merger.bottom, ← endpoint] at ha
  obtain ⟨hc,_⟩ := Merger.sound Merger.allCheck
  obtain ⟨j,hj,h⟩ := cover hc (by decide) a ha
  rw [← same] at hj
  obtain ⟨i,hi,he⟩ := List.mem_map.mp hj
  exact ⟨i,hi,by rw [he]; exact h⟩

theorem budget {i : Cell} (hi : i ∈ cells) {g p w : ℝ}
    (eg : Estimate i.updated g) (ep : Paid i.photon p) (ew : Paid i.neutrino w) :
    (10339:ℝ)/1000000 ≤ g+p+w ∧ (9387:ℝ)/1000000 ≤ g+p+3*w := by
  have b := List.all_eq_true.mp every i hi
  rw [test, decide_eq_true_eq] at b
  obtain ⟨_,eqf,h1,h3,c1,c3⟩ := b
  have ok : valid i.updated i.floor := ⟨le_rfl,eqf.le⟩
  have hg : (i.floor:ℝ)/1000000 ≤ g := (assembly ok eg).2
  have a : (10339:ℝ) + i.photon.sum + i.neutrino.sum ≤ i.floor := by
    exact_mod_cast (show 10339 + i.photon.sum + i.neutrino.sum ≤ i.floor by omega)
  have d : (9387:ℝ) + i.photon.sum + 3*i.neutrino.sum ≤ i.floor := by
    exact_mod_cast (show 9387 + i.photon.sum + 3*i.neutrino.sum ≤ i.floor by omega)
  constructor <;> linarith only [a,d,hg,paid ep,paid ew]

theorem cases13 (G P W : Flux) (e : Inputs G P W) (a : ℝ)
    (ha : a ∈ Icc (2040/3001:ℝ) (1300/1301)) (t : ℝ) (ht : t ∈ Icc 0 (Real.pi/2)) :
    (10339:ℝ)/1000000 ≤ total G P W 1 a t ∧
    (9387:ℝ)/1000000 ≤ total G P W 3 a t := by
  obtain ⟨i,hi,h⟩ := locate a ha
  obtain ⟨eg,ep,ew⟩ := e i hi a h t ht
  obtain ⟨a1,a2,a3,_⟩ := Channels.weights
  simpa [total,a1,a2,a3] using budget hi eg ep ew

theorem unified (G P W : Flux) (e : Inputs G P W) :
    ∀ a ∈ Icc (2040/3001:ℝ) (1300/1301), ∀ t ∈ Icc 0 (Real.pi/2),
    ∀ n : ℕ, n = 1 ∨ n = 3 →
      0 < (9387:ℝ)/1000000 ∧ (9387:ℝ)/1000000 ≤ total G P W n a t := by
  intro a ha t ht n hn
  obtain ⟨j,k⟩ := cases13 G P W e a ha t ht
  refine ⟨by norm_num,?_⟩
  rcases hn with rfl | rfl
  · linarith only [j]
  · exact k

theorem requested (G P W : Flux) (e : Inputs G P W) :
    ∀ a ∈ Icc (69/100:ℝ) (1300/1301), ∀ t ∈ Icc 0 (Real.pi/2),
    ∀ n : ℕ, n = 1 ∨ n = 3 →
      0 < (9387:ℝ)/1000000 ∧ (9387:ℝ)/1000000 ≤ total G P W n a t := by
  intro a ha
  exact unified G P W e a ⟨le_trans (by norm_num) ha.1,ha.2⟩

#print axioms paid
#print axioms locate
#print axioms budget
#print axioms cases13
#print axioms unified
#print axioms requested
end Matter
