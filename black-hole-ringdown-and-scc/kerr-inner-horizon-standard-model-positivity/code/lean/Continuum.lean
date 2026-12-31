import Extension
open Set KerrCover Matter
namespace Complete
set_option maxHeartbeats 12000000
set_option maxRecDepth 65536

def Inputs (G P W : Flux) : Prop :=
  ∀ i ∈ ledger270, ∀ a ∈ Icc (L i.old) (R i.old), ∀ θ ∈ Icc 0 (Real.pi/2),
    Estimate i.updated (G a θ) ∧ Paid i.photon (P a θ) ∧ Paid i.neutrino (W a θ)

theorem width : (1:ℝ)/2 < 1300/1301 - 18700/37469 := by norm_num

theorem seam : spin 2550 = 2040/3001 ∧
    Icc (18700/37469:ℝ) (2040/3001) ∪ Icc (2040/3001:ℝ) (1300/1301) =
    Icc (18700/37469:ℝ) (1300/1301) :=
  ⟨HalfSpin.common, HalfSpin.joinedDomains⟩

theorem locate270 (a : ℝ) (ha : a ∈ Icc (18700/37469:ℝ) (1300/1301)) :
    ∃ i ∈ ledger270, a ∈ Icc (L i.old) (R i.old) := by
  rw [← HalfSpin.leftEnd, ← endpoint] at ha
  obtain ⟨hc,_⟩ := Merger.sound HalfSpin.entireCheck
  obtain ⟨j,hj,h⟩ := cover hc (by decide) a ha
  rw [← projection] at hj
  obtain ⟨i,hi,he⟩ := List.mem_map.mp hj
  exact ⟨i,hi,by rw [he]; exact h⟩

theorem lossBelow {i : Cell} (hi : i ∈ ledger270) :
    i.photon.sum + i.neutrino.sum < i.floor ∧
    i.photon.sum + 3*i.neutrino.sum < i.floor := by
  have b := List.all_eq_true.mp checks i hi
  rw [test, decide_eq_true_eq] at b
  obtain ⟨_,_,a,d,c,e⟩ := b
  omega

theorem localBounds {i : Cell} (hi : i ∈ ledger270) {g p w : ℝ}
    (eg : Estimate i.updated g) (ep : Paid i.photon p) (ew : Paid i.neutrino w) :
    (i.one:ℝ)/1000000 ≤ g+p+w ∧ (i.three:ℝ)/1000000 ≤ g+p+3*w := by
  have b := List.all_eq_true.mp checks i hi
  rw [test, decide_eq_true_eq] at b
  obtain ⟨_,eqf,h1,h3,_,_⟩ := b
  have ok : valid i.updated i.floor := ⟨le_rfl,eqf.le⟩
  have hg : (i.floor:ℝ)/1000000 ≤ g := (assembly ok eg).2
  have a : (i.one:ℝ) + i.photon.sum + i.neutrino.sum = i.floor := by exact_mod_cast h1
  have d : (i.three:ℝ) + i.photon.sum + 3*i.neutrino.sum = i.floor := by exact_mod_cast h3
  constructor <;> linarith only [a,d,hg,paid ep,paid ew]

theorem unified270 (G P W : Flux) (e : Inputs G P W) :
    ∀ a ∈ Icc (18700/37469:ℝ) (1300/1301), ∀ θ ∈ Icc 0 (Real.pi/2),
    (10339:ℝ)/1000000 ≤ total G P W 1 a θ ∧
    (9387:ℝ)/1000000 ≤ total G P W 3 a θ := by
  intro a ha θ ht
  obtain ⟨i,hi,h⟩ := locate270 a ha
  obtain ⟨eg,ep,ew⟩ := e i hi a h θ ht
  have b := List.all_eq_true.mp checks i hi
  rw [test, decide_eq_true_eq] at b
  obtain ⟨_,_,_,_,h1,h3⟩ := b
  obtain ⟨a1,a2,a3,_⟩ := Channels.weights
  have r : (i.one:ℝ)/1000000 ≤ total G P W 1 a θ ∧
      (i.three:ℝ)/1000000 ≤ total G P W 3 a θ := by
    simpa [total,a1,a2,a3] using localBounds hi eg ep ew
  have h1' : (10339:ℝ) ≤ i.one := by exact_mod_cast h1
  have h3' : (9387:ℝ) ≤ i.three := by exact_mod_cast h3
  constructor <;> linarith only [h1',h3',r.1,r.2]

theorem positive (G P W : Flux) (e : Inputs G P W) :
    ∀ a ∈ Icc (18700/37469:ℝ) (1300/1301), ∀ θ ∈ Icc 0 (Real.pi/2),
    ∀ n : ℕ, n = 1 ∨ n = 3 → 0 < total G P W n a θ := by
  intro a ha θ ht n hn
  obtain ⟨h,k⟩ := unified270 G P W e a ha θ ht
  rcases hn with rfl | rfl
  · exact lt_of_lt_of_le (by norm_num) h
  · exact lt_of_lt_of_le (by norm_num) k

theorem halfThroughTop (G P W : Flux) (e : Inputs G P W) :
    ∀ a ∈ Icc (1/2:ℝ) (1300/1301), ∀ θ ∈ Icc 0 (Real.pi/2),
    (10339:ℝ)/1000000 ≤ total G P W 1 a θ ∧
    (9387:ℝ)/1000000 ≤ total G P W 3 a θ := by
  intro a ha
  exact unified270 G P W e a ⟨le_trans (by norm_num) ha.1,ha.2⟩

#print axioms width
#print axioms seam
#print axioms locate270
#print axioms lossBelow
#print axioms localBounds
#print axioms unified270
#print axioms positive
#print axioms halfThroughTop
end Complete
