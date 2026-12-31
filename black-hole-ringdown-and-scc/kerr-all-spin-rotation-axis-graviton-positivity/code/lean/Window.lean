import AdaptiveCover
open Set FiniteSpin
namespace LatitudeCover

theorem signs {z m : ℝ} (ha : 33/5 ≤ z) (hb : z ≤ 79/10) (hm : 0 < m) :
    (2*m - z*(31/100*m) ≤ 0) ∧ (13/125*m ≤ 2*m - z*(24/100*m)) := by
  constructor <;> linarith [mul_le_mul_of_nonneg_right ha hm.le,
    mul_le_mul_of_nonneg_right hb hm.le]

theorem chord {U A r : ℝ} (hr : r < 1) (h : U ≤ A + r*U) :
    U ≤ A/(1-r) := by
  rw [le_div_iff₀ (by linarith : 0 < 1-r)]
  linarith

theorem localBarrier {x y u w : ℝ} (h : y^2 ≤ x^2) (hw : 0 ≤ w) :
    u - (1-y^2)*w ≤ u - (1-x^2)*w := by
  linarith [mul_le_mul_of_nonneg_right h hw]

theorem positivePart {p l g h : ℝ} (hp : g ≤ p) (hq : h ≤ p) :
    max g h - l ≤ p - l := sub_le_sub (max_le hp hq) le_rfl

def window (p : Fin 13) : ℕ := 315 + 19*p.val
theorem windowLimits : window 0 = 315 ∧ window 12 = 543 ∧
    ∀ p : Fin 13, 315 ≤ window p ∧ window p ≤ 543 := by decide

def zone (j : Fin 256) : Fin 10 :=
  if j.val < 23 then 9 else if j.val < 50 then 8 else if j.val < 80 then 7
  else if j.val < 110 then 6 else if j.val < 161 then 5 else if j.val < 195 then 4
  else if j.val < 216 then 3 else if j.val < 226 then 2 else if j.val < 236 then 1 else 0

structure Strip where
  row : Row
  bounds : List (ℕ × ℕ)

def valid (s : Strip) : Bool :=
  decide (s.bounds.length = 10) &&
  s.bounds.all fun p => decide (s.row.gain + p.2 ≤ p.1 + s.row.high)

def Local (C : ℝ → ℝ → ℝ) (t : List Strip) : Prop :=
  ∀ s ∈ t, ∀ a ∈ Icc (spin s.row.r) (spin s.row.l), ∀ j : Fin 256,
    ∀ θ ∈ Icc ((j.val:ℝ)*Real.pi/512) (((j.val:ℝ)+1)*Real.pi/512),
      ∀ p : ℕ × ℕ, s.bounds[(zone j).val]? = some p →
        Estimate {s.row with gain := p.1, high := p.2} (C a θ)

theorem localToPanels (C : ℝ → ℝ → ℝ) {t : List Strip}
    (hv : t.all valid = true) (hh : Local C t) :
    PanelCover.OnPanels C (t.map Strip.row) := by
  intro i hi a ha j θ ht
  obtain ⟨s,hs,rfl⟩ := List.mem_map.mp hi
  have h := List.all_eq_true.mp hv s hs
  simp only [valid,Bool.and_eq_true,decide_eq_true_eq] at h
  have hz : (zone j).val < s.bounds.length := by rw [h.1]; exact (zone j).isLt
  let p := s.bounds[(zone j).val]
  have hm : p ∈ s.bounds := List.getElem_mem hz
  have hd : s.row.gain+p.2 ≤ p.1+s.row.high := of_decide_eq_true (List.all_eq_true.mp h.2 p hm)
  have hd' : (s.row.gain:ℝ)+p.2 ≤ (p.1:ℝ)+s.row.high := by exact_mod_cast hd
  obtain ⟨F,D,H,P,T,hF,hD,hH,hP,hT,hc⟩ := hh s hs a ha j θ ht p (List.getElem?_eq_getElem hz)
  change (p.1:ℝ) ≤ F at hF
  change H ≤ (p.2:ℝ) at hH
  exact ⟨s.row.gain,D,s.row.high,P,T,le_rfl,hD,le_rfl,hP,hT,by linarith⟩

end LatitudeCover
#print axioms LatitudeCover.signs
#print axioms LatitudeCover.chord
#print axioms LatitudeCover.localBarrier
#print axioms LatitudeCover.positivePart
#print axioms LatitudeCover.windowLimits
#print axioms LatitudeCover.localToPanels
