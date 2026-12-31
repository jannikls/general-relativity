import ModePanels
open Set FiniteSpin
namespace BarrierPanels
set_option maxHeartbeats 2000000

theorem signs {z m : ℝ} (ha : 27/5 ≤ z) (hb : z ≤ 6) (hm : 0 < m) :
    (2*m - z*(38/100*m) ≤ 0) ∧ (2/25*m ≤ 2*m - z*(32/100*m)) := by
  constructor <;> linarith [mul_le_mul_of_nonneg_right ha hm.le,
    mul_le_mul_of_nonneg_right hb hm.le]

theorem direct (m : ℝ) (hm : 0 ≤ m) :
    Icc (-(38/100)*m) (-(32/100)*m) ∪ Icc (-(32/100)*m) (29/10:ℝ)
       = Icc (-(38/100)*m) (29/10:ℝ) :=
  adjacent (by linarith) (by linarith)

theorem low (m : ℝ) (hm : 0 ≤ m) (hm' : m ≤ 7) :
    (Icc (-14:ℝ) (-(32/100)*m) ∪ Icc (-(32/100)*m) (4:ℝ)) ∪
        Icc (4:ℝ) 14 = Icc (-14:ℝ) 14 := by
  rw [adjacent (by linarith : (-14:ℝ) ≤ -(32/100)*m) (by linarith : -(32/100)*m ≤ (4:ℝ))]
  exact adjacent (by norm_num) (by norm_num)

/-- A lower comparison with increasing azimuth also gives an upper comparison
    from the other end of the block. -/
theorem backward {bi bj dec delta u v : ℝ}
    (ht : bi - dec ≤ bj) (hm : 0 ≤ v) (hs : v ≤ u) :
    (bi + delta)*v ≤ max 0 (bj + dec + delta)*u := by
  have hp := le_max_left (0:ℝ) (bj+dec+delta)
  have he := le_max_right (0:ℝ) (bj+dec+delta)
  exact (mul_le_mul_of_nonneg_right (show bi + delta ≤ max 0 (bj + dec + delta)
    by linarith) hm).trans (mul_le_mul_of_nonneg_left hs hp)

/-- x is absolute cosine. B bounds the adverse linear coefficient. -/
theorem barrier {x X c B : ℝ} (lo : 0 < X) (hx : X ≤ x) (hb : 0 ≤ B)
    (pos : 0 < 1-c^2+c^2*X^2-B/X) :
    X^2*(1-c^2+c^2*X^2-B/X) ≤ x^2*(1-c^2+c^2*x^2)-B*x := by
  have hp := lo.trans_le hx
  have h2 := pow_le_pow_left₀ lo.le hx 2
  have h3 := div_le_div_of_nonneg_left hb lo hx
  have h : 1-c^2+c^2*X^2-B/X ≤ 1-c^2+c^2*x^2-B/x := by
    linarith [mul_le_mul_of_nonneg_left h2 (sq_nonneg c)]
  calc
    _ ≤ x^2*(1-c^2+c^2*x^2-B/x) :=
      mul_le_mul h2 h pos.le (sq_nonneg x)
    _ = _ := by field_simp

/-- D is the normalized kinetic energy, I the reciprocal moment restricted
    to the two polar intervals. U is X times the positive square root of slope. -/
theorem polarBound {g D I U delta : ℝ} (hu : 0 < U)
    (hd : 0 ≤ D) (hi : 0 ≤ I) (sob : g^2 ≤ 4*D*I)
    (budget : D + U^2*I ≤ delta) : g ≤ delta/U := by
  rw [le_div_iff₀ hu]
  apply le_trans _ budget
  have h := mul_le_mul_of_nonneg_right sob (sq_nonneg U)
  have h1 : 0 ≤ D + U^2*I := by positivity
  nlinarith only [h, sq_nonneg (D-U^2*I),h1,
    mul_self_nonneg (g*U-(D+U^2*I))]

/-- Seven disjoint index classes, ordered from equator to axis. -/
def zone (j : Fin 256) : Fin 7 :=
  if j.val < 185 then 6 else if j.val < 195 then 5 else if j.val < 206 then 4
  else if j.val < 216 then 3 else if j.val < 226 then 2 else if j.val < 236 then 1 else 0

structure Strip where
  row : Row
  bounds : List (ℕ × ℕ)

def valid (s : Strip) : Bool :=
  decide (s.bounds.length = 7) &&
  s.bounds.all fun p => decide (s.row.gain + p.2 ≤ p.1 + s.row.high)

def Local (C : ℝ → ℝ → ℝ) (t : List Strip) : Prop :=
  ∀ s ∈ t, ∀ a ∈ Icc (spin s.row.r) (spin s.row.l), ∀ j : Fin 256,
    ∀ θ ∈ Icc ((j.val:ℝ)*Real.pi/512) (((j.val:ℝ)+1)*Real.pi/512),
      ∀ p : ℕ × ℕ, s.bounds[(zone j).val]? = some p →
        Estimate {s.row with gain := p.1, high := p.2} (C a θ)

theorem localToPanels (C : ℝ → ℝ → ℝ) {t : List Strip}
    (hv : t.all valid = true) (hh : Local C t) :
    ModePanels.OnPanels C (t.map Strip.row) := by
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

end BarrierPanels
#print axioms BarrierPanels.signs
#print axioms BarrierPanels.direct
#print axioms BarrierPanels.low
#print axioms BarrierPanels.backward
#print axioms BarrierPanels.barrier
#print axioms BarrierPanels.polarBound
#print axioms BarrierPanels.localToPanels
