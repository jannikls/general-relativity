import BarrierPanels
open Set FiniteSpin
namespace AdaptivePanels
set_option maxHeartbeats 3000000

theorem signs {z m : ℝ} (ha : 6 ≤ z) (hb : z ≤ 33/5) (hm : 0 < m) :
    (2*m - z*(34/100*m) ≤ 0) ∧ (43/500*m ≤ 2*m - z*(29/100*m)) := by
  constructor <;> linarith [mul_le_mul_of_nonneg_right ha hm.le,
    mul_le_mul_of_nonneg_right hb hm.le]

theorem transmission {h X v : ℝ} (hh : 0 ≤ h) (hv : 0 < v) :
    h * ((Real.exp (2*X)-1) / (Real.exp (2*X) + v)) ≤ h * (Real.exp (2*X) / v) := by
  apply mul_le_mul_of_nonneg_left _ hh
  have hp := Real.exp_pos (2*X)
  rw [div_le_div_iff₀ (by positivity) hv]
  nlinarith [sq_nonneg (Real.exp (2*X))]

theorem cancel {t X σ ω d : ℝ}
    (h : 2*X - Real.pi*σ = Real.pi*(6*ω+t)) :
    Real.exp (-Real.pi*|t|) * Real.exp (2*X) / Real.exp (Real.pi*σ-d*ω)
    ≤ Real.exp ((6*Real.pi+d)*ω) := by
  rw [← Real.exp_add, ← Real.exp_sub, Real.exp_le_exp]
  linarith [mul_le_mul_of_nonneg_left (le_abs_self t) Real.pi_pos.le]

theorem lowCap {g h v K X t σ ω d : ℝ}
    (hh : 0 ≤ h) (hk : 0 < K) (hv : K * Real.exp (Real.pi*σ-d*ω) ≤ v)
    (ht : h ≤ Real.exp (-Real.pi*|t|) / (2*Real.pi))
    (hid : 2*X-Real.pi*σ = Real.pi*(6*ω+t))
    (hg : g ≤ h * ((Real.exp (2*X)-1)/(Real.exp (2*X)+v))) (hb : g ≤ h) :
    g ≤ min h (Real.exp ((6*Real.pi+d)*ω) / (2*Real.pi*K)) := by
  have hp := Real.pi_pos
  have hpv : 0 < v := lt_of_lt_of_le (by positivity) hv
  refine le_min hb ?_
  calc
    _ ≤ h * (Real.exp (2*X)/v) := hg.trans (transmission hh hpv)
    _ ≤ (Real.exp (-Real.pi*|t|)/(2*Real.pi)) *
        (Real.exp (2*X)/(K * Real.exp (Real.pi*σ-d*ω))) :=
      mul_le_mul ht (div_le_div_of_nonneg_left (by positivity) (by positivity) hv)
        (by positivity) (by positivity)
    _ = (Real.exp (-Real.pi*|t|)*Real.exp (2*X)/Real.exp (Real.pi*σ-d*ω)) /
        (2*Real.pi*K) := by field_simp
    _ ≤ _ := div_le_div_of_nonneg_right (cancel hid) (by positivity)

theorem quad {A B C x : ℝ} (ha : 0 < A) (hs : B^2 ≤ 4*A*C) :
    0 ≤ A*x^2-B*x+C := by
  apply nonneg_of_mul_nonneg_right _ (show 0 < 4*A by positivity)
  nlinarith only [sq_nonneg (2*A*x-B),hs]

theorem tangent {x c b r L : ℝ} (hx : x^2 < 1)
    (h : 0 < 1-c^2+2*c^2*r-L)
    (hs : b^2 ≤ 4*(1-c^2+2*c^2*r-L)*(L-c^2*r^2)) :
    -L ≤ ((1-c^2)*x^2 + c^2*x^4-b*x)/(1-x^2) := by
  rw [le_div_iff₀ (by linarith : 0 < 1-x^2)]
  nlinarith only [quad (x:=x) h hs, sq_nonneg (c*(x^2-r))]

theorem outerBarrier {x X c b e : ℝ} (hx : X ≤ x) (hp : 0 < X)
    (hb : 0 ≤ b) (hs : 0 < 1-c^2+c^2*X^2-b/X) (hx1 : x^2 ≤ 1) :
    X^2*(1-c^2+c^2*X^2-b/X) - max 0 (e-1) ≤
      x^2*(1-c^2+c^2*x^2)-b*x-(e-1)*(1-x^2) := by
  have he : (e-1)*(1-x^2) ≤ max 0 (e-1) := by
    rcases le_total (e-1) 0 with h|h
    · exact (mul_nonpos_of_nonpos_of_nonneg h (by linarith)).trans (le_max_left _ _)
    · apply le_trans _ (le_max_right _ _)
      nlinarith [mul_nonneg h (sq_nonneg x)]
  exact sub_le_sub (BarrierPanels.barrier hp hx hb hs) he

theorem decay {x y m r R : ℝ} (hm : 0 ≤ m)
    (hr : 0 ≤ r) (hd : x-y ≤ R) :
    Real.exp (-2*m*r*R) ≤ Real.exp (-2*m*r*(x-y)) := by
  apply Real.exp_le_exp.mpr
  exact mul_le_mul_of_nonpos_left hd (by nlinarith [mul_nonneg hm hr])

def window (p : Fin 10) : ℕ := 168 + 8*p.val
theorem windowLimits : window 0 = 168 ∧ window 9 = 240 ∧
    ∀ p : Fin 10, 168 ≤ window p ∧ window p ≤ 240 := by decide
def zone (j : Fin 256) : Fin 7 :=
  if j.val < 110 then 6 else if j.val < 161 then 5 else if j.val < 195 then 4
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

end AdaptivePanels
#print axioms AdaptivePanels.signs
#print axioms AdaptivePanels.transmission
#print axioms AdaptivePanels.cancel
#print axioms AdaptivePanels.lowCap
#print axioms AdaptivePanels.quad
#print axioms AdaptivePanels.tangent
#print axioms AdaptivePanels.outerBarrier
#print axioms AdaptivePanels.decay
#print axioms AdaptivePanels.windowLimits
#print axioms AdaptivePanels.localToPanels
