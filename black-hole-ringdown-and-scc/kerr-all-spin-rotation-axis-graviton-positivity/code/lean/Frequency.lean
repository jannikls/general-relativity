import OuterCover

open Set FiniteSpin
namespace PanelCover
set_option maxHeartbeats 1500000

theorem chartLeft : spin 10800000 = 135/377 := by norm_num [spin]
theorem chartJoin : spin 9600000 = 240/601 := OuterCover.chart_left

theorem partition (m : ℝ) (hm : 0 ≤ m) :
    Icc (-(42/100)*m) (-(35/100)*m) ∪ Icc (-(35/100)*m) (29/10:ℝ)
       = Icc (-(42/100)*m) (29/10:ℝ) :=
  adjacent (by linarith) (by linarith)

theorem leftSign {z t m : ℝ} (hz : 24/5 ≤ z) (hm : 0 ≤ m)
    (ht : t ≤ -(42/100)*m) : z*(2*m + z*t) ≤ 0 := by
  have p : 0 ≤ z := by linarith
  apply mul_nonpos_of_nonneg_of_nonpos p
  linarith [mul_le_mul_of_nonneg_left ht p, mul_le_mul_of_nonneg_right hz hm]

theorem interior {z t m : ℝ} (ha : 24/5 ≤ z) (hb : z ≤ 27/5) (hm : 0 < m)
    (ht : -(35/100)*m ≤ t) : (11/100)*m ≤ 2*m+z*t ∧ 0 < z*(2*m+z*t) := by
  have p : 0 < z := by linarith
  have h : (11/100)*m ≤ 2*m+z*t := by
    linarith [mul_le_mul_of_nonneg_left ht p.le, mul_le_mul_of_nonneg_right hb hm.le]
  exact ⟨h, mul_pos p (by linarith)⟩

theorem pocket (m : ℝ) (hm : 0 ≤ m) (hm' : m ≤ 7) :
    (Icc (-14:ℝ) (-(34/100)*m) ∪ Icc (-(34/100)*m) (4:ℝ)) ∪
        Icc (4:ℝ) 14 = Icc (-14:ℝ) 14 := by
  rw [adjacent (by linarith : (-14:ℝ) ≤ -(34/100)*m) (by linarith : -(34/100)*m ≤ (4:ℝ))]
  exact adjacent (by norm_num) (by norm_num)

/-- A second degree bound on the kinetic term for direct sectorals. -/
theorem quartic (u w y : ℝ) (hu : 0 < u) (hy : 0 ≤ y) :
    u - (max 0 (w-u))^2 / (4*u) ≤ u + (u-w)*y + u*y^2 := by
  rcases le_total w u with h|h
  · rw [max_eq_left (sub_nonpos.mpr h)]
    simp only [ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, zero_div, sub_zero]
    linarith [mul_nonneg (sub_nonneg.mpr h) hy, mul_nonneg hu.le (sq_nonneg y)]
  · rw [max_eq_right (sub_nonneg.mpr h)]
    rw [sub_le_comm, le_div_iff₀ (by positivity : 0 < 4*u)]
    nlinarith only [sq_nonneg (2*u*y - (w-u))]

theorem exteriorWeight {u c U : ℝ} (hu' : u ≤ 1/8)
    (hc : 0 ≤ c) (hb : c ≤ 4*U) (hU : 1 ≤ U) :
    (196+c^2+4*u*c)/(1-2*u) ≤ 300*U^2 := by
  have u1 : 0 ≤ U := by linarith
  rw [div_le_iff₀ (by linarith : 0 < 1-2*u)]
  have t := mul_le_mul hu' hb hc (by norm_num)
  nlinarith [pow_le_pow_left₀ hc hb 2,
    mul_le_mul_of_nonneg_right hu' (sq_nonneg U), mul_le_mul_of_nonneg_right hU u1]

theorem latitude : (⋃ j : Fin 256, Icc ((j.val:ℝ)*Real.pi/512)
    (((j.val:ℝ)+1)*Real.pi/512)) = Icc 0 (Real.pi/2) := by
  have hp := Real.pi_pos
  ext θ
  rw [mem_iUnion]
  constructor
  · rintro ⟨j,h⟩
    have h1 : (j.val:ℝ) ≤ 255 := by exact_mod_cast (show j.val ≤ 255 by omega)
    have h0 : 0 ≤ (j.val:ℝ) := by positivity
    constructor
    · exact le_trans (by positivity) h.1
    · exact le_trans h.2 (by nlinarith)
  · rintro ⟨hl,hr⟩
    have hx : 0 ≤ 512*θ/Real.pi := by positivity
    have hu : 512*θ/Real.pi ≤ 256 := by
      rw [div_le_iff₀ hp]
      linarith
    rcases lt_or_eq_of_le hu with h|h
    · let n := ⌊512*θ/Real.pi⌋₊
      have ha : (n:ℝ) ≤ 512*θ/Real.pi := Nat.floor_le hx
      have hb : 512*θ/Real.pi < (n:ℝ)+1 := Nat.lt_floor_add_one _
      have hn : n < 256 := by exact_mod_cast (ha.trans_lt h)
      refine ⟨⟨n,hn⟩, ?_⟩
      change (n:ℝ)*Real.pi/512 ≤ θ ∧ θ ≤ ((n:ℝ)+1)*Real.pi/512
      rw [le_div_iff₀ hp] at ha
      rw [div_lt_iff₀ hp] at hb
      constructor <;> linarith
    · rw [div_eq_iff hp.ne'] at h
      refine ⟨⟨255,by decide⟩, ?_⟩
      norm_num [mem_Icc]
      constructor <;> linarith

def OnPanels (C : ℝ → ℝ → ℝ) (s : List Row) : Prop :=
  ∀ i ∈ s, ∀ a ∈ Icc (spin i.r) (spin i.l), ∀ j : Fin 256,
    ∀ θ ∈ Icc ((j.val:ℝ)*Real.pi/512) (((j.val:ℝ)+1)*Real.pi/512),
       Estimate i (C a θ)

theorem fromPanels (C : ℝ → ℝ → ℝ) (s : List Row) (h : OnPanels C s) : Inputs C s := by
  intro i hi a ha _ θ ht
  rw [← latitude, mem_iUnion] at ht
  obtain ⟨j,hj⟩ := ht
  exact h i hi a ha j θ hj

end PanelCover
#print axioms PanelCover.fromPanels
#print axioms PanelCover.chartLeft
#print axioms PanelCover.chartJoin
#print axioms PanelCover.partition
#print axioms PanelCover.leftSign
#print axioms PanelCover.interior
#print axioms PanelCover.pocket
#print axioms PanelCover.quartic
#print axioms PanelCover.exteriorWeight
#print axioms PanelCover.latitude
