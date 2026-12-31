import LatitudeCover
import Rows
open Set FiniteSpin
namespace Axis
noncomputable section
set_option maxRecDepth 8192
set_option maxHeartbeats 2500000

def test (floor : ℕ) (r : Row) : Bool :=
  decide (r.left < r.right ∧ floor+r.plus+r.minus ≤ r.gain)

def chain : ℕ → List Row → Bool
| left, [] => decide (left=2400)
| left, r :: rs => decide (left=r.left) && chain r.right rs

theorem length_checked : rows.length=45 := by decide
theorem exact_chain : chain 0 rows = true := by decide
theorem budgets : rows.all (test 42749097) = true := by decide
theorem sharp_row : rows.all (test 42749098) = false := by decide
theorem seam_index : (rows[29]).left=1813 ∧ (rows[29]).right=1850 := by decide
theorem seam_inside : (1813:ℝ)/7400 < 1580/6341 ∧ (1580:ℝ)/6341 < 1850/7400 := by norm_num
theorem overlap : (1580:ℝ)/6341 < 12/37 := by norm_num
theorem endpoint : (2400:ℝ)/7400=12/37 := by norm_num

def On (r : Row) (a : ℝ) : Prop := (r.left:ℝ) ≤ 7400*a ∧ 7400*a ≤ r.right

theorem continuous_chain (rs : List Row) (l : ℕ) (h : chain l rs = true)
    (a : ℝ) (hl : (l:ℝ) ≤ 7400*a) (hr : 7400*a < 2400) :
    ∃ r ∈ rs, On r a := by
  induction rs generalizing l with
  | nil =>
    simp [chain] at h
    subst l
    norm_num at hl
    linarith
  | cons r rs ih =>
    simp only [chain,Bool.and_eq_true,decide_eq_true_eq] at h
    rw [h.1] at hl
    rcases le_total (7400*a) (r.right:ℝ) with q|q
    · exact ⟨r,by simp,hl,q⟩
    obtain ⟨s,hs,p⟩ := ih r.right h.2 q
    exact ⟨s,List.mem_cons_of_mem _ hs,p⟩

theorem last_cell : ∃ r ∈ rows, r.left=2368 ∧ r.right=2400 := by
  exact ⟨_,List.getElem_mem (l:=rows) (n:=44) (by decide),by decide,by decide⟩

theorem real_cover {a : ℝ} (h : a ∈ Icc (0:ℝ) (12/37)) : ∃ r ∈ rows, On r a := by
  rcases h.2.eq_or_lt with he|hl
  · obtain ⟨r,hm,l,u⟩ := last_cell
    refine ⟨r,hm,?_⟩
    unfold On; rw [he,l,u]; norm_num
  · apply continuous_chain rows 0 exact_chain a
    · norm_num; linarith [h.1]
    · linarith

theorem axis_union : Ioc (0:ℝ) (12/37) ∪ Ico (1580/6341) 1 = Ioo 0 1 := by
  ext a
  simp only [mem_union,mem_Ioc,mem_Ico,mem_Ioo]
  constructor
  · rintro (⟨h,k⟩|⟨h,k⟩) <;> constructor <;> linarith
  · rintro ⟨h,k⟩
    rcases le_total a (12/37) with w|w
    · exact Or.inl ⟨h,w⟩
    · exact Or.inr ⟨by linarith,k⟩

def pole (θ : ℝ) : Prop := θ=0 ∨ θ=Real.pi
def scale (a : ℝ) := a^3*(1+a^2)^((3:ℝ)/2)

theorem scale_pos {a : ℝ} (h : 0<a) : 0<scale a := by unfold scale; positivity
theorem pole_scale {θ : ℝ} (h : pole θ) (a : ℝ) :
    a^3*(Real.cos θ ^ 2+a^2)^((3:ℝ)/2)=scale a := by
  rcases h with rfl|rfl <;> simp [scale]
theorem pole_range {θ : ℝ} (h : pole θ) : θ ∈ Icc 0 Real.pi := by
  rcases h with rfl|rfl <;> exact ⟨by first | exact le_rfl | exact Real.pi_pos.le,by first | exact le_rfl | exact Real.pi_pos.le⟩

/-- External interface. The integrals are functions of physical spin and pole.
    Each budget is required on its whole real cell. -/
def Evidence (C G A B : ℝ → ℝ → ℝ) : Prop :=
  ∀ r ∈ rows, ∀ a : ℝ, 0 < a → On r a → ∀ θ, pole θ →
    (r.gain:ℝ) ≤ 10^9*G a θ ∧ 10^9*A a θ ≤ r.plus ∧ 10^9*B a θ ≤ r.minus ∧
    G a θ - A a θ - B a θ ≤ scale a * C a θ

theorem per_row (r : Row) (hr : r ∈ rows) :
    (42749097:ℝ) + r.plus + r.minus ≤ r.gain := by
  have t := List.all_eq_true.mp budgets r hr
  unfold test at t
  exact_mod_cast (of_decide_eq_true t).2

theorem low_floor {C G A B : ℝ → ℝ → ℝ} (ev : Evidence C G A B)
    {a θ : ℝ} (ha : a ∈ Ioc (0:ℝ) (12/37)) (hp : pole θ) :
    (42749097:ℝ)/10^9 ≤ scale a * C a θ := by
  obtain ⟨r,hr,h⟩ := real_cover ⟨ha.1.le,ha.2⟩
  obtain ⟨hg,hu,hv,hs⟩ := ev r hr a ha.1 h θ hp
  linarith [per_row r hr]
theorem original_floor {C G A B : ℝ → ℝ → ℝ} (ev : Evidence C G A B)
    {a θ : ℝ} (ha : a ∈ Ioc (0:ℝ) (12/37)) (hp : pole θ) :
    0.00238 ≤ scale a * C a θ := by linarith [low_floor ev ha hp]
theorem quarter_floor {C G A B : ℝ → ℝ → ℝ} (ev : Evidence C G A B)
    {a θ : ℝ} (ha : a ∈ Ioc (0:ℝ) (1/4)) (hp : pole θ) :
    0.041 ≤ scale a * C a θ := by
  have h : a ∈ Ioc (0:ℝ) (12/37) := ⟨ha.1,by linarith [ha.2]⟩
  linarith [low_floor ev h hp]
theorem low_positive {C G A B : ℝ → ℝ → ℝ} (ev : Evidence C G A B)
    {a θ : ℝ} (ha : a ∈ Ioc (0:ℝ) (12/37)) (hp : pole θ) : 0 < C a θ := by
  have p : 0 < scale a * C a θ := lt_of_lt_of_le (by norm_num) (low_floor ev ha hp)
  exact pos_of_mul_pos_right p (scale_pos ha.1).le

theorem all_spins (O C G A B : ℝ → ℝ → ℝ)
    (ev : Evidence C G A B)
    (fresh : LatitudeCover.Local C LatitudeCover.strips) (inherited : AdaptiveCover.Local C AdaptiveCover.strips)
    (prior : BarrierCover.Local C BarrierCover.strips) (previous : PanelCover.OnPanels C PanelCover.rows)
    (middle : Inputs C OuterCover.rows) (old : Inputs C cells)
    (raised : Endpoint.DataOn O C Endpoint.allRows)
    (reflection : ∀ a ∈ Ico (1580/6341:ℝ) 1, ∀ θ ∈ Icc 0 Real.pi,
      C a θ = C a (Real.pi - θ)) :
    ∀ a ∈ Ioo (0:ℝ) 1, ∀ θ, pole θ → 0 < C a θ := by
  intro a ha θ ht
  rw [← axis_union] at ha
  rcases ha with l|r
  · exact low_positive ev l ht
  · have v := LatitudeCover.allLatitudes O C fresh inherited prior previous middle old raised reflection a r θ (pole_range ht)
    exact v.1.trans_le v.2
end
end Axis
