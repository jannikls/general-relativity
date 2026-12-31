import Frequency
open Set FiniteSpin
namespace PanelCover
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192

def rows : List Row := [
  ⟨10680000, 10800000, 4377116, 1502314, 1410721, 303327, 21555, 1139199⟩,
  ⟨10560000, 10680000, 4252647, 1398919, 1288710, 255564, 21091, 1288363⟩,
  ⟨10440000, 10560000, 4130554, 1301678, 1126772, 242559, 20631, 1438914⟩,
  ⟨10320000, 10440000, 4010835, 1211496, 1126772, 216748, 20177, 1435642⟩,
  ⟨10200000, 10320000, 3893482, 1127832, 746157, 196780, 19728, 1802985⟩,
  ⟨10080000, 10200000, 3778116, 1053548, 746157, 180042, 19285, 1779084⟩,
  ⟨9960000, 10080000, 3664742, 999431, 304256, 158248, 18846, 2183961⟩,
  ⟨9840000, 9960000, 3553729, 976405, 304256, 144623, 18414, 2110031⟩,
  ⟨9720000, 9840000, 3445066, 991761, 157424, 129176, 17986, 2148719⟩,
  ⟨9600000, 9720000, 3338732, 1040328, 157424, 117411, 17564, 2006005⟩]

theorem arithmetic : tiles 1139199 9600000 10800000 rows = true := by decide
theorem sizes : rows.length = 10 ∧ OuterCover.rows.length = 8 ∧ cells.length = 8 ∧
    HalfSpin.entire.length = 270 ∧ Endpoint.capRows.length = 4 ∧
    rows.length + OuterCover.rows.length + cells.length + Endpoint.allRows.length = 300 := by decide

theorem bridge (C : ℝ → ℝ → ℝ) (h : OnPanels C rows) :
    ∀ a ∈ Icc (135/377:ℝ) (240/601), ∀ θ ∈ Icc 0 (Real.pi/2),
      (1139199:ℝ)/1000000 ≤ C a θ := by
  intro a ha θ ht
  apply uniform arithmetic (by decide) C (fromPanels C rows h) a _ (ha.2.trans (by norm_num)) θ ht
  rw [chartLeft, chartJoin]
  exact ha

theorem length : (1:ℝ) - 135/377 = 242/377 := by norm_num
theorem extension : (240/601:ℝ) - 135/377 = 9345/226577 := by norm_num
theorem remaining : (135/377:ℝ) - 1/3 = 28/1131 := by norm_num

theorem closed :
    Icc (135/377:ℝ) (240/601) ∪ Icc (240/601:ℝ) (2675/6037) =
    Icc (135/377:ℝ) (2675/6037) := adjacent (by norm_num) (by norm_num)

theorem allDomains :
    Icc (135/377:ℝ) (240/601) ∪ Ico (240/601:ℝ) 1 =
    Ico (135/377:ℝ) 1 := by
  ext a
  simp only [mem_union,mem_Icc,mem_Ico]
  constructor
  · rintro (⟨l,r⟩|⟨l,r⟩) <;> constructor <;> linarith
  · rintro ⟨l,r⟩
    rcases le_total a (240/601) with h|h
    · exact Or.inl ⟨l,h⟩
    · exact Or.inr ⟨h,r⟩

theorem expanded :
    Icc (135/377:ℝ) (240/601) ∪
      ((Icc (240/601:ℝ) (2675/6037) ∪ Icc (2675/6037:ℝ) (1/2)) ∪
       (Icc (18700/37469:ℝ) (1300/1301) ∪ Ico (1300/1301:ℝ) 1)) =
    Ico (135/377:ℝ) 1 := by rw [OuterCover.allDomains, allDomains]

theorem continuum (O C : ℝ → ℝ → ℝ)
    (fresh : OnPanels C rows) (middle : Inputs C OuterCover.rows)
    (old : Inputs C cells) (raised : Endpoint.DataOn O C Endpoint.allRows) :
    ∀ a ∈ Ico (135/377:ℝ) 1, ∀ θ ∈ Icc 0 (Real.pi/2),
      0 < (0.013296:ℝ) ∧ 0.013296 ≤ C a θ := by
  intro a ha θ ht
  rw [← allDomains] at ha
  rcases ha with h|h
  · exact ⟨by norm_num, le_trans (by norm_num) (bridge C fresh a h θ ht)⟩
  · exact OuterCover.continuum O C middle old raised a h θ ht

end PanelCover
#print axioms PanelCover.arithmetic
#print axioms PanelCover.sizes
#print axioms PanelCover.bridge
#print axioms PanelCover.length
#print axioms PanelCover.extension
#print axioms PanelCover.remaining
#print axioms PanelCover.closed
#print axioms PanelCover.allDomains
#print axioms PanelCover.expanded
#print axioms PanelCover.continuum
