import Comparison
open Set FiniteSpin
namespace BarrierPanels
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192

def strips : List Strip := [
  ⟨⟨11880000, 12000000, 5931617, 2252076, 1692914, 762579, 36852, 1187196⟩,
    [(9764985, 5495454), (27887839, 5389853), (45857244, 3670939), (60426524, 2805360), (59060692, 2213931), (46729080, 1882650), (5931617, 1692914)]⟩,
  ⟨⟨11760000, 11880000, 5775176, 2123860, 1616603, 696466, 36125, 1302122⟩,
    [(9474169, 4618229), (26784354, 4525033), (43893828, 3183450), (57746025, 2517686), (56613783, 2058663), (45066104, 1778228), (5775176, 1616603)]⟩,
  ⟨⟨11640000, 11760000, 5621521, 2002107, 1077418, 639510, 35413, 1867073⟩,
    [(9184107, 3440334), (25699797, 3375804), (41973198, 2375795), (55132351, 1822360), (54228679, 1425804), (43433930, 1205498), (5621521, 1077418)]⟩,
  ⟨⟨11520000, 11640000, 5470638, 1886900, 1029411, 577693, 34710, 1941924⟩,
    [(8894940, 2911203), (24634244, 2856508), (40095184, 2069741), (52584947, 1635440), (51904660, 1327378), (41832624, 1139656), (5470638, 1029411)]⟩,
  ⟨⟨11400000, 11520000, 5322517, 1776860, 765466, 514848, 34013, 2231330⟩,
    [(8606814, 2175392), (23587775, 2139593), (38259609, 1538959), (50103242, 1208261), (49641010, 980291), (40262234, 843725), (5322517, 765466)]⟩,
  ⟨⟨11280000, 11400000, 5176785, 1674552, 751621, 468957, 33324, 2248331⟩,
    [(8316815, 1944207), (22551618, 1914353), (36452012, 1459645), (47668738, 1163837), (47423393, 953519), (38714475, 825089), (5176785, 751621)]⟩,
  ⟨⟨11160000, 11280000, 5033445, 1579355, 804148, 429643, 32642, 2187657⟩,
    [(8025218, 2115661), (21526235, 2078564), (34672924, 1497734), (45281866, 1182172), (45252074, 982807), (37189945, 869052), (5033445, 804148)]⟩,
  ⟨⟨11040000, 11160000, 4892846, 1488851, 804148, 393113, 31968, 2174766⟩,
    [(7735243, 2115661), (20520631, 2078564), (32936643, 1497734), (42960274, 1182172), (43140270, 982807), (35697140, 869052), (4892846, 804148)]⟩,
  ⟨⟨10920000, 11040000, 4754973, 1409020, 335580, 355638, 31301, 2623434⟩,
    [(7446997, 1108967), (19534828, 1086673), (31242944, 771891), (40703304, 574476), (41087282, 448882), (34236043, 376859), (4754973, 335580)]⟩,
  ⟨⟨10800000, 10920000, 4619817, 1358467, 335580, 325788, 30641, 2569341⟩,
    [(7160591, 1108967), (18568843, 1086673), (29591588, 771891), (38510343, 574476), (39092417, 448882), (32806690, 376859), (4619817, 335580)]⟩]

def rows := strips.map Strip.row

theorem zonesChecked : strips.all valid = true := by decide
theorem arithmetic : tiles 1187196 10800000 12000000 rows = true := by decide
theorem sizes : rows.length = 10 ∧ ModePanels.rows.length = 10 ∧ LowPanels.rows.length = 8 ∧
    cells.length = 8 ∧ HalfSpin.entire.length = 270 ∧ Endpoint.capRows.length = 4 ∧
    rows.length + ModePanels.rows.length + LowPanels.rows.length + cells.length +
    Endpoint.allRows.length = 310 := by decide

theorem chart : spin 12000000 = 12/37 := by norm_num [spin]
theorem bridge (C : ℝ → ℝ → ℝ) (h : Local C strips) :
    ∀ a ∈ Icc (12/37:ℝ) (135/377), ∀ θ ∈ Icc 0 (Real.pi/2),
      (1187196:ℝ)/1000000 ≤ C a θ := by
  intro a ha θ ht
  apply uniform arithmetic (by decide) C
    (ModePanels.fromPanels C rows (localToPanels C zonesChecked h)) a _ (ha.2.trans (by norm_num)) θ ht
  rw [chart, ModePanels.chartLeft]
  exact ha

theorem length : (1:ℝ) - 12/37 = 25/37 := by norm_num
theorem extension : (135/377:ℝ) - 12/37 = 471/13949 := by norm_num
theorem crossing : (1/3:ℝ) - 12/37 = 1/111 ∧
    (1/3:ℝ) ∈ Ioo (3675/11117) (29100/87181) := by norm_num [mem_Ioo]

theorem third (C : ℝ → ℝ → ℝ) (h : Local C strips) :
    ∀ θ ∈ Icc 0 (Real.pi/2), (1187196:ℝ)/1000000 ≤ C (1/3) θ :=
  bridge C h (1/3) (by norm_num [mem_Icc])

theorem closed :
    Icc (12/37:ℝ) (135/377) ∪ Icc (135/377:ℝ) (240/601) =
    Icc (12/37:ℝ) (240/601) := adjacent (by norm_num) (by norm_num)

theorem allDomains :
    Icc (12/37:ℝ) (135/377) ∪ Ico (135/377:ℝ) 1 =
    Ico (12/37:ℝ) 1 := by
  ext a
  simp only [mem_union,mem_Icc,mem_Ico]
  constructor
  · rintro (⟨l,r⟩|⟨l,r⟩) <;> constructor <;> linarith
  · rintro ⟨l,r⟩
    rcases le_total a (135/377) with h|h
    · exact Or.inl ⟨l,h⟩
    · exact Or.inr ⟨h,r⟩

theorem expanded :
    Icc (12/37:ℝ) (135/377) ∪
      (Icc (135/377:ℝ) (240/601) ∪
      ((Icc (240/601:ℝ) (2675/6037) ∪ Icc (2675/6037:ℝ) (1/2)) ∪
       (Icc (18700/37469:ℝ) (1300/1301) ∪ Ico (1300/1301:ℝ) 1))) =
    Ico (12/37:ℝ) 1 := by rw [ModePanels.expanded, allDomains]

theorem continuum (O C : ℝ → ℝ → ℝ)
    (fresh : Local C strips) (previous : ModePanels.OnPanels C ModePanels.rows)
    (middle : Inputs C LowPanels.rows) (old : Inputs C cells)
    (raised : Endpoint.DataOn O C Endpoint.allRows) :
    ∀ a ∈ Ico (12/37:ℝ) 1, ∀ θ ∈ Icc 0 (Real.pi/2),
      0 < (0.013296:ℝ) ∧ 0.013296 ≤ C a θ := by
  intro a ha θ ht
  rw [← allDomains] at ha
  rcases ha with h|h
  · exact ⟨by norm_num, le_trans (by norm_num) (bridge C fresh a h θ ht)⟩
  · exact ModePanels.continuum O C previous middle old raised a h θ ht

theorem allLatitudes (O C : ℝ → ℝ → ℝ)
    (fresh : Local C strips) (previous : ModePanels.OnPanels C ModePanels.rows)
    (middle : Inputs C LowPanels.rows) (old : Inputs C cells)
    (raised : Endpoint.DataOn O C Endpoint.allRows)
    (reflection : ∀ a ∈ Ico (12/37:ℝ) 1, ∀ θ ∈ Icc 0 Real.pi,
      C a θ = C a (Real.pi - θ)) :
    ∀ a ∈ Ico (12/37:ℝ) 1, ∀ θ ∈ Icc 0 Real.pi,
      0 < (0.013296:ℝ) ∧ 0.013296 ≤ C a θ := by
  intro a ha θ ht
  have pos := continuum O C fresh previous middle old raised a ha
  rcases le_total θ (Real.pi/2) with h|h
  · exact pos θ ⟨ht.1,h⟩
  · rw [reflection a ha θ ht]
    exact pos _ ⟨sub_nonneg.mpr ht.2, by linarith⟩

end BarrierPanels
#print axioms BarrierPanels.zonesChecked
#print axioms BarrierPanels.arithmetic
#print axioms BarrierPanels.sizes
#print axioms BarrierPanels.chart
#print axioms BarrierPanels.bridge
#print axioms BarrierPanels.length
#print axioms BarrierPanels.extension
#print axioms BarrierPanels.crossing
#print axioms BarrierPanels.third
#print axioms BarrierPanels.closed
#print axioms BarrierPanels.allDomains
#print axioms BarrierPanels.expanded
#print axioms BarrierPanels.continuum
#print axioms BarrierPanels.allLatitudes
