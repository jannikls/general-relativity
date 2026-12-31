import LocalBounds
open Set FiniteSpin
namespace LowerSpin
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192

def rows : List Row := [
  ⟨9470000, 9600000, 3231987, 649437, 1010590, 366942, 2905, 1202113⟩,
  ⟨9340000, 9470000, 3122271, 596291, 667051, 275523, 2746, 1580660⟩,
  ⟨9210000, 9340000, 3015067, 546909, 434188, 209003, 2672, 1822295⟩,
  ⟨9080000, 9210000, 2910373, 501265, 284638, 162106, 2601, 1959763⟩,
  ⟨8950000, 9080000, 2807720, 460980, 182692, 122748, 2530, 2038770⟩,
  ⟨8820000, 8950000, 2656320, 459614, 119737, 96452, 2461, 1978056⟩,
  ⟨8690000, 8820000, 2497614, 564634, 74804, 75355, 2393, 1780428⟩,
  ⟨8560000, 8690000, 2342693, 843291, 48785, 60793, 2326, 1387498⟩]

theorem arithmetic : tiles 1202113 8560000 9600000 rows = true := by decide
theorem sizes : rows.length = 8 ∧ FiniteSpin.cells.length = 8 ∧
    HalfSpin.entire.length = 270 ∧ Endpoint.capRows.length = 4 ∧
    rows.length + FiniteSpin.cells.length + Endpoint.allRows.length = 290 := by decide

theorem bridge (C : ℝ → ℝ → ℝ) (h : Inputs C rows) :
    ∀ a ∈ Icc (240/601:ℝ) (2675/6037), ∀ θ ∈ Icc 0 (Real.pi/2),
      (1202113:ℝ)/1000000 ≤ C a θ := by
  intro a ha θ ht
  apply uniform arithmetic (by decide) C h a _ (ha.2.trans (by norm_num)) θ ht
  rw [chart_left, chart_right]
  exact ha

theorem closed :
    Icc (240/601:ℝ) (2675/6037) ∪ Icc (2675/6037:ℝ) (1/2) =
    Icc (240/601:ℝ) (1/2) := adjacent (by norm_num) (by norm_num)

theorem low (C : ℝ → ℝ → ℝ) (h : Inputs C rows) (b : Inputs C cells) :
    ∀ a ∈ Icc (240/601:ℝ) (1/2), ∀ θ ∈ Icc 0 (Real.pi/2),
      0.280702 ≤ C a θ := by
  intro a ha θ ht
  rw [← closed] at ha
  rcases ha with ha|ha
  · exact le_trans (by norm_num) (bridge C h a ha θ ht)
  · exact le_trans (by norm_num) (newCover C b a ha θ ht).2

theorem seam : (1/2:ℝ) - 18700/37469 = 69/74938 := by norm_num

theorem allDomains :
    (Icc (240/601:ℝ) (2675/6037) ∪ Icc (2675/6037:ℝ) (1/2)) ∪
    (Icc (18700/37469:ℝ) (1300/1301) ∪ Ico (1300/1301:ℝ) 1) =
    Ico (240/601:ℝ) 1 := by
  rw [closed, Endpoint.joinedDomains]
  ext a
  simp only [mem_union,mem_Icc,mem_Ico]
  constructor
  · rintro (⟨l,r⟩|⟨l,r⟩) <;> constructor <;> linarith
  · rintro ⟨l,r⟩
    rcases le_total a (1/2) with ha | ha
    · exact Or.inl ⟨l,ha⟩
    · exact Or.inr ⟨by linarith,r⟩

/-- All 270 original ordinary rows, the credit premises and the four cap rows
are included in Endpoint.DataOn. The coefficient is shared across all inputs. -/
theorem continuum (O C : ℝ → ℝ → ℝ)
    (fresh : Inputs C rows) (old : Inputs C cells)
    (raised : Endpoint.DataOn O C Endpoint.allRows) :
    ∀ a ∈ Ico (240/601:ℝ) 1, ∀ θ ∈ Icc 0 (Real.pi/2),
       0 < (0.013296:ℝ) ∧ 0.013296 ≤ C a θ := by
  intro a ha θ ht
  rw [← allDomains, closed, Endpoint.joinedDomains] at ha
  rcases ha with h|h
  · exact ⟨by norm_num, le_trans (by norm_num) (low C fresh old a h θ ht)⟩
  · exact Endpoint.unified O C raised a h θ ht

theorem coverageResult (O C : ℝ → ℝ → ℝ)
    (fresh : Inputs C rows) (old : Inputs C cells)
    (raised : Endpoint.DataOn O C Endpoint.allRows) :
    ∀ a ∈ Ico (2/5:ℝ) 1, ∀ θ ∈ Icc 0 (Real.pi/2),
      0.013296 ≤ C a θ := by
  intro a ha θ ht
  exact (continuum O C fresh old raised a ⟨le_trans (by norm_num) ha.1,ha.2⟩ θ ht).2

end LowerSpin
#print axioms LowerSpin.arithmetic
#print axioms LowerSpin.sizes
#print axioms LowerSpin.bridge
#print axioms LowerSpin.closed
#print axioms LowerSpin.low
#print axioms LowerSpin.seam
#print axioms LowerSpin.allDomains
#print axioms LowerSpin.continuum
#print axioms LowerSpin.coverageResult
