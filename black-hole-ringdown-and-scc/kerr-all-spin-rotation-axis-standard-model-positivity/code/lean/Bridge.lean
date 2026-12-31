import Subdivision
import HalfOpen
open Set Filter Topology FiniteSpin
namespace Bridge
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192
abbrev Field := ℝ → ℝ → ℝ
def west : List Row := [
  ⟨8420000, 8560000, 2431000, 302451, 107460, 50522, 1721, 1968846⟩,
  ⟨8280000, 8420000, 2335000, 276080, 66014, 41895, 1668, 1949343⟩,
  ⟨8140000, 8280000, 2241000, 251275, 40449, 34144, 1615, 1913517⟩,
  ⟨8000000, 8140000, 2150000, 261037, 24496, 29013, 1563, 1833891⟩]
def east : List Row := [
  ⟨7866025, 8000000, 1459000, 211350, 22597, 25133, 1522, 1198398⟩,
  ⟨7732050, 7866025, 1350000, 194290, 12508, 21418, 1474, 1120310⟩,
  ⟨7598075, 7732050, 1244000, 179095, 7325, 18394, 1427, 1037759⟩,
  ⟨7480000, 7598075, 1244000, 192522, 3989, 15722, 1380, 1030387⟩]

theorem westTable : tiles 1833891 8000000 8560000 west = true := by decide
theorem eastTable : tiles 1030387 7480000 8000000 east = true := by decide
theorem westEnd : spin 8560000 = 2675/6037 := by norm_num [spin]
theorem middle : spin 8000000 = 8/17 := by norm_num [spin]
theorem eastEnd : spin 7480000 = 18700/37469 := by norm_num [spin]
theorem length : (3:ℝ)/5 < 1 - 240/601 := by norm_num
theorem exactLength : (1:ℝ) - 240/601 = 361/601 := by norm_num

def Price (P W : Field) (a b c : ℝ) :=
  ∀ x ∈ Icc a b, ∀ θ ∈ Icc 0 (Real.pi/2), ∃ p w : ℝ,
    0 ≤ p ∧ 0 ≤ w ∧ -p ≤ P x θ ∧ -w ≤ W x θ ∧ p+3*w ≤ c

def Bounds (G P W : Field) (x θ : ℝ) :=
  0.010339 ≤ G x θ + P x θ + W x θ ∧ 0.009387 ≤ G x θ + P x θ + 3*W x θ

variable {G P W O : Field} {x θ : ℝ}
theorem subtract {a b c d : ℝ} (p : Price P W a b c) (hx : x ∈ Icc a b)
    (ht : θ ∈ Icc 0 (Real.pi/2)) (hg : d ≤ G x θ) (hm : c + 0.010339 ≤ d) :
    Bounds G P W x θ := by
  obtain ⟨u,v,_,hv,hp,hw,h⟩ := p x hx θ ht
  constructor <;> linarith

theorem eastG (h : Inputs G east) (hx : x ∈ Icc (8/17:ℝ) (18700/37469))
    (ht : θ ∈ Icc 0 (Real.pi/2)) : 1.030387 ≤ G x θ := by
  have hb : x ≤ 1/2 := hx.2.trans (by norm_num)
  rw [← middle, ← eastEnd] at hx
  exact le_trans (by norm_num) (uniform eastTable (by decide) G h x hx hb θ ht)

theorem westG (h : Inputs G west) (hx : x ∈ Icc (2675/6037:ℝ) (8/17))
    (ht : θ ∈ Icc 0 (Real.pi/2)) : 1.833891 ≤ G x θ := by
  have hb : x ≤ 1/2 := hx.2.trans (by norm_num)
  rw [← westEnd, ← middle] at hx
  exact le_trans (by norm_num) (uniform westTable (by decide) G h x hx hb θ ht)

theorem seam {a b : ℝ} (ha : a ≤ b) (hb : b < 1) :
    Icc a b ∪ Ico b 1 = Ico a 1 ∧ Icc a b ∩ Ico b 1 = {b} := by
  constructor
  · ext z
    simp only [mem_union,mem_Icc,mem_Ico]
    constructor
    · rintro (⟨l,r⟩|⟨l,r⟩) <;> constructor <;> linarith
    · rintro ⟨l,r⟩
      rcases le_total z b with h|h
      · exact Or.inl ⟨l,h⟩
      · exact Or.inr ⟨h,r⟩
  · ext z
    simp only [mem_inter_iff,mem_Icc,mem_Ico,mem_singleton_iff]
    exact ⟨fun h => le_antisymm h.1.2 h.2.1,by rintro rfl; exact ⟨⟨ha,le_rfl⟩,le_rfl,hb⟩⟩

def FromSpin (G P W : Field) (a : ℝ) :=
  ∀ x ∈ Ico a 1, ∀ θ ∈ Icc 0 (Real.pi/2), Bounds G P W x θ

theorem stitch {a b c d : ℝ} (ha : a ≤ b) (hb : b < 1)
    (old : FromSpin G P W b)
    (grav : ∀ {x θ : ℝ}, x ∈ Icc a b → θ ∈ Icc 0 (Real.pi/2) → d ≤ G x θ)
    (cost : Price P W a b c) (cap : c + 0.010339 ≤ d) : FromSpin G P W a := by
  intro x hx θ ht
  rw [← (seam ha hb).1] at hx
  rcases hx with h|h
  · exact subtract cost h ht (grav h ht) cap
  · exact old x h θ ht

theorem inherited (old : Complete.Inputs G P W) (cap : CapMatter.Inputs O G P W) :
    FromSpin G P W (18700/37469) := (HalfOpen.main O G P W old cap).1

theorem first (old : Complete.Inputs G P W) (cap : CapMatter.Inputs O G P W)
    (g : Inputs G east) (price : Price P W (8/17) (18700/37469) 1.020) :
    FromSpin G P W (8/17) :=
  stitch (by norm_num) (by norm_num) (inherited old cap) (fun hx ht => eastG g hx ht) price (by norm_num)

theorem second (prior : FromSpin G P W (8/17)) (g : Inputs G west)
    (price : Price P W (2675/6037) (8/17) 1.823) : FromSpin G P W (2675/6037) :=
  stitch (by norm_num) (by norm_num) prior (fun hx ht => westG g hx ht) price (by norm_num)

/-- A sufficient matter budget for the remaining eight Subdivision cells. -/
theorem fullIfPaid (prior : FromSpin G P W (2675/6037))
    (g : Inputs G Subdivision.rows) (price : Price P W (240/601) (2675/6037) 1.191) :
    FromSpin G P W (240/601) :=
  stitch (by norm_num) (by norm_num) prior
    (fun hx ht => Subdivision.bridge G g _ hx _ ht) price (by norm_num)

theorem positive {a : ℝ} (h : FromSpin G P W a) (hx : x ∈ Ico a 1)
    (ht : θ ∈ Icc 0 (Real.pi/2)) (n : ℕ) (hn : n = 1 ∨ n = 3) :
    0 < G x θ + P x θ + n * W x θ := by
  obtain ⟨u,v⟩ := h x hx θ ht
  rcases hn with rfl|rfl <;> norm_num <;> linarith

theorem main (old : Complete.Inputs G P W) (cap : CapMatter.Inputs O G P W)
    (g : Inputs G east) (price : Price P W (8/17) (18700/37469) 1.020) :
    (∀ a ∈ Ico (8/17:ℝ) 1, ∀ θ ∈ Icc 0 (Real.pi/2),
      0.010339 ≤ G a θ + P a θ + W a θ ∧
      0.009387 ≤ G a θ + P a θ + 3*W a θ) ∧
    (∀ B : ℝ, ∀ᶠ a in 𝓝[<] (1:ℝ), ∀ θ ∈ Icc 0 (Real.pi/2),
      B < G a θ + P a θ + W a θ ∧ B < G a θ + P a θ + 3*W a θ) :=
  ⟨first old cap g price,(HalfOpen.main O G P W old cap).2⟩

structure Matter (P W : Field) : Prop where
  east : ∀ a ∈ Icc (8/17:ℝ) (18700/37469), ∀ θ ∈ Icc 0 (Real.pi/2),
    -0.334 ≤ P a θ ∧ -0.143 ≤ W a θ
  west : ∀ a ∈ Icc (2675/6037:ℝ) (8/17), ∀ θ ∈ Icc 0 (Real.pi/2),
    -0.628 ≤ P a θ ∧ -0.267 ≤ W a θ

theorem reducedEast (e : Inputs G east) (m : Matter P W)
    (hx : x ∈ Icc (8/17:ℝ) (18700/37469)) (ht : θ ∈ Icc 0 (Real.pi/2)) :
    0.553387 ≤ G x θ + P x θ + W x θ ∧
    0.267387 ≤ G x θ + P x θ + 3*W x θ := by
  obtain ⟨p,w⟩ := m.east x hx θ ht
  constructor <;> linarith [eastG e hx ht]

theorem reducedWest (e : Inputs G west) (m : Matter P W)
    (hx : x ∈ Icc (2675/6037:ℝ) (8/17)) (ht : θ ∈ Icc 0 (Real.pi/2)) :
    0.938891 ≤ G x θ + P x θ + W x θ ∧
    0.404891 ≤ G x θ + P x θ + 3*W x θ := by
  obtain ⟨p,w⟩ := m.west x hx θ ht
  constructor <;> linarith [westG e hx ht]

theorem newBridge (e : Inputs G east) (w : Inputs G west) (m : Matter P W)
    (hx : x ∈ Icc (2675/6037:ℝ) (18700/37469)) (ht : θ ∈ Icc 0 (Real.pi/2)) :
    0.553387 ≤ G x θ + P x θ + W x θ ∧
    0.267387 ≤ G x θ + P x θ + 3*W x θ := by
  rcases le_total (8/17:ℝ) x with h|h
  · exact reducedEast e m ⟨h,hx.2⟩ ht
  · obtain ⟨a,b⟩ := reducedWest w m ⟨hx.1,h⟩ ht
    constructor <;> linarith

theorem combined (old : Complete.Inputs G P W) (cap : CapMatter.Inputs O G P W)
    (e : Inputs G east) (w : Inputs G west) (m : Matter P W) :
    FromSpin G P W (2675/6037) ∧
    (∀ B : ℝ, ∀ᶠ a in 𝓝[<] (1:ℝ), ∀ θ ∈ Icc 0 (Real.pi/2),
      B < G a θ + P a θ + W a θ ∧ B < G a θ + P a θ + 3*W a θ) := by
  refine ⟨?_,(HalfOpen.main O G P W old cap).2⟩
  intro a ha θ ht
  rcases le_total a (18700/37469:ℝ) with h|h
  · obtain ⟨u,v⟩ := newBridge e w m ⟨ha.1,h⟩ ht
    unfold Bounds
    constructor <;> linarith
  · exact inherited old cap a ⟨h,ha.2⟩ θ ht

/-- Remaining matter estimate is a hypothesis, separately from Subdivision. -/
theorem targetIfPaid (old : Complete.Inputs G P W) (cap : CapMatter.Inputs O G P W)
    (e : Inputs G east) (w : Inputs G west) (m : Matter P W)
    (g : Inputs G Subdivision.rows) (missing : Price P W (240/601) (2675/6037) 1.191) :
    FromSpin G P W (240/601) :=
  fullIfPaid (combined old cap e w m).1 g missing
theorem fractionCovered : (1:ℝ) - 2675/6037 = 3362/6037 := by norm_num
end Bridge
#print axioms Bridge.fullIfPaid
#print axioms Bridge.main
#print axioms Bridge.second
#print axioms Bridge.positive
#print axioms Bridge.combined
#print axioms Bridge.targetIfPaid
#print axioms Bridge.newBridge
