import ProofData
import CapScale
open Set FiniteSpin Loss ProofData
namespace Join
set_option maxHeartbeats 3000000
noncomputable section

abbrev FieldFn := ℝ → ℝ → ℝ
def equator := Real.pi/2
def Target (a c : ℝ) : Prop := 0.013296 ≤ c ∧ 0.000013295 < a^3*c

theorem scaled10 {r : ℝ} (e : Evidence band10 r) : 0.039423 ≤ (1/10:ℝ)^3*r := by
  linarith [floor10 e]
theorem scaled15 {r : ℝ} (e : Evidence band15 r) : 0.024698 ≤ (3/20:ℝ)^3*r := by
  linarith [floor15 e]
theorem scaled20 {r : ℝ} (e : Evidence band20 r) : 0.009313 ≤ (1/5:ℝ)^3*r := by
  linarith [floor20 e]
theorem noBridge (R : FieldFn) (e : Evidence band10 (R (1/10) equator)) :
    ¬ Below R lo 0.021288 := by
  apply impossible tenth
  exact lt_of_lt_of_le (by norm_num) (scaled10 e)
theorem noSuffix (R : FieldFn) (e : Evidence band15 (R (3/20) equator))
    {x : ℝ} (h : x ≤ 3/20) : ¬ Below R x 0.021288 := by
  apply impossible (a := 3/20) ⟨h,fifteen.2⟩
  exact lt_of_lt_of_le (by norm_num) (scaled15 e)
theorem uniformNecessary (R : FieldFn) (e : Evidence band10 (R (1/10) equator))
    {b : ℝ} (u : Below R lo b) : 0.039423 ≤ b :=
  (scaled10 e).trans (u _ tenth _ onEquator)
theorem oldPremise (R : FieldFn) (e : Evidence band10 (R (1/10) equator)) :
    ¬ (∀ a ∈ Icc (1/10:ℝ) (1580/6341), ∀ t ∈ Icc 0 (Real.pi/2), a^3*R a t ≤ 0.021288) := by
  intro h
  have u := h _ ⟨le_rfl,tenth.2⟩ _ onEquator
  unfold equator at e
  linarith [scaled10 e]
theorem strip10 {r : ℝ} (e : Evidence band10 r) : 34.6349607802-r < 0 := by
  linarith [floor10 e]
theorem strip15 {r : ℝ} (e : Evidence band15 r) : 7.2791126090-r < 0 := by
  linarith [floor15 e]
theorem sparse10 {r : ℝ} (e : Evidence band10 r) : 28.7070751420-r < 0 := by
  linarith [floor10 e]
theorem sparse15 {r : ℝ} (e : Evidence band15 r) : 6.9794895255-r < 0 := by
  linarith [floor15 e]
theorem needed10 {r p : ℝ} (e : Evidence band10 r)
    (h : 0.013296 ≤ 34.6349607802+p-r) : 4.802 ≤ p := by linarith [floor10 e]
theorem needed15 {r p : ℝ} (e : Evidence band15 r)
    (h : 0.013296 ≤ 7.2791126090+p-r) : 0.052 ≤ p := by linarith [floor15 e]
theorem counterexampleCompatible :
    ∃ c r : ℝ, Target (1/10) c ∧ 0.021496 ≤ (1/10:ℝ)^3*(c+r) ∧
      0.021288 < (1/10:ℝ)^3*r := by
  exact ⟨1,40,by norm_num [Target]⟩

def CapInputs (C : FieldFn) : Prop :=
  ∀ i ∈ strips, ∀ a ∈ Icc (spin i.r) (spin i.l),
    ∀ t ∈ Icc (0:ℝ) (1/4), Estimate i (C a t)

theorem newCap (C : FieldFn) (e : CapInputs C)
    (a : ℝ) (ha : a ∈ Icc (1980/9901:ℝ) seam)
    (t : ℝ) (ht : t ∈ Icc (0:ℝ) (1/4)) : 1.562411 ≤ C a t := by
  have h : a ∈ Icc (spin 19800000) (spin 15800000) := by
    rw [Scale.middle,Scale.top]
    exact ha
  obtain ⟨i,hi,hx,hg,hb⟩ := covers verified (by decide) a h
  have u : (1562411:ℝ) ≤ i.net := by exact_mod_cast hg
  linarith [Receipt.localMinimum (e i hi a hx t ht) hb]

theorem lowCap (C : FieldFn) (low : Ultra.Inputs C Ultra.rows) (e : CapInputs C)
    (a : ℝ) (ha : a ∈ Icc (1/20:ℝ) seam)
    (t : ℝ) (ht : t ∈ Icc (0:ℝ) (1/4)) : 1.562411 ≤ C a t := by
  rcases le_total a (1/5) with h|h
  · have u := (Ultra.cap C low a ⟨ha.1,h⟩ t ht).2
    unfold Ultra.units at u
    norm_num at u
    linarith
  · exact newCap C e a ⟨capLeft.le.trans h,ha.2⟩ t ht

theorem strongScale {a c : ℝ} (h : 1/20 ≤ a) (k : 1.562411 ≤ c) : Target a c := by
  have p := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 1/20) h 3
  have u := mul_le_mul p k (by norm_num) ((by norm_num : (0:ℝ) ≤ (1/20)^3).trans p)
  unfold Target
  constructor <;> linarith
theorem triple10 {c g d : ℝ} (h : g-d ≤ c) (hg : 146.459161 ≤ g)
    (hd : d ≤ 100.033) : 46.42 ≤ c := by linarith
theorem triple15 {c g d : ℝ} (h : g-d ≤ c) (hg : 49.698428 ≤ g)
    (hd : d ≤ 35.322) : 14.37 ≤ c := by linarith
theorem triple20 {c g d : ℝ} (h : g-d ≤ c) (hg : 23.229100 ≤ g)
    (hd : d ≤ 17.765) : 5.46 ≤ c := by linarith
theorem domain : Icc lo seam ∪ Ico seam 1 = Ico lo 1 := Scale.openTop
theorem lengthPolar : 1 - (1/20:ℝ) = 19/20 := by norm_num

def Old (C : FieldFn) : Prop :=
  ∀ a ∈ Ico seam 1, ∀ θ ∈ half, Target a (C a θ)
theorem oldResult (O C : FieldFn)
    (fresh : WindowPanels.Local C WindowPanels.strips) (oldF : AdaptivePanels.Local C AdaptivePanels.strips)
    (oldE : BarrierPanels.Local C BarrierPanels.strips) (oldD : ModePanels.OnPanels C ModePanels.rows)
    (oldC : Inputs C LowPanels.rows) (old : Inputs C cells)
    (raised : Endpoint.DataOn O C Endpoint.allRows) : Old C := by
  intro a ha θ ht
  have u := (WindowPanels.continuum O C fresh oldF oldE oldD oldC old raised a ha θ ht).2
  exact ⟨u,Scale.chainScale (tenth.2.trans ha.1) u⟩

theorem capToOne (C : FieldFn) (low : Ultra.Inputs C Ultra.rows) (e : CapInputs C)
    (old : Old C) (a : ℝ) (ha : a ∈ Ico (1/20:ℝ) 1) (t : ℝ)
    (ht : t ∈ Icc (0:ℝ) (1/4)) : Target a (C a t) := by
  rcases le_total a seam with h|h
  · exact strongScale ha.1 (lowCap C low e a ⟨ha.1,h⟩ t ht)
  · exact old a ⟨h,ha.2⟩ t ⟨ht.1,by linarith [ht.2,Real.pi_gt_three]⟩

theorem bothCaps (C : FieldFn) (low : Ultra.Inputs C Ultra.rows) (e : CapInputs C)
    (old : Old C) (a : ℝ) (ha : a ∈ Ico (1/20:ℝ) 1) (t : ℝ)
    (ht : t ∈ Icc (0:ℝ) (1/4) ∪ Icc (Real.pi-1/4) Real.pi)
    (symm : C a t = C a (Real.pi-t)) : Target a (C a t) := by
  rcases ht with h|h
  · exact capToOne C low e old a ha t h
  · rw [symm]
    exact capToOne C low e old a ha _ ⟨by linarith [h.2],by linarith [h.1]⟩

-- P can credit only additional gains. A zero P recovers the failed test.
theorem lowFromNet {a c r p : ℝ} (ha : a ∈ Icc lo seam)
    (h : 0.021496-a^3*(r-p) ≤ a^3*c) (b : a^3*(r-p) ≤ 0.021288) : Target a c := by
  have ap := lowerPositive.trans_le ha.1
  have hu := pow_le_pow_left₀ ap.le (ha.2.trans seamBelow.le) 3
  constructor
  · apply le_of_mul_le_mul_left _ (pow_pos ap 3)
    linarith
  · linarith

theorem corrected (C R P : FieldFn)
    (e : ModePanels.OnPanels (fun a t => C a t + (R a t - P a t)) Receipt.rows)
    (debit : Below (fun a t => R a t - P a t) lo 0.021288)
    (old : Old C) (a : ℝ) (ha : a ∈ Ico lo 1) (t : ℝ) (ht : t ∈ half) :
    Target a (C a t) := by
  rw [← domain] at ha
  rcases ha with h|h
  · exact lowFromNet h (Reduction.finiteProblem C _ e h ht).2 (debit a h t ht)
  · exact old a h t ht

theorem allIfNet (C R P : FieldFn)
    (e : ModePanels.OnPanels (fun a t => C a t + (R a t - P a t)) Receipt.rows)
    (debit : Below (fun a t => R a t - P a t) lo 0.021288)
    (old : Old C) (a : ℝ) (ha : a ∈ Ico lo 1) (t : ℝ) (ht : t ∈ Icc 0 Real.pi)
    (symm : C a t = C a (Real.pi-t)) : Target a (C a t) := by
  rcases le_total t (Real.pi/2) with h|h
  · exact corrected C R P e debit old a ha t ⟨ht.1,h⟩
  · rw [symm]
    exact corrected C R P e debit old a ha _ ⟨by linarith [ht.2],by linarith⟩
end
end Join
#print axioms Join.scaled10
#print axioms Join.scaled15
#print axioms Join.scaled20
#print axioms Join.noBridge
#print axioms Join.noSuffix
#print axioms Join.uniformNecessary
#print axioms Join.oldPremise
#print axioms Join.strip10
#print axioms Join.strip15
#print axioms Join.sparse10
#print axioms Join.sparse15
#print axioms Join.needed10
#print axioms Join.needed15
#print axioms Join.counterexampleCompatible
#print axioms Join.newCap
#print axioms Join.lowCap
#print axioms Join.strongScale
#print axioms Join.triple10
#print axioms Join.triple15
#print axioms Join.triple20
#print axioms Join.domain
#print axioms Join.lengthPolar
#print axioms Join.oldResult
#print axioms Join.capToOne
#print axioms Join.bothCaps
#print axioms Join.lowFromNet
#print axioms Join.corrected
#print axioms Join.allIfNet
