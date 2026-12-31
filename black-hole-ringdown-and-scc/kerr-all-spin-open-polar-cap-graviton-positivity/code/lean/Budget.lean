import Join
import Exterior
namespace Polar
noncomputable section
open Real Set
set_option maxHeartbeats 1500000
abbrev Field := ℝ → ℝ → ℝ
structure Cell where
  left : ℕ
  right : ℕ
  gain : ℕ
  loss : ℕ
  deriving DecidableEq, Repr
def spin (n : ℕ) : ℝ := n/1000000
def inside (r : Cell) (a : ℝ) : Prop := spin r.left ≤ a ∧ a ≤ spin r.right
def pay (r : Cell) (n : ℕ) : Prop :=
  909*(968*r.gain) ≥ 909000*r.loss + 10000000*n
instance (r : Cell) (n : ℕ) : Decidable (pay r n) := by unfold pay; infer_instance

def caps := Icc (0:ℝ) (1/4) ∪ Icc (π-1/4) π
def factor (a t : ℝ) := (√(cos t^2+a^2))^3
def N (C : Field) (a t : ℝ) := a^3 * factor a t * C a t
def EvenPoles (C : Field) : Prop := ∀ a ∈ Ioo (0:ℝ) 1, ∀ t ∈ caps, C a t = C a (π-t)
def Charges (C : Field) (r : Cell) (a t : ℝ) : Prop :=
  ExtFloor (968/1000) → ∃ G L : ℝ, (r.gain:ℝ)/100000 ≤ G ∧ L ≤ (r.loss:ℝ)/100000 ∧
    factor a t / √(1-a^2) * (968/1000*G-L) ≤ N C a t
def Inputs (C : Field) (s : List Cell) : Prop :=
  ∀ r ∈ s, ∀ a : ℝ, 0 < a → inside r a → ∀ t ∈ Icc (0:ℝ) (1/4), Charges C r a t

theorem flipSouth {t : ℝ} (h : t ∈ Icc (π-1/4) π) : π-t ∈ Icc (0:ℝ) (1/4) :=
  ⟨by linarith [h.2],by linarith [h.1]⟩
theorem northInside {t : ℝ} (ht : t ∈ Icc (0:ℝ) (1/4)) : t ∈ caps := Or.inl ht
theorem factorMirror (a t : ℝ) : factor a (π-t)=factor a t := by
  unfold factor; rw [reflection]
theorem northWeight (a : ℝ) {t : ℝ} (ht : t ∈ Icc (0:ℝ) (1/4)) : 909/1000 ≤ factor a t := by
  have hc := polarCos ht.1 ht.2
  have h : 31/32 ≤ √(cos t^2+a^2) := by
    refine (Real.le_sqrt (by norm_num) (by positivity)).mpr ?_
    nlinarith
  exact le_trans (by norm_num : (909:ℝ)/1000 ≤ (31/32)^3) (pow_le_pow_left₀ (by norm_num) h 3)
theorem capWeight (a : ℝ) {t : ℝ} (ht : t ∈ caps) : 909/1000 ≤ factor a t := by
  rcases ht with h|h
  · exact northWeight a h
  · rw [← factorMirror a t]; exact northWeight a (flipSouth h)
theorem weightTop {a : ℝ} (ha : 0 ≤ a) (hb : a ≤ 1/20) (t : ℝ) :
    factor a t ≤ 201/200 := by
  have h : √(cos t^2+a^2) ≤ 801/800 := by
    refine (Real.sqrt_le_iff).mpr ⟨by norm_num,?_⟩
    nlinarith [Real.cos_le_one t,Real.neg_one_le_cos t]
  exact (pow_le_pow_left₀ (Real.sqrt_nonneg _) h 3).trans (by norm_num)
theorem dividedWeight {a t : ℝ} (ha : 0 < a) (hb : a ≤ 1/20) (ht : t ∈ caps) :
    909/1000 ≤ factor a t / √(1-a^2) := by
  have h := discRoot ha.le hb
  rw [le_div_iff₀ (by linarith : 0 < √(1-a^2))]
  linarith [discUpper (a:=a),capWeight a ht]
theorem budget {r : Cell} {n : ℕ} (h : pay r n) {G L : ℝ} (hg : (r.gain:ℝ)/100000 ≤ G)
    (hl : L ≤ (r.loss:ℝ)/100000) : (n:ℝ)/10000 ≤ 909/1000*(968/1000*G-L) := by
  have h' : (909:ℝ)*(968*r.gain) ≥ 909000*r.loss + 10000000*n := by
    unfold pay at h; exact_mod_cast h
  linarith
theorem netPositive {G L : ℝ} {n : ℕ} (h : (n:ℝ)/10000 ≤ 909/1000*(968/1000*G-L)) :
    0 ≤ 968/1000*G-L := by linarith [show (0:ℝ) ≤ n by positivity]
theorem scaleBudget {C : Field} {r : Cell} {n : ℕ} {a t : ℝ} (hc : Charges C r a t)
    (h : pay r n) (ha : 0 < a) (hb : a ≤ 1/20) (ht : t ∈ caps) :
    (n:ℝ)/10000 ≤ N C a t := by
  obtain ⟨G,L,hg,hl,k⟩ := hc uniformTransmission
  have b := budget h hg hl
  exact b.trans ((mul_le_mul_of_nonneg_right (dividedWeight ha hb ht) (netPositive b)).trans k)
theorem reflectN {C : Field} {a t : ℝ} (h : C a t = C a (π-t)) : N C a t = N C a (π-t) := by
  unfold N; rw [factorMirror,h]
theorem reflectBound {C : Field} (even : EvenPoles C) {a b : ℝ} (ha : a ∈ Ioo (0:ℝ) 1)
    (h : ∀ t ∈ Icc (0:ℝ) (1/4), b ≤ N C a t) : ∀ t ∈ caps, b ≤ N C a t := by
  intro t ht
  rcases ht with k|k
  · exact h t k
  · rw [reflectN (even a ha t (Or.inr k))]; exact h _ (flipSouth k)
theorem positiveScale {C : Field} {a t : ℝ} (ht : t ∈ caps) (ha : 0 < a) (hb : a ≤ 1/20)
    (h : 127/10000 ≤ N C a t) : 126/10000 ≤ a^3*C a t := by
  unfold N at h
  have h0 := capWeight a ht
  have hh : 0 < a^3*C a t := by
    by_contra! h1
    have := mul_nonpos_of_nonpos_of_nonneg h1 (show 0 ≤ factor a t by linarith)
    linarith
  have hp := mul_le_mul_of_nonneg_left (weightTop ha.le hb t) hh.le
  linarith
theorem coefficient {a C : ℝ} (ha : 0 < a) (h : 126/10000 ≤ a^3*C) : 126/10000/a^3 ≤ C := by
  rw [div_le_iff₀ (by positivity)]; linarith
theorem highScale {a C : ℝ} (ha : 0 < a) (hb : a ≤ 1/20) (h : 126/10000 ≤ a^3*C) :
    Join.Target a C := by
  have e := coefficient ha h
  have le := pow_le_pow_left₀ ha.le hb 3
  have k : 0.013296 ≤ 126/10000/a^3 := by
    rw [le_div_iff₀ (by positivity)]; linarith
  exact ⟨k.trans e,by linarith⟩
theorem spinInterval :
    Ioc (0:ℝ) (1/20) ∪ Ico (1/20:ℝ) 1 = Ioo (0:ℝ) 1 := by
  ext x
  simp only [mem_union,mem_Ioc,mem_Ico,mem_Ioo]
  constructor
  · rintro (h|h) <;> constructor <;> linarith [h.1,h.2]
  · intro h
    rcases le_total x (1/20) with hx|hx
    · exact Or.inl ⟨h.1,hx⟩
    · exact Or.inr ⟨hx,h.2⟩
theorem sphereOpenNorth : IsOpen (Iio (1/4:ℝ)) := isOpen_Iio
theorem openPoles : IsOpen {x : ℝ | cos (1/4) < |x|} :=
  isOpen_lt continuous_const continuous_abs
theorem polarMembership {t : ℝ} (h : t ∈ caps) : cos (1/4) ≤ |cos t| := by
  rcases h with h|h
  · exact (cosCap h.1 h.2).trans (le_abs_self _)
  · have g := flipSouth h
    have k := cosCap g.1 g.2
    rw [Real.cos_pi_sub] at k
    exact k.trans (neg_le_abs _)
end
end Polar
#print axioms Polar.flipSouth
#print axioms Polar.northInside
#print axioms Polar.factorMirror
#print axioms Polar.northWeight
#print axioms Polar.capWeight
#print axioms Polar.weightTop
#print axioms Polar.dividedWeight
#print axioms Polar.budget
#print axioms Polar.netPositive
#print axioms Polar.scaleBudget
#print axioms Polar.reflectN
#print axioms Polar.reflectBound
#print axioms Polar.positiveScale
#print axioms Polar.coefficient
#print axioms Polar.highScale
#print axioms Polar.spinInterval
#print axioms Polar.sphereOpenNorth
#print axioms Polar.openPoles
#print axioms Polar.polarMembership
