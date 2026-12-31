import WindowPanels
open Set FiniteSpin
namespace Scale
set_option maxHeartbeats 2500000
noncomputable section

def α (z : ℝ) := 2*z/(1+z^2)
def κ (z : ℝ) := (z^2-1)/4
def ω (m z q : ℝ) := (z+1/z)*(q+m)/2
def τ (m z q : ℝ) := 2*((1+z^2)*q+m)/(z*(z^2-1))
def μ (m a : ℝ) := m*a^3
theorem spinPositive {z : ℝ} (hz : 1 < z) : 0 < α z := by
  have : 0 < z := by linarith
  unfold α
  positivity
theorem subextreme {z : ℝ} (hz : 1 < z) : α z < 1 := by
  unfold α
  rw [div_lt_iff₀ (by positivity)]
  nlinarith [sq_pos_of_pos (sub_pos.mpr hz)]
theorem chartOrder {z w : ℝ} (h : 1 < z) (k : z ≤ w) : α w ≤ α z := by
  unfold α
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_nonneg (sub_nonneg.mpr k) (show 0 ≤ z*w-1 by nlinarith)]
theorem surface {z : ℝ} (h : 1 < z) : 0 < κ z := by
  unfold κ
  nlinarith
theorem horizon {z : ℝ} (h : 1 < z) :
    1-(α z)^2 = ((z^2-1)/(1+z^2))^2 := by
  unfold α
  field_simp
  ring
theorem frequency (m q : ℝ) {z : ℝ} (h : 1 < z) :
    α z * ω m z q = m+q := by
  have hz : z ≠ 0 := by linarith
  unfold α ω
  field_simp
  ring
theorem ridge (m q : ℝ) {z : ℝ} (h : 1 < z) :
    ω m z q = m*z/2 + κ z * τ m z q := by
  have hz : z ≠ 0 := by linarith
  have hs : z^2-1 ≠ 0 := by nlinarith
  unfold ω κ τ
  field_simp
  ring
theorem angularShift (m q E : ℝ) :
    E+(m+q)^2-2*m*(m+q) = E-m^2+q^2 := by ring
theorem exponent (z t m : ℝ) :
    4*(m*z/2 + κ z*t)+t = z*(2*m+z*t) := by unfold κ; ring
theorem changeMeasure {z : ℝ} (h : 1 < z) (u v : ℝ) :
    (1+z^2)/(16*Real.pi^2) * (τ 0 z v - τ 0 z u) =
    (v-u)/(4*Real.pi^2*α z*((z^2-1)/(1+z^2))) := by
  have hz : z ≠ 0 := by linarith
  have hs : z^2-1 ≠ 0 := by nlinarith
  have hp := Real.pi_ne_zero
  unfold τ α
  field_simp
  ring
theorem scaleWindow {m a L H : ℝ} (ha : 0 < a) :
    L ≤ μ m a ∧ μ m a ≤ H ↔ L/a^3 ≤ m ∧ m ≤ H/a^3 := by
  unfold μ
  rw [div_le_iff₀ (by positivity),le_div_iff₀ (by positivity)]
theorem scaleChart (m z : ℝ) :
    μ m (α z) = 8*m*z^3/(1+z^2)^3 := by unfold μ α; field_simp; ring
theorem near20 : μ 375 (1/5) = 3 := by norm_num [μ]
theorem near15 : μ 889 (3/20) = 24003/8000 := by norm_num [μ]
theorem near10 : μ 3000 (1/10) = 3 := by norm_num [μ]
theorem windowStart {a : ℝ} (h : 0 ≤ a) (k : a ≤ 1/4) : μ 100 a ≤ 3 := by
  have t := pow_le_pow_left₀ h k 3
  unfold μ
  linarith
theorem windowStop {a : ℝ} (h : 1/5 ≤ a) : 3 ≤ μ 1100 a := by
  have t := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 1/5) h 3
  unfold μ
  linarith
theorem strip {z m : ℝ} (h : 79/10 ≤ z) (k : z ≤ 99/10) (p : 0 < m) :
    2*m-z*(26*m/100) ≤ 0 ∧ 119*m/1000 ≤ 2*m-z*(19*m/100) := by
  constructor <;> nlinarith [mul_le_mul_of_nonneg_right h p.le,
    mul_le_mul_of_nonneg_right k p.le]
theorem angularODE (m c x E : ℝ) :
    (m+2*x)^2 + (1-x^2)*(4+4*c*x-c^2*x^2-E) =
    m^2+4-E+4*m*x+4*c*x*(1-x^2)+(E-c^2)*x^2+c^2*x^4 := by ring
theorem chordBound {A B r : ℝ} (hr : r < 1) (h : A ≤ B+r*A) :
    A ≤ B/(1-r) := by rw [le_div_iff₀ (by linarith)]; nlinarith
theorem amplitude {a b d : ℝ} (h : b-d ≤ |a|) : (max 0 (b-d))^2 ≤ a^2 := by
  rw [← sq_abs a]
  exact pow_le_pow_left₀ (le_max_left _ _) (max_le (abs_nonneg _) h) _
theorem polynomial (m c Q d w : ℝ) :
    (Q^2+4*m*c-4*c^2)*((Q-2)^2+36*m*c-36*c^2) +
    (2*Q-1)*(96*c^2-48*m*c)+144*(w*d)^2 =
    (Q^2+4*c*(m-c))*((Q-2)^2+36*c*(m-c)) +
    (2*Q-1)*48*c*(2*c-m)+144*(d*w)^2 := by ring
theorem wrLower {u e a : ℝ} (h : a-e ≤ u) (hu : 0 ≤ u) :
    max 0 (a-e) ≤ u := max_le hu h
theorem tailTest {p g s v : ℝ} (h : p+g*s < v*s) (hs : 0 < s) :
    p/s+g < v := by rw [← lt_sub_iff_add_lt, div_lt_iff₀ hs] <;> nlinarith
theorem contraction {x : ℝ} (hx : 0 < x) (hb : x < 1) :
    0 < (1-x)*(1+9*x/10) ∧ (1-x)*(1+9*x/10) < 1 := by
  constructor
  · exact mul_pos (by linarith) (by linarith)
  · nlinarith [sq_nonneg x]
theorem seriesBound {r s u : ℝ} (h : r < 1) (hs : s ≤ u+r*s) :
    s ≤ u/(1-r) := chordBound h hs
theorem firstMoment (r M N : ℝ) (h : r < 1) :
    (N+1/(1-r))*(M*r/(1-r)) = N*(M*r/(1-r))+M*r/(1-r)^2 := by
  have : 1-r ≠ 0 := by linarith
  field_simp
theorem scaledRatio {x y F Q : ℝ} (h : y^2*(F^2+Q) ≤ x^2*F^2)
    (hq : 0 < Q) : y^2 ≤ x^2*F^2/(F^2+Q) :=
  (le_div_iff₀ (by positivity)).mpr h
theorem gapSquare {x y p v Q : ℝ} (h : x^2-y^2=p^2-v^2+Q)
    (k : x*y=p*v) (hq : 0 < Q) :
    y^2 ≤ v^2*(p^2+v^2)/(p^2+v^2+Q) :=
  (le_div_iff₀ (by positivity)).mpr (quantitative x y p v Q h k)
theorem ratioMonotone {r s Q R : ℝ} (hr : 0 ≤ r) (h : r ≤ s)
    (hq : 0 < Q) (hR : Q ≤ R) : r/(r+R) ≤ s/(s+Q) := by
  have : 0 < R := by linarith
  have : 0 ≤ s := by linarith
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith
theorem gapCost {I e G f y k : ℝ} (h : |y| ≤ f*k) (he : f ≤ I+e)
    (hg : G ≤ f) (ht : k ≤ 1) : G*(1-k)-e ≤ I-|y| := by
  nlinarith [mul_le_mul_of_nonneg_right hg (sub_nonneg.mpr ht)]
theorem rootError {D F E : ℝ} (h : D*F ≤ E) (p : 0 < F) :
    D ≤ E/F := (le_div_iff₀ p).mpr h
theorem regularFrame {a v : ℝ} (ha : 0 < a) (hv : v ≤ a^2) :
    (a^2+v)/(2*a) ≤ a := by rw [div_le_iff₀ (by positivity)]; nlinarith
theorem variation (u L : ℝ) : u/2*(24*L) = 12*u*L := by ring
theorem traceGap {G w M t : ℝ} (h : G ≤ 4*Real.pi*w-M)
    (ht : 0 ≤ t) : G-Real.pi*(4*w+t)-Real.pi*t ≤ -M := by
  linarith [mul_nonneg Real.pi_pos.le ht]
theorem lossSplit {G x t w : ℝ} (hx : x=Real.pi*(4*w+t)) :
    G-x-Real.pi*|t| ≤ G-4*Real.pi*w := by
  linarith [mul_le_mul_of_nonneg_left (neg_le_abs t) Real.pi_pos.le]
theorem scaledExponent {b m R : ℝ} (hb : 0 < b) (h : 300 ≤ R*1100) (hm : 0 ≤ m) :
    300*(m*b^3/1100) ≤ R*m*b^3 := by
  linarith [mul_le_mul_of_nonneg_right h (show 0 ≤ m*b^3 by positivity)]
theorem omitGains {g l s : ℝ} (h : s=g-l) (hg : 0 ≤ g) : -l ≤ s := by linarith
theorem signedBlock {g l c G L : ℝ} (h : g-l ≤ c) (hg : G ≤ g) (hl : l ≤ L) :
    G-L ≤ c := by linarith
theorem lowerAfterRemainder {s c loss floor : ℝ}
    (h : s-loss ≤ c) (hs : floor ≤ s) : floor-loss ≤ c := by linarith
theorem criterion {s c loss floor : ℝ}
    (h : s-loss ≤ c) (hs : floor ≤ s) (hl : loss ≤ floor-0.013296) :
    0.013296 ≤ c := by linarith
theorem scaledFloor {a x k : ℝ} (ha : 1/10 ≤ a) (hx : k ≤ x) (hk : 0 ≤ k) :
    k/1000 ≤ a^3*x := by
  have hb := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 1/10) ha 3
  linarith [mul_le_mul hb hx hk (by positivity : 0 ≤ a^3)]
theorem chainScale {a x : ℝ} (ha : 1/10 ≤ a) (hx : 0.013296 ≤ x) :
    0.000013295 < a^3*x := by
  linarith [scaledFloor ha hx (by norm_num)]
theorem bottom : spin 40000000 = 40/401 := by norm_num [spin]
theorem middle : spin 19800000 = 1980/9901 := by norm_num [spin]
theorem top : spin 15800000 = 1580/6341 := by norm_num [spin]
theorem throughTenth : (40/401:ℝ) < 1/10 := by norm_num
theorem throughFifth : (1980/9901:ℝ) < 1/5 := by norm_num
theorem throughQuarter : (1580/6341:ℝ) < 1/4 := by norm_num
theorem seam : Icc (40/401:ℝ) (1580/6341) ∪ Icc (1580/6341:ℝ) (165/557) =
    Icc (40/401:ℝ) (165/557) := adjacent (by norm_num) (by norm_num)
theorem seamQuarter : Icc (40/401:ℝ) (1580/6341) ∪ Icc (1580/6341:ℝ) (1/4) =
    Icc (40/401:ℝ) (1/4) := adjacent (by norm_num) (by norm_num)
theorem openTop : Icc (40/401:ℝ) (1580/6341) ∪ Ico (1580/6341:ℝ) 1 =
    Ico (40/401:ℝ) 1 := by
  ext x
  simp only [mem_union,mem_Icc,mem_Ico]
  constructor
  · rintro (⟨h,k⟩|⟨h,k⟩) <;> constructor <;> linarith
  · rintro ⟨h,k⟩
    rcases le_total x (1580/6341) with a|a
    · exact Or.inl ⟨h,a⟩
    · exact Or.inr ⟨a,k⟩
end
end Scale
#print axioms Scale.spinPositive
#print axioms Scale.subextreme
#print axioms Scale.chartOrder
#print axioms Scale.surface
#print axioms Scale.horizon
#print axioms Scale.frequency
#print axioms Scale.ridge
#print axioms Scale.angularShift
#print axioms Scale.exponent
#print axioms Scale.changeMeasure
#print axioms Scale.scaleWindow
#print axioms Scale.scaleChart
#print axioms Scale.near20
#print axioms Scale.near15
#print axioms Scale.near10
#print axioms Scale.windowStart
#print axioms Scale.windowStop
#print axioms Scale.strip
#print axioms Scale.angularODE
#print axioms Scale.chordBound
#print axioms Scale.amplitude
#print axioms Scale.polynomial
#print axioms Scale.wrLower
#print axioms Scale.tailTest
#print axioms Scale.contraction
#print axioms Scale.seriesBound
#print axioms Scale.firstMoment
#print axioms Scale.scaledRatio
#print axioms Scale.gapSquare
#print axioms Scale.ratioMonotone
#print axioms Scale.gapCost
#print axioms Scale.rootError
#print axioms Scale.regularFrame
#print axioms Scale.variation
#print axioms Scale.traceGap
#print axioms Scale.lossSplit
#print axioms Scale.scaledExponent
#print axioms Scale.omitGains
#print axioms Scale.signedBlock
#print axioms Scale.lowerAfterRemainder
#print axioms Scale.criterion
#print axioms Scale.scaledFloor
#print axioms Scale.chainScale
#print axioms Scale.bottom
#print axioms Scale.middle
#print axioms Scale.top
#print axioms Scale.throughTenth
#print axioms Scale.throughFifth
#print axioms Scale.throughQuarter
#print axioms Scale.seam
#print axioms Scale.seamQuarter
#print axioms Scale.openTop
