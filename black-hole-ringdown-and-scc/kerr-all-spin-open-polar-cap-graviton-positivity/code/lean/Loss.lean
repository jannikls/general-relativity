import Reduction
open Set
namespace Loss
set_option maxHeartbeats 3000000
noncomputable section

def lo : ℝ := 40/401
def seam : ℝ := 1580/6341
def half : Set ℝ := Icc 0 (Real.pi/2)
def Below (R : ℝ → ℝ → ℝ) (x b : ℝ) : Prop :=
  ∀ a ∈ Icc x seam, ∀ θ ∈ half, a^3 * R a θ ≤ b

theorem tenth : (1/10:ℝ) ∈ Icc lo seam := by norm_num [mem_Icc,lo,seam]
theorem fifteen : (3/20:ℝ) ∈ Icc lo seam := by norm_num [mem_Icc,lo,seam]
theorem fifth : (1/5:ℝ) ∈ Icc lo seam := by norm_num [mem_Icc,lo,seam]
theorem onEquator : Real.pi/2 ∈ half := ⟨by positivity,le_rfl⟩
theorem bottomRow : (1/10:ℝ) ∈ Ioo (40/401) (3980/39701) := by norm_num [mem_Ioo]
theorem middleRow : (3/20:ℝ) ∈ Ioo (2660/17789) (660/4381) := by norm_num [mem_Ioo]
theorem upperRow : (1/5:ℝ) ∈ Ioo (1980/9901) (490/2426) := by norm_num [mem_Ioo]
theorem capLeft : (1980/9901:ℝ) < 1/5 := by norm_num
theorem leftLength : 1 - lo = 361/401 := by norm_num [lo]
theorem rounded : (90.0249:ℝ) < 100*(1-lo) ∧ 100*(1-lo) < 90.025 := by norm_num [lo]
theorem seamBelow : seam < (1/4:ℝ) := by norm_num [seam]
theorem lowerPositive : 0 < lo := by norm_num [lo]

-- The certified strips are outside all three exclusions.
theorem offDiagonal (m : ℕ) : m+2 ≠ m := by omega
theorem wedge (m : ℕ) (h : 20 ≤ m) : m+2 < 50*m ∧ m+2 ≤ 2*m := by omega
theorem cutoff {m z : ℝ} (hz : 7 ≤ z) (hu : m ≤ 670) : m < 1100*z^3 := by
  have hc := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 7) hz 3
  linarith
theorem narrow {t : ℝ} (h : t ∈ Icc (-0.65:ℝ) 0.6) : |t| < 1 := by
  rw [abs_lt]
  constructor <;> linarith [h.1,h.2]
theorem central {t : ℝ} (h : t ∈ Icc (-0.65:ℝ) 0.6) : |t| < 30 :=
  (narrow h).trans (by norm_num)
theorem transform (y : ℝ) (h : y ∈ Icc (-1:ℝ) 1) :
    (-1/40:ℝ) + 5/8*y ∈ Icc (-0.65:ℝ) 0.6 := by
  constructor <;> linarith [h.1,h.2]
theorem leftNode : (-1/40:ℝ) - 5/8 = -0.65 := by norm_num
theorem rightNode : (-1/40:ℝ) + 5/8 = 0.6 := by norm_num
theorem aboveOne {m z t : ℝ} (hm : 20 ≤ m) (hz : 7 ≤ z) (hu : z ≤ 20)
    (ht : -0.65 ≤ t) : 5 < m*z/2 + Scale.κ z * t := by
  have hk : 0 < Scale.κ z := Scale.surface (by linarith)
  have hk' : Scale.κ z ≤ 99.75 := by unfold Scale.κ; nlinarith
  have h := mul_le_mul hm hz (by norm_num) (by linarith)
  linarith [mul_le_mul_of_nonneg_left ht hk.le]
theorem ordinary {w t : ℝ} (hw : 10 < w) (ht : -0.65 ≤ t) :
    100 < Real.pi * (4*w+t) := by
  have hp := Real.pi_gt_three
  nlinarith [mul_pos (sub_pos.mpr hp) (show 0 < 4*w+t by linarith)]

-- Compare the exact covariance with the incoming current at large positive X.
theorem average (s A B t : ℝ) (h : s*(A-B) = t) :
    s*(A+B)/2 = s*B+t/2 := by linarith
theorem covariance (A B r x cross : ℝ) :
    (1+2*x)*(B+r*A)+(1-r)*A+2*cross =
    A+B+2*x*(B+r*A)+2*cross := by ring
theorem interference (a b : ℝ) : 2*a*b ≤ a^2+b^2 := by nlinarith [sq_nonneg (a-b)]
theorem reflected {A B r : ℝ} (ha : 0 ≤ A) (hr : r ≤ 1) :
    B+r*A ≤ A+B := by nlinarith
theorem envelope {s A B r x c k : ℝ} (hs : 0 ≤ s) (ha : 0 ≤ A) (hx : 0 ≤ x)
    (hr : r ≤ 1) (hc : 2*c ≤ k*(A+B)) :
    s*(x*(B+r*A)+c) ≤ (2*x+k)*(s*(A+B)/2) := by
  have eq : (2*x+k)*(s*(A+B)/2) = s*(x*(A+B)+k*(A+B)/2) := by ring
  rw [eq]
  apply mul_le_mul_of_nonneg_left _ hs
  linarith [mul_le_mul_of_nonneg_left (reflected (B := B) ha hr) hx]
theorem errorCharge {d I t : ℝ} (hd : 0 ≤ d) (hu : d ≤ 1/10^30)
    (hi : 0 ≤ I) (ht : t ≤ 1) : d*(I+t/2) ≤ (1/10^30)*I+1/10^30 := by
  linarith [mul_le_mul_of_nonneg_right hu hi, mul_le_mul_of_nonneg_left ht hd]
theorem physical {E I t h err : ℝ} (he : E = I+t/2+err-(h+t/2))
    (hk : err ≤ (1/10^30)*I+1/10^30) :
    E ≤ (1+1/10^30)*I-h+1/10^30 := by linarith
theorem takeLoss {E U : ℝ} (he : E ≤ U) : -U ≤ max 0 (-E) :=
  le_trans (neg_le_neg he) (le_max_right _ _)
theorem angularError {a b e : ℝ} (h : |a-b| ≤ e) :
    |a^2-b^2| ≤ e*(2*|b|+e) := by
  rw [sq_sub_sq, abs_mul]
  have hs : |a+b| ≤ 2*|b|+e := by
    have := abs_add_le (a-b) (2*b)
    rw [show a-b+2*b=a+b by ring, abs_mul, abs_of_pos (by norm_num : (0:ℝ) < 2)] at this
    linarith
  rw [mul_comm |a+b|]
  exact mul_le_mul h hs (abs_nonneg _) ((abs_nonneg _).trans h)
theorem squareGuard (w e : ℝ) :
    (w+e)^2 ≤ (1+1/1000000)*w^2 + 1000001*e^2 := by
  nlinarith [sq_nonneg (w-1000000*e)]
theorem guardProduct {w W f F : ℝ} (hw : w ≤ W) (hf : f ≤ F)
    (h : 0 ≤ f) (k : 0 ≤ W) : w*f ≤ W*F := mul_le_mul hw hf h k
theorem weighted {g u v h j k : ℝ} (hg : 0 ≤ g) (ho : u ≤ g) (hp : g ≤ v)
    (hh : 0 ≤ h) (hk : 0 ≤ k) (hj : j ≤ k) :
    u*h-v*k ≤ g*(h-j) := by
  rw [mul_sub]
  exact sub_le_sub (mul_le_mul_of_nonneg_right ho hh) (mul_le_mul' hg hp hj hk)
  where
  mul_le_mul' {a b c d : ℝ} (ha : 0 ≤ a) (hb : a ≤ b) (hc : c ≤ d) (hd : 0 ≤ d) :
      a*c ≤ b*d := (mul_le_mul_of_nonneg_left hc ha).trans (mul_le_mul_of_nonneg_right hb hd)
theorem quadrature {integral sample poly eps : ℝ}
    (h1 : |integral-poly| ≤ 2*eps) (h2 : |sample-poly| ≤ 2*eps) :
    sample-4*eps ≤ integral := by linarith [(abs_le.mp h1).1,(abs_le.mp h2).2]
theorem quadratureCost (M rho : ℝ) (n : ℕ) :
    4*(2*M*rho/((rho-1)*rho^(2*n))) = 8*M*rho/((rho-1)*rho^(2*n)) := by ring
theorem heatLayer {level threshold actual : ℝ} (h : threshold ≤ actual) :
    threshold ≤ max level actual := h.trans (le_max_right _ _)
theorem chargeOnce {g d x G D : ℝ} (h : x=g-d) (hg : G ≤ g) (hd : d ≤ D) :
    G-D ≤ x := by linarith
theorem truncated {g d x G D : ℝ} (h : x=g-d) (hg : G ≤ g) (hd : d ≤ D) :
    x + D ≥ G := by linarith
theorem negativeMass {x y : ℝ} (h : x ≤ y) : max 0 (-y) ≤ max 0 (-x) :=
  max_le_max le_rfl (neg_le_neg h)

def Evidence (ls : List ℕ) (x : ℝ) : Prop :=
  ∃ v : List ℝ, List.Forall₂ (fun (d : ℕ) (q : ℝ) => (d:ℝ)/1000000 ≤ q) ls v ∧ v.sum ≤ x

theorem listFloor {ls : List ℕ} {v : List ℝ}
    (e : List.Forall₂ (fun (d : ℕ) (q : ℝ) => (d:ℝ)/1000000 ≤ q) ls v) :
    (ls.sum:ℝ)/1000000 ≤ v.sum := by
  induction e with
  | nil => simp
  | cons hx _ ih =>
    rw [List.sum_cons,List.sum_cons,Nat.cast_add,add_div]
    exact add_le_add hx ih

theorem fromEvidence {ls : List ℕ} {x : ℝ} (e : Evidence ls x) :
    (ls.sum:ℝ)/1000000 ≤ x := by
  obtain ⟨v,h,hv⟩ := e
  exact (listFloor h).trans hv

theorem impossible {R : ℝ → ℝ → ℝ} {a x k : ℝ}
    (ha : a ∈ Icc x seam) (h : k < a^3*R a (Real.pi/2)) : ¬ Below R x k :=
  fun hb => not_le.mpr h (hb a ha _ onEquator)
end
end Loss
#print axioms Loss.tenth
#print axioms Loss.fifteen
#print axioms Loss.fifth
#print axioms Loss.onEquator
#print axioms Loss.bottomRow
#print axioms Loss.middleRow
#print axioms Loss.upperRow
#print axioms Loss.capLeft
#print axioms Loss.leftLength
#print axioms Loss.rounded
#print axioms Loss.seamBelow
#print axioms Loss.lowerPositive
#print axioms Loss.offDiagonal
#print axioms Loss.wedge
#print axioms Loss.cutoff
#print axioms Loss.narrow
#print axioms Loss.central
#print axioms Loss.transform
#print axioms Loss.leftNode
#print axioms Loss.rightNode
#print axioms Loss.aboveOne
#print axioms Loss.ordinary
#print axioms Loss.average
#print axioms Loss.covariance
#print axioms Loss.interference
#print axioms Loss.reflected
#print axioms Loss.envelope
#print axioms Loss.errorCharge
#print axioms Loss.physical
#print axioms Loss.takeLoss
#print axioms Loss.angularError
#print axioms Loss.squareGuard
#print axioms Loss.guardProduct
#print axioms Loss.weighted
#print axioms Loss.quadrature
#print axioms Loss.quadratureCost
#print axioms Loss.heatLayer
#print axioms Loss.chargeOnce
#print axioms Loss.truncated
#print axioms Loss.negativeMass
#print axioms Loss.listFloor
#print axioms Loss.fromEvidence
#print axioms Loss.impossible
