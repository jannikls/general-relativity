import Mathlib
set_option maxHeartbeats 8000000
set_option maxRecDepth 8192
namespace Saddle

-- A weak doublet transforms by z^(-3) U.  Requiring -I fixes all four
-- entries of U, even if the lift has not been assumed central.
def parity (z a b c d : ℂ) : Prop :=
  z^6 = -1 ∧ a = -z^3 ∧ b = 0 ∧ c = 0 ∧ d = -z^3

theorem noParity (z a b c d : ℂ) (det : a*d-b*c = 1) :
    ¬ parity z a b c d := by
  rintro ⟨he,rfl,rfl,rfl,rfl⟩
  have h : z^6 = 1 := by linear_combination det
  rw [h] at he
  norm_num at he

theorem allQuotients {G : Type*} (P : G → Prop)
    (lift : ∀ g, P g → ∃ z a b c d : ℂ, a*d-b*c = 1 ∧ parity z a b c d) :
    ¬ ∃ g, P g := by
  rintro ⟨g,hg⟩
  obtain ⟨z,a,b,c,d,det,h⟩ := lift g hg
  exact noParity z a b c d det h

theorem neutralLH (L₁ L₂ H₁ H₂ : ℂ) (nz : L₁*H₂-L₂*H₁ ≠ 0)
    (inv : (-L₁)*H₂-(-L₂)*H₁ = L₁*H₂-L₂*H₁) : False := by
  apply nz
  linear_combination -inv / 2

-- Odd diagonal witness shared by all positive-line blowups.
def blowup (k : ℕ) (u : ℤ) (e : Fin k → ℤ) : ℤ := u^2 - ∑ i, (e i)^2
theorem excluded {G : Type*} (P : G → Prop)
    (lift : ∀ g, P g → ∃ z a b c d : ℂ, a*d-b*c = 1 ∧ parity z a b c d)
    (k : ℕ) : ¬ ((∀ u e, Even (blowup k u e)) ∨ ∃ g, P g) := by
  rintro (ev | h)
  · have := ev 1 (fun _ => 0)
    simp [blowup] at this
  · exact allQuotients P lift h

theorem productEven (a b : ℤ) : Even (2*a*b) := by exact ⟨a*b,by ring⟩
theorem leading (r : ℚ) (hr : r = 2/3 ∨ r = 1/3) : r ≤ 2/3 := by
  rcases hr with rfl | rfl <;> norm_num

noncomputable def heat (d c v w g : ℝ) : ℝ :=
  d/2 - (106*c/45 - 87*v/5 + 4*(c/90-v/30) +
    w*(7*c/360-v/10) + g*(-13*c/90-2*v/5))/2

theorem minimal (d c v : ℝ) :
    heat d c v 45 12 = d/2 - 37*c/48 + 161*v/12 := by unfold heat; ring
theorem extended (d c v : ℝ) :
    heat d c v 48 13 = d/2 - 131*c/180 + 413*v/30 := by unfold heat; ring
theorem table (v : ℝ) :
    heat 10 2 1 45 12 = 135/8 ∧ heat 6 4 (2/3) 45 12 = 319/36 ∧
    heat 10 2 1 48 13 = 779/45 ∧ heat 6 4 (2/3) 48 13 = 139/15 ∧
    heat 8 3 (3/4) 48 13 = 1457/120 ∧
    heat 4 4 v 48 13 = -41/45 + 413*v/30 := by
  unfold heat
  constructor <;> norm_num
  ring

-- Integer c denotes twice the fermion flux. The numerator is eight times
-- the Dirac index. k = (c-3)/2 is the Dolbeault twist.
def idx8 (c : ℤ) := c^2-1
theorem line (k : ℤ) : idx8 (2*k+3) = 8*((k+1)*(k+2)/2) := by
  have h : Even ((k+1)*(k+2)) := by
    rcases Int.even_or_odd (k+1) with e | ⟨s,hs⟩
    · exact e.mul_right _
    · exact Even.mul_left (show Even (k+2) from ⟨s+1,by omega⟩) _
  obtain ⟨j,hj⟩ := h
  unfold idx8
  have h' : (k+1)*(k+2)/2 = j := by omega
  rw [h']
  linear_combination 4*hj

def gen8 (a b c d e : ℤ) : ℤ :=
  let t := a+b+c+d+e
  let one := fun i : ℤ => idx8 (2*i-t)
  let pair := fun i j : ℤ => idx8 (t-2*i-2*j)
  idx8 t + one a + one b + one c + one d + one e +
  pair a b + pair a c + pair a d + pair a e + pair b c +
  pair b d + pair b e + pair c d + pair c e + pair d e

theorem generation (a b c d e : ℤ) :
    gen8 a b c d e = 16*(a^2+b^2+c^2+d^2+e^2-1) := by
  unfold gen8 idx8; ring

theorem twelve : 3*gen8 1 1 1 0 0 = 8*12 ∧ 3*gen8 (-1) (-1) (-1) 0 0 = 8*12 := by
  decide

theorem pureTower (n : ℤ) :
    3*gen8 n n n 0 0 = 8*(18*n^2-6) := by rw [generation]; ring

def axis (a b c d e : ℤ) : Prop :=
  (a.natAbs = 1 ∧ b = 0 ∧ c = 0 ∧ d = 0 ∧ e = 0) ∨
  (b.natAbs = 1 ∧ a = 0 ∧ c = 0 ∧ d = 0 ∧ e = 0) ∨
  (c.natAbs = 1 ∧ a = 0 ∧ b = 0 ∧ d = 0 ∧ e = 0) ∨
  (d.natAbs = 1 ∧ a = 0 ∧ b = 0 ∧ c = 0 ∧ e = 0) ∨
  (e.natAbs = 1 ∧ a = 0 ∧ b = 0 ∧ c = 0 ∧ d = 0)

theorem axes (a b c d e : ℤ) : gen8 a b c d e = 0 ↔ axis a b c d e := by
  rw [generation]
  have sq (x : ℤ) : (x = 0 ∧ x^2 = 0) ∨ (x.natAbs = 1 ∧ x^2 = 1) ∨ 1 < x^2 := by
    by_cases h : x < -1 ∨ 1 < x
    · right; right
      rcases h with l | l <;> nlinarith
    · have h' : -1 ≤ x := by omega
      have h'' : x ≤ 1 := by omega
      interval_cases x <;> decide
  constructor
  · intro h
    have link (x : ℤ) (hx : x^2 ≤ 1) :
        (x = 0 ∧ x^2 = 0) ∨ (x.natAbs = 1 ∧ x^2 = 1) :=
      (sq x).imp_right (fun k => k.resolve_right (by omega))
    have ha := sq_nonneg a
    have hb := sq_nonneg b
    have hc := sq_nonneg c
    have hd := sq_nonneg d
    have he := sq_nonneg e
    unfold axis
    have h1 := link a (by omega)
    have h2 := link b (by omega)
    have h3 := link c (by omega)
    have h4 := link d (by omega)
    have h5 := link e (by omega)
    have z (x : ℤ) (hh : x^2 = 0) : x = 0 := by nlinarith
    rcases h1 with ⟨a0,_⟩ | ⟨a1,aa⟩
    · rcases h2 with ⟨b0,_⟩ | ⟨b1,bb⟩
      · rcases h3 with ⟨c0,_⟩ | ⟨c1,cc⟩
        · rcases h4 with ⟨d0,_⟩ | ⟨d1,dd⟩
          · rcases h5 with ⟨e0,_⟩ | ⟨e1,ee⟩
            · linarith
            · exact Or.inr (Or.inr (Or.inr (Or.inr ⟨e1,a0,b0,c0,d0⟩)))
          · exact Or.inr (Or.inr (Or.inr (Or.inl ⟨d1,a0,b0,c0,z e (by linarith)⟩)))
        · exact Or.inr (Or.inr (Or.inl ⟨c1,a0,b0,z d (by linarith),z e (by linarith)⟩))
      · exact Or.inr (Or.inl ⟨b1,a0,z c (by linarith),z d (by linarith),z e (by linarith)⟩)
    · exact Or.inl ⟨a1,z b (by linarith),z c (by linarith),z d (by linarith),z e (by linarith)⟩
  · have unit (x : ℤ) (h : x.natAbs = 1) : x^2 = 1 := by
      have hx : x = 1 ∨ x = -1 := by omega
      rcases hx with rfl | rfl <;> decide
    rintro (⟨h,rfl,rfl,rfl,rfl⟩ | ⟨h,rfl,rfl,rfl,rfl⟩ | ⟨h,rfl,rfl,rfl,rfl⟩ |
      ⟨h,rfl,rfl,rfl,rfl⟩ | ⟨h,rfl,rfl,rfl,rfl⟩) <;> simp [unit _ h]

theorem normLower (a b c d e : ℤ) :
    |a+b+c+d+e| ≤ a^2+b^2+c^2+d^2+e^2 := by
  have hs (x : ℤ) : -x^2 ≤ x ∧ x ≤ x^2 := by
    rcases le_or_gt x (-1) with h | h
    · constructor <;> nlinarith
    by_cases hx : x = 0
    · subst x; decide
    have hp : 1 ≤ x := by omega
    constructor <;> nlinarith
  have := hs a
  have := hs b
  have := hs c
  have := hs d
  have := hs e
  rw [abs_le]
  omega

theorem noThird (a b c d e n : ℤ) (h : a+b+c+d+e = 3*n) (hn : Odd n) :
    8*4 ≤ gen8 a b c d e := by
  obtain ⟨k,hk⟩ := hn
  have hs := normLower a b c d e
  rw [generation]
  have hab : 3 ≤ |a+b+c+d+e| := by rw [le_abs]; omega
  omega

theorem colourAxis (y x2 k : ℤ) (hy : y = 0) (hx : x2 = 1 ∨ x2 = -1)
    (hk : 2*k = x2-3) : y = 0 ∧ k % 3 ≠ 0 := by omega

theorem pageParity (p q : ℤ) (hp : Odd p) (hq : Odd q) :
    p^4-6*p^2*q^2-16*p*q^3+9*q^4 ≠ 0 := by
  intro h
  have hm : ((p^4-6*p^2*q^2-16*p*q^3+9*q^4 : ℤ) : ZMod 16) = 0 := by rw [h]; simp
  obtain ⟨j,rfl⟩ := hp
  obtain ⟨k,rfl⟩ := hq
  push_cast at hm
  generalize (j : ZMod 16) = a at hm
  generalize (k : ZMod 16) = b at hm
  revert a b
  decide

def num (u : ℝ) : ℝ := 3*(1+4*u-u^2)*(u^4+4*u^3-6*u^2+12*u-3)
def den (u : ℝ) : ℝ := (3-u^2)^2*(1-u^2)
theorem charge (u : ℝ) (hu : 0 < u) (hv : u < 1) :
    let l := 3*(1+4*u-u^2)/(8*u*(3-u^2))
    l^2*(u^4/3-2*u^2-1)+l*(u^2+1) =
      (1-u^2)*num u/(64*u^2*(3-u^2)^2) := by
  have hn : 0 < 3-u^2 := by nlinarith
  dsimp [num]; field_simp; ring

theorem minusRange (x : ℝ) (hx : 0 < x) :
    (∃ u : ℝ, 0 < u ∧ u < 1 ∧ x = -num u / den u) ↔ x < 1 := by
  constructor
  · rintro ⟨u,hu,hv,rfl⟩
    have h : 0 < 1-u^2 := by nlinarith
    have hd : 0 < 3-u^2 := by linarith
    have hp : 0 < den u := by unfold den; positivity
    apply (div_lt_iff₀ hp).mpr
    have h1 : 0 < 6*(1-u)+u^2*(5-u) := by
      have hh : 0 < 5-u := by linarith
      have hh' : 0 < 1-u := by linarith
      positivity
    have h2 : 0 < 4*u^2*(u+5)*(6*(1-u)+u^2*(5-u)) := by positivity
    unfold num den; linarith
  · intro hx1
    let f := fun u : ℝ => x*den u + num u
    have hf : Continuous f := by unfold f den num; fun_prop
    have h0 : f 0 < 0 := by norm_num [f,den,num]; linarith
    have h1 : 0 < f 1 := by norm_num [f,den,num]
    obtain ⟨u,⟨a,b⟩,c⟩ := intermediate_value_Icc (show (0:ℝ) ≤ 1 by norm_num)
      hf.continuousOn (show (0:ℝ) ∈ Set.Icc (f 0) (f 1) from ⟨h0.le,h1.le⟩)
    have hu : 0 < u := a.lt_of_ne (by intro h; rw [← h] at c; linarith)
    have hv : u < 1 := b.lt_of_ne (by intro h; rw [h] at c; linarith)
    have hh : 0 < 1-u^2 := by nlinarith
    have hd : 0 < 3-u^2 := by linarith
    have hp : 0 < den u := by unfold den; positivity
    refine ⟨u,hu,hv,(eq_div_iff hp.ne').mpr ?_⟩
    change x * den u + num u = 0 at c
    linarith

-- z = u/(1-u) maps the bolt interval onto the positive ray.
def A (z : ℝ) := 3*(4*z^2+6*z+1)*(8*z^4+16*z^3+12*z^2-3)
def B (z : ℝ) := (2*z+1)*(2*z^2+6*z+3)^2
def U (z : ℝ) := A z*(2*z^2+2*z+1)^2
def V (z : ℝ) := 4*z^2*(1+z)^2*B z
theorem minusMono (z w : ℝ) (hz : 0 < z) (hw : 0 < w) :
    -A (z+w)/B (z+w) < -A z/B z := by
  apply (div_lt_div_iff₀ (by unfold B; positivity) (by unfold B; positivity)).mpr
  rw [← sub_pos]
  unfold A B
  ring_nf
  positivity
theorem plusMono (z w : ℝ) (hz : 0 < z) (hw : 0 < w) :
    U z/V z < U (z+w)/V (z+w) := by
  apply (div_lt_div_iff₀ (by unfold V B; positivity) (by unfold V B; positivity)).mpr
  rw [← sub_pos]
  unfold U V A B
  ring_nf
  positivity

theorem crossing (u : ℝ) (hu : 0 < u) (hv : u < 1)
    (h : 1+4*u-u^2 = 2*u*(3-u^2)) :
    u = 1/2 ∧ num u*(1+u^2)^2/(4*u^2*den u) = 75/16 := by
  have t : (1-2*u)*(1-u^2) = 0 := by linear_combination h
  have hn : 0 < 1-u^2 := by nlinarith
  have := (mul_eq_zero.mp t).resolve_right hn.ne'
  have hu' : u = 1/2 := by linarith
  rw [hu']; norm_num [num,den]

theorem threshold (L g a m : ℝ) (hl : 0 < L) (ha : 0 < a) (hm : m ≠ 0) :
    let eig := -2*L*(1-g*m^2/a)
    (eig < 0 ↔ g < a/m^2) ∧ (eig = 0 ↔ g = a/m^2) ∧ (0 < eig ↔ a/m^2 < g) := by
  have hp := sq_pos_of_ne_zero hm
  dsimp
  rw [lt_div_iff₀ hp, eq_div_iff hp.ne', div_lt_iff₀ hp]
  rw [show -2*L*(1-g*m^2/a) = (2*L/a)*(g*m^2-a) by field_simp; ring]
  have ht : 0 < 2*L/a := by positivity
  rw [mul_neg_iff, mul_eq_zero, mul_pos_iff,
    sub_neg, sub_eq_zero, sub_pos]
  simp only [ht,ht.ne',not_lt.mpr ht.le, false_and, true_and, false_or, or_false, and_self]

theorem productDiscriminant (x a b : ℝ) :
    (1-x*b)^2-4*(x/4*(a-b))*(1-x*b) = (1-x*a)*(1-x*b) := by ring
theorem sphereOrder (k n : ℕ) (h : k*n = 2) : k = 1 ∨ k = 2 :=
  (Nat.dvd_prime Nat.prime_two).mp ⟨n,h.symm⟩

theorem plusRange (x : ℝ) :
    ∃ u : ℝ, 0 < u ∧ u < 1 ∧ x = num u*(1+u^2)^2/(4*u^2*den u) := by
  let f := fun u : ℝ => num u*(1+u^2)^2-x*(4*u^2*den u)
  have hf : Continuous f := by unfold f den num; fun_prop
  have h0 : f 0 < 0 := by norm_num [f,den,num]
  have h1 : 0 < f 1 := by norm_num [f,den,num]
  obtain ⟨u,⟨a,b⟩,c⟩ := intermediate_value_Icc (show (0:ℝ) ≤ 1 by norm_num)
    hf.continuousOn (show (0:ℝ) ∈ Set.Icc (f 0) (f 1) from ⟨h0.le,h1.le⟩)
  have hu : 0 < u := a.lt_of_ne (by intro h; rw [← h] at c; linarith)
  have hv : u < 1 := b.lt_of_ne (by intro h; rw [h] at c; linarith)
  have hh : 0 < 1-u^2 := by nlinarith
  have hd : 0 < 3-u^2 := by linarith
  have hp : 0 < 4*u^2*den u := by unfold den; positivity
  exact ⟨u,hu,hv,(eq_div_iff hp.ne').mpr (sub_eq_zero.mp c).symm⟩

theorem transformed (z : ℝ) (hz : 0 < z) :
    let u := z/(1+z);
    -num u / den u = -A z/B z ∧
    num u*(1+u^2)^2/(4*u^2*den u) = U z/V z := by
  have hv : z/(1+z) < 1 := by apply (div_lt_iff₀ (by positivity)).mpr; linarith
  have hu : 0 < z/(1+z) := by positivity
  have h1 : 0 < 1-(z/(1+z))^2 := by nlinarith
  have h2 : 0 < 3-(z/(1+z))^2 := by linarith
  dsimp [num,den,U,V,A,B]
  constructor <;> apply (div_eq_div_iff (by positivity) (by positivity)).mpr <;> field_simp <;> ring

theorem unitClosure (y k : ℤ)
    (h : (y = 0 ∧ k = -1) ∨ (y = 0 ∧ k = -2) ∨
         (y = -1 ∧ k = -1) ∨ (y = 1 ∧ k = -2)) :
    k % 3 ≠ 0 ∧ (y = 0 ∨ (k-y)%3 = 0) := by omega

theorem maxwellShift (G L a m : ℝ) (ha : 0 < a) :
    -2*L + 64*G/(4*a)*(m*L/2)^2/2 = -2*L*(1-G*L*m^2/a) := by
  field_simp; ring

end Saddle
#print axioms Saddle.noParity
#print axioms Saddle.allQuotients
#print axioms Saddle.neutralLH
#print axioms Saddle.excluded
#print axioms Saddle.productEven
#print axioms Saddle.leading
#print axioms Saddle.minimal
#print axioms Saddle.extended
#print axioms Saddle.table
#print axioms Saddle.line
#print axioms Saddle.generation
#print axioms Saddle.twelve
#print axioms Saddle.pureTower
#print axioms Saddle.axes
#print axioms Saddle.normLower
#print axioms Saddle.noThird
#print axioms Saddle.colourAxis
#print axioms Saddle.pageParity
#print axioms Saddle.charge
#print axioms Saddle.minusRange
#print axioms Saddle.minusMono
#print axioms Saddle.plusMono
#print axioms Saddle.crossing
#print axioms Saddle.threshold
#print axioms Saddle.productDiscriminant
#print axioms Saddle.sphereOrder
#print axioms Saddle.plusRange
#print axioms Saddle.transformed
#print axioms Saddle.unitClosure
#print axioms Saddle.maxwellShift
