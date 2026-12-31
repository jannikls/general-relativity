import Union
open Set
namespace Polar
noncomputable section
abbrev Field := Bridge.Field
def top : ℝ := 12/37
def pole (θ : ℝ) : Prop := θ = 0 ∨ θ = Real.pi
def scale (a : ℝ) : ℝ := a^3*(1+a^2)^((3:ℝ)/2)
def mix (G P W : Field) (n a θ : ℝ) := G a θ + P a θ + n*W a θ

theorem north : pole 0 := Or.inl rfl
theorem south : pole Real.pi := Or.inr rfl
theorem separate : (0:ℝ) ≠ Real.pi := Real.pi_pos.ne
theorem flip {θ : ℝ} (p : pole θ) : pole (Real.pi-θ) := by
  rcases p with rfl|rfl <;> simp [pole]
theorem admissible {θ : ℝ} (p : pole θ) : θ ∈ Icc 0 Real.pi := by
  rcases p with rfl|rfl <;> simp [Real.pi_pos.le]
theorem cos2 {θ : ℝ} (p : pole θ) : Real.cos θ ^ 2 = 1 := by
  rcases p with rfl|rfl <;> simp
theorem weight {θ : ℝ} (p : pole θ) (a : ℝ) :
    a^3*(Real.cos θ ^ 2+a^2)^((3:ℝ)/2) = scale a := by rw [cos2 p]; rfl
theorem reflectValue {G : Field} (s : RealSum.Symmetric G) (a : ℝ) :
    G a Real.pi = G a 0 := by simpa using s a 0
theorem northValue {G : Field} (s : RealSum.Symmetric G)
    {θ : ℝ} (p : pole θ) (a : ℝ) : G a θ = G a 0 := by
  rcases p with rfl|rfl
  · rfl
  · exact reflectValue s a
theorem reflectMix {G P W : Field} (g : RealSum.Symmetric G) (u : RealSum.Symmetric P)
    (w : RealSum.Symmetric W) {θ : ℝ} (p : pole θ) (a n : ℝ) :
    mix G P W n a θ = mix G P W n a 0 := by
  unfold mix
  rw [northValue g p,northValue u p,northValue w p]
theorem scale_pos {a : ℝ} (h : 0 < a) : 0 < scale a := by unfold scale; positivity
theorem scale_cube {a : ℝ} (h : 0 ≤ a) : a^3 ≤ scale a := by
  exact le_mul_of_one_le_right (by positivity)
    (Real.one_le_rpow (by nlinarith) (by norm_num))
theorem scale_mono {a b : ℝ} (h : 0 ≤ a) (k : a ≤ b) : scale a ≤ scale b := by
  exact mul_le_mul (pow_le_pow_left₀ h k 3)
    (Real.rpow_le_rpow (by positivity) (by nlinarith) (by norm_num)) (by positivity)
    (pow_nonneg (h.trans k) _)
theorem scale_cap {a : ℝ} (lo : 0 ≤ a) (hi : a ≤ top) : scale a ≤ 1 := by
  apply le_trans (scale_mono lo hi)
  unfold scale top
  have t := Real.rpow_le_rpow_of_exponent_le (show (1:ℝ) ≤ 1+(12/37:ℝ)^2 by norm_num)
    (show (3:ℝ)/2 ≤ (2:ℕ) by norm_num)
  rw [Real.rpow_natCast] at t
  nlinarith
theorem unscale {x a : ℝ} (h : 0 < a) (p : 0 < scale a * x) : 0 < x :=
  pos_of_mul_pos_right p (scale_pos h).le
theorem removeScale {x a f : ℝ} (h : 0 < a) (k : a ≤ top)
    (p : 0 < f) (q : f ≤ scale a*x) : f ≤ x := by
  have hx := unscale h (p.trans_le q)
  exact q.trans (mul_le_of_le_one_left hx.le (scale_cap h.le k))
theorem top_pos : 0 < top := by norm_num [top]
theorem top_lt : top < 1 := by norm_num [top]
theorem overlap : Repair.start < top := by norm_num [Repair.start,top]
theorem firstOverlap : Repair.start ∈ Ioc 0 top := ⟨Repair.positive,overlap.le⟩
theorem lastOverlap : top ∈ Ico Repair.start 1 := ⟨overlap.le,top_lt⟩
theorem seamCell : (59:ℝ)/200 < Repair.start ∧ Repair.start < 60/200 := by
  norm_num [Repair.start]
theorem domain : Ioc 0 top ∪ Ico Repair.start 1 = Ioo 0 1 := by
  ext x
  simp only [mem_union,mem_Ioc,mem_Ico,mem_Ioo]
  constructor
  · rintro (⟨u,v⟩|⟨u,v⟩) <;> constructor <;> linarith [Repair.positive,top_lt]
  · rintro ⟨u,v⟩
    rcases le_total x top with h|h
    · exact Or.inl ⟨u,h⟩
    · exact Or.inr ⟨overlap.le.trans h,v⟩
theorem intersection : Ioc 0 top ∩ Ico Repair.start 1 = Icc Repair.start top := by
  ext x
  exact ⟨fun h => ⟨h.2.1,h.1.2⟩,fun h =>
    ⟨⟨Repair.positive.trans_le h.1,h.2⟩,⟨h.1,h.2.trans_lt top_lt⟩⟩⟩
theorem overlapWidth : top - Repair.start = 579/20609 := by norm_num [top,Repair.start]
theorem fullLength : top + (1-Repair.start) - (top-Repair.start) = 1 := by ring
theorem noEndpoints : (0:ℝ) ∉ Ioc 0 top ∪ Ico Repair.start 1 ∧
    (1:ℝ) ∉ Ioc 0 top ∪ Ico Repair.start 1 := by rw [domain]; simp

theorem weightedTerm {x k n b : ℝ} (h : -b ≤ x) (hb : 0 ≤ b)
    (hl : 0 ≤ n) (hu : n ≤ k) : -k*b ≤ n*x := by
  nlinarith [mul_le_mul_of_nonneg_left h hl,mul_le_mul_of_nonneg_right hu hb]
theorem reduceFive {g p w u v b n : ℝ}
    (a : u ≤ g) (d : -v ≤ p) (e : -b ≤ w) (hb : 0 ≤ b)
    (hl : 0 ≤ n) (hu : n ≤ 5) : u-v-5*b ≤ g+p+n*w := by
  linarith [weightedTerm e hb hl hu]
theorem affine {x y w n : ℝ} (l : x ≤ y) (r : x ≤ y+5*w)
    (a : 0 ≤ n) (b : n ≤ 5) : x ≤ y+n*w := by
  rcases le_total 0 w with h|h <;> nlinarith
theorem threshold {g p w : ℝ} (h : 0 < g+p+5*w) (n : ℝ) (hw : w ≤ 0)
    (hn : n ≤ 5) : 0 < g+p+n*w := by nlinarith
theorem fixedDebit {g p w n b : ℝ} (x : b ≤ g+p+3*w) (h : 0 ≤ w)
    (k : 3 ≤ n) : b ≤ g+p+n*w := by nlinarith
theorem increment {g p w n : ℝ} : (g+p+(n+1)*w)-(g+p+n*w) = w := by ring
end
end Polar
