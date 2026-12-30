import Mathlib
namespace YM
open Real
theorem trace_sqrt (s1 s2 : ℝ) (h1 : 0 ≤ s1) (h2 : 0 ≤ s2) : √(s1+s2) ≤ √s1 + √s2 := by
  rw [Real.sqrt_le_left (by positivity)]
  nlinarith [Real.sq_sqrt h1, Real.sq_sqrt h2, mul_nonneg (Real.sqrt_nonneg s1) (Real.sqrt_nonneg s2)]

theorem radial_split (x y : ℝ) : (x+y)/√2 ≤ √(x^2+y^2) := by
  rw [div_le_iff₀ (by positivity), ← Real.sqrt_mul (by positivity)]
  apply Real.le_sqrt_of_sq_le; nlinarith [sq_nonneg (x-y)]

theorem trace_bound (N : ℕ) (T s1 s2 : ℝ) (h1 : 0 ≤ s1) (h2 : 0 ≤ s2) (h : s1 + s2 = T) :
    ((N:ℝ) - 1) * √T ≤ ((N:ℝ) - 2) * √T + √s1 + √s2 := by
  have := trace_sqrt s1 s2 h1 h2; rw [h] at this; nlinarith

theorem psdRank {ι : Type} [Fintype ι] (x v : ι → ℝ) :
    0 ≤ (∑ i, x i ^ 2) * (∑ i, v i ^ 2) - (∑ i, x i * v i)^2 := by
  exact sub_nonneg.mpr (Finset.sum_mul_sq_le_sq_mul_sq Finset.univ x v)

theorem oscillator {ι : Type} [Fintype ι] (a norm : ℝ) (b kinetic potential cross : ι → ℝ)
    (ibp : ∀ i, 2 * cross i = -norm)
    (squares : ∀ i, 0 ≤ a^2 * kinetic i + b i^2 * potential i + 2*a*b i*cross i) :
    a * (∑ i, b i) * norm ≤ ∑ i, (a^2 * kinetic i + b i^2 * potential i) := by
  rw [Finset.mul_sum, Finset.sum_mul]
  apply Finset.sum_le_sum
  intro i _
  have := congrArg (fun z => a * b i * z) (ibp i)
  linarith [squares i]

theorem wickGain (z : ℝ) (hz : 0 ≤ z) :
    (33/500) * (4+1/6+2*z+33/500) < 9/32*(1+z) := by linarith

theorem partnerForm (f g e b : ℝ) (hf : 0 < f)
    (coercive : b*g ≤ f) (cs : f^2 ≤ g*e) (he : 0 ≤ e) : b*f ≤ e := by
  by_cases hb : b ≤ 0
  · exact (mul_nonpos_of_nonpos_of_nonneg hb hf.le).trans he
  apply le_of_mul_le_mul_left _ hf
  nlinarith [mul_le_mul_of_nonneg_left cs (lt_of_not_ge hb).le,
    mul_le_mul_of_nonneg_right coercive he]

theorem splitOptimal (θ : ℝ) : θ*(1-θ) ≤ 1/4 := by
  nlinarith [sq_nonneg (θ-1/2)]

theorem gammaStep (a : ℝ) (ha : 6 ≤ a) :
    a^2*(a+19/25) ≤ (a+1/2)^2*(a-6/25) := by
  linarith

theorem ladder (a h k : ℝ) (ha : 2 ≤ a) (hk : h^2 ≤ k) :
    0 ≤ 4*k/a - 8*h^2/a^2 := by
  have hp : 0 < a := by linarith
  field_simp
  nlinarith [mul_nonneg (sub_nonneg.mpr ha) ((sq_nonneg _).trans hk)]

theorem schur (δ v r b w : ℝ) (hd : 0 < δ)
    (hr : r^2 < δ*v) (hc : -(r*b) ≤ w) :
    0 < v+2*w+δ*b^2 := by
  apply pos_of_mul_pos_right _ hd.le
  nlinarith [sq_nonneg (δ*b-r),mul_le_mul_of_nonneg_left hc hd.le]

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

theorem liftSpace (Q V : Submodule ℝ E) (q : E → ℝ) (r : E → E) (δ : ℝ)
    (hd : 0 < δ) (floorQ : ∀ u ∈ Q, δ*‖u‖^2 ≤ q u)
    (cross : ∀ u ∈ Q, ∀ v ∈ V, q (u+v) = q u + q v + 2*inner ℝ (r v) u)
    (neg : ∀ v ∈ V, v ≠ 0 → ‖r v‖^2 < δ*q v) :
    (∀ x ∈ Q ⊔ V, x ≠ 0 → 0 < q x) ∧ Disjoint Q V := by
  have strict : ∀ u ∈ Q, ∀ v ∈ V, v ≠ 0 → 0 < q (u+v) := by
    intro u hu v hv hn
    have hc : -(‖r v‖*‖u‖) ≤ inner ℝ (r v) u :=
      (abs_le.mp (abs_real_inner_le_norm (r v) u)).1
    rw [cross u hu v hv]
    linarith [schur _ _ _ _ _ hd (neg v hv hn) hc, floorQ u hu]
  constructor
  · intro x hx hn
    obtain ⟨u,hu,v,hv,rfl⟩ := Submodule.mem_sup.mp hx
    by_cases h : v = 0
    · subst v
      simp only [add_zero] at hn ⊢
      have hh : 0 < ‖u‖ := norm_pos_iff.mpr hn
      exact lt_of_lt_of_le (by positivity) (floorQ u hu)
    exact strict u hu v hv h
  · rw [Submodule.disjoint_def]
    intro x hq hv
    by_contra hn
    have h := strict (-x) (Q.neg_mem hq) x hv hn
    rw [neg_add_cancel] at h
    have h0 := cross 0 Q.zero_mem 0 V.zero_mem
    simp only [add_zero,inner_zero_right,mul_zero] at h0
    linarith

end YM

set_option maxHeartbeats 3000000
noncomputable section
namespace YM

def level (z y j : ℝ) :=
  3/8*((y-1)/z) + (2*j+1)*(Real.sqrt 3/4 / Real.sqrt y)
     - (11/400 + 5/12*j*(j+1))*(z/y^2)

def evenFloor (g r t a p b A R C : ℝ) :=
  min (min (2*g+t) (g+2*r) + 5*(g-A)+(r-R))
    (min (min (2*g+p) (g+a+r) + 2*(g-A)+(a-C))
      (min (2*g+b) (g+2*a))) - 9/8

theorem cubeLower (z y c a b : ℝ) (hz : 0 < z) (_hu : z ≤ 1/60)
    (hy : 0 < y) (e : y^3 = 1+a*z+b*z^2) (hp : 0 ≤ 1+c*z)
    (h : 3*c + (3*c^2-b)*z + c^3*z^2 ≤ a) :
    c ≤ (y-1)/z := by
  have hh : 1+c*z ≤ y := by
    apply (pow_le_pow_iff_left₀ hp hy.le (by decide : (3:ℕ) ≠ 0)).mp
    linarith only [mul_le_mul_of_nonneg_right h hz.le, e]
  rw [le_div_iff₀ hz]
  linarith

theorem inverse (y c : ℝ) (hy : 0 < y) (hc : 0 ≤ c) (h : c^2*y ≤ 1) :
    433/1000*c ≤ Real.sqrt 3/4 / Real.sqrt y := by
  have hs : (433:ℝ)/1000 ≤ Real.sqrt 3/4 := by
    nlinarith [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 3), Real.sqrt_nonneg 3]
  have hi : c ≤ 1/Real.sqrt y := by
    rw [le_div_iff₀ (by positivity)]
    apply (pow_le_pow_iff_left₀ (by positivity) (by positivity) (by decide : (2:ℕ) ≠ 0)).mp
    rw [mul_pow,Real.sq_sqrt hy.le,one_pow]
    exact h
  convert mul_le_mul hs hi hc (by positivity) using 1
  ring

theorem penalty (z y : ℝ) (hz : 0 < z) (hu : z ≤ 1/60) (hy : 988/1000 ≤ y) :
    z/y^2 ≤ 171/10000 := by
  rw [div_le_iff₀ (by nlinarith : 0 < y^2)]
  nlinarith


theorem sharpRadial (z y : ℝ) (hz : 0 < z) (hu : z ≤ 1/60)
    (hy : 0 < y) (ey : y^3 = 1-2*z) :
    182/1000 ≤ level z y 0 ∧ 1038/1000 ≤ level z y 1 ∧ 1880/1000 ≤ level z y 2 := by
  let c := -2/3 - 46/100*z
  have hc : -675/1000 ≤ c := by unfold c; linarith
  have hn : c ≤ 0 := by unfold c; linarith
  have h2 : c^2 ≤ (675/1000:ℝ)^2 := by nlinarith
  have h3 : c^3*z^2 ≤ 0 := by
    exact mul_nonpos_of_nonpos_of_nonneg (by nlinarith [mul_nonpos_of_nonneg_of_nonpos (sq_nonneg c) hn]) (sq_nonneg z)
  have ly := cubeLower z y c (-2) 0 hz hu hy (by linarith)
    (by nlinarith) (by linarith [mul_le_mul_of_nonneg_right h2 hz.le,show c = -2/3-46/100*z by rfl])
  have hy' : 988/1000 ≤ y := by nlinarith [(le_div_iff₀ hz).mp ly]
  have uy : y ≤ 1-2/3*z := by
    apply (pow_le_pow_iff_left₀ hy.le (by linarith) (by decide : (3:ℕ) ≠ 0)).mp
    linarith [mul_le_mul_of_nonneg_right hu (sq_nonneg z),sq_nonneg z]
  have iy := inverse y (1+z/3) hy (by positivity) (by
    linarith [mul_le_mul_of_nonneg_left uy (sq_nonneg (1+z/3)),sq_nonneg z,show 0 ≤ z^3 by positivity])
  have py : z/y^2 ≤ 1025/1000*z := by
    rw [div_le_iff₀ (by positivity)]
    have h : 1 ≤ 1025/1000*y^2 := by nlinarith
    linarith [mul_le_mul_of_nonneg_left h hz.le]
  unfold c at ly
  unfold level
  constructor
  · linarith only [ly,iy,py,hz,hu]
  constructor <;> linarith only [ly,iy,py,hz,hu]

theorem evenTail (z y v b : ℝ) (hz : 0 < z) (hu : z ≤ 1/60)
    (hy : 0 < y) (hv : 0 < v) (hb : 0 < b)
    (ey : y^3 = 1-2*z) (ev : v^3 = 1+6*z+8*z^2) (eb : b^3 = 1+14*z+48*z^2) :
    1034/1000 + 15/1000 ≤ evenFloor (level z y 0) (level z y 1) (level z y 2)
      (level z v 0) (level z v 1) (level z b 0) (19/100) (1065/1000) (119/100) := by
  have zz : z^2 ≤ 1/3600 := by nlinarith
  have lv := cubeLower z v (195/100) 6 8 hz hu hv ev (by positivity) (by linarith)
  have lb := cubeLower z b (44/10) 14 48 hz hu hb eb (by positivity) (by linarith)
  have uv : v ≤ 104/100 := by
    apply (pow_le_pow_iff_left₀ hv.le (by norm_num) (by decide : (3:ℕ) ≠ 0)).mp
    linarith
  have ub : b ≤ 11/10 := by
    apply (pow_le_pow_iff_left₀ hb.le (by norm_num) (by decide : (3:ℕ) ≠ 0)).mp
    linarith
  have iv := inverse v (98/100) hv (by norm_num) (by linarith)
  have ib := inverse b (95/100) hb (by norm_num) (by linarith)
  have pv := penalty z v hz hu (by linarith [(le_div_iff₀ hz).mp lv])
  have pb := penalty z b hz hu (by linarith [(le_div_iff₀ hz).mp lb])
  obtain ⟨g,r,t⟩ := sharpRadial z y hz hu hy ey
  have a : 115/100 ≤ level z v 0 := by unfold level; linarith only [lv,iv,pv]
  have p : 198/100 ≤ level z v 1 := by unfold level; linarith only [lv,iv,pv]
  have u : 205/100 ≤ level z b 0 := by unfold level; linarith only [lb,ib,pb]
  have m : (2244:ℝ)/1000 ≤ min (2*level z y 0+level z y 2) (level z y 0+2*level z y 1) :=
    le_min (by linarith only [g,t]) (by linarith only [g,r])
  have l : (233:ℝ)/100 ≤ min (2*level z y 0+level z v 1) (level z y 0+level z v 0+level z y 1) :=
    le_min (by linarith only [g,p]) (by linarith only [g,a,r])
  unfold evenFloor
  rw [le_sub_iff_add_le]
  exact le_min (by linarith only [g,r,m]) (le_min (by linarith only [g,a,l])
    (le_min (by linarith only [g,u]) (by linarith only [g,a])))


def scalarTest (z : ℝ) :=
  9210823654922 - 250746984118311*z - 1083140587828980*z^2 - 3541513393893375*z^3
  - 15708486905437500*z^4 + 4576753125000000*z^5
def tensorTest (z : ℝ) :=
  6189894234552 - 101328993858301*z - 614262851903930*z^2 - 2126485583197745*z^3
  - 9312154845831596*z^4 + 15232230208104000*z^5 - 6528321450000000*z^6

theorem margins (z : ℝ) (hz : 0 < z) (hu : z ≤ 1/60) :
    0 < scalarTest z ∧ 0 < tensorTest z := by
  have a : z^2 ≤ 1/3600 := by nlinarith
  have b : z^3 ≤ 1/216000 := by nlinarith [mul_le_mul_of_nonneg_right a hz.le]
  have c : z^4 ≤ 1/12960000 := by nlinarith [mul_le_mul_of_nonneg_right a (sq_nonneg z)]
  have d : z^6 ≤ 1/46656000000 := by nlinarith [mul_le_mul_of_nonneg_right b (show 0 ≤ z^3 by positivity)]
  unfold scalarTest tensorTest
  constructor <;> linarith [show 0 ≤ z^5 by positivity]

def residualGain (x u v a b c d e : ℝ) :=
  let r := 1-u*x
  let t := v*x-u
  let energy := x + (t-u*r+v*x)*a + (v-u*t+v*r)*b + (v*t-u*v)*c + v^2*d
  15/1000*energy - (r^2*a + 2*r*t*b + (t^2+2*r*v)*c + 2*t*v*d + v^2*e - (t*a+v*b)^2)

def scalarGain (z : ℝ) := residualGain (5/2-1034/1000) (121/500) (3/200)
  ((17+129*z)/32) ((155+1275*z+1044*z^2)/64)
  ((12639+159966*z+389907*z^2+79380*z^3)/1024)
  (72155/1024+702265*z/512+5954223*z^2/1024+1693101*z^3/256-70245*z^4/256)
  (15234323/32768+439840089*z/32768+2858767941*z^2/32768+6559849323*z^3/32768
    +1053254475*z^4/8192-20341125*z^5/512)

def tensorGain (z : ℝ) := residualGain (2-z/2-1034/1000) (29/100) (21/1000)
  ((9+81*z-40*z^2)/32) ((75+675*z+232*z^2-292*z^3)/64)
  ((5487+65870*z+139651*z^2-84700*z^3-768*z^4)/1024)
  (27795/1024+243713*z/512+2023187*z^2/1024+267735*z^3/256-278395*z^4/128+21781*z^5/32)
  (5151051/32768+132379929*z/32768+867668629*z^2/32768+1653296075*z^3/32768
    -95315271*z^4/8192-53532545*z^5/1024+3789995*z^6/128)

theorem scalarExpansion (z : ℝ) : 512000000000000 * scalarGain z = scalarTest z := by
  unfold scalarGain residualGain scalarTest
  dsimp
  ring

theorem tensorExpansion (z : ℝ) : 512000000000000 * tensorGain z = tensorTest z := by
  unfold tensorGain residualGain tensorTest
  dsimp
  ring

theorem gains (z : ℝ) (hz : 0 < z) (hu : z ≤ 1/60) :
    0 < scalarGain z ∧ 0 < tensorGain z := by
  obtain ⟨s,t⟩ := margins z hz hu
  constructor <;> linarith [scalarExpansion z,tensorExpansion z]

-- Infima are over normalized core Rayleigh quotients.
theorem oddIdentity (A B : Set ℝ) (u v : ℝ) (ha : IsGLB A u) (hb : IsGLB B v)
    (frame : ∀ a ∈ A, ∃ b ∈ B, b ≤ a) (minor : B ⊆ A) : u = v := by
  apply le_antisymm
  · exact hb.2 (fun _ hx => ha.1 (minor hx))
  · apply ha.2
    intro x hx
    obtain ⟨b,hb',hle⟩ := frame x hx
    exact (hb.1 hb').trans hle

theorem oddTail (n ratio nextEnergy y : ℝ) (hn : 61 ≤ n) (hr : 1 ≤ ratio)
    (hy : 0 < y) (ey : y^3 = 1-2*(1/(n+1)))
    (base : 3*(3/8*(n+1) + level (1/(n+1)) y 0) ≤ nextEnergy) :
    9/8*n + 1034/1000 ≤ ratio * nextEnergy := by
  have hp : 0 < n+1 := by linarith
  have g := (sharpRadial (1/(n+1)) y (by positivity)
    ((div_le_iff₀ hp).mpr (by linarith)) hy ey).1
  have ne : 0 ≤ nextEnergy := by linarith
  linarith [mul_le_mul_of_nonneg_right hr ne]

variable {E R : Type} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    [AddCommGroup R] [Module ℝ R] [FiniteDimensional ℝ R]

-- Both the form and the map to the excluded coordinates are fixed inputs.
structure Certificate (E R : Type) [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    [AddCommGroup R] [Module ℝ R] where
  energy : E → ℝ
  proj : E →ₗ[ℝ] R
  V : Submodule ℝ E
  fin : FiniteDimensional ℝ V
  residual : E → E

def shifted (C : Certificate E R) (L : ℝ) (u : E) := C.energy u - L*‖u‖^2

def Valid (C : Certificate E R) (L δ : ℝ) (floorSign testSign : Prop) : Prop :=
  (floorSign → ∀ u ∈ LinearMap.ker C.proj, δ*‖u‖^2 ≤ shifted C L u) ∧
  (∀ u ∈ LinearMap.ker C.proj, ∀ v ∈ C.V, shifted C L (u+v) =
      shifted C L u + shifted C L v + 2*inner ℝ (C.residual v) u) ∧
  (testSign → ∀ v ∈ C.V, v ≠ 0 → ‖C.residual v‖^2 < δ*shifted C L v) ∧
  Module.finrank ℝ R ≤ Module.finrank ℝ C.V + 1

def HasPair (C : Certificate E R) (e : ℝ) : Prop :=
  ∃ P : (ℝ × ℝ) →ₗ[ℝ] E, Function.Injective P ∧ ∀ x, C.energy (P x) ≤ e * ‖P x‖^2

theorem liftedFloor (C : Certificate E R) (L δ e : ℝ) (a b : Prop)
    (valid : Valid C L δ a b) (hd : 0 < δ) (ha : a) (hb : b) (pair : HasPair C e) :
    L ≤ e := by
  obtain ⟨hq,hc,hn,dim⟩ := valid
  obtain ⟨strict,disj⟩ := liftSpace _ _ _ _ δ hd (hq ha) hc (hn hb)
  obtain ⟨P,hi,he⟩ := pair
  by_contra! h
  let f : (C.V × (ℝ × ℝ)) →ₗ[ℝ] R := C.proj.comp (C.V.subtype.coprod P)
  have inj : Function.Injective f := by
    apply (injective_iff_map_eq_zero f).mpr
    rintro ⟨v,x⟩ hv
    have hk : (v : E) + P x ∈ LinearMap.ker C.proj := LinearMap.mem_ker.mpr hv
    have hp : P x ∈ LinearMap.ker C.proj ⊔ C.V := by
      exact Submodule.mem_sup.mpr ⟨_,hk,-(v : E),C.V.neg_mem v.property,by abel⟩
    have hx : P x = 0 := by
      by_contra hh
      have hh' := strict _ hp hh
      unfold shifted at hh'
      nlinarith [he x,mul_le_mul_of_nonneg_right h.le (sq_nonneg ‖P x‖)]
    rw [hx,add_zero] at hk
    have h0 := (Submodule.disjoint_def.mp disj) _ hk v.property
    exact Prod.ext (Subtype.ext h0) (hi (hx.trans (map_zero P).symm))
  let _ := C.fin
  have hdim := LinearMap.finrank_le_finrank_of_injective inj
  rw [Module.finrank_prod,Module.finrank_prod,Module.finrank_self] at hdim
  omega

def shiftRow : List ℕ := [0, 0, 1000, 993, 1005, 1011, 1015, 1018, 1020, 1022, 1023, 1030, 1030, 1030, 1030, 1030, 1030, 1030, 1030, 1030, 1030, 1030, 1028, 1028, 1028, 1028, 1028, 1028, 1028, 1040, 1040, 1040, 1040, 1040, 1040, 1040, 1040, 1040, 1040, 1040, 1050, 1050, 1050, 1050, 1050, 1050, 1050, 1050, 1050, 1050, 1050, 1050, 1050, 1050, 1050, 1050, 1050, 1050, 1050, 1050, 1050]
def gainRow : List ℕ := [0, 0, 139, 107, 95, 89, 85, 82, 80, 78, 77, 70, 70, 70, 70, 70, 70, 70, 70, 70, 70, 70, 72, 72, 72, 72, 72, 72, 72, 72, 72, 72, 72, 72, 72, 72, 72, 72, 72, 72, 71, 71, 71, 71, 71, 71, 71, 71, 71, 71, 71, 71, 71, 71, 71, 71, 71, 71, 71, 71, 71]
def roomRow : List ℕ := [0, 0, 260, 64, 31, 95, 136, 65, 95, 100, 100, 100, 100, 100, 100, 100, 100, 100, 100, 100, 100, 100, 5, 5, 5, 5, 5, 5, 5, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20, 20]
def row (l : List ℕ) (n : ℕ) := l[n]?.getD 0

set_option maxRecDepth 8000 in
theorem finiteTable : ∀ i : Fin 61, 2 ≤ i.val →
    0 < row roomRow i.val ∧
    (if i.val = 2 then 1139 else 1100) ≤ row shiftRow i.val + row gainRow i.val := by
  decide +kernel


def FiniteInput (C : Certificate E R) (n : ℕ) (even odd up : ℝ) : Prop :=
  up ≤ 9/8*n - (row gainRow n : ℝ)/1000 ∧
  9/8*n + (row shiftRow n : ℝ)/1000 ≤ odd ∧ HasPair C even ∧
  Valid C (9/8*n + (row shiftRow n : ℝ)/1000) ((row roomRow n : ℝ)/1000) True True

theorem finiteGap (C : Certificate E R) (n : ℕ) (hn : 2 ≤ n) (hu : n < 61)
    (even odd up : ℝ) (data : FiniteInput C n even odd up) :
    (if n = 2 then (1139:ℝ)/1000 else 1100/1000) ≤ min even odd - up := by
  have ht := finiteTable ⟨n,hu⟩ hn
  change 0 < row roomRow n ∧ (if n = 2 then 1139 else 1100) ≤
    row shiftRow n + row gainRow n at ht
  have hd : 0 < (row roomRow n : ℝ) := by exact_mod_cast ht.1
  have h := le_min (liftedFloor C _ _ _ _ _ data.2.2.2 (by positivity) trivial trivial data.2.2.1) data.2.1
  have h' := ht.2
  split <;> rename_i eq
  · subst n; simp only [↓reduceIte] at h'
    have h2 : (1139:ℝ) ≤ (row shiftRow 2 : ℝ)+row gainRow 2 := by exact_mod_cast h'
    linarith [data.1]
  · simp only [eq, ↓reduceIte] at h'
    have h2 : (1100:ℝ) ≤ (row shiftRow n : ℝ)+row gainRow n := by exact_mod_cast h'
    linarith [data.1]

def TailInput (C : Certificate E R) (n : ℕ) (even odd up : ℝ) : Prop :=
  let z := 1/((n:ℝ)-1)
  ∃ y u v b ratio nextEnergy : ℝ, 0 < y ∧ 0 < u ∧ 0 < v ∧ 0 < b ∧
    y^3 = 1-2*z ∧ u^3 = 1-2*(1/((n:ℝ)+1)) ∧ v^3 = 1+6*z+8*z^2 ∧ b^3 = 1+14*z+48*z^2 ∧
    up ≤ 9/8*n - 33/500 ∧ 1 ≤ ratio ∧ odd = ratio*nextEnergy ∧
    3*(3/8*((n:ℝ)+1) + level (1/((n:ℝ)+1)) u 0) ≤ nextEnergy ∧ HasPair C even ∧
    Valid C (9/8*n + 1034/1000) (15/1000)
    (1034/1000 + 15/1000 ≤ evenFloor (level z y 0) (level z y 1) (level z y 2)
        (level z v 0) (level z v 1) (level z b 0) (19/100) (1065/1000) (119/100))
    (0 < scalarGain z ∧ 0 < tensorGain z)

theorem analyticTail (C : Certificate E R) (n : ℕ) (hn : 61 ≤ n)
    (even odd up : ℝ) (data : TailInput C n even odd up) :
    11/10 ≤ min even odd - up := by
  have hn' : (61:ℝ) ≤ n := by exact_mod_cast hn
  have d : 0 < (n:ℝ)-1 := by linarith
  let z := 1/((n:ℝ)-1)
  have hz : 0 < z := by unfold z; positivity
  have hu : z ≤ 1/60 := (div_le_iff₀ d).mpr (by linarith)
  obtain ⟨y,u,v,b,r,e,p,q,hv,hb,ey,eu,ev,eb,he,hr,ho,hg,hp,hs⟩ := data
  have h := liftedFloor C _ _ _ _ _ hs (by norm_num) (evenTail z y v b hz hu p hv hb ey ev eb)
    (gains z hz hu) hp
  have h' := oddTail n r e u hn' hr q eu hg
  rw [ho]
  linarith [le_min h h']

theorem allFinite (C : Certificate E R) (n : ℕ) (hn : 2 ≤ n) (E₀ even odd F : ℝ) (hf : 0 < F)
    (finite : n < 61 → FiniteInput C n (even/F) (odd/F) (E₀/F))
    (tail : 61 ≤ n → TailInput C n (even/F) (odd/F) (E₀/F)) :
    11/10 * F ≤ min even odd - E₀ := by
  rw [← le_div_iff₀ hf,sub_div,← min_div_div_right hf.le]
  rcases lt_or_ge n 61 with h|h
  · have t := finiteGap C n hn h _ _ _ (finite h)
    split at t <;> linarith
  · exact analyticTail C n h _ _ _ (tail h)

end YM
