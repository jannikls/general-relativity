import Mathlib
open Real Filter Topology
namespace OverExtremalKerr
noncomputable section
def birth (m N : ℝ) := N / √(N^2-m^2)
def freq (m a : ℝ) := m*a / √(a^2-1)
def static (s l m N a : ℝ) := s ≤ l ∧ m ≤ l ∧ l+1 ≤ N ∧ freq m a = N
def levels (l : ℕ) (ν : ℝ) := ⌈ν⌉₊ - (l+1)
def delta (a r : ℝ) := r^2 - 2*r + a^2
def well (a r : ℝ) := -r*(r^3 + a^2*r + 2*a^2)
def V (a s k r : ℝ) := (k*(r^2+a^2)-s*(r-1))^2/delta a r + 4*s*k*r-s^2-a^2*k^2

theorem denom (m N : ℝ) (hm : 0 < m) (h : m < N) : 0 < N^2-m^2 := by nlinarith
theorem eps2 (a : ℝ) (h : 1 < a) : 0 < a^2-1 := by nlinarith
theorem birth_pos (m N : ℝ) (hm : 0 < m) (h : m < N) : 0 < birth m N := by
  unfold birth
  have := denom m N hm h
  have : 0 < N := hm.trans h
  positivity
theorem birth_square (m N : ℝ) (hm : 0 < m) (h : m < N) :
    birth m N ^ 2 = N^2/(N^2-m^2) := by
  unfold birth
  rw [div_pow, Real.sq_sqrt (denom m N hm h).le]
theorem birth_excess (m N : ℝ) (hm : 0 < m) (h : m < N) :
    birth m N ^ 2 - 1 = m^2/(N^2-m^2) := by
  rw [birth_square m N hm h]
  have := (denom m N hm h).ne'
  field_simp
  ring
theorem over_one (m N : ℝ) (hm : 0 < m) (h : m < N) : 1 < birth m N := by
  have ha := birth_pos m N hm h
  have hb := birth_excess m N hm h
  have hc := denom m N hm h
  have hd : 0 < m^2/(N^2-m^2) := by positivity
  nlinarith
theorem freq_pos (m a : ℝ) (hm : 0 < m) (ha : 1 < a) : 0 < freq m a := by
  unfold freq
  have := eps2 a ha
  have : 0 < a := by linarith
  positivity
theorem freq_sq (m a : ℝ) (ha : 1 < a) : freq m a ^2 = m^2*a^2/(a^2-1) := by
  unfold freq
  rw [div_pow, mul_pow, Real.sq_sqrt (eps2 a ha).le]
theorem threshold (m a N : ℝ) (hm : 0 < m) (ha : 1 < a) (h : m < N) :
    freq m a = N ↔ a = birth m N := by
  have hp := freq_pos m a hm ha
  have hq := birth_pos m N hm h
  have hn := denom m N hm h
  have hd := eps2 a ha
  have H : freq m a ^ 2 = N^2 ↔ a^2 = birth m N ^ 2 := by
    rw [freq_sq m a ha, birth_square m N hm h, div_eq_iff hd.ne', eq_div_iff hn.ne']
    constructor <;> intro t <;> nlinarith only [t]
  constructor
  · intro t
    have := H.mp (by rw [t])
    nlinarith
  · intro t
    have := H.mpr (by rw [t])
    nlinarith
theorem born_side (m a N : ℝ) (hm : 0 < m) (ha : 1 < a) (h : m < N) :
    N < freq m a ↔ a < birth m N := by
  have hp := freq_pos m a hm ha
  have hq := birth_pos m N hm h
  have hn := denom m N hm h
  have hd := eps2 a ha
  have H : N^2 < freq m a ^ 2 ↔ a^2 < birth m N ^ 2 := by
    rw [freq_sq m a ha, birth_square m N hm h, lt_div_iff₀ hd, lt_div_iff₀ hn]
    constructor <;> intro t <;> nlinarith only [t]
  constructor
  · intro t
    have := H.mp (by nlinarith)
    nlinarith
  · intro t
    have := H.mpr (by nlinarith)
    nlinarith
theorem later_smaller (m N K : ℝ) (hm : 0 < m) (h : m < N) (hk : N < K) :
    birth m K < birth m N := by
  have h1 := over_one m K hm (h.trans hk)
  rw [← born_side m _ N hm h1 h, (threshold m _ K hm h1 (h.trans hk)).mpr rfl]
  exact hk
theorem static_iff (s l m N a : ℝ) (hs : s ≤ l) (hl : m ≤ l) (hn : l+1 ≤ N)
    (hm : 0 < m) (ha : 1 < a) : static s l m N a ↔ a = birth m N := by
  simp [static, hs, hl, hn, threshold m a N hm ha (by linarith)]
theorem shared (s t l m N a : ℝ) (hs : s ≤ l) (ht : t ≤ l) :
    static s l m N a ↔ static t l m N a := by simp [static, hs, ht]
theorem forbidden (s l m N a : ℝ) (hs : l < s) : ¬ static s l m N a := by
  exact fun h => (not_le.mpr hs) h.1
theorem exponents (v s : ℝ) : -(v-s)/2 - (v+s)/2 = -v := by ring
theorem exponent_alternatives (v s l n : ℝ) (hv : 0 < v) (hs : 0 ≤ s)
    (hl : s ≤ l) (hn : 0 ≤ n)
    (h : -l-1 = n+v ∨ -l-1 = n-v ∨ -l-1 = n+s ∨ -l-1 = n-s) :
    v = l+1+n := by rcases h with h | h | h | h <;> linarith
theorem jacobi_diag (N l k : ℝ) :
    -k*(k-1)+2*(N-1)*k+l*(l+1)-N*(N-1) = -(N-1-l-k)*(N+l-k) := by ring
theorem jacobi_pivot (j l : ℝ) (hj : 0 < j) (hl : 0 ≤ l) : 0 < j*(2*l+1+j) := by positivity
theorem degree_bound (j t s : ℕ) (h : 2*s ≤ j+t) : ¬ j+t < 2*s := by omega
theorem exponent_order (m s : ℝ) : 2*s ≤ |m+s|+|m-s| := by
  linarith [le_abs_self (m+s),neg_le_abs (m-s)]
theorem first_level (l : ℕ) (v : ℝ) : 0 < levels l v ↔ (l:ℝ)+1 < v := by
  unfold levels
  rw [Nat.sub_pos_iff_lt, Nat.lt_ceil]
  push_cast
  rfl
theorem strict_count (l n : ℕ) (v : ℝ) : n < levels l v ↔ (l:ℝ)+1+n < v := by
  unfold levels
  rw [show (n < ⌈v⌉₊ - (l+1)) ↔ l+1+n < ⌈v⌉₊ by omega, Nat.lt_ceil]
  push_cast
  rfl
theorem at_birth (l N : ℕ) : levels l (N:ℝ) = N-(l+1) := by simp [levels]
theorem ceiling_bounds (v : ℝ) (hv : 0 ≤ v) : v ≤ (⌈v⌉₊:ℝ) ∧ (⌈v⌉₊:ℝ) < v+1 :=
  ⟨Nat.le_ceil v, Nat.ceil_lt_add_one hv⟩
theorem level_bounds (v : ℝ) (l : ℕ) (hv : (l:ℝ)+1 ≤ v) :
    v-l-1 ≤ (levels l v : ℝ) ∧ (levels l v : ℝ) < v-l := by
  obtain ⟨h1,h2⟩ := ceiling_bounds v (by linarith [(Nat.cast_nonneg (α:=ℝ) l)])
  have h : l+1 ≤ ⌈v⌉₊ := by exact_mod_cast hv.trans h1
  unfold levels
  rw [Nat.cast_sub h]
  push_cast
  constructor <;> linarith
theorem throat_identity (d : ℝ) : (1+d)^2-1 = 2*d*(1+d/2) := by ring
theorem correction_low (d : ℝ) (hd : 0 < d) : 1 < (1+d)^2/(1+d/2) := by
  rw [lt_div_iff₀ (by positivity)]
  nlinarith
theorem correction_high (d : ℝ) (hd : 0 < d) : (1+d)^2/(1+d/2) < (1+d)^2 :=
  div_lt_self (by positivity) (by linarith)
theorem correction_exact (d m : ℝ) (hd : 0 < d) :
    freq m (1+d) ^ 2 * (2*d) = m^2*((1+d)^2/(1+d/2)) := by
  rw [freq_sq m _ (by linarith),throat_identity]
  field_simp
theorem slope (m a N e : ℝ) (h : 0 < e) :
    e*(m*a/e-N)/2 = (m*a-e*N)/2 := by field_simp
theorem slope_pos (e v N : ℝ) (he : 0 < e) (hv : N < v) : 0 < e*(v-N)/2 := by
  have := sub_pos.mpr hv
  positivity
theorem growth_pos (l : ℕ) (w C : ℝ) (hw : 0 < w) (hc : 0 < C) :
    0 < C*w^(2*l+1) := by positivity
theorem growth_neg (l : ℕ) (w C : ℝ) (hw : w < 0) (hc : 0 < C) :
    C*w^(2*l+1) < 0 := by
  rw [pow_add,pow_mul,pow_one]
  exact mul_neg_of_pos_of_neg hc (mul_neg_of_pos_of_neg (pow_pos (sq_pos_of_ne_zero hw.ne) _) hw)
theorem birth_spacing (N m : ℝ) (hm : 0 < m) (h : m < N) :
    (birth m N-1)*(birth m N+1)*(N^2-m^2) = m^2 := by
  rw [show (birth m N-1)*(birth m N+1) = birth m N^2-1 by ring,birth_excess m N hm h]
  exact div_mul_cancel₀ _ (denom m N hm h).ne'
end
end OverExtremalKerr

namespace OverExtremalKerr
noncomputable section

theorem delta_square (a r : ℝ) : delta a r = (r-1)^2+(a^2-1) := by unfold delta; ring
theorem delta_pos (a r : ℝ) (ha : 1 < a) : 0 < delta a r := by
  rw [delta_square]
  exact add_pos_of_nonneg_of_pos (sq_nonneg _) (eps2 a ha)
theorem delta_extreme (r : ℝ) (hr : r < 1) : 0 < delta 1 r := by
  rw [delta_square]
  nlinarith [sq_pos_of_ne_zero (show r-1 ≠ 0 by linarith)]
theorem energy (a r u : ℝ) (ha : 1 < a) : 0 ≤ delta a r*u^2 :=
  mul_nonneg (delta_pos a r ha).le (sq_nonneg u)
theorem potential_id (a r : ℝ) :
    well a r + (r^2+a^2)^2 = a^2*delta a r := by unfold well delta; ring
theorem factor_split (a s k r : ℝ) (hd : delta a r ≠ 0) :
    V a s k r = -k^2*well a r/delta a r + 2*s*k*(2*r-(r-1)*(r^2+a^2)/delta a r)
        -s^2*(a^2-1)/delta a r := by
  unfold V
  field_simp
  unfold delta well
  ring
theorem well_pos (a r : ℝ) (h : r^3+a^2*r+2*a^2 > 0) (g : r < 0) :
    0 < well a r := mul_pos (neg_pos.mpr g) h
theorem well_off (a r : ℝ) (g : 0 ≤ r) : well a r ≤ 0 := by
  unfold well
  exact mul_nonpos_of_nonpos_of_nonneg (by linarith) (by positivity)
theorem near_disk (a r : ℝ) (ha : 1 ≤ a) (hr : -1 < r) (ht : r < 0) : 0 < well a r := by
  apply well_pos _ _ _ ht
  have h : 0 < (r+1)*(r^2-r+1) := mul_pos (by linarith) (by nlinarith [sq_nonneg r])
  have k : 1 < a^2*(r+2) := by nlinarith [mul_nonneg (show 0 ≤ a^2-1 by nlinarith) (show 0 ≤ r+2 by linarith)]
  linarith
theorem well_survives (a c : ℝ) (ha : 1 ≤ a) (hc : c < 0) :
    ∃ r, c < r ∧ r < 0 ∧ 0 < well a r := by
  obtain ⟨r,h,g⟩ := exists_between (show max c (-1) < 0 by simp [hc])
  exact ⟨r,(max_lt_iff.mp h).1,g,near_disk a r ha (max_lt_iff.mp h).2 g⟩
theorem phase_derivative (a r : ℝ) :
    (r^2+a^2)*(-4*r^3-2*a^2*r-2*a^2)/2 - 2*r*well a r =
    -a^2*(2*r*delta a r-(r-1)*(r^2+a^2)) := by unfold delta well; ring
theorem scalar_lower (a k r : ℝ) (ha : 1 < a) : -(a^2*k^2) ≤ V a 0 k r := by
  have h := div_nonneg (sq_nonneg (k*(r^2+a^2)-0*(r-1))) (delta_pos a r ha).le
  unfold V
  linarith
theorem hardy_weight (x e : ℝ) (h : x^2+e^2 ≠ 0) :
    1/2 - x^2/(4*(x^2+e^2)) = 1/4 + e^2/(4*(x^2+e^2)) := by field_simp; ring
theorem hardy_floor (e D : ℝ) (h : 0 < D) : 1/4 ≤ 1/4 + e^2/(4*D) :=
  le_add_of_nonneg_right (by positivity)
theorem spin_gap (s l : ℝ) (hs : 0 ≤ s) (hl : s ≤ l) : s ≤ l*(l+1)-s^2 := by nlinarith
theorem inner_ground (s y : ℝ) :
    s - s^2*y^2/(1+y^2)-s^2/(1+y^2) = -s*(s-1) := by
  have h : 0 < 1+y^2 := by positivity
  field_simp
  ring
theorem inner_gap (s l : ℝ) (hs : 0 ≤ s) (hl : s ≤ l) : 2*s ≤ l*(l+1)-s*(s-1) := by nlinarith
theorem outer_square (a r : ℝ) (h : delta a r ≠ 0) (g : r^2+a^2 ≠ 0) :
    (2*r-(r-1)*(r^2+a^2)/delta a r)^2*delta a r/(r^2+a^2)^2+
    (a^2-1)/delta a r = 1+4*r*(a^2-r^2)/(r^2+a^2)^2 := by
  field_simp
  unfold delta
  ring
theorem inner_thermal (k r s : ℝ) : -s^2 ≤ k^2*r^2 + 2*s*k*r := by
  nlinarith [sq_nonneg (k*r+s)]
theorem norm_square (x y : ℝ) : x^2 + y^2 = 0 ↔ x=0 ∧ y=0 := by
  constructor
  · intro h
    constructor <;> nlinarith [sq_nonneg x,sq_nonneg y]
  · rintro ⟨rfl,rfl⟩; norm_num
theorem no_flux (a b X Y : ℝ) (ha : 0 < a) (hb : 0 < b) (h : a*X^2 = -b*Y^2) :
    X=0 ∧ Y=0 := by
  have hx : 0 ≤ a*X^2 := by positivity
  have hy : 0 ≤ b*Y^2 := by positivity
  have x : a*X^2 = 0 := by linarith
  have y : b*Y^2 = 0 := by linarith
  exact ⟨sq_eq_zero_iff.mp ((mul_eq_zero.mp x).resolve_left ha.ne'),
    sq_eq_zero_iff.mp ((mul_eq_zero.mp y).resolve_left hb.ne')⟩
theorem em_constant (E g : ℝ) (hg : 0 < g) : 0 < (E-g^2)^2+4*g^2 := by positivity
theorem gravity_flux (D w : ℝ) (h : w ≠ 0) : 0 < D^2+144*w^2 := by positivity
theorem high_gravity (D k : ℝ) (h : 12*k < D) (hk : 0 < k) : 0 < D^2-144*k^2 := by nlinarith
theorem scalar_identity (D k G : ℝ) (h : D = -k^2*G) (hd : 0 < D) : G < 0 := by
  by_contra! hG
  nlinarith [mul_nonneg (sq_nonneg k) hG]
theorem scalar_axis (x y G : ℝ) (h : 2*x*y*G=0) (hy : 0 < y) (hg : G ≠ 0) : x=0 := by
  simp [hy.ne',hg] at h
  exact h
theorem scalar_gradient (D k : ℝ) (h : 0 < D) (hk : 0 < k) : -D/k < 0 :=
  div_neg_of_neg_of_pos (by linarith) hk
theorem scalar_harmonic (D E m k l : ℝ) (hd : 0 ≤ D) (he : l*(l+1) ≤ E)
    (h : D + E = k^2*m) : l*(l+1) ≤ k^2*m := by linarith
theorem shift_bound (L k C : ℝ) (h1 : L ≤ C*k) (h2 : C*k < k^2) :
    L < k^2 := h1.trans_lt h2
theorem spectral_test (n : ℕ) (u : Fin (n+1) → ℝ) (h : ∀ i, u i ≤ 0) :
    ∑ i, u i ≤ 0 := Finset.sum_nonpos (fun i _ => h i)
theorem rayleigh (D B M c k : ℝ) (h : D ≤ M) (hg : B ≤ -c) :
    D+k^2*B ≤ M-c*k^2 := by nlinarith [mul_le_mul_of_nonneg_left hg (sq_nonneg k)]
theorem trace_bound (a b t : ℝ) (ht : 0 < t) :
    2*a*b ≤ t*a^2+b^2/t := by
  rw [add_comm (t*a^2), ← sub_le_iff_le_add, le_div_iff₀ ht]
  nlinarith [sq_nonneg (t*a-b)]
theorem dirichlet_test (u q b : ℝ) (hu : u=0) : q+b*u^2 = q := by simp [hu]
theorem conductor_factor (r a : ℝ) (h : 1 ≤ a) : 0 < a^4+3*a^2*r^2+2*a^2*r+2*r^4 := by
  have h1 : 0 < a^2*(a^2+3*r^2+2*r) := by
    have : 0 < a^2+3*r^2+2*r := by nlinarith [sq_nonneg (3*r+1)]
    have : 0 < a := by linarith
    positivity
  nlinarith [sq_nonneg (r^2)]
theorem robin_nonzero (k q D : ℝ) (hk : 0 < k) (hq : 0 < q) (hD : 0 < D) :
    -2*k*q*D < 0 := by
  have : 0 < 2*k*q*D := by positivity
  linarith
theorem impedance (k q η : ℝ) : (Complex.I*η*(Complex.I*(k*q:ℝ))).im = 0 := by simp
theorem sign_cross (f : ℝ → ℝ) (x y : ℝ) (hxy : x ≤ y) (hc : ContinuousOn f (Set.Icc x y))
    (hx : 0 < f x) (hy : f y < 0) : ∃ t, x < t ∧ f t=0 := by
  obtain ⟨t,ht,he⟩ := intermediate_value_Icc' hxy hc (show (0:ℝ) ∈ Set.Icc (f y) (f x) from ⟨hy.le,hx.le⟩)
  exact ⟨t,lt_of_le_of_ne ht.1 (by intro h; rw [h,he] at hx; exact lt_irrefl _ hx),he⟩
theorem unbounded_crossing (F : ℕ → ℝ → ℝ) (k0 : ℝ)
    (hc : ∀ n, ContinuousOn (F n) (Set.Ici k0))
    (hp : ∀ x ≥ k0, ∃ n, 0 < F n x)
    (hn : ∀ n, Tendsto (F n) atTop atBot) (B : ℝ) :
    ∃ n k, B < k ∧ F n k = 0 := by
  let x := max B k0
  have hx : k0 ≤ x := le_max_right _ _
  obtain ⟨n,h⟩ := hp x hx
  obtain ⟨y,hy,hg⟩ := ((eventually_ge_atTop x).and ((hn n).eventually (eventually_lt_atBot 0))).exists
  obtain ⟨t,ht,he⟩ := sign_cross (F n) x y hy ((hc n).mono (fun _ hz => hx.trans hz.1)) h hg
  exact ⟨n,t,lt_of_le_of_lt (le_max_left _ _) ht,he⟩
theorem distinct_levels (f : ℕ → ℝ) (h : StrictMono f) (n m : ℕ)
    (hn : f n = 0) (hm : f m = 0) : n=m := h.injective (hn.trans hm.symm)
theorem escape (f : ℕ → ℝ → ℝ) (k : ℕ → ℝ) (b : ℝ)
    (h : ∀ K, ∀ᶠ n in atTop, ∀ t ∈ Set.Icc b K, 0 < f n t)
    (hb : ∀ n, b ≤ k n) (hk : ∀ n, f n (k n) = 0) : Tendsto k atTop atTop := by
  refine tendsto_atTop.2 fun K => ?_
  filter_upwards [h K] with n hn
  by_contra! hh
  have := hn _ ⟨hb n,hh.le⟩
  rw [hk] at this
  exact lt_irrefl _ this
theorem no_jordan (L d : ℝ) (hp : 0 < d) (he : L = L+d) : False := by linarith
theorem real_metric (z : ℂ) (d : ℝ) (hd : 0 < d) (h : z*d=star z*d) : z.im=0 := by
  have t := congrArg Complex.im h
  simp at t
  nlinarith
theorem kinetic (t : ℝ) : 0 < (1+t^2)⁻¹ := by positivity
theorem rotated (Q : ℂ) (t : ℝ) : ((1+Complex.I*t)*Q).re=Q.re-t*Q.im := by simp
theorem exclusion (D M : ℝ) (hd : 0 ≤ D) (hm : 0 < M) : -D ≠ M := by linarith
theorem disc (z w : ℂ) (h : ‖z-w‖ < ‖w‖) : z ≠ 0 := by
  rintro rfl
  simp at h
theorem inclusion (M b L r : ℝ) (h : M ≤ b+L*r) (hg : b+L*r < r) : M < r := h.trans_lt hg
theorem uniqueness (d L : ℝ) (hd : 0 ≤ d) (hL : L < 1) (h : d ≤ L*d) : d=0 := by nlinarith
theorem integer_wind (n k : ℤ) (h : |(n:ℝ)-k| < 1) : n=k := by
  obtain ⟨h1,h2⟩ := abs_lt.mp h
  have : (-1:ℤ) < n-k := by exact_mod_cast h1
  have : n-k < 1 := by exact_mod_cast h2
  omega
end
end OverExtremalKerr

namespace OverExtremalKerr
noncomputable section
theorem scaled_freq (m d : ℝ) (hm : 0 < m) (hd : 0 < d) :
    m < freq m (1+d) * √(2*d) ∧ freq m (1+d) * √(2*d) < m*(1+d) := by
  have hp := freq_pos m (1+d) hm (by linarith)
  have he : 0 < freq m (1+d)*√(2*d) := by positivity
  have hh : (freq m (1+d)*√(2*d))^2 = m^2*((1+d)^2/(1+d/2)) := by
    rw [mul_pow,Real.sq_sqrt (by positivity),correction_exact _ _ hd]
  have low := mul_lt_mul_of_pos_left (correction_low d hd) (sq_pos_of_pos hm)
  have high := mul_lt_mul_of_pos_left (correction_high d hd) (sq_pos_of_pos hm)
  constructor
  · nlinarith
  · have hh' : 0 < m*(1+d) := by positivity
    have hu : (freq m (1+d)*√(2*d))^2 < (m*(1+d))^2 := by rw [hh,mul_pow]; exact high
    nlinarith
theorem scaled_tower (m d : ℝ) (l : ℕ) (hm : 0 < m) (hd : 0 < d)
    (hl : (l:ℝ)+1 ≤ freq m (1+d)) :
    m-((l:ℝ)+1)*√(2*d) < (levels l (freq m (1+d)):ℝ)*√(2*d) ∧
    (levels l (freq m (1+d)):ℝ)*√(2*d) < m*(1+d) := by
  obtain ⟨hlow,hhigh⟩ := scaled_freq m d hm hd
  obtain ⟨h1,h2⟩ := level_bounds _ _ hl
  have hg : 0 < √(2*d) := by positivity
  constructor
  · linarith [mul_le_mul_of_nonneg_right h1 hg.le]
  · linarith [mul_lt_mul_of_pos_right h2 hg, mul_nonneg (Nat.cast_nonneg (α:=ℝ) l) hg.le]
theorem throat_counter (d y : ℝ) (hd : 0 < d) (hy : 0.113 < y/√d) :
    0.0974*√d < y := (lt_div_iff₀ (Real.sqrt_pos.mpr hd)).mp (lt_trans (by norm_num) hy)
theorem mismatch_eps_short : (1:ℝ)+0.0014142^2 < 1.000001^2 := by norm_num
theorem mismatch_eps_long : (1:ℝ)+0.1^2 < 1.00499^2 := by norm_num
theorem edge_not_rounding (c : ℝ) (h : 0.097446 < c) : 0.0974 < c := by linarith
theorem relative_winding (z u : ℂ) (hz : 0 < ‖z‖) (h : ‖u-z‖ ≤ 0.976*‖z‖) :
    u ≠ 0 := disc u z (by linarith)
theorem throat_no_pole (m p d L : ℝ) (hm : m < 0) (h : m*L+p+d*L^2 < 0) (hp : 0 ≤ p)
    (hd : 0 ≤ d) : 0 < L := by
  by_contra! hL
  linarith [mul_nonneg_of_nonpos_of_nonpos hm.le hL,mul_nonneg hd (sq_nonneg L)]
theorem degenerate_origin (s : ℝ) : well s 0 = 0 := by simp [well]
theorem branch_isolation (a b r q : ℝ) (h : a+r < b-q) (x : ℝ) (hx : x ≤ a+r) :
    x < b-q := hx.trans_lt h
theorem jordan_contradiction (z d L : ℂ) (hd : d ≠ 0) (hz : star z = z)
    (he : z*L+d=star z*L) : False := by rw [hz] at he; exact hd (add_left_cancel (he.trans (add_zero _).symm))
theorem count_excludes_neutral (m a l : ℝ) (n : ℕ) (hm : 0 < m) (ha : 1 < a) (hl : m ≤ l) :
    l+1+n < freq m a ↔ a < birth m (l+1+n) := by
  exact born_side _ _ _ hm ha (by linarith [(Nat.cast_nonneg (α:=ℝ) n)])
end
end OverExtremalKerr
