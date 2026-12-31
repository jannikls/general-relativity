import Mathlib

namespace Cert
noncomputable section

/- Seed, with units of c^(2ℓ+1) separated out. -/
def poly (l u : ℕ) : ℝ :=
  u * ∏ j ∈ Finset.range l, ((u:ℝ)^2-((j:ℝ)+1)^2)
def pref (l s : ℕ) : ℝ :=
  (-1:ℝ)^(l+s+1)*4^l*(l-s).factorial*(l+s).factorial /
    (((2*l).factorial:ℝ)*(2*l+1).factorial)
def response (l s p : ℕ) (m : ℤ) (c : ℝ) :=
  pref l s * poly l (m.natAbs*p) * c^(2*l+1)

theorem pref_ne (l s : ℕ) : pref l s ≠ 0 := by
  unfold pref
  apply div_ne_zero
  · exact mul_ne_zero (mul_ne_zero (mul_ne_zero (pow_ne_zero _ (by norm_num))
      (by positivity)) (by positivity)) (by positivity)
  · positivity

theorem poly_step (l u : ℕ) : poly (l+1) u = poly l u * ((u:ℝ)^2-(l+1:ℝ)^2) := by
  simp [poly,Finset.prod_range_succ,mul_assoc]

theorem poly_roots (l u : ℕ) : poly l u = 0 ↔ u ≤ l := by
  induction l with
  | zero => simp [poly]
  | succ l ih =>
    rw [poly_step,mul_eq_zero,ih,sub_eq_zero]
    have eq : ((u:ℝ)^2=((l:ℝ)+1)^2) ↔ u=l+1 := by
      constructor
      · intro h
        have h' : (u:ℝ)=(l:ℝ)+1 := by nlinarith
        exact_mod_cast h'
      · rintro rfl
        simp
    rw [eq]
    omega

theorem selection (l s p : ℕ) (m : ℤ) (c : ℝ) (hc : c ≠ 0) :
    response l s p m c = 0 ↔ m.natAbs*p ≤ l := by
  simp [response,mul_eq_zero,pref_ne,poly_roots,hc]

theorem all_spins (l p : ℕ) (m : ℤ) (c : ℝ) (hc : c ≠ 0) :
    (∀ s : ℕ, s ≤ min l 2 → response l s p m c = 0) ↔ m.natAbs*p ≤ l := by
  constructor
  · intro h
    exact (selection l 0 p m c hc).mp (h 0 (Nat.zero_le _))
  · exact fun h s _ => (selection l s p m c hc).mpr h

theorem mixed_zero (l p : ℕ) (m : ℤ) (c : ℝ) (hc : c ≠ 0)
    (h : m.natAbs*p ≤ l) (s : Fin 16 → ℕ) (w : Fin 16 → ℝ) :
    ∑ i, w i * response l (s i) p m c = 0 := by
  apply Finset.sum_eq_zero
  intro i _
  rw [(selection _ _ _ _ _ hc).mpr h,mul_zero]

theorem axis (l s p : ℕ) (c : ℝ) : response l s p 0 c = 0 := by
  simp [response,poly]

theorem opposite (l s p : ℕ) (m : ℤ) (c : ℝ) :
    response l s p (-m) c = response l s p m c := by simp [response]

theorem dipole_leak (c : ℝ) (hc : c ≠ 0) : response 1 1 2 1 c ≠ 0 := by
  rw [ne_eq,selection _ _ _ _ _ hc]
  decide

theorem mode_one (p : ℕ) (c : ℝ) (hc : c ≠ 0) :
    response 2 2 p 1 c = 0 ↔ p ≤ 2 := by simp [selection _ _ _ _ _ hc]

theorem mode_two (p : ℕ) (hp : 2 ≤ p) (c : ℝ) (hc : c ≠ 0) :
    response 2 2 p 2 c ≠ 0 := by
  rw [ne_eq,selection _ _ _ _ _ hc]
  change ¬ (2*p ≤ 2)
  omega

-- change -1/45 | -1/44
theorem scalar_pref : pref 2 0 = -1/45 := by norm_num [pref,Nat.factorial]
-- change 1/30 | 1/31
theorem vector_pref : pref 2 1 = 1/30 := by norm_num [pref,Nat.factorial]
-- change -2/15 | 2/15
theorem gravity_pref : pref 2 2 = -2/15 := by norm_num [pref,Nat.factorial]
-- change 6 * response | 5 * response
theorem gravity_ratio (p : ℕ) (m : ℤ) (c : ℝ) :
    response 2 2 p m c = 6 * response 2 0 p m c := by
  unfold response
  rw [scalar_pref,gravity_pref]
  ring
-- change -(3/2) | (3/2)
theorem vector_ratio (p : ℕ) (m : ℤ) (c : ℝ) :
    response 2 1 p m c = -(3/2) * response 2 0 p m c := by
  unfold response
  rw [scalar_pref,vector_pref]
  ring
-- change -16 | -15
theorem sample_seed : response 2 0 2 2 1 = -16 := by
  norm_num [response,scalar_pref,poly,Finset.prod_range_succ]

theorem kerr_slope (m : ℝ) : -4 * pref 2 2 * m / (2*2^5) = m/120 := by
  rw [gravity_pref]
  ring

/- Projector weights with T, N, Y denoting the partner entries. -/
def combine (id a b : ℝ) := (id-a-b) - 3/2*b + 6*a
def el (M T E D : ℝ) := combine 1 ((T-M^2)/D) ((E-4*T)/D)
def mag (M N E D : ℝ) := combine 1 (N/D) ((E-4*M^2-4*N)/D)
def cross (Y D : ℝ) := combine 0 (Y/D) (-4*Y/D)
def kap (M T N : ℝ) := (T-M^2)/N
def cur (Y N : ℝ) := -2*Y/N
def det (a b c : ℝ) := a*c-b^2
def block (v k s : ℝ) := det (v*k) (-v*s/2) v
def discr (k s : ℝ) := s^2-4*k

theorem spectral_id (x : ℝ) : 4/3*x*(x-1/4) - 16/3*x*(x-1) = 5*x-4*x^2 := by ring
theorem projector_partner (x : ℝ) (h : x*(x-1)*(x-1/4)=0) :
    (4/3*x*(x-1/4))^2 = 4/3*x*(x-1/4) := by
  linear_combination (16/9*x+4/3)*h
theorem projector_vector (x : ℝ) (h : x*(x-1)*(x-1/4)=0) :
    (-16/3*x*(x-1))^2 = -16/3*x*(x-1) := by
  linear_combination (256/9*x-64/3)*h
theorem projectors_disjoint (x : ℝ) (h : x*(x-1)*(x-1/4)=0) :
    (4/3*x*(x-1/4))*(-16/3*x*(x-1))=0 := by
  linear_combination (-64/9*x)*h

-- change 5*a | 4*a
theorem combine_closed (z a b : ℝ) : combine z a b = z+5*a-5/2*b := by unfold combine; ring
-- change 3*T | 2*T
theorem el_closed (M T E D : ℝ) (hd : D ≠ 0) :
    el M T E D = 1+5*(3*T-M^2-E/2)/D := by unfold el combine; field_simp; ring
-- change 2*M^2 | 3*M^2
theorem mag_closed (M N E D : ℝ) (hd : D ≠ 0) :
    mag M N E D = 1+5*(3*N+2*M^2-E/2)/D := by unfold mag combine; field_simp; ring
-- change 15*Y | -15*Y
theorem cross_closed (Y D : ℝ) (hd : D ≠ 0) :
    cross Y D = 15*Y/D := by unfold cross combine; field_simp; ring

theorem kerr_el (M : ℝ) (h : M ≠ 0) : el M 0 0 (-M^2) = 6 := by
  rw [el_closed _ _ _ _ (neg_ne_zero.mpr (pow_ne_zero 2 h))]
  field_simp
  ring
theorem kerr_mag (M : ℝ) (h : M ≠ 0) : mag M (-M^2) 0 (-M^2) = 6 := by
  rw [mag_closed _ _ _ _ (neg_ne_zero.mpr (pow_ne_zero 2 h))]
  field_simp
  ring

-- change 15*(N/D) | 14*(N/D)
theorem splitting (M T N E D k : ℝ) (hd : D ≠ 0) (hn : N ≠ 0) :
    k*el M T E D - k*mag M N E D = k*15*(N/D)*(kap M T N-1) := by
  rw [el_closed _ _ _ _ hd,mag_closed _ _ _ _ hd]
  unfold kap
  field_simp
  ring

theorem duality (M T N E D k : ℝ) (hd : D ≠ 0) (hn : N ≠ 0) (hk : k ≠ 0) :
    k*el M T E D = k*mag M N E D ↔ kap M T N = 1 := by
  rw [← sub_eq_zero,splitting _ _ _ _ _ _ hd hn]
  simp [mul_eq_zero,div_eq_zero_iff,hn,hd,hk,sub_eq_zero]

theorem zero_exception (M T N E D : ℝ) :
    (0:ℝ)*el M T E D = 0*mag M N E D := by simp

theorem moment_kap (M m J a : ℝ) (hm : M ≠ 0) (hj : J ≠ 0) (ha : a ≠ 0) :
    kap M (m^2/a^2) (J^2/a^2) = -(a^2*M-m^2/M)*M/J^2 := by
  unfold kap
  field_simp
  ring
theorem moment_cur (m J a : ℝ) (hj : J ≠ 0) (ha : a ≠ 0) :
    cur (m*J/a^2) (J^2/a^2) = -2*m/J := by unfold cur; field_simp
theorem block_el (M T N D : ℝ) (hn : N ≠ 0) (hd : D ≠ 0) :
    (T-M^2)/D = N/D*kap M T N := by unfold kap; field_simp
theorem block_cross (Y N D : ℝ) (hn : N ≠ 0) (hd : D ≠ 0) :
    Y/D = -(N/D)*cur Y N/2 := by unfold cur; field_simp
-- change -v^2 | v^2
theorem det_formula (v k s : ℝ) : block v k s = -v^2*discr k s/4 := by
  unfold block det discr
  ring

theorem negative_iff (v k s : ℝ) (hv : v ≠ 0) :
    block v k s < 0 ↔ 0 < discr k s := by
  rw [det_formula,neg_mul,neg_div,neg_lt_zero,div_pos_iff_of_pos_right (by norm_num : (0:ℝ)<4),
      mul_pos_iff_of_pos_left (sq_pos_of_ne_zero hv)]
theorem positive_iff (v k s : ℝ) (hv : v ≠ 0) :
    0 < block v k s ↔ discr k s < 0 := by
  rw [det_formula,neg_mul,neg_div,lt_neg,neg_zero,div_lt_iff₀ (by norm_num : (0:ℝ)<4),
      zero_mul]
  simpa using (mul_lt_mul_iff_right₀ (sq_pos_of_ne_zero hv) :
    v^2*discr k s < v^2*0 ↔ discr k s < 0)
theorem singular_iff (v k s : ℝ) (hv : v ≠ 0) :
    block v k s = 0 ↔ discr k s = 0 := by
  rw [det_formula]
  simp [mul_eq_zero,hv]

theorem moment_gap (M T N Y : ℝ) (h : Y^2=T*N) (hn : N ≠ 0) :
    discr (kap M T N) (cur Y N) = 4*M^2/N := by
  unfold discr kap cur
  field_simp
  nlinarith
theorem bolt_negative (M T N Y D : ℝ) (h : Y^2=T*N) (hn : 0 < N)
    (hm : M ≠ 0) (hd : D ≠ 0) :
    block (N/D) (kap M T N) (cur Y N) < 0 := by
  rw [negative_iff _ _ _ (div_ne_zero hn.ne' hd),moment_gap _ _ _ _ h hn.ne']
  positivity
theorem floor (s x : ℝ) (h : 0 < discr 1 s) (hx : x ≠ 0) :
    4*x^4 < (s*x^2)^2 := by
  unfold discr at h
  nlinarith [mul_pos h (show 0 < x^4 by positivity)]
theorem sample_refutes_sign (s : ℝ) (h : s^2=256/39) :
    discr 1 s = 100/39 ∧ block 325 1 s = -203125/3 := by
  rw [det_formula]
  norm_num [discr,h]


/- GRS family, c=1, a=n²−1, U=1+sinh²δ₁+sinh²δ₅, h=boost product/U. -/
theorem charges (p q a : ℝ) (hp : p+q ≠ 0) :
    p*(p^2+a)/(p+q)+q*(q^2+a)/(p+q) = p^2-p*q+q^2+a := by field_simp; ring
theorem constraint (p a : ℝ) (h : p ≠ a) :
    p*((p+1)*a/(p-a)) = a*(p+(p+1)*a/(p-a)+1) := by
  have hh := sub_ne_zero.mpr h
  field_simp
  ring
theorem boost_product (s t : ℝ) : (1+s)*(1+t) = 1+s+t+s*t := by ring
theorem boost_lower (s t : ℝ) (hs : 0 ≤ s) (ht : 0 ≤ t) :
    1 ≤ (1+s)*(1+t)/(1+s+t) := by
  rw [le_div_iff₀ (by positivity : 0 < 1+s+t)]
  nlinarith
theorem dipole_square (a p r : ℝ) :
    (1+a)*(p-r)^2/4 = (1+a)*(((p+r)/2)^2-p*r) := by ring
theorem locus (a p r h : ℝ)
    (hk : (1+a)*(p-r)^2/4-((p+r)/2)^2=a*(p*r)*h) :
    a*((p+r)/2)^2=(a+1+a*h)*(p*r) := by linarith
theorem product_gap (a p q u : ℝ) (h : p*q=a*(p+q+1)) :
    p*q*u-a*(p+q*u+1)=a*(p+1)*(u-1) := by linear_combination u*h
theorem product_lower (a p q u : ℝ) (ha : 0 < a) (hp : 0 < p) (hu : 1 ≤ u)
    (h : p*q=a*(p+q+1)) : a*(p+q*u+1) ≤ p*q*u := by
  rw [← sub_nonneg,product_gap a p q u h]
  exact mul_nonneg (by positivity) (sub_nonneg.mpr hu)

def L (a h : ℝ) := a+1+a*h
def spinSq (a h B M : ℝ) := (a+1)*a*B*h/M^4

theorem L_pos (a h : ℝ) (ha : 0 < a) (hh : 1 ≤ h) : 0 < L a h := by
  have : 0 < h := by linarith
  unfold L
  positivity
theorem mass_lower (a h B M : ℝ) (ha : 0 < a) (hh : 1 ≤ h) (hm : 0 < M)
    (hk : a*M^2=L a h*B) (hb : a*(2*M+1) ≤ B) :
    2*L a h < M := by
  have hl := L_pos a h ha hh
  have he : a*(L a h*(2*M+1)) ≤ a*M^2 := by
    rw [hk]
    nlinarith [mul_le_mul_of_nonneg_left hb hl.le]
  have hw := (mul_le_mul_iff_right₀ ha).mp he
  exact (mul_lt_mul_iff_left₀ hm).mp (by nlinarith : 2*L a h*M < M*M)

theorem spin_gap (a u : ℝ) :
    (L a (1+u))^3-8*(a+1)*a^2*(1+u) =
      4*a^2+6*a+1+(4*a^3+4*a^2+3*a)*u+3*a^2*(2*a+1)*u^2+a^3*u^3 := by
  unfold L
  ring
theorem cubic_bound (a h : ℝ) (ha : 0 < a) (hh : 1 ≤ h) :
    8*(a+1)*a^2*h < (L a h)^3 := by
  have hu : 0 ≤ h-1 := by linarith
  rw [← sub_pos,show h = 1+(h-1) by ring,spin_gap]
  positivity

theorem spin_bound (a h B M : ℝ) (ha : 0 < a) (hh : 1 ≤ h) (hm : 0 < M)
    (hk : a*M^2=L a h*B) (hb : a*(2*M+1) ≤ B) :
    spinSq a h B M < 1/32 := by
  have hl := L_pos a h ha hh
  have low := mass_lower a h B M ha hh hm hk hb
  have sq : 4*(L a h)^2 < M^2 := by nlinarith
  have gap := cubic_bound a h ha hh
  have hf : 32*(a+1)*a^2*h < L a h*M^2 := by
    nlinarith [mul_lt_mul_of_pos_left sq hl]
  unfold spinSq
  rw [div_lt_iff₀ (by positivity : 0 < M^4)]
  apply (mul_lt_mul_iff_right₀ hl).mp
  calc
    _ = (a+1)*a*h*(L a h*B) := by ring
    _ = (a+1)*a*h*(a*M^2) := by rw [hk]
    _ < _ := by nlinarith only [mul_lt_mul_of_pos_right hf (show 0 < M^2 by positivity)]

theorem spin_decimal (chi : ℝ) (hc : chi^2 < 1/32) : |chi| < 0.18 := by
  rw [abs_lt]
  constructor <;> nlinarith

theorem smooth_spin (p q a u h chi : ℝ) (hp : 0 < p) (hq : 0 < q) (ha : 0 < a)
    (hu : 1 ≤ u) (hh : 1 ≤ h) (hc : p*q = a*(p+q+1))
    (hk : (1+a)*(p-q*u)^2/4-((p+q*u)/2)^2=a*(p*(q*u))*h)
    (hs : chi^2=spinSq a h (p*(q*u)) ((p+q*u)/2)) : |chi| < 0.18 := by
  have x : 0 < u := by linarith
  apply spin_decimal
  rw [hs]
  apply spin_bound a h _ _ ha hh (by positivity) (locus a p (q*u) h hk)
  linarith [product_lower a p q u ha hp hu hc]

theorem edge_mass (a M : ℝ) (h : M^2=(2*a+1)*(2*M+1)) :
    (M-(2*a+1))^2 = (2*a+1)*(2*a+2) := by linarith

theorem edge_spin (a M : ℝ) (h : M^2=(2*a+1)*(2*M+1)) (ha : 0 < a) (hm : 0 < M) :
    spinSq a 1 (a*(2*M+1)) M = (a+1)*a^2/((2*a+1)*M^2) := by
  unfold spinSq
  field_simp
  nlinarith

/- Full electric and magnetic matrix on the unit-kappa surface.
X=M²/a, R=Bh, C=q*s*t. These bounds are sufficient conditions. -/
theorem full_el (M a B R C : ℝ) (ha : a ≠ 0) :
    el M (M^2+a*R) (4*M^2-2*B-2*a*M-2*a*C) a = 1+15*R+5*(B/a+M+C) := by
  rw [el_closed _ _ _ _ ha]
  field_simp
  ring
theorem full_off_square (M a R Y : ℝ) (ha : a ≠ 0) (hy : Y^2=(M^2+a*R)*(a*R)) :
    (cross Y a)^2 = 225*R*(R+M^2/a) := by
  rw [cross_closed _ _ ha]
  field_simp
  nlinarith
theorem full_size (a h B M : ℝ) (ha : 3 ≤ a) (hh : 1 ≤ h) (hm : 0 < M)
    (hk : a*M^2=L a h*B) (hb : a*(2*M+1) ≤ B) :
    2 < M^2/a ∧ M^2/a ≤ B*h := by
  have ha0 : 0 < a := by linarith
  have pos : 0 < B := lt_of_lt_of_le (by positivity) hb
  have low := mass_lower a h B M ha0 hh hm hk hb
  unfold L at hk low
  constructor
  · rw [lt_div_iff₀ ha0]
    nlinarith [mul_nonneg ha0.le (sub_nonneg.mpr hh)]
  · rw [div_le_iff₀ ha0]
    apply (mul_le_mul_iff_right₀ ha0).mp
    rw [hk]
    have w : a+1+a*h ≤ a^2*h := by
      nlinarith [mul_nonneg (show 0 ≤ a^2-a by nlinarith) (sub_nonneg.mpr hh)]
    nlinarith [mul_le_mul_of_nonneg_right w pos.le]
theorem full_charge_bound (a p q u h : ℝ) (ha : 0 < a) (hp : a < p) (hq : 0 < q)
    (hu : 1 ≤ u) (hh : 1 ≤ h) :
    p*q*u/a+q*u*(h-1) ≤ p*q*u*h/a := by
  have x : 0 < u := by linarith
  rw [← le_sub_iff_add_le',← sub_div,le_div_iff₀ ha]
  nlinarith [mul_nonneg (show 0 ≤ (p-a)*q*u by
    exact mul_nonneg (mul_nonneg (sub_nonneg.mpr hp.le) hq.le) x.le) (sub_nonneg.mpr hh)]
theorem full_diagonal_bound (a h B M C : ℝ) (ha : 0 < a) (hm : 0 < M)
    (hk : a*M^2=L a h*B) (hb : a*(2*M+1) ≤ B) (hc : B/a+C ≤ B*h/a) :
    1+15*(B*h)+5*(B/a+M+C) ≤ 1+15*(B*h)+5*(M^2/a) := by
  have w : B*h/a + M ≤ M^2/a := by
    rw [div_add', div_le_div_iff_of_pos_right ha]
    · have hB : 0 < B := lt_of_lt_of_le (by positivity) hb
      have l : a*M ≤ B := by nlinarith
      have q := mul_le_mul_of_nonneg_left l ha.le
      unfold L at hk
      apply (mul_le_mul_iff_right₀ ha).mp
      nlinarith
    · exact ha.ne'
  linarith

theorem full_indefinite (g y R X k : ℝ) (hx : 2 < X) (hr : X ≤ R) (hg : 0 < g)
    (hup : g ≤ 1+15*R+5*X) (hy : y^2=225*R*(R+X)) (hk : k ≠ 0) :
    det (k*g) (k*y) (k*g) < 0 := by
  have sq : g^2 ≤ (1+15*R+5*X)^2 := by nlinarith
  have gap : g^2 < y^2 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hr) (show 0 ≤ X by linarith),
      mul_nonneg (show 0 ≤ R by linarith) (sub_nonneg.mpr hx.le)]
  unfold det
  nlinarith only [mul_lt_mul_of_pos_left gap (sq_pos_of_ne_zero hk)]

theorem full_on_locus (a h B M C Y k : ℝ) (ha : 3 ≤ a) (hh : 1 ≤ h)
    (hm : 0 < M) (hc : 0 ≤ C) (hk : k ≠ 0) (he : a*M^2=L a h*B)
    (hb : a*(2*M+1) ≤ B) (hC : B/a+C ≤ B*h/a)
    (hy : Y^2=(M^2+a*(B*h))*(a*(B*h))) :
    let E := 4*M^2-2*B-2*a*M-2*a*C
    det (k*el M (M^2+a*(B*h)) E a) (k*cross Y a) (k*mag M (a*(B*h)) E a) < 0 := by
  dsimp only
  have ha0 : 0 < a := by linarith
  have hb0 : 0 < B := lt_of_lt_of_le (by positivity) hb
  have hh0 : 0 < h := by linarith
  have same (e : ℝ) : mag M (a*(B*h)) e a = el M (M^2+a*(B*h)) e a := by
    rw [mag_closed _ _ _ _ ha0.ne',el_closed _ _ _ _ ha0.ne']
    ring
  rw [same,full_el _ _ _ _ _ ha0.ne']
  have bounds := full_size a h B M ha hh hm he hb
  exact full_indefinite _ _ _ _ _ bounds.1 bounds.2 (by positivity)
    (full_diagonal_bound a h B M C ha0 hm he hb hC) (full_off_square M a (B*h) Y ha0.ne' hy) hk

/- Rational example and determinant. -/
-- change = 9 | = 8
theorem ex_q : (5+1:ℝ)*3/(5-3) = 9 := by norm_num
-- change = 25 | = 26
theorem ex_mass : ((5:ℝ)+9*(1+2/3+10/3))/2 = 25 := by norm_num
-- change = -80 | = 80
theorem ex_dipole : (4:ℝ)*(5-9*(1+2/3+10/3))/2 = -80 := by norm_num
-- change = 3900 | = 3901
theorem ex_spin : (4:ℝ)*3*5*9*(1+2/3)*(1+10/3) = 3900 := by norm_num
-- change = 1780 | = 1779
theorem ex_EM : (10:ℝ)+81*((2/3)*(5/3)+(10/3)*(13/3))+54*((5/3)*(13/3)+20/9) = 1780 := by norm_num
-- change = 1 | = -1
theorem ex_kap : kap 25 1600 975 = 1 := by norm_num [kap]
-- change = 5476 | = 5475
theorem ex_el : el 25 1600 1780 3 = 5476 := by norm_num [el,combine]
-- change = 5476 | = 5477
theorem ex_mag : mag 25 975 1780 3 = 5476 := by norm_num [mag,combine]
-- change = -87616 | = -87615
theorem ex_K : response 2 0 2 2 1 * el 25 1600 1780 3 = -87616 := by
  rw [sample_seed,ex_el]
  norm_num
-- change -0.004486 | -0.0044851
theorem ex_interval : (-0.004486:ℝ) < -87616/(2*25^5) ∧ -87616/(2*25^5) < (-0.004485:ℝ) := by
  constructor <;> norm_num
-- change = 9984000000 | = 9984000001
theorem ex_cross (Y : ℝ) (hy : Y^2=1600*975) : (-16*cross Y 3)^2 = 9984000000 := by
  rw [cross_closed _ _ (by norm_num)]
  nlinarith
theorem ex_sigma (s chi : ℝ) (h : s^2=256/39) (hc : chi^2=3900/25^4) :
    (s*chi^2)^2 = 39*(1600/25^4)^2 := by rw [mul_pow,h,hc]; norm_num
theorem ex_octupole : (2:ℝ)*(-80/25)*((-80/25)^2-4)*25/25^4 = -0.002555904 := by norm_num


/- Reflection acts simultaneously on the pseudoscalar and orbit height. -/
theorem reflect_drag (z s : ℝ) : (-z)*(-s)=z*s := by ring
theorem offset_reflect (s w : ℝ) : -3*(-s)*w = -(-3*s*w) := by ring
theorem on_shell_even (F : ℝ → ℝ → ℝ) (z : ℝ → ℝ)
    (inv : ∀ s h, F (-s) (-h) = F s h) (odd : ∀ s, z (-s) = -z s) :
    ∀ s, F (-s) (z (-s)) = F s (z s) := by
  intro s
  rw [odd,inv]
theorem even_slope (f : ℝ → ℝ) (hf : ∀ s, f (-s) = f s) :
    deriv f 0 = 0 := by
  have eq : deriv (fun s => f (-s)) 0 = -deriv f 0 := by simpa using deriv_comp_neg f 0
  rw [show (fun s => f (-s)) = f from funext hf] at eq
  linarith
theorem no_linear_phase (F : ℝ → ℝ → ℝ) (z : ℝ → ℝ)
    (inv : ∀ s h, F (-s) (-h) = F s h) (odd : ∀ s, z (-s) = -z s)
    (d : ℝ) (hd : HasDerivAt (fun s => F s (z s)) d 0) : d = 0 := by
  rw [← hd.deriv]
  exact even_slope _ (on_shell_even F z inv odd)

theorem odd_coefficient (a b c : ℝ) (h : ∀ s : ℝ, a-b*s+c*s^2=a+b*s+c*s^2) :
    b=0 := by linarith [h 1]
theorem mixed_allowed (x y : ℝ) : (-x)*(-y)*x^2=x*y*x^2 := by ring

/- Orbital Lagrangian, harmonic weights, stationary phase. -/
def phase (e f : ℝ) := 4*(6*e-f)
def energy (a : ℝ) := -27-6*a
def radius (a : ℝ) := 9/2+2*a
def flux (a : ℝ) := 4*radius a + 121/144+1/504

-- change 9/2 | 9/4
theorem eliminate_height (s w z : ℝ) :
    -z^2/2-3*s*w*z = -(z+3*s*w)^2/2 + 9/2*s^2*w^2 := by ring
theorem height_max (s w z : ℝ) :
    -z^2/2-3*s*w*z ≤ 9/2*s^2*w^2 := by nlinarith [sq_nonneg (z+3*s*w)]
-- change = 1/4 | = 1/8
theorem ernst_equator : (2*(-1/2):ℝ)^2/4 = 1/4 := by norm_num
theorem radial_stationarity (a d : ℝ) (h : 3*d - 27/2 - 6*a = 0) :
    d=radius a := by unfold radius; linarith
theorem legendre_energy (a : ℝ) : -2*(2*radius a + 9/2-a) = energy a := by
  unfold energy radius
  ring
-- change = 19/2 | = 9/2
theorem spherical_shift : radius (1/4) + (-3)^2/2 = 19/2 := by norm_num [radius]
-- change = -57 | = -56
theorem test_energy : 2 * energy (1/4) = -57 := by norm_num [energy]
-- change = 1/16 | = 1/8
theorem harmonic_ratio : (2:ℝ)/(2*(1/2)^2*2^6) = 1/16 := by norm_num
theorem angular_product (y : ℝ) :
    (1-y)*((1-y)+y/16)=1-31/16*y+15/16*y^2 := by ring
theorem printed_angular (y : ℝ) : (1-y)*(1+y)=1-y^2 := by ring
-- change = 2/3 | = 1/3
theorem boost_amp : ((4:ℝ)-20/21*(7/5))/4 = 2/3 := by norm_num
-- change = 121/144 | = 120/144
theorem moving_mass : ((-3:ℝ)-2/3)^2/16 = 121/144 := by norm_num
-- change = 4/15 | = 4/14
theorem stf3_norm : 3*((1/3:ℝ)-1/15)^2+3*(1/15:ℝ)^2+(3/15:ℝ)^2 = 4/15 := by norm_num
-- change = 1/504 | = 1/505
theorem current_flux : ((2^2*4/15:ℝ)/84)/(32/5) = 1/504 := by norm_num
-- change = 4 | = 5
theorem SPA_factor : ((-5/3:ℝ)*(-8/3))/((5/3)*(2/3)) = 4 := by norm_num
-- change = 38 | = 56
theorem printed_flux : 4*(19/2:ℝ)+(-1+1)*(-3)^2 = 38 := by norm_num
-- change -836 | -908
theorem printed_phase : phase (energy (1/4)) 38 = -836 := by norm_num [phase,energy]
-- change = 56 | = 38
theorem needed_for_908 (f : ℝ) : phase (energy (1/4)) f = -908 ↔ f = 56 := by
  unfold phase energy
  constructor <;> intro h <;> linarith
theorem wrong_sine : phase (energy (1/4)) (4*(19/2)+2*9) = -908 := by norm_num [phase,energy]
-- change = 329/16 | = 330/16
theorem geometric_flux : 4*(19/2:ℝ)-31/16*9 = 329/16 := by norm_num
-- change -3065/4 | -3064/4
theorem geometric_phase : phase (energy (1/4)) (329/16) = -3065/4 := by norm_num [phase,energy]
-- change = 7003/336 | = 7002/336
theorem total_flux : flux (1/4) = 7003/336 := by norm_num [flux,radius]
-- change -64459/84 | -908
theorem total_phase : phase (energy (1/4)) (flux (1/4)) = -64459/84 := by
  norm_num [phase,energy,flux,radius]
-- change 44*X | 40*X
theorem ansatz (X s : ℝ) :
    phase (energy (X/4)*s^2*X^4) (flux (X/4)*s^2*X^4) = -(60763/84+44*X)*s^2*X^4 := by
  unfold phase energy flux radius
  ring
-- change 33*(1-X) | 32*(1-X)
theorem tide_split (X A B : ℝ) :
    phase (-9*(1-X)*X^4*(A+3*B)/4) (12*(1-X)*X^4*(A+3*B)/4+6*B*X^4) =
      -6*X^4*((4+33*(1-X))*B+11*(1-X)*A) := by unfold phase; ring
theorem tide_isotropic (X B : ℝ) :
    -6*X^4*((4+33*(1-X))*B+11*(1-X)*B) = -24*X^4*(12-11*X)*B := by ring
end
end Cert

namespace Cert
noncomputable section
theorem mutant_scalar_pref : pref 2 0 = -1/44 := by norm_num [pref,Nat.factorial]
theorem mutant_vector_pref : pref 2 1 = 1/31 := by norm_num [pref,Nat.factorial]
theorem mutant_gravity_pref : pref 2 2 = 2/15 := by norm_num [pref,Nat.factorial]
theorem mutant_gravity_ratio (p : ℕ) (m : ℤ) (c : ℝ) :
    response 2 2 p m c = 5 * response 2 0 p m c := by
  unfold response
  rw [scalar_pref,gravity_pref]
  ring
theorem mutant_vector_ratio (p : ℕ) (m : ℤ) (c : ℝ) :
    response 2 1 p m c = (3/2) * response 2 0 p m c := by
  unfold response
  rw [scalar_pref,vector_pref]
  ring
theorem mutant_sample_seed : response 2 0 2 2 1 = -15 := by
  norm_num [response,scalar_pref,poly,Finset.prod_range_succ]
theorem mutant_combine_closed (z a b : ℝ) : combine z a b = z+4*a-5/2*b := by unfold combine; ring
theorem mutant_el_closed (M T E D : ℝ) (hd : D ≠ 0) :
    el M T E D = 1+5*(2*T-M^2-E/2)/D := by unfold el combine; field_simp; ring
theorem mutant_mag_closed (M N E D : ℝ) (hd : D ≠ 0) :
    mag M N E D = 1+5*(3*N+3*M^2-E/2)/D := by unfold mag combine; field_simp; ring
theorem mutant_cross_closed (Y D : ℝ) (hd : D ≠ 0) :
    cross Y D = -15*Y/D := by unfold cross combine; field_simp; ring
theorem mutant_splitting (M T N E D k : ℝ) (hd : D ≠ 0) (hn : N ≠ 0) :
    k*el M T E D - k*mag M N E D = k*14*(N/D)*(kap M T N-1) := by
  rw [el_closed _ _ _ _ hd,mag_closed _ _ _ _ hd]
  unfold kap
  field_simp
  ring
theorem mutant_det_formula (v k s : ℝ) : block v k s = v^2*discr k s/4 := by
  unfold block det discr
  ring
theorem mutant_ex_q : (5+1:ℝ)*3/(5-3) = 8 := by norm_num
theorem mutant_ex_mass : ((5:ℝ)+9*(1+2/3+10/3))/2 = 26 := by norm_num
theorem mutant_ex_dipole : (4:ℝ)*(5-9*(1+2/3+10/3))/2 = 80 := by norm_num
theorem mutant_ex_spin : (4:ℝ)*3*5*9*(1+2/3)*(1+10/3) = 3901 := by norm_num
theorem mutant_ex_EM : (10:ℝ)+81*((2/3)*(5/3)+(10/3)*(13/3))+54*((5/3)*(13/3)+20/9) = 1779 := by norm_num
theorem mutant_ex_kap : kap 25 1600 975 = -1 := by norm_num [kap]
theorem mutant_ex_el : el 25 1600 1780 3 = 5475 := by norm_num [el,combine]
theorem mutant_ex_mag : mag 25 975 1780 3 = 5477 := by norm_num [mag,combine]
theorem mutant_ex_K : response 2 0 2 2 1 * el 25 1600 1780 3 = -87615 := by
  rw [sample_seed,ex_el]
  norm_num
theorem mutant_ex_interval : (-0.0044851:ℝ) < -87616/(2*25^5) ∧ -87616/(2*25^5) < (-0.004485:ℝ) := by
  constructor <;> norm_num
theorem mutant_ex_cross (Y : ℝ) (hy : Y^2=1600*975) : (-16*cross Y 3)^2 = 9984000001 := by
  rw [cross_closed _ _ (by norm_num)]
  nlinarith
theorem mutant_eliminate_height (s w z : ℝ) :
    -z^2/2-3*s*w*z = -(z+3*s*w)^2/2 + 9/4*s^2*w^2 := by ring
theorem mutant_ernst_equator : (2*(-1/2):ℝ)^2/4 = 1/8 := by norm_num
theorem mutant_spherical_shift : radius (1/4) + (-3)^2/2 = 9/2 := by norm_num [radius]
theorem mutant_test_energy : 2 * energy (1/4) = -56 := by norm_num [energy]
theorem mutant_harmonic_ratio : (2:ℝ)/(2*(1/2)^2*2^6) = 1/8 := by norm_num
theorem mutant_boost_amp : ((4:ℝ)-20/21*(7/5))/4 = 1/3 := by norm_num
theorem mutant_moving_mass : ((-3:ℝ)-2/3)^2/16 = 120/144 := by norm_num
theorem mutant_stf3_norm : 3*((1/3:ℝ)-1/15)^2+3*(1/15:ℝ)^2+(3/15:ℝ)^2 = 4/14 := by norm_num
theorem mutant_current_flux : ((2^2*4/15:ℝ)/84)/(32/5) = 1/505 := by norm_num
theorem mutant_SPA_factor : ((-5/3:ℝ)*(-8/3))/((5/3)*(2/3)) = 5 := by norm_num
theorem mutant_printed_flux : 4*(19/2:ℝ)+(-1+1)*(-3)^2 = 56 := by norm_num
theorem mutant_printed_phase : phase (energy (1/4)) 38 = -908 := by norm_num [phase,energy]
theorem mutant_needed_for_908 (f : ℝ) : phase (energy (1/4)) f = -908 ↔ f = 38 := by
  unfold phase energy
  constructor <;> intro h <;> linarith
theorem mutant_geometric_flux : 4*(19/2:ℝ)-31/16*9 = 330/16 := by norm_num
theorem mutant_geometric_phase : phase (energy (1/4)) (329/16) = -3064/4 := by norm_num [phase,energy]
theorem mutant_total_flux : flux (1/4) = 7002/336 := by norm_num [flux,radius]
theorem mutant_total_phase : phase (energy (1/4)) (flux (1/4)) = -908 := by
  norm_num [phase,energy,flux,radius]
theorem mutant_ansatz (X s : ℝ) :
    phase (energy (X/4)*s^2*X^4) (flux (X/4)*s^2*X^4) = -(60763/84+40*X)*s^2*X^4 := by
  unfold phase energy flux radius
  ring
theorem mutant_tide_split (X A B : ℝ) :
    phase (-9*(1-X)*X^4*(A+3*B)/4) (12*(1-X)*X^4*(A+3*B)/4+6*B*X^4) =
      -6*X^4*((4+32*(1-X))*B+11*(1-X)*A) := by unfold phase; ring
end
end Cert
