import Mathlib
noncomputable section
namespace Junction
set_option maxHeartbeats 1500000

-- q on a generator quotient, B = (1/2) dq, kappa = inaffinity.
def det2 (a b d : ℝ) := a*d-b^2
def traceB (a b d u v w : ℝ) := (d*u-2*b*v+a*w)/det2 a b d
def optical (second square kappa first : ℝ) := -second + square + kappa * first

theorem metric_det_pos {R h : ℝ} (hr : 0 < R) (hh : 0 < h) :
    det2 (R^2/h) 0 (R^2*h) = R^4 ∧ 0 < R^4 := by
  constructor
  · unfold det2
    field_simp
    ring
  · positivity

theorem det_rate (a b d u v w : ℝ) :
    (2*u)*d+a*(2*w)-2*b*(2*v)=2*(d*u-2*b*v+a*w) := by ring

theorem adjugate_screen (a b d u v : ℝ) :
    d*u^2 - 2*b*u*v + a*v^2 = u*(d*u-b*v) + v*(a*v-b*u) := by ring

theorem ray_trace {theta k1 k2 rate sq : ℝ}
    (h1 : rate=k1*theta-sq) (h2 : rate=k2*theta-sq) (hn : theta ≠ 0) : k1=k2 := by
  apply mul_right_cancel₀ hn
  linarith

theorem affine_change {speed acc slope : ℝ} (hs : slope ≠ 0)
    (h : speed^2*slope + acc*slope = speed^2*slope) : acc=0 := by
  apply (mul_eq_zero.mp (show acc*slope=0 by linarith)).resolve_right hs

theorem same_tidal {theta k1 k2 rate sq : ℝ}
    (h1 : rate=k1*theta-sq) (h2 : rate=k2*theta-sq) (hn : theta ≠ 0)
    (e f g : ℝ) : optical e f k1 g = optical e f k2 g := by
  rw [ray_trace h1 h2 hn]

theorem stationary_screen {p q : ℝ} (h : 2*p^2+2*q^2=0) : p=0 ∧ q=0 := by
  constructor <;> nlinarith [sq_nonneg p, sq_nonneg q]

theorem zero_optics (k : ℝ) : optical 0 0 k 0 = 0 := by simp [optical]

theorem screen_eigen {p q : ℝ} : p^2+q^2 = -det2 p q (-p) := by unfold det2; ring

theorem flat_tidal {m K S : ℝ} (hm : 0 < m) (hs : 0 < S)
    (ht : 3*m*K / (S^2*Real.sqrt S) = 0) : K=0 := by
  have hh : S^2*Real.sqrt S ≠ 0 := by positivity
  have h := (div_eq_zero_iff.mp ht).resolve_right hh
  exact (mul_eq_zero.mp h).resolve_left (by positivity)

theorem principal_null {S p q : ℝ} (hS : 0 < S) (h : S*(p^2+q^2)=0) :
    p=0 ∧ q=0 := by
  have h0 := (mul_eq_zero.mp h).resolve_left hS.ne'
  exact stationary_screen (by linarith)

theorem twist_obstruction {a x s : ℝ} (ha : a ≠ 0) (hx : x ≠ 0) (hs : s ≠ 0) :
    2*a*x*s ≠ 0 := by exact mul_ne_zero (mul_ne_zero (mul_ne_zero (by norm_num) ha) hx) hs

theorem principal_horizon {a x s D : ℝ} (ha : a ≠ 0) (hx : x ≠ 0) (hs : s ≠ 0)
    (frobenius : D*(2*a*x*s)=0) : D=0 := by
  exact (mul_eq_zero.mp frobenius).resolve_right (twist_obstruction ha hx hs)

theorem flat_expanding {a x s D m S p q theta k1 k2 rate sq e f g : ℝ}
    (ha : a ≠ 0) (hx : x ≠ 0) (hs : s ≠ 0) (hd : D ≠ 0)
    (hm : 0 < m) (hS : 0 < S) (hn : theta ≠ 0)
    (h1 : rate=k1*theta-sq) (h2 : rate=k2*theta-sq)
    (flat : optical e f k1 g = 0)
    (curv : optical e f k2 g = 3*m*(S*(p^2+q^2))/(S^2*Real.sqrt S))
    (integrable : p=0 → q=0 → D*(2*a*x*s)=0) : False := by
  rw [same_tidal h1 h2 hn,curv] at flat
  obtain ⟨hp,hq⟩ := principal_null hS (flat_tidal hm hS flat)
  exact hd (principal_horizon ha hx hs (integrable hp hq))

theorem horizon_curvature_nonzero {r a x : ℝ} (hr : 0 < r)
    (hx : r^2 - 3*a^2*x^2 ≠ 0) :
    (r^2+a^2)*(r^2-3*a^2*x^2)/(r^2+a^2*x^2)^3 ≠ 0 := by
  exact div_ne_zero (mul_ne_zero (by positivity) hx) (by positivity)

theorem horizon_not_flat {r a x y : ℝ} (hr : 0 < r) (ha : a ≠ 0) (hne : x^2 ≠ y^2)
    (h : ∀ t ∈ ({x,y} : Set ℝ), (r^2+a^2)*(r^2-3*a^2*t^2)/(r^2+a^2*t^2)^3 = 0) :
    False := by
  have k : ∀ t ∈ ({x,y} : Set ℝ), r^2 - 3*a^2*t^2=0 := by
    intro t ht
    by_contra he
    exact horizon_curvature_nonzero hr he (h t ht)
  apply hne
  apply mul_left_cancel₀ (show 3*a^2 ≠ 0 by positivity)
  linarith [k x (by simp), k y (by simp)]

theorem horizon_area_scale {r a m : ℝ} (h : r^2 - 2*m*r + a^2=0) :
    r^2+a^2=2*m*r := by linarith

theorem recover_horizon {r s a b m n : ℝ} (hr : 0 < r) (hs : 0 < s)
    (h1 : r^2+a^2=s^2+b^2) (h2 : (r^2+a^2)/r^4=(s^2+b^2)/s^4)
    (hm : r^2+a^2=2*m*r) (hn : s^2+b^2=2*n*s) :
    m=n ∧ |a|=|b| := by
  rw [← h1] at h2
  have h3 := (div_eq_div_iff (by positivity) (by positivity)).mp h2
  have h4 := mul_left_cancel₀ (show r^2+a^2 ≠ 0 by positivity) h3
  have h5 := (pow_left_inj₀ hs.le hr.le (by norm_num : (4:ℕ) ≠ 0)).mp h4
  subst s
  constructor
  · apply mul_right_cancel₀ hr.ne'
    linarith
  · exact (sq_eq_sq_iff_abs_eq_abs a b).mp (by linarith)

-- Separated Kerr dynamics. y=a cos(theta), velocity components are in Mino time.
def radial (E B H C r : ℝ) := E*r^4+B*r^2+2*H*r+C
def polar (E B C y : ℝ) := -E*y^4+B*y^2-C

theorem mino_speed (E B H C r y : ℝ) :
    radial E B H C r + polar E B C y =
    (r^2+y^2)*(E*(r^2-y^2)+B)+2*H*r := by unfold radial polar; ring

theorem mino_acceleration (E B H r y : ℝ) :
    (r^2+y^2)*(2*E*r^3+B*r+H)-r*((r^2+y^2)*(E*(r^2-y^2)+B)+2*H*r) =
    E*r*(r^2+y^2)^2+H*(y^2-r^2) := by ring

theorem polar_acceleration (E B H r y : ℝ) :
    (r^2+y^2)*(-2*E*y^3+B*y)-y*((r^2+y^2)*(E*(r^2-y^2)+B)+2*H*r) =
    -E*y*(r^2+y^2)^2-2*H*r*y := by ring

theorem complex_mino (E H w : ℂ) :
    (E*w^2-H/w)*w = E*w^3-H ∨ w=0 := by
  by_cases hw : w=0
  · exact Or.inr hw
  · left; field_simp

theorem constant_from_fifth {p q z w : ℂ} (hz : z ≠ 0) (hw : w ≠ 0)
    (h : p/z^5=q/w^5) : (w/z)^5*p=q := by
  rw [div_pow]
  have he := (div_eq_div_iff (pow_ne_zero 5 hz) (pow_ne_zero 5 hw)).mp h
  field_simp
  linear_combination he

theorem phase_coeff {A B x y : ℂ} (hn : x^3 ≠ y^3)
    (hx : A*x^3=B) (hy : A*y^3=B) : A=0 ∧ B=0 := by
  have ha : A=0 := by
    by_contra h
    exact hn (mul_left_cancel₀ h (hx.trans hy.symm))
  exact ⟨ha, by rw [← hx,ha,zero_mul]⟩

theorem phase_real {c : ℂ} {H G s : ℝ} (hh : 0 < H) (hs : 0 < s) (hg : 0 < G)
    (h : (G:ℂ)=s*H*c) : c.im=0 ∧ 0 < c.re := by
  have a := congrArg Complex.im h
  have b := congrArg Complex.re h
  simp at a b
  constructor
  · exact a.resolve_left (not_or.mpr ⟨hs.ne',hh.ne'⟩)
  · by_contra! hle
    nlinarith [mul_nonpos_of_nonneg_of_nonpos (mul_pos hs hh).le hle]

theorem phase_dynamics {c x y A B H G s : ℂ} (hn : x^3 ≠ y^3) (hc : c ≠ 0)
    (h : ∀ w ∈ ({x,y} : Set ℂ), w ≠ 0 ∧ B*(c*w)^2-G/(c*w)=s*(A*w^2-H/w)) :
    B*c^2=s*A ∧ G=s*H*c := by
  have eqn : ∀ w ∈ ({x,y} : Set ℂ), (B*c^2-s*A)*w^3=G/c-s*H := by
    intro w hw
    obtain ⟨hne,e⟩ := h w hw
    field_simp at e ⊢
    linear_combination e
  obtain ⟨u,v⟩ := phase_coeff hn (eqn x (by simp)) (eqn y (by simp))
  exact ⟨sub_eq_zero.mp u, (div_eq_iff hc).mp (sub_eq_zero.mp v)⟩

theorem axial_discriminant (A E K : ℝ) :
    (2*E*A-K)^2-4*E*(E*A^2-A*K)=K^2 := by ring

theorem axial_carter {A D E K L : ℝ} (hk : 0 < K) (hl : 0 < L)
    (hb : 2*E*A-K=2*E*D-L) (hc : E*A^2-A*K=E*D^2-D*L) :
    K=L := by
  have hp := axial_discriminant A E K
  rw [hb,hc,axial_discriminant] at hp
  exact ((pow_left_inj₀ hl.le hk.le (by norm_num : (2:ℕ) ≠ 0)).mp hp).symm

theorem axial_spin {A D E K L : ℝ} (hk : 0 < K) (hl : 0 < L)
    (hb : 2*E*A-K=2*E*D-L) (hc : E*A^2-A*K=E*D^2-D*L) : A=D := by
  have he := axial_carter hk hl hb hc
  subst L
  by_cases h : E=0
  · rw [h] at hc
    apply mul_right_cancel₀ hk.ne'
    linarith
  · apply mul_left_cancel₀ h
    linarith

def orbit (R A m r t : ℝ) := t*(R+A+2*m*r*A*t/(R+A*(1-t)))
theorem orbit_scale {R A m r t c : ℝ} (hh : R+A*(1-t) ≠ 0) (hc : 0 < c) :
    orbit (c^2*R) (c^2*A) (c*m) (c*r) t = c^2*orbit R A m r t := by
  unfold orbit
  rw [show c^2*R+c^2*A*(1-t)=c^2*(R+A*(1-t)) by ring]
  field_simp

theorem length_lock {c L : ℝ} (hc : 0 < c) (hl : L ≠ 0) (he : c^2*L=L) : c=1 := by
  have h : c^2=1 := mul_right_cancel₀ hl (by simpa using he)
  nlinarith

theorem axial_local_rigidity {A D E K L c m n r t : ℝ}
    (hk : 0 < K) (hl : 0 < L) (hp : 0 < c)
    (hb : 2*E*A-K=2*E*D-L) (hc : E*A^2-A*K=E*D^2-D*L)
    (hg : n*L=c*m*K) (hs : r^2+A*(1-t) ≠ 0) (ha : orbit (r^2) A m r t ≠ 0)
    (hj : orbit (c^2*r^2) (c^2*D) n (c*r) t = orbit (r^2) A m r t) :
    n=m ∧ c^2*D=A := by
  have h1 := axial_carter hk hl hb hc
  have h2 := axial_spin hk hl hb hc
  subst L
  subst D
  have hn := mul_right_cancel₀ hk.ne' hg
  rw [hn,orbit_scale hs hp] at hj
  have he := length_lock hp ha hj
  simp [hn,he]

theorem horizon_solder (qxx qpp dx dp generator shift : ℝ) :
    qxx*dx^2+qpp*dp^2+0*(generator+shift)^2=qxx*dx^2+qpp*dp^2 := by ring

theorem axial_zero_momentum {E L a y p K : ℝ} (h : L=0) (hy : 0 < a^2-y^2)
    (hk : K=p^2+(a*L-(a^2-y^2)*E)^2/(a^2-y^2)) :
    K=p^2+(a^2-y^2)*E^2 := by
  rw [hk,h]
  field_simp
  ring

theorem horizon_jump {s c : ℝ} (h : s ≠ 0) (hc : 0<c) (h1 : c ≠ 1) :
    s/c ≠ s := by
  intro he
  have hh := (div_eq_iff hc.ne').mp he
  exact h1 (mul_left_cancel₀ h (by rw [← hh, mul_one]))
-- Polynomial content of the exact screen formula, with the factor -3 M K suppressed.
def reFive (r y : ℝ) := r*(r^4-10*r^2*y^2+5*y^4)
def imFive (r y : ℝ) := y*(5*r^4-10*r^2*y^2+y^4)

theorem tidal_polynomial (r y : ℝ) :
    (reFive r y)^2+(imFive r y)^2=(r^2+y^2)^5 := by
  unfold reFive imFive;ring

theorem zero_screen_forces_principal {r y m K : ℝ} (hm : 0 < m)
    (hs : 0 < r^2+y^2)
    (hx : -3*m*K*reFive r y=0) (hy : -3*m*K*imFive r y=0) : K=0 := by
  by_contra hk
  have hn : -3*m*K ≠ 0 := by
    exact mul_ne_zero (mul_ne_zero (by norm_num) hm.ne') hk
  have h := tidal_polynomial r y
  rw [(mul_eq_zero.mp hx).resolve_left hn,(mul_eq_zero.mp hy).resolve_left hn] at h
  have hpos : 0 < (r^2+y^2)^5 := by positivity
  linarith

-- Two possible open patches after the geometric reduction. A non-horizon
-- patch tests both components in a common parallel screen. The horizon
-- alternative tests two distinct squared latitudes in a flat cut.
def flatPatch (m a : ℝ) : Prop :=
  (∃ (r y K p q t k₁ k₂ v B h₁ h₂ b₁ b₂ l₁ l₂ : ℝ),
    0 < r^2+y^2 ∧ y ≠ 0 ∧ t ≠ 0 ∧
    v=k₁*t-B ∧ v=k₂*t-B ∧
    optical h₁ b₁ k₁ l₁=0 ∧ optical h₂ b₂ k₁ l₂=0 ∧
    optical h₁ b₁ k₂ l₁*(r^2+y^2)^5 = -3*m*K*reFive r y ∧
    optical h₂ b₂ k₂ l₂*(r^2+y^2)^5 = -3*m*K*imFive r y ∧
    K=(r^2+y^2)*(p^2+q^2) ∧ (p=0 → q=0 → 2*y=0)) ∨
  (∃ (r x z : ℝ), 0 < r ∧ x^2 ≠ z^2 ∧
    ∀ t ∈ ({x,z} : Set ℝ), (r^2+a^2)*(r^2-3*a^2*t^2)/(r^2+a^2*t^2)^3 = 0)

theorem no_flat_patch {m a : ℝ} (hm : 0 < m) (ha : a ≠ 0) : ¬ flatPatch m a := by
  rintro (⟨r,y,K,p,q,t,k₁,k₂,v,B,h₁,h₂,b₁,b₂,l₁,l₂,hs,hy,ht,hv,hv',hx,hz,ex,ez,hk,tw⟩ |
    ⟨r,x,z,hr,hd,hflat⟩)
  · have eq := ray_trace hv hv' ht
    rw [← eq,hx,zero_mul] at ex
    rw [← eq,hz,zero_mul] at ez
    have h := zero_screen_forces_principal hm hs ex.symm ez.symm
    obtain ⟨hp,hq⟩ := principal_null hs (hk.symm.trans h)
    exact hy (by linarith [tw hp hq])
  · exact horizon_not_flat hr ha hd hflat

theorem axial_speed_recovery {B₁ B₂ E H r y : ℝ} (hs : 0 < r^2+y^2)
    (he : (r^2+y^2)*(E*(r^2-y^2)+B₁)+2*H*r =
          (r^2+y^2)*(E*(r^2-y^2)+B₂)+2*H*r) : B₁=B₂ := by
  apply mul_left_cancel₀ hs.ne'
  linarith

theorem axial_radial_recovery {C₁ C₂ E B H r : ℝ}
    (he : radial E B H C₁ r = radial E B H C₂ r) : C₁=C₂ := by
  unfold radial at he; linarith
end Junction
