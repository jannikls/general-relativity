module
public import Contours.Signed
public import Contours.LightPair
public import Charts.Join

/-! Multiplier endpoint and slab interface. Interior matrix signs, physical
reconstruction and the entry bounds at light remain analytic inputs. -/
@[expose] public section
namespace Contours

open ModeBounds Reduction Charts Set

theorem bridge_parameters {l : ℕ} (hl : 143 ≤ l)
    {α η : ℝ} (ha : 0 ≤ α) (he : 0 ≤ η) (hb : η ≤ 25/74)
    (hc : α^2 * (l:ℝ) * (l+1) = 1) :
    α * η < 1/300 ∧ α * η * α < 1/60000 := by
  have hl' : (143:ℝ) ≤ l := by exact_mod_cast hl
  have h : α^2 ≤ 1/20592 := by
    have hu : (20592:ℝ) ≤ (l:ℝ)*(l+1) := by nlinarith
    nlinarith only [hc, mul_le_mul_of_nonneg_left hu (sq_nonneg α)]
  have hu : α ≤ 1/143 := by nlinarith
  constructor
  · exact (mul_le_mul hu hb he (by norm_num)).trans_lt (by norm_num)
  rw [mul_right_comm, ← sq]
  exact (mul_le_mul h hb he (by norm_num)).trans_lt (by norm_num)

theorem broad_parameters {l : ℕ} (hl : 32 ≤ l)
    {α η : ℝ} (ha : 0 ≤ α) (he : 0 ≤ η) (hb : η ≤ 7/20)
    (hc : α^2 * (l:ℝ) * (l+1) = 1) :
    α * η ≤ 1/90 ∧ α * η * α ≤ 1/3000 := by
  have hl' : (32:ℝ) ≤ l := by exact_mod_cast hl
  have h : α^2 ≤ 1/1056 := by
    have hu : (1056:ℝ) ≤ (l:ℝ)*(l+1) := by nlinarith
    nlinarith only [hc, mul_le_mul_of_nonneg_left hu (sq_nonneg α)]
  have hu : α ≤ 1/32 := by nlinarith
  constructor
  · exact (mul_le_mul hu hb he (by norm_num)).trans (by norm_num)
  rw [mul_right_comm, ← sq]
  exact (mul_le_mul h hb he (by norm_num)).trans (by norm_num)

theorem broad_rows {η ε εα u v w : ℝ}
    (hη : η ≤ 7/20) (hε : ε ≤ 1/90) (hεα : εα ≤ 1/3000)
    (hu : u ≤ η * 130/60 + εα * 26000/(73*60))
    (hv : v ≤ 4/7 * ε * (45/100 + 55/16 * (7/100))/(47/1000))
    (hw : w ≤ 16/7 * εα / (73*65/10000)) :
    u+v ≤ 860/1000 ∧ u+w ≤ 860/1000 ∧ v+w ≤ 860/1000 := by
  constructor
  · linarith
  constructor <;> linarith

theorem strong_parameters {l : ℕ} (hl : 108 ≤ l)
    {α η : ℝ} (ha : 0 ≤ α) (he : 0 ≤ η) (hb : η ≤ 5/12)
    (hc : α^2 * (l:ℝ) * (l+1) = 1) :
    α * η ≤ 1/250 ∧ α * η * α ≤ 1/26500 := by
  have hl' : (108:ℝ) ≤ l := by exact_mod_cast hl
  have h : α^2 ≤ 1/11772 := by
    have hu : (11772:ℝ) ≤ (l:ℝ)*(l+1) := by nlinarith
    nlinarith only [hc, mul_le_mul_of_nonneg_left hu (sq_nonneg α)]
  have hu : α ≤ 1/108 := by nlinarith
  constructor
  · exact (mul_le_mul hu hb he (by norm_num)).trans (by norm_num)
  rw [mul_right_comm, ← sq]
  exact (mul_le_mul h hb he (by norm_num)).trans (by norm_num)

theorem strong_rows {η ε εα u v w : ℝ}
    (hη : η ≤ 5/12) (hε : ε ≤ 1/250) (hεα : εα ≤ 1/26500)
    (hu : u ≤ η * 130/60 + εα * 26000/(73*60))
    (hv : v ≤ 4/7 * ε * (45/100 + 55/16 * (7/100))/(47/1000))
    (hw : w ≤ 16/7 * εα / (73*65/10000)) :
    u+v ≤ 945/1000 ∧ u+w ≤ 945/1000 ∧ v+w ≤ 945/1000 := by
  constructor
  · linarith
  constructor <;> linarith

theorem edge_parameters {l : ℕ} (hl : 36 ≤ l)
    {α η : ℝ} (ha : 0 ≤ α) (he : 0 ≤ η) (hb : η ≤ 20/51)
    (hc : α^2 * (l:ℝ) * (l+1) = 1) :
    α * η ≤ 1/90 ∧ α * η * α ≤ 1/3000 := by
  have hl' : (36:ℝ) ≤ l := by exact_mod_cast hl
  have h : α^2 ≤ 1/1332 := by
    have hu : (1332:ℝ) ≤ (l:ℝ)*(l+1) := by nlinarith
    nlinarith only [hc, mul_le_mul_of_nonneg_left hu (sq_nonneg α)]
  have hu : α ≤ 1/36 := by nlinarith
  constructor
  · exact (mul_le_mul hu hb he (by norm_num)).trans (by norm_num)
  rw [mul_right_comm, ← sq]
  exact (mul_le_mul h hb he (by norm_num)).trans (by norm_num)

theorem edge_rows {η ε εα u v w : ℝ}
    (hη : η ≤ 20/51) (hε : ε ≤ 1/90) (hεα : εα ≤ 1/3000)
    (hu : u ≤ η * 130/60 + εα * 26000/(73*60))
    (hv : v ≤ 4/7 * ε * (45/100 + 55/16 * (7/100))/(47/1000))
    (hw : w ≤ 16/7 * εα / (73*65/10000)) :
    u+v ≤ 949/1000 ∧ u+w ≤ 949/1000 ∧ v+w ≤ 949/1000 := by
  constructor
  · linarith
  constructor <;> linarith

theorem rescaled_parameters {l : ℕ} (hl : 36 ≤ l)
    {α η : ℝ} (ha : 0 ≤ α) (he : 0 ≤ η) (hb : η ≤ 5/12)
    (hc : α^2 * (l:ℝ) * (l+1) = 1) :
    α * η ≤ 1/87 ∧ α * η * α ≤ 1/3150 := by
  have hl' : (36:ℝ) ≤ l := by exact_mod_cast hl
  have h : α^2 ≤ 1/1332 := by
    have hu : (1332:ℝ) ≤ (l:ℝ)*(l+1) := by nlinarith
    nlinarith only [hc, mul_le_mul_of_nonneg_left hu (sq_nonneg α)]
  have hu : α ≤ 4/145 := by nlinarith
  constructor
  · exact (mul_le_mul hu hb he (by norm_num)).trans (by norm_num)
  rw [mul_right_comm, ← sq]
  exact (mul_le_mul h hb he (by norm_num)).trans (by norm_num)

theorem rescaled_rows {η ε εα u v w : ℝ}
    (hη : η ≤ 5/12) (hε : ε ≤ 1/87) (hεα : εα ≤ 1/3150)
    (hu : u ≤ η * 130/60 + εα * 26000/(73*60))
    (hv : v ≤ 4/7 * ε * (45/100 + 55/16 * (7/100))/(47/1000))
    (hw : w ≤ 16/7 * εα / (73*65/10000)) :
    u+v/2 ≤ 954/1000 ∧ u+w/2 ≤ 954/1000 ∧ 2*(v+w) ≤ 954/1000 := by
  constructor
  · linarith
  constructor <;> linarith

theorem rescaled_flux {u v w : ℝ} (hu : 0 ≤ u) (hv : 0 ≤ v) (hw : 0 ≤ w)
    (h : u+v/2 ≤ 954/1000 ∧ u+w/2 ≤ 954/1000 ∧ 2*(v+w) ≤ 954/1000) (a b c : ℝ) :
    -a^2 - b^2 - Real.exp 4 / 49*c^2 + 2*(u*a*b + v*a*c + w*b*c)
      ≤ -(46/1000)*(a^2+b^2+c^2) := by
  have he : 1 ≤ Real.exp 4 / 49 := by
    have hi := pow_le_pow_left₀ (by norm_num) Real.exp_one_gt_d9.le 4
    rw [← Real.exp_natCast_mul] at hi
    norm_num at hi
    linarith
  obtain ⟨ha,hb,hc⟩ := h
  nlinarith only [mul_nonneg hu (sq_nonneg (a-b)), mul_nonneg hv (sq_nonneg (a-2*c)),
    mul_nonneg hw (sq_nonneg (b-2*c)), mul_le_mul_of_nonneg_right he (sq_nonneg c),
    mul_le_mul_of_nonneg_right ha (sq_nonneg a), mul_le_mul_of_nonneg_right hb (sq_nonneg b),
    mul_le_mul_of_nonneg_right hc (sq_nonneg c)]

theorem light_refinement {h y Z a : ℝ} (hh : 0.732 ≤ h) (hh' : h ≤ 0.733)
    (hy : 2.732 ≤ 1+y) (hz : Z ≤ 0.8) (ha : a ≤ 0.645) :
    h + Z/((1+y)*h^2) ≤ 1.280 ∧ 0.614 ≤ Real.sqrt 3*(1-a) := by
  constructor
  · have hm := mul_le_mul hy (pow_le_pow_left₀ (by norm_num) hh 2)
      (by positivity) (by linarith)
    have hd : 0 < (1+y)*h^2 := lt_of_lt_of_le (by norm_num) hm
    have hu : Z/((1+y)*h^2) ≤ 0.547 := (div_le_iff₀ hd).mpr (by linarith)
    linarith
  have he : (1.732:ℝ) ≤ Real.sqrt 3 := by
    nlinarith [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 3), Real.sqrt_nonneg 3]
  have hw : (0.355:ℝ) ≤ 1-a := by linarith
  exact le_trans (by norm_num) (mul_le_mul he hw (by norm_num) (by positivity))

theorem fine_parameters {l : ℕ} (hl : 49 ≤ l)
    {α η : ℝ} (ha : 0 ≤ α) (he : 0 ≤ η) (hb : η ≤ 25/53)
    (hc : α^2 * (l:ℝ) * (l+1) = 1) :
    α * η ≤ 1/104 ∧ α * η * α ≤ 1/5100 := by
  have hl' : (49:ℝ) ≤ l := by exact_mod_cast hl
  have h : α^2 ≤ 1/2450 := by
    have hu : (2450:ℝ) ≤ (l:ℝ)*(l+1) := by nlinarith
    nlinarith only [hc, mul_le_mul_of_nonneg_left hu (sq_nonneg α)]
  have hu : α ≤ 53/2600 := by nlinarith
  constructor
  · exact (mul_le_mul hu hb he (by norm_num)).trans (by norm_num)
  rw [mul_right_comm, ← sq]
  exact (mul_le_mul h hb he (by norm_num)).trans (by norm_num)

theorem fine_rows {η ε εα u v w : ℝ}
    (hη : η ≤ 25/53) (hε : ε ≤ 1/104) (hεα : εα ≤ 1/5100)
    (hu : u ≤ η * 1280/614 + εα * 260000/(73*614))
    (hv : v ≤ 4/7 * ε * (45/100 + 55/16 * (7/100))/(47/1000))
    (hw : w ≤ 16/7 * εα / (73*65/10000)) :
    u+v/8 ≤ 995/1000 ∧ u+w/8 ≤ 995/1000 ∧ (v+w)/8 ≤ 11/1000 := by
  constructor
  · linarith
  constructor <;> linarith

theorem fine_flux {u v w : ℝ} (hu : 0 ≤ u) (hv : 0 ≤ v) (hw : 0 ≤ w)
    (h : u+v/8 ≤ 995/1000 ∧ u+w/8 ≤ 995/1000 ∧ (v+w)/8 ≤ 11/1000) (a b c : ℝ) :
    -a^2 - b^2 - Real.exp 4 / 49*c^2 + 2*(u*a*b + v*a*c + w*b*c)
      ≤ -(5/1000)*(a^2+b^2+c^2) := by
  have he : 1 ≤ Real.exp 4 / 49 := by
    have hi := pow_le_pow_left₀ (by norm_num) Real.exp_one_gt_d9.le 4
    rw [← Real.exp_natCast_mul] at hi
    norm_num at hi
    linarith
  obtain ⟨ha,hb,hc⟩ := h
  nlinarith only [mul_nonneg hu (sq_nonneg (a-b)), mul_nonneg hv (sq_nonneg (a-8*c)),
    mul_nonneg hw (sq_nonneg (b-8*c)), mul_le_mul_of_nonneg_right he (sq_nonneg c),
    mul_le_mul_of_nonneg_right ha (sq_nonneg a), mul_le_mul_of_nonneg_right hb (sq_nonneg b),
    mul_le_mul_of_nonneg_right hc (sq_nonneg c), sq_nonneg c]

theorem bridge_cutoff :
    ratioMeets 143 74 25 428178 = true ∧ ratioMeets 144 74 25 428178 = true ∧
    ratioMeets 145 74 25 428178 = false := by
  decide

theorem cutoff_support {x : ℝ} (hx : 1 ≤ Real.sqrt 3*x) :
    14/25 < x ∧ (56-100*x)/6 < 0 := by
  have hs := Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 3)
  have he : Real.sqrt 3 < 7/4 := by nlinarith
  have h : 14/25 < x := by
    by_contra! h
    linarith [mul_le_mul_of_nonneg_left h (Real.sqrt_nonneg 3)]
  exact ⟨h,by linarith⟩

theorem second_correction {ε u v : ℂ} (he : ε ≠ 0) (hd : v ≠ u) (χ B : ℂ) :
    let K := Complex.I*ε*χ*B/(v-u)
    B + ((-Complex.I)*u/ε*K + K*(Complex.I*v/ε)) = (1-χ)*B := by
  have h := general_correction he hd 1 χ B
  simp only [one_mul, neg_one_mul] at h
  dsimp
  rw [h]
  ring

/-- Availability of a multiplier at the given physical parameters. The
last inequality bounds the actual endpoint by the scaled active block. -/
def Endpoint (η ε α F : ℝ) : Prop :=
  ∃ (u v w a b c : ℝ), 0 ≤ u ∧ 0 ≤ v ∧ 0 ≤ w ∧
    u ≤ η * 130/60 + (ε*α) * 26000/(73*60) ∧
    v ≤ 4/7 * ε * (45/100 + 55/16 * (7/100))/(47/1000) ∧
    w ≤ 16/7 * (ε*α) / (73*65/10000) ∧
    (5/12 < η → η ≤ 25/53 → u ≤ η * 1280/614 + (ε*α) * 260000/(73*614)) ∧
    (25/53 < η → u ≤ η * 74/60 + (ε*α) * 26000/(73*60)) ∧
    F ≤ -a^2 - b^2 - Real.exp 4/49*c^2 + 2*(u*a*b + v*a*c + w*b*c)

theorem Endpoint.sign {l : ℕ} {η α F : ℝ}
    (h : Endpoint η (α*η) α F)
    (range : (12 ≤ l ∧ η ≤ 1/3) ∨ (32 ≤ l ∧ η ≤ 7/20) ∨ (108 ≤ l ∧ η ≤ 5/12) ∨
      (36 ≤ l ∧ η ≤ 5/12) ∨ (49 ≤ l ∧ η ≤ 2/3))
    (ha : 0 ≤ α) (he : 0 ≤ η) (hc : α^2 * (l:ℝ) * (l+1) = 1) : F ≤ 0 := by
  obtain ⟨u,v,w,a,b,c,hu,hv,hw,hu',hv',hw',hf,hg,hF⟩ := h
  by_cases hx : 36 ≤ l ∧ η ≤ 5/12
  · obtain ⟨h₁,h₂⟩ := rescaled_parameters hx.1 ha he hx.2 hc
    exact hF.trans ((rescaled_flux hu hv hw (rescaled_rows hx.2 h₁ h₂ hu' hv' hw') a b c).trans
      (mul_nonpos_of_nonpos_of_nonneg (by norm_num) (by positivity)))
  by_cases hx' : 49 ≤ l ∧ η ≤ 25/53
  · have hfine : 5/12 < η := lt_of_not_ge (fun hm ↦ hx ⟨le_trans (by decide) hx'.1,hm⟩)
    obtain ⟨h₁,h₂⟩ := fine_parameters hx'.1 ha he hx'.2 hc
    exact hF.trans ((fine_flux hu hv hw (fine_rows hx'.2 h₁ h₂ (hf hfine hx'.2) hv' hw') a b c).trans
      (mul_nonpos_of_nonpos_of_nonneg (by norm_num) (by positivity)))
  have rows : u+v ≤ 969/1000 ∧ u+w ≤ 969/1000 ∧ v+w ≤ 969/1000 := by
    rcases range with ⟨hl,hm⟩ | ⟨hl,hm⟩ | ⟨hl,hm⟩ | ⟨hl,hm⟩ | ⟨hl,hm⟩
    · obtain ⟨h₁,h₂⟩ := light_parameters hl ha he hm hc
      exact light_rows hm h₁ h₂ hu' hv' hw'
    · obtain ⟨h₁,h₂⟩ := broad_parameters hl ha he hm hc
      obtain ⟨huv,huw,hvw⟩ := broad_rows hm h₁ h₂ hu' hv' hw'
      exact ⟨by linarith, by linarith, by linarith⟩
    · obtain ⟨h₁,h₂⟩ := strong_parameters hl ha he hm hc
      obtain ⟨huv,huw,hvw⟩ := strong_rows hm h₁ h₂ hu' hv' hw'
      exact ⟨by linarith, by linarith, by linarith⟩
    · exact False.elim (hx ⟨hl,hm⟩)
    have hy : 25/53 < η := lt_of_not_ge (fun h ↦ hx' ⟨hl,h⟩)
    obtain ⟨h₁,h₂⟩ := extended_parameters hl ha he hm hc
    exact extended_rows hm h₁ h₂ (hg hy) hv' hw'
  exact hF.trans ((light_flux hu hv hw rows a b c).trans (by
    exact mul_nonpos_of_nonpos_of_nonneg (by norm_num) (by positivity)))

def Multiplier (l : ℕ) (η : ℝ) : Prop :=
  ∃ (c : ℝ) (_ : c ∈ Ioo (0:ℝ) 1) (L : Branch 0 c) (R : Branch c 1)
    (α : ℝ), 0 ≤ α ∧ α^2 * (l:ℝ) * (l+1) = 1 ∧
    L.F 0 = 0 ∧ Endpoint η (α*η) α (R.F 1) ∧
    (∃ (w : ℂ) (jump : ℝ), Nonempty (SonicTaylor w) ∧ R.F c - L.F c = jump*‖w‖^2) ∧
    ((∃ x ∈ Ioo 0 c, L.V x ≠ 0) ∨ ∃ x ∈ Ioo c 1, R.V x ≠ 0)

structure Run where
  slab : Range
  weights : WeightData
  p : ℕ
  q : ℕ
  pair : Option Signed

def Run.legal (r : Run) : Bool :=
  r.weights.valid && (r.pair.map Signed.valid).getD true && decide (0 < r.p ∧ r.p ≤ r.q ∧ r.q ≤ 100) &&
    decide (0 < r.slab.den ∧ r.slab.lo ≤ r.slab.hi ∧
    ((12 ≤ r.slab.first ∧ 3*r.slab.hi ≤ r.slab.den) ∨
     (32 ≤ r.slab.first ∧ 20*r.slab.hi ≤ 7*r.slab.den) ∨
     (108 ≤ r.slab.first ∧ 12*r.slab.hi ≤ 5*r.slab.den) ∨
     (36 ≤ r.slab.first ∧ 12*r.slab.hi ≤ 5*r.slab.den) ∨
     (49 ≤ r.slab.first ∧ 3*r.slab.hi ≤ 2*r.slab.den)))


noncomputable def Run.gamma (r : Run) := (r.p:ℝ) / r.q

theorem Run.gamma_bounds {r : Run} (h : r.legal = true) : 0 < r.gamma ∧ r.gamma ≤ 1 := by
  simp only [legal,Bool.and_eq_true,decide_eq_true_eq] at h
  obtain ⟨hp,hq,_⟩ := h.1.2
  have hh : 0 < r.q := hp.trans_le hq
  unfold gamma
  exact ⟨by positivity, (div_le_one (by positivity)).mpr (by exact_mod_cast hq)⟩

theorem Run.pair_valid {r : Run} (h : r.legal = true) {D : Signed} (hd : r.pair = some D) :
    D.valid = true := by
  simp only [legal,Bool.and_eq_true] at h
  simpa [hd] using h.1.1.2

theorem Run.transport (r : Run) {ε u v : ℂ} (he : ε ≠ 0) (hd : v ≠ u) (χ B : ℂ) :
    let K := r.gamma*Complex.I*ε*χ*B/(v-u)
    B + ((-Complex.I)*u/ε*K + K*(Complex.I*v/ε)) = (1-r.gamma*χ)*B := by
  dsimp
  rw [general_correction he hd r.gamma χ B]
  ring

def Run.Certified (r : Run) (P : ℕ → ℂ → Prop) : Prop :=
  ∀ l, r.slab.first ≤ l → l ≤ r.slab.last →
  ∀ s, HalfPlane s → s.re ≤ 8.9 → 0 < s.im →
    (r.slab.lo:ℝ)/r.slab.den ≤ L l / s.im → L l / s.im ≤ (r.slab.hi:ℝ)/r.slab.den →
    P l s → Multiplier l (L l/s.im)

theorem Run.accepted {r : Run} {P : ℕ → ℂ → Prop} (h : r.legal = true)
    (w : r.Certified P) : r.slab.Accepted P := by
  intro l hl hu s hs hr hi ha hb hp
  obtain ⟨c,hc,A,B,α,hα,hα',h0,h1,jump,test⟩ := w l hl hu s hs hr hi ha hb hp
  refine ⟨c,hc,A,B,h0,?_,jump,test⟩
  simp only [legal, Bool.and_eq_true, decide_eq_true_eq] at h
  have hd : (0:ℝ) < r.slab.den := by exact_mod_cast h.2.1
  apply h1.sign _ hα (by exact le_trans (by positivity) ha) hα'
  rcases h.2.2.2 with ⟨hm,hk⟩|⟨hm,hk⟩|⟨hm,hk⟩|⟨hm,hk⟩|⟨hm,hk⟩
  · have hh : 3*(r.slab.hi:ℝ) ≤ r.slab.den := by exact_mod_cast hk
    exact Or.inl ⟨hm.trans hl,hb.trans ((div_le_iff₀ hd).mpr (by linarith))⟩
  · have hh : 20*(r.slab.hi:ℝ) ≤ 7*r.slab.den := by exact_mod_cast hk
    exact Or.inr (Or.inl ⟨hm.trans hl,hb.trans ((div_le_iff₀ hd).mpr (by linarith))⟩)
  · have hh : 12*(r.slab.hi:ℝ) ≤ 5*r.slab.den := by exact_mod_cast hk
    exact Or.inr (Or.inr (Or.inl ⟨hm.trans hl,hb.trans ((div_le_iff₀ hd).mpr (by linarith))⟩))
  · have hh : 12*(r.slab.hi:ℝ) ≤ 5*r.slab.den := by exact_mod_cast hk
    exact Or.inr (Or.inr (Or.inr (Or.inl ⟨hm.trans hl,hb.trans ((div_le_iff₀ hd).mpr (by linarith))⟩)))
  have hh : 3*(r.slab.hi:ℝ) ≤ 2*r.slab.den := by exact_mod_cast hk
  exact Or.inr (Or.inr (Or.inr (Or.inr ⟨hm.trans hl,hb.trans ((div_le_iff₀ hd).mpr (by linarith))⟩)))

end Contours
