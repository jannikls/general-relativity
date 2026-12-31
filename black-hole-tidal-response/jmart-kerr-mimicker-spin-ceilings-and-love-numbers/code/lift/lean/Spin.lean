import Mathlib
noncomputable section
namespace Crown
open Real
set_option maxHeartbeats 1500000

/-- N is the squared winding. The strict physical domain excludes the unboosted edge. -/
structure Family where
  N : ℝ
  p : ℝ
  q : ℝ
  a : ℝ
  b : ℝ
  hn : 4 ≤ N
  hp : 0 < p
  hq : 0 < q
  ha : 0 ≤ a
  hb : 0 ≤ b
  charged : 0 < a+b
  smooth : p*q = (N-1)*(p+q+1)

namespace Family
variable (F : Family)
def X := F.q*(1+F.a+F.b)
def S := F.p+F.X
def M := F.S/2
def g := 2+F.a+F.b
def V := (1+F.a)*(1+F.b)
def J2 := F.N*(F.N-1)*(F.p*F.q)*F.V
def kap := (F.N*(F.p-F.X)^2-F.S^2)/(4*(F.N-1)*(F.p*F.q)*F.V)
def chi (J : ℝ) := |J/F.M^2|
theorem npos : 0 < F.N := by linarith [F.hn]
theorem apos : 0 < F.N-1 := by linarith [F.hn]
theorem qx : F.q < F.X := by
  unfold X
  linarith [mul_pos F.hq F.charged]
theorem xpos : 0 < F.X := F.hq.trans F.qx
theorem spos : 0 < F.S := add_pos F.hp F.xpos
theorem mpos : 0 < F.M := half_pos F.spos
theorem gpos : 0 < F.g := by unfold g; linarith [F.charged]
theorem vpos : 0 < F.V := by
  have := F.ha
  have := F.hb
  unfold V
  positivity
theorem pqpos : 0 < F.p*F.q := mul_pos F.hp F.hq
theorem jpos : 0 < F.J2 := mul_pos (mul_pos (mul_pos F.npos F.apos) F.pqpos) F.vpos
theorem factored : (F.p-(F.N-1))*(F.q-(F.N-1)) = F.N*(F.N-1) := by
  linarith [F.smooth]
theorem pabove : F.N-1 < F.p := by
  apply lt_of_mul_lt_mul_right _ F.hq.le
  linarith [F.smooth,mul_pos F.apos (add_pos F.hp zero_lt_one)]
theorem qabove : F.N-1 < F.q := by
  apply lt_of_mul_lt_mul_right _ F.hp.le
  linarith [F.smooth,mul_pos F.apos (add_pos F.hq zero_lt_one)]
theorem vbound : 4*F.V ≤ F.g^2 := by
  unfold V g
  linarith [sq_nonneg (F.a-F.b)]
theorem vx : F.X ≤ F.q*F.V := by
  unfold X V
  linarith [mul_nonneg F.hq.le (mul_nonneg F.ha F.hb)]
theorem schi (J : ℝ) (hj : J^2=F.J2) : F.chi J ^ 2 * F.S^4 = 16*F.J2 := by
  have hs := F.spos
  unfold chi M
  rw [sq_abs,← hj]
  field_simp
  ring
theorem square_split : F.S^2-2*F.g*(F.p*F.q) = (F.p-F.q)^2+(F.X-F.q)*(F.X+F.q) := by
  unfold S X g
  ring
theorem mass_gap : 2*F.g*(F.p*F.q) < F.S^2 := by
  have h := mul_pos (sub_pos.mpr F.qx) (add_pos F.xpos F.hq)
  linarith [F.square_split,sq_nonneg (F.p-F.q)]
theorem quadratic : 4*(F.N-1)*(F.p+F.q+1) ≤ (F.p+F.q)^2 := by
  linarith [F.smooth,sq_nonneg (F.p-F.q)]
theorem edge_sum (n r : ℝ) (hn : 0 < n) (hr : 0 < r)
    (en : n^2=F.N) (er : r^2=F.N-1) : 2*r*(n+r) ≤ F.p+F.q := by
  have nr : r < n := by nlinarith
  by_contra! h
  have h1 := mul_pos (sub_pos.mpr h) (add_pos (add_pos F.hp F.hq) (mul_pos (by linarith : 0<2*r) (sub_pos.mpr nr)))
  have e : 4*r^2*n^2 = 4*r^4+4*r^2 := by rw [en]; linear_combination -4*r^2*er
  have hf := F.quadratic
  rw [show F.N-1=r^2 from er.symm] at hf
  linarith
theorem edge_product (n r : ℝ) (hn : 0 < n) (hr : 0 < r)
    (en : n^2=F.N) (er : r^2=F.N-1) : (F.N-1)*(n+r)^2 ≤ F.p*F.q := by
  have e : (n+r)^2 ≤ F.p+F.q+1 := by linarith [F.edge_sum n r hn hr en er]
  rw [F.smooth]
  exact mul_le_mul_of_nonneg_left e F.apos.le
theorem spin_product (J : ℝ) (hj : J^2=F.J2) :
    F.chi J ^ 2 * (F.p*F.q) < F.N*(F.N-1) := by
  have p := F.pqpos
  have a := mul_pos F.npos F.apos
  have k := F.gpos
  have mq := pow_lt_pow_left₀ F.mass_gap (by positivity) (by decide : (2:ℕ) ≠ 0)
  have h := mul_lt_mul_of_pos_left mq a
  have u := mul_le_mul_of_nonneg_left F.vbound (show 0 ≤ 4*(F.N*(F.N-1))*(F.p*F.q)^2 by positivity)
  have z := F.schi J hj
  unfold J2 at z
  apply lt_of_mul_lt_mul_right _ (pow_nonneg F.spos.le 4)
  linear_combination h + u + (F.p*F.q)*z
theorem at_winding (J n r : ℝ) (hj : J^2=F.J2) (hn : 0 < n) (hr : 0 < r)
    (en : n^2=F.N) (er : r^2=F.N-1) : F.chi J < n/(n+r) := by
  have e := mul_le_mul_of_nonneg_left (F.edge_product n r hn hr en er) (sq_nonneg (F.chi J))
  have b : (F.chi J*(n+r))^2 < n^2 := by
    apply lt_of_mul_lt_mul_right _ F.apos.le
    rw [en]
    linarith [F.spin_product J hj]
  rw [lt_div_iff₀ (by positivity)]
  nlinarith
end Family

theorem winding_max (n r : ℝ) (hn : 0<n) (hr : 0<r) (h : 4 ≤ n^2)
    (er : r^2=n^2-1) : n/(n+r) ≤ 4-2*√3 := by
  have e : (√3)^2=3 := Real.sq_sqrt (by norm_num)
  have he : 4-2*√3 = 2/(2+√3) := by
    rw [eq_div_iff (by positivity)]
    linarith
  rw [he, div_le_div_iff₀ (by positivity) (by positivity)]
  have he2 : (n*√3)^2 ≤ (2*r)^2 := by rw [mul_pow,e]; linarith
  nlinarith [Real.sqrt_nonneg 3]
theorem global (F : Family) (J : ℝ) (hj : J^2=F.J2) : F.chi J < 4-2*√3 := by
  have hn := Real.sqrt_pos.mpr F.npos
  have hr := Real.sqrt_pos.mpr F.apos
  have en := Real.sq_sqrt F.npos.le
  have er := Real.sq_sqrt F.apos.le
  exact (F.at_winding J _ _ hj hn hr en er).trans_le
    (winding_max _ _ hn hr (by rw [en]; exact F.hn) (by rw [en,er]))
theorem global_decimal : 4-2*√3 < (535899:ℝ)/1000000 := by
  nlinarith [Real.sq_sqrt (show (0:ℝ) ≤ 3 by norm_num),Real.sqrt_nonneg 3]
theorem gw241011 (F : Family) (J : ℝ) (hj : J^2=F.J2) : 2441/10000 < 78/100-F.chi J := by
  linarith [global F J hj,global_decimal]
theorem gw250114 (F : Family) (J : ℝ) (hj : J^2=F.J2) : 1541/10000 < 69/100-F.chi J := by
  linarith [global F J hj,global_decimal]
theorem remnant68 (F : Family) (J : ℝ) (hj : J^2=F.J2) : 1441/10000 < 68/100-F.chi J := by
  linarith [global F J hj,global_decimal]

def w (N : ℝ) := 2*N-1
def edge (N : ℝ) := 2*w N+2*√(w N*(w N+1))
def H (N s : ℝ) := s^2-4*N*(s+1)
def sharp (N : ℝ) := √N*(N-1)/(w N*(√(w N)+√N*√2))

section
variable {N : ℝ} (hn : 4 ≤ N)
include hn
theorem wpos : 0 < w N := by unfold w; linarith
theorem edge_gt : 4*w N < edge N := by
  have hw := wpos hn
  have he := Real.sq_sqrt (show 0 ≤ w N*(w N+1) by positivity)
  have he' := Real.sqrt_nonneg (w N*(w N+1))
  unfold edge
  nlinarith
theorem edge_pos : 0 < edge N := by linarith [edge_gt hn,wpos hn]
theorem edge_eq : edge N ^ 2 = 4*w N*(edge N+1) := by
  have hw := wpos hn
  have he := Real.sq_sqrt (show 0 ≤ w N*(w N+1) by positivity)
  unfold edge
  linarith
theorem H_edge : w N*H N (edge N) = (N-1)*(edge N)^2 := by
  have e := edge_eq hn
  unfold H w at *
  linear_combination N*e
theorem edge_seven : 7*N < edge N := by
  have h := edge_gt hn
  unfold w at h
  linarith
theorem decreasing_sign : 0 < (edge N)^2-6*N*(edge N)-8*N := by
  have b := edge_seven hn
  have h := mul_pos (sub_pos.mpr b) (edge_pos hn)
  have k := mul_pos (show 0<N by linarith) (show 0<edge N-8 by linarith)
  linarith
theorem envelope {s : ℝ} (hs : edge N < s) :
    H N s * (edge N)^4 < H N (edge N)*s^4 := by
  have h := decreasing_sign hn
  have ht := edge_pos hn
  have hn' : 0 < N := by linarith
  set t := edge N
  set d := s-t with hd
  have hd0 : 0 < d := sub_pos.mpr hs
  have hs' : s = t+d := by linarith
  have h1 : 0 < 5*t^2-24*N*t-24*N := by linarith [mul_pos hn' ht]
  have h2 : 0 < H N t := by unfold H; linarith [mul_pos hn' ht]
  have fact : H N t*s^4-H N s*t^4 =
      2*d*t^3*(t^2-6*N*t-8*N)+d^2*t^2*(5*t^2-24*N*t-24*N)+
      4*d^3*t*H N t+d^4*H N t := by rw [hs']; unfold H; ring
  apply sub_pos.mp
  rw [fact]
  positivity
theorem edge_denom : edge N * √(w N) = 2*(w N*(√(w N)+√N*√2)) := by
  have hw := wpos hn
  have hn' : 0<N := by linarith
  have eq : √(w N+1) = √N*√2 := by
    rw [← Real.sqrt_mul hn'.le]
    congr 1
    unfold w
    ring
  unfold edge
  rw [Real.sqrt_mul hw.le,eq]
  linear_combination 2*(√N*√2)*(Real.sq_sqrt hw.le)
theorem sharp_pos : 0 < sharp N := by
  have := wpos hn
  have a : 0 < N-1 := by linarith
  unfold sharp
  positivity
theorem sharp_square :
    (sharp N)^2*(w N*(edge N)^2) = 4*N*(N-1)^2 := by
  have hw := wpos hn
  have ht := edge_pos hn
  have hp : 0 < N := by linarith
  have e : sharp N*(edge N*√(w N)) = 2*√N*(N-1) := by
    rw [edge_denom hn]
    unfold sharp
    field_simp
  have f := congrArg (fun x : ℝ => x^2) e
  simp only [mul_pow,Real.sq_sqrt hw.le,Real.sq_sqrt hp.le] at f
  linarith
theorem cubic : 8*N*(N-1)^2 < (w N)^3 := by
  unfold w
  linarith [sq_nonneg (2*N-2)]
theorem sharp_cap : sharp N < √2/8 := by
  have hw := wpos hn
  have he := edge_gt hn
  have h := pow_lt_pow_left₀ he (by positivity) (by decide : (2:ℕ) ≠ 0)
  have z := mul_lt_mul_of_pos_left h hw
  have b : 32*(sharp N)^2 < 1 := by
    apply lt_of_mul_lt_mul_right _ (show 0 ≤ w N*(edge N)^2 by positivity)
    linarith [sharp_square hn,cubic hn]
  nlinarith [Real.sqrt_nonneg 2,Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2)]
end

namespace Family
variable (F : Family)
theorem product_strict : (F.N-1)*(F.S+1) < F.p*F.X := by
  unfold S
  linarith [F.smooth,mul_pos (sub_pos.mpr F.pabove) (sub_pos.mpr F.qx)]
theorem kap_clear (hk : F.kap=1) :
    F.N*(F.p-F.X)^2-F.S^2 = 4*(F.N-1)*(F.p*F.q)*F.V := by
  have a := F.apos
  have b := F.pqpos
  have d := F.vpos
  unfold kap at hk
  exact (div_eq_one_iff_eq (by positivity)).mp hk
theorem kap_alt (hk : F.kap=1) :
    (F.N-1)*F.S^2=4*F.N*(F.p*F.X)+4*(F.N-1)*(F.p*F.q)*F.V := by
  have h := F.kap_clear hk
  unfold S at *
  linarith
theorem kap_lower (hk : F.kap=1) : 4*w F.N*(F.p*F.X) ≤ (F.N-1)*F.S^2 := by
  have a := F.apos
  have b := F.hp
  have h := mul_le_mul_of_nonneg_left F.vx (show 0 ≤ 4*(F.N-1)*F.p by positivity)
  unfold w
  linarith [F.kap_alt hk]
theorem kap_size (hk : F.kap=1) : 4*w F.N*(F.S+1) < F.S^2 := by
  have h := mul_lt_mul_of_pos_left F.product_strict (show 0 < 4*w F.N by linarith [wpos F.hn])
  apply lt_of_mul_lt_mul_left _ F.apos.le
  linarith [F.kap_lower hk]
theorem beyond_edge (hk : F.kap=1) : edge F.N < F.S := by
  have e := edge_eq F.hn
  have p := edge_gt F.hn
  by_contra! h
  have k := mul_nonneg (sub_nonneg.mpr h) (show 0 ≤ edge F.N+F.S-4*w F.N by linarith [F.spos])
  linarith [F.kap_size hk]
theorem j_envelope (hk : F.kap=1) :
    4*F.J2 < F.N*(F.N-1)*H F.N F.S := by
  have q := mul_lt_mul_of_pos_left F.product_strict (pow_pos F.npos 2)
  unfold J2 H
  linear_combination 4*q - F.N*(F.kap_alt hk)
theorem strict_sharp (J : ℝ) (hj : J^2=F.J2) (hk : F.kap=1) :
    F.chi J < sharp F.N := by
  have ht := edge_pos F.hn
  have hs := F.spos
  have ha := F.apos
  have hn := F.npos
  have hw := wpos F.hn
  have k : F.chi J ^ 2 * F.S^4 < 4*F.N*(F.N-1)*H F.N F.S := by
    linarith [F.schi J hj,F.j_envelope hk]
  have h := envelope F.hn (F.beyond_edge hk)
  have step : F.chi J ^ 2 * (edge F.N)^4 < 4*F.N*(F.N-1)*H F.N (edge F.N) := by
    apply lt_of_mul_lt_mul_right _ (pow_nonneg hs.le 4)
    linear_combination (edge F.N)^4*k + 4*F.N*(F.N-1)*h
  have h2 : (F.chi J)^2 < (sharp F.N)^2 := by
    apply lt_of_mul_lt_mul_right _ (show 0 ≤ w F.N*(edge F.N)^4 by positivity)
    linear_combination w F.N*step + 4*F.N*(F.N-1)*(H_edge F.hn) -
      (edge F.N)^2*(sharp_square F.hn)
  nlinarith [sharp_pos F.hn]
theorem universal_one (J : ℝ) (hj : J^2=F.J2) (hk : F.kap=1) :
    F.chi J < √2/8 := (F.strict_sharp J hj hk).trans (sharp_cap F.hn)
theorem no_fast (J : ℝ) (hj : J^2=F.J2) (hf : 177/1000 ≤ F.chi J) : F.kap ≠ 1 := by
  intro hk
  have h := F.universal_one J hj hk
  nlinarith [Real.sq_sqrt (show (0:ℝ) ≤ 2 by norm_num)]
theorem integer_winding (n : ℕ) (h : 2 ≤ n) (eq : F.N=(n:ℝ)^2) (J : ℝ) (hj : J^2=F.J2) :
    F.chi J < (n:ℝ)/(n+√((n:ℝ)^2-1)) ∧ F.chi J < 4-2*√3 ∧
    (F.kap=1 → F.chi J < sharp ((n:ℝ)^2) ∧ F.chi J < √2/8) := by
  have n2 : (2:ℝ) ≤ n := by exact_mod_cast h
  have n1 : 0 < (n:ℝ)^2-1 := by rw [← eq]; exact F.apos
  refine ⟨F.at_winding J _ _ hj (by linarith) (Real.sqrt_pos.mpr n1) eq.symm ?_,global F J hj,?_⟩
  · rw [Real.sq_sqrt n1.le,eq]
  · intro hk
    rw [← eq]
    exact ⟨F.strict_sharp J hj hk,F.universal_one J hj hk⟩
end Family

/- Sharpness in the continuous parameter model. Both boosts are strictly
   positive along these paths. Work with squared spin for the limit. -/
namespace Limit
open Filter Topology
def C (N t : ℝ) := N*(1+2*t)/(N-1)+(1+t)^2
def ratio (N t : ℝ) := (√(C N t)+√(C N t-(1+2*t)))^2
def root (N r : ℝ) :=
  ((N-1)*(r+1)+√(((N-1)*(r+1))^2+4*r*(N-1)))/(2*r)
def speed (N r t : ℝ) :=
  16*(N*(N-1)*(r*root N r*root N r)*((1+t)*(1+t)))/
    (r*root N r+root N r*(1+t+t))^4

variable {N : ℝ} (hn : 4 ≤ N)
include hn
theorem root_pos {r : ℝ} (hr : 0 < r) : 0 < root N r := by
  have ha : 0 < N-1 := by linarith
  unfold root
  positivity
theorem root_smooth {r : ℝ} (hr : 0 < r) :
    r*root N r*root N r = (N-1)*(r*root N r+root N r+1) := by
  have ha : 0 < N-1 := by linarith
  have e := Real.sq_sqrt (show 0 ≤ ((N-1)*(r+1))^2+4*r*(N-1) by positivity)
  have he : 2*r*root N r-(N-1)*(r+1) = √(((N-1)*(r+1))^2+4*r*(N-1)) := by
    unfold root
    field_simp
    ring
  rw [← he] at e
  apply mul_left_cancel₀ (show 4*r ≠ 0 by positivity)
  linarith
theorem C_gt {t : ℝ} (ht : 0 ≤ t) : 1+2*t < C N t := by
  have ha : 0 < N-1 := by linarith
  have H : 0 < N*(1+2*t)/(N-1) := by positivity
  unfold C
  linarith [sq_nonneg t]
theorem ratio_pos {t : ℝ} (ht : 0 ≤ t) : 0 < ratio N t := by
  have h : 0 < C N t := by linarith [C_gt hn ht]
  unfold ratio
  positivity
theorem ratio_rule {t : ℝ} (ht : 0 ≤ t) :
    (N-1)*(ratio N t+(1+t+t))^2 =
    4*ratio N t*(N*(1+t+t)+(N-1)*((1+t)*(1+t))) := by
  have hc := C_gt hn ht
  have a := Real.sq_sqrt (show 0 ≤ C N t by linarith)
  have b := Real.sq_sqrt (sub_nonneg.mpr hc.le)
  have f : ratio N t+(1+t+t) = 2*√(C N t)*(√(C N t)+√(C N t-(1+2*t))) := by
    unfold ratio
    linarith
  have ha : 0 < N-1 := by linarith
  have g : (N-1)*C N t = N*(1+t+t)+(N-1)*((1+t)*(1+t)) := by
    unfold C
    field_simp
    ring
  rw [f,mul_pow,mul_pow,a,← g]
  unfold ratio
  ring

theorem ratio_kap {t : ℝ} (ht : 0 ≤ t) {q : ℝ} (hq : 0 < q) :
    (N*(ratio N t*q-q*(1+t+t))^2-(ratio N t*q+q*(1+t+t))^2)/
    (4*(N-1)*(ratio N t*q*q)*((1+t)*(1+t)))=1 := by
  have ha : 0 < N-1 := by linarith
  have rr := ratio_pos hn ht
  apply (div_eq_one_iff_eq (by positivity)).mpr
  linear_combination q^2*(ratio_rule hn ht)
theorem edge_speed : speed N (ratio N 0) 0 = (sharp N)^2 := by
  have rr := ratio_pos hn (le_refl 0)
  have hq := root_pos hn rr
  have sm := root_smooth hn rr
  have ha : 0 < N-1 := by linarith
  have hw := wpos hn
  have rule := ratio_rule hn (le_refl 0)
  set r := ratio N 0
  set q := root N r
  have eq : (r*q+q)^2 = 4*w N*(r*q+q+1) := by
    apply mul_left_cancel₀ ha.ne'
    unfold w
    linear_combination q^2*rule + 4*(2*N-1)*sm
  have te : r*q+q=edge N := by
    apply mul_right_cancel₀ (show r*q+q+edge N-4*w N ≠ 0 by
      have h := edge_gt hn
      linarith [mul_pos rr hq])
    linarith [edge_eq hn]
  have he := sharp_square hn
  have ht := edge_pos hn
  unfold speed
  change 16*(N*(N-1)*(r*q*q)*((1+0)*(1+0)))/(r*q+q*(1+0+0))^4 = _
  rw [sm,show r*q+q*(1+0+0)=edge N by linarith, te]
  rw [div_eq_iff (by positivity)]
  apply mul_left_cancel₀ hw.ne'
  linear_combination -(edge N)^2*he - 4*N*(N-1)^2*(edge_eq hn)

theorem speed_cont {R : ℝ → ℝ} (hc : ContinuousAt R 0) (hr : 0 < R 0) :
    ContinuousAt (fun t => speed N (R t) t) 0 := by
  have hq := root_pos hn hr
  have hroot : ContinuousAt (fun t => root N (R t)) 0 := by
    unfold root
    fun_prop (disch := positivity)
  unfold speed
  fun_prop (disch := positivity)

theorem approach {R : ℝ → ℝ} (hc : ContinuousAt R 0) (hr : ∀ t, 0 ≤ t → 0 < R t)
    {b : ℝ} (hb : b < speed N (R 0) 0) :
    ∃ t : ℝ, 0 < t ∧ b < speed N (R t) t := by
  have ev : ∀ᶠ t in 𝓝[>] (0:ℝ), b < speed N (R t) t :=
    ((speed_cont hn hc (hr 0 le_rfl)).continuousWithinAt.tendsto).eventually (lt_mem_nhds hb)
  exact (eventually_mem_nhdsWithin.and ev).exists

theorem approach_one {b : ℝ} (hb : b < (sharp N)^2) :
    ∃ F : Family, F.N=N ∧ F.kap=1 ∧ F.a>0 ∧ F.b>0 ∧ b < (F.chi (√F.J2))^2 := by
  have ha : 0 < N-1 := by linarith
  have hc : ContinuousAt (ratio N) 0 := by
    unfold ratio C
    fun_prop (disch := positivity)
  rw [← edge_speed hn] at hb
  obtain ⟨t,ht,htb⟩ := approach hn hc (fun _ h => ratio_pos hn h) hb
  have hr := ratio_pos hn ht.le
  have hq := root_pos hn hr
  let F : Family := ⟨N,ratio N t*root N (ratio N t),root N (ratio N t),t,t,hn,
    mul_pos hr hq,hq,ht.le,ht.le,add_pos ht ht,root_smooth hn hr⟩
  refine ⟨F,rfl,ratio_kap hn ht.le hq,ht,ht,?_⟩
  have e := F.schi (√F.J2) (Real.sq_sqrt F.jpos.le)
  have h : (F.chi (√F.J2))^2 = 16*F.J2/F.S^4 :=
    (eq_div_iff (pow_ne_zero _ F.spos.ne')).mpr e
  rw [h]
  exact htb

theorem equal_parameters : root N 1 = √(N-1)*(√N+√(N-1)) := by
  have ha : 0 < N-1 := by linarith
  have hp : 0<N := by linarith
  have sm := root_smooth hn zero_lt_one
  have h := root_pos hn zero_lt_one
  have e : (root N 1-(N-1))^2 = N*(N-1) := by linarith
  have q : N-1 < root N 1 := by
    apply lt_of_mul_lt_mul_right _ h.le
    linarith [mul_pos ha (show 0<root N 1+1 by linarith)]
  have l := congrArg Real.sqrt e
  rw [Real.sqrt_sq (by linarith),Real.sqrt_mul hp.le] at l
  linarith [Real.sq_sqrt ha.le]
theorem equal_speed : speed N 1 0 = (√N/(√N+√(N-1)))^2 := by
  have ha : 0 < N-1 := by linarith
  have hp : 0<N := by linarith
  have hq := root_pos hn zero_lt_one
  have e : root N 1 ^ 2 = (N-1)*(√N+√(N-1))^2 := by
    rw [equal_parameters hn,mul_pow,Real.sq_sqrt ha.le]
  unfold speed
  rw [div_pow,Real.sq_sqrt hp.le]
  field_simp
  linear_combination -16*e

theorem approach_any {b : ℝ} (hb : b < (√N/(√N+√(N-1)))^2) :
    ∃ F : Family, F.N=N ∧ F.a>0 ∧ F.b>0 ∧ b < (F.chi (√F.J2))^2 := by
  rw [← equal_speed hn] at hb
  obtain ⟨t,ht,htb⟩ := approach hn (R:=fun _ => 1) continuousAt_const (fun _ _ => zero_lt_one) hb
  have hq := root_pos hn zero_lt_one
  let F : Family := ⟨N,1*root N 1,root N 1,t,t,hn,mul_pos zero_lt_one hq,hq,
    ht.le,ht.le,add_pos ht ht,root_smooth hn zero_lt_one⟩
  refine ⟨F,rfl,ht,ht,?_⟩
  have e := F.schi (√F.J2) (Real.sq_sqrt F.jpos.le)
  rw [(show (F.chi (√F.J2))^2 = 16*F.J2/F.S^4 from
    (eq_div_iff (pow_ne_zero _ F.spos.ne')).mpr e)]
  exact htb

theorem below_sharp {b : ℝ} (hb : b < sharp N) :
    ∃ F : Family, F.N=N ∧ F.kap=1 ∧ b < F.chi (√F.J2) := by
  have h : max b 0 < sharp N := max_lt hb (sharp_pos hn)
  obtain ⟨F,eq,hk,_,_,hF⟩ := approach_one hn (pow_lt_pow_left₀ h (le_max_right b 0) (by decide : (2:ℕ)≠0))
  refine ⟨F,eq,hk,?_⟩
  have hn0 : 0 ≤ F.chi (√F.J2) := abs_nonneg _
  nlinarith [le_max_left b (0:ℝ),le_max_right b (0:ℝ)]
omit hn in
theorem below_global {b : ℝ} (hb : b < 4-2*√3) :
    ∃ F : Family, F.N=4 ∧ b < F.chi (√F.J2) := by
  have e : √(4:ℝ)/(√4+√(4-1))=4-2*√3 := by
    rw [show (4:ℝ)-1=3 by norm_num, show √(4:ℝ)=2 by norm_num,div_eq_iff (by positivity)]
    linarith [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 3)]
  rw [← e] at hb
  have h := max_lt hb (by positivity : 0 < √(4:ℝ)/(√4+√(4-1)))
  obtain ⟨F,eq,_,_,hF⟩ := approach_any (by norm_num : (4:ℝ)≤4)
    (pow_lt_pow_left₀ h (le_max_right b 0) (by decide : (2:ℕ)≠0))
  refine ⟨F,eq,?_⟩
  have hn0 : 0 ≤ F.chi (√F.J2) := abs_nonneg _
  nlinarith [le_max_left b (0:ℝ),le_max_right b (0:ℝ)]

def scaled (x : ℝ) := (1-x)/((2-x)*(√(2-x)+√2))
theorem rescale : sharp N = scaled (1/N) := by
  have hp : 0<N := by linarith
  have hw := wpos hn
  have e : 2-1/N = w N / N := by unfold w; field_simp
  unfold sharp scaled
  rw [e,Real.sqrt_div hw.le]
  field_simp

omit hn in
theorem winding_limit : Tendsto (fun n : ℕ => sharp ((n:ℝ)^2)) atTop (𝓝 (√2/8)) := by
  have h0 : scaled 0 = √2/8 := by
    unfold scaled
    norm_num
    field_simp
    nlinarith [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2)]
  have hc : ContinuousAt scaled 0 := by
    unfold scaled
    fun_prop (disch := norm_num <;> positivity)
  have ht : Tendsto (fun n : ℕ => 1/(n:ℝ)^2) atTop (𝓝 0) :=
    tendsto_const_nhds.div_atTop ((tendsto_pow_atTop (by decide : (2:ℕ)≠0)).comp tendsto_natCast_atTop_atTop)
  rw [← h0]
  apply (hc.tendsto.comp ht).congr'
  filter_upwards [eventually_ge_atTop (2:ℕ)] with n hn
  have h : (2:ℝ) ≤ n := by exact_mod_cast hn
  exact (rescale (show 4 ≤ (n:ℝ)^2 by nlinarith)).symm

omit hn in
theorem below_kerr_like {b : ℝ} (hb : b < √2/8) :
    ∃ (n : ℕ) (F : Family), 2 ≤ n ∧ F.N=(n:ℝ)^2 ∧ F.kap=1 ∧ b < F.chi (√F.J2) := by
  obtain ⟨n,hn,h⟩ := ((eventually_ge_atTop (2:ℕ)).and (winding_limit.eventually (lt_mem_nhds hb))).exists
  have hr : (2:ℝ) ≤ n := by exact_mod_cast hn
  obtain ⟨F,eq,hk,hF⟩ := below_sharp (show 4 ≤ (n:ℝ)^2 by nlinarith) h
  exact ⟨n,F,hn,eq,hk,hF⟩
end Limit
end Crown

-- Axiom inventory
#print axioms Crown.Family.npos
#print axioms Crown.Family.apos
#print axioms Crown.Family.qx
#print axioms Crown.Family.xpos
#print axioms Crown.Family.spos
#print axioms Crown.Family.mpos
#print axioms Crown.Family.gpos
#print axioms Crown.Family.vpos
#print axioms Crown.Family.pqpos
#print axioms Crown.Family.jpos
#print axioms Crown.Family.factored
#print axioms Crown.Family.pabove
#print axioms Crown.Family.qabove
#print axioms Crown.Family.vbound
#print axioms Crown.Family.vx
#print axioms Crown.Family.schi
#print axioms Crown.Family.square_split
#print axioms Crown.Family.mass_gap
#print axioms Crown.Family.quadratic
#print axioms Crown.Family.edge_sum
#print axioms Crown.Family.edge_product
#print axioms Crown.Family.spin_product
#print axioms Crown.Family.at_winding
#print axioms Crown.winding_max
#print axioms Crown.global
#print axioms Crown.global_decimal
#print axioms Crown.gw241011
#print axioms Crown.gw250114
#print axioms Crown.remnant68
#print axioms Crown.wpos
#print axioms Crown.edge_gt
#print axioms Crown.edge_pos
#print axioms Crown.edge_eq
#print axioms Crown.H_edge
#print axioms Crown.edge_seven
#print axioms Crown.decreasing_sign
#print axioms Crown.envelope
#print axioms Crown.edge_denom
#print axioms Crown.sharp_pos
#print axioms Crown.sharp_square
#print axioms Crown.cubic
#print axioms Crown.sharp_cap
#print axioms Crown.Family.product_strict
#print axioms Crown.Family.kap_clear
#print axioms Crown.Family.kap_alt
#print axioms Crown.Family.kap_lower
#print axioms Crown.Family.kap_size
#print axioms Crown.Family.beyond_edge
#print axioms Crown.Family.j_envelope
#print axioms Crown.Family.strict_sharp
#print axioms Crown.Family.universal_one
#print axioms Crown.Family.no_fast
#print axioms Crown.Family.integer_winding
#print axioms Crown.Limit.root_pos
#print axioms Crown.Limit.root_smooth
#print axioms Crown.Limit.C_gt
#print axioms Crown.Limit.ratio_pos
#print axioms Crown.Limit.ratio_rule
#print axioms Crown.Limit.ratio_kap
#print axioms Crown.Limit.edge_speed
#print axioms Crown.Limit.speed_cont
#print axioms Crown.Limit.approach
#print axioms Crown.Limit.approach_one
#print axioms Crown.Limit.equal_parameters
#print axioms Crown.Limit.equal_speed
#print axioms Crown.Limit.approach_any
#print axioms Crown.Limit.below_sharp
#print axioms Crown.Limit.below_global
#print axioms Crown.Limit.rescale
#print axioms Crown.Limit.winding_limit
#print axioms Crown.Limit.below_kerr_like
