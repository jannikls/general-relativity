import Window
import Thermal
import Moments
open KNRem Thermal Window Drift Real Fold
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192
variable {gp ge : ℝ → ℝ → ℝ}
namespace Test
theorem test_pole_endpoints : P (913955867658582754507721235371064759091796814620009904825590995/1000000000000000000000000000000000000000000000000000000000000000) < 0 ∧ 0 < P (913955867658582754507721235371064759091796814620009904825590996/1000000000000000000000000000000000000000000000000000000000000000) := by
  unfold P F0 F2
  norm_num

theorem test_pole_alpha_slope (a : ℝ) (h : (913955867658582754507721235371064759091796814620009904825590995/1000000000000000000000000000000000000000000000000000000000000000) ≤ a ∧ a ≤ (913955867658582754507721235371064759091796814620009904825590996/1000000000000000000000000000000000000000000000000000000000000000)) :
    (10500889032987046968850988717650812672077706617205226312/1000000000000000000000000000000000000000000000000000000) < -P1 a / poleD a ∧ -P1 a / poleD a < (10500889032987046968850988717650812672077706617205226313/1000000000000000000000000000000000000000000000000000000) := by
  apply positive_ratio (pole_numerator a h) (pole_denominator a h) <;> norm_num

theorem test_pole_lambda_slope (a : ℝ) (h : (913955867658582754507721235371064759091796814620009904825590995/1000000000000000000000000000000000000000000000000000000000000000) ≤ a ∧ a ≤ (913955867658582754507721235371064759091796814620009904825590996/1000000000000000000000000000000000000000000000000000000000000000)) :
    (422337876091978919395983797827248571693022820823320/100000000000000000000000000000000000000000000000000) < -P1 a / poleD a / jac a ∧ -P1 a / poleD a / jac a < (422337876091978919395983797827248571693022820823321/100000000000000000000000000000000000000000000000000) := by
  apply positive_ratio (pole_alpha_slope a h) (pole_jacobian a h) <;> norm_num

theorem test_pole_numerator (a : ℝ) (h : (913955867658582754507721235371064759091796814620009904825590995/1000000000000000000000000000000000000000000000000000000000000000) ≤ a ∧ a ≤ (913955867658582754507721235371064759091796814620009904825590996/1000000000000000000000000000000000000000000000000000000000000000)) :
    (15404143606435245022261572665047367062368778081942066735126/1000000000000000000000000000000000000000000000000000000000) < -P1 a ∧ -P1 a < (15404143606435245022261572665047367062368778081942066735127/1000000000000000000000000000000000000000000000000000000000) := by
  have h0 : (0:ℝ) ≤ (913955867658582754507721235371064759091796814620009904825590995/1000000000000000000000000000000000000000000000000000000000000000) := by norm_num
  have ha := h0.trans h.1
  have l2 := pow_le_pow_left₀ h0 h.1 2
  have u2 := pow_le_pow_left₀ ha h.2 2
  have l4 := pow_le_pow_left₀ h0 h.1 4
  have u4 := pow_le_pow_left₀ ha h.2 4
  have l6 := pow_le_pow_left₀ h0 h.1 6
  have u6 := pow_le_pow_left₀ ha h.2 6
  have l8 := pow_le_pow_left₀ h0 h.1 8
  have u8 := pow_le_pow_left₀ ha h.2 8
  have l10 := pow_le_pow_left₀ h0 h.1 10
  have u10 := pow_le_pow_left₀ ha h.2 10
  unfold P1 E0 E2
  constructor <;> linarith only [l2, u2, l4, u4, l6, u6, l8, u8, l10, u10]

theorem test_equator_endpoints : Q (1000454207823024862026985942714127227521128229189453534661790408/1000000000000000000000000000000000000000000000000000000000000000) < 0 ∧ 0 < Q (1000454207823024862026985942714127227521128229189453534661790409/1000000000000000000000000000000000000000000000000000000000000000) := by
  unfold Q F0 F2
  norm_num

theorem test_equator_alpha_slope (a : ℝ) (h : (1000454207823024862026985942714127227521128229189453534661790408/1000000000000000000000000000000000000000000000000000000000000000) ≤ a ∧ a ≤ (1000454207823024862026985942714127227521128229189453534661790409/1000000000000000000000000000000000000000000000000000000000000000)) :
    (10014863305756341781340096602245215876208993555578139537/1000000000000000000000000000000000000000000000000000000) < -Q1 a / equatorD a ∧ -Q1 a / equatorD a < (10014863305756341781340096602245215876208993555578139538/1000000000000000000000000000000000000000000000000000000) := by
  apply positive_ratio (equator_numerator a h) (equator_denominator a h) <;> norm_num

theorem test_equator_lambda_slope (a : ℝ) (h : (1000454207823024862026985942714127227521128229189453534661790408/1000000000000000000000000000000000000000000000000000000000000000) ≤ a ∧ a ≤ (1000454207823024862026985942714127227521128229189453534661790409/1000000000000000000000000000000000000000000000000000000000000000)) :
    (353837731875417131311417577850803895211677555024393/100000000000000000000000000000000000000000000000000) < -Q1 a / equatorD a / jac a ∧ -Q1 a / equatorD a / jac a < (353837731875417131311417577850803895211677555024394/100000000000000000000000000000000000000000000000000) := by
  apply positive_ratio (equator_alpha_slope a h) (equator_jacobian a h) <;> norm_num

theorem test_equator_numerator (a : ℝ) (h : (1000454207823024862026985942714127227521128229189453534661790408/1000000000000000000000000000000000000000000000000000000000000000) ≤ a ∧ a ≤ (1000454207823024862026985942714127227521128229189453534661790409/1000000000000000000000000000000000000000000000000000000000000000)) :
    (8150281422175014334653014537573633365829566112352257618347/1000000000000000000000000000000000000000000000000000000000) < -Q1 a ∧ -Q1 a < (8150281422175014334653014537573633365829566112352257618348/1000000000000000000000000000000000000000000000000000000000) := by
  have h0 : (0:ℝ) ≤ (1000454207823024862026985942714127227521128229189453534661790408/1000000000000000000000000000000000000000000000000000000000000000) := by norm_num
  have ha := h0.trans h.1
  have l2 := pow_le_pow_left₀ h0 h.1 2
  have u2 := pow_le_pow_left₀ ha h.2 2
  have l4 := pow_le_pow_left₀ h0 h.1 4
  have u4 := pow_le_pow_left₀ ha h.2 4
  have l6 := pow_le_pow_left₀ h0 h.1 6
  have u6 := pow_le_pow_left₀ ha h.2 6
  have l8 := pow_le_pow_left₀ h0 h.1 8
  have u8 := pow_le_pow_left₀ ha h.2 8
  have l10 := pow_le_pow_left₀ h0 h.1 10
  have u10 := pow_le_pow_left₀ ha h.2 10
  unfold Q1 E0 E2
  constructor <;> linarith only [l2, u2, l4, u4, l6, u6, l8, u8, l10, u10]

theorem test_mean_endpoints : F0 (949307323846330703924781850517935048150581935938619940888322443/1000000000000000000000000000000000000000000000000000000000000000) < 0 ∧ 0 < F0 (949307323846330703924781850517935048150581935938619940888322444/1000000000000000000000000000000000000000000000000000000000000000) := by
  unfold F0
  norm_num

theorem test_mean_alpha_slope (a : ℝ) (h : (949307323846330703924781850517935048150581935938619940888322443/1000000000000000000000000000000000000000000000000000000000000000) ≤ a ∧ a ≤ (949307323846330703924781850517935048150581935938619940888322444/1000000000000000000000000000000000000000000000000000000000000000)) :
    (10191996539793827994433000910089921370209022680382363260/1000000000000000000000000000000000000000000000000000000) < -E0 a / meanD a ∧ -E0 a / meanD a < (10191996539793827994433000910089921370209022680382363261/1000000000000000000000000000000000000000000000000000000) := by
  apply positive_ratio (mean_numerator a h) (mean_denominator a h) <;> norm_num

theorem test_mean_lambda_slope (a : ℝ) (h : (949307323846330703924781850517935048150581935938619940888322443/1000000000000000000000000000000000000000000000000000000000000000) ≤ a ∧ a ≤ (949307323846330703924781850517935048150581935938619940888322444/1000000000000000000000000000000000000000000000000000000000000000)) :
    (388797000815664989405478407992644922143670242010825/100000000000000000000000000000000000000000000000000) < -E0 a / meanD a / jac a ∧ -E0 a / meanD a / jac a < (388797000815664989405478407992644922143670242010826/100000000000000000000000000000000000000000000000000) := by
  apply positive_ratio (mean_alpha_slope a h) (mean_jacobian a h) <;> norm_num

theorem test_mean_numerator (a : ℝ) (h : (949307323846330703924781850517935048150581935938619940888322443/1000000000000000000000000000000000000000000000000000000000000000) ≤ a ∧ a ≤ (949307323846330703924781850517935048150581935938619940888322444/1000000000000000000000000000000000000000000000000000000000000000)) :
    (10444814258964446114347874027850211184878645134716712889329/1000000000000000000000000000000000000000000000000000000000) < -E0 a ∧ -E0 a < (10444814258964446114347874027850211184878645134716712889330/1000000000000000000000000000000000000000000000000000000000) := by
  have h0 : (0:ℝ) ≤ (949307323846330703924781850517935048150581935938619940888322443/1000000000000000000000000000000000000000000000000000000000000000) := by norm_num
  have ha := h0.trans h.1
  have l2 := pow_le_pow_left₀ h0 h.1 2
  have u2 := pow_le_pow_left₀ ha h.2 2
  have l4 := pow_le_pow_left₀ h0 h.1 4
  have u4 := pow_le_pow_left₀ ha h.2 4
  have l6 := pow_le_pow_left₀ h0 h.1 6
  have u6 := pow_le_pow_left₀ ha h.2 6
  have l8 := pow_le_pow_left₀ h0 h.1 8
  have u8 := pow_le_pow_left₀ ha h.2 8
  have l10 := pow_le_pow_left₀ h0 h.1 10
  have u10 := pow_le_pow_left₀ ha h.2 10
  unfold E0
  constructor <;> linarith only [l2, u2, l4, u4, l6, u6, l8, u8, l10, u10]

theorem test_nu_endpoints : N (1737504570692929699209762656760183481376386253436223148812410639/1000000000000000000000000000000000000000000000000000000000000000) < 0 ∧ 0 < N (1737504570692929699209762656760183481376386253436223148812410640/1000000000000000000000000000000000000000000000000000000000000000) := by
  unfold N
  norm_num

theorem test_nu_alpha_slope (a : ℝ) (h : (1737504570692929699209762656760183481376386253436223148812410639/1000000000000000000000000000000000000000000000000000000000000000) ≤ a ∧ a ≤ (1737504570692929699209762656760183481376386253436223148812410640/1000000000000000000000000000000000000000000000000000000000000000)) :
    (10829518703348692052533868821117845354109590455786563648/1000000000000000000000000000000000000000000000000000000) < -N1 a / nuD a ∧ -N1 a / nuD a < (10829518703348692052533868821117845354109590455786563649/1000000000000000000000000000000000000000000000000000000) := by
  apply positive_ratio (nu_numerator a h) (nu_denominator a h) <;> norm_num

theorem test_nu_lambda_slope (a : ℝ) (h : (1737504570692929699209762656760183481376386253436223148812410639/1000000000000000000000000000000000000000000000000000000000000000) ≤ a ∧ a ≤ (1737504570692929699209762656760183481376386253436223148812410640/1000000000000000000000000000000000000000000000000000000000000000)) :
    (134414081282813276050078916337645064872476305736661/100000000000000000000000000000000000000000000000000) < -N1 a / nuD a / jac a ∧ -N1 a / nuD a / jac a < (134414081282813276050078916337645064872476305736662/100000000000000000000000000000000000000000000000000) := by
  apply positive_ratio (nu_alpha_slope a h) (nu_jacobian a h) <;> norm_num

theorem test_nu_numerator (a : ℝ) (h : (1737504570692929699209762656760183481376386253436223148812410639/1000000000000000000000000000000000000000000000000000000000000000) ≤ a ∧ a ≤ (1737504570692929699209762656760183481376386253436223148812410640/1000000000000000000000000000000000000000000000000000000000000000)) :
    (397209900237718103377619366646739809021755034006662678618/1000000000000000000000000000000000000000000000000000000000) < -N1 a ∧ -N1 a < (397209900237718103377619366646739809021755034006662678619/1000000000000000000000000000000000000000000000000000000000) := by
  have h0 : (0:ℝ) ≤ (1737504570692929699209762656760183481376386253436223148812410639/1000000000000000000000000000000000000000000000000000000000000000) := by norm_num
  have ha := h0.trans h.1
  have l2 := pow_le_pow_left₀ h0 h.1 2
  have u2 := pow_le_pow_left₀ ha h.2 2
  have l4 := pow_le_pow_left₀ h0 h.1 4
  have u4 := pow_le_pow_left₀ ha h.2 4
  have l6 := pow_le_pow_left₀ h0 h.1 6
  have u6 := pow_le_pow_left₀ ha h.2 6
  unfold N1
  constructor <;> linarith only [l2, u2, l4, u4, l6, u6]

theorem test_first_mean : poly 0 true =
  [-1019/2772,0,-2153/756,0,-39677/5670,0,-23/5,0,3319/1890,0,1816/2835] := by decide +kernel

theorem test_first_pole : poly 1 true =
  [-1019/2772,0,-9487/2268,0,-34933/2835,0,-2381/270,0,3256/945,0,1031/810] := by decide +kernel

theorem test_first_equator : poly (-1/2) true =
  [-1019/2772,0,-4945/2268,0,-9833/2268,0,-269/108,0,689/756,0,3679/11340] := by decide +kernel

theorem test_leading_mean : poly 0 false =
  [-59/5544,0,-223/3240,0,-1457/11340,0,1/135,0,671/3780,0,52/567] := by decide +kernel

theorem test_leading_pole : poly 1 false =
  [-59/5544,0,-2239/22680,0,-1271/5670,0,1/90,0,328/945,0,59/324] := by decide +kernel

theorem test_leading_equator : poly (-1/2) false =
  [-59/5544,0,-611/11340,0,-1829/22680,0,1/180,0,701/7560,0,211/4536] := by decide +kernel

theorem test_pole_first (a : ℝ) : P1 a = -1019/2772 - 9487/2268*a^2 - 34933/2835*a^4 - 2381/270*a^6 + 3256/945*a^8 + 1031/810*a^10 := by
  unfold P1 E0 E2; ring

theorem test_equator_first (a : ℝ) : Q1 a = -1019/2772 - 4945/2268*a^2 - 9833/2268*a^4 - 269/108*a^6 + 689/756*a^8 + 3679/11340*a^10 := by
  unfold Q1 E0 E2; ring

theorem test_no_quartic (b : ℝ) :
    15*b/8-15*(1-b)/2 = 0 ↔ b = 4/5 := by constructor <;> intro h <;> linarith

theorem test_monomial (x h k c : ℝ) :
    -(5/2*x+h/2)*c - (x+h)*k*c =
    -(k+5/2)*x*c - (k+1/2)*h*c := by ring

theorem test_variation (x h L Lx : ℝ) :
    -(1/4)*L*(4*x-2*(x+h)) - ((2*x+h)*L + (x+h)*x*Lx) =
       -(5/2*x+h/2)*L - (x+h)*x*Lx := by ring

theorem test_horizon_difference (d s a m : ℝ) :
    π*((1+d)^2*s+a^2*s-m*a) - π*((1-d)^2*s+a^2*s-m*a) = 4*π*d*s := by ring

theorem test_covariance_expand (c h t r : ℝ) :
    2*t*(c+h)^2-2*r*t = 2*t*((2*c+h)*h+(c^2-r)) := by ring

theorem test_denominator (z : ℝ) (hz : 0 ≤ z) (hu : z ≤ 1/2) :
    3/4 ≤ 1-z^2 := by nlinarith

theorem test_shrinking_gap (z : ℝ) (hz : 0 < z) :
    z^2/(1-(1-4*z^2)) = 1/4 := by field_simp; ring

theorem test_scalar_witness : (4/3:ℝ)^2 + 1 = (1+(1/2)*(4/3))^2 := by norm_num

theorem test_eta_small (a τ : ℝ) (hτ : τ ≤ 1/2) : a^2/(1-τ) ≤ 2*a^2 := by
  have h : 0 < 1-τ := by linarith
  rw [div_le_iff₀ h]; nlinarith [sq_nonneg a]

theorem test_eta_square (x τ : ℝ) (ht : τ ≤ 1/2) :
    (x / sqrt (1-τ))^2 ≤ 2*x^2 := by
  rw [div_pow, Real.sq_sqrt (by linarith)]
  exact KNRem.eta_small x τ ht

theorem test_jacpos (a : ℝ) : 0 < jac a := by unfold jac; positivity

theorem test_jacsq (a : ℝ) : (jac a)^2 = 1+3*a^2+3*a^4+a^6 := by
  unfold jac
  rw [mul_pow, Real.sq_sqrt (by positivity)]
  ring

theorem test_first_lower (a : ℝ) (hl : 17/20 ≤ a) (hu : a ≤ 107/100) :
    -(2612/100) < P1 a ∧ -(1009/100) < Q1 a := by
  let v : ℝ := (107/100)^2-a^2
  have hv : 0 ≤ v := by unfold v; nlinarith
  have hv' : v ≤ 1/2 := by unfold v; nlinarith
  have ha : a^2 = (107/100)^2-v := by unfold v; ring
  obtain ⟨h2,u2,h3,u3,h4,u4,h5,u5⟩ := powers v hv hv'
  rw [toP1,toQ1,ha]
  unfold polar1 equat1
  constructor <;> linarith only [hv,h2,u2,h3,u3,h4,u4,h5,u5]

theorem test_first_upper (a : ℝ) (hl : 17/20 ≤ a) (hu : a ≤ 107/100) :
    P1 a < -(1195/100) ∧ Q1 a < -(483/100) := by
  obtain ⟨v,hv,ha⟩ := sq_shift a (17/20) (by norm_num) hl
  have hv' : v ≤ 1/2 := by nlinarith
  obtain ⟨h2,u2,h3,u3,h4,u4,h5,u5⟩ := powers v hv hv'
  rw [toP1,toQ1,ha]
  unfold polar1 equat1
  constructor <;> linarith only [hv,h2,u2,h3,u3,h4,u4,h5,u5]

theorem test_edge_value : 7/100000 < Q (ray (7073/10000)) ∧ Q (ray (7073/10000)) < 8/100000 := by
  rw [toQ,edge_square]
  unfold equat
  norm_num

theorem test_edge_square : (ray (7073/10000))^2 = (7073:ℝ)^2/(10000^2-7073^2) := by
  unfold ray
  rw [Real.sq_sqrt (by norm_num)]
  norm_num

theorem test_ray69 : (ray (69/100))^2 = 4761/5239 := by
  unfold ray
  rw [Real.sq_sqrt (by norm_num)]
  norm_num

theorem test_uniform (H : Env gp ge) (d a : ℝ) (hd : 0 < d) (hu : d ≤ 1/200)
    (hl : 17/20 ≤ a) (hr : a ≤ 107/100) :
    |gp d a - P a| < 2932/100*d ∧ |ge d a - Q a| < 1329/100*d := by
  obtain ⟨b,c,e,f⟩ := signed H d a hd hu hl hr
  constructor <;> rw [abs_lt] <;> constructor <;> linarith

theorem test_bipolar69 (H : Env gp ge) (d : ℝ) (hd : 0 < d) (hu : d ≤ 1/300) :
    0 < gp d (ray (69/100)) ∧ ge d (ray (69/100)) < 0 := by
  obtain ⟨p,q⟩ := H d _ hd (by linarith) ray69_window.1 ray69_window.2
  rw [abs_le,toP,toP1,ray69] at p
  rw [abs_le,toQ,toQ1,ray69] at q
  have k := err_linear d hd (by linarith)
  unfold polar polar1 at p
  unfold equat equat1 at q
  constructor <;> linarith

theorem test_rounded_positive (H : Env gp ge) (d : ℝ) (hd : 0 < d) (hu : d ≤ 1/1000000) :
    0 < ge d (ray (7073/10000)) := by
  have h := (signed H d (ray (7073/10000)) hd (by linarith) (by linarith [edge_window.1]) edge_window.2.le).2.2.1
  linarith [edge_value.1]

theorem test_rounded_negative (H : Env gp ge) :
    ge (1/10000) (ray (7073/10000)) < 0 := by
  have h := (signed H (1/10000) (ray (7073/10000)) (by norm_num) (by norm_num)
    (by linarith [edge_window.1]) edge_window.2.le).2.2.2
  linarith [edge_value.2]

theorem test_sharp_order (H : Env gp ge) (d a : ℝ) (hd : 0 < d) (hu : d ≤ 1/200)
    (hl : 17/20 ≤ a) (hr : a ≤ 107/100) :
    8*d < |gp d a - P a| ∧ d < |ge d a - Q a| := by
  obtain ⟨b,c,e,f⟩ := signed H d a hd hu hl hr
  constructor <;> apply lt_of_lt_of_le _ (neg_le_abs _) <;> linarith

theorem test_signed (H : Env gp ge) (d a : ℝ) (hd : 0 < d) (hu : d ≤ 1/200)
    (hl : 17/20 ≤ a) (hr : a ≤ 107/100) :
    -(2932/100)*d < gp d a - P a ∧ gp d a - P a < -(875/100)*d ∧
    -(1329/100)*d < ge d a - Q a ∧ ge d a - Q a < -(163/100)*d := by
  obtain ⟨p,q⟩ := H d a hd hu hl hr
  rw [abs_le] at p q
  obtain ⟨p1,q1⟩ := first_lower a hl hr
  obtain ⟨p2,q2⟩ := first_upper a hl hr
  have k := err_linear d hd hu
  have pl := mul_lt_mul_of_pos_left p1 hd
  have pu := mul_lt_mul_of_pos_left p2 hd
  have ql := mul_lt_mul_of_pos_left q1 hd
  have qu := mul_lt_mul_of_pos_left q2 hd
  refine ⟨?_,?_,?_,?_⟩ <;> linarith

theorem test_strict_separation (H : Env gp ge) (d a b : ℝ) (hd : 0 < d) (h : d ≤ 1/200)
    (ha2 : a ≤ 107/100) (hb1 : 17/20 ≤ b) (hza : gp d a = 0) (hzb : ge d b = 0) : a < b :=
  (all_pole_flips_below H d a hd h ha2 hza).trans (all_equator_flips_above H d b hd h hb1 hzb)

theorem test_bipolar_ray (H : Env gp ge) (d : ℝ) (hd : 0 < d) (h : d ≤ 1/200) : 0 < gp d (49/50) ∧ ge d (49/50) < 0 :=
  ⟨pole_pos H d _ hd h le_rfl (by norm_num), equator_neg H d _ hd h (by norm_num) le_rfl⟩

theorem test_remainder_uniform (H : Env gp ge) (d a : ℝ) (hd : 0 < d) (h : d ≤ 1/200) (h1 : 17/20 ≤ a) (h2 : a ≤ 107/100) :
    |gp d a - P a| ≤ 40*d ∧ |ge d a - Q a| ≤ 40*d := by
  obtain ⟨b1, b2⟩ := H d a hd h h1 h2
  have e := err_linear d hd h
  obtain ⟨v, hv, ev⟩ := sq_shift a (17/20) (by norm_num) h1
  have hv2 : v ≤ 42240/100000 := by nlinarith
  have k2 := pow_le_pow_left₀ hv hv2 2
  have k3 := pow_le_pow_left₀ hv hv2 3
  have k4 := pow_le_pow_left₀ hv hv2 4
  have k5 := pow_le_pow_left₀ hv hv2 5
  have n2 := pow_nonneg hv 2
  have n3 := pow_nonneg hv 3
  have n4 := pow_nonneg hv 4
  have n5 := pow_nonneg hv 5
  have p : |P1 a| ≤ 36 := by
    have : P1 a = -1019/2772 - 9487/2268*(a^2) - 34933/2835*(a^2)^2 - 2381/270*(a^2)^3 + 3256/945*(a^2)^4 + 1031/810*(a^2)^5 := by
      unfold P1 E0 E2; ring
    rw [this, ev, abs_le]; constructor <;> nlinarith
  have q : |Q1 a| ≤ 36 := by
    have : Q1 a = -1019/2772 - 4945/2268*(a^2) - 9833/2268*(a^2)^2 - 269/108*(a^2)^3 + 689/756*(a^2)^4 + 3679/11340*(a^2)^5 := by
      unfold Q1 E0 E2; ring
    rw [this, ev, abs_le]; constructor <;> nlinarith
  rw [abs_le] at b1 b2 p q
  constructor <;> rw [abs_le] <;> constructor <;> nlinarith

theorem test_log_two_hundred : log 200 ≤ 53269/10000 := by
  have e : (200:ℝ) = 2^8 * (200/256) := by norm_num
  have h1 : log (200/256:ℝ) ≤ 200/256 - 1 := Real.log_le_sub_one_of_pos (by norm_num)
  rw [e, Real.log_mul (by norm_num) (by norm_num), Real.log_pow]
  have := Real.log_two_lt_d9
  push_cast; norm_num at h1 ⊢; linarith

theorem test_massive_mode_negative (σ s α m w n : ℝ) (hσ : s ≤ σ) (hs : α/2 ≤ s) (hα : 0 ≤ α) (hm : m ≤ 1/2)
    (hw : 0 ≤ w) (hn : 0 ≤ n) : -((σ-m*α)*n*w) ≤ 0 := by
  have : 0 ≤ σ - m*α := by nlinarith
  have := mul_nonneg (mul_nonneg this hn) hw
  linarith

theorem test_magnetic_sign (F C d : ℝ) (hF : F < 0) (hC : 0 < C) (hd : 0 < d) (h : d < -F/C) : d^10*(F + C*d) < 0 := by
  rw [lt_div_iff₀ hC] at h
  exact mul_neg_of_pos_of_neg (by positivity) (by linarith)

end Test
