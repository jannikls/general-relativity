import Bubble
import Orbit
open Real
namespace Lift
noncomputable section

def quartic (V K L N : ℝ) :=
  V*L^3 - (V*N)^2/4 - K^3*N - 3*V*K*L*N/2 + 3*K^2*L^2/4

theorem gh_discriminant (V K L N : ℝ) :
    V^2*quartic V K L N = (K^2+V*L)^3-(N*V^2+3*V*K*L+2*K^3)^2/4 := by
  unfold quartic; ring

theorem gh_z (g u v : ℝ) (hg : 0 < g) (hu : 0 < u) (hv : 0 < v) :
    0 < (-g-u-v)^2+(u-v)*(v-u) := by
  rw [show (-g-u-v)^2+(u-v)*(v-u) = (g+2*u)*(g+2*v) by ring]
  positivity

theorem gh_expansion (g y u v : ℝ) :
    quartic (u-v) (-g-u-v) (v-u) (g*y^2-u-v) =
    g^4*y^2+g^3*(3*y^2-1)*(u+v)+g^2*(y^4+18*y^2-15)*u*v/2
    -g^2*(y^2-3)^2*(u^2+v^2)/4+4*g*(y^2-3)*(u^2*v+v^2*u)-16*u^2*v^2 := by
  unfold quartic; ring

theorem bubble_residue (g y v : ℝ) :
    -g^2*(y^2-3)^2/4+4*g*(y^2-3)*v-16*v^2 = -(g*(y^2-3)-8*v)^2/4 := by ring

theorem bubble_distance (g y c : ℝ) (_hg : 0 < g) (hy : 3 < y^2)
    (hc : c = 4/(g*(y^2-3))) : g*(y^2-3)-8*(1/(2*c)) = 0 := by
  have : 0 < y^2-3 := by linarith
  rw [hc]; field_simp; ring

theorem physical_spin (g y c : ℝ) (hg : g^2*y = 1) (_hy : 3 < y^2)
    (hc : c = 4/(g*(y^2-3))) : 2/c^2 = Bubble.spin y := by
  have hn : y ≠ 0 := by intro h; rw [h] at hg; norm_num at hg
  rw [hc, div_pow]
  unfold Bubble.spin
  rw [mul_pow, show g^2 = 1/y by exact (eq_div_iff hn).mpr hg]
  field_simp; norm_num

theorem physical_distance : (4*√(7/4:ℝ)/((7/4)^2-3))^2 = 7168 := by
  rw [div_pow, mul_pow, sq_sqrt (by norm_num)]; norm_num

theorem bps_squares (r x M D j a b c : ℝ) (hm : 2*M = a*b+a*c+b*c-1)
    (hd : D^2 = M^2+j*(a*b*c-(a+b+c))-j^2) :
    (1+a^2)*((r^2-x^2+2*M*r+2*D*x+2*j*a)^2-Bubble.W r x M D j (a+b+c)) =
    4*((D*r+(M+j*a)*x)^2+
      (a*((M+j*a)*r+D*x)-(1+a^2)*j*(r-1))^2) := by
  have h := Bubble.pair_gap a b c M j D hm hd
  unfold Bubble.W
  linear_combination 4*(r^2-x^2)*h

theorem bps_nut (M D j a b c : ℝ) (hm : 2*M = a*b+a*c+b*c-1)
    (hd : D^2 = M^2+j*(a*b*c-(a+b+c))-j^2) (hp : 0 < M)
    (hw : ∀ r x : ℝ, 1 < r → x^2 = 1 → 0 < Bubble.W r x M D j (a+b+c)) :
    |D| ≤ M+j*a := by
  have side (x : ℝ) (hx : x^2 = 1) : 0 ≤ 2*M+2*D*x+2*j*a := by
    have hh : ∀ r : ℝ, 1 < r → 0 < (Orbit.X r x 0 M D 0 + 2*j*a)^2 := by
      intro r hr
      have hs := bps_squares r x M D j a b c hm hd
      have hi := mul_pos (by positivity : 0 < 1+a^2) (hw r x hr hx)
      have ht : 0 ≤ (1+a^2)*((r^2-x^2+2*M*r+2*D*x+2*j*a)^2-Bubble.W r x M D j (a+b+c)) := by
        rw [hs]; positivity
      have h' := nonneg_of_mul_nonneg_right ht (by positivity)
      unfold Orbit.X; ring_nf at h' ⊢
      linarith [hw r x hr hx]
    by_contra! h
    let L := 2*D*x+2*j*a
    let R := |L|+2
    have hr : 1 < R := by unfold R; linarith [abs_nonneg L]
    let F (r : ℝ) := Orbit.X r x 0 M D 0 + 2*j*a
    have h1 : F 1 < 0 := by unfold F Orbit.X; linarith
    have h2 : 0 < F R := by
      have hh' : -R+2 ≤ L := by unfold R; linarith [neg_le_abs L]
      unfold L at hh'
      unfold F Orbit.X; nlinarith
    have hc : ContinuousOn F (Set.Icc 1 R) := by unfold F Orbit.X; fun_prop
    obtain ⟨r,hrr,he⟩ := intermediate_value_Icc hr.le hc (show (0:ℝ) ∈ Set.Icc _ _ from ⟨h1.le,h2.le⟩)
    have ht : 1 < r := lt_of_le_of_ne hrr.1 (by intro eq; subst r; exact h1.ne he)
    have hlt : 0 < (F r)^2 := hh r ht
    rw [he] at hlt; norm_num at hlt
  rw [abs_le]
  constructor <;> linarith [side 1 (by norm_num),side (-1) (by norm_num)]

theorem bps_sector (a b c M j D : ℝ) (hab : a ≤ b) (hbc : b ≤ c)
    (hm : 2*M = a*b+a*c+b*c-1) (hj : 0 < j) (hp : 0 < M)
    (hd : D^2 = M^2+j*(a*b*c-(a+b+c))-j^2)
    (hw : ∀ r x : ℝ, 1 < r → x^2 = 1 → 0 < Bubble.W r x M D j (a+b+c)) :
    0 ≤ b+c := by
  have hn := bps_nut M D j a b c hm hd hp hw
  have hm' : 2*M = c*a+c*b+a*b-1 := by linarith
  have hd' : D^2 = M^2+j*(c*a*b-(c+a+b))-j^2 := by linarith
  have hw' : ∀ r x : ℝ, 1 < r → x^2 = 1 → 0 < Bubble.W r x M D j (c+a+b) := by
    rw [show c+a+b = a+b+c by ring]; exact hw
  have hn' := bps_nut M D j c a b hm' hd' hp hw'
  have hg := Bubble.pair_required c a b M j D hm' hj hd' hn'
  by_contra! hs
  have := Bubble.outer_exclusion a b c M j hab hbc hs hm hg
  linarith [abs_nonneg D]

theorem spin_from_pairing (a b P C : ℝ) (ha : 0 < a) (hb : 0 < b) :
    4*a*b*P/(a^2+b^2-2*a*b*C) = 4*P/(a/b+1/(a/b)-2*C) := by
  have h : a/b+1/(a/b)-2*C = (a^2+b^2-2*a*b*C)/(a*b) := by field_simp
  rw [h, div_div_eq_mul_div]; ring

theorem bps_strict (a b c x : ℝ) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c)
    (hs : a+b+c < π) (hx : 0 < x) :
    4*(sin a*sin b*sin c)/(x+1/x-2*cos (a+b+c)) < 3*√3/8 := by
  have hv : 0 < sin (c/2) := sin_pos_of_pos_of_lt_pi (by linarith) (by linarith)
  have cv : 0 < cos (c/2) := cos_pos_of_mem_Ioo ⟨by linarith, by linarith⟩
  have su : 0 < sin ((a+b)/2) := sin_pos_of_pos_of_lt_pi (by linarith) (by linarith)
  have sp : 0 < sin ((a+b+c)/2) := sin_pos_of_pos_of_lt_pi (by linarith) (by linarith)
  have cp : 0 < cos ((a+b+c)/2) := cos_pos_of_mem_Ioo ⟨by linarith, by linarith⟩
  have h1 : sin ((a+b)/2) < sin ((a+b+c)/2)*cos (c/2) := by
    have t : sin ((a+b)/2) = sin ((a+b+c)/2)*cos (c/2) - cos ((a+b+c)/2)*sin (c/2) := by
      rw [← sin_sub]; congr 1; ring
    linarith [mul_pos cp hv]
  have h2 : sin a*sin b < (sin ((a+b+c)/2)*cos (c/2))^2 := by
    nlinarith [MB.sin_prod_le a b]
  have h3 := MB.bps_trig (c/2) hv
  have h4 : 4*(sin a*sin b*sin c) < 3*√3/8*(4*sin ((a+b+c)/2)^2) := by
    have h5 := mul_lt_mul_of_pos_right h2 (by positivity : 0 < 2*sin (c/2)*cos (c/2))
    have h6 := mul_le_mul_of_nonneg_left h3 (sq_nonneg (sin ((a+b+c)/2)))
    rw [show sin c = 2*sin (c/2)*cos (c/2) by rw [← sin_two_mul]; congr 1; ring]
    linarith
  have hx2 : 2 ≤ x+1/x := by
    have : x+1/x-2 = (x-1)^2/x := by field_simp; ring
    have := div_nonneg (sq_nonneg (x-1)) hx.le; linarith
  have hden : 4*sin ((a+b+c)/2)^2 ≤ x+1/x-2*cos (a+b+c) := by
    have := cos_two_mul ((a+b+c)/2)
    rw [show 2*((a+b+c)/2) = a+b+c by ring] at this
    linarith [sin_sq_add_cos_sq ((a+b+c)/2)]
  rw [div_lt_iff₀ (lt_of_lt_of_le (by positivity) hden)]
  exact h4.trans_le (mul_le_mul_of_nonneg_left hden (by positivity))

end
end Lift

namespace Lift
theorem physical_field (g y r x : ℝ) (hg : g^2*y = 1) (hr : 0 < r+x) (hx : 0 < r-x)
    (u v : ℝ) (hu : u = g*(y^2-3)/(4*(r+x))) (hv : v = g*(y^2-3)/(4*(r-x))) :
    (r^2-x^2)^2*quartic (u-v) (-g-u-v) (v-u) (g*y^2-u-v) =
    Bubble.W r x (Bubble.mass y) 0 (Bubble.spin y) (3*Bubble.cotPhi y) := by
  have hn : y ≠ 0 := by intro h; rw [h] at hg; norm_num at hg
  rw [gh_expansion, hu,hv]
  have hg4 : g^4 = 1/y^2 := by rw [show g^4 = (g^2)^2 by ring,
    show g^2 = 1/y by exact (eq_div_iff hn).mpr hg, div_pow, one_pow]
  unfold Bubble.W Bubble.mass Bubble.spin Bubble.cotPhi
  rw [show r^2-x^2 = (r+x)*(r-x) by ring]
  field_simp
  ring_nf
  simp only [hg4]
  field_simp
  ring

end Lift
