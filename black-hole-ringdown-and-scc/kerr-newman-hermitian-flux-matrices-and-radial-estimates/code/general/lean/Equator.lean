import Spectrum
namespace KN
noncomputable section
set_option maxHeartbeats 3000000
-- p=1/(2Q), k=z-m, y=2Q²z/(1-Q²).
def diagS (p l k y : ℝ) :=
  y^2*(p-l)+y*k*(10*p-2*l)+(l-3*p)*(l^2-9*p^2+2-4*k^2)
def upperS (p l k y : ℝ) :=
  y^3+y*(-l^2+2*l*p+3*p^2)+2*k*(l-3*p)^2
def lowerS (p l k y : ℝ) :=
  y^3+6*y^2*k+y*(-l^2+2*l*p+12*k^2+19*p^2-4)+4*k*(-l^2+2*k^2+9*p^2-2)

theorem equatorial_norm (p l k y : ℝ) :
    diagS p l k y ^ 2 - upperS p l k y * lowerS p l k y =
    angN p l (l^2-2*y*k-y^2) ((4*p^2-1)*y^2) := by
  unfold diagS upperS lowerS angN
  ring

theorem equatorial_K {Q : ℝ} (hd : 1-Q^2 ≠ 0) (l z m : ℝ) :
    l^2-2*coupling Q z*(z-m)-(coupling Q z)^2 = K Q l z m := by
  unfold coupling K
  field_simp
  ring

theorem equatorial_F {Q : ℝ} (hq : Q ≠ 0) (hd : 1-Q^2 ≠ 0) (z : ℝ) :
    (4*(1/(2*Q))^2-1)*(coupling Q z)^2 = 4*Q^2*z^2/(1-Q^2) := by
  unfold coupling
  field_simp
  ring

theorem equatorial_N {Q : ℝ} (hq : Q ≠ 0) (hd : 1-Q^2 ≠ 0) (l z m : ℝ) :
    diagS (1/(2*Q)) l (z-m) (coupling Q z)^2 -
    upperS (1/(2*Q)) l (z-m) (coupling Q z) * lowerS (1/(2*Q)) l (z-m) (coupling Q z)
      = N Q l z m := by
  rw [equatorial_norm,equatorial_K hd,equatorial_F hq hd]
  rfl

theorem reflected_first (a b c x y : ℝ) :
    a*(a*x+b*y)+b*(-c*x-a*y) = (a^2-b*c)*x := by ring

theorem reflected_second (a b c x y : ℝ) :
    -c*(a*x+b*y)-a*(-c*x-a*y) = (a^2-b*c)*y := by ring

theorem reflected_square {a b c x y e : ℝ} (hn : x ≠ 0 ∨ y ≠ 0)
    (h1 : a*x+b*y=e*x) (h2 : -c*x-a*y=e*y) : a^2-b*c=e^2 := by
  rcases hn with hx | hy
  · apply mul_right_cancel₀ hx
    rw [← reflected_first a b c x y,h1,h2]
    linear_combination e*h1
  · apply mul_right_cancel₀ hy
    rw [← reflected_second a b c x y,h1,h2]
    linear_combination e*h2

def reflectedLine (Q l z m : ℝ) : Prop :=
  let p := 1/(2*Q)
  let k := z-m
  let y := coupling Q z
  ∃ x v e : ℝ, (x ≠ 0 ∨ v ≠ 0) ∧
    diagS p l k y*x+upperS p l k y*v=e*x ∧
    -lowerS p l k y*x-diagS p l k y*v=e*v

theorem reflected_N_square {Q l z m : ℝ} (hq : Q ≠ 0) (hd : 1-Q^2 ≠ 0)
    (h : reflectedLine Q l z m) : ∃ t : ℝ, N Q l z m = t^2 := by
  obtain ⟨x,v,e,hn,h1,h2⟩ := h
  exact ⟨e, (equatorial_N hq hd l z m).symm.trans (reflected_square hn h1 h2)⟩

theorem reflected_c_positive {Q l a w m : ℝ} (ha : a^2+Q^2 < 1) (hq : Q ≠ 0)
    (hw : w ≠ 0) (h : reflectedLine Q l (a*w) m) : 0 < fluxC Q l a w m := by
  obtain ⟨t,ht⟩ := reflected_N_square hq (charge_gap ha).ne' h
  unfold fluxC
  rw [ht]
  positivity

theorem all_m_signed_conclusion {Q l a w m r : ℝ} (ha : a^2+Q^2 < 1) (hq : Q ≠ 0)
    (hw : w ≠ 0) (h : reflectedLine Q l (a*w) m) (hr : horizon a Q < r)
    (hs : w*(w-m*freq a Q) ≤ 0) :
    0 < fluxC Q l a w m ∧ physicalDet Q l a w m r < 0 ∧
    0 < K Q l (a*w) m ∧ w*skew a Q m w r < 0 ∧
    (pot a Q m w (K Q l (a*w) m) r = 0 →
      deriv (pot a Q m w (K Q l (a*w) m)) r ≠ 0) := by
  have hc := reflected_c_positive ha hq hw h
  have hd := delta_positive (subext_sq ha) (subext_sqrt ha).le hr
  refine ⟨hc, ?_, super_K_pos ha hq hw hs l, no_stationary_physical ha hw hs hr,
    no_double_root ha hq hw hs hr l⟩
  rw [← neg_pos, all_m_determinant hq (charge_gap ha).ne']
  positivity
theorem unrestricted_counterexample :
    fluxC (1/2) 2 (1/2) 2 1 = -811/5832 := by
  norm_num [fluxC, N, angN, K]

theorem counterexample_excludes_line : ¬ reflectedLine (1/2) 2 ((1/2)*2) 1 := by
  intro h
  have hp := reflected_c_positive (Q := 1/2) (l := 2) (a := 1/2) (w := 2) (m := 1)
    (by norm_num) (by norm_num) (by norm_num) h
  rw [unrestricted_counterexample] at hp
  norm_num at hp

end
end KN
