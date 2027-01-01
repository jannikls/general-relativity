import Equator
open Filter Topology
namespace KN
noncomputable section
set_option maxHeartbeats 3000000
-- Write lambda = ±(3/(2Q)+Qe), z-m=k, y=Q²j.
def chart (E Q : ℝ) := 2*E/(Real.sqrt (9+4*Q^2*E)+3)
def branch (E Q : ℝ) := 3/(2*Q)+Q*chart E Q

def plusPoly (Q e k j : ℝ) :=
  let d := Q^2*j^2*(-1-Q^2*e)+j*k*(2-2*Q^2*e)+e*(3*e+Q^2*e^2+2-4*k^2)
  let b := Q^4*j^3+j*(-2*e-Q^2*e^2)+2*k*e^2
  let c := Q^6*j^3+6*Q^4*j^2*k+j*(4+Q^2*(-2*e-Q^2*e^2+12*k^2-4))+
    4*k*(-3*e-Q^2*e^2+2*k^2-2)
  d^2-b*c

def minusPoly (Q e k j : ℝ) :=
  let d := Q^4*j^2*(2+Q^2*e)+Q^2*j*k*(8+2*Q^2*e)+(-3-Q^2*e)*(3*e+Q^2*e^2+2-4*k^2)
  let b := Q^8*j^3+Q^2*j*(-3-4*Q^2*e-Q^4*e^2)+2*k*(3+Q^2*e)^2
  let c := Q^6*j^3+6*Q^4*j^2*k+j*(1+Q^2*(-4*e-Q^2*e^2+12*k^2-4))+
    4*k*(-3*e-Q^2*e^2+2*k^2-2)
  d^2-b*c

theorem chart_zero (E : ℝ) : chart E 0 = E/3 := by
  have h : Real.sqrt 9 = 3 := by norm_num
  unfold chart
  simp only [ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, mul_zero,zero_mul,add_zero,h]
  ring

theorem chart_continuous (E : ℝ) : Continuous (chart E) := by
  unfold chart
  apply Continuous.div₀ (by fun_prop) (by fun_prop)
  intro x
  positivity

theorem chart_holds {Q : ℝ} (E : ℝ) (hx : 0 ≤ 9+4*Q^2*E) (hq : Q ≠ 0) :
    (branch E Q)^2-(3/(2*Q))^2 = E := by
  unfold branch
  rw [spin_parameter _ _ hq]
  unfold chart
  have hp : Real.sqrt (9+4*Q^2*E)+3 ≠ 0 := by positivity
  have hh := Real.sq_sqrt hx
  generalize Real.sqrt (9+4*Q^2*E) = t at *
  field_simp
  linear_combination -E * hh

theorem plus_reduction {Q : ℝ} (hq : Q ≠ 0) (e k j : ℝ) :
    angN (1/(2*Q)) (3/(2*Q)+Q*e)
      ((3/(2*Q)+Q*e)^2-2*(Q^2*j)*k-(Q^2*j)^2) ((4*(1/(2*Q))^2-1)*(Q^2*j)^2)
    = Q^2*plusPoly Q e k j := by
  rw [← equatorial_norm]
  unfold diagS upperS lowerS plusPoly
  field_simp
  ring

theorem minus_reduction {Q : ℝ} (hq : Q ≠ 0) (e k j : ℝ) :
    Q^2*angN (1/(2*Q)) (-(3/(2*Q)+Q*e))
      ((-(3/(2*Q)+Q*e))^2-2*(Q^2*j)*k-(Q^2*j)^2) ((4*(1/(2*Q))^2-1)*(Q^2*j)^2)
    = minusPoly Q e k j := by
  rw [← equatorial_norm]
  unfold diagS upperS lowerS minusPoly
  field_simp
  ring

theorem plus_scaled {Q : ℝ} (hq : Q ≠ 0) (hd : 1-Q^2 ≠ 0) (E a w m : ℝ) :
    72*fluxC Q (branch E Q) a w m/Q^2 =
    144*w^2+9*plusPoly Q (chart E Q) (a*w-m) (2*(a*w)/(1-Q^2)) := by
  unfold fluxC N
  rw [← equatorial_K hd, ← equatorial_F hq hd]
  rw [show coupling Q (a*w) = Q^2*(2*(a*w)/(1-Q^2)) by unfold coupling; ring]
  unfold branch
  rw [plus_reduction hq]
  field_simp
  ring

theorem minus_scaled {Q : ℝ} (hq : Q ≠ 0) (hd : 1-Q^2 ≠ 0) (E z m : ℝ) :
    Q^2*N Q (-(branch E Q)) z m/9 =
    minusPoly Q (chart E Q) (z-m) (2*z/(1-Q^2))/9 := by
  unfold N
  rw [← equatorial_K hd, ← equatorial_F hq hd]
  rw [show coupling Q z = Q^2*(2*z/(1-Q^2)) by unfold coupling; ring]
  unfold branch
  rw [minus_reduction hq]

theorem spin2_value (E z m : ℝ) : 9*plusPoly 0 (E/3) (z-m) (2*z) =
    E^2*(E+2)^2-8*E*((z^2-m*z)*(5*E+6)-12*z^2)+144*(z^2-m*z)^2 := by
  unfold plusPoly
  ring

theorem spin1_value (E z m : ℝ) : minusPoly 0 (E/3) (z-m) (2*z)/9 =
    (E+2)^2-4*(z^2-m*z) := by
  unfold minusPoly
  ring

theorem near_zero_regular : ∀ᶠ Q : ℝ in 𝓝[≠] (0:ℝ), Q ≠ 0 ∧ 1-Q^2 ≠ 0 := by
  have he : ∀ᶠ Q : ℝ in 𝓝 (0:ℝ), 1-Q^2 ≠ 0 :=
    (show ContinuousAt (fun Q : ℝ => 1-Q^2) 0 by fun_prop).eventually_ne (by norm_num)
  exact (show ∀ᶠ Q : ℝ in 𝓝[≠] (0:ℝ), Q ≠ 0 from self_mem_nhdsWithin).and (he.filter_mono nhdsWithin_le_nhds)

theorem plus_at_zero {u v : ℝ → ℝ} (hu : ContinuousAt u 0) (hv : ContinuousAt v 0) (w k : ℝ) :
    ContinuousAt (fun x => 144*w^2+9*plusPoly x (u x) k (v x)) 0 := by
  unfold plusPoly
  dsimp only
  fun_prop

theorem minus_at_zero {u v : ℝ → ℝ} (hu : ContinuousAt u 0) (hv : ContinuousAt v 0) (k : ℝ) :
    ContinuousAt (fun x => minusPoly x (u x) k (v x)/9) 0 := by
  unfold minusPoly
  dsimp only
  fun_prop

theorem kerr_spin2 (E a w m : ℝ) :
    Tendsto (fun Q => 72*fluxC Q (branch E Q) a w m/Q^2) (𝓝[≠] (0:ℝ))
      (𝓝 (E^2*(E+2)^2 - 8*E*(((a*w)^2-m*(a*w))*(5*E+6)-12*(a*w)^2) +
        144*((a*w)^2-m*(a*w))^2 + 144*w^2)) := by
  let f := fun Q => 144*w^2+9*plusPoly Q (chart E Q) (a*w-m) (2*(a*w)/(1-Q^2))
  have ch := chart_continuous E
  have hj : ContinuousAt (fun Q : ℝ => 2*(a*w)/(1-Q^2)) 0 := by fun_prop (disch := norm_num)
  have hf : ContinuousAt f 0 := plus_at_zero ch.continuousAt hj w (a*w-m)
  have he := hf.continuousWithinAt (s := {0}ᶜ)
  change Tendsto f (𝓝[≠] (0:ℝ)) (𝓝 (f 0)) at he
  have hz : f 0 = 144*w^2+9*plusPoly 0 (E/3) (a*w-m) (2*(a*w)) := by simp [f,chart_zero]
  rw [hz, spin2_value,add_comm (144*w^2)] at he
  exact he.congr' (near_zero_regular.mono fun _ h => (plus_scaled h.1 h.2 E a w m).symm)

theorem kerr_spin1 (E z m : ℝ) :
    Tendsto (fun Q => Q^2*N Q (-(branch E Q)) z m/9) (𝓝[≠] (0:ℝ))
      (𝓝 ((E+2)^2-4*(z^2-m*z))) := by
  let f := fun Q => minusPoly Q (chart E Q) (z-m) (2*z/(1-Q^2))/9
  have ch := chart_continuous E
  have hj : ContinuousAt (fun Q : ℝ => 2*z/(1-Q^2)) 0 := by fun_prop (disch := norm_num)
  have hf : ContinuousAt f 0 := minus_at_zero ch.continuousAt hj (z-m)
  have he := hf.continuousWithinAt (s := {0}ᶜ)
  change Tendsto f (𝓝[≠] (0:ℝ)) (𝓝 (f 0)) at he
  have hz : f 0 = minusPoly 0 (E/3) (z-m) (2*z)/9 := by simp [f,chart_zero]
  rw [hz,spin1_value] at he
  exact he.congr' (near_zero_regular.mono fun _ h => (minus_scaled h.1 h.2 E z m).symm)
end
end KN
