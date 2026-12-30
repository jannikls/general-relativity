import Certificates
open Filter Metric Set DSZ
open scoped Topology

namespace Test0
theorem no_local_C4 {h E : ℝ → ℝ} {A lam : ℝ}
    (bound : 8 < A) (hl : lam < 2)
    (he : Tendsto E (𝓝[>] 0) (𝓝 1))
    (ha : Tendsto (fun x => (x ^ (2-lam) * E x) * iteratedDeriv 4 h (18/13-x))
      (𝓝[>] 0) (𝓝 A)) {U : Set ℝ} (hu : IsOpen U) (haU : 18/13 ∈ U) :
    ¬ ContDiffOn ℝ 4 h U := by
  intro hc
  have hw : ContinuousOn (iteratedDerivWithin 4 h U) U :=
    hc.continuousOn_iteratedDerivWithin (by norm_num) hu.uniqueDiffOn
  have hf : ContinuousOn (iteratedDeriv 4 h) U :=
    hw.congr (iteratedDerivWithin_of_isOpen hu).symm
  have ht := (hf _ haU).continuousAt (hu.mem_nhds haU)
  have hs : Tendsto (fun x : ℝ => 18/13-x) (𝓝[>] 0) (𝓝 (18/13)) := by
    simpa using (tendsto_const_nhds (x := (18:ℝ)/13)).sub
      (show Tendsto (fun x : ℝ => x) (𝓝[>] 0) (𝓝 0) from nhdsWithin_le_nhds)
  exact (table_exclusion (w := fun x => iteratedDeriv 4 h (18/13-x)) bound hl he ha)
    ⟨_, ht.tendsto.comp hs⟩
end Test0

namespace Test1
theorem first_resonance_obstruction (h p : ℝ) (hs : p ≤ -11/50)
    (hp : p*(1536*h-85) = 3*h*(5-512*h))
    (hf : h*resonancePoly h = 0) : False := by
  have hd : 0 < 1536*h-85 := by
    by_contra! hle
    nlinarith [sq_nonneg (h-1/20), mul_nonneg (show 0 ≤ -11/50-p by linarith)
      (show 0 ≤ 85-1536*h by linarith)]
  have hh : 11/200 < h := by linarith
  have hz : resonancePoly h = 0 :=
    (mul_eq_zero.mp hf).resolve_left (by linarith)
  have hc : resonancePoly h > 0 := by
    by_cases hr : h ≤ 9/100
    · let x := h-11/200
      let y := 9/100-h
      have hx : 0 < x := by unfold x; linarith
      have hy : 0 ≤ y := by unfold y; linarith
      have e : (390625*(7/200)^4)*resonancePoly h =
          5177465699701*x^4+72271578317908*x^3*y+250282325773374*x^2*y^2+
          214770254856532*x*y^3+51159140170741*y^4 := by
        unfold x y resonancePoly
        ring
      have hu : 0 < (390625*(7/200)^4)*resonancePoly h := by
        rw [e]
        positivity
      linarith
    · have hhi : 11/100 < h := by
        by_contra! hle
        nlinarith [mul_nonneg (show 0 ≤ -11/50-p by linarith) hd.le,
          mul_nonneg (show 0 ≤ h-9/100 by linarith) (show 0 ≤ 11/100-h by linarith)]
      let t := h-11/100
      have ht : 0 < t := by unfold t; linarith
      have e : resonancePoly h =
          33397665693696*t^4+200675904454656/25*t^3+335204554899456/625*t^2+
          142468784526336/15625*t+15607853188981/390625 := by
        unfold t resonancePoly
        ring
      rw [e]
      positivity
  linarith
end Test1

namespace Test2
theorem zero_slope_obstruction (h p P q : ℝ) (hs : p ≤ -11/50)
    (hp : (4*h-P)*(192*(h+p)) = 35*p) (hz : 7/2-64*P = 0)
    (hg : 7*p/64+63*q/128 = P*(2*h+3*p+9*q)) : False := by
  have ht : P = 7/128 := by linarith
  rw [ht] at hg hp
  have he : p = -2*h := by linarith
  have hh : 11/100 ≤ h := by linarith
  rw [he] at hp
  nlinarith [mul_nonneg (show 0 ≤ h by linarith) (show 0 ≤ h-11/100 by linarith)]
end Test2

namespace Test3
theorem origin_sign (h p : ℝ) :
    (7*p*(13*h+18*p)+768*h*(2*h^2-5*h*p-3*p^2)) -
    (7*p*(13*h+18*p)-768*h*(2*h^2+5*h*p+3*p^2)) = 3072*h^3 := by
  ring
end Test3

namespace Test4
theorem zero_indicial_obstruction (h p P q : ℝ) (hh : 1/5 ≤ h)
    (hp : (4*h-P)*(192*(h+p)) = 35*p) (hz : 7/2-64*P = 0)
    (hg : 7*p/64+63*q/128 = P*(2*h+3*p+9*q)) : False := by
  have ht : P = 7/128 := by linarith
  rw [ht] at hg hp
  have he : p = -2*h := by linarith
  rw [he] at hp
  nlinarith [mul_nonneg (show 0 ≤ h by linarith) (show 0 ≤ h-1/5 by linarith)]
end Test4

namespace Test5
theorem printed_residue (h p q : ℝ) (ht : 16*p+13*h ≠ 0) :
    B (18/13) h p q = e2 h p q := by
  have ht' : 3*h+(3+(18:ℝ)/13/2)*p = 3/13*(16*p+13*h) := by ring
  unfold B e2
  rw [ht']
  simp only [div_eq_mul_inv, mul_inv_rev]
  linear_combination
    -(((21+(18:ℝ)/13)*p/192 + (756-18/13*(312+41*(18/13)))*q/1536) *
      768 / (13*(18/13)*(18/13-6))) * (mul_inv_cancel₀ ht)
end Test5

namespace Test6
theorem vacuity {q v : ℝ → ℝ} {a L R : ℝ} (hr : 0 < R)
    (hd : ∀ t ∈ Ioo 0 R, HasDerivAt q (v t) t)
    (hq : Tendsto q (𝓝[>] 0) (𝓝 L))
    (hb : Tendsto (fun t => t * v t) (𝓝[>] 0) (𝓝 a)) : a = 0 := by
  by_contra hn
  have ha := abs_pos.mpr hn
  obtain ⟨d,hd0,hδ⟩ := Metric.tendsto_nhdsWithin_nhds.mp hq (|a|/8) (by positivity)
  obtain ⟨e,he0,hε⟩ := Metric.tendsto_nhdsWithin_nhds.mp hb (|a|/2) (by positivity)
  let x := min R (min d e) / 3
  have hx : 0 < x := by unfold x; positivity
  have hxR : 2*x < R := by unfold x; linarith [min_le_left R (min d e)]
  have hxd : 2*x < d := by
    unfold x
    linarith [min_le_right R (min d e), min_le_left d e]
  have hxe : 2*x < e := by
    unfold x
    linarith [min_le_right R (min d e), min_le_right d e]
  have hsub : Icc x (2*x) ⊆ Ioo 0 R :=
    fun t ht => ⟨hx.trans_le ht.1, ht.2.trans_lt hxR⟩
  have hc : ContinuousOn q (Icc x (2*x)) :=
    fun t ht => (hd t (hsub ht)).continuousAt.continuousWithinAt
  obtain ⟨c, hcm, hs⟩ := exists_hasDerivAt_eq_slope q v (show x < 2*x by linarith) hc
    (fun t ht => hd t (hsub (Ioo_subset_Icc_self ht)))
  have hc0 := hx.trans hcm.1
  have h1 := hδ (show x ∈ Ioi 0 from hx) (by rw [Real.dist_eq, sub_zero, abs_of_pos hx]; linarith)
  have h2 := hδ (show 2*x ∈ Ioi 0 by exact mul_pos (show (0:ℝ) < 2 by positivity) hx)
    (by rw [Real.dist_eq, sub_zero, abs_of_pos (by positivity)]; exact hxd)
  have h3 := hε (show c ∈ Ioi 0 from hc0)
    (by rw [Real.dist_eq, sub_zero, abs_of_pos hc0]; exact hcm.2.trans hxe)
  simp only [Real.dist_eq, abs_lt] at h1 h2 h3
  rw [show 2*x-x = x by ring, eq_div_iff hx.ne'] at hs
  have hv : |v c| * x < |a|/4 := by
    rw [← abs_of_pos hx, ← abs_mul, hs, abs_lt]
    constructor <;> linarith
  have hc' : |c * v c| < |a|/2 := by
    rw [abs_mul, abs_of_pos hc0]
    nlinarith [mul_le_mul_of_nonneg_right hcm.2.le (abs_nonneg (v c))]
  rcases le_total a 0 with h|h
  · rw [abs_of_nonpos h] at h3 hc'
    linarith [(abs_lt.mp hc').1]
  · rw [abs_of_nonneg h] at h3 hc'
    linarith [(abs_lt.mp hc').2]
end Test6

namespace Test7
theorem dsz_vacuity {q v : ℝ → ℝ} {h p Q R : ℝ} (hr : 0 < R)
    (ht : 16*p+13*h ≠ 0)
    (hd : ∀ t ∈ Ioo 0 R, HasDerivAt q (v t) t)
    (hq : Tendsto q (𝓝[>] 0) (𝓝 Q))
    (hb : Tendsto (fun t => t * v t) (𝓝[>] 0) (𝓝 (B (18/13) h p Q))) :
    e2 h p Q = 0 := by
  rw [← printed_residue h p Q ht]
  exact vacuity hr hd hq hb
end Test7

namespace Test8
theorem positive_obstruction {w I : ℝ → ℝ} {A : ℝ}
    (hI : Tendsto I (𝓝[>] 0) (𝓝 0)) (ha : 0 < A)
    (hw : Tendsto (fun x => I x * w x) (𝓝[>] 0) (𝓝 A)) :
    ¬ ∃ L, Tendsto w (𝓝[>] 0) (𝓝 L) := by
  rintro ⟨L, hl⟩
  have he := tendsto_nhds_unique hw (hI.mul hl)
  rw [zero_mul] at he
  exact ha.ne' he
end Test8

namespace Test9
theorem table_exclusion {w E : ℝ → ℝ} {A lam : ℝ}
    (bound : 8 < A) (hl : lam < 2)
    (he : Tendsto E (𝓝[>] 0) (𝓝 1))
    (ha : Tendsto (fun x => (x ^ (2-lam) * E x) * w x) (𝓝[>] 0) (𝓝 A)) :
    ¬ ∃ L, Tendsto w (𝓝[>] 0) (𝓝 L) := by
  have hx : Tendsto (fun x : ℝ => x ^ (2-lam)) (𝓝[>] 0) (𝓝 0) := by
    have hc : ContinuousAt (fun x : ℝ => x ^ (2-lam)) 0 :=
      continuousAt_id.rpow_const (Or.inr (by linarith))
    have ht := hc.continuousWithinAt (s := Ioi 0)
    simpa [ContinuousWithinAt, Real.zero_rpow (show 2-lam ≠ 0 by linarith)] using ht
  apply positive_obstruction _ (by linarith : 0 < A) ha
  simpa using hx.mul he
end Test9

namespace Test10
theorem trace_ratio (r h p q : ℝ)
    (ht : 3*h+(3+r/2)*p = 0)
    (hs : 2*h+(3-5*r/2)*p+9*(r-2)^2*q/4 = 0) :
    9*(r-2)^2*q/4 = (17*r/6-1)*p := by
  linarith
end Test10

namespace Test11
theorem crossover (r b : ℝ)
    (hb : b*(r*(6-r)*(13*r-18)/768)*(7/2*(9*(r-2)^2/4)+(3+r/2)*(17*r/6-1)) =
      (9*(r-2)^2/4)*5*(r+3)/1728 *
      (r*(6-r)*(2*r+3)*(17*r/6-1)-(63+r*(27-r))*(9*(r-2)^2/4))) :
    (b-1)*den r = pol r := by
  unfold den pol
  linear_combination 18432 * hb
end Test11

namespace Test12
theorem crossover_sign (r b : ℝ) (hr : 2 < r) (hu : r < 6)
    (hb : (b-1)*den r = pol r) : 1 < b ↔ 0 < pol r := by
  have hp : 0 < 223*r^2-564*r+684 := by nlinarith [sq_nonneg (r-2)]
  have hd : 0 < den r := by
    unfold den
    exact mul_pos (mul_pos (mul_pos (by linarith) (by linarith)) (by linarith)) hp
  rw [← hb, mul_pos_iff_of_pos_right hd, sub_pos]
end Test12
