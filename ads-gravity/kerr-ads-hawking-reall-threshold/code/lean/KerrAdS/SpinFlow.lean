module
public import KerrAdS.Flow

/-! Differentiated spin map. The input column (r,k) is kept fixed when
differentiating its two matrix coefficients. -/
@[expose] public section
noncomputable section
namespace KerrAdS
namespace Scalar
namespace Moving
open Mat Star.Jet

variable {p : ℝ → Star.Jet} {x : ℝ} {s : ℂ}

def topRate (j : Star.Jet) (r k : ℂ) : ℂ :=
  2*j.b*j.out₀ r k + j.out₁ r k - (raw j).c/j.v*j.out₀ 0 1*r +
    (j.b*j.out₀ 0 1-j.v*j.out₀ 1 0)*k
def botRate (j : Star.Jet) (r k : ℂ) : ℂ :=
  2*j.b*j.out₁ r k + (raw j.opp).c*j.out₀ r k - (raw j).c/j.v*j.out₁ 0 1*r +
    (j.b*j.out₁ 0 1-j.v*j.out₁ 1 0)*k

set_option maxHeartbeats 6000000 in
theorem spin_coefficients (h : Moving p x) (hy : (p x).v ≠ 0) (r k : ℂ) :
    HasDerivAt (fun z => (p z).out₀ r k) (topRate (p x) r k) x ∧
    HasDerivAt (fun z => (p z).out₁ r k) (botRate (p x) r k) x := by
  have y0 := h.v.mul_const r
  have y1 := ((h.b.sub h.t).mul_const r).add (h.v.mul_const k)
  have y2 := (((h.t.const_mul 2).sub h.b).neg.mul y1).sub
    (((h.c.sub (h.u.const_mul 3)).sub h.L).mul y0)
  have y3 := (((h.t.const_mul (-2)).mul y2).sub
    ((h.v.mul ((h.c.neg.sub h.u).sub h.L)).mul y1)).sub
    ((h.v.mul ((h.d.const_mul 3).sub (h.w.const_mul 6))).mul y0)
  have a0 := (((((h.b.add (h.t.const_mul 2)).neg.mul y3).sub
    ((h.v.mul ((h.c.neg.add h.u).sub h.L)).mul y2)).add
    (((h.w.const_mul 8).mul (h.v.pow 2)).mul y1))).sub
    (((h.e.const_mul 12).mul (h.v.pow 2)).mul y0)
  have a1 := (((((h.b.add h.t).neg.mul a0).sub
    ((h.v.mul ((h.c.add (h.u.const_mul 3)).sub h.L)).mul y3)).add
    ((((h.d.add (h.w.const_mul 2)).const_mul 3).mul (h.v.pow 2)).mul y2))).sub
    (((h.e.const_mul 12).mul (h.v.pow 3)).mul y1)
  constructor
  · convert a0 using 1
    · rfl
    · simp only [topRate,Pi.mul_apply,Pi.add_apply,Pi.sub_apply,Pi.pow_apply,Pi.neg_apply]
      field_simp
      simp only [raw,companion,out₁,out₀,Y₀,Y₁,Y₂,Y₃]
      ring
  · convert a1 using 1
    · rfl
    · simp only [botRate,Pi.mul_apply,Pi.add_apply,Pi.sub_apply,Pi.pow_apply,Pi.neg_apply]
      field_simp
      simp only [raw,companion,opp,out₁,out₀,Y₀,Y₁,Y₂,Y₃]
      ring

theorem dSpin (h : Moving p x) (hy : (p x).v ≠ 0) (hs : s ≠ 0) :
    Flow (fun z => spin (p z) s) x
      (rate (raw (p x)) (raw (p x).opp) (spin (p x) s)) := by
  obtain ⟨ha,hc⟩ := h.spin_coefficients hy 1 0
  obtain ⟨hb,hd⟩ := h.spin_coefficients hy 0 1
  have h₂ := (h.v.pow 2).mul_const s
  have h₃ := (h.v.pow 3).mul_const s
  have h₄ := (h.v.pow 4).mul_const s
  constructor
  · convert (h.v.mul ha).div h₃ (by simpa using mul_ne_zero (pow_ne_zero 3 hy) hs) using 1
    · rfl
    · simp only [rate,sub,prod,spin,A,Star.Jet.B,C,D,topRate,Pi.mul_apply,Pi.pow_apply,
        raw,companion,Nat.cast_ofNat,Nat.reduceSub]
      field_simp
      ring
  · convert (h.v.mul hb).div h₄ (by simpa using mul_ne_zero (pow_ne_zero 4 hy) hs) using 1
    · rfl
    · simp only [rate,sub,prod,spin,A,Star.Jet.B,C,D,topRate,Pi.mul_apply,Pi.pow_apply,
        raw,companion,Nat.cast_ofNat,Nat.reduceSub]
      field_simp
      ring
  · convert hc.div h₂ (by simpa using mul_ne_zero (pow_ne_zero 2 hy) hs) using 1
    · rfl
    · simp only [rate,sub,prod,spin,A,Star.Jet.B,C,D,botRate,Pi.pow_apply,
        raw,companion,Nat.cast_ofNat,Nat.reduceSub]
      field_simp
      ring
  · convert hd.div h₃ (by simpa using mul_ne_zero (pow_ne_zero 3 hy) hs) using 1
    · rfl
    · simp only [rate,sub,prod,spin,A,Star.Jet.B,C,D,botRate,Pi.pow_apply,
        raw,companion,Nat.cast_ofNat,Nat.reduceSub]
      field_simp
      ring

theorem dW (h : Moving p x) (hy : (p x).v ≠ 0) (hs : s ≠ 0)
    (hd : (G (p x)).det ≠ 0) (hk : (G (p x).opp).det ≠ 0) :
    Flow (fun z => W (p z) s) x
      (rate (system (p x)) (system (p x).opp) (W (p x) s)) := by
  have hu := (h.dU hy hd).gauge_inverse (by rwa [half_det hy])
  exact ((h.opposite.dU hy hk).gauge_product (h.dSpin hy hs)).gauge_product hu

end Moving
end Scalar
end KerrAdS
