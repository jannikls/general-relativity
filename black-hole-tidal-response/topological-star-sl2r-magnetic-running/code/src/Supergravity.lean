import Mathlib.Tactic.Ring
import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.LinearCombination
noncomputable section
namespace Resonance
set_option maxHeartbeats 1800000
structure V where
  w : ℝ
  v : ℝ
  z : ℝ
  q : ℝ
def flip (u : V) : V := ⟨u.w,u.v,-u.z,-u.q⟩
def neg (u : V) : V := ⟨-u.w,-u.v,-u.z,-u.q⟩
def zero : V := ⟨0,0,0,0⟩

/-- t is the previous Maxwell power, l is the spherical degree.
    u,y are the previous two columns, v is the current one. At resonance v=0. -/
def band (b s a l t : ℝ) (u y v : V) : Prop :=
  let n := t+1
  let L := l*(l+1)
  let c := L-t*(t-1)
  let p := 3*b*s/4
  let j := b*s*(3+n+1-(n+1)*n)
  let k := -b*s*(t+1)^2
  c*v.w+((b+s)*n*(n-1)-b*n-2*s)*u.w+4*u.v+j*y.w=0 ∧
  c*v.v+L*p*u.w+(s*t*(t+1)+b*t^2)*u.v+4*a*p*(t*u.q-s*(t+1)*y.q)+k*y.v=0 ∧
  c*v.z+((b+s)*n*(n-1)-s*n-2*b)*u.z+4*p*u.q+j*y.z=0 ∧
  c*v.q+L*u.z+(b*t*(t+1)+s*t^2)*u.q+4*a/3*(t*u.v-b*(t+1)*y.v)+k*y.q=0

theorem flip_band (b s a l t : ℝ) (u y v : V) (h : band b s a l t u y v) :
    band b s (-a) l t (flip u) (flip y) (flip v) := by
  unfold band at *
  dsimp only [flip] at *
  obtain ⟨w,r,z,q⟩ := h
  refine ⟨w,?_,?_,?_⟩
  · linear_combination r
  · linear_combination -z
  · linear_combination -q

theorem neg_band (b s a l t : ℝ) (u y v : V) (h : band b s a l t u y v) :
    band b s a l t (neg u) (neg y) (neg v) := by
  unfold band at *
  dsimp only [neg] at *
  obtain ⟨w,r,z,q⟩ := h
  refine ⟨?_,?_,?_,?_⟩
  · linear_combination -w
  · linear_combination -r
  · linear_combination -z
  · linear_combination -q

def c10_0 (_b _s : ℝ) : V := ⟨1, 0, 0, 0⟩
def c10_1 (b s : ℝ) : V := ⟨0, -3*b*s/4, 0, 0⟩
theorem row_1_0_01 (b s : ℝ) :
    band b s 1 1 (1) (c10_0 b s) zero (c10_1 b s) := by
  unfold band c10_0 c10_1 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_1_0_02 (b s : ℝ) :
    band b s 1 1 (0) (c10_1 b s) (c10_0 b s) zero := by
  unfold band c10_0 c10_1 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_1_0_03 (b s : ℝ) :
    band b s 1 1 (-1) zero (c10_1 b s) zero := by
  unfold band c10_1 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
def c11_0 (_b _s : ℝ) : V := ⟨0, 1, 0, 0⟩
def c11_1 (b s : ℝ) : V := ⟨-2, -b/2 - s, 0, -2/3⟩
def c11_2 (b s : ℝ) : V := ⟨0, 2*b*s, b*s, 2*b/3⟩
theorem row_1_1_01 (b s : ℝ) :
    band b s 1 1 (1) (c11_0 b s) zero (c11_1 b s) := by
  unfold band c11_0 c11_1 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_1_1_02 (b s : ℝ) :
    band b s 1 1 (0) (c11_1 b s) (c11_0 b s) (c11_2 b s) := by
  unfold band c11_0 c11_1 c11_2
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_1_1_03 (b s : ℝ) :
    band b s 1 1 (-1) (c11_2 b s) (c11_1 b s) zero := by
  unfold band c11_1 c11_2 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
def c12_0 (_b _s : ℝ) : V := ⟨0, 0, 1, 0⟩
def c12_1 (_b _s : ℝ) : V := ⟨0, 0, 0, -1⟩
theorem row_1_2_01 (b s : ℝ) :
    band b s 1 1 (1) (c12_0 b s) zero (c12_1 b s) := by
  unfold band c12_0 c12_1 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_1_2_02 (b s : ℝ) :
    band b s 1 1 (0) (c12_1 b s) (c12_0 b s) zero := by
  unfold band c12_0 c12_1 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_1_2_03 (b s : ℝ) :
    band b s 1 1 (-1) zero (c12_1 b s) zero := by
  unfold band c12_1 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
def c13_0 (_b _s : ℝ) : V := ⟨0, 0, 0, 1⟩
def c13_1 (b s : ℝ) : V := ⟨0, -3*b*s/2, -3*b*s/2, -b - s/2⟩
def c13_2 (b s : ℝ) : V := ⟨3*b*s, 3*b*s^2/2, 0, 2*b*s⟩
theorem row_1_3_01 (b s : ℝ) :
    band b s 1 1 (1) (c13_0 b s) zero (c13_1 b s) := by
  unfold band c13_0 c13_1 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_1_3_02 (b s : ℝ) :
    band b s 1 1 (0) (c13_1 b s) (c13_0 b s) (c13_2 b s) := by
  unfold band c13_0 c13_1 c13_2
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_1_3_03 (b s : ℝ) :
    band b s 1 1 (-1) (c13_2 b s) (c13_1 b s) zero := by
  unfold band c13_1 c13_2 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
def c20_0 (_b _s : ℝ) : V := ⟨1, 0, 0, 0⟩
def c20_1 (b s : ℝ) : V := ⟨-3*b/4 - s, -9*b*s/8, 0, 0⟩
def c20_2 (b s : ℝ) : V := ⟨3*b*s/4, 3*b^2*s/4 + 9*b*s^2/8, 0, b*s/4⟩
def c20_3 (b s : ℝ) : V := ⟨0, -3*b^2*s^2/4, -b^2*s^2/8, -b^2*s/4⟩
def c20_4 (b s : ℝ) : V := ⟨0, 0, b^3*s^2/8, 0⟩
theorem row_2_0_01 (b s : ℝ) :
    band b s 1 2 (2) (c20_0 b s) zero (c20_1 b s) := by
  unfold band c20_0 c20_1 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_2_0_02 (b s : ℝ) :
    band b s 1 2 (1) (c20_1 b s) (c20_0 b s) (c20_2 b s) := by
  unfold band c20_0 c20_1 c20_2
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_2_0_03 (b s : ℝ) :
    band b s 1 2 (0) (c20_2 b s) (c20_1 b s) (c20_3 b s) := by
  unfold band c20_1 c20_2 c20_3
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_2_0_04 (b s : ℝ) :
    band b s 1 2 (-1) (c20_3 b s) (c20_2 b s) (c20_4 b s) := by
  unfold band c20_2 c20_3 c20_4
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_2_0_05 (b s : ℝ) :
    band b s 1 2 (-2) (c20_4 b s) (c20_3 b s) zero := by
  unfold band c20_3 c20_4 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
def c21_0 (_b _s : ℝ) : V := ⟨0, 1, 0, 0⟩
def c21_1 (b s : ℝ) : V := ⟨-1, -b - 3*s/2, 0, -2/3⟩
def c21_2 (b s : ℝ) : V := ⟨2*b/3 + s, b^2/6 + 7*b*s/3 + s^2/2, b*s/3, 8*b/9 + 4*s/9⟩
def c21_3 (b s : ℝ) : V := ⟨-2*b*s/3, -2*b^2*s/3 - 4*b*s^2/3, -b^2*s/3 - b*s^2/6, -2*b^2/9 - 7*b*s/9⟩
def c21_4 (b s : ℝ) : V := ⟨0, b^2*s^2/2, b^2*s^2/6, b^2*s/3⟩
theorem row_2_1_01 (b s : ℝ) :
    band b s 1 2 (2) (c21_0 b s) zero (c21_1 b s) := by
  unfold band c21_0 c21_1 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_2_1_02 (b s : ℝ) :
    band b s 1 2 (1) (c21_1 b s) (c21_0 b s) (c21_2 b s) := by
  unfold band c21_0 c21_1 c21_2
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_2_1_03 (b s : ℝ) :
    band b s 1 2 (0) (c21_2 b s) (c21_1 b s) (c21_3 b s) := by
  unfold band c21_1 c21_2 c21_3
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_2_1_04 (b s : ℝ) :
    band b s 1 2 (-1) (c21_3 b s) (c21_2 b s) (c21_4 b s) := by
  unfold band c21_2 c21_3 c21_4
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_2_1_05 (b s : ℝ) :
    band b s 1 2 (-2) (c21_4 b s) (c21_3 b s) zero := by
  unfold band c21_3 c21_4 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
def c22_0 (_b _s : ℝ) : V := ⟨0, 0, 1, 0⟩
def c22_1 (b s : ℝ) : V := ⟨0, 0, -b - 3*s/4, -3/2⟩
def c22_2 (b s : ℝ) : V := ⟨0, 3*b*s/4, 3*b*s/4, 3*b/2 + s⟩
def c22_3 (b s : ℝ) : V := ⟨-b*s/2, -3*b*s^2/4, 0, -b*s⟩
def c22_4 (b s : ℝ) : V := ⟨b*s^2/2, 0, 0, 0⟩
theorem row_2_2_01 (b s : ℝ) :
    band b s 1 2 (2) (c22_0 b s) zero (c22_1 b s) := by
  unfold band c22_0 c22_1 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_2_2_02 (b s : ℝ) :
    band b s 1 2 (1) (c22_1 b s) (c22_0 b s) (c22_2 b s) := by
  unfold band c22_0 c22_1 c22_2
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_2_2_03 (b s : ℝ) :
    band b s 1 2 (0) (c22_2 b s) (c22_1 b s) (c22_3 b s) := by
  unfold band c22_1 c22_2 c22_3
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_2_2_04 (b s : ℝ) :
    band b s 1 2 (-1) (c22_3 b s) (c22_2 b s) (c22_4 b s) := by
  unfold band c22_2 c22_3 c22_4
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_2_2_05 (b s : ℝ) :
    band b s 1 2 (-2) (c22_4 b s) (c22_3 b s) zero := by
  unfold band c22_3 c22_4 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
def c23_0 (_b _s : ℝ) : V := ⟨0, 0, 0, 1⟩
def c23_1 (b s : ℝ) : V := ⟨0, -3*b*s/2, -3*b*s/4, -3*b/2 - s⟩
def c23_2 (b s : ℝ) : V := ⟨b*s, b^2*s + 2*b*s^2, 3*b^2*s/4 + b*s^2/2, b^2/2 + 7*b*s/3 + s^2/6⟩
def c23_3 (b s : ℝ) : V := ⟨-b^2*s/2 - b*s^2, -7*b^2*s^2/4 - b*s^3/2, -b^2*s^2/2, -4*b^2*s/3 - 2*b*s^2/3⟩
def c23_4 (b s : ℝ) : V := ⟨b^2*s^2/2, 3*b^2*s^3/4, 0, b^2*s^2/2⟩
theorem row_2_3_01 (b s : ℝ) :
    band b s 1 2 (2) (c23_0 b s) zero (c23_1 b s) := by
  unfold band c23_0 c23_1 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_2_3_02 (b s : ℝ) :
    band b s 1 2 (1) (c23_1 b s) (c23_0 b s) (c23_2 b s) := by
  unfold band c23_0 c23_1 c23_2
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_2_3_03 (b s : ℝ) :
    band b s 1 2 (0) (c23_2 b s) (c23_1 b s) (c23_3 b s) := by
  unfold band c23_1 c23_2 c23_3
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_2_3_04 (b s : ℝ) :
    band b s 1 2 (-1) (c23_3 b s) (c23_2 b s) (c23_4 b s) := by
  unfold band c23_2 c23_3 c23_4
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_2_3_05 (b s : ℝ) :
    band b s 1 2 (-2) (c23_4 b s) (c23_3 b s) zero := by
  unfold band c23_3 c23_4 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
def c30_0 (_b _s : ℝ) : V := ⟨1, 0, 0, 0⟩
def c30_1 (b s : ℝ) : V := ⟨-4*b/3 - 5*s/3, -3*b*s/2, 0, 0⟩
def c30_2 (b s : ℝ) : V := ⟨2*b^2/5 + 32*b*s/15 + 2*s^2/3, 9*b^2*s/5 + 12*b*s^2/5, 0, 2*b*s/5⟩
def c30_3 (b s : ℝ) : V := ⟨-3*b^2*s/5 - 4*b*s^2/5, -9*b^3*s/20 - 27*b^2*s^2/10 - 9*b*s^3/10, -b^2*s^2/10, -3*b^2*s/5 - 3*b*s^2/10⟩
def c30_4 (b s : ℝ) : V := ⟨b^2*s^2/5, 3*b^3*s^2/5 + 9*b^2*s^3/10, 2*b^3*s^2/15 + b^2*s^3/15, b^3*s/5 + 2*b^2*s^2/5⟩
def c30_5 (b s : ℝ) : V := ⟨0, -3*b^3*s^3/20, -b^4*s^2/30 - b^3*s^3/15, -b^3*s^2/10⟩
def c30_6 (_b _s : ℝ) : V := ⟨0, 0, 0, 0⟩
theorem row_3_0_01 (b s : ℝ) :
    band b s 1 3 (3) (c30_0 b s) zero (c30_1 b s) := by
  unfold band c30_0 c30_1 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_3_0_02 (b s : ℝ) :
    band b s 1 3 (2) (c30_1 b s) (c30_0 b s) (c30_2 b s) := by
  unfold band c30_0 c30_1 c30_2
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_3_0_03 (b s : ℝ) :
    band b s 1 3 (1) (c30_2 b s) (c30_1 b s) (c30_3 b s) := by
  unfold band c30_1 c30_2 c30_3
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_3_0_04 (b s : ℝ) :
    band b s 1 3 (0) (c30_3 b s) (c30_2 b s) (c30_4 b s) := by
  unfold band c30_2 c30_3 c30_4
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_3_0_05 (b s : ℝ) :
    band b s 1 3 (-1) (c30_4 b s) (c30_3 b s) (c30_5 b s) := by
  unfold band c30_3 c30_4 c30_5
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_3_0_06 (b s : ℝ) :
    band b s 1 3 (-2) (c30_5 b s) (c30_4 b s) (c30_6 b s) := by
  unfold band c30_4 c30_5 c30_6
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_3_0_07 (b s : ℝ) :
    band b s 1 3 (-3) (c30_6 b s) (c30_5 b s) zero := by
  unfold band c30_5 c30_6 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
def c31_0 (_b _s : ℝ) : V := ⟨0, 1, 0, 0⟩
def c31_1 (b s : ℝ) : V := ⟨-2/3, -3*b/2 - 2*s, 0, -2/3⟩
def c31_2 (b s : ℝ) : V := ⟨4*b/5 + 16*s/15, 3*b^2/5 + 18*b*s/5 + 6*s^2/5, b*s/5, 6*b/5 + 4*s/5⟩
def c31_3 (b s : ℝ) : V := ⟨-b^2/5 - 6*b*s/5 - 2*s^2/5, -b^3/20 - 9*b^2*s/5 - 27*b*s^2/10 - s^3/5, -3*b^2*s/10 - b*s^2/5, -3*b^2/5 - 3*b*s/2 - s^2/5⟩
def c31_4 (b s : ℝ) : V := ⟨4*b^2*s/15 + 2*b*s^2/5, b^3*s/5 + 3*b^2*s^2/2 + 3*b*s^3/5, b^3*s/10 + 4*b^2*s^2/15 + b*s^3/30, b^3/15 + 4*b^2*s/5 + 2*b*s^2/5⟩
def c31_5 (b s : ℝ) : V := ⟨-b^2*s^2/15, -3*b^3*s^2/20 - 3*b^2*s^3/10, -b^3*s^2/15 - b^2*s^3/30, -b^3*s/10 - b^2*s^2/5⟩
def c31_6 (_b _s : ℝ) : V := ⟨0, 0, 0, 0⟩
theorem row_3_1_01 (b s : ℝ) :
    band b s 1 3 (3) (c31_0 b s) zero (c31_1 b s) := by
  unfold band c31_0 c31_1 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_3_1_02 (b s : ℝ) :
    band b s 1 3 (2) (c31_1 b s) (c31_0 b s) (c31_2 b s) := by
  unfold band c31_0 c31_1 c31_2
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_3_1_03 (b s : ℝ) :
    band b s 1 3 (1) (c31_2 b s) (c31_1 b s) (c31_3 b s) := by
  unfold band c31_1 c31_2 c31_3
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_3_1_04 (b s : ℝ) :
    band b s 1 3 (0) (c31_3 b s) (c31_2 b s) (c31_4 b s) := by
  unfold band c31_2 c31_3 c31_4
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_3_1_05 (b s : ℝ) :
    band b s 1 3 (-1) (c31_4 b s) (c31_3 b s) (c31_5 b s) := by
  unfold band c31_3 c31_4 c31_5
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_3_1_06 (b s : ℝ) :
    band b s 1 3 (-2) (c31_5 b s) (c31_4 b s) (c31_6 b s) := by
  unfold band c31_4 c31_5 c31_6
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_3_1_07 (b s : ℝ) :
    band b s 1 3 (-3) (c31_6 b s) (c31_5 b s) zero := by
  unfold band c31_5 c31_6 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
def c32_0 (_b _s : ℝ) : V := ⟨0, 0, 1, 0⟩
def c32_1 (b s : ℝ) : V := ⟨0, 0, -5*b/3 - 4*s/3, -2⟩
def c32_2 (b s : ℝ) : V := ⟨0, 6*b*s/5, 2*b^2/3 + 32*b*s/15 + 2*s^2/5, 16*b/5 + 12*s/5⟩
def c32_3 (b s : ℝ) : V := ⟨-2*b*s/5, -9*b^2*s/10 - 9*b*s^2/5, -4*b^2*s/5 - 3*b*s^2/5, -6*b^2/5 - 18*b*s/5 - 3*s^2/5⟩
def c32_4 (b s : ℝ) : V := ⟨4*b^2*s/15 + 8*b*s^2/15, 6*b^2*s^2/5 + 3*b*s^3/5, b^2*s^2/5, 6*b^2*s/5 + 4*b*s^2/5⟩
def c32_5 (b s : ℝ) : V := ⟨-4*b^2*s^2/15 - 2*b*s^3/15, -3*b^2*s^3/10, 0, -b^2*s^2/5⟩
def c32_6 (_b _s : ℝ) : V := ⟨0, 0, 0, 0⟩
theorem row_3_2_01 (b s : ℝ) :
    band b s 1 3 (3) (c32_0 b s) zero (c32_1 b s) := by
  unfold band c32_0 c32_1 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_3_2_02 (b s : ℝ) :
    band b s 1 3 (2) (c32_1 b s) (c32_0 b s) (c32_2 b s) := by
  unfold band c32_0 c32_1 c32_2
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_3_2_03 (b s : ℝ) :
    band b s 1 3 (1) (c32_2 b s) (c32_1 b s) (c32_3 b s) := by
  unfold band c32_1 c32_2 c32_3
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_3_2_04 (b s : ℝ) :
    band b s 1 3 (0) (c32_3 b s) (c32_2 b s) (c32_4 b s) := by
  unfold band c32_2 c32_3 c32_4
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_3_2_05 (b s : ℝ) :
    band b s 1 3 (-1) (c32_4 b s) (c32_3 b s) (c32_5 b s) := by
  unfold band c32_3 c32_4 c32_5
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_3_2_06 (b s : ℝ) :
    band b s 1 3 (-2) (c32_5 b s) (c32_4 b s) (c32_6 b s) := by
  unfold band c32_4 c32_5 c32_6
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_3_2_07 (b s : ℝ) :
    band b s 1 3 (-3) (c32_6 b s) (c32_5 b s) zero := by
  unfold band c32_5 c32_6 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
def c33_0 (_b _s : ℝ) : V := ⟨0, 0, 0, 1⟩
def c33_1 (b s : ℝ) : V := ⟨0, -3*b*s/2, -b*s/2, -2*b - 3*s/2⟩
def c33_2 (b s : ℝ) : V := ⟨3*b*s/5, 9*b^2*s/5 + 27*b*s^2/10, 4*b^2*s/5 + 3*b*s^2/5, 6*b^2/5 + 18*b*s/5 + 3*s^2/5⟩
def c33_3 (b s : ℝ) : V := ⟨-3*b^2*s/5 - 9*b*s^2/10, -9*b^3*s/20 - 27*b^2*s^2/8 - 27*b*s^3/20, -3*b^3*s/10 - 9*b^2*s^2/10 - 3*b*s^3/20, -b^3/5 - 27*b^2*s/10 - 9*b*s^2/5 - s^3/20⟩
def c33_4 (b s : ℝ) : V := ⟨b^3*s/10 + 4*b^2*s^2/5 + 3*b*s^3/10, 9*b^3*s^2/10 + 9*b^2*s^3/5 + 3*b*s^4/20, 3*b^3*s^2/10 + b^2*s^3/5, 3*b^3*s/5 + 3*b^2*s^2/2 + b*s^3/5⟩
def c33_5 (b s : ℝ) : V := ⟨-b^3*s^2/10 - b^2*s^3/5, -9*b^3*s^3/20 - 9*b^2*s^4/40, -b^3*s^3/20, -3*b^3*s^2/10 - 3*b^2*s^3/20⟩
def c33_6 (_b _s : ℝ) : V := ⟨0, 0, 0, 0⟩
theorem row_3_3_01 (b s : ℝ) :
    band b s 1 3 (3) (c33_0 b s) zero (c33_1 b s) := by
  unfold band c33_0 c33_1 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_3_3_02 (b s : ℝ) :
    band b s 1 3 (2) (c33_1 b s) (c33_0 b s) (c33_2 b s) := by
  unfold band c33_0 c33_1 c33_2
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_3_3_03 (b s : ℝ) :
    band b s 1 3 (1) (c33_2 b s) (c33_1 b s) (c33_3 b s) := by
  unfold band c33_1 c33_2 c33_3
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_3_3_04 (b s : ℝ) :
    band b s 1 3 (0) (c33_3 b s) (c33_2 b s) (c33_4 b s) := by
  unfold band c33_2 c33_3 c33_4
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_3_3_05 (b s : ℝ) :
    band b s 1 3 (-1) (c33_4 b s) (c33_3 b s) (c33_5 b s) := by
  unfold band c33_3 c33_4 c33_5
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_3_3_06 (b s : ℝ) :
    band b s 1 3 (-2) (c33_5 b s) (c33_4 b s) (c33_6 b s) := by
  unfold band c33_4 c33_5 c33_6
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_3_3_07 (b s : ℝ) :
    band b s 1 3 (-3) (c33_6 b s) (c33_5 b s) zero := by
  unfold band c33_5 c33_6 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
def c40_0 (_b _s : ℝ) : V := ⟨1, 0, 0, 0⟩
def c40_1 (b s : ℝ) : V := ⟨-15*b/8 - 9*s/4, -15*b*s/8, 0, 0⟩
def c40_2 (b s : ℝ) : V := ⟨15*b^2/14 + 225*b*s/56 + 45*s^2/28, 45*b^2*s/14 + 225*b*s^2/56, 0, 15*b*s/28⟩
def c40_3 (b s : ℝ) : V := ⟨-5*b^3/28 - 15*b^2*s/7 - 75*b*s^2/28 - 5*s^3/14, -45*b^3*s/28 - 45*b^2*s^2/7 - 75*b*s^3/28, -5*b^2*s^2/56, -15*b^2*s/14 - 5*b*s^2/7⟩
def c40_4 (b s : ℝ) : V := ⟨9*b^3*s/28 + 9*b^2*s^2/7 + 15*b*s^3/28, 3*b^4*s/14 + 81*b^3*s^2/28 + 27*b^2*s^3/7 + 15*b*s^4/28, 9*b^3*s^2/56 + 3*b^2*s^3/28, 9*b^3*s/14 + 9*b^2*s^2/7 + 3*b*s^3/14⟩
def c40_5 (b s : ℝ) : V := ⟨-9*b^3*s^2/56 - 3*b^2*s^3/14, -9*b^4*s^2/28 - 81*b^3*s^3/56 - 9*b^2*s^4/14, -9*b^4*s^2/112 - 9*b^3*s^3/56 - 3*b^2*s^4/112, -3*b^4*s/28 - 9*b^3*s^2/14 - 9*b^2*s^3/28⟩
def c40_6 (b s : ℝ) : V := ⟨b^3*s^3/56, 3*b^4*s^3/28 + 9*b^3*s^4/56, b^5*s^2/112 + 3*b^4*s^3/56 + 3*b^3*s^4/112, b^4*s^2/14 + 3*b^3*s^3/28⟩
def c40_7 (_b _s : ℝ) : V := ⟨0, 0, 0, 0⟩
def c40_8 (_b _s : ℝ) : V := ⟨0, 0, 0, 0⟩
theorem row_4_0_01 (b s : ℝ) :
    band b s 1 4 (4) (c40_0 b s) zero (c40_1 b s) := by
  unfold band c40_0 c40_1 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_4_0_02 (b s : ℝ) :
    band b s 1 4 (3) (c40_1 b s) (c40_0 b s) (c40_2 b s) := by
  unfold band c40_0 c40_1 c40_2
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_4_0_03 (b s : ℝ) :
    band b s 1 4 (2) (c40_2 b s) (c40_1 b s) (c40_3 b s) := by
  unfold band c40_1 c40_2 c40_3
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_4_0_04 (b s : ℝ) :
    band b s 1 4 (1) (c40_3 b s) (c40_2 b s) (c40_4 b s) := by
  unfold band c40_2 c40_3 c40_4
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_4_0_05 (b s : ℝ) :
    band b s 1 4 (0) (c40_4 b s) (c40_3 b s) (c40_5 b s) := by
  unfold band c40_3 c40_4 c40_5
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_4_0_06 (b s : ℝ) :
    band b s 1 4 (-1) (c40_5 b s) (c40_4 b s) (c40_6 b s) := by
  unfold band c40_4 c40_5 c40_6
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_4_0_07 (b s : ℝ) :
    band b s 1 4 (-2) (c40_6 b s) (c40_5 b s) (c40_7 b s) := by
  unfold band c40_5 c40_6 c40_7
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_4_0_08 (b s : ℝ) :
    band b s 1 4 (-3) (c40_7 b s) (c40_6 b s) (c40_8 b s) := by
  unfold band c40_6 c40_7 c40_8
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_4_0_09 (b s : ℝ) :
    band b s 1 4 (-4) (c40_8 b s) (c40_7 b s) zero := by
  unfold band c40_7 c40_8 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
def c41_0 (_b _s : ℝ) : V := ⟨0, 1, 0, 0⟩
def c41_1 (b s : ℝ) : V := ⟨-1/2, -2*b - 5*s/2, 0, -2/3⟩
def c41_2 (b s : ℝ) : V := ⟨6*b/7 + 15*s/14, 9*b^2/7 + 38*b*s/7 + 15*s^2/7, b*s/7, 32*b/21 + 8*s/7⟩
def c41_3 (b s : ℝ) : V := ⟨-3*b^2/7 - 12*b*s/7 - 5*s^2/7, -2*b^3/7 - 27*b^2*s/7 - 36*b*s^2/7 - 5*s^3/7, -2*b^2*s/7 - 3*b*s^2/14, -8*b^2/7 - 18*b*s/7 - 4*s^2/7⟩
def c41_4 (b s : ℝ) : V := ⟨2*b^3/35 + 27*b^2*s/35 + 36*b*s^2/35 + s^3/7, b^4/70 + 34*b^3*s/35 + 27*b^2*s^2/7 + 68*b*s^3/35 + s^4/14, 6*b^3*s/35 + 27*b^2*s^2/70 + 3*b*s^3/35, 32*b^3/105 + 66*b^2*s/35 + 44*b*s^2/35 + 8*s^3/105⟩
def c41_5 (b s : ℝ) : V := ⟨-3*b^3*s/35 - 27*b^2*s^2/70 - 6*b*s^3/35, -2*b^4*s/35 - 33*b^3*s^2/35 - 99*b^2*s^3/70 - 8*b*s^4/35, -b^4*s/35 - 27*b^3*s^2/140 - 9*b^2*s^3/70 - b*s^4/140, -2*b^4/105 - 17*b^3*s/35 - 6*b^2*s^2/7 - 17*b*s^3/105⟩
def c41_6 (b s : ℝ) : V := ⟨b^3*s^2/35 + 3*b^2*s^3/70, 3*b^4*s^2/70 + 9*b^3*s^3/35 + 9*b^2*s^4/70, 3*b^4*s^2/140 + 3*b^3*s^3/70 + b^2*s^4/140, b^4*s/35 + 6*b^3*s^2/35 + 3*b^2*s^3/35⟩
def c41_7 (_b _s : ℝ) : V := ⟨0, 0, 0, 0⟩
def c41_8 (_b _s : ℝ) : V := ⟨0, 0, 0, 0⟩
theorem row_4_1_01 (b s : ℝ) :
    band b s 1 4 (4) (c41_0 b s) zero (c41_1 b s) := by
  unfold band c41_0 c41_1 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_4_1_02 (b s : ℝ) :
    band b s 1 4 (3) (c41_1 b s) (c41_0 b s) (c41_2 b s) := by
  unfold band c41_0 c41_1 c41_2
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_4_1_03 (b s : ℝ) :
    band b s 1 4 (2) (c41_2 b s) (c41_1 b s) (c41_3 b s) := by
  unfold band c41_1 c41_2 c41_3
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_4_1_04 (b s : ℝ) :
    band b s 1 4 (1) (c41_3 b s) (c41_2 b s) (c41_4 b s) := by
  unfold band c41_2 c41_3 c41_4
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_4_1_05 (b s : ℝ) :
    band b s 1 4 (0) (c41_4 b s) (c41_3 b s) (c41_5 b s) := by
  unfold band c41_3 c41_4 c41_5
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_4_1_06 (b s : ℝ) :
    band b s 1 4 (-1) (c41_5 b s) (c41_4 b s) (c41_6 b s) := by
  unfold band c41_4 c41_5 c41_6
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_4_1_07 (b s : ℝ) :
    band b s 1 4 (-2) (c41_6 b s) (c41_5 b s) (c41_7 b s) := by
  unfold band c41_5 c41_6 c41_7
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_4_1_08 (b s : ℝ) :
    band b s 1 4 (-3) (c41_7 b s) (c41_6 b s) (c41_8 b s) := by
  unfold band c41_6 c41_7 c41_8
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_4_1_09 (b s : ℝ) :
    band b s 1 4 (-4) (c41_8 b s) (c41_7 b s) zero := by
  unfold band c41_7 c41_8 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
def c42_0 (_b _s : ℝ) : V := ⟨0, 0, 1, 0⟩
def c42_1 (b s : ℝ) : V := ⟨0, 0, -9*b/4 - 15*s/8, -5/2⟩
def c42_2 (b s : ℝ) : V := ⟨0, 45*b*s/28, 45*b^2/28 + 225*b*s/56 + 15*s^2/14, 75*b/14 + 30*s/7⟩
def c42_3 (b s : ℝ) : V := ⟨-5*b*s/14, -15*b^2*s/7 - 45*b*s^2/14, -5*b^3/14 - 75*b^2*s/28 - 15*b*s^2/7 - 5*s^3/28, -25*b^2/7 - 60*b*s/7 - 15*s^2/7⟩
def c42_4 (b s : ℝ) : V := ⟨3*b^2*s/7 + 9*b*s^2/14, 9*b^3*s/14 + 27*b^2*s^2/7 + 27*b*s^3/14, 15*b^3*s/28 + 9*b^2*s^2/7 + 9*b*s^3/28, 5*b^3/7 + 36*b^2*s/7 + 27*b*s^2/7 + 2*s^3/7⟩
def c42_5 (b s : ℝ) : V := ⟨-3*b^3*s/28 - 9*b^2*s^2/14 - 9*b*s^3/28, -27*b^3*s^2/28 - 27*b^2*s^3/14 - 9*b*s^4/28, -3*b^3*s^2/14 - 9*b^2*s^3/56, -6*b^3*s/7 - 27*b^2*s^2/14 - 3*b*s^3/7⟩
def c42_6 (b s : ℝ) : V := ⟨3*b^3*s^2/28 + 3*b^2*s^3/14 + b*s^4/28, 9*b^3*s^3/28 + 3*b^2*s^4/14, b^3*s^3/56, 3*b^3*s^2/14 + b^2*s^3/7⟩
def c42_7 (_b _s : ℝ) : V := ⟨0, 0, 0, 0⟩
def c42_8 (_b _s : ℝ) : V := ⟨0, 0, 0, 0⟩
theorem row_4_2_01 (b s : ℝ) :
    band b s 1 4 (4) (c42_0 b s) zero (c42_1 b s) := by
  unfold band c42_0 c42_1 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_4_2_02 (b s : ℝ) :
    band b s 1 4 (3) (c42_1 b s) (c42_0 b s) (c42_2 b s) := by
  unfold band c42_0 c42_1 c42_2
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_4_2_03 (b s : ℝ) :
    band b s 1 4 (2) (c42_2 b s) (c42_1 b s) (c42_3 b s) := by
  unfold band c42_1 c42_2 c42_3
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_4_2_04 (b s : ℝ) :
    band b s 1 4 (1) (c42_3 b s) (c42_2 b s) (c42_4 b s) := by
  unfold band c42_2 c42_3 c42_4
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_4_2_05 (b s : ℝ) :
    band b s 1 4 (0) (c42_4 b s) (c42_3 b s) (c42_5 b s) := by
  unfold band c42_3 c42_4 c42_5
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_4_2_06 (b s : ℝ) :
    band b s 1 4 (-1) (c42_5 b s) (c42_4 b s) (c42_6 b s) := by
  unfold band c42_4 c42_5 c42_6
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_4_2_07 (b s : ℝ) :
    band b s 1 4 (-2) (c42_6 b s) (c42_5 b s) (c42_7 b s) := by
  unfold band c42_5 c42_6 c42_7
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_4_2_08 (b s : ℝ) :
    band b s 1 4 (-3) (c42_7 b s) (c42_6 b s) (c42_8 b s) := by
  unfold band c42_6 c42_7 c42_8
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_4_2_09 (b s : ℝ) :
    band b s 1 4 (-4) (c42_8 b s) (c42_7 b s) zero := by
  unfold band c42_7 c42_8 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
def c43_0 (_b _s : ℝ) : V := ⟨0, 0, 0, 1⟩
def c43_1 (b s : ℝ) : V := ⟨0, -3*b*s/2, -3*b*s/8, -5*b/2 - 2*s⟩
def c43_2 (b s : ℝ) : V := ⟨3*b*s/7, 18*b^2*s/7 + 24*b*s^2/7, 45*b^2*s/56 + 9*b*s^2/14, 15*b^2/7 + 38*b*s/7 + 9*s^2/7⟩
def c43_3 (b s : ℝ) : V := ⟨-9*b^2*s/14 - 6*b*s^2/7, -9*b^3*s/7 - 81*b^2*s^2/14 - 18*b*s^3/7, -15*b^3*s/28 - 9*b^2*s^2/7 - 9*b*s^3/28, -5*b^3/7 - 36*b^2*s/7 - 27*b*s^2/7 - 2*s^3/7⟩
def c43_4 (b s : ℝ) : V := ⟨9*b^3*s/35 + 81*b^2*s^2/70 + 18*b*s^3/35, 6*b^4*s/35 + 99*b^3*s^2/35 + 297*b^2*s^3/70 + 24*b*s^4/35, 3*b^4*s/28 + 27*b^3*s^2/35 + 81*b^2*s^3/140 + 3*b*s^4/70, b^4/14 + 68*b^3*s/35 + 27*b^2*s^2/7 + 34*b*s^3/35 + s^4/70⟩
def c43_5 (b s : ℝ) : V := ⟨-3*b^4*s/140 - 27*b^3*s^2/70 - 81*b^2*s^3/140 - 3*b*s^4/35, -51*b^4*s^2/140 - 27*b^3*s^3/14 - 153*b^2*s^4/140 - 3*b*s^5/70, -9*b^4*s^2/70 - 81*b^3*s^3/280 - 9*b^2*s^4/140, -8*b^4*s/35 - 99*b^3*s^2/70 - 33*b^2*s^3/35 - 2*b*s^4/35⟩
def c43_6 (b s : ℝ) : V := ⟨3*b^4*s^2/140 + 9*b^3*s^3/70 + 9*b^2*s^4/140, 27*b^4*s^3/140 + 27*b^3*s^4/70 + 9*b^2*s^5/140, 9*b^4*s^3/280 + 3*b^3*s^4/140, 9*b^4*s^2/70 + 9*b^3*s^3/35 + 3*b^2*s^4/70⟩
def c43_7 (_b _s : ℝ) : V := ⟨0, 0, 0, 0⟩
def c43_8 (_b _s : ℝ) : V := ⟨0, 0, 0, 0⟩
theorem row_4_3_01 (b s : ℝ) :
    band b s 1 4 (4) (c43_0 b s) zero (c43_1 b s) := by
  unfold band c43_0 c43_1 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_4_3_02 (b s : ℝ) :
    band b s 1 4 (3) (c43_1 b s) (c43_0 b s) (c43_2 b s) := by
  unfold band c43_0 c43_1 c43_2
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_4_3_03 (b s : ℝ) :
    band b s 1 4 (2) (c43_2 b s) (c43_1 b s) (c43_3 b s) := by
  unfold band c43_1 c43_2 c43_3
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_4_3_04 (b s : ℝ) :
    band b s 1 4 (1) (c43_3 b s) (c43_2 b s) (c43_4 b s) := by
  unfold band c43_2 c43_3 c43_4
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_4_3_05 (b s : ℝ) :
    band b s 1 4 (0) (c43_4 b s) (c43_3 b s) (c43_5 b s) := by
  unfold band c43_3 c43_4 c43_5
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_4_3_06 (b s : ℝ) :
    band b s 1 4 (-1) (c43_5 b s) (c43_4 b s) (c43_6 b s) := by
  unfold band c43_4 c43_5 c43_6
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_4_3_07 (b s : ℝ) :
    band b s 1 4 (-2) (c43_6 b s) (c43_5 b s) (c43_7 b s) := by
  unfold band c43_5 c43_6 c43_7
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_4_3_08 (b s : ℝ) :
    band b s 1 4 (-3) (c43_7 b s) (c43_6 b s) (c43_8 b s) := by
  unfold band c43_6 c43_7 c43_8
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_4_3_09 (b s : ℝ) :
    band b s 1 4 (-4) (c43_8 b s) (c43_7 b s) zero := by
  unfold band c43_7 c43_8 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
def c50_0 (_b _s : ℝ) : V := ⟨1, 0, 0, 0⟩
def c50_1 (b s : ℝ) : V := ⟨-12*b/5 - 14*s/5, -9*b*s/4, 0, 0⟩
def c50_2 (b s : ℝ) : V := ⟨2*b^2 + 32*b*s/5 + 14*s^2/5, 5*b^2*s + 6*b*s^2, 0, 2*b*s/3⟩
def c50_3 (b s : ℝ) : V := ⟨-2*b^3/3 - 5*b^2*s - 6*b*s^2 - 7*s^3/6, -15*b^3*s/4 - 25*b^2*s^2/2 - 45*b*s^3/8, -b^2*s^2/12, -5*b^2*s/3 - 5*b*s^2/4⟩
def c50_4 (b s : ℝ) : V := ⟨b^4/14 + 32*b^3*s/21 + 30*b^2*s^2/7 + 16*b*s^3/7 + s^4/6, 15*b^4*s/14 + 60*b^3*s^2/7 + 75*b^2*s^3/7 + 15*b*s^4/7, 4*b^3*s^2/21 + b^2*s^3/7, 10*b^3*s/7 + 20*b^2*s^2/7 + 5*b*s^3/7⟩
def c50_5 (b s : ℝ) : V := ⟨-b^4*s/7 - 8*b^3*s^2/7 - 10*b^2*s^3/7 - 2*b*s^4/7, -5*b^5*s/56 - 15*b^4*s^2/7 - 45*b^3*s^3/7 - 25*b^2*s^4/7 - 15*b*s^5/56, -b^4*s^2/7 - 2*b^3*s^3/7 - b^2*s^4/14, -10*b^4*s/21 - 15*b^3*s^2/7 - 10*b^2*s^3/7 - 5*b*s^4/42⟩
def c50_6 (b s : ℝ) : V := ⟨3*b^4*s^2/35 + 32*b^3*s^3/105 + b^2*s^4/7, b^5*s^2/7 + 9*b^4*s^3/7 + 12*b^3*s^4/7 + 5*b^2*s^5/14, 4*b^5*s^2/105 + 6*b^4*s^3/35 + 4*b^3*s^4/35 + b^2*s^5/105, b^5*s/21 + 4*b^4*s^2/7 + 6*b^3*s^3/7 + 4*b^2*s^4/21⟩
def c50_7 (b s : ℝ) : V := ⟨-b^4*s^3/70 - 2*b^3*s^4/105, -3*b^5*s^3/56 - 3*b^4*s^4/14 - 3*b^3*s^5/28, -b^6*s^2/420 - b^5*s^3/35 - 3*b^4*s^4/70 - b^3*s^5/105, -b^5*s^2/28 - b^4*s^3/7 - b^3*s^4/14⟩
def c50_8 (_b _s : ℝ) : V := ⟨0, 0, 0, 0⟩
def c50_9 (_b _s : ℝ) : V := ⟨0, 0, 0, 0⟩
def c50_10 (_b _s : ℝ) : V := ⟨0, 0, 0, 0⟩
theorem row_5_0_01 (b s : ℝ) :
    band b s 1 5 (5) (c50_0 b s) zero (c50_1 b s) := by
  unfold band c50_0 c50_1 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_0_02 (b s : ℝ) :
    band b s 1 5 (4) (c50_1 b s) (c50_0 b s) (c50_2 b s) := by
  unfold band c50_0 c50_1 c50_2
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_0_03 (b s : ℝ) :
    band b s 1 5 (3) (c50_2 b s) (c50_1 b s) (c50_3 b s) := by
  unfold band c50_1 c50_2 c50_3
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_0_04 (b s : ℝ) :
    band b s 1 5 (2) (c50_3 b s) (c50_2 b s) (c50_4 b s) := by
  unfold band c50_2 c50_3 c50_4
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_0_05 (b s : ℝ) :
    band b s 1 5 (1) (c50_4 b s) (c50_3 b s) (c50_5 b s) := by
  unfold band c50_3 c50_4 c50_5
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_0_06 (b s : ℝ) :
    band b s 1 5 (0) (c50_5 b s) (c50_4 b s) (c50_6 b s) := by
  unfold band c50_4 c50_5 c50_6
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_0_07 (b s : ℝ) :
    band b s 1 5 (-1) (c50_6 b s) (c50_5 b s) (c50_7 b s) := by
  unfold band c50_5 c50_6 c50_7
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_0_08 (b s : ℝ) :
    band b s 1 5 (-2) (c50_7 b s) (c50_6 b s) (c50_8 b s) := by
  unfold band c50_6 c50_7 c50_8
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_0_09 (b s : ℝ) :
    band b s 1 5 (-3) (c50_8 b s) (c50_7 b s) (c50_9 b s) := by
  unfold band c50_7 c50_8 c50_9
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_0_10 (b s : ℝ) :
    band b s 1 5 (-4) (c50_9 b s) (c50_8 b s) (c50_10 b s) := by
  unfold band c50_10 c50_8 c50_9
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_0_11 (b s : ℝ) :
    band b s 1 5 (-5) (c50_10 b s) (c50_9 b s) zero := by
  unfold band c50_10 c50_9 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
def c51_0 (_b _s : ℝ) : V := ⟨0, 1, 0, 0⟩
def c51_1 (b s : ℝ) : V := ⟨-2/5, -5*b/2 - 3*s, 0, -2/3⟩
def c51_2 (b s : ℝ) : V := ⟨8*b/9 + 16*s/15, 20*b^2/9 + 70*b*s/9 + 10*s^2/3, b*s/9, 50*b/27 + 40*s/27⟩
def c51_3 (b s : ℝ) : V := ⟨-2*b^2/3 - 20*b*s/9 - s^2, -5*b^3/6 - 65*b^2*s/9 - 325*b*s^2/36 - 5*s^3/3, -5*b^2*s/18 - 2*b*s^2/9, -50*b^2/27 - 215*b*s/54 - 10*s^2/9⟩
def c51_4 (b s : ℝ) : V := ⟨4*b^3/21 + 32*b^2*s/21 + 40*b*s^2/21 + 8*s^3/21, 5*b^4/42 + 20*b^3*s/7 + 60*b^2*s^2/7 + 100*b*s^3/21 + 5*s^4/14, 5*b^3*s/21 + 32*b^2*s^2/63 + b*s^3/7, 50*b^3/63 + 80*b^2*s/21 + 20*b*s^2/7 + 20*s^3/63⟩
def c51_5 (b s : ℝ) : V := ⟨-b^4/63 - 8*b^3*s/21 - 8*b^2*s^2/7 - 40*b*s^3/63 - s^4/21, -b^5/252 - 55*b^4*s/126 - 10*b^3*s^2/3 - 40*b^2*s^3/9 - 275*b*s^4/252 - s^5/42, -5*b^4*s/63 - 8*b^3*s^2/21 - 2*b^2*s^3/7 - 2*b*s^4/63, -25*b^4/189 - 290*b^3*s/189 - 160*b^2*s^2/63 - 145*b*s^3/189 - 5*s^4/189⟩
def c51_6 (b s : ℝ) : V := ⟨8*b^4*s/315 + 8*b^3*s^2/35 + 32*b^2*s^3/105 + 4*b*s^4/63, b^5*s/63 + 29*b^4*s^2/63 + 32*b^3*s^3/21 + 58*b^2*s^4/63 + 5*b*s^5/63, b^5*s/126 + 32*b^4*s^2/315 + 6*b^3*s^3/35 + 16*b^2*s^4/315 + b*s^5/630, b^5/189 + 44*b^4*s/189 + 8*b^3*s^2/9 + 16*b^2*s^3/27 + 11*b*s^4/189⟩
def c51_7 (b s : ℝ) : V := ⟨-b^4*s^2/105 - 4*b^3*s^3/105 - 2*b^2*s^4/105, -b^5*s^2/84 - b^4*s^3/7 - 3*b^3*s^4/14 - b^2*s^5/21, -2*b^5*s^2/315 - b^4*s^3/35 - 2*b^3*s^4/105 - b^2*s^5/630, -b^5*s/126 - 2*b^4*s^2/21 - b^3*s^3/7 - 2*b^2*s^4/63⟩
def c51_8 (_b _s : ℝ) : V := ⟨0, 0, 0, 0⟩
def c51_9 (_b _s : ℝ) : V := ⟨0, 0, 0, 0⟩
def c51_10 (_b _s : ℝ) : V := ⟨0, 0, 0, 0⟩
theorem row_5_1_01 (b s : ℝ) :
    band b s 1 5 (5) (c51_0 b s) zero (c51_1 b s) := by
  unfold band c51_0 c51_1 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_1_02 (b s : ℝ) :
    band b s 1 5 (4) (c51_1 b s) (c51_0 b s) (c51_2 b s) := by
  unfold band c51_0 c51_1 c51_2
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_1_03 (b s : ℝ) :
    band b s 1 5 (3) (c51_2 b s) (c51_1 b s) (c51_3 b s) := by
  unfold band c51_1 c51_2 c51_3
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_1_04 (b s : ℝ) :
    band b s 1 5 (2) (c51_3 b s) (c51_2 b s) (c51_4 b s) := by
  unfold band c51_2 c51_3 c51_4
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_1_05 (b s : ℝ) :
    band b s 1 5 (1) (c51_4 b s) (c51_3 b s) (c51_5 b s) := by
  unfold band c51_3 c51_4 c51_5
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_1_06 (b s : ℝ) :
    band b s 1 5 (0) (c51_5 b s) (c51_4 b s) (c51_6 b s) := by
  unfold band c51_4 c51_5 c51_6
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_1_07 (b s : ℝ) :
    band b s 1 5 (-1) (c51_6 b s) (c51_5 b s) (c51_7 b s) := by
  unfold band c51_5 c51_6 c51_7
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_1_08 (b s : ℝ) :
    band b s 1 5 (-2) (c51_7 b s) (c51_6 b s) (c51_8 b s) := by
  unfold band c51_6 c51_7 c51_8
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_1_09 (b s : ℝ) :
    band b s 1 5 (-3) (c51_8 b s) (c51_7 b s) (c51_9 b s) := by
  unfold band c51_7 c51_8 c51_9
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_1_10 (b s : ℝ) :
    band b s 1 5 (-4) (c51_9 b s) (c51_8 b s) (c51_10 b s) := by
  unfold band c51_10 c51_8 c51_9
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_1_11 (b s : ℝ) :
    band b s 1 5 (-5) (c51_10 b s) (c51_9 b s) zero := by
  unfold band c51_10 c51_9 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
def c52_0 (_b _s : ℝ) : V := ⟨0, 0, 1, 0⟩
def c52_1 (b s : ℝ) : V := ⟨0, 0, -14*b/5 - 12*s/5, -3⟩
def c52_2 (b s : ℝ) : V := ⟨0, 2*b*s, 14*b^2/5 + 32*b*s/5 + 2*s^2, 8*b + 20*s/3⟩
def c52_3 (b s : ℝ) : V := ⟨-b*s/3, -15*b^2*s/4 - 5*b*s^2, -7*b^3/6 - 6*b^2*s - 5*b*s^2 - 2*s^3/3, -15*b^2/2 - 50*b*s/3 - 5*s^2⟩
def c52_4 (b s : ℝ) : V := ⟨4*b^2*s/7 + 16*b*s^2/21, 15*b^3*s/7 + 60*b^2*s^2/7 + 30*b*s^3/7, b^4/6 + 16*b^3*s/7 + 30*b^2*s^2/7 + 32*b*s^3/21 + s^4/14, 20*b^3/7 + 100*b^2*s/7 + 80*b*s^2/7 + 10*s^3/7⟩
def c52_5 (b s : ℝ) : V := ⟨-2*b^3*s/7 - 8*b^2*s^2/7 - 4*b*s^3/7, -5*b^4*s/14 - 30*b^3*s^2/7 - 45*b^2*s^3/7 - 10*b*s^4/7, -2*b^4*s/7 - 10*b^3*s^2/7 - 8*b^2*s^3/7 - b*s^4/7, -5*b^4/14 - 100*b^3*s/21 - 60*b^2*s^2/7 - 20*b*s^3/7 - 5*s^4/42⟩
def c52_6 (b s : ℝ) : V := ⟨4*b^4*s/105 + 16*b^3*s^2/35 + 24*b^2*s^3/35 + 16*b*s^4/105, 4*b^4*s^2/7 + 18*b^3*s^3/7 + 12*b^2*s^4/7 + b*s^5/7, b^4*s^2/7 + 32*b^3*s^3/105 + 3*b^2*s^4/35, 10*b^4*s/21 + 16*b^3*s^2/7 + 12*b^2*s^3/7 + 4*b*s^4/21⟩
def c52_7 (b s : ℝ) : V := ⟨-4*b^4*s^2/105 - 6*b^3*s^3/35 - 4*b^2*s^4/35 - b*s^5/105, -3*b^4*s^3/14 - 3*b^3*s^4/7 - 3*b^2*s^5/28, -2*b^4*s^3/105 - b^3*s^4/70, -b^4*s^2/7 - 2*b^3*s^3/7 - b^2*s^4/14⟩
def c52_8 (_b _s : ℝ) : V := ⟨0, 0, 0, 0⟩
def c52_9 (_b _s : ℝ) : V := ⟨0, 0, 0, 0⟩
def c52_10 (_b _s : ℝ) : V := ⟨0, 0, 0, 0⟩
theorem row_5_2_01 (b s : ℝ) :
    band b s 1 5 (5) (c52_0 b s) zero (c52_1 b s) := by
  unfold band c52_0 c52_1 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_2_02 (b s : ℝ) :
    band b s 1 5 (4) (c52_1 b s) (c52_0 b s) (c52_2 b s) := by
  unfold band c52_0 c52_1 c52_2
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_2_03 (b s : ℝ) :
    band b s 1 5 (3) (c52_2 b s) (c52_1 b s) (c52_3 b s) := by
  unfold band c52_1 c52_2 c52_3
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_2_04 (b s : ℝ) :
    band b s 1 5 (2) (c52_3 b s) (c52_2 b s) (c52_4 b s) := by
  unfold band c52_2 c52_3 c52_4
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_2_05 (b s : ℝ) :
    band b s 1 5 (1) (c52_4 b s) (c52_3 b s) (c52_5 b s) := by
  unfold band c52_3 c52_4 c52_5
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_2_06 (b s : ℝ) :
    band b s 1 5 (0) (c52_5 b s) (c52_4 b s) (c52_6 b s) := by
  unfold band c52_4 c52_5 c52_6
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_2_07 (b s : ℝ) :
    band b s 1 5 (-1) (c52_6 b s) (c52_5 b s) (c52_7 b s) := by
  unfold band c52_5 c52_6 c52_7
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_2_08 (b s : ℝ) :
    band b s 1 5 (-2) (c52_7 b s) (c52_6 b s) (c52_8 b s) := by
  unfold band c52_6 c52_7 c52_8
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_2_09 (b s : ℝ) :
    band b s 1 5 (-3) (c52_8 b s) (c52_7 b s) (c52_9 b s) := by
  unfold band c52_7 c52_8 c52_9
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_2_10 (b s : ℝ) :
    band b s 1 5 (-4) (c52_9 b s) (c52_8 b s) (c52_10 b s) := by
  unfold band c52_10 c52_8 c52_9
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_2_11 (b s : ℝ) :
    band b s 1 5 (-5) (c52_10 b s) (c52_9 b s) zero := by
  unfold band c52_10 c52_9 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
def c53_0 (_b _s : ℝ) : V := ⟨0, 0, 0, 1⟩
def c53_1 (b s : ℝ) : V := ⟨0, -3*b*s/2, -3*b*s/10, -3*b - 5*s/2⟩
def c53_2 (b s : ℝ) : V := ⟨b*s/3, 10*b^2*s/3 + 25*b*s^2/6, 4*b^2*s/5 + 2*b*s^2/3, 10*b^2/3 + 70*b*s/9 + 20*s^2/9⟩
def c53_3 (b s : ℝ) : V := ⟨-2*b^2*s/3 - 5*b*s^2/6, -5*b^3*s/2 - 215*b^2*s^2/24 - 25*b*s^3/6, -3*b^3*s/4 - 5*b^2*s^2/3 - b*s^3/2, -5*b^3/3 - 325*b^2*s/36 - 65*b*s^2/9 - 5*s^3/6⟩
def c53_4 (b s : ℝ) : V := ⟨3*b^3*s/7 + 32*b^2*s^2/21 + 5*b*s^3/7, 5*b^4*s/7 + 45*b^3*s^2/7 + 60*b^2*s^3/7 + 25*b*s^4/14, 2*b^4*s/7 + 10*b^3*s^2/7 + 8*b^2*s^3/7 + b*s^4/7, 5*b^4/14 + 100*b^3*s/21 + 60*b^2*s^2/7 + 20*b*s^3/7 + 5*s^4/42⟩
def c53_5 (b s : ℝ) : V := ⟨-2*b^4*s/21 - 6*b^3*s^2/7 - 8*b^2*s^3/7 - 5*b*s^4/21, -5*b^5*s/84 - 145*b^4*s^2/84 - 40*b^3*s^3/7 - 145*b^2*s^4/42 - 25*b*s^5/84, -b^5*s/28 - 10*b^4*s^2/21 - 6*b^3*s^3/7 - 2*b^2*s^4/7 - b*s^5/84, -b^5/42 - 275*b^4*s/252 - 40*b^3*s^2/9 - 10*b^2*s^3/3 - 55*b*s^4/126 - s^5/252⟩
def c53_6 (b s : ℝ) : V := ⟨b^5*s/210 + 16*b^4*s^2/105 + 18*b^3*s^3/35 + 32*b^2*s^4/105 + b*s^5/42, 11*b^5*s^2/84 + 4*b^4*s^3/3 + 2*b^3*s^4 + 11*b^2*s^5/21 + b*s^6/84, b^5*s^2/21 + 8*b^4*s^3/35 + 6*b^3*s^4/35 + 2*b^2*s^5/105, 5*b^5*s/63 + 58*b^4*s^2/63 + 32*b^3*s^3/21 + 29*b^2*s^4/63 + b*s^5/63⟩
def c53_7 (b s : ℝ) : V := ⟨-b^5*s^2/210 - 2*b^4*s^3/35 - 3*b^3*s^4/35 - 2*b^2*s^5/105, -b^5*s^3/14 - 9*b^4*s^4/28 - 3*b^3*s^5/14 - b^2*s^6/56, -b^5*s^3/70 - b^4*s^4/35 - b^3*s^5/140, -b^5*s^2/21 - 3*b^4*s^3/14 - b^3*s^4/7 - b^2*s^5/84⟩
def c53_8 (_b _s : ℝ) : V := ⟨0, 0, 0, 0⟩
def c53_9 (_b _s : ℝ) : V := ⟨0, 0, 0, 0⟩
def c53_10 (_b _s : ℝ) : V := ⟨0, 0, 0, 0⟩
theorem row_5_3_01 (b s : ℝ) :
    band b s 1 5 (5) (c53_0 b s) zero (c53_1 b s) := by
  unfold band c53_0 c53_1 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_3_02 (b s : ℝ) :
    band b s 1 5 (4) (c53_1 b s) (c53_0 b s) (c53_2 b s) := by
  unfold band c53_0 c53_1 c53_2
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_3_03 (b s : ℝ) :
    band b s 1 5 (3) (c53_2 b s) (c53_1 b s) (c53_3 b s) := by
  unfold band c53_1 c53_2 c53_3
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_3_04 (b s : ℝ) :
    band b s 1 5 (2) (c53_3 b s) (c53_2 b s) (c53_4 b s) := by
  unfold band c53_2 c53_3 c53_4
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_3_05 (b s : ℝ) :
    band b s 1 5 (1) (c53_4 b s) (c53_3 b s) (c53_5 b s) := by
  unfold band c53_3 c53_4 c53_5
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_3_06 (b s : ℝ) :
    band b s 1 5 (0) (c53_5 b s) (c53_4 b s) (c53_6 b s) := by
  unfold band c53_4 c53_5 c53_6
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_3_07 (b s : ℝ) :
    band b s 1 5 (-1) (c53_6 b s) (c53_5 b s) (c53_7 b s) := by
  unfold band c53_5 c53_6 c53_7
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_3_08 (b s : ℝ) :
    band b s 1 5 (-2) (c53_7 b s) (c53_6 b s) (c53_8 b s) := by
  unfold band c53_6 c53_7 c53_8
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_3_09 (b s : ℝ) :
    band b s 1 5 (-3) (c53_8 b s) (c53_7 b s) (c53_9 b s) := by
  unfold band c53_7 c53_8 c53_9
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_3_10 (b s : ℝ) :
    band b s 1 5 (-4) (c53_9 b s) (c53_8 b s) (c53_10 b s) := by
  unfold band c53_10 c53_8 c53_9
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem row_5_3_11 (b s : ℝ) :
    band b s 1 5 (-5) (c53_10 b s) (c53_9 b s) zero := by
  unfold band c53_10 c53_9 zero
  dsimp only
  refine ⟨?_,?_,?_,?_⟩ <;> ring
end Resonance
