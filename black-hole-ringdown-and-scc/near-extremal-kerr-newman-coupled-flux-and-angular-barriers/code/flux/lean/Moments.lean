import KNRem
namespace Fold

-- Sparse monomials (power of x, power of alpha, coefficient).
abbrev Term := ℕ × ℕ × ℚ
def times (p q : List Term) : List Term :=
  p.flatMap fun (i,j,c) => q.map fun (k,l,b) => (i+k,j+l,c*b)
def cube (m : ℚ) : List Term := [(3,0,1),(2,1,3*m),(1,2,3*m^2),(0,3,m^3)]
def shape (m t : ℚ) : List Term :=
  let D := if m = 0 then 1-t else if m = 1 then 1+t/2 else 0
  let H := if m = 0 then 1-t else if m = 1 then 1-t/2 else 1+t
  [(0,0,4*D),(2,0,D+H),(1,1,2*m*H - if m = 1 then 3*t else 0),(0,2,4*H)]
def leading (m t : ℚ) : List Term :=
  times (times (cube m) [(1,0,4/9),(3,0,4/9)]) (shape m t)
def vary (m : ℚ) (first : Bool) (p : List Term) : List Term :=
  p.flatMap fun (i,j,c) =>
    if first then [(i+1,j,-(i+5/2:ℚ)*c),(i,j+1,-(i+1/2:ℚ)*m*c)]
    else [(i+1,j,-c/4)]
def moment : ℕ → ℚ
  | 1 => 1/24
  | 3 => 1/240
  | 5 => 1/504
  | 7 => 1/480
  | 9 => 1/264
  | _ => 0
def integrate (m : ℚ) (p : List Term) (k : ℕ) : ℚ :=
  (p.map fun (i,j,c) =>
    (if j=k then c*moment i*(if m=0 then 1 else 2) else 0) +
    (if i+j+1=k then c*(-m)^(i+1)/(i+1:ℚ) else 0)).sum
def coeff (t : ℚ) (first : Bool) (k : ℕ) : ℚ :=
  ([0,1,2].map fun m => integrate m (vary m first (leading m t)) k).sum
def poly (t : ℚ) (first : Bool) := (List.range 11).map (coeff t first)

set_option maxHeartbeats 6000000
set_option maxRecDepth 8192

theorem leading_mean : poly 0 false =
  [-59/5544,0,-223/3240,0,-1457/11340,0,1/135,0,671/3780,0,52/567] := by decide +kernel
theorem leading_pole : poly 1 false =
  [-59/5544,0,-2239/22680,0,-1271/5670,0,1/90,0,328/945,0,59/324] := by decide +kernel
theorem leading_equator : poly (-1/2) false =
  [-59/5544,0,-611/11340,0,-1829/22680,0,1/180,0,701/7560,0,211/4536] := by decide +kernel
theorem first_mean : poly 0 true =
  [-1019/2772,0,-2153/756,0,-39677/5670,0,-23/5,0,3319/1890,0,1816/2835] := by decide +kernel
theorem first_pole : poly 1 true =
  [-1019/2772,0,-9487/2268,0,-34933/2835,0,-2381/270,0,3256/945,0,1031/810] := by decide +kernel
theorem first_equator : poly (-1/2) true =
  [-1019/2772,0,-4945/2268,0,-9833/2268,0,-269/108,0,689/756,0,3679/11340] := by decide +kernel

theorem variation (x h L Lx : ℝ) :
    -(1/4)*L*(4*x-2*(x+h)) - ((2*x+h)*L + (x+h)*x*Lx) =
       -(5/2*x+h/2)*L - (x+h)*x*Lx := by ring

theorem monomial (x h k c : ℝ) :
    -(5/2*x+h/2)*c - (x+h)*k*c =
    -(k+5/2)*x*c - (k+1/2)*h*c := by ring

theorem bose_reflection (x : ℝ) (hx : x ≠ 0) :
    KNRem.bose (-x) = -1-KNRem.bose x := by
  have hn := KNRem.exp_sub_one_ne x hx
  unfold KNRem.bose
  rw [mul_neg, Real.exp_neg]
  have hp := Real.exp_pos (2*Real.pi*x)
  have hn2 : 1 - Real.exp (2*Real.pi*x) ≠ 0 := by intro h; apply hn; linarith
  field_simp
  ring

theorem fermion_reflection (x : ℝ) :
    1/(Real.exp (-x)+1) = 1-1/(Real.exp x+1) := by
  rw [Real.exp_neg]
  have hp := Real.exp_pos x
  field_simp
  ring

theorem symmetrize (p m : ℝ) :
    (4+p^2)*(1+m/2)+(1-m/2)*(3+p^2)-3*p*m =
    7+2*p^2 + m*(1/2-3*p) := by ring

theorem no_quartic (b : ℝ) :
    15*b/8-15*(1-b)/2 = 0 ↔ b = 4/5 := by constructor <;> intro h <;> linarith

theorem first_decomposition (a t : ℝ) :
    KNRem.E0 a + t*KNRem.E2 a =
    ((1+2*t)*KNRem.P1 a + 2*(1-t)*KNRem.Q1 a)/3 := by
  unfold KNRem.P1 KNRem.Q1
  ring

theorem leading_decomposition (a t : ℝ) :
    KNRem.F0 a + t*KNRem.F2 a =
    ((1+2*t)*KNRem.P a + 2*(1-t)*KNRem.Q a)/3 := by
  unfold KNRem.P KNRem.Q
  ring
end Fold
