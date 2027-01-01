import Mathlib
/- M=1. The letter p below is C/3. The lower off-diagonal entry is R + i I. -/
namespace KN
noncomputable section
set_option maxHeartbeats 6000000

def X (p l x v d t u : ℝ) :=
  -8*v*(v^2+x^2) + 4*d*((l^2+u^2-9*p^2+2)*v+2*p*u*x-3*t*v^2-t*x^2)
  + d^2*t*(l^2+u^2-19*p^2-2*p*l-6*t*v+4) - d^3*t^3
def Y (p l x v d t u : ℝ) :=
  4*d*v*((3*p-l)*v-u*x) + d^2*((3*p-l)*(9*p^2-l^2-2)
  +(10*p-2*l)*t*v+(l-p)*u^2) + d^3*(p-l)*t^2
def Z (p l x v d t u : ℝ) :=
  4*d*v*((3*p-l)*x+u*v) + d^2*((3*p^2+2*p*l-l^2+2*t*v-u^2-2)*u+4*p*t*x)
  + d^3*t^2*u
def T (p l v d t u : ℝ) :=
  d^2*(-2*v*((3*p-l)^2+u^2)+d*t*(l^2+u^2-3*p^2-2*p*l)-d^2*t^3)

def detH (a b c d : ℝ) := a*d - b^2 - c^2
def detB (p l x v d t u : ℝ) :=
  detH (X p l x v d t u) (Y p l x v d t u) (Z p l x v d t u) (T p l v d t u)

def car (l v d t u : ℝ) := l^2 + u^2 - 2*t*v - t^2*d
def angN (p l K F : ℝ) :=
  (l-3*p)^2*(K-9*p^2+2)^2 - (l^2-K)*K^2
  + p*(K-l^2)*(117*p^3-24*p^2*l-14*p*K-24*p+8*l)
  + 4*(K-3*p^2-2*p*l)*F

def localN (p l x v d t u : ℝ) :=
  angN p l (car l v d t u) ((u-2*p*t*x)^2+(1-4*p^2)*(x^2-d)*t^2)

theorem local_determinant (p l x v d t u : ℝ) :
    -detB p l x v d t u = (4*(u-2*p*t*x)^2 + localN p l x v d t u)*d^4 := by
  unfold detB detH X Y Z T localN angN car
  ring

def del (a Q r : ℝ) := r^2 - 2*r + a^2 + Q^2
def moment (a m w r : ℝ) := w*(r^2+a^2)-a*m
def coupling (Q w : ℝ) := 2*Q^2*w/(1-Q^2)
def linear (Q w r : ℝ) := 2*Q*w*(r-Q^2)/(1-Q^2)
def K (Q l z m : ℝ) := l^2 + 4*Q^2*z*((1-Q^2)*m-z)/(1-Q^2)^2
def N (Q l z m : ℝ) :=
  angN (1/(2*Q)) l (K Q l z m) (4*Q^2*z^2/(1-Q^2))
def fluxC (Q l a w m : ℝ) := 2*Q^2*w^2 + N Q l (a*w) m/8
def physicalDet (Q l a w m r : ℝ) := detB (1/(2*Q)) l (r-1)
  (moment a m w r) (del a Q r) (coupling Q w) (linear Q w r)

variable {Q : ℝ}

theorem shift_identity (hq : Q ≠ 0) (hd : 1-Q^2 ≠ 0) (w r : ℝ) :
    linear Q w r - 2*(1/(2*Q))*coupling Q w*(r-1) = 2*Q*w := by
  unfold linear coupling
  field_simp
  ring

theorem k_identity (hd : 1-Q^2 ≠ 0) (l a w m r : ℝ) :
    car l (moment a m w r) (del a Q r) (coupling Q w) (linear Q w r) =
    K Q l (a*w) m := by
  unfold car K moment del coupling linear
  field_simp
  ring

theorem correction_identity (hq : Q ≠ 0) (hd : 1-Q^2 ≠ 0) (a w r : ℝ) :
    (2*Q*w)^2+(1-4*(1/(2*Q))^2)*((r-1)^2-del a Q r)*(coupling Q w)^2 =
    4*Q^2*(a*w)^2/(1-Q^2) := by
  unfold del coupling
  field_simp
  ring

theorem local_to_angular (hq : Q ≠ 0) (hd : 1-Q^2 ≠ 0) (l a w m r : ℝ) :
    localN (1/(2*Q)) l (r-1) (moment a m w r) (del a Q r)
      (coupling Q w) (linear Q w r) = N Q l (a*w) m := by
  unfold localN N
  rw [shift_identity hq hd, k_identity hd, correction_identity hq hd]

theorem all_m_determinant (hq : Q ≠ 0) (hd : 1-Q^2 ≠ 0) (l a w m r : ℝ) :
    -physicalDet Q l a w m r = 8*fluxC Q l a w m*(del a Q r)^4 := by
  unfold physicalDet fluxC
  rw [local_determinant, local_to_angular hq hd, shift_identity hq hd]
  ring

def expanded (Q l z m k : ℝ) :=
  (l-3/(2*Q))^2*(k-(3/(2*Q))^2+2)^2 - (l^2-k)*k^2
  + k*(2*(7+8*Q^2-8*Q^4)*z^2/(1-Q^2)^2-14*m*z/(1-Q^2))
  + (4*l/Q)*((2*Q^2-3)*(2*Q^2-1)*z^2/(1-Q^2)^2+(4*Q^2-3)*m*z/(1-Q^2))
  + (3/(4*Q^2))*((16*Q^4+16*Q^2-39)*z^2/(1-Q^2)^2+(39-32*Q^2)*m*z/(1-Q^2))

theorem closed_form (hq : Q ≠ 0) (hd : 1-Q^2 ≠ 0) (l z m : ℝ) :
    N Q l z m = expanded Q l z m (K Q l z m) := by
  unfold N angN expanded
  have eq : K Q l z m - l^2 = 4*Q^2*z*((1-Q^2)*m-z)/(1-Q^2)^2 := by
    unfold K
    ring
  rw [eq]
  generalize K Q l z m = k
  field_simp
  ring

end
end KN
