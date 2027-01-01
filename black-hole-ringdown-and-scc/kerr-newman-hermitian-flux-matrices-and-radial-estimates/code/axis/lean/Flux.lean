import Mathlib
/- D=1-Q², h=r-1, d=Δ, u=(λ-C)/Q, y=ω/D. The four real
   polynomials encode the *unscaled* physical w,w♯ flux. -/
namespace KN
noncomputable section
set_option maxHeartbeats 16000000
set_option maxRecDepth 8192
set_option linter.unusedSimpArgs false
def rot (D h d : ℝ) := d+D-h^2
def st (D h d : ℝ) := D*(d+D+2*h+1)
def mid (D h d : ℝ) := d+D*(D+2*h+1)
def ff (D h d : ℝ) := st D h d ^ 2 + (1-D)*rot D h d*d
def aa (D h d u : ℝ) :=
  2*d*(1-D)*(2*mid D h d-(1-D)*d)*u^2+4*d*(3*mid D h d-2*(1-D)*d)*u+
  8*D*(-D*h^2+D*d-2*h^3-h^2+3*h*d+d)
def ac (D h d : ℝ) := -8*(ff D h d*mid D h d + (1-D)*rot D h d*d*st D h d)
def bb (D _h d u : ℝ) := d*u*((1-D)*u^2+3*u+2)
def bc (D h d u : ℝ) :=
  -4*ff D h d*u+4*(-2*D^3*h-6*D^2*h^2-2*D^2*h*d-2*D^2*h+2*D^2*d-4*D*h^3-
  2*D*h^2*d-2*D*h^2+4*D*h*d+2*D*d^2+D*d+h^2*d-d^2)
def ii (D h d u : ℝ) :=
  -2*d*(1-D)*(D+h)*u^2-4*(h*(mid D h d+D*d)+D*d)*u-4*D*d
def ic (D h d : ℝ) := 8*(D+h)*ff D h d
def ee (D h d u : ℝ) := -2*(mid D h d-2*(1-D)*d)*u^2+4*d*u
def ec (D h d : ℝ) := -8*(ff D h d-rot D h d*st D h d)
def n0 (D u : ℝ) := u^2*((1-D)*u^2+3*u+2)^2
def n2 (D A u : ℝ) := 16*D^2-4*A*(3*(1-D)^2*u^4+12*(1-D)*u^3+
  (4*(1-D)^2+10)*u^2+(8*(1-D)-4)*u)
def n4 (D A u : ℝ) := 16*A^2*(3*(1-D)^2*u^2+6*(1-D)*u+(1-2*D)^2)
def n6 (D A : ℝ) := -64*(1-D)^2*A^3
def nstar (D A u y : ℝ) := n0 D u+n2 D A u*y^2+n4 D A u*y^4+n6 D A*y^6
def b11 (D h d u y : ℝ) := aa D h d u*y+ac D h d*y^3
def b21r (Q D h d u y : ℝ) := Q*d*(bb D h d u+bc D h d u*y^2)
def b21i (Q D h d u y : ℝ) := Q*d*(ii D h d u*y+ic D h d*y^3)
def b22 (Q D h d u y : ℝ) := Q^2*d^2*(ee D h d u*y+ec D h d*y^3)
def ts (Q D A u y : ℝ) := Q^2*nstar D A u y/8

theorem rot_eq (A q r : ℝ) : rot (1-q) (r-1) (r^2-2*r+A+q) = A := by unfold rot; ring
theorem st_eq (A q r : ℝ) : st (1-q) (r-1) (r^2-2*r+A+q) = (1-q)*(r^2+A) := by unfold st; ring
theorem mid_eq (D h d : ℝ) : mid D h d = st D h d + (1-D)*d := by unfold mid st; ring
theorem ff_eq (D h d : ℝ) : ff D h d = mid D h d ^ 2 - (1-D)*d*((h+D)^2+st D h d) := by
  unfold ff st mid rot; ring
theorem coeff_zero (D h d u : ℝ) : bb D h d u ^ 2 = d^2*n0 D u := by unfold bb n0; ring
theorem coeff_two (D h d u : ℝ) :
    2*bb D h d u*bc D h d u + ii D h d u ^ 2 - aa D h d u*ee D h d u =
    d^2*n2 D (rot D h d) u := by
  unfold bb bc ii aa ee n2 ff mid st rot
  ring
theorem coeff_four (D h d u : ℝ) :
    bc D h d u ^ 2 + 2*ii D h d u*ic D h d - aa D h d u*ec D h d - ac D h d*ee D h d u =
    d^2*n4 D (rot D h d) u := by
  unfold bc ii ic aa ec ac ee n4 ff mid st rot
  ring
theorem coeff_six (D h d : ℝ) :
    ic D h d ^ 2 - ac D h d*ec D h d = d^2*n6 D (rot D h d) := by
  unfold ic ac ec n6 ff mid st rot
  ring

theorem minus_det (Q D h d u y : ℝ) :
    b21r Q D h d u y ^ 2 + b21i Q D h d u y ^ 2 - b11 D h d u y*b22 Q D h d u y =
    8 * ts Q D (rot D h d) u y * d^4 := by
  unfold b21r b21i b11 b22 ts nstar
  linear_combination Q^2*d^2*(coeff_zero D h d u) + Q^2*d^2*y^2*(coeff_two D h d u) +
    Q^2*d^2*y^4*(coeff_four D h d u) + Q^2*d^2*y^6*(coeff_six D h d)

def raw (Q w A l : ℝ) :=
  let C := 3/(2*Q)
  let B := A*(2*Q/(1-Q^2))^2*w^2
  let X := l^2-B
  let g := 1/Q-2*Q
  2*Q^2*w^2 + ((l-C)^2*(X-C^2+2)^2-B*(X^2-(2*C^2-g^2)*X-g*(3/Q^2-2)*l+
    117/(16*Q^4)-3/Q^2-3))/8

theorem ts_eq (Q A u y : ℝ) (hq : Q ≠ 0) (hd : 1-Q^2 ≠ 0) :
    ts Q (1-Q^2) A u y = raw Q ((1-Q^2)*y) A (Q*u+3/(2*Q)) := by
  unfold raw ts nstar n0 n2 n4 n6
  dsimp only
  field_simp
  ring

theorem physical_det (Q A r w l d D h y u : ℝ) (hq : Q ≠ 0) (hD : 1-Q^2 ≠ 0)
    (hd : d = r^2-2*r+A+Q^2) (he : D = 1-Q^2) (hh : h = r-1)
    (hy : y = w/(1-Q^2)) (hu : u = (l-3/(2*Q))/Q) :
    b21r Q D h d u y ^ 2 + b21i Q D h d u y ^ 2 - b11 D h d u y*b22 Q D h d u y =
    8 * raw Q w A l * d^4 := by
  rw [minus_det, he, hh, hd, rot_eq, ts_eq Q A u y hq hD]
  rw [show (1-Q^2)*y = w by rw [hy]; field_simp,
      show Q*u+3/(2*Q) = l by rw [hu]; field_simp; ring]

theorem hermitian_det (a b c d : ℝ) :
    Matrix.det (!![(a:ℂ), (b:ℂ) - c*Complex.I; (b:ℂ) + c*Complex.I, (d:ℂ)]) =
    ((a*d-b^2-c^2:ℝ):ℂ) := by
  rw [Matrix.det_fin_two]
  simp
  linear_combination (c:ℂ)^2 * Complex.I_sq
end
end KN
