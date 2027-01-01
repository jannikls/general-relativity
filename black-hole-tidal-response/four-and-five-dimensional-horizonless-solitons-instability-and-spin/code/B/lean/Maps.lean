import Bridge
namespace Maps

/-- Elementary polynomials of four signed numerators. -/
noncomputable def e2 (a b c d : ℝ) := a*b+a*c+a*d+b*c+b*d+c*d
noncomputable def e3 (a b c d : ℝ) := a*b*c+a*b*d+a*c*d+b*c*d

set_option maxHeartbeats 15000000 in
theorem running_data (h R a b c : ℝ) :
    let m := R-1
    let N := m+h
    let d := N^2-m^2
    let l := a*b*c
    let S := a+b+c
    let H := a*b+b*c+c*a
    let g := l*(2-h)-2*R*S
    let F := 16*R^2-g^2
    let A := g+4*R*a
    let B := g+4*R*b
    let C := g+4*R*c
    let D := 4*l-3*g-4*R*S
    let M0 := 4*R^2*(2*m+h*H)+2*g*R*h*S+h*g^2
    let D0 := 4*R^2*(-2*N+h*H)+2*g*R*h*l
    A+B+C+D = 4*l ∧
    e3 A B C D = (4*l)*(F+2*M0) ∧
    4*(D0^2-M0^2) = d*(A*B*C*D-e2 A B C D*F+F^2)-4*d^2*l^2*F := by
  dsimp only [e2,e3]
  refine ⟨?_,?_,?_⟩ <;> ring

set_option maxHeartbeats 25000000 in
theorem dyonic_data (m d s : ℝ) :
    let n := m^2+d
    let U := m+1
    let V := m-1
    let L := U+s^3*V
    let B := U^2-s^3*V^2
    let W := L^2-4*s^3*n
    let H := U^2-s^2*V^2
    let K := U^2-s^4*V^2
    let A := m*H*L^2+4*s^2*n*((1-s)*U*V*L-m*K)
    let F := (1-s)^3*B*L^2
    let a := 2*s-U+s^2*V
    let b := 8*s-3*a
    let M4 := 2*(1-s)^2*(s*A+B*(1+s)*W*m)
    let D4 := (1-s)^2*(-2*s*m*A-2*d*s*(H*L^2-4*s^2*n*K)-2*B*(1+s)*W*n)
    let j2 := 4*d^2*s^3*W
    W = (U-s^3*V)^2-4*s^3*(1+d) ∧
    2*(a^3+3*a^2*b)*s*W = (8*s)*(2*F+M4) ∧
    D4^2-n*M4^2 = 4*n*d*(a^3*b*(s*W)^2-(3*a^2+3*a*b)*s*W*F+F^2)-16*n*j2*F := by
  dsimp only
  refine ⟨?_,?_,?_⟩ <;> ring

end Maps
