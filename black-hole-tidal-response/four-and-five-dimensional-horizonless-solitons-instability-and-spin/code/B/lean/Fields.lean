import Maps
namespace Fields
set_option maxHeartbeats 65000000 in
theorem running_field (h R a b c r u : ℝ) :
    let m := R-1
    let N := m+h
    let d := N^2-m^2
    let G := r^2-u^2+d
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
    let X := r+m-N-u
    let Y := r+m+N+u
    let mu := g*X^2*(Y-2*N)-4*R*X*h*S*(r+m)+2*R*l*h*((-h-2*u)*X-2*h*Y)
    let L := d*(Maps.e2 A B C D-2*F)+4*d^2*l^2
    (g*X-4*R*l*h)*G-mu = -2*d*l*X*(r-1) ∧
    16*R^2*Y*G*(X+h*a*b)*(X+h*b*c)*(X+h*c*a)-mu^2 =
    X^2*(G*(F*G+4*M0*r+4*D0*u+L)-4*d^2*l^2*(r-1)^2) := by
  dsimp only [Maps.e2]
  constructor <;> ring

set_option maxHeartbeats 125000000 in
theorem dyonic_field (m d s r v : ℝ) :
    let n := m^2+d
    let G := r^2-n*v^2+d
    let U := m+1
    let V := m-1
    let L := U+s^3*V
    let B := U^2-s^3*V^2
    let W := L^2-4*s^3*n
    let H := U^2-s^2*V^2
    let K := U^2-s^4*V^2
    let A := m*H*L^2+4*s^2*n*((1-s)*U*V*L-m*K)
    let f := s*(2*A*(r-m*v)-2*d*((H*v-(U^2+s^2*V^2))*L^2+4*s^2*n*(U^2+s^4*V^2-K*v)))
    let z := (1-s^2)*W*(2*m*(r-m*v)-2*d*v)-2*d*W*(1+s^2)
    let y := 2*(1-s^2)*B*(r-m*v)-4*d*s^2*(U-s*V-(U+s*V)*v)
    let F := (1-s)^3*B*L^2
    let a := 2*s-U+s^2*V
    let b := 8*s-3*a
    let M4 := 2*(1-s)^2*(s*A+B*(1+s)*W*m)
    let D4 := (1-s)^2*(-2*s*m*A-2*d*s*(H*L^2-4*s^2*n*K)-2*B*(1+s)*W*n)
    let j2 := 4*d^2*s^3*W
    let T := d*((3*a^2+3*a*b)*s*W-2*F)+4*j2
    (G*(1-s)*B*L^2+f)*(G*(1-s)^2*L^2+z)-s*W*n*y^2 =
    L^2*(G*(G*F+M4*r+D4*v+T)-4*j2*(r-1)^2) := by
  dsimp only
  ring

end Fields
