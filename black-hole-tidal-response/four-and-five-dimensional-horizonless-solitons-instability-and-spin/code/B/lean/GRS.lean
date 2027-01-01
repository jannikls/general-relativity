import Fields
namespace GRS
set_option maxHeartbeats 3000000 in
theorem auxiliary (P Q p r x : ℝ) (hp : P*Q = (p^2-1)*(P+Q+1)) :
    let d := p^2-1
    let G := r^2-p^2*x^2+d
    let A := G+2*P*(r+d+p^2*x)
    let B := G+2*Q*(r+d-p^2*x)
    let G0 := G+2*(P-Q)*r+2*p^2*(P+Q)*x+2*d*(P-Q)+4*Q*(d-P)
    (A*G-B*G0)*(P+Q) = 4*Q*(Q^2+d)*(r-1+(1+P)*(1-x))^2 := by
  dsimp only
  linear_combination (-4*Q*(P*Q*x^2-2*P*Q*x+P*Q+P*p^2*x^2-P*p^2-2*P*r-P*x^2+2*P*x+
    P+Q*p^2*x^2-Q*p^2-2*Q*r*x+Q*x^2+Q-r^2+2*r*x-x^2))*hp

/- a,b here denote squared coshes. -/
set_option maxHeartbeats 5000000 in
theorem moments (P Q p a b : ℝ) (hp : P*Q = (p^2-1)*(P+Q+1)) :
    let d := p^2-1
    let H := P+Q+1
    let m2 := H*a*b
    let U := (P+1)*(a-1)*b
    let V := (P+1)*(b-1)*a
    let Z := H*(a-1)*(b-1)
    let M := (P+Q*(a+b-1))/2
    let D := p*(P-Q*(a+b-1))/2
    let e2 := 6*m2-2*(U+V+Z)
    let e4 := (m2-U-V+Z)^2-4*(H-P-1)^2*a*b*(a-1)*(b-1)
    m2-U-V-Z+2*(P+1)*(a-1)*(b-1) = 1+2*M ∧
    d^2*m2 = d*P*Q*a*b ∧
    D^2 = M^2+d*(e4-e2+1)/4-d*P*Q*a*b := by
  dsimp only
  refine ⟨?_,?_,?_⟩
  · ring
  · linear_combination (-a*b*(p^2-1))*hp
  · linear_combination (-a-b+1)*hp

set_option maxHeartbeats 6000000 in
theorem full_field (P Q p a b r x : ℝ) (hp : P*Q = (p^2-1)*(P+Q+1)) :
    let d := p^2-1
    let H := P+Q+1
    let G := r^2-p^2*x^2+d
    let A := G+2*P*(r+d+p^2*x)
    let B := G+2*Q*(r+d-p^2*x)
    let G0 := G+2*(P-Q)*r+2*p^2*(P+Q)*x+2*d*(P-Q)+4*Q*(d-P)
    let M := (P+Q*(a+b-1))/2
    let D := p*(P-Q*(a+b-1))/2
    let e2 := 6*H*a*b-2*((P+1)*((a-1)*b+(b-1)*a)+H*(a-1)*(b-1))
    let j2 := d*P*Q*a*b
    A*B*a*b-A*G*(a*(b-1)+b*(a-1))+G*G0*(a-1)*(b-1) =
    G*(G+4*M*r+4*D*p*x+d*(e2-2)+4*j2)-4*j2*(r-1)^2 := by
  dsimp only
  linear_combination (-4*(a+b-1)*(p^2*x^2-p^2-r^2+1))*hp

end GRS
