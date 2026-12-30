import Prelude
namespace Love
set_option maxHeartbeats 12000000
set_option maxRecDepth 8192
def lam (l : ℚ) := l*(l+1)
def u (l : ℚ) := (l^2-4)/(4*l^2-1)
def up (l : ℚ) := l^2+2*l+4
def dn (l : ℚ) := l^2+3
def r (l : ℚ) := u l + u (l+1) - 1
-- Polar radial integral evaluated by its first three p moments.
def polar (a b L M₀ M₁ M₂ : ℚ) :=
  let v := (72-48/(L-2))/(12-L)
  let t := (a+b)/2
  let c₀ := (160-16*v)/(L-2)+16
  let c₁ := (144-96/(L-2)-20*v)/(L-2)+16
  let c₂ := (-8-2*L)/(L-2)+24/(L-2)
  (2*c₁-t*c₀+8*(2*v-16))*M₀ +
    ((3-t)*c₁+8*c₂+8*(3*v-12))*M₁ +
    ((10-t)*c₂-24*(t-L/2)/(L-2)+8*(4+(12-L)/2))*M₂
def first (a b L : ℚ) := 12+a+b-L
def second (a b L : ℚ) :=
  let T := (12-L)*(a+b-L)/4 + 3*(L*(a+b)-(a-b)^2)/(L-2)
  4*T + (12+a+b)*first a b L - 2*(6+a)*(6+b)
def weight (a L t m n : ℚ) :=
  (second a a L - (m+n)*first a a L + 2*m*n)/((t-m)*(t-n))
def kernel (l t : ℚ) :=
  16*((up l)^2*u (l+1)/(lam (l+1)-t)+(dn l)^2*u l/(lam (l-1)-t))
def diagonal (l L : ℚ) :=
  let a := lam l
  let m := lam (l-2)
  let n := lam (l+2)
  polar a a L 1 (r l) (r l ^2+u (l+2)*u (l+1)+u l*u (l-1)) +
  weight a L m a n * kernel l m + weight a L a m n * kernel l a +
  weight a L n m a * kernel l n
def offset (l L : ℚ) :=
  let a := lam l
  let b := lam (l+2)
  let c := lam (l+1)
  polar a b L 0 1 (r l+r (l+2)) +
  16*up l*dn (l+2)*((first a b L-2*b)/((a-b)*(c-a))+
                            (first a b L-2*a)/((b-a)*(c-b)))
def b₀ (x : ℚ) := 8*(15*x^3-62*x^2+24*x+360)/((4*x-15)*(4*x-3))
def b₂ (x : ℚ) := -2*(165*x^4-818*x^3+4188*x^2-7704*x-23760)/(x*(4*x-15)*(4*x-3))
def b₄ (x : ℚ) := -8*(5*x^4-4*x^3-5664*x^2+19224*x+34560)/(27*x*(x-2)*(4*x-3))
def d₄ (x : ℚ) := 4*(5*x^2+14*x+368)/(3*(x+2))
def d₂ (x : ℚ) := -3*x*d₄ x/(4*x-7)
macro "calculateFamily" : tactic => `(tactic|
  (simp only [diagonal, offset, b₀,b₂,b₄,d₂,d₄, weight, second, first, kernel, up, dn, polar, r, u, lam]
   norm_num
   field_simp (disch := (first | positivity | nlinarith))
   ring))
theorem family02 (l : ℚ) (hl : 2 ≤ l) : offset l 6 = d₂ (l*(l+3)) := by calculateFamily
theorem family04 (l : ℚ) (hl : 2 ≤ l) : offset l 20 = d₄ (l*(l+3)) := by calculateFamily
theorem family0 (l : ℚ) (hl : 2 ≤ l) : diagonal l 0 = b₀ (lam l) := by calculateFamily
theorem family2 (l : ℚ) (hl : 2 ≤ l) : diagonal l 6 = b₂ (lam l) := by calculateFamily
theorem family4 (l : ℚ) (hl : 2 ≤ l) : diagonal l 20 = b₄ (lam l) := by calculateFamily
end Love
