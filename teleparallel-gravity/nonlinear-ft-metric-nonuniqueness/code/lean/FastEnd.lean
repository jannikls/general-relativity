import Branches

noncomputable section
namespace FastEnd
set_option autoImplicit false
set_option maxHeartbeats 1300000
open Exterior Front Joined Set Filter Topology

theorem conservation (r D f j X Y fr jr ft jt βt ψr ψt : ℝ)
    (hr : 0 < r) (hd : 0 < D) (norm : f^2-j^2=D)
    (circle : X^2+Y^2=1) (grad : 2*r*(f*fr-j*jr)=1-D)
    (time : f*jt-j*ft=D*βt) :
    r^2*Spherical.scalar (fr-jt/D) (jr-ft/D) ((f-X)/r) (-j/r)
      (f*ψr-j*ψt/D+Y/r) (Y/r) / 4 =
      f*X-1+r*(fr*X-f*Y*ψr)+r*(βt-(jt*X-j*Y*ψt)/D) := by
  unfold Spherical.scalar
  field_simp
  linear_combination -2*D*norm-2*D*circle-2*D*grad+4*r*time

theorem two_steps (S Δ u v : ℝ) :
    let S1 := S-89*Δ/100
    let S2 := S-Δ/20
    let Lr := (5/4)*u*S1-(1+5/4)*v*S2
    let Qt := -(5/4)*S1*u+(1+5/4)*S2*v
    Lr+Qt=0 ∧ (1+5/4)*S2-(5/4)*S1=S+Δ := by
  dsimp only
  constructor <;> ring

def h : ℝ := 199/200

theorem slope_gap (W r S U Δ : ℝ) (hw : 1 < W) (hr : 2 < r)
    (du : S-U = r*h/((r-h)*W)) (d : 0 < Δ)
    (upper : Δ ≤ (W-h)/(W*(W+h))) :
    U < S-89*Δ/100 ∧ S-89*Δ/100 < S-Δ/20 ∧ S-Δ/20 < S := by
  have H : 0 < h := by norm_num [h]
  have z : 0 < r-h := by unfold h; linarith
  have wp : 0 < W := by linarith
  have a : h/W < S-U := by
    rw [du,div_lt_div_iff₀ wp (by positivity)]
    nlinarith [show 0 < h*h*W by positivity]
  have b : Δ < 1/W := by
    apply upper.trans_lt
    rw [div_lt_div_iff₀ (by positivity) wp]
    nlinarith
  unfold h at a
  refine ⟨?_,by linarith,by linarith⟩
  linarith [show (199/200:ℝ)/W = 199/200*(1/W) by ring]

theorem invertible_flux (r W f j L : ℝ) (hr : 2 < r)
    (hw : W^2 = h^2+2*r*(1-h)) (norm : f^2=1-2/r+j^2) (pos : 0 < f)
    (hj : j^2 ≤ (W/r)^2) (hl : -1-(5/4)*(1/200) ≤ L) :
    r*(f^2-1-L/r)/f^3 < 0 := by
  have R : 0 < r := by linarith
  have b : 1-2/r+(W/r)^2 < 1+L/r := by
    field_simp
    unfold h at hw
    nlinarith
  apply div_neg_of_neg_of_pos _ (by positivity)
  exact mul_neg_of_pos_of_neg R (by linarith)

theorem flux_window (W r D S U Δ Q : ℝ)
    (hr : 2 < r) (hd : 0 < D) (hw : 0 < W) (d : 0 < Δ)
    (lo : 1/(r*D) ≤ Q) (bound : S ≤ 1/D) (g : U < S)
    (far : 150 ≤ r → 22/100/W < Δ ∧ S < 102/100/W ∧ U < 18/1000/W) :
    2*Q > (1/200)*((5/4-1)*S-(1+(89/100)*(5/4))*Δ+(1+5/4)*U) := by
  have R : 0 < r := by linarith
  have q : 0 < Q := lt_of_lt_of_le (by positivity) lo
  rcases le_total r 150 with h|h
  · have h1 : (1/80:ℝ)*(1/D) < 2*(1/(r*D)) := by field_simp; linarith
    linarith
  · obtain ⟨a,b,c⟩ := far h
    simp only [div_eq_mul_inv] at a b c
    have := inv_pos.mpr hw
    norm_num at a b c; linarith

def m (p r : ℝ) := mass p r + h*(p/1000)/(phi p)^2
def c (p r : ℝ) := boost p r - h/phi p
def Ffast (p r : ℝ) := 2*r*(m p r+c p r)+c p r ^ 2

theorem profiles (p r : ℝ) (hp : 0 ≤ p) :
    HasDerivAt (fun x => m x r) (-(2*m p r+c p r)/(1000*phi p)) p ∧
    HasDerivAt (fun x => c x r) (rate p r 1-c p r/(1000*phi p)) p ∧
    HasDerivAt (m p) (-r^2*potential p) r ∧
    HasDerivAt (c p) (r^2*(-p/4+potential p)) r := by
  have a := (hasDerivAt_id' p).div_const 1000
  have b : HasDerivAt phi (1/1000) p := a.const_add 1
  have n : 0 < phi p := by unfold phi; positivity
  obtain ⟨u,v⟩ := time_profiles p r hp
  obtain ⟨i,j⟩ := radial_profiles p r hp
  refine ⟨?_,?_,i.add_const _,j.sub_const _⟩
  · convert u.add ((a.const_mul h).div (b.pow 2) (pow_ne_zero 2 n.ne')) using 1
    · rfl
    simp only [Pi.pow_apply]
    unfold m c phi
    field_simp
    ring
  · convert v.sub ((hasDerivAt_const p h).div b n.ne') using 1
    · rfl
    unfold c
    field_simp
    ring

theorem parameter_derivative (p r : ℝ) (hp : 0 ≤ p) :
    HasDerivAt (fun x => Ffast x r)
      (2*(r+c p r)*rate p r 1 - 2*Ffast p r/(1000*phi p)) p := by
  obtain ⟨a,b,_,_⟩ := profiles p r hp
  have n : 0 < phi p := by unfold phi; positivity
  convert ((a.add b).const_mul (2*r)).add (b.pow 2) using 1
  · rfl
  unfold Ffast
  field_simp
  ring

theorem factor (R k X s w x : ℝ) (h0 : 2*R*(k-X)+(s+w)^2=0) (hx : 0 ≤ x) :
    let d := 1+x+x^2
    2*(R*x)*(k-X*x^3)+(s+w*x^3)^2 =
      (1-x^3)*(s^2*(1+x^3/d)+2*R*k*x+2*s*w*x^3/d-w^2*x^4*(1+x)/d) := by
  dsimp only
  field_simp
  linear_combination x^4*(1+x+x^2)*h0

theorem weighted_slope (z : ℝ) (hz : 0 ≤ z) :
    1/2+5*z/(1+2*z) ≤ 4/3+2*z/(1+z) := by
  field_simp
  nlinarith [sq_nonneg (4*z-1)]

theorem cap (p r : ℝ) (hp : 0 < p) (hr : 2 ≤ r)
    (bound : p*r^3/12 * (phi p)^2 ≤ 2-h) :
    0 < r+c p r ∧ 0 < 2*m p r+c p r ∧
    (p*r^3/12 * (phi p)^2 = 2-h → Ffast p r < 0) := by
  let X := p*r^3/12
  let q := p/1000
  have pq : 0 < q := by unfold q; positivity
  have nr : 0 < r := by linarith
  have xp : 0 < X := by unfold X; positivity
  have hp1 : 1 < phi p := by unfold phi; linarith
  have hp0 : 0 < phi p := by linarith
  have hl : 0 < L q := by unfold L; positivity
  have H : 0 < h := by norm_num [h]
  have eq : phi p = 1+q := rfl
  have lt : L q < phi p := by
    rw [eq,L]
    have b : q/(2*(1+q)) < q := by rw [div_lt_iff₀ (by positivity)]; nlinarith
    linarith
  have ce : c p r = -(h/phi p + L q*X) := by unfold c boost d q X; ring
  have upper : h/phi p + L q*X < 2/phi p := by
    rw [← lt_sub_iff_add_lt',← sub_div,lt_div_iff₀ hp0]
    change X*phi p^2 ≤ 2-h at bound
    nlinarith [mul_lt_mul_of_pos_right lt (mul_pos xp hp0)]
  have strict : 2/phi p < 2 := by rw [div_lt_iff₀ hp0]; linarith
  have K : 2*m p r+c p r = (2-h+h*q)/phi p^2-(1-q/(2*phi p))*X := by
    unfold m mass c boost M d L q X phi
    field_simp
    ring
  have k : m p r+c p r = (1-h)/phi p^2-X := by
    unfold m mass c boost M d L X phi
    field_simp
    ring
  change X*phi p^2 ≤ 2-h at bound
  refine ⟨by linarith,?_,?_⟩
  · rw [K]
    have t : X < (2-h+h*q)/phi p^2 := by rw [lt_div_iff₀ (by positivity)]; nlinarith
    nlinarith [show 0 < q/(2*phi p)*X by positivity]
  intro hx
  have kk : (1-h)/phi p^2-X = -1/phi p^2 := by
    field_simp
    change X*phi p^2 = 2-h at hx
    linarith
  have cc : c p r^2 < 4/phi p^2 := by
    rw [ce,neg_sq]
    calc
      _ < (2/phi p)^2 := by gcongr
      _ = _ := by ring
  rw [Ffast,k,kk]
  have w : 2*r*(-1/phi p^2) = -(2*r)/phi p^2 := by ring
  rw [w]
  have b : -(2*r)/phi p^2 ≤ -4/phi p^2 := div_le_div_of_nonneg_right (by linarith) (sq_nonneg _)
  rw [show -4/phi p^2 = -(4/phi p^2) by ring] at b
  linarith

theorem transverse (p r : ℝ) (hp : 0 < p) (hr : 2 ≤ r)
    (bound : p*r^3/12 * (phi p)^2 ≤ 2-h) (root : Ffast p r = 0) :
    deriv (fun x => Ffast x r) p < 0 := by
  have fr := (cap p r hp hr bound).1
  have R : 0 < r := by linarith
  have q : 0 < y p := by unfold y; positivity
  rw [(parameter_derivative p r hp.le).deriv,root,rate]
  simp only [mul_zero,zero_div,sub_zero,mul_one]
  exact mul_neg_of_pos_of_neg (by positivity) (mul_neg_of_neg_of_pos (by linarith) (by positivity))

end FastEnd
