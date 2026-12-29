module

public import NoHair.Differential

@[expose] public section
noncomputable section
namespace NoHair
open Complex

abbrev Cov := ℂ × ℂ × ℂ × ℂ

def mink (v w : Cov) : ℂ :=
  -v.1*w.1 + v.2.1*w.2.1 + v.2.2.1*w.2.2.1 + v.2.2.2*w.2.2.2
def scale (a : ℂ) (v : Cov) : Cov := (a*v.1,a*v.2.1,a*v.2.2.1,a*v.2.2.2)
def U (v : Cov) : Cov := (-v.2.1,-v.1,I*v.2.2.2,-I*v.2.2.1)
def rootF (v : Cov) : Cov :=
  (-v.2.2.1-I*v.2.2.2,-v.2.2.1-I*v.2.2.2,-v.1+v.2.1,I*(-v.1+v.2.1))
def rootH (v : Cov) : Cov :=
  (-v.2.2.1+I*v.2.2.2,v.2.2.1-I*v.2.2.2,-v.1-v.2.1,-I*(-v.1-v.2.1))

theorem mink_scale (v w : Cov) (a : ℂ) : mink (scale a v) w = a * mink v w := by
  simp only [mink, scale]
  ring

theorem mink_sub (u v w : Cov) : mink (u-v) w = mink u w - mink v w := by
  simp only [mink, Prod.fst_sub, Prod.snd_sub]
  ring

theorem chiral_square (v : Cov) (r : ℂ) (hr : r^2 = 2) :
    mink (scale r (U v)) (scale r (U v)) = -2*mink v v := by
  simp only [mink, U, scale]
  ring_nf
  simp only [hr, I_sq]
  ring

/-- F and H here have been multiplied by √2. This calculation uses a bilinear
Lorentzian contraction, with no complex conjugation. -/
theorem bianchi_square (X : Cov) (r w z f z₁ z₂ f₁ f₂ a₀ a₃ : ℂ) (hr : r^2 = 2)
    (hb : scale r (U X) = rootH (scale (-3*w/z) (0,z₁,z₂,0)) -
      rootF (2*a₀*f,f₁,f₂,2*a₃*f)) :
    mink X X = 6*w/z * (z₁*f₁+z₂*f₂ - 2*(z₁*a₀-I*z₂*a₃)*f) := by
  have h := chiral_square X r hr
  rw [hb] at h
  have aux (d : ℂ) :
      mink (rootH (scale d (0,z₁,z₂,0)) - rootF (2*a₀*f,f₁,f₂,2*a₃*f))
        (rootH (scale d (0,z₁,z₂,0)) - rootF (2*a₀*f,f₁,f₂,2*a₃*f)) =
        4*d * (z₁*f₁+z₂*f₂ - 2*(z₁*a₀-I*z₂*a₃)*f) := by
    simp only [mink, rootH, rootF, scale, Prod.fst_sub, Prod.snd_sub]
    ring_nf
    simp only [I_sq]
    ring
  rw [aux] at h
  linear_combination h/2

variable {T : Type*} {p : T} {F : Frame T p} {z f : T → ℂ}

def weighted (z f : T → ℂ) := fun x => z x ^ 2 * f x

theorem weighted_regular (hz : Regular F z) (hf : Regular F f) :
    Regular F (weighted z f) := by
  unfold Regular weighted
  simp only [pow_two]
  exact ⟨(hz.1.mul hz.1).mul hf.1, (hz.2.mul hz.2).mul hf.2⟩

theorem square_product {u v : ℝ → ℂ} (b : ℝ) (hu : Jet u) (hv : Jet v) :
    L b (fun t => u t^2*v t) = u 0^2*L b v + 4*u 0*D u*D v +
      (2*u 0*L b u + 2*D u^2)*v 0 := by
  simp only [pow_two]
  rw [product b (hu.mul hu) hv, product b hu hu]
  have h : D (fun t => u t * u t) = D u*u 0 + u 0*D u := (hu.first.fun_mul hu.first).deriv
  rw [h]
  ring

theorem weighted_box (hz : Regular F z) (hf : Regular F f) :
    box F (weighted z f) = z p^2*box F f + 4*z p*dotD F z f +
      (2*z p*box F z+2*dotD F z z)*f p := by
  unfold box weighted dotD
  rw [show (fun x => z x ^ 2 * f x) ∘ F.e =
    (fun t => (z ∘ F.e) t ^ 2 * (f ∘ F.e) t) from rfl,
    show (fun x => z x ^ 2 * f x) ∘ F.f =
    (fun t => (z ∘ F.f) t ^ 2 * (f ∘ F.f) t) from rfl,
    square_product _ hz.1 hf.1, square_product _ hz.2 hf.2]
  simp only [Function.comp_apply, F.e0, F.f0]
  ring

theorem drift_cancel (W : ℂ) (hz : Regular F z) (hf : Regular F f) (hn : z p ≠ 0) :
    box F (weighted z f) + (W-2*box F z/z p-2*dotD F z z/z p^2)*weighted z f p =
    z p^2*(box F f+4*dotD F z f/z p+W*f p) := by
  rw [weighted_box hz hf]
  unfold weighted
  field_simp
  ring

/-- Data from the first projected wave in (8) and the unsquared Bianchi row.
The two vertical coefficients of A are a₀,a₃. -/
structure Projection (F : Frame T p) (z f : T → ℂ) where
  w : ℂ
  h : ℝ
  a₀ : ℂ
  a₃ : ℂ
  x : Cov
  y : Cov
  X : Cov
  wne : w ≠ 0
  zne : z p ≠ 0
  rz : Regular F z
  rf : Regular F f
  row : X = scale (3*w) x - scale (f p) y
  bianchi : scale (↑(Real.sqrt 2)) (U X) =
    rootH (scale (-3*w/z p) (0,D (z ∘ F.e),D (z ∘ F.f),0)) -
    rootF (2*a₀*f p,D (f ∘ F.e),D (f ∘ F.f),2*a₃*f p)
  wave : box F f + 4*(-a₀^2+a₃^2)*f p + 2*mink x X = (6*h-12*w)*f p

def preV (P : Projection F z f) :=
  4*(-P.a₀^2+P.a₃^2) - 8*(D (z ∘ F.e)*P.a₀-I*D (z ∘ F.f)*P.a₃)/z p +
    12*P.w-6*P.h + 2*mink P.y P.X/(3*P.w)

def potential (P : Projection F z f) := preV P - 2*box F z/z p - 2*dotD F z z/z p^2

theorem projected_equation (P : Projection F z f) :
    box F (weighted z f) + potential P * weighted z f p = 0 := by
  unfold potential
  rw [drift_cancel _ P.rz P.rf P.zne]
  have hr : (↑(Real.sqrt 2) : ℂ)^2 = 2 := by
    exact_mod_cast Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2)
  have he := bianchi_square _ _ _ _ _ _ _ _ _ _ _ hr P.bianchi
  have hx : mink P.X P.X = 3*P.w*mink P.x P.X - f p*mink P.y P.X := by
    conv => lhs; arg 1; rw [P.row]
    rw [mink_sub, mink_scale, mink_scale]
  rw [hx] at he
  suffices H : box F f + 4 * dotD F z f / z p + preV P * f p = 0 by rw [H, mul_zero]
  have hn := P.wne
  have hz := P.zne
  unfold dotD preV
  field_simp at he ⊢
  linear_combination 3 * P.w * z p * P.wave - 2 * he

theorem chiral_vanishing [TopologicalSpace T] [CompactSpace T]
    (ordinary : Set T) (hc : Continuous (weighted z f))
    (hz : ∀ p : T, z p ≠ 0) (hbd : ∀ p, p ∉ ordinary → f p = 0)
    (F : ∀ p ∈ ordinary, Frame T p)
    (P : ∀ p (h : p ∈ ordinary), Projection (F p h) z f)
    (hneg : ∀ p h, (potential (P p h)).re < 0) :
    ∀ p, f p = 0 := by
  classical
  let V := fun p => if h : p ∈ ordinary then potential (P p h) else 0
  have H := maximum_principle (weighted z f) V ordinary hc
    (by intro a ha; simp [weighted, hbd a ha])
    (by intro a ha; simpa [V, ha] using hneg a ha)
    (by
      intro a ha
      refine ⟨F a ha, weighted_regular (P a ha).rz (P a ha).rf, ?_⟩
      simpa [V, ha] using projected_equation (P a ha))
  exact fun a => (mul_eq_zero.mp (H a)).resolve_left (pow_ne_zero 2 (hz a))

end NoHair
