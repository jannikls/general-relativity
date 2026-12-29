import Inverse
import Spherical

noncomputable section
namespace Branches
set_option autoImplicit false
set_option maxHeartbeats 600000
open Inverse Set Filter Topology
open scoped ContDiff

abbrev Base := ℝ × ℝ
def implicitEq (V : ℝ → ℝ) (x : Base × ℝ) :=
  let z := x.1.1
  let a := x.1.2
  let τ := x.2
  (1-z*a)*τ-2*a^2-z^5*a*τ^2*V (z^4*τ)

theorem static_germ (M : ℝ) (V : ℝ → ℝ) (s : ContDiffAt ℝ ∞ V 0) :
    ∃ τ : Base → ℝ, ContDiffAt ℝ ∞ τ (0,M) ∧ τ (0,M) = 2*M^2 ∧
      ∀ᶠ p : Base in 𝓝 (0,M),
        let z := p.1
        let v := 1-z*p.2
        let T := z^4*τ p
        v*T = 2*(v-1)^2*z^2-(v-1)*T^2*V T := by
  let x : Base × ℝ := ((0,M),2*M^2)
  have f : ContDiffAt ℝ ∞ (fun w : Base × ℝ => V (w.1.1^4*w.2)) x := by
    have H : ContDiffAt ℝ ∞ V (x.1.1^4*x.2) := by simpa [x] using s
    exact H.comp (f := fun w : Base × ℝ => w.1.1^4*w.2) x (by fun_prop)
  have S : ContDiffAt ℝ ∞ (implicitEq V) ((0,M),2*M^2) := by
    change ContDiffAt ℝ ∞ (implicitEq V) x
    unfold implicitEq
    dsimp only
    apply ContDiffAt.sub
    · fun_prop
    exact (show ContDiffAt ℝ ∞ (fun w : Base × ℝ => w.1.1^5*w.1.2*w.2^2) x by fun_prop).mul f
  have d : HasDerivAt (fun t => implicitEq V ((0,M),t)) 1 (2*M^2) := by
    simpa [implicitEq] using (hasDerivAt_id' (2*M^2)).sub_const (2*M^2)
  obtain ⟨τ,h,g,r,_⟩ := scalar_implicit _ _ _ _ S d one_ne_zero
  refine ⟨τ,g,h,?_⟩
  filter_upwards [r] with p hp
  simp only [implicitEq] at hp
  dsimp only
  linear_combination p.1^4*hp

theorem rotated_solution (r M a t b : ℝ) (hr : 0 < r) :
    let m := M-r^3*b/3
    let G := a/r+(t-b)*r^2/3
    let Q := 1+(a-2*M)/r+(t+b)*r^2/3
    let X := m/r^2+r*b
    let Hu := a/(2*r^2)-(t-b)*r/3
    Q-G=1-2*m/r ∧
    X-Hu=(-(a-2*M)/r^2+2*(t+b)*r/3)/2 ∧
    4*b-8*Hu/r+4*G/r^2=4*t := by
  dsimp only
  refine ⟨?_,?_,?_⟩ <;> field_simp <;> ring

theorem rotated_transport (r M' a a' t b ν t' b' : ℝ)
    (hr : 0 < r) (mass : M' = -a*ν) (pressure : b' = (t-b)*ν) :
    let G := a/r+(t-b)*r^2/3
    let Gs := a'/r+(t'-b')*r^2/3
    let Qs := (a'-2*M')/r+(t'+b')*r^2/3
    Qs=Gs+2*G*ν := by
  dsimp only
  rw [mass,pressure]
  field_simp
  ring

theorem rotated_lapse (v u N vr ur vs us Nr ν : ℝ)
    (hv : v ≠ 0) (hn : N ≠ 0)
    (time : v*vs = u*(us+u*ν))
    (lapse : (Nr*v-N*vr)/v^2 = (us+u*ν)/v^3) :
    let P := v*Nr/N
    let E0v := vs/N+u*vr
    let H := -ur-u*Nr/N+E0v/v
    E0v=P*u ∧ H = -ur := by
  dsimp only
  field_simp at lapse
  have e : vs/N+u*vr = v*Nr/N*u := by
    field_simp
    apply mul_left_cancel₀ hv
    linear_combination time-u*lapse
  rw [e]
  constructor
  · rfl
  · field_simp
    ring

end Branches
