if not __debug__:
    raise SystemExit('Certificate checks require Python without -O or -OO')
"""Generate real inequalities. Lean checks the brackets without trusting the generator."""
from reconstruct import laws, root, A, ctx, ev
ctx.prec=420
print('''import KNRem
open Real KNRem
namespace Drift
set_option maxHeartbeats 3200000
set_option maxRecDepth 4096
noncomputable def jac (a : ℝ) := (1+a^2)*sqrt (1+a^2)

theorem jacpos (a : ℝ) : 0 < jac a := by unfold jac; positivity

theorem jacsq (a : ℝ) : (jac a)^2 = 1+3*a^2+3*a^4+a^6 := by
  unfold jac
  rw [mul_pow, Real.sq_sqrt (by positivity)]
  ring

theorem lambda_deriv (a : ℝ) :
    HasDerivAt (fun x : ℝ => x / sqrt (1+x^2)) (1 / jac a) a := by
  have hh : HasDerivAt (fun x : ℝ => 1+x^2) (2*a) a := by
    simpa using ((hasDerivAt_id' a).pow 2).const_add 1
  have h : 0 < 1+a^2 := by positivity
  have k := hh.sqrt h.ne'
  have ht := (hasDerivAt_id' a).div k (by dsimp; positivity)
  refine ht.congr_deriv ?_
  unfold jac
  have hs := Real.sq_sqrt h.le
  field_simp
  <;> nlinarith

theorem implicit_drift (s f g : ℝ) (hf : 0 < f) (h : f*s+g=0) :
    s = -g/f := by rw [eq_div_iff hf.ne']; linarith

theorem positive_ratio {x y xl xu yl yu l u : ℝ}
    (hx : xl < x ∧ x < xu) (hy : yl < y ∧ y < yu)
    (hyl : 0 < yl) (hl : 0 < l) (hu : 0 < u)
    (hb : l*yu < xl) (hc : xu < u*yl) : l < x/y ∧ x/y < u := by
  have h := hyl.trans hy.1
  rw [lt_div_iff₀ h, div_lt_iff₀ h]
  exact ⟨(mul_lt_mul_of_pos_left hy.2 hl).trans (hb.trans hx.1),
         hx.2.trans (hc.trans (mul_lt_mul_of_pos_left hy.1 hu))⟩

theorem squared_bounds {t l u : ℝ} (ht : 0 < t) (hu : 0 < u)
    (h : l^2 < t^2 ∧ t^2 < u^2) : l < t ∧ t < u := by
  constructor <;> nlinarith [h.1,h.2]

theorem root_equation {F G r : ℝ → ℝ} {a s f g : ℝ}
    (hr : HasDerivAt r s 0) (ha : r 0 = a) (hf : HasDerivAt F f a)
    (hg : HasDerivAt G g a) (hz : ∀ t, F (r t) + t * G (r t) = 0)
    (hp : 0 < f) : s = -(G a) / f := by
  subst a
  have h := (hf.comp 0 hr).add ((hasDerivAt_id' (0:ℝ)).mul (hg.comp 0 hr))
  change HasDerivAt (fun t => F (r t) + t * G (r t)) _ _ at h
  have he : (fun t => F (r t) + t * G (r t)) = fun _ => 0 := funext hz
  rw [he] at h
  have hn := h.unique (hasDerivAt_const (0:ℝ) (0:ℝ))
  apply implicit_drift _ _ _ hp
  simpa [Function.comp] using hn
''')
def box(z,n):
    k=int((z*10**n).floor().unique_fmpz())
    return f'({k}/{10**n})',f'({k+1}/{10**n})'
def pol(f):return ' + '.join(f'({c})*a^{k}' for k,c in enumerate(f.coeffs()) if c)
for name,(f,g) in laws().items():
    if name not in ['pole','equator','mean','nu']: continue
    base={'pole':'P','equator':'Q','mean':'F0','nu':'N'}[name]
    vary={'pole':'P1','equator':'Q1','mean':'E0','nu':'N1'}[name]
    unfold={'pole':'P F0 F2','equator':'Q F0 F2','mean':'F0','nu':'N'}[name]
    first={'pole':'P1 E0 E2','equator':'Q1 E0 E2','mean':'E0','nu':'N1'}[name]
    from reconstruct import X
    fa=f(X**2)
    if name=='nu':
        print(f'noncomputable def N (a : ℝ) := {pol(fa)}')
        print(f'noncomputable def N1 (a : ℝ) := {pol(g(X**2))}')
    l,r=root(f,380)
    a=A(l).union(A(r)).sqrt()
    D=ev(fa.derivative(),a)
    b=-ev(g,a*a)
    j=(1+a*a)*(1+a*a).sqrt()
    low,high=box(a,63)
    dl,du=box(D,57)
    bl,bu=box(b,57)
    jl,ju=box(j,57)
    sl,su=box(b/D,54)
    ll,lu=box(b/D/j,50)
    def header(tag):return f'theorem {name}_{tag} (a : ℝ) (h : {low} ≤ a ∧ a ≤ {high})'
    def pows(ks):
        print(f'  have h0 : (0:ℝ) ≤ {low} := by norm_num')
        print('  have ha := h0.trans h.1')
        ids=[]
        for k in ks:
            print(f'  have l{k} := pow_le_pow_left₀ h0 h.1 {k}\n  have u{k} := pow_le_pow_left₀ ha h.2 {k}')
            ids.extend([f'l{k}',f'u{k}'])
        return ', '.join(ids)
    print(f'''noncomputable def {name}D (a : ℝ) := {pol(fa.derivative())}
theorem {name}_derivative (a : ℝ) : HasDerivAt {base} ({name}D a) a := by
  have h : {base} = fun a => {pol(fa)} := by funext a; unfold {unfold}; ring
  rw [h]
  have k := hasDerivAt_id' a''')
    ks=[k for k,c in enumerate(fa.coeffs()) if c and k]
    # Include the constant term as a constant times x^0.
    expr=None
    for k,c in enumerate(fa.coeffs()):
        if not c:continue
        deriv=f"((k.pow {k}).const_mul ({c} : ℝ))"
        expr=deriv if expr is None else f'({expr}.add {deriv})'
    print(f'''  refine {expr}.congr_deriv ?_
  unfold {name}D
  norm_num
  ring

theorem {name}_endpoints : {base} {low} < 0 ∧ 0 < {base} {high} := by
  unfold {unfold}
  norm_num

theorem {name}_root : ∃ a ∈ Set.Ioo {low} {high}, {base} a = 0 := by
  have hc : Continuous {base} := continuous_iff_continuousAt.mpr fun x => ({name}_derivative x).continuousAt
  exact intermediate_value_Ioo (by norm_num : ({low}:ℝ) ≤ {high}) hc.continuousOn {name}_endpoints

{header("denominator")} :
    {dl} < {name}D a ∧ {name}D a < {du} := by''')
    ids=pows([k-1 for k in ks])
    print(f'''  unfold {name}D
  constructor <;> linarith only [{ids}]

{header("numerator")} :
    {bl} < -{vary} a ∧ -{vary} a < {bu} := by''')
    ids=pows(ks)
    print(f'''  unfold {first}
  constructor <;> linarith only [{ids}]

{header("jacobian")} :
    {jl} < jac a ∧ jac a < {ju} := by
  apply squared_bounds (jacpos a) (by norm_num)
  rw [jacsq]''')
    ids=pows([2,4,6])
    print(f'''  constructor <;> linarith only [{ids}]

{header("alpha_slope")} :
    {sl} < -{vary} a / {name}D a ∧ -{vary} a / {name}D a < {su} := by
  apply positive_ratio ({name}_numerator a h) ({name}_denominator a h) <;> norm_num

{header("lambda_slope")} :
    {ll} < -{vary} a / {name}D a / jac a ∧ -{vary} a / {name}D a / jac a < {lu} := by
  apply positive_ratio ({name}_alpha_slope a h) ({name}_jacobian a h) <;> norm_num

theorem {name}_certified : ∃ a : ℝ, 0 < a ∧ {base} a = 0 ∧
    {ll} < -{vary} a / {name}D a / jac a ∧ -{vary} a / {name}D a / jac a < {lu} := by
  obtain ⟨a,ha,hr⟩ := {name}_root
  exact ⟨a, lt_trans (by norm_num) ha.1, hr, {name}_lambda_slope a ⟨ha.1.le,ha.2.le⟩⟩
''')
    if name in ['pole','equator','mean']:
        # Multiply F(b) by a^4 and F(a) by b^4 to remove the negative middle coefficient.
        print(f'''theorem {name}_comparison (a b : ℝ) (ha : 0 < a) (hab : a < b) :
    0 < {base} b * a^4 - {base} a * b^4 := by
  have hb := ha.trans hab
  have h : {base} b * a^4 - {base} a * b^4 =
    (b-a)*(b+a)*(
      ({-f[0]})*(b^2+a^2) + ({-f[1]})*a^2*b^2 + ({f[3]})*a^4*b^4 +
      ({f[4]})*a^4*b^4*(a^2+b^2) + ({f[5]})*a^4*b^4*(a^4+a^2*b^2+b^4)) := by
    unfold {unfold}
    ring
  rw [h]
  have hsub := sub_pos.mpr hab
  positivity

theorem {name}_unique (a b : ℝ) (ha : 0 < a) (hb : 0 < b)
    (fa : {base} a = 0) (fb : {base} b = 0) : a = b := by
  rcases lt_trichotomy a b with h | h | h
  · have hh := {name}_comparison a b ha h
    rw [fa,fb] at hh
    linarith
  · exact h
  · have hh := {name}_comparison b a hb h
    rw [fa,fb] at hh
    linarith

theorem {name}_all_roots (a : ℝ) (ha : 0 < a) (hr : {base} a = 0) :
    {ll} < -{vary} a / {name}D a / jac a ∧ -{vary} a / {name}D a / jac a < {lu} := by
  obtain ⟨b,hb,fb,hs⟩ := {name}_certified
  rw [{name}_unique a b ha hb hr fb]
  exact hs
''')
print('end Drift')

