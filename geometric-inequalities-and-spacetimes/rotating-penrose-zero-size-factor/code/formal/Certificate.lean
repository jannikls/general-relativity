import Mathlib
open MeasureTheory
namespace Penrose

theorem komar (d I J : ℝ) (hi : 0 < I) (hc : 2 * (8 * Real.pi * J)^2 ≤ d*I) :
    128 * Real.pi^2 * J^2 / I ≤ d := by
  rw [div_le_iff₀ hi]
  linarith

theorem spinUnits (j r N : ℝ) (hr : 0 < r) (hn : 0 < N) :
    r/(32*Real.pi)*(128*Real.pi^2*j^2/(2*Real.pi*r^4*N)) = 2*j^2/(r^3*N) := by
  have hp := Real.pi_pos
  field_simp
  ring

theorem shearProjection (a b c H : ℝ) (ht : a+b=H) :
    (a-H/2)^2+(b-H/2)^2+2*c^2 = (a-b)^2/2 + 2*c^2 := by
  rw [← ht]
  ring

theorem gauss (Ric R K H E : ℝ)
    (h : 2*Ric = R-2*K+H^2/2-E) :
    H^2-2*(H^2/2+E)-2*Ric = 2*K-R-H^2/2-E := by linarith

theorem graphError (aa H Az pp : ℝ) :
    aa-H*(H-Az)+H^2*pp/4 = aa-H^2/2+H*Az+H^2*(pp-2)/4 := by ring

theorem hawkingDefect (W dW b S a : ℝ)
    (h : dW = -2*b-S-W/2+a+2) :
    2-W/2-dW = 2*b+S-a := by linarith

theorem graphBudget (a b S : ℝ) (ha : a ≤ b) :
    b+S ≤ 2*b+S-a := by linarith

theorem jumpLoss (old newpart common : ℝ) (ho : 0 ≤ old) (hn : newpart=0) :
    common+newpart ≤ common+old := by linarith

theorem mixedSquare (h u v : ℝ) :
    2*u^2 - 2*(u+h*v)^2 = -4*h*u*v-2*h^2*v^2 := by ring

theorem psdIdentity (h p H s k : ℝ) :
    32*h*(2*h*H^2+p*H*s/2+(h/2+k)*s^2)
      = (8*h*H+p*s)^2 + (16*h^2+32*h*k-p^2)*s^2 := by ring

theorem psd (h p H s k : ℝ) (hh : 0<h) (hp : p^2 ≤ 16*h^2+32*h*k) :
    0 ≤ 2*h*H^2+p*H*s/2+(h/2+k)*s^2 := by
  apply nonneg_of_mul_nonneg_right _ (show 0<32*h by positivity)
  rw [psdIdentity]
  exact add_nonneg (sq_nonneg _) (mul_nonneg (sub_nonneg.mpr hp) (sq_nonneg _))

theorem psdTime (h j E : ℝ) (hh : 0<h) (hj : 0<j) (he : 1 ≤ E) :
    2*h/j^2 ≤ 32*h*(E/(16*j^2)) := by
  have hl := le_mul_of_one_le_right (show 0 ≤ 2*h/j^2 by positivity) he
  convert hl using 1
  field_simp
  ring

theorem gradCost (a u v : ℝ) (ha : 0<a) :
    -(u^2/a) ≤ a*v^2+2*u*v := by
  rw [neg_le, le_div_iff₀ ha]
  nlinarith [sq_nonneg (a*v+u)]

theorem costUnits (j E h : ℝ) (hj : 0<j) (he : 1 ≤ E) (hh : 0 ≤ h) :
    1/(E/(4*j^2)+2*h) = 4*j^2/(E+8*j^2*h) := by
  have hE : 0<E := by linarith
  field_simp
  ring

theorem gradientKernel (p u h : ℝ) :
    p - (4*u*p^2/(1+8*u*h))/2 = p - 2*u*p^2/(1+8*u*h) := by ring

theorem penaltyMonotone (p u v h k : ℝ) (hh : 0 ≤ h) (hk : h ≤ k)
    (hu : 0 ≤ u) (hv : u ≤ v) :
    p-2*v*p^2/(1+8*v*h) ≤ p-2*u*p^2/(1+8*u*k) := by
  have h1 := hh.trans hk
  have h2 := hu.trans hv
  apply sub_le_sub_left
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_nonneg (show 0 ≤ 2*p^2 by positivity) (sub_nonneg.mpr hv),
    mul_nonneg (show 0 ≤ 16*p^2*u*v by positivity) (sub_nonneg.mpr hk)]

theorem tailPSD (h : ℝ) : (2*h)^2 ≤ 16*h^2 := by nlinarith [sq_nonneg h]

theorem profileCS (T D Y N : ℝ) (hn : N<Y) (hc : (2*T)^2 ≤ D*(Y-N)) :
    4*T^2/(Y-N) ≤ D := by
  rw [div_le_iff₀ (sub_pos.mpr hn)]
  linarith

theorem engel (N Y a b : ℝ) (hn : 0<N) (hy : N<Y) :
    (a+b)^2/Y ≤ a^2/N+b^2/(Y-N) := by
  have hd := sub_pos.mpr hy
  rw [div_add_div _ _ hn.ne' hd.ne', div_le_div_iff₀ (hn.trans hy) (mul_pos hn hd)]
  nlinarith [sq_nonneg (a*(Y-N)-b*N)]

theorem leaf (N F T D : ℝ) (hn : 0<N) (hf : N<2*F^2)
    (hc : (2*T)^2 ≤ D*(2*F^2-N)) :
    (1+Real.sqrt 2*T)^2/F^2 ≤ 2/N+D := by
  have h := engel N (2*F^2) (Real.sqrt 2) (2*T) hn hf
  have he : (Real.sqrt 2+2*T)^2 = 2*(1+Real.sqrt 2*T)^2 := by
    nlinarith [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2),
      congrArg (fun z : ℝ => z*T^2) (Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2))]
  rw [he, Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2), mul_div_mul_left _ _ (by norm_num : (2:ℝ)≠0)] at h
  have g := profileCS T D (2*F^2) N hf hc
  rw [show (2*T)^2=4*T^2 by ring] at h
  linarith

theorem cellConcavity (a b s : ℝ) (hs : 0 ≤ s) (hl : s ≤ 1) :
    ((1-s)*a+s*b)^2 ≤ (1-s)*a^2+s*b^2 := by
  nlinarith [mul_nonneg (mul_nonneg hs (sub_nonneg.mpr hl)) (sq_nonneg (a-b))]

theorem kernelChord (z : ℝ) (hz : 0 ≤ z) (hb : z ≤ 47/400) :
    1-107/100*z ≤ Real.sqrt (1-2*z) := by
  have h : 0 ≤ 1-2*z := by linarith
  nlinarith [Real.sq_sqrt h, Real.sqrt_nonneg (1-2*z), mul_nonneg hz (sub_nonneg.mpr hb)]

theorem squareLoss (s L u B : ℝ) (hs : 0 ≤ s-L*u) (hb : s-L*u ≤ B) :
    s^2-2*s*L*u ≤ B^2 := by
  nlinarith [pow_le_pow_left₀ hs hb 2, sq_nonneg (L*u)]

theorem normalizedWeight (h c s : ℝ) (he : s^2=3*c/2+2*h) :
    2/3*(s^2-2*h)=c := by linarith

theorem expMoment (a : ℝ) (ha : 0<a) :
    (∫ t in Set.Ioi (0:ℝ), Real.exp (-(a*t))) = 1/a := by
  simp_rw [← neg_mul]
  rw [integral_exp_mul_Ioi (neg_neg_of_pos ha)]
  simp

theorem integrateLower {α : Type*} [MeasurableSpace α] (μ : Measure α) (f g : α → ℝ)
    (hf : Integrable f μ) (hg : Integrable g μ) (h : f ≤ᵐ[μ] g) :
    ∫ t, f t ∂μ ≤ ∫ t, g t ∂μ := integral_mono_ae hf hg h

theorem integratedLoss (s L h x : ℝ) (hx : 0 ≤ x)
    (hs : s^2=3*(6401/10000)/2+2*h) (hc : 4*s*L/7 ≤ 245/1000) :
    6401/10000-245/1000*x ≤ 2/3*(s^2-2*h)-2/7*(2*s*L*x) := by
  linarith [mul_le_mul_of_nonneg_right hc hx]

theorem timeBins :
    (622:ℝ)/1000 ≤ (6332+6314+6293+6270+6246+6220+6193+6163+6116+6068)/100000 := by norm_num

theorem timedBound (m x : ℝ) (hx : 0 ≤ x)
    (h : 1/2+((6332+6314+6293+6270+6246+6220+6193+6163+6116+6068)/100000)*x ≤ m) :
    1/2+622/1000*x ≤ m := by linarith [mul_le_mul_of_nonneg_right timeBins hx]

theorem newLinear (m j : ℝ) (hj : j^2 ≤ 1/4)
    (hm : 1/2+(6401/10000-245/1000*j^2)*j^2 ≤ m) :
    1/2+57/100*j^2 ≤ m := by
  have h : 57/100 ≤ 6401/10000-245/1000*j^2 := by linarith
  linarith [mul_le_mul_of_nonneg_right h (sq_nonneg j)]

theorem newQuadratic (m j : ℝ) (hj : j^2 ≤ 1/4)
    (hm : 1/2+(6401/10000-245/1000*j^2)*j^2 ≤ m) :
    1/4+6401/10000*j^2 ≤ m^2 := by
  have h := newLinear m j hj hm
  have e : (57/100*j^2)^2 ≤ (m-1/2)^2 :=
    pow_le_pow_left₀ (by positivity) (by linarith) 2
  nlinarith [sq_nonneg (j^2)]

theorem bksLarge (j : ℝ) (ha : 316/1000 ≤ j) (hb : j ≤ 1/2) :
    (1/2+622/1000*j^2)^2 ≤ j := by
  have j0 : 0 ≤ j := by linarith
  have e := mul_nonneg (sub_nonneg.mpr ha) (sub_nonneg.mpr hb)
  have f : j^2 ≤ (1/2)^2 := pow_le_pow_left₀ j0 hb 2
  have g := mul_nonneg (sub_nonneg.mpr (pow_le_pow_left₀ (by norm_num) ha 2)) (sub_nonneg.mpr f)
  nlinarith

theorem allLinear (m j : ℝ) (hb : j ≤ 1/2) (hm : 0 ≤ m) (dain : j ≤ m^2)
    (low : j ≤ 316/1000 → 1/2+622/1000*j^2 ≤ m) :
    1/2+622/1000*j^2 ≤ m := by
  rcases le_total j (316/1000) with h|h
  · exact low h
  · nlinarith [(bksLarge j h hb).trans dain, sq_nonneg j]

theorem shareLow (j : ℝ) (hj : 0 ≤ j) (ha : j ≤ 316/1000) :
    (9503/10000)^2*(1/4+j^2) ≤ (1/2+622/1000*j^2)^2 := by
  have f := pow_le_pow_left₀ hj ha 2
  nlinarith [sq_nonneg ((316/1000)^2-j^2)]

theorem shareHigh (j : ℝ) (ha : 316/1000 ≤ j) (hb : j ≤ 1/2) :
    (9503/10000)^2*(1/4+j^2) ≤ j := by
  nlinarith [mul_nonneg (sub_nonneg.mpr ha) (sub_nonneg.mpr hb)]

theorem massShare (m j : ℝ) (hj : 0 ≤ j) (hb : j ≤ 1/2) (dain : j ≤ m^2)
    (hl : 1/2+622/1000*j^2 ≤ m) :
    9503/10000*Real.sqrt (1/4+j^2) ≤ m := by
  have h0 : 0 ≤ 1/2+622/1000*j^2 := by positivity
  have h : (9503/10000)^2*(1/4+j^2) ≤ m^2 := by
    rcases le_total j (316/1000) with h|h
    · exact (shareLow j hj h).trans (pow_le_pow_left₀ h0 hl 2)
    · exact (shareHigh j h hb).trans dain
  rw [← Real.sq_sqrt (show 0 ≤ 1/4+j^2 by positivity), ← mul_pow] at h
  nlinarith [h0.trans hl]


theorem originalLinear (m j : ℝ) (h : 1/2+622/1000*j^2 ≤ m) :
    1/2+533/1000*j^2 ≤ m := by nlinarith [sq_nonneg j]

theorem originalQuadratic (m j : ℝ) (h : 1/4+6401/10000*j^2 ≤ m^2) :
    1/4+58/100*j^2 ≤ m^2 := by nlinarith [sq_nonneg j]

theorem originalShare (m j : ℝ) (h : 9503/10000*Real.sqrt (1/4+j^2) ≤ m) :
    9417/10000*Real.sqrt (1/4+j^2) ≤ m := by linarith [Real.sqrt_nonneg (1/4+j^2)]

theorem legacyInterval (m j a c : ℝ) (ha : 0 ≤ a) (hj : a ≤ j) (hc : 0 ≤ c)
    (hl : 1/2+c*j^2 ≤ m) (hk : 58/100 ≤ c+c^2*a^2) :
    1/4+58/100*j^2 ≤ m^2 := by
  have s := pow_le_pow_left₀ (show 0 ≤ 1/2+c*j^2 by positivity) hl 2
  have e := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ ha hj 2) (sq_nonneg c)
  nlinarith [mul_le_mul_of_nonneg_right (hk.trans (add_le_add_right e c)) (sq_nonneg j)]

theorem legacyDain (m j : ℝ) (ha : 305/1000 ≤ j) (hb : j ≤ 1/2) (h : j ≤ m^2) :
    1/4+58/100*j^2 ≤ m^2 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr ha) (sub_nonneg.mpr hb)]

theorem rescale (M R J c : ℝ) (hr : 0<R)
    (hm : 1/2+c*(|J|/R^2)^2 ≤ M/R) :
    R/2+c*J^2/R^3 ≤ M := by
  rw [div_pow, sq_abs] at hm
  field_simp at hm ⊢
  linarith

theorem rescaleSq (M R J c : ℝ) (hr : 0<R)
    (hm : 1/4+c*(|J|/R^2)^2 ≤ (M/R)^2) :
    R^2/4+c*J^2/R^2 ≤ M^2 := by
  rw [div_pow, sq_abs, div_pow] at hm
  field_simp at hm ⊢
  linarith

theorem tailYoung (q a : ℝ) (hq : 0 ≤ q) (ha : 0 ≤ a) :
    Real.sqrt q*Real.sqrt a ≤ (q+a)/2 := by
  nlinarith [sq_nonneg (Real.sqrt q-Real.sqrt a),Real.sq_sqrt hq,Real.sq_sqrt ha]

theorem tailAbsorb (u v l : ℝ) (h : 0 ≤ l) (hh : l ≤ 2) :
    l*u^2/8-v^2/4 ≤ (l*u^2-l*u*v)/4 := by
  nlinarith [mul_nonneg h (sq_nonneg (u-v)),mul_nonneg (sub_nonneg.mpr hh) (sq_nonneg v)]

theorem ramp (s : ℝ) : (2*s)^2=4*s^2 := by ring

theorem gDeficit (s : ℝ) (hs : 0 ≤ s) :
    (1-s)^3 ≤ (1-s)^2 := by nlinarith [mul_nonneg hs (sq_nonneg (1-s))]

theorem thetaFactor (s : ℝ) (hs : 0 ≤ s) (hu : s ≤ 1) :
    (6*s*(1-s)+3*(1-s)^2)^2 ≤ 12*(3*(1-s)^2) := by
  have h : (1+s)^2 ≤ (2:ℝ)^2 := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_right h (sq_nonneg (1-s))]

theorem innerAbsorb (a b : ℝ) : a^2/4-108*b^2 ≤ a^2/2-Real.sqrt 108*a*b := by
  have e := congrArg (fun z : ℝ => z*b^2) (Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 108))
  nlinarith [sq_nonneg (a/2-Real.sqrt 108*b)]

theorem outerAbsorb (u v : ℝ) :
    -95*u^2-41*v^2 ≤ -54*u^2-81*u*v := by
  nlinarith [sq_nonneg (u-v),sq_nonneg (u+v)]

theorem agmonAlgebra (d P V y : ℝ) (hd : 0<d)
    (h : y^2 ≤ 6/d*(2*P+1728*V/d)) :
    (d*y)^2 ≤ 12*d*P+10368*V := by
  field_simp at h
  nlinarith

theorem lowAbsorb (d P : ℝ) (hd : 0 ≤ d) (hp : 0 ≤ P) :
    Real.sqrt (12*d*P)/2 ≤ P/8+6*d := by
  nlinarith [Real.sq_sqrt (show 0 ≤ 12*d*P by positivity),sq_nonneg (P-48*d)]

theorem deficitBound (d P V y : ℝ)
    (h : (d*y)^2 ≤ 12*d*P+10368*V) :
    (d*y/3)^2 ≤ 4/3*d*P+1152*V := by linarith

theorem tangent (X : ℝ) (h : 0<X) : 3-9/4*X ≤ 1/X := by
  rw [le_div_iff₀ h]
  nlinarith [sq_nonneg (3*X-2)]

theorem timeAverage (L b e r : ℝ) (h : 2/3*(3*(1-b)-9/4*(2/3+e+r)) ≤ L) :
    1-L ≤ 2*b+3/2*(e+r) := by linarith

theorem dichotomy (x j d : ℝ) (hd : 0 ≤ d)
    (h : x<j^2 → (1-d)*j^2 ≤ x) : (1-d)*j^2 ≤ x := by
  rcases lt_or_ge x (j^2) with a|a
  · exact h a
  · nlinarith [mul_nonneg hd (sq_nonneg j)]

theorem reserve (a L j : ℝ) (h : a+8*j^2*L ≤ 8*j^2) :
    a ≤ 8*j^2*(1-L) := by linarith

theorem halfError (s e : ℝ) (hs : 0 ≤ s) (hl : s ≤ 1/340)
    (he : e ≤ 3354*s^2+50*s) : e ≤ 60*s := by
  nlinarith [mul_nonneg hs (sub_nonneg.mpr hl)]

theorem halfMoment (s e r : ℝ) (hs : 0 ≤ s) (hl : s ≤ 1/340) (he : e ≤ 60*s)
    (hr : r^2 ≤ 800*s^2*(2/3+e)+13824*s^4) : r ≤ 26*s := by
  have e1 : 800*(2/3+e)+13824*s^2 ≤ 26^2 := by
    nlinarith [pow_le_pow_left₀ hs hl 2]
  nlinarith [mul_le_mul_of_nonneg_right e1 (sq_nonneg s)]

theorem halfGap (s e r d : ℝ) (hs : 0 ≤ s) (hl : s ≤ 1/340)
    (he : e ≤ 60*s) (hr : r ≤ 26*s) (hg : d ≤ 12000*s^4+3/2*(e+r)) :
    d ≤ 130*s := by
  have e1 := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hs hl 3) hs
  nlinarith

theorem halfLarge (s : ℝ) (h : 1/340 ≤ s) : 1-130*s ≤ 622/1000 := by linarith

theorem bootstrap (z d : ℝ) (hz : 0 ≤ z)
    (h : d ≤ 1535*z+53*Real.sqrt (z*d)) (hd : 0 ≤ d) :
    d ≤ 6000*z := by
  by_contra! hn
  have hp := Real.sq_sqrt (mul_nonneg hz hd)
  have he : (d-1535*z)^2 ≤ (53*Real.sqrt (z*d))^2 :=
    pow_le_pow_left₀ (by linarith) (by linarith) 2
  nlinarith [mul_pos (sub_pos.mpr hn) (show 0<d-400*z by linarith),
    mul_nonneg hz hd,sq_nonneg z]

theorem thirdInterpolation (s t : ℝ) (hs : 0 ≤ s) (ht : 0 ≤ t) (h : s^2=t^3) :
    min (378/1000) (130*s) ≤ 19*t := by
  rcases le_total (378/1000) (19*t) with a|a
  · exact (min_le_left _ _).trans a
  · apply (min_le_right _ _).trans
    have e : t ≤ 378/19000 := by linarith
    nlinarith [mul_le_mul_of_nonneg_right e (sq_nonneg t)]

theorem smallSpin (m j s : ℝ) (hs : 0 ≤ s)
    (hl : 1/2+622/1000*j^2 ≤ m)
    (h : s ≤ 1/340 → m-1/2<j^2 → ∃ L : ℝ, 1-L ≤ 130*s ∧ L*j^2 ≤ m-1/2) :
    1/2+(1-130*s)*j^2 ≤ m := by
  rcases le_total s (1/340) with e|e
  · suffices (1-130*s)*j^2 ≤ m-1/2 by linarith
    apply dichotomy _ _ _ (by positivity)
    intro a
    obtain ⟨L,hL,hM⟩ := h e a
    exact (mul_le_mul_of_nonneg_right (by linarith : 1-130*s ≤ L) (sq_nonneg j)).trans hM
  · linarith [mul_le_mul_of_nonneg_right (halfLarge s e) (sq_nonneg j)]


theorem coefficientIntegral {α : Type*} [MeasurableSpace α] (μ : Measure α)
    (w u f : α → ℝ) (s L x : ℝ)
    (hw : Integrable w μ) (hu : Integrable u μ) (hf : Integrable f μ)
    (mw : ∫ t,w t ∂μ = 2/3) (mu : ∫ t,u t ∂μ = 2/7)
    (h : ∀ᵐ t ∂μ, s*w t - (L*x)*u t ≤ f t) :
    2/3*s-2/7*(L*x) ≤ ∫ t,f t ∂μ := by
  have hh := integral_mono_ae ((hw.const_mul s).sub (hu.const_mul (L*x))) hf h
  change (∫ t,s*w t-(L*x)*u t ∂μ) ≤ ∫ t,f t ∂μ at hh
  rw [integral_sub (hw.const_mul s) (hu.const_mul (L*x)), integral_const_mul, integral_const_mul,
    mw, mu] at hh
  linarith

theorem variationalMass (m j c s L h : ℝ)
    (h1 : 1/2+c*j^2 ≤ m)
    (h2 : 2/3*(s^2-2*h)-2/7*(2*s*L*j^2) ≤ c)
    (h3 : s^2=3*(6401/10000)/2+2*h) (h4 : 4*s*L/7 ≤ 245/1000) :
    1/2+(6401/10000-245/1000*j^2)*j^2 ≤ m := by
  have hc := (integratedLoss s L h (j^2) (sq_nonneg j) h3 h4).trans h2
  exact (add_le_add_right (mul_le_mul_of_nonneg_right hc (sq_nonneg j)) _).trans h1

theorem combined (m j c s L h : ℝ)
    (hj : 0 ≤ j) (hb : j ≤ 1/2) (hm : 0 ≤ m) (bks : j ≤ m^2)
    (h1 : 1/2+c*j^2 ≤ m)
    (h2 : 2/3*(s^2-2*h)-2/7*(2*s*L*j^2) ≤ c)
    (h3 : s^2=3*(6401/10000)/2+2*h) (h4 : 4*s*L/7 ≤ 245/1000)
    (h5 : j ≤ 316/1000 →
      1/2+((6332+6314+6293+6270+6246+6220+6193+6163+6116+6068)/100000)*j^2 ≤ m) :
    1/2+622/1000*j^2 ≤ m ∧ 1/4+6401/10000*j^2 ≤ m^2 ∧
    9503/10000*Real.sqrt (1/4+j^2) ≤ m := by
  have hl := allLinear m j hb hm bks (fun h => timedBound m (j^2) (sq_nonneg j) (h5 h))
  have hi := variationalMass m j c s L h h1 h2 h3 h4
  have hh : j^2 ≤ 1/4 := by nlinarith [pow_le_pow_left₀ hj hb 2]
  exact ⟨hl,newQuadratic m j hh hi,massShare m j hj hb bks hl⟩

theorem thirdSpin (m j s t : ℝ) (hs : 0 ≤ s) (ht : 0 ≤ t) (h : s^2=t^3)
    (a : 1/2+622/1000*j^2 ≤ m) (b : 1/2+(1-130*s)*j^2 ≤ m) :
    1/2+(1-19*t)*j^2 ≤ m := by
  rcases min_le_iff.mp (thirdInterpolation s t hs ht h) with ha|hb
  · linarith [mul_le_mul_of_nonneg_right ha (sq_nonneg j)]
  · linarith [mul_le_mul_of_nonneg_right hb (sq_nonneg j)]

theorem strongSpin (m j z : ℝ) (hz : 0 ≤ z)
    (hl : 1/2+622/1000*j^2 ≤ m)
    (h : z ≤ 1/12000 → m-1/2<j^2 → ∃ d : ℝ, 0 ≤ d ∧
      d ≤ 1535*z+53*Real.sqrt (z*d) ∧ (1-d)*j^2 ≤ m-1/2) :
    1/2+(1-6000*z)*j^2 ≤ m := by
  rcases le_total z (1/12000) with e|e
  · suffices (1-6000*z)*j^2 ≤ m-1/2 by linarith
    apply dichotomy _ _ _ (by positivity)
    intro a
    obtain ⟨d,hd,h1,h2⟩ := h e a
    have hh := bootstrap z d hz h1 hd
    exact (mul_le_mul_of_nonneg_right (by linarith : 1-6000*z ≤ 1-d) (sq_nonneg j)).trans h2
  · linarith [mul_le_mul_of_nonneg_right (by linarith : 1-6000*z ≤ 622/1000) (sq_nonneg j)]

theorem kerrLinear (m j : ℝ) (hm : 0 ≤ m) (h : m^2=1/4+j^2) :
    m-1/2=j^2/(m+1/2) := by
  rw [eq_div_iff (by linarith : m+1/2 ≠ 0)]
  linarith

theorem calibratedJump (f v w : ℝ) (hf : 0<f) (hw : 0<w) (hv : 0<v) :
    0 < 16*Real.pi*v^2*w ∧ 0 < f*v^2/2 := by
  constructor <;> positivity


theorem testDerivative (z : ℝ) : 3*(1-z)^2+12*z*(1-z) ≤ 4 := by
  nlinarith [sq_nonneg (3*z-1)]

theorem jointCost (V1 V2 D : ℝ) (hv : 0 ≤ V1) (hw : 0 ≤ V2)
    (h : V1+V2 ≤ 2*D) :
    108*V1+41*V2+72*D ≤ 301*D := by linarith

theorem weightedTail (p q a V D I : ℝ) (hd : 0 ≤ D)
    (h : p ≥ I/8-V/2-q/2-D/2-(q+a)/2) (ha : V+a ≤ D) :
    I/8-3*D/2 ≤ p+q := by linarith

theorem extraQuartic (m j : ℝ) (hj : j^2 ≤ 1/4)
    (hm : 1/2+(6401/10000-245/1000*j^2)*j^2 ≤ m) :
    1/4+(6401/10000+799/10000*j^2)*j^2 ≤ m^2 := by
  have h := newLinear m j hj hm
  have e : (57/100*j^2)^2 ≤ (m-1/2)^2 :=
    pow_le_pow_left₀ (by positivity) (by linarith) 2
  linarith

theorem combinedFloor (m j : ℝ) (hj : 0 ≤ j) (hb : j ≤ 1/2)
    (ha : 1/2+(6401/10000-245/1000*j^2)*j^2 ≤ m)
    (h : 1/2+(1-130*Real.sqrt j)*j^2 ≤ m) :
    1/4+640100000003/1000000000000*j^2 ≤ m^2 := by
  rcases le_total j (1/160000) with h1|h1
  · have hs : Real.sqrt j ≤ 1/400 := by
      nlinarith [Real.sq_sqrt hj]
    have hc : 640100000003/1000000000000 ≤ 1-130*Real.sqrt j := by linarith
    linarith [mul_le_mul_of_nonneg_right hc (sq_nonneg j),sq_nonneg (m-1/2)]
  · have h2 : j^2 ≤ 1/4 := by nlinarith [pow_le_pow_left₀ hj hb 2]
    have he := extraQuartic m j h2 ha
    have hc : 640100000003/1000000000000 ≤ 6401/10000+799/10000*j^2 := by
      linarith [pow_le_pow_left₀ (by norm_num) h1 2]
    linarith [mul_le_mul_of_nonneg_right hc (sq_nonneg j)]

end Penrose
