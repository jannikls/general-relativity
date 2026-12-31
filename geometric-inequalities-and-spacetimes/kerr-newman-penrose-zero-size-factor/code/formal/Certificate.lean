import Mathlib
open MeasureTheory Finset
namespace KN
-- Scalar lemmas for the comparison.

/-- Exact Kerr-Newman (R = 1, m₀ = (1+q²)/2) violates the *linear* bound for every c > 1/(1+q²). -/
theorem kn_linear_fails (q j c M : ℝ) (hj : j ≠ 0) (_hM : 0 ≤ M)
    (hKN : M^2 = ((1+q^2)/2)^2 + j^2) (hc : 1/(1+q^2) < c) : M < (1+q^2)/2 + c*j^2 := by
  have hp : 0 < 1+q^2 := by positivity
  have hj2 : 0 < j^2 := by positivity
  have h1 : 1 < c*(1+q^2) := by rwa [div_lt_iff₀ hp] at hc
  have hc0 : 0 < c := lt_trans (by positivity) hc
  have hr : 0 ≤ (1+q^2)/2 + c*j^2 := by positivity
  apply lt_of_pow_lt_pow_left₀ 2 hr
  nlinarith [mul_pos hj2 (sub_pos.2 h1), sq_nonneg (c*j^2)]

/-- Poynting/Komar split of J on one leaf: parallel sum. -/
theorem parallel_sum (j e N S : ℝ) (hN : 0 < N) (hS : 0 < S) :
    2*j^2/(N+S) ≤ 2*(j-e)^2/N + 2*e^2/S := by
  rw [div_add_div _ _ hN.ne' hS.ne', div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [sq_nonneg ((j-e)*S - e*N)]

/-- Dido lemma, Picone step: T = tan(kμ), so (kT w²)' = k²(1+T²)w² + 2kT w w'. -/
theorem picone (k T w w' : ℝ) :
    -(k^2*(1+T^2)*w^2 + 2*k*T*w*w') ≤ w'^2 - k^2*w^2 := by nlinarith [sq_nonneg (w' + k*T*w)]

/-- Dido lemma, rotating frame: z = e^{ikμ}w turns |z'|² - 2k Im(z̄z') into |w'|² - k²|w|². -/
theorem rotating_frame (k u v a b : ℝ) :
    ((a - k*v)^2 + (b + k*u)^2) - 2*k*(u*(b + k*u) - v*(a - k*v)) = a^2 + b^2 - k^2*(u^2+v^2) := by ring

/-- Dido lemma, end-point value: 2Q²k(cos³/sin - sin³/cos) = 2Q²θ cot θ with θ = 2k. -/
theorem dido_value (Q k : ℝ) (hs : Real.sin k ≠ 0) (hc : Real.cos k ≠ 0) :
    2*Q^2*k*(Real.cos k^3/Real.sin k - Real.sin k^3/Real.cos k)
      = 2*Q^2*(2*k)*(Real.cos (2*k)/Real.sin (2*k)) := by
  rw [Real.sin_two_mul, Real.cos_two_mul]
  have h := Real.sin_sq_add_cos_sq k
  have hs2 : Real.sin k^2 = 1 - Real.cos k^2 := by linarith
  have e : Real.sin k^4 = (1 - Real.cos k^2)^2 := by rw [← hs2]; ring
  field_simp
  rw [e]; ring

/-- Leaf lemma with electromagnetic shift S. -/
theorem engel_shift (N S Y a b : ℝ) (hN : 0 < N) (hS : 0 ≤ S) (hY : N < Y) :
    (a+b)^2/(Y+S) ≤ a^2/(N+S) + b^2/(Y-N) := by
  have h1 : 0 < Y - N := by linarith
  have h2 : 0 < N + S := by linarith
  rw [div_add_div _ _ h2.ne' h1.ne', div_le_div_iff₀ (by linarith) (mul_pos h2 h1)]
  nlinarith [sq_nonneg (a*(Y-N) - b*(N+S))]

/-- (H,σ) form with a time-dependent weight, r = ∂ₜh. -/
theorem shear_rate (h r p k H s : ℝ) (h1 : 0 < 2*h - r) (hp : p^2 ≤ 16*(2*h-r)*(h/2+k)) :
    0 ≤ (2*h-r)*H^2 - p*H*s/2 + (h/2+k)*s^2 := by
  have key : 0 ≤ 16*(2*h-r)*((2*h-r)*H^2 - p*H*s/2 + (h/2+k)*s^2) := by
    nlinarith [sq_nonneg (4*(2*h-r)*H - p*s), mul_le_mul_of_nonneg_right hp (sq_nonneg s)]
  by_contra hc
  push Not at hc
  nlinarith [mul_pos_of_neg_of_neg (neg_neg_of_pos (by positivity : 0 < 16*(2*h-r))) hc]

/-- One bead: (3/2) n/a ≤ n/2 + (3/8) n²/a³ + 2/3 for a = b² ∈ (0,1]. -/
theorem bead (n b : ℝ) (hn : 0 ≤ n) (hb : 0 < b) (_hb1 : b ≤ 1) :
    3/2*(n/b^2) ≤ n/2 + 3/8*n^2/b^6 + 2/3 := by
  have h1 : n/b^3 ≤ 3/8*n^2/b^6 + 2/3 := by
    have : 3/8*n^2/b^6 + 2/3 - n/b^3 = 3/8*(n/b^3 - 4/3)^2 := by field_simp; ring
    nlinarith [sq_nonneg (n/b^3 - 4/3)]
  have h2 : 3/2*(n/b^2) ≤ n/2 + n/b^3 := by
    have e : n/2 + n/b^3 - 3/2*(n/b^2) = n*((b-1)^2*(b+2))/(2*b^3) := by field_simp; ring
    have : 0 ≤ n*((b-1)^2*(b+2))/(2*b^3) := by positivity
    linarith
  linarith

/-- Leaf inequality for a leaf made of beads (areas aᵢ=bᵢ², moments nᵢ, H²-levels yᵢ), any 0≤K≤3/2. -/
theorem leaf_beads {ι : Type*} (s : Finset ι) (b n y : ι → ℝ) (K : ℝ)
    (hb : ∀ i ∈ s, 0 < b i) (hb1 : ∀ i ∈ s, b i ≤ 1) (hn : ∀ i ∈ s, 0 ≤ n i) (hy : ∀ i ∈ s, 0 ≤ y i)
    (area : ∑ i ∈ s, b i^2 ≤ 1) (mean : ∑ i ∈ s, b i^2*y i ≤ 1) (hK : 0 ≤ K) (hK1 : K ≤ 3/2) :
    (1-K)*∑ i ∈ s, n i + K*∑ i ∈ s, n i*y i ≤ ∑ i ∈ s, 3/8*n i^2/b i^6 + 2/3 := by
  have A : ∑ i ∈ s, n i ≤ ∑ i ∈ s, 3/8*n i^2/b i^6 + 2/3 := by
    have : ∑ i ∈ s, n i ≤ ∑ i ∈ s, (3/8*n i^2/b i^6 + 2/3*b i^2) := by
      apply sum_le_sum; intro i hi
      have h0 := hb i hi
      have e : 3/8*n i^2/b i^2 + 2/3*b i^2 - n i = 3/8*(n i/b i - 4/3*b i)^2 := by field_simp; ring
      have : 3/8*n i^2/b i^2 ≤ 3/8*n i^2/b i^6 := by
        apply div_le_div_of_nonneg_left (by positivity) (by positivity)
        exact pow_le_pow_of_le_one h0.le (hb1 i hi) (by norm_num)
      nlinarith [sq_nonneg (n i/b i - 4/3*b i)]
    rw [sum_add_distrib, ← mul_sum] at this; linarith
  have B : 3/2*∑ i ∈ s, n i*y i ≤ 1/2*∑ i ∈ s, n i + ∑ i ∈ s, 3/8*n i^2/b i^6 + 2/3 := by
    have w1 : ∀ i ∈ s, b i^2*y i ≤ 1 := fun i hi => le_trans
      (single_le_sum (f := fun i => b i^2*y i) (fun j hj => mul_nonneg (sq_nonneg _) (hy j hj)) hi) mean
    have : ∑ i ∈ s, 3/2*(n i*y i) ≤ ∑ i ∈ s, ((n i/2 + 3/8*n i^2/b i^6) + 2/3*(b i^2*y i)) := by
      apply sum_le_sum; intro i hi
      have h0 := hb i hi
      have w0 : 0 ≤ b i^2*y i := mul_nonneg (sq_nonneg _) (hy i hi)
      have c := mul_le_mul_of_nonneg_left (bead (n i) (b i) (hn i hi) h0 (hb1 i hi)) w0
      have e : b i^2*y i*(3/2*(n i/b i^2)) = 3/2*(n i*y i) := by field_simp
      have p0 : 0 ≤ n i/2 + 3/8*n i^2/b i^6 := by have := hn i hi; positivity
      nlinarith [mul_le_mul_of_nonneg_right (w1 i hi) p0]
    rw [← mul_sum, sum_add_distrib, sum_add_distrib, ← mul_sum, ← sum_div] at this; linarith
  nlinarith [mul_le_mul_of_nonneg_left A (by linarith : 0 ≤ 1 - 2/3*K), mul_le_mul_of_nonneg_left B (by linarith : 0 ≤ 2/3*K)]

/-- b = QJ/(mr) solves the Euler-Lagrange equation of the radial spin problem on RN, 2m = 1+Q². -/
theorem kn_euler_lagrange (Q J r m : ℝ) (hr : r ≠ 0) (hm : m ≠ 0) :
    -(2/3)*(-(Q*J/m)*(-2/r^3 + 6*m/r^4 - 4*Q^2/r^5)) + 4/3*(Q*J/(m*r))/r^2
      - 4*Q*(J - 2/3*Q*(Q*J/(m*r)))/r^4 = 0 := by field_simp; ring

/-- ... and its value is J²/(1+Q²), the exact Kerr-Newman coefficient. -/
theorem kn_value (Q J : ℝ) : J^2 - 2*J*Q*(Q*J/((1+Q^2)/2))/4 = J^2/(1+Q^2) := by
  have : (1+Q^2) ≠ 0 := by positivity
  field_simp; ring

/-- Linear excess gives the quadratic Kerr-Newman form. -/
theorem to_quadratic (M q j c : ℝ) (hc : 0 ≤ c) (h : (1+q^2)/2 + c*j^2 ≤ M) :
    ((1+q^2)/2)^2 + ((1+q^2)*c + c^2*j^2)*j^2 ≤ M^2 := by
  have h2 := pow_le_pow_left₀ (by positivity : 0 ≤ (1+q^2)/2 + c*j^2) h 2
  nlinarith

/-- Quadratic coefficient c gives at least √(1-(1-c)j²/(m₀²+j²)) of the conjectured mass. -/
theorem share (M m0 j c : ℝ) (hm : 0 < m0) (h : m0^2 + c*j^2 ≤ M^2) :
    (1 - (1-c)*j^2/(m0^2+j^2))*(m0^2+j^2) ≤ M^2 := by
  have : (0:ℝ) < m0^2+j^2 := by positivity
  have e : (1 - (1-c)*j^2/(m0^2+j^2))*(m0^2+j^2) = m0^2 + c*j^2 := by field_simp; ring
  rw [e]; exact h

-- Flow algebra.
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

theorem profileCS (T D Y N : ℝ) (hn : N<Y) (hc : (2*T)^2 ≤ D*(Y-N)) :
    4*T^2/(Y-N) ≤ D := by
  rw [div_le_iff₀ (sub_pos.mpr hn)]
  linarith

theorem cellConcavity (a b s : ℝ) (hs : 0 ≤ s) (hl : s ≤ 1) :
    ((1-s)*a+s*b)^2 ≤ (1-s)*a^2+s*b^2 := by
  nlinarith [mul_nonneg (mul_nonneg hs (sub_nonneg.mpr hl)) (sq_nonneg (a-b))]

theorem expMoment (a : ℝ) (ha : 0<a) :
    (∫ t in Set.Ioi (0:ℝ), Real.exp (-(a*t))) = 1/a := by
  simp_rw [← neg_mul]
  rw [integral_exp_mul_Ioi (neg_neg_of_pos ha)]
  simp

theorem integrateLower {α : Type*} [MeasurableSpace α] (μ : Measure α) (f g : α → ℝ)
    (hf : Integrable f μ) (hg : Integrable g μ) (h : f ≤ᵐ[μ] g) :
    ∫ t, f t ∂μ ≤ ∫ t, g t ∂μ := integral_mono_ae hf hg h

-- Charged budget and the capped dual estimate.
theorem duality (x y a b : ℝ) (h : a^2+b^2=1) :
    (a*x+b*y)^2+(a*y-b*x)^2=x^2+y^2 := by
  linear_combination (x^2+y^2)*h

theorem areaForm (x y u v a b : ℝ) (h : a^2+b^2=1) :
    (a*x+b*y)*(a*v-b*u)-(a*y-b*x)*(a*u+b*v)=x*v-y*u := by
  linear_combination (x*v-y*u)*h

theorem conserved (k p f g : ℝ) (hk : k=2*p) (hf : f=p) (hg : g= -p) :
    k+g-f=0 := by linarith

theorem chargedBudget (d b S z v a V : ℝ)
    (hd : d=2*b+S-a) (hb : V+a≤b) :
    S-2*z*v+2*V+a ≤ d-2*z*v := by linarith

theorem rnMean (z w : ℝ) :
    1-(1+z)*w+z*w^2=(1-w)*(1-z*w) := by ring

theorem rnDerivative (z w : ℝ) :
    (1+z)*w/2-z*w^2=(1-(1-w)*(1-z*w)-z*w^2)/2 := by ring

theorem variance (x y : ℝ) : x^2-y^2=(x-y)^2+2*y*(x-y) := by ring

theorem didoLegendre (t g c : ℝ) (h : g=t*(1+c^2)-c) :
    t*g+t*c-1=t^2*(1+c^2)-1 := by rw [h]; ring

theorem tangentSpin (j e N d : ℝ) (hn : 0<N) :
    4*d*(j-e)-2*d^2*N ≤ 2*(j-e)^2/N := by
  rw [le_div_iff₀ hn]
  nlinarith [sq_nonneg (j-e-d*N)]

theorem didoDual (z v d e f : ℝ) (hv : 0<v) :
    (8*d*v)*e/(2*v)-z*(8*d*v)^2*f/(4*v)=4*d*e-2*d^2*(8*z*v*f) := by
  field_simp
  ring

theorem dualBudget (j N S e d A B : ℝ)
    (ha : 4*d*(j-e)-2*d^2*N≤A) (hb : 4*d*e-2*d^2*S≤B) :
    4*d*j-2*d^2*(N+S)≤A+B := by linarith

theorem dualOptimum (j D : ℝ) (h : 0<D) :
    4*(j/D)*j-2*(j/D)^2*D=2*j^2/D := by field_simp; ring

theorem dualCap (j D s : ℝ) (h : D*s^2≤2) :
    j^2*s^2≤4*(j*s^2/2)*j-2*(j*s^2/2)^2*D := by
  nlinarith [mul_le_mul_of_nonneg_right h (sq_nonneg (j*s))]

theorem angleCap (j v s D : ℝ) (hj : 0≤j) (hv : 0≤v)
    (hd : 0<D) (h : 2≤D*s^2) :
    8*(j/D)*v ≤ 4*j*v*s^2 := by
  field_simp
  nlinarith [mul_le_mul_of_nonneg_left h (mul_nonneg hj hv)]

theorem angleRange (j : ℝ) (hj : j≤32/100) :
    4*j*(193/100)<Real.pi := by linarith [Real.pi_gt_three]

theorem shiftFactor (v k b : ℝ) (hv : 0≤v) (hu : v≤1) (hk : 0≤k) (hh : k≤1) (hb : 0≤b) :
    v*((1+k)^2-b) ≤ (1+k*v)^2-b*v^2 := by
  have ht : 0 ≤ 1-k^2*v+b*v := by
    have h1 := mul_le_mul_of_nonneg_right (show k^2≤1 by nlinarith) hv
    nlinarith [mul_nonneg hb hv]
  nlinarith [mul_nonneg (sub_nonneg.mpr hu) ht]

theorem shiftRate (v D : ℝ) (hv : 0≤v) (hu : v≤1) (_hd : 0≤D) (he : D≤1/3) :
    1+2*D*v≤5/4*(1+D*v) := by nlinarith

theorem angleCost (x a b : ℝ) (hx : x^2 ≤ a) (hb : a < b) (hp : 0 < b) :
    x^2/(b-x^2) ≤ a/(b-a) := by
  rw [div_le_div_iff₀ (by linarith) (by linarith)]
  nlinarith [mul_le_mul_of_nonneg_right hx hp.le]

theorem shiftedLeaf (N S F T D s : ℝ) (hn : 0<N) (hs : 0≤S) (hf : N<2*F^2)
    (hc : (2*T)^2≤D*(2*F^2-N))
    (he : s^2*(2*F^2+S)≤(Real.sqrt 2+2*T)^2) :
    s^2 ≤ 2/(N+S)+D := by
  have a := engel_shift N S (2*F^2) (Real.sqrt 2) (2*T) hn hs hf
  rw [Real.sq_sqrt (by norm_num : (0:ℝ)≤2)] at a
  exact le_trans ((le_div_iff₀ (by linarith : 0<2*F^2+S)).mpr he)
    (a.trans (add_le_add_right ((div_le_iff₀ (by linarith)).mpr hc) _))

theorem correctionChord (u U C P H : ℝ) (hu : 0≤u) (hv : u≤U)
    (ha : 2*P^2≤C) (hb : 2*(P+U*C)^2≤C*(1+8*U*H)) (hp : 0<U) :
    2*(P+u*C)^2≤C*(1+8*u*H) := by
  apply le_of_mul_le_mul_left _ hp
  nlinarith only [mul_le_mul_of_nonneg_left ha (sub_nonneg.mpr hv),
    mul_le_mul_of_nonneg_left hb hu,
    mul_nonneg (mul_nonneg hu (sub_nonneg.mpr hv)) (mul_nonneg hp.le (sq_nonneg C))]

theorem correctedKernel (u C P H : ℝ) (hu : 0≤u) (hh : 0≤H)
    (h : 2*(P+u*C)^2≤C*(1+8*u*H)) :
    P≤P+u*C-2*u*(P+u*C)^2/(1+8*u*H) := by
  rw [le_sub_iff_add_le, add_comm, ← le_sub_iff_add_le,div_le_iff₀ (by positivity)]
  nlinarith [mul_le_mul_of_nonneg_left h hu]

theorem perspective (x y a b : ℝ) (ha : 0<a) (hb : 0<b) :
    (x+y)^2/(a+b) ≤ x^2/a+y^2/b := by
  field_simp
  nlinarith [sq_nonneg (x*b-y*a)]

theorem shiftedHeight (s h d u C : ℝ) (hu : 0≤u)
    (ha : C≤2/3*(s^2-2*h)) (hd : 4*d/3≤403/1000) :
    C-403/1000*u ≤ 2/3*(s^2-2*(h+u*d)) := by
  linarith [mul_le_mul_of_nonneg_left hd hu]

theorem rateSquare (p H x a : ℝ) :
    16*a*(a*H^2+p*H*x/2)=(4*a*H+p*x)^2-p^2*x^2 := by ring

theorem reciprocalTangent (x y : ℝ) (hx : 0<x) (hy : 0<y) :
    2/y-x/y^2≤1/x := by
  field_simp
  nlinarith [sq_nonneg (x-y)]

theorem bksGap (z j r : ℝ) (h : r^2=z^2+4*j^2) :
    ((1+z)/2)^2+j^2-(z+r)/2=(1-r)^2/4 := by linarith

theorem exactKN (m a z p : ℝ) (h : 2*m*p=1+z) (ha : p^2+a^2=1) :
    m^2=((1+z)/2)^2+(a*m)^2 := by
  have e := congrArg (fun x : ℝ => x^2) h
  nlinarith [congrArg (fun x : ℝ => m^2*x) ha]

theorem exactExcess (M b j : ℝ) (h : M^2=b^2+j^2) (hp : 0<M+b) :
    M-b=j^2/(M+b) := by rw [eq_div_iff hp.ne']; nlinarith

theorem exactRemainder (M b j : ℝ) (h : M^2=b^2+j^2) :
    2*b*(M-b)+(M-b)^2=j^2 := by linarith

theorem chargeCorner (z e : ℝ) (hz : 0≤z) (he : (1+z)*e≤1) :
    1≤(1+z)*(1-e*z) := by nlinarith [mul_le_mul_of_nonneg_right he hz]

theorem flowCorner (c z j T e f : ℝ) (ht : 0≤T) (hz : 0≤z)
    (hc : T*(1-e*z)-f*j^2≤c) (he : (1+z)*e≤1) (hf : (1+z)*f≤c^2) :
    T≤(1+z)*c+c^2*j^2 := by
  nlinarith only [mul_le_mul_of_nonneg_left (chargeCorner z e hz he) ht,
    mul_le_mul_of_nonneg_left hc (by linarith : 0≤1+z),
    mul_le_mul_of_nonneg_right hf (sq_nonneg j)]

theorem shareFromSquare (m b j t : ℝ) (hm : 0≤ m)
    (hs : b^2+t*j^2≤ m^2)
    (hc : (1-t)*j^2≤(1-(9504/10000)^2)*(b^2+j^2)) :
    9504/10000*Real.sqrt (b^2+j^2) ≤ m := by
  apply le_of_sq_le_sq _ hm
  rw [mul_pow,Real.sq_sqrt (by positivity)]
  linarith

theorem linearFromSquare (m b j c : ℝ) (hm : 0≤ m)
    (h : b^2+(2*b*c+c^2*j^2)*j^2≤ m^2) :
    b+c*j^2≤ m := by apply le_of_sq_le_sq _ hm; linarith

theorem originalFloors (m b j K : ℝ)
    (h : b+3695/10000*j^2 ≤ m)
    (g : b^2+64015/100000*j^2≤ m^2)
    (k : 9504/10000*K≤ m) (hk : 0≤K) :
    b+328/1000*j^2≤ m ∧ b^2+565/1000*j^2≤ m^2 ∧ 941/1000*K≤ m := by
  constructor
  · linarith [sq_nonneg j]
  constructor
  · linarith [sq_nonneg j]
  · linarith

-- Truncated second moment with a fixed cutoff.
theorem rnAdjoint (Z W Y D : ℝ) (h : D*Y+(1-Y-Z)/2+1/2=W) :
    (1/2-D)*Y=1-Z/2-W := by linarith

theorem beadCombination (P M N K : ℝ) (h : N≤P+2/3) (g : M≤P+2/3)
    (hk : 0≤K) (he : K≤1) :
    (1-K)*N+K*M≤P+2/3 := by
  linarith [mul_le_mul_of_nonneg_left h (sub_nonneg.mpr he),
    mul_le_mul_of_nonneg_left g hk]

theorem wideLeaf (P N M K : ℝ) (h : 128≤P) (hn : N≤32) (hm : M≤32)
    (hk : 0≤K) (he : K≤1) :
    (1-K)*N+K*M+6≤P+2/3 := by
  linarith [mul_le_mul_of_nonneg_left hn (sub_nonneg.mpr he),
    mul_le_mul_of_nonneg_left hm hk]

theorem beadCancel (K Z W N M : ℝ) (h : K=1-Z/2-W) :
    (1-K)*N+K*M-Z*N/2-K*M=W*N := by rw [h]; ring

theorem boundGradient (x j : ℝ) (hx : 0≤x) (hj : 0≤j) (hs : j≤1/10)
    (h : x^2≤36+132*j+72*j^2+12*j*x) : x≤8 := by
  by_contra! h1
  nlinarith [mul_le_mul_of_nonneg_right hs hx]

theorem cutoffCompensates (N S : ℝ) (hn : 0≤N) (hs : S≤8/3) :
    2*(4/3)+S-N-6 ≤ 0 := by linarith

theorem powerLoss (j d : ℝ) (hj : 0≤j) (hd : 0≤d) (ha : j=d^3) (hb : d≤1/25) :
    4*(236*j+88*d^2+3*j^2) ≤ 400*d^2 := by
  have he : j≤1 := by
    rw [ha]
    nlinarith [mul_le_mul_of_nonneg_right hb (sq_nonneg d)]
  nlinarith [mul_le_mul_of_nonneg_right hb (sq_nonneg d)]

theorem strongFloor (m b j G d : ℝ) (h : b^2+64015/100000*j^2≤ m^2)
    (hg : G≤1) (hd : 1/25≤d) :
    b^2+(G-400*d^2)*j^2≤ m^2 := by
  have he : G-400*d^2 ≤ 64015/100000 := by nlinarith
  linarith [mul_le_mul_of_nonneg_right he (sq_nonneg j)]

theorem smallQuadratic (m b j g e : ℝ) (hb : 0≤b) (h : (g-e)*j^2≤ m-b) :
    b^2+2*b*(g-e)*j^2≤ m^2 := by
  nlinarith [mul_le_mul_of_nonneg_left h hb, sq_nonneg (m-b)]

theorem horizonCurrent (r a m x : ℝ) :
    (1-x^2)*((r^2+a^2)*(4*r*(r^2+a^2)-2*(r-m)*a^2*(1-x^2))-2*m*(r^2+a^2)^2)
      +2*(2*m*r-r^2-a^2)*r*(r^2+a^2)*(1+x^2)-4*m*(r^2+a^2*x^2)^2 =
    2*(a^2*m+a^2*r-m*r^2+r^3)*(r^2-(a^2+3*r^2)*x^2-a^2*x^4) := by ring

theorem horizonPrimitive (r a x : ℝ) :
    (1-3*x^2)*(r^2+a^2*x^2)-2*a^2*x*(x-x^3)=
    r^2-(a^2+3*r^2)*x^2-a^2*x^4 := by ring

theorem physicalKN (z j : ℝ) :
    (1+z)/2-(((1+z)/2)^2+j^2)=(1-z^2-4*j^2)/4 := by ring

theorem knDiscriminant (z j : ℝ) :
    let b := (1+z)/2
    let m2 := b^2+j^2
    m2*(m2-z)-j^2=(b-m2)^2 := by dsimp; ring

theorem dualMoment (j N S T : ℝ) (hp : 0<T) :
    4*(j/T)*j-2*(j/T)^2*(N+S)=2*j^2/T-2*(j/T)^2*(N+S-T) := by
  field_simp
  ring

theorem flowCell (m b j c : ℝ)
    (hb : 0≤b) (hc : 3695/10000≤c) (h : b+c*j^2≤ m)
    (hq : 64015/100000≤2*b*c+c^2*j^2)
    (hr : (1-(2*b*c+c^2*j^2))*j^2≤(1-(9504/10000)^2)*(b^2+j^2)) :
    b+3695/10000*j^2≤ m ∧ b^2+64015/100000*j^2≤ m^2 ∧
      9504/10000*Real.sqrt (b^2+j^2) ≤ m := by
  have hc' : 0≤c := by linarith
  have hm : 0≤b+c*j^2 := by positivity
  have hs : b^2+(2*b*c+c^2*j^2)*j^2≤ m^2 := by
    linarith [pow_le_pow_left₀ hm h 2]
  refine ⟨?_, ?_, shareFromSquare m b j _ (hm.trans h) hs hr⟩
  · linarith [mul_le_mul_of_nonneg_right hc (sq_nonneg j)]
  · linarith [mul_le_mul_of_nonneg_right hq (sq_nonneg j)]

theorem bksCell (m b j gap : ℝ)
    (hm : 0≤ m) (h : b^2+j^2-gap≤ m^2)
    (hl : gap≤(1-2*b*(3695/10000)-(3695/10000)^2*j^2)*j^2)
    (hq : gap≤(1-64015/100000)*j^2)
    (hr : gap≤(1-(9504/10000)^2)*(b^2+j^2)) :
    b+3695/10000*j^2≤ m ∧ b^2+64015/100000*j^2≤ m^2 ∧
      9504/10000*Real.sqrt (b^2+j^2) ≤ m := by
  refine ⟨linearFromSquare m b j _ hm (by linarith), by linarith, ?_⟩
  apply le_of_sq_le_sq _ hm
  rw [mul_pow,Real.sq_sqrt (by positivity)]
  linarith

end KN
