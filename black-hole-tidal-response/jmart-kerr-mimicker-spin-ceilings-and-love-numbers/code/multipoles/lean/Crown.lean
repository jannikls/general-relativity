import Mathlib
set_option linter.all false
set_option maxHeartbeats 1200000
noncomputable section
namespace Crown
def up (l x r v : ℝ) := (x^2-1)*v+(l+1)*x*r
def pot (l x u : ℝ) := l*(l+1)+u^2/(x^2-1)
theorem raisedDerivative (l x u r v w : ℝ)
    (ode : (x^2-1)*w+2*x*v=pot l x u*r) :
    2*x*v+(x^2-1)*w+(l+1)*(r+x*v) =
      (pot l x u+l+1)*r+(l+1)*x*v := by rw [add_comm (2*x*v), ode]; ring
theorem intertwiner (l x u r v w : ℝ) (hx : x^2-1 ≠ 0)
    (ode : (x^2-1)*w+2*x*v=pot l x u*r) :
    (x^2-1)*((-2*x*u^2/(x^2-1)^2)*r+(pot l x u+2*(l+1))*v+(l+1)*x*w)
    +2*x*((pot l x u+l+1)*r+(l+1)*x*v) = pot (l+1) x u*up l x r v := by
  unfold pot at *
  unfold up
  field_simp at ode ⊢
  linear_combination x*(l+1)*ode
theorem sourceLeading (l : ℝ) : l+(l+1)=2*l+1 := by ring
theorem tailLeading (l : ℝ) : (-l-1)+(l+1)=0 := by ring
theorem tailIndicial (l : ℝ) : (-l-3)*(-l-2)-l*(l+1)=2*(2*l+3) := by ring
theorem tailNext (l u b : ℝ) (h : 2*(2*l+3)*b=(l+1)*(l+2)+u^2) :
    (2*l+3)*(l+1-2*b)=(l+1)^2-u^2 := by linear_combination -h
theorem parityBarrier (l i : ℕ) : 2*i ≠ 2*l+1 := by omega
theorem boltExponent (u : ℝ) : 4*(u/2)^2-u^2=0 := by ring
def step (j : ℕ) (u : ℝ) : ℝ := ((j:ℝ)^2-u^2)/((2*(j:ℝ)-1)*(2*j+1))
def response (l : ℕ) (u c : ℝ) :=
  -u*c^(2*l+1)*∏ i ∈ Finset.range l, step (i+1) u
theorem modeBase (u c : ℝ) : response 0 u c = -u*c := by simp [response]
theorem modeRaise (l : ℕ) (u c : ℝ) :
    response (l+1) u c = response l u c*c^2*step (l+1) u := by
  unfold response
  rw [Finset.prod_range_succ, show 2*(l+1)+1=2*l+1+2 by omega, pow_add]
  ring
theorem stepZero (l u : ℕ) : step (l+1) u = 0 ↔ u=l+1 := by
  unfold step
  push_cast
  have hp : (0:ℝ)<2*((l:ℝ)+1)-1 := by linarith [(Nat.cast_nonneg (α:=ℝ) l)]
  rw [div_eq_zero_iff, or_iff_left (by positivity), sub_eq_zero]
  constructor
  · intro h
    have e : (u:ℝ)=l+1 := by nlinarith [Nat.cast_nonneg (α:=ℝ) u, Nat.cast_nonneg (α:=ℝ) l]
    exact_mod_cast e
  · rintro rfl
    push_cast
    rfl
theorem integerZero (l u : ℕ) (c : ℝ) (hc : 0<c) :
    response l u c = 0 ↔ u ≤ l := by
  induction l with
  | zero => simp [modeBase, hc.ne']
  | succ l ih =>
    rw [modeRaise, mul_eq_zero, mul_eq_zero, ih, stepZero, or_iff_left (pow_ne_zero 2 hc.ne')]
    omega
theorem windingIff (l p : ℕ) (m : ℤ) (c : ℝ) (hc : 0<c) :
    response l (↑(m.natAbs*p)) c=0 ↔ m.natAbs*p ≤ l :=
  integerZero l _ c hc
theorem aligned (l : ℕ) (c : ℝ) : response l 0 c=0 := by simp [response]
theorem flatSilent (l u : ℕ) (c : ℝ) (hc : 0<c) (h : u ≤ l) :
    response l (↑(u*1)) c=0 := by simpa using (integerZero l u c hc).mpr h
theorem highMode (l u : ℕ) (c : ℝ) (hc : 0<c) (h : l<u) :
    response l u c ≠ 0 := by simpa [integerZero l u c hc] using h
theorem sectoral (p : ℕ) (c : ℝ) (hc : 0<c) (h : 2 ≤ p) :
    response 2 (↑(2*p)) c ≠ 0 := highMode _ _ _ hc (by omega)
theorem dipolarOrder (p : ℕ) (c : ℝ) (hc : 0<c) :
    response 2 p c=0 ↔ p≤2 := integerZero _ _ _ hc
theorem firstMode (u c : ℝ) : response 1 u c=u*(u^2-1)*c^3/3 := by
  rw [modeRaise 0, modeBase]
  norm_num [step]; ring
theorem secondMode (u c : ℝ) : response 2 u c= -u*(u^2-1)*(u^2-4)*c^5/45 := by
  rw [modeRaise 1, firstMode]
  norm_num [step]; ring
theorem explicitTail : response 2 4 1= -16 := by rw [secondMode]; norm_num
def coeff (v : ℝ) := 8/45*(1-v)*(4-v)
theorem lowerFactor (v : ℝ) : coeff v-1/2 = (1-4*v)*(19-4*v)/90 := by unfold coeff; ring
theorem upperFactor (v : ℝ) : 32/45-coeff v = 8*v*(5-v)/45 := by unfold coeff; ring
theorem lowerCoeff (v : ℝ) (h : v ≤ 1/4) : 1/2 ≤ coeff v := by
  apply sub_nonneg.mp
  rw [lowerFactor]
  exact div_nonneg (mul_nonneg (by linarith) (by linarith)) (by norm_num)
theorem upperCoeff (v : ℝ) (h : 0<v) (h' : v ≤ 1/4) : coeff v < 32/45 := by
  apply sub_pos.mp
  rw [upperFactor]
  have : 0<5-v := by linarith
  positivity
theorem invWind (p : ℝ) (h : 2≤p) : 0<1/p^2 ∧ 1/p^2 ≤ 1/4 := by
  have : 0<p := by linarith
  exact ⟨by positivity, one_div_le_one_div_of_le (by norm_num) (by nlinarith)⟩
theorem quadFormula (p c : ℝ) (hp : p≠0) :
    response 2 (2*p) c= -(coeff (1/p^2)*(p*c)^5) := by
  rw [secondMode]; unfold coeff; field_simp; ring
theorem quadMagnitude (p c : ℝ) (h : 2≤p) :
    |response 2 (2*p) c| = coeff (1/p^2)*|p*c|^5 := by
  have hn : p≠0 := by linarith
  have nn := lowerCoeff _ (invWind _ h).2
  rw [quadFormula p c hn, abs_neg, abs_mul, abs_pow, abs_of_nonneg (show 0≤coeff (1/p^2) by linarith)]
theorem quadBounds (p c : ℝ) (h : 2≤p) (hc : 0<c) :
    |p*c|^5/2 ≤ |response 2 (2*p) c| ∧ |response 2 (2*p) c| < 32/45*|p*c|^5 := by
  rw [quadMagnitude p c h, div_eq_inv_mul, ← one_div]
  have hp : 0<p := by linarith
  obtain ⟨v,w⟩ := invWind _ h
  exact ⟨mul_le_mul_of_nonneg_right (lowerCoeff _ w) (by positivity),
    mul_lt_mul_of_pos_right (upperCoeff _ v w) (by positivity)⟩
theorem lowerAttained : coeff (1/2^2)=1/2 := by norm_num [coeff]
theorem upperLimit : coeff 0=32/45 := by norm_num [coeff]

def massQ (A M D : ℝ) := A*M-D^2/M
def currentQ (M D J : ℝ) := -2*J*D/M
def currentO (A M D J : ℝ) := J*(A+3*D^2/M^2)
def kap (M J Q : ℝ) := -Q*M/J^2
def spin (M J S : ℝ) := S*M/J^2
def disc (k s : ℝ) := s^2-4*k
def dist (k s : ℝ) := Real.sqrt ((k-1)^2+s^2)
theorem centreOrigin (M D : ℝ) (hm : M≠0) : D-D/M*M=0 := by field_simp; ring
theorem centreMass (M A D : ℝ) (hm : M≠0) :
    A*M-2*(D/M)*D+(D/M)^2*M=massQ A M D := by unfold massQ; field_simp; ring
theorem centreCurrent (M D J : ℝ) : -2*(D/M)*J=currentQ M D J := by unfold currentQ; ring
theorem centreOct (M A D J : ℝ) : A*J+3*(D/M)^2*J=currentO A M D J := by
  unfold currentO; ring
theorem dipoleRatio (M D J : ℝ) (hm : M≠0) (hj : J≠0) :
    spin M J (currentQ M D J)= -2*D/J := by unfold spin currentQ; field_simp
theorem massRatio (M D J A : ℝ) (hm : M≠0) :
    kap M J (massQ A M D)=(D^2-A*M^2)/J^2 := by unfold kap massQ; field_simp; ring
theorem signedIdentity (M D J A : ℝ) (hm : M≠0) (hj : J≠0) :
    disc (kap M J (massQ A M D)) (spin M J (currentQ M D J))=4*A*M^2/J^2 := by
  rw [dipoleRatio _ _ _ hm hj, massRatio _ _ _ _ hm]; unfold disc; ring
theorem signedOct (M D J A : ℝ) (hm : M≠0) (hj : J≠0) :
    3*massQ A M D/M+currentO A M D J/J=4*A := by unfold massQ currentO; field_simp; ring
theorem dualRatio (M D J A : ℝ) (hm : M≠0) (hj : J≠0) :
    3*kap M J (massQ A M D)-currentO A M D J*M^2/J^3= -(4*A*M^2/J^2) := by
  unfold kap massQ currentO; field_simp; ring
theorem boltSign (M D J a : ℝ) (hm : M≠0) (hj : J≠0) (ha : a≠0) :
    0 < disc (kap M J (massQ (a^2) M D)) (spin M J (currentQ M D J)) := by
  rw [signedIdentity _ _ _ _ hm hj]; positivity
theorem stuSign (M D J a : ℝ) (hm : M≠0) (hj : J≠0) (ha : a≠0) :
    disc (kap M J (massQ (-a^2) M D)) (spin M J (currentQ M D J)) < 0 := by
  rw [signedIdentity _ _ _ _ hm hj]
  have h : 0<4*a^2*M^2/J^2 := by positivity
  simpa only [mul_neg, neg_mul, neg_div, neg_lt_zero] using (neg_lt_zero.mpr h)
theorem kerrPoint : disc 1 0= -4 := by norm_num [disc]
theorem kerrDistance : dist 1 0=0 := by norm_num [dist]
theorem focusIdentity (k s : ℝ) : (k-1)^2+s^2=1+k^2+s^2/2+disc k s/2 := by unfold disc; ring
theorem focusSq (k s : ℝ) (h : 0<disc k s) : 1<(k-1)^2+s^2 := by
  rw [focusIdentity]; nlinarith [sq_nonneg k, sq_nonneg s]
theorem euclideanGap (k s : ℝ) (h : 0<disc k s) : 1<dist k s := by
  unfold dist
  exact (Real.lt_sqrt (by norm_num : (0:ℝ)≤1)).mpr (by simpa using focusSq _ _ h)
theorem boltDistance (M D J a : ℝ) (hm : M≠0) (hj : J≠0) (ha : a≠0) :
    1<dist (kap M J (massQ (a^2) M D)) (spin M J (currentQ M D J)) :=
  euclideanGap _ _ (boltSign _ _ _ _ hm hj ha)
theorem boundaryFocus (k s : ℝ) (h : disc k s=0) :
    dist k s=k+1 := by
  unfold dist; unfold disc at h
  rw [show (k-1)^2+s^2=(k+1)^2 by nlinarith, Real.sqrt_sq (by nlinarith [sq_nonneg s])]
theorem sharpPlane (e : ℝ) (he : 0<e) :
    ∃ k s : ℝ, 0<disc k s ∧ dist k s<1+e := by
  refine ⟨-e/2,0,by unfold disc; linarith,?_⟩
  unfold dist
  rw [sq (0:ℝ), zero_mul, add_zero, Real.sqrt_sq_eq_abs, abs_of_neg (by linarith)]
  linarith
theorem unitRatio (s : ℝ) (h : 0<disc 1 s) : 2 < |s| := by
  unfold disc at h
  nlinarith [sq_abs s, abs_nonneg s]
theorem dimensionalBound (M J S : ℝ) (hm : 0<M) (hj : J≠0)
    (h : 0<disc 1 (spin M J S)) : 2*J^2/M < |S| := by
  have t := unitRatio _ h
  unfold spin at t
  rw [abs_div, abs_mul, abs_of_pos hm, abs_of_pos (sq_pos_of_ne_zero hj)] at t
  exact (div_lt_iff₀ hm).mpr ((lt_div_iff₀ (sq_pos_of_ne_zero hj)).mp t)
theorem forcedCurrent (M D J a : ℝ) (hm : 0<M) (hj : J≠0) (ha : a≠0)
    (hk : kap M J (massQ (a^2) M D)=1) : 2*J^2/M < |currentQ M D J| := by
  have h := boltSign _ D _ _ hm.ne' hj ha
  rw [hk] at h
  exact dimensionalBound _ _ _ hm hj h
theorem silentCurrent (k : ℝ) (h : 0<disc k 0) : k<0 := by unfold disc at h; linarith
theorem horizonMass (k s : ℝ) (h : disc k s<0) : 0<k := by unfold disc at h; nlinarith [sq_nonneg s]
theorem signDisjoint (k s : ℝ) (h : disc k s<0) : ¬ 0<disc k s := not_lt.mpr h.le
theorem gapRoot (k s a M J : ℝ) (h : disc k s=4*a^2*M^2/J^2) :
    Real.sqrt (disc k s/4)=|a*M/J| := by
  rw [h, show 4*a^2*M^2/J^2/4=(a*M/J)^2 by ring, Real.sqrt_sq_eq_abs]
theorem spinScale (M J : ℝ) (hm : 0<M) :
    |J/M^2| * M=|J|/M := by rw [abs_div, abs_of_pos (by positivity : 0<M^2)]; field_simp
theorem trade (p c k s M J : ℝ) (hp : 2≤p) (hm : 0<M)
    (h : disc k s=4*(p*c)^2*M^2/J^2) :
    |response 2 (2*p) c|/(|J/M^2| * M)^5 =
    coeff (1/p^2)*(Real.sqrt (disc k s/4))^5 := by
  rw [quadMagnitude _ _ hp, gapRoot _ _ _ _ _ h, spinScale _ _ hm, abs_div, abs_mul (p*c) M, abs_of_pos hm]
  simp only [div_pow, mul_pow, div_div_eq_mul_div]
  ring
theorem tradeSquare (p c k s M J : ℝ) (hp : 2≤p) (hm : 0<M)
    (h : disc k s=4*(p*c)^2*M^2/J^2) :
    (|response 2 (2*p) c|/(|J/M^2| * M)^5)^2 =
    coeff (1/p^2)^2*(disc k s/4)^5 := by
  rw [trade _ _ _ _ _ _ hp hm h, mul_pow, ← pow_mul, mul_comm 5 2, pow_mul,
      Real.sq_sqrt (by rw [h]; positivity)]


theorem barycentre (a b d : ℝ) :
    a*(b*d/(a+b))+b*(-a*d/(a+b))=0 := by ring
theorem separation (a b d : ℝ) (h : a+b≠0) :
    b*d/(a+b)-(-a*d/(a+b))=d := by field_simp; ring
theorem binaryQ (a b d : ℝ) (h : a+b≠0) :
    a*(b*d/(a+b))^2+b*(-a*d/(a+b))^2=a*b*d^2/(a+b) := by field_simp; ring
theorem binaryS (a b d u : ℝ) (h : a+b≠0) :
    u*((b*d/(a+b))^2-(-a*d/(a+b))^2)/2=u*d^2*(b-a)/(2*(a+b)) := by field_simp; ring
theorem binaryO (a b d u : ℝ) (h : a+b≠0) :
    u*((b*d/(a+b))^3-(-a*d/(a+b))^3)/2=
      u*d^3*(a^2-a*b+b^2)/(2*(a+b)^2) := by field_simp; ring
theorem binaryKap (a b d u : ℝ) (h : a+b≠0) (hd : d≠0) (hu : u≠0) :
    kap (a+b) (u*d/2) (a*b*d^2/(a+b))= -4*a*b/u^2 := by unfold kap; field_simp; ring
theorem binarySpin (a b d u : ℝ) (h : a+b≠0) (hd : d≠0) (hu : u≠0) :
    spin (a+b) (u*d/2) (u*d^2*(b-a)/(2*(a+b)))=2*(b-a)/u := by unfold spin; field_simp
theorem binaryGap (a b d u : ℝ) (hd : d≠0) (hu : u≠0) :
    disc (-4*a*b/u^2) (2*(b-a)/u)=d^2*(a+b)^2/(u*d/2)^2 := by unfold disc; field_simp; ring
theorem binaryOct (a b d u : ℝ) (h : a+b≠0) (hd : d≠0) (hu : u≠0) :
    3*(a*b*d^2/(a+b))/(a+b)+(u*d^3*(a^2-a*b+b^2)/(2*(a+b)^2))/(u*d/2)=d^2 := by
  field_simp; ring
theorem oppositeWeights (a b u : ℝ) (h : 0< -4*a*b/u^2) : a*b<0 := by
  by_contra! h'
  have e : -4*a*b ≤ 0 := by nlinarith
  exact (not_lt.mpr (div_nonpos_of_nonpos_of_nonneg e (sq_nonneg u))) h
theorem phaseProduct (a b u : ℝ) : (2*a/u)*(2*b/(-u))= -4*a*b/u^2 := by ring
theorem angleSum (a b : ℝ) (ha : Real.sin a≠0) (hb : Real.sin b≠0) :
    Real.cos a/Real.sin a*(Real.cos b/Real.sin b)-1 =
    Real.cos (a+b)/(Real.sin a*Real.sin b) := by rw [Real.cos_add]; field_simp
theorem mixedTide (a b d u : ℝ) (hu : u≠0) :
    (-4*a*b/u^2)/4*(d/(a+b))^2*((u*d/2)/(a+b)^2)^2 =
       -(a*b/(4*(a+b)^2))*(d/(a+b))^4 := by
  by_cases h : a+b=0
  · rw [h]; norm_num
  · field_simp; ring
def crossing (t : ℝ) := 9*t^10+6*t^8-104*t^6-240*t^4-48*t^2-32
theorem crossingFactor (t : ℝ) :
    crossing t = (3*t^5+16*t^3+12*t)^2-(9*t^4+24*t^2+4)^2-(3*t^4-4)^2 := by
  unfold crossing; ring
theorem bpsKerrRoot : ∃ t ∈ Set.Icc (19/10:ℝ) 2, crossing t=0 := by
  have hc : Continuous crossing := by unfold crossing; fun_prop
  apply intermediate_value_Icc (by norm_num : (19/10:ℝ) ≤ 2) hc.continuousOn
  norm_num [Set.mem_Icc, crossing]
theorem bpsRight : (9*(2:ℝ)^10+6*2^8-104*2^6-240*2^4-48*2^2-32)/(3*2^4-4)^2+1=123/121 := by norm_num
def gq (p n : ℝ) := (p+1)*(n^2-1)/(p-n^2+1)
def kg (n p q X C : ℝ) := (n^2*(p-X)^2-(p+X)^2)/(4*(n^2-1)*p*q*C)
theorem grsReduction (n p q X C : ℝ) (hn : n≠0) :
    ((n^2*(p-X)/2)^2-n^2*((p+X)/2)^2)/(n^2*(n^2-1)*p*q*C)=kg n p q X C := by
  unfold kg; simp only [div_pow]; ring_nf
  <;> field_simp <;> ring
theorem grsSurplus (n p q u v : ℝ) :
    let X:=q*(1+u+v)
    n^2*(p-X)^2-(p+X)^2+4*p*q*(1+u)*(1+v)=(n^2-1)*(p-X)^2+4*p*q*u*v := by
  dsimp; ring
theorem grsFloor (n p q u v : ℝ) (hn : 1<n^2) (hp : 0<p) (hq : 0<q) (hu : 0≤u) (hv : 0≤v) :
    -1/(n^2-1) ≤ kg n p q (q*(1+u+v)) ((1+u)*(1+v)) := by
  have h : 0<n^2-1 := by linarith
  unfold kg
  field_simp
  have e := grsSurplus n p q u v
  have f : 0≤(n^2-1)*(p-q*(1+u+v))^2+4*p*q*u*v := by positivity
  dsimp at e
  nlinarith
theorem grsDipoleGap (p X n : ℝ) (hp : 0<p) (hx : 0<X) (hn : n≠0) :
    (n^2*(p-X)/2)^2<n^2*n^2*((p+X)/2)^2 := by
  have h : 0<n^4*p*X := by positivity
  linarith
theorem grsTradeFloor (k D a M J n : ℝ) (hj : J≠0) (hn : 1<n^2)
    (h : k=(D^2-a^2*M^2)/J^2) (e : D^2<n^2*a^2*M^2) :
    k/(n^2-1)<a^2*M^2/J^2 := by
  rw [h, div_lt_iff₀ (by linarith : 0<n^2-1), div_mul_eq_mul_div, div_lt_div_iff_of_pos_right (sq_pos_of_ne_zero hj)]
  linarith
theorem grsEqualBoost (p q : ℝ) (hq : q≠0) : q*(1+(p/q-1)/2+(p/q-1)/2)=p := by field_simp; ring
theorem grsSharpScale (n p q : ℝ) (hp : p≠0) (hq : q≠0) (hn : n^2-1≠0) (hs : q+p≠0) :
    kg n p q p ((1+(p/q-1)/2)^2)= -4*p*q/((n^2-1)*(q+p)^2) := by
  unfold kg
  rw [show 1+(p/q-1)/2=(q+p)/(2*q) by field_simp; ring]
  field_simp; ring
theorem grsCharge : gq 5 2=9 := by norm_num [gq]
theorem grsBolt : (3:ℝ)*(5^2+3)*(9^2+3)/(5*9-3)^2=2^2 := by norm_num
theorem grsBoost : (9:ℝ)*(1+2/3+10/3)=45 ∧ (1+(2:ℝ)/3)*(1+10/3)=65/9 := by norm_num
theorem grsPhysical : ((5:ℝ)+45)/2=25 ∧ (2:ℝ)^2*(5-45)/2= -80 ∧
    (2:ℝ)^2*3*5*9*(65/9)=3900 := by norm_num
theorem grsMassQ : massQ 4 25 (-80)= -156 := by norm_num [massQ]
theorem grsCurrentQ (J : ℝ) : currentQ 25 (-80) J=32*J/5 := by unfold currentQ; ring
theorem grsUnit (J : ℝ) (h : J^2=3900) : kap 25 J (massQ 4 25 (-80))=1 := by
  rw [grsMassQ]; unfold kap; rw [h]; norm_num
theorem grsSpinSq (J : ℝ) (h : J^2=3900) : (spin 25 J (currentQ 25 (-80) J))^2=256/39 := by
  rw [dipoleRatio _ _ _ (by norm_num) (by intro e; rw [e] at h; norm_num at h), div_pow, h]; norm_num
theorem grsTime (x y : ℝ) (hx : 0≤x) (hy : y^2≤1) :
    0<x^3+104*x^2+x*(1748-4*y^2-320*y)+10888-8*y^2-640*y := by
  have h : y≤1 := by nlinarith
  have e : 0≤x*(1748-4*y^2-320*y) := mul_nonneg hx (by linarith)
  nlinarith [show 0≤x^3 by positivity]
theorem grsWarp (x y : ℝ) (hx : 0≤x) (hy : y^2≤1) :
    0<x^2+24*x-4*y^2-8*y+140 ∧ 0<x^2+72*x-4*y^2-200*y+524 := by
  have h : y≤1 := by nlinarith
  constructor <;> nlinarith [sq_nonneg x]
theorem correctedBase (s : ℝ) (h : s^2=3) :
    (s/2)^2-1+(s/3)^2=(s/6)^2 ∧ (s/2+s/6)^2-(s/3)^2-1=0 := by constructor <;> nlinarith
theorem noTwist (m a c : ℝ) (h : c^2=m^2+a^2) (hm : m≠0) : |a| < |c| := by
  exact sq_lt_sq.mp (by nlinarith [sq_pos_of_ne_zero hm])
theorem primitivePair (k n l : ℤ) (hk : k≥2) (hn : n≥1) (hl : |l|=1) (hr : |l-k*n|=1) :
    k=2 ∧ n=1 ∧ l=1 := by
  have h : k*n≥2*n := by nlinarith
  have j : k*n≥k := by nlinarith
  simp only [abs_eq (by decide : (0:ℤ)≤1)] at hl hr
  omega
def f (x y : ℝ) := x*(x+2)+4*(1-y^2)
def grA (x y : ℝ) := f x y+10*(x+4*(1+y))
def grB (x y : ℝ) := f x y+18*(x+4*(1-y))
def grG (x y : ℝ) := x^2-6*x-4*y^2+112*y-100
def grH (x y v : ℝ) := grA x y*(1+v)-grG x y*v
def grAD (x y : ℝ) := (65*grA x y*grB x y-76*grA x y*f x y+20*f x y*grG x y)/9
def grT (x y : ℝ) := x^3+104*x^2+x*(1748-4*y^2-320*y)+10888-8*y^2-640*y
theorem grsCancel (x y : ℝ) :
    grB x y*grG x y=grA x y*f x y-216*(x+6*(1-y))^2 := by
  unfold grB grG grA f; ring
theorem grsH1 (x y : ℝ) : grH x y (2/3)=x^2+24*x-4*y^2-8*y+140 := by
  unfold grH grA grG f; ring
theorem grsH5 (x y : ℝ) : grH x y (10/3)=x^2+72*x-4*y^2-200*y+524 := by
  unfold grH grA grG f; ring
theorem grsTimeFactor (x y : ℝ) :
    (x+2)*grAD x y-4*3900*x*(1-y^2)=f x y*grT x y := by
  unfold grAD grT grA grB grG f; ring
theorem grsLapse (x y : ℝ) (hx : 0≤x) (hy : y^2≤1) :
    -grT x y/((x+2)*Real.sqrt (grH x y (2/3)*grH x y (10/3)))<0 := by
  rw [grsH1, grsH5]
  have ht : 0 < grT x y := grsTime x y hx hy
  obtain ⟨h1,h5⟩ := grsWarp x y hx hy
  exact div_neg_of_neg_of_pos (neg_lt_zero.mpr ht) (by positivity)
theorem grsDet (x y : ℝ) (hx : 0≤x) (hy : y^2≤1) (hf : 0<f x y) : 0<grAD x y := by
  have ht : 0 < grT x y := grsTime x y hx hy
  have e := grsTimeFactor x y
  have r : 0≤4*3900*x*(1-y^2) := mul_nonneg (by positivity) (sub_nonneg.mpr hy)
  have w : 0<(x+2)*grAD x y := by linarith [mul_pos hf ht]
  exact pos_of_mul_pos_right w (by linarith)
theorem extremalBoundary (M D J : ℝ) (hm : M≠0) (hj : J≠0) :
    disc (kap M J (massQ 0 M D)) (spin M J (currentQ M D J))=0 := by
  rw [signedIdentity _ _ _ _ hm hj]; ring
theorem horizonExample : (4:ℝ)>0 ∧ (1:ℝ)^4-(1/2)^2>0 ∧
    (-1/4:ℝ)≠0 ∧ disc 0 0=0 := by norm_num [disc]
theorem timeCancel (x y b a B Y L w : ℝ) :
    let D:=x*(x+b)+a^2*(1-y^2)
    let U:=B*x+Y*y+L
    (x+b)*(D*(D+U)-w*x^2)-a^2*w*x*(1-y^2)=D*((x+b)*(D+U)-w*x) := by
  dsimp; ring
theorem angularMin (Y y : ℝ) (h : y^2≤1) : -|Y| ≤ Y*y := by
  have a : |y|≤1 := by nlinarith [sq_abs y]
  have b : |Y*y|≤|Y| := by rw [abs_mul]; simpa using mul_le_mul_of_nonneg_left a (abs_nonneg Y)
  exact (abs_le.mp b).1
theorem exterior (x y b a B Y L w : ℝ) (hx : 0≤x) (hy : y^2≤1) (hb : 0<b)
    (hB : 0<B) (hL : |Y| < L) (hw : 0<b*(b+B)+L-|Y|-w) :
    0<(x+b)*(x*(x+b)+a^2*(1-y^2)+B*x+Y*y+L)-w*x := by
  have h := angularMin Y y hy
  have hc : 0<b*(L+Y*y) := mul_pos hb (by linarith)
  have he : 0≤x*(b*(b+B)+L+Y*y-w) := mul_nonneg hx (by linarith)
  have hs : 0≤(x+b)*a^2*(1-y^2) := mul_nonneg (by positivity) (by linarith)
  linarith [show 0≤x^3 by positivity, show 0≤(2*b+B)*x^2 by positivity]
theorem grsPositiveRemainder (p q H u v : ℝ) (hp : 0<p) (hq : 0<q) (hH : 0<H)
    (hu : 0≤u) (hv : 0≤v) (link : q*(p-H)=H*(p+1)) :
    0<4*p*q*(1+u)*(1+v)-4*H*(p+1)*u*v := by
  rw [show 4*H*(p+1)*u*v=4*(H*(p+1))*u*v by ring, ← link]
  have e : 0<4*q*(p*(1+u+v)+H*u*v) := by positivity
  linarith
theorem dyonicMissingLabel (z q n : ℝ) (hz : 0<z) (hq : 0≤q) (hn : 0<n) (ht : q<1) :
    1-(1+2*z+(2+z)*q)/(2*(1-q)*n)<1 := by
  have : 0<1-q := by linarith
  exact sub_lt_self _ (by positivity)
theorem runningSurplus (Y B j h z R : ℝ) (hh : 0<h) (hj : j≠0)
    (hr : 0<R) (he : Y^2-4*B^2+4*j^2*h/3=z^2*R) :
    -1/3 ≤ (Y^2-4*B^2)/(4*j^2*h) := by
  rw [le_div_iff₀ (by positivity : 0<4*j^2*h)]
  linarith [show 0≤z^2*R by positivity]
theorem upperOptimal (e : ℝ) (h : 0<e) :
    ∃ p : ℕ, 2≤p ∧ 32/45-e < coeff (1/(p:ℝ)^2) := by
  obtain ⟨p,hp⟩ := exists_nat_gt (1/e+2)
  have ha : (2:ℝ)<p := by linarith [show 0<1/e by positivity]
  have h1 : (1:ℝ)/e < (p:ℝ)^2 := by nlinarith
  have h2 : (1:ℝ)/p^2 < e := by
    rw [div_lt_iff₀ (by positivity : (0:ℝ)<p^2)]
    rw [div_lt_iff₀ h] at h1
    linarith
  have h3 : 2<p := by exact_mod_cast ha
  refine ⟨p,h3.le,?_⟩
  unfold coeff
  nlinarith [sq_nonneg ((1:ℝ)/p^2)]
end Crown
