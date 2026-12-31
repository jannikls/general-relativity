import Scale
import Reversal
noncomputable section
namespace Focusing
open Set Filter Topology MeasureTheory

def prop_opticalIdentity {θ R S : ℝ → ℝ} (_ht : Continuous θ)
    (_hr : Continuous R) (_hs : Continuous S)
    (_hd : ∀ s ∈ Icc (0:ℝ) (8/3), HasDerivAt θ (-(θ s)^2/2-S s-R s) s) : Prop := 
    (∫ s in (0:ℝ)..8/3, -(f s)^2 * R s) =
      -θ 0-1/2+(∫ s in (0:ℝ)..8/3, defect θ S s) 
def prop_rayBound {θ R S : ℝ → ℝ} (_ht : Continuous θ)
    (_hr : Continuous R) (_hs : Continuous S) (_h0 : θ 0 < -3/2)
    (_hd : ∀ s ∈ Icc (0:ℝ) (8/3), 0 ≤ S s ∧ HasDerivAt θ (-(θ s)^2/2-S s-R s) s) : Prop := 
    1 < ∫ s in (0:ℝ)..8/3, -(f s)^2 * R s 
def prop_strictAverage {α : Type*} [MeasurableSpace α] {μ : Measure α}
    [IsProbabilityMeasure μ] {a : ℝ} {Y : α → ℝ}
    (_hi : Integrable Y μ) (_hl : ∀ u, a < Y u) : Prop := 
    a + 1 < ∫ u, Y u ∂μ 
def prop_qeiToRicci {α : Type*} [MeasurableSpace α] {μ : Measure α}
    {C T R : α → ℝ} {N : ℕ} {g Q : ℝ} (_hg : 0 ≤ g)
    (_hi : Integrable C μ) (_hj : Integrable T μ) (_hc : ∀ u, 0 ≤ C u)
    (_he : ∀ u, R u = 8*Real.pi*g*(C u+T u))
    (_hq : -(N:ℝ)*Q ≤ ∫ u, T u ∂μ) : Prop := 
    -(4*Real.pi*N*g)*Q ≤ ∫ u, R u ∂μ 
def prop_averagedNoGo {α : Type*} [MeasurableSpace α] {μ : Measure α}
    [IsProbabilityMeasure μ] {θ R S : α → ℝ → ℝ} {Q : ℝ → ℝ} {N : ℕ} {g : ℝ}
    (_hc : ∀ u, Continuous (θ u) ∧ Continuous (R u) ∧ Continuous (S u))
    (_h0 : ∀ u, θ u 0 < -3/2)
    (_hd : ∀ u, ∀ s ∈ Icc (0:ℝ) (8/3), 0 ≤ S u s ∧
      HasDerivAt (θ u) (-(θ u s)^2/2-S u s-R u s) s)
    (_hi : Integrable (fun z : ℝ × α => -(f z.1)^2 * R z.2 z.1)
      ((volume.restrict (Ioc 0 (8/3))).prod μ))
    (_hj : IntervalIntegrable (fun s => (f s)^2 * Q s) volume 0 (8/3))
    (_hl : ∀ s ∈ Icc (0:ℝ) (8/3), -(8*Real.pi*N*g)*Q s ≤ ∫ u, R u s ∂μ) : Prop := 
    1 < 8*Real.pi*N*g*cost Q 
def prop_constantCost (q : ℝ) : Prop :=  cost (fun _ => q) = 7/9*q 
def prop_tubeThreshold {N : ℕ} {g q : ℝ}
    (_h : 3/4 < 8*Real.pi*N*g*cost (fun _ => q)) : Prop := 
    28/(256*Real.pi) < N*g*q 
def prop_qStarBound {E : Set ℝ} {N : ℕ} {g : ℝ} (_hg : 0 < N*g)
    (_hne : E.Nonempty) (_h : ∀ q ∈ E, 3/4 < 8*Real.pi*N*g*cost (fun _ => q)) : Prop := 
    27/(256*Real.pi) < N*g*sInf E 
def prop_scaleReduction {Q : ℝ → ℝ} {M d g : ℝ} {N : ℕ}
    (_hg : 0 ≤ g) (_hm : 0 < M) (_hd : 0 < d)
    (_h : 3/4 < 8*Real.pi*N*g*cost Q) (_hc : cost Q ≤ 8/9*M/d) : Prop := 
    2*floorK*d/M < N*g 
def prop_fourthScale {Q : ℝ → ℝ} {C r g : ℝ} {N : ℕ}
    (_hg : 0 ≤ g) (_hc : 0 < C) (_hr : 0 < r)
    (_h : 3/4 < 8*Real.pi*N*g*cost Q) (_hu : cost Q ≤ 8/9*C/r^4) : Prop := 
    floorK*r^3/C < N*g 
def prop_logScale {Q : ℝ → ℝ} {C r g : ℝ} {N : ℕ}
    (_hg : 0 ≤ g) (_hc : 0 < C) (_hr : 0 < r) (_h1 : r ≤ 1)
    (_h : 3/4 < 8*Real.pi*N*g*cost Q)
    (_hu : cost Q ≤ 8/9*(C*(1+Real.log (1/r)))/r^2) : Prop := 
    floorK*r/(C*(1+Real.log (1/r))) < N*g 
def prop_speciesScale {Q : ℝ → ℝ} {C r g : ℝ} {N : ℕ}
    (_hg : 0 ≤ g) (_hc : 0 < C) (_hr : 0 < r)
    (_h : 3/4 < 8*Real.pi*N*g*cost Q) (_hu : cost Q ≤ 8/9*C/r^2) : Prop := 
    floorK*r/C < N*g 
def prop_quarterTest {r C x : ℝ} (_hc : 0 < C) (_hr : 0 < r)
    (_h : floorK*r^2/C < x) (_h4 : x ≤ r^4) : Prop := 
    2*(floorK/C)^2 < x 
def prop_quarterTestLog {r C x : ℝ} (_hc : 0 < C) (_hr : 0 < r) (_h1 : r ≤ 1)
    (_h : floorK*r^2/(C*(1+Real.log (1/r))) < x) (_h4 : x ≤ r^4) : Prop := 
    2*(floorK/C)^4 < x 
def prop_annuliExact {r : ℝ} (_hr : 0 < r) (n : ℕ) : Prop := 
    annuli r n = 2/r^2 - 1/(2^n*r^2) 
def prop_annuliBound {r : ℝ} (_hr : 0 < r) (n : ℕ) : Prop := 
    annuli r n < 1/r^2 
def prop_logBound {r : ℝ} (_hr : 0 < r) : Prop := 
    (1+Real.log (1/r))/r ≤ 1/r 
def prop_speciesFromPieces {Q : ℝ → ℝ} {A B D r g : ℝ} {N n : ℕ}
    (_hg : 0 ≤ g) (_hp : 0 < A+2*B+D) (_hb : 0 ≤ B) (_hd : 0 ≤ D) (_hr : 0 < r)
    (_h : 3/4 < 8*Real.pi*N*g*cost Q)
    (_hu : cost Q ≤ 8/9*(A/r^2+B*annuli r n+D*((1+Real.log (1/r))/r))) : Prop := 
    floorK*r^2/(A+B+D) < N*g 
def prop_affineImpulse {v R Ric : ℝ → ℝ} {a b : ℝ} (_hab : a ≤ b)
    (_hr : Continuous R) (_hi : Continuous Ric)
    (_hd : ∀ t ∈ Icc a b, HasDerivAt v (-(R t*Ric t)/2) t) : Prop := 
    -weighted a b R Ric = v b-v a 
def prop_weightedReversal {v R Ric : ℝ → ℝ} {a b : ℝ} (_hab : a ≤ b)
    (_hr : Continuous R) (_hi : Continuous Ric) (_ha : v a < 0)
    (_hd : ∀ t ∈ Icc a b, HasDerivAt v (-(R t*Ric t)/2) t) : Prop := 
    0 < v b ↔ 3*|v a| < -weighted a b R Ric 
def prop_coupledSplit {R Ric C T : ℝ → ℝ} {a b G : ℝ} (_hab : a ≤ b)
    (_hr : Continuous R) (_hc : Continuous C) (_ht : Continuous T)
    (_he : ∀ t ∈ Icc a b, Ric t = 8*Real.pi*G*(C t+T t)) : Prop := 
    weighted a b R Ric = 8*Real.pi*G*(weighted a b R C - weighted a b R T) 
def prop_quantumReversal {v R Ric C T : ℝ → ℝ} {a b G : ℝ}
    (_hab : a ≤ b) (_hg : 0 < G) (_hr : Continuous R) (_hi : Continuous Ric)
    (_hc : Continuous C) (_ht : Continuous T) (_ha : v a < 0)
    (_hd : ∀ t ∈ Icc a b, HasDerivAt v (-(R t*Ric t)/2) t)
    (_he : ∀ t ∈ Icc a b, Ric t = 8*Real.pi*G*(C t+T t)) : Prop := 
    0 < v b ↔ |v a|/(3*Real.pi*G) + weighted a b R C < -weighted a b R T 
def prop_necFloor {v R Ric C T : ℝ → ℝ} {a b G : ℝ}
    (_hab : a ≤ b) (_hg : 0 < G) (_hr : Continuous R) (_hi : Continuous Ric)
    (_hc : Continuous C) (_ht : Continuous T) (_ha : v a < 0) (_hb : 0 < v b)
    (_hp : ∀ t ∈ Icc a b, 0 < R t ∧ 0 ≤ C t)
    (_hd : ∀ t ∈ Icc a b, HasDerivAt v (-(R t*Ric t)/2) t)
    (_he : ∀ t ∈ Icc a b, Ric t = 8*Real.pi*G*(C t+T t)) : Prop := 
    |v a|/(3*Real.pi*G) < -weighted a b R T 
def prop_noClassicalReversal {v R Ric : ℝ → ℝ} {a b : ℝ} (_hab : a ≤ b)
    (_hr : Continuous R) (_hi : Continuous Ric) (_ha : v a < 0)
    (_hp : ∀ t ∈ Icc a b, 0 < R t ∧ 0 ≤ Ric t)
    (_hd : ∀ t ∈ Icc a b, HasDerivAt v (-(R t*Ric t)/2) t) : Prop := 
    v b < v a ∧ v b < 0 
end Focusing
