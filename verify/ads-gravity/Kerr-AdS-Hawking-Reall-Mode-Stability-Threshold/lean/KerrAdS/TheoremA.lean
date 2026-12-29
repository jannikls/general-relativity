module
public import KerrAdS.Profile

/-! Stationary exclusion in separated, regular-singular variables. -/
@[expose] public section
noncomputable section
namespace KerrAdS
open Set

structure Matches (p n : Wave) : Prop where
  valf : p.f 0 = n.f 0
  valg : p.g 0 = n.g 0
  derf : p.df 0 = -n.df 0
  derg : p.dg 0 = -n.dg 0

/-- The plus field and both horizon jets are recovered from one and the
same function. No two-jet hypothesis or conditional extension is an input.
The minus field needs only its regular trace and its real radial potential. -/
theorem separatedA {a q R t L : ℝ} {w : Profile} {s n : Wave} (h : HR a q)
    (hR : 0 < R) (hq : R^2 = q) (m : ℕ) (hs : t = sync a q m)
    (ang : ∀ u ∈ Ioo (-1:ℝ) 1, SolvesAt s (B a) (Vang a m t u-L) 0 u)
    (reg : RegularPolar a m s) (nz : ∃ u ∈ Ioo (-1:ℝ) 1, Live s u)
    (plus : Profile.Ingoing a q R t L w)
    (minus : RadialODE a q t L n) (tn : Regular n (F a q) 0 1)
    (hn : Vanishes n 1) (bc : Matches (Profile.wave a q R t w) n) :
    ¬ ∃ x ∈ Ioo (0:ℝ) 1, Live (Profile.wave a q R t w) x ∨ Live n x := by
  obtain ⟨e₀,e₁⟩ := Profile.horizon_rows plus
  apply regularExclusion h hR hq m hs ang reg nz (Profile.ode h hq plus) minus e₀ e₁
  intro h₀ h₁
  refine ⟨Profile.traces h plus h₀ h₁,tn,?_,hn,bc.valf,bc.valg,bc.derf,bc.derg⟩
  simp [Vanishes,Profile.wave,Profile.val,horizon_F]

end KerrAdS
