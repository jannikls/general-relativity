import Bridge
import SmallSpin
open Set Filter Topology
example : Icc (2675/6037:ℝ) (18700/37469) ∩ Ico (18700/37469:ℝ) 1 =
    {(18700/37469:ℝ)} := (Bridge.seam (a := (2675/6037:ℝ)) (b := (18700/37469:ℝ)) (by norm_num) (by norm_num)).2
example : Icc (2675/6037:ℝ) (18700/37469) ∪ Ico (18700/37469:ℝ) 1 =
    Ico (2675/6037:ℝ) 1 :=
  (Bridge.seam (a := (2675/6037:ℝ)) (b := (18700/37469:ℝ)) (by norm_num) (by norm_num)).1
example : NeBot (𝓝[<] (1:ℝ)) := inferInstance
example (O G P W : Bridge.Field) (h : Complete.Inputs G P W)
    (c : CapMatter.Inputs O G P W) (e : FiniteSpin.Inputs G Bridge.east)
    (w : FiniteSpin.Inputs G Bridge.west) (m : Bridge.Matter P W) :
    (∀ a ∈ Ico (2675/6037:ℝ) 1, ∀ θ ∈ Icc 0 (Real.pi/2),
      0.010339 ≤ G a θ + P a θ + W a θ ∧ 0.009387 ≤ G a θ + P a θ + 3*W a θ) ∧
    (∀ b : ℝ, ∀ᶠ a in 𝓝[<] (1:ℝ), ∀ θ ∈ Icc 0 (Real.pi/2),
      b < G a θ + P a θ + W a θ ∧ b < G a θ + P a θ + 3*W a θ) :=
  Bridge.combined h c e w m
