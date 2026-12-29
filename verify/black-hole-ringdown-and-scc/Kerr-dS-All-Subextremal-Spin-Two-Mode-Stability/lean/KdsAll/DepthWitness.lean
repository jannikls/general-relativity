module

public import GRLean

@[expose] public section

open GRLean GRLean.Compiler
set_option maxHeartbeats 8000000
set_option maxRecDepth 8192

namespace Replay.Depth.J0

def domain : QInterval := ⟨(1/8), 1, by decide +kernel⟩
def num : List ℚ := [0, 0, 0, 52, 1239, 19528, 0, 0]
def den : List ℚ := [1]
def cert : CertTree := (.leaf .horner 1)

theorem checked : ratioCheck num den domain cert = true := by decide +kernel

theorem sound : ∀ x : ℝ, domain.Mem x →
    0 < polyEval den x ∧ 0 < polyEval num x / polyEval den x :=
  ratio_sound checked

end Replay.Depth.J0

namespace Replay.Depth.J1

def domain : QInterval := ⟨(1/8), 1, by decide +kernel⟩
def num : List ℚ := [0, 0, 0, 0, 0, 32025, 5924, 160]
def den : List ℚ := [1]
def cert : CertTree := (.leaf .horner 1)

theorem checked : ratioCheck num den domain cert = true := by decide +kernel

theorem sound : ∀ x : ℝ, domain.Mem x →
    0 < polyEval den x ∧ 0 < polyEval num x / polyEval den x :=
  ratio_sound checked

end Replay.Depth.J1

namespace Replay.Depth.J2

def domain : QInterval := ⟨(1/8), 1, by decide +kernel⟩
def num : List ℚ := [0, 0, 0, 42, 908, 19341, 27796, 32]
def den : List ℚ := [1]
def cert : CertTree := (.leaf .horner 1)

theorem checked : ratioCheck num den domain cert = true := by decide +kernel

theorem sound : ∀ x : ℝ, domain.Mem x →
    0 < polyEval den x ∧ 0 < polyEval num x / polyEval den x :=
  ratio_sound checked

end Replay.Depth.J2
