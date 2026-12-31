"""Translate the human-readable operator and probe ledgers to Lean literals."""
if not __debug__:
    raise SystemExit("Verification requires Python assertions. Remove -O, -OO and PYTHONOPTIMIZE.")
from expanded import load, parse
from pathlib import Path
import json

def graph(x):
    def codes(t):return [8*i+j for i,j in parse(x[t])]
    return f"({codes('angle')}, {codes('square')})"

def ray(x):
    flag=str(x['chart']=='dual').lower()
    signs=list(map(int,x['hard_first_bits']))
    soft=[(tuple(u),tuple(v)) for u,v in json.loads(x['soft'])]
    return f"⟨{flag}, {signs}, {soft}, {x['c']}, {x['raw']}, {x['balanced']}⟩"

def group(ts):
    return '[\n    '+',\n    '.join(ts)+']' if ts else '[]'

def main():
    ops=load('operators')
    tags=load('probes')
    text="""import Geometry
import Characters
namespace W16
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192
"""
    blocks=[]
    for s in load('ranks'):
        m,b=s['m'],s['b']
        key=f'm{m}b{b}_'
        O=[t for t in ops if t['column'].startswith(key)]
        T=[t for t in tags if t['row'][2:].startswith(key)]
        fields=[group([graph(o) for o in O])]
        for typ in ('general','plane','added'):
            fields.append(group([ray(t) for t in T if t['kind']==typ]))
        val=',\n  '.join(fields)
        g=f'g_{m}_{b}'
        text+=f"\ndef {g} : Geometry := ⟨s_16_{m}_{b},\n  {val}⟩\n"
        blocks.append(g)
    text+='\ndef shapes : List Geometry := ['+', '.join(blocks)+']\n'
    text+="""
theorem geometry_covers : shapes.map Geometry.sector = w16 := by rfl

theorem geometry_valid : shapes.all admissible = true := by decide +kernel

theorem finite_data16 {s : Sector} (hs : s ∈ w16) :
    ∃ g ∈ shapes, g.sector = s ∧ admissible g = true := by
  rw [← geometry_covers] at hs
  obtain ⟨g,hg,e⟩ := List.mem_map.mp hs
  exact ⟨g,hg,e,List.all_eq_true.mp geometry_valid g hg⟩

theorem geometry_and_kernel16 (t : Test) (F : Type) [Field F] [CharZero F] :
    shapes.all admissible = true ∧ Function.Injective (evalAll F w16 t) :=
  ⟨geometry_valid, injective16 F t⟩

theorem weight16_certificate (F : Type) [Field F] [CharZero F] (t : Test) :
    (∀ s ∈ w16, (∃ g ∈ shapes, g.sector = s ∧ admissible g = true) ∧
      ((screen F s.n (columns s t)).rank : ℤ) = expected s) ∧
    rankSum F t w16 = 148 ∧ Function.Injective (evalAll F w16 t) := by
  refine ⟨?_, ?_, injective16 F t⟩
  · intro s hs
    exact ⟨finite_data16 hs, complete_rank F (List.mem_append.mpr (Or.inr hs) :
      s ∈ through16) t⟩
  · rw [sum_rank F all_16 t]
    decide +kernel

end W16
"""
    Path('lean/Inputs.lean').write_text(text)
if __name__=='__main__':main()
