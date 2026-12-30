"""Generate exact integer mode tables for Lean, and compare the initial endpoint data."""
from pathlib import Path
import csv
from fractions import Fraction
import sys

HERE = Path(__file__).resolve().parent

SPINS = [90,95,99]
STOPS = {90:30,95:20,99:10}
ANGLES = {90:60,95:45,99:30}

def require(ok, msg):
    if not ok:
        raise ValueError(msg)

def read():
    out = {}
    expect = {(s,l,m,t) for s in SPINS for l in range(6,STOPS[s]+1)
                for m in range(-l,l+1)
                if (l <= 10 and ((l-m)%2==0 or l-m==1)) or (l>10 and m==l)
                for t in (0,30,45,60,90)}
    with (HERE/'data/modes.tsv').open() as src:
        for row in csv.DictReader(src,delimiter='\t'):
            key = (int(row['spin'].split('.')[1]),int(row['ell']),int(row['m']),int(row['degrees']))
            require(key in expect,('unexpected key',key))
            expect.remove(key)
            x,y = (Fraction(row[c])*10**23 for c in ('lower','upper'))
            require(x<=y and x.denominator==y.denominator==1,key)
            out[key] = int(x)
    require(not expect, ('missing',expect))
    return out

def generate(rows):
    source = """module
public import Loss

@[expose] public section
open Real MeasureTheory Set Filter Topology
open Complex (normSq)
open scoped ComplexConjugate Matrix
noncomputable section
namespace FluxCore

/- Exact signed lower endpoints in units of 10^(-23), indexed by
   degree l and by m+l. Only |m| ≤ l is used. -/
"""
    for which in ['E','T']:
        for s in SPINS:
            angle = 90 if which=='E' else ANGLES[s]
            source += f'def rows{which}{s} (l : ℕ) (m : ℤ) : ℤ :=\n  match l with\n'
            for l in range(6,STOPS[s]+1):
                source += f'  | {l} => match (m + (l : ℤ)).toNat with\n'
                for m in range(-l,l+1):
                    if (s,l,m,angle) in rows:
                        source += f'    | {l+m} => {rows[s,l,m,angle]}\n'
                source += '    | _ => 0\n'
            source += '  | _ => 0\n\n'
        source += f'def rows{which} : Spin → ℕ → ℤ → ℤ\n'
        for s in SPINS:
            source += f'  | .a{s} => rows{which}{s}\n'
        source += '\n'
        for s in SPINS:
            angle = 90 if which=='E' else ANGLES[s]
            total = sum(v for (i,l,m,t),v in rows.items() if t==angle and i==s)
            source += f'theorem sum{which}{s} : integerTotal .a{s} (rows{which} .a{s}) = {total} := by\n'
            source += '  decide +kernel\n\n'
    source += """theorem data_budget (s : Spin) :
    -tolerance s < (integerTotal s (rowsE s) : ℝ)/10^23 - equatorCost s ∧
    0 < initialSample s + (integerTotal s (rowsT s) : ℝ)/10^23 - sampleCost s := by
  cases s
  · rw [sumE90, sumT90]
    norm_num [tolerance, equatorCost, initialSample, sampleCost]
  · rw [sumE95, sumT95]
    norm_num [tolerance, equatorCost, initialSample, sampleCost]
  · rw [sumE99, sumT99]
    norm_num [tolerance, equatorCost, initialSample, sampleCost]

theorem three_spins (f : Spin → Modes) (g : Spin → Envelope)
    (h : ∀ s, Inputs s (f s) (g s) (rowsE s) (rowsT s)) :
    ∀ s, Conclusion s (f s) := by
  intro s
  exact all_degrees s (f s) (g s) (rowsE s) (rowsT s) (h s)
    (data_budget s).1 (data_budget s).2

def boundRB : Spin → ℝ
  | .a90 => 1209163369/10^13
  | .a95 => 262849644/10^13
  | .a99 => 18937354/10^13

def boundE : Spin → ℝ
  | .a90 => 1432775450/10^13
  | .a95 => 569123885/10^13
  | .a99 => 163794024/10^13

def boundT : Spin → ℝ
  | .a90 => 85559115/10^13
  | .a95 => 21142161/10^13
  | .a99 => 6836391/10^13

theorem data_floor (s : Spin) :
    boundRB s < (integerTotal s (rowsE s) : ℝ)/10^23 - equatorCost s ∧
    boundE s < lowEquator s + (integerTotal s (rowsE s) : ℝ)/10^23 - equatorCost s ∧
    boundT s < initialSample s + (integerTotal s (rowsT s) : ℝ)/10^23 - sampleCost s := by
  cases s
  · rw [sumE90, sumT90]
    norm_num [lowEquator, equatorCost, initialSample, sampleCost, boundE, boundT, boundRB]
  · rw [sumE95, sumT95]
    norm_num [lowEquator, equatorCost, initialSample, sampleCost, boundE, boundT, boundRB]
  · rw [sumE99, sumT99]
    norm_num [lowEquator, equatorCost, initialSample, sampleCost, boundE, boundT, boundRB]

theorem numerical_limits (s : Spin) (f : Modes) (g : Envelope)
    (h : Inputs s f g (rowsE s) (rowsT s)) :
    total f 0 ≤ upperPole s ∧ boundRB s < RB s f ∧ boundE s < total f (π/2) ∧
      boundT s < total f (surface s) := by
  have he := panel_reduce _ _ _ _ h.rowsE
  have ht := panel_reduce _ _ _ _ h.rowsT
  have ha : π/2 ∈ band := ⟨by positivity, le_rfl⟩
  obtain ⟨hr, hq, hs⟩ := data_floor s
  refine ⟨h.pole, ?_, ?_, ?_⟩
  · linarith only [hr, he, h.capE, narrow_charged s f g h.dom h.parity]
  · linarith only [hq, he, h.capE, h.lowE, full_charged s f g h.dom _ ha]
  · linarith only [hs, ht, h.capT, h.lowT, full_charged s f g h.dom _ (sample_band s).1]

theorem focusing_contrast (s : Spin) (f : Modes) (g : Envelope)
    (h : Inputs s f g (rowsE s) (rowsT s)) (θ S C : ℝ) (hc : 0 < C) :
    C * (boundE s - upperPole s) <
      ray θ S C (total f 0) - ray θ S C (total f (π/2)) := by
  obtain ⟨hp, _, he, _⟩ := numerical_limits s f g h
  have hm := mul_lt_mul_of_pos_left
    (show boundE s - upperPole s < total f (π/2) - total f 0 by linarith) hc
  unfold ray
  linarith

end FluxCore
"""
    return source

def check(write=False):

    rows = read()
    src = generate(rows)
    file = HERE/'lean'/'BandData.lean'
    if write:
        file.write_text(src)
    require(file.read_text()==src, 'Lean mode tables')
    print(f'PASS signed degree and azimuth coverage for {len(rows)//5} panel labels, initial control endpoints')

if __name__=='__main__':
    check(sys.argv[1:]==['--write'])
