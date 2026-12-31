"""Generate changed statements with their original proofs for live Lean checks."""
from pathlib import Path
import re
s=Path("lean/Coupled.lean").read_text()
cases={
'tail_charge':('(l-a)*t*p','(l+a)*t*p'),
'binary_event':('-(B+log 2)','-(B-log 2)'),
'price_chords':('0.66624 < l','0.6663 < l'),
'scaled_price':('0.40662 < g','0.40670 < g'),
'round_mean':('= n+t','= n-t'),
'round_var':('= t*(1-t)','= t*(1+t)'),
'dense_saving':('0.18*','0.15*'),
'count_variance':('m*b-(m-v)','m*b+(m-v)'),
'sparse_saving':('= x^2','= x^3'),
'tangent':('≤ (max','< (max'),
'slab':('3.068 < H+x','3.07 < H+x'),
'dual_average':('3.068 ≤ ∑','3.07 ≤ ∑'),
'predictor':('*(p*L-a)','*(p*L+a)'),
'blur_cancel':('b*d = 0','b*d = 1'),
'barrier':('a < 1','a > 1'),
'gain_norm':('q-v^2','q+v^2'),
'gain_upgrade':('d^2 < q','d^2 > q'),
'bonus_identity':('b-p-t','b-p+t'),
'lower_component':('1.5379541 < C','1.537955 < C'),
'upper_component':('C < 4.65461','C < 4.44486'),
'envelope':('3.02651','1.5'),
'overlap':('≤ 2','≤ 1'),
'cancellation':('v^2 :=','v^2 + 1 :='),
'localization':('1.00000015','1.00000010'),
'finite_ratio':('1.00000040','1.00000039'),
'threshold':('S ≤ 4.65461*N','S ≤ 4.4*N'),
'kerr_clock':('f*S^2 /','S^2 /'),
'schwarzschild_clock':('S^2 /','S^3 /'),
'clock_exp':('≤ exp L','≥ exp L'),
'exponent':('13317','25000')}
out=['import Coupled','open Coupled Real']
assert set(cases)==set(re.findall('^theorem (\\w+)',s,re.M))
for name,(a,b) in cases.items():
 part=re.search('^theorem '+name+r'\b.*?(?=\n\n)',s,re.M|re.S)[0]
 assert part.count(a)==1,name
 out+=['namespace Mut_'+name,part.replace(a,b),'#print axioms '+name,'end Mut_'+name,'']
assert Path('lean/NegCoupled.lean').read_text()==('\n'.join(out)+'\n')
