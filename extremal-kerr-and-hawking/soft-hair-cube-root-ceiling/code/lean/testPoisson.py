from pathlib import Path
import re
s=Path('lean/Poisson.lean').read_text()
cases={
'finite_ratio':('1.02508*r','1.02*r'),
'tail_charge':('loss ≤ 2*h','loss ≤ h'),
'residual':('≤ q :=','< q :='),
'barrier':('a < 1','a > 1'),
'blur_cancel':('b*d = 0','b*d = 1'),
'lower_component':('1.4163538 < C','1.42 < C'),
'upper_component':('C < 5.52106','C < 5.30'),
'enclosure':('3.89810','2.0'),
'finite_transfer':('1.41635 < r','1.41636 < r'),
'clock':('S^2 /','S^3 /'),
'exponent':('0.00594199','0.02'),
'green_cap':('t ≤ 2','t ≤ 1'),
'local_clock':(' - k ≤ L',' + k ≤ L'),
'sector_escape':('B < log','B > log'),
'uniform_entropy':('= log (n:ℝ)', '= 2 * log (n:ℝ)'),
'detection':('S*(L+k)', 'S*L'),
'variance_weight':('1/(s*n*d)', '1/(s*n*d^2)')}
out=['import Poisson','open Poisson Real']
for name,(a,b) in cases.items():
    part=re.search('^theorem '+name+r'\b.*?(?=\n\n)',s,re.M|re.S)[0]
    assert part.count(a)==1,(name,a)
    out+=['namespace Mut_'+name,part.replace(a,b),'#print axioms '+name,'end Mut_'+name,'']
assert Path('lean/NegPoisson.lean').read_text()==('\n'.join(out)+'\n')
