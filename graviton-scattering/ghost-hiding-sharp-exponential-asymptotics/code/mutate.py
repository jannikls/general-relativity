"""One independent binary per perturbation. Internal errors must be the intended ones."""
from pathlib import Path
import subprocess as sp
if not __debug__: raise RuntimeError('Enable Python assertions')
original=Path('bounds.cpp').read_text()
gold=Path('256.tsv').read_bytes()
cases=[
('grid below UV','1779914,101147','179914,101147','ordered UV'),
('duplicate nodes','h*(j+1-r)','h*((j==2?1:j)+1-r)','ordered UV'),
('wrong residue sign','R[j]=(0-2*L)','R[j]=(2*L)','sign'),
('wrong residue scale','R[j]=(0-2*L)','R[j]=(0-3*L)','partial fractions'),
('miss inverse branch','D0=(B+1/B)/2','D0=B/2','partial fractions'),
('wrong root bracket','A(1)/4,pi()/2','A(1)/4,A(1)/2','opposite signs'),
('weak root accuracy','j<prec-35','j<prec-100','root bits'),
('flip cut sign','A pref=sinh','A pref=0-sinh','mass or reconstruction'),
('wrong reconstruction','acb_mul_ui(out,out,3','acb_mul_ui(out,out,4','mass or reconstruction'),
('short tail cutoff','!pos(t-prec/4)','!pos(t-4)','cancellation'),
('zero trial','A(1)/2+sq(cosh','A(1)/2+0*sq(cosh','weak duality'),
('e integer overload proxy','A e=exp(A(1))','A e=2','Euler number'),
('wrong LIMIT','1/(8*pi()*e)','1/(9*pi()*e)','limit normalization'),
('wrong scaled dual','lo*sq(c)/exp','lo*c/exp','scaled dual'),
('omit cut absolute value','V=V+ab(term)','V=V+term','weak duality'),
('equivalent integer conversion','pref*V)/2','pref*V)/2.0', 'control'),
('change one-sided numerator','return sq(L+1)','return sq(L-1)','unit-power floor'),
('omit tail error','arb_add_error(p->x,tail.x);','(void)p;', 'mass or reconstruction'),
('reduce charge','loss=loss-R[j]','loss=loss-R[j]/2','unit')]
for label,old,new,expected in cases:
    assert original.count(old)==1,old
    Path('variant.cpp').write_text(original.replace(old,new))
    sp.run(['c++','-std=c++17','-O1','variant.cpp','-lflint','-lmpfr','-lgmp','-o','variant'],check=True)
    p=sp.run(['./variant','256'],capture_output=True,timeout=60)
    match=p.stdout==gold
    reason=p.stderr.decode().strip().splitlines()[-1]
    print(label,'exit',p.returncode,'same TSV',match,'diagnostic',reason)
    if expected=='control': assert p.returncode==0 and match
    else: assert p.returncode==2 and reason=='FAIL '+expected and not match
