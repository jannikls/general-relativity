"""Generate twin Lean files, then identify the rejected proof by its source span."""
if not __debug__:
    raise SystemExit('Certificate checks require Python without -O or -OO')
import re,sys,pathlib
from pathlib import Path
mods={'KNRem':'KNRem','Slopes':'Drift','Thermal':'Thermal','Window':'Window','Moments':'Fold','Limit':'Limits'}
names={}
for mod,ns in mods.items():
    text=Path(mod+'.lean').read_text()
    assert not re.search(r'\b(sorry|axiom|admit|unsafe|native_decide)\b',text)
    for m in re.finditer(r'^theorem (\w+)\b',text,re.M):
        name=m.group(1)
        source=text[m.start():].split('\n\n')[0]
        source=re.split(r'\n(?:theorem |end |noncomputable |variable |/--|--)',source)[0].rstrip()
        assert name not in names
        names[name]=(ns,source)
targets=[]
def add(name,before,after):
    ns,s=names[name]
    pre,proof=s.split(':=',1)
    assert before in pre,(name,before,pre)
    altered=pre.replace(before,after,1)+':='+proof
    targets.append((name,s,altered,before,after))
for sector in ('pole','equator','mean','nu'):
    add(sector+'_endpoints',' < 0 ∧',' > 0 ∧')
    add(sector+'_alpha_slope',' < -',' > -')
    add(sector+'_lambda_slope',' < -',' > -')
    add(sector+'_numerator',' < -',' > -')
for tag,old,new in [('first_mean','1019','1018'),('first_pole','9487','9488'),('first_equator','9833','9834'),
                    ('leading_mean','1457','1456'),('leading_pole','1271','1272'),('leading_equator','1829','1828')]:
    add(tag,old,new)
add('pole_first','1031/810','1032/810')
add('equator_first','3679/11340','3678/11340')
add('no_quartic','4/5','3/5')
add('monomial','k+5/2','k+3/2')
add('variation','5/2*x','3/2*x')
add('horizon_difference','4*π*d','2*π*d')
add('covariance_expand','2*c+h','c+h')
add('denominator','3/4','4/5')
add('shrinking_gap','1/4','1/5')
add('scalar_witness','4/3:ℝ','5/3:ℝ')
add('eta_small','≤ 2*a','≤ 1*a')
add('eta_square','≤ 2*x','≤ 1*x')
add('jacpos','0 < jac','0 > jac')
add('jacsq','3*a^4','2*a^4')
add('first_lower','2612/100','2600/100')
add('first_upper','483/100','484/100')
add('edge_value','7/100000','8/100000')
add('edge_square','7073:ℝ','7072:ℝ')
add('ray69','4761','4762')
add('uniform','2932/100','1/100')
add('bipolar69','0 < gp','0 > gp')
add('rounded_positive','0 < ge','0 > ge')
add('rounded_negative',' < 0',' > 0')
add('sharp_order','8*d','80*d')
add('signed','875/100','3875/100')
add('strict_separation',': a < b',': b < a')
add('bipolar_ray','0 < gp','0 > gp')
add('remainder_uniform','40*d','1*d')
add('log_two_hundred','53269','43269')
add('massive_mode_negative','≤ 0','≥ 0')
add('magnetic_sign','d^10*(F + C*d) < 0','d^10*(F + C*d) > 0')
imports='import Window\nimport Thermal\nimport Moments\n'
spans=[]
def twins(which):
    t=imports+'''open KNRem Thermal Window Drift Real Fold
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192
variable {gp ge : ℝ → ℝ → ℝ}
namespace Test
'''
    for n,a,b,x,y in targets:
        start=t.count('\n')+1
        snippet=[a,b][which].replace('theorem '+n,'theorem test_'+n,1)
        t+=snippet+'\n\n'
        end=t.count('\n')-1
        if which:spans.append((n,start,end,x,y))
    return t+'end Test\n'
ctrl,mut=twins(0),twins(1)
ax='import Limit\n'+imports+''.join(f'#print axioms {ns}.{n}\n' for n,(ns,_) in names.items())
if len(sys.argv)==1:
    for s,t in [('Controls',ctrl),('Negative',mut),('Axioms',ax)]:Path(s+'.lean').write_text(t)
    Path('mutation-map.tsv').write_text(''.join(f'{n}\t{a}\t{b}\t{x}\t{y}\n' for n,a,b,x,y in spans))
else:
    for s,t in [('Controls',ctrl),('Negative',mut),('Axioms',ax)]:assert Path(s+'.lean').read_text()==t
    assert Path('mutation-map.tsv').read_text()==''.join(f'{n}\t{a}\t{b}\t{x}\t{y}\n' for n,a,b,x,y in spans)
    log=Path('negative.log').read_text()
    positive=Path('controls.log').read_text()
    assert 'error:' not in positive and 'CONTROLS_EXIT=0' in positive
    assert 'NEGATIVE_EXIT=1' in log
    errs=re.findall(r'Negative.lean:(\d+):\d+: error: (.*)',log)
    assert not any(w in log.lower() for w in ['unknown identifier','unknown constant','unexpected token','timeout','recursion depth','kernel exception','invalid field','maximum heartbeats','declaration uses'])
    for n,a,b,x,y in spans:
        rows=[(int(i),s) for i,s in errs if a<=int(i)<=b]
        assert rows,(n,a,b)
        print(n,a,b,repr(x),'->',repr(y),len(rows),'error(s)',rows[0][1][:110])
    assert all(any(a<=int(i)<=b for _,a,b,_,_ in spans) for i,_ in errs)
    axlog=Path('axioms.log').read_text().replace('\n',' ')
    assert 'AXIOMS_EXIT=0' in axlog and 'sorryAx' not in axlog
    for name,(ns,_) in names.items():
        hit=re.search("'"+ns+r'\.'+name+r"' (?:depends on axioms: \[([^\]]*)\]|does not depend on any axioms)",axlog)
        assert hit,name
        if hit[1]:assert set(x.strip() for x in hit[1].split(','))<={'propext','Classical.choice','Quot.sound'},hit[1]
    print('theorems',len(names),'new',sum(ns!='KNRem' for ns,_ in names.values()),'positive controls',len(spans),'rejected mutated targets',len(spans),'checks OK')
