"""Additional proof sensitivity checks and a repaired witness."""
from pathlib import Path
import re,sys
def sources(src):
    blocks={k:b for b,k in re.findall(r'^(theorem (\w+) .*?)(?=\n\n|\Z)',src,re.M|re.S)}
    tests={
        'inverseMode':('L n * ψ = 2 * source','(L n - L n) * ψ = 2 * source'),
        'indices':('= a+b+c+1','= a+b+c+2'),
        'hessian':('I+x*P/2','I-x*P/2'),
        'eeb':('L c*u+L a*w','-L c*u+L a*w'),
        'bbb':('L a*w-L c*u','L a*w+L c*u'),
        'moment':('((c:ℚ) *','(((c:ℚ)+1) *'),
        'chargeSlope':('48/5','48/7'),
        'spinReduction':('m/4','m/2'),
    }
    prefix='import Gyro\nnamespace Gyro\nnoncomputable section\nset_option maxHeartbeats 3000000\n'
    end='end\nend Gyro\n'
    other=blocks['inverseMode'].replace('inverseMode','alsoSolvable').replace('2 * source','3 * source').replace('2*source','3*source')
    witness=prefix+other+'\n#print axioms alsoSolvable\n'+end
    lines=prefix.splitlines(); owner={}
    for k,(a,b) in tests.items():
        stmt,proof=blocks[k].split(' := by\n',1)
        assert stmt.count(a)==1,k
        new=stmt.replace(a,b).replace('theorem '+k,'theorem extra_'+k)+' := by\n'+proof
        for line in new.splitlines():
            lines.append(line);owner[len(lines)]=k
    return witness,'\n'.join(lines)+'\n'+end,owner
if __name__=='__main__':
    w,m,_=sources(Path('Gyro.lean').read_text())
    Path('Witness.lean').write_text(w);Path('Extra.lean').write_text(m)
