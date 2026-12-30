"""Re-elaborate changed statements, requiring a proof diagnostic in that theorem."""
from pathlib import Path
import re, subprocess, hashlib
s=Path('NHKN.lean').read_text()
cases=[
('integral_formula','5+3*s^2','6+3*s^2'),
('weight_drop',' < (1+x)',' > (1+x)'),
('strict_area','StrictMonoOn','StrictAntiOn'),
('kerr_area','19/90','19/91'),
('rn_area','-241/45','-196/45'),
('rn_right','-196/45','-241/45'),
('jump','singlet+1','singlet-1'),
('rn_free','2*x^5/5','3*x^5/5'),
('rn_shift_id','^2/8','^2/9'),
('rn_shift','-2*β','-4*β'),
('kerr_shift','= 0','= β'),
('scalar_drop','= 0 :=','= α :='),
('rn_minors','0 < p^2-c','0 > p^2-c'),
('rn_poly','c^2-2','c^2+2'),
('rn_positive','0 < c+1/4','0 < c-1/4'),
('rn_exclude','+p^2-c','-p^2-c'),
('charge_gap','(1:ℝ)/4','(1:ℝ)/3'),
('efimov','Real.exp (Real.pi/ν)','Real.exp (2*Real.pi/ν)'),
('temp_ratio','ε/η','η/ε'),
('ratio_limit','𝓝 (Real.exp (Real.pi/ν))','𝓝 (Real.exp (2*Real.pi/ν))')]
assert not re.search(r'\b(sorry|admit|native_decide|axiom|unsafe)\b',s)
print('SOURCE',hashlib.sha256(s.encode()).hexdigest(),flush=True)
prefix="import NHKN\nopen Set Filter Topology NHKN\nset_option maxHeartbeats 800000\n"
control=prefix
for name,a,b in cases:
    start=s.index('theorem '+name+' ')
    control+=s[start:s.index('\n\n',start)].replace('theorem '+name,'theorem control_'+name)+'\n'
Path('Control.lean').write_text(control)
subprocess.run(['lean','-j2','Control.lean'],check=True)
Path('Control.lean').unlink()
print('BASELINES',len(cases),flush=True)
for name,a,b in cases:
    start=s.index('theorem '+name+' ')
    end=s.index('\n\n',start)
    chunk=s[start:end]
    assert chunk.count(a)>=1,(name,a)
    # Reuse the compiled baseline for dependencies, with distinct theorem names.
    changed='import NHKN\nopen Set Filter Topology NHKN\nset_option maxHeartbeats 800000\n'+chunk.replace(a,b,1).replace('theorem '+name,'theorem mutant')+'\n'
    f=Path('Mutant.lean')
    f.write_text(changed)
    run=subprocess.run(['lean','-j2',str(f)],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=120)
    f.unlink()
    log=run.stdout
    if run.returncode!=1 or not re.search(r'Mutant.lean:(?:[4-9]|[1-9]\d+):\d+: error',log) or re.search('unknown identifier|unknown constant|unexpected token|maximum heartbeats|stack overflow|unknown module|interrupted',log,re.I):
        raise SystemExit(name+' invalid control\n'+log)
    print('REJECT',name,a,'=>',b, next(l for l in log.splitlines() if 'error' in l),flush=True)
print('REJECTED',len(cases),'OF',len(cases))
