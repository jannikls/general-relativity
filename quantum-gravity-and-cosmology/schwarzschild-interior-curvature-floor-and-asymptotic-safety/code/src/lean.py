"""Run in a temporary directory with Lean 4.37.1 and Mathlib on LEAN_PATH."""
import os,sys,re,subprocess
from pathlib import Path
assert __debug__
exe=[os.getenv('LEAN','lean')]
version=subprocess.check_output(exe+['--version'],text=True)
assert 'version 4.37.1,' in version
print(version)
s=Path('Proof.lean').read_text()
names=re.findall(r'^theorem (\w+)',s,re.M)
assert not re.search(r'\b(sorry|admit|axiom|native_decide|unsafe)\b',s)
def compile_one(name,s):
    Path(name+'.lean').write_text(s)
    return subprocess.run(exe+['-j2',name+'.lean'],text=True,capture_output=True,timeout=140)
p=compile_one('Proof',s+''.join('#print axioms CoreBounds.'+n+'\n' for n in names))
print(p.stdout,p.stderr)
if p.returncode or "warning:" in p.stdout or p.stderr:print(p.stdout,p.stderr,file=sys.stderr)
assert p.returncode==0 and 'sorry' not in p.stdout and not p.stderr
assert p.stdout.count('depends on axioms:')==len(names)
assert not any(w in p.stdout for w in ['warning:', 'error:'])
for n in names:assert "'CoreBounds."+n+"' depends on axioms: [propext, Classical.choice, Quot.sound]" in p.stdout
# Each mutant is the complete source with exactly one changed proposition.
changes=[
('squareFlux','4*(d^2 + r*e*b)','5*(d^2 + r*e*b)'),
('upperAtTurn','u ≤ 1 :=','u ≤ 1/2 :='),
('arcBudget',': -z ≤ w :=',': z ≤ w :='),
('noUpcrossing',': f b ≤ max (f a) 0 :=',': f b < max (f a) 0 :='),
('compareArc',': u b ≤ U b :=',': u b < U b :='),
('matchRadius','96*m^2 ≤','97*m^2 ≤'),
('hermitianDelay','= L^2-x^2-y^2','= L^2-x^2+y^2'),
('waldEinstein','(F-w*R/3)','(F-w*R/5)'),
('lawDefect','= (q-p)/2','= (q+p)/2'),
('requiredTemperature',': p = -5/3',': p = -4/3'),
('runningTuning',': q = 5/8',': q = 3/8'),
('spectralMismatch','(d-1)/d < 2','(d-1)/d > 2'),
('fixedEta',': eta = -2',': eta = -1'),
('boxThreshold','q < 5/3','q < 4/3'),
('coldBox','8*G^3','9*G^3'),
('coexistence','*u*u^3 = (8/3)','*u*u^3 = (7/3)'),
('logGrowth','k*(b-a) ≤ F b - F a','k*(b-a) < F b - F a'),
('fluxBarrier','F r ≤ 2*r^3','F r < 2*r^3'),
('sectionalCap','Real.sqrt 10 - 6','Real.sqrt 10 - 7'),
('delayCriterion','x^2+y^2 ≤ L^2','x^2+y^2 < L^2'),
('freeCoefficient','B < c*x^n','B < 0*c*x^n'),
('uniqueTrace','F b < F a','F b > F a'),
('scalarMass','(t/q-r)/3 < 0','(t/q-r)/3 > 0'),
('waldUnit','1-r/12','1+r/12'),
('sameCounts','B*y^3 <','B*y^3 >'),
('firstLawFloor','c*(b^2-a^2) ≤','c*(b^2-a^2) <'),
('arcDirection','-z + p - p^2 < 0','-z + p - p^2 > 0'),
('defectSlope','D*(w + p - p^2) ≤ 0','D*(w + p - p^2) < 0'),
('hiddenTrace','4 - 4*(n:ℝ) < 0','4 - 4*(n:ℝ) > 0'),
('tadpole','0 * a ≠ 2*a','0 * a = 2*a'),
('proxyGrowth','2 ≤ (2-p+q)','3 ≤ (2-p+q)'),
('canonicalObstruction','A*E^2/2 ≤','A*E^2/2 <'),
('entropySlope','2/(C*t) ≤','2/(C*t) <'),
]
assert sorted(names)==sorted(n for n,_,_ in changes)
for i,(n,old,new) in enumerate(changes):
    start=s.index('theorem '+n+' ')
    end=s.find('\ntheorem ',start)
    assert old in s[start:end] and s[start:end].count(old)==1,old
    tag='Mut'+str(i)
    p=compile_one(tag,s[:start]+s[start:end].replace(old,new)+s[end:])
    locs=[int(x) for x in re.findall(tag+r'\.lean:(\d+):\d+: error',p.stdout)]
    print('MUTATION',n,old,'->',new,'exit',p.returncode,flush=True)
    print(p.stdout,p.stderr)
    if not locs: print(p.stdout,p.stderr,file=sys.stderr)
    assert p.returncode==1 and not p.stderr and locs
    assert s[:start].count('\n')+1 <= min(locs) <= s[:end].count('\n')+1
print('PASS',len(names),'proofs',len(changes),'rejections')

