"""Compile genuine, single-edit Lean mutants against the live imported modules."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import re,subprocess,hashlib
s=Path('Bridge.lean').read_text()
r=re.search(r'⟨⟨([0-9, ]+)⟩',s)
x=list(map(int,r[1].split(',')))
g=re.search('theorem arithmetic : tiles ([0-9]+)',s)
cases=[]
for i in range(8):
    y=x[:];y[i]+=1
    cases.append((r[0],r[0].replace(r[1],', '.join(map(str,y)))))
z=re.search(r'    \[\(([0-9]+), ([0-9]+)\)',s)
cases.extend([(z[0],f'    [(0, {z[2]})'),(z[0],f'    [({z[1]}, 99999999)'),
             (g[0],g[0].replace(g[1],str(int(g[1])+1))),
             ('10800000 12000000 rows','10800001 12000000 rows'),
             ('10800000 12000000 rows','10800000 12000001 rows'),
             ('sizes : rows.length = 10','sizes : rows.length = 9'),
             ('Previous.rows.length = 10','Previous.rows.length = 9'),
             ('Middle.rows.length = 8','Middle.rows.length = 7'),
             ('cells.length = 8','cells.length = 7'),
             ('HalfSpin.entire.length = 270','HalfSpin.entire.length = 271'),
             ('Endpoint.capRows.length = 4','Endpoint.capRows.length = 3'),
             ('length = 310','length = 309'),
             ('= 25/37','= 26/37'),('471/13949','472/13949'),('= 1/111 ∧','= 1/110 ∧'),
             ('∪ Ico (135/377:ℝ) 1','∪ Ico (136/377:ℝ) 1'),
             ('∪ Ico (1300/1301:ℝ) 1','∪ Ico (1300/1301:ℝ) (9999/10000)'),
             ('∀ a ∈ Ico (12/37:ℝ) 1, ∀ θ ∈ Icc 0 (Real.pi/2)','∀ a ∈ Icc (12/37:ℝ) 1, ∀ θ ∈ Icc 0 (Real.pi/2)'),
             ('∧ 0.013296 ≤ C a θ := by\n  intro a ha θ ht\n  have pos','∧ 0.013297 ≤ C a θ := by\n  intro a ha θ ht\n  have pos'),
             ('∀ a ∈ Icc (12/37:ℝ) (135/377)','∀ a ∈ Icc (11/37:ℝ) (135/377)'),
             ('∀ a ∈ Icc (12/37:ℝ) (135/377)','∀ a ∈ Icc (12/37:ℝ) (136/377)'),
             ('C a θ = C a (Real.pi - θ)','C a θ = C a (Real.pi + θ)')])
def test(pair):
    i,(a,b)=pair
    assert a!=b and s.count(a)==1,(a,s.count(a))
    f='Mut%02d.lean'%i
    t=s.replace(a,b)
    Path(f).write_text(t)
    p=subprocess.run(['lean',f],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    err=[ln for ln in p.stdout.splitlines() if re.match(f+r':\d+:\d+: error:',ln)]
    assert p.returncode==1 and err and not any(z in p.stdout.lower() for z in ('timeout','stack overflow','unknown module','out of memory','unknown identifier','unexpected token','heartbeat','failed to synthesize')), (i,p.stdout[:1500])
    return f'MUTANT_REJECTED {i} {hashlib.sha256(t.encode()).hexdigest()} {a!r} -> {b!r} {err[0]}'
with ThreadPoolExecutor(6) as pool:
    for m in pool.map(test,enumerate(cases)):print(m,flush=True)
