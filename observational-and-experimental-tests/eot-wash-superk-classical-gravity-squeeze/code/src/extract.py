"""Reconstruct the numerical inputs from the public vector sources and thesis."""
from pathlib import Path
import csv, subprocess, re, tarfile, hashlib
import numpy as np

def save(name, header, rows):
    with open('data/'+name+'.csv','w',newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(header.split()); out.writerows(rows)

raw=Path('data/raw')
lee=raw/'lee.pdf'
assert hashlib.sha256(lee.read_bytes()).hexdigest()=='00d13a466e4f8c14c3f6067d49d90fd0c49a89e72a8cf93f3a79c18d6aef924a'
txt=subprocess.check_output(['pdftotext','-layout',lee,'-']).decode()
runs=[]; yuk=[]
for line in txt.splitlines():
    p=line.replace('×10','e').replace('±',' ').split()
    if not p: continue
    if re.fullmatch('[kr]un[0-9]{4}[ad]?',p[0]) and line.count('±')==4:
        assert len(p)==9 and min(map(float,p[2::2]))>0
        runs.append(p)
    if len(p)==7 and line.count('±')==1 and re.fullmatch('[0-9]\\.[0-9]{4}',p[0]):
        try: q=list(map(float,p))
        except ValueError: continue
        if 260<q[-1]<280: yuk.append(p)
print('Rows',len(runs),len(yuk))
assert len(runs)==len(set(x[0] for x in runs))==95 and len(yuk)==66
save('torque','id s_um ds_um N120 d120 N18 d18 N54 d54',runs)
save('yukawa','lambda_mm alpha sigma plus minus abs chi2',yuk)
# Decode the 41 combined bins of Fig 5a, retaining unique matches in s to A.1.
Path('.work').mkdir(exist_ok=True)
with tarfile.open(raw/'ew.tar') as tf:
    Path('.work/5.pdf').write_bytes(tf.extractfile('fig5a.pdf').read())
subprocess.run(['pdftocairo','-svg','.work/5.pdf','.work/5.svg'],check=True)
svg=Path('.work/5.svg').read_text()
s=np.array([float(row[1]) for row in runs])
bars=re.findall(r'stroke-width="15".*?stroke="rgb\(0%, 0%, 100%\)".*? d="M ([\d.]+) ([\d.]+) L ([\d.]+) ([\d.]+) "',svg)
check=[]
for x,y,u,v in bars[:-1]:
    assert x==u
    z=100*10**((float(x)-1376.796875)/(3333.242188-1376.796875))
    j=np.where(abs(s+3.9-z)<0.6)[0]
    if len(j)==1:
        i=j[0]
        check.append([runs[i][0],x,z,s[i],z-s[i]])
d=np.array(check)[:,-1].astype(float)
print('Fig5a bars, unique matches, mean offset, scatter (um)',len(bars)-1,len(check),d.mean(),d.std())
save('fig5a','id vector_x s_fig_um s_thesis_um offset_um',check)
assert 4<d.mean()<4.2 and len(d)>15
with tarfile.open(raw/'sk.tar') as tf:
    def ps(n):return ' '.join(tf.extractfile(f'figures/{n}.ps').read().decode('latin1').split())
    a,b=ps(10),ps(12)
def points(t):return [tuple(map(int,p)) for p in re.findall(r'(\d+) (\d+) m20',t)]
assert '333 683 m 7 Y s 333 690 m 6 Y s 333 690 m 48 X s' in b
assert '1967 2393 m 34 X s' in b and '1967 683 m 34 X s' in b
counts=[]
for x,y in [(333,690)]+points(b):
    h=(y-683)/6.84
    # Plot precision. Height cross-checked against the adjacent sqrt(N) whiskers.
    assert abs(h-round(h))<.25
    counts.append([x,y,round(20+70*(x-333)/1668),round(h),int(x>333)])
print('SK markers, including left edge',sum(r[3] for r in counts[1:]),sum(r[3] for r in counts))
assert len(counts)==18 and sum(r[3] for r in counts[1:])==376
save('angles','x y deg n full_marker',counts)
edges=[16,17,18,19,20,22,24,28,34,40,60,90]
eff=[]
for i,(x,y) in enumerate(points(a)):
    assert abs(x-227-1814*((edges[i]+edges[i+1])/2-16)/74)<1.1
    eff.append([edges[i],edges[i+1],x,y,(y-227)/1814])
assert len(eff)==11
save('efficiency','lo_MeV hi_MeV x y efficiency',eff)
