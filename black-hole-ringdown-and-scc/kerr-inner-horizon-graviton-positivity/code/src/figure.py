"""A step plot on the exact spin cells. The CSV remains authoritative."""
from verify import *
from xml.etree import ElementTree as ET
rows=json.loads(Path('data/ledger.json').read_text())
s=['<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="465" viewBox="0 0 1000 465" role="img"><title>Effect of matching loss to latitude in the new bridge</title><rect width="1000" height="465" fill="#f8fafc"/>']
def label(x,y,t,col='#1b334d',n=16,w=400,anchor='start'):
    s.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-family="system-ui,sans-serif" font-size="{n}" font-weight="{w}" fill="{col}">{t}</text>')
def line(x,y,r,b,col='#d8e1ea',width=1):
    s.append(f'<path d="M {x} {y}L{r} {b}" stroke="{col}" stroke-width="{width}"/>')
def X(a):return round(80+865*float((a-Q(12,37))/(Q(135,377)-Q(12,37))),3)
def Y(q):return 237-46*q
label(42,38,'The same ten cells, with two ways to charge grouped losses',n=24,w=650)
label(80,73,'Matched to latitude','#00695e',17,650)
label(350,73,'Global ceiling','#b34726',17,650)
label(945,73,'Lower bound on C opt',anchor='end')
for j in range(-3,4):
    line(80,Y(j),945,Y(j),'#aab9c5' if j==0 else '#e1e7ef',2 if j==0 else 1)
    label(61,Y(j)+5,str(j),anchor='end')
a=X(Q(1,3))
s.append(f'<path d="M {a} 93 V384" stroke="#415477" stroke-dasharray="5 5" stroke-width="2"/>')
for i,col in enumerate(['#b34726','#00695e']):
    for (l,r,g,d,h,o,t,n),z in rows:
        v=n if i else min(p for p,q in z)-z[0][1]-d-o-t
        y=Y(v/1e6)
        line(X(spin(r))+1,y,X(spin(l))-1,y,col,5)
for u,t in [(Q(12,37),'12/37'),(Q(1,3),'1/3'),(Q(34,100),'0.340'),(Q(35,100),'0.350'),(Q(135,377),'135/377')]:
    label(X(u),407,t,anchor='middle')
label(512,445,'Dimensionless spin  a/M',n=17,w=600,anchor='middle')
s.append('</svg>')
svg='\n'.join(s)+'\n'
ET.fromstring(svg)
path=Path('data/bridge.svg')
if '--emit' in sys.argv:path.write_text(svg)
else:assert path.read_text()==svg
print('PASS bridge plot from the paired ledger')
