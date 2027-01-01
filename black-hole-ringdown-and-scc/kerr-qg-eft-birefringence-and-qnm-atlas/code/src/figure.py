"""Plot tabulated 220 data using a transparent, piecewise-linear guide."""
from verify import require, replay
from pathlib import Path as DataPath
replay(DataPath.cwd(), grid_only=True)
import json
from pathlib import Path
src=json.load(open('grid.json'))
data=[(s['spin'],p) for s in src for p in s['modes'] if p['l']==p['m']==2]
out=['<svg xmlns="http://www.w3.org/2000/svg" width="1040" height="526" viewBox="0 0 1040 526" role="img"><title>Cubic Kerr 220 real eigenvalue crossings and reflection-even response</title><rect width="100%" height="100%" fill="#fafaf7"/>']
ink='#112d41';mute='#4e6574';teal='#007971';red='#b54323'
def text(x,y,t,size=14,color=ink,weight=400,anchor='start'):
    out.append(f'<text font-family="Helvetica, Arial, sans-serif" x="{x}" y="{y}" font-size="{size}" fill="{color}" font-weight="{weight}" text-anchor="{anchor}">{t}</text>')
def line(x,y,r,s,color,width=1,dash=''):
    out.append(f'<path d="M {x},{y} L{r},{s}" fill="none" stroke="{color}" stroke-width="{width}" {dash}/>')
text(40,42,'Two distinct tests of the cubic 220 mode',26,ink,700)
text(40,69,'Frequency derivatives per unit of the dimensionless cubic coupling. Lines connect independent samples.',16,mute)
for j,(left,lo,hi,lim,xs,title) in enumerate([(78,0,1,.4,[0,.2,.4,.6,.8,1],'Half the eigenvalue difference'),(588,.825,.86,.12,[.825,.835,.845,.855],'Reflection-even shift near the minimum')]):
    X=lambda x:left+(x-lo)*400/(hi-lo)
    Y=lambda v:284-130*v/lim
    key='half' if not j else 'plus'
    text(left,119,title,17,ink,700)
    if j:out.append(f'<rect x="{X(.83535)}" y="154" width="{X(.85388)-X(.83535)}" height="260" fill="#ece7d7"/>')
    for s in [-1,-.5,0,.5,1]:
        t=Y(s*lim)
        line(left,t,left+400,t,'#cfd7db' if s else ink)
        text(left-10,t+5,f'{s*lim:g}',13,mute,400,'end')
    for u in xs:
        line(X(u),414,X(u),420,mute)
        text(X(u),438,f'{u:g}',13,mute,400,'middle')
    for i,c in enumerate([teal,red]):
        curve=[(X(a),Y(p[key][0][i])) for a,p in data if lo<=a<=hi]
        for (x,y),(r,s) in zip(curve,curve[1:]):line(x,y,r,s,c,2.4)
        for x,y in curve:out.append(f'<circle cx="{x}" cy="{y}" r="2.8" fill="{c}"/>')
    for i,t in enumerate([.262966,.85322] if not j else [.835354,.853882]):
        line(X(t),154,X(t),414,mute,1,'stroke-dasharray="4 5"')
        text(X(t),146,f'{t:.5f}',13,ink,600,'middle')
    text(left+200,463,'Dimensionless spin χ',14,mute,400,'middle')
for i,c in enumerate([teal,red]):
    line(70+i*145,498,101+i*145,498,c,3)
    text(110+i*145,503,['Real part','Imaginary part'][i],14)
text(560,503,'Shading spans the two response zeros.',14,mute)
out.append('</svg>')
Path('crossings.svg').write_text('\n'.join(out))
