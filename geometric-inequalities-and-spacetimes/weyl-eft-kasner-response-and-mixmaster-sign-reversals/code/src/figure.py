"""Plot measured coefficient values from turn.csv, with a linear detail panel."""
from guard import archive, files
files('turn.csv')
from math import asinh
import csv
rows=[list(map(float,row)) for row in list(csv.reader(open('turn.csv')))[1:]]
out=open('turn.svg','x')
def add(a): print(a,file=out)
add('<svg xmlns="http://www.w3.org/2000/svg" width="1160" height="530" viewBox="0 0 1160 530" role="img" aria-labelledby="title desc">')
add('<title id="title">Two sign reversals during a single curvature transition</title>')
add('<desc id="desc">The equal quartic density coefficient is negative at both ends and positive near the wall. A nearby full IX background has the same two crossings in the numerical window.</desc>')
add('<rect width="1160" height="530" fill="white"/><g fill="#182e45" font-family="Helvetica,Arial,sans-serif">')
def label(x,y,text,size=15,anchor="start",bold=400):
    add(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" font-weight="{bold}">{text}</text>')
def line(x,y,a,b,color="#d8e1e9",thick=1,dash="none"):
    add(f'<path d="M {x} {y} L {a} {b}" stroke="{color}" stroke-width="{thick}" stroke-dasharray="{dash}" fill="none"/>')
label(42,43,'The quartic density changes sign twice',28,bold=700)
label(42,74,'Equal positive coefficients, incoming u = 2 for the Bianchi II orbit',17)
colors=['#115e81','#dd5d21']
for i,txt in enumerate(['Bianchi II','Bianchi IX']):
    x=790+170*i
    line(x,52,x+45,52,colors[i],3,'7 5' if i else 'none')
    label(x+55,58,txt,17)
for detail in range(2):
    if detail:
        left,right,lo,hi=787,1115,.56,.94
        yt=[-10,-5,0,5,10,15,20]
        xt=[.56,.65,.75,.85,.94]
        fn=lambda t:t
        bottom,top=-12,20
        title='Outgoing crossing  ·  linear scale'
    else:
        left,right,lo,hi=90,694,-.94,.94
        yt=[-3000,-500,-100,-30,0,30,100,500,1000]
        xt=[-.9,-.6,-.3,0,.3,.6,.9]
        fn=lambda t:asinh(t/30)
        bottom,top=-4200,1100
        title='Full passage  ·  asinh scale'
    X=lambda u:left+(right-left)*(u-lo)/(hi-lo)
    Y=lambda v:427-278*(fn(v)-fn(bottom))/(fn(top)-fn(bottom))
    label(left,121,title,18,bold=700)
    for y in yt:
        line(left,Y(y),right,Y(y),'#637387' if y==0 else '#dee6ed',1.6 if y==0 else 1)
        label(left-11,Y(y)+5,str(y),14,'end')
    for x in xt:
        label(X(x),451,str(x),14,'middle')
        line(X(x),428,X(x),434,'#637387')
    for i in range(2):
        pts=' '.join(f'{X(r[0]):.3f},{Y(r[i+1]):.3f}' for r in rows if lo-1e-8<=r[0]<=hi+1e-8)
        dash='7 5' if i else 'none'
        add(f'<polyline points="{pts}" stroke="{colors[i]}" fill="none" stroke-width="2.8" stroke-dasharray="{dash}"/>')
    label((left+right)/2,480,'Transition parameter τ',16,'middle')
label(42,514,'Vertical axis shows the harmonic energy coefficient in units of 36,864. The left panel uses asinh(y / 30).',15)
add('</g></svg>')
out.close()
files('turn.svg')
