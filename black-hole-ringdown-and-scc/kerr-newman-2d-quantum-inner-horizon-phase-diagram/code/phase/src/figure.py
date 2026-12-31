"""Generate a vector plot of numerical samples, no inferred phase shading."""
import math,re
from pathlib import Path

def require(condition, detail="verification failed"):
    if not condition:
        raise AssertionError(detail)

lines=[]
def out(t):lines.append(t)
def label(x,y,t,size=14,col='#264057',anchor='start',weight=400):
    out(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" fill="{col}" font-weight="{weight}">{t}</text>')
def line(x,y,u,v,col='#d7e0e5',w=1):
    out(f'<line x1="{x}" y1="{y}" x2="{u}" y2="{v}" stroke="{col}" stroke-width="{w}"/>')
def point(x,y,c,shape,r=5):
    if shape=='circle':out(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{c}" stroke="white" stroke-width="1.2"/>')
    else:out(f'<path d="M {x-r},{y-r}h{2*r}v{2*r}h-{2*r}z" fill="{c}" stroke="white" stroke-width="1.2"/>')
def path(pts,col,width,dash=''):
    out(f'<polyline points="{" ".join(f"{x:.2f},{y:.2f}" for x,y in pts)}" fill="none" stroke="{col}" stroke-width="{width}" stroke-dasharray="{dash or "none"}"/>')
out('<svg xmlns="http://www.w3.org/2000/svg" width="1160" height="700" viewBox="0 0 1160 700"><title>Scalar crossings and coupled samples in the Kerr-Newman mass-normalized plane</title><rect width="100%" height="100%" fill="#f8fafb"/><g font-family="Inter, Helvetica, Arial, sans-serif">')
label(54,48,'Kerr–Newman inner horizon',30,weight=700)
label(54,78,'Unruh flux  ·  numerical samples in the subextremal domain  ·  M = 1',17)
teal='#007c78'; plum='#6b48a3'; red='#bf4826';navy='#213b52'
def plot(off,start,end,height,xticks,yticks,title):
    W=439;H=385;bottom=553
    def X(t):return off+(t-start)/(end-start)*W
    def Y(t):return bottom-t/height*H
    label(off,132,title,20,navy,weight=600)
    for t in xticks:
        line(X(t),bottom,X(t),bottom-H)
        label(X(t),bottom+23,f'{t:g}',13,anchor='middle')
    for t in yticks:
        line(off,Y(t),off+W,Y(t))
        label(off-11,Y(t)+4,f'{t:g}',13,anchor='end')
    line(off,bottom,off+W,bottom,navy);line(off,bottom,off,bottom-H,navy)
    label(off-36,157,'a/M',14,weight=600);label(off+W/2,602,'Q/M',14,anchor='middle',weight=600)
    arc=[(X(t),Y(math.sqrt(1-t*t))) for t in [start+(end-start)*i/400 for i in range(401)]]
    path(arc,'#758b9b',1.8)
    return X,Y
X,Y=plot(82,0,1,1,[0,.2,.4,.6,.8,1],[0,.2,.4,.6,.8,1],'Scalar   /   sign changes')
rows=[s for s in Path('samples.txt').read_text().splitlines() if s.startswith('s=0')]
def val(row,k):return float(re.search(r'\b'+k+r'=(\S+)',row)[1])
def loc(s,t,obs='pole',axis='a'):
    x,y=val(s,axis),val(t,axis);f,g=val(s,obs),val(t,obs)
    require(f*g<0)
    return x+(y-x)*f/(f-g)
pole=[(val(rows[k],'Q'),loc(rows[k],rows[k+1])) for k in range(0,16,2)]
pole.append((loc(*rows[16:18],axis='Q'),0))
path([(X(x),Y(y)) for x,y in pole],plum,1.8,'5 4')
for x,y in pole:point(X(x),Y(y),plum,'circle')
eqrows=rows[-19:]
for k in range(0,16,2):
    point(X(val(eqrows[k],'Q')),Y(loc(*eqrows[k:k+2],obs='eq')),teal,'square',4.5)
for u,v in [(.4,.83285),(.6,.76645),(.965,.2592),(.98,.19775)]:point(X(u),Y(v),teal,'square',4.5)
label(100,311,'Pole',15,plum,weight=600);label(100,333,'0.86197 on the Kerr axis')
label(100,357,'0.96502 on the RN axis')
X,Y=plot(646,.96,1,.28,[.96,.97,.98,.99,1],[0,.05,.1,.15,.2,.25],'Coupled   /   high-charge samples')
for r in Path('finite.txt').read_text().splitlines():
    if r.startswith('a=') and val(r,'Q')>=.96:
        f=val(r,'C');point(X(val(r,'Q')),Y(val(r,'a')),teal if f>0 else red,'circle' if f>0 else 'square',6)
path([(X(q),Y(.6884853618073*math.sqrt(1-q*q))) for q in [1-.004*(j/100)**2 for j in range(101)]],plum,2,'4 3')
label(685,477,'Dashed tail shows the limiting ratio',13,plum)
label(685,497,'Its finite extent is illustrative.',13,plum)
for x,c,s,t in [(84,plum,'circle','Pole'),(185,teal,'square','Equator'),(648,teal,'circle','Positive'),(770,red,'square','Negative')]:
    point(x,642,c,s);label(x+13,647,t)
line(925,642,959,642,'#758b9b',2);label(969,647,'Extremality')
label(82,680,'Markers show selected calculations. The dashed polar line connects samples only. No sign is assigned to unsampled regions.',14)
out('</g></svg>')
print('\n'.join(lines))
