"""Presentation only. Round the certified samples and draw the Rouché model."""
if not __debug__: raise RuntimeError("no optimization")
import csv,math
from xml.etree import ElementTree as ET
ink,muted,teal,blue,rust,light='#162e41','#496479','#087f79','#3366b2','#ba4a35','#dbe4ec'
def begin(title,subtitle):
    global out
    out=['<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="510" viewBox="0 0 1000 510"><rect width="1000" height="510" fill="#fafcfe"/>']
    label(42,45,title,26,ink,'start',700)
    label(42,74,subtitle,16,muted,'start')
def label(x,y,t,size=14,color=ink,anchor='middle',wt=400):
    out.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-family="Helvetica, sans-serif" font-weight="{wt}" font-size="{size}" fill="{color}">{t}</text>')
def line(x,y,u,v,col=light,width=1,dash='none'):
    out.append(f'<path d="M{x},{y} L{u},{v}" stroke="{col}" stroke-width="{width}" stroke-dasharray="{dash}"/>')
def dot(x,y,c,r=5,fill=None):
    out.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{fill or c}" stroke="{c}" stroke-width="1.8"/>')
def finish(file):
    out.append('</svg>')
    ET.fromstring(''.join(out))
    open(file,'w').write('\n'.join(out))
def axes(x0,width,title,xrange,yrange,xticks,yticks,xlabel):
    label(x0,118,title,17,ink,'start',700)
    X=lambda x:x0+width*(x-xrange[0])/(xrange[1]-xrange[0])
    Y=lambda y:385-236*(y-yrange[0])/(yrange[1]-yrange[0])
    for y in yticks:
        line(x0,Y(y),x0+width,Y(y))
        label(x0-10,Y(y)+5,f'{y:g}',13,muted,'end')
    for x in xticks:
        label(X(x),409,f'{x:g}',13,muted)
    line(x0,385,x0+width,385,ink)
    label(x0+width/2,438,xlabel,15)
    return X,Y
def curve(ps,c):
    for (x,y),(u,v) in zip(ps,ps[1:]):line(x,y,u,v,c,2)
    for x,y in ps:dot(x,y,c,4,'white')
modes=list(csv.DictReader(open('modes.csv')))+list(csv.DictReader(open('tracks.csv')))
begin('Competing decay rates on uncharged Kerr–de Sitter','Each point is an enclosed mode ratio. Lines guide the eye. The spectral gap is bounded above by each sample.')
for right in (False,True):
    if right:
        X,Y=axes(568,375,'Near extremality   ·   c = 3',(.949,.991),(.39,1.12),[.95,.965,.98,.99],[.4,.5,.7,.9,1.1],'Inner horizon ratio   x')
        line(568,Y(.5),943,Y(.5),rust,1.6,'6 4')
        specs=[('NE',0,0,teal),('NE',1,1,rust),('NE',2,2,blue)]
    else:
        X,Y=axes(78,375,'Larger cosmological horizons   ·   x = 0.3',(5.6,18.4),(0,.24),[6,8,12,18],[0,.05,.1,.15,.2],'Cosmological horizon ratio   c')
        specs=[('dS',1,1,teal),('PS',1,-1,rust),('PS',1,1,blue)]
    for j,(fam,l,m,col) in enumerate(specs):
        ps=sorted((X(float(row['x' if right else 'c'])),Y(float(row['beta_mode']))) for row in modes if row['label']==fam and int(row['m'])==m and int(row['ell_seed'])==l and float(row['b'])==.7)
        assert len(ps)==4
        curve(ps,col)
        xx=(572 if right else 83)+j*132
        dot(xx,478,col,4)
        label(xx+11,483,f'{fam}   m = {m}',14,col,'start',600)
finish('decay.svg')
begin('Axisymmetric cubic coalescence','Uncharged Kerr–de Sitter at c = 2. A real cusp and a three-cycle under complex continuation of b.')
X,Y=axes(92,370,'Nearby certified double roots',(-1,36),(-42,42),[0,10,20,30],[-40,-20,0,20,40],'10⁶ (x★ − x)')
line(92,Y(0),462,Y(0),muted,1,'4 4')
x0,b0=.692133992719436,.454134488521452
for sign,col in [(-1,blue),(1,teal)]:
    rows=[row for row in csv.DictReader(open('arms.csv')) if float(row['f'])==1 and float(row['ds'])*sign>0]
    points=[(X(0),Y(0))]+sorted((X(1e6*(x0-float(row['x']))),Y(1e6*(float(row['b'])-b0+14.5*(float(row['x'])-x0)))) for row in rows)
    curve(points,col)
dot(X(0),Y(0),rust,6)
label(266,481,'Vertical axis   10⁶ [b − b★ + 14.5 (x − x★)]',14,muted)
label(566,118,'Rouché disks in scaled frequency',17,ink,'start',700)
cx,cy,r=749,270,99
line(cx-165,cy,cx+165,cy)
line(cx,cy-135,cx,cy+135)
for j,col in enumerate((teal,blue,rust)):
    a=math.pi*(2*j+1)/3
    x,y=cx+r*math.cos(a),cy-r*math.sin(a)
    dot(x,y,col,r/4,'white')
    label(x,y+5,str(j+1),16,col,'middle',700)
    t=a+math.pi/3
    x,y=cx+r*math.cos(t),cy-r*math.sin(t)
    for h in [-.45,.45]:line(x,y,x+12*math.sin(t+h),y+12*math.cos(t+h),col,2)
    for k in range(26):
        t=a+.29+k*.058
        line(cx+r*math.cos(t),cy-r*math.sin(t),cx+r*math.cos(t+.058),cy-r*math.sin(t+.058),col,2)
label(cx,438,'u³ + exp(iθ) = 0',16)
label(cx,481,'One turn sends 1 → 2 → 3 → 1',15,muted)
finish('cubic.svg')
