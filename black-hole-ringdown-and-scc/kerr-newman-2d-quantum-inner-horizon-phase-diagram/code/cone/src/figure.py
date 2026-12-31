"""Vector illustration from the exact folded polynomials. Run on a worker."""
from cones import Q,interpolate
from flint import ctx
from math import cos,pi,acos,sqrt
ctx.prec=256
f=interpolate(Q(0),'em',5)[0];g=interpolate(Q(1),'em',5)[0]-f
def coef(p):return [float(c) for c in p.coeffs()]
A,B=map(coef,[f,g])
def value(a,t):return sum((A[i]+B[i]*t)*a**(2*i) for i in range(6))
def root(deg):
    t=(3*cos(deg*pi/180)**2-1)/2
    l,r=.85,1.05
    for _ in range(52):
        a=(l+r)/2
        if value(a,t)>0:r=a
        else:l=a
    return a/sqrt(1+a*a)
print('''<svg xmlns="http://www.w3.org/2000/svg" width="1080" height="508" viewBox="0 0 1080 508" role="img" aria-labelledby="title desc">
<title id="title">Latitude split of the near-extremal graviton–photon coefficient</title>
<desc id="desc">The zero curve rises from 0.674637 on the axis to 0.707267 at the equator. At alpha 0.95 the polar caps have positive coefficient and the equatorial belt has negative coefficient.</desc>
<style>text{font-family:system-ui,sans-serif;fill:#162f43} .tick{font-size:14px} .note{font-size:16px} .label{font-size:17px;font-weight:600} .head{font-size:25px;font-weight:650}</style>
<rect width="1080" height="508" rx="12" fill="#fafaf8"/>''')
def text(x,y,s,sty='tick',anchor='middle',more=''):
    print(f'<text x="{x}" y="{y}" text-anchor="{anchor}" class="{sty}" {more}>{s}</text>')
def line(x,y,a,b,color='#a5b4b9',dash=''):
    print(f'<path d="M {x},{y} L{a},{b}" stroke="{color}" stroke-width="1" stroke-dasharray="{dash or "none"}"/>')
text(36,43,'Where the leading coefficient changes sign','head','start')
text(36,72,'Coupled graviton and photon   /   θ measured from the rotation axis   /   λ = α / √(1 + α²)','note','start')
X=lambda v:100+v*6.28
Y=lambda v:404-(v-.67)*6500
pts=' '.join(f'{X(j/4):.2f},{Y(root(j/4)):.2f}' for j in range(361))
print(f'<rect x="100" y="111.5" width="565.2" height="292.5" fill="#c6e8df"/><polygon points="100,404 {pts} 665.2,404" fill="#fbe0bc"/>')
for v in (.67,.68,.69,.7,.71):
    y=Y(v);line(100,y,665.2,y,'#ffffff');text(87,y+5,f'{v:.2f}',anchor='end')
for j in range(0,91,15):
    x=X(j);line(x,404,x,409);text(x,429,str(j)+'°')
line(100,111.5,100,404);line(100,404,665,404)
text(77,114,'λ','label','end')
text(380,462,'Polar angle θ','note')
line(100,Y(.6884853618),665,Y(.6884853618),'#465868','6 5')
text(116,276,'Sphere average  0.688485','tick','start')
print(f'<polyline points="{pts}" fill="none" stroke="#173d52" stroke-width="3.5"/>')
for t in [0,acos(1/sqrt(3))*180/pi,90]:
    print(f'<circle cx="{X(t)}" cy="{Y(root(t))}" r="5" stroke="white" stroke-width="1.5" fill="#173d52"/>')
text(112,394,'Pole  0.674637','tick','start')
text(649,138,'Equator  0.707267','tick','end')
text(230,194,'F > 0    Focusing','label')
text(518,349,'F &lt; 0    Defocusing','label')
line(711,110,711,460,'#cad2d4')
text(887,136,'At α = 0.95','label')
R=111;cy=274;cx=887
cc=sqrt((value(.95,1)-3*value(.95,0))/(3*(value(.95,1)-value(.95,0))))
y=R*cc;dx=R*sqrt(1-cc*cc)
print(f'<defs><clipPath id="disk"><circle cx="{cx}" cy="{cy}" r="{R}"/></clipPath></defs><circle cx="{cx}" cy="{cy}" r="{R}" fill="#c6e8df"/><rect x="{cx-R}" y="{cy-y}" width="{2*R}" height="{2*y}" fill="#fbe0bc" clip-path="url(#disk)"/><circle cx="{cx}" cy="{cy}" r="{R}" fill="none" stroke="#173d52" stroke-width="2"/>')
for s in [-1,1]:
    line(cx-dx,cy+s*y,cx+dx,cy+s*y,'#173d52')
    text(cx,cy+s*83+5,'+','label')
text(cx,cy+6,'−','label')
text(cx,420,'Sign change at 55.185°','note')
text(cx,444,'and 124.815°','note')
text(36,490,'Leading law only. Finite-d shifts and a possible massless Weyl contribution are omitted.','tick','start')
print('</svg>')
