"""Generate the vector figure. Only display coordinates are rounded."""
from flint import arb as A,ctx
from html import escape
ctx.prec=256
ctx.threads=1
print('''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1120 756" width="1120" height="756" role="img" aria-labelledby="title desc">
<title id="title">Static electromagnetic and gravitational response of Kerr horizons</title>
<desc id="desc">The transverse electric response tends to pi, the central gravitational response vanishes, and the equatorial gravitational splits exceed Schwarzschild at high spin. The leading optimized electric leakage coefficient decreases from 2.4 at the equator to zero at a pole.</desc>
<rect width="100%" height="100%" fill="white"/>
<g font-family="Helvetica,Arial,sans-serif" fill="#192d3e">''')
dark='#192d3e'
blue='#145baa'
orange='#b84b10'
teal='#00756b'
purple='#724092'
def label(x,y,t,size=14,color=dark,align='start',weight=400):
    print(f'<text x="{x}" y="{y}" text-anchor="{align}" font-size="{size}" fill="{color}" font-weight="{weight}">{escape(t)}</text>')
def line(x,y,u,v,col='#d8e1e7',width=1,dash=''):
    print(f'<path d="M{x:.2f} {y:.2f}L{u:.2f} {v:.2f}" fill="none" stroke="{col}" stroke-width="{width}" stroke-dasharray="{dash or "none"}"/>')
def data(a):
    s=(1-a*a).sqrt()
    def g(m):
        u=m*A.pi()*a
        if a==0:return A(1)
        if a==1:return u
        return u*(u/s).coth()
    y=g(1)
    z=g(2)*(1+3*a*a)
    x=s**5
    return (s**3,y,x,y*(1-3*a*a/4),z,(x+3*z)/4,(3*x+49*z)/52,(27*x+25*z)/52,
            (1-a*a)*(24-21*a**2+3*a**4)/10)
values=[]
for i in range(501):
    a=A(i)/500
    values.append((float(a),tuple(float(v) for v in data(a))))
def graph(x,y,tag,title,yticks,top,lines,xtitle):
    W,H=414,205
    label(x-41,y-47,tag,17,blue,weight=700)
    label(x-11,y-47,title,18,weight=700)
    for t in yticks:
        k=y+H-H*t/top
        line(x,k,x+W,k)
        label(x-10,k+5,f'{t:g}',14,align='end')
    for j in range(6):
        k=x+W*j/5
        line(k,y+H,k,y+H+5,dark)
        label(k,y+H+22,f'{j/5:g}',14,align='middle')
    line(x,y,x,y+H,dark)
    line(x,y+H,x+W,y+H,dark)
    label(x+W/2,y+H+46,xtitle,15,align='middle')
    for idx,col,dash,name,offset in lines:
        pts=' '.join(f'{x+W*t:.2f},{y+H-H*v[idx]/top:.2f}' for t,v in values)
        print(f'<polyline points="{pts}" fill="none" stroke="{col}" stroke-width="2.8" stroke-linejoin="round" stroke-dasharray="{dash or "none"}"/>')
        line(x+offset,y-20,x+offset+23,y-20,col,3,dash)
        label(x+offset+29,y-15,name,14,col)
    if tag=='D':
        k=x+W*.6
        m=y+H-H*values[300][1][8]/top
        line(k,y+H,k,m,orange,1.3,'4 4')
        print(f'<circle cx="{k}" cy="{m:.2f}" r="4.3" fill="{orange}"/>')
        label(k+11,m-16,'1.0770432',14,orange)
    if tag in ('A','B'):
        for idx,col,dash,name,offset in lines:
            m=y+H-H*values[-1][1][idx]/top
            print(f'<circle cx="{x+W}" cy="{m:.2f}" r="3.3" fill="{col}"/>')
            label(x+W+10,m+5, {0:'0',1:'π',2:'0',3:'π/4'}[idx],15,col)
label(29,34,'Kerr horizon decoherence',24,weight=700)
label(1091,33,'A–C   Visibility-loss rate relative to Schwarzschild',16,align='end')
line(29,50,1091,50)
graph(72,121,'A','Electric dipole',[0,1,2,3],3.35,[(0,blue,'7 4','Axial',0),(1,orange,'','Transverse',113)],'Spin χ')
graph(626,121,'B','Gravitational tide, central and first pair',[0,.5,1,1.5],1.55,[(2,blue,'7 4','m = 0',0),(3,teal,'','|m| = 1',113)],'Spin χ')
graph(72,466,'C','Gravity, second pair and equatorial splits',[0,5,10,15,20,25],26,[(4,dark,'4 4','|m| = 2',0),(6,orange,'','Azimuthal',100),(5,purple,'9 3','Radial',215),(7,teal,'','Vertical',312)],'Spin χ')
graph(626,466,'D','Optimized electric leakage at extremality',[0,.6,1.2,1.8,2.4],2.55,[(8,blue,'','Leading coefficient of π(M/r₀)²',0)],'|cos θ|    (equator to pole)')
line(29,727,1091,727)
label(29,747,'Static far-zone coefficients. Spin 1 denotes the limit from below. The marked latitude in D has |cos θ| = 3/5.',14)
print('</g></svg>')
