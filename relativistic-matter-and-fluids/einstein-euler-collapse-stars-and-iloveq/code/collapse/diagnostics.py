"""Independent numerical checks and SVG plots. No proof data returned."""
from seeds import star
from scan import scan
from modes import det
from scout import np,vec,solve_ivp,son,slopes
from scipy.optimize import brentq
from pathlib import Path
import xml.etree.ElementTree as ET

def plot(file,title,xlabel,ylabel,curves):
    colours=['#006965','#b64925','#63539d']
    xs=np.concatenate([x for _,x,y in curves])
    ys=np.concatenate([y for _,x,y in curves])
    x0,x1=xs.min(),xs.max()
    y0,y1=ys.min(),ys.max()
    dy=(y1-y0)*.06
    y0,y1=y0-dy,y1+dy
    X=lambda x:92+690*(x-x0)/(x1-x0)
    Y=lambda y:386-268*(y-y0)/(y1-y0)
    lines=['<svg xmlns="http://www.w3.org/2000/svg" width="840" height="460" viewBox="0 0 840 460">',
           '<rect width="840" height="460" fill="#faf9f6"/><g font-family="Helvetica, sans-serif" fill="#16293a">',
           f'<text x="36" y="40" font-weight="bold" font-size="24">{title}</text>',
           '<text x="36" y="65" font-size="14">Numerical diagnostic · double precision</text>']
    for x,y in zip(np.linspace(x0,x1,6),np.linspace(y0,y1,6)):
        lines.append(f'<path d="M 92 {Y(y)}H782 M {X(x)} 118V386" stroke="#d7ddde"/><text x="80" y="{Y(y)+5}" text-anchor="end">{y:.3g}</text><text x="{X(x)}" y="411" text-anchor="middle">{x:.3g}</text>')
    for i,(label,x,y) in enumerate(curves):
        pts=' '.join(f'{X(a):.3f},{Y(b):.3f}' for a,b in zip(x,y))
        lines.append(f'<polyline points="{pts}" fill="none" stroke="{colours[i]}" stroke-width="3"/><text x="{340+i*155}" y="98" fill="{colours[i]}">{label}</text>')
    lines.append(f'<text x="92" y="98">{ylabel}</text><text x="430" y="443" text-anchor="middle">{xlabel}</text></g></svg>')
    Path(file).write_text('\n'.join(lines))
    ET.parse(file)
if __name__=='__main__':
    print("All checks in this section are numerical only")
    for d,c,m,r in [(1,0.4205288032998292,0.1995210358316389,0.7530159664283571),(2,.4462135175478571,.3202656632924888,1.8039574132718593)]:
        M,R=star(d,c)
        print(d,'DOP853 star',M,R)
        assert abs(M-m)+abs(R-r)<1e-10
    k=1/3
    c=np.sqrt(k)
    a=son(.11243940138809834,c)
    e=1e-6
    f=solve_ivp(lambda t,v:vec(v,c)/t,(1-e,.625),a-e*vec(a,c,slopes(a,c)[1]),method='DOP853',rtol=1e-12,atol=1e-14)
    b=.8086689563184428
    q=solve_ivp(lambda t,v:vec(v,c)/t,(e,.625),[e*b,-e*b/2,e**2*5.820980131635416],method='DOP853',rtol=1e-12,atol=1e-17)
    assert f.success and q.success
    diff=np.linalg.norm(f.y[:,-1]-q.y[:,-1])
    print("DOP853 radiation match error",diff)
    assert diff<1e-7
    lam=brentq(lambda l:det(l,1e-5).real,2.81,2.811)
    print("DOP853 growing mode",lam)
    assert abs(lam-2.8105525488271476)<2e-6
    a=scan()
    np.savetxt('branch.csv',a,delimiter=',',header='k,z,u,s')
    print(len(a),'sampled backgrounds',a[0],a[-1])
    plot('sonic.svg','Sonic velocity along the numerical CSS branch','Equation of state κ','Eulerian velocity',[('v at x = 1',a[:,0],a[:,3])])
    x=np.linspace(.09,.69,100)
    plot('masses.svg','Equilibrium mass for two physical-vacuum stars','Central parameter c','Mass  (K = 1)',[(label,x,np.array([star(d,t)[0] for t in x])) for d,label in [(1,'Γ = 2'),(2,'Γ = 5/3')]])
