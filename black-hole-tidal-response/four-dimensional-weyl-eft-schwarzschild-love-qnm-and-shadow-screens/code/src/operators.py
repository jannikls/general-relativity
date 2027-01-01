"""M=1. The input master potentials are the homogeneous parts of
arXiv:2606.07070 (3.13-17), (3.24-27), in the Riemann representative.
Use the ancillary notebook minus sign on the static 128 term of (3.27)."""
import verified
import sympy as s
r,x,w=s.symbols('r x w', real=True)
I=s.I
def data(l,even,j):
    L=l*(l+1); v=L-2; d=6+v*r
    f=1-2/r
    df=[216/r**6-392/r**7,4608/r**9-8576/r**10,0][j]
    dn=[-108/r**6,-1792/r**9,0][j]
    if even:
        V=(72+36*v*r+6*v**2*r**2+v**2*L*r**3)/(r**3*d**2)
        a=72*(23784+28*(-378+757*v)*r+6*v*(-1842+1055*v)*r**2+
         v*(720-3598*v+717*v**2)*r**3+3*v**2*(112-139*v+7*v**2)*r**4
         -10*(v-4)*v**3*r**5)/(d**3*r**9)-288*w**2/r**5
        b=-128*(236736+144*(-675+2012*v)*r+324*v*(-626+253*v)*r**2+
         6*v*(6048+v*(-11066+991*v))*r**3-2*v**2*(-7560+v*(2591+58*v))*r**4
         +9*v**3*(176+v*(18+v))*r**5)/(d**3*r**12)+16128*w**2/r**8
        c=0
    else:
        V=L/r**2-6/r**3
        a=-72*(5*v-81+173/r)/r**8+864*w**2/r**5
        b=256*((139*v-13231)/r+36*(77-2*v)+15603/r**2)/r**10+16128*w**2/r**8
        c=-1152*v*L/r**10
    return f,df,dn,V,s.sympify([a,b,c][j])
def dar(l):
    v=l*(l+1)-2
    k=s.Rational(v*(v+2),12)
    return k,k+6*(1-2/r)/(r*(v*r+6))
def qpolys(l,e,j):
    f,df,dn,V,dV=data(l,e,j)
    k,W=dar(l)
    def D(z):return s.cancel(f*s.diff(z,r))
    h=-2*s.sympify(df).subs(r,2)
    u=s.cancel((df+h*s.diff(f,r))/f+dn)
    d=I*w*u.subs(r,2)*4/r**2
    p=D(u)+2*d
    q=s.cancel(D(d)-2*u*w*w-df*V-f*dV-h*s.diff(f*V,r)+2*u*f*V)
    if e:
        U=f*data(l,0,j)[3]
        assert s.cancel(W**2-D(W)-k**2-U)==0
        assert s.cancel(W**2+D(W)-k**2-f*V)==0
        a=s.cancel(p*W+q)
        b=s.cancel(p*(U-w*w+D(W))+q*W)
        p,q=map(s.cancel,(W*a-D(a)-b,W*b-D(b)-a*(U-w*w)))
    g=I*w*(1-8/r**2)
    # after dividing by x/r^2. Keep the denominator (v+3-3x)^m separate.
    out=[]
    for z in [2*p,(q+p*g)*r**2/f]:
        num,den=s.fraction(s.cancel(z.subs(r,2/(1-x))))
        m=s.degree(den,x)
        v=l*(l+1)-2
        scale=s.cancel(den/(v+3-3*x)**m)
        assert not scale.free_symbols
        a=s.Poly(num/scale,x,w)
        out.append([int(m),[[i,t,str(s.re(val)),str(s.im(val))] for (i,t),val in a.terms() if val]])
    return out
if __name__=='__main__':
    import json
    res={}
    for l in [2,3]:
        for e in [0,1]:
            for j in [0,1,2]:
                a=qpolys(l,e,j)
                print(l,e,j,[(m,len(z)) for m,z in a],flush=True)
                res[f'{l}{e}{j}']=a
    with open('operators.json','w') as F:json.dump(res,F,indent=1)

