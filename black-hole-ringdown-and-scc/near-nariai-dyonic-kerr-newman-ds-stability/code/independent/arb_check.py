"""Independent spot checks. No file reads, shared code, spin table or stored bounds.
Reconstruct the quartic spin map by solving its differential identity.
"""
from flint import acb as C, arb as R, acb_mat as Mat, ctx
from itertools import product
import json
ctx.prec=320
ctx.threads=1
I=C(0,1)

def need(p,label):
    if not p:
        raise ArithmeticError(label)

class Test:
    def __init__(self,x,c,a):
        self.x,self.c,self.a=x,c,a
        roots=[x,R(1),c,-x-c-1]
        h=1/(sum(r*r for r in roots)/2+a*a)
        q=-h*roots[0]*roots[2]*roots[3]-a*a
        M=-h*sum(r**3 for r in roots)/6
        k=((M*M-q*(1-h*a*a))**2+4*h*a*a*q*q).sqrt()
        e=(k-M*M+q*(1-h*a*a))/(2*q*h)
        self.Q,self.M,self.h,self.e,self.k=q.sqrt(),M,h,e,k
        self.O=lambda r:a*(1+h*a*a)/(r*r+a*a)
        self.K=lambda r:h*(r-x)*(r+x+1+c)
        self.R=(1+c)/2
        self.d=c-1
        self.minima={}
        self.counts={}
        need(0<e and e<R('.1') and q>0,'geometry')

    def check(self,key,v):
        need(v>0,(key,v))
        self.counts[key]=self.counts.get(key,0)+1
        self.minima[key]=min(self.minima.get(key,float('inf')),float(v.lower()))

    def flux(self,m,lam,tau):
        a,h,Q,M,e,k=self.a,self.h,self.Q,self.M,self.e,self.k
        omega=m*self.O(self.R)+tau*lam
        Z=((a*a+e)*omega-a*(1+h*a*a)*m)*Q/k
        W=Q*omega-h*Q*Q*Z
        v=M/Q
        u=a*a/e
        E=e/(Q*Q)
        b=1+u
        L=E*b
        f=b-v*v
        z,w=I*Z,I*W
        def system(r):
            P=r*r-E
            nu=v*r-1
            D=(r*r+E*u)*(L-f*r*r)+L*(1-2*v*r)
            dD=2*r*(L-f*(2*r*r+E*u))-2*L*v
            A=(L*b+E*(u-1)*v*v/2)*r-L*v/2-L*lam*nu+L*w*P-(L*u+f*r*r)*z
            B=L*((E*v+3*r*r*v-4*r)/2-lam*P-2*z*nu)
            G=(-3*u*v*L+f*v*r*r-4*f*r)/2+lam*(L*u+f*r*r)-2*L*nu*w
            return D,dD,((A,B),(G,-A))
        # Recover 20 unknowns from the polynomial differential equation,
        # sampled at 8 regular radii, with one detuned normalization.
        rows=[]
        for j in range(8):
            r=R(2*j-7)/3
            D,dD,A=system(r)
            for i,l in product(range(2),repeat=2):
                row=[]
                for u0,v0 in product(range(2),repeat=2):
                    for n in range(5):
                        term=(A[v0][l]*(i==u0)-A[i][u0].conjugate()*(l==v0))*r**n
                        if u0==i and v0==l:
                            term+=D*n*r**(n-1)-dD*r**n
                        row.append(term)
                rows.append(row)
        r=1/Q
        _,dD,_=system(r)
        P=r*r-E
        nu=v*r-1
        K=(L*w+f*z)*P+(u*L+E*f)*z
        norm=P*K*(dD*dD-4*K*K)/(8*L)
        need(abs(norm)>0,'detuning')
        rows.append([t*r**n for t in (P*nu,-nu**2,P**2,-P*nu) for n in range(5)])
        A=Mat(rows)
        rhs=Mat([[0]]*32+[[norm]])
        At=A.conjugate().transpose()
        coef=(At*A).solve(At*rhs)
        need((A*coef).contains(rhs),'flux residual')
        def det(r):
            vals=[sum(coef[5*i+n,0]*r**n for n in range(5)) for i in range(4)]
            D=system(r)[0]
            N=Mat(2,2,vals)
            val=N.det()*16384/(D*D*E*E*lam**6)
            need(val.imag.contains(0) and val.rad()<R('1e-40'),'spin determinant accuracy')
            return val.real
        val=det(R(0))
        need(val.overlaps(det(R(2))),'conservation')
        self.check('normalized flux determinant',val)
        # Compare with D3. The real frequency shift uses hQ², whereas
        # the expansion of the normalized polynomial requires f/E.
        n=1/lam
        W,Z=W*n,Z*n
        Y=v*n
        T=4-4*Y-3*Y**2
        X=16*b*W*Z
        t=Y*Y
        l=3*Y-2
        a0=-l*(v*v*(Y*(Y*(15*Y-46)-12)+24)+16*(2-Y)*t)
        a1=48-96*Y-120*t+296*t*Y-93*t*t+n*n*(128-128*Y-224*t)+256*n**4
        a2=-16*n*n*(3*t-8*Y+4+16*n*n)
        c=-l*(v*v*(4-9*t)+8*t)+f*(l*(17*t-4)+16*n*n*(2-Y))+8*f*f*n*n*l
        def expanded(H):
            A=a0+f*a1+f*f*a2-128*H*n**4
            J=256*H*n*n*(4*H*n*n-u*b*T)
            return (c*c-X*(A-256*H*u*n*n*Z*Z)+X*X*(12-12*Y-5*t-16*W*Z)
                    +256*b*b*W*W*n*n*(E*(T-16*W*Z)+4*n*n)+J*Z*Z)
        need(val.overlaps(expanded(f/E)),'D3 discrepancy')
        need(not val.overlaps(expanded(h*Q*Q)),'old mutation survived')

    def scores(self):
        z=self.a**2-R('.04')
        g=(R('1.807')+18*z+130*z*z+2*(R('.22')-self.x)).sqrt()-R('1.344')
        for s in (-1,1):
            yield s,0,R('1.93' if s<0 else '2.63'),R(0)
            yield s,1,R('1.74')+g if s<0 else R('2.45'),R('.40')
            yield s,2,R('2.27')+R('.9')*g,R('.70')
            yield s,7,R('5.52')+R('.9')*g,R('.70')

    def rows(self):
        from flint import acb_series as Series
        a,Q,M,e,k,d=self.a,self.Q,self.M,self.e,self.k,self.d
        W=Series([0,1],prec=2)
        for z,ri in [(1,R(1)),(-1,self.c)]:
            r=ri+z*d*W
            K=self.K(r)
            P=r*r-e
            U=(M*e-Q*Q*r)/(Q*P)
            T=3*M/(2*Q)+3*U
            B2=2*Q*(M*r-Q*Q)/(k*P)
            for s,j,L,_ in self.scores():
                lam=s*L
                Z=-j*self.O(ri)*(ri*ri-e)
                B=T-U-lam-I*z*B2*Z
                C0=-T-U-lam+I*z*B2*Z
                R12=z*B/((1-W)*K)
                R21=z*W*C0
                diag=(1+W*((1-W)*K).derivative()/((1-W)*K))/2
                diag+=I*z*j*self.O(ri)*W*(r+ri)/((1-W)*K)
                diag+=z*W*d*(-3*r/P+2*I*z*Q*Q*Z/(k*P))
                # Apply the left null row to R'(0) times the incoming seed.
                b=R12[0]
                ob=2*diag[1]*b-R12[1]+b*b*R21[1]
                self.check('first jet',(z*K[0]**2*ob/B[0]).real)
                Zi=Z+I*(a*a+e)*d*K[0]/(2*(ri*ri+a*a))
                self.check('collision',abs((T[0]-U[0]-lam-I*z*B2[0]*Zi).real))

    def paths(self):
        # Start directly from the unscaled radial system pulled back under
        # r=1+dt. Use its affine responses, including both tails at ±12.
        a,Q,M,e,k,d=self.a,self.Q,self.M,self.e,self.k,self.d
        def pull(t,jac,root):
            r=1+d*t
            P=r*r-e
            K=self.K(r)
            D=t*(1-t)*K
            Dp=(1-2*t)*K+d*t*(1-t)*self.h*(2*r+self.c+1)
            U=(M*e-Q*Q*r)/(Q*P)
            T=3*M/(2*Q)+3*U
            F=jac/(root*K.sqrt())
            def system(m,sig,lam):
                detune=(r*r+a*a)*sig+m*self.O(self.R)*(t-R('.5'))*(r+self.R)
                Z=(a*a+e)*d*sig-m*self.O(self.R)*(self.R**2-e)
                return (F*(I*T+2*Q*(M*r-Q*Q)*Z/(k*P)),
                        F*(lam+U),
                        jac*((3*Dp/4+I*detune)/D-3*d*r/P+2*I*Q*Q*d*Z/(k*P)))
            return system

        for j in range(-96,97):
            beta=1+I*R('.90')
            p=beta*j/8
            t=1/(1+(-p).exp())
            mat=pull(t,beta*t*(1-t),1/(2*(p/2).cosh()))
            c0=mat(0,0,0)
            def response(*args):
                return [u-v for u,v in zip(mat(*args),c0)]
            G,_,iF=response(0,1,0)
            g,_,iF0=response(1,0,0)
            _,W,_=response(0,0,1)
            V=-iF.real-abs(G.imag)
            for cost in (iF.imag-abs(G.real)-R('.0201')*abs(W.real)-V,
                         R('.35')*V-abs(iF0.real)-abs(g.imag),
                         R('.45')*V-abs(W.imag),
                         R('1.25')*V-abs(c0[0].imag)-abs(c0[1].imag)-abs(c0[2].real)):
                self.check('spiral',cost)
        for j in range(128):
            z=C(R.pi()*j/64,'2.35')
            t=(1-z.cos())/2
            mat=pull(t,z.sin()/2,z.sin()/2)
            for t0,horizon,other in ((R(0),R(1),self.c),(R(1),self.c,R(1))):
                di=self.O(self.R)*(R('.5')-t0)*(horizon+self.R)/(horizon*horizon+a*a)
                for s,j0,L,tilt in self.scores():
                    for eps in (-1,1):
                        m=eps*j0
                        a1,a2,a3=mat(m,m*di,s*L)
                        w0=m*self.O(horizon)*(1+self.c)/self.K(other)
                        # Upper triangle of (N A+A* N)/2 - drift N.
                        n=-eps*tilt-I*s
                        b=a1-I*a2
                        c=a1+I*a2
                        first=(n*c).real
                        last=(n.conjugate()*b).real
                        upper=n*(-I*a3.imag-w0)
                        self.check('ellipse leading',first)
                        self.check('ellipse determinant',first*last-abs(upper)**2)
        if self.d==0:
            K=self.K(1)
            om=self.O(1)
            U=(M*e-Q*Q)/(Q*(1-e))
            T=3*M/(2*Q)+3*U
            for sign,j,L,_ in self.scores():
                D=((sign*L+U)**2+(I*T-2*Q*(M-Q*Q)*om*j/k)**2)/K-(R('1.5')-2*I*om*j/K)**2
                self.check('Gauss parameters',R('.5')-abs(D.sqrt().imag))

def run():
    report={}
    for point in (('.21','1.01','.20'),('.215','1.02','.205'),('.22','1.03','.21'),
                  ('.22','1.01','.20'),('.21','1.03','.21'),('.215','1','.205')):
        u=Test(*map(R,point))
        for m,l,t in [(0,'-1.602','.041'),(1,'-1.61','-.044'),(-1,'2.63','.011'),
                      (2,'2.27','-.02'),(-7,'-5.6','.01'),(8,'7.5','.015')]:
            u.flux(m,R(l),R(t))
        u.rows()
        u.paths()
        report[','.join(point)]={k:[u.counts[k],format(v,'.8g')] for k,v in u.minima.items()}
    return report

if __name__=='__main__':
    print(json.dumps(run(),sort_keys=True,indent=2))
