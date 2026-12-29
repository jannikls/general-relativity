"""Check exterior profiles with independent Arb enclosures."""
from signed_chart import A,S,Leaf,ctx,front,num,nearzero,require,H
from vary import Mat,framejet,inversejet,euler,ricci,basis,size,past,D
import flint

class Run:
    def __init__(self):
        self.events=0
        self.controls=0
        self.worst=A(0)
        self.active=[]
    def clean(self,name,j,expected):
        el,lhs,T,dT=euler(name,j)
        for t in el.entries(): nearzero(t)
        err=size(el)
        self.worst=max(self.worst,err)
        self.events+=1
        nearzero(T+expected[0])
        for i in D: nearzero(dT[i]+expected[i+1])
        rr,R,g,h=ricci(j)
        if expected[0]>0:
            require(rr>0,'nonpositive curvature')
            self.active.append(rr)
        else:
            for t in R.entries(): nearzero(t)
            nearzero(rr)
        return err,size(lhs),rr,g,h
    def perturb(self,name,j,tag):
        # A non-spherical coframe jet change, with no restriction on variation slots.
        e,de,dd=j
        mix=[u+Mat([[(17*i+5*a+11*b+3*i*b+7*a*i*b)%29-14 for b in D]
                    for a in D])/101 for i,u in enumerate(de)]
        wrongname='Q' if name!='Q' else 'A'
        kink=[row.copy() for row in dd]
        kink[1][1]=kink[1][1]+basis[2,0]/3
        vals=[]
        for kind,bad in [(name,(e,mix,dd)),(name,(e,de,kink)),(wrongname,j)]:
            el,*_=euler(kind,bad)
            passes=sum(not x.contains(0) for x in el.entries())
            require(passes and size(el)>A('1e-22'),'missed negative control')
            vals.append(str(passes)+'/'+num(size(el),5))
            self.controls+=1
        require(vals[0].startswith('16/'),'blind row in generic control')
        print('  controls',tag,'nonzero/max_abs',*vals)
    def event(self,l,z,label,attack=False):
        j=framejet(lambda a,b: l.frame(z,a,b))
        inv=inversejet(j)
        P=l.p[0]
        err,scale,rr,g,h=self.clean(l.name,j,[P,l.p[1],0,0,0])
        e=j[0]
        require(e.det()<0,'orientation')
        r=l.R*(1-z*z)**2
        Rr=(1-z*z)**2
        rz=-4*l.R*z*(1-z*z)
        norm=h[0,0]*Rr**2+2*h[0,1]*Rr*rz+h[1,1]*rz**2
        mass=r*(1-norm)/2
        require(norm>0,'nonspacelike areal gradient')
        phi,U,M,d=(o[0] for o in (l.phi,l.U,l.M,l.d))
        nearzero(mass-M+U*r**3/(12*phi))
        if l.name=='Q':
            require(mass<1 and (1-mass)*r**3<A('0.048'),'mass cap')
        if label.startswith('null'): nearzero(h[0,0])
        if label=='fold': require(h[0,0]>0,'wrong fold leaf type')
        if label.startswith('reg'): require(h[0,0]<0,'wrong outer leaf type')
        # Independent post-comparisons with (3), (9). Never inputs to euler or ricci.
        compare(l,z,r,mass,rr)
        print(' ',label,'z',num(z,6),'r',num(r,7),'det',num(e.det(),7),
              'inv',num(size(inv[0]),5),'EL_bound~',num(err,5),'partial_bound~',num(scale,5),
              'Ric2',num(rr,9),'1-m',num(1-mass,6))
        if attack: self.perturb(l.name,j,label)
        return j,inv
    def leaf(self,name,radius,full):
        l=Leaf(name,radius)
        print('leaf',name,'R',radius,'p',num(l.p[0]),'E',num(l.E[0]))
        at=self.event(l,A(0),'fold',full)
        if name=='Q':
            # Additional comparisons can be made from these enclosures alone.
            er,ez,ur,uz,_=l.frame(A(0),0,1)
            det=-(er*uz-ez*ur)[0]/(l.R*(3*l.m[0]-5*l.n[0])*2).sqrt()
            amp=l.k[0]/4/(2*l.M[0])**A('1.5')
            values=[l.p[0],det,self.active[-1],(l.b[0]-l.E[0])*3/(2*amp),l.p[0]*l.E[0]]
            for val in values: require(val.rel_accuracy_bits()>80,'fold accuracy')
            print('  fold_data',radius,*(val.str(35) for val in values))
        if full:
            zreg=A('0.24')
            for sign in (-1,1):
                tag='-' if sign<0 else '+'
                self.event(l,zreg*sign,'reg'+tag,True)
                self.event(l,l.null()*sign,'null'+tag)
            # Directly cross z=0. Test actual jets from both sides against fold jets.
            last=None
            for divisor in (512,4096):
                errors=[A(0) for _ in range(6)]
                for sign in (-1,1):
                    z=A(sign)/divisor
                    side=self.event(l,z,'near'+str(sign))
                    for i,(center,here) in enumerate(zip(at,side)):
                        for q,val in enumerate(remainders(center,here,z)):
                            errors[3*i+q]=max(errors[3*i+q],val)
                print('  Taylor errors at +/- 1/'+str(divisor),*(num(x,5) for x in errors))
                if last:
                    for k,(old,new) in enumerate(zip(last,errors)):
                        require(old>new*(8**(3-k%3))/2,'slow convergence through fold')
                last=errors
            # False reflection -B_- instead of the matched integration constant.
            bad=framejet(lambda a,b:l.frame(A(0),a,b,wrong=True))
            jumps=[size(at[0][0]-bad[0]),size(at[1][0]-inversejet(bad)[0])]
            require(min(jumps)>A("1e-6"),'missed discontinuity')
            print('  wrong reflection e/inverse jumps',*(num(x) for x in jumps))

def remainders(center,here,z):
    x,dx,d2=center
    y,dy,h2=here
    return (size(y-x-dx[1]*z-d2[1][1]*(z*z/2)),
            max(size(dy[i]-dx[i]-d2[1][i]*z) for i in D),
            max(size(h2[i][k]-d2[i][k]) for i in D for k in D))

def compare(l,z,r,mass,rr):
    ph=l.phi[0]
    php=l.phi[1]/l.p[1]
    U=l.U[0]
    c=-l.d[0]*r**3
    K=2*mass+c
    D0=1-2*mass/r
    # Compute d[(f e^0-j e^1)/D] and dJ wedge dr directly in our signed chart.
    data=[]
    for a,b in [(1,0),(0,1)]:
        er,ez,ur,uz,rj=l.frame(z,a,b)
        zz=S([z,b]); R=S([l.R,a]); v=zz*zz; x=(1-v)**2
        m,n,d=(t if a else S([t[0]]) for t in (l.m,l.n,l.d))
        J=zz*(rj*(2-v)*(m*(1+x+x*x)-n*(1+x+x*x+x**3+x**4))).sqrt()
        j=J/rj
        f=1-d*rj**2
        data.append(((f*er-j*ur)/(f*f-j*j),(f*ez-j*uz)/(f*f-j*j),J,rj))
    J=data[0][2][0]
    nearzero(J*J-2*r*(mass+c)-c*c)
    jac=data[0][2][1]*data[1][3][1]-data[1][2][1]*data[0][3][1]
    WJ=(data[1][0][1]-data[0][1][1])/jac
    Fp=r*H(l.name,S([l.p[0],1]),r)[1]
    nearzero(WJ+2*php*(J*J+K*K)/(r*D0**2*ph*Fp))
    det=(er*uz-ez*ur)[0]
    C=det*Fp/(2*jac)
    require(C<0,'incorrect signed product')
    Z=-2*(mass+c)/r+r*r*l.p[0]/2
    predicted=(U*U+(U-4*php*(J*J-c*c)/(C*r*r))**2+2*(U+php*Z/C)**2)/(4*ph**2)
    nearzero(rr-predicted)
    require(rr>U*U/(4*ph**2),'curvature bound')

def fronts(run):
    R=A(5)/2
    base=past(R,False)
    for s in (A('-1'),A(0),A('0.00002'),A('0.00005'),A('0.00025')):
        p=4*(-1/(1000*s)).exp() if s>0 else A(0)
        pp=p/(1000*s*s) if s>0 else A(0)
        frame=framejet(front('Q',s,R))
        err,t,rr,g,h=run.clean('Q',frame,[p,pp,0,0,0])
        diff=remainders(base,frame,A(0))
        if s<=0: require(max(diff)<A('1e-120'),'past jets disagree')
        print('front s',num(s,4),'p',num(p,6),'EL_bound~',num(err,4),'Ric2',num(rr,7) if s>0 else 'contains-zero',
              'jet differences',*(num(x,5) for x in diff))
    for name in ('A','B','E'):
        run.clean(name,base,[0]*5)

def end(run):
    for radius in (1000,10**6,10**12):
        r=A(radius)
        frame=past(r,True)
        err,t,rr,g,h=run.clean('Q',frame,[0]*5)
        nearzero(g[0,1])
        nearzero(g[0,0]+1-2/r)
        nearzero(g[1,1]*(1-2/r)-1)
        # Reconstruct Cartesian spatial metric derivatives at a non-axial normal.
        E,F,_=frame
        from vary import metric
        dg=F[1].transpose()*metric*E+E.transpose()*metric*F[1]
        n=[A(2)/7,A(3)/7,A(6)/7]
        def dn(k,i): return (int(k==i)-n[k]*n[i])/r
        def dh(k,i,j):
            return dg[1,1]*n[k]*n[i]*n[j]+(g[1,1]-1)*(dn(k,i)*n[j]+n[i]*dn(k,j))
        adm=r*r/4*sum(n[i]*(dh(j,i,j)-dh(i,j,j)) for i in range(3) for j in range(3))
        nearzero(adm-r/(r-2))
        require(0<adm-1<3/r,'ADM convergence')
        print('end r',radius,'ADM(r)',num(adm,17),'EL_bound~',num(err,4))
    # Conservative explicit strip and time normalization estimates.
    eps=A(1)/32768
    require(4*(-1/(2000*eps)).exp()<A('4e-7'),'front cap')
    require(5*eps<1,'compact causal barrier')
    for radius in (4,8,64,1024,2**40,2**48):
        r=A(radius)
        shift=A('0.288')*2*(2*r).sqrt()/r**4
        speed=1/(1-shift)
        require(shift<r**(-3)/r.sqrt() and speed<2 and eps*speed<1,'tail barrier')
        bound=17*r.sqrt()/(r-2)
        if radius>=2**40: require(bound<eps,'turn not inside strip')
        print('strip r',radius,'shift_bound~',num(shift,6),'speed_bound~',num(speed,9),
              'turn_ratio_bound~',num(bound,6) if radius>=8 else 'n/a')
    for t in [A(0),A(100),A(10000)]:
        r=(2+(t+15)/(2*A(2).sqrt()))**2
        require(t+14-2*A(2).sqrt()*(r.sqrt()-2)<0,'end not in frozen patch')
        print('common end |t|<=',num(t),'sufficient radius',int(r.ceil().unique_fmpz()))

if __name__=='__main__':
    print('python-flint',flint.__version__,'bits',ctx.prec,'threads',ctx.threads)
    run=Run()
    for name,r in [('Q',8),('A',16),('B',19),('E',13)]: run.leaf(name,r,True)
    for r in [2,'2.05',3,4,10,100,1024,10000,1000000,2**40]: run.leaf('Q',r,False)
    fronts(run)
    end(run)
    print('PASS events',run.events,'active',len(run.active),'slots',16*run.events,
          'max_abs_EL_bound~',num(run.worst,8),'min_active_Ric2',num(min(run.active),9),
          'rejected_EL_controls',run.controls,'bad_seams',4)
