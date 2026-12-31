"""Independent dyad contractions, curvature, branch inputs. No upstream imports."""
from itertools import product,combinations
import sympy as s
sy=s.symbols
zero=s.S.Zero
p,e,E,P=range(4)
directions='peEP'
def eq(name,f,g=0):
    d=s.cancel(f-g)
    if d!=0: raise ValueError(name,s.factor(d))
    print("ok",name)
def reject(name,f):
    d=s.factor(f)
    if d==0: raise ValueError("undetected "+name)
    print("REJECT",name,":",d)
def deriv(f,table):
    return sum((s.diff(f,a)*b for a,b in table.items()),zero)
def partitions(counts):
    return {tuple(sorted((part,tuple(n-m for n,m in zip(counts,part)))))
            for part in product(*(range(n+1) for n in counts)) if sum(part)==2}
k,sig,r,t,A,m,S,N=sy('kappa sigma r t A m S N')
kb,sb,rb,B,C,mb,Sb,Nb=sy('kb sb rb B C mb Sb Nb')
beta=[-k,-sig,-r,-t]
gamma=[-A,-m,-S,-N]
betabar=[-kb,-rb,-sb,-B]
gammabar=[-C,-Sb,-mb,-Nb]
def off(i,j):
    # Direction j = unprimed bit times primed bit.
    g=[zero]*4
    g[j^2]=(gamma if j&2 else beta)[i]
    g[j^1]=(gammabar if j&1 else betabar)[i]
    return s.Matrix(g)
def br(i,j):return off(i,j)-off(j,i)
L,H,X,W,V=sy('Psi0 Psi1 X Psi3 Psi4')
Lb,Hb,Y,Wb,Vb=sy('Psib0 Psib1 Y Psib3 Psib4')
Psi=[L,H,X,W,V]
def curvature(i,j):
    a,b=divmod(i,2);c,d=divmod(j,2)
    return (d-b)*s.Matrix([[Psi[a+c+1],Psi[a+c+2]],[-Psi[a+c],-Psi[a+c+1]]])
def da(i,j):
    return curvature(i,j)[0,0]-gamma[i]*beta[j]+gamma[j]*beta[i]
conj=dict(zip([k,sig,r,t,A,m,S,N,*Psi],[kb,sb,rb,B,C,mb,Sb,Nb,Lb,Hb,Y,Wb,Vb]))
dual=[p,E,e,P]
def bracket(i,j,u,v,F,grad):
    return br(i,j).dot(s.Matrix(grad))-(u*da(i,j)+v*da(dual[i],dual[j]).xreplace(conj))*F
def implicit(i,a):return sy(directions[i]+str(a))
def ric(i,j,upper=False):
    a=gamma if upper else beta
    f=curvature(i,j)[0,1] if upper else curvature(i,j)[1,0]
    return -implicit(i,-a[j])+implicit(j,-a[i])-br(i,j).dot(s.Matrix(a))-f
def divergence(values,D):
    # Actual bit strings, one term per slot, no multiplicity formula input.
    def component(i,bits):
        z=D(i,values[sum(bits)])
        for n,b in enumerate(bits):
            alt=list(bits);alt[n]=1-b
            z-=(gamma if b else beta)[i]*values[sum(alt)]
        return s.expand(z)
    n=len(values)-1
    return [component(i,[1]+[1]*q+[0]*(n-1-q))-component(i+2,[0]+[1]*q+[0]*(n-1-q))
            for i in [p,e] for q in range(n)]
adapt={k:0,sig:0,kb:0,sb:0,L:0,H:0,Lb:0,Hb:0}
def specialized(dic):
    return {**dic,**{implicit(i,z):0 for z,val in dic.items() if not val for i in range(4)}}
kund=specialized({**adapt,r:0,rb:0,W:0,Wb:0})
held=specialized({**adapt,t:0,B:0,A:0,C:0,S:0,Sb:0})
def linvals(i,f):
    return deriv(f,{a:implicit(i,a) for a in s.sympify(f).free_symbols})
if __name__=="__main__":
    print('SymPy',s.__version__)
    for typ,counts,n in [('I',[1]*4,3),('II',[2,1,1],2),('III',[3,1],1),('D',[2,2],2),('N',[4],1)]:
        print(typ,sorted(partitions(counts)))
        assert len(partitions(counts))==n
    x,y,f,g,u,v,w=sy('x y f g u v w')
    F=sy('F0:3')
    for n,vals in [(2,F),(4,Psi)]:
        res=divergence(vals,linvals)
        print('slot residuals',n,res)
        for i,j in product(range(2),range(n)):
            def get(d,h):
                return implicit(d,vals[h])-(n-h)*beta[d]*vals[(h+1)%(n+1)]-h*gamma[d]*vals[h-1]
            eq(f'slots {n} {i} {j}',res[i*n+j],get(i,j+1)-get(i+2,j))
    for label,frame in [('general',{}),('Kundt',kund),('Held',held)]:
        print(label)
        for i,j in combinations(range(4),2):
            print(directions[i]+directions[j],list(br(i,j).subs(frame)),da(i,j).subs(frame),
                  'lower,upper residuals',ric(i,j).subs(frame),ric(i,j,True).subs(frame))
    for case,data in [('II',[0,0,X,W,V]),('III',[0,0,0,W,0]),('D',[0,0,X,0,0]),('N',[0,0,0,0,V])]:
        z=divergence(data,linvals);print(case,z)
        q=data.index(next(a for a in data if a!=0))
        for i in range(2):eq(case+' GS '+str(i),z[i*4+q-2],-(5-q)*beta[i]*data[q])
    # Middle D field and type N (initial transport, no smooth existence assumption in code).
    middle=divergence([0,f,0],linvals)
    for i,rate in enumerate([r,t,A,m]):
        eq("D middle Maxwell "+directions[i],middle[[0,2,1,3][i]].subs(implicit(i,f),2*rate*f))
    eq("D normalization",(2*f*x*y)**2/(2*f**2/(3*X)),6*X*x*x*y*y)
    eq("N normalization",f*g*y**4/(f*g/V),V*y**4)
    for i,rate in enumerate([r,t]):
        eq("N scalar transport "+directions[i],
           (divergence([0,0,f],linvals)[2*i+1]/f+divergence([0,0,g],linvals)[2*i+1]/g-
            divergence([0,0,0,0,V],linvals)[4*i+3]/V),implicit(i,f)/f+implicit(i,g)/g-implicit(i,V)/V-rate)
    # Half-box = H_Pp-H_Ee, using symmetric Hessian of a weightless scalar.
    z1,z2=sy('ES PS')
    grad=s.Matrix([r,t,z1,z2])
    half=implicit(P,r)+r*z2-off(P,p).dot(grad)-implicit(E,t)-t*z1+off(E,e).dot(grad)
    eq("box(S)/(2S) follows from lower curvature",half+X,ric(E,P).subs(adapt))
    reject("impose free wave on D",s.cancel(2*half-2*ric(E,P).subs(adapt)))
    # III: both directional pairs solve Bianchi and the two middle Maxwell rows.
    eta=[]
    for i in range(4):
        bi=divergence([0,0,0,W,0],linvals)
        b=s.solve(bi[[2,6,3,7][i]],implicit(i,W))[0]/W
        h=s.solve(middle[[0,2,1,3][i]],implicit(i,f))[0]/f
        eta.append(s.cancel(b-2*h))
    print('III eta',eta)
    wedge=gamma[E]*beta[P]-gamma[P]*beta[E]
    eq('III bracket with ordinary eta',br(E,P).dot(s.Matrix(eta)),2*wedge)
    eq('III forced curl',da(E,P)+br(E,P).dot(s.Matrix(eta))/2,W)
    reject('III discard bracket',da(E,P)-W)
    reject('III eta zero in all slots',eta[0])
    # A null rotation iota -> iota+z o changes tau by z*r (up to conjugation choice).
    z=sy('z')
    eq('Held rotation',(t+z*r).subs(z,-t/r))
    eq('transverse rotation',(W+3*z*X).subs(z,-W/(3*X)))
    # A and B quadratic products in these contraction slots
    c,b=sy('c b')
    target=6*X*y*y*(x*x+c*x*y+b*y*y/4)
    eq("II A",(2*x*y+u*y*y)*(2*x*y+v*y*y)*3*X/2,target.subs({c:(u+v)/2,b:u*v}))
    eq("II B",y*y*(x*x+c*x*y+b*y*y/4)*6*X,target)
    reject("II B wrong last slot",y*y*(x*x+c*x*y+b*y*y/2)*6*X-target)
    # Remaining algebraic choices: null partners and opposite D factors.
    null_o=divergence([0,0,g],linvals)
    null_i=divergence([f,0,0],linvals)
    for i,rate in enumerate([r,t]):
        eq("null o GS slot "+directions[i],null_o[2*i],-beta[i]*g)
        eq("null o transport "+directions[i],null_o[2*i+1],implicit(i,g)-rate*g)
    for i,rate in enumerate([A,m]):
        eq("null iota GS slot "+directions[i],null_i[2*i+1],gamma[i+2]*f)
        eq("null iota transport "+directions[i],null_i[2*i],rate*f-implicit(i+2,f))
    eq("opposite D normalization",f*x*x*g*y*y/(f*g/(6*X)),6*X*x*x*y*y)
    eq("III polynomial slots",sum(s.binomial(4,j)*val*x**(4-j)*y**j for j,val in enumerate([0,0,0,W,0])),4*W*x*y**3)
    reject("III printed polynomial",4*W*x*y**3-4*W*x**3*y)
    print("SPIN PASS")
