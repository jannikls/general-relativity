# heat-mass bound against true (floating, large-basis) densities, sectors A and B
import numpy as np, math, random
random.seed(11)
def lev(c,N=110):
    l=np.arange(2,N+4,dtype=float);b=4/(l*(l+1));a=np.zeros(N+2);a[1:]=((l[1:]**2-4)/(l[1:]*np.sqrt(4*l[1:]**2-1)))
    X=np.diag(b)+np.diag(a[1:],1)+np.diag(a[1:],-1);Q=np.diag(l*(l+1)+c*c-4*c)-4*c*X-c*c*(X@X);Q=Q[:N,:N];w,v=np.linalg.eigh(Q);S=(v*np.sqrt((2*l[:N]+1)/2)[:,None]).sum(0);return w,S*S
wm={'A':(0,),'B':(0,)};n=0
for _ in range(600):
    c=math.exp(random.uniform(math.log(.05),math.log(60)));a=math.exp(random.uniform(math.log(.002),math.log(.3243)));u=a*c;d=math.sqrt(1-a*a)
    if u>25: continue
    for sec in 'AB':
        w,g=lev(c if sec=='A' else -c);acc=0
        for j in range(45):
            E=(w[j]-2)*a/math.sqrt(u*d);acc+=a*g[j]/2                       # u*ghat=a S^2/2
            if E<=.3: continue
            X=E/2+(4*math.sqrt(u) if sec=='A' else 0)
            m=min((math.sqrt(u)*X/k+.4732*a/2)/2*math.exp(k/X*E*math.sqrt(d)/2+(4*math.sqrt(u)*k/X if sec=='A' else 0)) for k in (.75,.95,1.1,1.3));n+=1
            if acc/m>wm[sec][0]: wm[sec]=(acc/m,a,u,E,j)
print('true mass/bound, %d points: worst'%n,wm)
