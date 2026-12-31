# truth for vt2: sum over levels of (psi(xi)^2+psi(-xi)^2)/g * D with an independent sinc-DVR solver and direct kernel values
import sys,subprocess,numpy as np
J=int(sys.argv[1]);EV=sys.argv[2]
P=np.array([[float(x) for x in l.split()[1:]] for l in sys.stdin if l.startswith('pt ')])
idx=[];be=[];am=[]
for i,(xi,p,t) in enumerate(P[:,:3]):
    y=p**(1/3);al=(t-p*p/4)/y**2;EM=26.
    L=np.sqrt(max(al,0)+np.sqrt(EM/y)+3)+1.;h=min(.16,.6*np.pi/np.sqrt(EM/y+25+max(-al,0)));n=int(L/h)+1
    x=h*np.arange(-n,n+1);I=np.arange(len(x));D=I[:,None]-I[None,:]
    T=np.where(D==0,np.pi**2/3,2*(-1.)**D/np.where(D==0,1,D)**2.0)/h**2
    e,v=np.linalg.eigh(T+np.diag((x*x-al)**2+2*J*x));k=e*y<EM
    for m in np.where(k)[0]:
        s=sum((np.sinc((u-x)/h)@v[:,m])**2/h for u in (y*y*xi,-y*y*xi) if abs(u)<L+1)
        idx.append(i);be.append(e[m]*y/2);am.append(s*np.sqrt(y))
idx=np.array(idx);be=np.array(be);am=np.array(am)
r=subprocess.run([EV,'160','2'],input=np.stack([be,P[idx,2],P[idx,1]],1).tobytes(),stdout=subprocess.PIPE,stderr=subprocess.PIPE)
d=np.frombuffer(r.stdout);bad=np.isnan(d);print(r.stderr.decode().strip())
d=np.where(bad,0,d);F=np.bincount(idx,am*d,len(P));G=np.bincount(idx,am*np.maximum(d,0),len(P))
low=P[:,7];viol=low>F+1e-6*(1+abs(F));vg=P[:,3]>G+1e-6*(1+G)
print('J',J,'points',len(P),'violations of the sum',viol.sum(),'violations of the gain',vg.sum(),'median gain ratio %.3f'%np.median((P[:,3]/np.maximum(G,1e-300))[G>1e-3]))
for i in np.where(viol)[0][:4]:print('  ',P[i],F[i])
