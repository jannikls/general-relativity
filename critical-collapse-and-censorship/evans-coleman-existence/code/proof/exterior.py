"""Continue in the parameter for which d/dσ is the similarity derivative."""
def product(a,b,j):
    return sum(a[i]*b[j-i] for i in range(j+1))

def jet(initial,m):
    t,a,n=[[x] for x in initial]
    tn=[]; an=[];u=[];v=[];w=[];f=[];s=[]
    for j in range(m):
        e=int(j==0)
        tn.append(product(t,n,j))
        an.append(product(a,n,j))
        # t'=t(-1-3a+4tn/3), a'=(1-a)[tn+a tn/3-3(1+a)/2]
        u.append(-e-3*a[j]+4*tn[j]/3)
        v.append(tn[j]+product(a,tn,j)/3-3*(e+a[j])/2)
        # 12(t-1)n'= -tn*n*(4a(t-1)+36t-20)-18an+66 a tn+66tn-18n-36(a+1)
        w.append(4*(product(a,t,j)-a[j])+36*t[j]-20*e)
        f.append(product(tn,n,j))
        p=-product(f,w,j)-18*an[j]+66*product(a,tn,j)+66*tn[j]-18*n[j]-36*(a[j]+e)
        s.append((p/12-sum(t[j-i]*s[i] for i in range(j)))/(t[0]-1))
        t.append(product(t,u,j)/(j+1))
        a.append((v[j]-product(a,v,j))/(j+1))
        n.append(s[j]/(j+1))
    return t,a,n

def exterior(B,initial):
    step=B(1)/200
    y=initial
    assert y[0]*y[1]<3
    for i in range(220):
        # A first-exit test supplies a rough range for the remainder coefficient.
        wide=[B(v,B('0.02')) for v in y]
        for j in range(5):
            f=[v[1] for v in jet(wide,1)]
            if j==0:assert all(abs(v)*step<B('0.02') for v in f)
            wide=[v+B(step/2,step/2)*r for v,r in zip(y,f)]
        t,a,n=wide
        l=-B(1)/2-3*a/2+2*t*n/3
        assert t>1 and l>B('0.01') and a>0 and a<1 and t*a*a<3
        assert (1+a/3)*t*n-3*(1+a)/2>0
        m=17
        p=jet(y,m-1)
        r=jet(wide,m)
        y=[sum(z*step**k for k,z in enumerate(v))+w[m]*step**m for v,w in zip(p,r)]
    t,a,n=y
    print('exterior',t.str(13),a.str(13),n.str(13),'ta-3',(t*a-3).str(10))
    assert t*a>3 and t>B('3.7308') and t<B('3.731')
    print('PASS polar infinity bracket')
