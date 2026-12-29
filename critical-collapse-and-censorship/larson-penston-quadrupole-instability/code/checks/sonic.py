"""Inject the missing fractional germ into the independent time-derivative system.
This is a numerical negative control. The indicial proof is in the accompanying article."""
from pathlib import Path
import subprocess
from decimal import Decimal as D
def check(folder,points):
    code=Path('shoot.cpp').read_text().split('Vec expand(')[0]
    start=code.index('    if(p.centre()){\n        R d=s*')
    stop=code.index('    for(auto &init:input)',start)
    code=code[:start]+'''    R lambda=A[1][1];
    if(!p.sound() || lambda<=1 || lambda>=2)throw runtime_error("strip");
    input={{0,1,0,0,0}};
'''+code[stop:]
    code=code.replace('if(abs(r)>','if(abs(r-lambda*init[i])>')
    code=code.replace('(i==l?j:0)-A[i][l]','(i==l?R(j+lambda):R(0))-A[i][l]')
    start=code.index('        R x0=p.xend()')
    code=code[:start]+r'''
        R Ls=L.at(0),hs=h.at(0);
        R predicted=-lambda*Ls/(2*hs);
        cout<<q<<" "<<s<<" "<<lambda<<" "<<predicted;
        for(int side:{-1,1})for(const char* x0:{"1e-4","1e-10","1e-20"}){
            R xx=side*R(x0);
            Vec V(5),dV(5);
            for(int i=0;i<5;i++){
                for(int j=N-1;j>=0;j--)V[i]=V[i]*xx+y[i][j];
                for(int j=N-1;j>=1;j--)dV[i]=dV[i]*xx+j*y[i][j];
            }
            R K=V[0],T=V[1],C=V[2],Q=V[3],P=V[4],bb=b.eval(xx),ll=L.eval(xx);
            R B=T-bb*K,M=Q-bb*C,X=xi.eval(xx),phi=K+X*C,aa=a.eval(xx),mm=m.eval(xx);
            R DB=ll*(1-xx*xx)*(dV[1]-bb*dV[0]+lambda*B/xx)+s*Da.eval(xx)*K;
            R first=-2*n.eval(xx)*phi-M-(bb+2*mm)*P;
            R rest=2*X*aa*first+ang.eval(xx)*phi-2*X*Z.eval(xx)*C
                   +2*X*(nu.eval(xx)*aa+mm+aa)*P+X*X*aa*Q+X*(mm+2*aa)*T+X*M-2*B;
            // Strip |x|^lambda, then multiply by x. The two sides should
            // have the same finite nonzero limit after this rescaling.
            R scaled=xx*(-DB-((s+2)*ll-s+w.eval(xx))*B+rest)/(2*h.eval(xx));
            cout<<" "<<scaled;
        }
        cout<<endl;
    }
    return {};
}
int main(){
    mpf_set_default_prec(384);q.set_prec(384);g.set_prec(384);N=24;
    cout<<setprecision(50);
    R a,s;
    while(cin>>q>>a>>s){
        g=1+q;
        advance({1,1,start(a)},s);
    }
}
'''
    path=folder/'fractional.cpp'
    path.write_text(code)
    exe=folder/'fractional'
    subprocess.run(['sh','build.sh',str(path),'-o',str(exe)],check=True)
    data=''.join(f"{p['q']} {p['a']} {s}\n" for p in points for s in ('.341',p['s'],'.420'))
    out=subprocess.check_output([str(exe)],input=data,text=True)
    count=0
    for line in out.splitlines():
        q,s,lam,expected,*obs=map(D,line.split())
        if not (1<lam<2 and expected<0):raise AssertionError('sonic index')
        for side in [obs[:3],obs[3:]]:
            diffs=[abs(1-y/expected) for y in side]
            if not (diffs[2]<diffs[1]<diffs[0] and diffs[2]<D('1e-16')):raise AssertionError(diffs)
            # Absolute density / distance grows as |x|^(lambda-2).
            if abs(side[2]/side[0])*D(10)**(16*(2-lam))<=1:raise AssertionError('Lipschitz')
            count+=1
        if s not in (D('.341'),D('.420')):
            print('fractional germ',q,'density exponent',f'{lam-1:.10f}','scaled coefficient',f'{expected:.10f}')
    if count!=len(points)*6:raise AssertionError('germ count')
    print('REJECT fractional germ in Lipschitz density, both sides,',count,'tests')
