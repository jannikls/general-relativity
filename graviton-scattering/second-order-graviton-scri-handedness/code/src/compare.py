"""Generate a separate m=0 mixed coordinate-Ricci source using the general tensor code.
Compare at nonzero W, where the endpoint formula cannot substitute for a volume integral.
"""
import contextlib,subprocess,shutil,tempfile
from pathlib import Path
src=Path(__file__).parent.resolve()
changes=[
('h=s.zeros(4);P=3*p','h=s.zeros(4);P=s.legendre(2,x)'),
('def projected(odd):','def projected(c):'),
('A=metric("e",2,odd);B=metric("o",-2,odd)','A=metric("e",0,False);B=metric("o",0,True)'),
('g1=gam(A,a,2,g0);g2=gam(B,b,-2,g0)','g1=gam(A,a,0,g0);g2=gam(B,b,0,g0)'),
('s.legendre(3,x),x)*s.Rational(7,24)','s.legendre(c,x),x)*s.Rational(2*c+1,2*c*(c+1))'),
("'projected',odd","'projected',c"),
('def emit(odd):','def emit(c):'),('rt,rs=projected(odd)','rt,rs=projected(c)'),
("('bb' if odd else 'ee')","str(c)"),
("print(' return 4*r*result/10;","print(' return 4*r*result/'+str(c*(c+1)-2)+';"),
('for parity in [False,True]','for parity in [2,4]')]
code=(src/'odd.py').read_text()
for old,new in changes:
    assert code.count(old)==1,old
    code=code.replace(old,new)
with tempfile.TemporaryDirectory(dir=src.parent) as tmp:
    path=Path(tmp)
    for name in ['angular.hpp','radial.hpp','ball.hpp','direct.hpp','build.sh']:
        shutil.copyfile(src/name,path/name)
    with (path/'mixed_generated.hpp').open('w') as f,contextlib.redirect_stdout(f):
        exec(code,{})
    metric=(src/'odd.hpp').read_text().split('#include "odd_generated.hpp"')[0]
    integrator=(src/'odd_solver.hpp').read_text()
    integrator=integrator[integrator.index('Result odd_direct'):].replace('odd_direct(C w,C W,char same)','alternate(C w,C W,int c)').replace("Mode E{same,2,w+W/2},B{same,2,-w+W/2},P{'B',3,W};","Mode E{'Z',2,w+W/2},B{'B',2,-w+W/2},P{'B',c,W};")
    main=metric+'''
#include "direct.hpp"
#include "mixed_generated.hpp"
struct OddSource {
 Mode E,B,P;
 C operator()(C r,Y e,Y o)const{
   C a=-I()*E.w,b=-I()*B.w;
   return (P.l==2?odd_2:odd_4)(r,lapse(r),a,b,metric(r,a,e,false),metric(r,b,o,true));
 }
};
'''+integrator+'''
int main(){
 C w=rat(3,10);
 for(int bits:{256,512}) for(int c:{2,4}) for(int k:{100,10000}){
    prec=bits;
    C W=rat(1,k);
    auto d=direct(w,W,2,2,c),t=alternate(w,W,c);
    C err=magC(t.S-d.S);
    cout<<"bits "<<bits<<" Mw 0.3 c "<<c<<" W 1/"<<k<<" twist "<<re(d.S).str(15)<<" "<<im(d.S).str(15)
        <<" coordinate Ricci "<<re(t.S).str(15)<<" "<<im(t.S).str(15)<<" abs disagreement "<<err.str(8)<<endl;
    check(err<rat(1,100000000),"finite-W independent check");
 }
}
'''
    (path/'main.cpp').write_text(main.replace('#pragma once',''))
    subprocess.run(['bash','build.sh'],cwd=tmp,check=True)
    subprocess.run(['./release'],cwd=tmp,check=True)
