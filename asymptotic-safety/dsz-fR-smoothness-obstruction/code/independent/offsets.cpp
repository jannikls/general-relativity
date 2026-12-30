#include "solver.hpp"
// Independent scalar parameter domains around the four offset roots.
// Retain a linear model and all residual spill products in the interval error.
void offset(string eps,string center){
    A e=dec(eps),c=dec(center),d=dec("1e-10"),p=-pi2()*364/10000;
    Basis line(1);
    Path y(line,0,{pi2()*c,p,0});
    y.coeff[line.at(1,0)][0]=pi2()*d;
    start(y,pow2(-11),36,1);
    march(y,dec(".66"),36,-1,.106,.0045);
    march(y,a0()-e,36,-1,.106,.012);
    cout<<"offset "<<eps<<" height "<<center<<" radius 1e-10"<<endl;
    for(int s:{-1,1}){
        State u;
        for(int j=0;j<3;j++)
            u[j]=inflate(y.coeff[0][j]+s*y.coeff[line.at(1,0)][j],y.err[j]);
        A b=field(a0(),u,2).rhs()/pi2();
        cout<<"sign "<<s<<" value "<<str(b,10)<<endl;
        check(0<s*b,"endpoint sign");
    }
}
int main(int argc,char** argv){
    check(argc==2,"bits");prec=stoi(argv[1]);flint_set_num_threads(1);
    cout<<"precision "<<prec<<endl;
    offset(".03",".0284005448289");offset(".01",".0293765142864");
    offset(".003",".0299434568373");offset(".001",".0302293269726");
    A h=dec("-.17512670205700585366343703"),p=dec("-.36597066400340318343582622");
    h=inflate(h,dec("5e-27"));p=inflate(p,dec("5e-27"));
    State Y{h,p,qroot(a0(),h,p,2)};
    A z=along(a0(),Y,0,2).rhs().d/(1-field(a0(),Y,2).lam());
    auto B=Flow<Jet>(Jet(a0(),1),Jet(h),Jet(p),Jet(Y[2]),2).rhs();
    A coeff=(B.d-z)/pi2();
    check(dec("-.279")<coeff&&coeff<dec("-.278"),"frozen coefficient");
    cout<<"analytic coefficient "<<str(coeff,14)<<endl;
    A H=pi2()*dec("1.3266"),P=pi2()*dec(".7521"),Q=qroot(6,H,P,6);
    auto f=F(6,H,P,Q,6);
    cout<<"published six lambda "<<str(f.lam(),15)<<" S unscaled "<<str(f.s/pi2(),12)<<endl;
    check(0<f.s,"S6");
    H=pi2()*dec(".0299");P=-pi2()*dec(".0364");Q=qroot(0,H,P,1);
    cout<<"published zero S unscaled "<<str(F(0,H,P,Q,1).s/pi2(),12)<<endl;
    check(F(0,H,P,Q,1).s<0,"S0");
    cout<<"verified"<<endl;
}
