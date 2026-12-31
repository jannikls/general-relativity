#pragma once
#include "ball.hpp"
#include <vector>
// Independent Arb quadrature of the unsplined torque for all harmonics
// at the run6302 nominal gap. See PROOF.md for all three error estimates.
struct Primitive{
    static constexpr int d=41;
    struct Block{B coeff[d+2];};
    int harmonic;
    vector<Block> v;
    B val(const Block& p,const B& h){
        B y=p.coeff[d+1];
        for(int i=d;i>=0;i--)y=p.coeff[i]+h*y;
        return y;
    }
    void add(){
        int center=4*int(v.size())+2;
        B c(center),m(harmonic),m1(harmonic+1),f[d],y;
        arb_hypgeom_bessel_j(f[0].t,m.t,c.t,prec);
        arb_hypgeom_bessel_j(y.t,m1.t,c.t,prec);
        f[1]=m*f[0]/c-y;
        B a=sq(c)-sq(m);
        for(int i=0;i<d-2;i++){
            // (c+h)^2 J'' + (c+h) J' + ((c+h)^2-m^2) J = 0
            B b=c*((i+1)*(2*i+1))*f[i+1]+(a+i*i)*f[i];
            if(i>=1)b=b+2*c*f[i-1];
            if(i>=2)b=b+f[i-2];
            f[i+2]=-b/(sq(c)*((i+1)*(i+2)));
        }
        Block p;
        for(int i=0;i<d;i++){
            p.coeff[i+1]=(c*f[i]+(i==0?B():f[i-1]))/(i+1);
        }
        p.coeff[d+1]=f[d-1]/(d+1);
        B left=v.empty()?B(0):val(v.back(),2);
        // Enclose the remainder once per block, uniformly for [-2,2].
        p.coeff[0]=widen(left-val(p,-2),B("3e-32"));
        v.push_back(std::move(p));
    }
    B at(const B& t){
        int i=int(arf_get_d(arb_midref(t.t),ARF_RND_NEAR)/4);
        check(i>=0&&i<5300,"radial range");
        while(int(v.size())<=i)add();
        B h=t-(4*i+2);
        between(h,"-2.00001","2.00001");
        return val(v[i],h);
    }
};
B vertical(B k,B z,B R,int n){
    if(n==0)return ex(-z*k)/sq(k);
    if(n==1){
        B a=k*R,b=z/(2*R);
        B H=(ex(-k*z)*erfcb(a-b)+ex(k*z)*erfcb(a+b))/2;
        return H/sq(k)+ex(-sq(a))*(2*R*ex(-sq(b))/sqroot(pi())-z*erfcb(b))/k;
    }
    B mu=n/sq(R),q=sqroot(sq(k)+mu),u=q*z,x=mu/(2*sq(q));
    B s=1+x*(u+3);
    if(n==4)s=s+sq(x)*(sq(u)+7*u+15)/2+powb(x,3)*(powb(u,3)+12*sq(u)+57*u+105)/6;
    return -k*ex(-q*z)*s/powb(q,3);
}
void direct_mode(int mode,int offset){
    constexpr int n=46;
    B x[n],w[n];
    for(int j=0;j<n;j++)arb_hypgeom_legendre_p_ui_root(x[j].t,w[j].t,n,n-1-j,prec);
    B eps(".0002"),s(".0535");
    bool inner=mode==120;
    B h(inner?".05433":".05413"),t(inner?".09858":".09862");
    B u1=B(inner?"13.0032":"23.5052")-eps,v1=B(inner?"22.9971":"25.9983")+eps;
    B u2=B(inner?"13.0046":"23.5062")-eps,v2=B(inner?"22.9980":"25.9997")+eps;
    int count=inner?120:18;
    auto amp=[&](B u,B v,B deg,B mass,B thick){
        B b=deg*pi()/180+2*atnb(2*eps/(u+v));
        return (mass/((count/2)*b*(sq(v)-sq(u))*thick)-B(".001162"))*sb((mode/2)*b)*count/(mode*pi());
    };
    B fac=8*sq(pi())*mode*B("66.743")
        *amp(u1,v1,B(inner?"1.4915":"9.9809"),B(inner?".65749":".22402"),h)
        *amp(u2,v2,B(inner?"1.4895":"9.9837"),B(inner?"1.19856":".40955"),t);
    check(0<fac && fac<30,"fac");
    Primitive P{mode,{}};
    B acc[4],r[4]={0,B(".037"),B(".0349"),B(".03339")};
    int orders[4]={0,1,4,2};
    for(int i=0;i<800;i++)for(int j=0;j<n;j++){
        B k=i+(1+x[j])/2;
        B f=fac*w[j]/2*(P.at(v1*k)-P.at(u1*k))*(P.at(v2*k)-P.at(u2*k))/powb(k,4);
        for(int a=0;a<4;a++){
            if(a==1 && i>=220)continue;
            auto W=[&](B z){return vertical(k,z,r[a],orders[a]);};
            acc[a]=acc[a]+f*(W(s)-W(s+h)-W(s+t)+W(s+h+t));
        }
    }
    acc[2]=acc[2]+acc[0];acc[3]=acc[3]+acc[0];
    // Match to the decimal response constants used by the stationary-point proof.
    ifstream in("stations.in"); string line;int used=0;
    for(int i=0;i<14;i++){
        getline(in,line);
        int j=(line=="N 0"?0:line=="G 37"?1:line=="E 34.9"?2:line=="Y 33.39"?3:-1);
        getline(in,line);getline(in,line);
        for(int m=0;m<285;m++){
            getline(in,line);
            if(m==4+offset&&j>=0){
                istringstream row(line);
                B coeff=readB(row),y=widen(acc[j],B("2e-12")),diff=y-coeff;
                cout<<"direct "<<mode<<" run6302 "<<string("NGEY")[j]<<" torque "<<y<<" difference "<<diff<<"\n";
                between(diff,"-1e-8","1e-8");used++;
            }
        }
    }
    check(used==4,"direct matches");
}
void direct(){direct_mode(120,0);direct_mode(18,95);direct_mode(54,190);}
