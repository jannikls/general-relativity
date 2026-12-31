#pragma once
#include "static.hpp"
struct C{
    acb_t z;
    C(long a=0){acb_init(z);acb_set_si(z,a);}
    explicit C(const B&x){acb_init(z);acb_set_arb(z,x.a);}
    C(const C&x){acb_init(z);acb_set(z,x.z);}
    C& operator=(const C&x){acb_set(z,x.z);return *this;}
    ~C(){acb_clear(z);}
};
#define CBIN(OP,Fn) C operator OP(const C&a,const C&b){C r;Fn(r.z,a.z,b.z,prec);return r;}
CBIN(+,acb_add) CBIN(-,acb_sub) CBIN(*,acb_mul) CBIN(/,acb_div)
C operator^(const C&x,unsigned n){C r;acb_pow_ui(r.z,x.z,n,prec);return r;}
C sqrta(const C&x,int analytic){C r;acb_sqrt_analytic(r.z,x.z,analytic,prec);return r;}
struct Params{int index,mode;C b,p;};
int integrand(acb_ptr out,const acb_t in,void* raw,slong order,slong){
    check(order<=1,"calc order");auto& u=*static_cast<Params*>(raw);
    auto& p=u.p;auto& b=u.b;C y;acb_set(y.z,in);
    C F=1-2*y,z=y*y,L=b*b*z,R=1-F*L;
    if(u.index==1)R=((1+p*z)^2)-(F+p*z)*L;
    if(u.index==2)R=R-p*z*L;
    if(u.index==3)R=1-(1-2*y/(1+2*p*y*z))*L;
    if(u.index==4){C v=1+p*z;R=1-(1-2*y/(v*sqrta(v,order)))*L;}
    if(u.index==5){C n=((1-p*y)^3)*(F+3*p*y);R=1-n*L/(n+2*y-p*z);}
    if(u.index==6){C n=((1-p*y)^3)*(1-C(twinH)*y);R=1-n*L/(n+2*y-p*z);}
    C W=sqrta(R,order),ans=b/W;
    if(u.mode==1)ans=1/(W*R);
    if(u.mode==2)ans=b*z*(L-2)/(2*W*R);
    if(u.mode>=3){
        C f,g;
        switch(u.mode){
        case 3:f=40*(y^7);g=8*(27-49*y)*(y^6);break;
        case 4:f=(1408*y-1024)*(y^9);g=(8576*y-4608)*(y^9);break;
        case 5:f=(1+26*y+66*z/5+96*y*z/5-80*z*z)*y*z/3;
               g=(1+y+52*z/3+2*y*z+16*z*z/5-368*y*z*z/3)*z;break;
        }
        ans=b*((f-g)/F+f*L/R)/(2*W);
    }
    acb_set(out,ans.z);return 0;
}
B quad(int i,B b,B rs,int mode){
    Params input{i,mode,C(b),C(cases[i].param)};
    C a(0),d(1/rs),v;mag_t tol;mag_init(tol);
    long goal=mode?27:69;
    mag_set_ui_2exp_si(tol,1,-goal);
    acb_calc_integrate_opt_t opt;acb_calc_integrate_opt_init(opt);
    int status=acb_calc_integrate(v.z,integrand,&input,a.z,d.z,goal,tol,opt,prec);
    mag_clear(tol);
    check(!status&&acb_is_finite(v.z)&&arb_contains_zero(acb_imagref(v.z)),"quadrature i="+to_string(i)+" mode="+to_string(mode));
    B z;arb_set(z.a,acb_realref(v.z));return z;
}
B impact(int i,int n,B rs,B center){
    B e("5e-13"),lo=center-e,hi=center+e;
    for(int j:{-1,1}){
        B b=center+j*e,m=i==1?cases[1].param/sq(b):B(0);
        B test=quad(i,b,rs,0)-(2*n+1)*ell('K',m);
        check(pos(j*test)&&pos(1-m)&&pos(27*cases[i].D-sq(b))&&pos(b),"finite root "+test.str());
    }
    return hull(lo,hi);
}
B roundOut(B y,long digits){
    // Outward quantization onto a fixed decimal grid. Verify containment.
    B scale=B(10)^digits;
    B u=upper(y*scale),l=lower(y*scale);
    arf_ceil(arb_midref(u.a),arb_midref(u.a));arf_floor(arb_midref(l.a),arb_midref(l.a));
    B z=hull(l,u)/scale;check(arb_contains(z.a,y.a),"round");return z;
}
void finite(const vector<string>& seeds){
    B rs[]={B("2.16"),B("2.40"),B("2.45"),B("2.60")};
    B widths[7][2][2],ratio[7][2],der[4][8];
    for(int i=0;i<7;i++){
        B bs[8];
        for(int j=0;j<8;j++){
            int n=1+j/4;B R=rs[j%4];
            B b=impact(i,n,R,B(seeds[8*i+j+(i==6?12:0)]));bs[j]=b;
            out("finite/"+models[i]+"/b"+to_string(j),b,36);
            if(!i){
                B db=quad(0,b,R,1);
                B da=quad(0,b,R,2)-(2*n+1)*pi()/(8*sq(b));
                for(int op=0;op<3;op++)der[op][j]=-(quad(0,b,R,op+3)+9*dd[op]*da)/db;
            }
        }
        if(i==6){
            // Left witness has negative W1 error and positive W2 error.
            // Right witness has the reverse signs. See DISCOVERY.md.
            for(int j:{0,1})for(int n:{0,1}){
                B y=j==0?B("2.376"):B("2.648");
                B b=impact(6,n+1,y,B(seeds[68+2*j+n]));
                B diff=b-bs[4*n+j]-widths[1][0][n];
                check(pos((j==n?-1:1)*diff),"two-width witness");
                string tag="witness/"+to_string(j)+"/";
                out(tag+"beta"+to_string(n+1),b,36);
                out(tag+"error"+to_string(n+1),diff,20);
            }
        }
        for(int k=0;k<2;k++){
            string key="finite/"+models[i]+"/"+to_string(k)+"/";
            for(int n=0;n<2;n++){
                B w=bs[4*n+2*k+1]-bs[4*n+2*k];check(pos(w),"positive width");
                out(key+"W"+to_string(n+1),w,26);widths[i][k][n]=w;
            }
            B ratio0=widths[i][k][1]/widths[i][k][0];
            ratio[i][k]=ratio0;out(key+"ratio",ratio0,26);
            out(key+"bias",ratio0*expo(pi()*root(cases[i].U))-1,17);
            if(i>1){
                out(key+"shift",ratio0/ratio[1][k]-1,15);
                out(key+"sigma",magB(ratio[1][k]/ratio0-1)/3,15);
            }
        }
        check(!arb_overlaps(ratio[i][0].a,ratio[i][1].a),"source dependence");
    }
    for(int op=0;op<4;op++)for(int k=0;k<2;k++){
        B delta=0;
        for(int n=0;n<2;n++){
            int j=4*n+2*k;
            delta=delta+(2*n-1)*(der[op][j+1]-der[op][j])/widths[0][k][n];
        }
        string key="linear/"+ops[op]+"/finite"+to_string(k);
        out(key,op==3?B(0):roundOut(delta,5),9);
    }
}
