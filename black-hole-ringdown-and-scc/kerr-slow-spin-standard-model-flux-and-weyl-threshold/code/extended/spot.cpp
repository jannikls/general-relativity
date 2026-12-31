// Floating cross-check only. Use binary64 spectral data and 256-bit Acb
// for the two power series, without attaching a truncation certificate.
#define main oscillator_entry
#include "osc.cpp"
#undef main
#include <cmath>
struct Point {double b,t,p;};
double at(int j, Point pt){
 R beta,t,p;
 arb_set_d(beta.r,pt.b);arb_set_d(t.r,pt.t);arb_set_d(p.r,pt.p);
 const int r=16, n=r*r, m=-j-1;
 R s=R(j)/2, off=r*p/root(2), lambda=r*beta/root(2);
 C shift,a,c;
 acb_set_arb_arb(shift.z,s.r,t.r);
 acb_set_arb_arb(c.z,(0-off).r,off.r);
 acb_set_arb_arb(a.z,lambda.r,lambda.r);
 C F(1),Fp,H(1),Hp(m);
 for(int sign:{1,-1}){
   C now(1),last,factor,middle,term;
   for(int k=1;k<=(sign>0?3*n:n);k++){
     acb_mul_si(middle.z,c.z,sign*(2*k-m-2),bits);
     acb_mul_2exp_si(middle.z,middle.z,-1);
     acb_add(middle.z,middle.z,a.z,bits);
     acb_mul(term.z,middle.z,now.z,bits);
     if(sign>0){
       acb_submul_si(term.z,last.z,(k-m-2)*n,bits);
       acb_add_si(factor.z,shift.z,k,bits);
       acb_mul_si(factor.z,factor.z,-k,bits);
       acb_div(last.z,term.z,factor.z,bits);
       acb_add(F.z,F.z,last.z,bits);acb_addmul_si(Fp.z,last.z,k,bits);
     }else{
       acb_add_si(factor.z,shift.z,m+2-k,bits);
       acb_mul_si(factor.z,factor.z,m+2-k,bits);
       acb_addmul(term.z,last.z,factor.z,bits);
       acb_div_si(last.z,term.z,-k*n,bits);
       acb_add(H.z,H.z,last.z,bits);acb_addmul_si(Hp.z,last.z,m-k,bits);
     }
     acb_swap(now.z,last.z);
   }
 }
 C w;acb_mul(w.z,H.z,Fp.z,bits);acb_submul(w.z,Hp.z,F.z,bits);
 R absw=w.modulus(),power;
 arb_ui_pow_ui(power.r,r,j+2,bits);
 R u=beta*beta+p*p/4-t;
 R d=j==1?t*beta:j==2?u:(u*(beta*beta+9*p*p/4-9*t)+12*beta*p+9)/(1+t*t);
 R result=d*absw*absw*exponential(R(-n)-2*off-circle*t/2)/(power*(s*s+t*t))-t/(exponential(2*circle*t)+(j==1?1:-1));
 demand(arb_is_finite(result.r)&&mag_cmp_2exp_si(arb_radref(result.r),-35)<0);
 return arf_get_d(arb_midref(result.r),ARF_RND_NEAR);
}
int main(int argc,char** argv){
 demand(argc==2);bits=256;arb_const_pi(circle.r,bits);
 Point q;vector<Point> pts;
 while(fread(&q,sizeof q,1,stdin))pts.push_back(q);
 vector<double> y(pts.size());atomic<size_t> ix(0);
 auto step=[&](){for(size_t i;(i=ix++)<pts.size();)y[i]=at(atoi(argv[1]),pts[i]);flint_cleanup();};
 thread a(step),b(step),c(step);step();a.join();b.join();c.join();
 demand(fwrite(y.data(),sizeof(double),y.size(),stdout)==y.size());
}
