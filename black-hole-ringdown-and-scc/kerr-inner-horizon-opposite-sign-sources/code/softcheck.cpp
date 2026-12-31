#define main altmain
#include "independent.cpp"
#undef main
// Interpolate the complete reflected squared denominator, including cross terms.
int main(){
 flint_set_num_threads(1);bits=320;
 B mid=decimal(".949211779505"),step=decimal("6e-11");
 int N=128;
 B noise=decimal("1e-100");
 require(32*N*N*decimal("1e375")<powi(B(10000),N)*noise);
 cout<<"FLINT "<<flint_version<<" prec "<<bits<<" Chebyshev "<<N<<" step "<<step.str()<<endl;
 V tab(4*N);
 for(int j=0;j<4*N;j++)arb_cos_pi(tab[j].x,fr(j,2*N).x,bits);
 auto jet=[&](V& v){
   V y(N);
   for(int k=0;k<N;k++){
     for(int j=0;j<N;j++)
       y[k]=y[k]+v[j]*tab[(k*(2*j+1))%(4*N)];
     y[k]=(k==0?1:2)*y[k]/N;
   }
   B h=noise,d=noise;
   for(int k=1;k<N;k++){
     h=h+bound(y[k]);if(k>1)d=d+k*k*bound(y[k]);
   }
   return pair<B,B>{err(y[0],h),err(y[1],d)/step};
 };
 B sum;
 for(int l=2;l<=20;l++){
   V num,den;
   for(int j=0;j<N;j++){
     Spin s(".949211779505");
     s.a=mid+step*tab[2*j+1];s.d=sqrt(1-sqr(s.a));s.b=1-s.d;
     s.o=s.a/(2*s.b);s.k=s.d/(2*s.b);s.f=s.b/(2*sqr(PI()*s.d));
     B w=2*s.o;
     auto ev=sph(l,2,s.a*w);
     Row row{s,l,2};
     auto [x,y]=row.data(w,0,C(ev.E),ev.g,0,false,47);
     num.push_back(x/(2*PI()*s.d));den.push_back(y);
   }
   auto [f,df]=jet(num);auto [g,dg]=jet(den);require(g>0);
   B q=(df*g-f*dg)/sqr(g);
   sum=sum+q;
   cout<<"DEGREE "<<l<<" "<<q.str(18)<<endl;
 }
 B r=powi(fr(22,21),4)*exp(-fr(26,25)*log(B(30)));
 B charge=decimal("2e6")*4*powi(B(21),4)*exp(B(10)-21*fr(26,25)*log(B(30)))*5000/(1-r);
 require(r<1&&charge<decimal("9.76e-13"));
 sum=err(sum,charge);
 cout<<"TAIL "<<charge.str(12)<<" SLOPE "<<sum.str(18)<<" "<<lower(sum).str(15)<<" "<<upper(sum).str(15)<<endl;
 require(sum>decimal("-6.164")&&sum<decimal("-6.163"));
}
