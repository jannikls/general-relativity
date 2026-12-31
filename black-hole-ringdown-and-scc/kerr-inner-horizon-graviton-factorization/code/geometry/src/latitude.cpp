#define LAT_ONLY
#include "kerr.cpp"
#undef LAT_ONLY
// Chebyshev interpolation on each panel. Use a consecutive positive run.
// The angular convexity proof in TAIL.md extends these equator lower bounds.
void latitude(int spin,int l,int h,int panels,int n){
 R a=rat(spin,1000),d=sqrt(1-sq(a)),r=1-d,kap=d/(2*r);
 R pref=1/(8*sq(pi())*r*sq(kap)),half=rat(h-l,2000*panels);
 CHECK(a*rat(h,1000)<2);n=n*2;
 vector<R>T(n*n),y(n);
 for(int j=0;j<n;j++)for(int k=0;k<n;k++){
   R t=rat((2*j+1)*k,2*n);
   arb_cos_pi(T[n*j+k].v,t.v,prec);
 }
 int start=0,first=-1,last=-1;R best,sum;
 for(int i=0;i<panels;i++){
   R wc=rat(l,1000)+(2*i+1)*half;
   R m=majorant(a,d,wc,half);
   for(int j=0;j<n;j++)y[j]=point(a,d,wc+half*T[n*j+1]).eq;
   R lowerBound;
   for(int k=0;k<n;k++){
    R q;for(int j=0;j<n;j++)q=q+y[j]*T[n*j+k];
    lowerBound=lowerBound+(k==0?q:-2*up(q))/n;
   }
   lowerBound=lowerBound-4*m/(pw(R(4),n)*rat(3,4));
   if(lowerBound>0){
    sum=sum+2*half*lo(lowerBound)*pref;
    if(sum>best){best=sum;first=start;last=i+1;}
   }else{sum=0;start=i+1;}
 }
 CHECK(first>=0&&best>rat(1,10000));string tag=to_string(spin);
 record(tag+"_left",rat(l,1000)+2*first*half);record(tag+"_right",rat(l,1000)+2*last*half);
 record(tag+"_uniform",best);
}
int main(int argc,char**argv){
 CHECK(argc==2);prec=atoi(argv[1]);cout<<"FLINT "<<FLINT_VERSION<<" precision "<<prec<<endl;
 latitude(500,330,3400,60,32);
 latitude(900,700,1540,24,24);
 latitude(950,760,1350,28,24);
 latitude(956,780,1320,22,24);
 latitude(990,910,1110,16,24);return 0;
}
