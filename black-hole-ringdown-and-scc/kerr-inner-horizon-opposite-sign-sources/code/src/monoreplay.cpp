// Auxiliary intervals also include the high-frequency tail allowance.
struct NodeInput {int x;const char*lo;const char*hi;};
NodeInput nodes[]={
  {-84,"0.3819263688693197","0.3819263688705162"},
  {-80,"0.3819263688737279","0.3819263688749244"},
  {-72,"0.3819263688825443","0.3819263688837408"},
  {-60,"0.3819263688957689","0.3819263688969654"},
  {-45,"0.3819263689122996","0.3819263689134962"},
  {-27,"0.3819263689321365","0.3819263689333330"},
  {-9,"0.3819263689519734","0.3819263689531699"},
  {9,"0.3819263689718102","0.3819263689730067"},
  {27,"0.3819263689916472","0.3819263689928437"},
  {45,"0.3819263690114841","0.3819263690126805"},
  {60,"0.3819263690280148","0.3819263690292113"},
  {72,"0.3819263690412393","0.3819263690424358"},
  {80,"0.3819263690500558","0.3819263690512523"},
  {84,"0.3819263690544640","0.3819263690556605"},
};
int binomial(int n,int j){
 if(j>n)return 0;
 int v=1;
 for(int i=1;i<=j;i++)v=v*(n-i+1)/i;
 return v;
}
void replay(){
 B err,rad=decimal("2e-8"),D=decimal("45e-12"),major=decimal("2e21");
 B prod=1,logd;
 for(auto k:nodes)if(k.x>0){
   B q=sqr(k.x*decimal("1e-12")),t=large(q,sqr(D)-q);
   prod=prod*t/(sqr(rad)-q); logd=logd+2*D/t;
 }
 err=major*rad/(rad-D)*prod*(logd+1/(rad-D));
 require(err<decimal("0.00121"));
 B hi=decimal("5e6")*powi(B(12),4)*exp(B(-60))/(5-B(4)/12);
 B dhi=decimal("5e14")*powi(B(12),5)*exp(B(-60))/(5-B(5)/12);
 require(hi<decimal("1e-14")&&dhi<decimal("1e-6"));
 B compact=decimal(".36")*4*(decimal("1.5e6")*decimal("1.01")*exp(B(38))/52+
      24*decimal("9e7")*14*(decimal("2.01")*exp(B(20))+decimal("2.02")));
 require(compact<major);
 cout<<"ANALYTIC "<<bits<<" sup="<<compact.str(10)<<" remainder="<<err.str(12)<<" high="<<hi.str(8)<<" high_d="<<dhi.str(8)<<endl;
 B hullAll;
 for(int t=-45;t<45;t+=15){
   BS v(13);
   for(auto node:nodes){
     // Cardinal in y with x=t+15*y. Differentiate in y and rescale to spin.
     BS p(14);p[0]=1;int n=0;
     for(auto y:nodes)if(node.x!=y.x){
       for(int j=++n;j>=0;j--)
         p[j]=((t-y.x)*p[j]+(j?15*p[j-1]:B()))/(node.x-y.x);
     }
     require(n==13);
     B h=hull(decimal(node.lo),decimal(node.hi));
     for(int k=0;k<=12;k++){
       B v0;
       for(int j=0;j<=k;j++)v0=v0+(j+1)*p[j+1]*binomial(k,j)/binomial(12,j);
       v[k]=v[k]+v0*decimal("1e12")/15*h;
     }
   }
   B z=v[0];for(auto q:v)z=hull(z,q);
   cout<<"BERN "<<bits<<" "<<t<<" "<<lower(z).str(12)<<" "<<upper(z).str(12)<<endl;
   hullAll=t==-45?z:hull(hullAll,z);
 }
 B total=inflate(hullAll,err+dhi);
 require(total>decimal(".90")&&total<decimal("1.30"));
 B r=total-hull(decimal("-6.164"),decimal("-6.163"));
 require(r>decimal("7.06")&&r<decimal("7.47"));
 cout<<"PASS_MONO "<<bits<<" opt_lo="<<lower(total).str(10)<<" opt_hi="<<upper(total).str(10)
     <<" raw_lo="<<lower(r).str(10)<<" raw_hi="<<upper(r).str(10)<<endl;
}
int main(){
 flint_set_num_threads(1);
 cout<<"FLINT "<<flint_version<<" workers=1"<<endl;
 for(int p:{256,512}){bits=p;replay();}
 flint_cleanup_master();
}
