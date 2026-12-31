B soft(Kerr& k,ostream& out){
 int m=2,L=21;
 B w=2*k.u,c=k.a*w,d=k.d,K=4*d*w,D=4*sqr(d),sum;
 for(int l=2;l<L;l++){
   auto g=angular(2,m,l,c,true);
   B Q=g.E+sqr(c)-2*m*c,GI=reduced(k,m,w,Q)-K*k.h/(2*PI());
   C u=Ext(k,m,w,Q).amplitude(31,108);
   B r=(D+4*sqr(K))*(D+sqr(K))*powi(w,5)/(4*norm(u));
   B v=poleval(g,m)*GI*r;
   require(arb_is_finite(v.x)&&r>0&&!(r*K>1));
   sum=sum+v;
   out<<"  l="<<l<<" gamma="<<(K*r).str(14)<<" gEv="<<v.str(15)<<"\n";
 }
 // Uniform for 0 < |p| <= 1/100. beta = 0.9*l.
 B hi=w+B(1)/100,lo=w-B(1)/100,b=B(9)*L/10;
 require(sqr(B(2*L+1)/2)-8-4*k.a*hi-(15+sqr(k.a))*sqr(hi)/2>sqr(b));
 require(4*b>16*exp(B(1))*hi*k.d);
 require(PI()*(2*lo-2*k.a)/k.d>hi*k.d);
 require(sqrt(1-4/sqr(b))*(2*b-3)*(2*b-1)/((2*b+3)*(2*b+1))>B(1)/10);
 require(hi<3&&k.h<1);
 // g <= 13*(l+3)^2. 1/sqrt(M) <= sqrt(B(10))*16^(-.9*l).
 B r=exp(-B(9)/10*log(B(16))),tail=13*sqr(B(L+3))*64*sqrt(B(10))*powi(r,L)/(1-r*sqr(B(L+4)/(L+3)));
 require(r*sqr(B(L+4)/(L+3))<1&&tail<decimal("1e-16"));
 B S=inflate(sum,tail)/(4*PI()*k.r*k.h);
 out<<"  sum="<<sum.str(23)<<" tail<="<<upper(tail).str(8)<<" S="<<S.str(22)<<"\n";
 require(radius(S)<decimal("1e-11"));
 return S;
}
int main(){
 flint_set_num_threads(1);cout<<"FLINT "<<flint_version<<endl;
 for(int b:{256,512}){
  bits=b;
  vector<int> spins={800,900,940,949,950,960,990};
  atomic<int> next{0},failed{0};
  mutex mu;
  auto run=[&](){
   for(int i;(i=next++)<(int)spins.size();){
    int a=spins[i];Kerr k=spin(B(a)/1000);
    stringstream log;
    try{
     B S=soft(k,log);
     if(a==800)require(S>decimal("1.79")&&S<decimal("1.80"));
     log<<"PASS "<<bits<<" "<<a<<" "<<S.str(18)<<endl;
    } catch(exception&e){log<<"FAIL "<<bits<<" "<<a<<" "<<e.what()<<endl;failed++;}
    lock_guard<mutex> lk(mu);
    cout<<"spin="<<a<<"/1000 bits="<<bits<<"\n"<<log.str()<<flush;
   }
   flint_cleanup();
  };
  thread a(run),c(run),d(run);a.join();c.join();d.join();
  if(failed)return 1;
 }
 flint_cleanup_master();
}
