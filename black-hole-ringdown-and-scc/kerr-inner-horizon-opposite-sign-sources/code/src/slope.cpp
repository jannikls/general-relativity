// Soft derivative on [L,U] by root interpolation on a slightly wider interval.
const int Nspin=110;
struct SpinJet { B v,d; };
SpinJet spinjet(Grid&g,const BS& v,B step){
 auto c=g.trans(v);
 B e=decimal("1e-42"),h=e,k=e;
 require(32*Nspin*Nspin*decimal("1e375")<e*powi(B(10000),Nspin));
 for(int i=1;i<Nspin;i++){
   h=h+bound(c[i]);
   if(i>1)k=k+i*i*bound(c[i]);
 }
 return {inflate(c[0],h),inflate(c[1],k)/step};
}
B slope(int l){
 B mid=decimal("0.949211779505"),step=decimal("5e-11");
 Grid g(Nspin);BS x(Nspin),y(Nspin),num(Nspin);
 for(int j=0;j<Nspin;j++){
  Kerr k=spin(mid+step*g.node(j));
  B w=2*k.u,c=k.a*w,d=k.d,K=4*d*w,D=4*sqr(d);
  auto ang=angular(2,2,l,c,true);
  B Q=ang.E+sqr(c)-4*c;
  C u=Ext(k,2,w,Q).amplitude(40,132);
  x[j]=u.real();y[j]=u.imag();
  num[j]=poleval(ang,2)*(reduced(k,2,w,Q)-K*k.h/(2*PI()))*
         (D+4*sqr(K))*(D+sqr(K))*powi(w,5)/(16*PI()*k.r*k.h);
 }
 auto X=spinjet(g,x,step),Y=spinjet(g,y,step),F=spinjet(g,num,step);
 B den=sqr(X.v)+sqr(Y.v); require(den>0);
 return F.d/den-F.v*2*(X.v*X.d+Y.v*Y.d)/sqr(den);
}
B derivtail(){
 B l=21;
 B ratio=powi(B(22)/21,4)*exp(-B(104)/100*log(B(30)));
 B major=4*powi(l,4)*exp(B(18))*5000*exp(-8-B(104)/100*l*log(B(30)));
 require(ratio<1);
 B tail=major/(1-ratio)/decimal("5e-7");
 require(tail<decimal("1e-5"));
 cout<<"DERIV_TAIL "<<upper(tail).str(10)<<endl;
 return upper(tail);
}
int main(int argc,char**argv){
 flint_set_num_threads(1);
 int n=atoi(argv[1]);require(n>=1&&n<=7);
 cout<<"FLINT "<<flint_version<<" workers="<<n<<endl;
 for(int p:{256,512}){
  bits=p;vector<B> rows(21);atomic<int> next{2};mutex mu;
  auto run=[&](){
   for(int l;(l=next++)<=20;){
    rows[l]=slope(l);
    lock_guard<mutex> lk(mu);
    cout<<"DERIV "<<bits<<" "<<l<<" "<<rows[l].str(15)<<endl;
   }
   flint_cleanup();
  };
  vector<thread> team;
  for(int j=0;j<n;j++)team.emplace_back(run);
  for(auto&t:team)t.join();
  B total=inflate(B(),derivtail());for(auto&v:rows)total=total+v;
  cout<<"SOFT_D "<<bits<<" "<<total.str(14)<<endl;
  require(total>decimal("-6.18")&&total<decimal("-6.15"));
 }
 flint_cleanup_master();
}
