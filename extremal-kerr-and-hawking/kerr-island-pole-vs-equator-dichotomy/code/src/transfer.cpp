#define main response_only
#include "response.cpp"
#undef main
struct Segment{
 R lo,hi,c[3][4];
 struct AB {R a,b,ap,bp;};
 AB fields(R s)const{
  R t=s-lo,v[3],g[3];
  for(int j=0;j<3;j++){
   auto y=c[j];v[j]=((y[0]*t+y[1])*t+y[2])*t+y[3];g[j]=(3*y[0]*t+2*y[1])*t+y[2];
  }
  R d=(1-s*s)*(v[1]-2*v[0]);
  R dp=(1-s*s)*(g[1]-2*g[0])-2*s*(v[1]-2*v[0]);
  check(0<d&&0<v[0]&&0<v[2],"Page coefficients");
  R z=s/d,zp=(1-z*dp)/d;
  return {2*z*v[0],z*v[2],2*(zp*v[0]+z*g[0]),zp*v[2]+z*g[2]};
 }
};
string page(const vector<Segment>&p,const string&spin){
 R a(spin),s=spin=="1"?R(0):root(1-a*a),y=0,tau=2*piR(),lo=0;
 int n=0;bool prefix=true;
 for(auto &k:p){
  if(k.hi<s)continue;
  for(;;){
   R step=min(0.00015,(1-s.d())*.00025);
   bool last=magR(k.hi-s).d()<step.d()*1.01;
   if(last)step=k.hi-s;
   R end=last?k.hi:s+step,I=interval(s,end);
   check(last||end<k.hi,"segment overrun");
   auto v=k.fields(I),u=k.fields(s);
   check(0<step && 0<1-step*v.a,"positive step");
   R Y=interval(y,(y+step*v.b)/(1-step*v.a));
   R acc=(v.ap+v.a*v.a)*Y+v.a*v.b+v.bp;
   y=y+step*(u.a*y+u.b)+step*step*acc/2;
   n++;
   // Only a contiguous prefix of excluded steps can advance the first-crossing bound.
   prefix=prefix && y<tau*(1+s);
   if(prefix)lo=end;
   if(tau*(1+end)<y){
    R spin=interval(root(1-end*end),root(1-lo*lo));check(spin<.45,"ceiling");
    return bounds(spin)+" steps "+to_string(n);
   }
   s=end;
   if(last)break;
  }
 }
 check(false,"Page root");return "";
}
void budget(){
 // Exact analytic moment integral of a positive-frequency bound through infinity.
 for(int i=0;i<6;i++){
  string x=vector<string>{"0.8727","0.855","0.9184","0.897","0.9315","0.9488"}[i];
  R a(x),s=root(1-a*a),q=s-s*s*(1-s)/(4*(1+s)),pi=piR(),T=s/(4*pi*(1+s));
  R minimum(vector<string>{"0.0000746","0.00000664","0.000000582","0.000307","0.000514","0.00000682"}[i]);
  R sum=0;
  int weights[6][4]={{0,0,1,1},{0,0,0,1},{0,0,1,0},{0,3,1,1},{4,45,12,1},{1,0,0,0}};
  for(int j=0;j<4;j++)if(weights[i][j]){
   double h=vector<double>{0,.5,1,2}[j];
   for(double l=h;l<=5.5;l++){
    R c=a*(l*a/(2*(1+s))+34*T),cp=a*T;
    R f[3]={64+l*(l+1)+2*(2*h*c+c*c),4*(h+c)*cp,2*cp*cp};
    int fact[6]={1,1,2,6,24,120};
    for(int u=0;u<3;u++)for(int v=0;v<3;v++)sum=sum+
      weights[i][j]*(j?2:1)*(2*l+1)*f[u]*f[v]*(35*fact[u+v]+fact[u+v+1])/64;
   }
  }
  R tail=sum*T/(2*pi*(expR(34)-1));
  R margin=pi*q*minimum/2;
  check(tail<margin,"thermal bound");
  cout<<x<<" high-x density <= "<<tail.str(9)<<" margin "<<margin.str(9)<<" remaining "<<(margin-tail).str(9)<<endl;
 }
}
void sensitivity(){
 V A,G;string who,typ,z,u;
 while(cin>>who>>typ>>z){
  for(int j=0;j<K;j++){cin>>u;if(who=="pg"&&z=="0.872700")(typ=="D"?A:G)[j]=R(u);}
 }
 R a("0.8727");V changed,alt;
 // Replace G by mu0 times [1/100 + (99/100)*13*x^12]/2, fixing T and total G.
 R ratio=1;
 for(int j=0;j<K;j++){
  if(j)ratio=ratio*(14-2*j)/(13+2*j);
  alt[j]=G[0]*ratio*(j?R(99)/100:R(1));
  changed[j]=A[j]-G[j]+alt[j];
 }
 Sol v(a,changed),w(a,alt);
 check(0<G[0]&&v.po<0&&0<v.eq,"reverse order");
 cout<<"fixed T, same integrated G and A, redistributed G: Dpole "<<v.po.str(14)<<" Deq "<<v.eq.str(14)<<" yQ bound "<<bounds(w.hi)<<endl;
}
int main(int argc,char**argv){
 prec=atoi(argv[1]);string id,x;map<string,vector<Segment>> p;
 for(int i=0;i<90;i++){
  Segment k;cin>>id>>x;k.lo=R(x);cin>>x;k.hi=R(x);
  for(auto &r:k.c)for(auto &u:r){cin>>x;u=R(x);}
  p[id].push_back(k);
 }
 check(p.size()==3,"rate tables");
 budget();sensitivity();
 vector<thread> pool;string res[3];atomic<int> next{0};
 for(int j=0;j<min(3,atoi(argv[2]));j++)pool.emplace_back([&]{
  for(int k;(k=next++)<3;){
   auto nm=vector<string>{"pg","light","full"}[k];
   for(string spin:{"0.9","0.998","1"})res[k]+=nm+" "+spin+" "+page(p.at(nm),spin)+"\n";
  }
  flint_cleanup();
 });
 for(auto &t:pool)t.join();
 for(auto &r:res)cout<<r;
}
