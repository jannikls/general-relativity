// Separate direct time march on the same spatial pencil.
// Reuse the Band and Pencil types, renaming the driver.
#define main inverse_driver
#include "evolve.cpp"
#undef main
struct State {V f,v,i;};
struct LU {
 Band L;
 LU(const Pencil &pen,const R& h):L(pen.C){
  for(size_t j=0;j<L.a.size();j++)L.a[j]+=h*(pen.B.a[j]+h*pen.A.a[j]);
  for(int i=0;i<L.m;i++){
   if(L.at(i,i)==0)throw runtime_error("pivot");
   L.at(i,i)=1/L.at(i,i);
   for(int k=i+1;k<min(i+L.l+1,L.m);k++){
    L.at(k,i)*=L.at(i,i);
    if(L.at(k,i)==0) continue;
    for(int j=i+1;j<min(i+L.u+1,L.m);j++) L.at(k,j)-=L.at(k,i)*L.at(i,j);
   }
  }
 }
 void solve(V& q){
  for(int k=0;k<L.m;k++)for(int j=max(0,k-L.l);j<k;j++)q[k]-=L.at(k,j)*q[j];
  for(int k=L.m-1;k>=0;k--){
   for(int j=k+1;j<min(L.m,k+L.u+1);j++)q[k]-=L.at(k,j)*q[j];
   q[k]*=L.at(k,k);
  }
 }
};
int main(int argc,char** argv){
 if(argc!=7)return 1;
 int n=integer(argv[1]),d=integer(argv[2]),bits=integer(argv[3]),per=integer(argv[4]),end=integer(argv[5]),ord=integer(argv[6]);
 if(!grid_ok(n,d,bits)||ord<1||ord>4||per<1||per>INT_MAX/100||end<1||1LL*end*per>=INT_MAX){
  cerr<<"invalid march parameters\n";return 2;
 }
 mpf_set_default_prec(bits);
 Pencil p(n,d);
 P f{{0,1}};for(int j=0;j<6;j++)f=y(f);f=poly(f,{3,-2});
 int m=p.m;
 State init{V(m),V(m),p.total};
 for(auto&[k,c]:f)init.f[k*d]=c;
 vector<State> b(4,init);
 int co[][6]={{0},{1,1,-1},{2,3,-4,1},{6,11,-18,9,-2},{12,25,-48,36,-16,3}};
 cout<<"# BDF "<<ord<<" N "<<n<<" modes "<<d<<" bits "<<bits<<" steps per M "<<per<<endl;
 cout<<"# v phi_2 intPhi_2 R S"<<endl<<setprecision(22);
 int step=1;
 for(int k=1;k<=ord;k++){
  R h=R(per*co[k][1])/co[k][0];LU lu(p,h);
  for(;step<=(k==ord?end*per:k);step++){
   V uf(m),uv(m),ui(d);
   for(int j=1;j<=k;j++){
    R q=R(per*co[k][j+1])/co[k][0];
    State& old=b[(step-j)%4];
    for(int i=0;i<m;i++){uf[i]+=q*old.f[i];uv[i]+=q*old.v[i];}
    for(int i=0;i<d;i++)ui[i]+=q*old.i[i];
   }
   for(int i=0;i<m;i++)uv[i]+=h*uf[i];
   V q=p.A.mul(uv),q2=p.B.mul(uf);
   for(int i=0;i<m;i++)q[i]=-q[i]-q2[i];
   lu.solve(q);
   V hor(d);
   for(int i=0;i<m;i++){uf[i]+=h*q[i];hor[i%d]+=q[i];}
   for(int i=0;i<d;i++)ui[i]=(-hor[i]-ui[i])/h;
   if(step%(100*per)==0){
    R t=R(step)/per,amp=-R(4)*24816/15;
    cout<<t<<" "<<hor[0]<<" "<<ui[0]<<" "<<hor[0]*t*t*t*t*t/(32*amp)<<" "<<ui[0]*t*t*t*t/(8*amp)<<endl;
   }
   b[step%4]={move(q),move(uf),move(ui)};
  }
 }
 return 0;
}
