#include <grproof/heun_leaver.hpp>
#include <grproof/global_barrier.hpp>
#include <iostream>
using namespace grproof;
// Coordinates: frequency, half horizon gap, mass, qQ, Q^2.
using X = std::array<Acb,5>;
Leaver radial(const X& x,int depth=24){
 auto [w,b,u,e,c]=x;
 Acb a=sqrt(1-b*b-c),p=1+b,k2=(u-w)*(u+w);
 require(k2.re()>0 && (1-b*b-c).re()>0 && b.re()>0,"branch");
 Acb k=sqrt(k2),h=k-w*(w-e)/k,t=2*k*b;
 Acb P=((2*p-c)*w-a-p*e)/(2*b),beta=Acb(0,-1)*P,B=1+2*beta;
 require(B.re()>0,"horizon");
 Acb V=2*P*(2*p*w-e)-u*u*p*p-dipole_angular(a*a*k2,depth)
       -a*a*w*w+2*a*w-B*(1+h+t);
 Acb J=P-2*w+e;
 return {B,V,2*(beta+h),(beta+h)*(beta+h)+J*J,2*t};
}
#include <sstream>
#include <map>
#include <tuple>
using std::string;
// Exact tensor polynomial in (1/r, |a|, <sin^2 theta>).
struct Poly {
 using I=std::array<size_t,3>;
 std::map<I,long> p;
 Poly(long k=0){if(k)p[{}]=k;}
 static Poly var(size_t i){Poly t;I j{};j[i]=1;t.p[j]=1;return t;}
 friend Poly operator+(Poly x,const Poly& y){for(auto [i,c]:y.p)x.p[i]+=c;return x;}
 friend Poly operator-(Poly x,const Poly& y){for(auto [i,c]:y.p)x.p[i]-=c;return x;}
 friend Poly operator*(const Poly& x,const Poly& y){
  Poly t;
  for(auto [i,c]:x.p)for(auto [j,d]:y.p)t.p[{i[0]+j[0],i[1]+j[1],i[2]+j[2]}]+=c*d;
  return t;
 }
};
void barrier(){
 Poly u=Poly::var(0),j=Poly::var(1),s=Poly::var(2),x=u*j,z=x*x,A=1+z,H=A-s*z;
 Poly d=(1-u)*(1-u),D=A*A-s*z*d,T=4*A-2*s*z*(1-u);
 Poly v=x*u*u*(1-u)*(2*T-2*D);
 Poly f=169*D*D*D*H*H-2500*s*v*v;
 Poly::I degree{};
 for(auto [i,c]:f.p)if(c)for(int k=0;k<3;k++)degree[k]=std::max(degree[k],i[k]);
 Bernstein<3> cert(degree);
 for(auto [i,c]:f.p)if(c)cert.add(i,Rational(c));
 auto leaves=cert.certify();
 std::cout<<"rotation Bernstein leaves="<<leaves.size()<<" bound=13/50\n";
}
struct Case{
 string id;
 int N;
 X x;
 explicit Case(const string& line){
  std::istringstream ss(line);
  string r,g,b,u,e,c,extra;
  require(bool(ss>>id>>N>>r>>g>>b>>u>>e>>c)&&!(ss>>extra)&&N>=4096&&N<=5000000,"row");
  x={Acb(Arb(r),Arb(g)),Arb(b),Arb(u),Arb(e),Arb(c)};
  if(id=="FN1"||id=="FN2"||id=="HL"){
   Arb a(id=="HL"?"0.997":"0.98");
   x[1]=sqrt(1-a*a-x[4].re());
  }
 }
};
Acb quartic(const X& x,int n){
 auto [w,b,u,e,c]=x;
 Acb A=sqrt(1-b*b-c)+e,B=2-c,I(0,1);
 Acb a4=B*B-4*b*b,a3=4*e*b*b-2*A*B+2*I*B*n*b;
 Acb a2=A*A-(e*e+n*n)*b*b-2*I*A*n*b-a4*u*u,a1=(2*e*b*b-a3)*u*u;
 return -(u-e)*(u-e)*b*b*u*u + a1*(w-u)+a2*(w*w-u*u)
       +a3*(w*w*w-u*u*u)+a4*(w*w-u*u)*(w*w+u*u);
}
void compare(const X& x){
 auto [w,b,u,e,c]=x;
 Acb f=quartic(x,1),g=quartic(x,2),D=b*b*(w*w-u*u);
 Arb slope=((g-f)/D).im();
 require(abs(f)>0&&abs(g)>0&&slope*(g/D).im()>0,"VBK");
 std::cout<<" VBK_abs_1="<<abs(f).canonical(22)<<" VBK_abs_2="<<abs(g).canonical(22);
}
struct Jet{
 Acb F;
 X d;
 std::array<X,5> dd;
};
Jet jet(const Case& z,int dim,Arb h,Arb R,Arb M){
 // Diagonal and mixed directional Cauchy estimates at exact decimal inputs.
 using Job=std::tuple<int,int,int>;
 std::vector<Job> jobs={{0,0,0}};
 for(int i=0;i<dim;i++){
  for(int k:{1,-1,2,-2})jobs.emplace_back(i,-1,k);
  for(int j=0;j<i;j++)for(int k:{-1,1})jobs.emplace_back(i,j,k);
 }
 auto values=parallel_for_deterministic(jobs.size(),8,[&](size_t l){
   auto [i,j,k]=jobs[l];
   X p=z.x;
   p[i]=p[i]+k*h;
   if(j>=0)p[j]=p[j]+k*h;
   return radial(p).determinant(z.N);
 });
 std::map<Job,Acb> t;
 for(size_t i=0;i<jobs.size();i++)t[jobs[i]]=values[i];
 Jet q;q.F=values[0];
 Arb ratio=h/R;
 require(2*ratio<1,"steps");
 Arb err1=upper(M*(8*power(ratio,5)+power(2*ratio,5))/(6*h*(1-2*ratio)));
 Arb err2=upper(2*M*power(ratio,4)/(h*h*(1-ratio)));
 for(int i=0;i<dim;i++){
  auto val=[&](int k){return t.at({i,-1,k});};
  q.d[i]=inflate((8*(val(1)-val(-1))-(val(2)-val(-2)))/(12*h),err1);
  q.dd[i][i]=inflate((val(1)+val(-1)-2*q.F)/(h*h),err2);
  for(int j=0;j<i;j++){
   Acb sum=inflate((t.at({i,j,1})+t.at({i,j,-1})-2*q.F)/(h*h),err2);
   q.dd[i][j]=q.dd[j][i]=(sum-q.dd[i][i]-q.dd[j][j])/2;
  }
 }
 return q;
}
void solve(const Case& z){
 bool high=z.id=="Kerr"||z.id=="charged"||z.id=="limit";
 bool fixed=z.id.starts_with("sample")||z.id.starts_with("FN")||z.id=="HL";
 int controls=fixed?0:(high&&z.id!="Kerr"?3:2),dim=high?5:controls+1;
 Arb h(high?"1e-37":fixed?"1e-15":"1e-24"),r(high?"1e-66":fixed?"1e-28":"1e-40");
 Arb R(high?"1e-6":"1e-7");
 if(z.id.starts_with("sample")||z.id=="FN2")R=Arb("1e-8");
 X box=z.x;
 for(int i=0;i<dim;i++)box[i]=inflate(box[i],R);
 Arb M=upper(abs(radial(box).determinant(z.N)));
 require(M.finite(),"polydisk");
 auto center=jet(z,dim,h,R,M),j=center;
 int n=controls+2;
 Arb delta=n*r;
 require(delta<R,"Newton radius");
 // A complex line from the center through a point in the real Newton cube.
 Arb d1=upper(2*M*delta/power(R-delta,2));
 Arb d2=upper(6*M*delta/power(R-delta,3));
 for(int i=0;i<dim;i++){
  j.d[i]=inflate(j.d[i],d1);
  for(int k=0;k<dim;k++)j.dd[i][k]=inflate(j.dd[i][k],d2);
 }
 ArbMat J(n,n),rhs(n,1),cor(n,1);
 rhs.set(0,0,center.F.re());rhs.set(1,0,center.F.im());
 for(int i=1;i<=controls;i++)rhs.set(i+1,0,(center.d[i]/center.d[0]).im());
 for(int l=0;l<n;l++){
  int k=l<2?0:l-1;
  Acb t=l==1?Acb(0,1):Acb(1),v=t*j.d[k];
  J.set(0,l,v.re());J.set(1,l,v.im());
  for(int i=1;i<=controls;i++)
   J.set(i+1,l,(t*(j.dd[i][k]-j.d[i]*j.dd[0][k]/j.d[0])/j.d[0]).im());
 }
 require(arb_mat_solve(cor.v,J.v,rhs.v,precision),"Newton singular");
 X x=z.x;
 for(int l=0;l<n;l++){
  require(abs(cor(l,0))<r,"Newton inclusion");
  int k=l<2?0:l-1;
  x[k]=x[k]-(l==1?Acb(0,cor(l,0)):Acb(cor(l,0)));
 }
 auto [w,b,u,e,c]=x;
 Arb a=sqrt(1-b.re()*b.re()-c.re());
 require(w.im()>0&&u.re()>e.re()&&u.re()>0&&b.re()>0&&a>0&&
         w.re()>0&&w.re()<(a+(1+b.re())*e.re())/(2+2*b.re()-c.re()),"physical");
 int places=high?53:fixed?25:32;
 std::cout<<z.id<<" N="<<z.N<<" a="<<a.canonical(places)<<" mu="<<u.re().canonical(places)
          <<" qQ="<<e.re().canonical(places)<<" w="<<w.canonical(places);
 if(fixed||high)compare(x);
 if(controls){
  X v;
  for(int i=1;i<dim;i++)v[i]=-j.d[i]/j.d[0];
  auto H=[&](int i,int k){
   return (-(j.dd[i][k]+j.dd[i][0]*v[k]+j.dd[k][0]*v[i]+j.dd[0][0]*v[i]*v[k])/j.d[0]).im();
  };
  Arb A=H(1,1),B=H(1,2),C=H(2,2),det=A*C-B*B;
  require(A<0&&det>0,"concavity 2");
  if(controls==3){
   Arb D=H(1,3),E=H(2,3);
   require(det*H(3,3)-C*D*D-A*E*E+2*B*D*E<0,"concavity 3");
  }
  std::cout<<" strict_local_max_dim="<<controls;
  if(high){
   require(v[4].im()<0,"hole charge slope");
   std::cout<<" slope_Q2="<<v[4].im().canonical(50);
   if(z.id=="Kerr"){
    Arb P=H(1,4),U=H(2,4);
    Arb fixed2=H(4,4)-P/b.re()+A/(4*b.re()*b.re());
    Arb peak2=H(4,4)-(C*P*P-2*B*P*U+A*U*U)/det;
    std::cout<<" curvature_Q="<<(2*v[4].im()).canonical(50)
             <<" fixed_second_Q2="<<fixed2.canonical(47)<<" peak_second_Q2="<<peak2.canonical(47)
             <<" slope_qQ="<<v[3].im().canonical(50);
    require(v[3].im()<0,"coupling slope");
   }
  }
 }
 std::cout<<std::endl;
}
// Alternate driver for the unchanged radial() and jet() definitions.
// Spin is exactly 99/100. Only the mass is optimized.
int main(int argc,char** argv){
 try{
  require(argc==2,"pass fixed-spin row");
  Precision bits(480);
  Case z(argv[1]);
  Arb a=Arb(99)/100,b=sqrt(1-a*a);
  z.x[1]=b; z.x[3]=0; z.x[4]=0;
  Arb R("1e-7"),h("1e-24"),r("1e-40"),delta=3*r;
  auto box=z.x;
  for(auto& t:box)t=inflate(t,R);
  Arb M=upper(abs(radial(box).determinant(z.N)));
  auto center=jet(z,5,h,R,M),j=center;
  for(int i=0;i<5;i++){
   j.d[i]=inflate(j.d[i],upper(2*M*delta/power(R-delta,2)));
   for(int k=0;k<5;k++)j.dd[i][k]=inflate(j.dd[i][k],upper(6*M*delta/power(R-delta,3)));
  }
  ArbMat J(3,3),rhs(3,1),cor(3,1);
  rhs.set(0,0,center.F.re());rhs.set(1,0,center.F.im());
  rhs.set(2,0,(center.d[2]/center.d[0]).im());
  Acb v=-j.d[2]/j.d[0];
  for(int i=0;i<3;i++){
   int k=i==1?0:i;
   Acb t=i==1?Acb(0,1):Acb(1),y=t*j.d[k];
   J.set(0,i,y.re());J.set(1,i,y.im());
   J.set(2,i,(t*(j.dd[2][k]+v*j.dd[0][k])/j.d[0]).im());
  }
  require(arb_mat_solve(cor.v,J.v,rhs.v,precision),"fixed spin Jacobian");
  for(int i=0;i<3;i++)require(abs(cor(i,0))<r,"fixed spin Newton");
  Acb w=z.x[0]-Acb(cor(0,0),cor(1,0));
  Arb mu=z.x[2].re()-cor(2,0);
  Arb H=(-(j.dd[2][2]+2*j.dd[2][0]*v+j.dd[0][0]*v*v)/j.d[0]).im();
  Arb slope=(-(j.d[4]-j.d[1]/(2*b))/j.d[0]).im();
  require(w.im()>0&&w.re()>0&&w.re()<a/(2+2*b)&&mu>0&&H<0&&slope>0,"fixed-spin sign");
  std::cout<<"spin99 N="<<z.N<<" a=99/100 mu="<<mu.canonical(30)
           <<" w="<<w.canonical(30)<<" H_mumu="<<H.canonical(18)
           <<" slope_Q2="<<slope.canonical(28)<<" strict_local_max_dim=1\n";
 }catch(const std::exception& e){std::cerr<<e.what()<<std::endl;return 1;}
 flint_cleanup_master();
}
