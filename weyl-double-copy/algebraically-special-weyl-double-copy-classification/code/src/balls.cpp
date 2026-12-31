// Rectangular complex balls, two independent standard threads, one per precision.
#include <flint/acb.h>
#include <flint/fmpq.h>
#include <flint/flint.h>
#include <array>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <thread>
#include <string>
using namespace std;
thread_local long prec;
thread_local int inc,exc;
struct B {
  acb_t x;
  B(long k=0){acb_init(x);acb_set_si(x,k);}
  B(const B& z){acb_init(x);acb_set(x,z.x);}
  B& operator=(const B& z){acb_set(x,z.x);return *this;}
  ~B(){acb_clear(x);}
  static B read(string s){
    B b; fmpq_t q; fmpq_init(q);
    if(fmpq_set_str(q,s.c_str(),10)) abort();
    fmpq_canonicalise(q);acb_set_fmpq(b.x,q,prec); fmpq_clear(q); return b;
  }
};
#define BIN(OP,F) B operator OP(const B&a,const B&b){B z;F(z.x,a.x,b.x,prec);return z;}
BIN(+,acb_add) BIN(-,acb_sub) BIN(*,acb_mul) BIN(/,acb_div)
B root(const B&a){B z; acb_sqrt(z.x,a.x,prec);return z;}
B sq(B a){return a*a;}
B cube(B a){return a*a*a;}
void test(const B&a,bool zero=true){
  if(!acb_is_finite(a.x)||bool(acb_contains_zero(a.x))!=zero||
      (!zero && acb_rel_accuracy_bits(a.x)<prec-65)){cerr<<"ball failed "<<prec<<" "<<inc<<" "<<exc<<endl;abort();}
  if(zero)++inc;else ++exc;
}
struct J{
  B a,x,y,xx,xy,yy;
  J R()const{return {x,xx,xy,0,0,0};}
  J Z()const{return {y,xy,yy,0,0,0};}
};
J operator+(J f,J g){return {f.a+g.a,f.x+g.x,f.y+g.y,f.xx+g.xx,f.xy+g.xy,f.yy+g.yy};}
J operator*(B k,J f){return {k*f.a,k*f.x,k*f.y,k*f.xx,k*f.xy,k*f.yy};}
J operator-(J f,J g){return f+B(-1)*g;}
J operator*(J f,J g){return {f.a*g.a,f.a*g.x+f.x*g.a,f.a*g.y+f.y*g.a,
  f.a*g.xx+f.xx*g.a+2*f.x*g.x,f.a*g.xy+f.x*g.y+f.y*g.x+f.xy*g.a,
  f.a*g.yy+f.yy*g.a+2*f.y*g.y};}
J compose(J f,B a,B b,B c){return {a,b*f.x,b*f.y,b*f.xx+c*sq(f.x),b*f.xy+c*f.x*f.y,b*f.yy+c*sq(f.y)};}
J root(J f){B z=root(f.a);return compose(f,z,B(1)/(2*z),B(-1)/(4*cube(z)));}
J inv(J f){B z=B(1)/f.a;return compose(f,z,0-sq(z),2*cube(z));}
J operator/(J f,J g){return f*inv(g);}
J read(istream& f){string s;auto next=[&](){if(!(f>>s))abort();return B::read(s);};return {next(),next(),next(),next(),next(),next()};}
void metrics(ostringstream& out){
  ifstream f("metrics.tsv");string name;int cases=0;
  // Magnitudes of a selected defect, signed square checked below.
  const char* values[][3]={{"1444099375/503855403552","1101135509975/5223972824027136","1651106375/261932050944"},
   {"30724375/313243866","9780425/452463362","4597750/226231681"},
   {"254603493125/15257169653544","1652944675/24792900687009","1426043250/45160110541"}};
  const long rad[][3]={{277,-83654,-302},{1,-89,-89},{61,-9821,-161}};
  while(f>>name){
    if(cases>=3)abort();
    J M=read(f),N=read(f),D=read(f),L=read(f),A=read(f),H=read(f),one{1,0,0,0,0,0},zero{};
    J tr=M+N+L;
    for(B v:{tr.a,tr.x,tr.y,tr.xx,tr.xy,tr.yy})test(v);
    J gap=B(-1)*root((M-N)*(M-N)+B(4)*(D*D));
    J eigen[]={B(1)/2*(M+N+gap),B(1)/2*(M+N-gap),L};
    J slope=B(2)*D/(M-N+gap),g=inv(root(one+slope*slope));
    J basis[3][3]={{g,slope*g,zero},{B(-1)*slope*g,g,zero},{zero,zero,one}};
    for(int i=0;i<3;i++)for(int sign:{1,-1}){
      int j=(i+1)%3,k=(i+2)%3;
      J ratio=B(sign)*root((eigen[k]-eigen[j])/(eigen[i]-eigen[k]));
      auto coord=[&](int n){return basis[i][n]+basis[j][n]*ratio;};
      J p=coord(0),q=coord(1),l=coord(2),n=p*p+q*q+l*l;
      test(n.a,false);
      J c=(H*l).Z()/H,d=B(-1)*(H*l).R()/H,e=q.R()-p.Z();
      J div=((A*H*p).R()+(A*H*q).Z())/(A*H);
      J T=(p*c+q*d+l*e)/(A*n),u=(l*d-p*div-q*e)/n,v=(p*e-q*div-l*c)/n,w=(q*c-l*div-p*d)/n;
      for(J check:{u*p+v*q+w*l+div,c+v*l-w*q-T*A*p,d+w*p-u*l-T*A*q,e+u*q-v*p-T*A*l}){
        test(check.a);test(check.x);test(check.y);
      }
      B def[]={v.x-u.y,T.x,T.y};
      for(int m=0;m<3;m++)test(def[m],m!=i);
      test(sq(def[i])-rad[cases][i]*sq(B::read(values[cases][i])));
      test((H*w).x,i!=2);test((H*w).y,i!=1);
    }
    out<<" "<<name<<"=6";cases++;
  }
  if(cases!=3)abort();
}
B poly(B x,B y){return 4*cube(x)*y+24*x*x*y-x*cube(y)-6*x*y*y+36*x*y-8*x+32*y;}
void diagnostics(){
  B I;acb_onei(I.x);
  for(long i=1;i<=128;i++){
    B s=B(i+4)/(i+3),R=B(7)/(i+1),O=I*s,W=R-I,P=s+I*R,Q=s-I*R;
    B h=3*O*s+R,l=s*P,T=R+I*s,X=(3*W*l+4*h*T-3*P*s-6*Q*s)/6;
    B residue=6*O*X+3*O*P*s-2*(0-Q+2*O*T)*h-3*W*O*l;
    test(residue-2*Q*(h-3*O*s));test(residue,false);
    B y=Q,x=P,a=P/2,z=R*W,Jj=2+x-a*(2+y),H=(1-a)*Jj/(3*x+y-4);
    test((a-1)*Jj+(3*x+y-4)*H);
    test(poly(x,y)-poly(y,x)-5*(x-y)*(x*y*(x+y+6)-8));
    test(poly(x,y),false);
    B b=2*a-3-3*(2*x-y)*H/Jj;
    test((2*a-3-b)*Jj-3*(2*x-y)*H);
    B t=s+1,g=P*P;
    for(long n=0;n<4;n++){
      test((n+4)*g*W/2,false);test((n+4)*g/2-(2*g+n*g-n*g/2));
      if(n<3){test((n+4)*g*O*P/2,false);test((n+3)*g*s,false);}
    }
    B u=s,v=R+I,w=1+R,z1=I*t,det=u*z1-v*w,A=0-w*x/det,C=0-z1*x/det;
    test(v*A-u*C-x);test(z1*A-w*C);test(det,false);
    test((-4*z-1)*(16-2*z)+4*((0-2*z)*(z+1)+z)-48+2*z+64*(z+1));
    test((2*s*t-x)*sq(s),false);
    B F=4*x-2*s*t,pg=3*s*g+F*g*g/x;
    test(0-9*s*x/g+3*x*pg/(g*g)-3*F);
    B da=P-s*W; test(da+s*W-P); test(da+s*W,false);
  }
}
void run(int bits,string &log){
  prec=bits;ostringstream out;
  out<<"bits="<<prec;metrics(out);diagnostics();
  out<<" inclusions="<<inc<<" exclusions="<<exc<<" PASS";log=out.str();
  flint_cleanup();
}
int main(){
  flint_set_num_threads(1);
  cout<<"FLINT "<<flint_version<<" std::thread=2 internal=1"<<endl;
  string a,b;thread x(run,256,ref(a)),y(run,512,ref(b));x.join();y.join();
  cout<<a<<"\n"<<b<<endl;
}
