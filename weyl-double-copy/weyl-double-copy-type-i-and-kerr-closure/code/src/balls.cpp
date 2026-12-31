// Rectangular complex balls, two independent standard threads, one per precision.
#include <flint/acb.h>
#include <flint/fmpq.h>
#include <flint/flint.h>
#include "pinned.hpp"
#include <array>
#include <algorithm>
#include <iterator>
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
B sq(B a){return a*a;}
B cube(B a){return a*a*a;}
void test(const B&a,bool zero=true){
  if(!acb_is_finite(a.x)||bool(acb_contains_zero(a.x))!=zero||
      (!zero && acb_rel_accuracy_bits(a.x)<prec-65)){cerr<<"ball failed "<<prec<<" "<<inc<<" "<<exc<<endl;abort();}
  if(zero)++inc;else ++exc;
}
#include <flint/acb_mat.h>
B take(istream &f){string s;if(!(f>>s))abort();return B::read(s);}
void fillmat(istream &f,acb_mat_t M){
 for(int i=0;i<acb_mat_nrows(M);i++)for(int j=0;j<acb_mat_ncols(M);j++)
    acb_set(acb_mat_entry(M,i,j),take(f).x);
}
void go(int p,string &out){
 prec=p; istringstream f(balls_bytes),r(rank_bytes); int n=0,m=0; if(!(f>>n>>m))abort();
 if(n!=25||m!=5)abort();
 acb_mat_t A,D,H,K;acb_mat_init(A,n,n);acb_mat_init(D,n,m);acb_mat_init(H,n,m);acb_mat_init(K,20,20);
 fillmat(f,A);B det;acb_mat_det(det.x,A,p);
 test(det-take(f));test(det,false);
 fillmat(f,D);if(!acb_mat_solve(H,A,D,p))abort();
 auto at=[&](int i,int j){B u;acb_set(u.x,acb_mat_entry(H,i,j));return u;};
 B h=at(6,1)-at(1,2);
 for(int i=0;i<4;i++)h=h+take(f)*at(5*i+1,0);
 test(h-take(f));test(h,false);
 for(int i=0;i<3;i++){
  B z=take(r);fillmat(r,K);acb_mat_det(det.x,K,p);
  test(det-cube(z)*cube(z+1));test(det,false);
 }
 string extra; if((r>>extra) || (f>>extra))abort();
 acb_mat_clear(A);acb_mat_clear(D);acb_mat_clear(H);acb_mat_clear(K);
 B im;acb_onei(im.x);
 for(int i=1;i<=128;i++){
  B x=(B(i)+im)/(B(3*i)-im),q=(im*7+i)/(i+9);
  B G=2*q,J=(3*x-2)*q,F=(1-4*x+3*x*x)*q;
  B xi=(1-x)/2;
  test(F+4*xi*J+6*xi*xi*G);test(3*G*F-2*J*J+2*sq(q));test(3*G*F-2*J*J,false);
  B k=(x+1)/(x-1),t=((x-1)*q-x-1)/12;
  B c=((x+1)*(x*x+14*x+1)-48*(x*x-10*x+1)*t-720*(x+1)*t*t)/(18*sq(sq(x-1)));
  B P=9*cube(k)-18*k*k*q+5*k*q*q-9*k+12*q;
  test(c+(k-1)*P/36);test(c,false);
  B dk=(k*k-1)*(k-q)/2;
  B dq=(27*cube(k)-63*k*k*q+42*k*q*q-27*k-10*cube(q)+27*q)/18;
  B v=(dq-dk)/(6*(k-1))-t*dk/(k-1);
  test(cube(x+1)-54*sq(x-1)*t-(1080*x+432)*t*t+4320*cube(t)+54*sq(x-1)*v);
  B j=1+x*q;
  test(sq(2*x*q+1)-4*x*q*j-1);
  test(cube(x)*cube(1+x),false);
  test((1-x)*(1-x)-((1+x)*(1+x)-4*x));
  B z=2*c+q,j0=2*c-q;
  test(B(0)-sq(2*x+2*z-j0)+16*x*z+sq(j0)-4*j0*(x+z)+4*sq(x-z));
 }
 if(inc!=901||exc!=389)abort();
 ostringstream s;s<<"FLINT "<<flint_version<<" prec "<<p<<" zero inclusions "<<inc<<" nonzero exclusions "<<exc;
 out=s.str();flint_cleanup();
}
template<size_t N> bool matches(const char *file,const char (&bytes)[N]){
 ifstream in(file,ios::binary);
 array<char,N> buf{};
 in.read(buf.data(),N);
 return in.eof() && !in.bad() && in.gcount()==N-1 && equal(buf.begin(),buf.end(),bytes);
}
int main(){
 if(!matches("balls.dat",balls_bytes)||!matches("rank.dat",rank_bytes)){
   cerr<<"input table mismatch"<<endl; return 2;
 }
 string a,b;thread u(go,256,ref(a)),v(go,512,ref(b));u.join();v.join();
 cout<<a<<endl<<b<<endl;
}
