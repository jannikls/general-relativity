// New Galerkin proposals, GMP, damped Picard in Legendre space.
// No target inputs. All output is independently enclosed in sphere.py.
#include <cmath>
#include <cstdio>
#include <cassert>
#include <algorithm>
#include <gmpxx.h>
#include <iomanip>
#include <iostream>
using D=mpf_class;
D exponential(D x){
  D f=1;
  for(int j=55;j>0;--j)f=1+x*f/j;
  return f;
}
constexpr int n=120,lmax=52;
D z[n],weight[n],p[n][lmax+1];
void fill_grid(){
  for(int i=0;i<n;++i){
    z[i].set_prec(240);weight[i].set_prec(240);
    for(auto &value:p[i])value.set_prec(240);
    D x=std::cos(std::acos(-1.)*(i+.75)/(n+.5));
    D der=0;
    for(int it=0;it<10;++it){
      D f=1,g=x;
      for(int k=2;k<=n;++k){D h=((2*k-1)*x*g-(k-1)*f)/k; f=g;g=h;}
      der=n*(f-x*g)/(1-x*x);
      x-=g/der;
    }
    z[i]=x;
    weight[i]=1/((1-x*x)*der*der);
    p[i][0]=1;p[i][1]=x;
    for(int k=2;k<=lmax;++k)p[i][k]=((2*k-1)*x*p[i][k-1]-(k-1)*p[i][k-2])/k;
  }
}
void solve(int l,int e){
  D shift=l?1.5:2.5,c[lmax+1]={};c[0]=l?0:1.25;
  for(int step=0;step<220;++step){
    D rhs[lmax+1]={};
    for(int i=0;i<n;++i){
      D f=0;for(int k=0;k<=lmax;++k)f+=c[k]*p[i][k];
      D a=p[i][l]*e/10;
      D h;
      if(l)h=exponential(2*a-f)-1-l*(l+1)*a+shift*f;
      else h=(shift-.25)*f+2.25*(1-z[i]*z[i])/(f*f*f*f*f*f*f);
      for(int k=0;k<=lmax;k+=(l?1:2))rhs[k]+=h*p[i][k]*weight[i];
    }
    for(int k=0;k<=lmax;++k)c[k]=(2*k+1)*rhs[k]/(k*(k+1)+shift);
  }
  if(l)std::printf("rt%d%d %d %d %d",l,e,l,e,lmax);else std::printf("extreme %d",lmax/2);
  for(int k=0;k<=lmax;k+=(l?1:2))std::cout << " " << std::setprecision(41) << std::scientific << c[k];
  std::puts("");
}
int main(){mpf_set_default_prec(240);fill_grid();solve(2,1);solve(2,3);solve(3,3);solve(0,0);}
