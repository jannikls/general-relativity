// Independently verify timing and superradiance inequalities on each output ball.
// The locator is exercised separately. Its imaginary part may be below double resolution.
#include <flint/arb.h>
#include <flint/flint.h>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <thread>
#include <string>
extern "C" void locate(double,int,double,double*);
struct Ball {
    arb_t v;
    Ball(){arb_init(v);}
    ~Ball(){arb_clear(v);}
    void read(const std::string& s,slong prec){
        if(arb_set_str(v,s.c_str(),prec) || !arb_is_finite(v))throw std::runtime_error(s);
    }
};
void require(bool ok){if(!ok)throw std::runtime_error("native check");}
void run(){
 std::string id,mass,spin,age,budget,alpha,nr,ni,re,im,radius,status;
 long m,p,points=0,strips=0,fast=0; double largest=0;
 while(std::cin>>id>>m>>p>>mass>>spin>>age>>budget>>alpha>>nr>>ni>>re>>im>>radius>>status){
   require(p==256 || p==512);require(1<=m && m<=4);
   double tuple[5]={std::stod(nr),std::stod(ni),0,0,0};
   locate(std::stod(spin),int(m),std::stod(alpha),tuple);
   for(double q:tuple)require(std::isfinite(q));
   require(tuple[2]>0 && tuple[2]<std::stod(alpha) && tuple[4]<1e-6);
   Ball M,a,T,da,u,x,y,rad,h,r,z,j;
   M.read(mass,p);a.read(spin,p);T.read(age,p);da.read(budget,p);u.read(alpha,p);
   y.read(im,p);rad.read(radius,p);
   // Test Gamma_occ * T versus log occupation, without dividing by the duration.
   j.read("8.35e75",p); arb_mul(j.v,j.v,M.v,p);arb_mul(j.v,j.v,M.v,p);
   arb_mul(j.v,j.v,da.v,p);arb_div_ui(j.v,j.v,m,p);arb_log(j.v,j.v,p);
   z.read("4.925490947e-6",p);arb_mul(j.v,j.v,z.v,p);arb_mul(j.v,j.v,M.v,p);
   arb_add_error(y.v,rad.v);arb_mul(y.v,y.v,T.v,p);arb_mul_ui(y.v,y.v,63115200,p);
   if(status=="slow")require(arb_lt(y.v,j.v));else require(arb_gt(y.v,j.v));
   if(status=="strip"){strips++;continue;}
   points++;x.read(re,p);arb_add_error(x.v,rad.v);
   largest=std::max(largest,std::abs(std::stod(re)-tuple[2]));
   require(arb_is_positive(x.v)&&arb_lt(x.v,u.v));
   if(status=="fast"){
       fast++;
       arb_mul(r.v,a.v,a.v,p);arb_one(h.v);arb_sub(r.v,h.v,r.v,p);arb_sqrt(r.v,r.v,p);
       arb_add_ui(r.v,r.v,1,p);arb_mul(r.v,r.v,x.v,p);arb_mul_ui(r.v,r.v,2,p);
       arb_mul_ui(h.v,a.v,m,p); require(arb_lt(r.v,h.v));
   }else require(status=="slow");
 }
 std::cout<<"FLINT "<<flint_version<<" points "<<points<<" fast "<<fast<<" strips "<<strips<<" largest locator Re displacement "<<largest<<"\n";
 require(points==464 && fast==252 && strips==484 && largest<1e-8);
 flint_cleanup();
}
int main(){std::thread t(run);t.join();return 0;}
