// Index test on the full angular and radial forms. All proof decisions use Arb.
#include <grproof/arb_core.hpp>
#include <cmath>
#include <iostream>
using namespace grproof;
using A=Arb;
A sq(const A& x){return x*x;}
double approx(const A& a){return arf_get_d(arb_midref(a.v),ARF_RND_NEAR);}
struct Cell {A p,u;};
using Chain=std::vector<Cell>;
int inertia(const Chain& v,const A& h,const A& L) {
    int neg=0;
    A last=0;
    for(const auto& z:v){
        A p=z.p, u=z.u+L;
        A gap=9*p+u*h*h;
        if(!(p>0 && gap>0))return 999;
        A mass=3*h*u*p/gap;
        A diag=p/h+mass, off=mass/2-p/h;
        A pivot=last+diag;
        if(!pivot.disjoint_from_zero())return 999;
        if(pivot<0)neg++;
        last=diag-sq(off)/pivot;
    }
    if(!last.disjoint_from_zero())return 999;
    return neg+int(last<0);
}
// Floating point only chooses a trial rational separator. It never certifies it.
double estimate(const Chain& v,double h,int n) {
    double l=-110,r=110;
    for(int it=0;it<16;it++){
        int neg=0;
        double L=(l+r)/2,last=0;
        for(const auto& z:v){
            double p=approx(z.p),u=approx(z.u)+L;
            double mass=3*h*u*p/(9*p+u*h*h);
            double diag=p/h+mass,off=mass/2-p/h;
            double pivot=last+diag;
            if(pivot==0)return 0;
            neg+=int(pivot<0);
            last=diag-off*off/pivot;
        }
        neg+=int(last<0);
        if(neg>n)l=L;else r=L;
    }
    return r;
}
int cells=0;
bool test(int m,int k,int lo,int hi,int n){
    A a=hull(A(lo)/100000,A(hi)/100000),aa=sq(a),q=A(9)/25,b=1+aa,y=aa/q;
    A h=A(1)/n,t=m*a*(1-aa)/(q+aa),p=m*q*(1-aa)/(q+aa);
    Chain r,v;
    A Fmax,umin,numin;
    for(int i=0;i<n;i++){
        A x=hull(i*h,(i+1)*h),x2=sq(x);
        A F=(1-x)*(q*(1-x)*sq(1+x)+x2*(b+2*q+(q-y)*x));
        A df=x*(2*b+x*(-3*(q+b+y)+4*y*x)),dd=2*b+x*(-6*(q+b+y)+12*y*x);
        A num=sq(df)-q*sq(t*(1-x2)),term=-3*dd/2;
        if(i+1==n){Fmax=upper(F);numin=lower(num);umin=lower(term);}
        else {
            if(!(F>0))return false;
            r.push_back({lower(F),lower(num/F+term)});
        }
    }
    for(int i=1-n;i<n-1;i++){
        A u=hull(i*h,(i+1)*h),u2=sq(u);
        A B=(1-u2)*(1-aa*u2);
        A num=sq(p+a*t*u2-2*u*(b-2*aa*u2));
        A term=-8*a*t*u+3*b-18*aa*u2;
        v.push_back({lower(B),lower(num/B+term)});
    }
    double bot=estimate(r,1./n,0),top=-estimate(v,1./n,k);
    if(!(bot<top))return false;
    long s=std::lround(5000*(bot+top));
    A L=A(s)/10000;
    if(!(numin>0&&numin+Fmax*(umin+L)>0))return false;
    for(int i:{-n,n-1}){
        A u=hull(i*h,(i+1)*h),u2=sq(u);
        A B=(1-u2)*(1-aa*u2);
        A num=sq(p+a*t*u2-2*u*(b-2*aa*u2));
        A term=-8*a*t*u+3*b-18*aa*u2;
        if(!(num>0 && num+upper(B)*(term-L)>0))return false;
    }
    if(inertia(r,h,L)!=0 || inertia(v,h,-L)>k)return false;
    std::cout<<m<<" "<<k<<" "<<lo<<" "<<hi<<" "<<n<<" "<<s<<"\n";
    cells++;
    return true;
}
void cover(int m,int k,int lo,int hi) {
    int w=hi-lo;
    int n=w>800?96:w>300?160:w>100?256:w>30?384:768;
    if(test(m,k,lo,hi,n))return;
    if(w==1){std::cerr<<"FAIL "<<m<<" "<<lo<<" "<<hi<<std::endl; throw std::runtime_error("width");}
    int c=lo+w/2;
    cover(m,k,lo,c);cover(m,k,c,hi);
}
int main(){
    Precision prec(192);
    std::cout<<"m j_min lo/1e5 hi/1e5 1/h L/1e4\n";
    cover(8,1,36000,90000);
    cover(10,1,36000,90000);
    cover(12,2,36000,76000);
    cover(12,1,76000,90000);
    cover(16,2,36000,82000);
    cover(16,1,82000,90000);
    std::cout<<"PASS "<<cells<<" cells\n";
}
