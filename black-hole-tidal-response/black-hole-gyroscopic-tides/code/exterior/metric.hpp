// Four-dimensional spacetime, independent of the dimensional reduction tape.
// Coordinates (u,x,y,t) with u=log(rho), x=cos(theta), y=i*phi.
// Truncated multiaffine products preserve labelled variations.
#include <flint/fmpq.h>
#include <flint/fmpz.h>
#include <algorithm>
#include <array>
#include <cassert>
#include <ctime>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <vector>
#include <set>
using namespace std;
struct F {
    fmpq_t f;
    F(long v=0){fmpq_init(f);if(v)fmpq_set_si(f,v,1);}
    F(long v,unsigned long d):F(){fmpq_set_si(f,v,d);}
    explicit F(string s):F(){assert(!fmpq_set_str(f,s.c_str(),10));fmpq_canonicalise(f);}
    F(const F& a):F(){fmpq_set(f,a.f);}
    F(F&& a) noexcept:F(){fmpq_swap(f,a.f);}
    F& operator=(const F& a){fmpq_set(f,a.f);return *this;}
    F& operator=(F&& a) noexcept{fmpq_swap(f,a.f);return *this;}
    ~F(){fmpq_clear(f);}
    explicit operator bool()const{return !fmpq_is_zero(f);}
    friend bool operator==(const F& a,const F& b){return fmpq_equal(a.f,b.f);}
    friend bool operator!=(const F& a,const F& b){return !(a==b);}
    friend F operator*(const F& a,const F& b){F v;if(a&&b)fmpq_mul(v.f,a.f,b.f);return v;}
    friend F operator/(const F& a,const F& b){F v;assert(b);fmpq_div(v.f,a.f,b.f);return v;}
    F operator-()const{F v;fmpq_neg(v.f,f);return v;}
    F& operator+=(const F& a){if(a)fmpq_add(f,f,a.f);return *this;}
    F& operator-=(const F& a){if(a)fmpq_sub(f,f,a.f);return *this;}
    void mac(const F& a,const F& b){if(a&&b)fmpq_addmul(f,a.f,b.f);}
    friend F operator+(F a,const F& b){a+=b;return a;}
    friend F operator-(F a,const F& b){a-=b;return a;}
    friend ostream& operator<<(ostream& o,const F& a){
        char* p=fmpq_get_str(nullptr,10,a.f);o<<p;flint_free(p);return o;
    }
};
using Row=vector<F>;
F powr(F a,int n){F r=1;if(n<0)return 1/powr(a,-n);while(n--)r=r*a;return r;}
template<int N> struct Ring {
    F v[N];
    Ring()=default;
    Ring(int a){v[0]=a;}
    Ring(F a){v[0]=a;}
    Ring& operator+=(const Ring& b){for(int i=0;i<N;i++)v[i]+=b.v[i];return *this;}
    Ring& operator-=(const Ring& b){for(int i=0;i<N;i++)v[i]-=b.v[i];return *this;}
    friend Ring operator+(Ring a,const Ring& b){a+=b;return a;}
    friend Ring operator-(Ring a,const Ring& b){a-=b;return a;}
    void mac(const Ring& a,const Ring& b){
        for(int i=0;i<N;i++)if(a.v[i])
            for(int j=N-1-i;;j=(j-1)&(N-1-i)){
                v[i+j].mac(a.v[i],b.v[j]);if(!j)break;
            }
    }
    friend Ring operator*(const Ring& a,const Ring& b){Ring r;r.mac(a,b);return r;}
    Ring inv()const{
        Ring r;r.v[0]=1/v[0];
        for(int i=1;i<N;i++){
            F x;for(int j=i;j;j=(j-1)&i)x.mac(v[j],r.v[i-j]);
            r.v[i]=-x*r.v[0];
        }
        return r;
    }
    Ring expNil()const{
        assert(!v[0]);Ring r=1;
        for(int i=1;i<N;i++){
            int b=i&-i;for(int j=i;j;j=(j-1)&i)if(j&b)r.v[i].mac(v[j],r.v[i-j]);
        }
        return r;
    }
};
#define SP(i) for(int i=0;i<3;i++)
#define ST(i) for(int i=0;i<4;i++)
template<int N> struct Jet {
    using R=Ring<N>;
    R a,d[3],dd[3][3];
    Jet()=default;
    explicit Jet(F x):a(x){}
    Jet& operator+=(const Jet& b){
        a+=b.a;SP(i){d[i]+=b.d[i];SP(j)dd[i][j]+=b.dd[i][j];}return *this;
    }
    friend Jet operator+(Jet a,const Jet& b){a+=b;return a;}
    friend Jet operator*(const Jet& a,const Jet& b){
        Jet u;u.a=a.a*b.a;
        SP(i){
            u.d[i].mac(a.a,b.d[i]);u.d[i].mac(a.d[i],b.a);
            for(int j=0;j<=i;j++){
                R& v=u.dd[i][j];v.mac(a.a,b.dd[i][j]);v.mac(a.dd[i][j],b.a);
                v.mac(a.d[i],b.d[j]);v.mac(a.d[j],b.d[i]);if(j!=i)u.dd[j][i]=v;
            }
        }
        return u;
    }
    Jet exponential(int c)const{
        Jet u;u.a=(R(c)*a).expNil();
        SP(i){
            u.d[i]=R(c)*d[i]*u.a;
            SP(j)u.dd[i][j]=R(c)*(dd[i][j]*u.a+d[j]*u.d[i]);
        }
        return u;
    }
    static Jet radial(F a,F dx,F ddx){
        Jet j(a);j.d[0]=dx;j.dd[0][0]=ddx;return j;
    }
    static Jet sphere(F a,F dx,F ddx){
        Jet j(a);j.d[1]=dx;j.dd[1][1]=ddx;return j;
    }
};
template<int N> struct Einstein {
    using R=Ring<N>;using J=Jet<N>;
    J g[4][4];R inv[4][4],gam[4][4][4],low[4][4][4],ric[4][4],density;
    R zero;
    const R& D(int i,int j,int k)const{return k==3?zero:g[i][j].d[k];}
    const R& DD(int i,int j,int k,int l)const{return k==3||l==3?zero:g[i][j].dd[k][l];}
    // Normalize time locally by rho, and the metric by rho^2, holding
    // both scale factors fixed when forming derivatives.
    Einstein(const array<J,8>& u,F z,F x,bool curvature){
        F s=1-x*x,k=1-z*z,f=(1-z)/(1+z);
        J r=J::radial(1,1,1),rr=J::radial(1,2,4);
        J red=J::radial(f,2*z/powr(1+z,2),-2*z*(1-z)/powr(1+z,3))*u[0].exponential(2);
        J blue=J::radial(1/f,-2*z/powr(1-z,2),2*z*(1+z)/powr(1-z,3))*u[0].exponential(-2);
        J area=J::radial(k,2*z*z,-4*z*z)*u[2].exponential(1);
        J trans[3][3];
        trans[0][0]=u[1].exponential(2);
        trans[0][1]=u[3];trans[0][2]=u[4];
        trans[1][1]=area*J::sphere(1/s,2*x/(s*s),2/(s*s)+8*x*x/powr(s,3));
        trans[2][2]=area*J::sphere(-s,2*x,2);
        g[3][3]=J(-1)*red;
        SP(i){
            g[3][i]=g[i][3]=red*r*u[i+5];
            for(int j=i;j<3;j++)
                g[j][i]=g[i][j]=rr*blue*trans[i][j]+J(-1)*g[i][3]*r*u[j+5];
        }
        // Diagonal body. Invert the nilpotent perturbation recursively.
        ST(i)inv[i][i].v[0]=1/g[i][i].a.v[0];
        for(int m=1;m<N;m++)ST(i)ST(j){
            F a;
            for(int b=m;b;b=(b-1)&m)ST(l)a.mac(g[i][l].a.v[b],inv[l][j].v[m-b]);
            inv[i][j].v[m]=-inv[i][i].v[0]*a;
        }
        ST(i)ST(j)for(int l=0;l<=j;l++)
            low[i][j][l]=low[i][l][j]=R(F(1,2))*(D(i,j,l)+D(i,l,j)-D(j,l,i));
        ST(i)ST(j)for(int l=0;l<=j;l++){
            ST(b)gam[i][j][l].mac(inv[i][b],low[b][j][l]);if(j!=l)gam[i][l][j]=gam[i][j][l];
        }
        if(curvature){
            // Ricci by differentiating Christoffel symbols, including
            // the derivative of the inverse metric.
            ST(i)for(int j=i;j<4;j++){
                ST(a)ST(b){
                    R c=R(F(1,2))*(DD(b,j,i,a)+DD(i,a,b,j)-DD(i,j,b,a)-DD(b,a,i,j));
                    ST(l){
                        c-=D(b,l,a)*gam[l][i][j];
                        c+=D(b,l,j)*gam[l][i][a];
                    }
                    ric[i][j].mac(inv[a][b],c);
                    ric[i][j]+=gam[a][a][b]*gam[b][i][j]-gam[a][j][b]*gam[b][i][a];
                }
                if(i!=j)ric[j][i]=ric[i][j];
            }
        }if(!curvature||N==16){
            // sqrt(abs(det g)) with the analytic angular measure dx dphi.
            R q=(u[3].a*u[3].a*R(s)-u[4].a*u[4].a*R(1/s))*u[1].exponential(-2).a*u[2].exponential(-1).a*R(1/k);
            density=blue.a*area.a*u[1].exponential(1).a*(R(1)-R(F(1,2))*q-R(F(1,8))*q*q);
        }
    }
    // Lee-Wald density, antisymmetrized in the labelled tangent vectors.
    F omega(int one,int two)const{
        F total;
        ST(i)ST(j){
            R p=density*inv[i][j],c=gam[0][i][j];
            if(!i)ST(l)c-=gam[l][l][j];
            for(int m=0;m<N;m++)if((m&one)&&!(m&two)){
                int b=N-1-m;total+=p.v[m]*c.v[b]-p.v[b]*c.v[m];
            }
        }
        return total;
    }
};
