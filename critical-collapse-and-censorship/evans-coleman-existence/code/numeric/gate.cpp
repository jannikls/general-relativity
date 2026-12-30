// Ball arithmetic independent of the first implementation. Test a disk by the full DFT of the balls.
// For the rectangles, approximate with a lower-degree polynomial then use shifted
// coefficients and exact ray crossings. No printed margins are inputs.
#include <flint/acb_dft.h>
#include <flint/acb_poly.h>
#include <fstream>
#include <iostream>
#include <string>
#include <stdexcept>
using namespace std;
static slong prec;
static void check(bool b, const string& msg){if(!b)throw runtime_error(msg);}
struct Real{
    arb_t v;
    Real(){arb_init(v);}
    explicit Real(const string &x):Real(){check(!arb_set_str(v,x.c_str(),prec)&&arb_is_finite(v),"number");}
    Real(const Real&x):Real(){arb_set(v,x.v);}
    Real& operator=(const Real&x){arb_set(v,x.v);return *this;}
    ~Real(){arb_clear(v);}
    void show() const{arb_printn(v,13,0);}
};
struct Z{
    acb_t v;
    Z(){acb_init(v);}
    Z(string x,string y):Z(){acb_set_arb_arb(v,Real(x).v,Real(y).v);}
    Z(const Z&z):Z(){acb_set(v,z.v);}
    Z& operator=(const Z&z){acb_set(v,z.v);return *this;}
    ~Z(){acb_clear(v);}
};
static void readpt(ifstream&in,acb_ptr v){
    string row;check(bool(getline(in,row)),"short");
    auto k=row.find(';');check(k!=string::npos,"separator");
    Z z(row.substr(0,k),row.substr(k+1));acb_set(v,z.v);
}
static Real power(Real x,slong n){Real y;arb_pow_ui(y.v,x.v,n,prec);return y;}
static Real alias(const Real &M, Real r,const Real &R,slong n){
    Real a,b;
    arb_div(r.v,r.v,R.v,prec);
    arb_mul(a.v,M.v,power(r,n).v,prec);arb_mul_2exp_si(a.v,a.v,1);
    arb_sub(b.v,Real("1").v,r.v,prec);check(arb_is_positive(b.v),"bad radius");
    arb_div(a.v,a.v,b.v,prec);return a;
}
static void disk(const string&name,const string&margin){
    bool tile=name=="6077";
    ifstream in(tile?"points":name+".ring");
    string id,r,h,R,M;int n=2560;
    Real loss,scale("1");
    if(!tile){
        in>>id>>n>>r>>h>>R;getline(in,M);getline(in,M);
        check(id==name&&n>1&&n<250,"header");
        loss=alias(Real(M),Real(r),Real(R),n);
        if(h!=r)arb_div(scale.v,Real(h).v,Real(r).v,prec);
        check(arb_is_positive(scale.v)&&arb_le(scale.v,Real("1").v),"test disk");
    }else{
        arb_one(loss.v);arb_mul_2exp_si(loss.v,loss.v,2082+2-n);
        // Farthest corner. The inserted zero at the centre belongs to the interior.
        check(4501*4501+9740*9740<10730*10730,"outside");
    }
    acb_ptr a=_acb_vec_init(n),b=_acb_vec_init(n);
    Real limit;
    for(int j=0;j<n;j++){
        readpt(in,a+j);
        Real x,y;
        arb_get_rad_arb(x.v,acb_realref(a+j));arb_get_rad_arb(y.v,acb_imagref(a+j));
        arb_add(x.v,x.v,y.v,prec);
        arb_max(limit.v,limit.v,x.v,prec);
    }
    string tmp;check(!getline(in,tmp),"extra");
    acb_dft(b,a,n,prec);
    for(int j=0;j<n;j++){
        Real x;
        acb_abs(x.v,b+j,prec);
        arb_mul(x.v,x.v,power(scale,j).v,prec);
        arb_div_ui(x.v,x.v,n,prec);
        if(j==int(!tile)) arb_sub(loss.v,loss.v,x.v,prec);
        else arb_add(loss.v,loss.v,x.v,prec);
    }
    arb_neg(loss.v,loss.v);
    cout<<"dominance "<<name<<" ";loss.show();cout<<" max_export_L1 ";limit.show();cout<<endl;
    check(arb_gt(loss.v,Real(margin).v),"dominance");
    if(tile)check(arb_lt(limit.v,Real("2e-8").v),"radius");
    _acb_vec_clear(a,n);_acb_vec_clear(b,n);
}
struct Rect{
    acb_poly_t p;Real charge;int leaves=0;
    Rect(){
        constexpr int n=416;ifstream in("grid.txt");
        acb_ptr a=_acb_vec_init(n),b=_acb_vec_init(n);
        for(int i=0;i<=n/2;i++)readpt(in,a+i);
        string row;check(!getline(in,row),"extra grid rows");
        for(int i=1;i<n/2;i++)acb_conj(a+n-i,a+i);
        acb_dft(b,a,n,prec);
        acb_poly_init(p);
        charge=alias(Real("1e104"),Real("8"),Real("16"),n);
        for(int j=0;j<n;j++){
            acb_div_ui(b+j,b+j,n,prec);
            check(arb_contains_zero(acb_imagref(b+j)),"reality");
            Real u;
            if(j<=122){
                Z z;arb_get_mid_arb(acb_realref(z.v),acb_realref(b+j));
                acb_poly_set_coeff_acb(p,j,z.v);
                arb_get_rad_arb(u.v,acb_realref(b+j));
            }else arb_abs(u.v,acb_realref(b+j));
            arb_add(charge.v,charge.v,u.v,prec);
        }
        _acb_vec_clear(a,n);_acb_vec_clear(b,n);
        cout<<"uniform ";charge.show();cout<<endl;
        check(arb_lt(charge.v,Real("1e-6").v),"charge");
    }
    ~Rect(){acb_poly_clear(p);}
    int chord(Z a,Z b,int depth){
        check(depth<26,"subdivision");
        Z c,d;
        acb_add(c.v,a.v,b.v,prec);acb_mul_2exp_si(c.v,c.v,-1);
        acb_sub(d.v,a.v,b.v,prec);acb_mul_2exp_si(d.v,d.v,-1);
        Real radius,span,dist;acb_abs(radius.v,d.v,prec);
        acb_poly_t q;acb_poly_init(q);acb_poly_taylor_shift(q,p,c.v,prec);
        for(int j=acb_poly_length(q)-1;j>0;j--){
            Real w;acb_abs(w.v,acb_poly_get_coeff_ptr(q,j),prec);
            arb_add(span.v,span.v,w.v,prec);arb_mul(span.v,span.v,radius.v,prec);
        }
        arb_add(span.v,span.v,charge.v,prec);
        acb_abs(dist.v,acb_poly_get_coeff_ptr(q,0),prec);
        acb_poly_clear(q);
        if(!arb_gt(dist.v,span.v))return chord(a,c,depth+1)+chord(c,b,depth+1);
        ++leaves;
        // Count crossings of the ray after rotation by (3+2i), only for midpoint polynomial.
        auto image=[](Z z,const acb_poly_struct* poly){
            Z u;acb_poly_evaluate(u.v,poly,z.v,prec);
            acb_mul(u.v,u.v,Z("3","2").v,prec);
            check(!arb_contains_zero(acb_imagref(u.v)),"ray at vertex");return u;
        };
        auto u=image(a,p),v=image(b,p);
        bool high=arb_is_positive(acb_imagref(v.v));
        if(high==bool(arb_is_positive(acb_imagref(u.v))))return 0;
        Z prod;acb_conj(prod.v,u.v);acb_mul(prod.v,prod.v,v.v,prec);
        check(!arb_contains_zero(acb_imagref(prod.v)),"ambiguous crossing");
        return high==bool(arb_is_positive(acb_imagref(prod.v)))?(high?1:-1):0;
    }
    void count(string right,string height,int want){
        Z v[4]={{"-0.001","-"+height},{right,"-"+height},{right,height},{"-0.001",height}};
        for(auto&z:v){
            acb_mul_2exp_si(z.v,z.v,-3);
            Real r;acb_abs(r.v,z.v,prec);check(arb_lt(r.v,Real("1").v),"corner");
        }
        int total=0;leaves=0;
        for(int j=0;j<4;j++)total+=chord(v[j],v[(j+1)%4],0);
        cout<<"rectangle "<<right<<" "<<height<<" winding "<<total<<" leaves "<<leaves<<endl;
        check(total==want,"count");
    }
};
int main(){
    flint_set_num_threads(1);
    for(prec=256;prec<=512;prec*=2){
        disk("6077","17000");disk("mono","4.73e-33");disk("dip","5e-6");
        disk("odd","7e-8");disk("quad","25");
        Rect p;p.count("5","6",2);p.count("1.05","7.8",1);
        cout<<"PASS validation counts "<<prec<<endl;
    }
    flint_cleanup();return 0;
}
