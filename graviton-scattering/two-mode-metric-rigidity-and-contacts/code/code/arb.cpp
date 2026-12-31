#include <flint/arb.h>
#include <flint/arb_mat.h>
#include <flint/fmpz.h>
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <thread>
#include <vector>
#include <stdexcept>
#include <string>
#include <map>
#include <exception>
using namespace std;
thread_local slong prec;
struct B {
    arb_t v;
    B(slong a=0){ arb_init(v); arb_set_si(v,a); }
    B(const B& a){ arb_init(v); arb_set(v,a.v); }
    ~B(){ arb_clear(v); }
    B& operator=(const B& a){ arb_set(v,a.v);return *this; }
    string str(int digs=18)const {char *p=arb_get_str(v,digs,0); string s(p);flint_free(p);return s;}
};
#define OP(sym,fun) B operator sym(const B&a,const B&b){B z;fun(z.v,a.v,b.v,prec);return z;}
OP(+,arb_add)
OP(-,arb_sub)
OP(*,arb_mul)
OP(/,arb_div)
B root(const B&a){ B z;arb_sqrt(z.v,a.v,prec);return z;}
B sq(const B&a){return a*a;}
B cube(const B&a){return a*a*a;}
B ab(const B&a){B z;arb_abs(z.v,a.v);return z;}
void require(bool x,const char* why){if(!x)throw runtime_error(why);}
void positive(const B&a){require(arb_is_positive(a.v),"not positive");}
void zero(const B&a,int loss=45){
    require(arb_is_finite(a.v)&&arb_contains_zero(a.v),"residual excludes zero");
    B bound(1);arb_mul_2exp_si(bound.v,bound.v,loss-prec);
    positive(bound-ab(a));
}
void accurate(const B&a,int loss=50){
    require(arb_is_finite(a.v)&&arb_rel_accuracy_bits(a.v)>prec-loss,"accuracy");
}
void run(slong bits,string& report){
    prec=bits;
    ostringstream s;s<<"precision "<<bits<<" bits\n";
    for(auto vals:vector<vector<long>>{{1,0,1,0,1,-9,4},{2,0,1,0,1,-9,32},{1,1,2,216,125,63,125},{1,1,3,243,125,-567,1000}}){
        B r(vals[0]),n=B(vals[1])/B(vals[2]),rho=sq(n)+sq(r);
        B j=3*n*(7*sq(r)-9*sq(n))/(2*cube(rho)),a=2*n*(sq(r)-3*sq(n))/cube(rho);
        B l=-3*(5*sq(sq(n))-24*sq(n*r)+3*sq(sq(r)))/(4*r*cube(rho));
        B b=2*sq(n)*(3*sq(r)-sq(n))/(r*cube(rho));
        B e=j-3*a/4,o=l-3*b/4;
        zero(e*vals[4]-vals[3]);zero(o*vals[6]-vals[5]);
        if(vals[3])accurate(e);
        accurate(o);
        s<<"Taub r="<<vals[0]<<" n="<<vals[1]<<"/"<<vals[2]<<" even="<<e.str()<<" odd="<<o.str()<<"\n";
    }
    int tested=0;
    for(int A=-3;A<=3;A++) for(int D=-3;D<=3;D++) for(int F=-3;F<=3;F++){
        B a=B(A)/7,b=B(D)/11,c=B(F)/13,X=root(2),y=root(3),z=root(5)/7;
        B p=(X+a*y)*(X+c*y)-sq(b*y/2)-4*sq(z);
        zero(p-((X+2*z)*(X-2*z)+(a+c)*X*y+(4*a*c-b*b)*sq(y)/4));
        if(A||D||F)positive(sq(a+c)+sq(4*a*c-b*b));
        tested++;
    }
    s<<"constant/rotating determinant identity and real obstruction: "<<tested<<" triples\n";
    B c=B(1)/10;
    for(int sign:{1,-1})for(int y0:{10,1000,1000000,1000000000}){
        B mu=sign,y=y0,x=root((sq(y)-(2+c/y)/mu)/3);
        B q=(mu*(cube(x)-3*x*sq(y))+2*x-c)/(2*root(2));
        B growth=root(2)*y;
        positive(x);positive(y);accurate(x);accurate(q);accurate(growth);
        zero(mu*(cube(y)-3*sq(x)*y)-2*y-c,115);
        B real=mu*(cube(x)-3*x*sq(y))+2*x-2*root(2)*q-c;
        zero(real,115);
        positive(B(-sign)*q);
        B ratio=cube(growth)/ab(q);
        positive(ratio-5);positive(6-ratio);
        s<<"mu="<<sign<<" Y="<<y0<<" Re k="<<x.str()<<" q="<<q.str()<<" growth="<<growth.str()<<" growth^3/|q|="<<ratio.str()<<"\n";
    }
    ifstream list("contact-minors.txt");
    int count=0;list>>count;require(count==50,"missing contact minors");
    slong worst=bits;
    map<string,int> labels = {
        {"generic_8_4_0",1},
        {"pp_8_4_0",1},
        {"plane_8_4_0",1},
        {"hard_8_4_0",1},
        {"generic_8_2_2",1},
        {"pp_8_2_2",1},
        {"plane_8_2_2",1},
        {"generic_10_4_0",1},
        {"hard_10_4_0",1},
        {"generic_10_2_2",1},
        {"pp_10_2_2",1},
        {"plane_10_2_2",1},
        {"generic_10_5_0",1},
        {"hard_10_5_0",1},
        {"generic_10_3_2",1},
        {"generic_12_4_0",2},
        {"pp_12_4_0",1},
        {"plane_12_4_0",1},
        {"hard_12_4_0",2},
        {"generic_12_3_1",1},
        {"pp_12_3_1",1},
        {"generic_12_2_2",2},
        {"pp_12_2_2",2},
        {"plane_12_2_2",1},
        {"generic_12_5_0",1},
        {"hard_12_5_0",1},
        {"generic_12_3_2",1},
        {"generic_12_6_0",2},
        {"hard_12_6_0",2},
        {"generic_12_4_2",1},
        {"generic_12_3_3",1},
        {"generic_14_4_0",1},
        {"hard_14_4_0",1},
        {"generic_14_2_2",2},
        {"pp_14_2_2",2},
        {"plane_14_2_2",1},
        {"generic_14_5_0",3},
        {"hard_14_5_0",3},
        {"generic_14_4_1",2},
        {"pp_14_4_1",2},
        {"generic_14_3_2",6},
        {"pp_14_3_2",1},
        {"generic_14_6_0",2},
        {"hard_14_6_0",2},
        {"generic_14_4_2",3},
        {"generic_14_3_3",1},
        {"generic_14_7_0",1},
        {"hard_14_7_0",1},
        {"generic_14_5_2",1},
        {"generic_14_4_3",1},
    };
    for(int t=0;t<count;t++){
        int n;string name,digits;
        require(bool(list>>name>>n>>digits)&&n>0&&n<=6,"minor record");
        require(labels.count(name) && labels.at(name)==n,"unknown, duplicate or wrong-size minor");
        labels.erase(name);
        fmpz_t z,exact;fmpz_init(z);fmpz_init(exact);
        require(!fmpz_set_str(exact,digits.c_str(),10),"minor det parse");
        arb_mat_t A;arb_mat_init(A,n,n);
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            require(bool(list>>digits)&&!fmpz_set_str(z,digits.c_str(),10),"minor entry");
            arb_set_fmpz(arb_mat_entry(A,i,j),z);
        }
        B val;arb_mat_det(val.v,A,prec);
        require(!arb_contains_zero(val.v)&&arb_contains_fmpz(val.v,exact),"contact minor failed");
        accurate(val,100);
        worst=std::min(worst,arb_rel_accuracy_bits(val.v));
        arb_mat_clear(A);fmpz_clear(z);fmpz_clear(exact);
    }
    require(labels.empty(),"incomplete minor list");
    list>>ws; require(list.eof() && !list.bad(),"trailing contact data");
    s<<"contact minors checked: "<<count<<", zero excluded and exact determinant enclosed, min relative bits (capped) "<<worst<<"\n";
    ifstream in("minor.txt");string d;in>>d;
    fmpz_t expected;fmpz_init(expected);
    require(!fmpz_set_str(expected,d.c_str(),10),"integer format");
    arb_mat_t mat;arb_mat_init(mat,11,11);
    for(int i=0;i<11;i++)for(int j=0;j<11;j++){
        long t;require(bool(in>>t),"matrix read");arb_set_si(arb_mat_entry(mat,i,j),t);
    }
    in>>ws; require(in.eof() && !in.bad(),"trailing joint data");
    B det;arb_mat_det(det.v,mat,prec);
    require(arb_contains_fmpz(det.v,expected),"det mismatch");positive(det);accurate(det,80);
    s<<"11x11 projected joint minor: "<<det.str(24)<<" encloses exact integer, excludes zero\n";
    arb_mat_clear(mat);fmpz_clear(expected);
    report=s.str()+"PASS\n";
}
int main(){
    cout<<"FLINT "<<FLINT_VERSION<<"; two std::thread workers\n";
    string a,b;
    exception_ptr failures[2];
    auto worker = [&](int i,slong bits,string& report){
        try { run(bits,report); }
        catch(...) { failures[i]=current_exception(); }
    };
    thread t(worker,0,256,ref(a)),u(worker,1,512,ref(b));
    t.join();u.join();
    for(auto const& err:failures)if(err){
        try { rethrow_exception(err); }
        catch(const exception& e){ cerr<<e.what()<<"\n";return 1; }
    }
    cout<<a<<b;
    flint_cleanup_master();
}
