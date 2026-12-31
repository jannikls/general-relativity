// Infinite-volume transverse one-loop coefficient for the straight block.
// Integrate the quadratic Taylor coefficient, with a separate cubature error.
#include <flint/arb.h>
#include <flint/acb.h>
#include <flint/acb_mat.h>
#include <flint/fmpq.h>
#include <flint/flint.h>
#include <array>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>
#ifndef GRID
#define GRID 40
#endif
constexpr int n=GRID, dim=14, workers=3;
static_assert(n==32 || n==40);
int bits;
void require(bool ok){if(!ok)throw std::runtime_error("soft verification failed");}
struct Real {
    arb_t x;
    Real(){arb_init(x);}
    ~Real(){arb_clear(x);}
    Real(const Real& r){arb_init(x);arb_set(x,r.x);}
    Real& operator=(const Real& r){arb_set(x,r.x);return *this;}
    void emit(const std::string& tag){
        require(arb_is_finite(x)&&arb_rel_accuracy_bits(x)>bits/2);
        char *str=arb_get_str(x,bits==256?54:115,ARB_STR_MORE);
        std::cout<<tag<<"\t"<<str<<std::endl;flint_free(str);
    }
};
struct Complex {
    acb_t z;
    Complex(){acb_init(z);}
    Complex(const Complex&)=delete;
    ~Complex(){acb_clear(z);}
};
struct Matrix {
    acb_mat_t m;
    Matrix(){acb_mat_init(m,dim,dim);}
    Matrix(const Matrix&)=delete;
    ~Matrix(){acb_mat_clear(m);}
    acb_ptr operator()(int i,int j){return acb_mat_entry(m,i,j);}
    void product(Matrix& a,Matrix& b){acb_mat_mul(m,a.m,b.m,bits);}
    void subtract(Matrix& a){acb_mat_sub(m,m,a.m,bits);}
};
struct Record {
    int a,b,i,j,k,g;
    Real d[3],e,c;
};
std::vector<Record> rows;
void read_data(){
    std::ifstream in("soft.dat");
    Record r;
    while(in>>r.a>>r.b>>r.i>>r.j>>r.k>>r.g){
        require(r.a>=0&&r.b>=0&&r.a<dim&&r.b<dim&&std::abs(r.i)<=1&&
                std::abs(r.j)<=1&&std::abs(r.k)<=1&&std::abs(r.g)==1);
        for(Real* v:{&r.d[0],&r.d[1],&r.d[2],&r.e,&r.c}){
            std::string s;in>>s;
            fmpq_t f;fmpq_init(f);require(!fmpq_set_str(f,s.c_str(),10));
            arb_set_fmpq(v->x,f,bits);fmpq_clear(f);
        }
        rows.push_back(r);
    }
    require(in.eof()&&rows.size()==164);
}
// Real part of the Hilbert-Schmidt product.
void inner(Real& out, Matrix& a, Matrix& b, int sign){
    for(int i=0;i<dim;i++)for(int j=0;j<dim;j++){
        acb_ptr u=a(i,j),v=b(i,j);
        auto op=sign==1?arb_addmul:arb_submul;
        op(out.x,acb_realref(u),acb_realref(v),bits);
        op(out.x,acb_imagref(u),acb_imagref(v),bits);
    }
}
struct Sum {Real total[2],square[2],flat;};
void point(Sum& sum,int a,int b,int c,Complex* roots,int mult){
    Matrix K[3],D[3],C,E,P;
    for(const auto& r:rows){
        acb_srcptr z=roots[(a*r.i+b*r.j+c*r.k+3*n)%n].z;
        auto put=[&](Matrix& m,int h){
            if(h==1)acb_add(m(r.a,r.b),m(r.a,r.b),z,bits);
            if(h==-1)acb_sub(m(r.a,r.b),m(r.a,r.b),z,bits);
        };
        put(K[0],r.g);put(K[1],r.i*r.g);put(K[2],r.i*r.i*r.g);
        for(int j=0;j<3;j++)acb_addmul_arb(D[j](r.a,r.b),z,r.d[j].x,bits);
        acb_addmul_arb(C(r.a,r.b),z,r.c.x,bits);
        acb_addmul_arb(E(r.a,r.b),z,r.e.x,bits);
    }
    acb_mat_scalar_mul_2exp_si(K[2].m,K[2].m,-1);
    require(acb_mat_inv(P.m,K[0].m,bits));
    Complex det;acb_mat_det(det.z,K[0].m,bits);
    require(arb_contains_zero(acb_imagref(det.z))&&arb_is_positive(acb_realref(det.z)));
    Real weight;
    arb_mul_2exp_si(weight.x,acb_realref(det.z),-20);
    arb_pow_ui(weight.x,weight.x,4,bits);
    // X=(K(k+t))^{-1} D(k,t), Y=D(k,t) P(k), formal t=i*q.
    Matrix X[3],Y,B,U;
    for(int j=0;j<3;j++){
        acb_mat_set(B.m,D[j].m);
        for(int h=1;h<=j;h++){
            U.product(K[h],X[j-h]);B.subtract(U);
        }
        X[j].product(P,B);
    }
    Real T,Z,F;
    inner(T,P,C,1);inner(Z,P,E,-1);
    for(int j=0;j<3;j++){
        Y.product(D[j],P);
        inner(Z,Y,X[2-j],j==1?1:-1);
        if(j==0)inner(F,Y,X[0],-1);
    }
    arb_mul_si(F.x,F.x,mult,bits);
    arb_add(sum.flat.x,sum.flat.x,F.x,bits);
    for(int j=0;j<2;j++){
        int N=j+2;
        Real f,tmp;
        // Divide by 2-exp(t)-exp(-t) = -t^2 + O(t^4).
        arb_mul_si(f.x,T.x,N*N-2,bits);arb_mul_2exp_si(f.x,f.x,-2);
        arb_mul_si(tmp.x,Z.x,N*N,bits);arb_sub(f.x,f.x,tmp.x,bits);
        arb_mul_si(tmp.x,f.x,mult,bits);
        arb_add(sum.total[j].x,sum.total[j].x,tmp.x,bits);
        arb_mul(f.x,f.x,weight.x,bits);arb_mul(f.x,f.x,f.x,bits);
        arb_mul_si(f.x,f.x,mult,bits);
        arb_add(sum.square[j].x,sum.square[j].x,f.x,bits);
    }
}
void worker(int index,Sum* sums){
    {
        Complex roots[n];Real angle;
        for(int i=0;i<n;i++){
            arb_set_si(angle.x,2*i);arb_div_si(angle.x,angle.x,n,bits);
            arb_sin_cos_pi(acb_imagref(roots[i].z),acb_realref(roots[i].z),angle.x,bits);
        }
        for(int u=index;u<n*n*n;u+=workers){
            int a=u/(n*n),b=(u/n)%n,c=u%n;
            int v=(((n-a)%n)*n+(n-b)%n)*n+(n-c)%n;
            if(u<=v)point(sums[index],a,b,c,roots,u==v?1:2);
        }
    }
    flint_cleanup();
}
void compute(){
    read_data();
    Sum sums[workers];
    std::thread jobs[workers];
    for(int j=0;j<workers;j++)jobs[j]=std::thread(worker,j,sums);
    for(auto& job:jobs)job.join();
    auto mean=[&](Real& x,Real& y,Real& z){
        arb_add(x.x,x.x,y.x,bits);arb_add(x.x,x.x,z.x,bits);
        arb_div_si(x.x,x.x,n*n*n,bits);
    };
    mean(sums[0].flat,sums[1].flat,sums[2].flat);
    sums[0].flat.emit("soft.flat"+std::to_string(n));
    for(int j=0;j<2;j++){
        Real& A=sums[0].total[j];Real& R=sums[0].square[j];
        mean(A,sums[1].total[j],sums[2].total[j]);
        mean(R,sums[1].square[j],sums[2].square[j]);
        arb_sqrt(R.x,R.x,bits);
        std::string s="soft.SU"+std::to_string(j+2);
        A.emit(s+".mean");R.emit(s+".rms");
        Real err,lo,hi;
        // Error constant 1/4000 is proved separately by exact fractions.
        arb_div_si(err.x,R.x,4000,bits);
        if(n==40){
            Real r,a,b; arb_set_si(r.x,14);arb_div_si(r.x,r.x,5,bits);
            arb_pow_ui(a.x,r.x,32,bits);arb_sub_ui(a.x,a.x,1,bits);
            arb_pow_ui(b.x,r.x,40,bits);arb_sub_ui(b.x,b.x,1,bits);
            arb_mul(err.x,err.x,a.x,bits);arb_div(err.x,err.x,b.x,bits);
        }
        arb_sub(lo.x,A.x,err.x,bits);arb_add(hi.x,A.x,err.x,bits);
        lo.emit(s+".lower");hi.emit(s+".upper");
        require(arb_is_negative(hi.x));
    }
    rows.clear();
}
int main(int argc,char** argv){
    require(argc==2);bits=std::stoi(argv[1]);require(bits==256||bits==512);
    std::cout<<"FLINT "<<FLINT_VERSION<<" prec="<<bits<<std::endl;
    compute();flint_cleanup_master();
}
