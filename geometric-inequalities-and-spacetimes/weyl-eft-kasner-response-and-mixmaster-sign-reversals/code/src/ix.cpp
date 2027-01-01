// Serial C++17. Diagonal class A, conformal time. No OpenMP.
// Jet stores value, first derivative, second derivative (not Taylor coefficients).
#include <cmath>
#include <array>
using std::exp;
struct Jet {
    double v,d,e;
    Jet(double a=0,double b=0,double c=0):v(a),d(b),e(c){}
};
Jet operator+(Jet a,Jet b){return {a.v+b.v,a.d+b.d,a.e+b.e};}
Jet operator-(Jet a,Jet b){return {a.v-b.v,a.d-b.d,a.e-b.e};}
Jet operator*(Jet a,Jet b){return {a.v*b.v,a.v*b.d+a.d*b.v,a.v*b.e+2*a.d*b.d+a.e*b.v};}
using Vec=std::array<Jet,3>;
Jet sum(Vec a){return a[0]+a[1]+a[2];}
Vec tf(Vec a){Jet s=sum(a)*(1./3);for(auto& i:a)i=i-s;return a;}
Jet dot(Vec a, Vec b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
Vec ric(Vec x){
    Vec r;
    for(int i=0;i<3;i++){
        Jet d=x[(i+1)%3]-x[(i+2)%3];
        r[i]=.5*(x[i]*x[i]-d*d);
    }
    return r;
}
struct Metric{
    double alpha,A;
    Vec x,z,w;
    Metric(const double*y,const double*n):alpha(y[0]),A(y[4]){
        for(int i=0;i<3;i++){
            x[i]=n[i]*exp(2*y[1+i]);
            z[i]=y[5+i];
        }
    }
    // Complete the missing GR derivatives on the low-energy branch.
    double gr(){
        Jet a=A;
        for(int m=0;m<3;m++){
            for(int i=0;i<3;i++){
                x[i].d=2*x[i].v*z[i].v;
                x[i].e=2*x[i].v*(z[i].d+2*z[i].v*z[i].v);
            }
            Vec r=ric(x),t=tf(r);
            Jet ap=Jet(0)-a*a-(dot(z,z)+sum(r))*(1./6);
            for(int i=0;i<3;i++){
                w[i]=Jet(0)-2*a*z[i]-t[i];
                z[i].d=w[i].v;
                z[i].e=w[i].d;
            }
            a.d=ap.v; a.e=ap.d;
        }
        return a.d;
    }
    void raw(const double*y, double q, double h){
        double fourth[3]={q,h,-q-h};
        for(int i=0;i<3;i++){
            w[i]={y[i+8],y[i+11],fourth[i]};
            z[i].d=w[i].v; z[i].e=w[i].d;
            x[i].d=2*x[i].v*z[i].v;
            x[i].e=2*x[i].v*(z[i].d+2*z[i].v*z[i].v);
        }
    }
    // Returns the trace equation, beta force, Hamiltonian, and unscaled invariants.
    double vary(const double*c,Vec& force,double& energy,double*F,bool reduced=false){
        Vec r=ric(x),e,b;
        double ap=-A*A-(dot(z,z).v+sum(r).v)/6;
        const double gr_ap=ap;
        energy=dot(z,z).v-6*A*A-sum(r).v;
        for(int i=0;i<3;i++){
            int j=(i+1)%3,k=(i+2)%3;
            e[i]=.5*(r[i]-w[i])-z[i]*z[i];
            b[i]=.5*(x[i]*(z[j]+z[k]-2*z[i])+(x[j]-x[k])*(z[j]-z[k]));
        }
        e=tf(e);
        Jet X=8*(dot(e,e)-dot(b,b)),Y=-16*dot(e,b),J=0;
        for(int i=0;i<3;i++)J=J-16*e[i]*(e[i]*e[i]-3*b[i]*b[i]);
        F[0]=J.v; F[1]=X.v*X.v; F[2]=Y.v*Y.v;
        for(int op=0;op<3;op++){
            int k=op?6:4;
            ap+=(k-2)*c[op]*exp(-k*alpha)*F[op]/12;
        }
        force={};
        for(int op=0;op<3;op++){
            if(!c[op])continue;
            int k=op?6:4,l=2-k;
            double coupling=c[op]*exp(-k*alpha);
            Vec M,L,fx{},fz{};
            for(int i=0;i<3;i++){
                if(op==0){M[i]=-48*(e[i]*e[i]-b[i]*b[i]);L[i]=96*e[i]*b[i];}
                if(op==1){M[i]=32*X*e[i];L[i]=-32*X*b[i];}
                if(op==2){M[i]=-32*Y*b[i];L[i]=-32*Y*e[i];}
            }
            M=tf(M);
            for(int i=0;i<3;i++){
                int j=(i+1)%3,h=(i+2)%3;
                fx[i]=fx[i]+.5*(M[i]*x[i]+L[i]*(z[j]+z[h]-2*z[i]));
                Jet off=.5*(L[i]*(z[j]-z[h])-M[i]*(x[j]-x[h]));
                fx[j]=fx[j]+off; fx[h]=fx[h]-off;
                fz[i]=fz[i]-2*z[i]*M[i]-x[i]*L[i];
                fz[j]=fz[j]+.5*L[i]*(x[i]+x[j]-x[h]);
                fz[h]=fz[h]+.5*L[i]*(x[i]+x[h]-x[j]);
            }
            double en=-F[op];
            for(int i=0;i<3;i++){
                Jet fw=-.5*M[i];
                double dfw=fw.d+l*A*fw.v;
                double ddfw=fw.e+2*l*A*fw.d+(l*(reduced?gr_ap:ap)+l*l*A*A)*fw.v;
                double dfz=fz[i].d+l*A*fz[i].v;
                force[i]=force[i]+coupling*(2*x[i].v*fx[i].v-dfz+ddfw);
                en+=z[i].v*(fz[i].v-dfw)+w[i].v*fw.v;
            }
            energy+=coupling*en;
        }
        force=tf(force);
        return ap;
    }
};
// y=(alpha,beta_i,A,z_i,w_i,j_i); independent variable s with d eta = exp(2 alpha) ds.
// mode 0 implements order reduction, mode 1 retains the fourth derivatives.
extern "C" void evaluate(int mode,const double*y,const double*n,const double*c,double*out){
    Metric m(y,n);
    m.gr();
    Vec W=m.w,force;
    double energy=0,F[3]={};
    if(mode)m.raw(y,0,0);
    double ap=m.vary(c,force,energy,F,!mode);
    out[0]=m.A; out[4]=ap;
    for(int i=0;i<3;i++){
        out[i+1]=m.z[i].v;
        out[i+5]=mode?m.w[i].v:W[i].v+.5*force[i].v;
        out[i+8]=mode?m.w[i].d:W[i].d;
        out[i+11]=0;
    }
    out[14]=energy; out[15]=1;
    if(mode){
        double rhs[2],C[2][2];
        for(int i=0;i<2;i++)rhs[i]=2*(m.w[i].v-W[i].v)-force[i].v;
        for(int j=0;j<2;j++){
            m.raw(y,j==0,j==1);
            Vec test;
            m.vary(c,test,energy,F);
            for(int i=0;i<2;i++)C[i][j]=test[i].v-force[i].v;
        }
        double det=C[0][0]*C[1][1]-C[0][1]*C[1][0];
        out[11]=(rhs[0]*C[1][1]-rhs[1]*C[0][1])/det;
        out[12]=(rhs[1]*C[0][0]-rhs[0]*C[1][0])/det;
        out[13]=-out[11]-out[12];
        out[15]=det;
    }
    for(int i=0;i<3;i++)out[i+16]=F[i];
    for(int i=0;i<14;i++)out[i]*=exp(2*m.alpha);
}
