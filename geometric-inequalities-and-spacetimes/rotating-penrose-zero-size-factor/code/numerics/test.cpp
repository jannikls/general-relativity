#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <thread>
#include <vector>
using namespace std;
constexpr double pi=3.14159265358979323846;
double sq(double x){return x*x;}
void require(bool x){if(!x) std::exit(1);}
double areaRadius(double s){double u=s/4;return 1+.04*sq(u)*(3-5*u/3+sq(u)/4);}
double beta(double s){return s>=11 ? 0 : .02*exp(-1/(1-sq(s/11)));}
double velocity(double s){double u=s/4;return .01*u*(u-2)*(u-3);}
struct Leaf {double q=0,moment=0;};
Leaf eval(double s,int n){
    Leaf a;
    for(int i=0;i<n;++i){
        double mu=(i+.5)/n,S=1-sq(mu),x2=S*exp(-2*beta(s)*S);
        a.q+=1/(1+x2); a.moment+=x2;
    }
    a.q*=16*pi*sq(velocity(s))/n; a.moment/=n;
    return a;
}
void hull(ostream& o,int n){
    vector<double> f(n+1),env(n+1);
    double ds=12./n;
    for(int i=0;i<=n;++i) f[i]=areaRadius(ds*i);
    env[n]=f[n];
    int p=n;
    for(int i=n-1;i>=0;--i){
        env[i]=min(f[i],env[i+1]);
        if(f[i]>env[i]) p=i;
    }
    double l=ds*(p-1),r=ds*p;
    require(p>=1 && env[p]==env[n] && l<r);
    for(int k=0;k<50;++k){
        double m=(l+r)/2;
        if(areaRadius(m)<env[n]) l=m; else r=m;
    }
    auto before=eval(l,n),after=eval(12,n);
    double resid=0;
    for(int i=1;i<=n;i++){
        double tdiff=2*log(env[i]/env[i-1])/ds;
        double rate=(sq(env[i])-sq(env[i-1]))/(ds*sq(areaRadius((i-.5)*ds)));
        resid+=abs(rate-tdiff)*ds;
    }
    require(before.q>after.q && before.moment<after.moment);
    require(abs(l-4*(1+sqrt(10.))/3)<1e-11 && resid<.001);
    o<<"HULL "<<n<<" coarse_s "<<(p-1)*ds<<" refined_s "<<l<<" end_s "<<12
     <<" fluxL1 "<<resid<<" Qminus "<<before.q<<" Qplus "<<after.q
     <<" momentChange "<<after.moment-before.moment<<" dm "<<env[n]*sq(velocity(l))/2<<"\n";
}
// Kerr with mass one. mu is cos(theta). D=Delta, B=Sigma, P is the
// squared area density in (mu,phi) on a Boyer-Lindquist coordinate sphere.
struct Kerr {
    double r,a,mu,S,D,Dr,B,P,Pr,Pm,Prm;
    Kerr(double R,double A,double c):r(R),a(A),mu(c),S(1-c*c),
      D(r*r-2*r+a*a),Dr(2*r-2),B(r*r+sq(a*c)),P(sq(r*r+a*a)-a*a*D*S),
      Pr(4*r*(r*r+a*a)-a*a*Dr*S),Pm(2*a*a*D*c),Prm(2*a*a*Dr*c){}
};
double varied(double a,double r,double tau,int n){
    double sum=0;
    for(int i=0;i<n;++i){
        double u=(i+.5)/n;
        Kerr k(r,a,u);
        double v=2*k.P/k.Pr,dv=(2*k.Pm-v*k.Prm)/k.Pr;
        double ddv=(4*a*a*k.D-2*v*a*a*k.Dr-2*dv*k.Prm)/k.Pr;
        Kerr b(r+tau*v,a,u);
        double S=b.S, D=b.D, fp=-tau*sqrt(S)*dv, fpp=tau*(S*ddv-u*dv);
        double W=sqrt(1+sq(fp)/D);
        double H=sqrt(D/b.B)*(b.Pr/(2*b.P*W)+sq(fp)*b.Dr/(2*sq(D)*W*W*W)
            -((u/sqrt(S)-sqrt(S)*b.Pm/(2*b.P))*fp/W+fpp/(W*W*W))/D);
        double x2=b.P*S/b.B*exp(-tau);
        sum+=sqrt(b.P)*W*H*H/(1+x2);
    }
    return 4*pi*sum/n;
}
void kerr(ostream& o,double a,double r,int n){
    // h = 1/(1+lambda^2 exp(-t)). Starting area scale here is one.
    double sum=0,spin=0;
    for(int i=0;i<n;++i){
        double u=(i+.5)/n;
        Kerr k(r,a,u);
        double D=k.D,B=k.B,P=k.P,S=k.S,L=P*S/B,N2=B*D/P;
        double H=sqrt(D/B)*k.Pr/(2*P),kp=sqrt(D/B)*(k.Pr/(2*P)-r/B);
        double U=k.Pm/(2*P)-a*a*u/B,wm=U-u/S;
        double vm=k.Prm/k.Pr-k.Pm/P-a*a*u/B;
        double wr=-2*a*(1/P-r*k.Pr/sq(P)),wt=2*a*r*k.Pm/sq(P);
        double Rg=L*(D*wr*wr+S*wt*wt)/(2*N2*B);
        spin+=sqrt(P)*L*wr*sqrt(D/B)/(2*sqrt(N2));
        double h=1/(1+L),hw=-2*L*h*h;
        double rhs=-h*(Rg+sq(kp)+sq(H-kp))-2*S/B*(h*vm*vm+hw*wm*vm)
             +.5*hw*H*(2*kp-H);
        sum+=sqrt(P)*(rhs+2*hw*sq(u-S*U)/(B*S));
    }
    double rhs=8*pi+4*pi*sum/n;
    double dt=1e-4;
    double fd=(varied(a,r,dt,n)-varied(a,r,-dt,n))/(2*dt);
    double rp=1+sqrt(1-a*a),j=a/(2*rp);
    require(abs(rhs-fd)<2e-5 && abs(spin/(2*n)-a)<1e-6);
    o<<"KERR "<<n<<" a "<<a<<" r "<<r<<" j "<<j<<" Jflux "<<spin/(2*n)
     <<" QdotFD "<<fd<<" QdotRHS "<<rhs<<" absError "<<abs(fd-rhs)<<"\n";
}
int main(){
    array<thread,3> tasks;
    array<ostringstream,3> logs;
    for(int i=0;i<3;++i) tasks[i]=thread([&,i]{
        logs[i]<<setprecision(14);
        hull(logs[i],1024<<(3*i));
        for(double a:{.2,.9,.999}) kerr(logs[i],a,1.35+sqrt(1-a*a),4096<<(2*i));
    });
    for(auto& t:tasks) t.join();
    for(auto& l:logs) cout<<l.str();
    cout<<"PASS 3 workers and main\n";
}
