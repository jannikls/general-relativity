// Q/sqrt(2), a particular solution to L Z=q^5 and its homogeneous variation.
#include <map>
#include <utility>
A loga(A x){A y;arb_log(y.v,x.v,precision);return y;}
A height(){return inflate(A("0.6021836111366176356315177175946616416045565261485"),A("5e-49"));}
A center(){return inflate(A("4.33738767997699435652210917384176146574528408297078576276188255841594736439934080342275"),A("1e-82"))/sqrt(A(2));}
struct Path {
    A x=0,q=center(),v=0,z=0,w=0,u=1,d=0,integral=0;
    void step(int sign,A h,A B){
        constexpr int N=130;
        bool at=arb_is_zero(x.v);
        A inv=at?A(0):1/x;
        A f=B*inv,g=(1+f)*B*B/2;
        A M=2*(abs(q)+B*abs(v)+A("1e-30"));
        A Z=2*(abs(z)+B*abs(w)+g*power(M,5)+A("1e-25"));
        A U=2*(abs(u)+B*abs(d)+A("1e-25"));
        require(f+g*(1+6*M*M)<A(1)/2 && h>0 && h<B,"Taylor ball");
        V Q(N+1),Y(N+1),H(N+1),sq(N),cu(N);
        Q[0]=q;Q[1]=v;Y[0]=z;Y[1]=w;H[0]=u;H[1]=d;
        A oldq,oldy,oldh;
        for(int j=0;j<N-1;++j){
            sq[j]=dot(Q,Q,j);cu[j]=dot(sq,Q,j);
            auto add=[&](V& p,A val,A& old){
                val=val*sign;
                p[j+2]=at?val/((j+2)*(j+3)):(val+inv*old)/((j+1)*(j+2))-inv*p[j+1];
                old=val;
            };
            add(Q,Q[j]-2*cu[j],oldq);
            add(Y,Y[j]-6*dot(sq,Y,j)-dot(sq,cu,j),oldy);
            add(H,H[j]-6*dot(sq,H,j),oldh);
        }
        A r=h/B,tail=power(r,N+1)/(1-r);
        auto eval=[&](V& p,A& a,A& b,A bound){
            A y=p[N],t;
            for(int j=N-1;j>=0;--j){t=t*h+y;y=y*h+p[j];}
            a=inflate(y,tail*bound);b=inflate(t,tail*bound*(N+1/(1-r))/h);
        };
        eval(Q,q,v,M);eval(Y,z,w,Z);eval(H,u,d,U);
        A sum;
        for(int j=N-2;j>=0;--j)sum=(sum+sq[j]/(j+1))*h;
        integral=integral+inflate(sum,h*M*M*power(r,N-1)/(1-r));
        x=x+h;
    }
    void march(int sign,A stop){
        step(sign,A(1)/256,A(1)/32);
        for(int i=1;i<5000;++i){
            A B=mid(1/(5/x+12*(abs(q)+1)+4*sqrt(abs(v))));
            A h=B/4;
            if(x+h>stop){
                step(sign,stop-x,B);x=stop;return;
            }
            step(sign,h,B);
        }
        throw std::domain_error("path length");
    }
};
A shooting(){
    Path r;r.march(1,32);
    A t=(1+r.x)*r.u+r.x*r.d;
    A z=-((1+r.x)*r.z+r.x*r.w)/t;
    require(abs(t)>A("1e10") && abs(r.q)<A("1e-14"),"tail data");
    A zz=inflate(z,A("1e-43"));
    Inner::test(abs(r.z+zz*r.u),A("1e-9"),"Z tail");
    return zz;
}
// Finite polynomials in x and log x, with integral exponents on x.
struct LogPoly {
    std::map<std::pair<int,int>,A> f;
    LogPoly()=default;
    LogPoly(int n,A c,int j=0){f[{n,j}]=c;}
    A& at(int n,int j=0){return f[{n,j}];}
    friend LogPoly operator+(LogPoly a,const LogPoly& b){
        for(auto& [key,v]:b.f)a.f[key]=a.f[key]+v;
        return a;
    }
    friend LogPoly operator*(const LogPoly& a,const LogPoly& b){
        LogPoly out;
        for(auto& [i,u]:a.f)for(auto& [j,v]:b.f)addmul(out.at(i.first+j.first,i.second+j.second),u,v);
        return out;
    }
    friend LogPoly operator*(A a,const LogPoly& b){return LogPoly(0,a)*b;}
    friend LogPoly operator-(LogPoly a,const LogPoly& b){return a+(-1)*b;}
    LogPoly D(int k=0)const{
        LogPoly out;
        for(auto& [ij,v]:f){
            auto [i,j]=ij;addmul(out.at(i,j),v,i+k);
            if(j)addmul(out.at(i,j-1),v,j);
        }
        return out;
    }
    A one()const{
        A y;for(auto& [ij,v]:f)if(ij.second==0)y=y+v;return y;
    }
    A bound(int start,bool half=false)const{
        A y;
        for(auto& [ij,v]:f){
            auto [i,j]=ij;
            if(i<start){require(v.contains_zero(),"resonant residual");continue;}
            if(i==start&&j&&!half)require(arb_is_zero(v.v),"log weight");
            A t=abs(v);for(int l=1;l<=j;++l)t=t*l*(half?2:1);
            y=y+t;
        }
        return upper(y);
    }
    // Solve the row (D-r)(D-s) with the resonant constant kept free.
    void row(int n,int r,int s,LogPoly rhs){
        int a=(n-r)*(n-s),b=2*n-r-s;
        for(int j=6;j>=0;--j){
            A v=rhs.at(n,j);
            if(j+2<=7)v=v-(j+1)*(j+2)*at(n,j+2);
            if(a)at(n,j)=(v-b*(j+1)*at(n,j+1))/a;
            else at(n,j+1)=v/(b*(j+1));
        }
    }
};
std::pair<A,A> exterior(A shot){
    Path v;v.z=shot;v.march(-1,A("0.6021835"));
    A P=height(),del=P-v.x,ld=loga(del);
    LogPoly h(1,del),inv(-1,1/del),o(0,1),ph(0,P);
    auto qrhs=[&](LogPoly q){
        return (1/P)*(h*q.D(-4).D(1)+2*h*(o+q).D(-1)+(ph-h)*(6*q*q+2*q*q*q-h*h*(o+q)));
    };
    A q1=del*v.q-1;
    LogPoly q;
    {
        q=LogPoly(1,del/(3*P));
        for(int n=2;n<=9;++n){
            q.row(n,4,-1,qrhs(q));
            if(n==4)q.at(4)=0;
        }
        // Set the free coefficient using the shooting value and recompute the higher rows.
        q.at(4)=mid(q1-q.one());
        for(int j=0;j<7;++j){
            for(int n=5;n<=9;++n)q.row(n,4,-1,qrhs(q));
            q.at(4)=mid(q.at(4)+q1-q.one());
        }
    }
    auto prune=[](LogPoly& p){
        for(auto it=p.f.begin();it!=p.f.end();)if(arb_is_zero(it->second.v))it=p.f.erase(it);else ++it;
    };
    prune(q);
    auto rq=q.D(-4).D(1)-qrhs(q);prune(rq);
    A res=2*rq.bound(2);
    A dq=upper(10*(abs(q1-q.one())+res));
    Inner::test(dq,A("1e-37"),"q defect");
    require(q.bound(1)<A("1e-6")&&del<A("2e-7"),"cone");
    auto t=2*q+q*q;
    A action=v.integral-1/del+2*ld/(3*P);
    for(auto& [ij,x]:t.f)if(ij.first>=2){
        int n=ij.first-1;A term=x/(del*n);
        for(int j=1;j<=ij.second;++j)term=-term*j/n;
        action=action+term;
    }
    action=inflate(action,3*dq/del);
    auto wrhs=[&](LogPoly w){
        auto y=w+(A(1)/6)*inv;
        auto d=o+q;
        return (1/P)*(h*w.D(-5).D()+2*h*y.D(-2)+(ph-h)*((6*t-h*h)*y+inv*(d*d*d*d*d-o)));
    };
    A z=del*del*v.z-1/(6*del),dz=2*del*del*v.z-power(del,3)*v.w+1/(6*del);
    LogPoly w(0,-A(4)/(15*P),1);w.at(0)=mid(z);
    for(int j=0;j<9;++j){
        for(int n=1;n<=9;++n)w.row(n,5,0,wrhs(w));
        w.at(5)=mid(w.at(5)+(dz-w.D().one())/5);
        w.at(0)=mid(w.at(0)+z-w.one());
    }
    prune(w);
    auto rw=w.D(-5).D()-wrhs(w);prune(rw);
    A ew=upper(10*(abs(z-w.one())+abs(dz-w.D().one())+2*rw.bound(1,true)+20*dq/del));
    Inner::test(ew,A("1e-28"),"Z defect");
    require((h*w).bound(0)<A("0.01"),"w bound");
    return {inflate(w.at(0)+4*ld/(15*P),ew),action};
}
