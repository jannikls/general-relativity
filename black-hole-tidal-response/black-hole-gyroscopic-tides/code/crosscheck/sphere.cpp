// Independent strong-form sphere test. No nodes, fitted coefficients, 4D outputs
// or shared angular arithmetic. Simultaneous FLINT rationals + two Arb enclosures.
#include <flint/arb.h>
#include <flint/fmpq.h>
#include <iostream>
#include <vector>
#include <array>
#include <cassert>
#include <algorithm>
#include <string>
using namespace std;
long tested=0;
struct R{
    fmpq_t q;
    arb_t t[2];
    R(long a=0,long b=1){
        assert(b>0); fmpq_init(q); fmpq_set_si(q,a,b);
        for(int i:{0,1}){arb_init(t[i]);arb_set_fmpq(t[i],q,256<<i);}
    }
    R(const R& x):R(){fmpq_set(q,x.q); for(int i:{0,1}) arb_set(t[i],x.t[i]);}
    R& operator=(R x){fmpq_swap(q,x.q);for(int i:{0,1})arb_swap(t[i],x.t[i]);return *this;}
    ~R(){for(auto& u:t)arb_clear(u);fmpq_clear(q);}
    bool zero()const{return fmpq_is_zero(q);}
    friend ostream& operator<<(ostream& o,const R& a){char *p=fmpq_get_str(NULL,10,a.q);o<<p;flint_free(p);return o;}
#define ARITH(oper,fn) friend R operator oper(const R&a,const R&b){R c;fmpq_##fn(c.q,a.q,b.q);for(int i:{0,1})arb_##fn(c.t[i],a.t[i],b.t[i],256<<i);return c;}
    ARITH(+,add) ARITH(-,sub) ARITH(*,mul) ARITH(/,div)
    R operator-()const{return R(0)-*this;}
    void audit()const{
        for(int i:{0,1}){
            assert(arb_is_finite(t[i]) && arb_contains_fmpq(t[i],q));
            assert(mag_cmp_2exp_si(arb_radref(t[i]),i?-320:-80)<0);
            assert(zero()||!arb_contains_zero(t[i]));
        }
        tested++;
    }
};
void same(R a,R b){
    if(!(a-b).zero()){cerr<<"failed: "<<a<<" != "<<b<<endl;abort();}
    a.audit();b.audit();
    for(int i:{0,1})assert(arb_overlaps(a.t[i],b.t[i]));
}
R fac(int n,int step=1){R v=1;for(int j=n;j>0;j-=step)v=v*j;return v;}
R choose(int n,int k){return k<0||k>n?R(0):fac(n)/(fac(k)*fac(n-k));}
R power(R a,int n){R v=1;while(n-->0)v=v*a;return v;}
int alt(int n){return (n%2)?-1:1;}
// s^(d/2) polynomial, with a possibly negative d. Preserve coefficients
// until exact removal of poles after multiplying by the test mode.
struct P {
    vector<R> c;
    int d;
    P(R v=0,int j=0,int k=0):c(j+1),d(k){c[j]=v;}
    P shift(int n)const{P f=*this;f.d+=2*n;return f;}
    void reduce(){
        c.resize(c.size()+2);
        for(int j=int(c.size())-1;j>=2;--j)c[j]=c[j]-c[j-2];
        d-=2;
    }
    friend P operator+(P f,P g){
        assert((f.d-g.d)%2==0);
        while(f.d>g.d)f.reduce();
        while(f.d<g.d)g.reduce();
        f.c.resize(max(f.c.size(),g.c.size()));
        for(size_t j=0;j<g.c.size();++j)f.c[j]=f.c[j]+g.c[j];
        return f;
    }
    friend P operator*(const R& r,P f){for(auto& x:f.c)x=r*x;return f;}
    friend P operator-(P f,P g){return f+R(-1)*g;}
    friend P operator*(const P& f,const P& g){
        P h(0,int(f.c.size()+g.c.size())-2,f.d+g.d);
        for(size_t i=0;i<f.c.size();++i)for(size_t j=0;j<g.c.size();++j)h.c[i+j]=h.c[i+j]+f.c[i]*g.c[j];
        return h;
    }
    P dx()const{
        P h(0,max(0,int(c.size())-2),d);
        for(int j=1;j<int(c.size());++j)h.c[j-1]=j*c[j];
        return d?h-P(d,1)*shift(-1):h;
    }
    R mean() const{
        P z=*this; assert(d%2==0);
        while(z.d>0)z.reduce();
        while(z.d<0){
            auto& v=z.c;
            if(v.size()<3)v.resize(3);
            // Divide by 1-x^2, checking both remainder coefficients.
            for(size_t j=2;j<v.size();++j)v[j]=v[j]+v[j-2];
            same(v.back(),0);v.pop_back();same(v.back(),0);v.pop_back();z.d+=2;
        }
        R a;
        for(int j=0;j<int(z.c.size());j+=2)a=a+z.c[j]/(j+1);
        a.audit();return a;
    }
};
struct Pair{P a,b;};
Pair operator+(Pair x,Pair y){return {x.a+y.a,x.b+y.b};}
Pair operator*(P c,Pair y){return {c*y.a,c*y.b};}
Pair K(Pair w){return {w.b.shift(-1),w.a.shift(1)};}
Pair grad(P y,int m){return {y.dx(),R(m)*y};}
P div1(Pair w,int m){return w.a.shift(1).dx()-R(m)*w.b.shift(-1);}
P curl1(Pair w,int m){return w.b.dx()-R(m)*w.a;}
Pair strain(Pair w,int m){
    // Store (s Sxx, Sxy)
    return P(R(1,2))*Pair{w.a.dx().shift(1)+R(m)*w.b.shift(-1),
          w.b.dx()+R(m)*w.a+P(2,1)*w.b.shift(-1)};
}
Pair product(Pair p, Pair q){
    return P(R(1,2))*Pair{(p.a*q.a).shift(1)+(p.b*q.b).shift(-1),p.a*q.b+p.b*q.a};
}
Pair div2(Pair t,int m){
    return {t.a.dx()-(R(m)*t.b+P(2,1)*t.a).shift(-1),t.b.shift(1).dx()-R(m)*t.a};
}
P inner2(Pair t,Pair u){return R(2)*(t.a*u.a-t.b*u.b);}
struct Leg{
    int l,m,h,L;
    bool B;
    R alpha,p,C,F,solid;
    P y;
    Leg(int n,int b,bool odd):l(n),m(b),h(n*(n+1)),L(h*(h-2)),B(odd){
        int a=abs(m);assert(a<=l);
        // Extract the monic harmonic from (u + 2zt - t^2 v)^l.
        y=P(0,0,a);
        R den=choose(2*l,l-a);
        for(int j=0;2*j<=l-a;j++){
            int z=l-a-2*j;
            R v=alt(j)*choose(l,j)*choose(l-j,z)*power(2,z)/den;
            y=y+P(v,z,a+2*j);
        }
        R val,der;
        for(int j=0;j<int(y.c.size());j++){val=val+y.c[j];der=der+j*y.c[j];}
        alpha=B?(m?R(-1)/(m*val):2/der):R(alt((l-a)/2));
        solid=alpha*(B?R(l+1,2):R(1))*fac(l)*(m<0?alt(a):1)/den;
        p=fac(l-2)/fac(2*l-1,2);
        if(B){
            R lead=1;
            for(int j=0;j<=l;j++)lead=lead*R((l+j)*(l+1-j),2*(j+1)*(j+2));
            F=h*alpha/(4*lead);same(F,L*p*alpha*(l+1)/2);
        }else{
            // Differentiate the monic zonal Legendre polynomial at 1.
            R slope;
            for(int j=0;2*j<=l;j++)slope=slope+alt(j)*(l-2*j)*choose(l,j)*choose(2*l-2*j,l)/choose(2*l,l);
            C=-4*slope*alpha/(l*(l-1));same(C,-2*h*p*alpha);
        }
        auto check=div1(grad(y,m),m)+R(h)*y;
        for(auto& c:check.c)same(c,0);
    }
    Leg(string s):Leg(s[1]-'0',stoi(s.substr(2)),s[0]=='B'){}
};
using Legs=array<Leg,3>;using Rates=array<R,3>;
struct Field{
    P area,twist;
    Pair w,stress,source;
    R axial;
    Field(const Leg& l,R v){
        area=l.C*l.y;twist=l.F*l.y;
        auto d=grad(l.y,l.m);
        axial=-2*l.F*v/l.L;
        w=P(v*l.C/l.h)*d+P(axial)*K(d);stress=strain(w,l.m);
        source=P(-v*l.F/l.h)*K(d)+P(v*l.C*(l.h-2)/(2*l.h))*d;
    }
};
R angular(const Legs& z){
    auto d=grad(z[0].y,z[0].m),e=grad(z[1].y,z[1].m);
    return ((d.a*e.b-d.b*e.a)*z[2].y).mean();
}
R stf(const Legs& z){
    // det = -4i V, dot = -2 (t_b-t_a)^2.
    int a=z[0].l,b=z[1].l,c=z[2].l, A=a+b-c,B=a+c-b,C=b+c-a;
    R sum;
    for(int j=0;j<=A;j++){
        int k=a-z[0].m-j,t=b-z[1].m-(A-j);
        sum=sum+alt(j+k+t)*choose(A,j)*choose(B,k)*choose(C,t);
    }
    return (z[0].B?-4:4)*power(-2,(a+b+c-3)/2)*sum*z[0].solid*z[1].solid*z[2].solid;
}
Rates strong(const Legs& z,const Rates& v,bool omit=false){
    Field f[]={Field(z[0],v[0]),Field(z[1],v[1]),Field(z[2],v[2])};
    Rates theta,flux; R work,heat;
    for(int i:{0,1,2}){
        int j=(i+1)%3,k=(i+2)%3,m=-z[i].m;
        auto& a=f[i];auto& b=f[j];auto& c=f[k];
        Pair t=product(grad(b.area,z[j].m),c.w)+product(grad(c.area,z[k].m),b.w);
        Pair N=P(-1)*div2(t,m)+b.area*c.source+c.area*b.source;
        if(!omit)N=N+b.twist*K(c.w)+c.twist*K(b.w);
        R rot=(z[i].y*curl1(N,m)).mean();
        R pol=-(z[i].y*div1(N,m)).mean();
        theta[i]=z[i].C*pol/z[i].h+2*z[i].F*rot/z[i].L;
        work=work+v[i]*theta[i];
        heat=heat+2*(a.axial*rot-(inner2(a.stress,t)+a.area*inner2(b.stress,c.stress)).mean());
    }
    if(!omit){same(work,0);same(heat,0);}
    for(int i:{0,1,2})flux[i]=8*(theta[(i+2)%3]-theta[(i+1)%3]);
    return flux;
}
int changed=0,freeRows=0;
void run(const Legs& z,Rates v,const string& name,int row=-1){
    int a=z[0].l,b=z[1].l,c=z[2].l,n=a+b+c;
    assert(z[0].m+z[1].m+z[2].m==0);same(v[0]+v[1]+v[2],0);
    auto h=strong(z,v);
    R D=fac(n,2),mass=1,amp=z[0].B?-1:1;
    bool dip=false;
    for(auto& l:z){
        int k=n-2*l.l-1;assert(k>=0&&k%2==0);
        D=D*fac(k/2);mass=mass*l.p; amp=amp*l.alpha*(l.B?R(l.l+1,2):R(1));
        for(auto& u:z)if(l.B&&!u.B&&abs(l.l-u.l)==1&&abs(l.m+u.m)<=1)dip=true;
    }
    R T=stf(z);same(amp*angular(z)*D,T);
    R tau=2*mass*(z[0].L+z[1].L+(z[0].B?1:-1)*z[2].L)/(3*D);
    for(int i:{0,1,2})same(h[i],-48*T*tau*v[i]);
    if(row>=0){
        auto bad=strong(z,v,true);
        for(int i:{0,1,2})if(!(bad[i]-h[i]).zero())changed++;
    }
    bool safe=!dip && (!h[0].zero()||!h[1].zero()||!h[2].zero());
    if(row>=0&&row<18&&safe)freeRows++;
    cout<<name<<" "<<T<<" "<<tau<<" "<<safe;
    for(auto& x:h)cout<<" "<<x;
    cout<<endl;
}
void charges(){
    Leg e("E22"),b("B3-2"),z("E20");
    P shift=(4*b.F/b.h)*grad(b.y,b.m).a.shift(1);
    R norm=P(1,0,2).mean(),mean=(e.C*e.y*shift).mean(),q0=-mean/norm;
    same(norm,R(2,3));same(mean,R(-1024,315));same(q0,R(512,105));
    R dq=R(-1024,105)-q0,c2=dq/12,c1=-8*c2;
    same(-c1/2,dq/3);same(-c1/32,R(-32,105));
    R projection=z.y.shift(1).mean()/norm;
    same(projection,R(-2,15));
    // H1 = 4 projection (r^2-2). Integrate beta' from infinity to r=2.
    R beta=24*projection*(R(-1,2)+R(2,24));
    R pole=8*beta+8*projection;
    same(pole,R(48,5));
    R slope=R(8,45)+pole/6;same(slope,R(16,9));
    cout<<"spin "<<q0<<" "<<-c1/32<<" "<<pole<<" "<<slope<<endl;
    for(R q:{q0,R(-1024,105),R(256,75),R(-5,7)})for(R p:{R(0),R(1),pole,R(-11,3)}){
        R x=R(4096,1575)+(q-q0)*(R(8,45)+p/6);x.audit();
        cout<<"probe "<<q<<" "<<p<<" "<<x<<endl;
    }
}
int main(){
    flint_set_num_threads(1);
    charges();
    string x,y,z;int row=0,tri=0,extra=0,forbid=0;
    while(cin>>x>>y>>z){
        Legs l={Leg(x),Leg(y),Leg(z)};
        run(l,{R(l[0].m,4),R(l[1].m,4),R(l[2].m,4)},"static "+x+" "+y+" "+z,row);
        if(row==1||row==0||row==6||row==4||row==15||row==9){
            run(l,{1,3,-4},"dyn1 "+x+" "+y+" "+z);
            run(l,{3,-2,-1},"dyn2 "+x+" "+y+" "+z);
        }
        row++;
    }
    assert(row==39&&changed==83&&freeRows==9);
    for(int a=2;a<=8;a++)for(int b=a;b<=8;b++)for(int c=2;c<=8;c++){
        if((a+b+c)%2==0||c<=b-a||c>=a+b){
            same(angular({Leg(a,1,false),Leg(b,-1,false),Leg(c,0,true)}),0);forbid++;continue;
        }
        for(bool B:{false,true})if(!B||c>=b){
            run({Leg(a,a,B),Leg(b,c-a,B),Leg(c,-c,true)},{2,-5,3},
               string("triangle ")+(B?"B":"E")+to_string(a)+to_string(b)+to_string(c));
            tri++;
        }
    }
    for(auto abc:{array<int,3>{3,9,11},array<int,3>{9,10,12},array<int,3>{11,11,11},array<int,3>{5,13,15}}){
        auto [a,b,c]=abc;
        for(bool B:{false,true}){
            run({Leg(a,-a,B),Leg(b,a-c,B),Leg(c,c,true)},{-7,2,5},
               string("extra ")+(B?"B":"E")+to_string(a)+"."+to_string(b)+"."+to_string(c));
            extra++;
        }
    }
    cout<<"rows "<<row<<" free "<<freeRows<<" force "<<changed<<" triangles "<<tri<<" forbidden "<<forbid
        <<" extra "<<extra<<" enclosures "<<tested<<endl;
    flint_cleanup_master();
}
