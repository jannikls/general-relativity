// Simultaneous FLINT rational and Arb 256 / 512 evaluation. No radial solver imported.
#include <flint/arb.h>
#include <flint/fmpq.h>
#include <array>
#include <fstream>
#include <iostream>
#include <string>
#include <map>
#include <algorithm>
#include <cassert>
using namespace std;
#define TWO(i) for(int i=0;i<2;++i)
#define THREE(i) for(int i=0;i<3;++i)
struct N {
    fmpq_t q;
    arb_t b[2];
    N(long a=0,long d=1){
        fmpq_init(q);assert(d>0);fmpq_set_si(q,a,d);
        TWO(i){arb_init(b[i]);arb_set_fmpq(b[i],q,256<<i);}
    }
    N(const N& z):N(){fmpq_set(q,z.q);TWO(i)arb_set(b[i],z.b[i]);}
    ~N(){fmpq_clear(q);TWO(i)arb_clear(b[i]);}
    N& operator=(N z){fmpq_swap(q,z.q);TWO(i)arb_swap(b[i],z.b[i]);return *this;}
    explicit operator bool() const {return !fmpq_is_zero(q);}
    friend ostream& operator<<(ostream& o,const N& a){char *s=fmpq_get_str(nullptr,10,a.q);o<<s;flint_free(s);return o;}
    friend istream& operator>>(istream& in,N& a){
        string s;in>>s;assert(in&&!fmpq_set_str(a.q,s.c_str(),10));
        TWO(i)arb_set_fmpq(a.b[i],a.q,256<<i);
        return in;
    }
#define OP(sym,fun) friend N operator sym(const N& a,const N& c){N z;fmpq_##fun(z.q,a.q,c.q);TWO(i)arb_##fun(z.b[i],a.b[i],c.b[i],256<<i);return z;}
    OP(+,add) OP(-,sub) OP(*,mul) OP(/,div)
};
long checks=0;
void eq(const N& a,const N& b){
    if(!fmpq_equal(a.q,b.q)){cerr<<"mismatch "<<a<<" vs "<<b<<endl;abort();}
    TWO(i){
        for(const N* z:{&a,&b}){
            assert(arb_is_finite(z->b[i])&&arb_contains_fmpq(z->b[i],a.q));
            assert(mag_cmp_2exp_si(arb_radref(z->b[i]),i?-360:-110)<0);
            if(a)assert(!arb_contains_zero(z->b[i]));
        }
        assert(arb_overlaps(a.b[i],b.b[i]));
    }
    ++checks;
}
N power(N x,int k){N y=1;while(k-->0)y=y*x;return y;}
N fac(int k){assert(k>=0);return k? k*fac(k-1):N(1);}
N df(int k){return k>0?k*df(k-2):N(1);}
struct Leg{
    string name;bool B;
    int l,m,a,lam,L;
    N p,amp,C,F;
    array<N,10> poly;
    map<array<int,3>,N> deriv;
    Leg(string s):name(s),B(s[0]=='B'),l(s[1]-48),m(stoi(s.substr(2))),a(abs(m)),lam(l*(l+1)),L(lam*(lam-2)){
        assert(a<=l&&l<=8);
        p=fac(l)/(df(2*l-1)*l*(l-1));
        N v=0,d=0,c=1;
        for(int i=l-a;i>=0;i-=2){
            poly[i]=c;v=v+c;d=d+i*c;
            c=(-i)*(i-1)*c/((l-a-i+2)*(l+a+i-1));
        }
        if(B){amp=m?N(-1)/(m*v):2/d;F=amp*p*L*(l+1)/2;}
        else{amp=((l-a)/2)%2?-1:1;C=-2*lam*p*amp;}
        // Solid polynomial in u=X+iY, v=X-iY, z=Z. Differentiate and strip i per B.
        for(int j=0;2*j<=l-a;j++)for(int k=0;k<=j;k++){
            int b=k+max(0,m),e=k+max(0,-m),z=l-b-e;
            N t=poly[l-a-2*j]*fac(j)*fac(b)*fac(e)*fac(z)/(fac(k)*fac(j-k));
            deriv[{b,e,z}]=deriv[{b,e,z}]+t*amp*(B?N(l+1,2):N(1));
        }
        for(int i=0;i<=l-2;i++)for(int j=0;i+j<=l-2;j++)
            eq(deriv[{i,j,l-i-j}]+4*deriv[{i+1,j+1,l-i-j-2}],0);
    }
};
using Legs=array<Leg,3>;
using Triple=array<N,3>;
N stf(Legs& t){
    // epsilon contraction, grouped null-coordinate edge assignments
    N ans=0;array<int,3> perm={0,1,2};
    do{
        int a=perm[0],b=perm[1],c=perm[2];
        array<array<int,3>,3> count={};
        THREE(i)count[i][perm[i]]=1;
        auto pair=[&](auto& recur,int i,N val)->void{
            if(i==3){
                THREE(k)val=val*t[k].deriv[count[k]];
                ans=ans+val;return;
            }
            int j=(i+1)%3,k=(i+2)%3,n=(t[i].l+t[j].l-t[k].l-1)/2;
            for(int u=0;u<=n;u++)for(int v=0;v<=n-u;v++){
                int z=n-u-v;
                auto save=count;
                count[i][0]+=u;count[j][1]+=u;count[i][1]+=v;count[j][0]+=v;
                count[i][2]+=z;count[j][2]+=z;
                recur(recur,i+1,val*power(2,u+v)*fac(n)/(fac(u)*fac(v)*fac(z)));
                count=save;
            }
        };
        pair(pair,0,(a-b)*(b-c)*(c-a)*(t[0].B?-1:1));
    }while(next_permutation(perm.begin(),perm.end()));
    return ans;
}
struct V{
    N h,k;
    V dual()const{return {k,h};}
    friend V operator*(const N& a,const V& u){return {a*u.h,a*u.k};}
    friend V operator+(const V& u,const V& v){return {u.h+v.h,u.k+v.k};}
};
N dot(const V& u,const V& v){return u.h*v.h-u.k*v.k;}
N sandwich(const V& S,const V& d,const V& w){return S.h*(d.h*w.h+d.k*w.k)-S.k*(d.h*w.k+d.k*w.h);}
struct Node{
    N x,t,weight=1;
    Node(int a,int b):x(b*b-a*a,b*b+a*a),t(2*a*b,b*b+a*a){}
};
array<Node,13> grid={Node(1,3),{2,3},{1,4},{2,5},{3,5},{4,5},{1,7},{3,7},{5,7},{6,7},{7,8},{5,9},{7,11}};
void weights(){
    for(auto& p:grid){
        array<N,13> poly={1};
        int k=0;
        for(auto& r:grid)if(&r!=&p){
            N a=r.x*r.x,b=p.x*p.x-a;
            for(int j=++k;j>=0;j--)poly[j]=((j?poly[j-1]:N(0))-a*poly[j])/b;
        }
        p.weight=0;for(int j=0;j<=12;j++)p.weight=p.weight+poly[j]/(2*j+1);
    }
}
struct Sample{
    N Y,c,f,axial;
    V d,X,H,rotH,w,strain,source;
    Sample(const Leg& a,const Node& r,const N& rate){
        N y=0,g=0,x=r.x,t=r.t,s=t*t;
        for(int j=a.l-a.a;j>=0;j--){g=x*g+y;y=x*y+a.poly[j];}
        Y=y*power(t,a.a);
        N dx=g*power(t,a.a)-a.a*x*Y/s;
        d={t*dx,a.m*Y/t};X=d.dual();
        H={x*dx+(N(a.m*a.m)/s-N(a.lam,2))*Y,a.m*(dx+x*Y/s)};
        rotH=H.dual();
        c=a.C*Y;f=a.F*Y;
        N polar=rate*a.C/a.lam;axial=-2*rate*a.F/a.L;
        w=polar*d+axial*X;strain=polar*H+axial*rotH;
        source=(N(a.lam-2,2)*polar)*d+(-1*rate*a.F/a.lam)*X;
    }
};
// Weak projection of the two-dimensional momentum equation, no use of tau or STF.
Triple horizon(const Legs& l,Triple rates,bool omitForce=false){
    Triple theta={};N heat=0;
    for(auto& p:grid){
        Sample s[]={Sample(l[0],p,rates[0]),Sample(l[1],p,rates[1]),Sample(l[2],p,rates[2])};
        THREE(i){
            const auto& a=s[i];const auto& b=s[(i+1)%3];const auto& c=s[(i+2)%3];
            V force=b.c*c.source+c.c*b.source;
            if(!omitForce)force=force+b.f*c.w.dual()+c.f*b.w.dual();
            auto project=[&](const V& v,const V& S){
                return dot(v,force)+sandwich(S,l[(i+1)%3].C*b.d,c.w)+sandwich(S,l[(i+2)%3].C*c.d,b.w);
            };
            N axial=project(a.X,a.rotH);
            N z=l[i].B?2*l[i].F*axial/l[i].L:l[i].C*project(a.d,a.H)/l[i].lam;
            theta[i]=theta[i]+p.weight*z;
            heat=heat+2*p.weight*(a.axial*axial-sandwich(a.strain,l[(i+1)%3].C*b.d,c.w)
                -sandwich(a.strain,l[(i+2)%3].C*c.d,b.w)-2*a.c*dot(b.strain,c.strain));
        }
    }
    N work;Triple y;
    THREE(i){work=work+rates[i]*theta[i];y[i]=8*(theta[(i+2)%3]-theta[(i+1)%3]);}
    if(!omitForce){eq(heat,0);eq(work,0);}
    return y;
}
N tau(const Legs& z){
    N prod=N(2,3);int tot=0;
    THREE(i){
        int l=z[i].l,n=l+z[(i+1)%3].l-z[(i+2)%3].l-1;assert(n>=0&&n%2==0);
        prod=prod*z[i].p/fac(n/2);tot+=l;
    }
    return prod*(z[0].L+z[1].L+(z[0].B?1:-1)*z[2].L)/df(tot);
}
Triple readEdge(istream& in,const Legs& z){
    Triple g,s,h,answer;
    for(auto a:{&g,&s,&h,&answer})for(auto& x:*a)in>>x;
    THREE(i){
        const auto& t=z[i];
        N boundary=t.B?16*t.F*s[i]/(t.lam-2):(-4)*t.C*s[i];
        eq(h[i],boundary);
        h[i]=boundary;
    }
    THREE(i)eq(g[i]+h[(i+1)%3]-h[(i+2)%3],answer[i]);
    return answer;
}
bool dip(const Legs& t){
    THREE(i)THREE(j)if(!t[i].B&&t[j].B&&abs(t[i].l-t[j].l)==1&&abs(t[i].m+t[j].m)<=1)return true;
    return false;
}
void komar(){
    // Derivative of the mixed axisymmetric shift and the compensating area factor.
    for(int r:{2,3,7,17}){
        N H=N(-8,15)*(r*r-2),bprime=N(16,5)*(N(-1,r*r)+N(2,r*r*r*r));
        eq(power(r,4)*bprime-6*H,0);
        N q=N(-1024,105)-N(512,105),c2=q/12,c1=-8*c2;
        N h=c1/r+c2*r*r,dh=2*c2*r-c1/(r*r);
        eq((r*r*dh-2*r*h)/6,q/3);
        if(r==2){eq(h,0);eq(2*dh,q);}
    }
    // C(E22) times A(B3,-2)_y on the cut.
    N mean;
    for(auto& u:grid)mean=mean+u.weight*(-4)*power(u.t,4)*(N(8,3))*(1-3*u.x*u.x);
    eq(N(-3,2)*mean,N(512,105));
    eq((N(-1024,105)-N(512,105))/3/16,N(-32,105));
}
void sweep(){
    int tested=0;
    for(int a=2;a<=8;a++)for(int b=a;b<=8;b++)for(int c=2;c<=8;c++){
        if((a+b+c)%2==0||a+b<=c||a+c<=b)continue;
        for(bool magnetic:{false,true}){
            if(magnetic&&c<b)continue;
            string initial=magnetic?"B":"E";
            Legs t={Leg(initial+to_string(a)+to_string(a)),Leg(initial+to_string(b)+to_string(c-a)),Leg("B"+to_string(c)+to_string(-c))};
            N T=stf(t),th=tau(t);assert(T);
            Triple r={2,-5,3};auto h=horizon(t,r);
            THREE(i)eq(h[i],-48*th*T*r[i]);
            cout<<"triangle "<<initial<<a<<b<<c<<" "<<T<<" "<<th<<endl;
            ++tested;
        }
    }
    cout<<"triangles="<<tested<<endl;
}
int main(){
    flint_set_num_threads(1);weights();
    ifstream bulk("bulk.dat"),orig("original.dat"),dyn("dynamic.dat");
    string a,b,c;int row=0,freeRows=0,broken=0,nd=0;
    while(cin>>a>>b>>c){
        cerr<<a<<" "<<b<<" "<<c<<endl;
        Legs z={Leg(a),Leg(b),Leg(c)};N T=stf(z),th=tau(z);
        Triple r;THREE(i)r[i]=N(z[i].m,4);
        auto h=horizon(z,r),bad=horizon(z,r,true),f=readEdge(bulk,z);
        N torque;
        THREE(i){eq(h[i],f[i]);eq(h[i],-48*th*r[i]*T);if(bad[i]-h[i])broken++;}
        bool independent=!dip(z)&&(h[0]||h[1]||h[2]);
        if(row<18){
            N ref;Triple R;
            orig>>ref>>R[0]>>R[1]>>R[2];eq(T,ref);
            THREE(i){eq(h[i],-4*(R[(i+1)%3]-R[(i+2)%3]));torque=torque+r[i]*R[i];}
            eq(torque,0);freeRows+=independent;
        }
        cout<<"static "<<a<<" "<<b<<" "<<c<<" "<<T<<" "<<th<<" "<<independent;
        for(auto& x:h)cout<<" "<<x;
        cout<<" heat=0 work=0"<<endl;
        row++;
    }
    assert(row==39&&freeRows==9&&broken>50);
    Legs z={Leg("E20"),Leg("E22"),Leg("B3-2")};
    for(int j=0;j<9;j++){
        N q,p;bulk>>q>>p;auto f=readEdge(bulk,z);
        N slope=N(8,45)+p/6;
        eq(f[2],N(4096,1575)+(q-N(512,105))*slope);
        if(!(p-N(48,5)))eq(slope,N(16,9));
        cout<<"probe "<<q<<" "<<p<<" "<<slope<<" "<<f[2]<<endl;
    }
    string tag;while(dyn>>tag>>a>>b>>c){
        assert(tag=="vacuum18");Legs t={Leg(a),Leg(b),Leg(c)};N T=stf(t),th=tau(t);
        Triple r,f;for(auto& x:r)dyn>>x;for(auto& x:f)dyn>>x;
        auto h=horizon(t,r);
        THREE(i){eq(h[i],f[i]);eq(h[i],-48*th*T*r[i]);}
        ++nd;
    }
    assert(nd==12);
    eq((N(-1024,105)-N(512,105))/48,N(-32,105));
    eq(N(16,5)*(4-N(2,3))-N(16,15),N(48,5));
    komar();sweep();
    cout<<"static=117 dynamic=36 dipole_free="<<freeRows<<" force_mutated="<<broken
        <<" equality_checks="<<checks<<" arb256_rad<2^-110 arb512_rad<2^-360"<<endl;
    flint_cleanup_master();
}
