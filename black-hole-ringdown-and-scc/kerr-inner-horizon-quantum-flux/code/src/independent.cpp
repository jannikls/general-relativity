// Independent endpoint reduction from the supplied integer witnesses.
#include <flint/arb.h>
#include <flint/flint.h>
#include <array>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
using namespace std;
static slong prec;
void check(bool ok,const string& what){if(!ok)throw runtime_error(what);}
struct B{
    arb_t v;
    B(long a=0){arb_init(v);arb_set_si(v,a);}
    B(const B& a){arb_init(v);arb_set(v,a.v);}
    B& operator=(const B& a){arb_set(v,a.v);return *this;}
    ~B(){arb_clear(v);}
};
B num(string s){B x;check(arb_set_str(x.v,s.c_str(),prec)==0 && arb_is_finite(x.v),"number");return x;}
#define BINARY(op,fn) B op(const B& a,const B& b){B x;fn(x.v,a.v,b.v,prec);return x;}
BINARY(operator+,arb_add)
BINARY(operator-,arb_sub)
BINARY(operator*,arb_mul)
BINARY(operator/,arb_div)
BINARY(big,arb_max)
BINARY(small,arb_min)
#define UNARY(op,fn) B op(const B& a){B x;fn(x.v,a.v,prec);return x;}
UNARY(rootB,arb_sqrt)
UNARY(logB,arb_log)
UNARY(ex,arb_exp)
UNARY(atanhB,arb_atanh)
B mag(const B& a){B x;arb_abs(x.v,a.v);return x;}
B sq(B a){return a*a;}
B power(B a,int n){B x;arb_pow_ui(x.v,a.v,n,prec);return x;}
bool operator<(const B& a,const B& b){return arb_lt(a.v,b.v);}
B piB(){B x;arb_const_pi(x.v,prec);return x;}
void show(string name,B x){
    check(arb_is_finite(x.v) && arb_rel_accuracy_bits(x.v)>90,name);
    cout<<name<<" ";arb_printn(x.v,27,0);cout<<"\n";
}
struct Budget{B lo,hi,bl,bh,finite,infinite;int low=0,band=0,tail=0;};
B nval(int l){return B(2*l+1)/2;}
B inner(int s){return 1-rootB(1-sq(B(s)/100));}
B beta(int s){return 2*piB()*inner(s)/(1-inner(s));}
B omega(int s){return (B(s)/100)/(2*inner(s));}
B cutoff(int l){return 12+3*logB(nval(l)/nval(6));}
B uv(int s,bool high){
    B eta=num(s==90?"1.253":s==95?"1.447":"1.735");
    B K=num(s==90?"8.131":s==95?"13.839":"38.257");
    B N=s==90?226:s==95?130:71;
    if(high){
        B W=13,k=K*3/5;
        check(B(1)/2<eta*2/5 && 9<k*W,"UV geometry");
        return 11*sq(N)*power(B(5)/3,4)*power(W,3)*ex(0-k*W)/(k-3/W);
    }
    B sum;
    for(int m=0;m<=5;++m){
        int e=s==90?1253:1447;
        int j=s==99?30:max(30,(s==90?30:22)+(4000*m+e-1)/e);
        B W=B(j-10)/4,g=W-m/eta;
        check(9<K*g && 3/W<K,"UV low");
        sum=sum+11*sq(N)*power(W/g,4)*power(W,3)*ex(0-K*g)/(K-3/W);
    }
    return sum;
}
// Sum the infinite trace strip by differentiating a geometric series.
// This avoids the first-ratio majorant used in the submitted implementation.
B strip(int s){
    B n=nval(88),r=B(234)/1000,k=B(9)/10,h=B(2115)/1000;
    B a=ex(0-r),b=ex(0-k);
    check(cutoff(88)<n/4 && 8<beta(s) && omega(s)+1/(4*beta(s))<num("0.84"),"strip geometry");
    B first=ex(0-r*n-h/2)*(n/(1-a)+a/sq(1-a))/(1-ex(0-h));
    B second=2*ex(0-k*n)*(sq(n)/(1-b)+2*n*b/sq(1-b)+b*(1+b)/power(1-b,3));
    return (s==99?6:4)*num("1.01")*110*(first+second)/(16*sq(piB()*beta(s))*inner(s));
}
// Recheck the angular square at 15 degrees. Use exact increments in atanh,
// a finer forbidden-region partition and a longer spherical expansion.
B angle15(int l,int m,B wmax){
    m=abs(m);
    B n=nval(l),u=m/n,C=sq(99*wmax/100),t2=C/sq(n);
    B D=rootB(sq(n)-m*m+big(0,C-m*m)),z;
    arb_cos_pi(z.v,(B(1)/12).v,prec);
    auto point=[&](B x){return 1/(2*(1-x))+D/rootB(1-sq(x));};
    B bound=point(z);
    if(t2<1 && B(1)/4<u){
        B h,V=z;
        for(int i=191;i>=0;--i){
            B x=z*i/192,g=sq(u)-(1-sq(x))*(1+t2*sq(x));
            if(!(0<g))break;
            h=h+rootB(g)*(atanhB(V)-atanhB(x));
            V=x;
        }
        bound=small(bound,point(V)*ex(0-2*n*h));
    }
    if(l>=40)return bound;
    B el=l*(l+1),eh=el+C;
    if(!(eh<(l+2)*(l+3) && 4*C<112*111-eh))return bound;
    auto b=[&](int i){return rootB(B(i*i-m*m)/(4*i*i-1));};
    array<B,113> p;
    p[m]=rootB(B(1)/2);
    for(int j=1;j<=m;++j)p[m]=p[m]*rootB(B(2*j+1)/(2*j)*(1-sq(z)));
    for(int j=m+1;j<=112;++j)
        p[j]=(z*p[j-1]-(j==m+1?B(0):b(j-1)*p[j-2]))/b(j);
    B norm=mag(p[l]),a=1;
    for(int j=l-2;j>=m;j-=2){
        B gap=el-j*(j+1)-C;
        if(!(0<gap))return bound;
        a=a*C*b(j+1)*b(j+2)/gap;
        norm=norm+a*mag(p[j]);
    }
    a=1;
    for(int j=l+2;j<=112;j+=2){
        a=a*C*b(j)*b(j-1)/(j*(j+1)-eh);
        norm=norm+a*mag(p[j]);
    }
    return small(bound,sq(norm+12*a));
}
bool direct(int s,int l,int m){
    return l<=10 ? ((l-m)%2==0 || l-m==1) : (m==l && l<=(s==90?30:20));
}
void checkEndpoints(){
    map<pair<int,int>,Budget> data;
    ifstream in("data/independent.txt");
    string k,left,right;
    int s,t,l,m;
    while(in>>k>>s>>t>>l>>m>>left>>right){
        Budget& b=data[{s,t}];
        B x=num(left),y=num(right);
        if(k=="pole" || k=="low" || k=="near"){
            B d=power(10,k=="pole"?32:23);
            b.lo=b.lo+x/d;b.hi=b.hi+y/d;++b.low;
        }else if(k=="band"){
            check(direct(s,l,m),"band");
            b.bl=b.bl+x/power(10,23);b.bh=b.bh+y/power(10,23);++b.band;
        }else if(k=="gain"){
            B cost=(x+y)/power(10,30);
            if(l==40)b.infinite=b.infinite+cost;else b.finite=b.finite+cost;
            ++b.tail;
        }else if(k=="trace" || k=="loss"){
            if(l==88){b.infinite=x/power(10,30);continue;}
            if(k=="trace" && direct(s,l,m))continue;
            B w=omega(s)*m+cutoff(l)/beta(s),z;
            check(nval(l)*9/50<w,"active");
            arb_cos_pi(z.v,(B(t)/180).v,prec);
            B D=rootB(sq(nval(l))-m*m+big(0,sq(B(s)/100*w)-m*m));
            B angular=s==99?big(angle15(l,m,w),y/power(10,15)):
                1/(2*(1-z))+big(D,y/power(10,15))/rootB(1-sq(z));
            b.finite=b.finite+angular*x/power(10,32);
            ++b.tail;
        }else throw runtime_error("row");
    }
    check(in.eof() && data.size()==6,"input");
    for(int a:{90,95,99}){
        int x=a==90?45:a==95?30:0,y=x+15;
        Budget lft=data[{a,x}],rgt=data[{a,y}];
        cout<<"spin "<<a<<" angles "<<x<<" "<<y<<"\n";
        B lowUV=uv(a,false);
        show("lowUV",lowUV);
        if(a==99){
            check(lft.low==291 && rgt.low==1152 && lowUV<num("1e-23"),"polar or low UV");
            B cost=(num("1413775366087")+num("4416579374")+669+1+1)/power(10,18);
            B scale=sq(1-inner(a))/(16*piB()*sq(inner(a)));
            B lo=(lft.lo-cost)*scale,hi=(lft.hi+cost)*scale;
            show("poleLow",lo);show("poleHigh",hi);
            check(num("-1.8208340460e-8")<lo && hi<num("-1.6686034401e-8"),"pole");
            rgt.lo=rgt.lo-36/power(10,23);
        }else{
            int count=a==90?70:60;
            check(lft.band==count && rgt.band==count && lft.tail==1664,"grid");
            B h=uv(a,true);
            show("highUV",h);
            check(h<num("1e-16"),"UV omitted");
            B charge=lft.finite+lft.infinite+num("1e-16"),cap=num(a==90?"6.3e-7":"1.8e-8");
            show("absCharge",charge);
            check(charge<cap,"both signs");
            B lo=lft.lo-lowUV+lft.bl-cap,hi=lft.hi+lowUV+lft.bh+cap;
            show("leftLow",lo);show("leftHigh",hi);
            check(num(a==90?"-9.189e-6":"-6.37e-7")<lo && hi<num(a==90?"-7.894e-6":"-5.85e-7"),"negative");
            rgt.lo=rgt.lo-lowUV;
        }
        B cost=strip(a);
        show("exactStripSum",cost);
        check(cost<rgt.infinite && rgt.tail>0,"strip majorant");
        B outer=num(a==90?"1.02e-7":a==95?"4.1e-9":"4.3e-11");
        B cap=num(a==90?"2.5e-6":a==95?"3.2e-7":"2.17e-9");
        B loss=rgt.finite+rgt.infinite+outer;
        show("lossCharge",loss);
        check(loss<cap,"loss");
        B lower=rgt.lo+rgt.bl-cap;
        show("rightLow",lower);
        check(num(a==90?"8.5559115e-6":a==95?"2.1142161e-6":"1.3947e-7")<lower,"positive");
    }
}
int main(int argc,char** argv){
    try{
        check(argc==2,"bits");
        prec=stoi(argv[1]);check(prec==384||prec==512,"precision");
        flint_set_num_threads(1);
        cout<<"bits "<<prec<<" FLINT "<<flint_version<<"\n";
        checkEndpoints();
        cout<<"PASS both signs and all budgets\n";
        flint_cleanup();
    }catch(const exception& e){cerr<<e.what()<<"\n";return 1;}
}
